# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "PyQt6", "pillow", "tifffile", "imagecodecs"]
# ///
"""
Astro Print - prepares a finished astrophoto for photographic paper (Siril 1.4+ or plain Python 3.10+)

WHAT IT DOES
  1. resizes to the print size in linear light, without dark rings around the stars;
  2. adapts the tones to the black of the paper and to the light the print will hang in,
     with a curve computed from the image: black stays the black of the paper, nebulae come up;
  3. optionally keeps the colours inside the gamut of a printer / paper ICC profile;
  4. sharpens for the print resolution, leaving out sky noise and star halos;
  5. writes a 16-bit TIFF (or a dithered JPEG) at the exact size, and a test sheet;
  6. shows where the tones and the colours of the photo fall inside the file and inside the paper.

HOW TO USE IT
  Standalone:   python Astro_Print.py photo.tif          (opens the window)
                python Astro_Print.py photo.tif --auto   (no window)
                uv run Astro_Print.py photo.tif          (installs what it needs by itself)
  In Siril:     open the finished, stretched image, then Scripts > Astro_Print.

The reasons behind every number are in docs/RESEARCH.md. No data is sent over the network.
"""
import argparse
import base64
import importlib.util
import json
import math
import os
import struct
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor
from functools import cached_property, lru_cache

NEEDS = {"numpy": "numpy", "scipy": "scipy", "PIL": "pillow", "tifffile": "tifffile", "imagecodecs": "imagecodecs", "PyQt6": "PyQt6"}
try:
    import sirilpy as s
    s.ensure_installed(*NEEDS.values())
except ImportError:
    s = None
missing = [p for m, p in NEEDS.items() if importlib.util.find_spec(m) is None]
if missing:
    sys.exit("Missing packages: " + ", ".join(missing) + f"\nInstall them with:\n  {os.path.basename(sys.executable)} -m pip install " + " ".join(missing)
             + "\nor let uv do it:\n  uv run " + os.path.basename(__file__))

import imagecodecs
import numpy as np
import tifffile
from PIL import Image, ImageCms, ImageDraw, ImageFont
from scipy import ndimage as ndi

VERSION = "1.1"
Image.MAX_IMAGE_PIXELS = None

# dmax: density of the darkest black, relative to the white of the paper, measured on public ICC profiles.
# floor: first value (0-255) that prints lighter than black. sharp: how much the paper blurs. See docs/RESEARCH.md
def _paper(group, label, dmax, matte=False, floor=None, sharp=None):
    return dict(group=group, label=label, dmax=dmax, floor=(8 if matte else 0) if floor is None else floor, sharp=sharp or (1.15 if matte else 1.))


PAPERS = {
    "general": _paper("When in doubt", "General photo paper", 2.1),
    "glossy": _paper("By type, any brand", "Photo paper, glossy", 2.2),
    "luster": _paper("By type, any brand", "Photo paper, semi-gloss (luster, satin)", 2.2),
    "photo-matte": _paper("By type, any brand", "Photo paper, matte", 2.2),
    "metallic": _paper("By type, any brand", "Photo paper, metallic / pearl", 2.05),
    "baryta": _paper("By type, any brand", "Inkjet photo paper, glossy or baryta", 2.4),
    "matte": _paper("By type, any brand", "Inkjet art paper, matte or cotton", 1.6, True),
    "plain": _paper("By type, any brand", "Plain paper", 1.15, True, sharp=1.25),
    "fuji-dp2-glossy": _paper("Fujifilm", "Fujifilm Crystal Archive DP II glossy", 2.15),
    "fuji-dp2-silk": _paper("Fujifilm", "Fujifilm Crystal Archive DP II silk", 2.09),
    "fuji-dp2-matte": _paper("Fujifilm", "Fujifilm Crystal Archive DP II matte", 2.15),
    "fuji-maxima": _paper("Fujifilm", "Fujifilm Crystal Archive Maxima matte", 2.31),
    "fuji-pearl": _paper("Fujifilm", "Fujifilm Crystal Archive Pearl (metallic)", 2.04),
    "fuji-flex": _paper("Fujifilm", "Fujifilm Fujiflex, high gloss", 2.16),
    "fuji-velvet": _paper("Fujifilm", "Fujifilm Crystal Archive Velvet, deep matte", 1.33, sharp=1.15),
    "kodak-endura": _paper("Kodak", "Kodak Endura Premier", 2.22),
    "epson-traditional": _paper("Epson", "Epson Traditional Photo / Exhibition Fiber", 2.44),
    "epson-metallic": _paper("Epson", "Epson Metallic Photo", 2.43),
    "epson-hot-press": _paper("Epson", "Epson Hot Press, matte cotton", 1.63, True),
    "hahnemuhle-photo-rag": _paper("Hahnemühle", "Hahnemühle Photo Rag, matte cotton", 1.7, True),
    "hahnemuhle-photo-rag-baryta": _paper("Hahnemühle", "Hahnemühle Photo Rag Baryta", 2.43),
    "hahnemuhle-fineart-baryta": _paper("Hahnemühle", "Hahnemühle FineArt Baryta", 2.49),
    "hahnemuhle-metallic": _paper("Hahnemühle", "Hahnemühle Photo Rag Metallic", 2.24),
    "canson-baryta": _paper("Canson Infinity", "Canson Baryta Prestige II", 2.6),
    "canson-rag": _paper("Canson Infinity", "Canson Rag Photographique, matte cotton", 1.46, True),
    "ilford-smooth-pearl": _paper("Ilford", "Ilford Galerie Smooth Pearl", 1.99),
    "redriver-gloss": _paper("Red River", "Red River UltraPro Gloss", 2.35),
    "redriver-luster": _paper("Red River", "Red River UltraPro Luster", 2.35),
    "redriver-matte": _paper("Red River", "Red River Polar Matte", 1.58, True),
    "moab-luster": _paper("Moab", "Moab Lasal Exhibition Luster", 2.4),
    "moab-baryta": _paper("Moab", "Moab Juniper Baryta Rag", 2.39),
    "moab-metallic": _paper("Moab", "Moab Slickrock Metallic Pearl", 2.43),
    "moab-entrada": _paper("Moab", "Moab Entrada Rag, matte cotton", 1.58, True),
}
# Largest chroma each paper can hold (papers x lightness x hue), compressed. Rebuilt by tools/measure_papers.py
REACH_L = (5, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 95)
REACH = (
    "c-qBUX?GM!l8h^_DoIE}NFbnT8k#<K|Nk%Ax3ja|po6N)Ga|;!J*p&V`pp;Ku4bM@r>e3tEX>`^JY>w5U(T4spS3YLXZ*ujW3#cwxyto9udQA1g3Js2y>-4h`(w_h)-4eito1hWr>oj0n{9k%{Tw52"
    "T;-H9Z_}-o&3tXbj5iqT>lo#F-Gyp1y*EA$3;sJa`upIWuiW_7_<EU>@xdm%L7vG~&G-s8UeD2Z-UZj@l&uTxc!_s*M=?+H!pmlkyk|X~;%)VLv+ZYj+RVjRAC`_knyb5Ek=x|RwL70`uGBx<jCeWz"
    "Suk<wE7Sl|D!4g$D}b=_!};276L52pzYu%?AFj7&|D4mQ^@}{A_nDu-hd;d++?FNsp(-v6*MVEUC2nz&wN!#P@vN%Pz%ArmOn6yE-0(5PEdV#y05{wwCq4i^-1w>;3T}L=$G8pOz|C604R3qeZUi@L"
    "(>HO$by=fx@qimQ-3TQJ)3<OF!qwKuYb>vkM)=Sqd^_MKuj50W|6|T)W{+EtPjD`DPwsciC9kKfxFw@}vp4fgFl3UoC~o+DSA{M4X8NVzhBr9Dt=jWVa7*M{5=#FCH)8$3x0J@^n|#|0-^A_mZu}Cr"
    "J>Nc0F@J&EUl@n~S@5I9Ba}K7+_>PQ`<RZ6pOwST9P0FLNaqH1N_<?%rB0jEe!E;^Me_kS!L?hvTjG{Rt_5(!RB)?^TQIwY^;pld)Nuu9!}t?$n}M6FZ6p+E5_qC!dJWuG#4X9~%~I<0Dr4i;(SUCR"
    "!jOm9`uQvqw{AO3vYUAku7}uhMa}gc@J#zUeZcK%J8}~XZh$14zxfKb6s*w~$%mrvtbmU&)&e)>Tl4h4V>%Vwq$e1y->QB3$B-@xZdj!3A^CPZ-Y+k}H^rqXby}}#e>=amA@|zf7VU2VrEG?G#<xBC"
    "o2!W@$Yz9Z;}5vfOwoD)4!GexKD5&n-nnX{O{{jTed06tb`;#6*3%A~fXB>Q3-z?(Be$<^`Y9gxCjCuH>-rwg^tiv}U>*o(1xkF+Ca;oGQYzI^9DG>srgWOqK^MH0d)LP!`dH3;T?n3U#lx?retuz$"
    ">>y~-P#Cyabhhb-Z1=j*uwjv(SoQKV`sygSwdiNOZlx}MgFtMtNZi(O$tFc|-T#_>3*w?_nMg_`63bWhkJ(kn5G1!u(k3UYo7XQh%Q5ACHxhmJL)<@vH5MA0cbh-^McPl&CS+?VsSE#c)<WHD<@fsX"
    "WM3+Zyx$A_vr9P{>64ZaP)AG+B+m%5QT=tYr<Dg`(ko*|?K!p2!Vxd!{m%JObtKqG`28Z?@&k|@Sl5*y-=RVj6(4>y?2!0po}^70iW5i-9{O&b%(4?C*{oUE)iJ+!FNT|5c9XcN=<(UAUp{@B_PAy3"
    "`Tu`kfsHfAFE1W*tA*%pUlW1<{oFdzkOgg}_W(}*?hX1dD~>fKZB^>bRnNhzz<)-;!SOnq%_)DmHn|_Ak6GzD_|Zu#z1rLh0STP`sANx{Ok3?*^2n-+@h{YIcu$+T+u2I>${l=D^)VkCH_HQJC*=+v"
    "x^O!}7rg8UwkQ`pZBB>Has?fco-F-MbYZnNck@dyLzWWiqQg~J`+j_HJ$(q+LK&c*2K>L8pbO1J{xqmZEE%6Jee8Aiq6<EW4Kz_WiT;+IUp?r86+QLMta{pQ(Z|RrQ?!0raYx$c&;{-P@}0UMOTXHT"
    "D%Uyv8(sKXXF(74J=5h}d>sYDa?9)Ue^M9BUT38T0H5}3^Etu4^+jjJ*Z_p}k@>h>TR*7I*19nG-qvqM_>ftBZ&&(X<wQ?&s0R9zIz-V0%XZa_#H}H2Hp*IK@o!g|x{yqqMaD!gfSc;Vc{B8L(No#e"
    "dS1z|uWv@)T=Z0gG}h9>U*D)dF$diKiVpz7`Wkr&Yx%&py4jI$wlMiYPtR_qcxK)F;6sf1ke&FDMezx`hx8%#cA<Y8#n;x4{M$}_FL6`fE4YDgdmn=DdmkcFGm8(I5?r+UkVkxb@FDovJ>OJM+s!b^"
    "(>~%G_4EaBQ@$0Cs(cGqpGQ$^<r~^tKG-(ZQR0+N?vhy>8&lC@?K9qW5qe7hpuR1YdiBRge=g6^VnvC(kJ3T0+LQBtj4#35iF@kR-%)>$PVW03b5Q>lU{$%r;O$X2?}*R9dJJByK66UdRNFThOr!60"
    "c~K*cPEa-57pU~LN6Dd1Wogugs@`4Toy}#8#Es7>o;!r`gf{NzVkiDBE3eRNCh7m-&HdiL3A@lrE8)hf*8HVD1bj<>tB>)E%*y%`Vsv)S`}}1UwnppJ!40TBLP6nN>gN2T__s;)5ddjF4=eR=Vbs1?"
    "7w=iETKKnj$gM-+OjMr&d|dx76HnNix>EmUi+=;2&6rJak^M6#^>1VGZzg}sznwRa{TrX*!M~N<T6%TV{`UH|R~G%-{#FCt^oWWm-<6X(&9e%f6Se}*=KOyr=7m9+Y(-Y+D^{m>+jxmSrq5Oxt<xIq"
    "`gVC`;4ApTz`#iwR$b#iPd_7<iSMntNS`gbP<hsABRs4_BC##0SU1CK@xA1s1}(9Iz8gdrXo9rb3vSIQy708=`+3d}{jHjr7uesZ3%HVt7uEh2UfvvZK|^QyKXo2XTy&L|1$`jK;;TioNuJ|RbAnGE"
    "l%JK<3UF;uM$;SU_#~LLi_T9R3w3%0{}z{Qb=;D<FjI1t?@Y3WG%S6r@Xc4JcA3<Tn+IK>W4PRip60K0;rf1znj_LfgnC$(7*IFx-_1V5qL1hg-{fsFN8)(I3R!hN(9Qpu(wX(rj_?er%spDk_3#_B"
    "?)9R*By^qn5YYv>u5+X|AfNu6HD`Iv_3S;MXx(!j64~G2<|r^WmRyfIJ%XNEZDVdy+y>-=(4E9o^l?8A8J{TMHa+oq$n~@4`incYb!B$pTonHn&No`V54qmw^k^EwFXyR@YgJ86rj9i6?s)9usm3V*"
    "vJ%e1YtNe*IcqK&RC&!VZ95MW_%kgf=i6cue41wDtVwfg(-;|IR5eU6bJn7I(MUj*oQ3`U9hJD1yx&;rg42Qw$XN~K3a>ZR1*<tLG(Qqg4*nJqR9A9V!<^MVOKB$tjwaxcv*6!;zWqqHGe@YIGODK+"
    "_GU^2I4zNo55Ng*_|8_5kK(e=r?!$uckVQOUe2?^z(yampM|q!J6)PIl`LGbSP1LMGECRZO@dp1V<j1?wo3E#gRx`Dr)^>eA|L=zaZCC#-qAa$@Be^3l3ZUA=18X?`SiC;9>#)OW<KSFtuDA_qzQgU"
    "7?#0PQ}U_c2A?Iv9pb+dXaD~GlL|n=ZJ$ri!j0xrm-53*@_Xge^w7k#Y2lOBX*uYxmwf6B5<)sxdP-{D=TlBJUfc9#J`GOt>3bLYl24`Yp(w;fKjhP-)^<@bK|U4V0v9BFgMkyTL!E7rPv`!SPkFsM"
    "=J)m0KA*a%x&G^X>NG^T@7D4waW`eCqC*r(nn%)&6rk*QIe>1+^=6R<%x4p*(a-=Va=n!S2Kt=@deAnqB9QCnk&!)AI-B&`O+Nr1&N;n5<a)vFZKf+uoQ`U)pJhf<KhHAHG?N5W85ps5)PmdU#rSD="
    "$n^)@T=?bgk1ujPWhm!|ITBrwYV1nrs!Vah6dwYd#uKA+B)Oe0KK6dh7uW~!y)a@{BX_&r_7VG=C%GQlEKgdu9r_{qd7ftA=Bss*c~RB*)GzQGei)fcyVWvLAUvbV@+;?WJ?gRUAV4ume}hNC^$r1p"
    "u;VsMPE)B<y#92%m;kk9K*nZRsZ+?p(a~b;GA?YerN322GMIfHZ+A0^n{_~m?#m6Y-;N(;aLFS85kvE6{$`z27n&jVW_6hVI1oY$soPHR3G*p;nh(wQLZptTyZ99DO!F0j5#Ebt3Ve1W_E+Ya%&S&*"
    "K6Ky!^0>5j!rrAtgZyFsM#@wza=Z{PbK?9P^k>7mLw^Hq!sWyKZHkP)A|sFIZznW{vl_VhkuEgPQ{L<*>9&XYoA{7l?l^xt2q&Ou#EzUcAE)$a{^q{+y`IqV;~wd(qcZS-A&n_@G418T)e;)2y1OBs"
    "OBw%gLMG=|ZQFldE;vq9JZo|r?`qvN4%a!VFTv}iAh9MG+WCF9gX9R`uDJ1#ahlxp8!E8Z98pstQF!FK`yIIL=zBxO8(K5UY_$F<yB3K9_oq{X*zhS3v0109Cn){RDBC7yV|e5veqX;#|J<l8$a~zl"
    "#`-@u|24?`gt$q6tMXU#-Xa+t5zqTN<-{?B)iA_UCP58v-Ujj1&3fDdAEQ2=Q-3jJp*<S5$Wt6u(<;>~x9A|ZU3%!L69GW~KQc&EH2JLD_vrW#0As7JqlMs3VtdnXrfPW@=c^XCL8BwzypuXj1L_g7"
    "Lc&QHM$x`Sou2dyk6acWR4`Uy&!7vgUY{(W_O!s;iL2tCmO5QNZzru&?QdGA)sNH7z_~%r-+SKscVAsP_&}Mqv(NzWa?as+$^TZyj<pBR(hrgsL=P(NFq&vAdOFE`sVaGPKkvmA(bFKKA|vx&>@jqq"
    "uI0RDo^|lC*Hc4X$V)#i`JfBF=DgQa7er6h^p|-rJ^^|<s*II7{afH#b6Buvj$n{nZKil){E&3Mgau0ws!#4F^fy1Mc0)fvJ=KMQbIV1J++h0A8Yzffl{WF(`aDXhHAnz*@CW}k@?6ICv-sW`HjlbM"
    "@4N7PVHhLN2VJ7K%%UaXgAGmY=|gzlh%fjJ_R=@VvrnKSH1TYo92Vn6;Q|P+&Ss>dabXml^z6f~X>Zrp`F=YwzsO;p72gZ#3RmG1HjTjTeJ}mP{`|#0D%e%#IjZ1eeUVRekaU`2$qU|d;>$W+<?Rd$"
    "KBt54m0sH%!6dyvjwpGd&N`oKyGhPvCY^~@t$L`ch6S6!pLryVzTwy^i@!qv`5kzE7ChUqKr=Z##S^$+fKR0URsnW6TJd<^*Kfeo69S;Y-pFhjJ_P;5H&;0gThWD*PrY05(VAaA|0!(e;jwy7$yx5n"
    ">f@wWO6$tO9DK+l?pd=E)z$iPMgmn85^-Dhxz)?$5`0_7VS1K%+($o#_+>O_t*3Fm&biEyU=%brbj^&Mg{4fIOPeUZrK)lN<q>Y}BGy(WECxBt3vN{tr1AteOWf)tIm?MIOmZyas{?M4>bu7c36#u#"
    "ky5|ac%#pT5@pA3KimViTyV?wfZJ*NXBnUEJ?eKIbr_v}=0|6XZQh?`=ug2F>p973e}=2ShAwmEuS_m^A-JqRdDHyP`f-#NRk^5<JTn-6fZ`6Ehtx9pkiiFF@bn=S{GnIA$>A<Oqq)Q#+vCG|mX+xx"
    "b%7nHeaZgz@COYt%;5Jo@Nd%gN`Eu9&gn7VSeAi<vi0Hobl=gjC-a0{pO*rFsjT)h)FaPNqmB%mo}Z!skLCe<GiA;jxH3H$ou}oso<re!Q;So<b%&CEZ|UDy?rp8USLT28Z(&12ffy@)I3oEJz85|u"
    "k2y1+5*y}I)}x%C@~~`~&<%~%6km&ft1oTd?xv-jpE57V`KfO{+<z>%m9<#S^-ns~skE(qUI-~YCXJPF4_#a9c&tp4=mlK0>Zf!jF;Ht?eOhQ%yD?toMJIdA3t97fJC4h>(f-CEY!atgw_%zW<oZb_"
    "t~_^^T+ew3a=mr)5N#H_A_F)2H<y2P!R{i@of{cUS(%3fk2-Dn--s1*U@y9WntuaI9CP$GFVey^jTYbg%*1Wasi?KZhg56Xs&}`ahT?nm{M1qxT)0|p558B<_>^yHUuN9dTyfsL$}u0#tqR{@;4}K$"
    "-tjpB4o%|-6?B3AUwWxuTG^}SXzJnLQkf+9+DOo->NOn2Yol`{di$i_zpaoZ!M9oeZltZF<}Z%<sSAlY)K+cMKlYG$h=uRv`5?B5{w+zUqkn_%tvL(xagj7KsaJ#~piVEM8RfiQ4lm0b3A(v@+yBwa"
    "Qyuu$2;ZKCKUGF-nRS1+4yQ*vfB7RFITzEsW?cF6CP&3N5=E3;@5<lpc+_5kPacGp98>AJgPb4!<ic)D63va~{kT7`cRJ^^oFh3IaFkphkRyPMj6ZeYTh8k{_@pn+>(#%7?rFN|XPv+4u-|E}e}DJs"
    "5pG<>zW^7BUt$"
)
LIGHTS = {"museum": ("Museum, dim (50 lux)", 50), "home": ("Home, evening (150 lux)", 150),
          "bright": ("Bright room or picture light (300 lux)", 300), "iso": ("Print viewing standard (500 lux)", 500)}
SIZES = ["10x15", "13x18", "15x20", "20x30", "30x40", "30x45", "40x60", "50x70", "50x75", "60x90", "70x100"]
NAMED = {"A5": (14.8, 21.), "A4": (21., 29.7), "A3": (29.7, 42.), "A3+": (32.9, 48.3), "A2": (42., 59.4), "A1": (59.4, 84.1)}
SPACES = {"srgb": "sRGB", "adobe": "Adobe RGB (1998)"}

DEFAULTS = dict(
    paper="general", light="home", screen=120, dmax=0.0, floor=-1, glass=False,       # dmax 0 and floor -1: from the paper
    size="auto", fit="keep", border="black", margin=0.0, ppi=300, space="srgb", profile="", distance=0,
    brightness=100, shadows=100, sky=100, contrast=100, colour=100, colour_noise=50, stars=100, sharpness=100)

PAPER_WHITE = .89       # reflectance of the reference print medium (ICC.1)
PRINT_FLARE = .0075     # viewing flare of the reference print environment (ICC.1, 6.3.3)
GLASS_FLARE = .01       # extra veil of ordinary picture glass (assumption)
SCREEN_FLARE = .0025    # black of a monitor in a dim room, 400 times darker than white (assumption)
LAB_ICC = ImageCms.ImageCmsProfile(ImageCms.createProfile("LAB")).tobytes()


# ------------------------------------------------------------------ colour and perception
class Space:
    """RGB working space: encoding, luminance weights and ICC profile."""

    def __init__(self, name):
        self.name, self.srgb = name, name == "srgb"
        self.lum = np.array([.2126, .7152, .0722] if self.srgb else [.2973, .6274, .0753], np.float32)
        icc = ImageCms.ImageCmsProfile(ImageCms.createProfile("sRGB")).tobytes() if self.srgb else imagecodecs.cms_profile("adobergb")
        self.icc = icc[:24] + struct.pack(">6H", 2026, 1, 1, 0, 0, 0) + icc[36:84] + bytes(16) + icc[100:]     # fixed date: same input, same file

    def dec(self, v):
        v = np.clip(v, 0, 1)
        return np.where(v <= .04045, v / 12.92, ((v + .055) / 1.055) ** 2.4).astype(np.float32) if self.srgb else (v ** (563 / 256)).astype(np.float32)

    def enc(self, x):
        x = np.clip(x, 0, 1)
        return np.where(x <= .0031308, x * 12.92, 1.055 * x ** (1 / 2.4) - .055).astype(np.float32) if self.srgb else (x ** (256 / 563)).astype(np.float32)


def lightness(Y):
    """CIE L* of a luminance relative to white."""
    return np.where(Y > .008856, 116 * np.cbrt(Y) - 16, 903.3 * Y)


def smooth(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


class Eye:
    """DICOM PS3.14 Grayscale Standard Display Function: luminance (cd/m2) <-> just noticeable differences."""
    j = np.arange(1, 1024, dtype=float)
    _l = np.log(j)
    lum = 10 ** ((-1.3011877 + 8.0242636e-2 * _l + 1.3646699e-1 * _l ** 2 - 2.5468404e-2 * _l ** 3 + 1.3635334e-3 * _l ** 4)
                 / (1 - 2.5840191e-2 * _l - 1.0320229e-1 * _l ** 2 + 2.8745620e-2 * _l ** 3 - 3.1978977e-3 * _l ** 4 + 1.2992634e-4 * _l ** 5))

    @classmethod
    def jnd(cls, cd):
        return np.interp(np.log(np.maximum(cd, 1e-4)), np.log(cls.lum), cls.j)

    @classmethod
    def cd(cls, j):
        return np.exp(np.interp(j, cls.j, np.log(cls.lum)))


def cms(a, src, dst, cin="rgb", cout="rgb", bpc=False, intent=1):
    """Float colour conversion between ICC profiles, relative colorimetric unless told otherwise."""
    a = np.ascontiguousarray(a, np.float32)
    flags = int(imagecodecs.CMS.FLAGS.BLACKPOINTCOMPENSATION) if bpc else 0
    return imagecodecs.cms_transform(a, src, dst, colorspace=cin, outcolorspace=cout, outdtype="float32", intent=intent, flags=flags)


class Reach:
    """Largest chroma that a paper or a file can hold, for every lightness and hue (CIELAB)."""

    def __init__(self, table, levels=REACH_L):
        t = np.pad(np.asarray(table, np.float32), ((1, 1), (0, 0)))             # nothing at black and at white
        self.table, self.levels = np.concatenate([t, t[:, :1]], 1), np.array([0, *levels, 100.])

    def __call__(self, L, hue):
        L, hue = np.broadcast_arrays(np.asarray(L, float), np.asarray(hue, float))
        at = [np.interp(L, self.levels, np.arange(len(self.levels))).ravel(), (hue % 360 / 360 * (self.table.shape[1] - 1)).ravel()]
        return ndi.map_coordinates(self.table, at, order=1, output=np.float32).reshape(L.shape)


def measure_reach(icc, kind="rgb", levels=REACH_L, hues=24):
    """Goes to the profile and back with more and more vivid colours, until they no longer come back the same."""
    h, L = np.meshgrid(np.arange(hues) * 2 * np.pi / hues, np.array(levels, float))
    lo, hi = np.zeros(h.shape), np.full(h.shape, 180.)
    for _ in range(10):
        C = (lo + hi) / 2
        want = np.stack([L, C * np.cos(h), C * np.sin(h)], -1).astype(np.float32)
        device = np.clip(cms(want, LAB_ICC, icc, "lab", kind), 0, 100 if kind == "cmyk" else 1)
        good = np.sqrt(((cms(device, icc, LAB_ICC, kind, "lab") - want) ** 2).sum(-1)) < 2.5
        lo, hi = np.where(good, C, lo), np.where(good, hi, C)
    return lo


@lru_cache(None)
def paper_reach():
    t = np.frombuffer(zlib.decompress(base64.b85decode("".join(REACH))), np.uint8).reshape(len(PAPERS), len(REACH_L), -1)
    return dict(zip(PAPERS, np.cumsum(t, -1, dtype=np.uint8) * 2.))


@lru_cache(None)
def file_reach(space):
    levels = tuple(range(1, 100))
    return Reach(measure_reach(Space(space).icc, "rgb", levels, 144), levels)


HUES = ((10, "pink"), (55, "red"), (82, "orange"), (112, "yellow"), (165, "green"), (235, "cyan"), (308, "blue"), (345, "magenta"), (361, "pink"))


def hue_name(h):
    return next(name for top, name in HUES if h % 360 < top)


class PrinterProfile:
    """What a printer / paper ICC profile says about black and about reproducible colours."""

    def __init__(self, path, space):
        with open(path, "rb") as f:
            self.icc = f.read()
        kind = self.icc[16:20]
        if self.icc[36:40] != b"acsp" or kind not in (b"RGB ", b"CMYK"):
            raise ValueError(f"{os.path.basename(path)}: an RGB or CMYK printer profile is required")
        self.kind, self.space = kind.strip().decode().lower(), space
        black = self.print_lab(np.zeros((1, 1, 3), np.float32))[0, 0, 0]
        self.black = float(np.clip(((black + 16) / 116) ** 3 if black > 8 else black / 903.3, 0, .2))

    @cached_property
    def reach(self):
        return Reach(measure_reach(self.icc, self.kind))

    def print_lab(self, encoded):
        dev = cms(encoded, self.space.icc, self.icc, "rgb", self.kind, bpc=True)
        return cms(dev, self.icc, LAB_ICC, self.kind, "lab")

    def on_screen(self, encoded, screen):
        """Colours of the print, paper black included, relative to paper white."""
        return cms(self.print_lab(encoded), LAB_ICC, screen.icc, "lab", "rgb")

    @cached_property
    def table(self, n=33):
        """For a grid of colours: chroma divided by the largest chroma the paper can hold."""
        g = np.linspace(0, 1, n, dtype=np.float32)
        rgb = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(1, -1, 3)
        to_lab = lambda a: cms(a, self.space.icc, LAB_ICC, "rgb", "lab")
        lab, x = to_lab(rgb), self.space.dec(rgb)
        Y = (x @ self.space.lum)[..., None]

        def largest(colour, top):
            """Largest saturation factor that survives the trip to the paper and back."""
            lo, hi = np.zeros(lab.shape[1], np.float32), np.full(lab.shape[1], top, np.float32)
            for _ in range(9):
                k = (lo + hi) / 2
                want = colour(k[None, :, None])
                got = cms(cms(want, LAB_ICC, self.icc, "lab", self.kind), self.icc, LAB_ICC, self.kind, "lab")
                ok = np.hypot(got[0, :, 1] - want[0, :, 1], got[0, :, 2] - want[0, :, 2]) < 3
                lo, hi = np.where(ok, k, lo), np.where(ok, hi, k)
            return 1 / np.maximum(lo, .05)
        r = largest(lambda k: np.concatenate([lab[..., :1], lab[..., 1:] * k], -1), 2.)
        # colours outside: measured along the same path used by Engine.gamut to bring them back
        r = np.where(r > 1, np.maximum(largest(lambda k: to_lab(self.space.enc(Y + (x - Y) * k)), 1.), 1.), r)
        L, C = lab[0, :, 0], np.hypot(lab[0, :, 1], lab[0, :, 2])
        dark = 116 * np.cbrt(self.black) - 16 if self.black > .0088 else 903.3 * self.black
        r = np.where((C < 4) | (L < dark + 3), .5, r)
        return ndi.gaussian_filter(r.reshape(n, n, n), .6)

    def load(self, encoded):
        """1 = at the edge of the gamut, more = cannot be printed."""
        n = self.table.shape[0] - 1
        return ndi.map_coordinates(self.table, [np.clip(encoded[..., c], 0, 1) * n for c in range(3)], order=1, output=np.float32)


# ------------------------------------------------------------------ reading and writing
def read_fits(path):
    cards = []
    with open(path, "rb") as f:
        while True:
            block = f.read(2880)
            if len(block) < 2880:
                raise ValueError(f"{os.path.basename(path)}: not a valid FITS file")
            cards += [block[i:i + 80].decode("ascii", "replace") for i in range(0, 2880, 80)]
            if any(c.startswith("END     ") for c in cards[-36:]):
                break
        offset = f.tell()
    h = {c[:8].strip(): c[10:].split("/")[0].strip() for c in cards if c[8:10] == "= "}
    kinds, bits = {-32: ">f4", -64: ">f8", 16: ">i2", 8: "u1"}, int(h.get("BITPIX", 0))
    naxis, planes = int(h.get("NAXIS", 0)), int(h.get("NAXIS3", 1))
    if bits not in kinds or naxis not in (2, 3) or planes not in (1, 3):
        raise ValueError(f"{os.path.basename(path)}: an uncompressed FITS with 1 or 3 channels is required")
    a = np.memmap(path, kinds[bits], "r", offset, (planes, int(h["NAXIS2"]), int(h["NAXIS1"])))
    zero, scale = float(h.get("BZERO", 0)), float(h.get("BSCALE", 1))
    norm = {16: 65535., 8: 255.}.get(bits, 1.)
    out = np.empty((a.shape[1], a.shape[2], 3), np.float32)
    for c in range(3):
        out[..., c] = np.nan_to_num((np.asarray(a[min(c, planes - 1)], np.float32) * scale + zero) / norm)[::-1]     # FITS files are bottom-up
    return out, None, abs(bits)


def read_image(path):
    """Any finished image -> (H,W,3 array, uint8 / uint16 / float32), ICC profile or None, bits per channel."""
    ext = os.path.splitext(path)[1].lower()
    if ext in (".fit", ".fits", ".fts"):
        return read_fits(path)
    if ext in (".tif", ".tiff"):
        with tifffile.TiffFile(path) as t:
            page = t.pages[0]
            a = page.asarray()
            icc = page.tags[34675].value if 34675 in page.tags else None
            if page.planarconfig == 2 and a.ndim == 3:
                a = np.moveaxis(a, 0, -1)
    elif ext in (".png", ".jpg", ".jpeg"):
        with open(path, "rb") as f:
            data = f.read()
        a = imagecodecs.png_decode(data) if ext == ".png" else imagecodecs.jpeg8_decode(data)     # Pillow would cut 16-bit PNGs to 8 bits
        with Image.open(path) as im:
            icc = im.info.get("icc_profile")
    else:
        raise ValueError(f"{os.path.basename(path)}: use a TIFF, PNG, JPEG or FITS file")
    if a.ndim == 2:
        a, icc = np.repeat(a[..., None], 3, 2), None
    if a.shape[-1] == 2:
        a, icc = np.concatenate([np.repeat(a[..., :1], 3, 2), a[..., 1:]], 2), None
    if a.shape[-1] not in (3, 4) or a.dtype not in (np.uint8, np.uint16, np.float32, np.float64, np.float16):
        raise ValueError(f"{os.path.basename(path)}: an RGB or grey image with 8, 16 or 32 bits is required")
    if a.shape[-1] == 4:
        top = np.iinfo(a.dtype).max if a.dtype.kind == "u" else 1.
        if a[..., 3].min() < top:                                                                    # transparent parts print on black
            a = (a[..., :3] * (a[..., 3:].astype(np.float32) / top)).astype(a.dtype)
        a = a[..., :3]
    bits = {"uint8": 8, "uint16": 16}.get(a.dtype.name, 32)
    return (np.nan_to_num(a.astype(np.float32)) if a.dtype.kind == "f" else a), icc, bits


def free_name(path):
    base, ext = os.path.splitext(path)
    n = 2
    while os.path.exists(path):
        path, n = f"{base}_{n}{ext}", n + 1
    return path


class Tiff16:
    """Uncompressed 16-bit RGB TIFF with ICC profile and resolution, written strip by strip."""

    def __init__(self, path, W, H, icc, ppi):
        self.path, tags, n = free_name(path), [], 14
        extra = 8 + 2 + n * 12 + 4
        bps, res, prof = extra, extra + 6, extra + 6 + 16
        start = (prof + len(icc) + 15) // 16 * 16
        add = lambda t, k, c, v: tags.append(struct.pack("<HHI", t, k, c) + (struct.pack("<HH", v, 0) if k == 3 and c == 1 else struct.pack("<I", v)))
        add(256, 4, 1, W); add(257, 4, 1, H); add(258, 3, 3, bps); add(259, 3, 1, 1); add(262, 3, 1, 2)
        add(273, 4, 1, start); add(277, 3, 1, 3); add(278, 4, 1, H); add(279, 4, 1, W * H * 6)
        add(282, 5, 1, res); add(283, 5, 1, res + 8); add(284, 3, 1, 1); add(296, 3, 1, 2); add(34675, 7, len(icc), prof)
        self.f = open(self.path, "wb")
        self.f.write(struct.pack("<2sHI", b"II", 42, 8) + struct.pack("<H", n) + b"".join(tags) + struct.pack("<I", 0))
        q = round(ppi * 1000)
        self.f.write(struct.pack("<3H", 16, 16, 16) + struct.pack("<4I", q, 1000, q, 1000) + icc)
        self.f.write(b"\0" * (start - self.f.tell()))

    def write(self, v):
        self.f.write((np.clip(v, 0, 1) * 65535 + .5).astype("<u2").tobytes())

    def close(self):
        self.f.close()


def to_8bit(v, seed):
    """8 bits with triangular dithering: smooth sky gradients do not break into bands."""
    r = np.random.default_rng(seed)
    d = r.random(v.shape, np.float32) - r.random(v.shape, np.float32)
    flat = (v <= 0) | (v >= 1)                                                                      # borders and pure black stay clean
    return np.clip(np.floor(v * 255 + .5 + np.where(flat, 0, d * .999)), 0, 255).astype(np.uint8)


# ------------------------------------------------------------------ the engine
POOL = ThreadPoolExecutor(3)
STRIP = 512


def parse_size(text):
    """'30x45', 'A3', '45' (long side) -> (short, long) in cm; the short side is None when free."""
    t = str(text).strip().upper().replace("CM", "").replace(",", ".").replace("×", "X").replace(" ", "")
    if t in NAMED:
        return NAMED[t]
    try:
        v = sorted(float(x) for x in t.split("X"))
        if len(v) in (1, 2) and 3 <= v[0] and v[-1] <= 500:
            return (None, v[0]) if len(v) == 1 else (v[0], v[1])
    except ValueError:
        pass
    raise ValueError(f"Print size not understood: '{text}'. Use for example 30x45, A3 or 45")


class Engine:
    def __init__(self, image, icc=None, bits=16, log=print, progress=lambda m, p: None):
        self.raw, self.icc, self.bits, self.log, self.progress = image, icc, bits, log, progress
        self.H, self.W = image.shape[:2]
        self.space, self.profile, self._profile_key = None, None, None
        if min(self.H, self.W) < 64:
            raise ValueError("The image is too small")

    # ---- preparation
    def params(self, P=None):
        q = dict(DEFAULTS)
        for k, v in (P or {}).items():
            if k not in DEFAULTS:
                raise ValueError(f"Unknown setting '{k}'. Available: " + ", ".join(DEFAULTS))
            q[k] = v
        for k, table in (("paper", PAPERS), ("light", LIGHTS), ("space", SPACES), ("fit", ("keep", "border", "crop")), ("border", ("black", "white"))):
            if q[k] not in table:
                raise ValueError(f"{k} = '{q[k]}'. Available: " + ", ".join(table))
        self.use(q["space"], q["profile"])
        return q

    def use(self, space, profile=""):
        """Working space and printer profile; does nothing when they are already in use."""
        if self.space is None or self.space.name != space:
            self.space, self._profile_key = Space(space), None
            self._convert()
        if self._profile_key != profile:
            self.profile = PrinterProfile(profile, self.space) if profile else None
            self._profile_key = profile

    def _convert(self):
        top = {"uint8": 255., "uint16": 65535.}.get(self.raw.dtype.name, 1.)
        source = self.icc if self.icc and self.icc[16:20] == b"RGB " else Space("srgb").icc
        test = np.random.default_rng(0).random((1, 500, 3), np.float32)
        self.top, self.img = top, self.raw
        if np.abs(cms(test, source, self.space.icc) - test).max() > .002:
            self.img = np.empty(self.raw.shape, np.uint16 if self.raw.dtype.kind == "u" else np.float32)
            self.top = 65535. if self.img.dtype == np.uint16 else 1.
            for y in range(0, self.H, STRIP):
                v = np.clip(cms(np.clip(self.raw[y:y + STRIP] / top, 0, 1), source, self.space.icc), 0, 1)
                self.img[y:y + STRIP] = (v * 65535 + .5) if self.top > 1 else v
        k = min(1., 1100 / max(self.W, self.H))
        self.small = self.resample((0, 0, self.W, self.H), max(1, round(self.W * k)), max(1, round(self.H * k)))
        self._measure()

    def _measure(self):
        Y = self.small @ self.space.lum
        V = self.space.enc(Y)
        L = lightness(ndi.grey_opening(Y, 5))                                       # without the small stars
        live = L[ndi.maximum_filter(L, 15) - ndi.minimum_filter(L, 15) > .02]       # leaves out flat areas, such as borders
        live = live if live.size > .05 * L.size else L.ravel()
        self.sky, self.high = float(np.percentile(live, 30)), float(np.percentile(live, 97))
        self.linear = bool(np.percentile(V, 99) - np.percentile(V, 1) < .08)              # linear stacks stay below .03, finished photos above .25
        self.noise = {}

    def resample(self, box, w, h, y0=0, y1=None):
        """Rows y0:y1 of `box` (x, y, width, height in source pixels) resized to w x h, in linear light."""
        y1 = h if y1 is None else y1
        bx, by, bw, bh = box
        rx, ry = bw / w, bh / h
        down = max(rx, ry) >= 1
        m = 3 * max(ry, rx, 1) + 2
        a, b = max(0, int(by + y0 * ry - m)), min(self.H, int(math.ceil(by + y1 * ry + m)))
        l, r = max(0, int(bx - m)), min(self.W, int(math.ceil(bx + bw + m)))
        src = self.img[a:b, l:r]
        where = (bx - l, by + y0 * ry - a, min(bx + bw - l, r - l), min(by + y1 * ry - a, b - a))
        same = abs(rx - 1) < 1e-9 and abs(ry - 1) < 1e-9 and float(bx).is_integer() and float(by).is_integer()
        size = 2 * math.ceil(max(rx, ry, 1) / 2) + 1
        iy = np.clip(((np.arange(y0, y1) + .5) * ry + by - a).astype(int), 0, src.shape[0] - 1)
        ix = np.clip(((np.arange(w) + .5) * rx + bx - l).astype(int), 0, src.shape[1] - 1)

        def one(c):
            v = src[..., c].astype(np.float32) / self.top
            v = self.space.dec(v) if down else np.clip(v, 0, 1)                      # enlarging in linear light would ring more
            if same:
                return v[iy[0]:iy[0] + y1 - y0, ix[0]:ix[0] + w]
            q = np.asarray(Image.fromarray(v).resize((w, y1 - y0), Image.Resampling.LANCZOS, where))
            lo, hi = ndi.minimum_filter(v, size), ndi.maximum_filter(v, size)        # no value that was not there: no dark rings
            q = np.clip(q, lo[iy][:, ix], hi[iy][:, ix])
            return q if down else self.space.dec(q)
        return np.stack(list(POOL.map(one, range(3))), -1)

    # ---- geometry
    def auto_size(self):
        """Largest common size that still has 300 real pixels per inch."""
        best = "10x15"
        for t in ("20x30", "30x45", "40x60", "50x75", "60x90"):
            if self.source_ppi(parse_size(t)) >= 300:
                best = t
        return best

    def source_ppi(self, size, fit="keep", margin=0.):
        short, long = size
        a, b = min(self.W, self.H), max(self.W, self.H)
        k = [b / (long - 2 * margin)] + ([a / (short - 2 * margin)] if short else [])
        return 2.54 * (min(k) if fit == "crop" else max(k))

    def layout(self, P):
        """Canvas, position of the image on it and part of the source used, all in pixels."""
        size = parse_size(self.auto_size() if str(P["size"]).lower() == "auto" else P["size"])
        margin = float(P["margin"]) if P["fit"] == "border" else 0.
        if size[0] and size[0] - 2 * margin < 2:
            raise ValueError("The border is wider than the paper")
        real = self.source_ppi(size, P["fit"], margin)
        ppi = float(P["ppi"]) or real
        box, px = (0., 0., float(self.W), float(self.H)), lambda cm: max(1, round(cm / 2.54 * ppi))
        wide = self.W >= self.H
        free = size[0] is None
        cw, ch = (size[1], size[0] or 0) if wide else (size[0] or 0, size[1])
        if P["fit"] == "crop" and not free:
            W, H = px(cw), px(ch)
            k = min(self.W / W, self.H / H)
            box = ((self.W - W * k) / 2, (self.H - H * k) / 2, W * k, H * k)
            return dict(W=W, H=H, x=0, y=0, w=W, h=H, box=box, ppi=ppi, real=real)
        w, h = round(self.W * ppi / real), round(self.H * ppi / real)
        if P["fit"] == "border":
            W, H = (px(cw), px(ch)) if not free else (w + 2 * px(margin) * (margin > 0), h + 2 * px(margin) * (margin > 0))
            w, h = min(w, W), min(h, H)
            return dict(W=W, H=H, x=(W - w) // 2, y=(H - h) // 2, w=w, h=h, box=box, ppi=ppi, real=real)
        return dict(W=w, H=h, x=0, y=0, w=w, h=h, box=box, ppi=ppi, real=real)

    # ---- tones
    def paper(self, P):
        p = PAPERS[P["paper"]]
        black = self.profile.black if self.profile and not P["dmax"] else 10 ** -float(P["dmax"] or p["dmax"])
        floor = p["floor"] if P["floor"] < 0 else P["floor"]
        return black, PRINT_FLARE + GLASS_FLARE * bool(P["glass"]), floor / 255.

    def curve(self, P):
        """Luminance in the image -> luminance to put in the file. Returns two arrays for interpolation."""
        Y = np.linspace(0, 1, 2049) ** 3
        L = lightness(Y)
        black, flare, floor = self.paper(P)
        white, screen = PAPER_WHITE * LIGHTS[P["light"]][1] / math.pi, float(P["screen"])
        part = lambda cd, lo, hi: (Eye.jnd(cd) - Eye.jnd(lo)) / (Eye.jnd(hi) - Eye.jnd(lo))
        lo, hi = white * (black + flare), white * (1 + flare)
        seen = part(screen * (Y + SCREEN_FLARE), screen * SCREEN_FLARE, screen * (1 + SCREEN_FLARE))   # on the monitor, 0-1
        plain = part(white * (black + flare + (1 - black) * Y), lo, hi)                                # on paper, file untouched
        want = seen ** (100. / max(P["brightness"], 1))
        hold = min(P["sky"] / 100. * .75, 1)
        lift = P["shadows"] / 100. * (1 - hold * (1 - smooth((L - self.sky) / 14)))                    # the sky comes up less than the nebula
        f = np.clip(plain + (want - plain) * lift, 0, 1)
        at = lambda l: float(np.interp(l, L, f))
        if P["sky"] > 100:                                                                             # pull the sky down towards black
            d = .7 * (P["sky"] - 100) / 100 * at(self.sky) + 1e-6
            f = f - d * (1 - np.exp(-f / d))
            f = f / f[-1]
        # contrast lost in the shorter range of the paper, given back around a point between sky and nebula
        gain = max(.3, 1 + lightness(np.array(black)) / 100 + (P["contrast"] - 100) / 200.)
        p = np.clip(at(self.sky) + .4 * (at(self.high) - at(self.sky)), .05, .8)
        up, dn = np.clip((f - p) / (1 - p), 0, 1), np.clip((p - f) / p, 0, 1)
        bend = lambda t: t * gain / (1 + (gain - 1) * t)
        f = np.where(f > p, p + (1 - p) * bend(up), p * (1 - bend(dn)))
        R = Eye.cd(Eye.jnd(lo) + f * (Eye.jnd(hi) - Eye.jnd(lo))) / white - flare
        out = np.clip((R - black) / (1 - black), 0, 1)
        out[0], out[-1] = 0, 1
        v = self.space.enc(out).astype(float)
        out = np.maximum.accumulate(self.space.dec(v + floor * (1 - v) ** 4).astype(float))
        return Y, out

    def tone(self, x, P, curve):
        """Tones and colour of a linear image, chromaticity preserved."""
        Y = np.maximum(x @ self.space.lum, 0)
        new = np.interp(np.cbrt(Y), np.cbrt(curve[0]), curve[1]).astype(np.float32)
        black, flare, _ = self.paper(P)
        paper = black + flare + (1 - black) * new
        # the veil of the paper black takes colour away: given back where there is signal, not in the sky
        back = np.minimum(paper / np.maximum(paper - black - flare, 1e-4), 1.2) - 1
        k = P["colour"] / 100. * (1 + back * smooth((lightness(Y) - self.sky - 4) / 14))
        k = k * np.minimum(new / np.maximum(Y, 1e-5), 4)
        return self.fit(new, (x - Y[..., None]) * k[..., None].astype(np.float32))

    def fit(self, Y, d):
        """Luminance + colour difference -> RGB inside 0-1, giving up colour rather than brightness."""
        hi, lo = d.max(-1), d.min(-1)
        k = np.minimum(1, np.minimum((1 - Y) / np.maximum(hi, 1e-6), Y / np.maximum(-lo, 1e-6)))
        return np.clip(Y[..., None] + d * np.maximum(k, 0)[..., None], 0, 1)

    def gamut(self, x):
        r = self.profile.load(self.space.enc(x))
        soft = np.where(r > .8, (.8 + .2 * (1 - np.exp(-(r - .8) / .2))) / np.maximum(r, .8), 1)
        Y = (x @ self.space.lum)[..., None]
        return np.clip(Y + (x - Y) * soft[..., None].astype(np.float32), 0, 1)

    def reach(self, P):
        """What the paper can hold. With a density set by hand, the measured shape moves with the black."""
        if self.profile:
            return self.profile.reach
        r = Reach(paper_reach()[P["paper"]])
        was, now = (float(lightness(np.array(10. ** -d))) for d in (PAPERS[P["paper"]]["dmax"], P["dmax"] or PAPERS[P["paper"]]["dmax"]))
        return r if was == now else lambda L, hue: r(100 - (100 - np.asarray(L, float)) * (100 - was) / (100 - now), hue)

    def print_colours(self, x, P):
        """Lightness, chroma and hue that a linear image asks the paper for."""
        black = self.paper(P)[0]
        lab = cms(self.space.enc(black + (1 - black) * x), self.space.icc, LAB_ICC, "rgb", "lab")
        return lab[..., 0], np.hypot(lab[..., 1], lab[..., 2]), np.degrees(np.arctan2(lab[..., 2], lab[..., 1])) % 360

    def outside(self, x, P, colours=None):
        """Where the paper cannot hold the colour: exact with an ICC profile, typical of the paper without."""
        if self.profile:
            return self.profile.load(self.space.enc(x)) > 1
        L, C, hue = colours or self.print_colours(x, P)
        return (C > 4) & (L > lightness(np.array(self.paper(P)[0])) + 5) & (C > self.reach(P)(L, hue) + 3)

    # ---- detail
    def halo(self, P, g):
        """Width of the sharpening halo in pixels: 1/100 inch at 50 cm, never above 1/50 inch."""
        far = float(P["distance"]) or max(50., math.hypot(g["w"], g["h"]) / g["ppi"] * 2.54)
        return .01 * min(max(far / 50, 1), 2) * g["ppi"], far

    def calm(self, x, P, g, noise):
        """Smooths colour speckle only: brightness is untouched and stars keep their own colour."""
        if P["colour_noise"] <= 0:
            return x
        Y = x @ self.space.lum
        V = self.space.enc(Y)
        px = g["ppi"] / 300. * P["colour_noise"] / 50.
        n = noise(V)
        star = smooth((V - ndi.grey_opening(V, 2 * max(2, round(.012 * g["ppi"])) + 1) - np.maximum(6 * n, .025)) / np.maximum(8 * n, .05))
        w = 1.001 - star
        ratio = (x - Y[..., None]) / (Y[..., None] + 1e-4)
        den = ndi.gaussian_filter(w, 2.2 * px)
        out = np.empty_like(x)
        for c in range(3):
            q = ndi.gaussian_filter(ratio[..., c] * w, 2.2 * px) / den
            out[..., c] = (q + (ratio[..., c] - q) * star) * (Y + 1e-4)
        return self.fit(Y, out)

    def detail(self, x, P, g, noise):
        V = self.space.enc(x @ self.space.lum)
        new, noise = V, noise(V)
        if P["stars"] != 100:
            r = 2 * max(1, round(.012 * g["ppi"])) + 1
            top = V - ndi.gaussian_filter(np.minimum(ndi.grey_opening(V, r), V), r / 4)
            new = V + (P["stars"] - 100) / 100. * np.maximum(top, 0) * smooth((top - 3 * noise) / np.maximum(6 * noise, .02)) * (1 - V if P["stars"] > 100 else 1)
        if P["sharpness"] > 0:
            px = self.halo(P, g)[0]
            fine, wide = new - ndi.gaussian_filter(new, max(.2 * px, .45)), new - ndi.gaussian_filter(new, max(.6 * px, 1.))
            core = lambda d, s: d * (d * d / (d * d + (2.5 * s) ** 2 + 1e-9))                          # what is not above the noise stays as it is
            d = PAPERS[P["paper"]]["sharp"] * P["sharpness"] / 100. * (2.2 * core(fine, noise) + .35 * core(wide, noise))
            d = d * smooth((new - .04) / .08) * smooth((.985 - new) / .05)                             # neither in black nor in blown stars
            new = new + np.clip(d, -.035, .10)
        new = np.clip(new, 0, 1)
        k = self.space.dec(new) / np.maximum(self.space.dec(V), 1e-6)
        Y = self.space.dec(new)
        old = (x @ self.space.lum)[..., None]
        return self.fit(Y, (x - old) * np.minimum(k, 4)[..., None])

    def noise_level(self, P, g, curve):
        """Noise at the print resolution as a function of brightness: the calmest patches of each brightness count."""
        key = (g["w"], g["h"], g["box"], curve[1][::64].round(5).tobytes())
        if key not in self.noise:
            n, b, V, S = min(200, g["w"], g["h"]) // 20 * 20, 20, [], []
            for fy in np.linspace(.04, .96, 5):
                for fx in np.linspace(.04, .96, 5):
                    y, x = int(fy * (g["h"] - n)), int(fx * (g["w"] - n))
                    v = self.space.enc(self.tone(self.region(g, y, y + n, x, x + n), P, curve) @ self.space.lum)
                    blocks = lambda a: a.reshape(n // b, b, n // b, b).swapaxes(1, 2).reshape(-1, b * b)
                    V.append(np.median(blocks(v), 1))
                    S.append(np.median(np.abs(blocks(v - ndi.gaussian_filter(v, .8))), 1) * 1.4826)
            V, S = np.concatenate(V), np.concatenate(S)
            V, S = V[S > 1e-6], S[S > 1e-6]                                         # borders and masks have no noise at all
            at, level = [0.], [0.]
            for lo in np.arange(0, 1, .05):
                k = (V >= lo) & (V < lo + .05)
                if k.sum() >= 12:
                    at.append(float(np.median(V[k]))); level.append(float(np.percentile(S[k], 20)))
            level[0] = level[1] if len(level) > 1 else 0.
            self.noise = {key: (np.array(at), np.array(level))}
        at, level = self.noise[key]
        return lambda v: np.interp(v, at, level).astype(np.float32)

    def region(self, g, y0, y1, x0, x1):
        bx, by, bw, bh = g["box"]
        rx = bw / g["w"]
        return self.resample((bx + x0 * rx, by, (x1 - x0) * rx, bh), x1 - x0, g["h"], y0, y1)

    def finish(self, P, g, y0, y1, x0=0, x1=None, curve=None, noise=None, plain=False):
        """Final pixels (encoded, 0-1) of a rectangle of the printed image."""
        x1 = g["w"] if x1 is None else x1
        curve = self.curve(P) if curve is None else curve
        m = int(4 * max(self.halo(P, g)[0], 2.2 * g["ppi"] / 300 * P["colour_noise"] / 50)) + int(.05 * g["ppi"]) + 4
        a, b, l, r = max(0, y0 - m), min(g["h"], y1 + m), max(0, x0 - m), min(g["w"], x1 + m)
        x = self.region(g, a, b, l, r)
        if not plain:
            noise = self.noise_level(P, g, curve) if noise is None else noise
            x = self.tone(x, P, curve)
            if self.profile:
                x = self.gamut(x)
            x = self.detail(self.calm(x, P, g, noise), P, g, noise)
        return self.space.enc(x[y0 - a:y1 - a, x0 - l:x1 - l])

    # ---- what the user sees
    def on_paper(self, v, P):
        """Simulates the print on a monitor: paper black and reflected light included."""
        black, flare, _ = self.paper(P)
        screen = Space("srgb")
        if self.profile:
            x = screen.dec(np.clip(self.profile.on_screen(v, screen), 0, 1))
        else:
            x = self.space.dec(v)
            _, C, hue = colours = self.print_colours(x, P)
            x = black + (1 - black) * x
            Y = (x @ self.space.lum)[..., None]
            x = Y + (x - Y) * np.minimum(1, np.maximum(self.reach(P)(colours[0], hue), 4) / np.maximum(C, 4))[..., None]     # colours the paper cannot hold
            if not self.space.srgb:
                x = screen.dec(np.clip(cms(self.space.enc(x), self.space.icc, screen.icc), 0, 1))
        return screen.enc((x + flare) / (1 + flare))

    def to_screen(self, v):
        return v if self.space.srgb else np.clip(cms(v, self.space.icc, Space("srgb").icc), 0, 1)

    def preview(self, P=None, mode="prepared"):
        """Whole image, reduced. mode: 'screen' (the original), 'plain' (print of the original), 'prepared'."""
        P = self.params(P)
        if mode != "prepared":
            v = self.space.enc(self.small)
        else:
            x = self.tone(self.small, P, self.curve(P))
            v = self.space.enc(self.gamut(x) if self.profile else x)
        v = self.to_screen(v) if mode == "screen" else self.on_paper(v, P)
        g = self.layout(P)
        if (g["W"], g["H"]) == (g["w"], g["h"]) and P["fit"] != "crop":
            return v
        if P["fit"] == "crop":
            k = v.shape[1] / self.W
            bx, by, bw, bh = [round(q * k) for q in g["box"]]
            return v[by:by + max(bh, 1), bx:bx + max(bw, 1)]
        k = v.shape[1] / g["w"]
        x, y = round(g["x"] * k), round(g["y"] * k)
        page = np.full((max(round(g["H"] * k), y + v.shape[0]), max(round(g["W"] * k), x + v.shape[1]), 3), float(P["border"] == "white"), np.float32)
        page = page if mode == "screen" else self.on_paper(page, P)
        page[y:y + v.shape[0], x:x + v.shape[1]] = v
        return page

    def close_up(self, P, cx, cy, w, h, mode="prepared"):
        """Real print pixels around a point given as fractions of the image."""
        P = self.params(P)
        g = self.layout(P)
        w, h = min(w, g["w"]), min(h, g["h"])
        x, y = int(np.clip(cx * g["w"] - w / 2, 0, g["w"] - w)), int(np.clip(cy * g["h"] - h / 2, 0, g["h"] - h))
        v = self.finish(P, g, y, y + h, x, x + w, plain=mode != "prepared")
        return self.to_screen(v) if mode == "screen" else self.on_paper(v, P)

    def report(self, P=None):
        """Numbers worth knowing before printing, and warnings."""
        P = self.params(P)
        g, c = self.layout(P), self.curve(P)
        black, flare, _ = self.paper(P)
        Y = self.small @ self.space.lum
        on = lambda y: lightness(black + (1 - black) * y)
        base = float(on(np.array(0.)))
        seen = lightness(Y) > 2
        new = np.interp(Y, *c)
        lost = lambda y: float(np.mean((on(y) - base < 2)[seen])) * 100 if seen.any() else 0.
        at = lambda l: float(np.interp(l, lightness(c[0]), on(c[1])))
        out = dict(size_cm=(round(g["W"] / g["ppi"] * 2.54, 1), round(g["H"] / g["ppi"] * 2.54, 1)), pixels=(g["W"], g["H"]), ppi=round(g["ppi"], 1),
                   source_ppi=round(g["real"]), distance_cm=round(self.halo(P, g)[1]), paper_black=round(base, 1), sky_screen=round(self.sky, 1),
                   sky_paper=round(at(self.sky), 1), lost_before=round(lost(Y), 1), lost_after=round(lost(new), 1), out_of_gamut=None, warnings=[])
        w = out["warnings"]
        if self.linear:
            w.append("The image looks linear: stretch it first, this script expects a finished photo.")
        if self.bits == 8:
            w.append("8-bit source: if you have a 16-bit TIFF or PNG of the same photo, use that one.")
        if g["real"] < 180:
            w.append(f"Only {g['real']:.0f} real pixels per inch at this size: it will look soft from close up. Choose a smaller size.")
        if out["sky_paper"] - base > 16:
            w.append("The sky will print grey: raise 'Sky darkness' if you want it closer to black.")
        out["out_of_gamut"] = round(float(self.outside(self.tone(self.small, P, c), P).mean()) * 100, 1)
        if out["out_of_gamut"] >= 1 and not self.profile:
            w.append("Some colours are more vivid than this paper can print: load its ICC profile under Advanced to bring them in gently, or lower 'Colour intensity'.")
        return out

    def summary(self, P=None):
        r = self.report(P)
        t = (f"{r['size_cm'][0]:g} x {r['size_cm'][1]:g} cm, {r['pixels'][0]} x {r['pixels'][1]} px at {r['ppi']:g} ppi (the photo has {r['source_ppi']}). "
             f"Sky: L* {r['sky_screen']:g} on screen, {r['sky_paper']:g} on paper, where black is {r['paper_black']:g}. "
             f"Shadows lost in the black of the paper: {r['lost_before']:g}% unprepared, {r['lost_after']:g}% prepared.")
        t += f" Colours the paper cannot hold: {r['out_of_gamut']:g}% (compressed)." if self.profile else f" Colours this paper cannot hold: about {r['out_of_gamut']:g}%."
        return t, r["warnings"]

    # ---- output
    def render(self, P=None, folder=".", name="photo", tiff=True, jpeg=False):
        P = self.params(P)
        g, curve = self.layout(P), self.curve(P)
        noise = self.noise_level(P, g, curve)
        os.makedirs(folder, exist_ok=True)
        cm = [f"{q / g['ppi'] * 2.54:.0f}" for q in sorted((g["W"], g["H"]))]
        base = os.path.join(folder, f"{name}_print_{cm[0]}x{cm[1]}cm_{P['paper']}")
        files, T = [], None
        need = g["W"] * g["H"] * 6
        free = os.statvfs(folder).f_bavail * os.statvfs(folder).f_frsize if tiff and hasattr(os, "statvfs") else None
        if free is not None and free < need * 1.05:
            raise ValueError(f"Not enough disk space: {need / 1e9:.1f} GB needed")
        T = Tiff16(base + ".tif", g["W"], g["H"], self.space.icc, g["ppi"]) if tiff else None
        small = np.empty((g["H"], g["W"], 3), np.uint8) if jpeg else None
        paper = float(P["border"] == "white")
        try:
            for y in range(0, g["H"], STRIP):
                n = min(STRIP, g["H"] - y)
                v = np.full((n, g["W"], 3), paper, np.float32)
                a, b = max(y, g["y"]), min(y + n, g["y"] + g["h"])
                if b > a:
                    v[a - y:b - y, g["x"]:g["x"] + g["w"]] = self.finish(P, g, a - g["y"], b - g["y"], curve=curve, noise=noise)
                if T:
                    T.write(v)
                if jpeg:
                    small[y:y + n] = to_8bit(v, y)
                self.progress("Preparing the print", (y + n) / g["H"])
        finally:
            if T:
                T.close()
        if T:
            files.append(T.path)
        if jpeg:
            files.append(self._jpeg(small, base + ".jpg", g["ppi"]))
        self.progress("Done", 1.)
        return files

    def _jpeg(self, a, path, ppi):
        path = free_name(path)
        Image.fromarray(a).save(path, quality=100, subsampling=0, icc_profile=self.space.icc, dpi=(ppi, ppi))
        return path

    def interesting(self, w, h):
        """Part of the image with structure between sky and highlights, and some sky too (fractions of the image)."""
        L = lightness(ndi.grey_opening(self.small @ self.space.lum, 5))
        k = self.small.shape[1] / self.W
        n = (max(3, round(h * k)), max(3, round(w * k)))
        mid = smooth((L - self.sky) / 8) * smooth((85 - L) / 15)
        mean = lambda a: ndi.uniform_filter(a.astype(np.float32), n, mode="constant")
        score = mean(mid * ndi.gaussian_gradient_magnitude(L, 3)) * smooth(mean(L < self.sky + 4) / .25)
        half = (n[0] // 2, n[1] // 2)
        inner = score[half[0]:L.shape[0] - half[0] or None, half[1]:L.shape[1] - half[1] or None]
        y, x = np.unravel_index(int(np.argmax(inner)), inner.shape) if inner.size else (0, 0)
        return (x + half[1]) / L.shape[1], (y + half[0]) / L.shape[0]

    def test_sheet(self, P=None, folder=".", name="photo", centre=None, paper_size="20x30", jpeg=False):
        """One sheet with real-size strips of the photo at different settings and a near-black scale."""
        P = self.params(P)
        g = self.layout(P)
        short, long = parse_size(paper_size)
        W, H = round(long / 2.54 * g["ppi"]), round((short or long / 1.5) / 2.54 * g["ppi"])
        mm = g["ppi"] / 25.4
        gap, text = round(4 * mm), round(4.5 * mm)
        cols, sheet = 5, np.zeros((H, W, 3), np.float32)
        pw = (W - gap * (cols + 1)) // cols
        ph = (H - round(24 * mm) - 2 * text - 5 * gap) // 2
        sw, sh = min(pw, g["w"]), min(ph, g["h"])
        r = g["box"][2] / g["w"]
        cx, cy = centre or self.interesting(sw * r, sh * r)
        x, y = int(np.clip(cx * g["w"] - sw / 2, 0, g["w"] - sw)), int(np.clip(cy * g["h"] - sh / 2, 0, g["h"] - sh))
        labels = []
        for row, (key, title, steps) in enumerate((("brightness", "Brightness", (-30, -15, 0, 15, 30)), ("shadows", "Shadow lift", (-100, -50, 0, 50, 100)))):
            for col, step in enumerate(steps):
                q = dict(P)
                q[key] = max(0 if key == "shadows" else 20, P[key] + step)
                X, Y = gap + col * (pw + gap), gap + row * (ph + text + gap)
                sheet[Y:Y + sh, X:X + sw] = self.finish(q, g, y, y + sh, x, x + sw)
                labels.append((X, Y + sh + round(.7 * mm), f"{title} {q[key]}" + ("  (current)" if step == 0 else "")))
                self.progress("Test sheet", (row * cols + col + 1) / 11)
        top, n = H - round(22 * mm), 16
        step = (W - 2 * gap) // n
        for i in range(n):
            v = i * 2
            sheet[top:top + round(11 * mm), gap + i * step:gap + i * step + round(step * .8)] = v / 255.
            labels.append((gap + i * step, top + round(11.7 * mm), str(v)))
        labels.append((gap, H - round(5.5 * mm), "First box you can tell from the black background = 'First visible step'.   "
                       f"{PAPERS[P['paper']]['label']}, {g['ppi']:g} ppi, {SPACES[P['space']]}"))
        ink = Image.new("L", (W, H), 0)
        draw, font = ImageDraw.Draw(ink), ImageFont.load_default(max(8, 2.6 * mm))
        for X, Y, t in labels:
            draw.text((X, Y), t, 255, font=font)
        sheet = np.maximum(sheet, (np.asarray(ink, np.float32) / 255 * .62)[..., None])
        os.makedirs(folder, exist_ok=True)
        base = os.path.join(folder, f"{name}_test_{P['paper']}")
        if jpeg:
            path = self._jpeg(to_8bit(sheet, 1), base + ".jpg", g["ppi"])
        else:
            T = Tiff16(base + ".tif", W, H, self.space.icc, g["ppi"])
            T.write(sheet)
            T.close()
            path = T.path
        self.progress("Done", 1.)
        return path


# ------------------------------------------------------------------ where the photo falls inside file and paper
class RangeChart:
    """Tones and colours of the photo, inside what the file and the paper can hold. `image` is ready to show or save."""
    BACK, TEXT, NOTE, GRID = (27, 29, 34), (239, 239, 239), (156, 156, 156), (58, 62, 71)
    FILE, PAPER, PHOTO = (51, 140, 237), (231, 102, 36), (190, 194, 202)        # blue and orange: told apart by colour-blind eyes too
    CELL = 2.                                                                    # size of a cell, in units of L*, a*, b*

    def __init__(self, engine, P=None, width=1720, height=1240, hue=None, live=False):
        self.e, self.P, self.live = engine, engine.params(P), live
        self.W, self.H, self.u = width, height, min(width / 860, height / 620)
        e, P, curve = engine, self.P, engine.curve(self.P)
        x = e.tone(e.small, P, curve)
        self.colours = L, C, h = [a.ravel() for a in e.print_colours(x, P)]
        self.out = e.outside(x, P, self.colours if not e.profile else None).ravel()
        self.paper, self.file = e.reach(P), file_reach(e.space.name)
        self.black = float(lightness(np.array(e.paper(P)[0])))
        if hue is None:                                                          # the hue the paper cuts most, or the most present one
            n = np.bincount((h // 10).astype(int) % 36, C * (self.out if self.out.mean() > .005 else C > 6), 36)
            hue = float(np.argmax(ndi.uniform_filter1d(n, 3, mode="wrap")) * 10 + 5)
        self.hue = hue % 360
        l, a = np.meshgrid(np.arange(2.5, 100, 2.5), np.arange(0, 360, 5.), indexing="ij")
        inside, whole = self.paper(l, a) * (l > self.black), self.file(l, a)
        self.share = float((np.minimum(inside, whole) ** 2).sum() / (whole ** 2).sum()) * 100
        self.im = Image.new("RGB", (width * 2, height * 2), self.BACK)           # shapes at twice the size, then reduced: smooth edges
        self.d, self.words = ImageDraw.Draw(self.im, "RGBA"), []
        self.tones(curve)
        self.wheel()
        self.slice()
        self.legend()
        im = self.im.resize((width, height), Image.Resampling.BOX)
        d = ImageDraw.Draw(im)
        for x, y, t, size, ink, anchor in self.words:
            d.text((x * self.u, y * self.u), t, ink, font=ImageFont.load_default(size * self.u), anchor=anchor)
        self.image = np.asarray(im)

    # ---- drawing, in units of 1/860 of the width
    def text(self, x, y, t, size=12, ink=None, anchor="la"):
        self.words.append((x, y, t, size, ink or self.NOTE, anchor))

    def head(self, x, y, title, note):
        self.text(x, y, title, 16, self.TEXT)
        self.text(x + ImageFont.load_default(16 * self.u).getlength(title) / self.u + 10, y + 4, note)

    def line(self, xy, ink, width=2., close=False):
        k = 2 * self.u
        xy = [(a * k, b * k) for a, b in xy]
        self.d.line(xy + xy[:2] * close, tuple(ink), max(1, round(width * k)), joint="curve")

    def dashes(self, x0, y0, x1, y1, ink):
        n = max(1, round(math.hypot(x1 - x0, y1 - y0) / 10))
        for i in range(n):
            a, b = i / n, (i + .6) / n
            self.line([(x0 + (x1 - x0) * a, y0 + (y1 - y0) * a), (x0 + (x1 - x0) * b, y0 + (y1 - y0) * b)], ink, 1.5)

    def rect(self, x0, y0, x1, y1, ink, radius=0):
        k = 2 * self.u
        self.d.rounded_rectangle((x0 * k, y0 * k, max(x1 * k, x0 * k + 1), y1 * k), radius * k, tuple(ink))

    def fill(self, xy, ink):
        k = 2 * self.u
        self.d.polygon([(a * k, b * k) for a, b in xy], tuple(ink))

    def cells(self, box, n, m, count, out, hue):
        """The photo as cells coloured by hue, stronger where there is more of it. White: the paper cannot hold them."""
        x0, y0, x1, y1 = [round(q * 2 * self.u) for q in box]
        lab = np.stack([np.full(hue.shape, 66.), 46 * np.cos(np.radians(hue)), 46 * np.sin(np.radians(hue))], -1).astype(np.float32)
        ink = np.clip(cms(lab, LAB_ICC, Space("srgb").icc, "lab", "rgb"), 0, 1) * 255
        ink = np.where((out > count / 2)[..., None], 255, ink)
        a = np.where(count > 0, 70 + 185 * np.log1p(count) / np.log1p(max(count.max(), 1)), 0)
        a = np.where(out > count / 2, 230, a)
        cell = Image.fromarray(np.dstack([ink, a]).astype(np.uint8), "RGBA").resize((x1 - x0, y1 - y0), Image.Resampling.NEAREST)
        self.im.paste(cell, (x0, y0), cell)

    # ---- tones
    def tones(self, curve):
        e = self.e
        Y, black = (e.small @ e.space.lum).ravel(), 10 ** -9 + float(e.paper(self.P)[0])
        on = lambda y: lightness(black + (1 - black) * y)
        new, sky = np.interp(Y, *curve), float(np.interp(e.sky, lightness(curve[0]), curve[0]))
        self.sky = [e.sky, float(on(sky)), float(on(np.interp(sky, *curve)))]
        x0, x1, top, step = 196, 842, 52, 47
        self.scale = (x0, x1, top, top + 3 * step)
        X = lambda L: x0 + (x1 - x0) * L / 100
        self.head(18, 12, "Tones", "how much of the photo lies at each lightness; a print starts from the black of its paper, not from zero")
        for i, (name, L, low, ink) in enumerate((("On the monitor", lightness(Y), 0, self.FILE), ("Printed as it is", on(Y), self.black, self.PAPER),
                                                 ("Printed after preparation", on(new), self.black, self.PAPER))):
            y = top + (i + 1) * step - 12
            bins = np.linspace(low, 100, max(8, round((100 - low) * 2)) + 1)
            n = np.sqrt(ndi.gaussian_filter1d(np.histogram(np.maximum(L, low), bins)[0].astype(float), 1.2))
            n = n / n.max() * (step - 18)
            xy = [(X(v), y - q) for v, q in zip((bins[1:] + bins[:-1]) / 2, n)]
            self.fill([(X(low), y), (X(low), xy[0][1])] + xy + [(X(100), y)], (*self.PHOTO, 60))
            self.line([q for q, v in zip(xy, n) if v > .15], self.PHOTO, 1.5)
            self.rect(X(low), y + 2, X(100), y + 7, ink, 2.5)
            self.line([(X(self.sky[i]), y - step + 9), (X(self.sky[i]), y)], self.TEXT, 1)
            self.text(X(self.sky[i]) + 4, y - step + 6, f"sky {self.sky[i]:.0f}", 11, self.TEXT)
            self.text(18, y - 8, name, 13, self.TEXT, "lm")
        y = top + 3 * step + 4
        self.dashes(X(self.black), top + step - 2, X(self.black), y - 6, self.NOTE)
        self.text(X(self.black) + (4 if self.black < 80 else -4), y - 1, f"paper black {self.black:.0f}", 11)
        for j in range(100):
            self.rect(X(j), y + 14, X(j + 1), y + 22, (round(255 * float(Space("srgb").enc(np.array(((j + 16.5) / 116) ** 3 if j > 8 else j / 903.3)))),) * 3)
        for v in (0, 25, 50, 75, 100):
            self.text(X(v), y + 25, {0: "0 black", 100: "white 100"}.get(v, str(v)), 11, anchor={0: "la", 100: "ra"}.get(v, "ma"))

    # ---- all the colours, from above
    def wheel(self):
        x0, y0, size = 18, 296, 284
        hues, levels = np.arange(0, 360, 2.5), np.arange(1., 100)
        edge = {k: r(levels[:, None], hues[None]) for k, r in (("file", self.file), ("paper", self.paper))}
        edge["paper"] = edge["paper"] * (levels[:, None] > self.black)
        edge = {k: v.max(0) for k, v in edge.items()}
        edge["paper"] = ndi.gaussian_filter1d(edge["paper"], 2.5, mode="wrap")   # measured every 15 degrees: the corners are not real
        cos, sin = np.cos(np.radians(hues)), np.sin(np.radians(hues))
        a, b = edge["file"] * cos, edge["file"] * sin
        ma, mb, half = (a.max() + a.min()) / 2, (b.max() + b.min()) / 2, max(np.ptp(a), np.ptp(b)) / 2 * 1.12
        n = int(2 * half / self.CELL) + 1
        half = n * self.CELL / 2
        X, Y = lambda q: x0 + (q - ma + half) / (2 * half) * size, lambda q: y0 + (mb + half - q) / (2 * half) * size
        self.disc = (x0, y0, size, ma, mb, half)
        self.head(x0, y0 - 40, "Colours", "from above: grey in the centre, vivid outside")
        for r in (50, 100):
            self.line([(X(r * c), Y(r * s)) for c, s in zip(cos, sin)], self.GRID, 1, True)
        L, C, h = self.colours
        i, j = np.floor((mb + half - C * np.sin(np.radians(h))) / self.CELL).astype(int), np.floor((C * np.cos(np.radians(h)) - ma + half) / self.CELL).astype(int)
        k = np.clip(i, 0, n - 1) * n + np.clip(j, 0, n - 1)
        count, out = np.bincount(k, None, n * n).reshape(n, n), np.bincount(k, self.out, n * n).reshape(n, n)
        gb, ga = np.mgrid[:n, :n]
        self.cells((x0, y0, x0 + size, y0 + size), n, n, count, out, np.degrees(np.arctan2(mb + half - (gb + .5) * self.CELL, (ga + .5) * self.CELL + ma - half)))
        for key, ink in (("file", self.FILE), ("paper", self.PAPER)):
            self.line([(X(r * c), Y(r * s)) for r, c, s in zip(edge[key], cos, sin)], ink, 2, True)
        c, s = math.cos(math.radians(self.hue)), math.sin(math.radians(self.hue))
        self.dashes(X(0), Y(0), X(edge["file"][int(self.hue / 2.5)] * c), Y(edge["file"][int(self.hue / 2.5)] * s), self.TEXT)
        for name, at in (("red", 38), ("yellow", 98), ("green", 142), ("cyan", 205), ("blue", 285), ("magenta", 330)):
            r, c, s = float(max(edge[k][int(at / 2.5)] for k in edge)), math.cos(math.radians(at)), math.sin(math.radians(at))
            self.text(X(r * c) + 7 * c, Y(r * s) - 9 * s, name, 11, anchor=("l" if c > .3 else "r" if c < -.3 else "m") + "m")

    # ---- one hue, from dark to light
    def slice(self):
        x0, x1, y0, y1 = 388, 842, 296, 552
        levels = np.linspace(0, 100, 201)
        f, p = self.file(levels, self.hue), self.paper(levels, self.hue) * (levels > self.black)
        wide = max(f.max(), p.max(), 40) * 1.08
        n, m = 50, int(wide / self.CELL) + 1
        wide = m * self.CELL
        X, Y = lambda C: x0 + (x1 - x0) * C / wide, lambda L: y1 - (y1 - y0) * L / 100
        self.cut = (x0, x1, y0, y1, wide)
        name = hue_name(self.hue)
        self.head(x0, y0 - 40, name.capitalize() + " shades", "cut along the dashed line" + (": click another hue on the left" if self.live else ""))
        for v in (0, 25, 50, 75, 100):
            self.line([(x0, Y(v)), (x1, Y(v))], self.GRID, 1)
            self.text(x0 - 6, Y(v), {0: "black", 100: "white"}.get(v, str(v)), 11, anchor="rm")
        for v in range(0, int(wide * .84), 25):
            self.text(X(v), y1 + 5, "grey" if v == 0 else str(v), 11, anchor="la" if v == 0 else "ma")
        self.text(x1, y1 + 5, "more vivid", 11, anchor="ra")
        L, C, h = self.colours
        near = np.abs((h - self.hue + 180) % 360 - 180) < 15
        k = np.clip((100 - L[near]) / 2, 0, n - 1).astype(int) * m + np.clip(C[near] / self.CELL, 0, m - 1).astype(int)
        count, out = np.bincount(k, None, n * m).reshape(n, m), np.bincount(k, self.out[near], n * m).reshape(n, m)
        self.cells((x0, y0, x1, y1), n, m, count, out, np.full((n, m), self.hue))
        for edge, ink in ((f, self.FILE), (p, self.PAPER)):
            on = levels >= (self.black if ink == self.PAPER else 0)
            xy = [(X(c), Y(l)) for c, l in zip(edge[on], levels[on])]
            self.line([(X(0), xy[0][1])] + xy, ink, 2)

    def legend(self):
        y, name = 600, PAPERS[self.P["paper"]]["label"] if not self.e.profile else os.path.basename(self.P["profile"])
        name = (name if len(name) < 46 else name[:44] + "…") + f": about {self.share:.0f}% of {SPACES[self.P['space']].split(' (')[0]}"
        lost = self.out.mean() * 100
        x = 18
        for kind, t in (("line", (self.FILE, SPACES[self.P["space"]].split(" (")[0] + ", the file")), ("line", (self.PAPER, name)),
                        ("cell", ((214, 120, 128), "the photo")), ("cell", ((255, 255, 255), "outside the paper: " + ("none" if not lost else "under 0.1%" if lost < .1 else f"{lost:.1f}%")))):
            if kind == "line":
                self.line([(x, y), (x + 18, y)], t[0], 2.5)
            else:
                self.rect(x + 6, y - 5, x + 16, y + 5, t[0], 2)
            self.text(x + 24, y, t[1], 12, self.TEXT, "lm")
            x += 24 + ImageFont.load_default(12 * self.u).getlength(t[1]) / self.u + 22

    # ---- what is under the pointer
    def pick(self, fx, fy):
        """Hue of a point of the circle, given as fractions of the picture; None elsewhere."""
        x0, y0, size, ma, mb, half = self.disc
        a, b = (fx * self.W / self.u - x0) / size * 2 * half - half + ma, mb + half - (fy * self.H / self.u - y0) / size * 2 * half
        return math.degrees(math.atan2(b, a)) % 360 if abs(a - ma) <= half and abs(b - mb) <= half and math.hypot(a, b) > 3 else None

    def describe(self, fx, fy):
        x, y = fx * self.W / self.u, fy * self.H / self.u
        x0, x1, y0, y1 = self.scale
        if x0 <= x <= x1 and y0 <= y <= y1:
            L = (x - x0) / (x1 - x0) * 100
            return f"Lightness {L:.0f}" + (": darker than this paper can print" if L < self.black else "")
        x0, x1, y0, y1, wide = self.cut
        if x0 <= x <= x1 and y0 <= y <= y1:
            L, C = (y1 - y) / (y1 - y0) * 100, (x - x0) / (x1 - x0) * wide
            p = float(self.paper(L, self.hue)) if L > self.black else 0.
            return f"{hue_name(self.hue).capitalize()}, lightness {L:.0f}, vividness {C:.0f}\nThe paper reaches {p:.0f}, the file {float(self.file(L, self.hue)):.0f}"
        h = self.pick(fx, fy)
        return "" if h is None else f"{hue_name(h).capitalize()}\nClick to see it from dark to light"


# ------------------------------------------------------------------ Siril side
class Siril:
    """Thin wrapper: everything also works without Siril."""

    def __init__(self):
        self.api = None
        if s is not None:
            try:
                api = s.SirilInterface()
                if api.connect():
                    self.api = api
            except Exception as e:
                print("Siril not connected:", e)

    @property
    def loaded(self):
        return self.api is not None and self.api.is_image_loaded()

    def path(self):
        p = self.api.get_image_filename() if self.loaded else None
        return p if not p or os.path.isabs(p) else os.path.join(self.api.get_siril_wd(), p)

    def source(self):
        a = np.asarray(self.api.get_image_pixeldata())
        a = a[None] if a.ndim == 2 else a
        a = np.moveaxis(a if a.shape[0] == 3 else np.repeat(a[:1], 3, 0), 0, -1)[::-1]              # Siril images are bottom-up
        icc = self.api.get_image_iccprofile()
        a = np.ascontiguousarray(a)
        return (a, icc, 16) if a.dtype == np.uint16 else (np.nan_to_num(a.astype(np.float32)), icc, 32)

    def log(self, msg, kind=""):
        if self.api is None:
            print(msg, flush=True)
        else:
            c = {"warn": s.LogColor.SALMON, "ok": s.LogColor.GREEN, "err": s.LogColor.RED}.get(kind, s.LogColor.DEFAULT)
            self.api.log("[Astro Print] " + msg, c)

    def progress(self, msg, p):
        if self.api is not None:
            try:
                self.api.update_progress(msg, min(max(p, 0.), 1.))
            except Exception:
                pass


def stem(path):
    return os.path.splitext(os.path.basename(path or "photo"))[0]


def run_headless(a, siril, P):
    if a.image:
        src, path = read_image(a.image), a.image
    elif siril.loaded:
        src, path = siril.source(), siril.path()
    else:
        raise ValueError("No image: give a file, or open one in Siril")
    e = Engine(*src, siril.log, siril.progress)
    text, warnings = e.summary(P)
    siril.log(text)
    for w in warnings:
        siril.log(w, "warn")
    folder = a.output or os.path.dirname(os.path.abspath(path))
    if a.ranges:
        os.makedirs(folder, exist_ok=True)
        files = [free_name(os.path.join(folder, f"{stem(path)}_range_{e.params(P)['paper']}.png"))]
        Image.fromarray(RangeChart(e, P).image).save(files[0])
    elif a.test_sheet:
        files = [e.test_sheet(P, folder, stem(path), a.crop, a.test_size, a.jpeg)]
    else:
        files = e.render(P, folder, stem(path), not a.no_tiff, a.jpeg or a.no_tiff)
    for f in files:
        siril.log("Saved " + f, "ok")


# ------------------------------------------------------------------ window
def run_gui(siril, image=None, start=None, on_ready=None):
    from PyQt6 import QtCore, QtGui, QtWidgets
    Qt = QtCore.Qt

    class View(QtWidgets.QWidget):
        """Preview on a neutral background. A click goes to the real print pixels of that point and back."""
        clicked = QtCore.pyqtSignal(float, float)
        resized, hovered = QtCore.pyqtSignal(), QtCore.pyqtSignal(float, float, QtCore.QPoint)

        def __init__(self):
            super().__init__()
            self.img, self.real, self.back = None, False, "#4a4a4a"
            self.setMinimumSize(560, 400)
            self.setMouseTracking(True)

        def set_image(self, rgb, real, back="#4a4a4a"):
            a = (rgb if rgb.dtype == np.uint8 else np.clip(rgb, 0, 1) * 255 + .5).astype(np.uint8).copy(order="C")
            self.back = back
            self.img = QtGui.QImage(a.data, a.shape[1], a.shape[0], a.shape[1] * 3, QtGui.QImage.Format.Format_RGB888).copy()
            self.real = real
            self.setCursor(Qt.CursorShape.PointingHandCursor)
            self.update()

        def box(self):
            r = self.devicePixelRatioF()
            k = 1 / r if self.real else min((self.width() - 24) / self.img.width(), (self.height() - 24) / self.img.height())
            w, h = self.img.width() * k, self.img.height() * k
            return QtCore.QRectF((self.width() - w) / 2, (self.height() - h) / 2, w, h)

        def paintEvent(self, ev):
            p = QtGui.QPainter(self)
            p.fillRect(self.rect(), QtGui.QColor(self.back))
            if self.img is None:
                p.setPen(QtGui.QColor("#d0d0d0"))
                p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "Choose a finished photo (TIFF, PNG, FITS, JPEG) or drop it here")
                return
            p.setRenderHint(QtGui.QPainter.RenderHint.SmoothPixmapTransform, not self.real)
            p.drawImage(self.box(), self.img)

        def where(self, ev):
            b, q = self.box(), ev.position()
            return ((q.x() - b.x()) / b.width(), (q.y() - b.y()) / b.height()) if b.contains(q) else None

        def mousePressEvent(self, ev):
            if self.img is not None and (q := self.where(ev)):
                self.clicked.emit(*q)

        def mouseMoveEvent(self, ev):
            if self.img is not None and (q := self.where(ev)):
                self.hovered.emit(*q, ev.globalPosition().toPoint())

        def resizeEvent(self, ev):
            self.resized.emit()

    class Job(QtCore.QThread):
        done, failed, note = QtCore.pyqtSignal(object), QtCore.pyqtSignal(str), QtCore.pyqtSignal(str)

        def __init__(self, fn):
            super().__init__()
            self.fn = fn

        def run(self):
            try:
                self.done.emit(self.fn(self.note.emit))
            except MemoryError:
                self.failed.emit("Not enough memory: close other programs and try again")
            except Exception as e:
                self.failed.emit(str(e) or type(e).__name__)

    class Window(QtWidgets.QWidget):
        def __init__(self):
            super().__init__()
            self.setWindowTitle(f"Astro Print {VERSION}")
            self.setAcceptDrops(True)
            free = QtGui.QGuiApplication.primaryScreen().availableGeometry()
            self.resize(min(1280, free.width()), min(820, free.height() - 40))        # small laptop screens, title bar included
            self.engine, self.job, self.from_siril, self.point, self.quiet = None, None, False, None, True
            self.chart, self.hue = None, None
            self.setStyleSheet("""
                QWidget{background:#1b1d22;color:#e4e6ea;font-size:13px}
                QLineEdit,QComboBox,QDoubleSpinBox{background:#101114;border:1px solid #3a3e47;border-radius:4px;padding:4px}
                QPushButton{background:#2d3139;border:1px solid #444955;border-radius:5px;padding:7px 10px}
                QPushButton:hover{background:#383d47} QPushButton:disabled{color:#6d727c;background:#23262c}
                QPushButton:checked{background:#ffbe5a;color:#15161a}
                QPushButton#main{background:#c98a2e;color:#15161a;font-weight:600;border:none} QPushButton#main:hover{background:#dc9b3d}
                QPushButton#main:disabled{background:#5a482b;color:#15161a}
                QLabel#h{color:#ffbe5a;font-weight:600;padding-top:8px} QScrollArea{border:none}
                QScrollBar:vertical{background:#1b1d22;width:8px;margin:0} QScrollBar::handle:vertical{background:#444955;border-radius:4px;min-height:30px}
                QScrollBar::add-line,QScrollBar::sub-line,QScrollBar::add-page,QScrollBar::sub-page{height:0;background:none}
                QCheckBox::indicator{width:14px;height:14px;border:1px solid #6d727c;border-radius:3px;background:#101114}
                QCheckBox::indicator:checked{background:#ffbe5a} QAbstractItemView::item:disabled{color:#ffbe5a}
                QAbstractItemView::item{padding:3px} QAbstractItemView::item:selected{background:#383d47}
                QSlider::groove:horizontal{height:4px;background:#3a3e47;border-radius:2px}
                QSlider::handle:horizontal{width:14px;margin:-6px 0;border-radius:7px;background:#ffbe5a}""")
            root = QtWidgets.QHBoxLayout(self)
            side = QtWidgets.QVBoxLayout()
            panel = QtWidgets.QWidget()
            L = QtWidgets.QVBoxLayout(panel)
            L.setContentsMargins(0, 0, 10, 0)
            L.setSpacing(5)
            scroll = QtWidgets.QScrollArea()
            scroll.setWidget(panel)
            scroll.setWidgetResizable(True)
            scroll.setFixedWidth(360)
            scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            side.addWidget(scroll, 1)
            self.w = {}

            def head(t):
                q = QtWidgets.QLabel(t)
                q.setObjectName("h")
                L.addWidget(q)

            def row(label, *widgets, tip=""):
                h = QtWidgets.QHBoxLayout()
                q = QtWidgets.QLabel(label)
                q.setToolTip(tip)
                h.addWidget(q)
                for x in widgets:
                    x.setToolTip(tip)
                    h.addWidget(x, 1)
                L.addLayout(h)

            def combo(key, label, items, tip="", editable=False):
                c = QtWidgets.QComboBox()
                for value, text in items:
                    c.addItem(text, value)
                    if value is None:                       # a heading
                        c.model().item(c.count() - 1).setEnabled(False)
                c.setEditable(editable)
                c.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
                c.setMinimumContentsLength(10)
                (c.currentTextChanged if editable else c.currentIndexChanged).connect(self.later)
                self.w[key] = c
                row(label, c, tip=tip)
                return c

            def slider(key, label, lo, hi, tip=""):
                h = QtWidgets.QHBoxLayout()
                num = QtWidgets.QLabel()
                q = QtWidgets.QSlider(Qt.Orientation.Horizontal)
                q.setRange(lo, hi)
                q.valueChanged.connect(lambda v: (num.setText(str(v)), self.later()))
                q.setValue(max(lo, DEFAULTS[key]))
                num.setText(str(q.value()))
                name = QtWidgets.QLabel(label)
                name.setToolTip(tip); q.setToolTip(tip)
                h.addWidget(name); h.addStretch(1); h.addWidget(num)
                L.addLayout(h); L.addWidget(q)
                self.w[key] = q

            def number(key, label, lo, hi, step, digits, unit, special="", tip=""):
                q = QtWidgets.QDoubleSpinBox()
                q.setRange(lo, hi); q.setSingleStep(step); q.setDecimals(digits); q.setSuffix(unit)
                q.setSpecialValueText(special)
                q.valueChanged.connect(self.later)
                self.w[key] = q
                row(label, q, tip=tip)

            head("Photo")
            self.file = QtWidgets.QLineEdit()
            self.file.setReadOnly(True)
            self.file.setPlaceholderText("Finished, stretched photo")
            b = QtWidgets.QPushButton("Browse")
            b.clicked.connect(self.browse)
            h = QtWidgets.QHBoxLayout()
            h.addWidget(self.file, 1); h.addWidget(b)
            L.addLayout(h)
            head("Print")
            items, group = [], None
            for k, v in PAPERS.items():
                items += [(None, v["group"].upper())] * (v["group"] != group) + [(k, v["label"])]
                group = v["group"]
            c = combo("paper", "Paper", items, "Sets how black the paper can get and which colours it can hold. If you do not know, leave the general one")
            c.setMaxVisibleItems(24)
            c.setItemDelegate(QtWidgets.QStyledItemDelegate(c))         # lets the style sheet colour the headings
            c.view().setMinimumWidth(330)
            c.currentIndexChanged.connect(self.paper_changed)
            combo("size", "Size (cm)", [("auto", "Automatic")] + [(x, x) for x in SIZES] + [(x, x) for x in NAMED], "Automatic: the largest common size with 300 real pixels per inch. You can also type 45x60, or 45 for the long side", True)
            combo("fit", "Paper shape", [("keep", "Same as the photo"), ("border", "Fill with a border"), ("crop", "Crop to fill")])
            combo("light", "Where it hangs", [(k, v[0]) for k, v in LIGHTS.items()], "The dimmer the light, the more the shadows need to come up")
            combo("ppi", "Resolution", [(300, "300 ppi (labs, Canon)"), (360, "360 ppi (Epson)"), (600, "600 ppi"), (720, "720 ppi"), (0, "Original pixels")])
            head("Fine tuning")
            slider("brightness", "Brightness", 60, 150)
            slider("shadows", "Shadow lift", 0, 200, "How much of the computed correction is applied. 0 = tones as on the monitor")
            slider("sky", "Sky darkness", 0, 200, "Up to 100: keeps the sky down while the nebula comes up. Above 100: pulls the sky towards black")
            slider("contrast", "Contrast", 0, 200)
            slider("colour", "Colour intensity", 0, 200)
            slider("colour_noise", "Colour noise reduction", 0, 100, "Smooths coloured speckle, which becomes visible when shadows come up")
            slider("stars", "Star brightness", 0, 200, "Small stars only")
            slider("sharpness", "Print sharpening", 0, 200, "Compensates for the softness of the print. Judge it on paper: on the monitor it looks stronger")
            b = QtWidgets.QPushButton("Reset to automatic values")
            b.clicked.connect(self.reset)
            L.addWidget(b)
            head("Advanced")
            combo("space", "Colour space", list(SPACES.items()), "Embedded in the file. sRGB unless the lab asks for Adobe RGB")
            self.profile = QtWidgets.QLineEdit()
            self.profile.setPlaceholderText("none")
            self.profile.setReadOnly(True)
            b, c = QtWidgets.QPushButton("Browse"), QtWidgets.QPushButton("✕")
            b.clicked.connect(self.browse_profile)
            c.clicked.connect(lambda: self.set_profile(""))
            c.setFixedWidth(34)
            L.addWidget(QtWidgets.QLabel("ICC profile of the paper"))
            h = QtWidgets.QHBoxLayout()
            h.addWidget(self.profile, 1); h.addWidget(b); h.addWidget(c)
            L.addLayout(h)
            slider("floor", "First visible step", 0, 30, "From the test sheet: the first box you can tell from black")
            number("dmax", "Paper density (Dmax)", 1., 3., .05, 2, "", tip="From the data sheet of the paper. Ignored when an ICC profile is set")
            number("screen", "Monitor brightness", 60, 400, 10, 0, " cd/m²", tip="Of the monitor on which the photo was finished. Laptops at full brightness reach 300 and more")
            number("distance", "Viewing distance", 0, 500, 10, 0, " cm", "automatic", "Used for the width of the sharpening")
            combo("border", "Border colour", [("black", "Black"), ("white", "White")])
            number("margin", "Border width", 0, 20, .5, 1, " cm", tip="Minimum width, with 'Fill with a border'")
            self.w["glass"] = QtWidgets.QCheckBox("Framed behind ordinary glass")
            self.w["glass"].toggled.connect(self.later)
            L.addWidget(self.w["glass"])
            L.addStretch(1)
            self.jpeg = QtWidgets.QCheckBox("Also save a JPEG (quality 100)")
            self.sheet = QtWidgets.QPushButton("Save a test sheet")
            self.sheet.setToolTip("20 x 30 cm with real-size strips at different settings: print it before the big one")
            self.sheet.clicked.connect(lambda: self.export(True))
            self.save = QtWidgets.QPushButton("Save the file for printing")
            self.save.setObjectName("main")
            self.save.clicked.connect(lambda: self.export(False))
            for x in (self.jpeg, self.sheet, self.save):
                side.addWidget(x)
            root.addLayout(side)

            right, bar = QtWidgets.QVBoxLayout(), QtWidgets.QHBoxLayout()
            self.modes = QtWidgets.QButtonGroup(self)
            for i, (mode, text, tip) in enumerate((("screen", "On the monitor", "The photo as it is"), ("plain", "Printed as it is", "Simulated print of the untouched photo"),
                                                   ("prepared", "Printed after preparation", "Simulated print of the prepared file"),
                                                   ("range", "Photo and paper range", "Where the tones and the colours of the photo fall inside the file and inside the paper"))):
                b = QtWidgets.QPushButton(text)
                b.setCheckable(True); b.setProperty("mode", mode); b.setToolTip(tip); b.setChecked(mode == "prepared")
                self.modes.addButton(b, i)
                bar.addWidget(b)
            self.modes.idToggled.connect(lambda i, on: on and self.later())
            bar.addStretch(1)
            self.hint = QtWidgets.QLabel("Click the photo to see the real print pixels")
            bar.addWidget(self.hint)
            right.addLayout(bar)
            self.view = View()
            self.view.clicked.connect(self.zoom)
            self.view.resized.connect(lambda: (self.point or self.mode() == "range") and self.later())
            self.view.hovered.connect(self.explain)
            right.addWidget(self.view, 1)
            self.msg = QtWidgets.QLabel("")
            self.msg.setWordWrap(True)
            self.msg.setTextFormat(Qt.TextFormat.PlainText)
            right.addWidget(self.msg)
            root.addLayout(right, 1)
            self.timer = QtCore.QTimer(self, singleShot=True, interval=100, timeout=self.draw)
            self.set_params({**DEFAULTS, **(start or {})})
            self.quiet = False
            self.buttons()
            if image:
                self.load(image)
            elif siril.loaded:
                self.load(None)

        # ---- settings
        def set_params(self, P):
            self.quiet = True
            for k, v in P.items():
                q = self.w.get(k)
                if k == "profile":
                    self.profile.setText(v)
                elif isinstance(q, QtWidgets.QComboBox):
                    i = q.findData(v)
                    q.setCurrentIndex(i) if i >= 0 else q.setEditText(str(v))
                elif isinstance(q, QtWidgets.QCheckBox):
                    q.setChecked(bool(v))
                elif k == "floor":
                    q.setValue(int(v) if v >= 0 else PAPERS[P["paper"]]["floor"])
                elif k == "dmax":
                    q.setValue(v or PAPERS[P["paper"]]["dmax"])
                else:
                    q.setValue(v if isinstance(q, QtWidgets.QDoubleSpinBox) else int(v))
            self.w["dmax"].setEnabled(not self.profile.text())
            self.quiet = False
            self.later()

        def params(self):
            P = {"profile": self.profile.text()}
            for k, q in self.w.items():
                if isinstance(q, QtWidgets.QComboBox):
                    i = q.findText(q.currentText())
                    P[k] = q.itemData(i) if i >= 0 else q.currentText()
                else:
                    P[k] = q.isChecked() if isinstance(q, QtWidgets.QCheckBox) else q.value()
            if P["profile"] or abs(P["dmax"] - PAPERS[P["paper"]]["dmax"]) < .001:
                P["dmax"] = 0.
            return P

        def paper_changed(self):
            if not self.quiet:
                p = PAPERS[self.w["paper"].currentData()]
                self.w["floor"].setValue(p["floor"])
                self.w["dmax"].setValue(p["dmax"])

        def reset(self):
            keep = ("brightness", "shadows", "sky", "contrast", "colour", "colour_noise", "stars", "sharpness")
            self.set_params({k: DEFAULTS[k] for k in keep})

        # ---- files
        def dragEnterEvent(self, ev):
            if ev.mimeData().hasUrls():
                ev.acceptProposedAction()

        def dropEvent(self, ev):
            self.load(ev.mimeData().urls()[0].toLocalFile())

        def browse(self):
            p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Choose the photo", os.path.dirname(self.file.text()), "Photos (*.tif *.tiff *.png *.fit *.fits *.fts *.jpg *.jpeg)")
            if p:
                self.load(p)

        def browse_profile(self):
            p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Choose the ICC profile", os.path.dirname(self.profile.text()), "ICC profiles (*.icc *.icm)")
            if p:
                self.set_profile(p)

        def set_profile(self, p):
            if p and self.engine is not None:
                try:
                    PrinterProfile(p, self.engine.space or Space("srgb"))
                except Exception as e:
                    return self.say("Error: " + (str(e) or type(e).__name__), True)
            self.profile.setText(p)
            self.w["dmax"].setEnabled(not p)
            self.later()

        def load(self, path):
            """A file, or the image open in Siril when path is None."""
            P = self.params()

            def work(note):
                note("Reading the photo…")
                e = Engine(*(read_image(path) if path else siril.source()), siril.log)
                e.params(P)
                return e

            def ok(e):
                self.engine, self.point, self.hue, self.from_siril = e, None, None, path is None
                self.file.setText(path or siril.path() or "Image open in Siril")
                self.draw()
                if on_ready:
                    on_ready(self)
            self.start(work, ok)

        # ---- work
        def buttons(self):
            on = self.job is None and self.engine is not None
            self.save.setEnabled(on); self.sheet.setEnabled(on)

        def say(self, text, warn=False):
            self.msg.setStyleSheet("color:#ffb38a" if warn else "")
            self.msg.setText(text)

        def start(self, fn, then):
            if self.job is not None:
                return False
            self.job = Job(fn)
            self.job.note.connect(self.say)

            def end(call):
                def f(x):
                    self.job.wait()
                    self.job = None
                    call(x)
                    self.buttons()
                return f
            self.job.done.connect(end(then))
            self.job.failed.connect(end(lambda m: self.say("Error: " + m, True)))
            self.buttons()
            self.job.start()
            return True

        def later(self, *_):
            if not self.quiet:
                self.timer.start()

        def mode(self):
            return self.modes.checkedButton().property("mode")

        def explain(self, x, y, at):
            text = self.chart.describe(x, y) if self.chart and self.mode() == "range" else ""
            QtWidgets.QToolTip.showText(at, text, self.view) if text else QtWidgets.QToolTip.hideText()

        def zoom(self, x, y):
            if self.mode() == "range":
                h = self.chart.pick(x, y) if self.chart else None
                if h is not None:
                    self.hue = h
                    self.draw()
                return
            self.point = None if self.point else (x, y)
            self.draw()

        def draw(self):
            if self.engine is None:
                return
            if self.job is not None:
                return self.timer.start()
            try:
                P, r = self.params(), self.view.devicePixelRatioF()
                if self.mode() == "range":
                    w = int(min(self.view.width(), self.view.height() * 860 / 620) * r)
                    self.chart = RangeChart(self.engine, P, w, round(w * 620 / 860), self.hue, live=True)
                    self.view.set_image(self.chart.image, True, "#1b1d22")
                elif self.point:
                    x, y = self.point
                    g = self.engine.layout(self.engine.params(P))
                    x, y = (x * g["W"] - g["x"]) / g["w"], (y * g["H"] - g["y"]) / g["h"]
                    self.view.set_image(self.engine.close_up(P, x, y, int((self.view.width() - 24) * r), int((self.view.height() - 24) * r), self.mode()), True)
                else:
                    self.view.set_image(self.engine.preview(P, self.mode()), False)
                self.hint.setText("Point at the charts to read them" if self.mode() == "range" else "Real print pixels. Click to go back" if self.point else "Click the photo to see the real print pixels")
                text, warnings = self.engine.summary(P)
                self.say("\n".join([text] + warnings), bool(warnings))
            except Exception as e:
                self.say("Error: " + (str(e) or type(e).__name__), True)

        def export(self, sheet):
            path, P, e, jpeg = self.file.text(), self.params(), self.engine, self.jpeg.isChecked()
            folder = QtWidgets.QFileDialog.getExistingDirectory(self, "Where to save", os.path.dirname(path))
            if not folder:
                return
            point = self.point

            def work(note):
                e.progress = lambda m, p: (note(f"{m}… {min(p, 1) * 100:.0f}%"), siril.progress(m, p))
                return [e.test_sheet(P, folder, stem(path), point, jpeg=jpeg)] if sheet else e.render(P, folder, stem(path), True, jpeg)
            self.start(work, lambda files: self.say("Saved: " + ", ".join(os.path.basename(x) for x in files)))

        def closeEvent(self, ev):
            if self.job is not None:
                self.job.wait()
            ev.accept()

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    win = Window()
    win.show()
    app.exec()


def main():
    p = argparse.ArgumentParser(description="Astro Print: prepares a finished astrophoto for photographic paper")
    p.add_argument("image", nargs="?", help="finished photo: TIFF, PNG, FITS or JPEG (default: the image open in Siril)")
    p.add_argument("--auto", action="store_true", help="save the file without opening the window")
    p.add_argument("--output", help="folder for the results (default: next to the photo)")
    p.add_argument("--paper", choices=PAPERS, metavar="PAPER", help="kind or brand of paper, see --list-papers (default: general)")
    p.add_argument("--list-papers", action="store_true", help="list the papers and stop")
    p.add_argument("--ranges", action="store_true", help="save the chart of tones and colours inside file and paper, instead of the final file")
    p.add_argument("--light", choices=LIGHTS, help="where the print will hang")
    p.add_argument("--size", help="30x45, A3, or 45 for the long side, in cm (default: automatic)")
    p.add_argument("--fit", choices=("keep", "border", "crop"))
    p.add_argument("--ppi", type=float, help="300, 360... or 0 for the original pixels")
    p.add_argument("--space", choices=SPACES)
    p.add_argument("--profile", help="ICC profile of the printer and paper")
    p.add_argument("--jpeg", action="store_true", help="also save a JPEG (test sheet: JPEG instead of TIFF)")
    p.add_argument("--no-tiff", action="store_true", help="save the JPEG only")
    p.add_argument("--test-sheet", action="store_true", help="save a test sheet instead of the final file")
    p.add_argument("--test-size", default="20x30", help="paper of the test sheet (default: 20x30)")
    p.add_argument("--crop", type=float, nargs=2, metavar=("X", "Y"), help="centre of the test strips, as fractions of the image")
    p.add_argument("--params", default="{}", help='any other setting as JSON, e.g. {"brightness":110,"sky":130}')
    p.add_argument("--version", action="version", version=VERSION)
    a = p.parse_args()
    if a.list_papers:
        for k, v in PAPERS.items():
            print(f"{k:29s}{v['label']}")
        return
    siril = Siril()
    try:
        P = json.loads(a.params)
        P.update({k: getattr(a, k) for k in ("paper", "light", "size", "fit", "ppi", "space", "profile") if getattr(a, k) is not None})
        bad = [k for k in P if k not in DEFAULTS]
        if bad:
            raise ValueError(f"Unknown setting '{bad[0]}'. Available: " + ", ".join(DEFAULTS))
        if a.auto or a.test_sheet or a.ranges or (siril.api is not None and siril.api.is_headless()):
            run_headless(a, siril, P)
        else:
            run_gui(siril, a.image, P)
    except Exception as e:
        siril.log("Error: " + (str(e) or type(e).__name__), "err")
        sys.exit(1)


if __name__ == "__main__":
    main()
