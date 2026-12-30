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
  5. writes a 16-bit TIFF (or a dithered JPEG) at the exact size, and a test sheet.

HOW TO USE IT
  Standalone:   python Astro_Print.py photo.tif          (opens the window)
                python Astro_Print.py photo.tif --auto   (no window)
                uv run Astro_Print.py photo.tif          (installs what it needs by itself)
  In Siril:     open the finished, stretched image, then Scripts > Astro_Print.

The reasons behind every number are in docs/RESEARCH.md. No data is sent over the network.
"""
import argparse
import importlib.util
import json
import math
import os
import struct
import sys
from concurrent.futures import ThreadPoolExecutor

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

VERSION = "1.0"
Image.MAX_IMAGE_PIXELS = None

# Dmax: maximum density of the paper. floor: first value (0-255) that prints lighter than black. See docs/RESEARCH.md
PAPERS = {
    "glossy": dict(label="Lab photo paper, glossy", dmax=2.25, floor=0, sharp=1.0),
    "luster": dict(label="Lab photo paper, luster / satin", dmax=2.2, floor=0, sharp=1.0),
    "metallic": dict(label="Lab photo paper, metallic / pearl", dmax=2.3, floor=0, sharp=1.0),
    "baryta": dict(label="Inkjet, glossy or baryta", dmax=2.4, floor=0, sharp=1.0),
    "matte": dict(label="Inkjet, matte or cotton", dmax=1.65, floor=8, sharp=1.15),
}
LIGHTS = {"museum": ("Museum, dim (50 lux)", 50), "home": ("Home, evening (150 lux)", 150),
          "bright": ("Bright room or picture light (300 lux)", 300), "iso": ("Print viewing standard (500 lux)", 500)}
SIZES = ["10x15", "13x18", "15x20", "20x30", "30x40", "30x45", "40x60", "50x70", "50x75", "60x90", "70x100"]
NAMED = {"A5": (14.8, 21.), "A4": (21., 29.7), "A3": (29.7, 42.), "A3+": (32.9, 48.3), "A2": (42., 59.4), "A1": (59.4, 84.1)}
SPACES = {"srgb": "sRGB", "adobe": "Adobe RGB (1998)"}

DEFAULTS = dict(
    paper="luster", light="home", screen=120, dmax=0.0, floor=-1, glass=False,       # dmax 0 and floor -1: from the paper
    size="auto", fit="keep", border="black", margin=0.0, ppi=300, space="srgb", profile="", distance=0,
    brightness=100, shadows=100, sky=100, contrast=100, colour=100, colour_noise=50, stars=100, sharpness=100)

PAPER_WHITE = .89       # reflectance of the reference print medium (ICC.1)
PRINT_FLARE = .0075     # viewing flare of the reference print environment (ICC.1, 6.3.3)
GLASS_FLARE = .01       # extra veil of ordinary picture glass (assumption)
SCREEN_FLARE = .0025    # black of a monitor in a dim room, 400 times darker than white (assumption)
D50 = np.array([.9642, 1., .8249])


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


class PrinterProfile:
    """What a printer / paper ICC profile says about black and about reproducible colours."""

    def __init__(self, path, space):
        with open(path, "rb") as f:
            self.icc = f.read()
        kind = self.icc[16:20]
        if self.icc[36:40] != b"acsp" or kind not in (b"RGB ", b"CMYK"):
            raise ValueError(f"{os.path.basename(path)}: an RGB or CMYK printer profile is required")
        self.kind, self.space = kind.strip().decode().lower(), space
        self.lab_icc = ImageCms.ImageCmsProfile(ImageCms.createProfile("LAB")).tobytes()
        black = self.print_lab(np.zeros((1, 1, 3), np.float32))[0, 0, 0]
        self.black = float(np.clip(((black + 16) / 116) ** 3 if black > 8 else black / 903.3, 0, .2))
        self.table = self._gamut()

    def print_lab(self, encoded):
        dev = cms(encoded, self.space.icc, self.icc, "rgb", self.kind, bpc=True)
        return cms(dev, self.icc, self.lab_icc, self.kind, "lab")

    def on_screen(self, encoded, screen):
        """Colours of the print, paper black included, relative to paper white."""
        return cms(self.print_lab(encoded), self.lab_icc, screen.icc, "lab", "rgb")

    def _gamut(self, n=33):
        """For a grid of colours: chroma divided by the largest chroma the paper can hold."""
        g = np.linspace(0, 1, n, dtype=np.float32)
        rgb = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(1, -1, 3)
        to_lab = lambda a: cms(a, self.space.icc, self.lab_icc, "rgb", "lab")
        lab, x = to_lab(rgb), self.space.dec(rgb)
        Y = (x @ self.space.lum)[..., None]

        def largest(colour, top):
            """Largest saturation factor that survives the trip to the paper and back."""
            lo, hi = np.zeros(lab.shape[1], np.float32), np.full(lab.shape[1], top, np.float32)
            for _ in range(9):
                k = (lo + hi) / 2
                want = colour(k[None, :, None])
                got = cms(cms(want, self.lab_icc, self.icc, "lab", self.kind), self.icc, self.lab_icc, self.kind, "lab")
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
            x = black + (1 - black) * x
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
        if self.profile:
            r = self.profile.load(self.space.enc(self.tone(self.small, P, c)))
            out["out_of_gamut"] = round(float((r > 1).mean()) * 100, 1)
        return out

    def summary(self, P=None):
        r = self.report(P)
        t = (f"{r['size_cm'][0]:g} x {r['size_cm'][1]:g} cm, {r['pixels'][0]} x {r['pixels'][1]} px at {r['ppi']:g} ppi (the photo has {r['source_ppi']}). "
             f"Sky: L* {r['sky_screen']:g} on screen, {r['sky_paper']:g} on paper, where black is {r['paper_black']:g}. "
             f"Shadows lost in the black of the paper: {r['lost_before']:g}% unprepared, {r['lost_after']:g}% prepared.")
        if r["out_of_gamut"] is not None:
            t += f" Colours the paper cannot hold: {r['out_of_gamut']:g}% (compressed)."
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
    if a.test_sheet:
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
        resized = QtCore.pyqtSignal()

        def __init__(self):
            super().__init__()
            self.img, self.real = None, False
            self.setMinimumSize(560, 400)

        def set_image(self, rgb, real):
            a = (np.clip(rgb, 0, 1) * 255 + .5).astype(np.uint8).copy(order="C")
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
            p.fillRect(self.rect(), QtGui.QColor("#4a4a4a"))
            if self.img is None:
                p.setPen(QtGui.QColor("#d0d0d0"))
                p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "Choose a finished photo (TIFF, PNG, FITS, JPEG) or drop it here")
                return
            p.setRenderHint(QtGui.QPainter.RenderHint.SmoothPixmapTransform, not self.real)
            p.drawImage(self.box(), self.img)

        def mousePressEvent(self, ev):
            if self.img is not None:
                b, q = self.box(), ev.position()
                if b.contains(q):
                    self.clicked.emit((q.x() - b.x()) / b.width(), (q.y() - b.y()) / b.height())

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
            self.resize(1280, 820)
            self.engine, self.job, self.from_siril, self.point, self.quiet = None, None, False, None, True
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
                QCheckBox::indicator:checked{background:#ffbe5a}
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
            combo("paper", "Paper", [(k, v["label"]) for k, v in PAPERS.items()], "Sets how black the paper can get").currentIndexChanged.connect(self.paper_changed)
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
            number("dmax", "Paper density (Dmax)", 1.2, 3., .05, 2, "", tip="From the data sheet of the paper. Ignored when an ICC profile is set")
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
                                                   ("prepared", "Printed after preparation", "Simulated print of the prepared file"))):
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
            self.view.resized.connect(lambda: self.point and self.later())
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
                self.engine, self.point, self.from_siril = e, None, path is None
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

        def zoom(self, x, y):
            self.point = None if self.point else (x, y)
            self.draw()

        def draw(self):
            if self.engine is None:
                return
            if self.job is not None:
                return self.timer.start()
            try:
                P = self.params()
                if self.point:
                    r = self.view.devicePixelRatioF()
                    x, y = self.point
                    g = self.engine.layout(self.engine.params(P))
                    x, y = (x * g["W"] - g["x"]) / g["w"], (y * g["H"] - g["y"]) / g["h"]
                    self.view.set_image(self.engine.close_up(P, x, y, int((self.view.width() - 24) * r), int((self.view.height() - 24) * r), self.mode()), True)
                else:
                    self.view.set_image(self.engine.preview(P, self.mode()), False)
                self.hint.setText("Real print pixels. Click to go back" if self.point else "Click the photo to see the real print pixels")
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
    p.add_argument("--paper", choices=PAPERS)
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
    siril = Siril()
    try:
        P = json.loads(a.params)
        P.update({k: getattr(a, k) for k in ("paper", "light", "size", "fit", "ppi", "space", "profile") if getattr(a, k) is not None})
        bad = [k for k in P if k not in DEFAULTS]
        if bad:
            raise ValueError(f"Unknown setting '{bad[0]}'. Available: " + ", ".join(DEFAULTS))
        if a.auto or a.test_sheet or (siril.api is not None and siril.api.is_headless()):
            run_headless(a, siril, P)
        else:
            run_gui(siril, a.image, P)
    except Exception as e:
        siril.log("Error: " + (str(e) or type(e).__name__), "err")
        sys.exit(1)


if __name__ == "__main__":
    main()
