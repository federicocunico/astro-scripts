# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "PyQt6", "pillow", "tifffile", "imagecodecs"]
# ///
"""
Auto Stretch - from a linear stack to a finished astrophoto (standalone, or Python script for Siril 1.4+)

WHAT IT DOES
  1. recognises the piece of sky by itself, with a star catalogue contained in this file;
  2. balances the colours on the stars it recognised (no internet, no plate solving to do first);
  3. measures the sky gradient below the nebulae and removes it, glow of the horizon included;
  4. separates the stars (StarNet if it is installed, otherwise a simpler built-in way);
  5. reduces the noise, stretches, and brings out clouds, colours and bright cores;
  6. stretches the stars separately and puts them back.
  Every value is computed from the picture. The sliders change the result around it.

WHAT IT NEEDS
  Only the linear stack: colour, 3 channels, not stretched, better with flats and before any background extraction.
  Everything else is optional: target, focal length, a starless version.

WITHOUT A WINDOW
  python Auto_Stretch.py stack.fit --auto --output folder
  uv run Auto_Stretch.py stack.fit --auto --target "Orion" --layers --png --jpeg
  in Siril, after "load stack":   pyscript Auto_Stretch.py --auto

No data is sent over the network.
"""
import argparse
import atexit
import base64
import hashlib
import importlib.util
import io
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import zlib
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations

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

import numpy as np
import tifffile
from PIL import Image
from scipy import ndimage as ndi
from scipy.interpolate import BSpline
from scipy.spatial import cKDTree

VERSION = "1.3"
LUM = np.array([.3, .4, .3], np.float32)
SUN = .65                                   # B-V of a star like the Sun: it is white in the finished picture
SLOPES = (.27, -.30)                        # how R/G and B/G of a camera change with B-V, used when there are few stars
# colour of the Milky Way every 30 degrees of galactic longitude, from the centre of the Galaxy: R/G and B/G of all its stars together,
# seen by a camera balanced on the Sun. Computed from the Gaia DR3 flux maps, band minus the sky on its sides.
BAND = ((1.27, 1.34, 1.22, 1.16, 1.17, 1.27, 1.10, 1.07, 1.07, 1.12, 1.15, 1.25), (.77, .71, .80, .84, .84, .75, .90, .93, .93, .89, .85, .77))

DEFAULTS = dict(darkness=100, clouds=100, contrast=100, cores=100, colour=100, green=100, noise=100, stars=100, faint_stars=100, temperature=0, tint=0)

# what changes with the kind of subject, as factors on the automatic values
KINDS = {
    "nebula": ("Nebula", {}),
    "oxygen": ("Nebula with blue-green oxygen", dict(green=.2)),
    "dust": ("Dust and reflection nebula", dict(clouds=1.35, colour=.85)),
    "galaxy": ("Galaxy", dict(clouds=.8)),
    "cluster": ("Star cluster", dict(stars=1.1, faint_stars=.6)),
    "wide": ("Wide field, Milky Way", dict(clouds=1.1, faint_stars=1.3)),
    "comet": ("Comet", dict(green=0.)),
}
# name, other names, right ascension and declination in degrees, kind
TARGETS = [r.split("|") for r in """
Orion|Orion belt, M42 and Horsehead, Barnard's Loop|84.0|-2.5|nebula
Orion Nebula|M42, M43, NGC 1976, Running Man|83.8|-5.4|nebula
Horsehead and Flame|IC 434, B33, NGC 2024|85.3|-2.3|nebula
M78|NGC 2068|86.7|0.1|dust
Witch Head|IC 2118|76.7|-7.2|dust
Rosette|NGC 2237, NGC 2244, Caldwell 49|97.9|5.0|nebula
Cone Nebula|NGC 2264, Christmas Tree|100.2|9.9|nebula
Lambda Orionis|Angelfish, Sh2-264|83.8|9.9|nebula
Seagull|IC 2177|106.2|-10.6|nebula
California|NGC 1499|60.2|36.4|nebula
Pleiades|M45|56.8|24.1|dust
Taurus dark clouds|Taurus molecular cloud|68.0|26.0|dust
Hyades|Caldwell 41, Mel 25|66.8|15.9|cluster
Crab|M1, NGC 1952|83.6|22.0|nebula
Flaming Star|IC 405, IC 410, Auriga|79.5|34.0|nebula
Jellyfish|IC 443, Sh2-248|94.3|22.6|nebula
Heart|IC 1805|38.2|61.5|nebula
Soul|IC 1848|43.0|60.4|nebula
Heart and Soul|IC 1805 and IC 1848|40.5|61.0|nebula
Double Cluster|NGC 869, NGC 884, h and chi Persei|34.9|57.1|cluster
Pacman|NGC 281|13.2|56.6|nebula
Cassiopeia|Gamma Cas, IC 59|14.2|60.7|wide
Andromeda|M31, NGC 224|10.7|41.3|galaxy
Triangulum|M33, NGC 598|23.5|30.7|galaxy
Bode and Cigar|M81, M82|148.9|69.4|galaxy
Whirlpool|M51, NGC 5194|202.5|47.2|galaxy
Pinwheel|M101, NGC 5457|210.8|54.3|galaxy
Leo Triplet|M65, M66, NGC 3628|170.0|13.2|galaxy
Virgo Cluster|Markarian's Chain, M84, M86, M87|187.0|13.0|galaxy
Needle|NGC 4565|189.1|26.0|galaxy
Sombrero|M104|190.0|-11.6|galaxy
Sculptor Galaxy|NGC 253|11.9|-25.3|galaxy
Centaurus A|NGC 5128|201.4|-43.0|galaxy
Hercules Cluster|M13, NGC 6205|250.4|36.5|cluster
Omega Centauri|NGC 5139|201.7|-47.5|cluster
Large Magellanic Cloud|LMC, Tarantula|80.9|-69.0|galaxy
Small Magellanic Cloud|SMC, 47 Tucanae|13.2|-72.8|galaxy
Eta Carinae|Carina Nebula, NGC 3372|161.3|-59.7|nebula
Southern Cross|Coalsack, Crux|188.0|-61.5|wide
Rho Ophiuchi|Antares, IC 4604, IC 4592|246.5|-24.5|dust
Blue Horsehead|IC 4592|243.0|-19.5|dust
Lagoon and Trifid|M8, M20, NGC 6523|271.0|-23.8|nebula
Eagle|M16, NGC 6611|274.7|-13.8|nebula
Omega Nebula|M17, Swan, NGC 6618|275.2|-16.2|nebula
Eagle and Omega|M16 and M17|275.0|-15.0|nebula
Milky Way core|Galactic centre, Sagittarius|266.4|-29.0|wide
Scutum Star Cloud|M11, Wild Duck|281.0|-7.5|wide
Dumbbell|M27, NGC 6853|299.9|22.7|oxygen
Ring|M57, NGC 6720|283.4|33.0|oxygen
Coathanger|Collinder 399|291.4|20.1|cluster
North America and Pelican|NGC 7000, IC 5070|314.0|44.3|nebula
Gamma Cygni|Sadr, IC 1318, Butterfly|305.6|40.3|nebula
Crescent|NGC 6888|303.0|38.4|oxygen
Veil|NGC 6960, NGC 6992, Cygnus Loop|312.8|30.7|oxygen
Cygnus|Deneb, Cygnus Milky Way|309.0|42.0|wide
Cocoon|IC 5146|328.4|47.3|nebula
Elephant's Trunk|IC 1396|324.7|57.5|nebula
Wizard|NGC 7380|341.8|58.1|nebula
Cave|Sh2-155, Caldwell 9|344.2|62.5|nebula
Bubble|NGC 7635, M52|350.2|61.2|nebula
Iris|NGC 7023, Caldwell 4|315.4|68.2|dust
Dark Shark|LDN 1235|333.3|73.4|dust
North Star dust|Polaris, Integrated Flux Nebula|38.0|89.3|dust
Helix|NGC 7293|337.4|-20.8|oxygen
Corona Australis|NGC 6726, NGC 6729|285.4|-36.9|dust
Prawn|IC 4628|254.2|-40.3|nebula
Vela|Vela supernova remnant, Gum 12|129.5|-45.5|oxygen
""".strip().splitlines()]


def find_target(text):
    """(name, ra, dec, kind) from a name, a catalogue number or 'ra dec' in degrees; kinds have no position."""
    t = " ".join((text or "").split()).strip()
    if not t or t.lower().startswith("automatic"):
        return None, None, None, None
    for k, (label, _) in KINDS.items():
        if t.lower() in (k, label.lower()):
            return None, None, None, k
    m = re.fullmatch(r"([+-]?\d+(?:\.\d+)?)[ ,;]+([+-]?\d+(?:\.\d+)?)", t)
    if m and 0 <= float(m[1]) <= 360 and abs(float(m[2])) <= 90:
        return t, float(m[1]), float(m[2]), None
    plain = lambda x: re.sub(r"[^a-z0-9]", "", x.lower())
    q = plain(t)
    exact = [r for r in TARGETS if q in [plain(r[0])] + [plain(x) for x in r[1].split(",")]]
    loose = [r for r in TARGETS if len(q) > 3 and q in plain(r[0] + r[1])]
    if not exact and not loose:
        raise ValueError(f'Unknown target "{t}". Leave it empty, choose one from the list, or write its position in degrees, for example "83.8 -5.4"')
    r = (exact or loose)[0]
    return r[0], float(r[2]), float(r[3]), r[4]


# ------------------------------------------------------------------ input
class Source:
    """A colour image read a few rows at a time, first row at the top."""
    focal = pixel = None
    history = path = ""

    def rows(self, c, y0, y1):
        raise NotImplementedError


class Fits(Source):
    """First image of a FITS file, memory mapped."""

    def __init__(self, path):
        name, cards = os.path.basename(path), []
        with open(path, "rb") as f:
            while True:
                block = f.read(2880)
                if len(block) < 2880:
                    raise ValueError(f"{name}: not a valid FITS file")
                cards += [block[i:i + 80].decode("ascii", "replace") for i in range(0, 2880, 80)]
                if any(c.startswith("END     ") for c in cards[-36:]):
                    break
            offset = f.tell()
        self.path, self.history = path, " ".join(c[8:].strip() for c in cards if c.startswith("HISTORY"))
        h = {c[:8].strip(): c[10:].split("/")[0].strip().strip("'").strip() for c in cards if c[8:10] == "= "}
        kinds, bits = {-32: ">f4", -64: ">f8", 16: ">i2", 8: "u1"}, int(h.get("BITPIX", 0))
        if bits not in kinds or int(h.get("NAXIS", 0)) != 3 or int(h.get("NAXIS3", 0)) != 3:
            raise ValueError(f"{name}: an uncompressed colour FITS (3 channels) is required")
        self.shape = (3, int(h["NAXIS2"]), int(h["NAXIS1"]))
        self.zero, self.scale = float(h.get("BZERO", 0)), float(h.get("BSCALE", 1))
        self.norm = {16: 65535., 8: 255.}.get(bits, 1.)
        self.data = np.memmap(path, kinds[bits], "r", offset, self.shape)
        self.top = h.get("ROWORDER", "").upper().startswith("TOP")
        num = lambda *k: next((float(h[x]) for x in k if re.fullmatch(r"[+-]?\d*\.?\d+(?:[Ee][+-]?\d+)?\.?", h.get(x, "").rstrip(".") or "x") and float(h[x]) > 0), None)
        self.focal, self.pixel = num("FOCALLEN", "FOCAL"), num("XPIXSZ", "PIXSIZE1")

    def rows(self, c, y0, y1):
        H = self.shape[1]
        a = np.asarray(self.data[c, y0:y1] if self.top else self.data[c, H - y1:H - y0][::-1]).astype(np.float32)
        if self.scale != 1 or self.zero or self.norm != 1:
            a = (a * self.scale + self.zero) / self.norm
        return np.nan_to_num(a, copy=False)


class Tiff(Source):
    def __init__(self, path):
        self.path = path
        try:
            a = tifffile.memmap(path, mode="r")
        except Exception:
            try:
                a = tifffile.imread(path)
            except Exception as e:
                raise ValueError(f"{os.path.basename(path)}: this TIFF cannot be read ({e})")
        if a.ndim == 3 and a.shape[0] == 3 and a.shape[2] != 3:
            a = np.moveaxis(a, 0, -1)
        if a.ndim != 3 or a.shape[2] < 3:
            raise ValueError(f"{os.path.basename(path)}: a colour image (3 channels) is required")
        self.data, self.shape = a, (3, *a.shape[:2])
        self.norm = float(np.iinfo(a.dtype).max) if a.dtype.kind == "u" else 1.

    def rows(self, c, y0, y1):
        return np.nan_to_num(np.asarray(self.data[y0:y1, :, c]).astype(np.float32) / self.norm, copy=False)


class Pixels(Source):
    """The image open in Siril: (3, H, W), first row at the bottom."""

    def __init__(self, data):
        if data.ndim != 3 or data.shape[0] != 3:
            raise ValueError("A colour image (3 channels) is required")
        self.data, self.shape = data, data.shape
        self.norm = 65535. if data.dtype == np.uint16 else 1.

    def rows(self, c, y0, y1):
        H = self.shape[1]
        return np.nan_to_num(self.data[c, H - y1:H - y0][::-1].astype(np.float32) / self.norm, copy=False)


def read_image(path):
    if not os.path.isfile(path):
        raise ValueError(f"File not found: {path}")
    ext = os.path.splitext(path)[1].lower()
    if ext in (".fit", ".fits", ".fts"):
        return Fits(path)
    if ext in (".tif", ".tiff"):
        return Tiff(path)
    raise ValueError(f"{os.path.basename(path)}: open a linear stack in FITS or TIFF format")


def write_fits(path, shape, plane):
    """32-bit FITS written a few rows at a time. plane(c, y0, y1) gives rows from the top."""
    cards = ["SIMPLE  =                    T", "BITPIX  =                  -32", "NAXIS   =                    3",
             f"NAXIS1  = {shape[2]:20d}", f"NAXIS2  = {shape[1]:20d}", "NAXIS3  =                    3", "ROWORDER= 'TOP-DOWN'", "END"]
    with open(path, "wb") as f:
        f.write("".join(c.ljust(80) for c in cards).ljust(2880).encode())
        for c in range(3):
            for y in range(0, shape[1], 512):
                f.write(plane(c, y, min(y + 512, shape[1])).astype(">f4").tobytes())
        f.write(b"\0" * (-3 * shape[1] * shape[2] * 4 % 2880))


# ------------------------------------------------------------------ output
def free_name(path):
    base, ext = os.path.splitext(path)
    n = 2
    while os.path.exists(path):
        path, n = f"{base}_{n}{ext}", n + 1
    return path


def srgb_profile():
    from PIL import ImageCms
    icc = ImageCms.ImageCmsProfile(ImageCms.createProfile("sRGB")).tobytes()
    return icc[:24] + struct.pack(">6H", 2026, 1, 1, 0, 0, 0) + icc[36:84] + bytes(16) + icc[100:]          # fixed date: same input, same file


class Tiff16:
    """16-bit RGB TIFF, sRGB, uncompressed, written from the top."""

    def __init__(self, path, W, H):
        icc, tags = srgb_profile(), []
        extra = 8 + 2 + 14 * 12 + 4
        bps, res, prof = extra, extra + 6, extra + 6 + 16
        start = (prof + len(icc) + 15) // 16 * 16
        add = lambda t, k, c, v: tags.append(struct.pack("<HHI", t, k, c) + (struct.pack("<HH", v, 0) if k == 3 and c == 1 else struct.pack("<I", v)))
        add(256, 4, 1, W); add(257, 4, 1, H); add(258, 3, 3, bps); add(259, 3, 1, 1); add(262, 3, 1, 2)
        add(273, 4, 1, start); add(277, 3, 1, 3); add(278, 4, 1, H); add(279, 4, 1, W * H * 6)
        add(282, 5, 1, res); add(283, 5, 1, res + 8); add(284, 3, 1, 1); add(296, 3, 1, 2); add(34675, 7, len(icc), prof)
        self.path, self.f = path, open(path, "wb")
        self.f.write(struct.pack("<2sHI", b"II", 42, 8) + struct.pack("<H", 14) + b"".join(tags) + struct.pack("<I", 0))
        self.f.write(struct.pack("<3H", 16, 16, 16) + struct.pack("<4I", 300, 1, 300, 1) + icc)
        self.f.write(b"\0" * (start - self.f.tell()))

    def write(self, a):
        self.f.write(a.astype("<u2").tobytes())

    def close(self):
        self.f.close()


class Png16:
    """16-bit RGB PNG, sRGB (Pillow would cut it to 8 bits)."""

    def __init__(self, path, W, H):
        self.path, self.f, self.z, self.last = path, open(path, "wb"), zlib.compressobj(4), np.zeros(W * 6, np.uint8)
        self.f.write(b"\x89PNG\r\n\x1a\n")
        self.chunk(b"IHDR", struct.pack(">IIBBBBB", W, H, 16, 2, 0, 0, 0))
        self.chunk(b"iCCP", b"sRGB\0\0" + zlib.compress(srgb_profile()))
        self.chunk(b"pHYs", struct.pack(">IIB", 11811, 11811, 1))

    def chunk(self, kind, data):
        self.f.write(struct.pack(">I", len(data)) + kind + data + struct.pack(">I", zlib.crc32(kind + data)))

    def write(self, a):
        b = np.frombuffer(a.astype(">u2").tobytes(), np.uint8).reshape(len(a), -1)
        up = b - np.vstack([self.last[None], b[:-1]])                 # each row as the difference from the one above
        self.last = b[-1].copy()
        data = self.z.compress(np.hstack([np.full((len(b), 1), 2, np.uint8), up]).tobytes())
        if data:
            self.chunk(b"IDAT", data)

    def close(self):
        self.chunk(b"IDAT", self.z.flush())
        self.chunk(b"IEND", b"")
        self.f.close()


class Jpeg:
    def __init__(self, path, W, H):
        self.path, self.a, self.y, self.rng = path, np.empty((H, W, 3), np.uint8), 0, np.random.default_rng(2)

    def write(self, a):
        n = len(a)
        self.a[self.y:self.y + n] = np.minimum(a / 257. + self.rng.random(a.shape, np.float32), 255)      # a little dither: no bands in the dark sky
        self.y += n

    def close(self):
        Image.fromarray(self.a).save(self.path, quality=97, subsampling=0, dpi=(300, 300), icc_profile=srgb_profile())


# ------------------------------------------------------------------ numeric helpers
POOL = ThreadPoolExecutor(3)


def per_channel(fn):
    return np.stack(list(POOL.map(fn, range(3))), -1)


def shrink(a, f):
    h, w = a.shape[0] // f, a.shape[1] // f
    return a[:h * f, :w * f].reshape(h, f, w, f, *a.shape[2:]).mean((1, 3))


def bin_rows(rows, H, W, f, how=np.mean):
    """Reduces rows(y0, y1) by an integer factor."""
    h, w, step = H // f, W // f, max(1, 256 // f)
    out = np.empty((h, w), np.float32)
    for y in range(0, h, step):
        n = min(step, h - y)
        out[y:y + n] = how(rows(y * f, (y + n) * f)[:, :w * f].reshape(n, f, w, f), axis=(1, 3))
    return out


def _axis(n, n_in, ratio, start):
    p = np.clip((np.arange(start, start + n) + .5) * ratio - .5, 0, n_in - 1)
    i = np.minimum(p.astype(int), n_in - 2)
    return i, (p - i).astype(np.float32)


def enlarge(a, shape, f, y0=0, x0=0):
    """Bilinear enlargement by f, aligned on pixel edges; the result starts at (y0, x0)."""
    if f == 1:
        return a[y0:y0 + shape[0], x0:x0 + shape[1]]
    i, u = _axis(shape[0], a.shape[0], 1 / f, y0)
    j, v = _axis(shape[1], a.shape[1], 1 / f, x0)
    u, v = u.reshape(-1, *[1] * (a.ndim - 1)), v.reshape(1, -1, *[1] * (a.ndim - 2))
    lo = i[0]
    part = a[lo:i[-1] + 2].astype(np.float32)
    part = part[:, j] * (1 - v) + part[:, j + 1] * v
    return part[i - lo] * (1 - u) + part[i - lo + 1] * u


def blur(a, sigma):
    """Gaussian blur; the last axis of a colour image is left alone. Wide ones are computed on a reduced copy."""
    if sigma < .3:
        return a
    f = min(max(1, int(sigma // 5)), *[max(1, n // 4) for n in a.shape[:2]])
    sg = lambda x: (x, x) + (0,) * (a.ndim - 2)
    if f == 1:
        return ndi.gaussian_filter(a, sg(sigma), mode="nearest", truncate=3)
    pad = ((0, -a.shape[0] % f), (0, -a.shape[1] % f)) + ((0, 0),) * (a.ndim - 2)
    return enlarge(ndi.gaussian_filter(shrink(np.pad(a, pad, mode="edge"), f), sg(sigma / f), mode="nearest", truncate=3), a.shape, f)


def mad(x):
    return 1.4826 * float(np.median(np.abs(x - np.median(x)))) + 1e-12


def smoothstep(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def fill_holes(a, known):
    """Fills the unknown pixels from the known ones around them, from coarse to fine."""
    if known.all() or min(known.shape) < 2 or not known.any():
        return a
    ph, pw = known.shape[0] % 2, known.shape[1] % 2
    k = np.pad(known, ((0, ph), (0, pw)), mode="edge")
    v = np.pad(np.where(known[..., None], a, 0), ((0, ph), (0, pw), (0, 0)), mode="edge")
    n = k.reshape(k.shape[0] // 2, 2, -1, 2).sum((1, 3))
    small = v.reshape(v.shape[0] // 2, 2, -1, 2, 3).sum((1, 3)) / np.maximum(n, 1)[..., None]
    small = fill_holes(small.astype(np.float32), n > 0)
    up = enlarge(small, a.shape, 2) if min(small.shape[:2]) >= 2 else small.repeat(2, 0).repeat(2, 1)[:a.shape[0], :a.shape[1]]
    return np.where(known[..., None], a, up)


def planes(a, sigmas, keep, noise, gain):
    """Noise reduction: the picture is split in layers of growing size, and each one is lowered where it does not rise above the noise."""
    out, cur = np.zeros_like(a), a
    for sg, k, n in zip(sigmas, keep, noise):
        nx = ndi.gaussian_filter(cur, sg, mode="nearest", truncate=3)
        d = cur - nx
        power = ndi.uniform_filter(d * d, 2 * int(2 * sg) + 1, mode="nearest")
        out += d * np.clip(1 - (k * n * gain) ** 2 / np.maximum(power, 1e-16), 0, 1)
        cur = nx
    return out + cur


# ------------------------------------------------------------------ recognising the sky
def catalogue():
    """ra, dec (degrees), V, B-V. Stars brighter than V 9.6 with colours measured from the ground."""
    p = np.frombuffer(zlib.decompress(base64.b85decode("".join(STARS.split()))), np.uint8).reshape(6, -1).astype(np.int64)
    return (np.cumsum(p[0] * 256 + p[1]) % 65536 / 65536 * 360, np.cumsum(p[2] * 256 + p[3]) % 65536 / 65535 * 180 - 90,
            p[4] / 20 - 2, np.where(p[5] < 255, p[5] / 100 - .4, np.nan))


def unit(ra, de):
    ra, de = np.radians(ra), np.radians(de)
    return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)


def find_stars(g, count):
    """x, y, brightness of the point sources, brightest first."""
    d = ndi.gaussian_filter(g, 1.) - ndi.uniform_filter(g, 15)
    m = (ndi.maximum_filter(d, 7) == d) & (d > 6 * mad(d[::3, ::3]))
    m[:4] = m[-4:] = False
    m[:, :4] = m[:, -4:] = False
    y, x = np.nonzero(m)
    o = np.argsort(-d[y, x])[:count * 3]
    y, x = y[o], x[o]
    yy, xx = (k.ravel() for k in np.mgrid[-3:4, -3:4])
    w = np.stack([d[y + i, x + j] for i, j in zip(yy, xx)], 1).clip(0)
    f = w.sum(1)
    o = np.argsort(-f)[:count]
    return np.stack([x + (w * xx).sum(1) / f, y + (w * yy).sum(1) / f, f], 1)[o]


def triangles(v, k=7):
    """Triangles of each star with its neighbours: corners in order of the opposite side, sides, handedness."""
    if len(v) < 4:
        return np.empty((0, 3), int), np.empty((0, 3)), np.empty(0)
    _, nb = cKDTree(v).query(v, k=min(k + 1, len(v)))
    t = np.concatenate([np.stack([nb[:, 0], nb[:, a], nb[:, b]], 1) for a, b in combinations(range(1, nb.shape[1]), 2)])
    t = np.unique(np.sort(t, 1), axis=0)
    side = np.stack([np.linalg.norm(v[t[:, i]] - v[t[:, j]], axis=1) for i, j in ((1, 2), (0, 2), (0, 1))], 1)
    o = np.argsort(side, 1)
    t, side = np.take_along_axis(t, o, 1), np.take_along_axis(side, o, 1)
    hand = np.sign(np.einsum("ij,ij->i", v[t[:, 0]], np.cross(v[t[:, 1]], v[t[:, 2]])))
    ok = (side[:, 0] > .12 * side[:, 2]) & (np.diff(side, axis=1).min(1) > .03 * side[:, 2])
    return t[ok], side[ok], hand[ok]


class Camera:
    """Where the camera points: rotation, focal length in pixels, mirror, lens distortion."""

    def __init__(self, W, H, f, mirror=1, k=0., R=None):
        self.W, self.H, self.f, self.mirror, self.k, self.R = W, H, f, mirror, k, R

    def look(self, st):
        """pixels -> directions in the frame of the camera, which looks along -z"""
        x, y = (st[:, 0] - self.W / 2) * self.mirror / self.f, -(st[:, 1] - self.H / 2) / self.f
        s1 = 1 + self.k * (x * x + y * y)
        p = np.stack([x * s1, y * s1, -np.ones(len(x))], 1)
        return p / np.linalg.norm(p, axis=1)[:, None]

    def pixels(self, sky):
        """sky directions -> pixels, and which ones are in front of the camera"""
        c = sky @ self.R
        front = c[:, 2] < -.2
        q = c[:, :2] / np.where(front, -c[:, 2], 1)[:, None]
        r = np.linalg.norm(q, axis=1)
        s1 = r
        for _ in range(12):
            s1 = r / (1 + self.k * s1 * s1)
        q = q * (s1 / np.maximum(r, 1e-9))[:, None] * self.f
        return np.stack([q[:, 0] * self.mirror + self.W / 2, -q[:, 1] + self.H / 2], 1), front

    def polish(self, st, sky, tree):
        """Improves pointing, focal length and distortion; returns how many stars fall in the right place."""
        tol = .03
        for turn in range(9):
            v = self.look(st)
            e, j = tree.query(v @ self.R.T)
            k = e < tol
            if k.sum() < 6:
                return 0
            u, _, vt = np.linalg.svd(sky[j[k]].T @ v[k])
            self.R = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
            c = sky[j] @ self.R
            k = (np.linalg.norm(v - c, axis=1) < tol) & (c[:, 2] < -.1)
            if k.sum() >= 8 and turn > 1:
                want = np.hypot(c[k, 0], c[k, 1]) / -c[k, 2]
                have = np.hypot(st[k, 0] - self.W / 2, st[k, 1] - self.H / 2) / self.f
                if turn > 3:
                    z = np.linalg.lstsq(np.stack([have, .3 * have ** 3], 1), want, rcond=None)[0]
                    self.k = float(np.clip(.3 * z[1] / z[0] ** 3, -.3, .3))
                else:
                    z = np.linalg.lstsq(have[:, None], want, rcond=None)[0]
                self.f *= float(np.clip(1 / z[0], .9, 1.1))
            tol = max(tol * .72, .0032)
        e, _ = tree.query(self.look(st) @ self.R.T)
        return int((e < .0032).sum())


def recognise(st, W, H, f, cat, near=None, quick=False):
    """Compares triangles of stars with those of the catalogue. Returns a Camera, or None if it is not certain."""
    ra, de, mag, _ = cat
    sky, order = unit(ra, de), np.argsort(mag)
    area = 41253.
    if near is not None:
        cos = math.cos(math.radians(near[2]))
        order, area = order[sky[order] @ unit(*near[:2]) > cos], 20627 * (1 - cos)
    fov = 4 * math.degrees(math.atan(W / 2 / f)) * math.degrees(math.atan(H / 2 / f))
    n_img, best, best_score = min(80, len(st)), None, 0.
    if n_img < 6 or len(order) < 6:
        return None
    for per in (10, 18, 30) if quick else (10, 18, 30, 50):
        C = order[:int(np.clip(per / fov * area, 6, len(order)))]
        tc, sc, hc = triangles(sky[C])
        deep = order[:int(min(len(order), per * 5 / fov * area))]
        tree = cKDTree(sky[deep])
        chance = len(deep) / area * 3283 * math.pi * .0032 ** 2 * n_img
        need = max(8., .3 * min(n_img, len(deep) / area * fov)) + 3 * math.sqrt(chance)
        if not len(sc):
            continue
        shape = lambda q: np.c_[q[:, :2] / q[:, 2:], np.log(q[:, 2])]
        look_up = cKDTree(shape(sc))
        for more in (1., 1.6):
            n = int(min(max(6, per * more), len(st)))
            ti, si, hi = triangles(Camera(W, H, f).look(st[:n]))
            if not len(si):
                continue
            L = look_up.query_ball_point(shape(si), .03)
            i, j = np.repeat(np.arange(len(L)), [len(x) for x in L]), np.array([q for x in L for q in x], int)
            for mirror in (1, -1):
                k = hc[j] * hi[i] * mirror > 0
                a, b = i[k], j[k]
                if len(a) > 40000:
                    q = np.random.default_rng(0).choice(len(a), 40000, False)
                    a, b = a[q], b[q]
                if not len(a):
                    continue
                v = Camera(W, H, f, mirror).look(st[:n])
                u, _, vt = np.linalg.svd(np.einsum("nki,nkj->nij", sky[C][tc[b]], v[ti[a]]))
                u[:, :, 2] *= np.sign(np.linalg.det(u @ vt))[:, None]
                R = u @ vt
                key = np.c_[-R[:, :, 2], R[:, :, 0]]            # triangles that agree point the camera the same way
                votes, seen = cKDTree(key).query_ball_point(key, .035, return_length=True), []
                for q in np.argsort(-votes):
                    if len(seen) >= (6 if quick else 20):
                        break
                    if any(np.abs(key[q] - d).max() < .03 for d in seen):
                        continue
                    seen.append(key[q])
                    cam = Camera(W, H, f, mirror, 0., R[q])
                    hits = cam.polish(st[:n_img], sky[deep], tree)
                    if hits - need > best_score:
                        best, best_score = cam, hits - need
                if best is not None:
                    return best
    return None


def match(cam, st, cat):
    """Catalogue stars in the picture and the star of the picture that corresponds to each one."""
    px, front = cam.pixels(unit(cat[0], cat[1]))
    half = np.array([cam.W / 2, cam.H / 2])
    idx = np.flatnonzero(front & (np.abs(px - half) < half * 1.1).all(1))
    x, cur, tree = (px[idx] - half) / half[0], px[idx], cKDTree(st[:, :2])
    for tol, deg in ((14, 1), (9, 1), (6, 2), (4, 3), (2.5, 3), (1.8, 3)):
        B = np.stack([x[:, 0] ** i * x[:, 1] ** j for i in range(deg + 1) for j in range(deg + 1 - i)], -1)
        for _ in range(2):
            d, j = tree.query(cur)
            k = d < tol
            if k.sum() < 2 * B.shape[1]:
                break
            cur = B @ np.linalg.lstsq(B[k], st[j[k], :2], rcond=None)[0]
    d, j = tree.query(cur)
    k = d < 1.5
    return idx[k], j[k]


# ------------------------------------------------------------------ separating the stars
WORK = os.path.join(tempfile.gettempdir(), "auto-stretch")


def find_starnet(given=""):
    """StarNet2 with the --linear option: the program given, the one set in Siril, or the one in the system path."""
    home, names = os.path.expanduser("~"), ("starnet2", "starnet++")
    todo = [given] if given else [os.environ.get("STARNET", "")]
    if not given:
        for folder in (f"{home}/Library/Application Support/org.siril.Siril/siril", f"{home}/.config/siril", f"{home}/.var/app/org.siril.Siril/config/siril",
                       os.path.join(os.environ.get("LOCALAPPDATA", home), "siril")):
            for ini in sorted((n for n in (os.listdir(folder) if os.path.isdir(folder) else []) if re.fullmatch(r"config.*\.ini", n)), reverse=True):
                with open(os.path.join(folder, ini), encoding="utf-8", errors="replace") as f:
                    todo += [x.replace("\\\\", "\\") for x in re.findall(r"^starnet_exe=(.+)$", f.read(), re.M)]
        todo += [shutil.which(n) or "" for n in names] + [f"/usr/local/bin/{n}" for n in names]
    for p in dict.fromkeys(x.strip() for x in todo if x):
        if os.path.isdir(p):
            p = next((os.path.join(p, n) for n in ("starnet2", "starnet2.exe") if os.path.isfile(os.path.join(p, n))), p)
        if os.path.isfile(p):
            try:
                r = subprocess.run([p, "--help"], capture_output=True, text=True, errors="replace", timeout=60, stdin=subprocess.DEVNULL, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
                if "--linear" in r.stdout + r.stderr:
                    return p
            except (OSError, subprocess.SubprocessError):
                pass
    return None


class Scaled(Source):
    def __init__(self, src, factor):
        self.src, self.shape, self.factor = src, src.shape, factor

    def rows(self, c, y0, y1):
        return self.src.rows(c, y0, y1) * self.factor[c]


class Soft(Source):
    """Starless picture made on a reduced copy: smooth where the sky is faint, with its own detail inside bright nebulae."""

    def __init__(self, src, low, B, floor, step):
        self.src, self.shape, self.low, self.B, self.floor, self.step = src, src.shape, low, B, floor, step
        self.size = 2 * max(2, round(1.5 * B)) + 3

    def block(self, y0, y1):
        H, W = self.shape[1:]
        a, b = max(0, y0 - 24), min(H, y1 + 24)
        n = enlarge(self.low, (b - a, W), self.B, a)
        L = n.mean(-1)
        rise = (L - self.floor.mean()) / self.step
        w = smoothstep(rise - 1)
        if w.max() > 0:
            v = np.stack([self.src.rows(c, a, b) for c in range(3)], -1) - self.floor
            V = v.mean(-1)
            most = ndi.gaussian_filter(ndi.grey_opening(V, (self.size, self.size), mode="nearest"), 1., mode="nearest")          # without points
            most += (.15 + .85 * smoothstep(rise / 8 - 1)) * np.maximum(L - self.floor.mean(), 0)                                # in the brightest cores all the light stays
            v = v * np.clip(np.minimum(V, most) / np.maximum(V, 1e-9), 0, 1)[..., None] + self.floor
            n = n * (1 - w[..., None]) + v * w[..., None]
        return n[y0 - a:y1 - a]

    def rows(self, c, y0, y1):
        return self.block(y0, y1)[..., c]


def simple_starless(mid, sky, st):
    """Built-in star removal on the reduced copy: the halo of each bright star is measured and subtracted, then the stars are cut out and filled from around."""
    h, w = mid.shape[:2]
    low, L = mid.copy(), mid.mean(-1)
    noise = mad((L - blur(L, 1.5))[sky])
    small = ndi.grey_opening(L, (9, 9), mode="nearest")
    broad = ndi.gaussian_filter(ndi.grey_opening(L, (25, 25), mode="nearest"), 5, mode="nearest")
    bright = broad > np.median(broad[sky]) + 60 * noise                  # inside bright nebulae small details are not stars, and halos cannot be measured
    n = 28
    k = np.arange(-n, n + 1)
    dist = np.hypot(*np.meshgrid(k, k)).astype(np.float32)
    rings = [np.nonzero((dist >= q - .5) & (dist < q + .5)) for q in range(n + 1)]
    fade = np.clip((n - dist) / 6, 0, 1)[..., None]
    hole = np.zeros((h, w), bool)
    for x, y, _ in st[:3000]:
        i, j = int(round(y)), int(round(x))
        if not (n < i < h - n - 1 and n < j < w - n - 1) or bright[i, j]:
            continue
        box = slice(i - n, i + n + 1), slice(j - n, j + n + 1)
        v = low[box]
        prof = np.array([np.percentile(v[q], 35, axis=0) for q in rings])                      # neighbours do not count
        base = np.median(prof[-6:], 0)
        prof = np.maximum(np.minimum.accumulate(prof - base, 0), 0)
        m = prof.mean(-1)
        if m[8] > .3 * m[0] or m[0] < 25 * noise:                 # too wide: a galaxy; too faint: it has no halo
            continue
        halo = np.stack([np.interp(dist, range(n + 1), prof[:, c]) for c in range(3)], -1).astype(np.float32) * fade
        low[box] = np.maximum(v - halo, np.minimum(v, base.astype(np.float32)))                # never below the sky around
        hole[box] |= dist <= min(np.argmax(m < max(5 * noise, .012 * m[0])) + 1.5, 16)
    rest = low.mean(-1)
    hat = rest - ndi.gaussian_filter(ndi.grey_opening(np.where(hole, np.minimum(rest, small), rest), (7, 7), mode="nearest"), 1.5, mode="nearest")
    hat -= np.median(hat[sky])
    star = hole | ndi.binary_dilation(hat > np.maximum(4 * noise, .5 * np.where(bright, broad, 0)), iterations=2)
    # the sky is a weighted mean of what is left between the stars; bright nebulae keep their detail
    known = (~star & sky).astype(np.float32)
    mean = lambda s: (ndi.gaussian_filter(low * known[..., None], (s, s, 0), mode="nearest"), ndi.gaussian_filter(known, s, mode="nearest")[..., None])
    (a4, w4), (a9, w9) = mean(4), mean(9)
    wide = fill_holes(a9 / np.maximum(w9, 1e-3), w9[..., 0] > .02)
    g = np.clip(w4 / .4, 0, 1)
    soft = a4 / np.maximum(w4, 1e-3) * g + wide * (1 - g)
    keep = blur(bright.astype(np.float32), 3)[..., None]
    detail = ndi.gaussian_filter(fill_holes(low, ~star & sky), (1.2, 1.2, 0), mode="nearest")
    return (soft * (1 - keep) + detail * keep).astype(np.float32), noise


# ------------------------------------------------------------------ the engine
SIDES = ("bottom", "top", "left", "right")


class Engine:
    def __init__(self, src, target="", focal=None, pixel=None, starless=None, starnet="auto", colour="auto", gradient="auto", log=print, progress=lambda m, p: None, borders="trim"):
        self.src, self.given, self.log, self.progress = src, starless, log, progress
        self.H, self.W = src.shape[1:]
        if starless is not None and starless.shape != src.shape:
            raise ValueError(f"The starless image ({starless.shape[2]}x{starless.shape[1]}) does not have the size of the stack ({self.W}x{self.H})")
        if min(self.H, self.W) < 200:
            raise ValueError("The image is too small")
        self.target, self.ra, self.de, self.kind = find_target(target)
        self.focal, self.pixel = focal or src.focal, pixel or src.pixel
        self.starnet, self.colour, self.slope = starnet, colour, gradient
        self.borders, self.box = borders, (0, self.H, 0, self.W)                # the box is the part of the picture that is delivered
        self.report, self.warnings, self.child, self.stop = [], [], None, False
        self.corner, self.fall, self.lens = None, None, None                    # light lost towards the corners, when the flat is missing

    def note(self, text):
        self.report.append(text)
        self.log(text)

    def warn(self, text):
        self.warnings.append(text)
        self.log("WARNING: " + text, "warn")

    def cancel(self):
        self.stop = True
        if self.child is not None:
            self.child.kill()

    def analyse(self):
        self.read()
        self.sky()
        self.balance()
        self.fit_gradient()
        self.separate()
        self.levels()
        self.progress("Done", 1.)
        return self

    # ---- step 1: small copies, and where there is sky
    def read(self):
        self.progress("Reading the image", .02)
        H, W, src = self.H, self.W, self.src
        F = self.F = max(1, round(max(H, W) / 970))
        self.small = per_channel(lambda c: bin_rows(lambda a, b: src.rows(c, a, b), H, W, F))
        lo, hi = (bin_rows(lambda a, b: src.rows(1, a, b), H, W, F, k) for k in (np.min, np.max))
        if F == 1:
            lo, hi = ndi.minimum_filter(lo, 3), ndi.maximum_filter(hi, 3)
        span = hi - lo
        if not (span > 0).any():
            raise ValueError("The image is empty")
        ok = (span > .1 * np.median(span[span > 0])) & (self.small.min(-1) > 0) & (lo > 0)          # masked foreground and empty borders are flat
        ok = ndi.binary_opening(ndi.binary_closing(ok, iterations=2), iterations=2)
        self.valid = ndi.binary_erosion(ok, iterations=3, border_value=1)
        self.valid[:2] = self.valid[-2:] = False
        self.valid[:, :2] = self.valid[:, -2:] = False
        if self.borders != "keep":
            self.find_borders()
        if self.valid.mean() < .1:
            raise ValueError("Not enough sky: the image is almost entirely black")
        med = np.median(self.small[self.valid], 0)
        if med.max() > .15 or (med.max() > .08 and np.percentile(self.small[self.valid], 1) < .5 * med.max()):
            self.warn("the image looks already stretched. This script expects the linear stack, before any stretch.")
        done = re.search(r"background extraction|subsky|graxpert", self.src.history, re.I)
        if done:
            self.warn("background extraction was already applied to this image and may have erased faint nebulae. The stack from before it gives a better result.")
        self.B = max(1, round(W / 2600))
        self.mid = per_channel(lambda c: bin_rows(lambda a, b: src.rows(c, a, b), H, W, self.B)) if self.B != F else self.small

    def find_borders(self):
        """The frames of a stack never overlap exactly: along the sides fewer of them add up, and the noise grows. Those lines are left out."""
        H, W, n = self.H, self.W, max(self.H, self.W) // 20
        rows = [self.src.rows(1, y, min(y + 64, H)) for y in range(0, H, max(64, H // 24))]
        lines = {"top": self.src.rows(1, 0, n), "bottom": self.src.rows(1, H - n, H)[::-1],
                 "left": np.concatenate([a[:, :n] for a in rows]).T, "right": np.concatenate([a[:, :-n - 1:-1] for a in rows]).T}
        cut = {}
        for side, a in lines.items():
            d = np.diff(a, axis=1)
            sg = ndi.median_filter(np.median(np.abs(d - np.median(d, 1, keepdims=True)), 1), 5, mode="nearest")
            usual = np.median(sg[n * 3 // 5:])
            odd = (sg > 1.3 * usual) | (sg < .5 * usual)
            k = n if odd.all() else int(np.argmin(odd))
            cut[side] = k if usual > 0 and k < n // 2 else 0                                   # deeper than that it is something else, such as a masked landscape
        if any(cut.values()):
            self.box = cut["top"], H - cut["bottom"], cut["left"], W - cut["right"]
            y0, y1, x0, x1 = self.box
            F = self.F
            keep = np.zeros_like(self.valid)
            keep[-(-y0 // F):y1 // F, -(-x0 // F):x1 // F] = True
            self.valid &= keep
            self.note("Noisy borders trimmed, where fewer frames overlap: " + ", ".join(f"{k} px {side}" for side, k in cut.items() if k))

    # ---- step 2: which piece of sky is it
    def sky(self):
        self.progress("Recognising the sky", .08)
        g = self.mid.sum(-1)
        h, w = g.shape
        st = find_stars(g, 4500)
        i = np.minimum((st[:, 1] * self.B / self.F).astype(int), self.valid.shape[0] - 1), np.minimum((st[:, 0] * self.B / self.F).astype(int), self.valid.shape[1] - 1)
        self.st = st = st[self.valid[i]][:4000]
        self.cat, self.cam, self.pairs = catalogue(), None, None
        near = None
        guess = self.focal * 1000 / self.pixel / self.B if self.focal and self.pixel else None
        if self.ra is not None:
            diag = 2 * math.degrees(math.atan(math.hypot(w, h) / 2 / guess)) if guess else 40
            near = (self.ra, self.de, min(max(12, diag), 80))
        def confirm(cam):
            """The stars must be in the right place and also have the right brightness: a wrong position never passes."""
            if cam is None:
                return False
            i, j = match(cam, st, self.cat)
            if len(i) < 12 or np.corrcoef(self.cat[2][i], -np.log(st[j, 2]))[0, 1] < .5:
                return False
            self.cam, self.pairs = cam, (i, j)
            return True
        if guess:
            confirm(recognise(st, w, h, guess, self.cat, near)) or near and confirm(recognise(st, w, h, guess, self.cat))
        if self.cam is None:                                                  # unknown focal length: try the possible fields of view
            for n, deg in enumerate(np.geomspace(105, 8, 90)):
                self.progress("Recognising the sky, trying every focal length", .08 + .03 * n / 90)
                if self.stop or confirm(recognise(st, w, h, w / 2 / math.tan(math.radians(deg / 2)), self.cat, near, quick=True)):
                    break
        if self.cam is None:
            self.note("Sky not recognised (it is reliable for fields of 12 degrees or more, about 110 mm with an APS-C camera)" + ("" if guess else ". The file has no focal length and pixel size: entering them helps"))
            return
        c = -self.cam.R[:, 2]
        ra, de = math.degrees(math.atan2(c[1], c[0])) % 360, math.degrees(math.asin(c[2]))
        fw, fh = (2 * math.degrees(math.atan(n / 2 / self.cam.f)) for n in (w, h))
        px, front = self.cam.pixels(unit(np.array([float(r[2]) for r in TARGETS]), np.array([float(r[3]) for r in TARGETS])))
        inside = front & (np.abs(px - [w / 2, h / 2]) < [w * .5, h * .5]).all(1)
        dist = np.hypot(*(px - [w / 2, h / 2]).T) / math.hypot(w / 2, h / 2)
        self.inside = [TARGETS[i] for i in np.argsort(np.where(inside, dist, 9))[:inside.sum()]]
        if self.kind is None:
            self.kind = "wide" if fw > 45 else next((r[4] for r in self.inside if fw < 14 or r[4] != "galaxy"), None)
        names = ", ".join(r[0] for r in self.inside[:4])
        self.note(f"Sky recognised: {len(self.pairs[0])} catalogue stars, centre {ra / 15:.2f} h {de:+.1f}°, field {fw:.0f}° x {fh:.0f}°" + (f", with {names}" if names else ""))
        self.flat_check()

    def photometry(self, xy, size=4):
        """Light of each star in R, G, B and height of its peak, measured on the reduced image."""
        k = np.arange(-9, 10)
        r = np.hypot(*np.meshgrid(k, k))
        ap, ring, top = r <= size, (r > size + 1.5) & (r <= 9), r <= 1.5
        out, (h, w) = np.full((len(xy), 4), np.nan), self.mid.shape[:2]
        for n, (x, y) in enumerate(np.round(xy).astype(int)):
            if 10 < x < w - 11 and 10 < y < h - 11:
                v = self.mid[y - 9:y + 10, x - 9:x + 10]
                b = np.median(v[ring], 0)
                out[n] = *(v[ap] - b).sum(0), (v[top] - b).max()
        return out

    def flat_check(self):
        """The catalogue tells how bright the stars are: if they fade towards the corners the flat is missing."""
        i, j = self.pairs
        F = self.photometry(self.st[j, :2], 6)
        full = np.nanpercentile(F[:, 3], 99.5)
        r = np.hypot(*(self.st[j, :2] - [self.cam.W / 2, self.cam.H / 2]).T) / math.hypot(self.cam.W / 2, self.cam.H / 2)
        ok = (F[:, 1] > 0) & (F[:, 3] < .35 * full) & (self.cat[2][i] > 5)
        m = np.log(np.where(ok, F[:, 1], 1)) + .921 * self.cat[2][i]
        a, b = ok & (r < .35), ok & (r > .7)
        if min(a.sum(), b.sum()) >= 15:
            self.corner = float(np.exp(np.median(m[b]) - np.median(m[a])))
            if self.corner < .78:
                self.fall = r[ok] ** 2, m[ok]
                self.warn(f"towards the corners the stars have {self.corner:.0%} of the light they should: this stack was probably made without a flat. The loss was estimated and corrected, but a real flat gives a better result.")

    # ---- step 3: white balance
    def balance(self):
        self.progress("Balancing the colours", .12)
        self.wb = np.ones(3, np.float32)
        F = self.photometry(self.st[:2500, :2])
        good = np.isfinite(F).all(1) & (F[:, :3] > 0).all(1)
        self.full = float(np.percentile(F[good, 3][:60], 30)) if good.sum() > 20 else 1.       # height of a saturated star: the brightest ones
        if self.colour == "keep":
            self.note("Colours kept as they are")
            return
        rg = None
        if self.pairs is not None:
            i, j = self.pairs
            T = cKDTree(self.st[:, :2])
            P, bv = self.photometry(self.st[j, :2]), self.cat[3][i]
            alone = T.query(self.st[j, :2], k=2)[0][:, 1] > 7
            ok = np.isfinite(bv) & (bv < 1.7) & np.isfinite(P).all(1) & (P[:, :3] > 0).all(1) & (P[:, 3] < .35 * self.full) & alone
            if ok.sum() >= 6:
                z = []
                for c, slope in zip((0, 2), SLOPES):
                    v, x = np.log(P[ok, c] / P[ok, 1]), bv[ok] - SUN
                    u = np.abs(v - slope * x - np.median(v - slope * x)) < .8
                    for _ in range(12):
                        q = np.polyfit(x[u], v[u], 1) if u.sum() >= 25 else (slope, np.mean(v[u] - slope * x[u]))
                        e = v - np.polyval(q, x)
                        u = np.abs(e) < 2.5 * mad(e[u])
                    z.append((q[1], mad(e[u]) / math.sqrt(max(u.sum(), 1)), u.sum()))
                rg = [math.exp(z[0][0]), math.exp(z[1][0])]
                how = f"measured on {min(z[0][2], z[1][2])} stars of known colour, uncertainty {100 * max(z[0][1], z[1][1]):.1f}%"
        if rg is None:
            q = good & (F[:, 3] < .5 * self.full)
            if q.sum() < 25:
                self.warn("too few stars to balance the colours: they are left as they are. Use Temperature and Tint.")
                return
            q &= F[:, 3] >= min(.12 * self.full, np.sort(F[q, 3])[-min(60, q.sum())])          # faint stars lose part of their blue with some lenses: only the bright ones, at least 60
            rg = np.exp(np.median(np.log(F[q][:, (0, 2)] / F[q][:, 1:2]), 0))                # the typical bright star has the colour of the Sun
            how = f"estimated from the typical colour of {q.sum()} bright stars, it can be wrong by 10% in red and 20% in blue"
        self.wb = np.array([1 / rg[0], 1, 1 / rg[1]], np.float32)
        self.note(f"White balance: red x{self.wb[0]:.2f}, blue x{self.wb[2]:.2f}, {how}")

    # ---- step 4: sky gradient
    def radius(self, X, Y):
        """Square of the distance from the centre, 1 in the corners."""
        return np.minimum((X * X * self.W ** 2 + Y * Y * self.H ** 2) / (self.W ** 2 + self.H ** 2), 1)

    @staticmethod
    def curve(q):
        """Pieces of a smooth free curve from the centre to the corners. Lenses differ: some darken slowly, some all at once."""
        return BSpline.design_matrix(np.ravel(q), np.r_[0, 0, 0, np.linspace(0, 1, 6), 1, 1, 1], 3).toarray().reshape(*np.shape(q), 8)

    def basis(self, X, Y, model):
        deg, sides = model
        t = [X ** i * Y ** j for i in range(deg + 1) for j in range(deg + 1 - i)]
        if self.fall is not None:                                       # without a flat: the curve of the lens, and what is left of the sky darkened by it
            q = self.radius(X, Y)
            loss = self.lens(q) if self.lens else 1
            t = list(np.moveaxis(self.curve(q), -1, 0)) + [k * loss for k in (X, Y, X * Y, X * X - Y * Y)[:2 * deg]]
        for side in sides:
            away, along = {"bottom": (1 - Y, X), "top": (1 + Y, X), "right": (1 - X, Y), "left": (1 + X, Y)}[side]
            glow = np.exp(-away / .16)
            t += [glow, glow * along]
        return np.stack(t, -1)

    def fit_gradient(self):
        """A smooth surface fitted below the nebulae, which are always brighter than the sky. The simplest one that explains the sky is chosen."""
        self.progress("Measuring the sky gradient", .16)
        H, W = self.H, self.W
        K = max(4, round(W / 160))
        h, w, jump = H // K, W // K, max(1, K // 16)
        cell = np.empty((h, w, 3), np.float32)
        empty = np.zeros((h, w), bool)
        for y in range(h):
            for c in range(3):
                v = self.src.rows(c, y * K, (y + 1) * K)[::jump, :w * K]
                v = v[:, :w * K].reshape(len(v), w, K)[:, :, ::jump].transpose(1, 0, 2).reshape(w, -1)
                cell[y, :, c] = np.percentile(v, 30, axis=1) * self.wb[c]                 # below most of the stars
                if c == 1:
                    empty[y] = (v <= 0).mean(1) > .02
        Y, X = np.mgrid[0:h, 0:w]
        X, Y = (X + .5) * K / W * 2 - 1, (Y + .5) * K / H * 2 - 1
        v = enlarge(self.valid.astype(np.float32), (h, w), self.F / K) > .99 if K >= self.F else np.ones((h, w), bool)
        ok = (v & ~empty & (np.hypot(X * W, Y * H) < (.9 if self.fall is None else 1.) * math.hypot(W, H))).ravel()
        ok &= ndi.binary_erosion(ok.reshape(h, w), border_value=1).ravel()
        if ok.sum() < 60:
            raise ValueError("Not enough sky to measure the gradient")
        G, x, y = cell.reshape(-1, 3), X.ravel(), Y.ravel()
        far = None
        if self.slope == "auto" and self.kind == "wide" and self.cam is not None:
            p = np.stack([(x + 1) * W / 2 / self.B, (y + 1) * H / 2 / self.B], -1)
            north = unit(np.array([192.8595]), np.array([27.1283]))[0]                          # pole of the Galaxy
            far = ok & (np.abs(self.cam.look(p) @ (self.cam.R.T @ north)) > math.sin(math.radians(14)))
            if far.sum() < .2 * ok.sum():
                far = None

        def outside():
            """The recognised sky tells where the Milky Way is: the sky is measured on both sides of it, and continued below it."""
            A = np.stack([x ** i * y ** j for i in range(4) for j in range(4 - i)], -1)
            k = far.copy()
            for _ in range(15):
                z = np.linalg.lstsq(A[k], G[k], rcond=None)[0]
                e = (G - A @ z) @ LUM
                k = far & (e < 2.5 * mad(e[k])) & (e > -4 * mad(e[k]))
            rest, q = (G - A @ z).reshape(h, w, 3), far.reshape(h, w)
            e = rest @ LUM
            sg = mad(e[k.reshape(h, w)])
            spots, n = ndi.label(ndi.binary_dilation(q & (e > 6 * sg), iterations=2))
            if n:                                                          # wide glows are sky, small ones are galaxies and nebulae
                size = ndi.sum_labels(np.ones_like(spots), spots, np.arange(1, n + 1))
                q = q & ~np.isin(spots, 1 + np.flatnonzero(size < .02 * h * w))
            rest = np.clip(rest, -30 * sg, 30 * sg) * q[..., None]
            wq = ndi.gaussian_filter(q.astype(np.float32), 4)
            r = ndi.gaussian_filter(rest, (4, 4, 0)) / np.maximum(wq, 1e-3)[..., None]
            r = blur(fill_holes(r.astype(np.float32), wq > .3), 2.)
            return (A @ z).reshape(h, w, 3) + r

        def fit(model, ok=ok):
            A, k = self.basis(x, y, model), ok.copy()
            for _ in range(40):
                z = np.linalg.lstsq(A[k], G[k], rcond=None)[0]
                e = (G - A @ z).max(1)
                m, sg = np.median(e[k]), mad(e[k])
                new = ok & (e < m + 1.3 * sg) & (e > m - 5 * sg)
                if new.sum() < max(40, 3 * A.shape[1]) or (new == k).all():
                    break
                k = new
            return z, k

        def glowing(z, k, model):
            """Sides where the light grows towards the edge along nearly the whole side. A nebula never does that."""
            e = (G - self.basis(x, y, model) @ z) @ LUM
            e, sg, found = e - np.median(e[k]), mad(e[k]), {}
            for side, d in (("bottom", 1 - y), ("top", 1 + y), ("left", 1 + x), ("right", 1 - x)):
                near, mid, inner = (ok & (d >= lo) & (d < hi) for lo, hi in ((0, .16), (.16, .32), (.5, .8)))
                if side not in model[1] and min(near.sum(), mid.sum(), inner.sum()) > 12:
                    p, q, r = (np.percentile(e[m], 25) for m in (near, mid, inner))
                    if p - r > max(3 * sg, .006 * self.level0) and p > q > r - sg:
                        found[side] = p - r
            return max(found, key=found.get) if found else None

        if self.fall is not None:
            # The shape of the loss comes from the sky, which is smooth and precise. Its size comes from the stars, because the sky also holds a constant level.
            q, m = self.fall
            edge = np.linspace(0, 1, 101)
            for _ in range(4):
                z = fit((2, ()), ok if far is None else far)[0][:8] @ LUM
                drop = self.curve(edge) @ z
                drop = np.maximum.accumulate(drop[0] - drop)              # a lens never gets brighter outwards
                best = None
                for size in np.geomspace(1.02, 40, 300) * max(drop[-1], 1e-9):
                    e = m - np.log(1 - np.interp(q, edge, drop) / size)
                    e = np.abs(e - np.median(e))
                    e = np.mean(np.minimum(e, .5))
                    if best is None or e < best[0]:
                        best = e, size
                v = 1 - .93 * drop / best[1]                                 # .93: towards the corners stars also get wider and lose some light (checked on a real flat)
                self.lens = lambda q, v=v: np.interp(q, edge, v)
        self.level0 = float(np.median(G[ok] @ LUM))
        if self.slope in ("off", "gentle"):
            best = (0 if self.slope == "off" else 1, ())
            z, k = fit(best)
        elif self.slope == "strong":
            best = (2, SIDES)
            z, k = fit(best)
        else:
            best = (1, ())
            z, k = fit(best)
            z2, k2 = fit((2, ()))
            both = k | k2
            if np.std((G - self.basis(x, y, (2, ())) @ z2)[both]) < .9 * np.std((G - self.basis(x, y, best) @ z)[both]):
                best, z, k = (2, ()), z2, k2
            for _ in range(3):
                side = glowing(z, k, best)
                if side is None:
                    break
                best = (2, best[1] + (side,))
                z, k = fit(best)
        fy, fx = np.mgrid[0:self.small.shape[0], 0:self.small.shape[1]]
        if far is not None:
            j, i = np.clip((fx + .5) * self.F / K - .5, 0, w - 1), np.clip((fy + .5) * self.F / K - .5, 0, h - 1)
            sky = outside()
            self.grad = np.stack([ndi.map_coordinates(sky[..., c], [i, j], order=1, mode="nearest") for c in range(3)], -1).astype(np.float32)
        else:
            self.grad = (self.basis((fx + .5) * self.F / W * 2 - 1, (fy + .5) * self.F / H * 2 - 1, best) @ z).astype(np.float32)
        r = self.radius((fx + .5) * self.F / W * 2 - 1, (fy + .5) * self.F / H * 2 - 1)
        if self.fall is not None and far is None:
            # Nothing in the sky forms rings around the centre of the picture: what is left of them belongs to the lens.
            e = (G - self.basis(x, y, best) @ z).reshape(h, w, 3)
            e = np.stack([ndi.median_filter(e[..., c], 3, mode="nearest") for c in range(3)], -1).reshape(-1, 3)
            d, mid = np.sqrt(self.radius(x, y)), np.arange(.15, 1, .05)
            ring = np.array([np.percentile(e[ok & (np.abs(d - m) < .05)], 30, axis=0) if (ok & (np.abs(d - m) < .05)).sum() > 20 else [np.nan] * 3 for m in mid])
            use = np.isfinite(ring[:, 0])
            if use.sum() > 5:
                ring = ndi.gaussian_filter1d(ring[use], .8, axis=0, mode="nearest")
                self.grad += np.stack([np.interp(np.sqrt(r), mid[use], ring[:, c]) for c in range(3)], -1).astype(np.float32)
        self.lift = np.ones_like(r, np.float32) if self.fall is None else (1 / np.maximum(self.lens(r), .1)).astype(np.float32)
        inside = self.grad[self.valid]
        self.level = float(np.median(inside @ LUM))
        what = {0: "only a constant level", 1: "a slope", 2: "a curved surface"}[best[0]] + (f" and a glow at the {' and '.join(best[1])}" if best[1] else "")
        if self.fall is not None:
            what = "the curve of the lens" + (", a slope" if best[0] else "") + (f" and a glow at the {' and '.join(best[1])}" if best[1] else "")
        if far is not None:
            what = "measured on both sides of the Milky Way"
        self.model, self.across = best, far is not None
        self.note(f"Sky gradient removed: {what}, {100 * np.ptp(inside @ LUM) / max(self.level, 1e-9):.0f}% of the sky level")

    # ---- step 5: stars and nebulae apart
    def separate(self):
        os.makedirs(WORK, exist_ok=True)
        src, H, W = self.src, self.H, self.W
        if self.given is not None:
            a, b = (np.median(per_channel(lambda c: q.rows(c, H // 2 - 50, H // 2 + 50)[::5, ::5]), (0, 1)) for q in (src, self.given))
            if (np.abs(a - b) > .25 * np.abs(a) + 1e-4).any():
                raise ValueError("The starless image does not come from this stack: their sky levels are different")
            self.starless = self.given
            return self.note("Stars separated: starless image provided")
        exe = None if self.starnet == "no" else find_starnet("" if self.starnet == "auto" else self.starnet)
        if exe is None and self.starnet not in ("no", "auto"):
            self.warn("the StarNet program given does not start or is too old (version 2.5 or later is needed)")
        if exe and shutil.disk_usage(WORK).free < 2.5 * H * W * 12:
            self.warn("not enough disk space for StarNet")
            exe = None
        if exe:
            sky = np.median(self.small[self.valid], 0)
            f = (sky[1] / np.maximum(sky, 1e-9)).astype(np.float32)
            sample = b"".join(src.rows(c, y, y + 1)[0, ::97].tobytes() for c in range(3) for y in range(0, H, 97))
            out = os.path.join(WORK, hashlib.sha1(sample + str(src.shape).encode() + f.tobytes()).hexdigest()[:16] + ".fit")
            if not os.path.exists(out):
                self.run_starnet(exe, f, out)
            if os.path.exists(out):
                for n in os.listdir(WORK):                    # only the last picture is kept, so that trying again is quick
                    if n.endswith(".fit") and n != os.path.basename(out):
                        try:
                            os.remove(os.path.join(WORK, n))
                        except OSError:
                            pass
                self.starless = Scaled(Fits(out), 1 / f)
                return self.note("Stars separated with StarNet")
        self.progress("Separating the stars", .3)
        ok = ndi.binary_erosion(self.mid.min(-1) > 0, iterations=2, border_value=1)
        low, noise = simple_starless(self.mid, ok, self.st)
        self.starless = Soft(src, low, self.B, np.median(low[ok], 0), 60 * noise)
        self.note("Stars separated in the simple built-in way" + ("" if self.starnet == "no" else ". StarNet was not found: with it nebulae come out cleaner"))

    def run_starnet(self, exe, f, out):
        a, b = out[:-4] + "-in.fits", out[:-4] + "-out.fits"
        try:
            self.progress("StarNet: preparing", .2)
            write_fits(a, self.src.shape, lambda c, y0, y1: np.clip(self.src.rows(c, y0, y1) * f[c], 0, 1))
            self.child = p = subprocess.Popen([exe, "-i", a, "-o", b, "--linear", "--machine-progress"], cwd=WORK, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                              text=True, errors="replace", creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            tail = []
            for line in p.stdout:
                m = re.search(r'"percent":\s*([\d.]+)', line)
                if m:
                    self.progress(f"StarNet is separating the stars, {float(m[1]):.0f}%", .2 + .6 * float(m[1]) / 100)
                tail = (tail + [line.strip()])[-4:]
            p.wait()
            if self.stop:
                raise ValueError("Stopped")
            if p.returncode or not os.path.exists(b):
                self.warn("StarNet stopped with an error: " + " ".join(tail)[-300:])
            else:
                os.replace(b, out)
        finally:
            self.child = None
            for x in (a, b):
                if os.path.exists(x):
                    os.remove(x)

    # ---- step 6: noise, black point, strength of the stretch
    def region(self, y0, y1, x0=0, x1=None):
        """Nebula (balanced, gradient removed) and stars of a piece of the image, linear."""
        x1 = x1 or self.W
        take = lambda q: (q.block(y0, y1)[:, x0:x1] if hasattr(q, "block") else np.stack([q.rows(c, y0, y1)[:, x0:x1] for c in range(3)], -1)) * self.wb
        n = take(self.starless)
        S = np.maximum(take(self.src) - n, 0)
        n -= enlarge(self.grad, n.shape[:2], self.F, y0, x0)
        if self.fall is not None:
            up = enlarge(self.lift, n.shape[:2], self.F, y0, x0)[..., None]
            n *= up
            S *= up
        # StarNet leaves alternating light and dark pixels around the stars, sometimes several pixels away from them
        yy = ()
        if self.sigma and not isinstance(self.starless, Soft):
            near = ndi.maximum_filter(S.max(-1), 21) > 15 * self.sigma
            odd = (np.abs(n - ndi.uniform_filter(n, (5, 5, 1), mode="nearest")) > 2 * self.sigma).any(-1)
            yy, xx = np.nonzero(near & odd)
        if len(yy):
            win = np.lib.stride_tricks.sliding_window_view(np.pad(n, ((2, 2), (2, 2), (0, 0)), mode="edge"), (5, 5), (0, 1))
            for a in range(0, len(yy), 200000):
                i, j = yy[a:a + 200000], xx[a:a + 200000]
                m = np.median(win[i, j].reshape(len(i), 3, 25), -1)
                v = n[i, j]
                bad = (np.abs(v - m) > np.maximum(2.8 * self.sigma, .06 * np.abs(m))).any(-1)
                n[i[bad], j[bad]] = m[bad]
        return n, S

    def seen(self, y0, y1, x0=0, x1=None):
        return (np.max([self.src.rows(c, y0, y1)[:, x0:x1 or self.W] for c in range(3)], 0) > 0).astype(np.float32)

    KEEP_L = {1: 1.7, 2: 1.6, 4: 1.45, 8: 1.25, 16: 1.1, 32: 0.}
    KEEP_C = {1: 2.6, 2: 2.6, 4: 2.4, 8: 2.2, 16: 1.9, 32: 1.6}

    def levels(self):
        self.progress("Computing the starting values", .82)
        H, W = self.H, self.W
        q = self.q = 4 if W > 3000 else 2 if W > 1500 else 1
        self.white = self.full * float(self.wb.max())                      # saturated star after balancing
        self.sigma = 0.
        rows = [y for y in (H // 5, H // 2, 4 * H // 5)]
        tests = [self.region(y, min(y + 192, H))[0] for y in rows]
        good = [enlarge(self.valid.astype(np.float32), t.shape[:2], self.F, y) > .5 for t, y in zip(tests, rows)]
        raw = [np.stack([self.src.rows(c, y, min(y + 192, H)) * self.wb[c] for c in range(3)], -1) for y in rows]
        if self.fall is not None:
            raw = [a * enlarge(self.lift, a.shape[:2], self.F, y)[..., None] for a, y in zip(raw, rows)]
        fine = lambda many: float(np.median([mad((t[..., c] - ndi.gaussian_filter(t[..., c], 1.5))[g]) for t, g in zip(many, good) if g.sum() > 500 for c in range(3)] or [1e-5]))
        self.sigma = max(fine(tests), .5 * fine(raw))                                     # star removal can hide the noise of the sky, not cancel it
        h, w = H // q, W // q
        Q, S = np.empty((h, w, 3), np.float32), np.empty((h, w, 3), np.float32)
        self.land = np.ones((h, w), np.float32)                                          # 0 where the stack is masked, 1 in the sky
        self.code = np.empty((h * q, w * q), np.uint16)                                 # brightness of the stars at full size, as a logarithm
        self.unit = max(self.sigma / 50, 1e-9)

        b = 128                                                                          # local noise, in squares of this size: lens correction, horizon
        grain = np.full((H // b, W // b), np.nan, np.float32)                               # and borders with fewer frames make it uneven

        def strip(y):
            y1 = min(y + 256 // q, h)
            n, st = self.region(y * q, y1 * q)
            L = n @ LUM + (st @ LUM if isinstance(self.starless, Soft) else 0)
            d = np.abs(L - ndi.gaussian_filter(L, 1.5))
            for i in range(y * q // b, min(y1 * q // b, len(grain))):
                k = d[i * b - y * q:(i + 1) * b - y * q:2, :W // b * b].reshape(-1, W // b, b)[:, :, ::2]
                grain[i] = np.median(k, (0, 2))
            self.land[y:y1] = shrink(self.seen(y * q, y1 * q)[:, :w * q], q)
            Q[y:y1], S[y:y1] = shrink(n[:, :w * q], q), shrink(st[:, :w * q], q)
            self.code[y * q:y1 * q] = np.minimum(2600 * np.log2(1 + st[:, :w * q] @ LUM / self.unit), 65535)
        list(POOL.map(strip, range(0, h, 256 // q)))
        ok = enlarge(self.valid.astype(np.float32), (h, w), self.F / q) > .99
        whole = shrink(self.land[:len(grain) * b // q, :W // b * b // q], b // q) > .999
        self.grain = np.ones((1, 1), np.float32)
        if whole.sum() > 8 and np.median(grain[whole]) > 0:
            g = np.clip(grain / np.median(grain[whole]), .5, 6)
            g = fill_holes(np.where(whole, g, 1)[..., None].repeat(3, -1).astype(np.float32), whole)[..., 0]
            self.grain = np.maximum(ndi.median_filter(g, 3, mode="nearest"), 1)
        sky = ndi.binary_erosion(self.land > .999, iterations=max(1, 8 // q), border_value=1)
        if not sky.all():
            Q = fill_holes(Q, sky)                                                       # so that the edge of the landscape does not shine
        # black point: the darkest smooth areas, one value per channel
        soft = blur(Q, max(1., .01 * W / q))
        self.black = np.percentile(soft[ok], 2, axis=0).astype(np.float32)
        if self.across and self.colour != "keep" and self.F % q == 0:
            off = self.starlight(Q)
            self.grad += off / self.lift[..., None]
            off = enlarge(off, Q.shape[:2], self.F // q)
            Q, soft = Q - off, soft - off
            self.black = np.percentile(soft[ok], 2, axis=0).astype(np.float32)
            self.note("False colours removed from the Milky Way: over several degrees it has the colour of its stars")
        typical = float(np.median((soft[ok] - self.black) @ LUM))
        self.beta = max(1.2 * typical, 3.5 * self.sigma)
        size = max(3, round(40 * self.W / 7752 / q))                                   # brightest thing wider than a star
        peak = float(ndi.grey_opening((Q + S - self.black) @ LUM * ok, (size, size)).max())
        self.top = float(np.clip(4 * peak, 300 * self.beta, max(.56 * self.white, 300 * self.beta)))
        self.span = math.asinh(self.top / self.beta)
        self.typical = max(math.asinh(typical / self.beta) / self.span, 1e-3)
        # very bright cores belong to the nebula, even if they were taken for stars
        T = np.arcsinh(np.maximum((Q - self.black) @ LUM, 0) / self.beta) / self.span
        heart = smoothstep((blur(T, 6 / q) - .74) / .1).astype(np.float32)[..., None]
        size = max(3, round(28 * self.W / 7752 / q))                                   # only the light wider than a star goes back: the stars inside stay stars
        wide = np.stack([ndi.gaussian_filter(ndi.grey_opening(S[..., c], (size, size), mode="nearest"), size / 4) for c in range(3)], -1) if heart.max() > 0 else 0 * S
        self.back = np.minimum(wide * heart, S)
        self.point = 1 - (self.back @ LUM) / np.maximum(S @ LUM, 1e-9)
        self.Q, self.S = Q + self.back, S - self.back
        L = self.code[::3, ::3][ok[:, :].repeat(q, 0).repeat(q, 1)[::3, ::3]]
        p99, p999 = (self.unit * (2 ** (np.percentile(L, x) / 2600) - 1) for x in (99, 99.9))
        self.star_ref = float(max(math.sqrt(max(.21 * p99, 1e-9) * max(.0154 * p999, 1e-9)), 25 * self.sigma))
        # noise of every layer
        self.scale = float(np.clip(W / 4098, .35, 2))
        self.fine = [x for x in (1, 2, 4) if x <= q] if q > 1 else []
        self.wide = [x for x in (1, 2, 4, 8, 16, 32) if x * q <= 32]
        lum = lambda n: (lambda L: np.concatenate([L[..., None], n - L[..., None]], -1))(n @ LUM)

        def noise(blocks, sizes):
            out = []
            cur = [lum(b) for b in blocks]
            for sg in sizes:
                nx = [ndi.gaussian_filter(b, (sg, sg, 0), mode="nearest", truncate=3) for b in cur]
                out.append([float(np.median([mad((b - x)[..., c][::2, ::2]) for b, x in zip(cur, nx)])) for c in range(4)])
                cur = nx
            return np.array(out).reshape(-1, 4).T
        self.fine_noise = noise([t - enlarge(shrink(np.pad(t, ((0, -t.shape[0] % q), (0, -t.shape[1] % q), (0, 0)), mode="edge"), q), t.shape[:2], q) for t in tests], self.fine) if self.fine else None
        self.wide_noise = noise([Q], self.wide)
        self.clean_at = None
        self.kind_factors = KINDS[self.kind][1] if self.kind else {}
        if self.kind:
            self.note(f"Settings for: {KINDS[self.kind][0].lower()}")

    def starlight(self, Q):
        """Below the Milky Way the sky is a guess made colour by colour, and its error looks like a cloud of false colour.
        From afar the Milky Way has the colour of its stars, which is known: what departs from it over several degrees is not real."""
        h, w = self.grad.shape[:2]
        y, x = np.mgrid[0:h, 0:w]
        d = self.cam.look((np.stack([x.ravel(), y.ravel()], 1) + .5) * self.F / self.B) @ self.cam.R.T
        north, zero = unit(np.array([192.8595]), np.array([27.1283]))[0], unit(np.array([266.405]), np.array([-28.936]))[0]     # pole and centre of the Galaxy
        lat = np.degrees(np.arcsin(np.clip(np.abs(d @ north), 0, 1))).reshape(h, w)
        lon = np.degrees(np.arctan2(d @ np.cross(north, zero), d @ zero)).reshape(h, w)
        n = shrink(Q, self.F // self.q)[:h, :w] - self.black
        n = np.pad(n, ((0, h - n.shape[0]), (0, w - n.shape[1]), (0, 0)), mode="edge")
        wide, floor = 3 * math.radians(self.cam.f * self.B / self.F), .08 * np.percentile(n[self.valid & (lat < 10)] @ LUM, 80)      # 3 degrees
        off = np.zeros((h, w, 3), np.float32)
        for c, colour in zip((0, 2), BAND):
            e = n[..., c] - np.interp(lon, np.arange(12) * 30, colour, period=360) * n[..., 1]
            rest, q = e, self.valid
            for _ in range(5):                                          # glowing hydrogen really has another colour: left out
                near = np.maximum(blur(q.astype(np.float32), wide), 1e-3)
                s = blur(np.where(q, e, 0).astype(np.float32), wide) / near
                s = s + blur(np.where(q, e - s, 0).astype(np.float32), wide) / near
                rest = e - s
                q = self.valid & (np.abs(rest) < max(2.5 * mad(rest[q]), floor))
            off[..., c] = s
        return off * smoothstep((19 - lat) / 7)[..., None].astype(np.float32)

    def rough(self, shape, px, y0=0, x0=0):
        return enlarge(self.grain, shape, 128 // px, y0, x0) if self.grain.size > 1 else np.float32(1)

    def denoise(self, n, sizes, px, noise, amount, L, rough):
        lum = n @ LUM
        gain = rough * np.sqrt(1 + np.maximum(ndi.gaussian_filter(L, 1.), 0) / max(self.level, 50 * self.sigma))
        lum2 = planes(lum, sizes, [self.KEEP_L[x * px] * amount for x in sizes], noise[0], gain)
        return lum2[..., None] + np.stack([planes(n[..., c] - lum, sizes, [self.KEEP_C[x * px] * amount for x in sizes], noise[c + 1], gain) for c in range(3)], -1)

    def clean(self, amount):
        """The reduced image without noise (kept until the noise setting changes)."""
        if self.clean_at != amount:
            q = self.q
            n = self.Q
            lum = n @ LUM
            gain = self.rough(lum.shape, q) * np.sqrt(1 + np.maximum(blur(lum, 2), 0) / max(self.level, 50 * self.sigma))
            jobs = [(lum, self.KEEP_L, self.wide_noise[0])] + [(n[..., c] - lum, self.KEEP_C, self.wide_noise[c + 1]) for c in range(3)]
            r = list(POOL.map(lambda j: planes(j[0], self.wide, [j[1][x * q] * amount for x in self.wide], j[2], gain), jobs))
            self.Qc = r[0][..., None] + np.stack(r[1:], -1)
            self.p = max(1, round(self.W / q / 970))
            self.tiny, self.tiny_s, self.tiny_land = shrink(self.Qc, self.p), shrink(self.S, self.p), shrink(self.land, self.p)[..., None]
            self.clean_at = amount
        return self.Qc

    # ---- the look
    def tone(self, n, P, px, maps=None):
        """Linear nebula -> picture. px = size of these pixels in pixels of the image. maps = blurred copies made on the reduced image."""
        k = self.kind_factors
        n = (n - self.black) * np.array([1 + .0025 * P["temperature"], 1 - .002 * P["tint"], 1 - .0025 * P["temperature"]], np.float32)
        half = (n[..., 0] + n[..., 2]) / 2                                       # very few things in the sky are green
        n[..., 1] -= min(1., .85 * P["green"] / 100 * k.get("green", 1)) * np.maximum(n[..., 1] - half, 0)
        c = np.clip((n.max(-1) - .29 * self.white) / (.22 * self.white), 0, 1)[..., None]          # saturated areas have no colour
        n = n * (1 - c) + n.max(-1, keepdims=True) * c * .95
        L = n @ LUM
        L = .5 * (L + np.sqrt(L * L + (.65 * self.sigma) ** 2))
        T = (np.arcsinh(L / self.beta) / self.span).astype(np.float32)
        new, old = [], iter(maps or ())

        def wide(sg):
            if maps is not None:
                return next(old)
            new.append(blur(T, sg * self.scale / px))
            return new[-1]
        hdr = min(.62 * P["cores"] / 100, 1.1)
        b = wide(9)
        T = T - hdr * np.maximum(b - .56, 0) + .9 * hdr * np.clip((b - .56) / .2, 0, 1) * (T - b)
        for sg, am in ((5, .33), (18, .55), (70, .5)):
            T = T + am * P["contrast"] / 100 * np.clip(T * 5, .15, 1) * .1 * np.tanh((T - wide(sg)) / .1)
        goal = .062 * 2 ** ((100 - P["darkness"]) / 50)
        T = np.clip(T, 0, 1.05) ** float(np.clip(math.log(goal) / math.log(self.typical), .75, 2.8))
        lift = .55 * P["clouds"] / 100 * k.get("clouds", 1)
        T = T * (1 + lift * np.exp(-(np.log(np.maximum(T, 1e-4) / .13) / .62) ** 2))
        eps = 1.8 * self.sigma + .1 * self.beta
        col = (np.maximum(n, 0) + eps) / (L[..., None] + eps)
        vivid = P["colour"] / 100 * k.get("colour", 1)
        sat = (1 + .85 * vivid if vivid >= 1 else 1.85 * vivid) * (1 - .35 * np.clip((T - .5) / .4, 0, 1))
        col = np.clip(1 + sat[..., None] * (col - 1), 0, 3.2)
        col /= np.maximum(col @ LUM, 1e-3)[..., None]
        o = T[..., None] * col
        m = np.maximum(o.max(-1, keepdims=True), 1e-6)
        return np.clip(np.where(m > .93, o * ((.93 + .07 * np.tanh((m - .93) / .07)) / m), o), 0, 1).astype(np.float32), new

    def star_curve(self, L, P):
        f = self.kind_factors
        t = np.arcsinh(np.maximum(L - .28 * self.star_ref * P["faint_stars"] / 100 * f.get("faint_stars", 1), 0) / self.star_ref) / math.asinh(.56 * self.white / self.star_ref)
        return np.clip(t * .92 * P["stars"] / 100 * f.get("stars", 1), 0, 1) ** 1.25

    def star_colour(self, S, sg, P):
        S = S * np.array([1 + .0025 * P["temperature"], 1 - .002 * P["tint"], 1 - .0025 * P["temperature"]], np.float32)
        lo, half = np.minimum(S[..., 0], S[..., 2]), (S[..., 0] + S[..., 2]) / 2
        S[..., 1] = np.clip(S[..., 1], lo + .25 * (half - lo), half)                     # stars are neither green nor purple
        ok = S.max(-1) < .34 * self.white                                                 # the colour of saturated stars comes from their edge
        a = blur(S * ok[..., None], sg)
        eps = .8 * self.sigma
        return np.clip(1 + 1.5 * P["colour"] / 100 * ((a + eps) / ((a @ LUM)[..., None] + eps) - 1), 0, 2.6), S

    @staticmethod
    def join(neb, T, col):
        st = np.clip(T[..., None] * (1 + (col - 1) * (1 - T[..., None] ** 2)), 0, 1)
        return 1 - (1 - neb) * (1 - st), st

    def preview(self, P, mode="result"):
        a = self.whole(P, mode)
        y0, y1, x0, x1 = self.box
        h, w = a.shape[0] / self.H, a.shape[1] / self.W
        return a[math.ceil(y0 * h):int(y1 * h), math.ceil(x0 * w):int(x1 * w)] if self.box != (0, self.H, 0, self.W) else a

    def whole(self, P, mode):
        P = {**DEFAULTS, **P}
        if mode == "before":
            a = self.small
            m = np.median(a[self.valid], 0)
            sg = np.array([mad(a[..., c][self.valid]) for c in range(3)])
            x = np.clip((a - (m - 2.8 * sg)) / np.maximum(1 - (m - 2.8 * sg), 1e-6), 0, 1)
            b = 2.8 * sg.mean() / (1 - m.mean())
            k = (.2 - 1) * b / ((2 * .2 - 1) * b - .2)
            return ((k - 1) * x / ((2 * k - 1) * x - k)).astype(np.float32)
        if mode == "gradient":
            a = self.grad - self.grad[self.valid].min(0)
            return np.clip(a / max(np.percentile(a[self.valid], 99.5), 1e-9) * .8 + .05, 0, 1)
        self.clean(P["noise"] / 100)
        neb = self.tone(self.tiny, P, self.q * self.p)[0] * self.tiny_land
        if mode == "starless":
            return neb
        f = self.q * self.p
        table = self.star_curve(self.unit * (2 ** (np.arange(65536) / 2600) - 1), P).astype(np.float32)
        h, w = neb.shape[:2]
        T = np.empty((h, w), np.float32)

        def strip(y):
            y1 = min(y + 32, h)
            T[y:y1] = table[self.code[y * f:y1 * f, :w * f]].reshape(y1 - y, f, w, f).mean((1, 3))
        list(POOL.map(strip, range(0, h, 32)))
        T *= shrink(self.point, self.p)[:h, :w] * self.tiny_land[..., 0]
        col, _ = self.star_colour(self.tiny_s, .6, P)
        o, st = self.join(neb, T, col)
        return st if mode == "stars" else o

    def finish(self, P, y0, y1, x0, x1, maps):
        """A piece of the finished picture at full size: result, nebula, stars."""
        q, pad = self.q, 32
        a, b, c, d = max(0, y0 - pad) // q * q, min(self.H, y1 + pad), max(0, x0 - pad) // q * q, min(self.W, x1 + pad)
        n, S = self.region(a, b, c, d)
        up = lambda m: enlarge(m, (b - a, d - c), q, a, c)
        back = up(self.back)
        full, S = n + back, np.maximum(S - back, 0)
        land = self.seen(y0, y1, x0, x1)
        smooth = up(self.Qc)
        if self.fine:
            n = smooth + self.denoise(full - up(self.Q), self.fine, 1, self.fine_noise, P["noise"] / 100, smooth @ LUM, self.rough(full.shape[:2], 1, a, c))
        else:
            n = smooth
        cut = (slice(y0 - a, y1 - a), slice(x0 - c, x1 - c))
        neb = self.tone(n[cut], P, 1, [up(m)[cut] for m in maps])[0] * land[..., None]
        col, S = self.star_colour(S, 1.8, P)
        o, st = self.join(neb, self.star_curve(S[cut] @ LUM, P) * land, col[cut])
        return o, neb, st

    def maps(self, P):
        self.clean(P["noise"] / 100)
        return self.tone(self.Qc, P, self.q)[1]

    def close_up(self, P, x, y, w, h, mode="result"):
        """The real pixels around a point (x, y from 0 to 1)."""
        P = {**DEFAULTS, **P}
        a, b, c, d = self.box
        w, h = min(w, d - c), min(h, b - a)
        x0, y0 = int(np.clip(c + x * (d - c) - w / 2, c, d - w)), int(np.clip(a + y * (b - a) - h / 2, a, b - h))
        o, neb, st = self.finish(P, y0, y0 + h, x0, x0 + w, self.maps(P))
        return {"starless": neb, "stars": st}.get(mode, o)

    def render(self, P, files=(), to_siril=False):
        """Computes the whole picture at full size. files = list of (kind, writer) with kind result, starless or stars."""
        P = {**DEFAULTS, **P}
        top, end, x0, x1 = self.box if not to_siril else (0, self.H, 0, self.W)           # Siril trims by itself, to keep the position in the sky right
        H, W = end - top, x1 - x0
        self.progress("Preparing the final image", .02)
        maps = self.maps(P)
        out = np.empty((3, H, W), np.float32) if to_siril else None
        todo = list(range(0, H, 256))
        for i in range(0, len(todo), 3):                 # three strips at a time, to keep memory low
            for y0, r in zip(todo[i:i + 3], POOL.map(lambda y: self.finish(P, top + y, top + min(y + 256, H), x0, x1, maps), todo[i:i + 3])):
                r = dict(zip(("result", "starless", "stars"), r))
                as16 = {k: (np.clip(r[k], 0, 1) * 65535 + .5).astype(np.uint16) for k in {k for k, _ in files}}
                for k, f in files:
                    f.write(as16[k])
                if out is not None:
                    a = r["result"]
                    out[:, H - y0 - len(a):H - y0] = a[::-1].transpose(2, 0, 1)
            self.progress("Final image", .05 + .95 * min(1, (i + 3) / len(todo)))
        for _, f in files:
            f.close()
        return out

    @property
    def size(self):
        y0, y1, x0, x1 = self.box
        return x1 - x0, y1 - y0

    def save(self, P, folder, name, layers=False, png=False, jpeg=False):
        os.makedirs(folder, exist_ok=True)
        W, H = self.size
        at = lambda tail: free_name(os.path.join(folder, name + tail))
        files = [("result", Tiff16(at("_stretched.tif"), W, H))]
        if png:
            files.append(("result", Png16(at("_stretched.png"), W, H)))
        if jpeg:
            files.append(("result", Jpeg(at("_stretched.jpg"), W, H)))
        if layers:
            files += [("starless", Tiff16(at("_starless.tif"), W, H)), ("stars", Tiff16(at("_stars.tif"), W, H))]
        self.render(P, files)
        return [f.path for _, f in files]


# ------------------------------------------------------------------ Siril side
class Siril:
    """Thin wrapper, so that the script also works on files without Siril running."""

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
        px = Pixels(self.api.get_image_pixeldata())
        try:
            px.history = " ".join(self.api.get_image_history() or [])
        except Exception:
            pass
        try:
            k = self.api.get_image_keywords()
            px.focal, px.pixel = float(k.focal_length or 0) or None, float(k.pixel_size_x or 0) or None
        except Exception:
            pass
        return px

    def log(self, msg, kind=""):
        if self.api is None:
            print(msg, flush=True)
        else:
            c = {"warn": s.LogColor.SALMON, "ok": s.LogColor.GREEN, "err": s.LogColor.RED}.get(kind, s.LogColor.DEFAULT)
            self.api.log("[Auto Stretch] " + msg, c)

    def progress(self, msg, p):
        if self.api is None and sys.stdout is not None and sys.stdout.isatty():
            print(f"\r{msg[:70]:70}", end="\r", flush=True)
        if self.api is not None:
            try:
                self.api.update_progress(msg, min(max(p, 0.), 1.))
            except Exception:
                pass

    def put(self, engine, P):
        img = engine.render(P, (), True)
        with self.api.image_lock():
            self.api.undo_save_state("Auto Stretch " + VERSION)
            self.api.set_image_pixeldata(img)
        if engine.size != (engine.W, engine.H):
            self.api.cmd("crop", *map(str, (engine.box[2], engine.box[0], *engine.size)))


def companion(path):
    """starless_X.fit next to X.fit, as Siril names it."""
    d, n = os.path.split(path or "")
    p = os.path.join(d, "starless_" + n)
    return p if n and not n.lower().startswith("starless_") and os.path.isfile(p) else None


def run_headless(a, siril):
    P = json.loads(a.params)
    unknown = set(P) - set(DEFAULTS)
    if unknown:
        raise ValueError(f"Unknown setting '{sorted(unknown)[0]}'. Available: " + ", ".join(DEFAULTS))
    if a.image:
        src, path = read_image(a.image), os.path.abspath(a.image)
    elif siril.loaded:
        src, path = siril.source(), siril.path()
    else:
        raise ValueError("No image: give a file, or open one in Siril")
    if path and os.path.basename(path).lower().startswith("starless_"):
        raise ValueError("This is a starless image. Open the stack with its stars, and give this one with --starless")
    e = Engine(src, a.target, a.focal, a.pixel, read_image(a.starless) if a.starless else None, a.starnet, a.colours, a.gradient, siril.log, siril.progress, a.borders)
    e.analyse()
    to_siril = siril.loaded and not a.image
    if to_siril:
        siril.put(e, P)
        siril.log("Result loaded in Siril (save it under a new name).", "ok")
    if a.output or not to_siril:
        name = os.path.splitext(os.path.basename(path or "stack"))[0]
        for f in e.save(P, a.output or os.path.dirname(path or os.getcwd()), name, a.layers, a.png, a.jpeg):
            siril.log("Saved " + f, "ok")


# ------------------------------------------------------------------ window
def run_gui(siril, a, on_ready=None):
    from PyQt6 import QtCore, QtGui, QtWidgets
    Qt = QtCore.Qt

    class View(QtWidgets.QWidget):
        """Preview. A click goes to the real pixels of that point and back."""
        clicked = QtCore.pyqtSignal(float, float)

        def __init__(self):
            super().__init__()
            self.img, self.real = None, False
            self.setMinimumSize(520, 380)

        def set_image(self, rgb, real):
            v = (np.clip(rgb, 0, 1) * 255 + .5).astype(np.uint8).copy(order="C")
            self.img = QtGui.QImage(v.data, v.shape[1], v.shape[0], v.shape[1] * 3, QtGui.QImage.Format.Format_RGB888).copy()
            self.real = real
            self.setCursor(Qt.CursorShape.PointingHandCursor)
            self.update()

        def box(self):
            k = 1 / self.devicePixelRatioF() if self.real else min(self.width() / self.img.width(), self.height() / self.img.height())
            w, h = self.img.width() * k, self.img.height() * k
            return QtCore.QRectF((self.width() - w) / 2, (self.height() - h) / 2, w, h)

        def paintEvent(self, ev):
            p = QtGui.QPainter(self)
            p.fillRect(self.rect(), QtGui.QColor("#101114"))
            if self.img is None:
                p.setPen(QtGui.QColor("#9aa0aa"))
                p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "Choose a linear stack (FITS, TIFF) or drop it here,\nthen press \"Compute automatically\"")
                return
            p.setRenderHint(QtGui.QPainter.RenderHint.SmoothPixmapTransform, not self.real)
            p.drawImage(self.box(), self.img)

        def mousePressEvent(self, ev):
            if self.img is not None and self.box().contains(ev.position()):
                b, q = self.box(), ev.position()
                self.clicked.emit((q.x() - b.x()) / b.width(), (q.y() - b.y()) / b.height())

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
            self.setWindowTitle(f"Auto Stretch {VERSION}")
            self.setAcceptDrops(True)
            free = QtGui.QGuiApplication.primaryScreen().availableGeometry()
            self.resize(min(1280, free.width()), min(820, free.height() - 40))        # small laptop screens, title bar included
            self.engine, self.job, self.from_siril, self.point, self.running = None, None, False, None, None
            self.setStyleSheet("""
                QWidget{background:#1b1d22;color:#e4e6ea;font-size:13px}
                QLineEdit,QComboBox{background:#101114;border:1px solid #3a3e47;border-radius:4px;padding:4px}
                QComboBox QAbstractItemView{background:#101114;selection-background-color:#383d47}
                QPushButton{background:#2d3139;border:1px solid #444955;border-radius:5px;padding:7px 10px}
                QPushButton:hover{background:#383d47} QPushButton:disabled{color:#6d727c;background:#23262c}
                QPushButton#main{background:#c98a2e;color:#15161a;font-weight:600;border:none} QPushButton#main:hover{background:#dc9b3d}
                QPushButton#main:disabled{background:#5a482b;color:#15161a}
                QPushButton#mode:checked{background:#ffbe5a;color:#15161a} QPushButton#more{text-align:left;border:none;background:transparent;color:#9fb4d6;padding:3px 0}
                QLabel#h{color:#ffbe5a;font-weight:600;padding-top:6px} QScrollArea{border:none}
                QScrollBar:vertical{background:#1b1d22;width:8px;margin:0} QScrollBar::handle:vertical{background:#444955;border-radius:4px;min-height:30px}
                QScrollBar::add-line,QScrollBar::sub-line,QScrollBar::add-page,QScrollBar::sub-page{height:0;background:none}
                QCheckBox::indicator{width:13px;height:13px;border:1px solid #6d727c;border-radius:3px;background:#101114} QCheckBox::indicator:checked{background:#ffbe5a}
                QSlider::groove:horizontal{height:4px;background:#3a3e47;border-radius:2px}
                QSlider::handle:horizontal{width:14px;margin:-6px 0;border-radius:7px;background:#ffbe5a}""")
            root = QtWidgets.QHBoxLayout(self)
            side, panel = QtWidgets.QVBoxLayout(), QtWidgets.QWidget()
            L = QtWidgets.QVBoxLayout(panel)
            L.setContentsMargins(0, 0, 8, 0)
            L.setSpacing(5)
            scroll = QtWidgets.QScrollArea()                    # on a small screen the settings scroll, the buttons below stay
            scroll.setWidget(panel)
            scroll.setWidgetResizable(True)
            scroll.setFixedWidth(352)
            scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            side.addWidget(scroll, 1)
            head = lambda t: (lambda q: (q.setObjectName("h"), L.addWidget(q)))(QtWidgets.QLabel(t))
            head("Image")
            self.files = {}

            def file_row(box, key, label, tip, hint=""):
                box.addWidget(QtWidgets.QLabel(label))
                row, e, b = QtWidgets.QHBoxLayout(), QtWidgets.QLineEdit(), QtWidgets.QPushButton("Browse")
                e.setToolTip(tip)
                e.setPlaceholderText(hint)
                b.clicked.connect(lambda _, k=key: self.browse(k))
                row.addWidget(e); row.addWidget(b)
                box.addLayout(row)
                self.files[key] = e
            file_row(L, "stack", "Linear stack", "The stack with its stars, not stretched, better without background extraction")
            L.addWidget(QtWidgets.QLabel("Target (optional)"))
            self.target = QtWidgets.QComboBox()
            self.target.setEditable(True)
            self.target.setInsertPolicy(QtWidgets.QComboBox.InsertPolicy.NoInsert)
            self.target.addItem("Automatic")
            self.target.addItems([k[0] for k in KINDS.values()])
            self.target.insertSeparator(self.target.count())
            self.target.addItems(sorted(r[0] for r in TARGETS))
            self.target.setToolTip("What is in the picture: a kind of subject, a name such as Rosette, a number such as M31, or a position such as 83.8 -5.4.\nLeft on Automatic, it is recognised from the stars.")
            self.target.completer().setFilterMode(Qt.MatchFlag.MatchContains)
            L.addWidget(self.target)
            self.more = QtWidgets.QPushButton("▸ More options")
            self.more.setObjectName("more")
            self.more.setCheckable(True)
            L.addWidget(self.more)
            extra = QtWidgets.QWidget()
            X = QtWidgets.QVBoxLayout(extra)
            X.setContentsMargins(0, 0, 0, 0)
            X.setSpacing(5)
            self.more.toggled.connect(lambda on: (extra.setVisible(on), self.more.setText(("▾" if on else "▸") + " More options")))
            file_row(X, "starless", "Starless image", "The same linear stack after StarNet or StarXTerminator. The stars are obtained from the difference", "made by the script")
            file_row(X, "starnet", "StarNet program", "Only needed if the script does not find it. Write \"no\" to use the simple built-in way", "searched automatically")
            row = QtWidgets.QHBoxLayout()
            self.numbers = {}
            for key, label, tip in (("focal", "Focal length (mm)", "Needed only if it is not in the file"), ("pixel", "Pixel (µm)", "Pixel size of the camera, needed only if it is not in the file")):
                e = QtWidgets.QLineEdit()
                e.setPlaceholderText("from file")
                e.setToolTip(tip)
                row.addWidget(QtWidgets.QLabel(label)); row.addWidget(e)
                self.numbers[key] = e
            X.addLayout(row)
            self.choice = {}
            for key, label, items in (("colours", "Colours", (("Balance on the stars", "auto"), ("Keep as they are", "keep"))),
                                      ("gradient", "Sky gradient", (("Automatic", "auto"), ("Gentle: a slope", "gentle"), ("Strong: all sides", "strong"), ("Do not remove", "off"))),
                                      ("borders", "Noisy borders", (("Trim", "trim"), ("Keep", "keep")))):
                row, c = QtWidgets.QHBoxLayout(), QtWidgets.QComboBox()
                for t, v in items:
                    c.addItem(t, v)
                row.addWidget(QtWidgets.QLabel(label)); row.addWidget(c, 1)
                X.addLayout(row)
                self.choice[key] = c
            L.addWidget(extra)
            extra.setVisible(False)
            self.auto = QtWidgets.QPushButton("Compute automatically")
            self.auto.setObjectName("main")
            self.auto.clicked.connect(self.analyse)
            L.addWidget(self.auto)
            head("Fine tuning")
            self.sl = {}
            for key, label, lo, hi, tip in (
                    ("darkness", "Sky darkness", 0, 200, "Higher = darker background"), ("clouds", "Faint clouds and dust", 0, 250, "Lifts what is just above the sky"),
                    ("contrast", "Contrast of the details", 0, 250, ""), ("cores", "Bright cores", 0, 175, "Higher = more detail inside bright areas"),
                    ("colour", "Colour intensity", 0, 220, ""), ("green", "Green removal", 0, 117, "Lower it for comets and blue-green nebulae"),
                    ("noise", "Noise reduction", 0, 250, "Click the picture to see its effect on the real pixels"),
                    ("stars", "Star brightness", 0, 130, ""), ("faint_stars", "Faint star reduction", 0, 500, "Higher = fewer tiny stars, clearer clouds"),
                    ("temperature", "Temperature (cool / warm)", -100, 100, ""), ("tint", "Tint (green / magenta)", -100, 100, "")):
                row, num = QtWidgets.QHBoxLayout(), QtWidgets.QLabel(str(DEFAULTS[key]))
                row.addWidget(QtWidgets.QLabel(label)); row.addStretch(1); row.addWidget(num)
                q = QtWidgets.QSlider(Qt.Orientation.Horizontal)
                q.setRange(lo, hi); q.setValue(DEFAULTS[key]); q.setToolTip(tip)
                q.valueChanged.connect(lambda v, n=num: (n.setText(str(v)), self.later()))
                L.addLayout(row); L.addWidget(q)
                self.sl[key] = q
            b = QtWidgets.QPushButton("Reset to automatic values")
            b.clicked.connect(lambda: [self.sl[k].setValue(v) for k, v in DEFAULTS.items()])
            L.addWidget(b)
            L.addStretch(1)
            row = QtWidgets.QHBoxLayout()
            self.also = {}
            for key, label, tip in (("png", "PNG", "16 bits"), ("jpeg", "JPEG", "Quality 97"), ("layers", "Layers", "Starless and stars as separate TIFFs: put the stars above with the Screen blend mode")):
                c = self.also[key] = QtWidgets.QCheckBox(label)
                c.setToolTip(tip)
                row.addWidget(c)
            row.insertWidget(0, QtWidgets.QLabel("Also:"))
            row.addStretch(1)
            side.addLayout(row)
            row = QtWidgets.QHBoxLayout()
            self.apply, self.keep = QtWidgets.QPushButton("Apply in Siril"), QtWidgets.QPushButton("Save 16-bit TIFF")
            self.keep.setObjectName("main")
            self.apply.clicked.connect(lambda: self.export(True))
            self.keep.clicked.connect(lambda: self.export(False))
            row.addWidget(self.apply); row.addWidget(self.keep, 1)
            side.addLayout(row)
            root.addLayout(side)
            right, bar = QtWidgets.QVBoxLayout(), QtWidgets.QHBoxLayout()
            self.modes = QtWidgets.QButtonGroup(self)
            self.names = ("before", "result", "starless", "stars", "gradient")
            for i, (t, tip) in enumerate((("Before", "The stack with a plain stretch"), ("Result", ""), ("Without stars", ""), ("Stars", ""), ("Sky gradient", "What was removed from the sky"))):
                b = QtWidgets.QPushButton(t)
                b.setObjectName("mode"); b.setCheckable(True); b.setToolTip(tip); b.setChecked(i == 1)
                self.modes.addButton(b, i)
                bar.addWidget(b)
            self.modes.idToggled.connect(lambda i, on: on and self.later())
            bar.addStretch(1)
            self.hint = QtWidgets.QLabel("")
            bar.addWidget(self.hint)
            right.addLayout(bar)
            self.view = View()
            self.view.clicked.connect(self.zoom)
            right.addWidget(self.view, 1)
            self.msg = QtWidgets.QLabel("")
            self.msg.setWordWrap(True)
            self.msg.setTextFormat(Qt.TextFormat.PlainText)
            self.msg.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            right.addWidget(self.msg)
            root.addLayout(right, 1)
            self.timer = QtCore.QTimer(self, singleShot=True, interval=120, timeout=self.draw)
            self.buttons()
            if a.image:
                self.set_stack(os.path.abspath(a.image))
            elif siril.loaded:
                self.from_siril = True
                self.files["stack"].setText(siril.path() or "(image open in Siril)")
                self.files["stack"].setReadOnly(True)
            if a.target:
                self.target.setEditText(a.target)
            for k, v in (("starless", a.starless), ("starnet", "" if a.starnet == "auto" else a.starnet)):
                self.files[k].setText(v or "")
            for k, v in (("focal", a.focal), ("pixel", a.pixel)):
                self.numbers[k].setText(f"{v:g}" if v else "")
            for k, v in (("colours", a.colours), ("gradient", a.gradient), ("borders", a.borders)):
                self.choice[k].setCurrentIndex(self.choice[k].findData(v))
            for k, v in json.loads(a.params).items():
                if k in self.sl:
                    self.sl[k].setValue(int(v))

        # ---- small things
        def params(self):
            return {k: q.value() for k, q in self.sl.items()}

        def mode(self):
            return self.names[self.modes.checkedId()]

        def buttons(self):
            busy, ready = self.job is not None, self.engine is not None
            self.auto.setEnabled(not busy)
            self.keep.setEnabled(not busy and ready)
            self.apply.setEnabled(not busy and ready and self.from_siril)
            self.apply.setToolTip("" if self.from_siril else "Available when the stack is the image open in Siril")

        def say(self, text, warn=False):
            self.msg.setStyleSheet("color:#ffb38a" if warn else "")
            self.msg.setText(text)

        def set_stack(self, p):
            self.from_siril = False
            self.files["stack"].setReadOnly(False)
            self.files["stack"].setText(p)
            self.files["starless"].setText("")
            self.engine = None
            self.buttons()

        def browse(self, key):
            if key == "starnet":
                p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Choose the StarNet program", "")
            else:
                p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Choose the file", os.path.dirname(self.files["stack"].text()), "Linear images (*.fit *.fits *.fts *.tif *.tiff)")
            if p:
                self.set_stack(p) if key == "stack" else self.files[key].setText(p)

        def dragEnterEvent(self, ev):
            if ev.mimeData().hasUrls() and self.job is None:
                ev.acceptProposedAction()

        def dropEvent(self, ev):
            p = ev.mimeData().urls()[0].toLocalFile()
            if p:
                self.set_stack(p)

        def start(self, fn, then):
            if self.job is not None:
                return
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

        # ---- the work
        def analyse(self):
            f = {k: e.text().strip() for k, e in self.files.items()}
            if not self.from_siril and not f["stack"]:
                return self.say("Choose the linear stack first.", True)
            try:
                num = {k: float(e.text().replace(",", ".")) if e.text().strip() else None for k, e in self.numbers.items()}
            except ValueError:
                return self.say("Focal length and pixel size must be numbers.", True)
            target, how, from_siril = self.target.currentText(), {k: c.currentData() for k, c in self.choice.items()}, self.from_siril

            def work(note):
                src = siril.source() if from_siril else read_image(f["stack"])
                e = Engine(src, target, num["focal"], num["pixel"], read_image(f["starless"]) if f["starless"] else None, f["starnet"] or "auto", how["colours"], how["gradient"],
                           siril.log, lambda m, p: (note(m + "…"), siril.progress(m, p)), how["borders"])
                self.running = e
                return e.analyse()

            def ok(e):
                self.engine, self.point, self.running = e, None, None
                self.draw()
                self.say("\n".join(e.report + ["Attention: " + w for w in e.warnings]), bool(e.warnings))
                if on_ready:
                    on_ready(self)
            self.start(work, ok)

        def later(self):
            self.timer.start()

        def zoom(self, x, y):
            self.point = None if self.point else (x, y)
            self.draw()

        def draw(self):
            if self.engine is None:
                return
            if self.job is not None:
                return self.later()
            try:
                m, r = self.mode(), self.view.devicePixelRatioF()
                if self.point and m in ("result", "starless", "stars"):
                    self.view.set_image(self.engine.close_up(self.params(), *self.point, int(self.view.width() * r), int(self.view.height() * r), m), True)
                    self.hint.setText("Real pixels. Click to go back")
                else:
                    self.view.set_image(self.engine.preview(self.params(), m), False)
                    self.hint.setText("Click the picture to see the real pixels" if m in ("result", "starless", "stars") else "")
            except Exception as e:
                self.say("Error: " + (str(e) or type(e).__name__), True)

        def export(self, to_siril):
            e, P, also = self.engine, self.params(), {k: c.isChecked() for k, c in self.also.items()}
            path, folder = self.files["stack"].text(), None
            if not to_siril:
                folder = QtWidgets.QFileDialog.getExistingDirectory(self, "Where to save", os.path.dirname(path))
                if not folder:
                    return
            name = os.path.splitext(os.path.basename(path))[0] or "stack"

            def work(note):
                e.progress = lambda m, p: (note(f"{m}… {min(p, 1) * 100:.0f}%"), siril.progress(m, p))
                if to_siril:
                    siril.put(e, P)
                    return []
                return e.save(P, folder, name, **also)
            self.start(work, lambda files: self.say("Applied in Siril. Save it under a new name; Undo brings the stack back (twice if the borders were trimmed)." if to_siril
                                                    else "Saved in " + folder + ": " + ", ".join(os.path.basename(x) for x in files)))

        def closeEvent(self, ev):
            if self.job is not None:
                if self.running is not None:
                    self.running.cancel()
                self.job.wait()
            ev.accept()

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    win = Window()
    win.show()
    if on_ready:
        win.analyse()
    app.exec()


def main():
    p = argparse.ArgumentParser(description="Auto Stretch: from a linear stack to a finished astrophoto. Only the stack is needed, everything else is optional.")
    p.add_argument("image", nargs="?", help="linear stack, FITS or TIFF (default: the image open in Siril)")
    p.add_argument("--auto", action="store_true", help="run everything without a window")
    p.add_argument("--target", default="", help='what is in the picture: a name ("Rosette"), a number ("M31"), a position ("83.8 -5.4") or a kind (' + ", ".join(KINDS) + ")")
    p.add_argument("--starless", help="starless version of the same linear stack (default: made by the script)")
    p.add_argument("--starnet", default="auto", metavar="PROGRAM", help='StarNet program, or "no" for the simple built-in way (default: searched)')
    p.add_argument("--focal", type=float, metavar="MM", help="focal length, if it is not in the file")
    p.add_argument("--pixel", type=float, metavar="UM", help="pixel size in micrometres, if it is not in the file")
    p.add_argument("--colours", choices=("auto", "keep"), default="auto", help="balance the colours on the stars, or keep them")
    p.add_argument("--gradient", choices=("auto", "gentle", "strong", "off"), default="auto", help="how much sky gradient to remove")
    p.add_argument("--borders", choices=("trim", "keep"), default="trim", help="trim the noisy borders, where fewer frames overlap, or keep the full size")
    p.add_argument("--output", help="folder for the files (default: next to the stack)")
    p.add_argument("--layers", action="store_true", help="also save starless and stars as separate TIFFs")
    p.add_argument("--png", action="store_true", help="also save a 16-bit PNG")
    p.add_argument("--jpeg", action="store_true", help="also save a JPEG")
    p.add_argument("--params", default="{}", help="fine tuning as JSON, 100 = automatic value: " + ", ".join(DEFAULTS))
    p.add_argument("--targets", action="store_true", help="list the known targets")
    p.add_argument("--version", action="version", version=VERSION)
    a = p.parse_args()
    if a.targets:
        for r in TARGETS:
            print(f"{r[0]:28} {KINDS[r[4]][0]:30} {r[1]}")
        return
    siril = Siril()
    if a.auto or (siril.api is not None and siril.api.is_headless()):
        try:
            run_headless(a, siril)
        except Exception as e:
            siril.log("Error: " + (str(e) or type(e).__name__), "err")
            sys.exit(1)
    else:
        run_gui(siril, a)


# ------------------------------------------------------------------ the star catalogue
# Yale Bright Star Catalogue, 5th edition (Hoffleit & Warren 1991), and the stars of the NASA SKY2000 Master Catalog, version 5
# (Myers et al.), whose colours come from the UBV means of Mermilliod. Rounded to 20 arc seconds and packed by columns:
# right ascension, declination, V, B-V. See docs/how-it-works.md.
STARS = """
c-owO2Y?jSvi6CcC(q`*%PwKbamhJImMnr2BuP>fMM)x(1wk^BgJQsom;)*(n8l3Z6|<tESH0%=pE{>|re}BYz4z~XS2oOapFXF;S5;rtT>4zCi<WJTgwnGwKT{_%@1Cm*_xH?=k1Z)Kid<CB>XO&IQ!w9ZRkw3@
gw89qS+r03RX9Df>AVu888kf{&C^-dIGz^ddN$2$;)FwH)AQ0$u+YrOB!mqxdk)G8)Qahj70=JsNyx%Zk3vjrVp@^x0K&}-lvkT%BFwPC<3<-Fju{!#)JS)1LIPnF(gFdbcMM@G5Y8@&n|gp}B2u9{8DSj25wn3w
wNQLuEXqT6DM0}fYe8ZJ3>LFUlp>T*!|Aq#In_BUw6g*M&C#{Ajzrgj8bTzEajTYrVoq~p)V7gEuue!A1%n2T8_dM%)Q%HO5J6@cMI?d|CgLaTG_=D(Cmk_Ur{Y&S##TKpZigtr;vXE*9h4EIm|~5XG^8P2{4y*q
WMgFMA@O^}5Xr(={4Bn-G$#{_%ZhJF6lo!<>6(pdp?rcc#~cwm!>~{m!kE?-%fU=Dv3NbfCT{}QBqSu(7vOnRX9$ZmpqP%WNPuBWYz8GHOT%eV6frU^@h)UJ$T6wS9g-t9L0m0JP${wyc4{yhK|zM8jq2%06N^OR
K8PaCwj&v4Bu)H|z=|oux{eql+!R-|HDuce8I&MhJOm+eljUZL=OfstK@sJlY(z|PDNaqyXuvj1Gv<^aVq_a)vyp)#Viyfg#L~rk5TPup*{n3g%sdu=_aIKhHW-Epk1rNwh_j+xE>Jg7z=$G;Aw%P05h!9YafCV}
IL#1?f%A~>!Qymu#<XHf92KpgA&glW;fB~_u?>j9gAqd<aVEndgJT*Hw?VmLf5qyt&NQ)kTrAKO?_lDx3^oE|9MlOdGL1}Bnk7#YlR}1Z29Y;}?Z9HOL<pf45zDu@o=zj;?c6XaiPK<~kOmI7mOCqy1|g0$n=nq}
MLfL@i`b?^#nXt3AUIvi1TkbnhQz@{xt3+r(6}Wew@{o8#+noW@me8a2%ejOOu{j8v3et09GzGY$`%)i>CBD^@xz*lG>sVs?15N-cmab)5qm)4C(Cdc6Y>z!npooDF|3h_YX(@5QYwFzPmbif<#RA37D$=Hg~}H=
VojW769#L+`BW391dob9Ww6{u^=>SmNo`^X4n;h)h0I)<&P`z@YU*Meb?V+pzLmLeM9DAW{|!$5)<A|Hrm)r2F{scA=ENBMD+HH1LOB@`S|&t{q+BlfCAS4vzFlJR{u^R0MAi`7l7X^vh?b$JnJA384k|#Bucy`D
$af*;yC(b}Y>=`+I>@#uuZT>`&O-Uh0x^S&htwk=GR8k%9-}G`3St5(Blcbg8K9gCji6W<;g~Q<LU6^3urL+W#!(?xT*@~nEgYs48l1Qku6!n-E$$1XtP8~<@;!(dL4=~VE(Aq9o|Yvn3!-3JGBx*_%-uGr$_!Vt
RlYmZN{>a{KT;YHE=6rSPD5ESGaG5**u}DP5U>6~l{8kneYhG4NfiU3Lvk@JAU22TnE@fsL1EswDHKEl^BUqxq8zbE=IX*fNJW(|Qq4}_b4inX1l0YF5XG<q7S$FzZDmkw>Lg8g%zwC@38qDy4LSE6&hbUnEAT(Q
4!eJL|M6*}Pb<aoX&4M*R9L5AFc{z_k1`>CmV3(T0tEEopSI$E`Q_~?A=U4>PXLvhA<37Jr05XelWPt(g&#&5b%eMx8#We&H31hm7N)~8#WN5cSG(x{>+-$bWQixixXLMr-%y`v!>$;rSLxutkOlTw7b|AMg9L>2
i6R>r4iSr%R!LJXHet#s`v3gG-j;cg2orZ>UERi>*~CJ4Ei4cg#s)EMryxWCND4bk4C3lM#eREN-NE7ilPGYx6ii%sR0oWSXVv8Co8t7iCAO_KLQMjubnPU?aikcON{etM$om~lNWG^M6w5PIfB{~m!|`gR0w6|p
VMxSZ9j%Be*rN<5Ij8s#<P&SpJQLyF;l|=0qRs(Vr@Y_~1%LwFN5TT63A`+jRR}<s0Nf-EEDU#*7$=oG#dcAq9+7z}0=Ax_6opb>oZ&{c5Ig{;;vtI#1l5=eosj1pQd|!}Wr=+fJ0-P%u!Kz!SjiCXPRI|77^Z`9
SUgKu*x@kans^FEB_NYKDKA8Y-%TPG&y`7KQTX4xu|hIFS1+KksS%DN>DWY(pw8nG7ZNz1#LHkeT)A>_gik<JBqFaRgn=<BY+_TDs!6~{qS-XVbcACygb4D04T44zXPkf@N;!z3<kdTJuyNwb!U(zQVvBG9f+CAK
1`)nrfb0MVaKObbXgDFJ1XpihDRR9Vm;-|SvX14_DL_o0dIE|Nh};s-W(&wjbb}WOEKjB7LCHNOe%-)+a3LWqoCZ$1efjwAY6-{yb+Hvbhg*R63aBUID}b}QV{pr|gs_J+rV9hZu$hDy#D83V-Igc?R{{(;Rq>=4
$p^ED=KGtCaG4>%X~@Wd?Y5%;{HwK8*u@JzGe=zbo?>38@?XTWL$0c6R4oAej4zy3NCct?*EOYQf(7ERtDdIoJxGc=Czs$ibn*>S1ayL#PZ5a+jtKZ2;z3<XBFrFSQA~&)AzWB7VcBK4C0+!&V3Wl13G$&O^)qoi
%_QE7uy;e8FgKM@o%?=D#4QD`2oaiN!|MVfY<D!_rHKcYaW&YBR0DJpGUS>(5PuCP4Vp3+8cD(gcxDm1Q=8!^GDseVuv`-nF*q{fA~qRX5uAkXBza3Bchk2X*R0B)#TI(*kSG2TFdo8#cu0t~*m#YJn`ssgLn1)E
Jh{tB)32*7^?Z*o7T{s1u=oVbwimPrQ)Gh`$EJuNMR+9?#*u-8E>6f6-)UMxd@xDEC+vx$xR0LjN01dD*cTI-5R?d83W2aD-&Yq?OE@DD%3<*UVElx>7~FSg39F4=g(a?M(ml20iBrb@Q*?DzTwMq;Aqk1mrDg~t
%81xH3UX?4vrve88Y9)f3hYW;O6Z`$c2b<Mfe>zUxdxIjt;%m{6sKSqFqLB8!vQ!hJq!k1*wQdXc^dIdn|q&>FcTAh%+09#GOiq@>(a0a52$N!F(<w#Dgn$T94ZcpcTyt4MLQ(IU7@xV9?P==RbU`IteaVq_=2bv
B!OcpaMh#*!AbCqu|)xWv7i$S=%6_U$`GOz!2dfa=N>UU0hSmWL=K#gp4?i9XJuH6U{i@}ceuk*Sj4>=#6JN-b)i3+)Fd~RQH?M3nQ3{*!Z0(>i_0_(b~9|rpt&-};t2zg&~LeF0Zdp#sFRs4uEZ#(rh8tX9Vzz7
^Z(Rus&T?HivQ?_D{r<0?h06_eG+draT4MxIA|c-)O6)#bYw~2#0*Gpij9$3Hx1!)<Le~+6?Zc*O=2DiJv5vQmwZ>yOhQt?JfSg=O)5?iBuN+hAQO1lFf?iKE%ACyLUakFurHHxjwmVdXAV{~VGR`i#*p{KRpksM
$?(T0xRScb#meZEq$?lH3~*H>Tj;fk{958#16(z)fh*@2sEUwuB~W79n71)F^`TrJM11KrTsd7}Dcj?QZ8jtY)suq5G&RrkO6Z*o$~9@i3>6CCBq+nUO72DKoWRqX0y2ycJ(+Ss-hZ$!1ciMfRi6m{6Vbfg6?hSz
OiR^pCIG68C{TcENo*s)24mn`y_edR5+>CELPKd4Q)rG!(+;Rbh6L(Sm_HGz@+-tkI3*-jgSYX7FBjekLrxVLrg#Xk7gYBSi?|2@pEKgeDf<LQg(&<E2jt$^hw40xL?no$D%TAfuQJ~fhGECkDRDxeEsR+l(%*<N
7iF>PlQ*uo0u+#uIfIKbzaF@VU4dO?NTlJTDoY@4t^=^)uwr4z#Q((lb<j9nGb9EPfxQTyP(mEeo#dj@t}1W<`Fc)i!rm~<xbpmn@+uLFEU7S6q!C~U2V|;CBO$RrQL%BH$t1EgQW(>JOvp&Y3<@NGtUz)+5dbHR
uC)4UUz64lY#5gTDi?3f<mxgU!Vqc*Oe&T^9cHKmCQX7fUE(8nh1gvvH%aG3Fi)J^xxFEARS$$(1cd1#x(QJ#<4Z=EflXb4JgG+*86u{XibO~Pqa>ZTYhOUY*txQm)Pq8%3CgARl1cGkNB|kAB2g3pWuXcHpk$b>
upxs)q}nz@OzxQpj8cL=QZ;vW&U}y1LG^o6hfIU=Ki~wxN(qT14r3<x65#=uOfErsF`0Ns<^x2~ih_>JhZ8sG<<d41noQ*+;4=fY6#@bmwxM1qHkxt`r;E^7Xejpb0hpwukGL!@iHJp4(LHeuh6F3Fd6VXwy6<G*
0f`KyOzdO`P!Z6hNW`~Vr4R;tsw)*%1p8cFK%iY$<|)OV>`@Q4!@U3iTZn7onmWW!LdArCFk+eze|RvcKvlQ*a_wRp^so?hlgbnXa*spWaGp#GlcWhS3=`==kVG9Ik^tZ0*IAmbph^|k2?7RziD|l~P_uF3)VLc(
GvXymD}~evQ>GDWY9WI-V&joRz;6b*%r?0HNAN#X1z>4nBdF;DOu{*+6+v!7&kwSxdns@xGEpPG5n>`VhI0#ZnF7+mbqM*VT%~#B0ti1x=08;tg;f!I4%!u_(kgo;7Pv2wLdv}GnR{9o6hKh~jD{{9V>E`VR!8(I
6$uKtVX;xB&LC6B6Z@Mi0P5H^3yH)IK^D;qF?dA+p?^SJAu3Z~)%)t?PeS*IcrMBrXVSb8?8Bn6g2x%r+-=Y;IDG<c*rE`5i69PnnLH>WU>Pif-=LiOb1Ys$QA(W9NVp`mK%Xg<!2_r{MTuwhS0*Wq;B4`5lo4Cp
)&R#TYu_@l>>)ePF+m#5)@4c8kp*&B?+EqV1S%sqoCr{b(_|zjeyI$&d?<*ig`42u)MX)2QyWiGOGn`R47qra2~EN*oX`TMq>@SB<Qj~mVClkou^0#z+!b_}<ETzG>6^F`Q<79HalpdlTf|OaG>8akrMO)M?9wK?
aVyq>QKSWB@f?yQ%t3IH6zXbHnRHzODxt6%R!RG0#n^>!NUah3^CsBaLocfW(y0qeh$9x%L*?U|F`0J8x-1|2%T%612v9CijM!cS@)HVk%2gx+IGjxXB-4jUmoC<&iN^vkB;?5y(H@g#R|j;EhUCwnO34b7Tz7!U
a=Za*02m?#hl6C|6daOB`^#S#dKySGljcOgF%b@CbLF-4s?|@L$QV*7LmJe)36!HP@$k%*e7Ay4{x4M)*8*`O(4UB#r~}tk86b}1m>ZxFi4r8O937;Vw;&j{!Gu`S*hwj%nD`U5zPKCX>QZ_MJ5Is<oA9s(Rc?W+
I*Xx>4}Kkx7!;PwT+bt(#sOpvH`I`(K^{!ObuXKS{RyIKP?J<W2p%{Q=1s)jl4_w+fxrZTIy#2HTP#Fe-Tw$~D$hm0CIi+GEL)R$&s^ZZysaZ%riWBof%~sO(A=ady{&^)W{C;{2%KvTASQ)?6ilWnBBks$Ru~Zy
MH=jg32YZ3+eAeKIH~8=Lu{PFG7w5HQ$n&Xp#p!!_>o)|5kPPQRM%z3q#U?-oh1bc^f?nNIU|YOLo(dp{(Jk1(-1V1bS~*I(rYr;cN2x6+{Y${riWxbL`QxkC+xokr4(@;!(u8j!aP|mBPp~7U;ReeEU?}tMj6!d
DueI`=JSSzObmnAav;+rHZM^;1mDk;y@7KRNXlXqv|Yu`s-~jis+9PKfYa7B6RN>Nh;-xzaGHda7S6z^YVywtY0AQLAs9MUnX{ByvD9<&&$W0if+P(zO0g@zx>H3xlG_%75;_W*45ei4v6~YYaU>W128<^hmWn`8
0)%PqqNRFj9JoqYy$DiOL8KUEa*rb-&{95LmFW;p&3L#*gX#d%#U|>8@Vc7xnX2mL2Yt-t4oG&J&>LF^-^FCD7fcKZ>pGX*E1jHMGhFmUBt(ZWTE&16Nnq1;fYPw11Qf}XmRml9!_+8Hy=;@o<gY>iZVCr}h(S_V
dZ213Q7($+L5eMd=-Bp<EJeN$O+@EXj>Ktc;4{S5JCOaNvc%1$6BqtdAa3LqNfUCS!-I){NoY<~awdqc#P2yK22qv9Od>==TwVA0aB@$@L0}TJHLKF%#kVE_1fkPx#B_J9_#c@UUI|Y3hpJ3q6DIt(1{q|Jv&Oir
m_VE)!bFRwoLi-$fo2P5B7!cc5DP7H(}LK)7GFV>xH7Cs_a;m!upEW#au5fioGO&FH7Rp|PISGJLr+*c2r)1Vu`ob^)RI;*4UDjlYn4jKlA;1!y-XdphPn6xE6b`ZJj=w4R8FN*Q{rqPVPGdIvO|<4cZI1sh0m%$
)?R=e5|9)$*eoWiI7S%wRS+U6nub>-g-2vi^aKVQ1B^mdQIkke?8`Cuu?6#zjWU(QP#hecsR0%QXeR@3!_ooqNZUpIhnZj`5URuS#G_fl8IVwF!H^mL2;4P*CJKUsq)=txV7*P8A?t0*Y$j9Wgi@VZAZyCti@!6)
rBz`Jd?S-UxH?i6cPt)2!svjd32<TrsfYJGpG|@R-7s_fL>ezjMG|MqYl*$k2-i&;PKxW27AUk+mm!OYDXQdqRnl13g_;DT9I1MU2ZAMpN&rtct|6)(BY_v-DR5~tAYy-F0S(0gVJ8IrBkL<snxc^P7XRg%utZ?6
G#qdlFW9ArxD^gp@myy`9BD!2yO{)&kZjWp42KGcA90?%jW~%QgbHAX<?jMOBTnXsi677Cm7o_qBDR<#!~h%Av4jN?M-28v$8N<=U^vc<2$#tk8Q2lOsg!yx-91Mn$skhrLHvpV|BPGGdy3u7iExrABgh<(&V^)$
!v;4J+$^SO?yPEd0b?Kak?8`a+ot5L5YBZj+`j~RDqZCS8Axmhq)mvtQZp)3JleU8t(*DeGNWa|?npkc*bGe*wjR-tfkDY&eL_@#ey_>6Q-BpEZ8C7e#N9ll;VCH-5lv#@V}r<~E*up|7fwCHlI90{^aT-F8jdYg
UuMIAE3LaPmzUuQ77}1Xn~A?N8~z>y)}N4EQ`4vqq$35;gu@fzLcj<~Y^lpUd1Zzepm6ZQl2Z|o2@KF)liH9V67m2WL=jFg-M~B5h$Y}h7Ed5MP+I+*SSw->m8B7@2T(zSmIR6r<?%!z+xwSdJ%VJ?&=h7FD@uX{
*HorDG4S@QoGX=*XF&~<m_(OZIS`KwaS3W-np(GIvI2uONp&~GkyCM603bMZOWBo+6w*ox{nnyPGPy!b%C$+du}6yZq5=(EEhNzqvo+0ua)3<qBDZFwa)elha^NJzk|V@bK_Ork<+@Ge!zM^Al>#{tqQPMXF|oqP
p+t!v<iI(qVz%S~Gbjv+Tj|i-AYF{j0<hPH+EP@x<Om5$6wm`WYC|WAFTPYBSo|1-^$VB6RIs8E5(+3ZY)G4nE8zkW3J9DewvMDDa4f>m=&9*_$S4sW6nf6=Ft*|<5pGwB{ADQ{>gd8xo9=c3LIrT+iJ=`JdXxyS
Km`m@n}DG#BD1ezHL4GSR3?}wvSQ2;yJ_jB0oS&rc2k+0gYZsE@au@YE5T85sjyI9Xla1}ifg0_!yhEX<d#^qA-2#ES7wHnQj7SHjmQ!W6VCwcF$8ijRzO-b6>H#1O9n;O#BoNUhetSKc{72RMVJq*3A&7<ft$o+
7%l8ZP)Ceb!dp@dz?SO<6234j3%CegitPZ?BI39pVa$Uj7B*A$nD|V#R0%NGhHhmDjgrwbNpKpV*NA~*F(oO^ViKFfat*+dta@rKD7)-x(kN)G0TqA@m9k<$+ax@KnQ|hsw@1dV%)$wFCh;fWnE{7G4I?1yoJJhk
U{!^s7x4+yzvED(0Td<UH<fA$0rK#C`MHQ7fLO4u3;*WY%XC)`fluM`#-st!k>s2U-vH6Rd=6<qG@k0g{nxh?DOzk)CWl9MEi#Y8Wdp)9WgzLzxujNxG#Am!5Rp_vn#h0?(K1|bg~QzCQ3_BmONK6u39{uvTmi((
3_rxZx+?2?R@Be4P8JbmjB8*ZR5JqT00Q11_wmd`xFrr!*1g3hJ7Pz4lLTo>+XqW{G@NJ}01W_7Y;sLR!B#M&`xCA*x)bK#R<sx`qVhkIF$SF=NUz>OB{_8vCkSgTL?|EvK1%~qmtheh1G3u2nI+ar4dH+!j&T&Q
q?N8m6KoBE?PU1GNG=E-u>deY?~W#E`P5BD#-Q{f^i<e&olB7AR0(R}y393D3116{GebghYGDrbrzln&dhg9Kk0r!yBgWO?5_f}n3gNWU7q8MjffIQgaipdNZAgF~<4{r-a_ER9fQ94)s*ze)3*hRLZs)3>N<1YI
7bPVOnPFzxRMz|y@+46267MxtqC^-^I0GVUL8g&P3s(ufB%vFl7-*32E?g7uc4&YqU?;Slb4m4MCQy-0fPj+0M3lf0<Z&Y1tfZ_dMxlmp0maCSF{S;AngH}Zz^jme5Pt`!A)6f`rgG2F<07hhI-Dkf2Dt#RxS^OQ
)+p3RE;|mX4H5APqbbmdr2(tJOyFCwcvGvol`>PTA|%aa?5ZSbh?+4FM#wY)&(D!tE?yXf_7P#Rb)d;Y4o*ajE~KqqFjSxxBzjO-8J!u@+6sBHpy)0QGL<k<ELI>&jw4V^vt%9GIcHi<r*2~gmbqTcptTZAl4heA
6RN24lU|Es6k1;h1VIAPh~R>{HCrU*ubT2HP1a<@H#(MTByAt#GE9c7w<4|EOkrW7_z&{enhVh=2>}y>L!^Xk@w6JK0XbK`-_P-&UL^r1LWPh*j|@D!tcGEv=zxaHDWz~a?sb^t(})G7nMiey62&gSZY=`+L%WQd
UG&%4+~S8Nv9(G)K}t&iHA51#Ws*{*d!hP{l$TZ<F|k4}cSg8o-B9K?!6#<&d!yR+L{eS1WfFFZTQLDXG&4xt^u8%kEph1%ZoPu)$#*c7<xm-O3f3O7-zNA1s-+Mjv9CYW-(^Pyj1*^L3qO%gG^P`#$bj;eoG3jJ
VkQuzF5#O2ex5MNmBWeB2uT<U6I)TP8#W=9=_UV|hGhj_^D^I(4ve9iEj1S4yQEeTS@qT6#2_e1m|*G!n)1nPNskQxH3<iW&4836l8k1mxG)SnHHVCk79c@+Wr30yPo$)XYC4xxGeaIQ>~Tz3bJKvzw@NJgi(2Xk
3|KM`G1a0gSIpdcwKQDR<;?r|nW`y-kuc!VI0_0QX%jaIuAmV^%9v?splOis(PTt}WwVSlIBpgWDx!d11uVu6STbR*qT)&+FNmaG7Zs$#guT%T7tlOxyES7M;PXV{5psnZ1O*WWWO;-`I*wI>?;wamA_1nGcACIN
CQekjvCDZyDko|Ng`uX|(v(0Jns|v#;vOQ{jSvb1#MOj03md|#RR(!j#H8S}SWJ9tXtw7;X-b<H+*P*(PK%1jBxop;qiRVwwPTEUEo5MZaTb(>c|ZyhoVwq}{{st}xX?wH_5y-pY?>luV753LUGpiHyuIahJp);j
m>LNpvAfu)gc}pVh<IShgXNIi5EmE933?-C#li_Hx`$mvkP7&N(inwiA8h&S=rrLIDcoF$b$|l@UiefHF)H(-$+Qgvr)YudIbtW%HIsuUJXeFMOiF`q)nt;CK+g%Mn!`0mmhF>?Rmh~;G4Wl<eby)!+ZIYPT77Gf
6f3~o4&lo1NCqoX=|E@~km+AmnaV95#0lnlq<q^j1DIGUjbAl%fe{Oe?BfVMj0(*(!KM@L7KvrH16m-&Isz(hL8PT)((aNV<H5>pOA;uV3V%cqjzAU}V2f(m!5sUrx@<0j8%8*`i7L9`WSW}+@mt7?xHDwt6#rVL
$%SXJTq-UJ*fwa6>UQ(`->4@az7mJzx){np+mr-Qf)?Xeo$M?YNHDK`K2(4TY(wcwh&wP_0sVtPrG77p(K$Q7TmxZKMfwuz5%N?0-0GPwjHx8V2?%e{%3Lp*0vCo(gbpxoAgG#B6PwQ!3D$c<Km&~cDjQFfS*V|{
tx8rjAPlgtqgU~hus91{3XBmDs|lru4JNAO1r|g^;Ib&iRbtw$Hv1^GK=LIDoGB0u{#r}qj%86g;ex3o-hr!Tp!YaTf!9Eoq6-n_mefHRkffDEKolJnVq9N3BpF$_)DI9AOk8Rmmu}J94CdlF4GJnw49p9csT;%H
Cq*wesh@Z()~Qp>QwebiB8&k(6G|qA1o|rfoID(1$6YKg!dFAJdti8Ei5^vIPyrwUIS5WwMF1&$=T~ErQbKX5T&jGjtOINt;}Q~MUmBmw$ugi=Is`2dO`acCy*92lq>6Ze-N;^26Vwn0uRfjNV31^d2(Pzf-Cecn
5jm6rE5}ZBj~q<BE=mHeTM%sMlE#9iy|+A;3ioU$B?|W{CQ-sO;nbT`*+Rs<p&9Z$@N$N*XIQbqX=;z56@@w~VdQNLb}gmLpi7jNy!I78qem`4!Z_hHHJqe<x?L}x7<yzk>=DPPi?<EcyQebR@V&-8YQ5M07E=Hk
%bFxaDu!E9cS|R!CS8I*V8*(X05|-VXW*}tp(HGGxs$|A_+Y625S3qG5*?|06tpgiLkgHk&TQerfpUMdY^obKWVaJeU>%G+wg`n>P-2>e$|0*lGgRnw>{lqM@wzXigp-_aMfZe%GzQLvQg!f(G^_9*@sO*l9lEC}
35=ns*bekcrc2y%A5P9^a7nnr`YJHxUft`QWF*-!>lMm?^^bHl`$R%ohNPwP7z(NmQzajwbdDq_m)IpYs(Yxqprkp;CRVR0g5nf|XG;O6L<*8D5L2%lkuV(I!E0_gi5bd(x|^fPgOOBvkLgdmF0NE+BXrTK1eF2%
FMC(K_>)wLGO-6d6DmPHf`Dp+$Eq8K`Ketvf#2YbI#jc;<b`<@Ur2L_4XHBcB*~#6v{Fw8mdQONyFJ~61LeL}`vj94L!}N{;6VMU;zBT-XnXauPt;z4UKmNv26B=VM6P=568)k$g$bT02MgunZX>>%e}!yHl3<#`
Bu`NJiJXQ-lyPwzq7buj)tqF4XJM!`mL)mGOg7G8xA?3AJnr>AyPdlvwN*y_ktcgWu!+^w1<h?U@XRMp>DuyGR|Z2N0hp=uXv8f~NqQ1cwp@O_>LcNac3NeZsEnqVOwMCDJcvmHri;i7d&~};h<J!DTR$KL3;Y-C
#XhbDk(qAl3ltbc0#pUr5YxDrR}oB*pa1O=m^ty<u&GO(24AT$>Jt-8yhli&9Z3$9EH?mL%5G@>1|kCb1mRdzm4OVK5I?=wsywNR$j&E{=o^IbI@s|IKf&%aEzf)r*N_TFDA1(Fe9jFhORoEuhEdZf1gS1@l=|ip
qzwMRDP$MoM)bVe@X<nwHtuHBlH45Wd8i#!b6^NhiCdB*aENP0!COMEUQ^6jBIg5e8U1pG2(GrrOG%+br2gN_7AFTMZ3a{MUe9jnrUp|R5FwQ}U&3GLE+I4shJYF}igJNWvKcd#@Z{y7sAAPfudLf7kpfJ{LvCjj
)I6B3$RuvI(c3f$>2w0bRAhUN0zy{|)q<>m2l0&%a(y*Tc9Mg`Vl1S#nagO_ZLorQW}2{v+#)H}K1mjX^nsQJ;1Gy`-b5WOX-TD~y2U*Xi3tu2e);U)3<1^u#E2taVI}6E5YLmSY*{EGOH&Lq+V-{IV%dOL&0reY
Il)v5gm@Sr(kqGeIx-YAl;iKX0k9ohQKB^%s2&997M#l7P)oLa;*|7=;g5KdGNG%s80h$7C`^*0B&cV)S<;Ni-f_agW@s+&)+^6oO(i>+Zc$x!TwrA`QhTf<iRql-r|jj@g$XmDwVtSSkT?7RqvQ}Il$_N>smTx&
MR=90HY~`(lAn%DCL3W9yxMnH=1$G3>Vc4~<?twj3~#dE&!wg$TAqM1$SHGaK}MynJ5|##WZX+7J{I7BbMnvQ&JreC^<V$f7m+20WO5whHL$`&_4AR`Omc#{k{G4|1_St!YG@5S71uEKkMqECJ|r+dkQO2oN~;F-
mHx3i9|~2Q5>&mZ6zFPDS*pZnt(>RBz9NnUxw1D^!3;3ML0=oNctSa1lmlH8{2yRL$gX;ATU52g(R1%LO@Ja<cw&-hp?oSy8C@g&w6wXZwoa2eBGcY74#FytoQ$SCf~jh^fik~rPQhNn2c?e2Vo6&^693Qe|1{UZ
BZ*3QK%u+Z>*S&59<_**%~{@Z;ZBw^hgdaZD`2l!rqvPiQ(OJ8M;29JN@l}UTO-t7HQC6AD`g_QD?#(ME;o=E3S;vWynqvJw~(;4WN)g^P$lXm*xxGPJ$w+FBn5PjL-QYIyh@KEc7ry>up`WnC_0gQPQI2Tl5kwv
WU8jVAg+0C*^P=x<*A5nt^*(&@$?ob(vU`@YS;zVTrvhlDeq4ZXB2)j6lsC5WSoFW>U@h75^D-!2quRJ|0Xkn;30I6^r)m#>=1$J0diU@m=UVl!BpXcVC-*bIajV7&eQ83p>EbJ(HBHiTbimfq;!JeDga2Lb`ds9
)}2ZHJtQt6kt!A$jzWzB1r0YIAvBfqT3KeLO_4FY?Ag_*KPP<7iH+Dx-oO!vJ6M!S;sYW6>nn!>*JY}uOIJBAs8*0P7h^HMY(R1u=r3yX06ZIBlYCN`Q%5$qc#<j1uM3+DLAzJXtURezIs)tthmsK(QRhNTY0D`#
IK$|FF*i~NY|WV_nNrlp-6MX?i<Pj#gdj+%%U%+h6Jk{;ieMh0`&qVKs}u^?6p;yn6QC($T)ovvkrZLR1OU=Bmq(>1rv{Q_{*5R)ut5;@<~PVcQZ-ag0uEehHU=XK+Ii#CG_IV13gs|YK_qYm@VPb)j27a7kW3K~
?2ip9J(f3IS@q<ACo`O+pHCT2i4#9~v^JH!mX%C7p%z;jQ6t^L)w%%y-$cf4#9;>V5nHhrpnEg)GN5z}(IQJGoID?6%ARhp-9Tu^Jg5P0g`TSu8)pgYZ6p{E#B1U7AdjqvV<0L}33=6orUc_w77ybp>j#xmEdM9V
$MOV-e`2ZYNK~f75PpEWJl<sQA$F^}^5A93073~#@N#D&`Pshe>})37l^hJpb&fG+sf9LP-EM1Kb0>QdT{Ce?qc2WO(Zv2qMeZA+c?ug?l9rMh<l8?fgE*)OaAaum0d<!gnc5#J^(`hIFqRk&<FDH=&tJ+QNT49w
(A~Xfq+09*1Hfc%KyJEBCv!PDJM2xYOZE#wCl91PVj8MUWA*VJlgBL6SO&IrMI6CZ8--GnXi%-kC?Gw!I7XY8s<vJE9$3+uVgjfDDMs^8uklMOO>jfNJ=<=UC+1<d>gE+I6C$3|mTj@rLXsG-d#;>wTCMp4hM*RK
snA}G=@n2Dj!{_zp`^?(EcZ^dS_Y~F*8nr(oZ7NO7U@t<GLuIr5TYz}f>%{TBnV2iN!ULX)olS52EZT;sOk9Jvzj#~9FZ-{Cm@wn7Q(pCSW(U2Fd>IlVK>MDU<BZdy9ugfET>whl6g#M>l8i%L8^!RZ{|jO3GYM+
fxx%~SDUFE#z<9i!<&`IaY}>;?wL3exoMJ#AlWLZ6K4HbLrvZnj>h1eDfG;6GLdrbp){3xl(0KTQk7jWRatVV#MqJ~Zn=YA<@~u2*f<NQS>Bw>RE^=4`&B4#;iN^e6@oEHYIVG_aQlD|CqSHVwS?2C5DkW~i<r}d
4`7;&efC7vMIdcJk(&|+7MhuArWmfqc6x;}V4(^vH<${$xSNGk6FWRZ4%{0CiD;^+hF-TMKzykr`Sfy(8{~+%>I>G~+8?d{fH3kxaf{*rP^_!?dpXnuCNp?dLuJRDfK2KL1Lzx;rpiOfvYQ6}Br3<%RBgwrgh63W
Dg{^!y*FGz6iLFMl5qheK;)+{n1H^3o~yBHU@&oKIl~-%&Ek~Oe;iVdnF2vUqSBnwCV`ensESoHn5;e~$Z9eqrLH+cYC;3#B$&_DB*S0k2`o+_z;SN?jcokEYWj!LVS=iTo=4{#B;Y9+R&x;CYFc8+UIfB?%&{cc
qKu_-X{cK&c1v~^lNk}{b4^Yh_evfvuZYS~VOY{<B^}AjY~hrCWQ<duDG|PTMf_wnRDK?YuJl1xuQlZ27zQbDXlZa$c8vSGom1U@0!j$GEf*=PEQBOy6ElxfnRq9YbC_U;jz%;SK|-6VaM|M-nM{XXRET64Pv9CX
TeRgK8z8}8vbeG$6jx2ms}dlgI8l-n!pCHL15pIZ0QI(uLWcs5Q|>0~D??A>i-mCzqJ14XRH4W!bCbNWSYCYthd57QaEKR`d53Z$No}ie3nS21%RvuKrqcc@L8{K2MTINTyp&lbc822jRf0$ER7oml^ib%GObMo>
_KQ=C04WFq=gd^dmI@2tP<K?6tD_kCT|+8FB#Cj~!WsyS4kyPIHK$4@36i_m0l@4CZ0ZiNCB(OF?uaZC5^6%dE%8F^pKFLyfUJMa1ax*-&}~ArN;nTT-L6W|SEC?pY}+saQHeWA(C%zuJ#40PH9$3`_mKF<OSm)%
H9eh~M0Uq&2B|Whl)wlcp6CIS6f2Sl0}?4bb^A;MNy0aC`)U$NG<QCaqH_RfmjIAv%EpcAK&}I1dt_P`1fSG(>8=%IFw_u+0SDwSG|W;PT@t<+N*2%vF30mRZfGf!HlR(FaUI%VbRdkggi&@;ABB`_2EvBr8~alw
4d5S2lNf~pZdzsSn4vL6LG<lCcq$mmY?wNX?(jkciJQVmoUG~1>e8xa18B;CM5bmmLpD_2LSr)Q*Hm^~U{2XAB|E>RPGYVnuSsP)0jyLvlu3o=LX2^8sA;u{Yj<p@%Clg}h?nMo2BB~W;|(cy7$}p)gYx)<g~kTg
siQGDOo&wbp*rWvDYyfS)Tff@Q1OCpd6^4TW13`1hpTCL0`qg&K;(F{pMcRS;#VQ-Fg9NnH#LmNKcVP^zf!DfB<F@%$O0H{Vb!ppf>ekG4I(kG?hWWurd$Qz6h5blDdIh~s2n|!I^*FVdf8JFkirH-Qzmn#hk9E`
{R5t$L4~S3Hj*?=%JeK1Y>I8MgiC>eKJs&-yb&|iC15Le)2CKZh)V-Pa*RJ^{$!>c*ey%?HrB0ltok4VG|U3XN=s3k|KWpTd=*iZDHi4j807>9Q)^$~cbF9v^2iNcV*#jqg$&0AR+A&=jnjXAz-s>j|CM8qgv{t_
a*jLq!QE~6Y%~CshQ?{ofPxCn3PR4^loL)g^gqNvsX$kKu9us46PN~5RJjQ>;UdM^LEjNhkBT=j&XosbwuYn7$$&KE8^n*#Ib=2keQ7S$8HZu$U}~g`RBls!gcyhzV*&B4#vDijNP<`pSO0NSBqeddfxhqc*dz$>
;__AmsGdO*6`{I~X@H|>V#Q4L30BUqsYxRkrVXo)%#t2lxlQUzv%qBffU4$WZc){zXc-<Flsyuf8eBqL0Hb-_AN65rq?*YRDUZt4s2il<6;@dZ*(u`B(Yd5W`H39FqPEaXJ&I@m@d!*vkXuZ=&qh0UcAEIfX-GCR
L%M<|YS*SB)maR>x(r=*e+%0M{?kNJ;X7gcC{G#glG^Eq;R6R%2(F<7RVDc$GTiOuaa+wWjDk~hf!$9xksWXr<?d)0#SDW99?Z>jxHUIIyeXjm@I65<OYq!aJGeKl0$LT^Pu8H7#oFcKU`1D^M2$EU;ik|hn+WLc
xF2Gq>&$J!;3$dzQ_6IzEJ3h|6;IyM+*nevgmelci{Wz=sV18dHC=<qgcBQZ1ChO{iBGBkpU)r%O$kpBuxNse34L(}2|`kv1f*cX2M;)M;~1AESeRb|d1;`zFvSB#sM0`Dl=6WK%5p*kuLdJw3xqrfW=j^Dod86%
h9P^>g|x^C!y56YtWc5@4xbXIX)xr2dK?x_$WlExhM1aZ1`#?nY_Va)0JK4UUBy(h5YycrLPM=lXs!wD3J%$M5zIgXxUgcDB|n{x$-jg&x8_GH`)gNasXLRE_&#N#3V`tF!)^}DozCLUC6$D5rRFl9A#tEEY8u2m
vLef1G&4~gX_qTV6xlT;dh&`_p50d58Dx6xq+*N00=ooQAWT>w%`mVNk!3&GI9nCK%Kiy=&sb$eRi8%$!}o+E5XWh<AXZcrsO;!+^m-PEDRi~VA?1=%L`XHCG?u_4nva-?Il~0~pT4k5f{?^IAc}ApB?0~koRV-_
x>;nx=N7>aDUFxN*LP9rbCnqO4F$#jL-NCAu82c1!w!i<ff0}am$T?JO-=PsP}?`_JarJF0z{A>U@Gy2&zX%+6rzDf6%fH1a}3Tb7{#aQK_?*m86}a*PzU=~>M61!rw~M{MJ9yMMBy6x_-NSV%+!)EwLyq=m=kQv
v*woRaz&})@T4rjYeD1HYD=ZZOPDat0+KV6%{H>AqJuXLYNjqMNf5R(L|r1qKlG?!fAmW!{+|+BiY`_Oj7s)3SNu7bil_^~$rZZ^T0N-jPEuTG$Z&&eBFQO!3F@H75%+!mWHk-(|M(>5`m~8kDMf!00y>Rs<`5Vg
NQx|-hl%`1ST6+v1$#GXre@~jYODjU5)Yy(Ba^AWz@y@HnjOZq3k^9^6vt&m$Xq60qPNEP;Qo1gz7C<}S)996<xASgq1cxD0ZnEW(IfKXO`!u8;g}W?-<y^SX^d+299LzEVvPQOzKE|cR82<((@V^N5bF%#b6B1L
i%zy~CO%L!!6B}eCQ;3zn7^td>CNiTCbqJ3VlWUyw)tqm09L(MIPocX3?ct`=W1|t)sfhVVO2;?0_0)L<2*ui7~SE-U|N(W_S&$aXyN}jHD2w5kblT5Cl{#*((Z>#$dA*D2XQFNHsQm)2+DF)Ga~lWkriG|B?{3L
I-F8WPH7+`9Rk;gRuI;B5R<U%9HEu9PIcfUPKGAgBeFf)vI=7+$pQ|Lz-ll(j+nwB>(m`Hh`mok!O7Z_fYaenreOvxn7<V;!I?$_P=?Umk2I1DY$6*pPyl1SkZCYuoTGH6aU8T@UZL>HQ62KAL_7zTNgnYZR?I|n
5;D?+IpS786Z>Z?I0)lh)FeNl?Rmrw35<?n95F2ttuF`GiA|CHJ2p3M$QUu|aCi_B6}Xm$v@{+OJ07rMVK#iAL}LL>xGl*)!E|U7qIDstG^BrnaV|A9l)>!)$z^67#*xM>V2)vjfagx55e>&VPsc2uXc^S<Y6CDN
M}QZihG0Nr6An3fItxlXYm1=UfzeT>fy1T=_*gR|F>zN@Y`qA&%qTYnPR=HUMI2_BS**}Rh6oFBux1bh(vgECsN-n4fq2N9c!P;$iN`50>==&uJ}Ak6p=%<X30Np7HnAYDhCtCqNSGCB6yZQxF4W0O0%^L=Gqf_-
*@%dX1%qN80@#HDnJUi6#M}&L({!2hHq5N3INy+F8rdoi)txvKa7woc4wG2Grg~Ha-bN6?r)#5h0ppxdJen>i&@n2oW117gdS*;U20YEqhXK*LuE$W$dA81|*i?(?CMuM$JS0MEY&op70h2VPu!HpgWNm8DFhY%l
pS5$!2nqyIoayO$v5rkMODA#=lJNMEfD_2D9fGsP{^E3=7SfH79v7iYn^BnrMQkS>M|oK|WJIFD##%UXK8weQku46Z5I&j)+vy@&GYd5>9yU<~MM_B>A@Mw)Vk4Ygj?63(kH>jCO0!TA!`Y-AYLuDl@C$P?4I7y`
G>jXTpmHI;X)H%?5y{Qrv6z6OC7PW^H6E1}=j?cn9<?wtYil$wEJ9WhiN-TRES_uD5Yiddf`pt`Xw3?+aG6H9Nek>c>E_mA$1Dj7ao37VO416E*38T`94km;>A7ZhxUe`@)>g9u$g0u9X~b-&Cy!>vXk%e=8r9U(
ifh$Crjrp8J6s1D^#g@PfqGfx?7S>3u9pn1Kzh$E`E_e&g-xyIaIH=_;N;&k+H%&EM9#duW!Q_2=1h3<)=^Kd-u6rFQTgi!?7q9>FL=oXyyIoZ7i9dj;;p&QJ$$J?vZ?j`3lY8EJ$DYe_5RoITa>lE^QDXLY5#zE
-W$0u&AW5+OWI?@dLQb1Y41m#`8js9?B?@Mhfnt(y}bV;x#RXPT3NdS{~mho=<Y|KEf~1w<HKv_-;{OV`^~QHz4gjv6Rul5y4_8`^cjE2sxd3JeY9`F(U#v2{NuUar(Yn2ulBCU?2`4z=U;TZ{hooW*Tc_l8u2dc
|H15j=Ra2a);0&mEI738z?3KBdmdsp>R+_q+;QIZ9dG^Ms@2;TJX3LU#(?Heb$W1bi_LV}^d(O{H15cTt4@EitnjG**^JAwqi>JtQu6!s^YxEDyZ=lueb{-;f7)<q-+F7V4vqc$=AWH=Cd@v3<kq#$t0UfveK57o
wKM0{-*)DU?!^P2>AiRK`{vAx)~=s4ZOi<BEm^g{=ahlhhQ{pge))`xYYp1-#xsjH4yo}<lh<PX^A{JMJw3nW3%9K*-^Nyc*W~S0-}Lxm&#`ZBt6jRF`Q>%+xPklb`6zSjv_ADGR<!=G#r{n#W=wo}SNYYaJ|DzR
d{c1uDiqk)_tRE2x4boC^2|{?YR-G})Wbd39wyyyZ*$kLw_W<t?k4ft1*>{@yWN`BePPDN?VIj6(((8;3qKz`w0vrZ8XXT0x+3_=tOjEqKX0}ke|hbFFTP$LiD=L5KWdf~&8Ydsz{OKCADX)M%>(bO_-KJ?{dfDe
0e7tX>iT(W-`Sfx=+@c8Z;L$IxvjqJf~ywxeX8f~-XjLjn>obna*Mua6M1fXtxv|4H@_)2|EEuS3^rB-$r|&UMo!yX-k#QY`_dkEt6=HoANLvmy7f?}n%U)BpWS&|`LNCNZtAb+)_yVT!0zt9HoLC#hO-M-u6%aR
`;D4Rk35O271pl7UG^LuOE!fU-*;(?7t@|OVoo@C_3;z`9qrU#(YO_9)bIGgtn5dAT>P(ZKd9I+rgfL+m*m%I+N<xTnr}53vg4Pb^^f)Z;hoF(T{Y&10_)eyhb%ySKN-;X?5y7Dvujl}_-;Sj^Yx70r#j}obmw)g
raiwn{e`ba)}Fp={QT?hn(=Po6J3La#d;+6{;+y2(CwdRe{$ouPi*>S`L49fc9xF(q4?1&ZXf!}T~i7(J3JK0>rwlG9u;kNzIxJ}Hp)1A_5SyVEr0LvHx5jB=cnvno4mhpR(k7Y4c~Aw$E5ep=zHL3!Np%(b^hyZ
p1<MB-%kH&4yj+Ur1P3Nb7+Im^ywAD-a0nq^4GP~e|)y@{5FeDG+uplJ3bMeHl*b>r?=PC_SBE{7*g7#ct!n950-vE>2ObT<F(sMr`MZbe^S{+Z`9s>=9>>on{9mRmuYW~yzH&3YIGlQ!Grw@HkU0wZMN-xY~-@t
M@G!rrQfZ+(Q9zc#`|Bna{KR>^j}i{&*fc5U*{Olp6)V#*YM8t@QQWoc1`^G{-yWiKK#+7#mlm{?A=`Wbeqiki}x))ar3PUHnwij=);dT_58EnyfZs{9Ee=rzjO$j(LJqa<o?`9`RQSOAKm}Upyd}$y<_$F8INY9
Z617OEPr*cRXIH#JGp;ar#BvG)HA0|t=50tb;-L+tj)2<eu^z_`pDs$TV_1m6}78B>6SBVTh6%hyZy_%M2{>!*brY|<AN*R*&iKrnbYRg=GVVJYufZX(Pz=+?|*rqc5rEvk_Q@(J<z%CPp{v;@5a50a(Q&q?jFOw
f8@)LVwZ&%554ZuCdH8s*)5#H^Hz^3TzuxjI^nLfZyVXF@V?$7n%=(#wV8T2t=_b8<m<g>*RQD<7;Inj&NYQw%*fJl+Z&pDp5JkE?Xc1Ix+eVig~w6GlbyH5gQ4g%75PS1X1Hg57>9#BoxTIEEBo&2DJOJof<B~K
`dtOhhQ!*3Z#w^qLj3ag`?n5jlK!8<K3A1oJNL$;>8*R9+AoeUdSA0=)W44}y=3(54Gym!J>=)<;ru}}&_i$Z4j6;t{nE3yWk31SoK8L8>{FxnqJGl?t6yt)ptNc3tu-@Wx+<sZSKZm*ev!j@1tVIXT3npRhfg?A
bIIk!lO}b~yZ_eS&7ZsKa7j_u8jG%^KRs|_%!3o7t$QA<dvaEf3!mWKE*YNN_^mpJHlwnd8S!6BbN57>#^Z)TjP~^Embae0?7YYynXLy}Kkj5`<6Wh*@sWlnpT7UrgEzM)PG(K(nx2`tS9d9Dz3`$17w;W0?3I~M
{@(PO`(OQ`>&kre_0vzTUlRW#r<?KSqUKAk_~2}7boWiY+QjL9t;6Ky&X0cFKi;gpxv7?bJArI7`@$=F#G8LPt9`w0JI>?>zAx@~qUg%0kG@bIe1|R1JDc4+(`;D(zM9MCbh>5#lxLs$vCnI@7JZ%DYIv(UACKBM
G5YzC<3IoQ&1>j}c@K>HsrA1j(|PmtZ21ixXaC;1bMJPo;@zT!H(Kfc{j|+3Sp~dt&+^8tyDtlL$jrXG|M#C1ZL3kbaDo-HjtyMirQo*D`|g{Rx2W&<dTSmj7%*tm!|R(iyuM{?{O0zuMb`I2hP7|8yWT@>j~(ss
Mqb9?oUYF;tF!#wPopbKcbE1He{Qt-j=$BX{tYCc=?2j{bY8RW+vaC_WG~LCS#-T#XWqpHh0)B$-F5Aq(6)y^p15an@tBfLe;ZF&-G0s9TbC~huL_Th&3^N_6PL9A@n0`K{7B){Hx9kld+aS&wtDd|ZR;=h-_v<=
W{ZYzzkDBCUX~j?@K9th>(%eZtpx+NglBYGIP6ZRjH3y2tYUWE{yr^A&cm(RzWFJm*%vk7zn4U|n>iy&dr)Q#yy&Vv(aDXTXqXi(o-s4G#pUs#*Up&GX+y_$$DLk7VwuPLtY+Qr;Mv2b-cmnjcHoHKetTx^#cT7r
)H!mt-5ndA?)>BNX6Bb~KQw2|)^%Ae>~a#rnxkXG2?3=Z(k)T$gju~UY}d*C545QGp`q3EC*zm)1Jh@dcD3vmo75RokWsWdM4QIL!^#@OhEHnID6ePt#RFRfP+F)gGOwY1Pr>zJr{4Ct!!&Ek*Y|ZTm>bMqZ1AG)
MbZ3>7UQ@!DyzH&>)(h>K0Kmc=OMwdf4w>F+hMh%1Io?t_qXBviXA&bOV<C*pW4x;{owX>FS(&vkIP@~`a;9>_lm3&lV*SY^^)M?!jRRcr!y#v6hGGe%1zxC|8mt0H5}cxb%)f;)XZSrTzdS^lKU3b?K`M>vta+`
jh7Q6THG=tGpM!Bd2dKO>ST{8OS^Xk&$0DTFi<xg@$y;h<U2t=a`SxtMew}qA8+|vxZ%O{&hhLFI<h!?5q!uo?p8E7qipz~Nmfaq!Kd@C_@n0DsV7@CpS7j_^^^a#WkO+A>zV`a9KIJtvU+?C!(3VJ(sf_`T_aTX
4jJ~>Wu<pE`|3X>nR{!DEXe=(x!gzpxGyr`lGzpOw?6g6q93)iI{8k>s?l-a@<pviW!2x=yLRC{K~mJQl^oG4KWJlAO&VNWR=aGJUS8PBHc8+WB!U@CitAWZXSV)nN$tAtg^C7uO1qS6Q+BYUUD|%4-#UGD4CBrn
vg&NL0_Axl7Jr);yRO&G-z~c!?~*rv-Wlj{qFa;q^Rf?4`fBjUpR`{QzqJcHP&lXJ*o*a_{jBq`S!t8^41Ta_&eL^A?mBh)uZr^rH){D^+s19{Jf7a@xxKX~;7hNZu1)<d%fYxH7@#6BwZ`U)NG}|XhU#U+)5q3-
X24EfdvM>5^(HmTF3839f=J-qo#8R*{L2-``(2vT^@-vC?XrAKmx>O<Gok}~(`)CS>^|l5Wi@NReELw<kn+~CJS**V=L6GgwLew!x<x%_{&?{(m-Zg<(r+6ZjbC}k%zAxW{8Hz#GWuS8@WQUk>sGWb=<{%==&zaW
oAl4WqIJC6%owH7a<gM*VP4bc&6V-OP)LNQ0TPaJDuOH);G9ES7tRQXV3zVAGizOB2GZi&|MOJyKz@Z2C_TAnao;T$cA4DQxh*j1nzKCz%^p(!=YtEi9c4%RHK`LVePaDXzm`9;c6pa=v-{DrH+_8gUpMZ14_|dl
p9!zDpAhXnw$y5?mk`6!G6x=6?PN4~cU>f&HSLLa%RiXke&Pips{H=?W0NObw6J%ruKb0T^EQ_*=Hr|f+USAMzEPXgvYi#=qFRgk^~<i?<jg1Zw^$_Yk3n}`*yP6Z-dLR5q13*kcD=*b+}2~5S?8hL5sUg3tiCcW
J}4uXcgyW?WogF6L$t|xSyzlITe~{5&UYIl+sg|6-MQDNLmG^Eb5Mu2yE+z5ef92t&+gGVKX%7sefNIYownH9+)0~z&E}0I`b#4&VsR7by;&yN)}a48dOiGUk8eia@Y@4}kAHvr0H?I(_1g|NTmILuIVYdLsJQFp
=Coz|cJJw4C*JDyO?`?#yz1>|+paskdwKc7%L1prURj=DG&y_v<$Z&-QoQK3_s73@rryM|tQzxI)$RXgx7jNObPSCivt-Gn=jQ*C^UPJhM&J1E)tbwib!|m%89MgZq3ebgJYJOkD|<6Ky5G=k1}dX%PZg(OJ?$mZ
;w-ss54!q^aQ4Z<Mk^oQ7~a52ufM<Jyh*p@Jp0y7Q!nS5jzjjK2e0{K?b(JOhSy#5?5Nl4G<)jABd5~Zqj3)`dA{_ckB6SDvAe<4K2vthtvl~Us!bd-V1A%x&_2=o%jgB>jkqpaXZ_Z&ZtdWZckcM(-R8{(4nLHe
hx(1nSkZY}-JP#w>shx98d39f9s9N!^+w;4WnKCBH;vyvKA`cYRxkhiO!p<5@TEsP@7;?wuAX^sS?_pyMXd4W@<yQsk#gRsd}hOq17g1we01{_ch_pV{gL#Qqw2mtx&DR+mo=C*BL|OepTkcy7_m!x;({;x)bG}1
<CZ!%^&j8si~S9UUoz>JB`@p@ji~c_pI42=D}On4_TZSMug#8Kv1mxat(VMTe`)s&E^SaJ(Dd8c-}hrP76`NPRK0clw&6><PuumcvbifyHGkysPddJ_?vrKB|K4lQSoL?|`aV0zZ=*iEc3GQiZoY7DLE530Ik~*~
{z--F-rIYiFScqOUQnm={=PTV$;@Np%B;fZ6>VBHzpA9xwfP;d*l@$2Mb;}Hwp}}Sxbt9<GpR|9!0qq1zVo+bS?`naFTS~V!m`)4rrmpW#a%UMn^&~8Ljw(J{q&#Lx@Vuh3p?)~-Zkjzr;g}amp%)4!`Z*wAAfW9
?`_U>4QIUa>ZnZXBD!$>4J~ffLVuL=%o<nZH$ME?C&T!M8ZvI4G-LnNKQ}!1=bri<=beeQ`L^RrXA0T`p8bAxlY5KG%lWK@S!`Fx4E<5eE<E`9c^3ua(L!3QZ~xvokzh0r6Q@?UdS@FK$9_6Nv!B^?!-p-G3=H&Y
@O;I-NAuqLclynN`JFP)&ZM{1K9pV9*_^}g*c{6@=5KB{XniDL#ooSi%g0Bpp;wjMasDm6-tWC**q&t#cHWS6^QmjvZQ7nbJugyBwx$U&&RKo%KZx72vwAe?b<Z}lW<}BDaJxO%wjR@{xT!X`>!aG1Q%Bz$GsXF~
^?emM`e5eefg0HP@r5%zvRF0_qAp>|d0zjv3pdwy^yinB+wBg8cO0+yEp|GP^H-PbjIQH5EPedm@sq<1Z*JZ&TJO5QR^9VQ>%(XAXQ#KFfAi^)O}g1NdOvgG<Ml&-$f+RTKKsGNBc{JJ;rxk>E-(M)wmsV~eB!mM
cAWQU-M1E>CChFvtJ!>ThX?;0c>I$4(rQi_`z+ZQxYQncewTJn{Wvk`WVXFUFQ%O%Y<#WWol5%k3v_R`W@YT^tvA%$)w*oWrso>`K59aK`C}`t&B$354OPr)kalD3OG`J``r-9Zrx#a0@oB9oYg#SN+|J_8>}iAN
FZj9BFB3m(c5LUJ_rEuy#S`cMYwqO}_n*IGZ>>9?C{Anh2?|8tialbC=+biRfzkN`$2WX_dXudu7BAVbo%j5<_5iJYt6tGMWlyl9%T~6&_{Z#tH?JK(lWbbi<J$N7UH>nAn7J}?@}Z&RUJ^n5>5$0xlgsO#S;5Vv
vu-UdeWk|C&uULQg<H3N_lA!;G@RA-vcpR+N_&4y={5As*eCZjeRD7SGX0X@p4E$kd75suU)Q7Am@P{ms;!-<w=-w7<!GGYrX#06-MvG-24D4x;R~9rY5n%FLEr3%jEY|P@8Iw{-M8jy;b4n<+y1a2IN!Sc!<#O#
9y1@o+B?skx$xkx-;&Vny$6gtv0&hJ8LNj*)xYU(AI?0^r%h}$CvVC%N3MGC%kz8ucd(upUGiAtIbY1&pB=mNiYIGD0~71r)A-ANf8C*N9o^%?l8nyH`Mc9*9=Wjp^EKwZ`1+Rn*)4mfu7AooG&Seb+B*+M3tMgL
aCA*xv*TzSF8cA43nHx=w8$zs7Wnhbdw&jmAo$kKso!Ql!Z(h;>ETzW|4}gK$xYggE1vwb{ifno16sAp=s#}K;NbOTk>e+yJejVqMb5UbYINRpt?~FLQ%|QiJH4gWbC=Dxjrr|c%^mY~i@mR1zSqq8MC&pxvo<=F
zC8Z>zh^eMw@&kG7dHNL)V-bi{^zBVZ-z!Xoqc%Ci^c`rr`EW8bii13+4zE&)?XMaseA7|pA8NNcOPj#sVIF``+m_s7QcQ?iGdq08Mb4n{$>vA++)FIdX0)-zn}Tsh7EIqm+a3fTwC+NCv?o%gMYRAscrD1voptR
d+&`<m!2bzbqJ9z*W*!hW^R6LY)38DxB2+d8&2HxdZQ98{6^niCH&L(+dkH((FKzREW30_?2Yji`9Hi6%Iwnhn_tqGhiZHhT{om~bo{)-zp_@l-|6pMp5C?3Unir@gSgF~-+a5|<>`}$G+j33rfrx0bo|uoY14b1
$h=`6ulUcOV@e+^Br!Q+n{t|dQ!_KOyyMKm=ReGuf6HCRHimEP-L2c0Q!UB6&lcuqbR7Kq&quQ}iaK#C?}A>FT8!G;z+PqTF~^La*xPxcbk*V)yFOLX>GtL`G9vZH-#Uht87%+Fvrp%BtF>zDc?*`^`&#;($cBzJ
vi|kuur^1#-#u;pgl0YdY~J4PT+_Nb-Y!aa1`h0NRrLOxy=|Iw=v2CE{-l<9FWx?}>BBo7dhGoPn;y=(a{GlZ>Cry#Wb8E?T|e?(^m)5$*L9kZ-D={Ik$2yG^DBGslVn(r(f55B&UY3z>NJqi>HMoM*-J9de|vh*
=<5fEtZ1>}UGkq}Gwyui?~fkt)%(x<vexq-cy@)Jw|0h^lWn&QnkKh5EWGKhk*B}T{d`2zR<G>pHMPg9`Q+NUp9FF{ymJ1bh5diCF8F*+3$p62t`#JYVqBQhV3Pjo)zN96Zw_=OKh*F0{(!6&?f7%8+rIYtvdw{6
ix)h8tmx(%jmn1B{q@lcBQG`G^2E$wkB>exdxrW?>64q|jJTpWEtlvmo7!o)!RAh%%$$jhiPpB$kl27j`s(MtSyG%a@2>Y6y=g4z_5HDXr*5fTFeA*yciXwNRSlAhn@nFerQ&n4?}CN*;`OU%buL*m>ISkSJHmfo
yRv_Yb;XXqZdt|RV{iYYb@_~~6OQ-O?tElPabCZ-@<<q+zaW3wb@z1*(FPZG8gSx+TKPqj^AEh<wfjAR!Do*49$mXf-pOcp!?<++-fh>`Zc_i?&SNc?#1Hjr6(plF{|v9pEF62F`%|aJPwKI)#g_%;sPFeJd)+tV
$}^qH2lHNCuZ}Fe?7>G5EZFrxjoh@8r<z}gZ@<bJ@HU<@=MbuOVx-xs)5-&DR<ugj9w?Z%>AP`V#!ngEtbXs)yH}o<foEJXJU+I6xK68jUAs@%dO@wr=V_zwom{W|8@=ASdwr9~Cob=tw(I>5ZW%kd>7G5^BaOC}
*I(4~-QWK#`1>qr`{>m0w1VPVOZ)Udqr3lwvx3{&zSJo1wPg*yJbusLuie&o)o%1b-?t*$D#9l}-Z$v7v;~Vky|P}DOXoZ@{L0}u%{PuN+7dFm*KDmXiBzmy_0rrXi|i9mHGRf>@trT7)vvTFe)>r6{YM+x4eFOq
%sYNvU`e}<kL~B%jzn0i{`F7VJ7;`Si`6raTzo+!KDfyKY3R2z{;Yqpb-~ik53+Cj1<Rhk^0J1{tUpn|taJBTcNUcB$A)~<XK9b|i&vMDb?X{zOYgbvhBifuT0Fme(~HHEqvQJi)h=H1nrLQbv}H?%n_b<cfqwrF
TKm3p!?*958<^F0-?Ue*D?;D>)b&elT|bTWyRg$2Mfp?BcQ)ovtN-!tK25hx=@)-}`K(1tjjLw`x9?bf+YL|loz-vjc=G!@kyxxYemnB*J%g7H8o$n-{Cnx|<>zl|_D*2!;xXq9u5nYxA4oJtiUx%TtlPA+{E}$o
<H2Li$@@;#wmaotYtJJs2F^Ih8?T#>UMoM{y68mPcaL7){OY^boAJWBt%8edX4EdfGk4;f<CZi(c)`ILr_W#CXD8m?t>L!OH<kup{`v3c+uj$;T>0{EKYadhJF-i6W{rEj*}#{|vo_5p6^(DodFjQH|8_gn^lbNF
qq(iS&sli;GrLyI`!LG*WpfIyV_P@&>2SR8$lhaXE;x`w2LCq{{k7H269bRt{9OEX_dAUDhE?2uVMhMcjlKFTY+Rb(aMH_-`=4p^RA$~$a|kZKqkQA`Zl%$a4?k2<ko{%5iDA2WAh0NG{P=6dJ0tQxz9jT&u!V6X
^M<>&biAYMv*QcPW?kAZcj%LkJh^nx;fw>g`+pj~dhM?4i*A}U^vJ-jO&{;mFYxd1f|{)dU;1KE(-TiEJ3!H8nW3h^id@nR51h1i*Or^oGrKR@Q16b9rUl}~Yd`+ntXrqkwTEiwjm^;JbsBf3c>mmv7r)i@h_?Im
dl&U9=&ffsXmyj=ue<*`-eO<jW0Q4f;p~?;+jn;SX7n*MrPdP}J>vFkGJIFdNOW6iY5JqBAI=$7a>;}ly@q~&+o5{*Egrw(2OPZfs=Ef~E;+Spb=rc~V>2()^TX!I##h)2cjVny^SPh)E~%e;YJJIPlb#;;>fK+R
e{=nhMlIR$M3avjNB0#qPOEWd$ohqM7uwxk`6<wH?oCgJO4e;$9T<8+okQu_U%a?sthH`hfqgLc@Y|($!K?3<zt{Z98-Hv1?<r&&X|r$SdD&fS8@Hv|9mB1(F<nBvyD$8%|I9`|-#zZ^{)PkA%-VCGeaEd$K7aU+
sXLbsZ(6^>$Q*lPm)MUVG}K34lvg8^d%QHTepnWs`l$2s>KEoVc<}18CE2mtX73wWR%h<Azd9WL;m(n3viglX_C^-l{=sAKG}`dTr(ZQXy|8odhcA1ucL=@kz^DnA7vZ5xyA^)ZKlA*~w9(!MU1DXIAJGb1wC(hf
u9bZ@>hAvzn*MUH*B-s*?~>hhTFl%xKr7sIC~&Cc+Wq(Mt9bM9+>x}r&SmX-wZ7%L(VL%s_m$K1!Q59a{Pm^DOVRH;j$QF=eD&V`pEj90p_MUxRqI!}4(_(^7=QFT{gMWyU)=G2$zL^oc~tv-+36M&vkMw!&v~?A
T1&hvF!J843E^&mY-&TnKfhkAeT~j*V|CMRxZvmp5jbA8w%Lk?p%WM7P5-zk8ee&~!}iDTcWSlj+hon;wqM?3PA&azwbMI<Z94kWc^jr>+v#Z=n_fSz@tfKlJ-6RA`JH;kFUXiTtZ?PZ+rLdO-+gL={_`!LcW;qX
_w>o3V~YE>e{$7?aDKdQZ1}Ed&GO=K%lkt04b2YFa5z%axpjK!#q0lg>jP73{Y9@13)?)~dtryNORgMxYGC6gw4Ih+usSo`?zyK<tse63e<N?!pWAVKW|}r8YgG=fxOq=!eo^OfD;IXGzj{6U;I9Af(&FhSABcT3
bZN`3Gvdvb>|ob_`Pi1)Ek>4q<LsX`DvRWrfg}0X-FL~swo{jW8vW_zr>`I0<H56U*9^|v@@=!Gz24j2?Dfw&{<KoRx>jLPo?Z-G7}*xUdA|P4yrr3Q_w9f8;0If8yLIR1mjv(mdiL>YoiIu-*njtv%V*dJN7q^R
RhMshy+tq8sNb^UmN&*<eP8_WkE8z|M`yuQh2wPL+uhva2HltL&P#W9H%K=~2#5#>(x8CSAz=U#il7KeD53(Q*o7dXD2n<1fA2Tg*_oZ)b7to`w+9SXR|_n(w4lqc4xg!TO!BBUXvYJ5eWB(gkbNx9F!F9OTwWcG
h01nYli_F_5)TG&#IRD*V%^3jTQ`xT2)}PfUPQx`eCC!2Z>7J<r~UrwbgFCz68yaVVn6?z2vQrlvgI-lICI`6(w4^?crS1c{7VNzy4|6TLdiob6f~WRwl9b<rqQ=|Iq|pF_Cv9iJQtKjjGH=Ca51QAo7>@7^&s+e
tkyqRyCWKnBLWnj8JRNVX&4w71Nx7UON5dCd-uixa0qaUcws7^sCcW4?g)Ixi34_i@{twz>(JqeB^vzMp|g*iKMkG-ygN}45!-3a)T*6@h~zi$Q7qo`Z7BJuB7o}el*O2)qy&*`%=j(@v~0Fa$brRwKaxoOwfJS=
2-D<7OMQ5tJ_jixCl5M+DV}_k95W3#d1k#Qj)EV(z4Jjs6YX*5Rw3xCT#aTd{~}TDMZMS6oYIurU<Yqk6u+bEtGD1qMlsM^5}-U8aMG~;Z`J&HXNcf=(a-$SYvHf`K3rmr^bYQ6j>YLW%kn@4OD<R8cY=Z>y!Hd1
_-*w^Xaw-_>smZ{dx~f4h04?|z|kSrm7JH;Sfz6{JOGhUF|cMZ+ZG%-jK2wBEvn^~$qepVS2`Mf9+Nt2f*~h`uVr>66vcg^R-DG-KuM-UW7iOy;6X<(03F%nR4VnU$z$^6B`sOu5$dETi2O6*l%GNw=;uh$zoGGP
nPO2Se_z?u!(c9yLlOY71yFb#R*FZ(0VO+ZAh|kb6Lu~LM=$xXf-5|ySkz;}N}wM%f4T17prTeZRMz@6u=Y~`ipk|0K@~~no%5%QjRB+7p3nk1R{k!<edPkYm$VG6TEYhVNG3-kdJ<SqXDq;2uoayqi^L0Hl?~Jx
MmO+dkDyzUZHC%75;NbM8in??8d;prghR8xTqDH|*V$NjpvB=v30)GujNE7xR3a?}58(xnzf@>T7jfCAb!aO5cCqJD&z%7@&4<X_f8);`eciqbY+9>)o<9GHPgF_SS98|6rXC+A8&6^YpfrROTtZqXne)67hG7B`
bfk0$J8krL)yAoa+Iv3Xg7r^dqxez=-|U%H?g~Nu&(5_7+MjnbackoBg}}4X%E^k#SCr+Lk>T;C6jriRa(dmjn%G;p3A8R-(KGh;S(JYRrrRx_j@O0ii{1-mxX#hk(ZhA1MmQYk4<_M67^m2#0BoI0J08-$Nx$z$
{hdKZGu_<NfmQ>--dTUGC*OaO%o((QrW~r0EX8|AP+8%qLYCx;34Z#llT%R;{`QyPTo=^2HU3bxu1^HuE5OE7F}CXw<DUE2@75=;dxzZm9e-SYI#etHArdj-Xo#yP5=&atSBD%fC*?!3<Vj1S<~wqC$H6~pj-Y?d
!@*^|_GP?~50v6oNv?+N)$~nTAN&q~&h8%Kv&7B8Dq&I84%9;P?hJ3=qQW8-=l&&OO=$kbxo<hK7AoXVzIVk=0=4is9N}^l;99i(iFOp5V|V9&OGEZH83<+qq2Xy^vL4D;-SR_^&2$ypxjZ<754i-o3AzBQU^slV
D(+T~3lsLfI9foPi6BnyGA`uqZ9CWs_{0jGu)ZgKcxplXTb5rsxt`0i1e>zASVIW6(E9#g0xO-Bpt?qyG&+3D#*fcXB!euEo$`u6B)aB~hIcqWe^b%eeL-lzeWmL4eQkANlMwlPwv8t=_N#RFPei2{b;v-6R6V)R
x68pHMlhGm4qvIT7R%k4*C#_hq?QeO$;ef^cAgj2u7$?&a(8dq%X4dGeBO>42Jzt2*txpWs7F;lh{=5ecB_ClUh%W8J37DqcY~gfi<c2gy>%B4q0-lNhd#vG6-lUb;T|&pAyKff{2{Z|1N*?9x`u}vsC!|*54PZ@
YUqI;j!pJSMx&#3?i*_4#q4qa8<+6{9nqH@FZJ?#wsaRn%7^g;%JBJ0z<>C*z7L_DUgg?0M{ygt&H4zNs%Jt!zFJW?ivD4G5gRp0QMz*!r4|Ys422+oFc5|f^t2yahP(FHyCQY=d>l{NQ+qW2%Bd$jv*C)5=t=pX
nlPWhw4FtN3#E`if(V;pONkjc|F^Nf5o#=<&LA;tv+4C$l{e`pzO#hy6Bj<1n3|brK9`P_WWsW#PP>2vVy=UP+NqXoj$`Q`<91J7Wlh<oK6_2t-4>N0>&ppi>&tFW!o#}(m19=&uJKCoitqaCCf_(Q0iLVjP<2w<
xTlo+<W&RKcO3AC?~&wyr3_-{d=Q=-t)yN@5~u?9Tr|l}>dC<fVxi@rYl|Q@#0eMbA9rzC;}t>sflb>I)A%v7s&_}9sB@R0nHl_IOT;1s<N8RZz>Nap(=SIt-S{i@i+X1N@W&e6=@nc_eIdJt2=|MgGK}RqdYMDE
X7iGlFCBUK5H_NcLFE@<&>dym9g9KW$i<9Cd*x7;A{2n?cD;2|I2cVz%1hAj{gXeW`pI4@ErZHc7twe>iqgXg*F+p<i40G`Ymez)3PBQdB0E&xgr|%q58e=Ymb#I!L0hS+2i{h8kQc*8>YGlj0H$s~Lr)YO4Z@l;
s3L5?{-az?b6FJcLK3dT>rI+_=BBo&L|^r)9W|kWc(v{x!#Dq-<k;D_u581OzTw+~)g%Cq07?N%fP<w7MzuP40TC0h)TN_Q9PdJEgNID(U3uZw;X}IJKpoNBCs)v26UyI25xIz8P|FViE=q#zUc4|<It5LKLPUW8
DTD#PWs_bIiC^MSB32qJ0>}K99Rddup*U)$IVS&j*bNvqWC3sVbQ41YS<+e>&Vr@A(A8K$n4!;;z|-`f=fM<eUr9FR^=}Ogpbw3g1(Knt8v=fcLV%B2itfRQrns{wfOj5==G_7a*J4zY%@4Bmq!FNN%lPBF54omu
vh^J{GWUYB+PFvcaFSpZA?8U52`^+$U%^bYDOMjR0#XMFc{tRfFmQ+rUX&zs{>H^WkNVi}OV&L3&p<An17F89&<~8X0pZpLf`6@8W!Z5SKkML=4gS?77pI2o3qP7iqr*0S@?Twf<(&!WTDa+5@G&h+0u+?qGH&d@
DSrdLNyQA0Ax7;|j?pMKkz=ceb!1$;0l{cVaWdXQTazj-oJJDjP2`8A1_&)E%JY%0wY~1(7O2Whklub*pIw2<CX4;tS<eC4v+QSm&HJ>XE>1VG(=Srp|5=TB7%2#vE7Bw@qh)0Tf$q{^P-NbmIq2_nxO_ZA<Z9<^
fHFXiT=K4ODNzTqt`o&mFE~d5l6}rS=M|>G3;3N_0^LH{1+eurOJnAY8OlijbE6CW{M>ux0jDTh6xcuUo%gpvIWRYlj4FDt8k`=!qt8{aN(_jQLF*hbo(@(6stVR;ffLxkg8*3$>I)WvRsAL5tr^gX%?H`=@?cGj
Io4wpZ!-R=?pWnSO?>sQ1og@uLIfTIdVl86QXtAhC?d)%aT5(G4ipa{5U@OQKt3upRJ;p+h^!=m1jb)`iei~NrAO5JR{ks^aytBy!UhsbKJ=(xcJ5v^GnyYj+xqwG{8b&_Ld;GX=S_hMd`KO@J3x#bL0N_l#z?2C
KRVR7R=zOh7Jo0877^(6Ay`z<)cL^X=NoN7QwRGofI(_R@&opO+jsJD?Ds3+pl~$=42mR%yU?$xYVxsg{Ux*4FiOT`)@wc&VD=sfy9cso_8md-9EAtBDf+*yvDWi9=AK1aAVTy3at7uXCLTlpU{b)a6)yFtjKGLD
CF{2mph`h6Gukzp*~T4Z^gS}L77>(y^F(Mg5Kh^QNhs=xBv4$et~R#1!@>i^gwbWUoz3*EkSxwvWAr1>TyH`<i7OZOH+#=2;fvF|8d-!{fCxd97=}>ew;^}}JEnsbKN_2MUzE4?_{gQc?Q?%l`$b5|Iagd6ybYPI
HjGjHBmY9I+~@k!{1rmi^T+w+p^CY14f>SBIUWa%VbMr=#u<i;5k|!tMT3X*xTNb@k&<$6iiF1<x!TXy4bgl46^tBLJja;N?1AorO#Hq<pDBaAR@LO)^FNVi_T?c|xL|d7`-pWS``yy(tAnq(@_)NodG~dYg!m}+
2q*^iwUPo=ipu^8=Q|C_P&ld&0ohTI0<wtWNEDLH{wIhyd=7EPaQf~e%Yt0Ia{#3nuqVwMZVvML0a#%}T7sLD=5&#EH;*E71U_<)+&p(ScP?IrzH&zcxR6T*4A?xVbzeCyt6%iW(%aeBwf=@jZJ5m8ZX7dCTiNQ*
n1(>W{ee$VX~S!8>J^Upl7q`jue+XYa8}{JW&hB@VzG{0vkdq<Az6<0UPejA3s^_89~i7A-~VwztbHJ2{fOTB&OR>Oy+z(v4J&QP#?WNcIj~;7tvB+%nMYA~FKu1T`^Vn(RriU9tq}+%|HhR$_U6wS?EM&>DsIG6
yv?*7(&lC1IeN@aoo-^~Z6k*qYId9!bK0OU`dQyS=P!|?rPx;n@`2aI{01_EL<42OU?Ghzqrd7{AS*eD08PND|4(CyGz&pMY#!-X=H_h8>Dfb3A}ek=PW5&_m{Mz9W9r)C8*PuHi5Ct&4M9@eR5Eo8&F>`-k?3r;
ovV!u3?N~kr8gK<P(Mu+|DoE^&inA+v<zP^$##PRv`ZuD4JJ(n_-y0==XR^EVX!CK7dIl`e(?N<Qnj-)k3sj4L&!$QnKAA_AjnXV@y`6+%z_2M<-4jqrySjOp}!ThVMxS^*9CGdvg*RFi$e0Rd}wHoa55qs;}j7}
%_!T)VI1#~d<ZFkKT@qcRC)B_*V^IXW%Lm2PZh`2R9(l_qkFE4K}-PCLT@fS3rcfasAX?oTc)96S9K&>-@}YAc4BKGoXQzB?|NUPY8q+k!CA{typDfpflQG4@dn|RX<jXK`--@nm8wF%`Z4R^S0Mo9_+g#uPXX!6
Zg3E?GzB^O$enuMWMNS6wpyHUbl(x|)kD3+_2yqpHJal&bvF?Bth|MEh+F<;qOoKTmoQezd4)PZ{D6qFt5g5uEZx)1FT9hizxK{vv^DvvC}bdUuFva^AI3I(qwJM$d~foW#UZ(QTeK+U;+6QABO*wUunPa)V5N&Z
2qqrP<6r@GWcI)?HWXS{r+M`=x`yMsF7Ne-`zgJq2Vu7&$^9wMUp<V7;Ahe1wN6GzFr*lVgt$p9WfvYy8z8O^>Iy{q_`u<t{13$&WnKof$%k%Lo{BlC+#qG?L39fwmUik)4EJa}yyL2Q#{Zs12ndOS<9I=UQ|~M;
`@qdXL>2v4JR$;YyVj{aNxt(W`)l>zBc)HWSox9rU#iO^NY5x73<y(x${L%UvziBwUD)sgWZcqN$`%14Wg%D~;y>P*vu!z_8F=<_yu?qa`1UEnoqNJ=ig<<MS9|%pWyhZ^3QQ+$pBpx+t49~iWQ*>*W&&AfLPQ$x
N5O`@oqaffpIVPYhB3O4z3PucnxjHu6h-v-c^eAToT868rS+N7Uh`x75rQDq`p33)*B2cmP5nBL_s#ve)(cbghq9s47j(_4p~06AKfQVWUYMK^QqNvY%=H!_cOLj51y<X&m6xPziVwa1?ujkQdwgnzBKTvH+7Wik
^su`)A6`~YOl%UsV94G&3;^h9X+F|QDYbG|$bul|dih7S51wGtl%!uv9LktS&3zLsUx)uzx%!=*GrV@Y-t1Ah#ZzaCkPwzW4@Hf~FpF*Eeo>W?6rj$AKDTzb{JAcqf-%4jj=n-jzw1ollIHMF`%T(dd+fl|sfr>j
5CsciBhEms9|lR*RIW;%ji4*(zc4+oxTMfFUioc&tw%WicregYr%AlBWWEU?r-~EiDDTSCQeHYgTNU>-;K7luLO@(2)UiC4;E?QesdA|IFp*ab&6}&dgSS22|C?qgoM0ux&&w~*kv@UdP~lj2En4YG+F<viDc`N0
8|`1dUsO2#sjVn@o+koezOj?2h4g^7@#gdGmX1D)7;VckQ_n#4DT1Py<qkHL7o$m%Z*~r=NQql-RBWXOq^!FF%0pPW@?K_trx%G0;&#^~Uh2D#cDdNLo4nQp$Cq4}<=gCMAqHxA=(_EJ8QD!wACG;pDZXW^P%gh5
PXCFPJ>g?-WhWY!pl6WuvrE$nu1toj@E&vhDr5Jcq+8_rx#5*LZxY!x*P(k?zG|*KA)r!MP;CUdo{dvK1kI~8X|E9c4?OXo!-GM<{<FF$v<jFpLCBQhfHQ8YGm35cSZTV!54c;eV-aJVG`9Qph`;rCmZ(kEx+Pcn
#HyGKub7B4O9k>r6H-Nm%k(8)g+J(v_nN)OMvKnF(*nlL8pz*ElSMzNQqPN;f47T!$8n9?;&6;~hmi_ekAJ2sB^r`3@m$88&v#C&4*2SwzT3NR;$?DEukJJMNK=|#?#&e$ZipgsrkVr1{Lvcth8h%16X`v25%@)*
iYoVSa}TN`2|@u7n2!%jnw|^4zL9LH_^#!dY)VKJ>pO2?&6$gTd}Tv{%|?`nM3I}u+X`04Z{<umh~*3$Vie<l3yb<=fx}F!0RTs*5RLxsgj!vRf&Er_0*Vv$uqIz(h*QL=C`@n8{?q1&d(>EA<b8v_T`;;it^f0B
@ozr{HBywp<te$_zctj6Kkfo0E<rXHIv#JSiVvO8(E>u;g_PYR#+rvby2>;N&Xhc+^jm%n3?2Y}0p>s_I>F?q@SJMPm=&>5qf+;JN%ys{zkrl{-yaJ4K+~ZSDBn}N+QoRkW}M@0$wq{wjo~%3XC-$!EK;_4UL<Zz
$1pgqCSSEwl^rDLNDvyxLq@`F%@lA&*q}md&iL2J4L1rxOb7V+Z$oamnCk1e+?K@}QEa;5p3mejjh}dk>VTs$jhp__sn9lMMt($^&KIUSdk_1)89Q}UP1uMf{C08F5}gt*c_i7iDRrc*z9BD@DJ)M0nn?2S;mG@g
=ZuXyb%DC_pHn%K?RHf8i>CzFH+=YKq>e>t9gjE!e3)o?!LsF$OxeX8mv>_CF!%H4!M4wX*z=X=B=V*wI$=RR?EYdPS4#GMXgV8i$sV%$(!lrBw`%e|y$E-XF7VF(QztK9p5X>rxmH5tdL8+MJmA68{9uC0ey3#K
gHg-p!`H&KpQ&9=bBltW*p3@fR#!{RfP#2<;ma!M3o1so*36oP;PEwkyRuQDX4<aeyW@r}@&jsjE}y!y?V?UN(qwv>1i~YznSxTut=q`mX!1Wz)d+&dtELa$qGM~(A^X>lbSjzVZ*n_azz_x5%VaC)xQm*M3QQ5H
oI=ILD&0C?{M!1R$%4$4Qo!uh*6N3g6CUE`h@Y05-Dw}iWe%&JQTzqey$Z$*ZI=uA^Tg$Cgt@zQBl@rZ6B}$`LMH`I{(Dt2u-FRlzx+#jhcj>DBK~}9$jq268d4|5OAi9cx`NG6h9HRk88HVtj7{O^39EgVwgTBf
o0&efrY~wiz&E=Y!gr~<$!A<m4m+ZO4t5#kdB<Ucy8R0mb$}@6*`c;A4IvBhU|y(^+sLXTb>ONN6YIwE!#TqRqyPw%hPlE|)xD=Vho7X@{QREa)aqJcg$FJ~^n*zWT}8GYFMXK;_h|joBDVQdS5s`voVbRbYUFfw
sRAdc;@^9xd3oWS*n<oQV9(=^_g__#wd)eUxH1t9&9s(}6QXiApn>92#x&ja&>c8WJ4eFpsa#g+lZb}4u&BR>`%@%$IA<IP2qM-ah1v$B7(IL1kX>40yoq?L9k}U55iZJq{L)nX<ZGD2vhcD+g4V{c$QfQaMG=T1
0~<z^vJvd}d3S9Kt=BF&_}CZmsO;YC_`jNaC!96+<Wx+kLMptS&)vMtK<-oTKIEjan=&9|AecfEK9DZxFTk$F2a}iGs!D4B&Ti^dl7^-)<&d)qU-|zA>eL}yzfZ>Mt*sy2R;*{;D~oTzYD9)L^$#X26ITK=?nmT6
=`a?X4uAj+heV?Ap<eFS3LSot=pp2ng2}%rLdZ|ds)j>-82}&_2%0|S5fDM^DMX}?6I`m!q``NNdF59j1+^~NG@f93GW3>Qm0@$T8T46zcvQz^?>__c%_!HFyb+N<0Jmft9R!~xq&E1~@6U6vD@}NrDef@%UuDF5
fv;+*RxeVAO-uyuy}cRLyJi1W*7Idj*uEJBu0LGNhnHaZ`a~x?soN>=d;zh13w2*8nt(|#nY1#ml$OEb<^+(v&%{u280aI{AHggI0YiT2YlQs#_$gO+hm`UPnD7;qb;8)=l6N~r1-ZEi#8{oVo&zk`emh?lwxKzt
uFWH)T8#l<;U+t5MK@nwNx4P7#<1Fp4HMr_<DM%!*MGnu<M0#!@G1ZgrXglzXh+Y*+iN9$cS5jlqhtRjYR;9^O<k(lNB@=tHqQy1$7SJ79Q~x6g;+GYI(t%y_QgbK(5uMcytksV5XohAO~W*i&sdqNjPw0zulwc7
;-UM;&sY^GB~n@4l`k_kZc{$5!Xsv+xs4wOe83QB6dEKPD10WHl1C|-?VLTGkzz698xiy5n3*BJqa6Se)_KuE{j9ib`8}O99B%T<^P371_7>%z&MtgK!>}9{L@iRa09G9x_&yNF>kj0_zNtNRW3R=_$iPGKV4u}7
bj9D&gsgaLFa~93OsLyR=av7{ncW>R^4-egz+0yCY6g%eeK9a3d~EJ6&JHX+5`sxZdnziCDG(q8C#k6Xbld2IS$T}HfU@$1m-91Y6jfEpM<&1%L#LC@?HxS@2trp=t)eW19`*T@Ayq00{a+vOI;VhPE^BZxm@bg~
B<2cGS!Y+245D04{-k$ktWe(lZu=o;GhM9RbXyuX4V3BQQYd)N6Lf%6&&OD2fYKmK38q=Nbv+jQJ%5n+j=08FgGEOOfpOZCtjMqHY#JbMpF)JtU^sA^^uJ}#+T63oVy7BkWj1jNPP-TX#dJilDt%l<$ksutSB2qi
|3J)NAZhv%L^E#Zr036s!e2@cPWsLibS8fOe#A@i9DrsgDpWR^ynK|T5KWhsj^yc;!W`=gK-}R-3rz!HfCui9MxTDT`-3ZA3JPR;U#MmtJ?sGZ@;38tYa|k}bn+HVke88tO!*~n|B>|l*G!qiJUl!)NRV0)*zK`0
-d9@?2r~eK!InI;o;^3G69q*hXK<L^LEx``<9&>xpzHlKDOs4%m#Axp0mTU64A8y=`bvTY;7<DagMABKgcbE%x{y|yiD|%*iGPqifG*nGz;c`LGcQz0m{99e1}};@W#kj33*+@L-OYraYAFNQ^kR2Q7LI%`eHJye
C?J&0%y>Zc<SY@bx(O6IzORRl*sIqntn7kgbq;-)1l`@dc=MVZjj*VT_9IwlKg=Q}mL~%N4Y3GyUW9Y?d7`SmP3wW?o>SP+<;fT!))*Dws}a13GwG(8NC4eOnw5yqz9JqpO@CSUx8ZSv!fdD-$zq?LB&AudREwF{
ioL_#!Xr-dg_It*=n<x)WKnX5g|!VJhRTVKcPB_8VohAa2k(0=lZFISqw7~REBvUw?+?44Eq{>nc6!`jv@HgGRJGYX%HbD(%<kEmoqt(~GL7n5nf=3_R@&O}NFWN2K+z!{WMC=&gtA>sL`x=OE_kUzuY5hq>xaV2
xHBe?f5P=+4*6m5Rk#;{D_sdDs*CR`9Wbzliti08M}F}A*4GP}zoD;0crcXZD_xGzJWcpRNqeLQ1|db!6dK^y6>MF>B-5;|0q+1ukpIgIhzL!rvpy({t(703dNVrNB(qx+-FcOgAxb>jLE#rvmk+}Q`2ihMDUc^|
jAg1v`W;yuGf3*+-ovp-UKiuD$buW(CKBW_J=){{G57z)Pw^lr4q&<fL#d+z0pqDaJvw0+)`v<*y*v?zH9d4oAy?!Y#)x}1>8`rb`J}z9#$%|em2%~-2MO3Wt)8dWn(@xY&BB+;0YwEI_!VP@<9j3?fwhLi5HOfK
_9>6mYsh0r9*r1Ev!jxE;2;(N4nh!JVGUTQt1!L|#H@u7TFh6im!JIM2L@As1#$=0BvqD7#3a}Cq<iX#>O47#rv-jf(I-lnwbEbEYg+*8CPYs%e!C%DM_z>v!2#g4W`G3ZL%R*0i=y96{?NY~SQh>KHeZ@IR(CaE
Q}#_{LS{p%WM{dIOU33U+_+Qcw=ijqv{GhqwC*FIKBO)C%-^rp4T|Wc7;|cs`@NP7BEJqrur<@Xv=$UN7%pL?AaW0|ok-dNXo*dI4$V(WoJ)4~nTnlRE`PbPiv4OYKFbt*P&2_O)2)}}nFtY-mmOEtT-#6T4$w=K
rIQ)p>vqQf?)u*V@~X}9#-}@~XKPM2BiZhGF`EmKS=??9H4Q@^VF|yTELx7Et>DY9n$uAhY@B9WOW@<=SVNe9y~R*~a`R~d!02fQ!PV<OVksI;qmX!LFl5<|h5yTk5SD;%&c?$4aM2q^z1BV;!%A)ZNO@a1PU`9n
a*l|&=%a@UPJb?^?spCv8g%_iPvCBzddsj>YkMtbU56LtF*MbTiF-hFF?7<xG9>xbU`8AnLj!dIre16yQVB4U%qvr4BRsT=i_5W)>$$bH^tKHLHTf6owoT2J-Et)dNM&m!(1I!9L`P+v&x=uO^*68zq^qrulb@1-
q9P^;0SXxi6=KMea40&G87u&Zy0VOdF;(A9n>-U}Z9EJ8z8PSN3D2MBop{*0f9I<Awrfx(2rkiqjAKegY#KEOxcZp=5DAjDAgw=OjC@~Vsi%yn$KLtw`mBSke8Vl7$5;_d;RR@l;~{M<IKI2Cl8=p(ZveHCyvh18
mThvOQ<NdBNZPTGh1ACue1gSYq7DEy@oKS?wQBeKFKu?)4~YMkCKbkLFygwLP+#EO)p;=?RdL%t{)L6HL0N}Fs?RIY1NJ)CR@m2-88J|{oTdtys)veT$}*5F09ulaf=@UgifFxu6uBH>A~4dw$X#XSB?Xa~U78$D
M+w2xOabE=PAEoDr>m-p`i+BY*SCdLVD<rs&<AN!N{;nkSBmXk5ni6N{ZMOVAr+z0QC(YK8`4J2{BnV@eEIFI5T@Wma6#gu&Mf!!r84m@fwyPTZkMHbQHcPsDGY)DlfX<4icALJC`h^Oc_ol0pP3EQam`t&wCWVK
aai+{C?5sM>fiq9N0w&@Kl^+|<ES||ga>iEJc0g|bNwrqX5;*5g{cYq38h{-{pZ@Bsnm<W0TZv{qa}IoAaWl7lEusI8d-@@tE8H1<tO^6BghT$EMYXAWdjM~Dhm)TLR69VM_i3f(NYrO3`j_Ig`i3pnJzAf3G}+`
jy_{;tE8v{0<(o5*I!Vgt7l&w9B9LXo+v&m{`}VTVtA?OvH-YYHtoT8JUIR>j7dug;q}S#gkYF4LhkTFWqlTrw?Q9F2FNA8RKOsa_Y923%7$lM-ZfFX__0sj{#?&pK25#=?w<6UbHiZ`!UI6|j9mQq{$;1MZfpwK
5KY$n0rXM0exznmygtw6W0%-%d;jKK=rg6kFs%U#saT%VXBoH#U7oTFn&~xtZpd2-;tpAye)pV!oU$X^F?`Iof{0ZZE^iz%kMkhkYaYUh-~|}A^@~HDqVy;I)QZ^|0Vf2AryiFQ-aMM|+)WE%_+$SVI6_G1M<Ha6
II4T7^4{x*j{vw7e<sQ!hX`xm9UVUWX(rF%Lutq<bT$J%--taKLtZr-9q_xbrhhCvdSO-OLT0kN=-;?2)k2+q%5U!2HNEIMdiIXMmpd@2k-N?Z-l_xxS_tA3x4GN0Jia%<JSg=QH({lh^=QpdIL$;UQ+lZOx7ti@
B&gL(&h6r&d+(S)`Dp!hmfkxx7b{O-RCYCjb3tAXymKD!A{neD>SfOmUcT(k>((+B3VjgZZ}xs|Qbv_@9)#XSSbVO}t_IwDCDBQm@|(oRqOm4l%r5jWZv?pt;zep05yZP&Bm9r9ey5NA4ObQYfG*s)&%NU20j%NH
pfLucn3~%+Dij<)1zS)VyJuIOAM4tP0SVHp53TGM#<oTh|C~5^Z3^x>CHU;dW7D~#2oHr_o$rndhOW0~H$BW>i-!%<6{(rmo0_1)i{Lb?{Ok`vSGB6Hx2Z<JqX4OKvriut^_w1~!y@@1NCJ?4MQBtFL^VC5EDVJO
Vxe`%$b8R+7WX~&fmT_>{Jit<8i_lW9$v-IE>yaJy-jFfM05DQnTCOUJtN69b|OIT6Bp8^^^japxu_Fsp?GGy%;4AJRSwDdw*%T!p;WhONYHTM@W3tO1<-<!rc~8kRJedl63S0d(UTX5Mk@S%XQ?EAvTpqe@H}<2
%n}s1ra1&~0iyvJED$bB2jw9pX+SUxMcgmpnPr8XIUGGAVNiIJcDHpHl4t_c4C1xbj^x3n0OC_D3LSpGJl$VnK4*yx{j>L2CMz?++6COX*A-*;$t9ae+2$zrJIWncTA;Q6w;3IBx6j*O_{)nG1+7I~@(R~6`960S
#%LL$Hbd1N?tO=1btPzG3<XFZ*4{jUZ3-jM!C*KQ0|HXPNGue9N1>oF-t9>Y5uMB+hebs1aBj9*Ff^T-EG^I6nGEJn!XlA6U;jcga5SxWJB6vZ>Cs-pQ$E1m25lPdueRg1O((L_?G57OY^KHU5Fk+qgC&4a;$#gr
;+2<RQU?@-VT$@J%=C31p-H^#p1<LQE_ps1e31EbbO&Mr`dG558}<UklaxdVIjy}Wf+~}y!Y?M{8%l1ho|PSiZtP*AE0&j_iV4wBP2AhA!3rz@NFyP5vesU{*JRLj8c>Gi*Ds#?{GmL-PB`Ts>Sms|EQHvuZ5L}X
4^9V7$;WNt0GqWZwq#m*&o@3;d~vr!c|{Wmroho~3<L)TVi-^=w7OAL3E%`3NTeepR|$<k-SBexgjc*1jq*dgumQ<suiTeY(r*<slC7lEjs$*I#OCD**dEDBoXJy8Uc9#dDYT`<^p~E{&-p_Tj$~^58&K{c_QlMw
P!PJ*5pl0(K!X<mazCqF2=B^!_)KOwh<khsSPx163jnkkfT3;;#hT^MmSll)$7LITm%8QIg-2@gDz@*!plP#@eN5zXRQah&$psGgXKUwA@%RY>KIznM3x$Zu$>UEdBBih#kZj6(VDEj?B{4fCzYoDVmuKJoQF$me
9}Y^qZ^IKRV{s9Q^8cCH`1jNHC{xN;z)dyPczgA)B&}XMbjcpT#>ThpG=@D>e&BvP_(uX)^!LkyPtuN9;0`;y;ey>|(&Ud4)Un}nP)nQs5BOBCZFM?LSyo_Z&Y~P*svA-0cGx4euo-#<^3--|u3F%#Mgq_ifZR5o
DA)WL!~CP@bl&u{|KVO!wnpOZCf(T~52Rr9iJ?8<{fH$MwJ%1}$_Mh=7}brSCW{EDbLF)_tkryU@wAOXx(4NHWO#g;?;WUYMA9+X9tH16utrKj;VzYtrHQrnn?q#}QsYd(@cVqE_Rj|5x&Teh9g=XYt!Yamux#VV
S2Vbf1L#(U6BQYjL<mAr_AfUkf0d}6{mrPy(TCvy_!AKjho@Z=78H$w0w5rMC=Lom%!hD96d%VzyR0?b+Af0bj*yzjqNx91gK#Js4Z_#G4L>)mD)ZM@tz{|?-wN1w^@F*pmpd=<hXy+<@CJ~IJ8XX1oeyoUqvMyA
i_Ol5TL6#IF%%UUJ_(pe=GD2V*r5YK3O3?x!`?_0N+ql}P4>;Zz29J#9q+x${#O8LF@MEw>ynbwnt0w}@Mjf?s{umJZaWmP2*n^Dr}qF!?de2ItDOQ~t}WU&*jH=HKuO)=Xv7lzu!X4Tcd)cc^}WQM6NtfSanQly
O+OpcktZCHhzB<LqxJs<2E#xC0*;@$QqH+`98+4)<h0z!drINj{w?_WN5}Z#6nNh9h8V}42F+(3H+JUI`ZZH>1p3zkp7&pOlz@f309^KoKcCfgHdS{0=$}|)Aw&bL;TzLJ9v324S%5YW>cIhH9^br`l35T!mL7LO
q$Cp;M%d4-JsTnYlA6$>7Dmz!VF*2&5I`Ry&4*7viU-}^#fCQDvpKhYeYr)K>mPAQ<mtCXw=JEQG_oR}gEb_cZFT2(d*LNSM(DRcB2&djK`9y)iqEtcND4pHgyJgb5CA_g!t<WbsOqdh#R^_7k<Kce-RHA%)+^;C
g>&2+srVUD7&CF6A$_8D)nYsm6kC3KVO##kl*$MD(ONx+jsMl=I&jx|$1B~&Cg&0pnEAttu62sv>i!fDPt}baXY>2$&)EupeBOx-n$nObOFIPxf!pS954Cz2*GC%4l#wqP-!!ULHp~7Vgqr{_>Uw2dmq%=h!5&Bv
_{4`bw@+?re6Q-h+|TlTQw00$CRYiFcdF7o8p*<jh#wrc=fmDU4UJM#kv1DT&m()L)=n5&2<0e5NI1k9IC`c6+UOd|wg9!%siAI%by*#GW;57H9)0uQ_xGJUzUg`zE`jhmERQR;ti{Z8`N$8{rPJY3cf|4lZB@9R
ECpt4A@lRxI(kR+{=WOUt;bIdWmYxcyQLcbQIp37^A%xEL>YL?gk6<9U*J^|pU^f!jh3^9-|N5WUs;MQ)mrbD^1J-2Bz8^tHnZqTkL^()+oZHV=xNliN-^HotHN=jhuuD8Pim^me067;5?|6KJ~TX}yb7~KKQe1G
i4&d7d1LbY=TpxpOsI^Af!tuoE1kg+no`R~OBFK5hgIGX-WoB{DTe2b=IBiLtsQ|avGn8>Qt>m+kx#976$_!I#dI^rq>BWf0O74c1~L~GecVm9&+~cft+_wd>mR&)G_JR#R)=G4Q*Nsgj02Ab!Q@fC;g1MOL#E<}
Q#j)S7Fkw1XVyqT!kMPr$_ttK5u*>%lmP(X$JJx((1nxI*g3uu@nhQGJM13UUg%WPy>q6#iT-rdC+VkLhcNOy1`gCzR#DvlKqF3Z&;jPiYdCAqs*Ef;8GyfJ{B~)T8%o2`q94zTdu^Uk!U?!F<lMEpZh+e>KE3zP
lr4jRv^?9(f6W}D$eahgkuw`yN?kk>eGKL2+#9hwb0^2er`kmw`c{XbD146Y=5BTygffKkP6qa?`Z&y&g|!(T77X^ByEuC+=a0Gh>5z{CO}0|tqNI?qV;3}zru_qWM^=yZ{yNf=EOG<x=B?_yy)J5S6XfrN0ca&f
O4-kee7%S0ccg0YNBL=wNZR!Slckzn0vPd|_Oj2JE`E??Nxo?N?6k92Sk{6d#H?jk_}gnz9PP4w+L@xw);;P1p8gr|j8R~E+x0h3z)bL_#%g$<>GNUPlrsF?YO_l|4}(5gU;lLK;n8z%6y)viGX^YBZbx_(U?!jC
9@aiJcMvDu2-gQ&7@jhs=`ih2izKK9f_t7`U(X*0<#j4g9E773ENb2534K16PPrZkbmB5-kfhx!WTauH5&K9>C+3NNOPyM-===%og>qQJNwQ6f?`1BpN~<WI`?%qg_xOtrW>ZJE!bm?TO5lU{<dx)(i_jx3M`vwM
*d66sUP(6ce8M5lprojHYsW=xPj-e!u~!C<7y8hHSaB;vUDI54;o<=lLR64EJE@slD9jb6e;e<Lq%3t7h6Rm8*fw0vc7NYnh+X>VSFvXon3}VFBdM4hilSgNq#;}$2tQrPoLd6Tw?$Iq%vGCQBOkE!z~X3w`*IE&
e;bkT4ZvB6e53Qvt%TX`$B2viBNEbnHvO0OGwJ$j$=5lehF02VE?%WNh%uj8EcQ8|<Bp#u?>2(ZLrxXl<#m#{VbL8jGC&dUvTl*iYot13f9&u||87)lvt@WMZ{3}T1Z2nu=hfw|DI7T9HF)gIUj+orxVUQHsGutb
3662G<52(5FZw6Nzy08ESIMFkxA4?}5tsH{t=l?sA3L4W9GA)AcRi&^|JdRC?YwjP%P)h4<)M~#Lb7CO9$sEfOH*DaRzor>4*6L~>!*DyLKnUFHqY`U8UWh*O3oEOCfTr{d-?%!X5DuDtdJ+8B6Q4YdSB0lM58Z4
GKUQm7L+}*NB%K^(jyP1hrad;fmaCa&mAWVsd*9hr|4&_q_f#C6QbWGXtFQV?9RXElXpkgbm~ei1}UQ;3JSnRWb7a{MjZ6Ni&v#KDJaTSlL3Bv<CL?3w<_B-j54{=JFcj$Is=I@TGeclR|{b^b}D(tXXqn5kF#dn
7Q@+<M7~?CxCx-e^^A`*N7Y=Z;E2bA0vGXab^)o<=o$5P8{5^t#JrVL3Lt2!#PITQ9TU%^|I`uJ98<n}G)%YnX&XO$Ta)5LZ#`3|aVXn>WGkj0j*AKVUTWW2t03+8ON6KV+LK>can-3pyVOMm=SJ}}O)v$p&LIm+
yL*?bw{&Sxx(P$yxA(?@LV&TCw_dI=R~})v9vnr`QTR&B7Hn*+s1O_)|I-~?vYm1PAW-tg3dp~GJUv#k2dH{OE<zd!#z_LfKsFS1Bqf<1`@R4u1o|3+_ND-niurhrt-VxjD5COZUQSvenN?X~0k0zOT+PmplF=3K
OS-%*;qqMn-{s8<Azl&;cbF4h20zini9aRbvsAot{_QCS9{?yR2>~13k9l!nO@L6%tTPF_I;1F>Giw~8mZT~8UXYT*21LfjT`<p&*IV!JGmYtPeKTHGo(%GIi%W|o-T4PO2laL~U6m6Tg>Jl|RR~_m69;%1%V=at
3YGG1;o^Q;)IaA%jn2GK_JLWlU(ejaU)SLtz5qHZ03kN!8U8^dl5r+g+j|q{GKvqsE4<JLV%c#!8aYOS;Omqpw<cuDYSc(p8Q1$*93-Q0lduLVf{(#ZFs$s;)!aUu;q$wan)UPLWlNQ(V!T&6vPzt8XpB0-^dAM<
Ul-=sX@CCXlIn9@==ZvCLsrD&W6!m7sV*g8Xp0}JIxV-;o3cOz59$}n222Kot>d;(1=XKWx?>S%vm*bL_3-N}Sg;d}(8>{<XoJN(AJ$S@wXF~LTnPjF0OF-m{C=%~Tk-T$exHPQ<YC>Q-k|;({3ve<pTfo6%{`O7
f^QA6JGV7;jxotM0gty{MRF@U|3T4E5DPD_tJ0-FEi3K;@RFD?ytK96#0#G|T!AOs;8C2Ym~rc0cg;ZY7|UhKLa90xY~pf;IHSK1-2?+Viqb*KksUk%zw8}<Y?VLtjCI|g$W5H+2fjDba$G7u2(Kc%=)XFp*7*Z8
+!mEP1$(>eJZgIgdN*`OPU00wE#!`Y5pAwzd-=BPq)}%_?e~@wCE>;N#JhYoQeHr5g?USTOA(n&6yaoZp0q^P2hB|$ErtpP2olGF|DXR&LxBm<?kfN=5x@~G<Fn9ez~>n3O|+OgHp8^rQHO6L|JQ1@W{_y7Q8r}6
m1Gff<ss_}8iSH0u#EF5DW7w8M4t>bxp!Y%@#ZJZ=2l3aP;rz#jg(Ya)3w-$=J0+YoPLdM>m_>`&?M|e#vl4=n<oC1k{2f-cXADC<Z6`LU<D=|a2NpmS_d22swpafM)Lq*_LP4<5z{uz9kJfi<@%^R$AEze@BKT=
GsBU76YHTuA&*)Xf`Neag6Bh4fd`&SX5vgtsAQ3u{eUHqJLxyERj9b0yy4!HFv{RRX+=7D(C5$}Xr<<NP-?QNvURE0`}vDGFNnlpp!D*Kf-{)a+T7q|q(m6#Np3_#YC9(Vc1bK@ogJm1sOJ_eBK<Yy(5P|hw?cJI
sc&ad>`*fN4sg;ZZ1wO%Yt_R-Z$kwI=bvXw`$;l*mIyIAw9j5w%jb_Tx_|*00DF6eall6)>>K;~xVt`JPT+k6&oj!Uf?vQ}<Lh5g9!V>XvF)UHSf1=8SdY+?<8~{5dX5HAPh4c1W$p#=DZx8I`I&?EDh@+~R&2hz
wY-^{E6r7UcSaA_Cm=FzElRcNI*Z20f+ezcX|#GXq2J?6_md41i;Uh~^z!eMpK(;b-z$TE;$6^m)m!>xxUC?WQMglQyhIQ*Tb7vyd7PYvwmpmIyNlz5T}TaVZ}M250pLobCAcSlL{MQ%s%gM!;81}6Y0LV*OX`-I
eCY30FT<iWNf*#1pz*<D4}=Am%FEp0>(=ukL3}Q@tUI8${m2!|&ut}o3?3fHmMR3LFXsf*O-V6Ac}<J4+cH_Q8=r&vZnl{^{GE&)GK|CG-2C2!>s-1JzE`xxuVJYCsR;Ga<97Vqhd1<*t?_?~YU+Vp$D5*%SlO|%
v6h?f|LEPiXD`|8-Sh<=&?+Nng3X_`k(n;=0*T`#)R7R0N(Hn5As8{Ml`oc9N}mH9lU8`j$=;g|G>@@AD7*Wy=napNk+qqjZga`Cis(y+`ywZv*;@rp9T6Z9QzW%$e6AZQ;-=@L?<cenLnb~teC<y%=z`MZQ+Lsk
y?#49F@%wNsXJXi0YgE{g;q_v6f2S_tTUa=<W9DTsUFf89S9z*34=yq^raYwIERz~Duf6ipMoY?N~$(U5zpzVlJZE6`|_%mx62yjDq}WQ@!rpn_(6b-)q#d29(Qh+sMj()6=mDJhPrKNmU#AnDX@foQ0Q~x@{1cf
rmvn-pa3MEC=CO{aWrS2hf2y9JOBOu!|W~uUOB#LOY}Vi)=>&50qLrvX}l0FJs9%);p1oGxf){TAp6IW*jymnqk*W&<>SyOKR4ALs<$<+-mU&+st!Ro)TXDrR}B<4ym-$;d!!BVCG;@MrZC8@;$b4x+cElNW^<dS
9*J=dRthwd`*VW#;tC+_;>YGHmn*IB1#U_+0htv5JxyWn*u2n0e*6(55D|=qpkWvw5rw2f|EF8oP$>`uP6g6+BuSyP3x9R9lx0zUmwER*Nw?IQb`BZ(C*@DgxVd#g!5AP6h=oASr}@6B-l~y)M0sij(tA`Z@5p@-
j+7v#KhdHyMsD_!59`}=0@&IhC1+|INHycx=@Dt*{Q3(_sT&zwC%gh~X@Z)m_YEE=s5_?a#G!}3qU7Y7?>?1JOAu^hA?R-MIq$KtJLGy*Ey@k05>!f*#ZX^3IP3^s6v+$M88vYGJiYGyH3TT;0P3UHD0s0NlBCUp
O`)UwlteydEuXe>4F2e}m^DBmu4^P0;NDAuBW@}vJzn4mC;WAahOo5<6J>epwx?AqJ|G`?DmwhBbu8jFN;TD=eN-R9j!KHP%x(SSy4gE$%g<1+?3%wanpAKWljk^&Icw+`J3ZQaBDd+pW0I8Qu}z-t@`zSl_%47?
svy*Xosk@3s;K7@P%4^8{q~5x5!+7@VF_rF62UZWkJfh>hdn+P#G)l=^!%H_S2H5kq`=@d=g7G>*g0xk%7My&lae)AQ0uAp%BN6RrM+pOY(dgB3jc!+h2#ZW>ZR4x0jI#;H*U{MUS9%VgdPKgB`yt_SJBVs%JZ~7
JDJvOZmGgs@nXctf#md-{C4xgK4C!P!%_FlYj3U{J9p&DNamX+_o;$${zK4Y`=$Ql*6C5VE}Z^}Yw}YiTbil~xU+mxq<g9dFKR`of+~fTFSKR}i$i&I<cy%O5dIK{a25rJj>0PoAXTuRQmmvxq8oCGdC`})YX!x6
E0Z#3Li&~7a0G-`Mh!5G9_ynpgd`ov(q@RkG7+i#A}>IPFs+b4K~{4(Oi0nfueC;js)#%liwV?75`K8BTP{Z1ikV%Z(27?fA6ykmZr5u(O~5MmAll13bd^3@)$$AUIObbPm48vShp8)h1}2*oLj-o?oM*Xq30KfP
Pn2iu2Ywsx2|?Gtdi+?yNSJ?r)YTl6HupC2ZNRQvpa_7j{KQgKnjC(_nIKg>Y4(B7U8OqX={{$7nu7|Nw?yO<G>2oIb&T={vt%``WZZAaO4x6sgW69p)ltL#>p{u@KzphT9BCt%VElx_zBRJOubu;bCj#A4#Smb3
N|<E_^{eUs#$z9c9KCV(i0uVP{f1ecY`t)vgm$2VqooaA(?#AO+Mmi-K`Bsol_-h-{F6WX5a4dN@HhZ@_I}4cRCbx94-t|=0s^IwUtM*r=k;yB$;dfhAnPJnI>&>AHdt5s>R2Qhbh==%?=Mret=(?raOLCAg@O#;
`n_M4;MMU^^~a;SvFadb%z)9~sF(Qa!s4qs6{F)n>Y#TvJU-do$dm?IxZ9H=oE*RT?B9|+^3f4I?A&N4OPTrzQV~NA3)A*_<b92t;%HC(3g4u*g1Wsw9(#FD=+<FpQT~~Bs+RIXyJW0MTd*;S+2P+B>=3Umcutfz
S4vd@O7<k5HqZO;^xfn8d3%1y;yC|DcZC2aew;b@vaRXo7-N&NCHm^IgAcecJsR8QnCt#3d1vZMm&&5byX*D<5z=~gnC8KZNI3}S6{~?!3QrKOE?_agB@)hXI`T#2hZt)j%#KTPFoXaXPO!9dgSf^Vs^?1F<Llgr
WT_riwixsq%C`)lM^1v@{1N-bug|JE>m)4o9?fA2@s4_nI--Q?#G|9d5F&zNW%B~YuifpV17vG~YsW6<hy%5vAd^6sE|DJ9pl#I!#_oC9GeAnYG|>R_I)dLRQHbH^xn^X{$qdF#yc|%p!#p!<-PE;Mpzca9t$JPy
!_}vgZ`j<-!OG+k6McECQiVOBV&{nWzdf08XfbbGz5ivxR2-`FVXw{T`N`D8K6R0n#&hEn0mrD0!Lo*8OUFfngcktgY&!~mBw-1{uWW9^m_MEHz$X>R8z|mmmnfM$Dm~qv-9`4nD4ycO(FAQKtFkYM<0J?s<0X0^
>t_$agF>cd|MZgqrz#xu^RfXZ)1C@<LGr%5M}z+~X;^zIh4G2K!4y{uE&2CAk1rm+5q<|WQrqFvv*mhLG*_nmW}uvdG+7>rkfbCtMHo8@Vse4+y@ZYZytK*JQVczd<?k{oEWc4M6K4*qeGeuL00yX~2vH7Hfe6ds
r&6<Y$e`wHagDi2Wl8>lkOqL5i=t4>fhMF9s|m4>=Lk3Yds#myu6ev^Rf9VEhelP3zU~jj;SX7oBD@(uR5^m@m~@>zBp+_dhb!azJm6G3n|53$<$C0)GpnArWOS<rFV!ZTN>dc}eGzd?tE`^89cOc0MTJVGzPeUQ
X8OPKy+rS4ct%)3%&+VVDkkN?1E^g_W<2UBRo~!z0`Rd{Mt}6x*$q{_@Ak2evgxYh9N`Z*L<2<##%{}d)BohlWb?a6jwg8Z9MkM&wK!5od*cWaBx<ek`J}k%$rzkXmPaQ;GQ~mNkp?N1l8kbAY*rIZ2qpc9Cip~S
eMr#QGt1JV;)N{xoHYaP7ck*NSRt44^P9YS^p~kf*A2!$jE{{^4brZGL{NNfwxAEr)`0)CSC{rDf==KRkRno6rkWEQ2kg_~P2=%C#89hrA68ep0W;l)GpO@nDk|Cc_~EQ$2M1FUb2)_bsk-)f)5vcuEnU#DJSgo*
5K6Iq{L`qXzMf-o!vFF09dI?a|NqxHr%s)A=d}0Ud+(x2r6p;JCY1=4JyMdWR0^Ragd!s=h0LrJQKHObl&H{h|9{`__j$Ol>$?44kJlrubD!(JuFrUn&n+4C$W@dl#d+6oms^eGTi-IatayF3t7@0=i8YT-2s*HO
L`B7#L(~;kxtRTwv3z0I3;blJT(pp)Js+HZ$LdvDSx*Jiw~bp?sHt9xrOdG2W}BI`bn1dyeW_!;PuBM(J`D0wSRA>8>9?gmz#$~n$0tIpXPb!8jBcJ$Pa4CUN8Y1T(<nmgpoqP}Ld`X`yEzk;F$rDs+KWDRi>U23
%8DH>s7nVjn}sx0ipv#bvQ5kzJ*6u~%x$JF+~$xn9~4U)E{aX5v$>Ra%EEK1+#{Jan+_dq>rIk2)zsE_dD>`$+vScmTujH3R9Sz%^*XL}uwk<>&`lO$D~F|D6Uf$6SF{$m-{Rjr(qd_{<7(9U;-XbEUHye*7E1ED
-!<<%_M<mj_{urM2AN&ULRT*PdZkoZaQ)_@P<^?Yv9wE0DkWhP($+I(<(AGkDSTj)^C#8vuAPf^6hBj6FS1;j;IPV{<hO0A;>s>uIO~%Fed^Q$KI|c#1RtK8VqBx(i_7ZZ>GAtw!Q+S^{bZZl?)ze0-a3fA>pI+T
SMk&3Dl^q%^%<tX{e$&YQ+N$IRp;7Nqw0Onj_~D*==|7Aiz|_OnW0r(D?_u{B6Q1O$;!*VGoRBo#LC!T;u<KkbCB>ZIb|d+@_Z;@=MwHYNruVhbbXr;Ya0W84*RXSgu@S|?$(xvtLy{I#iTsUe%;6`v}YYVuUFk9
%}`^=a|N)2D`MQ1ss<nDa-uza#CM42@$&Ag2c0#4PSovh{W>T8Dvyt!cEBc=2V-t7d9uOfMx15N%cjlU>8V^HG3i~;)8NGSzPYpXjNY^CX@>*GgFSg=w=I(JEA^3O4VEmM#t3k!KDW@dq|(=SY~D1djKc=JBJ-Qo
xnc~j%`6b#x5mjh#BN{EY)+*p&3Yipq*p|0!Pght`dt#aU1z5U>ZUH1l$4a8NS9jU;?AcmE*UB?Tdpquq80zOdFvJ9BrbQ1zjwAwG4^P`?&o>Jn_juvYTB!}!s#-~N@Xt&Hrk}z(lgk4eSdji{)zVGH!D?7ZRh2U
3|?nlOjB`vCt;n&Ka0oJhZf@=7n<y=(rUL(d+H-&)0P)Z_L~}|0{sVx(UBpv`1{Vw)_Z7**&opnxufnO8e~3&rXga%GgX2wAgZZtow*V%U!`DG+s*Z(hI_=vW>lV7Hzt>upsdK2o6j0d2;(X}2>6V&0>8&xP2Q$(
q4Z7CYePTpfi=dW-W^sUR%)_O^u=YSXDj9vmkBDUR<c_bYwi(yw3@wb(<asa`yiajEhgVcQxW4<t)2VW?68ro`Z``Eoh}g-Zaz67H)E?0a~y-kc-FTxE;L$Lr2u47#r*b(KFoDvD4ojC-$3VZarTc)$&#}ZkXe1-
n)#o{zA>0|)w%UM`FOqR%%`o&cX)Q$Q}OiBLM_eNb;7$`6RO;{$P5zt+ao7r3qi}`^^E3NnS0)+^3x6~sT1Gdd{cD0ps7l8j=MtBvz#90%ok)Hw19E^tn^|bjxdcG?;K?`RV4oTJdF&kZ>mva-c|vMx>LM3Q_DNt
Kd#oh-4^Y0+fhA9YGY=898adySG{)csV8@-+eMeAgr(dzqpM}?<6g9FdipI>t^nKRPYpUJoh9Nb*!9P(x9{jPtS&yF?&Y~6Pl;o!s>v6;&zeVut;N`{qL8rUR`xS*TX)*RJ$Ak$k>j5U(V(%bR$Fy*WM#J7z3Jb6
(prRNAVAc9W0q^`b=fnMt&RG_1mu?2eU&M`H*+#Z{YYq*VN&jV$*`$iI-`Nj^Lz(ItR;R)q?YeURm%{*L7&C8o^O)d{H%$w{dVIIACSps;hvPK6)fYT78^6&MMq28oSSVSC32bDDtwJBgQmfXtqW!AxE=lCx%0#6
=#Ts89@-@|$&2@fx1F~-<dWd@q#=*%oKJW$mk52!!`jQ<74*pudEJVslfjH(i!CWvZUcr)q1(|pM+M&a6+S3pZTrD?4`a#P4C8q{MNvG^Iisc^espheb60Gf!*>T?8|e){WULb3UFD`_?XE88v2d9<FeAM#&)IPW
O+kvL5yj*a_!J~BE6&ABr-^FwGVNq_`GgXU=qbB1c`ay6M?P*|`CD>|o3`(~^XlW#Xzpn4`uU2LISeCZ5epSzTRUS~$)^=|V}?obo%JjxuNE(_ZnpWSz{^>$9Gpy*xtU6r!V=HZ+JA1CsxPh|JWGJZMOQpfqg}_(
mCcy#8*Q~#!=7bmCflScX5s%(jIm+RB~?pYX07h*?zf9319=}=Eqok&oyXczC_uoSi(6cQi*6O6abeJjU#wn^Zf|~c75~GlK~jrbKX0r`m{+8#+_dqSP|`N(xk43>^F;*r>(9I{x@(v2c-rH}HQVE6zT(c>>DJV1
5@UDj$h}3=(rhcH>m-6zx00LhKKxXjR(eZ9b>Ung9y*gpUSP!xWw&|l@hTj3S(-q#IB@+I!@oYyQZiVskJq(+$_Tga+0#icI2(?0EK_y)^*fj45Ag~3N?beE)#Ak2#3yPs^ZwhMDXTUv@X8tRXTSTr;<EGf^GEC1
T9U)T^i+YpdhFDQ9HvZ9<pt4)>e9QG(lo1&Zv3Vv3Iruijkv4beYwa){zXQ3f{;Oarm38`W4?+Mx1E%vp1mO_*=X9ea;azcxP&Y6A6P$LL3?MNtV8F}Ssc0shsKcO<rX;W#lLZ%>?%8^@T8nm^BuYZ_pz)5+R({F
<u&77*45*I&VgH)Lml(y-L;#fdpoq>H#w0cssG&g=+EMS8wCb6y$*`EY14c~zsc{mFnPHq*O6=29(gv6#>3(=(B?N#Q!+J_Z1m*4`7^E(WL58!5>X!WaPl9GqOp#i*2>i!a+5A{>EqgE_Da%YAm#__d};Vt!Okj{
qCtXNLzUv5$j(heinMRp9wlm(3S61j`L61}S*N#XbZn^KZAJBBUFWJh;%h^d`dreavzUtV3_<qPbe6e-{uEJb25WC*xXcFrRw)D4gEh-v9kgpP_U-yE^)8y;Y@wi6q^!0eGF7yDy7~LX6IDrNiOEW7#=JbCg5ecH
ej=ALbk6x+{HT0nhAy4wKH*#a{1J1UvnWembe!l|;ptkEw3jE4k;|{(24)Bgc%65NyCBP@D*y2KNm*4*+bs>NK3iL97Bp%)N4Ke-O{E#sZS9TvGL2anAgs`|+^AT_J>Y>azov<U^s+XYdwjlDQ{;?PZAHB$OnAiT
B0i3@xo+%`Rb|aQPCF7PZkVrf;RJ7;&cbyOx;aV4$5iheowPX0mZdW?RX)4_xT)<`!@LwiyHl9J(z=zZv0c5@-M)LHS4v8!NZV*)SDomq1_$1gVLLa)TP=Tgf63W{qIFtfMZ+8Rgc`E0hrEsG=W1}}wX$))w^ZU*
Ay2=|%?sP3r6%)32CS!u?)0xom{m0EUUD8+Xw8ZH$-CXRs%CnJ+ls5svwCK(q`|kvCoRT3Wu=AD;bKv?vX;6Y_c7taZC#NDdb5L#RX(icGgd4yce!IBWaBS+{oF}Lqs?<E!M;t}=l8YFYO(pAQNH}qRmNMrf`f%M
i*B|hXD%>XmBQjSSj2O8RVnW?Np(h;w7JpAQJ<{&g;F80&TILf+V5=h+<mu>!<V|=^KGx!%{lQ26WN}zVkesSJeF<#oFn_62amm?9f~_OHEPL}U8&xE;FH1ZPSr1KHy2p7$G^$uung49d1+=A(PjtY_iEp|*kE@l
xJ<l+me(?SYMyTBp7s*Up`)k$d$aE`?cGn5NIUL&p;v35*`yhj!PcGUz3<)}Ubcq1fsfe9rIvDm4Ckw}({uupeJl1=d3v1;a@{v$j@*Sw(AfI9TAS{mJC}L?Cx5NcRHv!aGEc}@ZO~DUiW$r|^vappMRTwU&2bn1
ze0Fuc)_=o2D29HE|7Lr-^QmiJw?P@t})T!%gmV2!IC=p58=Gk(HiBld|rMG!NCMKol8seS*4m5J485q+8TKZB8=gg6%`8K6yuZUb5FGuiu8*1rp-K=*Tg67%@e*($F@_Bkxfgsy(;rS0z7&ucR-_{o_7kvz%Dgm
)g>p(XR^w4hOo_-yTjj{SBLT_5lS`@OmY2vWt%N$l*k+x4d;#jB&%`tnIY%3;M~rr4~BOb2^vF6;cRa?rF^mb+AjOcY(39ZDjsxDdTgPr)z4t>7taqaYGW$xv+j1?7s>XoSh#gY;PC55R|+5aS*$s!;Iw$gs;?(K
*|S_{uk-?H;iBq4E?<*)uR*UAY_6`m7v6Vs?e`7u(q1IxbWQl|zEz^JMuqJ#E8b-Iq^p$DRey!d&Rto$wGXH2&b*Y#k~y8M;N0?o$*A7A+Qd;y2{2O+1uWVfH8E-`SY*s}P@+4}IxRZYD5oRCNVd*Opz-3$IJU*D
;lZ=UE91ROA5^mFqJbecp}LRSzD2A4oL4ZpxK*_-_Gd`dGvmz7x+grg?$O(6$hWmvTQ9<-Y@}@Mc@v}DSrftSe$Hh^##QpRHV(G4hG>eTR>$<^rcJJS{7KwOQh-V42Q-$j0{4z_MII;jMv*|VLg7P#+qC>*_=L^Z
bz2qeRG0Uye)?+d;AE{x{N97o=6V|x7QY;IJRN7wx5Af4^0|1f*Y_gBw3EBnc@4~zn{69YAaQI;GDB*Xto-IW)ys9d3gR1dO=25nCWOa^$$Ru~x>2~TzH*hZYJ;DV?^tb+c;GyJUTqWG7%lz;zx0>I-*#@h;pLUV
`%1fa$AH*pujbivn%1~U^UJ6BIkZmyneXFNG<{QAc#yyx;@92Bwl~drL&xTTX-uKY_47prop?Ms2aR{S9+(sluum1`X>6~NThQAg8SiH8DxEROuR2sHJl9v45h_x`FD5G}$ScdwH`nF;#)*SPLaU|g29skAPB&@p
O`rDi)`3RLS%y|lD!h?Dz@_v)uZpHlhc=~S0oP(Y+d9}=%05>m>Wkk0s{Mj%_qs%W+R<B6Hj4qthRo(5<HtA7|BCl9jrcB;vxZ-p_fh<NyD}YPzuJhvtd%dPtjiI#OQAO}R*t@v$LZ5roR{s<AU3OO_0Qz5E!zj?
hUPXci01k_Vr0%)+t4+~ME;~Sn<YPb_7+>O@P?TGtOF^p<feoPKQ@heCv2kCp3amBGq;kjP6JDJ$bEg!tH2VGSGcoTP19^%YDpC5n6~@w2-U%3&C4z?Wq3Tf7GJY`AQQ|mF3S4C(s)u6C{avYtpdjk?!7<zhJQ{{
&ev#154zCRAWJ)2chB$bxi`3_tB$>1Ds7j;dr9C<o3n#t23v629q$Wsi;sWlFf;ij_dQ<S=DT)5S9Y}Ku&~3={nO*~@2;p%T~{HeQ9KqWdaGM|m#ofh{fPU@d66a|yZRMsduHaTnnuit&0jG``AdG{B4PDeL7OZk
#l%{KSyov}1ClXaECpW2y{-fLkG&?Ig!1x+8nGoq_KYf+gigs-1~b0U=lOE=_eQN`?|i7I8DjWqL?krw;gS0xN^=ef9Bp*D`f^VXU+Ny2f{L!T`PS19m@12#SR9}9a8M3cbr!JeV;F}iF4kGa7WNlq3aZg#Z);o7
J<F9um<&06(Y(VUT2H2_PKNoYIMH4$iLSo-aaYl6`!JDJ2Fx4RP78<dyeKS5RjTysFnxY9?6SL6XVgs&eWMcBxJT8XR<Km!@SK#TUCt8c7_Z;OM7hn5zYuo7Wd5|Gwqwq-B9>^yF!cnC{e?VCW#se?dDYD%R791T
K{K?@@GX#aGp!I57d92~<0P32s~<FU%G@V4<DI17QT>vI^L;O|`ZDX-{qLU|O=yZ5G=5FHPTMs0$o~D3?PY?SWH+BPFq2Ppmb!iQlKqK+-47T;VT%6TjjgS5!iq<H(&_X|Ns>D(_~keuT&W_4Obe4$ys~PNyhmBH
>t*e=%zQc8hDW7^!i=QnSws#>EHe*3Dd|~}%XP`nQ!~f>qmX>AT}kVbFHU(z-ZOV3Op$8KUe71Jtf)_-OCoHwa_P@YF~t^s<8RLuotd|;Hf)-<;H3_g14QwXX5Kx~;>-lIEm{KMitD+Y&gXAGUlMs-SB6hWO-tOt
Sy94t)*_P)*;iX#%#_kYHD9dWKhJ}gneyOrQ^ot;(ej0H``*1fVjy0jn%<#zS%z!&RDXe^>w`^#lxgAZOS^BaTBG0)5ci;X!J>Jl{nb19c1g1ggVsrJJ9%C#T99>Fdup|vRcQlPsox9%yS1D7*$i<-bu$$YJC2|n
e*j<#rK@Sm7t#BsI_*|9E8fK9Ias44uu@nhV&n1MI#YsHo%`e~$#2p%WBKS~+7wp{LARSKCMo=9>rJmnnp{%3w0W9c)H-F|nzZ;m(&{tAPFWgTz7vmJpqlC@`AAkUD{T5|h3RZ|l)-ToB}G5GwMK%|`FRZ(Ts-_7
wyLCtO!T)|XJa@O;<qxY6Sc1F<zk6Rr@ssiRnky0XMR#TFV5S^t)-J{*L3Q`3(y_v-vlad4M>l!IaRt>|9YK6TtHU#fy0?rTI=M*ehN*!YDMd^(G&9x({SSAQF2<rQ8sd@HVC|SiD5j=fi^3c#*{JP7MR8Kj&f5>
b#u4jo0R8ai}7*pkBGBEg&DPvd^hoNnRA)&D)7q9l@ZXQF{TTv@^g$BPvpInzGW|45uY`CL8p^^^p_d#a&kpq4psN*SH7Fx<P>n!)1;|;{%+AM9bL{rQDtvga|33O6BlsMjdnH=7p4a&N=rJ=w|eQSE*K~%LsL;8
PCn~b5C>aVik`g9lFB^S*)u^`(T|mp3=|N5#JRiZM9kiveYBGK>e4kO$I2A-+QG&zAME;`h)F(M+ipYCezwUmSB`a+X06ZA-fybMsR-aG0q@DhM=s6i(p$1hKs<HaV{cMn-?xGfJbNs)=RcSDTAS=FJL86)3on=Z
DA&`Vh8*5I32O6_oId}Y-^}W3+1_n#rhHP8?a#-TVX-c2MXyu2v}VYOg@#x8Z_w9jM4lgA{<HPDHp4O^IpLZfx4Fi?*d6H==gckje7APWJ<AxdO|D5z37JRSy0%~8eJb|`=Mw9XvyF^Hht*EJYk443A`&0HpZ|iy
lO?SeY%`NznpoWRE-ffD)4hCkojs4$>kT?g&SiRxQ<k;w!J%QVfwy0Rl#H6E&i*9KkU0Ecs_>j$Rt$bQ+DyOfbV;p8)wd0Mez@@bI22Rtvv}EYN8JD);n>9s7K=v8tWs1OG@fEBshiTXU|M5=|LglgtfbwQui5-#
1I>@enHCpBx0mnSR#?e+I=q2jUhPg(!fq!62~qXsYBYIG_vl2Ln2b;qw`HNl4mn=0EUlgPC(Cyger352E!@y2=96<zZh?k|)B13msd~JjzGu81g^0?W`I_d=bE&awzJR~kp^sjG)0k)cmL|R+SiL-Wx7nc<&uMGV
I<L-;>W|+Bq7(Qx_)HCmE*z6(rr6i8bA2O@dpXBW6Z45mmZ)}K-x@*FlSzFU`yj<%X#F(j9_azPz~z_M_C9=ByZyrLoL#mhD?S?3t6eTLc#^jxH8$*{m|?d4?U}90;x*&r8MKPG%)+B)6**s*=T1mHN)=l9S;JR|
Yf$l#WspbxA=+ujcF6+M?Qv_f#P}^eqBZDI4eYIs=XQkfay(gg<doE%&W^l!(Hxj~?p}g(T-Kxhq;Ih{CMG;i+tyE!*_ty;&FXs`pSS8=XEr~}()?Stlg93>HrdK+idll(!&iEQZZD%3cLAf^ULX(#>~?F4&}hEQ
+|C^@yVYvmZ?~|IkTzW&Ih4QGtkSemZ1r4bP@>V5VR=c;5Z_qxyCaFqhL-JkyF0O@rcf*Q)pyC@`0*k}ruO=id`3yRsZP19-pP(zL^xN`+6b$%ZcRD%MPO6Eb9|Yvj(L{dBd{{OVFmBRRoZ41Vaath#L*xZq1Q7u
dp2G<`XVRI=jEmELQ^NLYmN^)pI@7&c_g0KN2@(&tm(aCNZ4UMyQ*z7hIP+$XuFqx&^PYPd|51ir^#j~U(~O|4Bc}hzOE%PEvsWjoHl+;s8n%a@f?o16E8noGW;P|qgsdg$hITP9?;?@YQ~m#M!swkt**0JSbq4t
)$<=c?M7d9n|C=pj3Ru_+GZarR$c_2(=UV!d|X^mCQ)xRqc(fDP{tx@XLT8+<Y=zVF3<eGyDXAhH-DFteM97h5RLU!Pv+>$S_HiPvXm9~Ncza3(GXzUbV$wdvy+?0Zubl4Y|Bpv#%#&_@YqG0+jNGHR}$-In$YK5
y#!aWK81XTh<hNIFKHzDpy!-OMZ>0cFumf;ET3NfQK8#Uy66hJ^LSN_mJ2Yw7y5Hm#<Efi!{0c&#@u@2xAd#3HkZDJx{7^@fuop2`K`6fPAoMCr}L-sg!FzcySIAnkDS@tlrvLqvV~{!WV=iWd&U-E0zolVd7-jt
wLFt5v@NaOvkrYWo1WQu=+hOhUn^_DllzrQyDnaI^YqN*s^Z&_eYf7rGV?)nrs0Ib^G|QZ-if{{TEXgHK9q77h~zw-cbU7YkayRcctOD@_AX`Y$B~iuIt<w-go3<_<hVKF17aua;~1}0Lu%(K2Xe(n@V~tIys&(4
cWqkh5~Z6j<a~1WNY{n17AF6kFubpGBr{OAW7<5wk=m<IZ>*;q$ZE(IZ?%q+F_A4gvqYz6x!F*fHgjM>{+F9|=3~d~mhF<&c9Sy`bP!Wi;?EOP{b+wz<<#emJ_nnF@@#fYyC^Sk%i`DPw5VfssWUwcc|QDlbbh^5
_O<X^zkJJCKF_5uR`6f=@TKLmtfj<pV>J^W&T~Hdry-luHDvZn1um30E2I>6Hf@W!h_-@|5KBWXMYMj?y1F0_K1Z`{q9UicxFlJ;@-#a0KTnPppaDTO6&<esJa?L##x2Z~tQ&ZxaNX#97rvBWh3&NF+gT~L3lFOB
6!ygWAC}!T_j2Y6?^lP_hl`aQuJ=s%K2BSD%19_dKuBVb^b)D*O4>^mgp-q<blvV+)V^v{)O3jFgq2MX9JPqyiOb2`>73%F?dEjOJE&<eUEqwFC|8KaRJKbz7r#T8>FL4@ps@1)dd=qr(si2^<?oGD^({GnwO93+
_*v<$S#Hl}aymNJ`u?y8UgzlGBdBa1<<7nOSnTyrL7s!bzP;Qj`ey@z&q;gh%yCn8)aP+<p6Qtr@HQvl>njiQUMcaX`m7yy(rgdOuk_?-@hkZltLd-|{1XIJ`6V>P?-#EQlbP`@?UpmJ@-<pN$f`R#n0Uh~+E8Ha
aZo(vcGw{oURkYG#YU+XyJ!XH`D|wyI@@Whv?^QPWk~T!s0z%Ut5f+djeD&X*G10*R%SVE2h7#AhQAaX6EYA~lFgQ36)_yIol+js8=JHLpb0~3?T)KFr3VQ!^(}%UwwG!2MKv!NOKjJym?;^t^GBF@$y%|8nx|^h
7BP}OE#nHlkaNS$|BX&1R~N6x-S5%6W*$`7b5NDNa$as{V3^DmL18`NS-OsS_sguVI9OZHGc=W#WwMpTnEZh4E-6ZrlZ{?}W+dUH>)M^&8)u5$mK@*ps&J8)m1_GFxy1bEp5c}aiY<%0I}3}iG^SQp@E4i~b*uC~
@ZaprxmmSWH)}kX`#Ae%y`!jz|MUoJ;ptDd{7|_t!&KQrp*j8Y`Jcz-6^|V#WGT%L+!o?5#3K=C875#rGcppo$1rvGl@^ea5fGPkn(wH?AGn&4Wn(vXUfDhMfb|C1FKf^8$2Gi+85m3usbb#z=yFojykGm=(%Fyf
%=xwqb16-IZdfY2>VTn!sO|!}t&24^Tsk>r%4&o9UmJ250(|OARJ1CSf<LFXWo~iI+ODuY(50b7CW|Lm<J6a!x7jtD<>I)^eC-}bn2QN6>*w~e723xwkT$2K`H0Ipap~1t1&p|9TwO<{y<$U_2hy|!UKVM$WKRo_
E#9=FMI|91KkN`&2<QtflJyW{Yi8RQYC1~o=3Xv6ZTl{b**+mB8+HbEoZ$-P2{monIA>b0X4LmNBhxCfJIm7xI{B~6UM|bCa<P?=sEXc}SUXE;-~Bx&*3J%0p66s@!nJGBYJS@J(<bq@w(Pm=l2W4`KhLSZ$W~su
uQX|q7(b^rph<H&KTTjoSWo4n+1##+G7Nd>R@TYWIrO+AbV)1Qn#1<Po8pp!F0YM{Gw5fY37j!^e_Z;98;K3785yO&HYi9Rb&{mNf3nrAYV>}ac!Yu|U&FC#kq~aiL6fj}Gt0*3VhpJ`kwvkNb?&CZGwj&(6wwO9
2emq;?t=V$Dy%rV&8Re+DWN4kO~bZK&dP_+%0HPN`Bi#dU1a$j!38~>$E#$`GX1jcJ@*qsTHQ^YNSpn_&4$u6Th2@SpsbIz&q{?y&xlQ^ES0vgHU=6=8Me-aAx@StTkTXXX0(|oJ0$6|qJ%}C?-SOaB0imuHpfE0
Moda@WCL9$BV1Tqgkz`W6nY`Xi2H+`(^MBe@zXN&%pAuM35K}dj3b;+Th^RVR+RYpBTQf3Za(*ya%Rqm4Uh0K<v0UQOOdQ-`qzla7;nC^>!RD(rWNA(P3gs<?IM<mfXS#XY7^Pus-PghB-&#(uaLdVB|kZy1~s+&
ES~8bo#~G0GW49yAxjLeo|-oM0Nvtb*w{9}$L0uGZScJv9H1m7EEu=)ZCAh8-aWluaTl{C&-LyyPr7DJpSfJcUfpW(amDRMHYOJ{wldG{ljJ`qB58YcGjG!=ZGI!UfL0!cnoOF4KajGMw=z}|Gqt_U=RlVZ;62kf
yx+y~LVls%Ixlb}dA|A@y-LC9K2|c_Ppme7&7CR49jD`Om|nQnbLMVIn{_+O+)W;Q6;4c(+`HL}*6XG6i5<h*?4oU5tIW5|DM`#w%45w^342~mommVG1HB|)xx{Gq*lQwAYnf~zOCty0CHr1zSIOQk8ap5nst{i3
7&x3)d!W)Vf6cxgMsZx?=W7{Ob?X=9FS{ATWpHrc8=tO?Q)SQ6SDGx&i7GRh>lm>2E>B>mMbfJ|Ve=$|c7^_QIiO*$@Wxxh#O>Vkpce{)7YvN*Y)ripo3Bd@RFo*`gG}C1<HZl<`&X^8z85OBB_vts?jh&vz8m(`
4p%nQUQ2qIjp{2b92fU+vZ~d-aVE{n_Kf-r-jn6dT9U?tqBq($?ecs2O7ljD{N)1MMB_|ha9TSkC&z#|85$HAoLv+#$7Q{n#jvAdoxkb4l{QA&`(C`&JIK0RygBo!m^^pRb^gf-g+eRiV_LE$r%ZKg&KF2!Ywl6F
b$mQm>5$HpbSq&_Q3G?g{QOogHxHAH#05gRLvuwNw!Jy=dZ%w&-5wAl-2BV1YPs}cC;kDM%IkU?2p+YI23u4r-f3>UctmlK)4bc%cw#XAg2u2MCuQ}fIP1;LvolwCj)wpG+Hgjcr8+Uuao%Ncdie?2oOQw#qy3wQ
I?fh}=jje7e={h1u}b~!<MKk2X8Y0;BU{Jwx6Y#-zrOUv8hzEXB7I8?6+h`7jUcwJ0!h+t*8&D#WsM)N9Z*+(xoAhx<S(;H?g+gY3E}U##}!^P(u?PBe(Te^*v&KV#izO+zPu;d@g`G?KEz3{I-If8|GSOE{OWjy
PLNyfDq5g-93w4R_{o+fD(BQ?s<v6wd^%=g97$uVeV%1D;dGf})LJxF5%tz2Zm#Mx0im87l5?$&%e2u)!yfK@v`2Z?tIo3M$(0I+zk27eFIER{>zFM%;WtgMFks(B>i{dy@i*KJZqc_JHG{K`U0mkutM<V@@R-@w
81wAaH;NvM-|Ly06EZ_Rn3vCZh2;*3jK=o0g7bE*{Lmh%`{uzViJN=wjBaQbpR+co&3CA%#`7{CxBTK$-68A8)BL24uGTOJVhOL`-d#0f_Vs{VZ{4}lmv<tyxGTaBO189p(wfz<_Ph>v(E6-<kr{Ps7P*zoNH69)
qe0t!B`N9fRk1U3dXDNW`}or&$v8e2EI3|TQ-45xkw7G8d5mD$O?so>)AHvu!Cs-KO4@ICuM2yb(6qX&S+roBcEJC=$5O{1nX)|nNnaNwJT*+!Rfvh#KGG6j8Z9d1{Ay>}plWpTgGPaSF*BC%&8;9BwFV9y;VM05
{5?Z@O3TypyRHgVPH&n+(9U!nt(Q$U$c?m3WeBIgZf(-t@aFuqx}btLV@mHPhnMh$8-d2H4b$>JHx{oDU!L&!$jZu&+ILeGW~S?l^%cEr*W0o0%FK%^?{bCc8-LF-nEgX4ufMlzSb2SG-~6*G4gGiOe*P+tcMuP^
3e38=C1jqwz`FD*(f8e8`EkejKLp><WmpGw7~AEhJbfARdUR8d(bZwC<>SH}?yt`mjxRmEcgyMk{@4em@)cbATrN=?3g)dpqYzyY5ju5_s$@siH5=Q{QssBuvxv4SlGgil5>A|}Y&~XgseMp%rb>e|Yt{)7AqQcj
;KAAHua2)5Z+vrsA-04*<>MXeMR88%Yk9f797S5bIY;FlKe@di;zoa>agF5SiWti=Yv<KV7ldx^ZI9**?0i1&$<752*z9Akg|A34e@^e@QE@)}>eZoimrs%jHF=8FL($tUj^;jaI(gr3j>|c}m-Rn9X1{nM8)e*A
P0a8Rdkp~b-#`ETi}>$H|9plZXvBX$_0L!SeDyyc|L;rCfB*cO^m*c+U;N+y(|&);|307*|Ng}P{{H>v|Nf(ae_xsS_ZtB6V$dtm{{6u}mr8LZ#6Q21`~~pm?fv`mzkm3jcl-N_|NR>A?<WEAXMq5L{8rM3w0~ZL
^nZf<6X4HvVHZU}Un8J9_2-+QmjmQ?@Mnqte3|^B<kuy@pXK}gT?G2;N$;PuX`puwt;#<;>d&=;KY#sR!{3{bw3U9Z_Me+T+7Sf!vp)a69F6pz|J<H`-x~Smk~S>y``3{_LEgUr{v;qsEA;y^{<$~5ujk)ICapBU
cHN)10sj0ry!3xon6zL1Y;@v(X9=L^kbI;_FHTz5-$$LibAK;1d4E7hi+nHuX;=L@lkk-S0IdRf>ymE|LAnv7%OtHL`Sz1`Id*8sS4(;wg0#~}--KQr`3U`41vsPt@<{~n(ZbIJbWG8=0gxC#zEJXp1V{iQ?-J6=
lQ+|!fJ2b?BKaNu-eUwo{wC<8kxm;xPBuAgk~R;3?kRz6Bmkh0PyQDH2YK=-BnbFkL+20LeB`r9KqrfUL*AcAL?CY%J+GuNLt1j^G{KRY^e=c>|NAu>fdplAcaYC3Kz}2=e*v^01eW>8*FhjhlzbQd_iZ$Sv^~iC
6IxMnK!SrHc@3dU{=G^Bc1Gbsg0#{EzK9f&8jx=}x_JRbG=|PPbQk|@Uvg>yXsm%=15U*R`4p4GARK^58xaaYe}W~xbI6AqJ{c611UZw#JND1*A+Q`x&hVr)#RC(1`k-nAu4hPj4hjOKodG2n0@;|@p@J?NkC1SX
2IO-K*FmHZ4%Z#ffd^<DBt<^7ydco5NiF~ga(*C41r9-=wH|;k;`adrfGSMF`{2J-HgxS+iiiGSB|p3)vCTygSQ3JRFjNGS-yeAa;LL-@N78L0*QDePMi2ygv!U36#}tCJx1bY8iaPM}KnH{rmEf#Pkc(_2nFA<>
kc&$i`IeEAJsN2MRrnx~LkW-+_&dK)oE0c5BC!l9RH66%`#q3LE&RlwuS($M6DhVp9Uc@v|GfJ@$r5>!fIw?<a$W*d!3lZ=fOKA@iU^R)o8Q+>gL*x*^MF?gJ2?Q(3Ge~|0&fM7b4rea<nP8V07<<7>S4*%Dpkuz
s+0iMmBHx%p#3iO8-ddq-h|<|ks!B<r1c;Oc-N5A6#DZ7(h4A@Gqg$sl8T^h1^|I(Gw3WM%`RG!q74eX!_k-qD0+GTb?(qr!?y)(D-dJ>0Y%6+3`zdb;vq?cBCSBZ0r_+R^mf1v0trt6NC<$>1sR>fAPHzI5P%9(
A@?K{854geShq(Yp%Y-+g<K&+(GhxmxHcw8Hv+E7v95!nB82~sCVKe95d=ANkwXV`a{l}<+$E9f6@Y|J$_j)W*P*%{MK92IiS!q6cL|54-!D!h2&j_4a~V{!LD?FrVBnG-&hU7wgF^*DVC@7_c*3_Gj{$$uB8Ei3
JuyL$D;+GMLFo)f0ugMHKyMsWy28!<pEHgZsssRdhXq|3K#nek;!=b+0?F3|{3fB*hdXw14~d37=zPM61RNItK&x;9;L8q29sngNs8|6AYzLqki-3@E1f3?MWmM~kH_}Kk@cXtw8xBB6pQ<A!W6prO{X<eagpQF=
LI{(j>=xiP1q4>2AR!+u6-dYl8Mq~gzW}fV@@Ane_0QWun{BK(A<*gwftx6J6M!HDaOy_L76O4C(8EneRsaBaFOIfAWJ&-j%m{$e3rLD0?>~Y-BPc;tGh;aD?~a=wsMZXEumDvQA@C*{4pRhPECYhvup_63AW%$@
phD#Eb^?b50D%<uSj$1mLIhS05h(J5g1UdQ51vLb!~?@y0hUByR1J`$5>m-PR0UdF0D>a$BXkZxY6gO$jzG2n(!>Ec`{S@LL2)Vp6axtyokd!17(j-37bs}M2szw<QgB&R{0?+p@r{F)dVtK1pe+;vHWEnhg#=zW
<&hH-!sK9k9qZG`H41<$KlJMannC`3NrVXj80H3J7BJfVyTt|Qu}5nxyy=FpZ>)a;5LSo%GV*I<2s=eN21iCfjZ&eR4<KbQMQlatIzRz$LlG3M^Z)|CVht#q`Jnm<!BQbs1Frf}x{5%F2^64$G6(V3`W)dkpf><e
Kp&!ADTDwhH&3cF5Cj>&m4K>DhiN|y%>V!+KoAZcsyop@hxUZX)lk%;5Y$D6xuCihz$7nKX-uFYmJ*@^Fz1f|Lj)G6NSg+V=KzQJ351v+$bt+2<Bc$Jg+t?bK?qS|@aN$W{b#QO1nPn!72Nm1Xb%N~K*8W)m>Bp=
X@l?v0N)-k`wJ)p1IQf%C=!P@l>qKuAUFZwm?;XQ;yMFT-3eFY00A`s1@np|bpmT3@D>MxZ^-x<il8Bt7Q_gmoF4(uMjF0-&|V{OZ3F_;pg1YOm?gOOA(N;Gfr6HPm~aE*=-`--z@-S0ixe#YV308c1pxrSU$H5q
1R;>SK;XIje<C0%<r1tWgFtz-sYBiY1pVO%F3x~sbsxE~g&Qjp2nqp#q^=9P12Aui(j_P%fHX(&Zoz;6yk$g?Bog_A6svy#27qF#1YFM|&<TOa7U1-ck%;K;Aw#wRAywfz3uOl|HUrt%1XQ6TvJC7>pa$hn^$0LX
fk2>QR6vBvg3#B)l{r+LE*fy*(gToMPzpE=jS-j#1wD~uVi+w^k;@?{qAbd5K@kC!S72uu$D#q;)R6W84Wq8eaU8(V4S~V9fWWRF&XAZC^UuZ72uwu>ke7xcDXL*42r6m=u2fJM1uLu&g&O?o7-~xp1kR%o$kCyq
2qA3@RA(T<8noR50BdfDzw);P0+0ZhQv^sE32@~c-k%^8Ftmwqi6C5V0|>Q(zCeYEAfi@sp@7I^px*=4oUjgsz$h00SB7|z2QbhW2Q~=&W}^T;0yO}HD}q6MINSjYVuwR80jq5Q)d7Un=;$6n!yQ4Pz{2FjRKj+0
5Cbq4L&K0Z3K9&CEAXWdNIZc>DNrz^?30l#hUwrDr3OHNfAEja0zp~;K!nGL2nEGw5r%|<X(cf>C`XA3F(}0Guy6|i3Xw4?lS4Qf2n@rBemDdDdto#xxBvy}$mJQfxzMzV^4$otjpYC+(h&$+`1{K=0^j{8<O1+C
1>i7_S~8GL4kcIuQEcKa0l1{bI2dfxA~+7&a{-sa0GIirQcH{*fcp(V0b)}?2LJ)$34l_PFuG0EVqx?ZR0bez1R@!L)PG3sf;4#WiUZW|0jEbw$tj{8zydab1sVd~1ix)VWI-OL&w>RO6yihz;ZzWW78cGBPzw&H
ZR9+Xa0Fz<0UQlri5b911Ol^jz@Q7h;i)Jwxcx@O*$}^tTb2N#nL+UZ7*3!Ol)WigOo;3`Qe6oNXnqGo^mdRWmMD1#gJ*~wlypD<E=<A06xl$8>xThe;SiLz6HHMFpuP)Lz>yt32$)4l6#}ShM|2=a14)BX9yn9L
nH;sFVNf`M{1|TfLNI(vc`!_kLF*1H;Q*$fBnZgnMb+^W6lf4CS;4ig09H{^dwu}sgF+!ixDZ6_Hsnte6!Klne?kyAIEscf3QaJi_(f1{T$KI0dL*cTH)^>ffDtUHK}3)`xK$>o;yNy<!}=FAs}dM&Kmck-2UaZs
Dv=8nB~Q-jC}u$>kdbN=*MwlIUH~Xo0I?>bYI6##i;CL$gL`365N=n&bm>snO5orgYJx&H0xESvSU6Ne1Ynsh;{2f~xhXA_5cKf>p<6Js4uK)-h&BV@ivGX6sXuTbL8DTMpi(^CZ%mC*Vv2X<Cs0zDhE?YPP`X_Z
t{Rf;A$kWCw8cRL0C&4^JxQQa5X=sN0)+&s(M2q1sPl^;(}4hQ^Dr_T)~+LNJgU4(5CqnMV#;nryNh9DD5Xhhvmx+$5vB_$j5i4NNc@EZL)Qxq3NYdgP>3IC83@R*fp)wEoX)8<v;fV-s5F<rIvIfK%?UW^K#dZC
B~`?ujFP2PeK8ueQBDn#qWlj6hEZEUN%-O}5(ta?ug@GogW%r@LrPSNPc)iSdTR+Pj{2|S2UMu~H^6~Fv`i>23PVl+;HEx+8$faMB~`IQP`KnU$N}+V5#TR20HoLhxD^A_Ex^4!6g{BM6cRlGOua*8jzPfN|D_q^
%)q)(fcn$%IvqA^pmhL^LL-5x7hzNeJ|Yx+Cb_*s8Uq4T=u>gNxUP@F!$iXfQh;lNDT)S|)j_>mDEvXmA>b}=lr}=WOo%)Q5EOJ2fnv3P(m#P4!jKjMv1}2jw+LYYVX-T|GaxY&#^IuiNoChV8!{*hz%xP!{K#Sc
AwW<KGeK4#SDR8%^9V&q`~lwyl*|UWvkN5=kf2Qfw5B0&)hi7pm$AAQZFl|xlLH(`z)4F)U;}kRPz8zyQ%nj7M;(ChAym3?lqf(H7g${k;29pU!U2t%NZX2XN{FHxQEvi_{l$hFAdC$voWkw3u!I*-aIvUOjZ)1>
;qF965B&whpjIm5fI7g39}oZlsuYZk1i>c);nF55pB^-=g~G%SH<ZX(fG27INK{4!PXUD-78frN0KysxC?pUBj>1z2qydHM1@Qo*9W+w+10>8L(UPD590&@F6lyr6MyC<y;6E5U+WVoCK~U8jOn#wuJ`4~;gqrw3
7K-`-;YUcd5M13LH;VXMm5IIvToF+;Vt<j>K-MXkbb?Jpn63CPqE5VKBPeDDpb!Xw0o@3Gg-_=K2<uNFjYrvV0w3*#m%6BS6u>54e0mjy4i*(<69@&0n|uhgX(cyGfXbDG2+a|M21ymDF&2~Rk#)c@nU33`F!l?v
_aiVJX1hh?0QhJeD$<vLTS$}w0~GV1$kYpgsMG<j#mDRuIBtbo))AKpfi;&@6J97puT;b(v~zK}1kRqJ8WEIwfnNt@01<B>YDK_;39dx>jZWZAH^uNLY{CgZY;f3=9)OM(!!17exF}?(0Rn>kg%F`p)jiNop_s~r
JCl&qNmWNc!?*|nD-j5S+JZ_@42eL>4n*Y#m(Hj#g$$<w91VcJ1hCu=2wcO94C<rmK`}ckKw=&YKH^dd0#LeoP`@vE8zVdwRBF)Bi59Tb3=v2JRDcJM5J3#be}+rpQYOd`2(W2%R6Z*hy2pkk0K{yDvYiyO4^Vj=
ASe|Z7~X|}aHuyFAnGgB+>UEW2-FUN^f+)w1TZ$7N`6iwaJ@RdgQzASVq$L!6&yg-K2$IeE)gUs#@hT=6d^MraC((u?Eyhh37j#R0q!Tlr>8*%DFU6o3Fi!qmq6XG=tvbZRZjeWbWrd*5y)P`CmNA$ZHRpj8Q_ZW
Ycv9H772=JZ3HI4z-HM|*nBaOB}KtZATAgJ&Y`dtg22g9csw0qKf+W9aHS28UjgXZr=Avoj@rOyEa1bk$Wb4<vzP;!pt4|MMH!`A4iz>KRCDq0SzOez2tXd&gG@m{-y?aX1RAFZ3do1R!C``Gi~{V~rk;F5P}0ZL
0UiU8vB-~TM^U*IOhF^fGTOAmgG`Y69AKj)DQ7BS@Djj=>QGXefNDw<z}q(}#Uw#JAqqFu6S$cev(W(Rv8@PAPYE;vOhHQFrT8mFg-vPvn;RDuxWL1Q2wVh(WoI(2NZ{cXANGU|l7g{af}k)A!euXH6~l%f(g;MV
gwD&tj9>)SYy?VX4d$LGG^i9120<0asI~@y4OzhO76Jz^5q=q<h&iHbgF!lis`kSre+0#BXKZQ)tYbwcQ3HS=^q6@VwecdYEzSp`xI2}t10mdD%QHUA6=3<FYGw$)MJRY~!OUy`10kqze=0>C1nt0O38enTb!nJ%
1{tRZFvm8a!Vs}=jLKdxLk~0o7PE2y%%=z8l~iI;N{bYM4uk(QPzK=J3NfG}Gr$0<%%&3Vz~~xmL?Ljq8BBp=3x=?tIHB<ui7aXf#O9h~j&1B<0V;-udJG0?R0P=Q2aI0<NJ^wgVU%qWl@$xO8~{Ku(-&a8F_vsl
i9JbB`xg~8pco1T0KkWyLlrB5nQo8<1WMM}_+*R+p_pnwA#b1@)&!wzRHKjna>ft^EMn217zBv5pitdHJ$sL!pt=Zb5-&o4-~%NAKnL<tIbbLT#QnWUg4tnoR0TSMiJ%(6O+{J))OUw;HCP9U8hTNiHCnL%*u+Di
EeDJN{cXk<0pp(lnsx}y;)iDalCOY<oG!T8MX43^Xi!m2_@GUyH%(CB6$I+DL_BJ6z@?A`AtP+52I>>o6~SIDM72%fwt;1O2t$BPPe;f+8pSX@bZ{>I@EYun1MC4N1g>~RHR^DUiz(MI^#p+-o!A3U5MB&Ec{Bvp
L9l$-rwz@yf!)OfVq3+Y9D*2~{uP9gJss5GCyE*)1|g~<nLr&}u=W@sFi_<P9Jz2K41ggaREUnU#i)?-Pf3N_%m8Xb1XOcu5atM%;*bLZAgG2x;S~=7V+;U!!U>?7Xo{Q!0=7>PfI_bg$UYDl@g?v%4g`#U5cor>
z+ZF@1ny$RMs1@r-~f^>aoh<2iY6NwVTcVW#qk7Wj2(gU`G|xFcd;XAG&Vp3n;MLVA6N$f!K5g?jt)tIho=ER<upfd8*C&7AaJCDN^uM8s|bJ+lYg6RNp49{h!0g^5`e0IzzpV8L*0<tky;OccB}+8X&xU_2C#`2
utfu7XQ^fx;95o0;{;nia0Nbv1%bjJjtDZba6lk)kST{R)1dLCFd2vCbcz{y1P+6v8f{E-jE}v+Y`YYXlA$o;p#Fa<G8W+b4Ces;Hbn!ogA)Y$ggeZyOYsaLOz!rV5(xaID8XoJSR#YZ3WKB$u)`R(e*O6Y8bP2B
sKe#r==dB89GoKT;sq3jtYTFh#RL*`pcR$r@UL1*0#G((1a6|okY8kIB!x<iV%8lXD8?*Npp&pa71`<l$MUgBIyer6xvy|K3gC(oL=#9*%|D}{)(EOn05=<;RVt<e#_YU!5sJ4c6mJmc7*O095HMzf1RRRAMDchz
N>v}AdZa17<p4o(#{dBMuy8;*l7+%{i9BW#{T=X}0s{QS4hjB})bQC2fAMlq4r#&4K!8r=fCUsZfIsw+_}kqEXupPiOi(NpHf;a5iU#+g;js{tI1tpTK)f;i_vq2cRuW`%EZG7=mPBFGivX@YM=Y>p<PLQhV%Be}
(F?GUoIqhhfU%sYkq6foV8jXqjSm3&z)p%Vgc<`;AuJ%Mo(@Yf0|FVWflFqPXI)X*bKrRyRL`*ie_J>F!2y6e^wR#nc@T?rR7Zuv=uI7L;3XhXJQ*>-Vg(2F!*(g3>xM9RI3+_KWkV3?BO(40j47VML|}#uI8Oa#
PBuXy(515fAZ-=+8<2|f4^&1r*oO_LJ#63!!W~cy*aiq$1gH(wlwuM<P*^P}AInGS+eIgQBPay^^cZ|z1%Apg*EnLn#-AmJxbC4rjRa;sL4?f&EOtdINxYy!^A13Up8WH>XxK(3Fi|z;7NLAj4V+g|l`+6XdKhbr
S115|A~K*Dh=F^?XvhQ<2(hC586*TK#!w)t0&J28^mJ>0^&~KANad0S07sLlxB@_7(S{9Ac*;e^9yC&3r_hg}J~#rklmW!UiVauAtr~!G{x-(S(ohT?t`H#%7EnB=n1-}UxXc7MUJyvj3jUp&L6R<0DbEl<@t-B4
5%>sO+`5SZ00{C=M#%r~BcBVG0&7p39P(*1efaC!qmXuoRY5tLpDu**-)_`==JKW6&u@s=_2SReiu)A{wgu`nijO^(<1Z9%bG>jl=nZ3FeEX3lfsG4JMGmwMojJ6pkf}9#zNGoxH=)n`ulHmg6bmo!HuE=@<lN=$
*E;p%t-<Yrt)2T`{#qw3NPN57VSUT@m4D}0kL%HJxum6s_a_*X`gQ0Q(1bRqewtXtD&A1=D`@k^@|JImiD+N@d+D1t?V9(DuX@?V(ftJ9l-u_=JaCDhwO`gO&r_+LbJL~!UbI+qrL#}|AT6ccvf|cR$Cku4m(T^D
hNexhq?+Hh#z?MOy=g$RXmZ|D+e5Q=Zz+|Q5-Db`eQ@ak81h!$=b^qMcJ#-RP4pHfiy%f+Xww&ce%_K$*O2*nVwn4*=FPrAp*aK3<DT@@DGz@Md2*>`Vc%s7T7y)0W=tRZ(Z#5Ov<j|HnPDkc^Y7Im>)2zOJv4Kd
ME;{<b3Wt+n*+s$!%SHfzKJXPH>4(QhGrhQq4vf7w1(>u#^MsreRIah_lER!B7;v&wTktYRu6&T+0`+lK|Xadg{s2ee>`7K^n6HB(YrZYyE~&SR%CPHGWMOCJf3Ac-pO`-;@z=7H1}W+O(Emx&!ehZTh)VKx7`+r
KCW0%l)b(F{3lM*!j$qG)66a~ddzATFHLZ*vJmSR`Fzg%iHhE-{!Yop)5T9R=kmXMXe|10AcMmb=W;T(oVK^4yEfu*{?jY7w@$fdIT)k5^3waEluJh^_uM(=A<FYvPwLJW_kDqUT+fB04uzb|apLEDaG;zwb&Qj8
FhOc$=6B1KsUl*m-At)v(y!P1aB^mxWz15S_{z)*nj$xEvXobYXqoc$^`@;f<6CU?sU@s00XMB4e{D@$GH;~+!_c^3<Hz*Z?930u-k&$Ecl_AAIq>7KOl48?#Fu0F6-@6<F5kX;3B7&##!7IzLiBuFy`L{CEHzfz
-cD#8;R(Ngaa;d!mV?A4#rHK4fFl`Ga_?T7foWw1t!?I`jNZQPRk^-n_8m0^llLdiPv5zE@Asl@YPa1cTT-jO=-+YL`&s9My>0v_A5s3q{E=Ftw&%;1r;YYX(L42@d@^NoU67x2t++nzaUku?{N~B=!O_+!QcwGv
Xt9&6rPJ*s<MQ{icn4>1<3ui|&3R_=q+Zfg>VnvZ;(GJV_pSIZs2Uy~vul0#)#RD_^tU4U<sHXl9ppY7{Kit(xoCLGx7tau=k?35!K7gGyLaNYNqVaGFUsrqY1yN=)m^c(<d<+({~Au}o5`Vf<JXvCr)N6d(#g=A
R2x&O{`ShDSLofhz?bt_n<A8g*Q#EAEBLFIA#ZWY>lcT0L2~j(+XH&hi5G8}tDILv)AtT$7E}^`kHjky_GVoEF&O%OO!j$(s<C^VBmb!G&tJUTcb6s|P#G)Las2sU_R8ajKQ^E9G#6$L4HS8)oMvdBDoPcbqIE;q
_EPh#!wT$sA4OM9tSM@}HfOg&C2#uvmokE(B4Y<Pa;?f|OMWmtz4qp%+!j4hBos1w?vZE1FD@R(^E$&#3qO8NXemj#@%6z-(Zg;f=V#&<i6{LaUOPnhX|`aA_~d>q=bG=S<&N1uqYD#%XexBczB?Yovs^k{@yoTL
Iqy^#`0xqk&0~BylW|(&==u-$d7Z8|IQt2nRZ)93w7cNU-4)ABCht`|?{>`fRmu6hXj}L_?Xe><DP#O%Jhw9{G|lc9ON3X}Ic6+e%%vLhN$6ECJMj4$X?p5q9@ibx?YiD)Pe?lV8X11wB!4T!Zr}Q@`~mtr=Y^8t
c~0#^c8ogq7eU#Oi!<lw^Qe^Z`P7W=TM#Lx)6C2&pL>Xzs@XMJArNvm;+W$daV4b_S7M$hzHATMX8B%JNMw3Tv32*{ylC4z!LUOn1H?<6tMltGc{TKxWjxt<<HeR1-fzr-$J2R1p@+rbhYY?$OQ)Z5w=EMg6u1VS
dfwtQ|9PJC^?UHXjn_x!33w@-R+MR4oSE?Xwy0FCj*=TIug6eFplEMu=vBJj1=murvZv3mlbbo^u*I2QRvNruva&nBO-;0@b$?)N5A9W)R9e;!*MfxpW~FO84_!|>?Q=J9RA98GW61enf}GW)%KX}AE2X2H1Gn>!
8{D0IBT4HMwD=S#dQ{osHNAh|`;?ZO+m|KC^7E`-_2ZT5r_~uBf1F8K$>VrzcK65Gc@m$BS8>E=@;>K!INrMQlGuzDs!U-0!uDGKjp$QGinlw{xk`0TD7FutGku<z8>@5l%8qwZ<EN%)3mP^4N-9#1mH9Ouxa*yI
ghY6usGrtS;m<qDd#0U=sS;V$NGR9yhBUnt6P!92E9tATKkiKA+V@1zo)a6T-u9~tTRa;X_#oOGskSY(<-z7s3%zaKGpoQJf6pV*eRB`>tlixfUl7&Zq4#LzN&hDw1+22>{@SF)GQFWkSmfxKZe7?m7{vTO`C0y(
Vj(LbV7&T!_$-66c$wvaeFHyx<kjw~zhB)OOFwd0;+WQg>$jK2MGe&|Iu7!+d;C-!lSr5KysfoAwbOiI;kp-zHDXsr=2omqNx6CX8;I$*S(E+biN8omT=t9$yxN-Gx21bW<;UJDDvIvh6{5;kb7%wl^<V8q#7^E%
kZ83UEtj{sQD0If_|*IO&^!}H<I$4q+^=c0T2BT0u8frr>&0b%*f>5s>^WpT0V-m_o`=5TC54N#-y04W`(3*;_Y8~cN0*n|zHix0j)SLeC#_(6R?IUJ=-6(rw?~NoS9fpZ+9(yF!ex8LegqfGikk3V9b&#?8uE!Z
2Gs=I9J#e%Yd-VLnaxRF3XZG0#Xh8M-BsZ?zIAmiJ0w4N!yZ4sTOaao(h2z=RTJq6b6Pq!DLfK+c~fJweez`@f9}k|zD{AA>l6BKY%WD?`Q;UOv+Q8AcEvmMTfs+U8w$%@d+Rmtjxp!{eATq)UjLmH$2+-<YtzmO
d=dK&y0t`F`}1E6ba!mL7)bb+UKg9RSTeF%;AHR|!B-8^sq_Y?dqaT<J|8tEpP7GGetU;&h#mdxytYXH^EUNaf*WU#aGBq<DW7&&T&F&Ub=u}`;62N{hf&gv9;`0MPycs;Lf5`+e3r8%OH<bB_Si%Fr_!f<KfZUX
FtDQiw4E#w5^Zub<0G2SnEGw7?hb7|n^tC0|3!yp*xWDkMQO%%SJj4(KAUDXYipLqkDPyA<ul#(N>^U%x~)|aNqTa@m(H%dZ1R13+=EWd_k0~u)p2}%)-~^yM;@EmEnKZ0@l)-(pY+{tb(&^MT-%DO-M4M6bZWL;
rQJm5nN;o7>6HF4&NTL|Gt`b;nY-}_YgS85=B9=B_GrHMaa<AFX|`|6+0&J8Bohp!t0d#TsvQ0F-XE}cjLi{!^hWG%{4a6#>rv~oT~Zp)Y`flRPYRz{b(#45_<f(y`jhI0WhOrz(ltc*XEvR6xTkc_mRsZA<Q+bD
;p6Wlg;KYAHusL$*sYxZ{q_5}j1Bjz3U3plYqi@qxGp~<@nB(n$Hp68nRbs~haa*L{UE6IsLn)Gd8f7QeH+<*2Ip6R@f?@?hNAmM*A9Go#iM)9eQ3~V4CL~RD{FLoG*YPHpZHvI;%aD4!Y#e)o0_WvG*1lljS>q_
FMKm`CpuNrb*bdm;j3zfF{@Vua!>Bp?{WF@lGX1kb<V)BmwwqLJ5u?Z+T@Xt)mrCj8yZbj4Z@lgp5*f-i=>^tl-$KINsZ~0aB4klDmn4KUwu^PdfV<t@?Rf4HMe~%HU{V&*3CT+C3Iyj2+Qz_o7D+^ll|cNq`g1k
@khb4q7LtEZVt$~mULToubZp$;gwnItcRTD<O36f(N2kJO(Nf3-&B%t8{RH6Hfd!qpO8F}qaZ!~%F|vcZ`w0W$MpCg1=~XlZeO=*YzTfBSwo+()}ZGTpMv9S#*h*>bI*!j;{}hG{1hCS?4J<&^m9&`c<`aC{Pb7O
_kXx+Y+eIi`93aDd*E%m&*l5^L@w3yB^6O(!bZ9@@#OFEb?Vl;CZtrFmhD)#WPY3A2S=Se?{B{>GQvd;u9)Ndu~GhbYA3DbuG-4J)q74D*QWLe3q^#pK0e56ex|%-L+-W;7lmbNlDAeWUDe}>Rb?gqSZ+~oV<o`s
5Yv4~cX_!!_wnKBj3WwOn%7hc_{HhX3Fq|Nolj4sA6IBlu&h{h{#HiD_W@hOD#o}7_W(bzyzM@Hh&O~NSz9nuHMiu|uByk!wVU$ue4d#kaVOnr8}J_g9PmWkcI4yx`y#T;Mu|)6o(k2MEtEk>PhUa6<uIeM*QLSd
`BS<CUNClhe~8%Bt1od{Xx+~Zoa~qFXTQsijbsTizeP%$U0%&-cVT?aFzd0aF(~`hJ0dRi(v9zdvTo%!&T~PZ?+poKZ|e1uzckF)mDE(dyz!dIXiST0yYa?7w?2h_IoTKc@Ws&hotgD%&%a4uq$?;4Sl+f)yK`{7
U$t}9-Itk*$2sP{`^4ILkG%_|)y+|_v>878<E=zmuC?b6;aL96XCKw2j`g+czJFJ~mvu)t|6`ui^MO^@v_HLQo=jw((KuBd;{4Ie^vqR<16)I5;)Aq}nOe%~AFVd7>&@93rEa0uc=!3K6&n`mjDMZ=sFm5!6?xOd
db#th_{olsA*cK1j=WdsDbY`?Wlh#=3RcfhQSKbNWoO7aW?adf4B>FS-G2Bj?~$vPFNf?OO%kgw4mGg+?#2Fk)HtPAPyCqTkig|+jos}^_cPS$NAGD}K6D}==#w`mQONRw`kF@R>|Kk5rk~0!{i4oubA40m*OWQ6
543)68YS3XyF_|dw_HhDmpgEBfWv${%`MFA`LJ%d;2u}T7oprhcJ<d4Dnor&u17zw3Sj@L`uNS`Oy2AuK~Pr0pQl?9IdbIJfrlsM?m0SC#;*UoVP#ag^}N(IJaIhhkFR?Po?I3A!8K!qo^e1ZdQ39cf3LvLj(62g
QmSv;{1rj}qfr5o6}6w&L>HD0>~+_BzB#Q&dA-5hNsW-DCpvx!dr4>Q9q8mre(Uj2v_oQKUB2-%AC1v7F8SX4gYSBxhYv<vJ)QQv-~58l!y$gZbv*6@bzMhGnR0fMVF3)e>M2d{?VhDBkLrA-Hg3Q@p(A>i`DMiE
EdLWXjcr_$bTyt<uho1iqwXH-c|USuHsn5L)Zfq)Q?_rtt}ms($E!!Gc6`X5eXUDSt=mebwdV)Vci$5io!OV=Vpd1)@fUfk{qVA-|7h;#Wg_tr?*7~dM!Sb!$(**ZksiI-OA{2Ub}g%Zp?<o0S+#frw~3-kdtYmM
p4`mgoXz7^veuXM9k$w*uRdGn@R}2%de-A!+3q_}-mt!UXdMiHtM_(W_*EX)Zh3<s>zYnJ^=2Ap)JpDwe`=J$qc8RsZf~t?+%xdvbkw*YV81&)7Am?|RO=9bROet{hv@XijrY1QBtG!F{Xvj^fJ=AWnNL{x)aUjU
69c-%!K}-A>&E9fHwkZZemB<VaejMCsfxbpXi1Pv@uZ(2jXe?P&o4gt_I{UvU&XYymv%m#v2C-|EanNNs?xp^6(iLPLLDtbsk+hhv4zTuiY|Sz-5POH_qxD0wg_L~&Z#`EJEI1A`Px2zXFQ^nt_a$^`alRxIA_K$
n@*dx%9G3|FPz1sbk6&KJ@j2g^PQ$jQSyyrK7D=j>o2Db7t0NZbiMVT_5T17K<>ZYq3;s_0z<m~IuPm?^!SH&$so;8$<Ivw=gKd%-$ejY^76?hOKE9?XdLFJ@enIz{oe)`%^30VKYmN`*a}qV<;fQ)*DoW6Lnh0^
ca~DVIq9)S$Y>?4^V<;y_&~obJe)MBC^oWD-}ly0(KyTV|5V7?3@fpJ-RMKO-)5@<C9@yeZ{F+1U7IQ>n>`|?%>*^k08QUkeGzijn;_VqgC!Um#rx2E&s=5|`3pMK;U^U9&`BG+DFWad7#zD{=o!M@1I04XZx8v}
<TC@PM*<JX`}K5SLb`H2h3<W>P}>Rt^EmqkWb$$rd=y2!7b>s$6eBg;609oig=#EsX>tMdq&e!dOo9vg>Jx?l$?nfZM_G@119&9A;a~W3>13^r)8zgN%_%6mS&DPd_!AQoka~Yc2-4?!gk*;Lk#u*m5g7`@=oRH+
-~lI+ayMv|cUYzJV-2(3Nj#u9Fwyugxak})5deyI1ro<GcR0@;Mbiaa|3Cc+<_;Y&2K@mgZEyva;Hb+NviaV8vQ(J|@JtMmDHZcMyHFnNzD;d&vRsQXBF7*m>8m(6{_nZ#Ji`?(9?B0FE5ks|0TK8eh-?f40V}%O
6Gf`$_B}DB4KAKwSSaI(>e<{P!`qaM3;|uv)Y)u|n$gzIF#t{nt?wqiMDnu+Ui|H6haxO`dDgpyhhGsZ^9#xJ#w<RZSpfxf7kvM_<w(E}*i;zMul0O`j^UY)`RN!ImPzFr4AjrULN@2U9@PcpXtc#t+%}ddPQfi0
qg9|I<Hd^R$v2b&0e}Oe)26W|l^jLOVENi5aTr1M4B-e>gb-w)SP|imXawQK?(e0GYvDL-XAO<=3~|0!1;?;Kybbdq)Og9fV>pR<aPsh7uowsiX!irY;%(fh2Gm6~vkcb)?^&}7H6jK4A^XPd6sA2P0egrNrx}ZM
`2@~H(EeEV+Z4bO1V7I)cISQNI_nh0yX%_jnUT`2Yofye2No{a^$Ke9^#~isz(3zXz1BG&l(4fMswy?`9pkrW7o*;9k6?_4u|sZO{Ry`M`cNCrBgy3$CDe1UxCBSSewyD8_m@sE^w%xbObFWC56$sF2eUQsRPiK<
L)g4187s^7f~Lj%Tl(V#(r}_G^jPKQxiIq-At7n_b|!0v?7u+$Ag9J92_p-z=AoR-H3!Q15PNr!uE?61CqBW=05ijPxBm0bMcfYj0}2JtPl+=i1Mp~;IU0~G*FpR%fG;AUi?+Fh_M%R=JavM<v1ah*{0tB3M6c>~
)0`XIe3Vr+^ywS)>Ba*8`Z(Yt_XP#;z~o>_!tTdVvI*ETR*z`D%7qr(h!ioppQri$Jcj{8`NJ{IXynxO2wK1l0Q?;^s1zhJx3f<^5$e(6>JB%ZJ}?NM7rczxBbGIR^DA$<@An|3DmJn4{wyEv_#3w_>GtR;TW(EF
-!;_l)xQ*hhaCBGuJz?>6ZP@>ibo&TOTiZ4I@qg59M>TS9g78F+D4QI*L#clalC84!X+F!Whwe)9R6XVdD$uLM#%Sr0N)hR+%KY@Z-K}!a04UL7%J$rPqhXzyLoUrZt2S8_ion@jCzh8{>dCq!UF}?0RAdU<<%Tg
<@TFIns4pq5(3C@sAh`(+mWIAg~#f!0qiVFuWqtb!?GS;*#$JN0P^bk<VQLUxyqY$5GdC_J>Ut^M0hd0K|vYleU1RTLTGfdhSDnE8SwqOH}#sIqw30eFR!>3X3xST*ev)WyZ9l|Dis!79U{w?2jLWuT_9jU#U3;x
xkk+293P}?81<#pKRbdNWQnV7FD@E~g9ziv8!h<kk0ssnPOcP<%@dP3?CLo00bW?A#k)1cgzT?V<p1RqC9ppLj6@6Q4_j^iL#aPJ4SyX#844q4de*pa1GO{_f{W0>dU89%Z_18R2LP!d$UQEvTJ9lzYBI_$j!Lph
!wWdq9it`!OCzx5BgZ=4PZ$2zluGId<vi<4uQmQH+O0pbL;>izMD5OFED>AyXV&KUV}f(@xcQ5VZ|KcU@V_<V1ltuU#59OgPSxN}dOAM{t1<?EJUp0w5d*O_wjfOBvj5Xb?bzQkONw67*m#67=ry~rh1-iYXWh8k
bjs2pPWF>GR$x?G#h6Xm*>E4D2EaN68O$DP-Uz}2O29vV0qhX~Whu!M?yq2=d*if9xf)^C3~68iBN_{V)*9_UD$r!dsuFM$-Q3D?pv?hD;r?6-h2|;nT(mkvfiXz!=duH5bd3Yf0Ml%zJ?pdw-uM>{i_e_qAQLS?
;GH1WY7N7}`V8+BIlV9;_2>LAD3t04H0#PGO^yfRP8Neo%uy@(@%y{>=X0i4wBBFE;@*<a*J6u6mRaQ-s756w(L}2oI<*EcvCr)}`S1SZmwr~|J{9z0{R#e5?PYpGo00*l>qQ}v^KhF}_myJu3({kZ<w9t^`TECA
7qL#K<@Gg3h!-UQ0VS4sDR%84MZj_htRKe9{{oDi+D)}S%=s=HCIs>a9=`$g8J(V~{yZIU6inz$xAx3LIN9~q6}0*JdK+m#jg*==;^<7(@Dk=ZiX%iC%@>?;@6gRZ<7sqbx_a1&0bLykmGAX}r7u5+KK$;;8an$e
4+;<Wyqzmk!|V0ijDS4r`8@FoDE;}9o`DY95KQm%B?Q&KXviv(d7EJ__TDgXRJD8;k|`dT=#tu*h15U(oc#g+5Y*i$a0S8d`y1&}<-Z^1z*9hu0pWMVD<JQX^eX~+1L}kt4e|*YAt3k5Sn6)6+t8s+$nKA($vp>g
0I0>u?sJ6{8@3WP-d&6LDkLY_9P~~234$5t%}vpRq0Bc((kUU9DeUtz7j7N}F!WNxKLf+RlAG`t2LVI^&Jfg6s6rx!^CHp?`1~DE{`7<^Pa_1}yekF54%GiE>uuT)5d@NrW|I4(H4_4T9$MZOg__X74>B+G>F296
3_Sjgb}V_~S=0|G2P&D+1TxkxU2q^}#xuap=nC`dKlaY-jFT8n;-i0BlGgq~?4}3+!9+s-cnF5a-hOa~<LtKwORo+x1nB#*3_!^`08o<)(_##j7S|nR1nvdFZST}T@c5nDTMLyT78?#9^B`ZJ;)aNg5hu7*0krKe
ad(KsHK-xJan0x;<k;^b=5fLD;wd%V3ZJ5lFdMpinkTh9p*G@j<&P$Wlvu$@*sc9(03W_3h3ec{!#nu+F#F>X<Ese(B~IPaPImW6=<xaLInXEig^=0rVCpFOnnYDu6)qjZE*<0D5pUT9{v+Me^DP$1s4P>)Eei7J
F6O&yb}1iDs7{&y|12u^5}Vv5ZW&$%IApxM{C>mV8XX0J836fYxk0A<0V8f>mJtP=)L?=7QbySqBr;7Y)i$gWzh2P|JAfD15GEx||G~BDaKgY~J+dY<frsm4kcMUj)AS%Zu1y2+2^flC6#3-Yz!U=816Y|*`zZ?R
{{ZRRc5Y7p<YDLVcmgqB%lQb>ZMZ-g+q&UXyj#pG#xAV%?foQIz+-*moQ^gE!uMgDlfJb@?K+z7H(YjAx_OWVRH4wis&Ig?YIXG@{v+o#=gcnL1X;=-p=^@=jJZYD2Hr@R(ef|_<s5E-=k!kcz!z(-QU-8Mx?}4P
A%a@``3ba>njAcZQI;BRrf$09;8_>z^|9{#M6Zvs)#|aAzLsnxTrAiAsMaa~@gVhRWk~l=hnA&9`Ve?Sr4Ep?+d!crr3Ntj7SHTqp$^XtBPatr2<8a$0TjXP+hr`U{>weBXu18@j?xhZl7)o<67uv+Htg^d(d96%
mxu!69|j6A;SAco5P7^rv=iiM#Y2<w*Jj@OLbVI~3eAmYT?yp2fAsB{W&k3V`3VLI4f{|Y^7t$Mh<A6;0uLgy3TC2C3<uYukk8Bg8ozB3!MKyXA*Y0sE&G@wEn;c%X94TlCDkJ`$xEa&jSK<wo!KXDq2tyS4X#iF
0?ZBdB#3<9%@77u5^;jz6&cYl!!vV_(#asT7uhZe8px4x3W~uLmqf=6=jE|eh~Mo#GEA^2Crk0)sqj`5EOdpZ+<|aspnPjCEI1wh>%P<?9?CHxDa+XC4#JCchZpYPJ6#(_vD_<fqV?G>M5k-?!vXANYB~`!+c=jO
K<lp-PP$J2yVH3H?GU|Em28I*0rT9TTzT`kDlFGk?0@h`C)YFd%Uu;-5D|J-NE*=7O&K84-UtRCnFxjdi<^-s2Ppjg9pkGqv=a1{JOB$tod7?fBT=my;Qb5AwCrt?{TPDcMb_~dN!=V71-Q^A_0oBOEDh3L05Q}7
tbD>hrrq%uI^|H&0PDUE5)1wJ%N-XJ%a~j<21gA7uurfJ&)<@JoWsK;(f>68x(Zg+jQx;#7Hy5>Zr~1@K3kbQrQvNLn=bPiDE_Qd;l1hlY5l->ph?U1xPuREV>6UKzSeK657t!!$mw6;ysCU<j}SB9CCX^oJ9i5Q
UhytmhIOX^q498`JPY6NyGzb$l^@V^q+t_WKW3)Ryg;rr8a=)67%<D85-1xDLW%`bC1)*H|A2pgLn5Ix%=c`SCtjaWdr{--CHY^T-Ep4qIlUVG*c^#-`s^}A42Fn;KsW^QlUG7oAuz9>*|`1ydSrFst$zLR_t+>n
bK)AYBvAyJ?1d2fy&tYo{s_1HE9ByHgp2k91F*jo5e_vh#L4p@x}#_yE+-MX*c;FXUZYx%X}lZw(Kz5*+cxqA&Zmy;DERBRQ|l)G4AsixQ1mE&C^&^QE&}(~c-tL>SpkL$vkyNQ5-x8DQkq(mOfmbZL;1=VaAPq(
(;&cD_30HM+7uzWr3N>|9fWH?#*n4WjC(v467rFldouz2BoHX`brT>BNalQG!%yGI1@2471wIt~EDLA|OcVYm^Z4<+dHPobl+hpf1^I<4d6gMQ^^icb-pZqAAZBS6MJoWgCmpdU#z~We%*dSiyGoHQpoe%$3l)kG
6yppI<!jhC6x$~f|GTv}S-H6>N0V>}zzF1Nk6pt4Fw)dJ-C4p!gMpO`{p3cXk-*+2!SxvYg7up25#D`lCxE3i-0#jL5y?6u?-muU-gOYgsS19e9znY6*U{}vwIMl%Dp0)(XR9ow6($R#dKd-)u>c*p4Iuqo*9O-T
=-y)nq5$p((jZ8(Xn77R2UT=kojTy!hJ7VI&P@BCQ_2KGh*Y^)t9Epmu<QeOvCQ`*Jb_a->7XSA*IEA#<l-9w<wm~89Cf~+{5Vz-0RI4mGTbN=CjUAo^m~!s><w3|JF|lfmwfuWw1%b2T*f!SKm6j>Y7)5gE*AOk
HR1G^iO&5?llvwTM3`df52znA?Xzms?)|!EEytk(g_9w|R{Ao<>JcfYHaC?f-R5a1k7nN5-6$gN!X?#G5*N<<a$oW5vrhgan|0o<PWUv<?+*nsgI>EZ7MkyTyg-M3u6F!kUHaNW=m$lT3;g-wQ51y$j=|O@DkXz)
qxdlVzH6*0D*^ne@L(md2L?I97e2@0Q@W*-0&S*#2YdUrQOXy8dgK_DPB)13racle?%@ccos~VUeRT-)Wx-F8S2@}4|NGg=Zr)w_#6_4Q*8kic?dAZRgV!G_yB%VkjAea*R@rrO4JzpXyIsOg!&u=D)Ytii%cdw3
V8*2{UA_&bGtWK*Nd)PS8Y$%@_eb86W%;Y%fAk$1h;WwlifE{2^5-6wL&15v5j^-DxiYX64jA6FFeuOD^A0g;;O*oQ*U>L-=NgJ5JkqdJGN|{zg%7(W`XrZRlTfHb^FZVP-v$xm6dBwDER3U5UB!NtDw-?@X`A|f
ZS_DM1*ZG^fJqxi@zek@0Em*OL>h-J{TKJ(>i7&t44#^<0Q&dF_W1^2%-uy>tL;gVI}EG_X8H=a>*y#97a`r~CgoUz*jUP4_^FFzN*UNEt|$}(^|g<IP6Y*+q-;<~lf7#*sL)BoO2HlKBI5)3Awa>ZX|Gd2tHuCL
0+B_w=@dbKNXiG31%zY4=;2(iH7J`}!BU??z}!1v$r9{3(kzEu5fg4^cqxW{-Y9Uqv!l7|`N$b}(zoqBA@3X3yMq{-Tb()2V7I*rA3mlvA<H)?^L%cAgPY*~o(jw6?7F>x)b#)F;B>LsNFcu0Y@IU)u8aVi`za#y
3mxO)!+M1(wY2@r*gdXi3;prZs2El0#3butaB_tKaKJ4)tYVX9g+%8_(%~lW1?|XS9FPX@0U^tC9}V%>7aO5n?yPBFr?<T*JBeWSS8h7a11yIP+<kQhhI;)7e2eq+0hxd48W#@^?llnwrcTsJ>K=n~k{lxH>DY~^
O=e6n!2mAc^kMwG2lns&XrLz@j^iXh7_)!7E_iLv2u<yw2rRu#;TF+pVFE&30G%$9g0;;9on4A0#-V5aDRW(toe11|mVK5}4@TerC<FKjs_t$EPiQ^SJkxuZ&P?O|ALr<Rbte(=!98vo?ti{wh6O5}lBdTy6IsrR
00jg4f4BkvG8CR20qF!;zdOh|0k;YaCE{Rx;9v?T24js4f{o;m+++V4^^g+r2M^-}prht`1G9Yg5Mmy)OVP*U7z{BIrhK{9J}+UU#5()OHrg<^{s{uB4rJE$xDa%kQ3fN{=IY07mU`v=60GRxQ~>Q_o!KrMG!^#I
LEa$*-Tnb1b{<B2cfBYXmPp<5am^3K>j75b8WZU@#ugQv6ejWvKvHGb>`I+y-5ud4=j=V9eENSD()j`i4S5X#w&6a{@?!x%8AY382pVrA@<7JvHU|v+u5Z-rU8g+-%^=}6pY;Yf(<t^DBk#rmdH&4y6eP$q`g0pA
=`AAY@=c-80R~I>$<!wKht|IwwORPkJOk%N34K1?+V2pQ(#h`ZXube38U@Z2rEiA}XPwz*r~FY82O;DeYHXN&C1fLlk7Z<N=hqY=3EVl@$owVWaT0cxW*tWefh$)Ts^{$v^{SSs=kEFl*bR;LrDL$qKl&)W^?=|J
yg$7A73RnFe;Ift7vcUqFq>%H?<)X`2}9NlTg#hUD0ilMKQDOzlhCO#0s2m)GOqEJpFj@f7aXOzoNc4#)xaLfd<F}r<RlDN^I>?-?{NH{5$I*o>=+lA11*y~p*ly3gsRLBK|ynEzWhx5u4>3F!A%DM*cN>5Q7iG&
#d!3z@iN6%Kefeo6m%#|ibXeu|9)qVlo{r4sbIAlHL$;Z-mrp`@K^3Q56RdDH^<R$+PVvB{}r!1aeF4M{zn^UNx1xKBzhrV0%!q~oJipI!AIu;UcN8Gu2<*bYV8Boy4qURwFhsf&?DV%-~DEc!(T(m7Qf$42#Rvg
Ng}l<3mEWh_W(HE2=Z1v)j7EIC)D-s<RRSirM@erBQlK)I}bKyU)auop&Gt@+!F8m@jYo8b_}@D3oXSm6wL(T`%1bqAGtH>RLJhx>U^T~4K)kSYvAJHCE!rm;{e^|ZJJ;K8SaFoR%RHDLs8Q+24V#u6n2r1MmOJ#
_k)mF%DptuLftXq=N=sOP0+|w$zt+^?N#&*qX!BDJ^cH{hqxJ=3mZr<V*Zg8?gGN>J&rMA2xgI{yC#El5X*cqy8ygFJa>Bi&#E=<0W=%4EU|QqCkE>o_I2)>3<TUDFGhHYs1mgMZHZ$t;UjTnm7Qtq*Hng<>9FuB
B$rRmhxwx#*m%OC1Rpb{Z3HZKI_NdF`Ek1J8uI5sA_Tz-rJwrwn-&HE7z6_%x3oe?yX#6Q|G?$F6$MBg_M@2DfB2!|i8xN;1Pml}BLWyg=N{zS^d}A^VjUh9v_I4iU#%#>U#8pmIommz(EywS#`UC1N}mf}g*rrZ
cY*Q=7vn_*<_2t_SOLlh63rX#-49#`VvxeIF(a@LMCn@n<LL<zy!J@QJE&hG+;%l9(@x__z%7(ox50_3XP^)tn3b3WSPJ4ghxBOZ|0%BI(tGF7*=(CUGMX1e=^V)}+7Af#`PmB|b_fC8PffW9L+RBsr%EZlDQ-^$
y<`pUz32$}8+xPq1kP8a3V`;=^+a%@RtS`%4nOtW^icki94sr~<~87gBTlO$MbseC9L)LlZzRo}SHDCB(kQ5G0pRhvXw%MBr-BpxWQ^sFQ0*JCXD+qx$dY87`1`E%_etM3-WL5dL~NYy=quVe?DO~9ZoAiN#_A<i
ped$L#AvF^lEUTFPrmvgZ1=P4Eee`ODUO-94k{wRKgZwa91W#)yFM$7==N~gJqT!8x$Ks@v`YW~xgHd02m(}dxjFK`EgC7E{9)|s9Nx#jg#&vkL({5#|D-7048s+K-L&*Z)ZJsJ6$3{D^U>$g2Pzj`26sMBkq875
01^Wh#87r8Zj#KSh3_i@1T(7L9r8T|04#ub{}!e=_9>BE1<E9z_k{;<B;^VbLFE16ey|Up4<tY`vd3(Ok<Z*#MKrWORI;M6?YK3p8TQIn`krc|ZPwuy$c2B0aA?@qZ?ypGA{?Z26WJFV@B;^dW)2~`B7!A&$|SZy
4)7wu*AL+y9pb+RK<-u18L9qW(Xwpe2}$Jd;Q8iP*C7;JV;PN6D~SM#7F4C?02Jbt?I&=N;B?eLYkY=c>n@!R6+4Lnf^BZ02r``PWYQ_t%3GH|*(f}ge!wm3?)SKp`pU@<R;F~iriR4x?<3*OCW_;^G6I(dLEQUJ
)AhI?5lw>$^NI?&V2(31rMgXJp*N8s*FFWn^^$S^CLb9h{gV;nH&NfuCfn>n$HSV@@OTe*1cWci@^zpywIn4u_tpTuWEGnnE}i*_iiZYbEYyjY;v!A%KY!VuZ5+=+Be|4~MgzeV&nvwz>MT)&0!<Xw1U(1etOjPp
r!5OZ=&Ay2a8T71=4h%8gBXQ^0Q(Cs#)|#*1B*hw3>MTA<N`=4c~=zy?-~L7GWLQ918MgDn(#3a;0M&0eH?4shXIGP_P?>iG~oj9|KAE1qH44sxI{AI<u#@61L~H<#P}9W3?{2T_@`xPQCzzwu1lxWJJ>wahJ_+F
#bCT4<h)7)pCJy{rz7KM)LEp!mJ7VdNFr#2n*deTA20@VOAY{+dl7e!rCxCTZ1C(oBl6D(ixv}k;v`dx-JXmN!J}H&{Ce$`**v;}tk?qlr_ul{lnyWHG;)k@Hpy2`Ut<_9_**z-U<^jqP5+<@1PbUQMK-j=AIpH8
CJa26R@5T4)U1Oq_;5rPI{=7Sj%x@7cAf_4ZXyUiEQ(bU0-8G!<sr!eVUk}Fn^e3f-VNdaTBlxtQtIr#{6YcS3TVOYM8soyhNIecUPazR(L|3AJR$28x%uKiIiBdIS0N?;1_~M9C)@<{;}RJbwii3X)|+vQy0cv$
3hwm$&=(ef3;Hl3*CcNL2zIdg;5o>ogkAa9C8>IgJgg5B{v_cO#*)6VlxhzvIi3>-zjGjp^jGt#dz)zt-Z$odXVJwU`&So&B|NG-&g2*5tX(c7<51N|?&BSRPn1?(h|vWDJ^T|136N4l#cp|mSjx_^-Ipp1NVo9M
@?0kGq407g>K1AW>p)fh7hC{srYSicnL)!f)ieF{FQD+_hW+dT*Rv3Q9nmw<{V9mpYXJco-0>a_2CNx4nDGE}?U!{d2i5Kli!T=D7(eDI!$xud_C_K)(F`2Dhjnsup&ZYRS1d#_3|T-Nq!1t&6(@dxi5Ppn8-;PJ
6x9?I04wb4dGHW@6yW?|G=d5pQ|ud!OV2SB=^ps(y(_iiouSrulsQe>l!@-W(=ijoVG|dJDiq?yRy4yS(Ec>#<kC~mU7uZnDHgf2MYHZG0{`yz2u<12S{@*4pR(us0vr{<{Cl{<HP_6T^Osoo@d>&g+YEi+k3sxc
`FcznA$9d`r(^ma&?OneFYR?A;!Q1kYC7%G7bd+jBwv@mEaR_Ks08_NfBw;4-?N5ya{SdT&MC<43-V&O`5^Mx+$Iq7Qrx%fP#o{zAh8j3k{>XaqgpfL6y$*a9?SGBco%R2hdvNNet@<*YEmB6&L(V?Ou#yKA=M7b
d%Org9sXNQ(+vL<8?-{sauMO<{~q_v4J__4dnZ~9vgatvWXBCF=peVAIxaQX%HCGdB-?NORjc5XYq;F$DRJkB3HDg-$^RV%T#omCU$cH(9+w2gHQN$d(Bw1!$UW{l*qmrSdI5)$@4hdzj<y`s+WTIS0Prt5&u+c|
#{FHm`!>uZG2Pki<m{iID<!`m#P#=XyB6UhnLt16GMCwI+s-o_BH-8b^K_*y8Ip44l2Add=3j6j{ZzOp_g2X&x+2^1$|usRx%(R_lRUg$AkF6<5)k4W-oo|SXY{T%;ZvRRO2jyu4cje26c30*`>zRarYIN7zxNSJ
zGC>LX8+s>$Y+=X5I_CP?)*#<x@1(GVHF7pQj({}ne>#+KKuuHe$xT0_<(ZxWwbZ>@8S(hDW5FZa+l<8(bonRD3d8Bnf{l+I<aRHfQ<D(P#SDn_}?}uUqa{b<zf$=?Wmv@H^%%snM}|O!Tb<Uml!EDCerB#4Wj=f
V7l`GEZa&PhE|G``KjV{snSTNA2rk@1o1t0bJ5NL85I!8Ne;dNR0H6lOU$JSWW!Y0;=OC%QIv1r$hJmc0dJF22T)bGx{l1qZBc&0-#h9@o8=hm{E@T!$Ux=-&6lz~>L_<sGh>E^7YSza$~WG-Eo9Hm4Ks)EMf&S7
MdcpXjAh48ao2LpL<DMq69m~d1MlzboQBod4Z&QEiiC}kBG>UJBu(egpn(mhLWMbQmTrA1*WNe?&5oA#G@(nh7+{tUDg9n(ehQy_u}EoBE_as9^|B=$7Xm5*v*uXvHjgv|wf8+;n+o+1hBf=A3~vE|SQ6Yg%{O-#
mUb}+;8Pf&=g@i?qZAS96)V<34#TrbtY$6j;=|TX(KkBQj)?3GAaD#%)#X;T<VLUjZttfSBOD#-8zpT0HB=F$`viQD$C!F6eu<weDV_Fot5#$T?+yim<`R=C+%q$<zHZ@Dd_A`uTn%R^0w)H&lv-o<Frg0{`5M#9
soaJsI60aoH?i^D6b#tu9{*^$uip+z)!#d`W0U@A5Yx7duoVkB_m280_b~ke5#qD#v-)UkA@;B}oE3ftlsxS_i_|XvNrZRLArZ9vZUh1B@~m&v;v4tWEI?r$Z;6J(uPD|^wu_e%9s;QMWrOGMk)&9H07t4@;YPUY
7#-&wwvq*?yJ*4w%lHgk?jtUf@m=N?DpQ=uC#d=}-D+!i7@{p9#^or#bQNl00vE#S*j1Z*<uj+;_*17rVfz4&_DR0fa^C>j+$fegup}C4cm)(Gw+}uC?xu^Q(wNIR%k(nN#YZRJ-tA2%tMWLr1@S?}8&wax|I;-3
%?wd-owBta^#ffEhg{@Jc7L(i4uS@ZLeE)sb=@G;LBSl!3GnDP7Rm@d03yu(6YAjz)B8VRb@ck74?n{m`TR_cf${I7TSMXSsBXgQ=tKIJNhPBS9ZwJRnqULB3g%7cq)RX1oTSpOfYj?as4vwcEe7kfO2JvZyzdZ@
#LpQJuOVFP7Zzv_L;EYZ4lIl;1&SH>EB*Ev3QN2x`z7z9L?j5R=NLbf@h`_k`Y$bNY%6c<PdS8w383@conk0(0bv;PAn0Hy<em*3A)1u2B{`xy*9kdj6yz3(>+1#JOSQ2DJR8EiFR3qCl7N@!BuKK?fT38qI;#Nv
Gok>k%JKvZCb;UsaQ-gus$J!vRV>ye7L3bIL-2<wJlzKCMzi>64Sf$cF_AmzHMY=FCd(uJ&|~|qJFf*jER_do?Y;rQ4I>&N8XNSqtoZ?8SttC5tunmqF3#3-h!Aj^4rCc!CVF5nU+lfeANceKE7pPHo+fSXbOM0#
2A?cU5xoQ7Be@Ab`6B|1aVddz`r;w4@xB8>S%6EZiVwB7<Rdrf61Yu|f8y=ZTdKk?9@H?ZVbfN2PY|n2zC;7-`LI9q?j&4(jpn1!Pe+yJ8}BZ;iM{4$6=g3}vHifFpT3amH_w}V#>7S$;XaID9O-dVic}>Btl)Xs
?ClvS-NEIL(CZ@uz8EkEs>4ROCk{a!zdjdq?gme~iU4@qLpJvHM2z=s?-;}-gdK>`9tXQJ{eW!I!t+5^a*?mtyXy_<Uc>D<5fUV^w|b1A?12peZhIzeWpf{%%?}ua;<jPvy4Wo&ynMyW<nsb(@)0DQ-yUg}?+q;@
hYT9|Da}jyGm!>*e2DYBoDwHq0tC$u5-0Pr2LVQhhO!pJ;ck=RXV4<4!fD1+0r-Ddqd*4Uj#G6irt;@H?Db*v*(#Da15U6s*Y~0;V4^LuAp1h?KaKEW%IORYJb*Uz6xk@gRR|XwfuOOd11=o;xJL>wxaJfZC;NZQ
hLIEf_yZY6sS)V)EdlTlS(@;2{9>bD7#4t%RFo=6?9EfCuod$CM$kM{-y+cI5UmbSpZgvx<l8>TSqzzRgMR_--Kz3%tn%m^_184uP`OFGBDO>X3E(3V0OA+;7x%y^HM0IWeJD});@WxLvoHGFPIHssrCkIAssQ9#
@$CcW9bJF|dT3VM^A40x-X7p&W|D(t(yR0k0Q`xPQ6S-!^ONQ3#Vt#gFEqH;ZJa9r9i25$vc90flo$$szUd-AT^~O>)Vn9rH47&T+pT}l<f~0_Yr@|sHZgPWQ{5rx<2*YEV2=p7KGg6w@$K^8<70*oFbM)15W*$k
I<^(W3o-TtJTH?L)frv@Xka4V0M`Cm3+mwg-c=K(?Hyq=6#u<59SZHe^Krf=1pWx2X$~mUx)T`4hu5ugadGBQ&!uj3h=4s)xH}7($(WiGU;woZHUJdEE1?etJIDA)?1^r;IlEreGRm@dnD6I!b9-(HA=?CV_K_!Q
#3>qtet-QP<1g(v$il5!Ff#ooBHQT33HR1?#K(^H6?o@t^7uyI;<tsJ)H6<SC<#a~$e5(mAl1p_AyT6>!q7tR12fhGRTJ;IR`~bb;`gcm9>nyQz%hp$PozZ2%0T~W#^1d$Pj_&c2jdTb7?Ap9qAKJs^|%onRfyYZ
0=XCiPq+{tICa}0;Ai08S1y!Cu2A#P0a&cahw#@mo<)dNCc?faF`^t2K!(&s5Io}SDu^yt<E1#Ib>v5PRRaI6;z=K>`!fa1{X8YACoUe5{q~9fc_icP{Hd)*{Cf%FcDDdn_{M0xA?X0jQp@$;-(k5#B+~rV0X@>m
`C5%qlZ|C13O@HAx<{2){ultVJmoLuGj1bD36+ciRx|zFPSqq!i0+c>+BlDBuv1+F1^-Dg%kWg-wb?mC&Rgh_a~}8orbeR~O9Xxi84gGLi&DB18uH|Hr!VRX5<oZ>U|K3`i%`H%3W$uPWqbZY<oW2{CwTt=cp4NV
9E3;;+wR(GqgU%91>_VN<I?AL<*sm}Db)w}R|1+Q`0iTs_|o7_{fQY+GH9M(327LwK<oJfHEsCn=3m#@X8WD)k(~J5A0*r%yCUFDrXW24!iL(fWX3kP#ys{H)*}!)ofu2ZtBSEL#w)$`EeaA0CT5DTG?NSYe$vSE
cBFT2WYrzo`!C3Nu*Zh<YmN`SzOeQO<}PM*Q}XrFm-NrKjsF7m?ir!KjogQof^VxJ`pxTl|MR{%-Ps;GtReGf*rGDSP8meh)8$CQHv#(l<RzLuvk@HCXbT<S5%06vX|RB)-t`!%Htsg`r9_~V^6%qG4dJH@YtqX@
q3a~#U)0*@F!(FS5pabGCZSA51?2(31wh@tg|Wqlj^`q1YcXdBWNA5z0xhrqK)p)o(=r$Vwf;ZbClnPdi~wG50FQzk=kWzg|N6Ms^IxoK?%*+**r{D-AK~Ig%EufamNzn?90C3Tb%FkKopa_O<K{J%WEEa*F#LuH
G1mj_5C_AjV<OK8SE*_%ctqgZ8d(JnpJtrRZmilXZ)ctPf{T#r350j}4on>Q)N+^CwdONg+w_cd<*XjurtEW&=g<u@r|1&nEJ1t+guznVBkh$_@!CoZ_8hD5**^2zbk*ubhe|B3Bdd|jj}9&<u{pSdkmyYx@2vne
8aK)YE}Qz0bynHIQueQ&@y0rv%0MLIU(a*RMfOst8Yb+~3*JnoDl_aKz4`|A*%%fg$~Qm@ls%p<))jxs@Agc;2+Lc}4Y@o$61mMAR>23TJ?Abm8OrKE^cqi=6rNFM8aLc04l}6sl7xqo!#KbW&StOzFdWS(=iKE4
6H<AHz1cYMo%JREZ~Y%%XOCCM<5(r!`6!YCkfJszo-LyDCpSIP8V!|165$HuQ4#C{Wc?(G@|A1AcwXANO3h>KsYA)`2YAcOMBq+XM$Sg*`^J}pgxmV|=30VQ7vty{mV@Q{9hTp#U~wvq^U^`jT|BnAi1Qa<p9$vH
)Av)Y`cs}H@IH%t-24`S7`X)jLR+NW>Vl2z001%`@f<Dy2k!#xEXq5NC!-uBZ2w<qD$DWa69PkMBiI9~S&0+-v<D6stTXZs1kEWkcm*p{_ufqL_>?I6<cPl5;d-tOIf+^+vvO3*DmRsZl+lW&Iw8uaF)lT{sv;Ie
^*yK8RU^i`0xZ3uVlNTx70@UhB)}uV@^R%R$L%hE5=!~#(lZX@D&{b!d8gGBR`BUgh}1>Oo?v{H<wI!B)65Am=(_OGJpvc+^I-^)4-doZe2O_z1Jblh^aSz;E`fya9@4A;cqdRlINm;SD)EcoyGhzKhjGWTq0aCm
!(Qiro0A?W<O>2C4Z;nPJzfH)MW=n?2KF22iGQ+6we%Y3_8*=uJ;eqp3*qn`<OC!8gZ~j^7u_MXA1h*?!}CmHdG^EF`&Qsl2gBTBq}FK_oN|lm2vh$coK}KM8V?48E9RQR;!SD+0HAe9!X{p?xm+~Gq4j|*%ony%
-vQvdB6--mYvO}8T<9U^_MZFri0;J?|8wIff_Fs`nh@DrNB#X2e)oRck6k2}5HaQm?cU@6O&kKcC`x=?kFRZsl_0l7`dsduaOcyXTrAKm7lm8tHT2w~aSWU4cb5Vt7u*VAtSk|>6d}b~d5!O|MhvZJifE2Y-Ssl%
)Z_wDPQB4tl=N=k49jn90t9iY9d8m?x&+jQq|;(3#~h_BI?+B9@BRay5My=>QQWs`E~5p@Jyq{+OI~;?>j~fJVDJ+HERfMQd4%0TS)BdEh=TWf#kzS2)Y#KW1nESh=PdA1GH8RIKFob<e5K?d?lP)O)+Zqej7%WP
;94Jpg?jXHmHI0O1ks7N|2WO0J6jsxhz=SaPXOKHurlufu2sF{-h|8>s4ck;jIQ!k{=l&s`$5g?8Eq4$Rd6>r*Ay0o8Q~$1Z%_xi1{Sj)B`m>P-J3D`g0j9*s}Vaa-ZP-Z^>z0ic0B~b7CckqjTH9pcg0bJ>=$3s
8=w23(fFbNF!2uJ{SN~u8vx$a1rQ+yx&(^x2*5x8c^O0QH~n*RrSN(0!cx_iU&#3UN^DHPa%=;Qi-r$f1}HK&+{?8PZ-a94z$sM+;~1t`X%-De5|RrW9`OJPG2fDxvMZqY7;N9?y!lrZ*#AJT%|J@4@l61m@p7R-
*YhhZxKOV9bN+2}r#wdMx{Ed}0oW<i-+0me45dSmKFuZcMkpAO6we71;Nu`0ElQeYaSVd^VT%-;&T-X199EOCJ-8OHNB$!KlYrB}3gbjWui<TgLe5{V^bX%+Bmadg-B<zb&qlZM-(1Kbxe5o!c<tUw-6d=e^i&s!
4_VyVgZSJW&)hr%_RRjgmJoyfV7XVy-_LdS?hh`JDlqB?k6a_s90<8>24tC$YVe42_3Zh&eSv)cVG3*urCyyxa)7_i4r$fv#TeRyeq#K<_wMK_<({hoDhU&FcNeE9$mC5k#2qW#8F}TgY8W*sj3zhXxGd#vefJS!
Ir-rF##&#4cp3VH5&hcfpl!1SLh#`g)+Ey@M2}a87b(xNO!XE3`4BC*`Sm-D5R2uY?P&_W;bQD0p)eWA#Zy$5Prv6%&ihil_`Uxn)N~-R_zALt%FO>SQrNqESe5{b=o66a_X7$18SMa~MiYC`09%bK-+r~+CNI;v
j(Y510J~l4#Um&n0I*AU0~tXc-T=H?6~H^a?#>Zr_VulN>KPKZ{oNDdOTAW?7&9T4Rp~$kg?Q=g`0>FfXsN4XN-pF!{c=+=>Luj>CCm02;~+Eyo{!od;krAoj+f3O`44uMOnv?<SheCRRiV_66|N7HV@`Nu3Y+pZ
Prc{uKJxLf_y#*`zaQk9X^c#YV4Z7xTkGQ00wF0)pe@~18Uj^$_AUxk1V=gX+$S=@6aTJ$?WPI^RQ8!i3mdvDqVQDV48K4K>i<O3{j`CES^OjpqYD7Ivx}Zb*&{lQ?*R%;i<$q~G}pD$G7JD;hhCfq8!I6U>C@l(
I=V1S?jYXLwucecktRJQ3eXc6c_HivP5ZR;ehG6YHvsFoLiEY+qM5`w*svRb$&)x)nFU$*1*mt$-qIIcr0n|&NR$Gcr(k<Ws)Nu!iRDh|0`EDcDPX1KQR_U7ef|ROYzp-IUG+Z=wLtX?>Fo~=5#Ic!gMH#KXVK*4
+-CJevNrG;3&iSBtzEC`C`63?675`Zh7#J-3Iat8XdhI0iih3(FuaceRuK(-v|i;6#U0rTm}*1Dog>+En=2Lq;5jFe1Oab?9wpT;G@Cd69vNNx4{Vk?x-}6-v-1q#BhOu%bJ@#BBDKda<#lnagxV3{ro7%LyG*`#
7^s9dz8q6}{W|;XTJ@3zck}Ey`Rk7h9u>eFR-snz*j2(o?7QOT3h;Z_QS$GT0_Fs1r9akZ(87(d=|T+_gmR%!0=~p?BjuXaFBbkp0nxH0H*4(rh^{lA7=w6b2MT<XtPb)_@&@_1%P?Py0Zr1xMo(rRh`s|S30@uY
SQ>~0|M?m07<0-Q(j5R7;P?OOB_O6AXUw|wVXJBeb_C|EzpV{g%H{X<X#9s5EEAz861?_Y9iYMo1rTcBy>r&|If(roA3NskxhO#Pa!C`qC{gbL?dt`p`+mv^FNG;C2lX$EbGgSm55X2@qcST3d@n?@*>DKg>(oEu
zvTCCjsc7RpfcSz$Mf<G0|z+e`my*G1R=%qE(yyR05V_W4+Gu9?16RlT(W(pA5Dr>h<ATU%uyMWGPjK9Ak??qqLs}F69iM71Otfgk`=}>U4jQ`fj|`m>cXdfH>d3tPU9h*_-hN@33yNKSJ3wilXH%J>+}jSVL$&b
odz2%{7Au~O4TX+M!H250k+0$u;@xRXc^^LKYeN@rYjeDgK}8iQUT&RwL*XCKset@oEgFl^0Q<Y8k*E`0g~s6<l$EI1Z|Xe1cuhZD&{}`=&Y312?*)1WA7Ns&sFLI-P38&s1HY?YyYDrW%43&aE=B6Ws?B#W-okW
)DXo`@xxjX!3HLe4|bR{Luz5h0&dvA59I^6Hn-*feGSV|p;qs3tbbX6p#py<U%1}%BI#se1TM_}EPiZHI0U3vjS(SHj$7ypvPp<r;_c2eN1NXSKtt@sLnvZLP72I7(hnbnY~?rTnL-2t>(5CFmw37EaRY4OkP_ew
7>836hI-xR^S{Iu>r6JgM;g*4%Q5!<0jV9QZRFEc2z!V4eHs|y2ol^P0CKYo3P{e2Q3k<AK#(aT3zS{=i=*W0{vxE}DkbGWCaXi-y-Er1BVt+OPJ#iHjNKvEUs8@t%0=+M2Q}m9%lIM;D!WJ|nCCp)f`BzApNFo{
)d7(Q^7--o|BOGnQPnDyg_1bcwkhOK-u(ml6+?VY1OU{3%l-HV0P^s&U!x=F`V5KN2O9U@mQt^xu?jG{&k0fAstb3><P`@c<P`_v%#Y6MFKIbxg+m9wWC-i?q45BS=#>Eq5aRJY`CA)aY^9zod<b(d*H{37|8^V%
4f*2;By~sv#9DY65G&Mg<D`)AgYikCEZH^5cFfn|5QdHCi?J>doGmP*e(w%~{5Q2ZYql2VM#-B6O(BaC`T-nXyFs1(aP}kl?f}csgyP}A+X)Agf%+X0>fZ+|7T`zhxAyN}HezZgaFZ65ofgG5L8?j?qzVt{(UrY0
^!t?q^Nw;WKblp_+yX|sd)>8MF#Z9G7((#P$~#(YJm>B+9=;|-cPTq2_QL}rKBNE~p;Z$Y%kfa%mityx;vIhuPyh^-;3Z|X6z0)^oGmxP*AV~76F?9f(FE(&ZoJU{?p=C5*h{Bs1-bN6+~=q|bH2qU<tU~vRh$hK
_`Z1#o>i6Un&^^Ts1|&c3ugS&FxnSoU<tK$-2s|n9~AEPiX%b+8oOGG2L&(`f{=`Cv0MTM=Ln_!;1BARjd9of(d&6|b{wb0I^i+QUA;Heu`~F(V%F?47{EYqpvfbf>m)>d3{4=RTlFP~L%55C*jms1b>z8cxU{74
dXC+hhycI-8JmM`qKX<Wt%rRSMI!Iv7Sy{|Bf>AzL&5;vV+NgJ`|T07U-q%KPPc6>?BEsz7iaJZQSf2hBVh_K&p0R%|K;-cU{x#s+YT@E2rTN->KrJqAi5?>^vO_H7z!i2OFpV`$fBTUmf^PC@0i3D@IB4;#w`ic
5j=xMQiLbjQI~=HbpSCl+sZX<jS&hhBWpG<+YvE&lmLEi%IV>Sv<0|`-t`BgP#$#~JkQz{8RVZ;ucTXf1a5Cn{XvoB1O<x?V;L;Co}v0r&9+nT=m;0s#9w=elLXEGfsXR<D_edqfmWE91rtN6+LhSR)7FfH_f-S+
#sUj_b&_CrrsMidARhjCtmym~YE~JW6iPJY1l!0JJaUK{*vM~CoSAgg*S4UPMZ+`QPLbJA<ufA|Y4A7>y9{^w+W*4@1l>6;H+wHVeQC~Gk?xsZWmGp>qe9F=et8V{7PdPKnoGk<kn1%%{^%%mi^jV8eDe<p!a|(Z
Pe%U`m<vVl{TvYr{PB<pM1xE%uZ!59ScaGW!_fc)BF=QUK#d7|3e@5*fkx2^(hV7S%l{YSwhZZA4H&B+HqY=FrwkHD+gauT?uthM(pkSO+uaIaoAMXrAu#6)!jbEkSnuZD+hrffw>(6IIPPY1jcJ)f;a@1dGx0Is
h-{@Z6hFEc@<F)!st<aQHKiSe-|j-b&tLG4lAk8K=yuB*pD7~{v<6quwR70+d#Uc>7;k59esjKdgB42Tvs|e<qb=5rY!pU8>Wcd+^66qXkZy`}enrw0!Gr&ZUM6c317^v-8f|p|6>R_-@zN^NBdSoo)|7^3&zX+I
L!tc$NG`!!H0x}nB+%Xlj=nQ=9B8Q^?+WfX^}FIVTKf><9=IRI?F17#%^$<|`&hFwQo{@i?f>ah?ClSDDFbcf%lK4;ApFv1_>%jK?42AR6zNyV9H@8k0=xo9$gw9Cx0?51r166Ig1_!1`5XlO(ak_ltI30k6Vf&7
--?R!D%trhB)|MMLAy`rvnmh|tziXy^g&-!5#M^@;SV<dRWC0x0CZ)o?LROM46I$IYK~Ws8Txmb*?@3`&Hg3z2Mqn45j?n4{U6NhHPYQYxLmD44fgLN*Z%bB`*B_ij{4;1NQ=`gC<H0*JIMI;p`5lC%K0!P;p7s~
Y|$*2ChA=n)EurJAJg9i`^2wKbgUH-zY+`j08-(^IoLMtD=yX02~K>1zW_?C9+ReM^cpKXBWVA;WyJmpEI+dku-{2Fz~C4@(dKe#BK3&ht0VC(4fKsdDk~G>1`Oh&W!pZ~<MJWzylJ#a1QW;_mHn1!oYnIG*-Xk`
XI80$!}|e0$N4ISSqSdh9{VY@07bz`^&9mD9(0|qGkA{+#RA+spLGn?z!43pa~GO^cPk?~{DVvuBVDkMXL#R80@P{W6&wD`REJQOkIBRAf!~RA2hPkjuO%vv{}uN#Fuyl_gR>9idi%T43}RmRPSR@Q7Q?&>Ku~mW
Ap7T?QpZW`!fuyup45`CIsm!T9s6nr^6Jgq4_#`V2m)j!{4X9Wy%W|9Gz#(i)<EUT_d}~E`of!q?lfJ95!OY?V%EMWN^)zvAx-}P9oUDJwlRe8C*Bf+o6j0Wy-5bKiD!eH6-JU;i&E0qp9liZ5e#-Q-YQmUV9Ee0
`#CCj;&Bntx9eog8*4XZuNM0k|0>BS72&P*^7204i+SBvLdW|j_1WbhRZjvQHQx?LwG&&J0mB!NW$rX1sVW>%Xqy9)E6EnnLP2!`{4j6kzvdj-`zaVX7GRbPyFO%H)Z}^8079_GMwt|Yz^q^tyCf$Q5yJzOQs#1e
OvD;QX_3k4AUF}!|NhD}zhrMbIqj+@@i^1lI}hw71O^cF)5kaoAtiG44>HIfMgV0=9KPo72NP%buMHuUp|;TkdCCUw5bhk`J(e&^zuCYp^>eN$6}=C>`ljjh4(S-7G(VJ6gHh}^ug__mp4`OX>2V!%MhV;~v=wl_
+x|B275J-vdJA8S3=CrnnBAtm{jOBRWD;Ot!CC+$fb)owE;D`uH(&^I@Ryk{nm|%|X`n#0gp@`YjbaUiYV+U$Jl0RY&O{5W<mYn$<LeAE$RX{&kYiP;#QBH(qC=!${KNY5CKmO>a*^eEjhWkz295K}0M0)Q$ZfIu
JFY$?!~L&^#{~}SJE9Qp>>^Lg{O9b4g8%?>t741VU()Q@3Jo;<uCbs6EepFe3Js1#4;HpEr6C9$sQ~*IN76{12TJQQ6q17Exwlx`JNlMHFO;cZLr?=*FI0dxE}eAO{bJ%5m&GzK3b0$x>&!A;AzAlhpCiD8ls6~O
<*%FYfF>&vk2X%b7O9cP+GuJt@f1ghcD~*<AgL7r`8BUEQN#Y|^GW^@0HIF=3xP=!>N?;q$}rqC{|SrQ35RJ8VY(Xl<l6?SRDsAX2cR8mnj!ta^7joGNsv8SVIoAK7KIJnbzMX8TVK`x?NWi>6iS_u_L@gQu{MzP
3^e2v2Hi=yUykhnqgYB%2=vwc%nbMeL*lRR|D*71a|Qs3toY#z2-_9RD!($8gtu6Plc_=D+XypsXY|JpN$A+<a=iC8A$Wk({?c9A8p|0HCH(A@L=F+6Y4~m_Y8TxQv<+OB05ziaTbV5e!6xh-{15j?^O}!V5a|&a
6#p^7+Z|S9Gd=n5+y8TE{+5PP#x&LZubkR3zR_rNlfg8IEiv`q`Bt~z4k*LrXXrP|Hw6dTCsaQ%7!C&I*53#BNgvwX>H^eS;kpkWCld}2>I%XT`_~gNM~OKT+W+M?Il!cZ_4^<8@8Hq)f8FTSJnOJFt)|)5*DwCe
j~E@sbse(MZ84$!M78tWj)L`frfsn^AI1|2A;#JnqJGs2O_Ta6oNl@8ZU?Sd#93IW!;&!hK^o`e%0k00t5Rf(&ZSs5`aH_bjoKoi07T*aD)#>}u+QNC|MiZCCFMZ19B$nCCD02%^W@Gd0K72R-gRjw>ypb10_@Q3
C{WGLG9t|_+t)Aysdpu7Mj;x|_%q$c6VMBNU^-0)n>Cy3H8Ty5;7Ghu_MQM?!Se=ezUV=Zmwg;?4D;jNw<s?743}kC6iO6^m+qDh=|%|=6dMb>!0yB@6h#FkMM9A7ZUj-u1s1m0V!OLnx;yUuJAdYRzBBW_-`S&_
X~bR)HGN=zdn~rJY%X|R4rmAsWhETq%G_26^M0!IhaYveTCovXG0(8}qb$=Scdd@PP@C_g%BqvL?t*n*9@=$Vb2?XJ&;&fPV5QJ!N(?cu`gqqDvr?Y%GM(3Hco@pm@E?(pEr6yii>r>o=tbk{t%~%T3jt~JC)Gbj
0_ULqdlpI_ws|zJ4VxXeH=Q0TnH$m0!^mT`fv*y#1GJ9*>RZc+=4r`AsV(+e_bExH_3!it@lEQzLHcKEN0)wJUA1rDS_A-}y$S`Mw0}Nz%0}<)ZNN$K%J;;#jyLc^Kdxfg^nn@pnbq6MnlEGgHv=*p53wzVNFlcG
PE3t%<2jdZ*;D%OOWB+b(sImH@9?yCj2_C~<3=4VY^ncb(z0*<Yqh4Q;R`DVxo5{EtMWc8{|hZ^G$AE=s9={pobEEYjYS|oSn|32VZ>>@?9QJH;2FO%pLcHX@U%FLs+Hzg!l5b3(|A_}%PruwnJwt9$AwQ5oLrA8
b3ZA$@$W_d?DqZ=G;f~2Ym@WeT~+&BKFJR+Uoz;scmI{ceP53<qosRm*#LuJ%T8)|4(eWy!`V+8cjSxKpRgCt7xFgB+i+QZpNYyz*T;Szy8K-7<6p%g&c?2|`EM`&C4FunzFxpCIs4_F&p0@E_RoM^>E)n33CSX6
<r_4_Lb(1SV>WgPx-(aLYU=8AT5Li8rDMf6=F=YYC@r@|<3NjG-_<(ZfG7WN*}!~6!%1h!<~#nPP^Yw*<6Z`DP0!h2<^%DNGjhZ(V>zFF2<$oKIUwk1lJg~Ob*kpA*Pe|8X6jQvRdD1_J=OC|Qx&gbPWdetD9AgT
z73v{tt&5%e~r;F^5yJF_zcOjwKU-$S~G41U*I8fZY|z1t`F6oTK#+Xp4Be1^zo3TvA-K{)FjMw7<qA9FBpF3Y=3#j*0gH;NlbJzX6XggeX3bbO)Ype>)+!}f7`cK=WUT%en=A0SpA4~)sYfA>uK;IsoUE<GTXMb
H+rV`Jl2)OU#C*7jLjO)Xe_#wDnn1B_=nuN+Y3FU5Bf?T<raN^(nj;~q|C6#_7w%%GOmW(5{|C?Lyz9A&TTla(5Pp;v1sc!d1tBedAv)_%Ysur;!oR?w0z0~$;!KhQ#w%h5vNOu@vmeb`<6(mtEYOx6xtcH&xYl`
+iPncqzR=btr~n%H9voPYZiK7vGNM~nv6wMe%5;NZPrNUl<T0`@r;Bl?ta%P!MI2%G~HQk?b@iQa%D;UZ4!*yqol>X$+JatM>W-NS9CV{b#%}tHy6ft)bP=gJJF`;I?g^Q2yj>bc%1>-dh}KS`|CDC#BQYG!iv_O
607UTSx?`YFtsO)Esz=b+DJ(G5qAx7<$jNmKkp2xINPRnbZoK_vjcduGM1UzzK_>Zj`4yARs3y&w;|sC4Jwh#nwVbH8=K9Id9!e9(*N(-?hW&+QmO~}oHJy|;_p-8cg2uEye-(7O|l$toZtKBLEqLW^^E!VdwrcM
l`eIu_$(;?wXzzhbT&ubX<RzruyyT3!Zy@&^miq=%L+)W?zg>q-2(i2+Uothk>s#)gTVoWZiKSj+#S~&jikhyy<|<lzKKhc$8NSKDg+9~dV9huvh{laH>y{6Y5};9)`kj%cY0q8vJ5n#r~OV|?=hyU7%&>^cL-WP
g(=8s`^$A&tzLgnm&V>#s`5zNTIcNp$ap~O%bU;r&KML3Ke##oJ-t1LO*_4d`@LyC_ZD;_cK$isQ+s*GkNa~ou?NQu6#+wDm9LloZJhY1?ym{ns0H&TTtFTW!6myq>eZjvzlbbx+<o<MDAM$OE~9>*F~&Jw+vt8;
28_82!Bq*AnrCJHQs!N|9VK#`@1-Y3?KeO=6wS(|WUrA-qR^s{s1ur%-;gO4Q4!FdFL1&&gCT|KaozBA6ROMU>U(+DBR_nZD0~tZ#J?Qg6!)}+7<cdJF|g+bu#(4$cEUWM_)3PsW*57f;C=&lnP~emmk_c(Q24%H
O%ZEm@%DSb#DFZP$Vlct*6y}&^Lz%#OI8~-VSoChK=Vo`ay0Q_;Puy0v-Ml@e&~L~>J%~@GDNmr&Re#A+3C;NB8Uy%znplRJYl*<5)K{noSK-}unFdw83;TW@OL_3QLSj<d%;Pi35T_AX8#Ujf8FJXEz0*{S%7!z
`agX;9_juP5DiD7ESP`cN`XH;aT*8DMa!#dyR<p)joxNsU?r)V^RzFMEBHHSlD64k)wydUa>M-yXB%7K&G_?VfW500J=;y_d!m?ncFYo{>bOVY??{4^+rHL=IDPP~pUo#MHoe=^cq{u^muGW2)@{Rh+L?s>TR(}L
LhoaV!!J9O6}#kKn;NE}{jQN2-D~#x7K}#(>8&PriTPr~BNXgmn3J2<+RvHY@{A#awXF*n-{9raVF#m$ec?wp*9~5mJK1>Rb};gix=H+HlY4G^l*z;ABf?bP94(4Cr>*%^!FaLgR<>PB$yi#V2;mtMlWPy?p7rfN
et3j_iZ<PG3l}sCSjat$J5YTK+8HXah;v;THXF%$yIUVHkzW^n_|LyDYUOy#qg9)1U0H`xjQ-@-wH^(K3zA$?dHt3z9ofhSK!V2P@kco3Of_qCc6FEUG|NQ%o^3ra6;dv=I~`%@)!=_)J<$)se_zXea4%?fLgcxG
KOe29aB!`AlOI4LHXvRsnvX2n`R!eenXds)d`O)}AVo_hxmsFB@rYCE+Fh>1%NBE!wJWc4?#+Q7K&K$W;)eZ=9SI{n6SO-j)mK1XHEHh@ubU3F-b>qjfn-mYm+fq1Ph_s2N@Ucj1Kx04#}jUoobq?FpLAcuTF+H_
;#GHd9dLP`x&FyT-tk9f%`c9z={nwS^CDAq(et;f0_+Wtbt^Brx61#-dh6)aPD|cFD#1V>?t%2&m^QKZKH=92KRG$DNzwFJ6Zt1}+nR_0-(DS)xw|ChNAk%0`Um;!_PWUKy^~{r!}UidNo#*opYHA1-CIzv)v)6A
>L*%ia0|WjCpb3y%TS8twv3Y;9sZ{_=uoCSD4<UX`r)_v1|Olpw5EJp`(rrwZS9@XKNqKa?rN(L*Sf|W*J7dk6l<&g_}?V$q37`%N2Hf?4_Z+Gyf|!5X7nbj`dwHh6I;$rs&?Di&l7vQE=U(|CUSOPRQ!iC)BdnC
NJ&94dD{C-hS`Obq2TIuXBRaW&B!||&0)X5yN^e2>+<xQDYH-*SK8U^?xSdC{YTCrO4;-yAmsvNchmWmf9_!i%qWU&rBGMK9O$64Ub1Z0Vy91U*vcP<$&QYwnW`kEdijuJV+L}}^{_8Iha0E^3DO@OhIpHuIzLb4
-c?jszN5US;hRiawcTNz!*nIQ9ynFFGdUtE?}h!^E-l*e(Q!2K!PHLtqTi?JyqQhL&9+T)QH{@4zdnpor~gK{FU)ZM`5~P*{1y2On(^#zHEA_!+;TZ{NN}kn@mfNY6M)(4F!X}F3{X=?zW#Kcbc58ocdzLY&ZBMz
By`J(-~DrA$)lY<fwW?`h0FK$9pz*{V%_eVTjXr%m)Dl>yJ@8R^<}Z*c|Y3HjIQ;1sgdfaxl!?p8r$t=pmCloZtjKl){x$xvA@J?gec>Qk#vm!CjH7F<IG>DAw7{=tP<SsCwNm(rj5VT+l#q&`+skd?Kct8&b-wc
e)!dY55p9MzUwI%I4|`1_~Yo$+IWuA*)4h3M_K~s7DqOk;mw5oN0;nUx3AITW$*8$9y#4nvCT&H5F+r@yKL`suXkXLyo`tGyVm;FjE2J!W{u?gPdgUxKMUQ)p38sr>-A${cD)ryW*gbDphN2Wy!^`*|Mk7%$@OX<
Nf@wB<t!ShbEr93hcI_&cG*!Y?wmPjVCao%)OY5($%nY=ONL1J6`0)L45b2>3Ozr$y$HZ>i-^zepT2a1=ANoWU!`tV8}7BX+&VPBjbe)82j*A=VkWj>)J|y^i?`<0f0IU4>+UiAVka`O*G_opJ)Y=hn_pb952b){
I{D-Ec@;lE;5z8=+X&JADzyXJh`JGl+;aLk+VPU3AMXMh!oout7{FWG=sV#LP}Wsn3<>C~2&XUd?)s4Zmfct7*1NW$_d<3d?UrYMx&@ZI<HvMolIB%}qzTyXh#r!)mRG^7UP44%{qk)!cFnl*%5t1kX@KC5vece}
W&i}%qiO4Q<Rk+8;rSCGUpAdb6{Vw=I#pvH2C5WZ^v?CdJp8@g^WCQ*{Ur=Wuo^Kz!HJD*0>uA1KW#$%cDK~c@FS|q4jS%=u^Uy;$L447<2Nz9NvZ37WpOQzQ-W(`lhj9a-{pS8E#JIx(a#?iM5tB*To267i&q&7
61OSnl~IkVltgyJ$7zwtiNYrCZ<C>kaH_z(gr6Q~rMs~>sqngZs#I&Qj_=EbXs1X=?Oz60`<Q2NzVZ<HxW&++koWvMP3ksRmRd)Tntm|-u>1$LFFm^chRW0`l}Xrj{^>!@zT2DsI06dJ+Ak)>=Ys)H)(nX&>w8T8
837N0b#OX-$p+HtRaf~>8#Y-se;!mT4Frd@+3$O!zVSI2?@HQdf!$Lu;plA+x^mrPL5n=Pdz|`gNRwWu3pSE-Jt=8+o^a%t?kqiD&HREGomIGzymys)t@t4#;nJD+U)%CSw#wJcxeVW#d~&~1C2Iui(SCHzxKNm$
ZDt7QCZu$bEcZKK+u3!19@HHB_@=~uXA)obbvS9ojZ?*WyUz~qnOU#;IdCAfjup!;mA^E%s*<$scREGK*j7!ah`;0J(<|6}jgAUA@7DYJM~~DWwjROxP2@jqqe<WN`HYGgZ@{9k`|r8%bwixe(we~`=XWvha#*qr
T|UF4cMHpJ!;K>Euxq1ZQ!G!(hyGc-s5tNXc|!hDVa@~XK=)s}N+W**<645b+mi2mJM744$!_fi9Kz9e8%qMMk###%2Je3xpSwl!%#05)0cl_8kh3+nTq}N=Vd%Hv&uM^kXOjWQQiteYe67p&TzBh9ZS08Gsl-<@
kU#KFq^N1Kvm@h;6}+LwJ8mKC(^C2zN-$xx_r<G8*AM=b5cwtTnkPVeFI74*pzu2QJf-9_3^V=xo*sR}w}Ka|eC4JfK)3qMszz(~W0Tf79XsU}pRf9kdT(-+&Mg19y**+%;r*V)kU3aRk^aq$@%B!;wa2TeF?oc$
4lt*mBhR}mvR|7QjJgOey1dxZqY~t!9-13JcHWS+^PTI=<7^!>6>A&(xV9~7(jPFy?tDG{^XMUPxjFNg=~!^ZX>hR%Um>oRaA`w!CJLo%o%dvDgSJCHTa$Qwei2an{LN-h#JaZQJjvL&A%-+~K{47}S2}!D=9h1U
U0+?-nbD?r`&PIb?)m;@@%&2a`>)@;dyXmn^>fmt{yihN+Tl+-Z{GJaiMiNqMh|kZlqzh18E$4I2Fv^Cd;}Qq{6pS;D!nqClRW)FDMb-Rw%Wqf=~t1EpHsHWX}k#;>l5hXP7}jcuK5DazPnX*Rg+iet#Z()WuvVL
d*fRzqeqOoh>Hz!oKcmiFDB^XM4d8#CB~x5Ea=aj(uo91V9Q2WthHi{=Nj!q;ivJ}J4nv^?ZBKfpua{t1}v@vo*GNb&YF2_*7R7FfUGo)`BoNm*^UNZF=TZA_76<gRflrYX(O+!yYD^jJ=}cfrtxdSMz>P^k}9p~
Yj(D1M|sl_Uf(}My-vFw4sT-tIu%{V+CP-8_!Hw{+Y*lu4k_jz!+MZax~HyVeKmyWB^{>Rh7jstOc^<DQt!_s$>*ks%OG?10u(*yT^=uILe<}lTIW(NM<Y|uFB>->T<kerm6C)|u|KJ2^b6n<mHpuHHbCM9<6INa
?IybQo21P+*U^~!^=6i27h=drol*R4E78g|<l@x$rIr0kAkksfH2naP=-+dUVBm0h*0ZZ-7O*nqn;XXZwI9I&%C_w=cT(IFzyl@z(e*Sd#p4KT(@L@3bpm>Qz<=7Sh3g|xFx4MN=MENXP2NYJ_*W30XQ4i#Xlygu
H0yY@#EtW?antm%=MkCo)1C?zQ4z`SQH2jJdx0kx2INN)zSwP9Thr705V=A;@!L1kT;*j8c9Zc6;^E0Vjaq!mb|tIXxTjyQ`K!wT#*Am3p(^3;j=C>tYjBAh>Q1hJJ_9HJz9`w*e9LrL!9L@-Ko9={uB4su&=I`z
T2#9ea`zB)6Lq&!$F)^mnQ7KuVt<g=qA@>NE2`L&r-YDyPnBA<=v<ik4PchG2$sY82aSV<DnpvX{{VyAFO8?&-fS4_Z1?4r!x2%io~h}}t4R*m0WQI(o&Ff@(rurZ+_atYD`3(|Y{yWWlUu!Bg~&pzYPgkMik^&%
+pG^%0Vpgp)$*D)Y-zoGHS@_*A;qxQO%JXGih%Ag_{wwy>>Rv%*>Z!giqraIlaz_5*kn)WkskrU-z)->P9c0}##jf_{pN57l~P`BWxqKhoSgX1^n)cnS>MQ1<>*tMlv$|%S`PBT)`rpQT-KfT=15ngCM2!?L4{;X
Q^4t`4+{2q1vIxlpT+L`q%?I81@KZKo30-Gc;WX43VNqXeECZ&<lH&SEieOZ;_o=hch8qorpgqZ(O=`w-n^-MI~U8l1Cp+WP~^3%f*m4~6P%e|hIC^c-0f2)@}a2nRIPF)b<-KO^9qUZnrhEDYd_DpXgSTPQqqC#
9;il3szB+wdd3YcmYq-3Zn4LYgZ^dACjoQ%bBf_BBEuIO%2%(_x92PVD$O($J<OA%E$!f3kr=Vs3sfGT04c`ajYZC=_8y<4B?SF#3JK^_w0DP`Q~65<SVx6kuyrou2l+gXUwv(T<ZDsMg|uT_O)hfzv3j2UX^pWF
`NE`GSwPOVKS79H*xklFeulljGw09g04@uA*?i10V(GNs+&BAO6I#$K>oJVf;(dIWX3U)WX!4N`75YK;7S(@4u(c@z70?g<=j5vG9*^!Y_NVXH_T&khZFVeJF>Eo__btEZCHK`&q;D+WX0@z<*7@L=#FAUAu{AZ<
;5e_UCBA%K$N>faTl+(D+KvzC@R}8!Zg`V*fnoIdz&0T4>h^2uicu(;qpo+G`ay!pxA=LjZyv*}0DX()e)GmB0N3fRndTetXI(y=BaQ1`G|Gk6BVB50PAJsXIb+13c|gXUypUGA6T|P-@)^9n(N;HjDUsFI>!+S4
41$>{n&0nAa}$zXrjEs1TAV(GT-f&Tj*^Sw#_q&OX+6eJm7glNX>a3|rjzL_k4g_WDq3xmrwA7(&TSi~6exXK(U>xRV&*iXF}!jQ?v)$dXt1)cc!&Ayu<_4xRY9vB(9`moX?O4wzt55aRA#p_yM~@M+#pSy7#lRO
ObaMKMt|KU7+qVp_Wow9co4L+{e0uC1*SXrvc+YGWlKAe<G9*id+9A~%ct;y3U9YgG4;jNoC*W=cxtW5NpbS-^#iRL9EX>_w>n*gZAMnwql7=nwDJCP^`oIfu&a5m1{#*H7=G5duRBGQo$48%h?{HOnK`ySBngw5
loC1>UJ>(w8l{$FHNK7Mr{AyPx>E4~B#OE$ziFR(s~O~SnTL{Tz2;qafc$U*PtAK15ikrmr)oD}U~QRwW&flYguV#Y9%%k{D^&3&&u+Fu-?G8bW@MfJ5Yi}=tMAT!isHHsy^FZH(s%0Xn1+QZKzmi+S1x{Azy7uj
5clzQ<0d~Yz$CcUz}<8<{Ml535BHzB#bf~F<)aUAXB)SkT#zpQI%2Ga(WtU{8}*~t_fam*NM3%xImf&6;V+|O;YDpz{T7~6iT<;;1dl%nRBJ`})W7Z17UmVhn7i!T!au^pc>FWtpROpSt7;7vGH2$w`+A|y7Yq-%
YT_Cm<!+~i*LhBtp50)gr#$}b`t~KIa(M@svN_pd3-O|GvchNnUg1XbVFcg9OtgJSa<Rc-3AnRcZ_|8B)7_r2bwAhY`S8YFdK<4=51*r(NkilyI-Vb6|4errKlgcMq>xb`RJ4h#pm?fo%InMrcap~L+Yh$_b49=)
3xrz1-gUJ9sOE3|>xpI&UG-k!GedBlt$>eP&b_=~rn6pQ_>cZVcWg?v#O*+zdcT$_<KASe1^zI8!|O12zTlR+_7s+<S>bi)>E`#DE;fBzhD0M9E3&me-lfkPt7gAS%j^|v>e|j#JqKV%aX;?njJ!I=Rvx(fZ>ti-
+p_U+@@|ZZTUV$xF)nlPOdep<z~xkV#Vf_OHz`t&cI(tfaJ`F9^NY9W$K3LIroRh%9#{}u9oTgR@a-q9;#TvBYG`VZLf#peV5fL!I6_zU^C^D`nAqf_cGr&eaxU-r&+}<1(V3TGQ+ySBa?>B7<}E*-!P$EE(A}Ur
w!4dr+i`OG&qs<v$Q1`93y-I`b@R`tcv<?Ky4Hg;eEc=1H`Z^*D3m~B)83$GVKK6oB}(>@zI*G=4Xf@Jr|eY$a4oFq#$yPw&5G*0(puDN*&=<y<W_AIU=*R7)3k82im74Ri(3BYa(cao^<?(bi^Pj=+>vw5b5q1K
b@|M);n5mOhZZZ00iKXWEg<jS$x@j9taU~6h5QzP^37-OCl*uOt~Ps-u2HimFZs)iE46K>p>@l4W^3+)dbUMRVGnvN8Y13!nY+w=zA_ln>q}}p=lfWzmfI|H#2FDZd{pkF9$ZM5x3!VU9;Up@Vs6nHThg;?w1|yg
vp6wtvQqmeA=N}S6WFrxUIW)_m)%m?^<UiC8|;?6ie;HK<p2eE&Fr}DA^ONm<!ow3-it7)R<J&F;>G7p7w#(o!bIAv>0=+?$;JZDo&I;@sezuR?wRs`ho|*9E`GeUgU!D1N5B2#I;Sp)gXpX?E6g>KUbC!dh_El(
<!G{(m981fV>lrr-!_1pq;WShEPb=>y)d(%<|~C)dM5&Vb>9l~U)<PfD3uACClr;pOle<uJGO7@t`6GO>6O>JF2w`(&kWwHq}T<pH|m>d;ObN?opyx2)u5X>-Y~En%H+l-j065W8jjql=rR;AJUno11ESG(ap0L8
#Ccb@WrpEmIH&Bj;?XHDe}tTsQ{f))Nr3vsnF6(wgGc16MW<T!Qz2(oc0{`LyaGKSRL3I^pLTKe<gaU5ES5g#UR@hq`7{DDvsI`f#MjyGnP5=vz1&B5v{vNcqBkhFCcpc3URYYeUJYH1?7K;v6G+QmRfR*Km4fRF
7+%zp>6(aozsX$3Sm{pIeT^bHWH(iBG;ju+!g9cXf^{P;#-xXqc#8>fcDG@IDY?_b6tKdx#`6OMhmF_%alAGWFe9iJT_5Dduip57J0LhtuvW^MUyMjR`P(&6XT1w6`y^faH+)Dvf*pL2ZvOKb_4k{opgg{p+?uAt
L+7bIcrB%&wK%{h^_z(&{%Y=Po#iP3R&E+KMD$T@*r&>NcO;$Ob@^+|txG4XpeIGgisfB(lmu#Rc4Lx^i=T!i6UKFhTekh1hlvl_F^&Gbnk@YREcu)fFpEvDGBWt5ofOz}Z;g}aqxo;b=E99<&AS?OWruD>T5kiC
DqYd|2YUH)VDSW2+i74C7iccIy}sJ*Y5dUnxQTXW;p1A3TVK}iH2KwAc-hUXYzM0r#^&QcK*iz}3&o=;RdXYaI}~$Q*Dup<kRdk6_l9d}ca|Z=$2>Pn6h2vsUz?Sk+AvfzlVo(wX@x)ID>GhDRa<-X>9xMYUf6Y&
I={)uabr{T#P+WbCrBoOJq6xd=4CQFqDR@g8RfB-i`H~UE81H5%iM@@<9PWkV!Q8`{OdFV)WbF_kGSmntI#)PcY3upot&VYt=Zi?Qo>J~-?0xigbhobJ7#N9ebl*O0+jY<EtwOuak@ES0k@|T>STN&(QEMzL(1`N
(lWFj@F=^wys<)VA(okScvSKU?)+gseu^MCt6B22Mah>@X<{{D#osJ)b{vuaqO5GhQq&3zn2ky<0?dcS87UErb{<*(*R(7<Q|SWSHn(}vZh^=#w5c=xJXWH&FmzDO7RKW0nNpp#7I}6`u;<_nvk3d)-%t6tpstfW
E_RE6o(rGj?jI){|KT%wvgLC7egL6=65!_Qq*mghIIlUyFzi1>cpQ1hk>E5rBwpC7n0dwWS%8Pz^_w#4L)!EZQ+v#cu%7zxRqIt5+*+u0|C5cK->l}83Hwz+);a646Ms)@L~KuEgp?RPqLB{ecpz&F185qDo(p%4
IxGd!cJPusM*V7&XS!F<4%yY$`|ZJ)d6}_0mxlv~<PPwQgIafJ?V4aIrPqazY*sSjaJ&t<tdW50U=NO_|2le2!RIDm-|>XR99Q?@m@Tfd_Uo(7JGNpb9w^19dg!k3?{)_dRw=BzpUjyUx{Kh){3UJ)R8*^4_n27P
FZgl=ynD;j%0wet<P7nbN`Nhzu)p{Td8bY4U0Fg#gOPhgka644K2ywD+JFJoQFx>Jy0SaEWUELYXYMSXztAE)S2eQLWPE7MPX6`3Q4-yyWSpR~cLL-*<{Jo95IUQ5482Vn@-<vPnB*Rmx`h&Zf9l%aiZj|w_tf>!
OAUS2FUtgL7LO9krpHrSRoSO(7C6wIWicQUJgC`li>Fr2{V8dR=Z2FC66>xp{{e^jH6y>iX-m%WH#dymZIvF_P8xD~VXJ0tmi<rt0dY>um<VDVlF4nO#~wa3GZ3sc%C=uz`2ARH`&RLAis`+w6}wyXUuOHTAa@&y
@?j|;X9wA#GXw2jK4`~KUoXNFC&cgddJ4A*G$t)P;g4l2N?-i<;jf-~^vcs5gt|Sntb#u`XR;)}sk<sjZE+hz5(Mx5^eC9K9D3hHu>IKUBt+|WojGHo;o^ck%R^4js55-|S!k6oHPxIOxu!S@JllLf-Erx+_mPh|
3((pvkY8225!(hw=lI7qi-r4Wj*gYXGyalW)32_&TF6&pCsoHU?u^xQ*WPt+ANqO0!qsfg^@}&wt3F%rox+`rKEqcv9~Sv4Kxm(lI<tG%%j^sG?;p|McwzOM+{Y_^g?E~_NQWGm3$3r04cK{m_ZnCa$R!`UiXDdT
TUy+yzV;)uSQsjfy!^?XYbVz~zoYN)-H7Gc)2szs_Kn}bExR;(1lJQa<8zF+mMkXB-`RSn_$tM19qNIbx_<rbuu0u5t5Uam;SpT)N4sNfj>A0`8}=>MO)Gk{bdA=$7k?CwBp$J^57N0~Ke}>woDuBPs{aos`|)nk
6Quv9BEdLhlX}v;j&sc;pVek*u<jRU;96+I`s*<JSqD$^u<NKdZ{`nJwj2f+*L_^-GARrXKjW-ic-&RtVP^dJD>dbg4u8KN!A2mW=O&<@-M+-Au<uDe3$rh>jArM?HQ$<C04$Q-io;)B+A&|W9|?`a2F$90-TcKf
@XLx#7;pRGDd_?5*^JPa;VW%+9nVN+IRM{dL?>p;HCt%&k-f_lkC=zQcWuz31FXRI<%jntoQFA2?CA9un(Ds}7n|~z=pid|pTFq?9$szRt#II{Moy$&&awWRPwbqC>d%J6K3qdJV3xtf8({^TfcC~KXzi=mw{@jQ
`=bpP;!oL!8ZDo%sGyPL@Ln>fAITVN^$x}+rh$0BW#MR6%f%u<kI}zdBa^0kURysfmoBRU?q@4TT0|_rUJ*GZhMxPA_KjtWD-{~W9$)&tUaNfZkx^AJt2}N+n&YS$P%+zOkaqqhT#c)8-|(+N&Fu|wsmYIPPwLN&
Fh}PZ4<y)!iUgN`O4ZcZ9{tV3q}{(%0@bEzc5~KQ?u}RHF_&Llgf03A_71peR&Pr_WnSXo#hvyWGs6@_eO=6sO{b(Dg5QR4pTNKqo6kinZ;*bOkDtFtog97Dfsvno^Vb|Xd`70c@?h+dy6z5x^oyG$eOvfPGbj9x
Fl*l1kAGZAX)Sq_;}ZSxLD~43F`9<2v2Od0-wqxh>{P_|mvWc~GM3&CK*Q?LN~5y0fj!T!bZ9Hh?<oE7<38S(g7i5gj9*tO2B@vIigwzdAO^?T-=7rRpPan-RmG99H}U+gC(kXWlRrX7`d7rn1U0B}cHx}%orJ$;
LXV26>nOVJ+R6NQn$Nn)_XBGmpH!I>FYN5vsR+85<(BJp3fj8EKgsmQBu81pmbLQBYG6H(MZHKfYc{<r>RO`bN(KU0n)4IuV%z=WaZ4kwEy{L!0KS~lZ@tI*wVNRNl(pipPeImC`c~$krN8#>sA~U-ZHr6!VI4{x
o+?{1)SV~z-{R7qD~J_V_7Au&7<PGmi-`2(0(P~hqf{nTQY%K*R@NaW6h-iDP?MG|;KS~p(pM!qxtrBjCP5#E$!mL{fO&JO7Y)C9Qm{r=FI)`SyS<6GqXTe6F(m!ekNK@!-ukmu#aY_MwIjLq6znB}r4MR1wbz+*
&3JI!s8q$#$&TfRFkl4m^t+$la+F?D9d@*Z8*x?-0&?_&^pAMP7CcBV--R=84fs>@Y3{+B=I~t(D;B?ffS8x@LCw)IpT`PAqnZhBx6YXTwNq~hke6t9@p!L4*le{|g-EW-)16x;B0>V7=<6t}B1K6)aC>YJI32H(
E+5)(zDjSO-pt3D%b*A)U6N}^$fQeFTI^Z?#@IC|<KdO7yt7!&?1>!n!S@~+WV6e(j;FtDD~n?t*ILc4Gw|12370C&R6}HA1~@sL;P_CpTS5PPc||K5dP3TsP|+64d%d3>RBt*}Y9zV4BI;1H2!_zyhK*>Nvd_6|
YjO&cMjKhH^Gd7!$mNCY2ma{!8(r6)wsq1evYU$^Q~3U{r}cfeQ^&#H54usdhhyD#WG^h3JD@L?lwOO?zEZaF{<2)dCU;PVf{PK-!W<E?@o&=}liV21vKhH)yC+p^x-OPAp}fM8jW+l0>|1Km1Ba))S-KZ(!X7xK
yOjL+P6E;U^%L}g&pUlGf4n%bX7@9MJtA{&(utZ$%N!obznY<PeD*R>c8;|=;hla<iM5%NoI8V~4Y?~+K7fB}+x%H~U35DIU}Y-VwgJmrPs#k$=a!~1XLh5UcA;El{Fcuk*r>Vp%#f3ayZ?LfLZVI2k?X<nm7BLG
j--E1{p{!3-u2}t{#%0X(Uhl3D!w^4pXfbZuejDX%Vm8SxJCaHqC2OkA%wNB1dk3o^gj8hx4-YWWG7xruh#YS+H-@ov%k}pJ{daO>Q83d|Fl{sNrFzP%`Eg_BVl7>E)z<|@mKsYb$dB0<LjZeABUgFt5QkB*F?zh
`GLxc)w!RHTjZcog{t6|Ys0jzJwqmoeg+RMKaG6ZI<y=?8d2prv#^S8%4PRX!CW3bvzq*tv<CchdOPxfO0^30#s0fWudkMFcCxXq57gy2hs(~<&pAZfw5Bx7pIgm2V}J^nRy3CNy0k9XQ%<$J_hs@TF9ynfW0O{1
$CxTS4H{X)MN29Ie%)t?7UMc~Cft5QK3h|bXLVj(#5=ZVg(X;xFn2r|;g18X9r|&aK{PFEop&eZ-CxF*K5L2krqV}t7T*@VGPWB$a#WV7u!HlOH<Z{C_ORS<XRcYhPVDEHYdLZE%O?J9MXvf1PpN9i`@b}j4rzZ`
%|EBB`8OEim~}NOiUt@CT-t>0^qwEQyDTgAK3DwmmYzS~WyigBg#*4Dnfx(ONTr_fg?39m)bbkK+v?+ovbj-j51N-c#|)=2CY$&2acQ*SuE>p^Gd&t^X*Pz~hvWe+AeE8Vxj(m3Gz<{|CN5gP0~@3O+svoS>4!$g
wwRAqYMSv``^*R)a-9<^6X67`S|DJ0Qor)#;krW_pYNM1r<&~kvi<7i(5dA^92tLVW_nC*Y&A`JPVW7qU1Q<Xr{(IEzp3_F<lI@=02#79T<<hsv~VN-Oo~p}f_l!WVf@;qa&Hs%G%2!evlWEmrd7`^{vN6u`{89s
NukK_!F!33py)!4i(fb2VDo#M#bGzDk0FZmRpH0&gzT3ee~l>5N8ev@yPBBN!%!H}yIRHi_q2RgaXc?+hk1&B_nC!5Kdcw#*ZqmNzo~8rW&jU;@*1?;Hf&$9b#y3$JE*Xi))Cltp!V+Pn+tmi6qb%AC9QP07kX~a
ARVt={ZvDF_vc<W;X~B&jeae%Io4*oEvJL~jg@=oSoe^Orv5}aP4SW(EhA_vE?Vh7W-IigRK82I@8*ZJ4<|ga(R2EKHdsFF&G(tt#;HU1Gc)8y{%FpLsRr*wDL%57seXN;y3g-d3I*G#cZYwzp46O|>PdXNv+qnA
ez?7k*!1zBf0t2J#LDob<r<I4+&VoJvpBee&@dB0lLmF|`Q}bZxOsHN;7<+>P_MAPGE{j<er-J<Srvd-J0_<|4Q_Jn^7w7w)m5?hc}aTsRMhpc4aSv-i22kDO;0v|w^MICY%ZASiFSwQUh;XWl#|D?-8got;%*eT
P@(EDZ@`%pvJpT96y6`}d#m<g(8LbNpGcGb-otWcZd|d_t@AA3s-v~q`y#>+8Qp3Q_wa0XysEM^!cx^6QZTJ}1IgNs+23;(baBp!Vq_~z+WT|K$A7K)E5gQFNH_s^T;Mq|X7!sbg7ETyW&enTLh|8Rz|22pW2ooX
=Ma}Q4ElDPK;igYWB&6E8gW<8{8rTQr>Q$HG3FnA7nJg!l!vRkw{6my_E$~3ze#h6k2O^^ExkHoF7D!==`23~qI~6WgCXEihxJIiwzr+3d5r0iYX2R#JvEnxd@sBox|x4_2oxt@cDZ@L4ptE^r_Xp-_AOQu?9mqj
JjKACPqtNHZEnbd8=I!j1fv&~3143x*fhQ$T)lQ;w<ODo8VwU|YnPZ#en@#PKyU2yQ$X*=Puk0^{?0U_N%R#lI^Ildz^FED^|kk&!DqKswt5-0(MNZjs#+(h-Ke{jeOkR|X+%!;r14(ZE@*zv6ZC55QLPas^ovb3
jdNrX=iapsX|*l;>%4_&jBPNu#Ch9S|FOEW4k(LXjsjf`_st(Im4gQKF{E@}y8E7j9oqEWQZr=@e)Y^DiY#+7I)YIio)oh*UY^)5(M750QO3dQ+y0Gl&l$GJYaXd_u(8him^g9D6^Kt<o?Y%*a$wnbL)t$i99INx
cG?`y{xDCl`q#W3eOJzPwO^c)_VxPRY4es)_2mrWie1##=kXUiLja}hY0D=Y3>v7^P~W&khxfTL<Y4|PVO?)C-w~`kXJj+-?%xW=XoZ4MODVZf1lVN-gh{v20%9*hXKoA$`yvZx4_AetZ&wN_>&n-96>dgv^4Iw*
{+{2Pe}hjyxBYeMy93su(W9^O9vs-Q$X1-!>rjk%d1=ecaJ!*h&NWfZnhx%r!b-a>z(3jBr;TRiyS@|IW~(CF^l#7sm%ZmgsWkleMx7-E)kH%>-sh>#$Gz%H3pAZw<dE*#Whu^#zwraz?0)qc-*!r&&%55IMdbYK
q4(RkpfwD5i@7Ctn_}9f968SL`Dw$AgAmB>-p4kAA&n(XIe`2U{pQOPwP)8W3rC8_<Q)v@xq*1G#ob|TJN3&CjZx66tHj`>oqZN=n(ef${UZAYZF^O14F~<XB45L;5mRekUWy~4hss=eW!M_fnA!MbXZ#Be$VSua
r)vArsoss-g2MLO|FTk`U&7Pa6NWB9`u~K0^-mA<d1l|YR^1VKSuU~1<qv<Ozv;Aa3w6_)EKXuNMg<;K!pTp0kqS>rJB+(`uXcIuouq4;Isux-?T^lCwYg1l%oTMPV-zoX6|*Pwc4ZsbAjxS9J$irjHEsfoX9^X<
Pu)0-Qf-ilFEZ_F&?!=yuaPVPkOlGKW^FJs3Mk^_h|rT!&xPFwjV!BF)dyE|-teDyUo1Y0m=BrfXSw+eu88;5u3%!a{R~t$w8*oy8v+YsoBD6HIupu7PoJ2gw2w<^aGH*9W10d1^To=)qvYM^-hVxAezjXjp1Og3
Cof8MFWnE6JDi}S^0Fk5O}O#5(d>zd{78-e>abyXP~@(?P4_trmzI5`zac*AH`P~(x|_S>9%n0*+^nuqI2W6|SheS)tLM(As>Ro7%-Mr(?T?=wXtdNWb$U3u(s%KCb=dU5J{9RD^GLnr9m1LJ<AnClxPOZ)yQ|*{
EXv%j05;pJ%M6ZnlRl^48pmnVfS23Q8_hEnCPP}Lt|iaRdTjR3oY<>c(K`8wdv>AdVybVheB^}Ykw~R1D@bVGdHC(5JM{;q;7aGd&+VUj``AxSC1WtiG{@STbWSfp&&DX{+S*e;)rA?C7Z+Tkef?BAt(;%H+vs?(
wy0oFa@8u0LN2;yv&O)NYQ$&*QMc#E3HJ-0RExQ`*g<!*t<P1Jo@2NMu64C9iKa{}@Jhcv_alDMQXwHPI3PBwh&69FqOpPgAxcx1c_cDAe!(y0nO2xt3*qvJMcHLFl6=SLMswG>vYVNgV6r#}y<GsztnV0Xt81-K
ug&V|6Ib__LYp&6bMnzO<jmUqJaR=vQEj{I53DV_uMgPA`~>TRROjYWarJHGUHC#|Q*li*xsO$oo?h7A+n2>@P05E9)HOGB{QX&3&jYn5R@W5qBVZ6>E;#Q;%IBhdDwZp)X)n#A=Q1-9tYlg-9xVgaru?9GfD4MN
t7)L>^nuJwNOmc)zvg4VG_0?pth%WzyEOB?q#9oqm-eQ&Jik1z3SUJ;CPE5jf4bZIOFJ7Y2(?0X9kI5e>tkchpTU}}1ZeS%EOZ|&QVQ;;N`<82-X==wtEPh9#&@9dOco4;NX{z#!D{R8LzaNa-vy{D3LQ(qHAB0K
TY5?dN*apG>)@#VPFe?<k8bM&!dO5dAy?RsrwvpWHo)pTdYRqvBs80cM^T|&ka7aHQi`H|NAy7I`YSN7%mK8JT;JGN+DT2OkXgtsMDIXrCYG4eCunb!bf*`hnN&P3xsgCYl?W;cAVyCIn?PdYX<#ad)`IK}ZR-dx
r7?-@{#q!M*@0q!Fg+kRkRWUq^d)tmK{%F(fhnlqk$SKL<nG^vMP1PH?ndY@JR3(x<B`nD>gx2eO!_zCAgd@RE4TAcPad$dAJM~LFeC(6JqP`^><giS-vHvm5heWQ(u~fx6$Bgvg~L{{2!puFoU#EF0}&>r79&eb
NvOO!0xX?F0C!O(lnyqFgUM!AlIXnd&PH@y=a1Y>cD$$tPU5if;Oys;Iy|PKtUE`@E=Ob1yQqY^j%q4wu=)?OrnOY^tG}bRJG{CCg+sJvBN!P-20gB_wj`U61k&)p+y*X3!syDXXlf;PqXxSEAdrHxyw_yn-|X*@
hYZ=zZyaoQIZIU5R!S)NS=)z7tk3A7B9aQKOG~pVGO0*xIkY`Hqk`T&cm&c6>}3J*^bUSeb$11u#wx7=(}=J#TFsB_@?tzv$Y>j^sIG2Aa(^R>dahLqx-k9uG?e5-0lKmypWZ|3BmHgv`W`aC?=4Nn)c%SjBa3=7
3J}0f0-+KvY(o;tdx-<YTiq!|H5pm7_fRaI!xz$es)S4&=}#Z;M}E&;&>#l>6UNOc!u1zb|EMmeS9i1!2II2xzEb-8Fsb1%P-!uV_CB>5!{G}=@PxmFJWOF}cRr;mp%&hbYx#;r^ps&CU_7{+(ou;5NjkXsgsLtn
6gyCw3M~5EUz%NBSxTnWRHght7FCKmk}Cd>ja~F2uC2S1Ux^iQ1YaRyA_kg|EP^r6xRUIe+Whpv)LIs$wz90Iu!lX6*Y&5S;8i$1wWnW#2GKdhevqUHE8&ZZ5!GE#8u@(}kWIqXK6{KGXkv)OaC~GE8dF8YbS0Oj
mw@^SC}4Fdnpj!^=2r2!1Q1y&=&P;(72?ZSb&NJ_S!vyunv9B$YJ>=a{UwI6h^RZ212}3H7X>D?rNR=sdU{B30T0a|6fg;F83L6hA(Ybi<%1P9_4!%lb)ESin5d6zK^U~AySTJIw-<zh{=h>!YUm{?R0x&Mgm*;{
cqo4B0HwDTA;fi&K{PB!%HRrkI6f_!Q^pnbfeScn=7T)W^P1l3f&>t?zp5gq^9!&T*i&6!pG2#H{SZ|*_R`sqvg!sHEgeW<;vj7ao!3G6Tn01kE0iSwW2C>+pa@|OoymstxfO%h!FOZ|Rm3Zmk$9pmejlGrVv8A2
P&!#6WdZ4IL@F48O+&+5@{)-8sEW$UgeoME2on$X@G&Gh8=8P3p!rlDBNaiyQ?bkr1oaaYJb(e=IZ`$Xg+>BVyb?w+f<r;@DWm~D4UFgEg@c@qICMu}A*1SR4FwqnWJK0h;08pHd}fLOSzZWB<JEqTtwoe@$`Mq!
1Vm;4i98nNK9|`h=p<0Epe_=%zlhY1kBsAXGrtBN6^R(>Y!*_~+fC<G^Z0nSs2d1JQ)&bvaTn!gM^AZ4Wls43kW*IKSC$tUo!69Bnw=I$%r8KoMT1qTnY|b(whZ(#dyq)OwnG?LIGW!l!eN<Z3`QP7LdU}(6jagw
!<Eq}5~)Z4#uCYJ77oN<4%7`mm_JfT;0i`1uD_d*hXd7B`~r*0gbl^jrGt_$k1{hFUO|!t$hTs8LJ=BWBO>*2n7w2wp}#AJfapYhqY#ood_sFRvx_a}axoAhYmiNmGSOlhox;P&IAS4N0Ee*%d<g@Fr--Q?Y!HdX
7xf^rV##za`$JVj?vI-sB%@7QUV#fO$>&MR;f$Q_wi?VsHlB^_qA~l6$!)y?Dl~PlAKivV;Mv3;ZYqc>5)3lBi7XNahUKyUkDrfbF)R23Vm6D5;gUN<Yz`dHLcnu>wG&`W4(^YbhpqZ9px1PB6N?h6*{BW-L{by|
t(YpHR{`6AP_&3Dil>o~U(h`g;^Us)S~gcC<qmd>g`#peh{nYe*hDFgCua6{aoJpEdJVA<n#$<n!rl*v`C>SU&l9mlWmG1-2Q0-Ag$!9c7|*1#c{~Z80p-#7Og4+kV|5a_Tmc&ifg<bDV7z|35X9}TLbMamk%H2S
N&*Ki5ko5TO0m^l?Kp8h6H7pd1z;`?_p=?>PKELdaGX>eZ!oL?!XgtpME`H3eU%c5ur-=q2@`NSa7DdD3W<wHAt-b@QYN7Z2!k{dmqo_5!=O|O9^8c!7c+V)$as-Z1VM-?0%4q#&yjLD0wGmQq0uA)j1&kFNh+cd
TquLaruRx<aLyo<&Y-jS9OuAxJRv`2AXhBpGRlR>ie6y;bI5=+KBb3QLizy%<7x{qWd%Rk^c-n5L`3a{LaPg^dU_~5%)UW30m?3}Aao8g`6Sl=auFd#0y=UK%47+!6igkG#*tygo!I|LClpAzFp-o3rAiq>5sW#=
gT(a18B{_C_ZJBB3q%q=7a_n>Nrx2C!GJe$^YR5fSa=Z^#lQ-v7&aL>$VZa}16xo6Jd!S?)C@AeOVODyi4ez^)baE4JF!dwf{PohC}>Fq4suv1;!R2wunZ+_k-`U32I<f=F@}flhlr0yqWh>U9tBH8lL%nAlvP&2
phNJu|BaM_p`&VOLIea^MfhLG;0i9Wga~2Ls6;-yjKXH{DSc3u7{bS~SPWt}5!2I=kEgR!n@C**JcZcSMx+Y_-}VAoVw#vJl<-T)2y{$&1+|w?uc1+E;Qw0^$`%M@|4&%jDdI{I#Z)e+yQr@UEX0uMuwHr&thOIk
)Jx)uVV^~!+P<2s_MS>Hza|ly3ds(Bk1gPK@EHSwZYG0|!uApgV!jMUjP1wJc_Lwkgi4}uI-t}dI<Ie#&c?6@dL=k9;r~}dqjw@vJ>tPsHWtb38(=_4Y-$z_DTv|15~-a2x=skcnv2A6YKbf{5`z4~l1L<+S0HK)
8p`O&NbQxBaj}g0GD2!oU0z8owu176gu;;EhzfQew?_=6)L^NsV$SPcd{+rmz(!{>IYnYBi^YCT8-TMBa5SV3fhE#;1aJ=?Q3An`fjGWw5cfa*neaCpHe4!T4^oNLJ_esi5#8Wr)o{2)A{qsi0VmQ#R4}){f++gM
q|@ICX#>nWQGVIqS{N>kS5i?>k@gi?gDWZO!(k)?tsEMt2a|{IM3<vEO`RkbhAgBqWnCN`OZ=D6(hnM7wbRf79G$?&1BqgMKaMVdLAn~)kpDp<>_^oMaF9YaFp)v(D#KG`TqLibL8H*x@qIZ(FT(k`HJ$YTPrIA=
!s2RVPOY@JDl#2|VH5l45(<r7O%}v{{y*2>C@Hy}IzXX!iI@;cI}h5^$!yK|RSt*IGr(Xft#?2wE$I`91UL?dg#?O_0xD9#q;P1l*}b_v6v3bfPN`#w2dSmS`RI~-as|A;nq5(yUKv>?1A5_D`K8FJI8bqJHxSAp
5Jg=2{Z<aWpq5ubU_!xYG=*9OLx{Q6X)p@47hBrYi^c`jyi3LMS|wB_0y{8}j3nZKL^zm^A-50kdW0AlrUOmj(YdJNpZq*3Ymh_XlfMH~%LcxbwhP6rU{-(KAPgxYGKK$NCKj<NX?zNf#6%YiW&@$%f?hI-AYi3a
@g(#hri2auO_GYZl0jM}P(+Y4vi_766hkUbw#316n%I=W{C2pcyX;F&ZFNp=&;RH{F-tLUR>7A6mWU{3Au{`acabnf!g3g+y97fK#u6BvB!;Am*2`lTMS?}V?kYN;iR2Tx^ez^U%<G`Bd&=98WHRj0k7gk22bl?{
kO~;E{v1+e4X=w+)z2wIr?nx`UGQ81oHRfiATVJxmXs~{gqDiPTr!JEBO*yOF%3dv{*MX_i$X3Tw|8`w^>Dj;#C!-{(gQ;<3I<^4`{<i>)g_H@Bu$_;F+Q|cimD>iS9kUIQe{=pOH4>-NgbIhV(_RibTsTIwH?lo
(LrQ>KcXF*^#32kg1KEpK|3%TolnB@I`aD=#bxDHm6c*_d%vtyCjQO_qwuwZ2|sIVyC7w#lX+|bMNEUYp$Kp`>Y0>{6_LOK4i^gRDTfKf5FtK?!xeKlbOaDBA`Id|bY`oNUo2!paeN`1kyKk!UREf<3HbkaJsArA
4G9~NwD;#q)A~8R`E{h!vM4r)SzSY{s;rQ<_0<<6^9lz*5_C0{f?@O%`9P|;8V=>q$P~N~iG=fsA_^Qq7S@aSZ(_uK2r`E)CIN+A|JNWm8TUUpyUL|Fp%{tl6%(W!1`8z-Q{XfhmB)v%C|ph%SVaH7q>yRsP7DN&
<g;N|JP}Oi4JPMR!UcU;V0l(D9!4635Xjw8(Dp7cx=)0Hu%%Q|4Vd3CfW!9VGo`$2I1wvG{$IBF1Bo0uS&HHfPz20k4uK@0^Vkp;g))dHv*1jDh+j!2GJqh02tpB3so9-1gZKd&tdN=6!^DXP+u5R`njc?(ln?$#
v3u-FlBQ{T7r;B<4G`dp;D#VbfC~ZyhU9?VGn~c@r>0s}*K~D>%&M%^6&WH!$BCnlYi;Ic=I%#?Jg&8y)>>=jmqG8fZ_K{````C@4Dk1#*CoX3wb@nCVvZ|lFDaakwbDw#3$HdSg~3r}yW_>=*y5IZ*4036v&nb1
o8fjf!QyvL&9Fa2u@dmgPM7Z4ii~??`ZtHZ&hr;eiwIYlZB!M*&)`sI9d*<E{(MSzI!LwpNDldPR|Cj(FBG&6d~PBCZC`j)e<N|z4f6Z(ux)wrmy=n#Nf?O9pHp*o?jB$@Boc5=8IxUy3^t?ON(?VZ7PEwPsyS+H
jP}qi$cJ?}V>!7#ymWRdM-!}L>IUJa;H$3q#+=*8%@1keq?nq@zTNMhh%InXYqqa1>yfmxVq|&7Gp0HwrqK$U_EP|7l+ZDSccbmM@BNG%4A!CG_W1gS`lzTzWtz#Fm7lh^#_z67K2D{C;oH;D=ZrMbDLh)ZdNZ%S
KRGe9GT3LZKXtw!wLaflmYTjeR8N-iVkK<E#I2i5Ct?G8PhMGx=`Jw(Rc*$sX-~xB$i-b==aVHH0qcX0Ncc<@=WRuF8C-Ru<tJ?D+K1&JqgF2M#&IVb({Xs1%{HSB0C|GXAYt?5?Ok3a8g5r++y|=lb@}pSbPTb*
F}fnQOPba1R%bkU1Z?akteECG0R_BFF&QLi>DJI0yRUSm<wkkAi%-CN^!{z{naG6ZO~_@OBE(jhtA-FrJ(IIPwVOt8UtRrSx9*;rh0Z0oyw<M%vD=VGO{2z+i6y<A$ONqs^xE+G2&1teZirAyyMCZ>@Z(=>n4Q>=
6vWxL6hYcvt2xHmLO6qqXN|5#ikPk9U2dqOmHMnWz0sTYu5!N8`=5!k-f|I73%j1DE;rO>jEiG)qi<23t|Tbt;Y5ai5Q*4e>~AJWpd0EQa~oHaENXabGJoVoN8e?=uHD=&{umDkd<3+?(@k~<G1Jv|(e7h5eJgkR
#v4=O2hYM-M<IBeXscl;9Od!JR2t4#3_V>g<PmK-l5e<yyXa(xnqkppZYCdW4MBP8mGofeO}G6$>$F0Sz7W>ZoLAV*MYNlVSsD9B!&9y$#^?qfLaqB-_+5qnHoV;Vix0{pomJdev1nl$;VH)C0=KotlZ~P6@&3X}
H^=hBHA^yH=VS0o;G)3XcjHeyH^Y}6fhq(9MZ6tQgki}`S7E<LxN7^EM6Jium`OL--1Z&ITFM_@{0QV*P3<kj%EuS9wVZT(=K9SEU#Y|xubZt-SP_*aE;N|A;F<N9)KuNxEdbNtQHEw>p50P>JYiBgxag8!WB>kH
_E0ml26F3dsZp*UP85#5t_1ZU(6~*Y8Cl|&4{~I-v=2cYT^c)baNVY4_kE=hM@nD2uD(I$FV_5n>pPjPnJ@j#ep?uau4R~9!=BnSww|_$ukR-u#n7s)cy^?AVRH36fqjOW&JTPVN4Dh=`ch?#j;k!-X4!&bOLKAE
3PYN6mHVqc*mPfWJ-&vH0scW9*`(49sGU*TN;WPcBxU?yib~EcsZTeY$%LW2^AhL6HyBUw9AV3CRGGY=apiI}2+yt@1>K?&Ag>JV<5m{f(Ea55vR1Yp9CbDOadtnRg=4N=Z$f}tQTH*sdiAbV)w!!_howjNlQE^P
o(uOp#f~2Q-#cH`2*P?H*y@<_Y3)>Zx71e+M&g!Z{`lzA$9Jw$S)1yvySu+Wfam*^5ffcBJM;e>OeD_<=hk{67=L3{b%F`S=P$KZl%Gsp?XxLO)>K<%xA$j5VX3pL%H-E;t<>uNiw=?40b-<%4p7$pxg2h`i|Gkz
JgJmtin%(ggF^LW!gR-r?boQI9MiEQ*03>mZ$)zTDbv9Yy*)B{OXS7svg+1pP2+98tvZwY_)I&b7G^I;1(lXo>iTJIxmXv$%?|p%#+!dv7#MQr=>_3!l1J`)lo-3~ZKetwv-*Kp>YFwz(=A$DN%oGgl;t;7RJG8h
qEvlCA!q@`N@l`C@<!8FYg}BUV%^XAxWO&uYx;|OsXpGUikDN$lcnKMiZ8kzuQA(2pjp$y(xp5-XKn4Zv7E1#VX)k9zR9&W+YAVYp0>QUmSi2lXK1Q8prcN;u{J#!f1K3?f)_n!hns0CCajBHakjJ7ct-Ay^nH-8
XiGSz^~DYft=;%sl|x0ISk}3)Kls^uF?ndL=e~Pb`NStFDiA%N(zkQLRSZ$kJRM(q5FMe!c_J}N!fZOg^ykSR-n`{&<FTRWJMFr(CB~d9TlPGSY<6P8%|0|F)j(uv)yW6u>mfFIOABo4`Ym}NlvTj;m8En>zp>Lf
-c>|g8m$lAV{jF5J&ih5C3@_**D`JfN)XaiuFQDo1@`kpJTIt9l6bsfd_U`X!EV-BXwP9R>&=-|q;>sf9r<G=@N}J3wZs}XF0)d%7P%HKw}Pcev75>0n|<&?@3eTU8>5^|olt1xtpY}06MP~&Z<n?fZxP8N@$K;j
{WwCFP*1^UM&KSndOnXZLJH*7Q9I^wX({o=`-aoeG?XNx>W6i#q$&FKnA>V;s4vnH&Z{re-zwXmgJ-5;etfShvnZX>5px{y61MhGR}GUTHNyn<C!ga{GR>C9lMG!H6%NZ%%gRRP!EyP>jam??rdh5iGSeg+S2QRx
lWs2%YS)o#S~qt$qRO%~bv!#YNF!itbg1i-$h=(`UgWT|najtLT|YJndUucFRBf}ZhD(9t8t>HBfV_=9r7_`SIJvd1CIR&ZUw~1rR&S2~^$cHKjm~EJl3ptOcax!oStun5!orU;+6g*d+zw*0;q>rtKQOyGG~;O2
yxmfoLM&&~-lX`hzO>t|3w?MXg^*)~drHQ5W5TYqCBfK>&=o1WC~zh<RmW?LTd3oXW7R-v?&(;V)D=}3?Md5XKcEJr{-hn|C)ukhf$_vjk{USgy7qXRcyMJ_2!M5nqV%ygvZWtp`%p9XKZOar?z_L^Q0Re+E&uCq
*85F=dVgqr4&QMpla1%*5+_2}Z>yO#`G2{yC0k&r5hs)u$imj`;%IdS%;n)E&uIq)7`y1B{6=<v*^wq~$>sU!hFN*_CO!MDIbK(*!e`~8RPpbD4KcYfvOD@)ZaeO5=gn1u+Qy3-J5{c^`QTf*zZKh1*LZ<)t#}j*
^B*<p`;n$<dom|IE12&FSTs?|i8OJxK<8xM*&fSy=L+O!yF)tpi5BKj{o$Nmkved7<=`C4uDxxvkPL<Vx5Lh~PIC9u;=+l*`PLE&kSmUB@$<odJT5ZC*U@;Qad@Y|K;r3$A?c1An)AT8LRSpR3fr~C2>ys1hP_!J
Z(2i$ED71yAUW+kI`Q#ZE5`qc`Z^W^Xy;!4jh800Hv6v&lx0|V<k7*<9KUFMX<M$zh|seaDC|wqQaKh3?S6?ZL`ekm93Df{_)YKe7K&g>+$|++80R{S*}S^5i_1}~`Kl|8EVHY&O3Cj~v}Eq<yAal!Gwg`DNK$-B
jLkkHslpmsT>-=1^#b)}nZpc}K{fC-t+u&t<42Y_X6M4`r8;aJ0@>@>-L?Xu%ceIg*pUHpkBNO@(LEV<SCv-abkv7D8XioKn4QFnwWOUuf4B06)=sJKF|ZS>u{I4(6OWt7q<bjL`3FVb$@NvV#QXItY-#4j>bdbA
?Y?}q<!aSlW`a`})L@|()oa%(IG@&t6X5e#iu}%C@Zf%?O?Y7pUeJic2+5@ySg+q5mNYSpJB&pZ+%)!Zq!#O?e+GTu-G5e@{!%m#I1%ch?f98paa~5BbW6{&e6-8AqHu^iz#WmaKGXskbDPSyi2`**!nC6deCaC`
RQKw|IW5rIZyr8fSKuJF<r0KpopZh`4%q+j*#6h=-l08M@uvh{=-q$WfXlrHG>2Fvz;PVXud+2CNx>}SJdyU6Zjyz#{!cIcUPR+(PlsBA^y;dpT8aa;uVyAgeEtFMv@6B!HTCN5TFE7r_lU;|Fl45^m1}$B?dA|c
?|PHVEl_*bQpm+|w|6L1^brgIxi-BpeU0MUJ7)Mfm9R<q+E9JV^H0DlsNW+lpo_=ZP}%5QTk5u;*_oO9mU@$H$J7WKPR3`0F$0-C(rsO|dsF|@bgJ!Ql0vSGZ+7|!U&gYR(Xg4pgZAp?Bl`Jf)43d*1zP!!kTU)O
zUB&N)Z*%r|Lmk{RPsA)#_)w(p~qm#=E|f%5~qU80mE-T%)<ECPoGGlDl}`*8{5^Zwfl)}<IR>QwIc25x|@wAuibRzLd`=pBR>i3mYmr6arveUO}OScRPv_su-$M>U=O#}4TR9z*ATYr)DZ4fwQ6sD4v|-=#0`Tb
MD|Bx4!oFt=rRVTO3NWY+p9Gt>!{YeZbYB^`_E+fyWn3xi?-8We=!@)8)0nl8oL`A+b-D~ZFIt3pHv6E!tHpZt4d?gC;7`4nOKgB{j;G3o>ANay>{)Exgxp4&tEn+b6%C^uoP=<&kkAIf!KPxzaz0_)(Eg(d-2NI
MBkJ8cW-;th_a&GZ$$|-&l~r_<wompow>0`f|%3AFa&-W0L>Q#s|<?q!_P8DDH4Q93I6m`{&w)LxZAx^r1epKN%$kfB!9`%oMcEJ-{0)U2YizE^1KP7lHFrWpT8CHr24c8+fOrS)*{!c%V%Vh8mpYglVElhqlQ+)
8{1a%m;XlW3;(?A5tpxSkvB(O@mE*VR7B^6W+lLk5?rdF_^P?FoVPsw%stNH2pv9N?!CF;-coA@2j(+m!B8;>-Eye>w{rnwHU<&5RTtl?KVRWq>VA4qP3$?bYo$ezuFkJ@{?`|fYGo@mm~B0upRWVlhQJ@+uP)(c
jGDs2(+^a@-xkptwJO!LF@3e+R_b(m+*uF()4T<D#iLUcK)}Tb9R9VwFHeK9v%|V!=ZjTbGs8P>7PlwRteF(=2j@tC*lBi5q~{M+_Zro1`;9AB=^~R#pAt4mlZ5-9s?e`%6xNM2-MfdbAtf)|&rtfM0q{urq~1r)
0C;*uTR?Xp4T^+gudo|_HQj#jHa9m-S;jgfY4mb#g$28|VlP|3tKI<&p))c1$WWhq_RqrCHTI$Luv;e~S=(LfY;ytDO0-&C$>z7Zd800RJ79ZW9i!kV^WS~{n#@uyT1v_$3KU%>_k8|i4h&-~^4UEz)mNV<y^{8D
poBY{0?f5TiOiA?vqp_`jpG4Vzj+0pPc%1V0aBa)d<5X6PjNkLL&X7%!klYsUT^u_0ul#{w~W1;`O|n)+^$Fu<=4dSg<fL);R9Z50D6M~N~<ZdZ6foOPp<pta`5puOtjl1iJWAM=BEAa`_6yK>$T$1^zE)eufhu{
aOdtq#gtnPDfvp@U2g6EG>HB}2YRG}+cohljk5hA?TEcT^Rmncy}x<Ivo_$5oO-(n{9B4Tx_~NPerx2{>ItWO0neOQ#qrFAOaM02zMpJ3qQX^wf?u~{-)e6tX%~BePNL_&w8+0bF7Xmx%;9*aGk8&xl%6j}imEyM
9DvkZXJblVEUjhN;L7gnX%m8T{iS_CW+s6tfkoxK27fIfyJ=^%Elt>|Y0R}PkL%1ULHZMh*O8$fdsFbBUcCq7!C;uzV&zkJ9=z|Yl19%r>+6D-Zntj4Nhv=z41q^tPm**w91{GwsH}IrtG3p82-{_!SEeg3k7@}{
?m#H$W6AbPep34O-cr^Z<D9o+^I%Au-f4fXl%?wyRAhVP&ux9BwnyttbTx9dq(?C70?dMyYq&#}ql@sK<akrA1cKgU(~Gq_L<dh^!;k;+Xe6r6z@V-9+2j35IjdIIXO1?FOrE{WdCm6)Hc&&7s~O&C)mF+AYiF`T
IT_ZF)AcUSW;UCr7PiRMeJh$rhAQ=fw~U&$@SRQPA?-x_)QFvBxY#C^Z$)X6j1-Sz#|A&v15Ar()!jyZz+4}}&rYA`Kb_wjn>-GTf<tv=<cMzi%bo=@*k-qCRNz&pUfJmC0$OOu&=Cd}IpT~^+xvz&hBwH&PheAO
w0mDz#~qt~0cuVZM4Q)nXn20&2G9)l+2rs-v|~6*8Z0#~3lsg&IothKiZV*idECg;VU)ho$mt}zE>xY_)DUa)nb_$|{my%{JP377^C=td48bv(%p<gbCa3(hAyGs%z<gn~wK(s=bivQw>UZA9VPA<AFdyPP42t(d
Vo1<?D|lyaL?dGbFFIVm{odNHQztYPBa3m?)7Oi<Q_v!DwCziC-%-_NkmsJ)uaC|nqmSHRL+;OzRY_Oicu+$yIP54NFChHWvj`pa*14l7pluqH!MsS<C%C)f*35Qw*MT9qsnF?so{mF06}*D&WE%xugsf_ZqbTsV
p3P-9iej*;Uo1&C>mdXW`Puv35mHwKj)*ebjfbMoTJzckX~)$%k*(umQz1w2=R0-%tBM=JLy^7S?YWH77Vyi>4WafFEfZ#Gsn-=2gMQ<K97#(0Fk{k@AhJ#nvQm==CysNt_z4l)xrK8KXUu0=q&bNe;1g*bpL|Y!
<?JM1q9zbBu1o{LUyJ?`rwBzYgW@m|D@b5M_rT!EfK6*R?he~ViJ}s@<ISkFZ=3P%^}j~4SxSVyW%TOkirZ@fon?PiLl2QXYkN~?BX`IpF1K3$)Eb4^LE3$um>d3c=a&t^g2P`xW#qocOws25*4O3KOOY)W#{N%H
<cKLf8$A!hd1#3Zv<H*(!Q?*`8Jmfn!zG$#X>wQ3sckOS%DsR9J8urbN<;c4m=K=xO*=bLLU%`@USOpj?MkMVPSnH}^dJ{DXb`Xpz}+{Y2?7*K$-OO}Qi1GZQ-04L97_u`TZ{wX>xMKF<}*6)o`c9Dqt<Bq|Bxp$
!}%7q^DGV5bD;Y??DSTUH@Zmg(*15zX(u)ngf^dSY|nDjm$ubfFC)^~?IP33jMyEu!afd4?RFhm&*fgRv|-qFYWWGZWnMQ7liPw_S7Nawd=@;Vwz{s2?Ab<C<aTs5x%u3j6mENBVtMuT5I^}6>K`T%l`R7IH-D$l
fvjGPRLXIqG)g?tCG>nFMw*wKHR<OWVgd9p&2auwcJLl_PqB5*`}y+HPxe`d!p)q!T!F2U1~j`I_51Kyaw(WmdN&J0GF*h{cdxmZHyPepmX$2TUTo?4BRME13))`$tl^KIVgevzs*=DzXBy%BOZ({@S#>X0jJuwy
SL&X_LxWEPdyd6Ob0+!ImNQU>m9Y1jm0(@Iy6%`IS@f#BD5)5h=7jFu+7Q$=U%#pJuSjuJIHr6DjU^U{U0Il?DtgV?QzOW1*4&4?XXYU(xF^;Au!;Vt&tcr=vz=&igo7L;>uo<^yU6v|cF#C><rX<J%qLI#zUrrD
c8GQLkYCu|&z&X%j)4Ls;}Egv0?Xsj0*wA|x_#OT$f{tPl=#sXs8s2Q(PwYrm{JVgtlu8PA6=M;(irOY|0`6OkNQ8fn^ZaK&YMuY(qh7%3U)KZR=VVOkE)-9w;dC8|Lrr4k1g*eIS5qQCpC31Md3EF8`o!xJ|<c5
b**;xA+6R~V+Ka0e+Vxbi~V2XjVxLR6k4&y@~`;u^H-HY6<GIHfU<6R*i`f3y#@D%Fw(k3mgP2#(~WsO7(B6}*qU)daQF22{57Wq=RL4q=58j;vz2_5IDGE?gCE^$AI9A3rbp2Id5w4n)d3WO>;=#2Mr4il0egEc
OMPKl+2!q0nKLSuR=dxXeMWiDeJ<*(D-m}aWu{Z5-+VOwr59`#-ilOhYk2U;r}aqkcdV*sd0Q}zRGGevQ>wlf*?|!;j!0h%e|PQF(^v41PbU4+vK)Uva5dd~<6_nmq=;u(0DZ>P#kcwtblHOgUJW~$aP%mm>zSd2
r5%3p+g_G=-~dl3Wb<96x4;)C=hgE-3iJd|F0UjBypaSvHx|oXc4vy!RQ-*jf#Njm8rN_cdRu-<z&*a0XJZ1|^=zhbrRGfLk^QMqirv6?)+v?JkFdRA4SN2yks17r?Aa!@QC-_6)_-@delROl(a?IZQ9+k<Z#x+(
^rzX%^K}^Eef#HF!4#G4*q-<9)Bt~s$)S4Dym!{~Tvk+1D)gl;6O8z4wo7QI0EcHR01w9)l%2BTRs9E~aJEF+AEaMZpk;2RgH+jYFv`#fPQG{p_K&Y!J-aH;hpznQlC{?jK4^%!foZJt5{q7Vl)K*Z@*(MK-Kz|Q
Vbp?}OYU(3N<#=A`!4xF4`s!GujGeq4t1@KI(a!Oy{gv(|G3g04Z2R&p^5q6zl6e@U-@sc>lIL2)?h(Uw}iNJA|ch><zn18Vn6Lm$t+;S#E-4@q-pGUxQU!C=YZ%m+XY+NxZ_vj(Ou_tySl0a%}Sg489p}?b<DTm
YX|h2YGO68@GqJOyp<aX*XOV&zk(*L=jMMCPot2DL}$5L^5{&jPNO@T;l`}2y^@ZAuH?3QC1mO`7&N)p&nz{ydd+{X178-zA#gqDc)H4SkIe%?Ol;PF-rY^tX!CSBX6NcX4f&A_6ts`lCfd%_O_+SPwu2lr=HXH|
H|ZMpc6-Kie8RlAE&*Rf&$DP<q$T^f|EC9wyBbYu-Na{wq-_X0Pu5&hLLhZ4v$VyD@@N<BV*5Z80q2m{kQ=?iDd%dBeT9^gdh^Li|MSG)BT6kr-_>6Pi9yhnd*OK-?d-VuE?;L6r<k}IWO(_y#ddl}Q{Co}Inu70
&XCsYL(#cKuD!>p@u(g_n+@wK+}A;~F2j{S`~!e;vz_V$+<9%^>748CAAKlBDfx0*gIkw>U;MLHLk#Y~P^diTcVZOm5`#@w!$e^xhMIqPSC^vLR-HqgUJh=oGQSzz_qw|}_#r5*B0U6^4YR3FsBeD~=y+!-%Y;~G
lB!*<U-o6g3y-BcZ9{j@MwgO&x{R8So@3qKac`5mX#*VgJ^{7YYY}eHVe+c_90~|^Hh@dlxBeLcM)>k>9IKMuS3S^8-_9ZmB4<y!y5cmZItuL;u@8=$g0BZ>(t<fuUuJFhLTE7+>05K2-mgsIdI9{@U~d<N>wp)l
O`7Piz$ILTfU|D<;&fnMkACjhg|+bF07cyH7q6G$dgWwAr@I$2A=FI4ftdw|aQa8i4}n*H62J1mGtTYF6dU63#%Z2^TQ&qjvO90OWn4%f#bEVK@74wN53+r^Y?2A|9T8JuD))&vSh&_Gl-E|Yv8h{oYI1ONH)z8l
RqV{Wjq~o{`C?(QkC%=XuAIk}B0Q)X6~OMIoPEoz-u36ldk<>4V1wT6*UC<V?)`1lm7_kpSuvqT-lJ{Sq_^4Zy;ZftF;(u#unN8DFtKpgWM2U5+H>%HdYbJkww8j+XbLvr*5hH6Xp^<TJx!|B`tS!App+M3>xKCS
rM;^tQh+^c_a52q-EEwryqAEkZ|rDI+6-oilAhGd(b+MWTS@cc>~s5Udi&Sw;rvsl9{vIW`s2UaB;Fch=b2hIt3>~Y?Jtsx<(1||vJObQd`P}&r9mrZWG7sx+A0RUp~mCizN}qA@$%)*F1Tbv?p8UI*nwKDnH=^|
R5es`Nt-zBX)2$TV&d|24>R;$!7`l2Q-+1IsNhxAFb*g*!YSfCX*s^;+@aqC?avkhgkDt3q<&JfcpOOzl``lzPTGnh{x`;fn>;N^rF7RMvd*7hgKhX9<8`@K82{*BVL#o&s>xz8y`|NJCcMB=Wg!zY!?6925(oao
{Rx5N0jyY7uZMYdm%gaJt(5;|1H75-2y{5~+s<|6LcH4;T(1Ju+s^jajrOPYPjAgqJa|n+e|ws`vptzOfxb(Jz4aoF);SR<44MjyY$wRuT6?wv-`48k$G>-r_6i+^2~hrn<j=XeF_q*WWO2H?vSX37a$1Iurmu|}
T<;!sj)4!o@&Y816X;TxI{&HJSRHc8H!dd!2+UYs!E_?|L?1Vu_EYjuq`#SXT(|rB(yudh{RIvOSi6f~E@zm)hgr-rZ@dxGpTO$qW{DU$P=rUU24zf;Zw*{zzhE#rPm;+T(sHL#u#eP^eNLpOP5K-*?g6EjzFxQd
&l~WIXGIb|4{;?i+teEa#|*;Pk`L{-T!jc)y}CR}e{jDrJ!nLK69IIm=~dd-N-JnmvQBX<!zRh|W(*gqJTlzf_B+2mW#iTXgq}<nX>QYM_<3u6eFY$eKY{ei^ErMLsRVts^1;f^*xl|1h`xTSG(c~34#KY?jKE~~
U}vsM;9Sq!ag3H-wfZ-wjW$}wkBG2Rr%My@!9RAvZeeg{9Jz*-2?pnmG=C|pHEooMC&izrW=ZRoPpSgBl0RfYFhmfW)fpDISvpEnx35+@72x<mUj0rg52?~@$}{bs7WWIF>7W?8OMGp;mA0zaHK-2obommV6yQ!v
$NlZLVR=uC^^_1ZN6_y{bwl$hvRXCU$K|>KU~4qiXYGBdR62<GOZeeEh<EIFozcki*^%aMvGm~Up~xYyA3gW|R`ET4-r`54Gdx_to7#L4PxXi31BKo4dNJW5bx?os#S4#U6b?slfou`BHQv4cpzx1cM>ksYJU#Kb
;rBEA5N~R1<pQO~0)`iMN7e3^m3A|L?_i>kffY?M?0l7zYr~%h5?)pGD9aP6(B1T52zSSVH4W$<^Qs?I*vD|E43|%R*^VMzG&cHr%f&UfXHe0q_c9>+MswW)`?ZC)luz}6GfjEeM$GH08ocHj)r5b4UIMC4PpuYX
;{DC8n^`Ck`@yB})=*b6fT;_0d)H{E&|&fa_3FBwy?sGQ#bhQf%_k)ee)Hl~0-jy5?IdrLZ|-tAVbe74C-z=#@*X<`Rx|_;2CtY?VzmFy&%k1DR|R)M#pX_=^cZVj&S>GT^AZ6&yLa!`zYqMcv=&%;wZ1I%>&@6K
4+UQhdlc$|6D!`fjl@qA`%p^VezAizPdB~4tlm6*bLj7_nvoHxaOU;=Q<ZT#r5cBNvI5k_b@vPK4p#er{dNZONnpv5gv-9+?07S8?7wYMF9&g_{`@7xwBx%}gPGq#AGA7r+knc2FsdA_n<%bque-egeP4qT;HzA<
$!4c>;dmmwINfUQUhlJv7y0yVrmsviVa;h+GP*bT0D;`XRYv?`#oH%#C_R^aKiZC<{HxsS_TRTQ_s6Z8{+CDKsPzSaSOvxT<|Wx3R?gntHfj%6V{m49qqmk#DT>D*wwI5R;c(D%)J88WU0wZEhg{T(M{YlPo#k=7
?Dwyz=W(*C^@SIXLRPh2D1HgbEOgAk|Gm=Kkmh8|U5z1p1!v8SBa@vMPMu*)bX#v5<;|IH$A<^pBp{g-H(}vff7Qp~r)SN2`t|G2J6VI$O5d7(>M_R&x;$axYO#8L2BM!IXLaYtFjHq2+!-w+U4pgTT(On?)DoS|
%B){Bxypwd1(cg1s6V5oRxc*b`dF6QY28laceEa07mN7$j~Csqh^x<Ur(!*?ZnJ&;CF<Gm?rATYz05IlI(>Rs8sA&@Hsxua5yTP3PN}EGPPaQM0v{9pHY0Wr6lc5#>^LHKWChw^!*6Z{*07@H8U&GRyJ7YaS#UnH
E%)mCN@ps4X;{1qZUQZnEv^}?gI3^4r&bSmyEe#N5ugcO*sc4W6*g+8Tc+2$+)nL|z*!LwtrwGiuLvMO`Y6l80+^mPyS;$H8Z^h3Uk($8p(?BzZN%U^9am^`mBeHZ2Cnh5OJv*aJm35PO!@8r*_~M(P(&>~uoPC{
JpN|3q5p!kpZbG~{g47+J!#fJS8y4-tKmj4m;QF3?%OE~l$-@JI;}O0eW(SY?K6Q_)K*O0^^-?D{0&sx^&z<Q9-6`?dD=?nufF@xDoz?Jf&K@80_tJ34n`6qqA&WzO`*PeRQNj~vqp%nItnV?;U~B8F&jHcu+CQ&
B~5YCw&rxffuIsKk;it*c9-d<8Uw9G37(Wed0Vaa5pTZz*__=SZ6Dpi)p57TD=KhBfHr-cZCqpO(1yO&%&GI#I~#(MXV)PItdp&q@k9W`eXv`;)d+eXb7PG%KgoB)z+1LJrw=wd>2Ex7Tdy*InYq6wKK8Hl9t8@u
I^x$VQ1iBnHY|Nr>WlsdD^KdjytANfdT9>2NI<~NfqNN-t{hQEbN;obopc$s)x2K!7HDsu?w)ibd-W2%x?b6rbk9jEVC!w4@hYeN-Vu4SX)n+dSjAh|h7{`~xOadXjr01|kxj1OY)aph!d}~c{AtjsT_eT61^2MB
cnTw&XACd#_tc<Jz3pbu{M9iw?)DgAM3vj?RoAI~i+<N$BQ=C4gP$#4!m(tIspwEP&Lg(hv}P}C*l=4DHUzHOFQnteMbh&6ovh3Nw=n2O#b)pQC6N77?7;oAjv3g%OL*$5fi7WxzM(`n1ThB@{p;5l5V-9y(z<=)
;h~yVi>D(sPfz!xY8F^K9&?8^pU;2umg=Ww=k;qTc7Zr7wA+5uEN(W%#ZYH9XFLpb8^2{2n&t7iD>A$&>8l0G?KtCoP<<bVUabOju3mt#H$}6P(aSd`+^tFwxXWzE-8nq40K1C(+_eEkPi>`{29ZsjXFFa>R4L~!
da);Qxk{n|rptf*7pNYs*5H)YN+CP%i|P5NZj;2iD~N9HPc9eT1=0h&J#$HpwqW89)Q|lfNE>qoPPD~~bnacem2ItamXW<q7l2349Xlp2z-In`a`fhnVI(&KzNL<<{$9EAfKZt~XZyavwz@xmLnK~eU?IEu<DY`t
W{>xicGM{ty|nAK)AQVbH$?Ns<7wp~LtnLj8hj0ZK<ZF4tPu6f%I;Fg3DoLXo#R2Inq(T`wo0U=L(sOjO3f8m9<Nq>J$)Asv}%yrqQMUlQ1v6husEr=I1Y6S`1}*!_$KBgc>Y_13mRbt^tUO=IGiMx)5dHq2th$D
S6aW(`nz){1p5en-=uO|Qlbs574ysbYkX|e;jHqaLhBj+AKr@|Z>*!PvM}UCvw2O`wnpsBLQ%{)$5lN0>PN)W_hOnPDq5yl!a=zw5Z9zHfsnxU*yF)srQwQ;4IeNr{z8gjr%J+FJ#<aH?`sDL`$y#Iqwiwny_xOI
^a?s}eeZ<1=T0Q&r-s6ZTp&eZ3%w_G+cFn459YkIYnovg_`2m8r>d*gOat=>R`vD6pgzm{qy=)wgrMN|?j5*s56NGS@*er&=E`Ztn^S_M#ToLfD+hK-1?>~hSXym_S!br_<KAc+f(~ThC33C#dGgNE`<3uq9?d0<
ZQMX2z;UELCwObzIyJo88XB@z=4#nI_ImtyJ*52x1iWijF5pYCW!7NanakZfd%&41v-{Ch_dTT~T`4#_VcQa;PS>JRoC+S$Aa=<0>n12O@C`uEOhO*8um&KP8@kc!a{ZT^U|e0b3ytRE8`)xyzj1&K(8IR6Z>a!R
wx7vv2YL6V+c&E~l?<H}q^(w|*LHWoU;+f!?&EF;c{8gmU;2&f_@<wL`@lXs39dWaGFfPRd04~;+MnK@7=z@`WIXBtF21Qpcx|rROt(KKWBv)zJmY;&o88LYKVc9&q2-o|R-r!qSh0K5`J<@%P3s1N%uR6Gt1!^f
qqBC>0haQ%`%eD8kF=7|lPu{d1=i>Z7~l1B*gn1#Dm@1xgjKv+Exogc{k@G7$;E{wKECKJG1;2Tia=y2xTgTSdq->xP!o>!l=7xK-I)!f1Ps3VHVA^;%GKg0wcbI%`2^{e`J#YKVfASP{5?&*LW<7Nm@J>-S1X9H
Nyh+@i&71QqQ^g(x4mt@8oYs9zw1pJh8fQ)1^$(Q?!DknnG3&d!*e7w1<t4+hI8GhP|BqJ>GREab~IY17q^QEP311KZpc#eeX~sf+~gH}fm~Z}E;eog5|e6ZXI9+Cu(Y?y6*3AUu|I=)KW~)(Tyo&S6#N<Mtar`w
%>+vZ95(0!i98@-psNMhSou?Z^0BH<9(o^*{F#3{Wl0?*pB{+^;~d24S+%f%$L$Vcq_#H`9^cxmq{m~X?z0;+02p<s4sJSlx!!v|tk&W{>$aK~olk$8#@5``NInq!jj^R<)7S;2&v7v5wZoV1qAKG*K2ZI|^c{lr
3qzPy#Ii7~@Fu=OO^M_pECD>j{2y92{6>Ip_5$*<-s%G-UvUflGo9RdxGC7W0_2Okb?9X#>SRd}r9_Y<dLG+Rj@V&c&s|3EooMIgH>kwDny`bnNvnXrqQ0qA{`42j*iHp)=;MUwU3Y>8^W#_m9{##L8a2TI8&zO$
bPRngs}UJ<iMLs-rUbw6EzjI-sWcBVH|Ps<P$)Ia=NBRS<5KUuy6ZOk7oCq#Rr@!Z>WoHboZn^xcGd2Ggz??)HdDBE^!=(2-}L`WbKDnZ%{jJRhE)i@*O#p0Rh0xhCFws|rOg-8Ph7cm*Cx`WR&12LfA)|u%?o&(
OM#^==Qn4q@lmZUAAkSszU1lk={4(noWn4Y$f@?)&@+!tjVlc+riO0?2WJe3jSQS1AkY$#nE1|YPC$?5XW0K}Dg&)$s!tXi4_6x^QfH>m#zAU{NuC4xW8ExVW)s_)L6Of|{NwmgLNY~r5>UuOeppjvc-D9iZWf;S
_@^@nBy*%^)sWd%J-@^*Rt?|6S&>{?VlUn0sf>EvnsXAjS43=`?h>?{@jl!p63ss>%T7(1Rl;JUfaZusD)9Z)5N^$4QS6WLa_0j2sR>=Jr3<|_BplMrl+1cjh5mtR_bSu&^V-F$^HNUc+}e|L;QetET)u)hxNOXj
goUJzi3-snk&O@f^LbZ`5vj}p5L3G@KYWgk=l!4B+{1+^%sUJwY#3``GG6ynlV8R^)!QIcFO>m&_5*BXT<V058Zx#^60M1P*ea;%%O}-mD2I%OuC}xPr^dUTsg1$cs!LCgPwoc~Hj(&c_3qVRaNHUz_9_Q_ZTIMh
MW$mDygM5>iLFuI(9xT<BjXQ(ZK&Yo*XY<x!q5oJ^-3JlB6lkIE90Mu%e9gc{D#&1SZ7sJHg+hh_4p}{m3mM7v=-b>MtXaXe<hcL&ebOTqO>qnSGGm5X4hK651z8Kq}3%!m<^KI1*{n3uJ<flL{0;1zt<WAb@=uV
58F#~W-Ud<rjk!(f3L@Ss2HHS_*fno!zEn%YC;mw7G?-P(No&9xv(oxsm%PxllA4Q*;e|a2et}#PoYsCeZV~P3AcnBuDq}TOxykIA5ZCCQog@m%vB4kPX)OPzMh$}R@=J?)wdDHx+l)>Es8vQ1j~+h=jGhJ%R9#d
c<}al`w6^@2iaRW69(=T6gAU#=pyA!JBmHb!`M03kw?8P;&o48=$z~5XP=1eyU|6o`F5Zz1uei<Zl=b8%aeakmx~HCA~2ns{`t@MF)OVu?6<-mMQ~xD_ZJeIaMCY(CLzesBIy)JP3XYc@A~+;$QRnptw5acZ>h$m
cPfvHM)Lrn9AaGqOb0>UZ@lFjDrl|s4a#XoZE!6aGADRh7}BDe>_ab}#gbK~WG-E;_U&co)oi2OdkCx}%1SxLZd>QM7Kifk{`)H=Y~IvHaSbngQbsM(&leYrcU|wy*Yp6rIcs;-^C5Mx{L2S@#8mWhZ}`8D1~&uG
GMvM~awfW85PsVTssWJ@qKFqiSRXdh*7}Sfz<svR{qxqz1Uswrf!)+Gm+5%-uBIaWsx?oGR!1Z%tJC!N3W*q3lll0QzKXIf`BoxIKXXFeV0UM`9lc}xr6sWUux5I$h6j6Gr92DkYI{G;1%u0afzp;~H;;sO@i-Ud
d3Q=lac4ic``i#0ZV?Y-Sa)JKam}F}Ejz2?(O-mPMHw)iVB3a%NV}T{5~n9p|218?n75k0?X`Ty=^;Et6@+m)75Tg1Gb`RGMw}@|YB?d}V98!h2%mHKC`^)YB>P1}h1d(4Vm>jZ`C88Z-JG1#oVw*rGK#|pZy6;N
6C{mcd1)a)!OsP}iy*Gu+>|;{bN+T@o2oC$YjgUf{A^imw~p63VnQ0)7jF-YBJ@OI!=4XaQD4}r(2SGJbZHW!<}=yjmx_EzQX=2chbrHh%5z+92pxmD;U$F<M<Xj6V_Mbdeq4cz%ZiDYc3OY0=sidlC0Tb&VSX>!
3hj<fNm_om`7m)&16Vnm%iZpKN48AZILFv)N{Ib7-v|hrO<47CGDNqlSsW8w9(a~pPcj~pwPYR1+Q>|U0}&(`elensq<xeb+hLDZg2t=I0@`muFbp?4I~Id>qYcnF`&COrn>m~=PI&A_HPrXIy5oD|C?Yjdl_Hfu
HH(!d%Th(hUs&vxELRF8=hj<3p}A`y<d#K`)n<3a0owF(N8;rz3SUT$d{uxr7t|WtohW5lLLY!euVlVwI}>Zvw{zeyAE$a}8-c)Aia&3U{&2}yT@YU5LhLTF4dfu)!q_nOTvmj<f{S3vFr2a!X>aws!92TJbX-62
Ebh@nPbyRHAlZ&G>5e&t(ASFGzc4vMR6Ej=r(>D>_ukG<j&pMCdbmQ1ts%D@9~M)@IH3>qKMT~HJG`ZED5rp2!XYtPv1N5Ly(yw906b6s*n%`naM>opz-z10VA;QKP?x^-C8@DYB{tjD!h}TKgCR)k7IY>pIcts8
p0hwxmSUeACVW^W0@DzB0w{?Pa=IA^<b0SWYwfpH-UwmdH9}lR-L=L=E6p3@<VUVnK4JcNIu$3-rw{jupb8$$67ybH|KNQ$Sr>D9ovAFgrT90Y@z@e*ce|yf`{2|6H?>w9m1{@i3}2GQjn$V&I)?tSw|Fx9`gbL}
fVNaDdHbB&c2?t;1(j(rg08P70gED2X}7sTxU*V}7{s)E;Nvw8tN6sDP1i5tWMU{fl?PGoxMR;ZL!S9QLwrXU)vtHObUuR%oXiX(FPSiuiG@ShSF<_a{A#(@VTJ0FOfHEZpic^m%A>a2+F+dbS==>o2cw}6bABz$
gFQ>Xd1=)q%IW<5+W%xoqrsbx=QauZ-Tw!wSB~zMErXtXx{0~U#1-zZO`@2QZac|@oU?6;37|s{#8DWs=;GdFeKK6llvndb{H76BKJhF9_M5HFRzYvbU8RzBwufCifWazMGpEc&8@bGDQ&qrD9;{?@ecNPROT9Pb
fiZZCGVJD)FFW;jW1a`ZcTTVhc(lADDK8oQ&uOA2nav7Rr+dhKC)*`4eh_qUt&GUpm$KcOwm5@d(ZVN)_=B&lB%_%NneV3v=GgO8JXR$&YUHz>{B#=3KXo=VwS!y8^)pbcg6;m@T-Lgztf`29QA8|zx*Xj2ton)H
Z_6F^psE|&>Kalq<gV#uZNT@G(dkx77fl{&tliGb1&Xov<AQ;S_|d9*Ra7R2ix?x&Zth(cY409bQ|Rahm{B9nz}^jI>D_v~GNg1<N%#9mhdvrFn;E-V1WOfrlIN_1b6d&j0q{{55Q8y-`mL=N<d=?{he2WmW)g(i
-b&{WV+~WbH3KxI&E_F^J`EK41|NLZ-m(KNIcB1HxA)2J%yz&{B#B@BWaImNV0f2A;ec%tD|ihG_E$@3e2Q=Ho1?c_Qf`5!Ve~fK%~&A!`Cw}z_ha@Tbe8{OKKD~D&iT{R$wc#P!K7oc5|SI&5jw|rapf$&`4}yC
ZkQjK6J)3JX-~Z8rdzTiDx$O-4Clplj;|%T)eykzxyib<MtR9KmWSC(!_5lznN<i*?wc3nw@9!h3o{XoP-Sp*&=fG#Fj<j>{x2J?ZS9Br-NpTp(5gMGEKuelmxNYCp`YX~(x*02ABz<@y=Jyu&6%&(#c=&j5BOZ%
X&m#8>h=dq-N!q^eaksM+CHl6C&D2}wa<#pUXz@%88g!R*TOyE^;0#)0cz8KM|>!-c{<KfTX3^*8<ULgI@*5F(NJR(c$k>93>3I-jJlQCEk3b=fy;{T0gPr9Z>X*Qyy`XueSEL0><W<cDt=jb^@5WZbD{M`ti)C*
dP^9m(1;f2(Kgmk^UYGfPbO+>yEcR@%cH%dVmOz-1ac{)6Gmh_os7JAMWN%Kj0<Da)z(<3|96+t&#l|;SNmnTLp2tNGm>`hN@mtazemd-+gEhfuXc4r)sGRNSiwr~abWsTdS3w)uD~csqQXJ%@YY~vPTCC>J0Yti
=jq!CXT=&#n4|Fa^F?=ky$p6v#Lbt+a?>MXNOO5<udRgS7k^f}@1$Ip78&a)oQ@^@w71f${+6bm>|j9Y_dmPTmgsk`nUTq#)Ewt%hDp-;c;zF#AIA693KD|vYv4zy@4URdM4NQ)tm~l_fj<<M`c9FE^KEAgCQ(SO
Zy)jNOaGazAHZ971MvT+;Ju!lIPkaMzv1_u_ZMt0Fu>%*Byz?912)D149;<#*7mNmcOAjNzyu~I&1jV41ZJ2S<($=OsnzP7gQV75b#BhZsXABgqrH_>9lqgtK2Mdp)BnnHqsvzRWDrY~MV1n6B@vGWw${Mke0Gej
VUb$^S4hT1HlGLlIfV>V%%$n^!tAIs;_{2Sip?@FqgE~iyBscW$?kmQQI;$o&PFHrvUB#$(B{r!%r<HO9ESK%eF(Mbd;*Gaz$1Nuk$|dLLW_=+Lb=1=xMN8=`e;ech|yvtzxsNrETgm30#f7|po)o=oVScX`4CG)
!rq0u(3D|e;#Y?p`DqQx1yX1|bSaLU19F%gV$`mmS+(f7rAh0<$=Tc6*y_^w?c4V!<k*HVN&4AslN%R8ACz#?8wY8HO?bohv4@F`e5evhW;SjUj;KKg=EqC?Qe_&suM3d(y(PX>4+yq$Q2+MBZFt5}MCb1!85zbB
F+WU8ruo6drY)w65HU8Mo~FD|lAoV)E#z-&i{ATHt5C>9F~76s9N+#@aJp&}+gaVCc|4_rxlA?#Mwz8>y2ywit=UQ03=Y<~CI&%aY{+OB`qu9-FN^*<Jql)HAZb7s69zLLhPRg7`M6l+^&9N`uUdmh{4`-6vJ@zh
DqG8$T#jERloE^agy_*@k76#<hFd1kT;f5R$r^LCR9RtHf-+D-$*SU^H=}a}zm(G25}TTbv${F|h%J%z6EI@U6d$@L)-20>WCD)}6a<Z=i#vLOOO%0ZER^_VHb}aDLEUgNYQ=Mrkmyd=1eCCSN|5jIIxwmOoH{V;
xBXHL`s0#92|^*431$XufSmy5$dm*cu~3acBalqTEiij;bH1iA`5yWMe^~N?cp34=EzY58(Qcne$eTXn=5GOV<x1Xef&>bcrwd#*&lU7JR-|;HGAtnkNd?&zlgPt0vW$c|(1#=c;s{XVMUr}lOKWmw9+^L19QE06
vs8$XgW)o6M#6FcuLLSpQcx(2Aw^#*EmWY2WJ41RPQ|`Dl`Kt%<sA{Iacl`EDza2%=RJ16ca7Wtf3r&dX~e{82A%0FMJE;dr)(igWQ`BAZWn1?tSi1yR^)QR2eM_F7Y*hD<IK*J5$gxgGL8%Urc`6)p#q_YVv49N
LK#7jDT-e&SC`zrW!hrZF3nkt#at@4np5y?Uh<7lt_LaYquE<F*#CXf`$xT+RriktKfWB!B@}Ii0H(h}e#s!;CZay6f`XQJMerY^!4x0z8{N}xYdOXkbA_1=Q6?Ww?S$nRB!%d#uF9izHTBB^j)vq#T8@q_nT^|D
?quA$l3_<<1*eltX(F6*mqb@B0mKNt$}%D`lki!hX}1^$N>+|S!v-);Nhxln1kpx`Ca5@V*)TmC)hxKiOB%!-k!X$}6MxLOo$=X`g%V=$JGU!Vz3Day?KoyK<UFIXN5~4rGN3gRs3_u&6kor`(^bevNU|Wp1Wv<t
TY7Ub?u*h}aVZVkZdw+YWK<FhP=S*}^{5`8O@6R6U8gW!v1BV{8BQpqCY%+BWSwS{5oX8+5+I(?k3fZwVCziIl=^)Ujd7whs~ww2<CdV77Qa}ro8zl%i%C}yo6|1A54Q+IFjIglJPZd+i>U%MT`C1IE?CA%nGtC8
QL&6C<YK&N^${QVHIV`|f-G4ePdbQtZSKMnQiqO+KZZwvk`6-hSy-vWy;QU&32c?%;d^BhlJ^eg7GY3_1)#WJAa^Vv1BR(U5nl<c1>FTSwUd)pmR+$d5F~QSecXr{t6$&E`gFH*K{)BIt3Kp0CV*^k-sLe4>lQOI
U`-&P!Rx|{%6KHfrrhz#L?B=FK#^q0F;*@X-Bq?&Pd_L>m?|=r41#1sh)7gKD$F3Iqz#S%6NpU{N|`+&DokcVgf&*9B$^S)c?n3cT&6Zy;%r$7T%Abrgb?9E5J43QZ(ZK}1ei-Kr)ZWcr6^DS3cOYT0fPojPnB5T
C{fJQD3MA5VRtd$#r#k%IU@<VYCfM#0rA0TGzVCdwrDODjly6q`Y%gr)NP1*Q+NT*IsKVxU~{vm&3MC8?r1UmP^k)>$Psx8C;%kRpaSPD2$I3$3y1TO-y@mtX22{;0ZKLOFpde%3<u(}1krv$u8}NUk^S@E-iF-D
Z_`U!4;tCraZ(%O3o#@#Cc|-wiqNHKjle{05Shc`m>XUQXGA1oH(PuZSkx6L!JY%z(2|v55WWTz99516DS=aX`{E=1$05;Tfptk31>Ih`8i4$>h?L+8a)B78<q8oEhKn+bN0ExFkjpB%+~BPQaP?og6^AxR+M)me
Y}YU-doORzW|m55ItG&pg^T5x8E-fr@PniQ1Ommy6}x|NBWGMm1vOTOA$4~h%9<v^|5(%phP+s<lBX$|i)SnKo_Q3G;WO2Q0&!&|7Ig0v?HM2Z06^9Y;c7jtIVu<iQt6b)03Hzzl7y%WxJtz#Fe(JG0M7}4lrEQ0
JV&H+5HKv7C1La}ku{dKLe2o@&6_jM0GUBC3zLhbh#CX`0hZj3C~RMKZ|&gNA{xD2w9O;}%j-lE8iV3o8d_cv5mAz?g6x;g0F@`Uc7n5c{tvc-S3P=M#+8^qKrKWx-`IvzL#9~|Hm0|MAY_TLRV9v;^iU04jAU@W
KEX_e!WW0QT4K;d{tTA!lDt!JVWomMTcT0PE2QN@v6?O=vwy3Q#N4LwucM_5n9P<!g;@4B2HcEB897#%O2n-j1ZIh4t%;OZgh8hm(up-#R6=;Bt}KNty(ZDwiozDl9vIjd*V`P($m#VGk~c3q<7q;cB1Dw;_zF@5
DHRy&uar{ef&#%qZh)7oGD9dbTLWu^xe~*HN_Zz(^#!uQrOfu6joZd$XEo0gc_3x0$E%o2;Y&Hqu!VRyScqPCh_-DnNlqd5acgXA1lBI5l@evYpjb#E#03bN!ewG{8iZm0FL?%KoIjw1BU>p*m?U|DiX)0jWo7}%
R<L}f$`NUqhB$<*c@+w*@p-KRET+o1kc!M(GvAID^I?-H%tmRh>`xVa00(*!5tJCq<P|3bl>&yl=~;R~yHj*i&Sm3^paTEuDa3bNHy3^%C(wHP<rHj2$rLMB`DJ?nE?4~&5MhFhRFdQ%MgCgaT9!Z@3)87d5i=$T
J}mNuJeUsFD&<gyVC1T^R77e;ieeEuDTm|ZUoCoQDLR9Ewe3uXF<^?amtlwSP!Z`23>8iF+)F|XwB{Nt61a5;EHL9h(S-gD$0oETN+|Mpe#ajvu&Z!Qlde!%U%5naB`)s<xoxp#z+|4VuMw1#aUpqSK9`%G*Vy8O
oM5HshESoZnS{TLlqo4Ec;q4?SNLjFKz^Tbl#t;<rW7O=;&~>G6r&{Oj_Br>B9_Dulk;Z*CYQ#Nv77`k3%J2*^k%_ACX=vcz`WN6*W+b8RR~vZn#x(-kR68Wyc^_fVIzpch^tsBl*^ok7N?}B0Q#U3#N_g`-rrU&
cyb5j3Sx|{02~w!<jplAT|rSLA{Fc5QBcYtiwjb<S}1XR#;*LGo2vsO4*gbgJ+xsD^I<uXibDB2t}qJaa?VT?;1J&r*g_7UOMeXNgVvEC_<kl;4!P$dvNlJ+pVYk`^pzqr0#DNgLB_Hu3#G(xrjq6I1ptbn=IUfA
Pa3C|gX0-LM6)%Cf(Ve3${d=x&%ziKM4W|iu`1o$`A)YpGP7dUlS?Um*jM6%GXe(ZBdMQ4tR?BQCV{M*uCWi`)K1xKn3$u43|qA<v&jk#!exCxmU48itcz1Sd~sH5cXOi5&<vgrU?36l@p4j9d`iWHhvqy%WixC4
R~3lCb9zf@C<(-MYr<N<kI+&wUNj`Z<l@RYLk%Z!`_jxhEt+T3h7>yLW#2Wz;7%wi;31!!F^Fs>B5JoYWCV-FetPdpj5JJ|@96IR=8x{+no5%A!B{PWr>MFvP?VhDWI@u$Hgp-ceP!dF39GqeThOo8l?~$nD4GC(
yq8JGaf>7Aj_aHg`JmaH-?F-aI=O#q4k*$(B_ouGuqI>$-=^<Y@id*JWho8-B4H-*r4?f=zdb*;XeXRn8Ws|18->#qLE(6r%i}&$!Ezy#ma38Zjq`CyWb1+nNQRsN*h&^{?x_W!6e$jQ%2bg}=a+-%JjA)&!QYFC
8UMm!e4CtgEEX5dDGObKiuNUOxJa`lM=HgvSNuf*2Yu#6dvu*xSe|wmT}%$oF%n->Xa#5G7=z<rvA)Rx-VIkNx1d-v7R%(U(aMLl<71zUheT751AeaNLmrqH@eF|%DT(kxcD?`MLtAhjcjt6#R?+OkHg)T+nb^cA
1-@0f1r%7BH*S`Iz$RlWKH7MoU(1=xUlc7Kq(1t~*$`IA0K-yH32;+p0%77p3ZRRagi#`|kl5zui7CtArp~CH`n({zSFE1cwjB}(#sfhqB#uFHHh?iOk*QZ$nvQJx?Q_4>=C=b&zv8;BAIx)eL(T<F#yI5|!Po$2
MK|4<hp4V>{<{{lIOXM~ly>IsNSQI0aTmg+C|Q9Ou|igYIjTaNtF@{CxC;r2lVL(xn_nH9%2tx&+d3U!(>vGvhGG9ID)ND(hY}<8m9Dpgf`y>xhL_8U592E<FacW3^1X>fez3e56f}WaRg+tmR+lRy0kTTUJYC~i
u|@|2F(@{x)qTXuwr>|C%srW*1c#R=ihP`?ih#UHFS0Bw-Yq}?IlbZ1IfalRu<flx?}9146ZGRzoX(XZW!k{AARnh}G<lztNrE+0EH*{_U}@4^q@6>kvrz9_oHS>_GM%^|_vUlUD6}?Ll5vJ!$iv=>;^vAWvQ|yk
<ZL7k3E5~NsSCoZOH4$-%jk-M+|)0p?bLc9w-cc_QLGkAf&k`oKwgTMGNCv{JxKk|u#=Y6D4L;WLfAa8?&od|X#@4Ko+-iMWYSL=rHZgoBXUq&GPu`PoZCBiZq{sF@#w|4X3}_*L=tOwsa#%FcwVklbG#sBq^hop
Q7rfGKL)Wh$za79+8kW-uLy3;LT1-(0EieM%t>LT?>rpAMk1KMoMf_eop6aTyp#H4)3cgExtQeg7LYs<AhZ4oAC!Gt!DJMDF|xHohqlcYsEWG0N)@a8m@YglICc_w#)m?rj6@RwJE<#CF2B){n4+;@)#k<le_4>Z
5=kg_B@Y9Y@w}pd1VOMVp2nHXAP|Uzf`gH%P^plQ<H6Njw3Ow6V!RZlatU54#c;2WoD|>+6sO4e4u?e|f;W)ymr{0?W>zuaAsY|rZM+zDq6SMSn6{$pt}>XTvoKFli3gszJXg|#jttG=75}EovSwa{O}92II*lv=
SaJ?0g{l(a0dE<^D>Y2a)9!GE3#F6g!3r-iAy36;u!io=3tpUX=rS{N;I9+b-~%&c-!a5>Uap#|f5RgMG$VSFVQrm!ink!C7)z9wofNy~(IBAK6u!xsbEV`%Uy8J?TcPzqw$2N{1M4@dD?i!l{N)JdX@M@|yjT`!
%qH0NZmUf<GPmU4T8VySS<m?+I>Q`}Mu=ZhwR{29YbxGQV2Fqd_T&&IqDmod3Ickv2-cQqyM2Af%<Ap9cGIk#_bu1~yeNrWG5s(cyT6vz1&4ii-@r^po9R(5QCz|Z2~xlsNaR>a&IvrGL-kQ*nB>?>B@EB({Ni9{
X&AaaeUma2zNHagx@NK@@5jajQ<kHVYLVOlFh`o7bF!Eg1t~5Du1NL?yH>kC=3bmzt|~O2rR6fsx;UxE4w{O>Y;46~uMUyPV2B6ne8*d<%9uTv1Icw{i5Kh%o+wv1g;fY`S&%qRBywc9K*(hyK27G(Uo}1)vr=hV
A7=_8Q(<K>O%q6jFCq}7u=OQFFfW(({mZDggHC!Y|80V*d%Mf>^Q6HOF4HqQ@E(CiCRZmcx{5}7%MjxtI&82KOh+nkp_-X{FCi3bTB?xdYZ#v*%^zmNCR+~o+w9t39YM{I$Ko>Ofov)WPy~bxGGTu>R6=BWE@$Gh
UoBDdTRDv>@&~)-_eIv=9Waa}wP8K_w-lD#wp(lflEcst5JL+HoQFuaJD>1o433n|DY=oAM2hs~1hAmVC0t}WnV=I&r6%}cAgYuYA4ZE7w_Cuhg=J=j;}w<!H>{~75G;_fY=J_s?3cdyvcvAk#`V^8n=20HAS%Ct
qc+S?8WlpZM4pQJq7`$2r6mw!Ae<)CDY{rJGQnI@Kc)})Fmm-i?J-0mrZ`@3`h5CA5=q0w$xsZW6Zt5V2qRH2GH>uEsB8j72_~`ZLA?OQB%)xFU#2)To#g#BB6;)s92#HnJgVJ?fx;G^@`O{xgxl{Po$#emAX5gE
;V4IhmxU--H+deCd=<YZmzW>L@dOWHo)olJfq+C75bbHN$CdzsdGt3ZP$F~1LdLTr_;GWrT4G~4*pVTDk_Y@5^&zwiilAA4#uL7uUj_muz+VWDdD3gKRjc#P?M2eNwNd~GuN8V|_lz-{(zbPVu&_QSuX-OQi3*y9
5Jg~%P?dqpUJk2ZRg&V$URHuitly8K728Zmv`iDsIy8gpW5v;^UeJv^m`p_cP^>^DLWNM4%tYaU9nG^oBY4xO^=MXo4_ES@`*vmPz0ErX^D>b21ExDXVURf6PFNcr=c;!{(lH!yt>pLs=H|2a=g4A=<7v&#7vmeC
{ei<1M`NbkBg&j|dZ**LTqrOed!+z`$*fCG(>CugR}%B%EGJqQ!`R$IYq%5`nle)!pZ+BnkqlraB6$mCU?mBWi(?#XDKbSyuFOM;w3I>MdKau<KBC|r7rJ=YE@6ct2D^rbOAKcnHHc=@YC48k7dRx9Krz>n0M_F*
p4P9Wf(*$BTwTZwa8-~t7x?JTEw9dQ`)4t@7|?pjB<FAg_|I<kYvV^1AWpB&%<AlcRcpTd@7EP58y-I#c%b>v`lu|?G97jQOeAYGCl^9X<<+&MCTsQUEnYt3aFH%KlFr0kCEIc=NN`N(`yGGMn5`idXkmuRhz>;-
gEF0|dhs<>CMm^(JxpeO3GI#yqC7=<YV>#<H)OVlH;C`Shq^~BzFt9b6vtS~VzwqnEbB>YI5wRm@ud)h^W2Uj6`qHEMk`bzQ4B}ux_L8PAuMj?OLS#<R9l_X**45Netwm?dN0NsD|9SjGJEqvxJHPnJf8#@xsWSY
or9aaS+}F}gZf7l7!o2d#$Ygs<b|@rrp1UMyc3C|J4WJ<rJt6<`MK4}3}}xRz%?XM_D0gBV9M`Z^{&`uWiw1k0kn!F5T&ft7+d!5n~P|Yhz^CqC81Je;9`=HBv7IBtS$I8w19;OkmCYHjw1N{OiV6W;Jjgpvj!gl
pX=5VETMOygjki3GC(WYEi^!Cti(<sA4I2086bsOGMLHZEsAblVPKQHoWi4|L{g$#UcjWpsK)hhxwy7G=OrmY7+Ueh3==phmOwvH^+Q!jF@Z_js>NK&Kg1(HOB3KK>Aa&IUM|Dr7(}C)8ec?<JdhG16%dfcNxgA<
W!My2GKz&zl!_Z8p%w3PLO>-3<wu=WCK(Uh93qfku$<8#awANssEb#rU=U`7GEdafELz1ssFcE<apQ*D>U|JT;Hz`Vsv<^{M3yT$tQA<|qT>s4?V;E135Hg-e=MbPu|$-XD1wWAB_}em;kr#=VwpvhSlYD=tUh>v
58LjoO;3w~Qr;lbqL<)e%1Vmcw3Qzc93e7AzwZMm1!F>%l}Rft(UK^afQ^VaWpXiA#=Di>i6wa~k9hL=>IgpQL1zQ2Asd~gk`WrhOEO(SQqHPS`<=HLeT)C1krKnh`VD=+x{imwsmBH&Ur5CA0?KDAO3+(PT{dyU
=0w!Pvhnpos9FhTD+r~Og+h^9C4VlJ+*HN4`oJ9|gMkPRatcbq%(Bl_G6mxSQ83YR-A4*@WV$RV8fDS$blTR!#;W0-)tb#qMt?YxNP%D)CZqZLs75ZJX;3HFERlRNXWg{3vJ}DCj7J%c%;RWuo!4da(a>r}=LlO8
nbNzFpc3DqQu0|viR7m<VMa{kiFlPmeKn#oTjpiS{=hWL#%x60q8xs6fMtq??0p%?`{&Up5^v|ApLeWD%cN$?K~4L;A`A$Oxhk&;^MmsRH)0ym7F^mnzl~kN!evIbDM$q+974$xS;Z4kq!RQcY7C4d%|E1Rkt-W3
RmuQ!fh{Jzg~*YShw_TmVp_vtbixo#-ScM@!6O76Hdk<o=I!$ZB1Mdjao(D9J0$Udp}<0l*8P(v?7910V(y##x+9%(vGz)&%&_P^f#K?<#G=R~A4@8H6)#9(xG0t~JfUzbS*ldwfVevO&B{>KnTGK#ZOFXN;kAXh
6Ug!Dpj%5U@kGExE>}c{o$-3SSst?*fK*xXg0MdzVSLdM;))u`O$m#fjT_d53-`Wp6oJa3oDwWnMG5}<omH40gT0ak$%e~3RTc{ZIft_3_zF~3@|ki_FxJ=<b1SM(7la|){<AqVz72ZqU`9V-DDx@Zv@OM=Vw9&d
3{FI|@k*c^s<2LGjxp!{o(<qwKIdIZ?*LXKt4k(|3`5W{GFCRtQ7F!M@OV+C@)S8wCb4RTiC1EtBrj7)u^=Z95yJv?`mZv65h6fal6OlCsUx-i+I-!HtmQHTS?NL~>WL7)20n047Jf`5cSJ*4V_Tojg*}Qb^Hu(l
6u7&QF53;9ptU6M+~yB(A}FLtbe7{;Up-!-d?ZLhwYyX*lPLvm`Mh>}DILskBnwoEHI&8jfnVz+MHqv(Tq_Yr%!O#PJRD5<h{frjC7k)!d?KA*nBDlurb|PaxS6-iGWMl4Qy{;Z$r@Ku_zFnD{wSW8l?oWDM5-)Q
V?4!5DOC2ce1xh}7)uDeQVx~N#cF{7&0K|(D;9|^DUP67OMJ;n)@?Hnro>22pU@CYrZ&HsUw&wCk7+l9%l4YnSC~jH`0e)%lY&7LfHP1k8XgLZKwWVQBF76Nz_L^v$>KyZ6o4nPvXX^Cf~C?pnzeBf;3C$ir_pj{
hm{=D`Gpiw{%0svTjsF|CILW(VJINLUW?7W!EP2;E0F#E$nAA)E*l`EJC5gb-f>EUXt|9MTYA}^C?&XsX@Fs?S_Gi!XnH{?r&l<(TsJL@!+0d7gfRGLw3^?MLn4~D)3<C3H}A!aiisrx8=-jNM^{RDj-|76w-H<r
nWab5T0J;f#o%Ck+*S3-*aK>A-lx~|!4-?mzV5V?C=n7vvQWk~WErNRihyd0373H>hHO~0h)a?P4|&Y2lcMIv?nL<qBSJMw{1X3TTFkn_{=#^=vbMdt{V)|P+QLiDNX;B{7-ut%n*cN7v;b2TWRA6RgrdZ_WWZOF
iWupEzqTaow<lIBAekS$AEl`u7coPX8lfXbA3Twv(11KE<6>S(acqgi_y7(hLhDr$7L3wEyCY$dj98qjH#h<VrR_k<PKC<yu!W9@_bpQ><SS>FO`v@X;oQ<9nX0P=hh{+ucY8eL6h*Q;!hzycnWk*(CfsiUTv;Pp
%4bo#vz|T8Qhp*QJ55`nn@Q1bnvfFJNFL|lbSj3YG5xfClQJd{n9ScbIXsrDDN7vDq;*k@5m%*EvOp7YHqTT<0%oHw9L*Qt+YHKaG=*ogVZaefWr?7ltO(qo-)72aJ(QPEc*C#+a8!0U?XWoP!Nq$wEguz(cCX+W
G({ZP+N~dR^9h#@Pv*Zd8j5L4xmNZ`V%cX@a`ntACRpy@4+O#?>bBhuP}$jH5QfXJB2TPi78aFig@lx<Ac6vstc2B2gu-A^(59#Y6MBR>E3uoHQGvI4+>;WE{-VO_9>$ZKE|-KB)@RZzYXRRW1q1mC<eb!rmc=Bm
soppGOvzZSWZnsjX;3J5t5`kc6_8LU4DcbA|6M?`{38+!fe|Dh=jITzj!|-t62YSN`z*kFDGw88(L%XGv6O%jis(j>yiJ3-b6Lx(A?nZDw6RE3S+zStdF%8_*5hBE9d+V6#j;O317WtvNIdMfN+`-i^*SS)g&>+n
_(hyY!Z9f0Oj-;wp`mQhW<JOJ<a`_wywb>|VcX;~PX^5oXUy~U&+I@hV_Y=RrSwiQfF>W!^N?lgYiLRPkam;BY$_~6aib@hb<YC9f5>^8m`hnG1Whl!@2JA1B2j=dW18O`ThX<MBMB5W2x6Z}W{4XiD6-5#Dh$U2
hFC73d|p#P4MHAP@+L<z4`?7`Hog-|phfIa31bk9$(O`sLor`0Mp*XILn0gj<Jf3uB$r|_wv@McRyFWfkk0&2bI<+<qqD(_r3G}!o?BcZ<>iz)y6#UWq+H181@a`vlPtkk>(cIz3kHxWfv&sD4<t6uh`NfHD?p|a
QHdI%(O7YH{_6KX+zva%@VI7aC|fcU?4obWl`&CLFpXvWqzJ}CHF(PL>r4hfEs>H29o-?r8&Y9Lw%bF_X`5T5%2hd=F@y0!c1~m0F5!<fRQUeAIN;DQ-n=UsH?ZCa=?;fb9+fGSO-c$1JF;{rkxVfhP!B~&MDf%1
Od?J>l8J<nEIx3^Fyfb~BEm3VV@ys=;t*q~u_bf)QF2&LfUyK*v1YX4LYk_teg?v@dnlzDPr0$;0(ePqz*!>3qKkP4XUuOHa6Uc)&E#3D*M~*m3JDe9Y$l_NE_kYOq;9uhx+d41gPH~?3~@l|+4}{N=Se9I<VwDv
LEz*plP3bp^G<ka^Ho1LwBenolA=i)aV!R_DcL5YQXa~Y8N!P@Z2<O2kQGlVRd2=BM|RIDMDj6-L_q-*i3AKs&7_EtcPR_cXeac}fMW?>8=sy5cjmK}rR-uh<K3ax$b0&&udQ)nblvcaHDwH#mqKN35d_iHxKLrZ
N---hM8*gTEBc4|VkM>|z~Z{(4Z_hVCg(z{MKgopDYibMEarExS((gLq>99eio_IUI%UhqC9aH%FdqQ@nSzos7Z;TRY)>09tNFOY5t}UN9l>;XEVBGy(Q3DUDp(xrcTMJ4O|Xy>ByilERHn*OHB4dEEb)`pm@8vx
6OYZ}1<IVCp>OHDG!n!=H-&a=g;H^rF)4VeOc!A*D;GhHuEZrPZcnM+KnN7cAW#xgO4tf4W*02!3H`QqTVbuq*?1sow?<ucGWX99Ywf@TZ<KduZdQ`0<gcQfpHWuI<%%E?ei8+c6arKrRD`M?_c8`8R*_-*!n$9E
5VR!M9lSUXE7fX(3d2O8TwcM`b-l0`1Bk#^jL9+WugjYt%4H&aeiF_4H<R`ilL1C>zcd?43-V`Ww#W(;{B<pi3W${?5v(eg{UQipQowkx0<v*yku8=8luDHGeA-?TGD<aF_Y|e>&_Zg1$%lX<I%=F8-i-K5JM@aL
P9#}|!wrm(wdX&z{6ISp2pdjDhvK&RR0R2_Vxdy`?YteRvG=)LImqRqd)BLDGRgzD6IJOB5v@aRB_D>WKm{km<q|5AI7H#HSfq0PN+H9u62b$#kTH%JjMkgW_a-%KnH6)wE)>3*bFrzJoPF9<$lS)rbiBSEilJH^
vG9nyM%`Pe69|k^ioj+|USFv`Ofa4hOm#G-)A8k$#}-0sN)D^$2q9Mj2nFE4a2g_Nl@geN>RhRmq<TXHrVcQbXogBsAXAV-KgBhQ#l$+2B7lxjlj#k+dn{oE=LtvE%x>TWx+yXVXL^bjeE}usOsv=80Y;@XCfONE
NkuDcgh69^Y6r8YkolsNH*9)i894zkP{n0OY-Oxk6^SGRhl-#q3f2ghb>)jhN|EA3m<dz$#gnPhVhO`3j7iMmEKalHTge@7Bnih^qDCa+8B`*@Db|k$^C?jj1j!w(Y*%6hfsq4X#Zj>Pf5c@0(b)-#@!OXe^Rg?m
J@0iWN;yJgEty0q=Osl{4$Ly?Fr=%kR|wZECY6H~w=YZ;YnZ)O^DtmE!Z3V2Qp-2;9N>}_vJ!#;4+rNsY%zrMARk2Q{+(3{d?itn^F9hzN+>*q*go@VqsvIrXu)>4Fz8s+84Y+8o&h+eGRewWY6nd#2vM%c1+tDe
SV5@>nc6I}80AE)Dsc!)VB%o4lCF!7BE>{>&58ju2Ul2Ft_5<Ul2W*$B4K5ymMv3cDk?>)AviI-s@Ip0YQeZnJuuI#tlL0eaoH*f=Ga<&lf|MP-TB2xd1WzEMhTWqkd;iaE>2~MzyyHfim+USG?5KY1tz9QMbe8*
eM{@olq12VXo0kOV`K#)Xsk$zkusU0c&Vm%$r3HpsY@5AX9==G<*I}qV);2#kt<4~MzG<9C{7wv!)v~n#`WBi2_%sDx5uYG#{j=EUcacEla%IoPIB6rtZc(MwurKxknAo-vsg|`!#SX&6tF5<_0@$@s!2q(1SEw@
h7Z>ig{f5I5}5Hu)2Xd;jb16%9vPiFhpnV|w;yfWH48+dgw=gD$gUPg*{Yxy(o#BCv;o7BnpodF2ro~^nffsq0u0772#1xbyi%j_e<2ytqr_px?M%QpRRL*E!DxvL2MR*SF=uovFgrz~q}O`sF&{X)7S$MRKc$o#
6r#wf$nto+SSo93dRB<x43N#06j>=mkvtBGn84>bjEyoytWc~7#S}uoL>Z8TGA0mk3}Z7i76`LtIs}4|VqkP|DN`DmirWwy`VX7Ku$VIvNHXn+M4WyBnOHO+rC3I!Dc18)_DcmM5T{9$tC|Hrm7qm}kMdHUiR2_U
lSuH;{NIY1c!(#W(<`?vR;S&fQzF64vUwqNpGw1Hei=l}5X7x}$$#s%r0{cGDeI|DK@>)LX9>EJljnkYBDu3tH%M)9+4zS+Xa7eCsw{FiKEgZd;mvL%(-tmbau*X-0Ea5|bqO>13~%Mf3!DzfhsF_Gc+Qyd*jKlg
ZdbOW_XvY`-02$&|5EW3yk39GX$wnvt~48W{QC)o>^QB>OwY#_qqcE0EUmEjZG}*DML&=DmQvFxits3fMeDuajmbG`g0T!)MltIjM!F(?H0Uw^0sG@r(He>*CC^e0St=}3Mi#FAVz$dvLdt_VW}U+&kV@OZ+!qLL
Axw^_K2yw_Z07BJ6gNGn59q}7M52f(8{y?Sayqcg&gVq=W)fP|O8DTiPH$oY5cR->2)JFM$D^(!@2`g^a=C;@A`k9{D3Y%kr$yI?v73*!Mv53;xI33kQt1uTJTO6MY^ItmgpF7&J|A33FcO4|86bE!Vx1VK%b7(i
!CRIrxlw8PQOw6h5*e$*Hp~q!7izOW!IXroe1w$9)xkWK0WIRf@V8?_<HFpyt*908eAu)iM{NmL@fNb2FMjK>IU;wEO<N8~5Q!BRyqI>gE)*~Mq(@AySh7D{7~(g!m~X8XC^iF%SvKKzS;;w@%`tW>Ic+5a%L|U8
HwnA!`tm2dYkHP;-gf2qZF+Tv1^Ax^mu@A<91r7i%^9xGme!hM5od76925f_H~b+|T2)ARiIT7%VgjX)>w*gpaHg>6SqlHLSe!;e4+gE3CE!7#E}S@4TV4_@;tGOr7Vb+?GH0PIIN{X9OE9#f5H=gdT8Isu<#%jE
gbWoYXs)bIJIvK7V?HErVyoHF*ox)erbE9h(qPSD$3+<jVlS<ZFX`}=`6)gVSgZLI#iCeCxuD$*jm52y3#E)Z|9)NBl+LzcvQBO?_#!6$#@m+Nuvu@LW$(GM1n~3BP|2jPMr^h*Ft=u{nN}Cd)}3|4f!qo$I?>sY
2asthiQtu?wAD#1uRxaAx*nc(W;EEQ$?;(DmyB+E{<n{vJK3#bbmx)Jys1UZtad$37xj+<)FVi<lAE<G&CHBU<%~`=q?<Rp)@bK++U&KZ^Z?>;T0%~Td3$AHN59~;@2stEL!-9o2#?q#qiyriW@u$<IiIEVi_6kT
*zyZx#FF&%GG+w9Kr#%vb+oN0f~$og%O=77ycr+Y%?C1h4UpX;rxVGg36Iekzq>MLU!CO<s}IVXP%7lG&Uh<1*PXdSjP%4d^5BL-;g|sws7*!duj{nau>ur)W+coJKc~>V6{W`u=u&3!SEqRd+=TtPIhwQtXe3pk
^Y$xQ8{K!VxZU>TQ@uCgXTH2;d&&Ck)b`YD*YkJItH(x5>fhB@kUQDt{(W0}UzuM@^sDbrsmsn6X6~qW9SzqLmJ>$c!%HW;?K7{gyn0X_zkPoG&5rBu{xQCAY4*q;XH@lx#W!akoDFW3-aPTu(vcJEqgNmQ&w_gT
&P&&Wf2cpHADmauxOR^$UR-$ZN7eV(&H$L+>pkb5RPRqWbRDss?rXaFmz7Uklh+R2x^_=(-kp5Iw5OxEeM{Y(edV_1YN+dd)jBz%UVW6E`Q!$A^~4LyYR8UlXkzpOY39^<>)Ts@ePwR?j`{{$Ih%j|tMT>az8h-)
-(I}<!iUqpU+yXV7Kmv*pS7tUzIyZZJL(q}-6w}N?~Fp7rN%d>)y`Lp>hSQ%$92iCa`^n;-om;@efYH}FKM&*pW!z3$OG*)Xk>HsCE)ajFHa853_cS%ezocK$d=>G!57s7YWvytx8K@)R_z#9kEk2(zcG9DpXZLe
a3%cPvA@6h(`SZ(6}9=TYbMJtv-=hzSKs?<i*@C8VZxBUZBUJqQ?E?}^JlZFda2a&`jul_#^=@1(b&}U7hir|d;Rq{-+%qW^ou9vpLtQY@_y-n+D#l=?rY7c_Yc{3X4KpLTQ|pSOEadkErW;DyYXT5%E2?Us;YLK
zpsA&%Iez}Gz()#O&?F)8dgty_-D(F*4F3Gx3r$Pp`KEkrk)-?^u^aV-nbE+@3_&eet+yO^|6<Z%pY1;U;b`Mo$Ob?d2M$3?mKVXd;0l_W%b5iuB+EifbSepWBYbbz0>(_*CF-T!2_*J+Uu!rJIB>G|8nK#={K$p
>t0wG&@?0uv~Q@#m%6%oS{whN9$(nly|{2e{Y%s0uAgTX9y@VbRi8O>?tJgpO^z!A2QIG}CYmhH2VcHC^{nHYhpVc3@da;_sy6IxYuS4Gc<HB$?K^$yvwvReY5VkTRZYI=NM1hh>8<_hbnEQG^-rMCy?re$`&#?V
2inxz9X<Wes`|6-CofDL+qeD7OP|`0{~6mDed+YM6Wy0D?mo6#RR?U{4XXOx+5V?{(UT3Td-v>7!|DGtoSodhp{gCxv-#iDhVRGjsvnL5_22cMf{vdxoxS|irNf_}e(Unft<b!BWbV1qeN7k7oj75gyBF+jynp1<
<TEW}9qJdyjvP_XT)HuOV^@QE%a~j2%UzpP@5UV6vtJ&+xAncIM;$%clvIB|e)8<O3u=S<WT2$J)_Hiyrho8NyY6}0_1K{0?ZXF7|EuqElRBWj)OzvrF16mPJK6U7oPDW&d}3Wa7<mWS`?&gb+dBO4iMGC{-#Id`
Mq65+eQEzc4h&ol9=h<t$xG^)y`ML};k>7+{xQQR`|i$9_|&E7zRQP>H0}QFZsYu+-%fV+zkcRu*9&KQoBO)^P8_{<>GHw7M_M&Ydjd~?F_!%1$oqGX&aGecs3)@l^+Kb1O>^RYuiAI)U|)T9IyxFV2L`(i|D*4@
D+hX-)g!@<ecfvF#PhLdObwRTayM^wsfPXP-@6VrwyJ8|aozvCd;OV%eJZ4O9DL)Mw&tU~C)*BPzI^FOORM_e#aEua;M=RJ$JN`-Q~EPE{v3Pnn~C{P<CBAj`_!(^BYnHy=xZHNuc@cB<EICDJJdc4cyZ?TVf&oz
$&;_VaQxiSqsOlv=s4GQ;MmWf^tWBSKKR1X;j?P4VcFt1Jb2>$w|?K-F?vo_<CecRHat4`;m4nhP5g4Xq5WX<?e+POJ0-R2Kx?@5@s|J9+4@RWt3EdH+R^^L*IreR^mQFO)!EW|^2|U-^K&W*A*To0k6!)duRk8S
apl_8SD!h0=ufr%or8A|T|Rd0_SL)l)Saa#x4M5;ZEE_7|K8W!^2tw)ZKnoKzhp~>pU~)!bv$+C<ZFHHC(fVkz0<buv1ePF4}8+Rzqj-7fq~wm>bV1FpS*bD-D6K3KXUX)&tDJp9eb*2pl{aj!RFuFyUpLdu}6LH
sZ*+Y?8Ng$?U?%C>WupG;JZ`c_@@@tvOC?VwqHJd@Y!=c=Ahcr*50Xh9Z}Wp<^#*eUu!*}Hk^3wi@GYDxbpOqXHUIw=^OI9*Iv1L`skta>dDsb-qF*~YQ}v}=jxT+qn<c)to8iZPxTY1@qK;fk3YC_r@jNv&8*ZH
r>SLEx7uP@*}q>^dpb`XIo#UX+uq*N+`Yf|Tx(-{XIslFolhUU+W&Un(KD*+)PWoC-8eIFU2SharnVn^uD;gYzLy(qjZGIHR|g_9dfU(6f9LN%s=jv<yrrs<e_k<b8vm<p@12>g6w=h(-2Ux5oh|SDx&7coTXVan
tNDla)|TeSnmT)Wy1HAQKHb*w?&Z#-E$3dm`Rdy*9)9cO$<s%Ue|airJbJPpSD!x4%pKZ)thw#?tMBdVnp=4OaaDc&x2LX+{@1QkkEySooKTxisbgw-vSHW6o_$@7E&E#bx2ya2oH=^ng;S@#I{trJcdKpPLQ}J?
`9e#3U3}jE_QJbgb#z%?dabQqpnr6qe){aWSO59k^OsJ3*VCz<In}S8v%ef{QFH&#>*Fg`W5a{S^!qQXnThx2fXS3PmfeZI;XC}Z?d5OU+S_}Mzuef;vA1EW@qbiv1F?61NB`B{uJ!}R)LylvwfS(<sUzpRTe?rr
^);UCQ{QOZ^MB@!c0JpsHjbFP5B3Zk>mTTU;q<Ggn>!Dkf9=VRfupZ{e(my`-S4YczJBpW`!~1GtEUFqJLld!IB@0C<b|^ro<4W*jOF;i^Dlm+YHWMdMepNB9&V1^`QbsI^?9ut7LWADI@Ru`-hqz(<}O=Tm)h2)
?&<8nTGdWfKR171;O<{K8q{-JjVD^0OIOwYuA^;jQ|}&nTJ1i0w5|eYUpx6^SBLs%{mPq89_sAe-`uEC+g?3V=zkmQ8Eu~4-_v&b(9whH!QS432m95oce~nqPxPJYKHB}%*|+LTe?jeNp6(pD`egr8H)c${`Q^Dw
s(Q7zUER0$dgnlIi`w4N(C~Z1Zs%(~PrVt`tY}`i1-_PSJ#$Spb+^5HV4waYb^rbSYJ*=LeCy98%l`3QE$X?W`+v7>G-+DTHXk_JI(@KZH@Exb-u-)<Uufz&)OS|xZ#@0_TZa#HJfmLjZaVw&siUWRdJlATclD~R
N4n1+ZGQ7YPwVLe=U&-4ulDx7uzFT=?9i!8M=oDD`{%(EC;IzOy?N?X&%pb$XD(fufAtylP}kG&UtgKDOx##J(^z+qw$_2;<A>Gmzjk)EcXV`}RMqJX^}XwLS5RMi=TZ9JKc9Q)gI6!Ue)P_X8@~_zWS_WUQ#<xF
?rCoA=-Sn|r)jBSZ-d(3+IsWizK>qjwl=Fh^@FM}s?A5#qqsWI@#J^Ucb{tg_~^_`qNVdd(?EUK)ULjP-h-zPo#=nqy1RGZvp0@3x3@2xJiTvI|5325@jp(UIDPWWGbb({QBS>fuzs-8$2Xb=20GQ=Q)=_a$DV!u
#q$HF+V`}bJ<@Z%_sJ^@>IV(#V(9v%!KD|xx97Fj-u~(CdrwcR!>_0d$JCEM`~TYirK<bXeLo*-vpn3l_pRpFJG-6xn!ap#;>o=&O?&s&o6)y@p}*r?NAsyaKRl(H)aLgZx?X(xSo@yq`@8#(o7-Bty4v=hZmC!6
%!xBy1N+a`-M;+M(Z-XHoqI|hJJzfA9($$h%{NZIb?B3K4%S^kz0-H_V2|1uSFb|ex>R(HUHiZO`jh&KcGxqZKC}Bnb^m|1?{95yX}C7na3$N2_#*#lQ`57(=gs?eJ$q*0kosCnliEFZuKk<4dxwYGn?7i{HN2~-
rK@$<;B?~wwJFio*4owE)PA75WA7DXOMB1$mi-+K%}sx~e*Wx*^Zzm8Q7=6=b-pj(*mUOfyXj-k^|f5>Yh6Cn)75+EP{%8+O?#S-{_Vs^Ej^brw(-Y@)m?jbt9x2@x2R1`qyOA@v*E>GJ1^}&-2MM{HXS{E;L@(W
=i1vlTGx6T_V0P2tLgZyQ?{<>o_qGtq4RZ)?7Q&#wfr}oXVfQO>ic_-dg$4{XJ-$qwkrdp?MK?rT<p*FscNsWld5yc74`n_!6zQP-aL`KwX{clf0w$qVGK~8ZG2XJr@c)*cO?8--|N}uE<H7IytiX$|Nev5)qPD(
O<iiUReiF#pthbIXxaUC%actV>V?bd_1>=IKOE@lf1#(d{iQ=c9{r@}YQ5h7JfubIGkl<9xU0Ln)t}m3Km9ZJW+EzZa^tfT>Ybri{^vF0pRc^FzLEUYG1l4K)X~`S+QFFG+dRGN*}3M{FLt+_?LPf@M`!cF?2%{p
wRB9>#p7UCs_sosb{u^1nH%a?CqGqB|6Ts9rSrqip<d@w+kpc|4q(>~AMfkwHhRCms(v|NC%*AFrr&E+TmHLw=-rmqUG<d!?zQh-S!nBNZf$OC?rJDCntp?u+x8u(TTr~e`Ra!~$JL(tK%9T4;f?lN@abbG-aT@7
zUkzXN7S~Lso{owoBvxg@x|ojAFipYZ}6{w?4CLEf~ua})zGNj)p+MxTSL88r<#wQ?c3k*m%ah@eB#O<ht;lz)~=`j=lQ;-#<oj;hW@<zykWrK-#@NB^m2R8tCp7!FI?#B?>F@yQr>H8>+9dA?$2b#PW)k6@Ghx0
{r@X$TGSev4r$^2j~yJ^^<r@P^6?Xg&op%<+gh5x=x;y#>X@T%?`y9Po;-TG^`zSRT+_9t-lpyYs(Ma+T5Wr(f8V16FZ|H8|9sEWKP7sOUF`2|O}BVwCU##_uRZ6AT)n4`-1zRXc2#ZO-__o?+xK7HyE0Eau8#cm
rIB}<8nZ{$mws$G*LO_)vu*!No2oi>_~6Itnd8r%=zm(R1KRO3^u5*&^{M+;-%MS;`0403BTMgG`TmIqi*Jwo$DY5ahAFj2y}rMrv%RtHv3(8uo@`dzZbaW*UOLs-ws&>Uf4BAa?DPQfE_h#$+IFJtton}n)PW0s
bTvNXZ0kJrlX~g%18Sdoy6gIfZQXtS?Po7v?@}9ejmP{Q>Xj4WOB40$(O*>8KU3A=IW@ZV;Lhk&{OiXa*N%Mqz4N(K?E~$5+IKY`+TLTlFg*Rn`Qz=5w$}zOPKTSC8)y6a)P{>+oj(8M(*v6AKDBA&`jc(Pds<ss
)T75v_B8d*PW4aQj=XUE@+r0bM04v0m*0Q&vw<&L)u!I#_H(v_$DUW;yJl(cXg<*XQuDMr(Y`gTcAvi<e)G-FU)P<lspGdaf4sMMrmKGcCypO{`sJ=YYRkUe4WBi1svSLzT{pfze*e(D`|8wd9eWRS^tX2%Ja#O9
y5~gK+4Dzxo;tUCu(kU_`=N{7bpe09<G=xBpryP0Oq=`9L|fCnQ^Nm!3~g$8s{8Z3OTVfMs_Idf)Wtbf{mrlLSJ$rho~_qx;D6MniO0_#Y=7*(dwLd{yB{^}X}nH!@7mk2>-_!aFFkQ$U-SOCfu>Hif8~f;ckVi(
*`Mn;)^cor$KgX=>fV+Ujdd<x`m^ouF?C?3^E3V7mh0-Py-nk4_uDPKoiEf+nr>}xz445yetvE6$q(M_{m(n<&lm5i>Uq(77#?mO*=lU;*0lUrb3^yb&z=6SmiE>?o%-FoJJj9p?jF7P>-D~;+P)aij=f{)eWIgh
{_sFgPwPN`&#8e9_2j`z`_CP3-%~pLM8^s3DYdVuPwhQ;IN8kf4m4}HQ-^!ndd>Ui-^;GVC;aODYggu9{iVbB@*}-EbY*OMDl((0d+XCPb@qiil|He%xp`m1i*N1v@%a7brT)JR4|SeyZr!UsratrR|Ie{|zcsb4
``-V+zV>_8oKvakz4zWoB_R+J2uTRNR}p(xY6u~nKmvp!2qI!b1;vJ9K~!`)+iG*|wbtJ2U1#@t%0B14xZmNvywo2ojPX48^ZkB483Q1{lNZ39&pM%6&(xfjU~xkNnFwiJM$rJ3Jxyj@mc6jSXMTm*Ms=DWOISRC
3QL0tU)9Lw)5gJ-Zt&z*jK9CQ+FKp0Xj@u>2|@01JBdJkP)#S*QD4;7Nh#<Qw@R9WPUJ$?!jK=0A&K#LjADLZf{W*ofua*A=-{BV(w8N26>ne3WDo$))B>4xR1J6;zl#CjBoop%nF8BObBVl>)Ya(2K#6{0wDHZj
x~#Iba@^DkGUd&;*>SE%J2nW$-WP3j{B8~or#%R{uB?pn61tZ7qA<y&UzQBn8A=k2it-8av-BrYH7HDYno2F_<N$EkO`pxl2zmRkn{!TCNn%xNk;doK@o-)3cK377Z;llX?wqZCU4J7`F*h;>tjjey+@hL!aw2eq
8MTh~dMfa9L>?BVSaMvNf(nr)Qffk0E=iBLEz$UqZ3H@{()7ID#o<KMNgJ6C++Vi3IB8K=AlK4!{@prk?Mw(kY+W7?^m_Zw^#F9`Feq>RPmCPySTs2rqU5q_%P^O5I7$%;#TwXWs6Z}9azk}M%pfr2THQ^N@it$|
@XLit`2nNsG@L+^ZM@<qY^R}M5g`EV0fxrudf8k0f1|^roZ%-UIhEa_uG9?Y7ufT}eE<~QNuA~3Zcw@3wDZ5qy)hb#43%9t6{v6)&|(ax5EJK1)N<UcfN@R>bOR8WRQg%q;>ZL)Nko1s(6M3Ygy^*_@AV0y@OM3A
4~djf;j(krjIA|?T2`AoCoet(I5|=cSlVGk%n2wtSwuxNBAbojqVQA>8Bf9gJZ55>pUPG&$`I1lY~*N5pS|t}vOFpqnJz+O*#z;gbrOzA4Y^toI6(?zlU&23W;uNW*9ZPDmB|iKNv`&&yMzNm9fc0|aJ;pDadYa3
tzQmSDsWTtL+#&Q5#!rX6dIn$L<w_s%vxO8*T>UXRq<%uLd{9H7u5^6($b~TwBI~P;K>DCHlA{%i_)oK5nxPsC*Nj?;~085UqLg_#Kgl$50W`9o7D$3(WXY73S>dP66BASzo$jcgc;K<&DZSRm#t2Y{(2a(Hn?no
CR}!=pBl>|0`(3D1wb$oaAo6JoJm)xCuK)O^(Ls99al-0WQLA<GmBv+0TxacAt6)f>1Q(NR0iFZ$|tEn!7oZdo7{H6Pht$oS>*}`qg@z0KQAV?k5%6NB9I||_LZRc$fehS{~9%cC)0qH#qrSd(SKCx^CCFHPi*!u
j$$mr35CG6*jc@dq~}`c)iyVFFkSgEj|w8~mHQx|#U|kzpIXb412#`hVhX4x1`L81?zV$tcA_71M+TbDA6?Dr!<=PvxaXe0f2XOrBfa3yj80La3T~XZOTZGd09L4x!tYZ|;Up=90-}Nn{ag)pjzH~CJbW5M5)7CK
>&%xv&bLo!2^F3zOa!_+1yU<;zbfR)m0TuAOCnK)u*+dOS$bqWNol(|$5RhvQ7IT@z_AJ#KyYg2D<+r5gHNtELLZdv4as{}u57qc@w1hFFp8gLXVc33!)DY228zng&dv%qfP4HU`5m&Cs$xJ<%$;A4p;5O3+Bb>0
0eU}yogb06fj)vu(J~t+aeOVM6DrE8hwG(3k|;WWJW4YVyUybwheRQg+TSq}mzCfu-B|@V1;c$IClB64Z`<ABHOIc>HLZ0RckpD}(+Rj%`Zmj29jQ`%h?7(dYAucIA=1xO49MjYW3v8Ee0o}jO!-S&*-CL>vQ}r=
Vtd*2Tn4X2QFoA|1S(QwKp}}~Dg}iAwHNXf5-Fv~Vg(gU62z$c9_N{vt;VV1E55mC5w|Q-s;_^X59Q<e2@RZRox5cWc@Jwsb<}|UJM{Nd^wrVf7!1UxXB9<}D{`AcN>uYydSg*B&8$|9K^9S|%Fp5~`O$~7T5m(S
N)^d1d|t32qYrcd)pn0&rhWsBz}KkEYGc%^qt}%)4=KmAiX(e8lXjNOY?ewzIyJ{zC3_1b3t1|~(}$25I-Y^b{;E%$sIxQ4$buCXJ#09xDP1W#a;TuS^krpvnv@Vt+NVntdaVm;$rYhjC$VT^_SL7s3-0)|VkZBC
#;%%Wb#gCe1BZd}BzfGxK>rw|hBur5-1Ze#3?vva5cy^~Mkn`b8uRH{pf7`;q<XahUVfP(no_U?M|Bz~skmvSHCHmq8h(4ZNX=tOoW3;qAt8Hlr0<rDXfQZKiyLG6=J5;e!a{Lbc;GCT9hfXnO#18(XW+@DV0mB#
L?QW3oj2chz=u82KX{c-#5|dNi6+K!sXTvQS9vmDiqsoD?_e&bZ-~tPr~xaFIpHa$9_$}b4Dbu8KamQ6jP-DgysmF(hvpe(f!=4W-lo$sxIiTW$IhcMsC2GZRA{qR*cotAB$!>K5d3B>n?T*zA`=RniiFV(^FyKc
s<Qs5x_Gg{QDB;H9B=J=nb3xgh2dFiQT3>EJW&J1eeQB$+r5S(j}uPw)LhYME67u1cZ=*VuKOW$pw#HD1jr?b{6Vb{W5?;~9<d;^2Saf=b3dwh^tC=Rt7=aj&#OxwB2Zh&0v`*+6?}0~o<%C+*jP^qCuFQ?jX_vY
hg3Wb2=vST-2*k&s*>SK3(Vu56Ngjxoz9lG)=rr}6bK(53)r<R@XfTzpz_>oU&FWFJISHVi-)E@5Tz&t^pI;I<KST9X809Tv@q=$nepS5jO<h*m&u@7Z?V-nLMKqiG>|GuO)XB&l#M}$9QziQt&j%3l3-v!*^OZ{
O_b+K<ilW|C9bh_gBV@FXVZ}mmKs{xN{OuQzMFcHXUEBz)gd74lk;9}J3_&lT2P8E`;G2bQBCmh<oFfTb~X_Ph}juA*^MZEnKCZAfFW!@KmwDR>0y+0Kncv93D#Y|KIGntv-LBGwmUXrYXTi!F4qeU0c7%^z`HMG
SiWim$W|GMbb(4C)xr<TS_iEg`O_5&e8Q@s_Pu68+Nsk=%3-EvW>d9m$bF1?TLkJV*}$N=@y_I-5)$rU2zuZ$5g1}_l~Yg;myTlbm+29ngG(U605g}sBshadh5-p4s5lr0T2<SpIO!E%KW|`3sWO%f1@x-Kge(d6
3oLG%N9?c~bY7u_VsFDU0H;N*#DZ0cg@$me8OAofQqV#a@bR*?@o|~5yVjwF^gc#O#>*(TS#H3~Wm$|DaG6dxy24{n$hr7j{x>-uD*<g<bi8wxvVwrc3LI0;O3*SglwX?)*|T{@_5mdVoCXWfguvmLcJjb0Z742p
y`#;mIbKXfg~%5t2cz{=(A1shhF#9aI;ee-SCjU!f4FaX4|7$%DHex{szv9LIJkNenT?~-vy=N*@Ts0kJP1RNw_<0%0?D8;A4zTG2SpyVTTF%J2H{n)MyS$=BwiWfcS_`^SfPlOm9h32<mwNIPGwQCiMpMEmpdMa
N?V6_*Gq1CE^oqJdjyx+j)$XU0zud|4Y)Q??|h0p3QGY62ef2{Rwx!A*!|@*;CeZbV53~A)|ZOJIAL0@_>F+W=1OEjHGom5XxJABG;A^ri^mu<_Dro=w_rTF(%yC&j@lD5iQ{>e_Hg?!JOc+{QiJyh<c!Vn*SIJp
_ux=7$C_C|Z_LLMwNUxi4|Qx9xMXbyx>F|XE22=T55y`KUyt3)HW|@haZKbBD$#4{77yWU*RMNUq4Gy)4}ir4JRzb2Tq#osQngSh6$o__U<z9i>S(2sz=p1w7u+6|8Jk(^NxEa9O$euUoexVvj|^+{Ic&BDk{O=}
i;KX<=aO^E|8knZXvajT%tmGy(79~?myv(1Ro#dNnpS`%9+$In&7W#}%#hb0Rf^@Z-A^jHq``$i(MER8rITYd<Gi=)WxFH(spIv^x|byB%<E5K)_TwGGkgy1-~@pz#w&?r(k?@Gm`JRDual-E+nEzSFs;z`7sG%>
dp(r7y^#=6AU%kUEgY0DLcOI}nFmls;~o>qfeE(b6nr_JTXIPW@tgR>>YXufVPhmZ3Pn;Kiq^x^m!={T0+vb2C`@C%;2u~onjmT#EY~BgEi|XpK9n?K-H7tqL?XSCZ&I?SO(fix`Qm>$;LR5efe!cz(&#ywW()0{
c?lbQ(E_*O*o+|+?Y}oa4|TzTTofgf#tPpfZWLu<4EGDdSgjqTwgdYFG%5QjHHmR2bFlahp`0JzU`wDtL{%xBCQ5cq0kbp)Ql19Jj5I1Hn}~fPA_F{sk#wX$>Z^MN=}K8i5C-a<q%<350LAFadHnbQ;0V|B!ORd@
Na2>7`R{TMX5?7Z+KF*~$5j?I1|LNMBi85$E@A!++7%ms2~^c!mDU<0c=I=3D`;YyoFn3U*-CErvqhvqsaziOHJFQaLC@>wm%CmV-c}wf1-R%2|0D#_s2nUX$pkjZOLS04Bq0j@1BxC12OmwOvDtJ!gA7?Tm_2t_
9_^!jdk)y8pzP>6PeD$iDkBrC<m8D9Dv%YCgm^lj7JyL?DWLOC!g-+M`|SDM%rFh^ulZ&zb4E=3VeYh|KD<y-wGEFC7wtyr4=0jP`y3@kW6CpVO!_W~fMJawz}Z5?GH%mwQfrQQcM;758l6o5f|QX3R|1&GbvA4w
?k-jvb=-p_X<msC{3U_n#?ta}HHZMd`btg<z}WSR*^Vze4G(j<d_zU`Za79s!$=h2Ny-=j-l*LfR08@@<|+Lg5v^u!5wfMkzb6v0HzC^w1Cho^d^u2!IF+Dn3qUN9z9=$5lOqen7En<$z~0Q&%9DX@ETa!dJ2=P=
>^06kg7Ky5?bG9|T~ppv7(GPXe*kh8D^Jymr(rO3dM-XE6N}2p7vjii?LZDLJL|wfOtt|^QlTW``V)X3W`XBQh>wV?8T7ck4~S$4%prpnCokyZGDzfRVwgm}1jP@E19xoKA@4O^E#@x-{ICcKEElf9n7ItVXG%N@
&7|q&c;HYd2ykJcS8>3#OC+N5x4HBO51<5(tPGFgi}`^}1z;E%N~uQAhlC(6h*PHVWtGs@lwa+Y74CEC1^Z+&1mQZW{_&jCXNbYI<<TgVPL2-1MDX?*@--TTJgG$yu)X0cbOy{!;o$pb7!E);_bC?7V}=pFhg&p>
MOSdj;QAXVt1aTQm1aZfD<>H04&A(8QmtgTX%q%MCz(}re7yVO>6;b9{HDh0XjIe}Z<kKSb6^)FK?}i0S{lZKpZo)InvN2xp$|(!X*gX&=$!4Oab?=>#Z5rGIg$W>4f|0oy_$sKeB|m2*dmZ+1LT_uGTHk;cOydu
R5q0hG_IUQO|-zV(zMb2I5Aw+wBxtwpo2B@1X-5a9PEKL$jr?EOjTp<><p%o6=2%#gwV{6=Dn=Zv^#S0O~ungvisWNJS1sGY{PHVrBImX<ozzc@D!icFa<o8#(KKjGO<8GA!GVDFP*B&t7!F_X814#uy!%)^;?4b
dKv(~0_7(Qhwehnm!Y-U)&mcOXfRn6s%tg{=z;Df0>~NwZThaPo<$^6*qw>lHUIbkO+BN+WMi+kaX!VJ?j$W+NLMeF&md=T08Wj*cZbCBst!0;t;fk!DPm77M#?tkz}pOBP7jfaBj(}=yoVUnLC5M`1J~8lb(DDX
17XP)HtE|7)@w|3m{Kwd^7LV_INJDcTw1^pc`P1FD}&dkm_Pr6<U|gAyH`zPq24dy;c<$QP=m6DRi*2iE3NZ&Kr25l!lVw}iF14dp$zOV2tr)72lr>)zs0|EP_pLW(q?TQEEJq^(XJ`Kyz?>1xX;rzeR&@RoIF0u
LW52hyG0<X;{<qK_*KWTGMxaNjhZll4qC3d9#|gapG}+*4j#K%F<5gX2A;q8vV@0c6kV$f@(TK(kxGNy)nlX_!eI#vkZ<Nf7LXm=XGS1QqB1`}2FN<S0iS4PV8-Pu3*C+?E_a`UmBT(&0utIn>kf|wpqx_u;phCz
ZzaacN_OLMw}Qs!F&I=}QWzH2atV>dqAgYRj}%{i0psjZ816V?s}UZn;5LmV8z3_^T?nK2UP=z2(a81Y;-|74kI<tTOgnN4u`@tI5jc_M6E12tst<h%xglMIQMv2u_Ja=TtR)DL_1Yqp#V%xNak^6dLy#8<G$v3O
z@lag#9TJ7W%3X524$Hoxv60Pu~u}lGWgRi_?c)I&_lT&>CXe#2C@QUOQ%oY9%mwm$Gt@zt_~$@tfTWuCA_M??)J9<AWM-!A}g^6RQykXj@R71^3d7XXnp-{)e(GUA6-$5gwkQyxTDsBhRPF_7)pp5BF}w@srfu_
<z6o{>_cH`{ZDf#QA>eFm!tus_ZEYc9&wE^y5Ehe*vFcSqAMq_c;33nZG%w{4ie)5bm)F&KkZ8zVKb}rnBy5pRt@q@nXolQ$f3ae<gGWey~s&?7dX}AT6y>7l^$qRWAocVz*8wTH`<sM&^R2o<*F&}Z+_Fhz^_yb
l~3pDJE4fRx*b}9NjhPwF*XM0XQu06aAknO9H|kxs#<+FMk^QR5<O7n347`)Cm_JQ{UkB!jL%IUn1s|f2Z!<BWRh~xIc05ok|iMHqS?3P?Ljf*<QI=Oc3$S7ilPss<06$wCsdj=G6m71Rgz4eJx@(}67<~POywa%
e0x~3EKct$8j@8zI`V0NUj-=~hJiGuc!qr%dC-+(A1`JDO<r-eWoFPacgzgpjvDu^Sb2cl;bd*MR%L#x=aekuI!JwQ@9Nl?ockSp4@1qpzV-el1|8$H2j;jDO^em3%}^UfU=T==l}r{}4J={9?E#jZTDZK*T&Wgv
e-yqV19q*lJA8E#h*XsM-7)`UKTq#R4>+r-cxX88%v9Q2j$XK6*~u_i-pq3xaO^RZc+nIrwh@0;={tYDl3PtKCk%bn+1u&|XrIqR)agO1%R|gFi+|MRBj?wWDk(7Lt2)&zxn8ZL;n||PKmJX_`cEG!jvG>>XDJlv
RuKgtrFx;=X&N7235r{98Y2n05>7uJ9a*euS*_qk!E&~(9>zuwiCkID!?`)R8HXVw<DiKu*AAF?G*8ALHaPGYEH9v^I&X-1{B+wz=7iR!mWq-2Ea9uGii_xcBZz4n!|_WTzD1m$_)mojG!(MD_N{$<*nZ6$z15SK
d$PNxbIX^kd<CaW5N=kKWoKt*>c2b{&K;Q<-N=28Ghe5tD;7Bew>~}{ySc@u+6*>nK2N&>)4-65OM&AAck}<FaHzHmw{05f)Y6}Bl-B&`${o#vGUo|1eA@q$$^w>Zo-Wmat*EYtiX=!v;C*$y@+=K*j<mt##|w$#
TZib4QgXhtAS*jF0}kxqpIeIjFEjC8P8k73wq1pMc-UgT3PVe+BXGT)WV|QkLB6800L-K^*_+H2AYQC6DbBi2FA_m8oAcq>P7kcN*HpzXAIU7Q==ELdURr<l7Br^{ebwj6*N77@0Y=f)2QzVynHg04B5OVeof#+2
W8J7+o+AfE&T)V&|LiW{15j<LznSJLf>w`0jni8Z04&S<5p<GO{$@kL?~c4CF!m%u33+F;$H%g?qErSL>M%65OQHa$t1JAs(cWl92-!Yt7REo0f~*Zn76AGlPGbA=z{>MWOlhp2j;Ci8^-X+{JhBfG0DJD8!5NJY
QVHMYiAEsnVrHYTvY=V}Auk~Yrc%IRRI!Pr%K(#5E0oLCOhD$|2l0}+_w4MmXQv)6Z$GXG1cpaoB9#YiiD=`0TVRe(r<#G7osH>)tSrdRr7WPDmqy6=`e%1gz3LoJ4hSH(x~euB>jb)wUK|6Hh)cU70mlbv{yfy1
%{DgvXBKd6PrqV4IM(My`Z$zu!ZC5gn2emhI9YEzvO0%2vVKwg5)Ni$XB>S0CD#laB`f-<g9Ps;7Z#2d_Q0AKK2q3nL_X)$j)E2^xQb^KP@|_~@T|YSd1%dRo5v-a`X{)l$A+#zbFFBp5s@#G(rB5mw@lC><6thb
qG(0fj>qS}fMHq@H=at=Ku_`0YL5$4rq5kE#Vo1b>9yFzZUv(KrNFXkrPcZ}rU{{p5<SYE&)k(T?L>-`YjWoUH_8#f6|j`T_H6m(MY<G9tX;jGMbHdgQR?AYgrsv?pJjoqla`q|nzaeIo21Mv$N^cu#}GbXu09T6
pF(Q#RoZg4&YZ^IzL`M#DXWTnC{wBRWK6zgjb38W^mjVC<yB&V(ZQfYXDgFOl>T0Zuq%RNus~53jts`-=Las&ylw?(tF5UN28^*2d*casm;(cR<~zvz<{Lt#;)g8E0o(yBIUl3AU4xB%T0p*XklJiQ+NuB0E&57`
qJcpb*d1WexfNPGSc=T&+a2c)gGcE%B3`c_H+Ya7s-#lklAI;r)o-eQQ$1eoI@oA^MOWxg3%gpwt==(>$>6?eY}`p`Zb%1vIG4NOFNjz)93&N@Xrk;4Z#8Usq^{xIDzp-o>qiFIA1Cx+yg{_Ja<RoOI#g7b)aeb>
!fv8~b3!MnQG)!Bbj`*TbVCS8Bco*yvz49{oiXGeI$DxmuG9>SLIccYp#wSDxPyS;0wVB3DK_gE^;PpxZ*BVt=q)Ud4a5){r)&h+<8)n-MyApzot0OM%IqQ}DWK9>2?ll>nVnz#^ET@v`REuGqT{ff7qj(%F#yjm
zWA`dISg;XG&jNyBL)^DAj6uA+4et%tbGg_bH%uD;0<)2-UkTNQ#x2LW!xCu<J6Yep@{DtGONta60rn|Xe<b52qd7vBOM#sZt(WTgTvl;;S%qSdm`cc!<KGc^+s`YQ{Zz`1`fgjm{$Ov+*$EIMs|5KIn56ynceui
y8uW0y;qt&OJ!%LYh!CJW3ADw=Q?XD8G_;;XpSc}QYJ#;zv1lDI15Fyl;6-ni0t1soPdRHHh!$=FxUW93-6!EGqZ4L9-`S;JjPRq!UhkmK`YZxyht(G3V8BPs41zn7I?}vTo8E=LEA4Yx0DK)nC}WQ`$u76SB7sY
*(wOU3iUtCo({J^La-}(`@jM&Hw#Nqi8*v2x*pAD`|0*VwI+P8=3-0o5qtoBO-yA>$O^no6neSH!bQ+s7|H%?M=cM2fKGYY!VCyWh2W@}8g<hiY<}>9VPJmB($dyi_~HHgfsbUMj(D=p5y%7*9<W#NlXx;^3P}b$
>L4nMxCn%&pMaPpWCZbJycoiQ;M*B(fa&pSY0Ppxfw-3GqRc4L^XS@q;`t_nCZAujq@H^JFN%F7=l_7g+rZ_Esv_gxH`u0a>He^DW6SplTB|U>gIC5%{?ho|!TGeDFlw(~-Js*X=0X+$n`;3$(Z4zFRuA<C=x@Eg
${ClK@kfxEA*Rny7$u>EQP|ljDA1CDRg`y+3BpQl3MM52jzGc}P)^SdT)S#NJ#IT%xzhzVd2`bMz5MqFAs0(I07Uc>J`*6oW_)8Tz7(lYf(C?CIYaTP1oTL{Bik#Hc)g&7rN37EN0-rRv_r-J-v7YiJ!G($FnGeJ
g4^H=NQ;_z&0QzJE}j1rH{gE6&=5I>)KAVx)-{*-l~*j`-I)_hE^0tI1EBSuEJ3(>-w76_vjJ$HA;v#xj1&2<@^rvO+!7Qt)T1ama1W`z!9b^HuUyhbct-UA9f0Bo2_BwdE72_13*}Tv{U!h>K-Grl3?@}4=(}aI
wE`Kddtdl}B>I1Ve+CMJeOayoz0aokQ4$B*h@BYL+iK?k%6kg)GVX*SmYtxioRL#}7Hztx9^z9U7&ssUk;VPEN(I!I7n)#r!Faed4lqS(EUXBVHKk62t<)fOxI}E4kRi7*nXC$~9{!c7h(mm7ANCOXDcpL6o%;AV
V>xW@YJU56!GtI#B3)<ooLnlIgqZ%PnA{F;QSK4kZf7S;1%y`N5tB3-V)EgoFz=><Bl&l61?}JEOnC@wDF`*MpCw4eR}xKiA!UwkD|0mU08gOe@V~>7Sa(QF{4(_S*1Dgb8WNBj*1kPoaHiF&<B2t}`db?$)vwKN
lP16N9OTtDm7%+aEAVYkDRh5<eEm-N^}x95*nm`j`AW_buf<Qz31_S@sJwY7KoiIeiqlNi+<8$m5`8?d%RdircRLOb!v&RJzDYyK1(ibjTm3Cw;?jQ{6^Y~>T4}ygZIwgfCuQG+c^xToxOSoqX4;sC<_fcF0zH5l
?9Bu6H7pvN51M={LDIDUk^C8GRnXbA_^xsDnay?W%o+ao3r=`_;RMB6P*Gg%+%tc_rx0rt@P~hfI}WXC`SxZhTz3}&r4A_^`G-L$o$P)O!TR=oPInU|z1_i6R7&m#1D42@|04)D$I$=t*Q2xG2iF{B9pKc=P`7{V
%WH3-k!S&m;Hu(JTJ^6Uac>LkT)sqq{>OWkzgNh})D5t9jJ#(hioNrR^2=QTF8InidYG5@o&(VAI4Vx%A&TrTk-^<)riW`N&1v>1bph%L$#ki;uY9>qqLx9?zR-IF@{5D?W;)%)VF8r9pMMXxm+!nj_S+&}ymWz4
>iurNh|fx&U*h~Kx_<a0Q0`NSQCjY=B@Be-_ljCFW&Ze+8{Gq!Q{%}*2n$AynY~qWR%tiEpIQ9U#y`Hf<vHu9VH0)mk4(uKptJt#L$@lGn@EE#rL#}R=L#&#Wf1@RAXxnPr^GcSQ0ch(0E0k;c`||UiSj*aJ<IbH
CZ0mjgKqzuZ|i@qYAdaC=ItXi*}<h=T|MK~80J80TZHkv(#~hg3`o4oeiH=eAm-~JR`eTm;9C?4&H7YOiiHvu_Pz|t;owu^z>9M+`=zsHCc8iljYaGKaH`BT^GmyV?$k-A^gGdpl3QJb>l=P0vNo>$0-X0s@qbAo
n&IUK+_xkuyFyKA5)%LI9p+M25HOMbp8vYBxzl~fufay>jxQK2TDuF>TD$Szf4Ig>gyRnZLZeN#lW_Ey`O=!~aiYYp)_sKQg;ua+28B8JG*Czs5|+;ROoQAOa<Ni6w97v}Thm(zsh1bGF4eRldOjnu{gZ)F!5wP<
Wdi^&zRG2KMtw*pj2f@1n<vfCUOyfel3sdB-kCWfcVjLc{^|$a1`3as5m^)!m6S^(GpJ~Iv+hGqF%?R{{AvaUTv1&^^SG9?u>TL?<>SqVWVFS9-gng3i5`qC{PHqX=2B~9yM~z;;{dwNGN@oZ{{gO~D9kxJb)U+j
Q1DnL;I4j$*CDJuebHEf49Ex!|ITZwTDOYfH|;vugrf3XV1-J8311s*4JV;#$~4|D#7tz7l2kUHMqyO|iScaP^^rA!!O~!cJ1`DNM!^#r+(mvXp$BVYgJnKSM&G-TR|yvD@io_kGz3;3ii)R6r9dW-&&&|0`%QW9
j>M%KU)m;z%AIs~uo7eoNpk{@whnZ7ChD)i)qn>Z!5a+F)33y*>kdykiz8~7Km9VZXsyIZ03r^<z+$Hu3@je2KL}KEfb?P4GF$)fgbSYdtAjU^&Jgdj7(|F!d}ccXQ5b8$I**2ErLv~OMv*$HchUz8GeAXWD6qfp
tJy06BKsqejK=CDLxe3+xMX(_n)XJq5T1sD?V)B*{fMorrU^z7MtxM)qJ*y}S|=Y?5aA(tfnKSowu7yMei{+iE1WQe^8Ps)P(*@?Ce#q9L<NdeNG8xpAJ>@=2ta-aM9T=Npt}OqznRALK00lkIqRt`e|5K&T6HN6
(=SHvC->6z$*c!&qVogMhOLU`q^6e5h(Cfa55Q1pA_vQ%{B{qAnZsC3c`B%JR()4kec;P{Z$Jq1AkYy8csF?EE_I+WSzL{ja$u;xw)%Zmqq(-?`t(Mpt1Ygv6+}KWb3g@Zt{KS0H7b>WYb67L$3WIiKG`rsroNB>
edSWV=g4fe>rzb-^e0#^2avDwEuvFMMyvX7z-{5@Kcf+BN|X$P0UEA@>zV7`n;0k|)OnVf!}Lq&ob)%00~E9v><sZ|I#tk4qLQ$BOaac*`%y;%=z!w2drx3NJLWp#uK&JB{I}ivt>BjA0h4+tPehAD01t?Y&Fx(M
ZVS`OdRZ1YfThw8p#E}_f)z1=vV=yiNy}uOiBpL<GQ~<{_7VI!=RrM9^KL0$6#AEk=k&JpiL$5v7F7KR7717%Y9U3n)&)D8oWY^x`#rwrAc3o<hD4w_e8*>jH9P@mavdoHg8(vzfc^zJhXE`g<L!O4ZwNeM?fb-T
s&8$V?p%I%y4D{Y8#N3*d7f^N?&<gA=RGtI(hhzgzSg{}Gf4f75=iv3EjXe7zd|TS;3VLHDIufi`KuIS?Q0^MNJXD-R#zbPP+tMCTT{uKbRgWtNQB1k{oP98@?x=KGTkh<Z&$t>ez}AM)#O$yvTz?Yg#*oT-aeDS
!?TDUayAMM8Y{jkU>86o7Kop$0~u^4hjE<4pFEmQ7ss197lu0Ee536V?A2cYISdujk3N00vwu7>whvh3+Jp_Do*E7KkFv{m%qedgGoH18=!!N+L=Yl$PQY`BxdM6~oyWj1Y2<Q)MViyfwuGzk!))BQSoTQWHM67e
VIv-98mUdtaHC^mtM6z$3S}ijtW{riy4Y4H9eDd8RMcbGgQix&Zj$$+;}D(;9IjNwCdz1L4u*oTR3_2N;LWfRA3y^;gd=8?#4M~NgMhN)^?TXUeY^1*1v}i9<BHW^c5c9`{}8}S|H<*<dd$}UvXt({rdqf;1Kw4H
xP$d$560P+;2UnJWVfzt{<2eSf?v}xxhzD`XlQ6XNCOs&nlBK4bCVL;_c_nw(=ueFrbpYynbG5BQRiRGKX#?{KVO8|v}0-}7?`ZC!y`<yw&vwJp|Xt&f=7B3MT++2hU0mZS_g(c4gMQIy<G1itDk&g9Z>;z5quQB
&R;xq^p;IoaQxq{{Tb5#9nhP}eu^E2Aa_O>epm6XVkkUK6-QgMzaGv)C1DEi*|qbOPxmNFiujlN*|imZjKmXs3}3yd3O0AaW2mDjfe7Gy_^j6eCbtq17z^01u_60ypTB;6(?boyuN?IVvM`B6J^f3707k>0f5RXG
mdDy5Jr2S+ll@&MZeti8z*^eXleKvk?+bdSKHanTwbYlS+qeI>?<X0{)-pS_L%uYXfOa1e#P=|eR$^hNii$Q|0z<$Bm~1?mM>J9>R054n%rWwX)W_tz9Pm(3MC!O2{JYQvCl7?e?;v1_bIvw(epFZezta<fKMP+~
qPH)!<Da@AWVv{#ZCI;8EI(@y#{eq<%|I^MK%?p<Of;T_B8dPVaZhdy)oKb)K0TXr5kxX3zh|fT%Zq@=FU}-Lx!?vD%#W!3V}ENRv^uTElE8|>Ju(I9#?gXTk=FV!RQ(kM(I&|8l@z10fj}Y?55hL{fRKXynoj{-
J{O&zZQ%ZD4)K7}S4W;48@OLPybAo)RHB+)o_{jciCj{?A{i|od3#bj_Az|VR0}?+5~VD1Y036a0yb94-xvcUSes`|<4&Z+5xEzGtK6o~M;O5m6e9=CU~)+e3Ub{Tw2+*m(&8q)vxkV3+D4M(lnU8<f{!^yi#2+d
A>}w*<QyE&j)!Y>YfvJCH=+B`Cb+$&bvtat?&XzKoiz2qBfSlCQ(&qj3ScFS+e0sE?&$jxSB`eTvAPP+qA8&|yI$p8T`d`l)A_lO@ik5-;eVBh&LaYv8e-%!`D_v!!v~i1h)l>RUi+3xtdD%K1&ja!=E+%N7LIjm
>X`1e_3?e;Q~SJzR9RM0V;wyF?A`=Cvp3g_K7rcd>tNc9hdI9|>c)6S+XZ`GyFL%TyrY1*cz(A!6q^P~-v`-O+p~#SFi)MRUnsM<PMD+W(%jK5LYz(EFmPROfj~2vto4n}VhU5qoB32nM+eAmp6w)w<&!Nqpt9sV
V$+Lh?p@!eDWDAWMVg!Cr#%}dhP~?3VErCkO{4$Jk2S8An3Vh}?5%i-xcx1>9V!3voypdPqDxPDFTfFaGXjH9b|Jihtae#0@1S%2m&&WKi8+Yp=F-uC=V#vpP92lVDP!x@Q8eX)SQpfRk8w$c6x_a)1hbpg`Zk{A
@ADs~n9tT(pPBqcP$=9C>AB?)j8@C$^<cv@RfVQ==ogi>`+&h7%$Pp;m>K{=4!(<u!qX55|A6@GA*H8fWTrsJsx&*0(0dK}hNEie)lYQ6=l79jXI+Q0@xdIaa9!yGMmRMs^<5mPPc&@h0W?DNP9Bs9!c6APdjRBb
;G0~S1%e82f0pF#6V<tYfe?Mc97Jm%u){w|0gc0uf~r5=x<dU=<<IiUeJ;PJ4-aoD6P*J}*R!k7*v?5IQ9O1qCo6zLVf({208&E|x36>zEFO9eL~Ia@CrY;V*mdFDXn5c%!0m)1QY(Y)-8Z$a|6ccxmH7SP>SCZ*
xpx%9L(%?jaBfn(mN9*kr?3_w;d^-kiOu`oeI6X~Ty(FA;*SC~-%)U(H}PTe%DYkZ!F^;;Oxhqo-=WU$kv(J5fB2ic(4<*H{rnF!aP%!y$BL-%eD+4mDEOL@`DAsT@%8Ba>}ALT^tH|XcJSX}&gPTh&C|=@fZpB&
t_Gl8d%XjXPF$iaxM!ciX`u&NL@iZ6n`z8RvWj!;<Hwr=`y3b^4xYo$B3YTe3)yG|Oy&?U81vs}0l9n|DJD>VIkOh(4qMECs(P!Gcn#=so#aouLW7-{`oF)GES1ID`n{=8?y=_g=$hA<>8mI+;PJPk8CdjTd~)*S
Z~*UZ!Q+FTnc*g_PZF#aksmia#rv4wkzDY5!{Lw55KY-PBmZyU@R!$Jko5Q#yt~Jb(lK8ia7g)}mXAoxRwqv^GRn9(c8&%{7gyiUK<>%Y#p^p`AWb*@cn)YSs&%=%i>_6i|MbTBYXet!xBbOMXo)F1dV-y|W0iod
__5?9{Z3Fw3&f*6_$Dq<EQ5V<9+(ffC*7YAx_85T$eg!$96k#Bz{fma<b5<p<}EF2%Y;|1>=Y426uQFPntzdgYr-ixlUj?bLxlxVPRwyKkpQKu!tMSK27MT5+B(96Uw6Krn|)Sr8qPBcSs9QEkyn%vsCh>sGRfpX
V-ppSa}`XQLVG?}%NZ-d6B169;1P9OWErJQ5sd-gGn|KXGO@xx?3P4X4|#ZJ;4yN3-b2OhieLlWDYpAta@k!C1Lm*TXL&d_Fc8L7u8>&SdII(@k+n=c1bnBzW%|~1Fj8CxOO^<2S5iX7B6g9dGk`_vvQ7~%`r#_K
esmFhiG;iFTS$z+wX!KP9!tenn203Z4^$xvX(fogPYw8<A-(A@pzHu!sT$RuW@vP&v2b}z-^i6LYK!*M(SI_VO}0N$WmbU7J=Ox8&Se&V>HyyO#W)-T*Zv=jq+I4aPe2ub1vOJuPE5jprS!?j+%$|{dE{<{D}2b`
$kR!nW4_j+o|blatWrjUR|fHol+d!b>SNRSW4P)34%yQ$cUV>YeQGl5gl0470`ml1g_!ako<#a(5in6AHM`<hf*mvrZjJW_9#}$Wz}Lz-6|Ltf^L{7&$GG+e`@PJS%pZ2JZEm?`rWWKPI+PxL?w#tNHV)kUfcM0U
C`<%mNyJ_%RwR_<-P18KPay#xZ|}e>Io%gdT^$-*I5UTI9(#@&<Tk)Sdl>%Vw;!!LqATBnh<yYA7sDq))c5e9+$oR4ceRjvk(rd@=^tro1s9?2B8-{w1CGe#VhtJM&i)N+ur4sM`{m(MV6d-kx?m+0eRb_=P*xk}
!MQ_qMe?^z_UDWKuH#^>bZS^S^%hlMr*qS(1=Y4IAZjf4-;8(mB7iHEK)lw%CUctkB3|ZDwwysgVK3ptKQk-v5Anbu3b#VXL4MkD2&t@c0W9BWNZd;I#TWBp2=-iy!oXBR(H|QAKfX}`1^>v`ckxGA6X{K5Id~l5
&TV*gta-2FJ-)6Uz=&}HaPugLDPag?W{5h|1ap^gB*Y@979YZ%nY3r7!XnjOxR8kq6E+L7v1T+5c;vj`7fpz<&C**pucV)Enn#l9XQAdt=VE=_08<H%KGGh7@UN$2F>wC0q-D?@ddK2=9v|LSelzpj(|`>rOASbZ
l(m<z&>N~qwY-2=0~{!Xl0N*0sdc>_k3TVchRjE8{CI7?Q+Z0?T6cIz!F&BOFBqJ7y8ArhSvXQO+6MdzgiW!Rs;`6A)?{5Lk53|$&F$9F!98%!==xMueglr9*}ZQfJXxL@=8CMQe0znFC1F1bK?fCR!*_WUS{_V7
^>|tGDg!Jaf{s-5xZ!3@Za#l)Qa0s_#o+N#v-C-^N{;L<oI)B+w@r$2xubOW?%Gc_sMP<k<!=xI<YJd#u=e5@3Vj0OT997^h#;zDA=N_>XbXf!Al`lb>x7TUW+MgqDQD$fxL*M2>6Jzw9FqZeO&;rCIvjmFwvbxu
gO>V@vt@y2Q;iRw`lr{m*B4>T9C_kHCc78}WHN*A#dSgt#rFY<2r|fF*L?c{aF>pNW|+GCJABi0RgFR=fN>&`O+}k>B~ZZRza*Y}mD+>?2nO1pfE*Pm<-8oavl@DN@5YnJ?K{!nRbl$xGuZZ%)3-go50f@E+;Vc+
ltmo9PWtys?uqNjuJ^ZnV*tHD%N~3G`XZ8tDPz<cRs7FW5Xzg%?Q4D5oGTSuQI_0-vU*oZ^Qq7>Ehcz(YnK>(JH9;|_l4T8x#97o@>T`3918cF`)Fc)B+(bAw<H7Jxb7*l+4p`VeV)~$3_g2_fk<(86N|%r2h9KR
caL;XFD6|n6kIdj{zx=?%mf)L$6F7r^ZseSSG_<6eL5)Q3Yote)c_U9tpKI)+A!pYkrNXuJK-r9p1agHUR#*fHw;FH2jQe;V!Zd(^U=hUKL6;j?d5%srM}nTX{_GsCigNQ2a}rkU_f|G2^9n{N2@Hdo*5=PSOv<`
0@%F!)37V_EHpJDg9=~Y4w9VXqi^yOVH|5qQ+jSL(UN3M6sF-OEPPyBrA2!Y;9-tDO}q17SJy)f!Ygy-Ce3Eh|0uE)@LrF%heuWf!}IwM?vLwYwxf*$gZ}B>hyF%$;KrePn5(@y3wwzpKRjcaUr=crrJGN3<h^5Y
p2zMK7~9Rmqn87{R`?Ve3m#bsPOYBGcb-W+`R#i_ypOYfD8J7&c79%0Eu1<Y`e|AsLs+Ga1VE=oz_1<K8Fc-ehR7I{K28>gZ@o1nOG-Y}_!}q3t)n5E<=ym7QafU&EnO(SK2&fx=ueC!Y(00kS9=g=Z0vzW$E5-v
HInL1!%C+Bv_ON!zWmy)DOPGaChss!3?|nm24~-__Q6mj35Uk!W1l{G8s<m9e5d30N4rn|Hk%nD&|S>iaB+<UCA@{?um{QC_mG6*uEB4cKO%zt&hRGmsb96|fiUQtwU2`H(P~%A$Q$~d_Qdk?lVeHk`i6Hod0B*C
JwEh2e1kU$VPs2w(3F5IPT#MXPdFaqA$rRn>%TIyG<RmT*fBCn44BnFIDgyq;$maK?A7))KpU6F!ecTB1k+n|>;9wmB)yn^_0@Et1%L;uQIBwKnLZc|Avdn%4U{_v*{<l~>ou^=JbcjowBTBLDVpY6fdI$vmOgRD
?sx;yosp_eWa}oW&-eZnc$77L>@}{xLNEeXJ_fG7Ez>u=^~2~WB$MxdkyZNvMj&<K^4>N;H3d`kqWRq9DVQAwJK~xh2oGcNQ(UpUH<r-N{T=rA(0n8KE<`>;xNsXl@{-bG>urf%@ZF=VK6uo5r)naVOin>l%2~9%
WbmyFFFu6tUhN_0w<$7$a<}-cZ&YMC<64dt4yBmIiE-}ez3As-|H7HkKL>6E%;LoTdQ(t#&$l8VRtF^daody6ml`G}Ty=M*;60~fv0((Np?XLT7j#f?wDpoiVylPcSu?G}i*L0FV+r6BaiB%lR>8quShhv_g9FO(
NN_Sz<Xd+%juIEH2p*T$jg*|fljsYFT_<2D9gYn4Z(WDzmH5S*o`t=kSRA0Wr8^S-Q;F@{Iv$617^HC>AR7RKd!eh9a1&p$?%$hTtEnA~xnD=Ie9zkQn_Gja)uqvoF!$C`U*bpx8Xh5kKi|9XB+^QkFn)>6ev$no
+htEE`luAx+p|9)mrl+RXHJ$aE?+)=*Y0>-INsc<4|#`A$Ib*NdXiG!Kz}s8JT~fha$BB^CLgloXBXO^y8*8H8kQS^ge7Aid<-SM52KvWJ4lBjeSagBOU#jaQP}%;mq_Td*U#N}i;#~ed|}Hwqz#qVbA9O;%v6lc
2VW)H9*&VDg;N_a2YqgS>+ud~Z0oq#JM#jn;I0N%pVf)6KqU>(P^6;Kb4dG8usN7daJd57dpBY&u>r1j_$6F^bS*)J@k!J4N`l=v^n4<$xiuN~2Oo}mpY#Xjik{8Uucuy6-vT(6=30>!sibHsfXl7^mwyFj2jR~>
1DDPBY$qO%CGtznsb4*-JvXx6v`&q@iMvN?ItxMj0$gkG!qwGQAYp?L5|a6*)z8T0Mj0=YRn&K&X0u=Z2*lU8S2WSYYHG>rcw#Gn{UBL<8Qj%j;Ygy`@ow4uYEf|CIPDwUcvIK^(jR$pC^(QV41;HLc+?-Q*^&R(
2awcm2cK2gM!Pd}?T^5A6d#f=DN1B|mDFLj{~N@}I4XzK1fltfoyXG!kW)PoHNQ!<R)4tXEIR|GM`V4YhBEkU>K*UhI1+$!_Th?>BSvtU0{*HF(j*u5K->t}3HJDhgMflJU*<`7C1{E^x}TJ|J4|2=yrRzBKNIX9
*Ma|aBoq!M-yw=xteKuQL=qcI=Mzuk<)mug$mMppx<qsq3i!Ms5=fu;ZdRlmcO_ew7HSXOtPT%NIM%0Yqk}GT_|k%Si?^;e^&gsoN2SeY%$=a>?g6ap7ST6DhfTi>mSDSn@k}gh+g%n}0+_tpSMqdR`f}K$o2ws(
%gSAQ1rT@X3=oYKia94aBF(DoZpH5S<4?>%_V5ZaN$=s>{LA^qXltkoQjr%Y<{r#6`lo8D^u@2A!uOR1Rgt0N@;T&o{}=6VZ(0*S(p}fcTrPHa3_EUtN(*SogwXS{{9+|#vlea_kEUD>Bjhi^#f95X7j8^$&HSNb
dZ=eko$~LE%s*L<=}_KtgK!*`dI63{;hE6N2rmAH#@whAYlNfs&9wD4{%*YZkgnd@cp8GmNyMy63+wDfq259>Xm^x97~2q@)Hu=dg?<7wt`cjh->j5RK+6YnsiUO0GN-^fHC9+QIRQ(8nZw5?Hv+ZE$>3W=IRlXg
1L4kxiRJZ~`UQ;!&Osx<9S{8zg96`<iapL(v72k~D)QE&HqEF*5IYJ@o}Hln(1$Tvby!;%seVTZMI58vqy7EI5bo@mb}p0(N!7s3fg)Tgzfv$BW?NlY`8Ij!#Bu{MN$ixll;(1^R%@0h!wQGYY*obU`v5NxAd}r3
8BH5v`E&EHrjI$E`xdpj$ME*rv<H-1@E%Wl$Ds0Q#G4F|^0csRAI6A}e~ZD#r>Nl;@NXcM$vm_KRB!pr+ACs0|6LoxgC|dcN)I0M;n>lF)4UG2hg<jj?uQ~Ac>Zbxpyo%G4Xf5kX#$8I0uvP$#U{6XV8v_;fUTf)
IWp^J`9msQ>ds)zo0s9m<*_wwd^PWRH0-<ui*K&2=ST$PWZctJM<Y{?IMAbTeYF^X7}scT=9tlpeDj&BN1MGOQSHEz!*uluu~S0p`mdvz6x#pLUWwWV1}V>1#=9zP0c&BZstI<?Q`Yl^6OOUu>DqX*Kv)+YH4M#g
uBJn$UYNt-q4hgs-j|ldLeigCH~gYx7<?Ew)dnv5{RL`WrN4mhNpLx28)Qp_Lg;8D{!n`XzC5*yIA9}EiliP4$RjP-<JA|0tE!47B{;+ioWfLZQ!HZHy%3mwmnVUtg_$t@EPWMfBM=yyfO$VM?DVmXp6H-#>g8jI
IDNj*>=4d8YY_kwER_5O?qd>-);CDbhtEa2cF%CLt5OPF`*&v`yAqIUJ*@*SJNz4;pJUyp48j}Oat)YT`bR*0;6yX8B_h26zLETS*P2$K{177bH^_lvxg#k)21bB|M{i~jO<(|z?Pu`GQQbQ{puc}ZNw+9of~%>h
s@zL~GSg_YqU6is4$f5b`2!)Gi%|PS`p#OfJ%d=9gcd<HM;(K+$K<YWHBIn+8n#=aAq_0H3d|z+b#miK?NsT*P%Ne|wSsf$Ekfy6(yygL36~}LyXVS*1<O6aLUY+p_*a8PpcKT7DQI$oSId%jb^=;i#)i(xWN8Q*
7h;o+#a$sOO5F!r<NIn-*FL2f_Vj&?@M5{ZtjhI=2d|CsO**8PSA+M4-vq-~r`KnnDART6k@Uy_8>%=XH{PnyrRYEqei9)pB>kC<`~NFC@257iG~fSl|AAX|XS&+~5CY{KP)-PClye3oG8pHKu`x+PSwcc08!%4T
n0C(CV2ran%*^(5Pxs8uY|m`X&hFOkR_)Z*y*&5jH<haNp7WmbobU7bp7*?uvb*u)zUy}~T`br_9Dq+VY1MIk4pXxm6n6281_ksiI*%GdCtE$2j0fQ_6KJ%*>sOI|<0mo>XqEB7rc1)_tSacO*aQ|#JX8aDkoO@v
9uYs)D#CugWA?Bze5p8^o_p34y?*QEsr9L~$hFB#A`704#2moZS0{nW5>Yi47PNP^9fld?%acGTRd^`r7PyFo{kGOwNGh$pdhnRgdey?Dq-v_OXxc{|Z(2yUlsq2)M>bs&Wq7FI_{MZT^#GTF6K!44zNu1Zr!FL;
k+DMG+tgzoH8of)ttTTB+DG>rA4aaVgR1-?m^}>#>*$1G_k|&%@r%!V@icC<Is@6r?i`@`&%HbQBKJD3u0DE}_ksIYb%5A3aXp9toGxcA5fF_+F$Fw&%_<oj(68wUwz42+>UL!+>Rrkg+ii()w8`ip3s^TmTvMZv
sK@mue=)2F#NE25hA<$DDUz?NeSvl9^nS@cSWRBMUh;OH3ngc=Hv2o)twdy|gy`y|Rt+#_h^{`md@D&7LN4RFx;0Q>OAQ$4Ks~?6_;a2U=SPoq9|vqRjG%XGdQ}iVBPa*?8yG`Eepd7?*sDQobVIPCUc2vPu-%b$
CZ5C6O0<y5VhZ0>U*pc@R+s^VMYcN-<^?qz+KK)v?nHdzR=aC#tS_7KDqOg%>KX;2>A_@ADt~_w@g6<v)2ri=@e9`}C%kUk0*tPM<=Vv;XW=$HoPckhrXn@__}lyU!pNEXY3Z}hp&|3HqTo9A$i0530W6h9fO_Cc
>P`jiffGC)z8h(JIz5qbXTB3GTWe#1p<(YLabGT2MZN%z+lnTTo<46)67+W@9m=*-8sl8I!gr*RqfxE~2cX^Cn0MW2RGn+gL<f@-i~feu;F!TR+WFMI=&`<myzlX_JE%Qx0tvRcKTCl;`0(9U-uE14UF<dO1ODAx
A#sKPEpW_!V^<~mm2tM8JgjT5n2n%sMQnar0NR^&YCr<LQtM(j7+3+|OM3-(1z^89aPXx2d5zBoT9W1N;gpmiT_|SJaqVAh)wj&?cU)7+#B<%V<M3)=sR}RBcTaMC7xS&5tHG{7P3lZ(Bwt#59=?+|>w%rMdHjvw
a~333<kn)J>MZzA7Df+R(@}f6HYXqSJSn6Wn_vXu&@|8(HAAv9PGY~Do8r30gi<b_N@k__7~m|krP3if)QIHL0f-NSY8)Men_@nmj19^85&>MO|D0AQc||i)2gV^j6kp4u_H&$5UR|5Ip(_d9R+ryn{7oclq9-kZ
A4W6VnNAx_v*T_0+d#QB57CK7H-`oic7cjMz>i)xm)wbDUO72l>Xnbqrmii*iK8Q_`#OO6AnYkG3lSDkFooS~3NS9<;%yCWpF%}NnIKykXlSz^RxjR!<r1>;ZU^Dc<t*YrdZ<$Y#ML$*w+ITsxnlp|bjp_Rb^tR9
FBlqtBb_N{WA968JQHCI=0`#|-HsM#kgkhb!mUGjW#K-okFZh`SC6LP&WFYL8|*?FQOc!J=1G4c*q_+&oSJL0#P~yhsKk*fRXpQZPEWs6UZGFLPIYIN$M?a-tyhwZ4|KzZSW_2NaGsMg@t%7C<$L=$lmFp4-Zb7i
+4kShjb3+BnTKHKzSdlhQeW_#&-7Pb^h4X=oa^>EGtc2Vz5fh$(Br)@<<ZV;E*{#no=w&QiwDlzbx_wl+W_I$4S9fMQ~IH5esQXQ@otPCYyx;|z1IBAx+Q%O{Ez_njSGGQa>}z0KQSpyr;9!AxN0DR2ou1;E#vqe
521j3G#DAyJw~5zz+sRL-SZ%}$n>AhO)re~{JF>WPY}03#*|7c5GU7bx&3Ux`*vBES_FO(ZV&t8fDeTlp{cj6=suh=96TL>++b<(^|bp$wAl|`B1Pxpo3W+?Lr+c(%jLOv_*B-=kz5$By?+`}sl*X&G!5-wT&ZjU
`0)ON1RKN_YhDQ6dY0ZOTC2!D@<t#wXX=21W6-+~e1C55ap)l2cfHY}c4+I{{2~JO&D`>0r(;_0gDj4NfqX>|D^B-<3(i7&i_T$JZRk>lq3H_={Zq?fZ|TX|#?!{Z2QMvFd&t&ig*p?sGmeSm<*SK=APUeJ9bF09
k2YKI(1vo^QJf%NXd0bHj~@T_R|K_K9XjwBLNdG$KAtHN9wN?kY~R<nA^_y)h#HnoyQ|@X$~%tYX>P=Gb5<8T=njQfi)Y+k#Q3#_nlJk1W=1bu&R!qWze+!Cv_eC8C|{~i^rp3^n^xh1_tLe<?Z_acM9Be4Uw?CJ
^Mz5cV?;d%ugvUgP_7XEiOKPEDhQP<o*nQlg1KYFJ!cMu5qR#ghS8J$hL<N|!oy`S3};)rCodzox324A9AAdu>W_|Iuc_m(17R_~zn<4VT^-BmFMgkLwl5AulLbTbajZA_y4Xc<cqbQzTZSgT3_rdRi!~G)wda@4
hFhQ|<8fVEhV${!_0e-}B%m=4x-Vvu!<k?K-(CfFz=^bsb}F9Wu9?y!@^>SgZJrvL#)0?n5RwLkvMAWjctYPmsMPoCwt((zj>M}!;ImHxDafI1!{vI(K`I@b0BsR49#ZD0=x$Q6{yBRvQ@LU6XJ_+JbhTV)HK^4G
f^j){qv-=o`5TQo>Dr-^hB}>CUqYN{Pqy+=$#c-S)zDzS8EswnSyv8R5mVtkru^+!AgaO)*}^AK4A%%8`~dkpmSU8@=8OyD2<*XV-?0=Nj%1OR;v!`In480H>x)icU-+ZoR6zcFOV&eY@@`7O%Cgj)qudPf3k}_4
umW`rXPNygsma03<nY>aWkBUVH|I}zB5I?fI8`5x@3(qOS7H9f-TK7wELRSTh)U@pk085m)|tZK2nP*wC={T+t|kE%KA!$)q~p!rd{-0rV&!AYfPs;|t`WejJsn#rPaE$;BGHu#FU}Ek{eCiuYag4M((tn)<_crp
wQUDh1~6<;w@wVh#}RaYuBntg!;%li+gAd<<YhZ_nP-LBFI_iN`OsK2h~r%b*bD2}k8kl6m<lf%{Thuv_{|B}n-L%#eVsYi5-Mwx!v1^bMG!68S#IDjl6ee4lgTM2V?`vwcQ8cH^32^AUjdv|){RY0F8L?14TVD`
?@YvS>p+G&9GOrg&Y&g&SA{UgzY-qV%xt|!k+GF@uIY31ULxwps>+rBK+_w+@XQKlf`F@nBXL%-GXqB4vm@{gN34-@Tc|)&k^isIM<sDNIWV$p!$XLy3zX0aC*J^Qhs}3w`P_M(GiZzSH%v~tmCK!jl8L3KS-6p1
lSv`p1j-T~s&#vaFR-6*Z{K_%z_%}e^)HpA?<#bHD)NJR7;;`SBf9ulY|F+F9pO0!WGuEyq<2^Q>e6nPPDt|?-CVUkV;O-nzzlGpUh+yR83LKd1X@ku;<WN?{_I3uV<Zqh<WH?s`}$`()(Rt+0(DgR%Y9I~V315+
A6=S&mAOkRFxomrWTEhnb_?{o_f~GOs2&*ofl*s={jb$P1I^$|Z&}$ZYlAxi8n%cHvNJo6ZafSau{fy9hk&B(w|-bcKY}YowmzRr#ldF_1%{2WxYn0^va<5!SY|MlT%8_XS{!*YT7XBJvdU}%Oq?$O!TU?!z#<d(
V|Qg)B^nPjj4@w1r6lZnvx|hrA^n3>d^<RtlepwJs>!yah>N3n6whtQ4;8xENicZ=JSPd=dJ(t?AS1wQi#^mtCt<Ug8S8URgwqSg7x7HDJYz1YCMNGbC=7mD%0~yu<0CtYHSla_tLXE=vR|GoH^@W`nX#`Di$XDP
5rLDH<H%#*U__%KSldI&Lfm;Mg?lssrMQon+c|ZAADHN0LLI2s_-n+>=#n|GMMW{sv2Q%O)tqs1W@-!bk>$u(YOJs}X7_9J1NU9w(c4pnQPDtlwvfNMc3~rUceL@!C}J+2uSS%_)q!Xwq$ajzkW5ri5OHU5FK|>e
(S^l9edO&#)!tP3X8HExoi~rvsnbqI%X)DBiR3!72FNrv`Y_PiIK12Gr_`NV;6wsYMC{>uIL<|Ga^0A_nNHyI%LgWJ^-Jm#ZCj%C(~zH-aqw5xu3R&H7$5tjx=jFO2YBI&DP&M~qjAVp0AKbAhgk<@hR3v1NtJKh
6HM5PBYIA>@?Cp<PEPIv&}h<O4p21mdNGsBOi(>H%pLCq*1o!D%fy69&Ie~HUYzL}la?BLZX_q7zSrjmoXaWcsrZ@5L-reQGCp^AF_}~>NN_A<5~~B{n_mmwQ)*FwZ<cLRdsH}BS-*4vcdY{r&U6Wd9--H$&M}uN
VTOs_SU_`FtAMFJtC8#Ne}CYp6K0u*#HCDa^F>Q^cIk$VG^E%Fj9!}Pf#-Tb*JUW#X0ms{(G(cV`K)1IXmPV&_9*7txLR1aK!!SJb9OwLd$$gRq89rJ${1@eq0$O_v4F$%B%MT(;WuB8R6?9lsn2`DD*%|vtzpL(
ZrtwbY7t&e0;<nKducod!?M?$ZQ7;H-0P;423eWMGn^@pz(8dY`n$Ss@z$6?`-vg0gXSlvNuI6;aE?nQ;~ZeAeO7EqT$g6AMq8F`Gl2kgU-g5y4b`q*hgfLs_GomhcG#T_jew;!&V-=CTglEa<^YSTsD!Gi>eEWy
Q#tj%5M(=kXqE_dKh|-^VGqXgdsr@S$D$Tmsi?P}1gH3FWIG<BYrq*_wIya}3)m>UqY)hSBGG2@(E|~eYPP`FIxa$8MQEn>>dCh*4QfoUo<SjVzL?0vlYT$X=5YosUT<=0aOzkzJ(F5*9JfF`D|y)KTooVy2rwus
+<i7IoF2G4T?TLV!q-rFuWDB{Pb?9>B}ri$Pk@TwRQnCK`maHb+It8`90lz7^vNn6;kbK*A{zu|k<^*t;KuTyi95B(coUGTieEw|T_|m`E?w()kMDMxf`*YiB9vbq-#LW%r19*HwF~!Qb{n;wF58u&myte^sFnCH
$_|hJ?$^{k9ugK`$GNtBpr=X$R1mwWe~m}&h3wRQlVk!GD{a$nvskcMCD!Xk#Teg7yLun7wD;ij8!)CWEMXM(Yc*HAFufcrO_Z8$yW>jlK~Zkf`zcp4-^w?RKC5p}hScFNp*ePn0&sFPwDO!-VP|8yxg)yIXRl#n
bheXLrz6oTpoNOpto?#r(J5=IMsn<KNLlw-Yd{{2#1e^UBIO#3&*>tTG#k>=N_yQ0Y{U1!C)259(XXFE^Wja%xR1DHjwWv!QYRJ{Tt=VUJjE^i{zY(QY$JD}A^7BcRIk)p8E1DA3V$~`fcd(*npj)QTfx@>@Fvv@
-bP>J_A~{zwfDDF+s9u#1gKa9Rg0&l1suIeEJg=t46R$|Z2D1vhiAwfcoy2<j;G<x87J&xkBl}JZ3D*rIb?1!*%{?j`~GASYN2icL=Wb`Dsr9`f4;N}3#fIZ2L)iC#g6E3jV5bNQe8Qbg%f9~5c|3e;2fUO;RGHP
|N3vNDkAwS4Hz(P&YjBlYPMNDHwM1H3Dw)hS{|NEBym;Z>1p$!YAIBy=V`jSn(zRGZ<PGtp^r?84eFYX`Nub+aZmw8c`-HZp0>I6@~7fcaDF(H8hc*6TocVwEE@qggyXqX|A@GLFu529Ph7=Dfe9Z(p=359ADAp)
LB&^HP=~IhJV3@CaW0MhxR&N4y~hT2Nzai1S6v1igwv|Q?IeuRyHVvuPrxZGBNt+i-%@P?=)c;arL-<a`T$M*V4wp;(KR776@%q!X!Wf6s~`q>`}Mzoc)KR&B)~r@<HIE(N4JvIQXddRwv?ShHaJbj)rpjh01GEK
%y&vhB93C3(l8%6{{p>!M_rg78EZ_~)$az3W_{3+9y0?)D7cPIgkG_GaG(1YXqBVD_!68-lMYB~u<1d55&}5j>~--4_<17Ri>-|T(P%zA-ySLdg$sm*UCd2=CaL}3>R<)zrH->Md;qAKq(YQ-lCfAR&eTn*hGKRY
*?J3?JE7DSo9KF))<!!Mb8|gamSJBaHYH9(p3M|y($`=k@glE(72VE3?~T$EsJ&kIl!SYq2A&Y$46X{rfa;2Ea`l@gFd<>!!!4l>B9Wp%=Bjb0COZsJfSoA85R*vyVYQ8#N+ILT3)jaawm7srw67maJ6BI0zZ5I!
vvY;#&+(%dZY87VuJj|s55v>%7?sOafPaiDhbE4(0~WitFsS#{yx(n60|NrT&QZP_aAH&mOias+JFBf&z6f31M3sL157d7m_&?z&cxEk~&EhZIcU`2DQbVP)FyI+Yzt4GR`}2Z<j=_O37<?gA4Gvr@ja_qIcm?~e
`bn2#FOaTRp)l{NfA@-nnP|boWDR9{;LKitGOnjySSt=^2sA^W#}H7*r*`Uk!gz45zwQ_JX%906*g5P=BhT|bBa-V9Yb^G792A)e{wVu~WUVR?-?;4zz5?6zSY)+sYB@ahb}F(qyawW=!I#N5raJaiKpACMwHS@D
a8P(sIJYH@k}a^8_<XlRWyv=g0A6)@g4V)0b2W+1VtZKB@aBcbnWOb+m7G*RT*J4{|6!-BCU#d9WgY>Z<Pd0x{HHJ-%}@G<Rg!$EFWob=Hnyq-1YqGL_NDJvk`FD?xS)J*RSn9xL=C@fs3l1Hz|aDx(C&F-k8@{-
x?wl`a1R4Z&7K1QXi~+olmDVYK`V<ls${FzCt%eL3@o+Eh+WvqTzYly;@DIv0g)Gdo1J5>c+4OyU5`TXVyQ8+R^XlIr9Yf$MEt>|qZ}xekAP67f&K<8j@MrO$7U$6UOf-tK#4Cu3x<vm)XVMeu6~pa#E(@DJOwPB
m#7U?Jc3J93K=N4oB|z!dDhyU_(napa=~PNt0lZAbaPhx%&3a+@T0Iq0tjYpT0?9CVWf@QTRnNTAr3QTm+wxWGM3v>IGzNHdDn*-slYdU72%v!9w@`^55VwHgdnk3neoaRKj1@|eV^ex;@cuz6PJwnfn>y=1$M~%
{gqZcStx3;;lG7dz<MlTQ?HNhE)GY|SG|mRawWHXa&QV}qZg;99b<Oo=IHQAW$yj$r34Jf(1RNbM$|_({wexgnQ@jhfB_sDwiIM@fL&FwLE@E*5b>gGS%?xSd5Z6&n6B@xnt43g98E!e5FF-K5s~RVpZ(=1(+dOI
W9i4y-r-f-^q57)HNQA<{?%h-$uSt6;og%|ujZ-=L?942<gY2^@4xb+csOq+YUOljI|UdD+Wy8u+S=6*kKsJJR(zL+RcQQ@g)<a{?Gs6W-1wT_&<&!q6Z<wZ*{93Pmq%@`$xLZ*M)OV-65vg@+g|XMh3W<XHWt;j
RaMOqwd_95jV|V<lYg8Gim?zB+srjeT{lx3@LWe=`2?Uo(&-h(?Mftb0T}T>`oj@PQoyc-qS0fJ7<p73hXltTi`|gU31>CKv?9VLxuKc9#av})9NH>%h}}9bNe>nGRQHXQS67qBz}NRsKAt}G6+v35(+guhj1`gU
?l34P^i2@qLnVw7>fc$(iTAF`kMMy-CToQQY!W?3YSzpe<$2wb^!m6(G1b4k08fhtMQeDqaeDh5IERN7_vf^y&U~)My+b0O;lB(E>h>?5R#mbYI(j+3K&UjS(I<(=sOVTfMKZf-2(>j~UNXqGEZ`uAf%cuF=J+IP
th`oz9vnvhAA!XB_ResoHI^Tpy#6S<m4=DindMsLn+|}NQey5rGS%hAF-!^2TqMxRz_U0;4gi+Wi2VXx23T_WQ)~hEQ|po6^`q@udiQ!g)pURW+(z8a_S_ZoHS8AHpqN&x&5Aw|My?FiKbBP2jY9@~>D0o8wP2OC
YFit$Ov1DAMM&h;fkf0#cVCT^f$QaGEtRzM$?VBJ8q8s`pAAghmjZ!pd%OlX!~!csE)EcVKh+EE>Q;r%U*zkyz~?em-AQzgmsenk*Y*8W=x*z&u~Ok!_&NzybzeE=@Ib^#7PLx0@hH#l@i$yD_KsV-v!`1((@}4`
gW?6ho^n(lOl$KV<jNApWi&LEzObVadXdX3ubQUZe2b6^j9S*8zIXCO&HSuvSQFCKMa|9ojRDue>g?;F!VTqA5Mc2FEWk=CUR8^o=OYUXMfB65pS@E_`#W2pHcg?HNMsWUOPZurFNQ3Wi@=U3dvESetPhE0z;r_#
iaK|BE}{ITNMEV-a)cGqJ3hvpb4;a+>9|705$WvjtEv=u_D!!eTxGrIhI;$CaLN#JVwGRPmZ6(I0aG6<f*pImK*UP(luo&)VY68jrecM#2Zxeke!^c1%bB=p#Y5jUm*QOWOvWS{1F+A)yX(2n%3f_#_pWW9m^K3Z
Gg#P%N*wKv7$vP7z9a#|e=&-fSy;#I;uA>~@sJw)HgM#`CiqkdU%MWJVQ<wlAaZn3u~9^35){?tXfRSnun<c_0vV3vp}zT)Kx2pNHg*}j-y<V3VWOK3t|qalx=~5xFs3Ni2s0WIspUl!Fr))m7LULaFepGVj|sS7
@i=;`9D20M0Zk{01~#4tRi7@vWeR4;Woy+=nh@d{l`+x~yF`5e@I_IwOml!}Xk_5S7>tl0Kba8&$$91Xe}Z5I2@Iy%G^;jk5SvK&gV;!U&S)M+vqxz^OAitW<Z1C&1u`atTD1C4$|@>SXp6Ih!Tddt5>;h<M04ym
9j8*uU<)fN_$;4>$zWip*#QTbm9f9ku`uR;kWx;w;g{!P?{yn3tD_e`z~DQ8Bb+Yzy3-;zq!k+1TnGvdV1klWBPH-LOa=TjW~(sjk<>5uA_N)ogO)LASAHCM7>m|d;a7+<S(wb`xpi88HHhRU83#<H1vJkArr`f+
qM4MJMgGd`XS^Fq*bjKf?L6wEs^-3JtfQJ}>Rl|!Ap5_?LJK&B=s5V$&~=i{0!<kA+X>;9rRS&jj6SC_&}fVK0iAf6ERn!h-vJRncOSob&ug;5Y>IjMjX4TisKXcAvc`XZ3N>&TTw$<`y876S=XjfsaY~|)xeXMk
I#HcPcgg3|+_JK&MpJbq&cb$1E-}EuvT($vS1ep3$LP}~KsDfp#<t1h0;spTN6a}B7+@4kga&rvl=aM(#XO!Ki-4o2y&clT0Q3ClXT;jKWg&zKa2)nW=zy@Hlg$ZQa2M|pp}gvZuJI6aA^jtMl3Q2sLvVud5J=UF
dum5(V`M-nR2ZPpfN`YoQe-2E8vi(NxbCY_5X};{=rQGVC3YtJaWyh$6%<FDaUg>R)?OAq=eq+?Yiw5P>&u-|tCR0~A`-J`?dr`x(r^Fd`NzGZM2a9uC5<eie)SPg#?~~Ho#7}CL0ADf+en@SOm63#PB&e5L;LD{
2JtqpcWR4Ie2K8zz*!&VZWh2B2N^SS=@Oc=W%(X~pJPUBSH0FpWDnDfaWj+64r%F>H*B{o1?Rje;Is#?<7X8}GLqn8wSI50o15f6{U_g_Rr>`tdVa}=&k3bVmz@2@q{~MOi3mr)r!~~u=gn^5uDYA?>lY)ONq@a_
K~tHNw&OKmhS(?3cqLQ{AYY{5Mexh_32H<03Fw7JCw4#yNRR0ZQa$B?($YxI(vlV&1~9B<Agfq02XoR1j}!;(_eq?2I8+qbLHUP(-=hy6^eSrEeN;YQ^3VLc8eq|*3^C^xEX_8+^yrSu8%N+<%4FV+wLY$_M&HWU
Y3D0?y@rzFvT~|WR1o=O*h@c8tS4Rl2Q*P!#*vdZUJ@x_x|<PCp#88P&!?2DLgtW|f2tkeVT@+%wfV+;tVG1dDneu$(pQ6)&ZcOG^3=TX5lh6wMaZUDhDxB5o9MVk!*QE<>$gO|)%gp;x!3rYkr5o3F$O(Kqs-zp
i>!Y|eEA0rle(giwY+f;`GS|SoeX@JPCa6;3h!AwZm{}hLZfOYf$d_8$V7ZM5F)10y+VpSA*;!>&>acb{@(Jtpd2_uZ~R0uRmWuJa^~n=Rz+1A3H9=-T^3X*VlefV6sJ00V2Q#S=qVupF@w5<qeORH&2W(fwsLmu
KT<d`ND=F?oz8ae|A=pcw~EBAOxGTUen{`z`y40UW*PM^hXVd}EDdv*n<W5*qj>M0LBr13PkCG8sjGMF)%xi8)E_2K*7D6BiI7Rhi*^|1Gs8}u!ks^?_;+(abZP+F)bJlj<71WpK3Y^ppCI!zgn3H81?vrXu*ek-
-fOsmZD^o7IUct1<0?H*V<xpCA<HOLSm<CRRyeRe>vz;;4^gyHQ+rJCNjzAts%P<QIEZ>G1p<(Z^>t=DK*%59wR37QJ&F+g;f904&P=X3JpkDvC)<6Z3C`4a@>cxF<X$Sy4J@vYVEbM2*wBO>B6r~zw2@hjTBonT
_X$~3X-UXpZvql}k|4)DSO%HYGp7b7wpx7ngi-F8Hu%4m!W7yA1i$zrnfvHNjr^4>DO1<+RMV$M`7+~&gb_Q|1*OYlUmWDyU=Muc$W7PFO(~tb{vAyzEjE_3FUab=;~vJ(+;3yTY0C^Ixed~70i%J*AC%^{HN0)L
4&3Hs-5!+(YDXZHhYW1IemJZyI=O}MH_bCA)7ntNIMp+wd-01z3$UQ&-k#3@XR1ADubWZ%5Z7_zjD)U@AS1A?7YFY)oHrDNK>QB%c#w4AI7`eCvFr{qiy~msr35mwNvf!2s8njXs!na(*6J-Lqh`BFr&TFc$OqWJ
ZI?HBw-Jx){;Pu8-111pVKqgUBJi;FFsJyY)UU&CaDl#`=^1QUI2S&G(h695m@`73Sg!in3nH%ma-U*o&o+xIdaAmUU~zbWdoP+7OSsBUNmyl*e)wlj!<T%h6VSLKo<J*S&1j}G4)wO>;8EuwFzAi;L#IylKzq~Q
eR9D}9=^mpF`1Z+*}Yr$p1@ijZX+@9*fu$}3HCjop#aMYx*&*vqaux{FX^umvCV3OR8rLVFMlT2Vh_q|w*>%SiEz6A*9~h>FRTaYw0V@#e5pkzDkxz4kjPXkHQ)76_>FIv2GyS;^N%pu=fiM|3*(*h?emKwxT0qn
VOL{PZR7oHrB+Ys%rBp+y#oKvE7H(rh3Ytn!eJLRZ>6)CU(<0HCWXK62jVcpUANsO0?j9Rvv%7q+jc0^esDEHMyv?6lW*=DMOEkNxcJ>gfX$Ys#7$ZzGcamQH8N(Wu>NMwY-0y_4X<{}2Cx)hICqL`)byP<``Y%l
@yxv=B+0lL`YHIqXyma%693u3W3x=#fBRV>lK*U+Z#P=(cWhd#POs8<Rc4p5!y8tCmaS9PfwwqQ*xBwh!R$52l8ttlNVvoxOWxe%cfl)X1baK_@48VNs4bmjwXlg8Er*|N-nQ$F(!c!IH#dCt4zbUXIhu&VkNlmI
Cx6Kse-NoyZOWPhheWed)t@~FWdgZbsMZ7)!u4UF*W=u$6Th|mcgJ~9$f<RDvpgu10v!6rFaaDe3q)aJ_l-?D4COjuj3)x)R!@5J8Sn#k6{QX5u-EeKTesSv`>oauhIoqsBA{>P)z~Sb_j+QT4G$O(c!krD)G$>8
RAP|JsUm4`^7gQe(Mhh;)HXOhXI!|p!K2$$E?p-0LyKJH<F=1DK_LFClJ0STZFG@AFO$kWk{ahB68>9>sAgNv`M3Y-<BDs)XC}O{rrR}-Y(}#qj@N=LC#c&N*Eo#O49Y=`<mEg^B=slm3^{Mg7_U9oNN)V7+?8{V
ywnk>I2*T~Qpab9Z5r8cc)<5eeEJQ;nKKW@=#7>RIYDi$kweeDZHd~2V{w3M&d_ATH3BUA6^Q>1LOIrM)mZ!KGsq}ej7{0FUNIqK)ZK3Q$L+o+$D_SX_dAKeisz?Mb2CAB<Rrv_FtH|=iDBBLW9~QU>yF4-+<(9R
h9=7hkBZ#J+HtPMQ1NrIwZ!o%90rb+AE*_uUH<}}+98e_L*Q)p9fMQtOhY@&ha~p}vTwUY3iEMCx97L*PSA5C^ulT2!|K{UxAvUx=ObVxfu;Y~dL#meMgi9hdD9a06L|d}xpa_ndd*k;tP>q{0gJ*ji4??oRZa@a
KNqhrK;3`%<VWi9O+Rz~By(D+wX&YJ*#>v;Kmf@G{}2{gVaUvq{13;<cvyF`#d2;z07E*O{zCO-en25~-*oDm^wt)QgRkcERaDLg_x5hk35fKcV$Phx2l_~>_67{V%%Fh7+2V;g94&X-i9{4%3fgKfK$s&AZnt}R
`z0JcyH3S+k8;&+&dnZkBUV^fcjic~N5kCa1lVUSY)?R8YIbxmLlmuJjskAGptcgmV^|Caw2K89<r=uE*r>;~Q5Dn*flDVz6_owKx`4C+;1f~Jps}=01ehpXO^^{N=)Oe~ZK#={lxsvRA*aRH5e{(GwIjm6(gs8x
uDk@d!R}yDth8<MZ$RGvVDuvR3E&HnwM;Q|p+|3tNQWicVx%d`$2&Y4QL$v3YxO~Q&;w)|pI-dR3KMki4H+1u{0R|RER{AbD8=~?Orfr|?pH>RI%K)T^u|d3eYOUM)-0U{KTkt`3xYaH#W!Mj9KHp-LzYYR&*e1@
gcTZP55l9HA5mHWmAFH0zQ63Y@?4%nOp9A6v}wEfUb@8^IMAy5@5ZY!ugXoUDYjoYxr?Wo*&N}kUp}pW2=8tTSo%ZDzyKftSp!s!udN<5ljO0Re*Ui&^hlE$<E?ca01rnHdM2rqHtE$i<M&2MeGBH_4*w@ch=FMy
1FBlOH4(E+XoTvkq<1vvHIDT)7qI(Ddb@_-g!LVea@`ak(uhn;;&j2^Tg}i1tMX}siMDx)5t^@yBsbu6bv0P#7#PA%y{1opYYGon81M(`PsTkbTW1amS`V=StKfHrJ$-H%I+6p$hyVqP2A4U+Yx(mA?D`Yu+M?se
gaSP=*SP%(COTm6>>!@#uf((n0EeT?$sqBj>DZs>kk}^OtcaX<-U#)qhOd48lzsXxzlz(C`SZVi+%8A$Yg_#LLH8hhRsWn@_Dn^Yy}WUSeste>cWX$JD{HIH=S)IBw6xbp??qv4TarKob1)FQ6UrSii<bUefdBdQ
U%|f*GC_53<MZbbRZVsP_97-8UDjA}iIa!*P^s9jBkD)SA${yBpnIl|c8)3D8=pu!tR;m2Cb`-Uuo|)DTJ7U@of1$lX14b<iSE6ELT^jgZNxC0vSkbIS9NK?UxCzNU1R4blFSFT73;*8ZxU}d8&`_ZMQMWvBmrm!
#$niT^vl?I`<|)Lu94$`4LC|B3kyJ%yGHQ&cV7+^(m8XB)mF1ipS|X0(+qG9L{89g*>$7ID#!|PHBb#y2CC^OT!+r3wipTS6v4`ylbu^2alJ0J1Lh*F0F&mzvA|=vA(qMl%pX*Pv&B{qJL0d;a#K?stE-g4l=Z0R
`44q!FOJrHIDy=wJ1w2YLMm|pU`ExL%M7ALiSBbygbyb3l3;>9(Mlg2m|GqJgM4KMSU*NcpgPff20xeqDH3)*7hQI-!LDF{KUai(u=jgo@@|p`q2XSZ&7>p^5FN3Xpt9b<K{+=Q=z!;sl7k3j69IMM_o)=V=YNG@
+6&<+&S4p?d!sd|6ujKoga>R4)G$hE=wrV82RR5xHAkLC6>xqwA|9i5-7hmxVCXB#r~)Q>s}T=~rv%~DcV?gK=2QZPz@ujOs+rvfJ2zu-<MLBl>!1fFc)(#j8kR<1Yj2XrATa|edlfD{;v9OdUb&j+ydS7U0~|Be
HkzsUqmxSc1ec2R<n!8mHvqw^!Ue&5`RW@*lxCTFQx1-UBd`HacS^Z#%o|AaY=}<Zrt4tgHTy^;noSf3>$oJ=Re;Nns~>mE<b|H(U@N0WJWh;`cfRp7G>32TZ+{?QgqnVQ&XDL95$Sj?6Kc+WsRHPsfE*}{$jv=Q
!diH}rY7WnLsG%1i&y0L24As5zWD@|!S%9-e*5w%lP&scc`cix`ZVxfAPL*mZS)H`@&Q{f57WUnOw<zJ72n1m3Rz@n&Ru_RLb%kxIm-geOUeHS@CA`8
"""


if __name__ == "__main__":
    main()
