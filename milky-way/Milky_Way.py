# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "PyQt6"]
# ///
"""
Milky Way - from a linear starless image to a finished night sky (Python script for Siril 1.4+)

WHAT IT DOES
  1. finds the Milky Way and measures the sky gradient ONLY outside it, so the
     background turns black without erasing the clouds;
  2. balances the colours on the stars and removes false colours from the band;
  3. fills the dark pits left behind by star removal;
  4. stretches with colour and local contrast on star clouds and dust;
  5. stretches the stars (starmask) separately and screens them back in.
  Starting values are computed from the image; the sliders are for fine tuning.

HOW TO USE IT
  Linear stack (with flats, WITHOUT background extraction)
  -> StarNet -> open the starless image in Siril -> Scripts > Milky_Way.
  If background extraction was already applied, also provide the stack from before
  it: it is needed to recover the glow that was removed.

WITHOUT A WINDOW (from an .ssf script, after "load starless_..."):
  pyscript Milky_Way.py --auto --stars starmask.fit --reference stack.fit --tiff folder

WITHOUT SIRIL (Python 3.10+):
  python Milky_Way.py starless.fit                        opens the window
  python Milky_Way.py starless.fit --auto --tiff folder   no window
  uv run Milky_Way.py starless.fit                        installs what it needs by itself

Requires numpy, scipy, PyQt6. No data is sent over the network.
"""
import argparse
import importlib.util
import json
import math
import os
import re
import struct
import sys
import threading
from concurrent.futures import ThreadPoolExecutor

try:
    import sirilpy as s
    s.ensure_installed("numpy", "scipy", "PyQt6")
except ImportError:
    s = None
missing = [p for p in ("numpy", "scipy", "PyQt6") if importlib.util.find_spec(p) is None]
if missing:
    sys.exit("Missing packages: " + ", ".join(missing) + f"\nInstall them with:\n  {os.path.basename(sys.executable)} -m pip install " + " ".join(missing)
             + "\nor let uv do it:\n  uv run " + os.path.basename(__file__))

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.sparse.linalg import spsolve

VERSION = "1.2"
LUM = np.array([.3, .5, .2], np.float32)
# colours when a star like the Sun is white
STAR_COLOUR = np.array([1.02, 1.0, 1.04])     # typical well exposed star of a Milky Way field, from stacks balanced on single catalogue stars
BAND_COLOUR = np.array([1.18, 1.0, 0.83])     # all the stars of the Milky Way together, mean along the band: Gaia DR3 flux maps, band minus the sky on its sides
BAND_RANGE = np.array([[1.07, 1.0, 0.71], [1.34, 1.0, 0.93]])      # and its extremes, away from the centre of the Galaxy and next to it

DEFAULTS = dict(brightness=100, contrast=100, blackness=100, colour=100, green=100, temperature=0, tint=0,
                star_brightness=100, faint_stars=100)


# ------------------------------------------------------------------ input / output
class Fits:
    """Minimal reader: first image of a FITS file, memory mapped, seen top-down."""

    def __init__(self, path):
        self.path, cards = path, []
        with open(path, "rb") as f:
            while True:
                block = f.read(2880)
                if len(block) < 2880:
                    raise ValueError(f"{os.path.basename(path)}: not a valid FITS file")
                cards += [block[i:i + 80].decode("ascii", "replace") for i in range(0, 2880, 80)]
                if any(c.startswith("END     ") for c in cards[-36:]):
                    break
            offset = f.tell()
        self.history = " ".join(c[8:].strip() for c in cards if c.startswith("HISTORY"))
        h = {c[:8].strip(): c[10:].split("/")[0].strip() for c in cards if c[8:10] == "= "}
        kinds = {-32: ">f4", -64: ">f8", 16: ">i2", 8: "u1"}
        bits = int(h["BITPIX"])
        if bits not in kinds or int(h.get("NAXIS", 0)) != 3 or int(h.get("NAXIS3", 0)) != 3:
            raise ValueError(f"{os.path.basename(path)}: an uncompressed colour FITS (3 channels) is required")
        shape = (3, int(h["NAXIS2"]), int(h["NAXIS1"]))
        self.zero, self.scale = float(h.get("BZERO", 0)), float(h.get("BSCALE", 1))
        self.norm = {16: 65535., 8: 255.}.get(bits, 1.)
        self.data = np.memmap(path, kinds[bits], "r", offset, shape)
        self.shape = shape

    def rows(self, c, y0, y1):
        H = self.shape[1]
        a = np.asarray(self.data[c, H - y1:H - y0]).astype(np.float32)[::-1]
        if self.scale != 1 or self.zero or self.norm != 1:
            a = (a * self.scale + self.zero) / self.norm
        return np.nan_to_num(a, copy=False)


class Pixels:
    """Same interface for the image already loaded in Siril (bottom-up C,H,W)."""

    def __init__(self, data):
        if data.ndim != 3 or data.shape[0] != 3:
            raise ValueError("A colour image (3 channels) is required")
        self.data, self.shape, self.history = data, data.shape, ""
        self.norm = 65535. if data.dtype == np.uint16 else 1.

    def rows(self, c, y0, y1):
        H = self.shape[1]
        return np.nan_to_num(self.data[c, H - y1:H - y0].astype(np.float32)[::-1] / self.norm, copy=False)


def free_name(path):
    base, ext = os.path.splitext(path)
    n = 2
    while os.path.exists(path):
        path, n = f"{base}_{n}{ext}", n + 1
    return path


def srgb_profile():
    try:
        from PyQt6.QtGui import QColorSpace
        return bytes(QColorSpace(QColorSpace.NamedColorSpace.SRgb).iccProfile())
    except Exception:
        return b""


class Tiff16:
    """Uncompressed 16 bit RGB TIFF with sRGB profile, written strip by strip (top-down)."""

    def __init__(self, path, W, H):
        self.path = free_name(path)
        icc, tags = srgb_profile(), []
        n = 14 if icc else 13
        extra = 8 + 2 + n * 12 + 4
        bps, res, prof = extra, extra + 6, extra + 6 + 16
        start = (prof + len(icc) + 15) // 16 * 16
        add = lambda t, k, c, v: tags.append(struct.pack("<HHI", t, k, c) + (struct.pack("<HH", v, 0) if k == 3 and c == 1 else struct.pack("<I", v)))
        add(256, 4, 1, W); add(257, 4, 1, H); add(258, 3, 3, bps); add(259, 3, 1, 1); add(262, 3, 1, 2)
        add(273, 4, 1, start); add(277, 3, 1, 3); add(278, 4, 1, H); add(279, 4, 1, W * H * 6)
        add(282, 5, 1, res); add(283, 5, 1, res + 8); add(284, 3, 1, 1); add(296, 3, 1, 2)
        if icc:
            add(34675, 7, len(icc), prof)
        self.f = open(self.path, "wb")
        self.f.write(struct.pack("<2sHI", b"II", 42, 8) + struct.pack("<H", n) + b"".join(tags) + struct.pack("<I", 0))
        self.f.write(struct.pack("<3H", 16, 16, 16) + struct.pack("<4I", 300, 1, 300, 1) + icc)
        self.f.write(b"\0" * (start - self.f.tell()))

    def write(self, rgb):
        self.f.write((np.clip(rgb, 0, 1) * 65535 + .5).astype("<u2").tobytes())

    def close(self):
        self.f.close()


# ------------------------------------------------------------------ numeric helpers
POOL = ThreadPoolExecutor(3)


def per_channel(fn):
    return np.stack(list(POOL.map(fn, range(3))), -1)


def bin_channel(src, c, f, how="mean"):
    """Reduce one channel by an integer factor, reading a few rows at a time."""
    H, W = src.shape[1:]
    h, w = H // f, W // f
    out, step = np.empty((h, w), np.float32), max(1, 256 // f)
    for y in range(0, h, step):
        n = min(step, h - y)
        b = src.rows(c, y * f, (y + n) * f)[:, :w * f].reshape(n, f, w, f)
        if how == "mean":
            out[y:y + n] = b.mean((1, 3))
        elif how == "max":
            out[y:y + n] = b.max((1, 3))
        elif how == "min":
            out[y:y + n] = b.min((1, 3))
        else:
            out[y:y + n] = np.median(b.transpose(0, 2, 1, 3).reshape(n, w, f * f), -1)
    return out


def shrink(a, f):
    h, w = a.shape[0] // f, a.shape[1] // f
    return a[:h * f, :w * f].reshape(h, f, w, f, *a.shape[2:]).mean((1, 3))


def _axis(n_out, n_in, ratio, start=0):
    p = np.clip((np.arange(start, start + n_out) + .5) * ratio - .5, 0, n_in - 1)
    i = np.minimum(p.astype(int), n_in - 2)
    return i, (p - i).astype(np.float32)


def enlarge(a, shape, ratio, y0=0):
    """Bilinear enlargement, aligned on pixel edges. ratio = small px per output px."""
    i, u = _axis(shape[0], a.shape[0], ratio, y0)
    j, v = _axis(shape[1], a.shape[1], ratio)
    u, v = u.reshape(-1, *[1] * (a.ndim - 1)), v.reshape(1, -1, *[1] * (a.ndim - 2))
    lo, hi = i[0], i[-1] + 2
    part = a[lo:hi].astype(np.float32)
    part = part[:, j] * (1 - v) + part[:, j + 1] * v
    return part[i - lo] * (1 - u) + part[i - lo + 1] * u


def blur(a, sigma):
    """Gaussian blur; wide ones are computed on a reduced copy."""
    f = max(1, int(sigma // 5))
    if f == 1:
        return ndi.gaussian_filter(a, sigma, mode="nearest")
    ph, pw = -a.shape[0] % f, -a.shape[1] % f
    b = shrink(np.pad(a, ((0, ph), (0, pw)), mode="edge"), f)
    return enlarge(ndi.gaussian_filter(b, sigma / f, mode="nearest"), a.shape, 1 / f)


def masked_blur(a, ok, sigma):
    w = blur(ok.astype(np.float32), sigma)
    return blur(np.where(ok, a, 0).astype(np.float32), sigma) / np.maximum(w, 1e-6), w


def mad(x):
    return 1.4826 * float(np.median(np.abs(x - np.median(x)))) + 1e-12


def fill_membrane(value, known):
    """Smoothest surface that joins the known pixels (Laplace equation, solved exactly)."""
    h, w = known.shape
    idx = -np.ones(h * w, int)
    un = np.flatnonzero(~known.ravel())
    if not len(un) or not known.any():
        return value
    idx[un] = np.arange(len(un))
    y, x = np.divmod(un, w)
    rows, cols, diag, rhs = [], [], np.zeros(len(un)), np.zeros(len(un))
    flat = value.ravel()
    for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        yy, xx = y + dy, x + dx
        ins = (yy >= 0) & (yy < h) & (xx >= 0) & (xx < w)
        q = yy[ins] * w + xx[ins]
        me = np.flatnonzero(ins)
        diag[me] += 1
        inner = idx[q] >= 0
        rows.append(me[inner]); cols.append(idx[q][inner])
        np.add.at(rhs, me[~inner], flat[q[~inner]])
    n = len(un)
    A = sparse.csr_matrix((-np.ones(sum(map(len, rows))), (np.concatenate(rows), np.concatenate(cols))), (n, n)) + sparse.diags(diag)
    out = flat.copy()
    out[un] = spsolve(A.tocsc(), rhs)
    return out.reshape(h, w)


# ------------------------------------------------------------------ the engine
class Engine:
    def __init__(self, starless, stars=None, reference=None, log=print, progress=lambda m, p: None):
        self.log, self.progress = log, progress
        self.src, self.stars, self.ref = starless, stars, reference
        self.H, self.W = starless.shape[1:]
        for o, n in ((stars, "starmask"), (reference, "reference stack")):
            if o is not None and o.shape != starless.shape:
                raise ValueError(f"The size of the {n} ({o.shape[2]}x{o.shape[1]}) does not match the starless image ({self.W}x{self.H})")
        self.band, self.cut = None, 0.
        self.half = 2 if self.W >= 3000 else 1       # nebulae have no detail that needs more

    # ---- step 1: everything that does not depend on the band
    def load(self):
        self.progress("Reading the image", .05)
        f = self.f = max(1, round(max(self.H, self.W) / 970))
        self.small = per_channel(lambda c: bin_channel(self.src, c, f))
        # no data = black, or perfectly flat even if a later step has shifted its level
        lo, hi = (bin_channel(self.src, 1, f, k) for k in ("min", "max"))
        if f == 1:               # small image: blocks are single pixels, compare neighbours instead
            lo, hi = ndi.minimum_filter(lo, 3), ndi.maximum_filter(hi, 3)
        span = hi - lo
        ok = (span > .1 * np.median(span[span > 0])) & (self.small.min(-1) > 0) & (lo > 0)
        if self.ref is not None:
            ok &= bin_channel(self.ref, 1, f, "min") > 0
        ok = ndi.binary_opening(ndi.binary_closing(ok, iterations=2), iterations=2)
        self.valid = ndi.binary_erosion(ok, iterations=5, border_value=1)
        e = 2
        self.valid[:e] = self.valid[-e:] = False
        self.valid[:, :e] = self.valid[:, -e:] = False
        self.h, self.w = self.valid.shape
        if self.valid.mean() < .1:
            raise ValueError("Not enough usable sky: the image is almost entirely black")
        if np.median(self.small[self.valid]) > .08:
            self.log("WARNING: the starless image looks already stretched. This script expects linear data.", "warn")
        done = re.search(r"background extraction|subsky|graxpert|gradient", self.src.history, re.I)
        if done and self.ref is None:
            self.log("WARNING: background extraction was already applied to this image and may have erased part of the Milky Way. Provide the stack from before the extraction to recover it.", "warn")
        self.wb = np.ones(3)
        self.star_ref, self.density = None, None
        if self.stars is not None:
            self._read_stars()
        self.lost = np.zeros_like(self.small)
        if self.ref is not None and self.stars is not None:
            self._recover()
        elif self.ref is not None:
            self.log("Reference stack ignored: it can only be used together with the starmask.", "warn")
        self.base = (self.small + self.lost) * self.wb.astype(np.float32)

    def _read_stars(self):
        self.progress("Analysing the stars", .15)
        f, step = self.f, 3
        yy = np.arange(0, self.H - 1, step * 8)
        smp = np.stack([np.concatenate([self.stars.rows(c, y, y + 1)[0, ::2] for y in yy]) for c in range(3)], -1)
        top = smp.max(-1)
        noisy = top > 0
        if noisy.mean() < .3:                     # clean mask, exactly zero between the stars
            noisy[:] = True
        p = np.percentile(top[noisy], [99, 99.9])
        p = [max(p[0], .15 * p[1]), p[1]]
        self.star_ref = float(max(p[1], 1e-6))
        peak = per_channel(lambda c: bin_channel(self.stars, c, f, "max"))
        self.star_small = peak
        m = peak.max(-1)
        lit = self.valid & (m > 0)
        for low in (99, 50):
            a, b = np.percentile(m[lit], [low, 99.9]) if lit.any() else (0, 0)
            q = lit & (m > a) & (m < min(b, .5))
            if q.sum() > 200:
                break
        near = ndi.maximum_filter(m, max(3, self.w // 240))          # brightest star around each point
        self.density = blur((near > np.percentile(near[self.valid], 70)).astype(np.float32), 6)
        if q.sum() > 200:
            col = np.median(peak[q] / peak[q][:, 1:2], 0)
            if (np.abs(np.log(col / STAR_COLOUR)) > math.log(1.1)).any():
                self.wb = STAR_COLOUR / col
                self.wb /= self.wb[1]
                self.log("Automatic white balance from the stars: R x%.2f  B x%.2f" % (self.wb[0], self.wb[2]))
            else:
                self.log("Star colours already balanced (R/G %.2f, B/G %.2f): no correction" % (col[0], col[2]))

    def _recover(self):
        """What a previous background extraction removed = gain * original - current."""
        self.progress("Recovering the removed glow", .3)
        f, ok = self.f, self.valid

        class Sum:
            shape = self.src.shape
            rows = staticmethod(lambda c, a, b: self.src.rows(c, a, b) + self.stars.rows(c, a, b))
        now, was = (per_channel(lambda c, o=o: bin_channel(o, c, f, "median")) for o in (Sum, self.ref))
        hp = was[..., 1] - ndi.median_filter(was[..., 1], 15)
        starry = ndi.binary_dilation(hp > 4 * mad(hp[ok]), iterations=2)
        clean, gains = ok & ~starry, []
        for c in range(3):
            u, v = (t[..., c] - masked_blur(t[..., c], ok, 3)[0] for t in (was, now))
            q = ok & (u > np.percentile(u[ok], 99))
            k = float(np.median(v[q] / u[q]))
            gains.append(k)
            self.lost[..., c] = masked_blur(k * was[..., c] - now[..., c], clean, 8)[0]
        self.log("Previously extracted gradient reconstructed (gains R %.2f G %.2f B %.2f)" % tuple(gains))

    # ---- step 2: where is the Milky Way
    def find_band(self):
        self.progress("Looking for the Milky Way", .45)
        f = 8
        ok = shrink(self.valid.astype(np.float32), f) > .9
        h, w = ok.shape
        yy, xx = np.mgrid[0:h, 0:w]
        col = shrink(self.valid.astype(np.float32), f)
        ground = 1 - np.array([ok[r].mean() for r in range(h)])
        bad = np.flatnonzero(ground[h // 2:] > .15)
        self.cut = 1 - (h // 2 + bad[0]) / h if len(bad) else 0.
        ok &= yy < h * (1 - self.cut)
        X, Y = 2 * xx / w - 1, 2 * yy / h - 1
        P = np.stack([X ** i * Y ** j for i in range(4) for j in range(4 - i)], -1)[ok]
        Q, _ = np.linalg.qr(P)
        maps = [shrink(self.base @ LUM, f)] + ([shrink(self.density, f)] if self.density is not None else [])
        R = []
        for m in maps:
            v = m[ok]
            for _ in range(3):
                r = v - Q @ (Q.T @ v)
                v = np.minimum(v, v - r + 3.5 * mad(r))
            r = v - Q @ (Q.T @ v)
            R.append(r / np.linalg.norm(r))
        R = np.stack(R, -1)
        cy, cx, diag = (h - 1) / 2, (w - 1) / 2, math.hypot(h, w)
        px, py, best = xx[ok] - cx, yy[ok] - cy, (0,)
        def search(angles, offsets, widths):
            nonlocal best
            for sig in widths:
                for ang in angles:
                    a = math.radians(ang)
                    rho = offsets * diag
                    d = px * math.cos(a) + py * math.sin(a)
                    T = np.exp(-.5 * ((d[:, None] - rho) / (sig * w)) ** 2)
                    T -= Q @ (Q.T @ T)
                    n = np.linalg.norm(T, axis=0)
                    z = np.where(n > 1e-3 * math.sqrt(len(d)), (T.T @ R).T / np.maximum(n, 1e-9), 0)
                    sc = np.prod(np.maximum(z, 0) ** 2, 0) ** (1 / len(maps))     # glow AND star density must agree
                    k = int(sc.argmax())
                    if sc[k] > best[0]:
                        best = (float(sc[k]), a, rho[k], sig)
        search(np.arange(0, 180, 3.), np.arange(-.38, .381, .02), (.055, .08, .11))
        if len(best) == 4:                        # second pass, finer, around the best guess
            _, a, rho, sig = best
            search(math.degrees(a) + np.arange(-3, 3.1, .5), rho / diag + np.arange(-.02, .021, .005), (sig * .85, sig, sig * 1.15))
        score, a, rho, sig = best if len(best) == 4 else (0, 0., 0., .1)
        n = np.array([math.cos(a), math.sin(a)])
        t = np.array([-n[1], n[0]])
        c0 = np.array([cx, cy]) + n * rho
        ends = []
        for sgn in (-1, 1):
            lim = [((sz - 1 if t[i] * sgn > 0 else 0) - c0[i]) / (t[i] * sgn) for i, sz in ((0, w), (1, h)) if abs(t[i]) > 1e-6]
            e = c0 + t * sgn * min(lim) * .8
            ends.append([float((e[0] + .5) / w), float((e[1] + .5) / h)])
        ends.sort(key=lambda e: e[1])
        self.score = score
        self.band = dict(p=ends, half=.2)
        self._auto_width()
        self.found = [list(e) for e in ends]
        msg = "Milky Way found: tilt %.0f°, half width %.0f%% of the image, confidence %.0f%%" % (
            math.degrees(math.atan2(ends[1][0] * w - ends[0][0] * w, ends[1][1] * h - ends[0][1] * h)), 100 * self.band["half"], 100 * score)
        self.log(msg)
        self.sure = score >= .2
        if not self.sure:
            self.log("WARNING: no obvious Milky Way in this field. If there is one, move the band by hand; if not, judge the result in the preview.", "warn")
        elif self.stars is None:
            self.log("Without a starmask, a lamp or a glow can be mistaken for the Milky Way: check the band in the preview.", "warn")
        return self.band

    def distance(self, h, w):
        (x0, y0), (x1, y1) = self.band["p"]
        a, b = np.array([x0 * w, y0 * h]), np.array([x1 * w, y1 * h])
        t = (b - a) / max(np.linalg.norm(b - a), 1e-6)
        yy, xx = np.mgrid[0:h, 0:w].astype(np.float32) + .5
        return ((xx - a[0]) * t[1] - (yy - a[1]) * t[0]) / w

    def _auto_width(self):
        """Half width = where the glow across the band fades into the sky on both sides."""
        for _ in range(2):
            self.fit_sky(quick=True)
            d = self.distance(self.h, self.w)
            lum, q = self.sky_small @ LUM, self.valid & self._above()
            r, ends = np.arange(0, .36, .01), []
            for side in (d, -d):
                prof = np.zeros(len(r))
                for i, a in enumerate(r):
                    z = q & (side >= a) & (side < a + .01)
                    prof[i] = np.median(lum[z]) if z.sum() > 50 else 0
                prof = ndi.gaussian_filter1d(prof, 1.)
                low = np.flatnonzero((prof < .07 * prof[:10].max()) & (r > .05))
                ends.append(r[low[0]] if len(low) else .25)
            self.band["half"] = float(np.clip(max(ends) + .02, .10, .27))

    def _above(self):
        m = np.ones((self.h, self.w), bool)
        if self.cut > 0:
            m[int(self.h * (1 - self.cut)):] = False
        return m

    # ---- step 3: sky gradient, measured only outside the Milky Way
    def fit_sky(self, quick=False, colours=True):
        h, w = self.h, self.w
        yy, xx = np.mgrid[0:h, 0:w]
        X, Y = (2 * xx / w - 1).astype(np.float32), (2 * yy / h - 1).astype(np.float32)
        T = np.stack([X ** i * Y ** j for i in range(3) for j in range(4) if i + j <= 3], -1)
        off = np.abs(self.distance(h, w)) > self.band["half"]
        area = self.valid & self._above() & off
        if area.sum() < .05 * h * w:
            raise ValueError("Not enough sky outside the band to measure the gradient: make the band narrower")
        lum = self.base @ LUM
        bright = np.zeros((h, w), bool)
        for _ in range(2):          # galaxies, lamps, bright nebulae: excluded from the sky measure
            q = area & ~bright
            D, v = T[q][::7], lum[q][::7]
            k = np.linalg.lstsq(D, v, rcond=None)[0]
            r = lum - T @ k
            sg = mad(r[q])
            core = ndi.binary_opening(self.valid & off & (r > 8 * sg), iterations=1)
            bright = ndi.binary_dilation(core, iterations=12)
            lab, n = ndi.label(bright)
            if n:                    # wide glows are gradient, not objects
                size = ndi.sum_labels(np.ones_like(lab), lab, np.arange(1, n + 1))
                bright = np.isin(lab, 1 + np.flatnonzero(size < .02 * h * w))

        def one(c):
            b, q = self.base[..., c], area & ~bright
            D, v = T[q][::5], b[q][::5]
            use = np.ones(len(v), bool)
            for _ in range(10):
                k = np.linalg.lstsq(D[use], v[use], rcond=None)[0]
                e = v - D @ k
                sg = mad(e[use])
                use = np.abs(e) < 3 * sg
            poly = T @ k
            if quick:
                return poly
            q = self.valid & off & ~bright
            r, wgt = masked_blur(np.clip(b - poly, -40 * sg, 40 * sg), q, 14)
            f = 4
            ph, pw = -h % f, -w % f
            pad = lambda t: shrink(np.pad(t, ((0, ph), (0, pw)), mode="edge"), f)
            known = pad((q & (wgt > .35)).astype(np.float32)) > .99
            return poly + blur(enlarge(fill_membrane(pad(r), known), (h, w), 1 / f), 6)
        G = per_channel(one)
        if colours and not quick and (self.sure or self.band["p"] != self.found):
            G += self.false_colours(self.base - G)
        self.sky_small = self.base - G
        self.corr = self.lost * self.wb.astype(np.float32) - G
        self.view = None
        if not quick:
            q = self.valid & self._above() & ~off
            self.scale = float(np.percentile((self.sky_small @ LUM)[q], 97)) * .976
            r = (self.sky_small @ LUM)[area & ~bright]
            self.log("Gradient removed. Residual background %.1f%% of the Milky Way signal" % (100 * mad(blur(self.sky_small @ LUM, 10)[area & ~bright]) / self.scale))
        return self.sky_small

    def false_colours(self, n):
        """Under the band the gradient is a guess made colour by colour, and its error looks like a cloud of false colour.
        From afar the Milky Way has the colour of its stars: what departs from it over several degrees is not real."""
        d, half = np.abs(self.distance(self.h, self.w)), self.band["half"]
        ok, lum = self.valid & self._above(), n @ LUM
        q = ok & (d < half)
        q &= lum > np.percentile(lum[q], 50)
        k = np.median(n[q], 0)
        k = (np.clip(k / max(k[1], 1e-12), *BAND_RANGE) + BAND_COLOUR) / 2       # what is measured carries the same error: half way to the mean
        wide, floor = .2 * half * self.w, .08 * np.percentile(lum[ok & (d < .7 * half)], 80)
        off = np.zeros_like(n)
        for c in (0, 2):
            e = n[..., c] - k[c] * n[..., 1]
            rest, q = e, self.valid
            for _ in range(5):                    # glowing hydrogen really has another colour: left out
                s = masked_blur(e, q, wide)[0]
                s = s + masked_blur(e - s, q, wide)[0]
                rest = e - s
                q = self.valid & (np.abs(rest) < max(2.5 * mad(rest[q]), floor))
            off[..., c] = s
        t = np.clip((1.36 - d / half) / .5, 0, 1)
        self.log("False colours removed from the Milky Way: over several degrees it has the colour of its stars")
        return off * (t * t * (3 - 2 * t))[..., None].astype(np.float32)

    def balance(self):
        """Without a starmask, the image is balanced on the Milky Way itself."""
        if self.stars is not None:
            return
        lum = self.sky_small @ LUM
        q = self.valid & self._above() & (np.abs(self.distance(self.h, self.w)) < self.band["half"] * .6)
        q &= (lum > np.percentile(lum[q], 60)) & (lum < np.percentile(lum[q], 95))
        col = np.median(self.sky_small[q], 0)
        col = col / max(col[1], 1e-12)
        if (col < BAND_RANGE[0] / 1.1).any() or (col > BAND_RANGE[1] * 1.1).any():
            k = BAND_COLOUR / np.maximum(col, .05)
            self.wb = self.wb * k / k[1]
            self.base = self.base * (k / k[1]).astype(np.float32)
            self.log("The colours do not match those of the Milky Way and there is no starmask: white balance estimated from the Milky Way (R x%.2f  B x%.2f)" % tuple(self.wb[[0, 2]]), "warn")
        self.fit_sky()

    def analyse(self):
        """The whole automatic part, in order."""
        self.load()
        self.find_band()
        self.fit_sky(colours=self.stars is not None)
        self.balance()
        return self

    # ---- step 4: tones
    def tone(self, F, px, P):
        """Linear sky (gradient removed) -> display. px = size of one pixel in full image pixels."""
        ref = self.W / 7752.
        t, g = P["temperature"] / 100., P["tint"] / 100.
        F = F * np.array([1 + .25 * t, 1 - .15 * g, 1 - .25 * t], np.float32)
        lum = F @ LUM
        x = lum / self.scale
        con = P["contrast"] / 100.
        gam = 1 + .12 * con
        y = np.where(x > 0, np.arcsinh(np.maximum(x, 0) * 1.1) / math.asinh(33.), x * .3)
        y = np.sign(y) * np.abs(y) ** gam * (.74 * P["brightness"] / 100. / (math.asinh(2.2) / math.asinh(33.)) ** gam)
        b1, b2 = blur(y, 170 * ref / px), blur(y, 38 * ref / px)
        wgt = np.clip(b1 / .16, 0, 1) ** 1.5 * np.clip((.95 - y) / .3, 0, 1)
        y = y + con * wgt * (.6 * (b2 - b1) + .64 * (y - b2))
        y = np.maximum(y, -.02)
        y = np.where(y > .5, .5 + .2 * np.log1p(np.maximum(y - .5, 0) / .2), y)     # smooth shoulder: galaxies keep their shape
        r = np.maximum(F / np.maximum(lum, .22 * self.scale)[..., None], 0)
        r = 1 + (r - 1) * np.clip(lum / (.45 * self.scale), 0, 1)[..., None] * (1.5 * P["colour"] / 100.)      # a sensor sees colours paler than they are
        r = self.no_green(np.maximum(r, 0), P)
        r /= np.maximum(r @ LUM, 1e-6)[..., None]
        hi = np.clip((y - .7) / .4, 0, 1)[..., None] * .6
        r = r * (1 - hi) + hi
        k = np.array([14.5, 16.5, 23], np.float32) / 255. * max(0., 2 - P["blackness"] / 100.)
        o = k + (1 - k) * np.maximum(y, 0)[..., None] * r + np.minimum(y, 0)[..., None] * k * 8
        return np.clip(o, 0, 1).astype(np.float32)

    @staticmethod
    def no_green(r, P):
        """Nothing in the Milky Way is green: green goes down to the mean of red and blue (the average neutral of Siril)."""
        r[..., 1] -= P["green"] / 100. * np.maximum(r[..., 1] - (r[..., 0] + r[..., 2]) / 2, 0)
        return r

    def tone_stars(self, S, P):
        a, top = .06 * self.star_ref, 7.3 * self.star_ref
        m = S.max(-1)
        y = (np.arcsinh(m / a) / math.asinh(top / a)) ** (1.2 * P["faint_stars"] / 100.) * (1.12 * P["star_brightness"] / 100.)
        y = np.minimum(y, 1)
        r = self.no_green(S / np.maximum(m, 1e-9)[..., None], P)
        g = r.mean(-1, keepdims=True)
        r = np.clip(g + (r - g) * 1.35 * P["colour"] / 100., 0, None)
        r /= np.maximum(r.max(-1, keepdims=True), 1e-6)
        core = np.clip((y - .75) / .25, 0, 1)[..., None] * .7
        return np.clip(y[..., None] * (r * (1 - core) + core), 0, 1).astype(np.float32)

    def preview(self, P, stars=True):
        if self.view is None:         # same cleaning as the final image, on the small copy
            self.view = per_channel(lambda c: ndi.gaussian_filter(ndi.median_filter(self.sky_small[..., c], 3), .7))
        o = self.tone(self.view, self.f, P)
        o[~ndi.binary_dilation(self.valid, iterations=5)] *= .35
        if stars and self.stars is not None:
            st = self.tone_stars(np.maximum(self.star_small, 0) * self.wb.astype(np.float32) * .16, P)
            o = 1 - (1 - o) * (1 - st)
        return o

    # ---- step 5: full resolution
    def clean_half(self, c):
        """Channel (at half size if large), gradient removed, dark pits of the star removal filled in."""
        h = bin_channel(self.src, c, self.half) * float(self.wb[c])
        h += enlarge(self.corr[..., c], h.shape, self.half / self.f)
        raw, k = h, self.W / 3876. / self.half                     # filters follow the image size
        for _ in range(2 if k > .5 else 1):
            h = ndi.median_filter(h, 5 if k > .7 else 3)
        size, soft = max(2, round(8 * k)), max(.8, 2.5 * k)
        g = ndi.gaussian_filter(h, soft)
        n = .5 * ndi.gaussian_filter(ndi.grey_closing(h, (size, size)) + ndi.grey_opening(h, (size, size)), soft)
        b = np.clip((g / self.scale - 1.5) / 1., 0, 1)       # galaxies and bright cores are left untouched
        return n * (1 - b) + raw * b

    def render(self, P, tiff_dir=None, name="milky_way", stars=True, to_siril=True):
        """Returns the finished image (C,H,W bottom-up) and the list of TIFF files written."""
        P = {**DEFAULTS, **P}
        stars = stars and self.stars is not None
        H, W = self.H, self.W
        self.progress("Cleaning the starless image", .1)
        neb = self.tone(per_channel(self.clean_half), self.half, P)
        out = np.empty((3, H, W), np.float32) if to_siril else None
        files = {}
        if tiff_dir:
            os.makedirs(tiff_dir, exist_ok=True)
            for k in ("sky", "clouds", "stars") if stars else ("clouds",):
                files[k] = Tiff16(os.path.join(tiff_dir, f"{name}_{k}.tif"), W, H)
        disk = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], bool)
        rng, step = np.random.default_rng(1), 512
        wb = self.wb.astype(np.float32)

        def strip(y0):
            y1 = min(y0 + step, H)
            n = enlarge(neb, (y1 - y0, W), 1 / self.half, y0)
            if not stars:
                return y0, y1, n, None
            a, b = max(0, y0 - 2), min(H, y1 + 2)
            S = np.stack([np.maximum(self.stars.rows(c, a, b), 0) * wb[c] for c in range(3)], -1)
            S = .45 * S + .55 * np.stack([ndi.grey_erosion(S[..., c], footprint=disk) for c in range(3)], -1)
            return y0, y1, n, self.tone_stars(S[y0 - a:y0 - a + y1 - y0], P)
        todo = list(range(0, H, step))
        for i in range(0, len(todo), 3):          # three strips at a time, to keep memory low
            for y0, y1, n, st in POOL.map(strip, todo[i:i + 3]):
                n += rng.normal(0, .0012, (y1 - y0, W, 1)).astype(np.float32)     # avoids banding in 8 bit
                o = np.clip(n if st is None else 1 - (1 - n) * (1 - st), 0, 1)
                for k, v in (("sky", o), ("clouds", n), ("stars", st)):
                    if k in files:
                        files[k].write(v)
                if out is not None:
                    out[:, H - y1:H - y0] = o[::-1].transpose(2, 0, 1)
            self.progress("Final image", .4 + .6 * (i + 3) / (len(todo) + 3))
        for t in files.values():
            t.close()
        self.progress("Done", 1.)
        return out, [t.path for t in files.values()]


def companion(path):
    """starless_X.fit -> starmask_X.fit, if it exists."""
    d, n = os.path.split(path or "")
    if n.lower().startswith("starless_"):
        p = os.path.join(d, "starmask_" + n[9:])
        return p if os.path.exists(p) else None
    return None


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
        return px

    def log(self, msg, kind=""):
        if self.api is None:
            print(msg, flush=True)
        else:
            c = {"warn": s.LogColor.SALMON, "ok": s.LogColor.GREEN, "err": s.LogColor.RED}.get(kind, s.LogColor.DEFAULT)
            self.api.log("[Milky Way] " + msg, c)

    def progress(self, msg, p):
        if self.api is not None:
            try:
                self.api.update_progress(msg, min(max(p, 0.), 1.))
            except Exception:
                pass

    def put(self, img):
        with self.api.image_lock():
            self.api.undo_save_state("Milky Way " + VERSION)
            self.api.set_image_pixeldata(img)


def run_headless(a, siril):
    if a.starless:
        src, path = Fits(a.starless), a.starless
    elif siril.loaded:
        src, path = siril.source(), siril.path()
    else:
        raise ValueError("No image: open one in Siril or use --starless file.fit")
    stars = a.stars or companion(path)
    e = Engine(src, Fits(stars) if stars else None, Fits(a.reference) if a.reference else None, siril.log, siril.progress)
    e.analyse()
    if a.band:
        x0, y0, x1, y1, half = a.band
        e.band = dict(p=[[x0, y0], [x1, y1]], half=half)
        e.fit_sky()
    name = os.path.splitext(os.path.basename(path or "milky_way"))[0]
    to_siril = siril.loaded and not a.starless
    img, files = e.render(json.loads(a.params), a.tiff, name, not a.no_stars, to_siril)
    if to_siril:
        siril.put(img)
        siril.log("Result loaded in Siril (save it under a new name).", "ok")
    for f in files:
        siril.log("Saved " + f, "ok")


# ------------------------------------------------------------------ window
def run_gui(siril, starless=None, stars=None, reference=None, on_ready=None):
    from PyQt6 import QtCore, QtGui, QtWidgets
    Qt = QtCore.Qt

    class View(QtWidgets.QWidget):
        """Preview, with the Milky Way band that can be dragged."""
        moved = QtCore.pyqtSignal()

        def __init__(self):
            super().__init__()
            self.img, self.band, self.show_band, self.drag = None, None, True, None
            self.setMinimumSize(640, 430)
            self.setMouseTracking(True)

        def set_image(self, rgb):
            a = (np.clip(rgb, 0, 1) * 255 + .5).astype(np.uint8).copy(order="C")
            self.img = QtGui.QImage(a.data, a.shape[1], a.shape[0], a.shape[1] * 3, QtGui.QImage.Format.Format_RGB888).copy()
            self.update()

        def box(self):
            k = min(self.width() / self.img.width(), self.height() / self.img.height())
            w, h = self.img.width() * k, self.img.height() * k
            return QtCore.QRectF((self.width() - w) / 2, (self.height() - h) / 2, w, h)

        def points(self):
            b = self.box()
            return [QtCore.QPointF(b.x() + x * b.width(), b.y() + y * b.height()) for x, y in self.band["p"]]

        def paintEvent(self, ev):
            p = QtGui.QPainter(self)
            p.fillRect(self.rect(), QtGui.QColor("#101114"))
            if self.img is None:
                p.setPen(QtGui.QColor("#9aa0aa"))
                p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "Choose the linear starless image and press \"Compute automatically\"")
                return
            p.setRenderHints(QtGui.QPainter.RenderHint.SmoothPixmapTransform | QtGui.QPainter.RenderHint.Antialiasing)
            b = self.box()
            p.drawImage(b, self.img)
            if self.band and self.show_band:
                p.setClipRect(b)
                q0, q1 = self.points()
                d = QtCore.QLineF(q0, q1)
                u = d.unitVector()
                n = QtCore.QPointF(u.dy(), -u.dx()) * (self.band["half"] * b.width())
                far = QtCore.QPointF(u.dx(), u.dy()) * (b.width() + b.height())
                p.setPen(QtGui.QPen(QtGui.QColor(255, 190, 90, 210), 1.4, Qt.PenStyle.DashLine))
                for o in (n, -n):
                    p.drawLine(q0 - far + o, q1 + far + o)
                p.setPen(QtGui.QPen(QtGui.QColor(255, 190, 90, 120), 1))
                p.drawLine(q0 - far, q1 + far)
                p.setPen(QtGui.QPen(QtGui.QColor("#101114"), 2))
                p.setBrush(QtGui.QColor(255, 190, 90))
                for q in (q0, q1):
                    p.drawEllipse(q, 7, 7)

        def mousePressEvent(self, ev):
            if self.img is None or not self.band or not self.show_band:
                return
            d = [QtCore.QLineF(ev.position(), q).length() for q in self.points()]
            i = int(np.argmin(d))
            self.drag = i if d[i] < 18 else None

        def mouseMoveEvent(self, ev):
            if self.drag is None:
                return
            b, q = self.box(), ev.position()
            self.band["p"][self.drag] = [float(np.clip((q.x() - b.x()) / b.width(), 0, 1)), float(np.clip((q.y() - b.y()) / b.height(), 0, 1))]
            self.update()

        def mouseReleaseEvent(self, ev):
            if self.drag is not None:
                self.drag = None
                self.moved.emit()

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
            self.setWindowTitle(f"Milky Way {VERSION}")
            free = QtGui.QGuiApplication.primaryScreen().availableGeometry()
            self.resize(min(1240, free.width()), min(760, free.height() - 40))        # small laptop screens, title bar included
            self.engine, self.job, self.from_siril = None, None, False
            self.setStyleSheet("""
                QWidget{background:#1b1d22;color:#e4e6ea;font-size:13px}
                QLineEdit{background:#101114;border:1px solid #3a3e47;border-radius:4px;padding:4px}
                QPushButton{background:#2d3139;border:1px solid #444955;border-radius:5px;padding:7px 10px}
                QPushButton:hover{background:#383d47} QPushButton:disabled{color:#6d727c;background:#23262c}
                QPushButton#main{background:#c98a2e;color:#15161a;font-weight:600;border:none} QPushButton#main:hover{background:#dc9b3d}
                QPushButton#main:disabled{background:#5a482b;color:#15161a}
                QLabel#h{color:#ffbe5a;font-weight:600;padding-top:6px} QLabel#warn{color:#ffb38a} QScrollArea{border:none}
                QScrollBar:vertical{background:#1b1d22;width:8px;margin:0} QScrollBar::handle:vertical{background:#444955;border-radius:4px;min-height:30px}
                QScrollBar::add-line,QScrollBar::sub-line,QScrollBar::add-page,QScrollBar::sub-page{height:0;background:none}
                QSlider::groove:horizontal{height:4px;background:#3a3e47;border-radius:2px}
                QSlider::handle:horizontal{width:14px;margin:-6px 0;border-radius:7px;background:#ffbe5a}""")
            root = QtWidgets.QHBoxLayout(self)
            side, panel = QtWidgets.QVBoxLayout(), QtWidgets.QWidget()
            L = QtWidgets.QVBoxLayout(panel)
            L.setContentsMargins(0, 0, 8, 0)
            L.setSpacing(5)
            scroll = QtWidgets.QScrollArea()                    # on a small screen the sliders scroll, the buttons below stay
            scroll.setWidget(panel)
            scroll.setWidgetResizable(True)
            scroll.setFixedWidth(348)
            scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
            side.addWidget(scroll, 1)
            head = lambda t: (lambda q: (q.setObjectName("h"), L.addWidget(q)))(QtWidgets.QLabel(t))
            head("Images")
            self.files = {}
            for key, label, tip in (("starless", "Linear starless image", "The image without stars, not stretched yet"),
                                    ("stars", "Starmask (optional)", "Used for the stars and for the automatic white balance"),
                                    ("ref", "Stack before background extraction (optional)", "Only if background extraction was already applied: recovers the part of the Milky Way it erased")):
                L.addWidget(QtWidgets.QLabel(label))
                row = QtWidgets.QHBoxLayout()
                e = QtWidgets.QLineEdit()
                e.setToolTip(tip)
                b = QtWidgets.QPushButton("Browse")
                b.clicked.connect(lambda _, k=key: self.browse(k))
                row.addWidget(e); row.addWidget(b)
                L.addLayout(row)
                self.files[key] = e
            self.auto = QtWidgets.QPushButton("Compute automatically")
            self.auto.setObjectName("main")
            self.auto.clicked.connect(self.analyse)
            L.addWidget(self.auto)
            head("Milky Way band")
            self.sl = {}
            self.add_slider(L, "half", "Width", 8, 35, 20, "%", self.refit_later)
            self.show_band = QtWidgets.QCheckBox("Show the band (drag the two dots)")
            self.show_band.setChecked(True)
            self.show_band.toggled.connect(self.toggle_band)
            L.addWidget(self.show_band)
            head("Fine tuning")
            for key, label, lo, hi, tip in (
                    ("brightness", "Milky Way brightness", 40, 180, ""), ("contrast", "Cloud and dust contrast", 0, 200, ""),
                    ("blackness", "Sky blackness", 0, 200, "Higher = darker background"), ("colour", "Colour intensity", 0, 200, ""), ("green", "Green removal", 0, 100, "Green becomes the mean of red and blue"),
                    ("temperature", "Temperature (cool / warm)", -100, 100, ""), ("tint", "Tint (green / magenta)", -100, 100, ""),
                    ("star_brightness", "Star brightness", 0, 180, ""), ("faint_stars", "Faint star reduction", 60, 200, "Higher = fewer tiny stars, clearer clouds")):
                self.add_slider(L, key, label, lo, hi, DEFAULTS[key], "", self.draw_later).setToolTip(tip)
            b = QtWidgets.QPushButton("Reset to automatic values")
            b.clicked.connect(self.reset)
            L.addWidget(b)
            L.addStretch(1)
            self.apply = QtWidgets.QPushButton("Apply in Siril")
            self.apply.setObjectName("main")
            self.apply.clicked.connect(lambda: self.export(False))
            self.tiff = QtWidgets.QPushButton("Export 16-bit TIFFs")
            self.tiff.setToolTip("Saves the full sky, clouds only and stars only (blend them with Screen)")
            self.tiff.clicked.connect(lambda: self.export(True))
            side.addWidget(self.apply); side.addWidget(self.tiff)
            root.addLayout(side)
            right = QtWidgets.QVBoxLayout()
            self.view = View()
            self.view.moved.connect(self.refit)
            right.addWidget(self.view, 1)
            self.msg = QtWidgets.QLabel("")
            self.msg.setWordWrap(True)
            right.addWidget(self.msg)
            root.addLayout(right, 1)
            self.t_draw = QtCore.QTimer(self, singleShot=True, interval=120, timeout=self.draw)
            self.t_fit = QtCore.QTimer(self, singleShot=True, interval=350, timeout=self.refit)
            self.buttons()
            if starless:
                self.set_starless(starless)
            elif siril.loaded:
                self.from_siril = True
                self.files["starless"].setText(siril.path() or "(image open in Siril)")
                self.files["starless"].setReadOnly(True)
                self.find_stars(siril.path())
            for k, v in (("stars", stars), ("ref", reference)):
                if v:
                    self.files[k].setText(v)

        def add_slider(self, L, key, label, lo, hi, val, unit, slot):
            row = QtWidgets.QHBoxLayout()
            num = QtWidgets.QLabel(f"{val}{unit}")
            row.addWidget(QtWidgets.QLabel(label)); row.addStretch(1); row.addWidget(num)
            q = QtWidgets.QSlider(Qt.Orientation.Horizontal)
            q.setRange(lo, hi); q.setValue(val)
            q.valueChanged.connect(lambda v: (num.setText(f"{v}{unit}"), slot()))
            L.addLayout(row); L.addWidget(q)
            self.sl[key] = q
            return q

        def params(self):
            return {k: self.sl[k].value() for k in DEFAULTS}

        def buttons(self):
            busy = self.job is not None
            self.auto.setEnabled(not busy)
            self.apply.setEnabled(not busy and self.engine is not None and self.from_siril)
            self.apply.setToolTip("" if self.from_siril else "Available when the starless image is the one open in Siril")
            self.tiff.setEnabled(not busy and self.engine is not None)

        def say(self, text, warn=False):
            self.msg.setObjectName("warn" if warn else "")
            self.msg.setStyleSheet("color:#ffb38a" if warn else "")
            self.msg.setText(text)

        def find_stars(self, path):
            c = companion(path)
            if c and not self.files["stars"].text():
                self.files["stars"].setText(c)

        def set_starless(self, p):
            self.from_siril = False
            self.files["starless"].setReadOnly(False)
            self.files["starless"].setText(p)
            self.find_stars(p)

        def browse(self, key):
            start = os.path.dirname(self.files[key].text() or self.files["starless"].text())
            p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Choose the file", start, "FITS (*.fit *.fits *.fts)")
            if p:
                self.set_starless(p) if key == "starless" else self.files[key].setText(p)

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

        def analyse(self):
            f = {k: e.text().strip() for k, e in self.files.items()}
            if not self.from_siril and not f["starless"]:
                return self.say("Choose the starless image first.", True)
            from_siril, warns = self.from_siril, []

            def work(note):
                def log(m, kind=""):
                    siril.log(m, kind)
                    if kind == "warn":
                        warns.append(m)
                src = siril.source() if from_siril else Fits(f["starless"])
                e = Engine(src, Fits(f["stars"]) if f["stars"] else None, Fits(f["ref"]) if f["ref"] else None, log, lambda m, p: (note(m + "…"), siril.progress(m, p)))
                return e.analyse()

            def ok(e):
                self.engine, self.view.band = e, e.band
                q = self.sl["half"]
                q.blockSignals(True); q.setValue(round(e.band["half"] * 100)); q.blockSignals(False)
                q.valueChanged.emit(q.value()); self.t_fit.stop()
                self.draw()
                self.say(" ".join(warns) if warns else "Done. If the band does not follow the Milky Way, drag the two dots.", bool(warns))
                siril.progress("Done", 1.)
                if on_ready:
                    on_ready(self)
            self.start(work, ok)

        def refit_later(self):
            if self.engine is not None:
                self.engine.band["half"] = self.sl["half"].value() / 100
                self.view.update()
                self.t_fit.start()

        def refit(self):
            if self.engine is None:
                return
            if not self.start(lambda note: self.engine.fit_sky(), lambda _: (self.draw(), self.say("Gradient recomputed."))):
                self.t_fit.start()

        def draw_later(self):
            self.t_draw.start()

        def draw(self):
            if self.engine is not None and hasattr(self.engine, "scale"):
                self.view.set_image(self.engine.preview(self.params()))

        def toggle_band(self, on):
            self.view.show_band = on
            self.view.update()

        def reset(self):
            for k, v in DEFAULTS.items():
                self.sl[k].setValue(v)

        def export(self, tiff):
            folder, P, e = None, self.params(), self.engine
            path = self.files["starless"].text()
            name = os.path.splitext(os.path.basename(path))[0] or "milky_way"
            if tiff:
                folder = QtWidgets.QFileDialog.getExistingDirectory(self, "TIFF folder", os.path.dirname(path))
                if not folder:
                    return

            def work(note):
                e.progress = lambda m, p: (note(f"{m}… {min(p, 1) * 100:.0f}%"), siril.progress(m, p))
                img, files = e.render(P, folder, name, True, not tiff)
                if not tiff:
                    siril.put(img)
                return files
            self.start(work, lambda files: self.say("Saved: " + ", ".join(os.path.basename(x) for x in files) if tiff
                                                    else "Applied in Siril. Save it under a new name; Undo brings the starless image back."))

        def closeEvent(self, ev):
            if self.job is not None:
                self.job.wait()
            ev.accept()

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv[:1])
    win = Window()
    win.show()
    if on_ready:
        win.analyse()
    app.exec()


def main():
    p = argparse.ArgumentParser(description="Milky Way: from a linear starless image to a finished night sky")
    p.add_argument("image", nargs="?", help="same as --starless")
    p.add_argument("--auto", action="store_true", help="run everything without a window")
    p.add_argument("--starless", help="linear starless FITS (default: the image open in Siril)")
    p.add_argument("--stars", help="starmask FITS")
    p.add_argument("--reference", help="stack from before background extraction")
    p.add_argument("--tiff", help="folder for the 16-bit TIFFs")
    p.add_argument("--no-stars", action="store_true", help="do not add the stars")
    p.add_argument("--band", type=float, nargs=5, metavar=("X0", "Y0", "X1", "Y1", "HALF_WIDTH"), help="manual band, as fractions of the image (0-1, from the top left)")
    p.add_argument("--params", default="{}", help='fine tuning as JSON, e.g. {"brightness":120,"blackness":110}')
    p.add_argument("--version", action="version", version=VERSION)
    a = p.parse_args()
    a.starless = a.starless or a.image
    siril = Siril()
    if a.auto or (siril.api is not None and siril.api.is_headless()):
        try:
            run_headless(a, siril)
        except Exception as e:
            siril.log("Error: " + str(e), "err")
            sys.exit(1)
    else:
        run_gui(siril, a.starless, a.stars, a.reference)


if __name__ == "__main__":
    main()
