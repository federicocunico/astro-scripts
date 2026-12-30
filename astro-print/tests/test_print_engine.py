"""Checks the numbers on synthetic skies with a known answer, and the files that are written."""
import imagecodecs
import numpy as np
import pytest
import tifffile
from PIL import Image
from scipy import ndimage as ndi

import Astro_Print as ap

SRGB = ap.Space("srgb")


def sky(H=600, W=900, stars=True, noise=.0003, colour=(1., 1., 1.), star_colour=(1., 1., 1.)):
    """Linear image: dark sky, one broad nebula, a grid of round stars of known brightness."""
    y, x = np.mgrid[:H, :W]
    img = (.004 + .06 * np.exp(-((x - W / 2) / (W / 5)) ** 2 - ((y - H / 2) / (H / 5)) ** 2))[..., None] * np.array(colour)
    if stars:
        dots = np.zeros((H, W))
        dots[60::120, 75::150] = 1
        img = img + ndi.gaussian_filter(dots, 1.6)[..., None] * 14 * np.array(star_colour)
    return np.clip(img + np.random.default_rng(1).normal(0, noise, (H, W, 3)), 0, 1)


def engine(linear, **k):
    return ap.Engine((SRGB.enc(linear) * 65535 + .5).astype(np.uint16), **k)


def L_out(e, L, **P):
    Y, out = e.curve(e.params(P))
    return float(np.interp(L, ap.lightness(Y), ap.lightness(out)))


# ---- tones
def test_eye_model_matches_the_dicom_standard():
    assert ap.Eye.lum[0] == pytest.approx(.05, rel=.001) and ap.Eye.lum[-1] == pytest.approx(3993.4, rel=.001)


@pytest.mark.parametrize("paper", ap.PAPERS)
@pytest.mark.parametrize("light", ap.LIGHTS)
def test_curve_is_sound(paper, light):
    e = engine(sky())
    for P in ({}, dict(sky=200, contrast=200), dict(shadows=200, brightness=150), dict(brightness=60, contrast=0, sky=0)):
        _, out = e.curve(e.params(dict(P, paper=paper, light=light)))
        assert out[-1] == 1 and (np.diff(out) >= 0).all()
        assert SRGB.enc(out[0]) * 255 == pytest.approx(ap.PAPERS[paper]["floor"], abs=.01), "black stays at the last value that prints black"


def test_curve_follows_paper_and_light():
    e = engine(sky())
    assert L_out(e, 25, paper="matte") > L_out(e, 25, paper="luster") + 2 > 27
    assert L_out(e, 25, light="museum") > L_out(e, 25, light="home") > L_out(e, 25, light="iso")


def test_no_correction_leaves_the_tones_alone():
    e = engine(sky())
    black = float(ap.lightness(np.array(ap.PAPERS["luster"]["dmax"] and 10 ** -ap.PAPERS["luster"]["dmax"])))
    for L in (5, 20, 50, 80):
        assert L_out(e, L, shadows=0, contrast=100 - 2 * black) == pytest.approx(L, abs=.3)


def test_sky_stays_down_and_can_be_darkened():
    e = engine(sky())
    e.params()
    assert L_out(e, e.sky, sky=100) < L_out(e, e.sky, sky=0)
    assert L_out(e, e.sky, sky=180) < L_out(e, e.sky, sky=100)
    assert L_out(e, 45, sky=180) > 40, "the nebula is not dragged down with the sky"


# ---- resizing and detail
@pytest.mark.parametrize("size", ["5x7.5", "7.6x11.4", "15x22"])
def test_resizing_keeps_star_light_and_makes_no_dark_rings(size):
    e = engine(sky(noise=0))
    g = e.layout(e.params(dict(size=size)))
    k = g["w"] / e.W
    x = e.resample(g["box"], g["w"], g["h"]) @ SRGB.lum
    y0, x0, r = int(60.5 * k), int(75.5 * k), int(9 * k) + 2
    patch = x[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1]
    level = np.median(x[:4])
    assert (patch - level).sum() / k ** 2 == pytest.approx(14, rel=.03)
    assert patch.min() > level * .9


def test_strips_join_without_seams():
    e = engine(sky())
    P = e.params(dict(size="7x10.5"))
    g = e.layout(P)
    whole = e.finish(P, g, 0, g["h"])
    parts = np.concatenate([e.finish(P, g, y, min(y + 130, g["h"])) for y in range(0, g["h"], 130)])
    assert np.abs(whole - parts).max() < 1e-4
    assert np.abs(whole[200:300, 300:500] - e.finish(P, g, 200, 300, 300, 500)).max() < 1e-4


def test_sharpening_works_on_stars_not_on_noise():
    e = engine(sky(noise=.0004))
    P = dict(size="7.62x11.43")
    a, b = (e.finish(e.params(dict(P, sharpness=v)), e.layout(e.params(P)), 0, 300) @ SRGB.lum for v in (0, 100))
    calm = (slice(5, 40), slice(5, 60))
    assert b[calm].std() < a[calm].std() * 1.25
    peaks = lambda v: v[58:63, 73:78].max() - v[50:71, 65:86].mean()
    assert peaks(b) > peaks(a) and b[45:76, 60:91].min() > a[45:76, 60:91].min() - .04


def test_colour_noise_goes_and_star_colour_stays():
    e = engine(sky(noise=.0025, star_colour=(1., .55, .3)))
    P = dict(size="7.62x11.43", sharpness=0)
    a, b = (e.finish(e.params(dict(P, colour_noise=v)), e.layout(e.params(P)), 0, e.layout(e.params(P))["h"]) for v in (0, 50))
    spread = lambda v: (v[270:330, 480:560, 0] - v[270:330, 480:560, 2]).std()
    assert spread(b) < .5 * spread(a)
    star = lambda v: v[60, 75, 0] - v[60, 75, 2]
    assert star(b) == pytest.approx(star(a), abs=.05)


# ---- geometry
def test_print_geometry():
    e = engine(sky(800, 1200))
    get = lambda **P: e.layout(e.params(P))
    g = get(size="10x15")
    assert (g["W"], g["H"]) == (1772, 1181) and g["real"] == pytest.approx(1200 / 15 * 2.54)
    g = get(size="10x15", ppi=0)
    assert (g["W"], g["H"]) == (1200, 800)
    g = get(size="13x18", fit="border", margin=1)
    assert (g["W"], g["H"]) == (2126, 1535) and g["x"] >= 118 and g["y"] >= 118 and g["w"] / g["h"] == pytest.approx(1.5, abs=.01)
    g = get(size="13x18", fit="crop")
    assert (g["w"], g["h"]) == (2126, 1535) and g["box"][2] / g["box"][3] == pytest.approx(18 / 13, abs=.01) and g["box"][0] > 0
    assert get(size="A4")["W"] == get(size="29.7")["W"] == round(29.7 / 2.54 * 300)
    for bad in ("banana", "10x15x20", "0"):
        with pytest.raises(ValueError):
            get(size=bad)


def test_automatic_size_never_invents_pixels():
    for W, size in ((7600, "40x60"), (4100, "20x30"), (900, "10x15")):
        e = engine(sky(90, 135, stars=False))
        e.W, e.H = W, W * 2 // 3
        assert e.auto_size() == size


# ---- files
def test_all_formats_are_read_alike_and_at_full_depth(tmp_path):
    a = (SRGB.enc(sky(200, 300)) * 65535 + .5).astype(np.uint16)
    tifffile.imwrite(tmp_path / "a.tif", a, photometric="rgb")
    tifffile.imwrite(tmp_path / "f.tif", (a / 65535).astype(np.float32), photometric="rgb")
    (tmp_path / "a.png").write_bytes(imagecodecs.png_encode(np.dstack([a, np.full(a.shape[:2], 65535, np.uint16)])))
    cards = ["SIMPLE  =                    T", "BITPIX  =                  -32", "NAXIS   =                    3", "NAXIS1  =                  300",
             "NAXIS2  =                  200", "NAXIS3  =                    3", "END"]
    (tmp_path / "a.fit").write_bytes("".join(c.ljust(80) for c in cards).ljust(2880).encode()
                                     + np.moveaxis((a / 65535).astype(">f4")[::-1], -1, 0).tobytes())
    for name in ("a.tif", "f.tif", "a.png", "a.fit"):
        img, _, bits = ap.read_image(str(tmp_path / name))
        v = img / (65535 if img.dtype == np.uint16 else 1)
        assert bits >= 16 and np.abs(v - a / 65535).max() < 1e-5, name
        assert len(np.unique(np.round(v[..., 1] * 65535))) > 2000, "cut to 8 bits"


def test_written_files(tmp_path):
    e = engine(sky())
    P = dict(size="6x8", fit="border", margin=.5)
    tif, jpg = e.render(P, str(tmp_path), "m42", True, True)
    assert tif.endswith("m42_print_6x8cm_general.tif")
    with tifffile.TiffFile(tif) as t:
        page = t.pages[0]
        a = page.asarray()
        assert a.dtype == np.uint16 and a.shape == (709, 945, 3) and page.tags[34675].value == SRGB.icc
        assert page.tags["XResolution"].value[0] / page.tags["XResolution"].value[1] == pytest.approx(300)
    assert a[:50].max() == 0, "the black border is really black"
    assert len(np.unique(a)) > 3000
    with Image.open(jpg) as im:
        assert im.size == (945, 709) and round(im.info["dpi"][0]) == 300 and im.info["icc_profile"] == SRGB.icc
        assert np.abs(np.asarray(im, float) - a / 257.).mean() < 1.2
    again = e.render(P, str(tmp_path), "m42")
    assert again[0] != tif, "existing files are never overwritten"


def test_dithering_keeps_faint_gradients():
    v = np.repeat(np.linspace(.05, .054, 4000, dtype=np.float32)[None], 64, 0)[..., None].repeat(3, 2)
    smooth = lambda q: ndi.uniform_filter1d(q[..., 0].mean(0), 200)[200:-200]
    plain = np.abs(smooth(np.floor(v * 255 + .5)) - smooth(v * 255)).max()
    assert np.abs(smooth(ap.to_8bit(v, 0).astype(float)) - smooth(v * 255)).max() < .15 < plain


def test_test_sheet(tmp_path):
    e = engine(sky())
    path = e.test_sheet(dict(size="8x12"), str(tmp_path), "m42", paper_size="10x15")
    a = tifffile.imread(path)
    assert a.shape == (1181, 1772, 3)
    row = a[-200, :, 1] / 257.
    assert {2, 4, 8, 16, 30} <= set(np.round(row).astype(int)), "near-black boxes with exact values"


# ---- colour management
def test_adobe_rgb_shows_the_same_colours():
    e = engine(sky(colour=(1., .6, .5)))
    a = e.preview(dict(space="srgb"), "screen")
    b = e.preview(dict(space="adobe"), "screen")
    assert np.abs(a - b).max() < .01


def test_profile_keeps_colours_inside_the_paper(tmp_path):
    path = tmp_path / "paper.icc"
    path.write_bytes(imagecodecs.cms_profile("rgb", whitepoint=(.3127, .329, 1.), primaries=(.50, .33, 1, .31, .48, 1, .20, .17, 1), gamma=2.2))
    p = ap.PrinterProfile(str(path), SRGB)
    colours = np.array([[[.9, .1, .1], [.1, .1, .9], [.5, .5, .5], [.55, .5, .48]]], np.float32)
    load = p.load(colours)[0]
    assert load[0] > 1 and load[1] > 1 and load[2] < .8 and load[3] < .8
    e = engine(np.broadcast_to(SRGB.dec(colours), (100, 4, 3)).repeat(40, 1).copy())
    e.params(dict(profile=str(path)))
    out = e.gamut(SRGB.dec(colours))
    assert (p.load(SRGB.enc(out))[0] < 1.1).all()
    assert np.abs(out[0, 2:] - SRGB.dec(colours)[0, 2:]).max() < .002, "printable colours are not touched"
    assert out @ SRGB.lum == pytest.approx(SRGB.dec(colours) @ SRGB.lum, abs=.002)


# ---- papers and ranges
def test_file_range_matches_known_colours():
    r = ap.file_reach("srgb")
    for L, C, hue in ((54.29, 106.8, 40.9), (87.82, 113.3, 134.4), (29.57, 131.2, 301.4)):      # red, green and blue of sRGB in CIELAB D50
        assert float(r(L, hue)) == pytest.approx(C, abs=5)
    assert float(ap.file_reach("adobe")(80, 150)) > float(r(80, 150)) + 15


def test_every_paper_has_sound_data():
    tables = ap.paper_reach()
    volume = {k: float((np.asarray(t) ** 2).sum()) for k, t in tables.items()}
    assert list(tables) == list(ap.PAPERS) and len({v["label"] for v in ap.PAPERS.values()}) == len(ap.PAPERS)
    for k, p in ap.PAPERS.items():
        black = ap.lightness(np.array(10 ** -p["dmax"]))
        assert 1 < p["dmax"] < 2.7 and 20 < tables[k].max() < 130
        assert tables[k][np.array(ap.REACH_L) < black - 5].max(initial=0) == 0, f"{k}: colours below its own black"
    assert volume["baryta"] > volume["glossy"] > volume["matte"] > volume["plain"]
    assert volume["general"] < min(volume[k] for k in ("glossy", "luster", "photo-matte", "baryta")), "the general paper promises less than the others"


def test_measuring_a_profile_finds_its_range(tmp_path):
    path = tmp_path / "srgb.icc"
    path.write_bytes(SRGB.icc)
    assert np.abs(ap.PrinterProfile(str(path), SRGB).reach.table - ap.Reach(ap.measure_reach(SRGB.icc)).table).max() < .01
    assert float(ap.PrinterProfile(str(path), SRGB).reach(50, 45)) == pytest.approx(float(ap.file_reach("srgb")(50, 45)), abs=1), "same answer from the coarse and the fine grid"


def test_vivid_colours_are_reported_and_dulled_in_the_simulated_print():
    e, grey = engine(sky(stars=False, colour=(3., .3, .3))), engine(sky(stars=False))
    r = e.report(dict(paper="plain", colour=200))
    assert r["out_of_gamut"] > 5 and "more vivid than this paper" in " ".join(r["warnings"])
    assert grey.report(dict(paper="plain"))["out_of_gamut"] == 0
    # one blue, bright enough for every black: photo paper holds it, plain paper does not
    blue = SRGB.dec(np.array([[[.35, .42, .7]]], np.float32))
    held = {k: bool(e.outside(blue, e.params(dict(paper=k)))[0, 0]) for k in ("baryta", "glossy", "general", "plain")}
    assert held == dict(baryta=False, glossy=False, general=False, plain=True)
    seen = {k: float(np.ptp(e.on_paper(SRGB.enc(blue), e.params(dict(paper=k))))) for k in held}
    assert seen["baryta"] > seen["plain"] + .05
    assert np.ptp(grey.preview(dict(paper="plain")), axis=-1).max() < .06, "greys stay grey"


def test_density_set_by_hand_moves_the_range_with_the_black():
    e = engine(sky())
    P = e.params(dict(paper="glossy", dmax=1.6))
    assert float(e.reach(P)(16., 40)) < 6 and float(e.reach(P)(99.9, 40)) < 3
    assert float(e.reach(P)(60, 40)) == pytest.approx(float(e.reach(e.params(dict(paper="glossy")))(54, 40)), abs=.5), "60 is as far between black 18 and white as 54 is between black 5.7 and white"


@pytest.mark.parametrize("size", [(1720, 1240), (560, 404)])
def test_range_chart(example, size):
    e = ap.Engine(*ap.read_image(example))
    c = ap.RangeChart(e, dict(paper="glossy"), *size)
    assert c.image.shape == (size[1], size[0], 3) and c.image.dtype == np.uint8
    r = e.report(dict(paper="glossy"))
    assert c.sky[0] == pytest.approx(r["sky_screen"], abs=.1) and c.sky[2] == pytest.approx(r["sky_paper"], abs=.2) and c.black == pytest.approx(r["paper_black"], abs=.1)
    assert 100 > c.share > ap.RangeChart(e, dict(paper="matte"), *size).share > ap.RangeChart(e, dict(paper="plain"), *size).share > 10
    # a click on the circle gives the hue of that point
    x0, y0, side, ma, mb, half = c.disc
    for hue in (20, 150, 290):
        a, b = 60 * np.cos(np.radians(hue)), 60 * np.sin(np.radians(hue))
        at = ((x0 + (a - ma + half) / (2 * half) * side) * c.u / c.W, (y0 + (mb + half - b) / (2 * half) * side) * c.u / c.H)
        assert c.pick(*at) == pytest.approx(hue, abs=1) and ap.hue_name(hue).capitalize() in c.describe(*at)
    assert c.pick(.9, .1) is None
    x0, x1, y0, y1, wide = c.cut
    assert "The paper reaches 0, the file" in c.describe((x0 + 3) * c.u / c.W, (y1 - 3) * c.u / c.H)
    x0, x1, y0, y1 = c.scale
    assert "darker than this paper" in c.describe((x0 + 2) * c.u / c.W, (y0 + 5) * c.u / c.H) and "Lightness 50" in c.describe((x0 + x1) / 2 * c.u / c.W, (y0 + 5) * c.u / c.H)


# ---- advice
def test_warnings():
    words = lambda e, **P: " ".join(e.report(P)["warnings"])
    assert "looks linear" in words(engine(sky(stars=False) * .02))
    assert "looks linear" not in words(engine(sky()))
    assert "8-bit" in words(ap.Engine((SRGB.enc(sky()) * 255).astype(np.uint8), bits=8))
    assert "pixels per inch" in words(engine(sky()), size="40x60")
    with pytest.raises(ValueError, match="Unknown setting"):
        engine(sky()).params(dict(brigthness=3))


def test_example_photo(example, tmp_path):
    e = ap.Engine(*ap.read_image(example))
    r = e.report({})
    assert not e.linear and r["warnings"] == [] and r["sky_paper"] > r["paper_black"]
    assert tifffile.imread(e.render({}, str(tmp_path), "sky")[0]).shape[1] == r["pixels"][0]
