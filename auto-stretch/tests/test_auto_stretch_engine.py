"""Checks of the numerical part, on synthetic skies with a known answer and on the example data."""
import json
import math
import sys

import numpy as np
import pytest
import tifffile

import Auto_Stretch as st


def galactic(d):
    """Galactic latitude and longitude of some directions, in degrees."""
    north, zero = st.unit(np.array([192.8595]), np.array([27.1283]))[0], st.unit(np.array([266.405]), np.array([-28.936]))[0]
    return np.degrees(np.arcsin(np.clip(d @ north, -1, 1))), np.degrees(np.arctan2(d @ np.cross(north, zero), d @ zero)) % 360


def synthetic(ra, de, field=40., W=1500, H=1000, colour=(.55, 1., .6), corner=1., sky=.004, seed=0, mirror=False, lens=None, level=0., dust=0., band=0., haze=0.):
    """The real stars of the catalogue as a camera would see them: known pointing, colour response and light loss in the corners."""
    rng = np.random.default_rng(seed)
    ra0, de0, V, bv = st.catalogue()[:4]
    xyz = st.unit(ra0, de0)
    c = st.unit(np.array([ra]), np.array([de]))[0]
    east = np.cross([0, 0, 1.], c)
    east /= np.linalg.norm(east)
    R = np.stack([-east, np.cross(c, east), -c], 1)
    f = W / 2 / math.tan(math.radians(field / 2))
    px, front = st.Camera(W, H, f, R=R).pixels(xyz)
    ok = front & (px > 6).all(1) & (px[:, 0] < W - 7) & (px[:, 1] < H - 7) & (V < 8.5)
    y, x = np.mgrid[0:H, 0:W].astype(np.float32)
    r2 = ((x - W / 2) ** 2 + (y - H / 2) ** 2) / ((W / 2) ** 2 + (H / 2) ** 2)
    loss = 1 - (1 - corner) * r2 if lens is None else lens(np.sqrt(r2))
    cloud = dust * np.clip(np.sin(x / 90) * np.sin(y / 70 + x / 200), 0, 1)
    a = np.repeat(((sky * (1 + .2 * x / W) + cloud) * loss)[None], 3, 0) * np.array(colour)[:, None, None]
    if band:                                            # the Milky Way with the colour of its stars, and a blue haze of the sky right on top of it
        p = np.stack([x[::10, ::10].ravel(), y[::10, ::10].ravel()], 1)
        lat, lon = galactic(st.Camera(W, H, f, R=R).look(p) @ R.T)
        light = band * np.exp(-(lat / 6) ** 2)[:, None] * np.stack([np.interp(lon, np.arange(12) * 30, st.BAND[0], period=360), np.ones_like(lon), np.interp(lon, np.arange(12) * 30, st.BAND[1], period=360)], 1)
        light[:, 2] += haze * np.exp(-((p[:, 0] - W / 2) ** 2 + (p[:, 1] - H / 2) ** 2) / (2 * (W / 8) ** 2))
        light = st.enlarge(light.reshape(*x[::10, ::10].shape, 3).astype(np.float32), (H, W), 10)
        a += np.moveaxis(light, -1, 0) * np.array(colour)[:, None, None]
    k = np.arange(-6, 7)
    for (u, v), m, b in zip(px[ok], V[ok], np.where(np.isfinite(bv[ok]), bv[ok], .6)):
        i, j = int(round(v)), int(round(u))
        g = np.exp(-((k[None] + j - u) ** 2 + (k[:, None] + i - v) ** 2) / 2 / 1.3 ** 2)
        light = .5 * 10 ** (-.4 * (m - 4.)) * loss[i, j]
        for n, (q, s) in enumerate(zip(colour, (st.SLOPES[0], 0, st.SLOPES[1]))):
            a[n, i - 6:i + 7, j - 6:j + 7] += light * q * math.exp(s * (b - st.SUN)) * g
    a = np.minimum(a + level + rng.normal(0, 4e-5, a.shape), 1)
    if mirror:
        a = a[:, :, ::-1]
    src = st.Pixels(a[:, ::-1].astype(np.float32).copy())      # FITS rows start at the bottom
    src.focal, src.pixel = f * .004, 4.
    return src


def analyse(src, *steps, **options):
    messages = []
    e = st.Engine(src, log=lambda m, kind="": messages.append((kind, m)), **{"starnet": "no", **options})
    if not steps:
        return e.analyse(), messages
    for name in steps:
        getattr(e, name)()
    return e, messages


def centre(e):
    c = -e.cam.R[:, 2]
    return math.degrees(math.atan2(c[1], c[0])) % 360, math.degrees(math.asin(c[2]))


# ---- recognising the sky
@pytest.mark.parametrize("ra,de,field,mirror", [(83, 0, 40, False), (310, 42, 60, False), (56, 24, 25, False), (270, -25, 45, False), (100, 5, 40, True)])
def test_sky_is_recognised(ra, de, field, mirror):
    e, _ = analyse(synthetic(ra, de, field, mirror=mirror), "read", "sky")
    assert e.cam is not None
    a, d = centre(e)
    assert math.hypot((a - ra) * math.cos(math.radians(de)), d - de) < .15


def test_sky_is_recognised_without_focal_length():
    src = synthetic(83, 0, 40)
    src.focal = src.pixel = None
    e, _ = analyse(src, "read", "sky")
    assert e.cam is not None and math.degrees(2 * math.atan(e.mid.shape[1] / 2 / e.cam.f)) == pytest.approx(40, rel=.03)


def test_random_dots_are_not_a_sky():
    rng = np.random.default_rng(3)
    a = np.full((3, 800, 1200), .004, np.float32) + rng.normal(0, 4e-5, (3, 800, 1200)).astype(np.float32)
    for y, x, v in zip(rng.integers(10, 790, 900), rng.integers(10, 1190, 900), rng.pareto(1.2, 900) * .004):
        a[:, y - 1:y + 2, x - 1:x + 2] += min(v, .8)
    src = st.Pixels(np.minimum(a, 1))
    src.focal, src.pixel = 56., 9.
    e, messages = analyse(src, "read", "sky")
    assert e.cam is None and any("not recognised" in m for _, m in messages)


def test_known_targets():
    assert st.find_target("M42")[0] == st.find_target("orion nebula")[0] == "Orion Nebula"
    assert st.find_target("83.8 -5.4")[1:3] == (83.8, -5.4)
    assert st.find_target("Automatic") == st.find_target("") and st.find_target("galaxy")[3] == "galaxy"
    with pytest.raises(ValueError):
        st.find_target("not a thing")


@pytest.fixture
def orion_parts(example):
    return st.read_image(example[0]), st.read_image(example[1])


# ---- colours, gradient, flat
def test_white_balance_from_known_stars():
    e, messages = analyse(synthetic(83, 0, colour=(.5, 1., .7)), "read", "sky", "balance")
    assert e.wb == pytest.approx([1 / .5, 1, 1 / .7], rel=.02)
    assert any("stars of known colour" in m for _, m in messages)


def test_white_balance_without_recognising_the_sky():
    e, messages = analyse(synthetic(83, 0, colour=(.5, 1., .7)), "read")
    e.st, e.pairs = st.find_stars(e.mid.sum(-1), 3000), None
    e.balance()
    assert e.wb == pytest.approx([1 / .5, 1, 1 / .7], rel=.15) and any("estimated" in m for _, m in messages)


def test_faint_stars_do_not_decide_the_colours(monkeypatch):
    """With some lenses faint stars lose a fifth of their blue. They are the most numerous, but the balance must come from the bright ones."""
    e, _ = analyse(synthetic(83, 0), "read")
    peak = np.sort(10 ** np.random.default_rng(1).uniform(-3, 0, 2000))[::-1]
    light = np.stack([.5 * peak, peak, .7 * peak * np.where(peak < .08, .8, 1), peak], 1)
    e.st, e.pairs = np.zeros((2000, 3)), None
    monkeypatch.setattr(e, "photometry", lambda xy, size=4: light[:len(xy)])
    e.balance()
    assert e.wb == pytest.approx([1 / .5, 1, 1 / .7], rel=.01)


def test_colours_can_be_kept():
    assert (analyse(synthetic(83, 0), "read", "sky", "balance", colour="keep")[0].wb == 1).all()


def test_gradient_is_measured():
    e, _ = analyse(synthetic(83, 0, 40), "read", "sky", "balance", "fit_gradient")
    left, right = e.grad[:, 5:10].mean(), e.grad[:, -10:-5].mean()
    assert right / left == pytest.approx(1.2, abs=.02)


@pytest.mark.parametrize("colours", ["auto", "keep"])
def test_no_false_colours_in_the_milky_way(colours):
    """A blue haze exactly on the band cannot be seen from its sides: only the known colour of the stars gives it away."""
    src = synthetic(330, 55, 62, band=.0012, haze=.0003, seed=3)
    e, messages = analyse(src, colour=colours)
    y, x = np.mgrid[0:e.Q.shape[0], 0:e.Q.shape[1]] * e.q + e.q / 2
    lat, lon = galactic(e.cam.look(np.stack([x.ravel(), y.ravel()], 1) / e.B) @ e.cam.R.T)
    middle = (np.abs(lat) < 3) & (np.hypot(x - e.W / 2, y - e.H / 2).ravel() < e.W / 8)
    light = np.median((e.Q - e.black).reshape(-1, 3)[middle], 0)
    known = [np.interp(np.median(lon[middle]), np.arange(12) * 30, k, period=360) for k in st.BAND]
    said = any("False colours removed" in m for _, m in messages)
    if colours == "auto":
        assert said and light[0] / light[1] == pytest.approx(known[0], abs=.05) and light[2] / light[1] == pytest.approx(known[1], abs=.05)
    else:
        assert not said


def test_red_nebulae_stay_red():
    """The correction works over several degrees: hydrogen clouds inside the Milky Way keep their colour."""
    src = synthetic(330, 55, 62, band=.0012, seed=3)
    y, x = np.mgrid[0:1000, 0:1500]
    src.data = src.data.copy()
    src.data[0] += (.0005 * np.exp(-((x - 750) ** 2 + (y - 500) ** 2) / (2 * 14. ** 2))).astype(np.float32)
    e, _ = analyse(src)
    n = (e.Q - e.black)[498 // e.q:503 // e.q, 748 // e.q:753 // e.q].mean((0, 1))
    assert n[0] / n[1] > 1.6


@pytest.mark.parametrize("corner,missing", [(1., False), (.5, True)])
def test_missing_flat_is_noticed_and_estimated(corner, missing):
    e, _ = analyse(synthetic(83, 0, 40, corner=corner), "read", "sky", "balance", "fit_gradient")
    assert any("without a flat" in w for w in e.warnings) == missing
    if missing:
        assert float(e.lift[2, 2]) == pytest.approx(1 / corner, rel=.2)
        assert float(e.lift[e.lift.shape[0] // 2, e.lift.shape[1] // 2]) == pytest.approx(1, abs=.02)


def test_missing_flat_with_a_lens_that_darkens_all_at_once():
    """Flat for a third of the way, then a sudden fall, above a constant level and with dust all over: the case of the Pleiades at f/1.4."""
    lens = lambda r: 1 / (1 + .9 * np.clip((r - .3) / .7, 0, None) ** 2)
    e, messages = analyse(synthetic(83, 0, 40, lens=lens, level=.04, dust=1.5e-4), "read", "sky", "balance", "fit_gradient")
    assert any("without a flat" in w for w in e.warnings) and not any("glow" in m for _, m in messages)
    r = np.linspace(.05, .95, 10)
    assert e.lens(r ** 2) == pytest.approx(lens(r), rel=.1)
    h, w = e.small.shape[:2]
    y, x = np.mgrid[0:h, 0:w]
    d = np.hypot(x - w / 2, y - h / 2) / math.hypot(w / 2, h / 2)
    left = (e.small * e.wb - e.grad)[..., 1]
    rings = [np.percentile(left[e.valid & (np.abs(d - m) < .05)], 30) for m in np.arange(.1, .95, .1)]
    assert np.ptp(rings) < 1.2e-4                                    # 3% of the sky: no rings and no bright corners


def with_noisy_borders(landscape=0):
    src = synthetic(83, 0, 40)
    a = np.stack([src.rows(c, 0, src.shape[1]) for c in range(3)])
    rng, (_, h, w) = np.random.default_rng(5), a.shape
    a[:, :14] += rng.normal(0, 1.5e-4, (3, 14, w))
    a[:, :, w - 9:] += rng.normal(0, 1.5e-4, (3, h, 9))
    if landscape:
        a[:, h - landscape:] = 0
    return a.astype(np.float32), h, w


def test_noisy_borders_are_trimmed():
    a, h, w = with_noisy_borders()
    e, messages = analyse(st.Pixels(a[:, ::-1].copy()), "read")
    top, end, left, right = e.box
    assert 12 <= top <= 18 and 7 <= w - right <= 13 and (left, end) == (0, h)
    assert any("trimmed" in m for _, m in messages)
    assert not e.valid[:top // e.F].any()
    e, _ = analyse(st.Pixels(a[:, ::-1].copy()), "read", borders="keep")
    assert e.box == (0, h, 0, w)


def test_a_masked_landscape_is_not_a_border():
    a, h, w = with_noisy_borders(landscape=200)
    e, _ = analyse(st.Pixels(a[:, ::-1].copy()), "read")
    assert e.box[1] == h and e.box[0] >= 12


def test_trimmed_files_and_close_up_match(tmp_path):
    a, h, w = with_noisy_borders()
    e, _ = analyse(st.Pixels(a[:, ::-1].copy()))
    files = e.save({}, str(tmp_path), "x", layers=True)
    W, H = e.size
    full = tifffile.imread(files[0])
    assert (W, H) != (w, h) and all(tifffile.imread(f).shape == (H, W, 3) for f in files)
    near = e.close_up({}, 0, 0, 120, 80)                             # the first corner of the preview is the first corner of the file
    assert np.abs(near - full[:80, :120] / 65535).max() < 2e-3
    p = e.preview({})
    assert p.shape[1] / p.shape[0] == pytest.approx(W / H, rel=.02)


def test_pixels_left_by_starnet_are_repaired(orion_parts):
    src, starless = orion_parts
    a = np.stack([starless.rows(c, 0, starless.shape[1]) for c in range(3)])
    s = np.stack([src.rows(c, 0, src.shape[1]) for c in range(3)])
    y, x = np.unravel_index(np.argmax(np.where(np.arange(s.shape[2]) < 200, (s - a).sum(0), 0)[100:300]), (200, s.shape[2]))
    y += 100
    dirty = a.copy()
    dirty[:, y, x + 6:x + 11] += np.array([1, -1, 1, -1, 1]) * 2e-3                      # a row of light and dark pixels, six pixels away from a star
    out = []
    for k in (a, dirty):
        e, _ = analyse(st.Pixels(s[:, ::-1].copy()), focal=56., pixel=9.12, starless=st.Pixels(k[:, ::-1].copy()))
        out.append(e.close_up({}, (x + 8) / e.W, y / e.H, 20, 20, "starless"))
    assert np.abs(out[0] - out[1]).max() < .03


def test_warns_about_stretched_and_extracted_images():
    src = synthetic(83, 0)
    src.data = np.sqrt(np.maximum(src.data, 0)) + .1
    assert any("already stretched" in w for w in analyse(src, "read")[0].warnings)
    src = synthetic(83, 0)
    src.history = "Background extraction (Correction: Subtraction)"
    assert any("background extraction" in w for w in analyse(src, "read")[0].warnings)


# ---- the whole path on the example
@pytest.fixture(scope="module")
def orion(example):
    return analyse(st.read_image(example[0]), starless=st.read_image(example[1]))[0]


def test_example_is_developed(orion):
    assert orion.kind == "nebula" and not orion.warnings
    a = orion.preview({})
    sky = np.median(a @ st.LUM)
    assert .02 < sky < .15                                                                       # dark sky, not black
    assert np.percentile(a @ st.LUM, 99.9) > .5
    red = orion.close_up({}, .42, .41, 30, 60, "starless").mean((0, 1))
    assert red[0] > 1.5 * red[1]                                                                 # the nebula behind the Horsehead is red


def test_example_without_starnet(example, orion):
    e, _ = analyse(st.read_image(example[0]))
    a, b = e.preview({}, "starless"), orion.preview({}, "starless")
    assert np.corrcoef(a.ravel(), b.ravel())[0, 1] > .85


def test_preview_and_real_pixels_agree(orion):
    p, c = orion.preview({}, "starless"), orion.close_up({}, .5, .5, orion.W, orion.H, "starless")
    f = orion.q * orion.p
    assert np.abs(p - st.shrink(c, f)[:p.shape[0], :p.shape[1]]).mean() < .01


def test_every_setting_does_something(orion):
    base = orion.preview({})
    for k, v in st.DEFAULTS.items():
        a = orion.preview({k: v + 60})
        assert np.abs(a - base).max() > .004, k
        assert np.isfinite(a).all() and a.min() >= 0 and a.max() <= 1
    lum = lambda **P: float((orion.preview(P, "starless") @ st.LUM).mean())
    assert lum(darkness=160) < lum() < lum(darkness=50)
    assert float(orion.preview({"stars": 40}, "stars").mean()) < float(orion.preview({}, "stars").mean())


def test_masked_foreground_stays_black(example):
    src = st.read_image(example[0])
    a = np.array(src.data, np.float32)
    a = a / 65535 if a.max() > 2 else a
    a = np.stack([src.rows(c, 0, src.shape[1]) for c in range(3)])
    a[:, 700:] = 0
    e, _ = analyse(st.Pixels(a[:, ::-1].copy()), focal=56., pixel=9.12)
    out = e.close_up({}, .5, .5, e.W, e.H)
    assert out[702:].max() == 0
    edge, far = np.median(out[680:698] @ st.LUM), np.median(out[600:680] @ st.LUM)
    assert edge < 2 * far + .02                                                                  # no glow along the edge


def test_wrong_starless_is_refused(example):
    a = st.read_image(example[0])
    b = st.Pixels(np.full(a.shape, .3, np.float32))
    with pytest.raises(ValueError, match="does not come from this stack"):
        analyse(a, starless=b)
    with pytest.raises(ValueError, match="size of the stack"):
        analyse(a, starless=st.Pixels(np.full((3, 300, 300), .3, np.float32)))


# ---- StarNet, played by a small program
@pytest.fixture
def fake_starnet(tmp_path, monkeypatch):
    if sys.platform == "win32":
        pytest.skip("the stand-in is a shell script")
    monkeypatch.setattr(st, "WORK", str(tmp_path / "work"))
    p = tmp_path / "starnet2"
    p.write_text(f"""#!{sys.executable}
import shutil, sys
if "--help" in sys.argv: print("--linear"); sys.exit()
open({str(tmp_path / 'calls')!r}, "a").write("x")
print('{{"event":"progress","percent":50.0}}', flush=True)
shutil.copy(sys.argv[sys.argv.index("-i") + 1], sys.argv[sys.argv.index("-o") + 1])
""")
    p.chmod(0o755)
    return p


def test_starnet_is_used_and_remembered(example, fake_starnet, tmp_path):
    seen = []
    for _ in range(2):
        e, messages = analyse(st.read_image(example[0]), starnet=str(fake_starnet), progress=lambda m, p: seen.append(m))
        assert any(m == "Stars separated with StarNet" for _, m in messages)
    assert (tmp_path / "calls").read_text() == "x", "the second time the result is taken from the temporary folder"
    assert any("50%" in m for m in seen)
    assert np.allclose(e.starless.rows(1, 100, 110), e.src.rows(1, 100, 110), atol=1e-6)


def test_wrong_starnet_falls_back(example, tmp_path):
    e, messages = analyse(st.read_image(example[0]), starnet=str(tmp_path / "missing"))
    assert any("StarNet program" in w for w in e.warnings) and any("built-in" in m for _, m in messages)


# ---- command line
def run(monkeypatch, *args):
    monkeypatch.setattr("sys.argv", ["Auto_Stretch.py", *args])
    monkeypatch.setattr(st, "s", None)                # never talk to a running Siril from a test
    st.main()


def test_command_line_writes_every_file(example, tmp_path, monkeypatch):
    from PIL import Image
    run(monkeypatch, example[0], "--auto", "--starless", example[1], "--output", str(tmp_path), "--png", "--jpeg", "--layers", "--params", json.dumps({"stars": 90}))
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == ["orion_linear_starless.tif", "orion_linear_stars.tif", "orion_linear_stretched.jpg", "orion_linear_stretched.png", "orion_linear_stretched.tif"]
    a, n, s = (tifffile.imread(tmp_path / f"orion_linear_{k}.tif") / 65535 for k in ("stretched", "starless", "stars"))
    assert a.shape == (862, 1292, 3)
    assert np.abs(1 - (1 - n) * (1 - s) - a).max() < 1e-4                                       # the layers rebuild the picture with Screen
    j = np.asarray(Image.open(tmp_path / names[2]).convert("RGB")) / 255
    assert np.abs(j - a).mean() < .01


def test_wrong_requests_are_explained(example, monkeypatch, capsys):
    for args, words in ((("--params", '{"nothing": 1}'), "Unknown setting"), (("--target", "zzz"), "zzz")):
        with pytest.raises(SystemExit):
            run(monkeypatch, example[0], "--auto", "--starnet", "no", *args)
        assert words in capsys.readouterr().out


def test_existing_files_are_never_overwritten(tmp_path):
    first = tmp_path / "a.tif"
    first.write_text("keep me")
    assert st.free_name(str(first)).endswith("a_2.tif") and first.read_text() == "keep me"


def test_same_input_same_file():
    import time
    first = st.srgb_profile()
    now = time.time()
    while int(time.time()) == int(now):                  # the profile holds its creation time, to the second
        time.sleep(.05)
    assert st.srgb_profile() == first
