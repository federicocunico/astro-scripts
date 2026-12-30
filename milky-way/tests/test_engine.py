"""Checks of the numerical part, on synthetic skies with a known answer and on the example data."""
import json

import numpy as np
import pytest
import tifffile

import Milky_Way as mw

W, H = 1500, 1000


def synthetic(band=True, lamp=False, ground=True, seed=0):
    """Sky gradient + optional Milky Way (tilted 20 degrees) + stars. Returns (starless, starmask)."""
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[0:H, 0:W].astype(np.float32)
    a = np.radians(20)
    d = (x - W / 2) * np.cos(a) + (y - H / 2) * np.sin(a)
    glow = np.exp(-.5 * (d / (.07 * W)) ** 2)
    sky = 1e-3 + 4e-4 * (y / H) ** 2 + 2e-4 * x / W
    colour = np.array([1.3, 1., .8])[:, None, None]
    img = np.repeat(sky[None], 3, 0) + rng.normal(0, 4e-6, (3, H, W))
    if band:
        img = img + 1.2e-4 * glow * colour
    if lamp:
        img = img + 3e-3 * np.exp(-np.hypot(x - W, y - .6 * H) / 150)
    stars = np.zeros((3, H, W), np.float32)
    density = .001 + (.006 * glow if band else 0)
    yy, xx = np.nonzero(rng.random((H, W)) < density)
    stars[:, yy, xx] = rng.pareto(1.5, len(yy)) * 4e-4 * np.array([1.24, 1., 1.14])[:, None]
    if ground:
        img[:, int(.85 * H):] = 0
        stars[:, int(.85 * H):] = 0
    flip = lambda t: t[:, ::-1].astype(np.float32).copy()      # FITS rows start at the bottom
    return mw.Pixels(flip(img)), mw.Pixels(flip(stars))


def analyse(starless, stars=None):
    messages = []
    engine = mw.Engine(starless, stars, log=lambda m, kind="": messages.append((kind, m)))
    return engine.analyse(), messages


def tilt(engine):
    (x0, y0), (x1, y1) = engine.band["p"]
    return np.degrees(np.arctan2(-(x1 - x0) * engine.W, (y1 - y0) * engine.H))


def test_band_is_found_where_it_is():
    engine, _ = analyse(*synthetic())
    assert engine.sure
    assert tilt(engine) == pytest.approx(20, abs=4)
    centre = np.abs(engine.distance(engine.h, engine.w))[engine.h // 2, engine.w // 2]
    assert centre < .03


def test_gradient_is_removed_and_milky_way_kept():
    engine, _ = analyse(*synthetic())
    lum = engine.sky_small @ mw.LUM
    d = np.abs(engine.distance(engine.h, engine.w))
    ok = engine.valid & engine._above()
    peak = np.median(lum[ok & (d < .02)])
    sides = lum[ok & (d > .3)]
    assert peak == pytest.approx(1.2e-4 * (np.array([1.3, 1, .8]) @ mw.LUM), rel=.15)
    assert abs(np.median(sides)) < .04 * peak


def test_flat_ground_is_not_sky():
    engine, _ = analyse(*synthetic())
    assert not engine.valid[int(.88 * engine.h):].any()
    assert engine.cut == pytest.approx(.15, abs=.06)


@pytest.mark.parametrize("lamp", [False, True])
def test_warns_when_there_is_no_milky_way(lamp):
    engine, messages = analyse(*synthetic(band=False, lamp=lamp))
    assert not engine.sure
    assert any(kind == "warn" and "no obvious Milky Way" in m for kind, m in messages)


def test_uncalibrated_colour_is_balanced_from_the_stars(example):
    engine, _ = analyse(*(mw.Fits(p) for p in example))
    assert 1.7 < engine.wb[0] < 2.6 and 1.3 < engine.wb[2] < 2.1


def test_example_data(example):
    engine, _ = analyse(*(mw.Fits(p) for p in example))
    assert engine.sure
    assert 0 < tilt(engine) < 15                      # the galactic plane leans about 8 degrees here


def test_command_line_writes_tiffs(example, tmp_path, monkeypatch):
    monkeypatch.setattr("sys.argv", ["Milky_Way.py", "--auto", "--starless", example[0], "--tiff", str(tmp_path),
                                     "--params", json.dumps({"brightness": 120})])
    monkeypatch.setattr(mw, "s", None)                # never talk to a running Siril from a test
    mw.main()
    files = {p.stem.rsplit("_", 1)[-1]: tifffile.imread(p) for p in tmp_path.glob("*.tif")}
    assert set(files) == {"sky", "clouds", "stars"}
    shape = mw.Fits(example[0]).shape
    for a in files.values():
        assert a.shape == (shape[1], shape[2], 3) and a.dtype == np.uint16
    assert files["sky"].mean() > files["clouds"].mean()


def test_existing_files_are_never_overwritten(tmp_path):
    first = tmp_path / "a.tif"
    first.write_text("keep me")
    assert mw.free_name(str(first)).endswith("a_2.tif")
    assert first.read_text() == "keep me"
