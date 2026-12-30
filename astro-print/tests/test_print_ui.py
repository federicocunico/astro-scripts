"""Drives the real window off screen, without Siril: open, compare, zoom, change paper, tune, save.

To refresh the picture used in the README:  UPDATE_SCREENSHOT=1 pytest astro-print/tests/test_print_ui.py
"""
import os
from pathlib import Path

import numpy as np
import pytest
import tifffile

pytest.importorskip("PyQt6")
from PyQt6 import QtCore, QtTest, QtWidgets

import Astro_Print as ap


class NoSiril(ap.Siril):
    """What the script gets when it is started on its own."""

    def __init__(self):
        self.api = None


class FakeSiril(NoSiril):
    """Stands in for Siril with one image open."""
    loaded = True

    def __init__(self, image):
        super().__init__()
        self.image = image

    def path(self):
        return "/somewhere/m42.fit"

    def source(self):
        return self.image, None, 16


def drive(steps, siril=None, image=None, start=None):
    """Opens the window, runs `steps(window, wait)` once the photo is loaded, closes it."""
    outcome = {}

    def ready(w):
        def wait(limit=60000):
            timer = QtCore.QElapsedTimer()
            timer.start()
            QtTest.QTest.qWait(20)
            while w.job is not None or w.timer.isActive():
                QtTest.QTest.qWait(20)
                assert timer.elapsed() < limit, "the window is stuck"

        def run():
            if outcome:
                return
            outcome["ran"] = True
            try:
                wait()
                steps(w, wait)
            except BaseException as e:
                outcome["error"] = e
            finally:
                w.close()
        QtCore.QTimer.singleShot(0, run)

    ap.run_gui(siril or NoSiril(), image, start, ready)
    assert outcome.get("ran"), "the photo was not loaded"
    if "error" in outcome:
        raise outcome["error"]


def pixels(w):
    q = w.view.img
    return np.frombuffer(q.constBits().asstring(q.sizeInBytes()), np.uint8).reshape(q.height(), q.bytesPerLine())[:, :q.width() * 3].astype(float)


def test_full_session_without_siril(example, tmp_path, monkeypatch):
    monkeypatch.setattr(QtWidgets.QFileDialog, "getExistingDirectory", lambda *a, **k: str(tmp_path))

    def steps(w, wait):
        assert w.save.isEnabled() and w.sheet.isEnabled()
        prepared = pixels(w)
        w.modes.button(1).click()
        wait()
        plain = pixels(w)
        assert prepared.mean() > plain.mean(), "the preparation makes the print brighter"
        w.modes.button(0).click()
        wait()
        assert np.percentile(pixels(w), 1) < np.percentile(plain, 1), "paper is less black than the monitor"
        w.modes.button(2).click()

        middle = w.view.box().center().toPoint()
        QtTest.QTest.mouseClick(w.view, QtCore.Qt.MouseButton.LeftButton, pos=middle)
        wait()
        assert w.view.real and "go back" in w.hint.text()
        QtTest.QTest.mouseClick(w.view, QtCore.Qt.MouseButton.LeftButton, pos=middle)
        wait()
        assert not w.view.real

        w.w["paper"].setCurrentIndex(w.w["paper"].findData("matte"))
        wait()
        assert w.w["floor"].value() == 8 and w.w["dmax"].value() == 1.65 and "black is 16.7" in w.msg.text()
        w.w["size"].setEditText("9")
        w.w["sky"].setValue(150)
        wait()
        assert w.params()["size"] == "9" and "9 x 5 cm" in w.msg.text()

        w.jpeg.setChecked(True)
        w.save.click()
        wait()
        assert "Saved" in w.msg.text()
        w.sheet.click()
        wait()
        w.reset()
        wait()
        assert w.params()["sky"] == 100 and w.params()["paper"] == "matte"

    drive(steps, image=example)
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == ["milky_way_sky_print_5x9cm_matte.jpg", "milky_way_sky_print_5x9cm_matte.tif", "milky_way_sky_test_matte.jpg"]
    assert tifffile.imread(tmp_path / names[1]).shape == (585, 1063, 3)


def test_image_open_in_siril(example):
    def steps(w, wait):
        assert w.from_siril and w.file.text() == "/somewhere/m42.fit" and w.save.isEnabled()

    drive(steps, FakeSiril(ap.read_image(example)[0]))


def test_bad_input_gives_a_message_and_the_window_goes_on(example, tmp_path):
    bad = tmp_path / "bad.tif"
    bad.write_text("this is not a TIFF file")

    def steps(w, wait):
        w.load(str(bad))
        wait()
        assert w.msg.text().startswith("Error:") and w.save.isEnabled()
        w.w["size"].setEditText("huge")
        wait()
        assert "Print size not understood" in w.msg.text()
        w.set_profile(str(bad))
        assert w.msg.text().startswith("Error:") and w.profile.text() == ""

    drive(steps, image=example)


@pytest.mark.skipif(not os.environ.get("UPDATE_SCREENSHOT"), reason="only when refreshing the README picture")
def test_screenshot(example):
    root = Path(__file__).resolve().parents[1]

    def steps(w, wait):
        w.file.setText("examples/milky_way_sky.png")
        w.resize(1280, 900)
        w.draw()
        QtTest.QTest.qWait(200)
        assert w.grab().save(str(root / "docs" / "window.png"))

    drive(steps, image=example)
