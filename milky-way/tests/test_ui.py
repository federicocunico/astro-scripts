"""Drives the real window off screen: load, compute, drag the band, move sliders, apply, export.

To refresh the picture used in the README:  UPDATE_SCREENSHOT=1 pytest tests/test_ui.py
"""
import os
from pathlib import Path

import numpy as np
import pytest
import tifffile

pytest.importorskip("PyQt6")
from PyQt6 import QtCore, QtTest, QtWidgets

import Milky_Way as mw

Left = QtCore.Qt.MouseButton.LeftButton


class FakeSiril:
    """Stands in for Siril: one image is open, and the result sent back is recorded."""
    api, loaded = None, True

    def __init__(self, path):
        self.file, self.result, self.messages = path, None, []

    def path(self):
        return self.file

    def source(self):
        return mw.Pixels(np.array(mw.Fits(self.file).data, np.float32))

    def put(self, image):
        self.result = image

    def log(self, message, kind=""):
        self.messages.append(message)

    def progress(self, message, fraction):
        pass


def drive(siril, steps, **files):
    """Opens the window, runs `steps(window, wait)` once the automatic analysis is done, closes it."""
    outcome = {}

    def wait(window, limit=60000):
        timer = QtCore.QElapsedTimer()
        timer.start()
        while window.job is not None or window.t_draw.isActive() or window.t_fit.isActive():
            QtWidgets.QApplication.processEvents()
            QtTest.QTest.qWait(20)
            assert timer.elapsed() < limit, "the window is stuck"

    def ready(window):
        def run():
            try:
                wait(window)
                steps(window, lambda: wait(window))
            except BaseException as e:
                outcome["error"] = e
            finally:
                window.close()
        QtCore.QTimer.singleShot(0, run)

    mw.run_gui(siril, on_ready=ready, **files)
    if "error" in outcome:
        raise outcome["error"]


def test_full_session(example):
    siril = FakeSiril(example[0])

    def steps(w, wait):
        assert Path(w.files["stars"].text()).name == "starmask_milkyway.fit", "the matching starmask is found by name"
        assert w.apply.isEnabled() and w.tiff.isEnabled()

        before = [list(p) for p in w.engine.band["p"]]
        dot = w.view.points()[0].toPoint()
        QtTest.QTest.mousePress(w.view, Left, pos=dot)
        QtTest.QTest.mouseMove(w.view, dot + QtCore.QPoint(40, 10))
        QtTest.QTest.mouseRelease(w.view, Left, pos=dot + QtCore.QPoint(40, 10))
        wait()
        assert w.engine.band["p"][0] != before[0] and w.engine.band["p"][1] == before[1]
        assert "recomputed" in w.msg.text()

        dark = w.engine.preview(w.params()).mean()
        w.sl["brightness"].setValue(160)
        wait()
        assert w.engine.preview(w.params()).mean() > dark

        w.reset()
        wait()
        assert w.params() == mw.DEFAULTS

        w.apply.click()
        wait()
        assert siril.result.shape == mw.Fits(example[0]).shape
        assert 0 <= siril.result.min() and siril.result.max() <= 1

    drive(siril, steps)


def test_tiff_export(example, tmp_path, monkeypatch):
    monkeypatch.setattr(QtWidgets.QFileDialog, "getExistingDirectory", lambda *a, **k: str(tmp_path))

    def steps(w, wait):
        w.tiff.click()
        wait()
        assert "Saved" in w.msg.text()

    drive(FakeSiril(example[0]), steps)
    names = sorted(p.name for p in tmp_path.glob("*.tif"))
    assert names == [f"starless_milkyway_{k}.tif" for k in ("clouds", "sky", "stars")]
    assert tifffile.imread(tmp_path / names[1]).dtype == np.uint16


def test_wrong_file_gives_a_message_not_a_crash(tmp_path, example):
    bad = tmp_path / "bad.fit"
    bad.write_text("this is not a FITS file")

    def steps(w, wait):
        w.files["stars"].setText(str(bad))
        w.analyse()
        wait()
        assert w.msg.text().startswith("Error:") and w.auto.isEnabled()

    drive(FakeSiril(example[0]), steps)


@pytest.mark.skipif(not os.environ.get("UPDATE_SCREENSHOT"), reason="only when refreshing the README picture")
def test_screenshot(example, monkeypatch):
    root = Path(__file__).resolve().parents[1]
    monkeypatch.chdir(root)

    def steps(w, wait):
        for k, e in w.files.items():
            e.setText(os.path.relpath(e.text(), root) if e.text() else "")
            e.setCursorPosition(0)
        w.resize(1280, 790)
        QtTest.QTest.qWait(200)
        assert w.grab().save("docs/window.png")

    drive(FakeSiril(example[0]), steps)
