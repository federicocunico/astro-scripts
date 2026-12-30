"""Drives the real window off screen: load, compute, move sliders, look at the real pixels, apply, save.

To refresh the picture used in the README:  UPDATE_SCREENSHOT=1 pytest tests/test_auto_stretch_ui.py
"""
import argparse
import os
from pathlib import Path

import numpy as np
import pytest
import tifffile

pytest.importorskip("PyQt6")
from PyQt6 import QtCore, QtTest, QtWidgets

import Auto_Stretch as st


class FakeSiril:
    """Stands in for Siril: one image is open, and the result sent back is recorded."""
    api = None

    def __init__(self, path=None):
        self.file, self.loaded, self.result = path, path is not None, None

    def path(self):
        return self.file

    def source(self):
        f = st.read_image(self.file)
        px = st.Pixels(np.stack([f.rows(c, 0, f.shape[1])[::-1] for c in range(3)]))
        px.focal, px.pixel = f.focal, f.pixel
        return px

    def put(self, engine, settings):
        self.result = engine.render(settings, (), True)

    def log(self, message, kind=""):
        pass

    def progress(self, message, fraction):
        pass


def drive(siril, steps, **options):
    """Opens the window, runs `steps(window, wait)` once the automatic analysis is done, closes it."""
    outcome = {}
    a = argparse.Namespace(**{**dict(image=None, target="", starless=None, starnet="no", focal=None, pixel=None, colours="auto", gradient="auto", borders="trim", params="{}"), **options})

    def wait(window, limit=90000):
        timer = QtCore.QElapsedTimer()
        timer.start()
        while window.job is not None or window.timer.isActive():
            QtWidgets.QApplication.processEvents()
            QtTest.QTest.qWait(20)
            assert timer.elapsed() < limit, "the window is stuck"

    done = []

    def ready(window):
        if done:                                        # only the first time
            return
        done.append(1)

        def run():
            try:
                wait(window)
                steps(window, lambda: wait(window))
            except BaseException as e:
                outcome["error"] = e
            finally:
                window.close()
        QtCore.QTimer.singleShot(0, run)

    st.run_gui(siril, a, on_ready=ready)
    assert done, "the analysis did not finish"
    if "error" in outcome:
        raise outcome["error"]


def test_full_session_in_siril(example):
    siril = FakeSiril(example[0])

    def steps(w, wait):
        assert w.apply.isEnabled() and w.keep.isEnabled()
        assert "Sky recognised" in w.msg.text() and "White balance" in w.msg.text()
        first = w.view.img.copy()
        w.sl["darkness"].setValue(170)
        wait()
        assert w.view.img != first
        for b in w.modes.buttons():                     # every view can be shown
            b.click()
            wait()
            assert not w.msg.text().startswith("Error")
        w.modes.button(1).click()
        wait()
        middle = w.view.box().center().toPoint()
        QtTest.QTest.mouseClick(w.view, QtCore.Qt.MouseButton.LeftButton, pos=middle)
        assert w.view.real and "Real pixels" in w.hint.text()
        QtTest.QTest.mouseClick(w.view, QtCore.Qt.MouseButton.LeftButton, pos=w.view.rect().center())
        assert not w.view.real
        next(b for b in w.findChildren(QtWidgets.QPushButton) if b.text().startswith("Reset")).click()
        wait()
        assert w.params() == st.DEFAULTS
        w.apply.click()
        wait()
        assert siril.result.shape == st.read_image(example[0]).shape
        assert 0 <= siril.result.min() and siril.result.max() <= 1

    drive(siril, steps, starless=example[1])


def test_save(example, tmp_path, monkeypatch):
    monkeypatch.setattr(QtWidgets.QFileDialog, "getExistingDirectory", lambda *a, **k: str(tmp_path))

    def steps(w, wait):
        assert not w.apply.isEnabled(), "without Siril there is nothing to apply to"
        w.also["layers"].setChecked(True)
        w.keep.click()
        wait()
        assert "Saved" in w.msg.text()

    drive(FakeSiril(), steps, image=example[0], starless=example[1])
    names = sorted(p.name for p in tmp_path.iterdir())
    assert names == [f"orion_linear_{k}.tif" for k in ("starless", "stars", "stretched")]
    assert tifffile.imread(tmp_path / names[2]).dtype == np.uint16


def test_mistakes_give_a_message_not_a_crash(tmp_path, example):
    bad = tmp_path / "bad.fit"
    bad.write_text("this is not a FITS file")

    def steps(w, wait):
        w.target.setEditText("not a thing")
        w.analyse()
        wait()
        assert w.msg.text().startswith("Error:") and "not a thing" in w.msg.text()
        w.numbers["focal"].setText("abc")
        w.analyse()
        assert "must be numbers" in w.msg.text()
        w.numbers["focal"].setText("")
        w.target.setEditText("Automatic")
        w.set_stack(str(bad))
        assert not w.keep.isEnabled()
        w.analyse()
        wait()
        assert w.msg.text().startswith("Error:") and w.auto.isEnabled()

    drive(FakeSiril(), steps, image=example[0], starless=example[1])


@pytest.mark.skipif(not os.environ.get("UPDATE_SCREENSHOT"), reason="only when refreshing the README picture")
def test_screenshot(example, monkeypatch):
    root = Path(__file__).resolve().parents[1]
    monkeypatch.chdir(root)

    def steps(w, wait):
        w.files["stack"].setText(os.path.relpath(example[0], root))
        w.files["starless"].setText(os.path.relpath(example[1], root))
        w.resize(1280, 790)
        QtTest.QTest.qWait(300)
        assert w.grab().save("docs/window.png")

    drive(FakeSiril(), steps, image=example[0], starless=example[1])
