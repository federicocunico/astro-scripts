"""Rules that every script of the collection has to follow (see CONTRIBUTING.md). New scripts are found by themselves."""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = sorted(p for p in ROOT.glob("*/*.py") if p.name[0].isupper())

# Runs a script as if Siril were not installed, opens its window off screen and closes it
OPEN_WINDOW = """
import runpy, sys
sys.modules["sirilpy"] = None
from PyQt6 import QtCore, QtWidgets
def run(*_):
    app = QtWidgets.QApplication.instance()
    QtCore.QTimer.singleShot(300, app.quit)
    shown = [w for w in app.topLevelWidgets() if w.isVisible()]
    print("WINDOWS", len(shown), "SIZE", shown[0].width(), shown[0].height())
    return real()
real = QtWidgets.QApplication.exec
QtWidgets.QApplication.exec = run
sys.argv = sys.argv[1:]
runpy.run_path(sys.argv[0], run_name="__main__")
"""


def run(*args, **env):
    return subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True, timeout=120,
                          env={**os.environ, "QT_QPA_PLATFORM": "offscreen", **env})


def test_scripts_are_found():
    assert SCRIPTS


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.stem)
class TestRules:
    def test_files_and_index(self, script):
        for name in ("README.md", "requirements-dev.txt", "tests"):
            assert (script.parent / name).exists(), f"{name} is missing"
        assert f"({script.parent.name}/)" in (ROOT / "README.md").read_text(), "not listed in the main README"

    def test_declares_its_packages(self, script):
        """The header lets `uv run Script.py` install everything by itself."""
        assert re.match(r"# /// script\n# requires-python = .+\n# dependencies = \[.+\]\n# ///\n", script.read_text())

    def test_packages_are_in_the_project_file(self, script):
        """`make build` installs the packages from pyproject.toml."""
        names = lambda text: set(re.findall(r'"([\w.-]+)', text))
        project = re.search(r"^dependencies = \[(.*?)\]", (ROOT / "pyproject.toml").read_text(), re.M | re.S)[1]
        assert names(re.search(r"^# dependencies = \[(.*)\]", script.read_text(), re.M)[1]) <= names(project)

    def test_command_line_without_siril(self, script):
        r = run(script, "--version")
        assert r.returncode == 0 and re.match(r"\d+\.\d+", r.stdout), r.stderr
        usage = run(script, "--help").stdout
        assert "--auto" in usage and "[image]" in usage

    def test_missing_packages_are_explained(self, script):
        r = run("-S", "-E", script, "--version")            # -S hides the installed packages
        assert r.returncode != 0 and "pip install" in r.stderr and "Traceback" not in r.stderr

    def test_window_opens_without_siril(self, script):
        r = run("-c", OPEN_WINDOW, script)
        assert r.returncode == 0 and "WINDOWS 1" in r.stdout, r.stderr

    def test_window_fits_a_laptop(self, script, tmp_path):
        """1920x1080 enlarged to 150%, as many laptops are set: 1280x720, minus the title bar."""
        screen = tmp_path / "screen.json"
        screen.write_text('{"screens":[{"name":"laptop","x":0,"y":0,"width":1280,"height":720,"logicalDpi":96,"dpr":1}]}')
        r = run("-c", OPEN_WINDOW, script, QT_QPA_PLATFORM=f"offscreen:configfile={screen}")
        w, h = map(int, re.search(r"SIZE (\d+) (\d+)", r.stdout).groups())
        assert w <= 1280 and h <= 690

    @pytest.mark.skipif(not shutil.which("make"), reason="make is not installed")
    def test_make_command(self, script):
        """`make <folder>` starts the script, with a file name that contains spaces and with options."""
        make = lambda *a: subprocess.run(["make", "-C", ROOT, script.parent.name, f"RUN={sys.executable}", *a], capture_output=True, text=True, timeout=120)
        r = make("ARGS=--version")
        assert r.returncode == 0 and re.search(r"^\d+\.\d+$", r.stdout, re.M), r.stderr
        assert f'{script.parent.name}/{script.name} "my photo.tif" --auto' in make("-n", "FILE=my photo.tif", "ARGS=--auto").stdout

    def test_errors_are_messages_not_tracebacks(self, script, tmp_path):
        bad = tmp_path / "bad.fit"
        bad.write_text("this is not a FITS file")
        r = run(script, bad, "--auto")
        assert r.returncode == 1 and "Error" in r.stdout and "Traceback" not in r.stdout + r.stderr
