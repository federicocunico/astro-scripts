"""Starts the programs made by `make build` and compares them with the scripts. Skipped when they have not been built."""
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import build

BUILT = [s for s in build.SCRIPTS.values() if build.program(s).exists()]
EXAMPLES = {"auto-stretch": ("examples/orion_linear.fit", ["--starnet", "no", "--output"]),
            "astro-print": ("examples/milky_way_sky.png", ["--jpeg", "--output"]), "milky-way": ("examples/starless_milkyway.fit", ["--tiff"])}
pytestmark = pytest.mark.skipif(not BUILT, reason="run `make build` first")


def clean_env(**extra):
    """Without Python in sight, as on the computer of someone who does not have it."""
    return {**{k: v for k, v in os.environ.items() if not k.startswith(("PYTHON", "VIRTUAL_ENV", "UV_"))}, **extra}


def start(script, *args):
    return subprocess.run([str(build.program(script)), *map(str, args)], capture_output=True, text=True, timeout=300, env=clean_env(QT_QPA_PLATFORM="offscreen"))


def windows_titled(text):
    import ctypes
    from ctypes import wintypes
    user, found = ctypes.windll.user32, []

    @ctypes.WINFUNCTYPE(wintypes.BOOL, wintypes.HWND, wintypes.LPARAM)
    def look(h, _):
        name = ctypes.create_unicode_buffer(200)
        user.GetWindowTextW(h, name, 200)
        if user.IsWindowVisible(h) and name.value.startswith(text):
            found.append(h)
        return True
    user.EnumWindows(look, 0)
    return found


@pytest.mark.parametrize("script", BUILT, ids=lambda p: p.stem)
class TestPrograms:
    def test_same_files_as_the_script(self, script, tmp_path):
        if script.parent.name not in EXAMPLES:
            pytest.skip("no example listed for this script")
        photo, options = EXAMPLES[script.parent.name]
        photo = script.parent / photo
        r = start(script, photo, "--auto", *options, tmp_path / "program")
        assert r.returncode == 0, r.stdout + r.stderr
        subprocess.run([sys.executable, str(script), str(photo), "--auto", *options, str(tmp_path / "script")], check=True, capture_output=True, timeout=300)
        made, wanted = ({p.name: p.read_bytes() for p in (tmp_path / d).iterdir()} for d in ("program", "script"))
        assert wanted and made.keys() == wanted.keys()
        assert all(made[k] == wanted[k] for k in wanted), "the program gives a different result"

    def test_bad_file(self, script, tmp_path):
        bad = tmp_path / "bad.fit"
        bad.write_text("this is not a FITS file")
        assert start(script, bad, "--auto").returncode == 1

    def test_window_opens_and_stays(self, script):
        real = sys.platform == "win32"
        p = subprocess.Popen([str(build.program(script))], env=clean_env(**({} if real else {"QT_QPA_PLATFORM": "offscreen"})), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        try:
            if real:
                end = time.time() + 120
                while not (seen := windows_titled(script.stem.replace("_", " "))) and time.time() < end and p.poll() is None:
                    time.sleep(.5)
                assert seen, "no window appeared"
                time.sleep(3)
                if os.environ.get("SCREENSHOTS"):
                    from PIL import ImageGrab
                    folder = Path(os.environ["SCREENSHOTS"])
                    folder.mkdir(parents=True, exist_ok=True)
                    ImageGrab.grab().save(folder / f"{script.stem}.png")
            else:
                time.sleep(8)
            assert p.poll() is None, "the program closed by itself"
        finally:
            if real:
                subprocess.run(["taskkill", "/T", "/F", "/PID", str(p.pid)], capture_output=True)       # the window belongs to a child process
            else:
                p.terminate()
            p.wait(30)
