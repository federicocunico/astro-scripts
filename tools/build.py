"""Makes one standalone program per script: no Python, no uv and no Siril needed to run it.

    make build                                         all the scripts
    uv run --group build tools/build.py astro-print    one of them, also without make

The programs go to build/windows, build/macos or build/linux. PyInstaller only builds for the system it runs on:
`make build-windows` has GitHub do it on a Windows computer.
"""
import re
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SYSTEM = {"win32": "windows", "darwin": "macos"}.get(sys.platform, "linux")
SCRIPTS = {p.parent.name: p for p in sorted(ROOT.glob("*/*.py")) if p.name[0].isupper()}      # Windows ignores case in patterns
LOADS_LATER = {"imagecodecs"}           # packages that import their parts only when used: PyInstaller has to be told


def program(script):
    """The file to start, once built."""
    return {"windows": ROOT / "build/windows" / f"{script.stem}.exe", "linux": ROOT / "build/linux" / script.stem,
            "macos": ROOT / "build/macos" / f"{script.stem}.app/Contents/MacOS" / script.stem}[SYSTEM]


def build(script):
    from PyInstaller.__main__ import run
    needs = re.findall(r'"([\w.-]+)', re.search(r"^# dependencies = \[(.*)\]", script.read_text(encoding="utf-8"), re.M)[1])
    work = ROOT / "build/work"
    run([str(script), "--name", script.stem, "--noconfirm", "--log-level", "WARN", "--windowed", "--onedir" if SYSTEM == "macos" else "--onefile",
         "--distpath", str(ROOT / "build" / SYSTEM), "--workpath", str(work), "--specpath", str(work), "--runtime-hook", str(ROOT / "tools/terminal.py"),
         *[x for p in LOADS_LATER.intersection(needs) for x in ("--collect-submodules", p)]])
    if SYSTEM == "macos":
        shutil.rmtree(ROOT / "build/macos" / script.stem)           # same content as the .app
    shown = ROOT / "build/macos" / f"{script.stem}.app" if SYSTEM == "macos" else program(script)
    size = sum(f.stat().st_size for f in shown.rglob("*") if f.is_file() and not f.is_symlink()) if shown.is_dir() else shown.stat().st_size
    print(f"{shown.relative_to(ROOT)}  {size / 1e6:.0f} MB")


if __name__ == "__main__":
    names = sys.argv[1:] or list(SCRIPTS)
    unknown = [n for n in names if n not in SCRIPTS]
    if unknown:
        sys.exit(f"Unknown script '{unknown[0]}'. Available: " + ", ".join(SCRIPTS))
    for n in names:
        build(SCRIPTS[n])
