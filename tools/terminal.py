"""Runs first inside the Windows programs. They open without a black terminal behind the window;
when they are started from a terminal, this lets them write there."""
import sys

if sys.platform == "win32" and sys.stdout is None:
    import ctypes
    if ctypes.windll.kernel32.AttachConsole(-1):
        sys.stdout = sys.stderr = open("CONOUT$", "w", encoding="utf-8", errors="replace", buffering=1)
