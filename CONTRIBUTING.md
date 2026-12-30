# Rules for the scripts of this collection

Every script must work **both on its own and inside Siril**, from one file that can be copied anywhere. `tests/test_every_script.py` finds new scripts by itself and checks the points marked with ✔.

## Folder

```
my-script/
  My_Script.py          the script, capitalised, self-contained ✔
  README.md             what it does, how to run it standalone and in Siril, options, limits ✔
  requirements-dev.txt  packages for the script and its tests ✔
  docs/                 pictures and longer explanations
  examples/             small data to try it
  tests/                test_<script>_engine.py and test_<script>_ui.py ✔
```

Add a row to the table in the main [README](README.md) ✔. Everything is in English.

`make my-script` works by itself, because the `Makefile` finds the script from its folder ✔.

`make build` turns it into a program too. Add its packages to `pyproject.toml` ✔ and run `uv lock`. If a package loads its parts only when used, add it to `LOADS_LATER` in `tools/build.py`. For a full check of the program, add its example to `tests/test_programs.py`.

## Standalone and Siril

1. **Start with the package list** ✔, so that `uv run My_Script.py` works without installing anything:

   ```python
   # /// script
   # requires-python = ">=3.10"
   # dependencies = ["numpy", "PyQt6"]
   # ///
   ```

2. **Siril is optional.** Import it in a `try`, and explain missing packages instead of crashing ✔:

   ```python
   try:
       import sirilpy as s
       s.ensure_installed("numpy", "PyQt6")
   except ImportError:
       s = None
   missing = [p for p in ("numpy", "PyQt6") if importlib.util.find_spec(p) is None]
   if missing:
       sys.exit("Missing packages: ...  python -m pip install ...")
   ```

3. **Keep Siril in one small class** (`Siril` in the existing scripts): connect, read the open image, log, progress, send back. The engine receives arrays and never imports `sirilpy`. Without Siril, the same class prints to the terminal.

4. **Same command line everywhere** ✔: the image is the first, optional argument. Without it the script uses the image open in Siril, or lets you choose a file in the window. `--auto` works without a window, `--version` and `--help` always work, `--params` takes fine tuning as JSON. In headless Siril the window never opens.

5. **The window opens without Siril** ✔ and has a Browse button. It fits a laptop screen of 1280 x 720 ✔: long panels scroll, the main buttons stay visible. Long work runs in a thread. Errors are shown as a sentence, never as a traceback ✔.

6. **Files:** read the formats that make sense for the script, never overwrite, never reduce the bit depth of the data. FITS and Siril images are stored bottom-up.

7. **No network access and no personal data** in code, examples or pictures.

## Automatic values

Starting values are computed from the image, not taken from presets. Sliders change the result around them, with the automatic value in the middle. When something is uncertain, the script says so.

## Tests

- The engine is tested on synthetic images with a known answer.
- The window is driven for real, off screen (`QT_QPA_PLATFORM=offscreen`).
- If a test fails, look for the fault in the script first.

```bash
uv run --group test pytest
```

Then run it once inside Siril, because the Python that comes with Siril is a different one:

```bash
siril-cli -s /absolute/path/test.ssf        # with: load "photo.fit"  and  pyscript "/absolute/path/My_Script.py" --auto
```
