# astro-scripts

A growing collection of small tools for astrophotography. Each script lives in its own folder with its documentation, example data and tests.

| Script | What it does | Runs in |
|---|---|---|
| [Auto Stretch](auto-stretch/) | Turns a linear stack into a finished astrophoto on its own: recognises the sky, balances the colours on known stars, removes the gradient, separates the stars and stretches. Then you adjust | Siril 1.4+ or on its own |
| [Milky Way](milky-way/) | Turns a linear starless stack into a finished night sky: black background, colourful star clouds, dark dust lanes | Siril 1.4+ or on its own |
| [Astro Print](astro-print/) | Prepares a finished astrophoto for the paper you choose, from glossy photo paper to plain paper: size, shadows, sharpening, charts of what the paper can hold, and a test sheet | Siril 1.4+ or on its own |

Every script has a window and a command line, and works with or without Siril.

## Quick start

From the folder of this repository:

```bash
make milky-way                       # opens the window
make auto-stretch FILE=stack.fit     # opens the window with a stack
make astro-print FILE=photo.tif      # opens the window with a photo
make astro-print FILE=photo.tif ARGS="--auto --paper matte"
```

`make` alone lists the scripts. With [uv](https://docs.astral.sh/uv/) the packages are installed automatically. Otherwise `python3` is used, and the packages have to be installed first.

## Programs that need nothing installed

Each script can become a program of its own, for people without Python, uv or Siril:

```bash
make build             # for the computer you are on: build/windows, build/macos or build/linux
make build-windows     # the Windows .exe files from any computer, in build/windows
```

On Windows, where `make` is usually missing, use `uv run --group build tools/build.py`.

`make build-windows` asks GitHub to build what is published in this repository on one of its Windows computers, tries the programs there and downloads them. It needs the [GitHub command line](https://cli.github.com), signed in with an account that can write to the repository.

- Double-click the `.exe`, or drop a photo on it. The first start takes several seconds.
- The programs are not signed, so Windows shows **Windows protected your PC**: choose **More info**, then **Run anyway**.
- From a terminal they take the same options as the scripts: `Astro_Print.exe photo.tif --auto`.
- They are for use outside Siril. In Siril, use the scripts.
- They include PyQt6, which is under the GPL v3: pass that licence and the link to this repository along with them.

## Using a script on its own

With Python 3.10 or later, install the packages listed in the README of the script, then:

```bash
python Astro_Print.py photo.tif
```

With [uv](https://docs.astral.sh/uv/) the packages are installed automatically:

```bash
uv run Astro_Print.py photo.tif
```

## Using a script in Siril

1. Clone this repository or download the script you need.
2. In Siril, open **Preferences > Scripts** and add the folder that contains the `.py` file to the script paths. Copying the file into a folder that is already listed works too.
3. Restart Siril. The script appears in the **Scripts** menu.

See the README in each folder for details.

## Adding a script

The rules are in [CONTRIBUTING.md](CONTRIBUTING.md).

## License

[MIT](LICENSE)
