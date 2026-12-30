# astro-scripts

A growing collection of small tools for astrophotography. Each script lives in its own folder with its documentation, example data and tests.

| Script | What it does | Runs in |
|---|---|---|
| [Milky Way](milky-way/) | Turns a linear starless stack into a finished night sky: black background, colourful star clouds, dark dust lanes | Siril 1.4+ or on its own |
| [Astro Print](astro-print/) | Prepares a finished astrophoto for the paper you choose, from glossy photo paper to plain paper: size, shadows, sharpening, charts of what the paper can hold, and a test sheet | Siril 1.4+ or on its own |

Every script has a window and a command line, and works with or without Siril.

## Quick start

From the folder of this repository:

```bash
make milky-way                       # opens the window
make astro-print FILE=photo.tif      # opens the window with a photo
make astro-print FILE=photo.tif ARGS="--auto --paper matte"
```

`make` alone lists the scripts. With [uv](https://docs.astral.sh/uv/) the packages are installed automatically. Otherwise `python3` is used, and the packages have to be installed first.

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
