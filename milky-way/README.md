# Milky Way

A Python script for [Siril](https://siril.org) that takes a **linear starless image** and returns a **finished night sky**: near-black background, coloured star clouds, dark dust lanes, and stars that do not drown the Milky Way.

![The same data before and after the script](docs/before_after.jpg)

*The example data in this folder, processed with the automatic settings. The top half is the linear stack with a plain autostretch.*

## Why

In wide-field images, ordinary background extraction often treats the broad glow of the Milky Way as a gradient. It digs a dark trench around the band and leaves the rest of the sky as bright as the Milky Way itself. This script finds the band first, then measures the gradient **only outside it**.

## Requirements

- Siril 1.4 or later. It installs the Python packages the script needs (`numpy`, `scipy`, `PyQt6`).
- StarNet, or any other tool that separates the stars, to create the starless image.

The script also runs on its own, without Siril, on any Python 3.10+ with those three packages:

```bash
pip install numpy scipy PyQt6
python Milky_Way.py starless_NAME.fit      # opens the window
uv run Milky_Way.py starless_NAME.fit      # the same, with uv, without installing anything first
```

Without Siril, save the result with **Export 16-bit TIFFs**.

## Installation

1. Download `Milky_Way.py`.
2. Put it in a folder listed in Siril under **Preferences > Scripts**, or add its folder to that list.
3. Restart Siril. The script is in the **Scripts** menu.

## Workflow

1. Stack your frames with darks and flats. Keep the result **linear**.
2. **Skip background extraction.** The script does that part.
3. Calibrate the colours if you can. If you do not, the script balances them from the stars.
4. Run StarNet in Siril and keep the starmask. You get `starless_NAME.fit` and `starmask_NAME.fit`.
5. Open `starless_NAME.fit` in Siril and start the script. A starmask with the matching name in the same folder is filled in for you.
6. Press **Compute automatically**, adjust if you like, then **Apply in Siril** or **Export 16-bit TIFFs**.

Already ran background extraction? Put the stack from *before* it in the third field. Together with the starmask, it lets the script recover the glow that was removed.

## The window

![The script window](docs/window.png)

The dashed lines mark the band that is protected from gradient removal. If it does not follow the Milky Way, drag the two dots or change the width.

| Control | Effect |
|---|---|
| Milky Way brightness | Overall brightness of the star clouds |
| Cloud and dust contrast | Local contrast between clouds and dust lanes |
| Sky blackness | Higher values give a darker background |
| Colour intensity | Saturation of clouds and stars |
| Temperature, Tint | Cool / warm and green / magenta balance |
| Star brightness | Brightness of the star layer |
| Faint star reduction | Higher values hide more of the tiny stars |

**Apply in Siril** replaces the open image, and Undo brings the starless image back. **Export 16-bit TIFFs** writes three sRGB files and never overwrites existing ones:

| File | Content |
|---|---|
| `NAME_sky.tif` | The finished sky, clouds and stars together |
| `NAME_clouds.tif` | The sky without stars |
| `NAME_stars.tif` | The stars alone. Place it above the clouds in **Screen** mode |

## What is computed automatically

- Position, tilt and width of the Milky Way, from its glow and from the density of stars
- Sky gradient, leaving out galaxies and other compact bright objects
- Areas without data, such as a masked foreground
- White balance, when the colours have not been calibrated
- Brightness of the clouds, black level and star stretch

The script reports how confident it is about the band and warns you below 20%.

## Try it with the example data

`examples/` contains a small starless image and its starmask: 54 x 60 s at 16 mm f/2.8, corrected with a flat, reduced six times. No background extraction or colour calibration was applied.

With Siril, in the window: open `examples/starless_milkyway.fit` and start the script.

With Siril, from the command line:

```bash
cd examples
siril-cli -d "$PWD" -s "$PWD/run_example.ssf"
```

Without Siril:

```bash
pip install numpy scipy PyQt6
python Milky_Way.py examples/starless_milkyway.fit                                # window
python Milky_Way.py examples/starless_milkyway.fit --auto --tiff examples/output   # no window
```

## Command line

In an `.ssf` script, after loading the starless image:

```
pyscript Milky_Way.py --auto --tiff output
```

| Option | Meaning |
|---|---|
| `--auto` | Run everything without opening the window |
| `FILE` or `--starless FILE` | Starless image. Default: the image open in Siril |
| `--stars FILE` | Starmask. Default: the one with the matching name |
| `--reference FILE` | Stack from before background extraction |
| `--tiff FOLDER` | Write the three TIFF files here |
| `--no-stars` | Leave the stars out |
| `--band X0 Y0 X1 Y1 HALF_WIDTH` | Set the band by hand, in fractions of the image from the top left. The half width is a fraction of the image width |
| `--params JSON` | Fine tuning, for example `'{"brightness": 120, "blackness": 110}'` |

Parameter names: `brightness`, `contrast`, `blackness`, `colour`, `temperature`, `tint`, `star_brightness`, `faint_stars`. Temperature and tint default to 0 and the others to 100.

## Tests

```bash
pip install -r requirements-dev.txt
pytest
```

`tests/test_engine.py` checks the numbers on synthetic skies with a known answer, and on the example data. `tests/test_ui.py` drives the real window off screen: it loads the data, drags the band, moves the sliders, applies the result and exports the files. It is also a good starting point for testing the window of another script.

To refresh the screenshot above: `UPDATE_SCREENSHOT=1 pytest tests/test_ui.py`

## Limitations

- A visible landscape is recognised only if it has been masked to a flat value, such as black. Otherwise mask it first.
- Strong light sources near the edge of the frame can leave a glow close to the ground.
- Without a starmask, a lamp can be mistaken for the Milky Way. Check the band in the preview.
- It is designed for fields that contain the band of the Milky Way. In other fields it still runs, but it warns you and the result needs a closer look.
- Input must be an uncompressed colour FITS file.

## How it works

1. A tilted band and a smooth background are fitted together to the glow and to the star density. The best agreement between the two gives the position of the Milky Way.
2. The gradient is measured outside the band with a low-order surface plus a smooth residual. Under the band, the residual is interpolated with the Laplace equation, so nothing inside the Milky Way influences it.
3. Small dark pits left by star removal are filled in. Galaxies and bright cores are left alone.
4. An arcsinh stretch, local contrast and colour are applied to the clouds. The stars get their own stretch and are blended back with Screen.
