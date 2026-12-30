# Milky Way

A Python script for [Siril](https://siril.org) that takes a **linear starless image** and returns a **finished night sky**: near-black background, coloured star clouds, dark dust lanes, and stars that do not drown the Milky Way.

![The same data before and after the script](docs/before_after.jpg)

*The example data in this folder, processed with the automatic settings of version 1.1. The top half is the linear stack with a plain autostretch. From version 1.2 the green and magenta tones inside the band are gone.*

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
3. Colour calibration is optional: with a starmask the script checks the balance on the stars and corrects it when it is more than 10% off, for example after a manual calibration on a badly chosen white reference.
4. Run StarNet in Siril and keep the starmask. You get `starless_NAME.fit` and `starmask_NAME.fit`.
5. Open `starless_NAME.fit` in Siril and start the script. A starmask with the matching name in the same folder is filled in for you.
6. Press **Compute automatically**, adjust if you like, then **Apply in Siril** or **Export 16-bit TIFFs**.

Already ran background extraction? Put the stack from *before* it in the third field. Together with the starmask, it lets the script recover the glow that was removed.

## The window

![The script window](docs/window.png)

*Version 1.1: since then **Green removal** has been added.*

The dashed lines mark the band that is protected from gradient removal. If it does not follow the Milky Way, drag the two dots or change the width.

| Control | Effect |
|---|---|
| Milky Way brightness | Overall brightness of the star clouds |
| Cloud and dust contrast | Local contrast between clouds and dust lanes |
| Sky blackness | Higher values give a darker background |
| Colour intensity | Saturation of clouds and stars |
| Green removal | Brings green down to the mean of red and blue, like the average neutral mode of Siril's *Remove Green Noise* |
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
- White balance, when the colours have not been calibrated or are clearly off
- Large patches of false colour inside the Milky Way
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

Parameter names: `brightness`, `contrast`, `blackness`, `colour`, `green`, `temperature`, `tint`, `star_brightness`, `faint_stars`. Temperature and tint default to 0 and the others to 100.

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
- Over several degrees, the band is given the average colour of the Milky Way, which is really a little warmer towards the centre of the Galaxy and cooler on the opposite side. [Auto Stretch](../auto-stretch/) recognises the stars and uses the right colour for each part of the sky.
- Input must be an uncompressed colour FITS file.

## How it works

1. A tilted band and a smooth background are fitted together to the glow and to the star density. The best agreement between the two gives the position of the Milky Way.
2. The gradient is measured outside the band with a low-order surface plus a smooth residual. Under the band, the residual is interpolated with the Laplace equation, so nothing inside the Milky Way influences it.
3. That surface is still a guess under the band, made separately for each colour, and its error looks like a cloud of false colour, often green, blue or magenta. From afar the Milky Way has the colour of all its stars together, known from the Gaia DR3 flux maps (ESA/Gaia/DPAC, maps served by the CDS in Strasbourg). What departs from it over several degrees is removed. Red hydrogen clouds and dust lanes are smaller and stay as they are. This step is skipped when no Milky Way is recognised, unless you place the band by hand.
4. Small dark pits left by star removal are filled in. Galaxies and bright cores are left alone.
5. An arcsinh stretch, local contrast and colour are applied to the clouds. The stars get their own stretch and are blended back with Screen.

On a real 69 degree field compared with the same Gaia maps, in areas of 4 degrees, the colour error of the band went from 18% to 9% in red and from 9% to 8% in blue with version 1.2.
