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

## How it was built, and where it can be biased

Where the numbers inside the script come from, what they were compared with, and which choices could push every picture the same way. Measured on 30 December 2026 with version 1.2.

### What it relies on

| Number in the script | Where it comes from |
|---|---|
| `STAR_COLOUR`, the typical star: R/G 1.02, B/G 1.04 | Two fields of the same night, whose white balance was measured on 1001 and 490 single stars of the [Bright Star Catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/V/50) and [SKY2000](https://cdsarc.cds.unistra.fr/viz-bin/cat/V/145), with a star like the Sun as white. The measures go from 0.97 to 1.02 and from 1.00 to 1.08 |
| `BAND_COLOUR`, the Milky Way: R/G 1.18, B/G 0.83 | Mean along the band of the [Gaia DR3](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/355) flux maps (ESA/Gaia/DPAC, served by the CDS): light of the band minus the sky on its sides |
| `BAND_RANGE`, R/G 1.07 to 1.34, B/G 0.71 to 0.93 | The extremes of the same maps |
| Tone curve, sky colour, colour strength | Judged by eye on one photo. The strength of 1.5 makes up for the pale colours of a sensor: a real conversion for the X-T5 gives 1.34 to 1.40, the rest is taste |

**Only one camera was used, a Fujifilm X-T5 with a 16 mm lens.** The example data in this folder is a small copy of the same photo the script was tuned on, so good results on it prove little.

### A mistake to learn from

Up to version 1.1 the typical star was R/G 1.22. That number had been measured on a stack already calibrated by hand in Siril, where red was about 20% too strong. The script therefore repeated the error on every picture, and called such a calibration "already balanced". **The tests passed, because the synthetic skies used the same wrong colours.** It came out only when the result was compared with catalogue stars and with Gaia.

### What the comparisons say

Error of the colour of the band against Gaia, in areas of 4 degrees, on a 69 degree field between galactic longitude 84 and 118:

| How the data reached the script | Red, 1.1 | Red, 1.2 | Blue, 1.1 | Blue, 1.2 |
|---|---|---|---|---|
| Calibrated by hand, gradient already removed, with the earlier stack as reference | 18% | 9% | 9% | 8% |
| Straight from the stack, with starmask | 14% | 10% | 10% | 9% |
| Straight from the stack, without starmask | 21% | 10% | 9% | 8% |

This is measured against the same source as `BAND_COLOUR`: it shows that the correction does its job, not that Gaia is right. The [Pioneer 10/11 sky maps](https://www.stsci.edu/~kgordon/pioneer_ipp/Pioneer_10_11_IPP.html) by K. D. Gordon owe nothing to Gaia and were taken beyond the zodiacal dust. In the same field:

| Colour of the band | R/G | B/G |
|---|---|---|
| Version 1.1, first row above | 1.30 | 0.78 |
| Version 1.2 | 1.16 | 0.80 |
| Gaia | 1.18 | 0.82 |
| Pioneer | 1.09 | 0.91 |

Both references say that the red of version 1.1 was wrong. But **Pioneer suggests that the band is still too warm**, by about 6% in red and 12% in blue here, and by 6% and 8% on average along the whole Milky Way. Gaia counts only stars, while Pioneer also saw their light scattered by dust, which is bluer. The full table by longitude, and how to repeat it, are in the README of [Auto Stretch](../auto-stretch/README.md#how-it-was-built-and-where-it-can-be-biased).

[Mellinger's colour panorama](https://ui.adsabs.harvard.edu/abs/2009PASP..121.1180M/abstract) was only looked at: it is public as JPEG, with an unknown tone curve, and its large-scale light comes from Pioneer.

### Choices that could bias every picture

| Choice | If it is wrong | How to notice |
|---|---|---|
| The typical star has the same colour in every Milky Way field | A field rich in blue or in reddened stars gets the wrong white, by about 5% in the two fields measured | Compare with [Auto Stretch](../auto-stretch/), which uses single stars of known colour |
| An image within 10% of that white is left alone | Errors below 10% stay | The report gives the ratios found |
| The band has one colour everywhere, half way between the one measured and the mean | Towards the centre of the Galaxy (real R/G up to 1.34) it comes out paler than it is, on the opposite side warmer | Use **Temperature**, or Auto Stretch, which knows the longitude. The centre has not been tested |
| Colours are taken from an X-T5 | Another sensor sees Gaia's colours a little differently | Repeat the measure of the typical star on that camera |
| Nothing in the Milky Way is green | **A wrong green balance is hidden** instead of showing | Set **Green removal** to 0 and look at the grey clouds |
| The sky outside the band is empty and black | Real light at high latitude, and faint dust, are removed with the gradient | Compare with a dust map such as Planck 857 GHz |
| The band is straight | A bent band in very wide panoramas is partly taken for sky | The dashed lines in the window |

To check a new number, compare it with something that was not used to choose it, on a photo that was not used to tune the script.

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
