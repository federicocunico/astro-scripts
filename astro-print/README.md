# Astro Print

Prepares a **finished** astrophoto for **photographic paper**: the right size and resolution, shadows that survive the black of the paper, sharpening made for print, and a test sheet to check everything on real paper before the big print.

It works on any deep-sky or Milky Way picture, because the correction is computed from the photo itself.

![The same photo printed as it is and after preparation](docs/before_after.jpg)

*Simulated print on matte paper: on the left the untouched file, on the right the prepared one.*

## Why

A monitor shows black about 400 times darker than white, or better. Glossy photo paper stops at about 180, matte paper at about 45, and the light in the room adds its own veil. An astrophoto lives exactly in the range that gets lost: faint nebulae just above a black sky.

Raising the black point makes the sky grey. This script applies a curve instead: black stays the black of the paper, the sky comes up a little, the nebula comes up more. How much depends on the paper, on the light where the print will hang and on how dark the sky of *your* photo is.

The reasoning, the sources and the assumptions are in [docs/RESEARCH.md](docs/RESEARCH.md).

## Run it

**On its own** (Python 3.10+, no Siril needed):

```bash
pip install numpy scipy PyQt6 pillow tifffile imagecodecs
python Astro_Print.py photo.tif            # window
python Astro_Print.py photo.tif --auto     # no window, automatic settings
```

With [uv](https://docs.astral.sh/uv/) there is nothing to install first:

```bash
uv run Astro_Print.py photo.tif
```

**In Siril** (1.4+): put `Astro_Print.py` in a folder listed in **Preferences > Scripts**, open the finished photo, then **Scripts > Astro_Print**. Siril installs the packages the first time.

Input: TIFF (8, 16, 32 bit), PNG (8, 16 bit), FITS or JPEG. Use the highest quality you have, not a JPEG. The photo must be **finished and stretched**: the script warns you about linear images.

## The window

![The script window](docs/window.png)

1. Choose the photo, the paper, the size and where the print will hang.
2. Compare **On the monitor**, **Printed as it is** and **Printed after preparation**. Click the photo to see the real print pixels.
3. Adjust, then **Save a test sheet** and have it printed on the same paper.
4. Pick the best strip, copy its value into the slider, then **Save the file for printing**.

| Control | Effect |
|---|---|
| Brightness | Overall brightness of the print |
| Shadow lift | How much of the computed correction is applied. 0 keeps the tones of the monitor |
| Sky darkness | Up to 100 it holds the sky down while the nebula comes up. Above 100 it pulls the sky towards black |
| Contrast | Separation between sky and nebula |
| Colour intensity | Saturation |
| Colour noise reduction | Smooths coloured speckle, which shows up when shadows are lifted. Stars keep their colour |
| Star brightness | Small stars only |
| Print sharpening | Makes up for the softness of the print. It looks too strong on a monitor: judge it on paper |

Under **Advanced**: colour space, ICC profile of the paper, first visible step, Dmax, monitor brightness, viewing distance, border, glass.

## The test sheet

![A test sheet](docs/test_sheet.jpg)

A 20 x 30 cm sheet with real-size strips of your photo, five brightness values and five shadow values, plus a scale of near-black boxes. It costs little and answers what no simulation can.

- Look at it **where the print will hang**, after a couple of minutes in that light.
- The first box you can tell from the black background is the **First visible step** of that lab and paper: enter it under **Advanced**.
- `--crop X Y`, or zooming on a point in the window, chooses the part of the photo to test.

## Sending it to a lab

- The file is a 16-bit TIFF at the exact size, with the resolution and the colour profile embedded. If the lab wants JPEG, tick **Also save a JPEG**: it is saved at quality 100, with dithering so that the sky does not break into bands.
- Use **sRGB** unless the lab asks for Adobe RGB.
- **Turn off automatic corrections** in the lab's order form. They would brighten the sky again.
- If the lab offers an ICC profile, load it: the script reads the black of the paper from it and compresses only the colours that paper cannot hold, such as deep H-alpha reds. The file stays in sRGB or Adobe RGB.
- Printing at home: let the application manage the colours, choose the profile of the paper, **relative colorimetric** with **black point compensation**.

## Command line

```bash
python Astro_Print.py photo.tif --auto --paper matte --light museum --size 30x45 --output prints
python Astro_Print.py photo.tif --test-sheet --paper luster
python Astro_Print.py photo.tif --auto --params '{"sky": 150, "brightness": 110}'
```

In a Siril `.ssf` script, after loading the photo: `pyscript Astro_Print.py --auto --output prints`

| Option | Meaning |
|---|---|
| `--auto` | Save the file without opening the window |
| `--output FOLDER` | Where to save. Default: next to the photo |
| `--paper` | `glossy`, `luster` (default), `metallic`, `baryta`, `matte` |
| `--light` | `museum` 50 lux, `home` 150 lux (default), `bright` 300 lux, `iso` 500 lux |
| `--size` | `30x45`, `A3`, or `45` for the long side, in cm. Default: the largest common size with 300 real pixels per inch |
| `--fit` | `keep` the shape of the photo (default), add a `border`, or `crop` |
| `--ppi` | 300 by default; 360 for Epson inkjets; 0 keeps the original pixels |
| `--space` | `srgb` (default) or `adobe` |
| `--profile FILE` | ICC profile of the printer and paper |
| `--jpeg`, `--no-tiff` | Also save a JPEG, or only the JPEG |
| `--test-sheet`, `--test-size`, `--crop X Y` | Save a test sheet, its paper size, and the part of the photo to show |
| `--params JSON` | Any other setting |

Settings for `--params`, with their defaults: `brightness` 100, `shadows` 100, `sky` 100, `contrast` 100, `colour` 100, `colour_noise` 50, `stars` 100, `sharpness` 100, `floor` (first visible step, -1 = from the paper), `dmax` (0 = from the paper), `screen` 120 cd/m², `distance` in cm (0 = automatic), `glass` false, `border` black, `margin` 0 cm.

Existing files are never overwritten.

## Try it with the example

`examples/milky_way_sky.png` is the output of the [Milky Way](../milky-way/) script on its own example data, without the part near the ground. It is small: good for a 10 x 15 cm print.

```bash
python Astro_Print.py examples/milky_way_sky.png
```

## Tests

```bash
pip install -r requirements-dev.txt
pytest
```

`tests/test_print_engine.py` checks the numbers on synthetic skies: star light is preserved, no dark rings, no seams, tone curves for every paper and light, file formats, colour profiles. `tests/test_print_ui.py` drives the real window off screen, without Siril.

## Limitations

- The preview shows how black and contrast change relative to the white of the paper. It cannot show how bright the print will be in your room, nor the surface of the paper. Only the test sheet can.
- The built-in papers are typical values. An ICC profile, or the Dmax from a data sheet, is more precise.
- Without an ICC profile the script does not know which colours the paper cannot hold.
- Coloured speckle is reduced, but this is not a noise reduction tool: finish the photo first.
- It has been checked with simulations and measurements on files. The defaults have not been compared with measured prints.
