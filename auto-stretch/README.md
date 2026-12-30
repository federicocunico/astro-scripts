# Auto Stretch

From a **linear stack** to a **finished astrophoto**, starting from that one file. The script recognises the sky, balances the colours, removes the gradient, separates the stars, stretches and puts everything back together. You then change what you like with sliders.

![The same data before and after the script](docs/before_after.jpg)

*The example data in this folder, processed with the automatic settings. The top half is the linear stack with a plain autostretch.*

## What it needs

**Required:** the linear stack. A colour FITS or TIFF, not stretched, better with flats, and from *before* any background extraction.

**Optional:**

| Information | What happens without it |
|---|---|
| Target | It is recognised from the stars |
| Focal length and pixel size | They are read from the file. If they are not there, the script tries every field of view |
| StarNet program | It is looked for in Siril's settings and in the usual places. If there is none, a simpler built-in separation is used |
| Starless image | It is made by the script |

No plate solving, no colour calibration and no internet connection are needed: the star catalogue is inside the script.

## Requirements

- Siril 1.4 or later, or just Python 3.10+ with `numpy`, `scipy`, `PyQt6`, `pillow`, `tifffile` and `imagecodecs`. Siril installs the packages by itself.
- [StarNet](https://www.starnetastro.com) is recommended. The version must have the `--linear` option.

```bash
uv run Auto_Stretch.py stack.fit           # window, packages installed automatically
pip install numpy scipy PyQt6 pillow tifffile imagecodecs
python Auto_Stretch.py stack.fit           # window
```

To have it in Siril's **Scripts** menu, put `Auto_Stretch.py` in a folder listed under **Preferences > Scripts** and restart Siril.

## Workflow

1. Stack with darks and flats. Do not stretch, and skip background extraction.
2. Crop wide or slanted borders left by the stacking. Narrow ones are trimmed by the script.
3. Open the stack in Siril and start the script, or give it the file.
4. Press **Compute automatically**. StarNet takes most of the time: about 8 minutes for 40 megapixels on a laptop. Its result is kept in the temporary folder, so trying again on the same stack takes seconds.
5. Read the lines below the picture: they say what was recognised and warn about problems.
6. Adjust, then **Apply in Siril** or **Save 16-bit TIFF**.

## The window

![The script window](docs/window.png)

Click the picture to see the real pixels at that point, and click again to go back. The buttons above it show the stack before, the result, the result without stars, the stars alone, and the gradient that was removed.

All sliders start from the automatic value, which is 100 (0 for temperature and tint).

| Control | Effect |
|---|---|
| Sky darkness | Higher values give a darker background |
| Faint clouds and dust | Lifts what is just above the sky |
| Contrast of the details | Local contrast at three sizes |
| Bright cores | Higher values keep more detail in very bright areas |
| Colour intensity | Saturation of nebulae and stars |
| Green removal | Lower it for comets and blue-green nebulae |
| Noise reduction | Best judged on the real pixels |
| Star brightness | Brightness of the star layer |
| Faint star reduction | Higher values hide more of the tiny stars |
| Temperature, Tint | Cool / warm and green / magenta balance |

**Target** accepts a name (`Rosette`), a number (`M31`), a position (`83.8 -5.4`, right ascension and declination in degrees) or a kind of subject. The kind changes a few starting values: for example, green is kept for comets and planetary nebulae.

**More options** holds the optional information, the choice to keep the colours as they are, how much gradient to remove, and whether to trim the noisy borders.

## Files

Existing files are never overwritten. All are sRGB.

| File | Content |
|---|---|
| `NAME_stretched.tif` | The finished picture, 16 bits |
| `NAME_stretched.png`, `.jpg` | The same, if you ask for them |
| `NAME_starless.tif`, `NAME_stars.tif` | The two layers, if you ask for them. Put the stars above in **Screen** mode to get the finished picture |

## Try it with the example data

`examples/` contains part of a stack of Orion, 81 x 60 s at 56 mm, reduced three times and still linear, and the same without stars.

```bash
python Auto_Stretch.py examples/orion_linear.fit --starless examples/orion_starless.tif
python Auto_Stretch.py examples/orion_linear.fit --starnet no          # built-in star separation
```

In Siril, from the command line:

```bash
cd examples
siril-cli -d "$PWD" -s "$PWD/run_example.ssf"
```

## Command line

```bash
python Auto_Stretch.py stack.fit --auto --output results --layers --jpeg
```

In an `.ssf` script, after loading the stack: `pyscript Auto_Stretch.py --auto`

| Option | Meaning |
|---|---|
| `FILE` | Linear stack. Default: the image open in Siril |
| `--auto` | Run everything without opening the window |
| `--target TEXT` | Name, number, position or kind of subject |
| `--targets` | List the known targets |
| `--focal MM`, `--pixel UM` | Focal length and pixel size, if they are not in the file |
| `--starless FILE` | Starless version of the same linear stack |
| `--starnet PROGRAM` | Where StarNet is, or `no` for the built-in separation |
| `--colours auto\|keep` | Balance the colours on the stars, or keep them |
| `--gradient auto\|gentle\|strong\|off` | How much sky gradient to remove |
| `--borders trim\|keep` | Trim the noisy lines along the sides, where fewer frames overlap (default), or keep the full size of the stack |
| `--output FOLDER` | Where to save. Default: next to the stack |
| `--layers`, `--png`, `--jpeg` | Extra files |
| `--params JSON` | Fine tuning, for example `'{"darkness": 120, "stars": 80}'` |

Parameter names: `darkness`, `clouds`, `contrast`, `cores`, `colour`, `green`, `noise`, `stars`, `faint_stars`, `temperature`, `tint`.

## Limitations

- **Recognising the sky is reliable for fields of 12 degrees or more**, which is up to about 110 mm with an APS-C camera. In a test on random positions it worked 11 times out of 12 at 12 degrees, 6 out of 12 at 8 degrees, and rarely below. It never gave a wrong position. When it fails, the colours are balanced on the average star instead, which can be wrong by 5-10%, and the flat is not checked.
- **A missing flat is noticed and compensated, but not cured.** The loss of light is estimated from the sky and the stars. On one lens whose flat is known, the estimate was within about 5% from the centre to the corners. Dust spots on the sensor are not corrected, and the corners stay noisier. Faint, wide patches of colour can also be what is left of the correction, so do not take them for nebulae.
- Lens flares and reflections from lamps stay in the picture.
- A landscape must be masked to black first. For wide skies with the Milky Way, [Milky Way](../milky-way/) gives more control.
- The built-in star separation is softer than StarNet inside bright nebulae.
- Colours are meant for ordinary colour cameras. With dual-narrowband filters choose **Keep as they are**.

## How it works

See [docs/how-it-works.md](docs/how-it-works.md), which also lists the sources of the star catalogue.

## Tests

```bash
pip install -r requirements-dev.txt
pytest
```

The engine is checked on synthetic skies made from the catalogue, with a known position, colour and light loss, and on the example data. The window is driven off screen. To refresh the screenshot: `UPDATE_SCREENSHOT=1 pytest tests/test_auto_stretch_ui.py`
