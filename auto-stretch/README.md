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

- **Recognising the sky is reliable for fields of 12 degrees or more**, which is up to about 110 mm with an APS-C camera. In a test on random positions it worked 11 times out of 12 at 12 degrees, 6 out of 12 at 8 degrees, and rarely below. It never gave a wrong position. When it fails, the colours are balanced on the average star instead, and the flat is not checked. That balance is typically wrong by 3 to 6%, and sometimes by 10% in red and 20% in blue.
- **A missing flat is noticed and compensated, but not cured.** The loss of light is estimated from the sky and the stars. On one lens whose flat is known, the estimate was within about 5% from the centre to the corners. Dust spots on the sensor are not corrected, and the corners stay noisier. Faint patches wider than about 2.5 degrees can also be what is left of the correction, so do not take them for nebulae.
- Lens flares and reflections from lamps stay in the picture.
- A landscape must be masked to black first. For wide skies with the Milky Way, [Milky Way](../milky-way/) gives more control.
- The built-in star separation is softer than StarNet inside bright nebulae.
- Colours are meant for ordinary colour cameras. With dual-narrowband filters choose **Keep as they are**.

## How it works

See [docs/how-it-works.md](docs/how-it-works.md), which also lists the sources of the star catalogue.

## How it was built, and where it can be biased

Where the numbers inside the script come from, what they were compared with, and which choices could push every picture the same way. Measured on 30 December 2026 with versions 1.2 and 1.3.

### What it relies on

| Reference | Used for |
|---|---|
| [Yale Bright Star Catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/V/50) and [SKY2000](https://cdsarc.cds.unistra.fr/viz-bin/cat/V/145) | Inside the script: position, brightness and colour of 33,075 stars |
| [Gaia DR3](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/355) flux maps (ESA/Gaia/DPAC, served by the CDS) | Inside the script: colour of the Milky Way every 30 degrees of longitude, the table `BAND` |
| [Tycho-2](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/259) | Check only: the star catalogue |
| [Pioneer 10/11 sky maps](https://www.stsci.edu/~kgordon/pioneer_ipp/Pioneer_10_11_IPP.html), by K. D. Gordon ([Gordon et al. 1998](https://ui.adsabs.harvard.edu/abs/1998ApJ...498..522G/abstract)) | Check only: the colour of the Milky Way. They were taken beyond the zodiacal dust, and owe nothing to Gaia |
| Planck 857 GHz map (Planck Legacy Archive, served by the CDS) | Check only: whether faint clouds are real dust |
| [Mellinger's colour panorama](https://ui.adsabs.harvard.edu/abs/2009PASP..121.1180M/abstract) | Looked at, not measured: it is public only as JPEG, with an unknown tone curve. Its large-scale light comes from Pioneer, so it is not a third opinion |

Every real stack used came from **one camera, a Fujifilm X-T5, with two lenses**, 16 and 56 mm. The tone curve was judged by eye on a Milky Way and an Orion. The Pleiades were the first unseen test, and led to version 1.1, so they are no longer unseen.

### What the comparisons say

**Star catalogue against Tycho-2**, 407 stars in Cygnus and Cassiopeia: B-V differs by +0.004 on average, with a scatter of 0.03, and by more than 0.2 for 1% of the stars. Good.

**Star colours after the white balance**, against black bodies seen on an sRGB monitor. The hue is right, but the colours are paler than real, because the script does not convert the colours of the sensor to those of the monitor:

| B-V of the star | Real R/G, B/G | Auto Stretch |
|---|---|---|
| 0.0, blue | 0.76, 1.57 | 0.83, 1.23 |
| 0.5 | 0.95, 1.08 | 0.98, 1.04 |
| 1.0 | 1.15, 0.79 | 1.11, 0.91 |
| 1.5, orange | 1.39, 0.57 | 1.26, 0.78 |

**White balance when the sky is not recognised**, tried on four stacks as if they were unknown and compared with the balance from single catalogue stars. This check found a bias in versions up to 1.2, corrected in 1.3:

| Stack | Whole picture, 1.2 (red, blue) | Whole picture, 1.3 | Pieces of it, 1.2 (typical error) | Pieces of it, 1.3 |
|---|---|---|---|---|
| Orion, 56 mm | +1%, 0% | +5%, -6% | 1%, 22% | 5%, 6% |
| Pleiades, 56 mm | -7%, +5% | -4%, -2% | 4%, 19% | 3%, 6% |
| Milky Way, 60 s, 16 mm | -1%, +5% | +6%, -5% | 3%, 5% | 3%, 5% |
| Milky Way, 40 s, 16 mm | -6%, +13% | -3%, -1% | 3%, 7% | 5%, 3% |

The pieces, 4 to 14 degrees wide, are closer to the fields where the recognition really fails. There the old balance was too **blue**, for two reasons:

- It supposed a typical star of B-V = 0.5. That is true of the stars in the catalogue of the script, where blue ones are over-represented. Among all the Tycho-2 stars of the Milky Way field the middle value is 0.66 at magnitude 6.5 to 8.
- In the 56 mm stacks, taken with the lens almost fully open, faint stars show up to 20% less blue than bright ones, and they are the most numerous. The cause is not known. It does not happen at 16 mm.

Version 1.3 uses only bright stars that are not saturated, and takes the typical one as white. The limit was chosen on these same stacks. Choosing it on three and trying it on the fourth, the typical error was 3% in red and 6% in blue, and nine times out of ten within 9% and 20%.

**Colour of the Milky Way: Gaia against Pioneer.** Light of the band minus the sky on its sides, as the camera would see it:

| Galactic longitude | Gaia, in the script (R/G, B/G) | Pioneer |
|---|---|---|
| 0, centre | 1.27, 0.77 | 1.19, 0.82 |
| 30 | 1.34, 0.71 | 1.24, 0.79 |
| 60, Cygnus | 1.22, 0.80 | 1.14, 0.87 |
| 90 | 1.16, 0.84 | 1.10, 0.90 |
| 120, Cassiopeia | 1.17, 0.84 | 1.10, 0.90 |
| 150 | 1.27, 0.75 | 1.15, 0.86 |
| 180, anticentre | 1.10, 0.90 | 1.04, 0.95 |
| 210 | 1.07, 0.93 | 1.02, 0.98 |
| 240 | 1.07, 0.93 | 1.03, 0.97 |
| 270 | 1.12, 0.89 | 1.06, 0.94 |
| 300 | 1.15, 0.85 | 1.09, 0.91 |
| 330 | 1.25, 0.77 | 1.15, 0.85 |
| Mean | 1.18, 0.83 | 1.11, 0.90 |

The two agree on how the colour changes along the band (correlation 0.99), but **the table of the script is warmer: about 6% more red and 8% less blue**. Part of it is expected: Gaia counts only stars, while Pioneer also saw their light scattered by dust, which is bluer. Part may come from the conversions listed below. The 60 s Milky Way stack itself, on structures of 0.6 to 3.4 degrees, where the sky gradient does not matter, has 4% less red than Gaia predicts and the same blue within 3%, but single areas differ by up to 10% either way. So the truth is probably in between, and the table was left as it is.

**False colours in the band.** Their size fell from 18% to 8% in red and from 9% to 5% in blue. This was measured against Gaia, the same source as the table: it shows that the correction does its job, not that Gaia is right. It was tried on one field only, longitude 84 to 118. The centre of the Galaxy has not been tested.

**Faint clouds around the Pleiades against the Planck dust map.** Structures of 0.2 to 2.5 degrees agree well (rank correlation 0.7, and about 0 with the map mirrored): those clouds are real. Beyond 2.5 degrees there is no agreement (-0.3): in a stack without a flat, **wide patches are left-overs of the correction**.

### Choices that could bias every picture

| Choice | If it is wrong | How to notice |
|---|---|---|
| White is a star with B-V = 0.65, the Sun | Everything a little warm or cold. Other programs may use an average spiral galaxy instead | Compare with a photometric calibration set to the same white reference |
| The typical bright star is white, when the sky is not recognised | Too cold among reddened stars, too warm in a group of young blue ones | Give a wider crop, or use **Temperature** |
| Sensor response `SLOPES`, measured on one X-T5 | Used with fewer than 25 stars, and to translate Gaia into camera colours | Fit the slopes on another camera and compare |
| One balance for the whole picture | A field that reaches down to the horizon stays redder near it | Compare stars at the top and at the bottom |
| Below the Milky Way, the sky is continued from its sides | Clouds of false colour, now corrected with `BAND` | They change when the frame is turned or moved |
| Nothing in the sky is green | Oxygen nebulae and comets lose their colour, and **a wrong green balance is hidden** instead of showing | Set **Green removal** to 0 and look at the grey areas |
| The typical sky goes to a fixed dark grey | A field full of faint nebulae looks emptier than it is | Compare with a dust map |
| Black is the darkest 2% of the sky | Dust that fills the whole frame is taken for sky | The same |
| Settings judged by eye on two fields | They follow the taste of one person | Try new targets before trusting the defaults |

### Repeating the comparison

1. Gaia: from [hips2fits](https://alasky.cds.unistra.fr/hips-image-services/hips2fits) ask for `CDS/P/DM/flux-Bp/I/355/gaiadr3`, and the same with `flux-G` and `flux-Rp`, as FITS in galactic coordinates, CAR projection, 720 x 100 pixels of 0.5 degrees, centred on the centre of the Galaxy (`ra=266.405`, `dec=-28.936`).
2. Leave out the pixels brighter than 1.5 times the 90th percentile around them, which are single bright stars, and average the rest over 2.5 x 4.5 degrees (latitude x longitude).
3. Turn BP-RP (zero points 25.3385 and 24.7479) into B-V with these approximate pairs: -0.25/-0.2, 0/0, 0.41/0.3, 0.66/0.5, 0.82/0.65, 1.0/0.8, 1.2/1.0, 1.42/1.2, 1.68/1.4, 2.1/1.6, 2.8/1.9. This is the weakest step for the reddest areas. G becomes the green channel by adding 0.17 d + 0.12 d² magnitudes, with d = (BP-RP) - 0.82.
4. Red is green times exp(0.27 (B-V - 0.65)), blue is green times exp(-0.30 (B-V - 0.65)).
5. For each 30 degrees of longitude, take the mean at latitudes below 9 degrees minus the mean between 15 and 22.
6. Pioneer: the two files of the first iteration, same areas. They are in units of Sun-like stars, so B-V = 0.65 + 2.5 log10(red / blue) / 1.5, and then step 4. The factor 1.5 is approximate: 1.4 or 1.6 change the mean by 1%.

**Before changing a number, compare it with something that was not used to choose it.** Mosaics such as Pan-STARRS cannot help with wide glows, because the sky is subtracted from each of their fields. For red nebulae there is the H-alpha map of [Finkbeiner 2003](https://ui.adsabs.harvard.edu/abs/2003ApJS..146..407F/abstract), `CDS/P/Finkbeiner`, which has not been used yet.

## Tests

```bash
pip install -r requirements-dev.txt
pytest
```

The engine is checked on synthetic skies made from the catalogue, with a known position, colour and light loss, and on the example data. The window is driven off screen. To refresh the screenshot: `UPDATE_SCREENSHOT=1 pytest tests/test_auto_stretch_ui.py`
