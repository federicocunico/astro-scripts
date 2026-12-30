# Why the script does what it does

What was read before writing the script, what each source contributed, and what is an assumption. Consulted on 30 December 2026.

**[R]** the relevant part of the document was read. **[E]** only an abstract or an excerpt was available, so treat it as weaker evidence. **[A]** an assumption of this script.

## 1. How black is paper?

| Medium | Black | Source |
|---|---|---|
| Reference print of the ICC standard | density 2.46, range 288:1, white 89% | [R] ICC.1:2022 [1] |
| Fujicolor Crystal Archive DP II (lab paper) | calibration aims 2.35 / 2.35 / 2.25 and 2.25 / 2.25 / 2.15 for R / G / B, depending on the printer. 0.10 less with some chemistry | [R] Fujifilm bulletin [2] |
| Fuji pearl paper | 2.50 / 2.40 / 2.25 | [E] Fujifilm bulletin [3] |
| Inkjet glossy and baryta | 2.3 to 2.6 | [E] [4] |
| Inkjet luster / matte | L\* 3 to 4 / L\* 15 to 18 | [E] Luminous Landscape [5] |
| Inkjet matte | density 1.6 to 1.8. No separation below RGB 8 | [E] [4], Luminous Landscape [6] |

**In the script:** Dmax 2.25 glossy, 2.2 luster, 2.3 metallic, 2.4 baryta, 1.65 matte, and a first visible step of 8 for matte. These are rounded values inside the ranges above **[A]**. The density of 1.65 gives L\* 16.7, inside the range measured for matte papers. Dmax can be edited, and an ICC profile replaces it with the black of the real paper.

The reflections of the room are added to the paper black: 0.75% of white, the viewing flare of the ICC reference environment **[R]** [1]. Ordinary picture glass adds another 1% **[A]**.

## 2. Lift the black point, or apply a curve?

Practical advice disagrees. Some raise the black point with a levels adjustment and then correct the midpoint **[R]** [7]. Others advise against lifting it, because blacks turn grey **[E]** [8].

The standards help. With *black point compensation*, the colour conversion already moves the black of the file onto the black of the paper with a linear scaling in XYZ **[R]** ISO 18619 [9]:

```
scale  = (1 - Y_paper) / (1 - Y_file)        offset = (1 - scale) * white
```

So lifting black in the file is not needed to avoid clipping. But a scaling that is linear in light is not linear for the eye: the darkest steps are squeezed. That is where faint nebulae are, so what is needed is a curve that starts from black.

**In the script:**

1. The luminance of each tone is computed on the monitor and on the lit print: `white * (paper black + flare + (1 - paper black) * tone)`.
2. Both are converted to just noticeable differences with the Grayscale Standard Display Function of DICOM PS3.14 **[R]** [10]. It was made to give the same image a similar appearance on media of different luminance, and its annex D.3 applies it to a reflective print.
3. The curve gives each tone the same share of visible steps on paper that it had on the monitor.

The DICOM function models the detection of small targets by an eye adapted to each luminance. Using it for the overall look of a photo is an extension **[A]**. As a check, simply rescaling L\* into the range of the paper gives values close to those of the curve at 500 lux: for matte paper, L\* 26 becomes 34.5 against 35.1.

Compressing lightness uniformly also flattens contrast. Braun and Fairchild obtained better matches with S-shaped functions that depend on the image **[E]** [11]. The script therefore adds a contrast curve around a point between sky and nebula, with a strength equal to the range lost in the paper black **[A]**.

The sky receives only a quarter of the lift by default, so that it stays dark and its noise stays hidden **[A]**.

## 3. The light on the wall

- ISO 3664 specifies 500 ± 125 lux for the practical appraisal of prints and 2000 ± 500 for critical comparison **[R]** [12].
- Museums keep photographs at about 50 lux **[E]** [13].
- Living rooms in the evening are dim: one survey found a median of 23 lux at eye level **[E]** [14]. The 150 lux of the "home" setting supposes some light on the print **[A]**. For a dim room choose "museum".
- The preferred contrast is higher with a dark surround than with a bright one, by a factor of 1.14 to 1.2 in recent studies **[R]** Kane and Bertalmío [15]. A photo finished in a dark room therefore looks too contrasty and too dark on a lit wall, which is the same direction as the correction above.

The most common cause of dark prints is a monitor that is too bright. The usual advice is 100 to 120 cd/m² **[R]** [16]. The script assumes 120, and you can enter yours.

## 4. Size and resolution

- 180 to 480 ppi gives good prints, and it is better to keep the original pixels than to resample without need **[R]** PixelGenius [17]. Printers with a fixed resolution, such as those of the labs, are the exception: there it is better to supply their resolution **[R]** [17].
- 600 ppi looks sharper than 300 in good light, and the same in dim light **[R]** Clark, one observer and one printer [18].

**In the script:** 300 ppi by default, "Original pixels" as an option, a warning below 180 real ppi, and an automatic size that never needs invented pixels.

**Resizing** should happen in linear light when reducing, but not when enlarging with Lanczos-type filters, because of ringing **[E]** ImageMagick [19]. A star is the worst case: a very bright point on black, where ringing digs a dark ring. The script reduces in linear light with Lanczos and limits each pixel to the values present around it in the original. In the tests the light of a star is kept within 3%.

## 5. Sharpening

- Halo between 1/100 and 1/50 of an inch, the smaller value for prints up to 28 x 36 cm. Unsharp Mask 320, radius 0.6, threshold 4, faded to 70% in luminosity, plus a 2 px high pass at 50%, for 300 ppi inkjet on glossy or semi-gloss. For continuous-tone lab printers, 350 and 1.5 px **[R]** Fraser [20].
- 1/100 of an inch is meant for a viewing distance of about 50 cm **[R]** Bakker [21].
- No sharpening above level 250, and fading out below level 10 **[R]** Fraser [20].
- Matte needs slightly more. Luster behaves like glossy **[R]** PixelGenius [17].
- Resize first, sharpen last **[R]** [20], [21].

**In the script:** two scales, on luminance only, with those amounts and radii. The halo grows with the viewing distance, which by default is the diagonal of the print **[A]**. Matte gets 15% more **[A]**. Two changes for astrophotography **[A]**: details are compared with the noise measured at that brightness, so grain is not sharpened, and the dark side of the halo is limited, so that stars do not get a black ring. The sharpening fades out below level 30 rather than 10, to keep sky noise out.

## 6. Colour

- Relative colorimetric with black point compensation is the usual choice for photographs, and out-of-gamut colours should be handled before printing **[E]** [22].
- No source with data on H-alpha red in print was found.

**In the script:** with an ICC profile, each colour is sent to the paper and back, and only the ones that do not survive are desaturated, with a soft transition and constant luminance. Without a profile, nothing is guessed.

8-bit files with smooth skies can show bands. Dithering hides them **[E]** darktable [23]. The script writes 16-bit TIFFs and dithers the JPEGs.

## What is missing

- The forum threads of Cloudy Nights and DPReview about printing astrophotos refuse automated reading, so only excerpts were seen.
- The defaults have not been verified against prints measured with a spectrophotometer. The test sheet exists for this reason.

## Sources

1. ICC.1:2022, [Image technology colour management](https://www.color.org/specification/ICC.1-2022-05.pdf)
2. Fujifilm, [Crystal Archive Digital Paper Type DP II](https://asset.fujifilm.com/www/ca/files/2020-02/58a3cafc83258dfc2560379e38fab76b/Fujicolor_Crystal_Archive_Paper_Type_DPII.pdf)
3. Fujifilm, [Crystal Archive Pearl Paper](https://www.fujifilm.it/aree/prodotti/cartaFotografica/pdf/Crystal%20Archive%20Pearl%20Paper-%20AF3-0220E.pdf)
4. PhotoWorkout, [Best inkjet photo papers](https://www.photoworkout.com/best-inkjet-photo-paper/)
5. Luminous Landscape, [Fotospeed papers](https://luminous-landscape.com/fotospeed-papers/)
6. Luminous Landscape, [Epson P800 review](https://luminous-landscape.com/new-epson-surecolor-p800-printer-review/)
7. Fstoppers, [Printing astrophotography on metallic paper](https://fstoppers.com/printing/printing-astrophotography-metallic-paper-900312)
8. DPReview, [Printing for dark viewing conditions](https://www.dpreview.com/forums/threads/printing-for-dark-viewing-conditions-lift-the-black-point-only-or-apply-a-curve.4731713/)
9. ICC, [Black point compensation (ISO 18619)](https://www.color.org/BlackPointCompensation.pdf)
10. DICOM PS3.14, [The Grayscale Standard Display Function](https://dicom.nema.org/medical/dicom/current/output/chtml/part14/chapter_7.html) and [annex D.3](https://dicom.nema.org/medical/dicom/current/output/chtml/part14/sect_D.3.html)
11. Braun and Fairchild, [Image lightness rescaling using sigmoidal contrast enhancement functions](https://digitalarchive.rit.edu/xmlui/handle/1850/3164), 1999
12. Cheydleur, [ISO 13655 measurement conditions](https://www.color.org/events/prague/7.Cheydleur.pdf), with the values of ISO 3664:2009
13. Canadian Conservation Institute, [Light, ultraviolet and infrared](https://www.canada.ca/en/conservation-institute/services/agents-deterioration/light.html)
14. US Department of Energy, [Home nighttime light exposures](https://www.energy.gov/sites/prod/files/2018/07/f53/Home%20Nighttime%20Light%20Exposures.pdf), 2018
15. Kane and Bertalmío, [System gamma as a function of image- and monitor-dynamic range](https://doi.org/10.1167/16.6.4), Journal of Vision, 2016
16. Astrography, [Why do prints sometimes look darker than the screen?](https://astrography.com/blogs/space-art-inspirations/fine-art-prints-why-do-prints-sometimes-look-darker-than-the-screen-the-realities-of-color-consistency-at-astrography)
17. PixelGenius, [PhotoKit Sharpener 2 manual](http://www.pixelgenius.com/downloads/Sharpener-Manual-200.pdf)
18. Clark, [Printer detail and ppi](https://clarkvision.com/imagedetail/printer-ppi/)
19. ImageMagick, [discussion on resizing in linear light](https://magick.imagemagick.org/viewtopic.php?p=89501)
20. Fraser, [Real World Image Sharpening, "Putting the tools to work"](https://flylib.com/books/en/2.472.1.39/1/)
21. Bakker, [Unsharp Mask: the parameters in practice](https://geraldbakker.nl/psnumbers/sharpen-2.html)
22. DPReview, [Tips for printing out of gamut colours](https://www.dpreview.com/forums/threads/tips-for-printing-out-of-gamut-colours.4742072/)
23. darktable manual, [Dither or posterize](https://docs.darktable.org/usermanual/development/en/module-reference/processing-modules/dither-or-posterize/)
