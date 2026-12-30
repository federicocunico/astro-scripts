# How Auto Stretch works

Every step computes its values from the picture. Nothing is sent over the network.

## 1. Which piece of sky is it

The brightest stars are joined in triangles, and their shapes are compared with triangles of catalogue stars. Triangles that agree point the camera to the same place. The pointing, the focal length and the lens distortion are then refined on several hundred stars. A match is accepted only if at least 12 stars are in the right place **and** their brightness follows the catalogue, which rules out chance alignments.

If the focal length is unknown, fields of view from 105 to 8 degrees are tried in turn.

The frames of a stack never overlap exactly, so along the sides fewer of them add up and the noise grows. The noise is measured line by line from each side, and the lines above 1.3 times the usual noise are trimmed. If the odd area is deeper than 2.5% of the long side, it is something else, such as a masked landscape, and it stays. The layers get the same trim, so they still line up with the result. `--borders keep` leaves the full size.

## 2. White balance

The colour of about 29,000 catalogue stars is known as a B-V index. For the stars that are recognised, isolated and far from saturation, the script measures the ratios red/green and blue/green, fits them against B-V, and reads the fit at B-V = 0.65, the colour of the Sun. A star like the Sun becomes white.

With 6 to 24 stars, the slope of the fit is fixed and only its level is measured. If the sky was not recognised, the typical bright star is taken as white. Only stars between 12% and 50% of the saturated height count, or the 60 brightest below it, because with some lenses faint stars lose part of their blue.

## 3. Is the flat missing

For a recognised sky the brightness of each star is known, so the light that the lens loses towards the corners can be measured. If the corners receive less than 78% of the light, the flat is reported as missing and replaced by an estimate:

- The **shape** of the loss comes from the sky, which is smooth and precise. It is a free curve from the centre to the corners, because lenses differ: some darken slowly, others stay even for a third of the way and then fall all at once.
- Its **size** comes from all the stars together, because the sky also contains a constant level that the lens does not darken.
- Nothing in the sky forms rings around the centre of the picture, so what is left of them is removed too.

The estimate divides both nebulae and stars.

## 4. Sky gradient

The sky is sampled in cells at their 30th percentile, below most stars. A slope or a curved surface is fitted from below, since nebulae are always brighter than the sky, and the curved one is used only if it is clearly better. If the light keeps growing along nearly a whole side, a term for the glow of the horizon is added on that side.

In fields wider than 45 degrees the recognised sky also tells where the Milky Way is. The gradient is then measured only where the galactic latitude is above 14 degrees, and continued below the band.

Below the band that surface is a guess, made separately for each colour, and its error looks like a cloud of false colour, often blue or green. So, once the stars are apart, the colour of the band is compared with the light of all its stars together, known for every 30 degrees of galactic longitude from the Gaia DR3 flux maps (ESA/Gaia/DPAC, maps served by the CDS in Strasbourg). What departs from it over more than about 3 degrees is removed. Smaller structures, such as red hydrogen clouds and dust lanes, are left as they are. On a real 69 degree field compared with the same Gaia maps, in areas of 4 degrees, the colour error of the band went from 18% to 8% in red and from 9% to 5% in blue. This step is skipped with **Keep as they are**.

## 5. Stars and nebulae apart

StarNet receives the linear stack, with the sky of the three channels brought to the same level. The stars are the difference between the stack and its result. The light and dark pixels it leaves around the stars are repaired. The diffuse light of very bright cores that it takes for stars, such as the centre of M42, is given back to the nebula.

The built-in way measures the halo of each bright star, ring by ring, and subtracts it. It then cuts out all the stars and fills the holes with the sky between them.

## 6. Noise

The nebula layer is split into six sizes of detail, from 1 to 32 pixels, separately for brightness and colour. In each one, what does not rise above the measured noise is lowered.

## 7. Stretch

- **Black** is the second percentile of the smoothed sky, for each channel.
- The curve is an inverse hyperbolic sine. It starts from the typical brightness of the sky, or from the noise if that is higher, and ends at the brightest extended object.
- A gamma brings the typical sky to a fixed dark grey, so that different stacks look alike.
- Faint clouds are lifted around that level, bright cores are compressed while keeping their detail, and local contrast is raised at three sizes.
- Colour is taken from the linear data. Green above the mean of red and blue is reduced, and saturated areas become neutral.

The stars have their own curve, and the colour of the saturated ones comes from their edges. The two layers are joined with Screen.

## The star catalogue

33,075 stars are stored at the end of the script: position rounded to about 20 arc seconds, V magnitude and B-V. They come from:

- *Yale Bright Star Catalogue*, 5th revised edition, D. Hoffleit and W. H. Warren Jr., 1991 (CDS V/50)
- *SKY2000 Master Catalog, Version 5*, J. R. Myers and others, NASA Goddard Space Flight Center, 2006 (CDS V/145). The colours used are its entries taken from the UBV means of J.-C. Mermilliod

The Hipparcos and Tycho catalogues are not used, because their licence does not allow commercial use and would not fit a repository under the MIT licence. Entries of SKY2000 whose magnitude comes from them were left out.
