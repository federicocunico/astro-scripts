"""Rebuilds the paper data inside Astro_Print.py from the ICC profiles listed in docs/RESEARCH.md.

    python tools/measure_papers.py FOLDER_WITH_THE_PROFILES

For every paper: the density of the darkest black, and the largest chroma for 13 lightness levels and 24 hues (CIELAB,
relative to the white of the paper). When a paper has more than one profile the median is used. The profiles belong to
their makers and are not part of this repository.
"""
import base64
import sys
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import Astro_Print as ap

BRANDS = {
    "fuji-dp2-glossy": ["WhiteWall_ICC_Fuji_Crystal_Archive_DPII_glossy", "SaalDigital_PhotoPrints_glossy"],
    "fuji-dp2-silk": ["WhiteWall_ICC_Fuji_Crystal_Archive_DPII_silk"],
    "fuji-dp2-matte": ["WhiteWall_ICC_Fuji_Crystal_Archive_DPII_matte", "SaalDigital_PhotoPrints_matte"],
    "fuji-maxima": ["Spectrum Maxima Matt"],
    "fuji-pearl": ["WhiteWall_ICC_Fuji_Crystal_Archive_Pearl"],
    "fuji-flex": ["WhiteWall_ICC_Fuji_Crystal_Archive_Flex"],
    "fuji-velvet": ["WhiteWall_ICC_Fuji_Crystal_Archive_Pro_Velvet"],
    "kodak-endura": ["DurstLambda_ENDURA_Premierv2", "Noritsu31ProENDURA_Premierv2", "Noritsu3202_ENDURA_Premierv2"],
    "epson-traditional": ["WhiteWall_ICC_Inkjet_Epson_Traditional_Photo_Paper", "EPSON_P600_Exhibition_Fiber_Paper_PK_v3"],
    "epson-metallic": ["EPSON_P600_ Metallic_Photo_Glossy_PK_v3", "EPSON_P600_ Metallic_Photo_Luster_PK_v3"],
    "epson-hot-press": ["EPSON_P600_ Hot_Press_Bright_MK_v3", "EPSON_P600_Hot_Press_Natural_MK_v3"],
    "hahnemuhle-photo-rag": ["WhiteWall_ICC_Inkjet_Hahnemuehle_Photo_Rag"],
    "hahnemuhle-photo-rag-baryta": ["WhiteWall_ICC_Inkjet_Hahnemuehle_Photo_Rag_Baryta"],
    "hahnemuhle-fineart-baryta": ["WhiteWall_ICC_Inkjet_Hahnemuehle_FineArt_Baryta"],
    "hahnemuhle-metallic": ["WhiteWall_ICC_Inkjet_Hahnemuehle_Photo_Rag_Metallic"],
    "canson-baryta": ["WhiteWall_ICC_Inkjet_Canson_Baryta_Prestige_II"],
    "canson-rag": ["WhiteWall_ICC_Inkjet_Canson_Rag_Photographique_II"],
    "ilford-smooth-pearl": ["Spectrum Ilford P Smooth Pearl"],
    "redriver-gloss": ["RR UltraPro Gloss Epson P700 P900 v2"],
    "redriver-luster": ["RR UltraPro Luster Epson P700 P900 v2"],
    "redriver-matte": ["RR Polar Matte Epson P700 P900 v2"],
    "moab-luster": ["MOAB Lasal Exhibition Luster P800 UPPPL 04-2020"],
    "moab-baryta": ["MOAB Juniper Baryta Rag P800 UPPL 10-23"],
    "moab-metallic": ["MOAB Slickrock Metallic Pearl P800 UPPPL"],
    "moab-entrada": ["MOAB Entrada Rag Natural P800 UPPM", "MOAB Entrada Rag Bright P800 UPPPM"],
}
# papers of any brand: median of these files
TYPES = {
    "glossy": BRANDS["fuji-dp2-glossy"] + BRANDS["kodak-endura"] + ["SaalDigital_Poster_Glanz_09-15", "Chromira_FujiCrystalArchive_"],
    "luster": BRANDS["fuji-dp2-silk"] + BRANDS["kodak-endura"] + ["SaalDigital_PhotoPrints_portrait-silk", "SaalDigital_Poster_Silk_09-2015"],
    "photo-matte": BRANDS["fuji-dp2-matte"] + BRANDS["fuji-maxima"] + ["SaalDigital_Poster_Matt_09-2015"],
    "metallic": BRANDS["fuji-pearl"] + ["SaalDigital_Poster_Metallic_09-2015", "SaalDigital_Poster_Perlmutt_09-2015"],
    "baryta": [f for k in ("epson-traditional", "hahnemuhle-photo-rag-baryta", "hahnemuhle-fineart-baryta", "canson-baryta", "ilford-smooth-pearl",
                           "redriver-gloss", "redriver-luster", "moab-luster", "moab-baryta") for f in BRANDS[k]],
    "matte": [f for k in ("epson-hot-press", "hahnemuhle-photo-rag", "canson-rag", "redriver-matte", "moab-entrada") for f in BRANDS[k]],
    "plain": ["PSOuncoated_v3_FOGRA52"],
}
PHOTO = ("glossy", "luster", "photo-matte", "metallic", "baryta")     # what "general" has to work on


def darkest(p):
    """Black from a normal conversion, or from all the ink the printer can give when that is darker."""
    L = float(p.print_lab(np.zeros((1, 1, 3), np.float32))[0, 0, 0])
    if p.kind == "rgb":
        L = min(L, float(ap.cms(np.zeros((1, 1, 3), np.float32), p.icc, ap.LAB_ICC, "rgb", "lab")[0, 0, 0]))
    return ((L + 16) / 116) ** 3 if L > 8 else L / 903.3


def main(folder):
    files = {p.stem: p for p in Path(folder).rglob("*") if p.suffix.lower() in (".icc", ".icm")}
    srgb, dmax, reach = ap.Space("srgb"), {}, {}
    for key, names in {**TYPES, **BRANDS}.items():
        q = [ap.PrinterProfile(str(files[n]), srgb) for n in names]
        dmax[key] = float(np.median([-np.log10(darkest(p)) for p in q]))
        reach[key] = np.median([ap.measure_reach(p.icc, p.kind) for p in q], 0)
    dmax["general"] = float(np.percentile([dmax[k] for k in PHOTO], 10))
    reach["general"] = np.percentile([reach[k] for k in PHOTO], 25, axis=0)
    for key in ap.PAPERS:
        print(f"{key:30s} dmax {dmax[key]:.2f}")
    half = np.array([np.where(reach[k] < 3, 0, reach[k]) for k in ap.PAPERS]) / 2
    text = base64.b85encode(zlib.compress(np.diff(half.round().astype(np.uint8), axis=-1, prepend=0).astype(np.uint8).tobytes(), 9)).decode()
    print("REACH = (")
    for i in range(0, len(text), 150):
        print(f'    "{text[i:i + 150]}"')
    print(")")


if __name__ == "__main__":
    main(sys.argv[1])
