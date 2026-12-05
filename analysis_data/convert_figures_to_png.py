"""Render the article's figures as lossless 600-dpi PNGs from their single-page PDFs.

The list holds the PNG files included in the article and its supplementary material; each is
written next to its PDF in figures/, results/ or extension/.
"""
from pathlib import Path
import fitz
from PIL import Image
root = Path(__file__).resolve().parents[1]
FIGURES = ("ac_high_pv", "affine_initial_slices", "affine_regime_sweep", "allocation_gap", "analytical_tradeoffs",
           "basin_counts", "certified_basins", "coexistence", "configuration_outcomes", "coordination_architecture",
           "coupling_regions", "multistability_signed", "standard_step", "targeted_local_cycles", "two_agent_capture")
dirs = ("figures", "results", "extension")
for name in FIGURES:
    pdf = next(root / d / f"{name}.pdf" for d in dirs if (root / d / f"{name}.pdf").exists())
    with fitz.open(pdf) as doc:
        assert len(doc) == 1
        pix = doc[0].get_pixmap(dpi=600, alpha=False, colorspace=fitz.csRGB)
        Image.frombytes("RGB", (pix.width, pix.height), pix.samples).save(pdf.with_suffix(".png"), dpi=(600, 600))
    print(pdf.with_suffix(".png").relative_to(root))
