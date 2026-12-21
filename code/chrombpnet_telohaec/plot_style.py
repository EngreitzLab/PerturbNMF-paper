"""Figure font setup: Arial, embedded as TrueType so text stays editable in Adobe Illustrator."""

import glob
import os
import sys

import matplotlib as mpl

# Arial TTFs from the conda-forge mscorefonts package (in pixi.toml), installed into <env>/fonts;
# ARIAL_FONT_DIR points elsewhere if needed
DEFAULT_FONT_DIR = os.environ.get("ARIAL_FONT_DIR", os.path.join(sys.prefix, "fonts"))


def use_arial(font_dir=DEFAULT_FONT_DIR):
    """Register Arial, make it the sans-serif font and embed fonts as TrueType (pdf/ps fonttype 42).

    Fails if Arial (regular and bold) is not what matplotlib resolves, so figures never fall back silently.
    """
    arial_files = glob.glob(os.path.join(font_dir, "arial*.ttf"))
    assert arial_files, f"No Arial font files in {font_dir}"
    for path in arial_files:
        mpl.font_manager.fontManager.addfont(path)
    mpl.rcParams["font.family"] = "sans-serif"
    mpl.rcParams["font.sans-serif"] = ["Arial"]
    mpl.rcParams["pdf.fonttype"] = 42  # editable text instead of Type 3 outlines
    mpl.rcParams["ps.fonttype"] = 42
    mpl.rcParams["svg.fonttype"] = "none"
    # math text ($\\it{...}$ gene names, superscripts) in Arial too, not the DejaVu default
    mpl.rcParams["mathtext.fontset"] = "custom"
    mpl.rcParams["mathtext.rm"] = "Arial"
    mpl.rcParams["mathtext.it"] = "Arial:italic"
    mpl.rcParams["mathtext.bf"] = "Arial:bold"
    for weight in ["normal", "bold"]:
        resolved = mpl.font_manager.findfont(
            mpl.font_manager.FontProperties(family="sans-serif", weight=weight),
            fallback_to_default=False,
        )
        assert os.path.basename(resolved).lower().startswith("arial"), (
            f"Arial not used ({weight}): {resolved}"
        )


def gene_label(
    ax,
    xy,
    gene,
    suffix="",
    prefix="",
    xycoords="data",
    box_alignment=(0, 0.5),
    fontsize=None,
):
    """Place "<prefix><gene><suffix>" with the gene symbol in italic (digits included) and the suffix upright.

    Math text italic leaves digits upright (AEBP*1*), so the two parts are separate text objects packed side by
    side; both stay editable text in PDF / SVG. Returns the AnnotationBbox.
    """
    from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea

    props = {
        "fontsize": fontsize or mpl.rcParams["font.size"],
        "color": mpl.rcParams["text.color"],
    }
    parts = [TextArea(prefix, textprops=props)] if prefix else []
    parts.append(TextArea(gene, textprops={**props, "style": "italic"}))
    if suffix:
        parts.append(TextArea(suffix, textprops=props))
    box = HPacker(children=parts, align="baseline", pad=0, sep=0)
    artist = AnnotationBbox(
        box,
        xy,
        xycoords=xycoords,
        box_alignment=box_alignment,
        frameon=False,
        pad=0,
        annotation_clip=False,
    )
    ax.add_artist(artist)
    return artist
