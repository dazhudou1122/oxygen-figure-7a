#!/usr/bin/env python3

import os
os.environ.setdefault("MPLBACKEND", "Agg")

from pathlib import Path
import copy
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle, FancyBboxPatch, Patch
from matplotlib.colors import LinearSegmentedColormap
from Bio import Phylo


# Portable paths for the archived analysis. All writes go to build/.
PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT / "build" / "original"
ROOT.mkdir(parents=True, exist_ok=True)

DATAFILE = PROJECT / "data" / "O2_sensitivity_heatmap.tsv"

TREEFILE = (
    PROJECT / "data" /
    "O2_9taxa_309SCO.treefile"
)

OUT_ROOTED = (
    ROOT /
    "O2_9taxa_309SCO.rooted.nwk"
)

OUT_ORDER = (
    ROOT /
    "final_phylogeny_species_order.txt"
)

OUT_PDF = (
    ROOT /
    "FINAL_O2_architecture_phylogeny.pdf"
)

OUT_PNG = (
    ROOT /
    "FINAL_O2_architecture_phylogeny.png"
)

OUT_SVG = (
    ROOT /
    "FINAL_O2_architecture_phylogeny.svg"
)


# ============================================================
# Font
# ============================================================

try:
    font_manager.findfont(
        "Arial",
        fallback_to_default=False
    )
    FONT = "Arial"

except Exception:

    try:
        font_manager.findfont(
            "Liberation Sans",
            fallback_to_default=False
        )
        FONT = "Liberation Sans"

    except Exception:
        FONT = "DejaVu Sans"


print("Using font:", FONT)

matplotlib.rcParams.update({
    "font.family": FONT,
    "font.sans-serif": [
        FONT,
        "Arial",
        "Liberation Sans",
        "DejaVu Sans"
    ],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "text.color": "#202020",
})


# ============================================================
# Species naming
# ============================================================

TREE_TO_DATA = {
    "B_theta": "B. thetaiotaomicron",
    "B_fragilis": "B. fragilis",
    "B_vulgatus": "B. vulgatus",
    "B_ovatus": "B. ovatus",
    "B_eggerthii": "B. eggerthii",
    "B_cellulosilyticus": "B. cellulosilyticus",
    "P_melaninogenica": "B. melaninogenicus",
    "C_jejuni": "C. jejuni",
    "E_coli": "E. coli",
}

DISPLAY_NAME = {
    "B. thetaiotaomicron": "B. thetaiotaomicron",
    "B. fragilis": "B. fragilis",
    "B. vulgatus": "B. vulgatus",
    "B. ovatus": "B. ovatus",
    "B. eggerthii": "B. eggerthii",
    "B. cellulosilyticus": "B. cellulosilyticus",
    "B. melaninogenicus": "P. melaninogenica",
    "C. jejuni": "C. jejuni",
    "E. coli": "E. coli",
}


# ============================================================
# Reported O2 growth
# ============================================================

O2_LABEL = {
    "B. thetaiotaomicron": "0.10–0.14%",
    "B. fragilis": "~0.1%",
    "B. vulgatus": "≤0.7%†",
    "B. ovatus": "0.10–0.14%",
    "B. eggerthii": "n.d.",
    "B. cellulosilyticus": "n.d.",
    "B. melaninogenicus": "5%‡",
    "C. jejuni": "5–10%",
    "E. coli": "21%",
}


# ============================================================
# Vulnerability modules
# ============================================================

FEATURES = [
    ("Ferredoxin",               "F", "Fd"),
    ("PFOR",                     "P", "PFOR"),
    ("PFL",                      "L", "PFL"),
    ("No_PDH",                   "D", "No\nPDH"),
    ("Oxe",                      "O", "Oxe"),
    ("O2_sensitive_hydrogenase", "H", "H₂ase"),
    ("CarB_C180_Cys",            "C", "CarB\nC180"),
]


# ============================================================
# Colors
# ============================================================

HIGH = "#D7301F"
INTERMEDIATE = "#F9A825"
LOW = "#3B83BD"
NA_COLOR = "#D5D5D5"

HEADER_COLORS = {
    "F": "#2566A8",
    "P": "#F28E2B",
    "L": "#EAAA00",
    "D": "#7E3294",
    "O": "#4DAF4A",
    "H": "#6A51A3",
    "C": "#C51B1D",
}

TEXT = "#202020"
MUTED = "#656565"
TREE_COLOR = "#333333"

score_cmap = LinearSegmentedColormap.from_list(
    "oxygen_score",
    [LOW, INTERMEDIATE, HIGH]
)


def tile_color(v):

    if pd.isna(v):
        return NA_COLOR

    v = float(v)

    if v >= 0.95:
        return HIGH

    if v <= 0.05:
        return LOW

    return INTERMEDIATE


# ============================================================
# Load data
# ============================================================

df = pd.read_csv(
    DATAFILE,
    sep="\t"
)

df["species"] = (
    df["species"]
    .astype(str)
    .str.strip()
)


# ============================================================
# Load and root phylogeny
# ============================================================

tree = Phylo.read(
    str(TREEFILE),
    "newick"
)

tree = copy.deepcopy(tree)

c_tip = next(
    x for x in tree.get_terminals()
    if x.name == "C_jejuni"
)

e_tip = next(
    x for x in tree.get_terminals()
    if x.name == "E_coli"
)

outgroup = tree.common_ancestor(
    c_tip,
    e_tip
)

tree.root_with_outgroup(
    outgroup
)

tree.ladderize(
    reverse=True
)

Phylo.write(
    tree,
    str(OUT_ROOTED),
    "newick",
    format_branch_length="%.8g"  # Match the archived Newick precision.
)


# ============================================================
# Tree-derived order
# ============================================================

tips = tree.get_terminals()

data_order = [
    TREE_TO_DATA[tip.name]
    for tip in tips
]

with open(OUT_ORDER, "w") as out:
    for species in data_order:
        out.write(species + "\n")


df = (
    df
    .set_index("species")
    .loc[data_order]
    .reset_index()
)


# ============================================================
# Cladogram coordinates
# ============================================================

depths = tree.depths(
    unit_branch_lengths=True
)

n = len(tips)

ypos = {}

for i, tip in enumerate(tips):
    ypos[tip] = n - 1 - i


def internal_y(clade):

    if clade in ypos:
        return ypos[clade]

    ys = [
        internal_y(child)
        for child in clade.clades
    ]

    ypos[clade] = (
        min(ys) + max(ys)
    ) / 2

    return ypos[clade]


internal_y(tree.root)

max_depth = max(depths.values())


# ============================================================
# Figure layout
#
# Header and data are on separate rows so they can never overlap.
# ============================================================

fig = plt.figure(
    figsize=(11.0, 6.0),
    facecolor="white"
)

gs = fig.add_gridspec(
    nrows=2,
    ncols=5,

    height_ratios=[
        1.28,
        8.72,
    ],

    width_ratios=[
        1.35,   # phylogeny
        2.30,   # species
        4.05,   # matrix
        1.30,   # O2 growth
        0.95,   # score
    ],

    hspace=0.00,
    wspace=0.015
)


# Header axes
ax_h_tree = fig.add_subplot(gs[0, 0])
ax_h_species = fig.add_subplot(gs[0, 1])
ax_h_matrix = fig.add_subplot(gs[0, 2])
ax_h_o2 = fig.add_subplot(gs[0, 3])
ax_h_score = fig.add_subplot(gs[0, 4])

# Data axes
ax_tree = fig.add_subplot(gs[1, 0])

ax_species = fig.add_subplot(
    gs[1, 1],
    sharey=ax_tree
)

ax_matrix = fig.add_subplot(
    gs[1, 2],
    sharey=ax_tree
)

ax_o2 = fig.add_subplot(
    gs[1, 3],
    sharey=ax_tree
)

ax_score = fig.add_subplot(
    gs[1, 4],
    sharey=ax_tree
)

all_axes = [
    ax_h_tree,
    ax_h_species,
    ax_h_matrix,
    ax_h_o2,
    ax_h_score,
    ax_tree,
    ax_species,
    ax_matrix,
    ax_o2,
    ax_score,
]

for ax in all_axes:
    ax.axis("off")


# ============================================================
# Data row limits
# ============================================================

for ax in [
    ax_tree,
    ax_species,
    ax_matrix,
    ax_o2,
    ax_score
]:
    ax.set_ylim(
        -0.50,
        n - 0.50
    )


# ============================================================
# Draw cladogram
# ============================================================

def draw_clade(clade):

    if not clade.clades:
        return

    x = depths[clade]

    child_ys = [
        ypos[c]
        for c in clade.clades
    ]

    ax_tree.plot(
        [x, x],
        [
            min(child_ys),
            max(child_ys)
        ],
        color=TREE_COLOR,
        linewidth=1.55,
        solid_capstyle="round"
    )

    for child in clade.clades:

        cx = depths[child]
        cy = ypos[child]

        ax_tree.plot(
            [x, cx],
            [cy, cy],
            color=TREE_COLOR,
            linewidth=1.55,
            solid_capstyle="round"
        )

        draw_clade(child)


draw_clade(tree.root)


for clade in tree.get_nonterminals():

    if clade == tree.root:
        continue

    ax_tree.scatter(
        [depths[clade]],
        [ypos[clade]],
        s=15,
        marker="o",
        facecolor=TREE_COLOR,
        edgecolor="none",
        zorder=5
    )


ax_tree.set_xlim(
    -0.08,
    max_depth + 0.12
)


# ============================================================
# Species names
# ============================================================

for i, row in df.iterrows():

    y = n - 1 - i
    species = row["species"]

    ax_species.text(
        0.98,
        y,
        DISPLAY_NAME[species],

        transform=ax_species.get_yaxis_transform(),

        ha="right",
        va="center",

        fontsize=11.2,
        fontstyle="italic",

        color=TEXT
    )


# ============================================================
# MATRIX
#
# TILE controls BOTH square size and horizontal gap.
#
# Centers are one unit apart.
#
# TILE = 0.84  --> gap = 0.16
# TILE = 0.88  --> gap = 0.12
# TILE = 0.92  --> gap = 0.08
#
# ============================================================

NFEATURE = len(FEATURES)

ax_matrix.set_xlim(
    -0.5,
    NFEATURE - 0.5
)

ax_matrix.set_ylim(
    -0.5,
    n - 0.5
)

ax_matrix.set_aspect(
    "equal",
    adjustable="box"
)


# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# MAIN PARAMETER TO ADJUST
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
TILE = 0.84
# <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<


for i, row in df.iterrows():

    y = n - 1 - i

    for j, (column, _, _) in enumerate(FEATURES):

        rect = Rectangle(
            (
                j - TILE / 2,
                y - TILE / 2
            ),

            TILE,
            TILE,

            facecolor=tile_color(
                row[column]
            ),

            edgecolor="white",

            linewidth=1.6
        )

        ax_matrix.add_patch(rect)


# ============================================================
# Matrix headers
# ============================================================

ax_h_matrix.set_xlim(
    -0.5,
    NFEATURE - 0.5
)

ax_h_matrix.set_ylim(
    0,
    1
)


HEADER_SIZE = 900


for j, (_, letter, label) in enumerate(FEATURES):

    ax_h_matrix.scatter(
        [j],
        [0.70],

        s=HEADER_SIZE,

        marker="o",

        facecolor=HEADER_COLORS[letter],

        edgecolor="white",

        linewidth=1.5,

        zorder=10
    )

    ax_h_matrix.text(
        j,
        0.70,

        letter,

        ha="center",
        va="center",

        fontsize=14,

        fontweight="bold",

        color="white",

        zorder=11
    )

    ax_h_matrix.text(
        j,
        0.20,

        label,

        ha="center",
        va="center",

        fontsize=8.3,

        linespacing=0.90,

        color=TEXT
    )


# ============================================================
# Reported O2 header
# ============================================================

ax_h_o2.set_xlim(
    0,
    1
)

ax_h_o2.set_ylim(
    0,
    1
)

ax_h_o2.text(
    0.50,
    0.50,

    "Reported O₂\ngrowth",

    ha="center",
    va="center",

    fontsize=9.3,

    fontweight="bold",

    color=TEXT
)


# ============================================================
# O2 values
# ============================================================

ax_o2.set_xlim(
    0,
    1
)

for i, row in df.iterrows():

    y = n - 1 - i
    species = row["species"]

    ax_o2.text(
        0.50,
        y,

        O2_LABEL[species],

        ha="center",
        va="center",

        fontsize=9.2,

        color=MUTED
    )


# ============================================================
# Score header
# ============================================================

ax_h_score.set_xlim(
    0,
    1
)

ax_h_score.set_ylim(
    0,
    1
)


ax_h_score.scatter(
    [0.50],
    [0.70],

    s=HEADER_SIZE,

    marker="o",

    facecolor="#333333",

    edgecolor="white",

    linewidth=1.5,

    zorder=10
)


ax_h_score.text(
    0.50,
    0.70,

    "Σ",

    ha="center",
    va="center",

    fontsize=14,

    fontweight="bold",

    color="white",

    zorder=11
)


ax_h_score.text(
    0.50,
    0.20,

    "O₂-sensitive\nscore",

    ha="center",
    va="center",

    fontsize=8.3,

    linespacing=0.90,

    color=TEXT
)


# ============================================================
# Scores
# ============================================================

ax_score.set_xlim(
    0,
    1
)


reference_taxa = {
    "B. melaninogenicus",
    "C. jejuni",
    "E. coli"
}


for i, row in df.iterrows():

    y = n - 1 - i

    species = row["species"]

    score = float(
        row["O2_sensitive_score"]
    )

    frac = float(
        row["O2_sensitive_score_fraction"]
    )


    pill = FancyBboxPatch(
        (
            0.22,
            y - 0.21
        ),

        0.56,
        0.42,

        boxstyle=(
            "round,pad=0.015,"
            "rounding_size=0.12"
        ),

        facecolor=score_cmap(frac),

        edgecolor="white",

        linewidth=1.1
    )

    ax_score.add_patch(pill)


    label = f"{score:.1f}"


    ax_score.text(
        0.50,
        y,

        label,

        ha="center",
        va="center",

        fontsize=9.5,

        fontweight="bold",

        color="white"
    )


# ============================================================
# Title
# ============================================================

fig.text(
    0.055,
    0.967,

    "Oxygen-sensitive metabolic architecture varies across gut bacteria",

    ha="left",
    va="top",

    fontsize=16.5,

    fontweight="bold",

    color=TEXT
)


fig.text(
    0.055,
    0.919,

    "Natural variation reveals selective loss of experimentally defined oxygen-sensitive liabilities",

    ha="left",
    va="top",

    fontsize=9.6,

    color=MUTED
)


# ============================================================
# Legend
# ============================================================

legend_handles = [

    Patch(
        facecolor=HIGH,
        edgecolor="white",
        label="High vulnerability"
    ),

    Patch(
        facecolor=INTERMEDIATE,
        edgecolor="white",
        label="Intermediate / mixed"
    ),

    Patch(
        facecolor=LOW,
        edgecolor="white",
        label="Low vulnerability"
    ),

    Patch(
        facecolor=NA_COLOR,
        edgecolor="white",
        label="Not evaluable"
    )
]


fig.legend(
    handles=legend_handles,

    loc="lower center",

    bbox_to_anchor=(
        0.50,
        0.058
    ),

    ncol=4,

    frameon=False,

    fontsize=8.8,

    handlelength=1.35,
    handleheight=1.10,

    columnspacing=1.9
)


# ============================================================
# Footnote
# ============================================================

fig.text(
    0.055,
    0.016,

    "Tree: maximum-likelihood phylogeny from 309 single-copy orthologs; cladogram shown for clarity; "
    "all resolved internal branches = 100/100 SH-aLRT/UFBoot. "
    "† Upper B. vulgatus growth boundary is medium/reductant dependent. "
    "‡ P. melaninogenica grows at 5% O₂ but not 8% O₂. "
    "* Reference-taxon scores are comparative rather than quantitatively calibrated.",

    ha="left",
    va="bottom",

    fontsize=6.7,

    color=MUTED
)


# ============================================================
# Final spacing
# ============================================================

fig.subplots_adjust(
    left=0.055,
    right=0.975,

    top=0.84,
    bottom=0.145
)


# ============================================================
# Save
# ============================================================

fig.savefig(
    OUT_PDF,
    bbox_inches="tight",
    facecolor="white"
)

fig.savefig(
    OUT_SVG,
    bbox_inches="tight",
    facecolor="white"
)

fig.savefig(
    OUT_PNG,
    dpi=600,
    bbox_inches="tight",
    facecolor="white"
)


print()
print("================================================")
print("FINAL GRANT PHYLOGENY MATRIX COMPLETE")
print("================================================")
print("Font:", FONT)
print("Tile size:", TILE)
print("Approximate horizontal gap:", 1.0 - TILE)
print("PDF:", OUT_PDF)
print("SVG:", OUT_SVG)
print("PNG:", OUT_PNG)

