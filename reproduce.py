#!/usr/bin/env python3
"""Rebuild the original analysis, then reproduce manuscript Figure 7A."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
from Bio import Phylo

from scripts.render_panel import render

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
ORIG = ROOT / "build" / "original"
PAPER = ROOT / "build" / "manuscript"
MODULES = ["Ferredoxin", "PFOR", "PFL", "No_PDH", "Oxe",
           "O2_sensitive_hydrogenase", "CarB_C180_Cys"]


def run_script(name, *args):
    subprocess.run([sys.executable, str(ROOT / "scripts" / name), *args], check=True)


def tile(v):
    """Use the classification in the original plotting script."""
    if pd.isna(v):
        return "Unavailable"
    if v >= 0.95:
        return "High"
    return "Low" if v <= 0.05 else "Intermediate"


def build_panel():
    features = pd.read_table(DATA / "O2_sensitivity_heatmap.tsv", index_col="species")
    species = pd.read_table(DATA / "manuscript_species.tsv", index_col="species")
    tree = Phylo.read(ORIG / "O2_9taxa_309SCO.rooted.nwk", "newick")
    order = (ORIG / "final_phylogeny_species_order.txt").read_text().splitlines()
    if (len(set(order)) != 9 or set(order) != set(features.index)
            or set(order) != set(species.index) or len(features) != 9 or len(species) != 9):
        raise ValueError("The tree and both source tables must describe the same nine species.")
    species, features = species.loc[order], features.loc[order]
    if list(species.tree_tip) != [t.name for t in tree.get_terminals()]:
        raise ValueError("Tree tips and species identifiers disagree.")
    names = dict(zip(species.tree_tip, species.display_name))

    def topology(node):
        if node.is_terminal():
            return names[node.name]
        return tuple(topology(child) for child in node.clades)

    # Check the stored composite against the numeric feature columns, before
    # converting to discrete colors. Missing feature entries are left missing.
    matrix = features[MODULES]
    count = matrix.count(axis=1)
    totals = matrix.sum(axis=1, min_count=1)
    np.testing.assert_array_equal(count, features.features_evaluable)
    np.testing.assert_allclose(totals, features.O2_sensitive_score, atol=1e-12, rtol=0)
    np.testing.assert_allclose(totals / count, features.O2_sensitive_score_fraction,
                               atol=1e-12, rtol=0)
    pairs = pd.read_table(PAPER / "O2_architecture_statistics_input.tsv", index_col="species")
    pd.testing.assert_series_equal(
        species.reported_o2_percent.dropna().sort_index(),
        pairs.O2_max_percent.sort_index(), check_names=False)
    np.testing.assert_allclose(pairs.O2_sensitive_score, totals.loc[pairs.index])
    stat = pd.read_table(PAPER / "O2_architecture_statistics.tsv",
                         index_col="predictor").loc["O2_sensitive_score"]
    result = {"n": int(stat.n_taxa), "rho": float(stat.rho),
              "two_sided_p": float(stat.exact_permutation_P)}
    rows = {}
    for key, record in species.iterrows():
        o2 = record.reported_o2_percent
        rows[record.display_name] = ([tile(x) for x in matrix.loc[key]],
                                     None if pd.isna(o2) else float(o2),
                                     float(totals[key]))
    svg = PAPER / "Fig7A.svg"
    svg.write_bytes(render(rows, result, topology(tree.root)).encode("utf-8"))
    return svg


def export(svg):
    binary = shutil.which("inkscape")
    mac = Path("/Applications/Inkscape.app/Contents/MacOS/inkscape")
    if not binary and mac.is_file():
        binary = str(mac)
    if not binary:
        raise SystemExit("The SVG and statistics are complete. Inkscape is required for --export.")
    for ext in (".pdf", ".png"):
        cmd = [binary, str(svg), "--export-filename=" + str(svg.with_suffix(ext))]
        if ext == ".png":
            cmd.append("--export-dpi=600")
        subprocess.run(cmd, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", action="store_true",
                        help="Also use Inkscape to export the manuscript PDF and 600 dpi PNG")
    args = parser.parse_args()
    run_script("35_plot_FINAL_grant_phylogeny_matrix.py")
    run_script("36_test_O2_architecture_score.py")
    run_script("36_test_O2_architecture_score.py", "--manuscript")
    svg = build_panel()
    if args.export:
        export(svg)
    print("\nManuscript panel saved at", svg)
    print("Original and manuscript analyses are in separate build directories.")


if __name__ == "__main__":
    main()
