#!/usr/bin/env python3

from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# Portable paths. The original analysis remains the default.
import argparse
parser = argparse.ArgumentParser(description="Run the Figure 7A statistical tests.")
parser.add_argument("--manuscript", action="store_true",
                    help="Use the oxygen values displayed in the manuscript.")
args = parser.parse_args()
PROJECT = Path(__file__).resolve().parents[1]
ROOT = PROJECT / "build" / ("manuscript" if args.manuscript else "original")
ROOT.mkdir(parents=True, exist_ok=True)

INFILE = PROJECT / "data" / "O2_sensitivity_heatmap.tsv"

OUT_STATS = ROOT / "O2_architecture_statistics.tsv"
OUT_DATA = ROOT / "O2_architecture_statistics_input.tsv"

df = pd.read_csv(INFILE, sep="\t")
df["species"] = df["species"].astype(str).str.strip()


# ============================================================
# Maximum/upper reported O2 concentration supporting growth
#
# Values are percent O2.
#
# We use the upper end of a reported growth range because the
# biological question is aerotolerance / growth boundary.
#
# n.d. species are deliberately excluded.
# ============================================================

O2_MAX_PERCENT = {
    "B. thetaiotaomicron": 0.14,
    "B. fragilis": 0.10,
    "B. vulgatus": 0.70,
    "B. ovatus": 0.14,

    # No defensible quantitative values yet:
    # "B. eggerthii": NA
    # "B. cellulosilyticus": NA

    # historical name in our feature table
    "B. melaninogenicus": 5.0,

    "C. jejuni": 10.0,
    "E. coli": 21.0,
}


# The manuscript uses 0.14 instead of 0.10 for B. fragilis.
# Read this version independently and leave the defaults above intact.
if args.manuscript:
    values = pd.read_csv(PROJECT / "data" / "manuscript_species.tsv", sep="\t")
    O2_MAX_PERCENT = (values.dropna(subset=["reported_o2_percent"])
                      .set_index("species")["reported_o2_percent"].to_dict())


# ============================================================
# Features
#
# All are encoded in the same direction:
# 1 = oxygen-sensitive architecture
# 0 = oxygen-compatible architecture
# ============================================================

FEATURES = {
    "Ferredoxin": "Ferredoxin",
    "PFOR": "PFOR",
    "PFL": "PFL",
    "No_PDH": "No_PDH",
    "Oxe": "Oxe",
    "O2_sensitive_hydrogenase": "O2_sensitive_hydrogenase",
    "CarB_C180_Cys": "CarB_C180_Cys",
}


# ============================================================
# Build statistical dataset
# ============================================================

data = df[
    df["species"].isin(O2_MAX_PERCENT)
].copy()

data["O2_max_percent"] = (
    data["species"]
    .map(O2_MAX_PERCENT)
)

data["log10_O2_max_percent"] = np.log10(
    data["O2_max_percent"]
)

data.to_csv(
    OUT_DATA,
    sep="\t",
    index=False
)


# ============================================================
# Exact permutation Spearman
#
# For n <= 8 this is computationally trivial.
# Ties are handled by enumerating unique permutations.
# ============================================================

def exact_permutation_spearman(x, y):

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    ok = (
        np.isfinite(x)
        &
        np.isfinite(y)
    )

    x = x[ok]
    y = y[ok]

    if len(x) < 4:
        return np.nan, np.nan, len(x), 0

    if len(np.unique(x)) < 2:
        return np.nan, np.nan, len(x), 0

    obs = spearmanr(
        x,
        y
    ).statistic

    # unique permutations matter when feature values have ties
    perms = set(
        itertools.permutations(
            x.tolist()
        )
    )

    null = []

    for p in perms:

        r = spearmanr(
            np.asarray(p, dtype=float),
            y
        ).statistic

        if np.isfinite(r):
            null.append(r)

    null = np.asarray(null)

    # two-sided exact P
    pvalue = np.mean(
        np.abs(null)
        >=
        abs(obs) - 1e-12
    )

    return (
        obs,
        pvalue,
        len(x),
        len(null)
    )


# ============================================================
# Primary test: summed score
# ============================================================

results = []

rho, p, n, nperm = exact_permutation_spearman(
    data["O2_sensitive_score"],
    data["log10_O2_max_percent"]
)

results.append({
    "predictor": "O2_sensitive_score",
    "rho": rho,
    "exact_permutation_P": p,
    "n_taxa": n,
    "unique_permutations": nperm,
    "test_family": "primary_composite",
})


# ============================================================
# Individual features
# ============================================================

feature_results = []

for label, column in FEATURES.items():

    sub = data[
        [column, "log10_O2_max_percent"]
    ].dropna()

    if sub[column].nunique() < 2:

        feature_results.append({
            "predictor": label,
            "rho": np.nan,
            "exact_permutation_P": np.nan,
            "n_taxa": len(sub),
            "unique_permutations": 0,
            "test_family": "individual_feature",
        })

        continue

    rho, p, n, nperm = exact_permutation_spearman(
        sub[column],
        sub["log10_O2_max_percent"]
    )

    feature_results.append({
        "predictor": label,
        "rho": rho,
        "exact_permutation_P": p,
        "n_taxa": n,
        "unique_permutations": nperm,
        "test_family": "individual_feature",
    })


feature_df = pd.DataFrame(feature_results)


# ============================================================
# Benjamini-Hochberg correction for individual-module tests
# ============================================================

valid = feature_df[
    feature_df["exact_permutation_P"].notna()
].copy()

valid = valid.sort_values(
    "exact_permutation_P"
).reset_index()

m = len(valid)

if m > 0:

    raw_q = []

    for rank, row in valid.iterrows():

        rank1 = rank + 1

        q = (
            row["exact_permutation_P"]
            * m
            / rank1
        )

        raw_q.append(q)

    # enforce monotonicity from largest rank backwards
    qvals = np.asarray(raw_q, dtype=float)

    for i in range(
        len(qvals) - 2,
        -1,
        -1
    ):
        qvals[i] = min(
            qvals[i],
            qvals[i + 1]
        )

    qvals = np.minimum(
        qvals,
        1.0
    )

    valid["BH_FDR_q"] = qvals

    q_map = dict(
        zip(
            valid["predictor"],
            valid["BH_FDR_q"]
        )
    )

else:
    q_map = {}


feature_df["BH_FDR_q"] = (
    feature_df["predictor"]
    .map(q_map)
)


# ============================================================
# Leave-one-taxon-out sensitivity for summed score
# ============================================================

loo = []

for species in data["species"]:

    sub = data[
        data["species"] != species
    ]

    rho = spearmanr(
        sub["O2_sensitive_score"],
        sub["log10_O2_max_percent"]
    ).statistic

    loo.append({
        "excluded_species": species,
        "rho": rho
    })

loo_df = pd.DataFrame(loo)
loo_df.to_csv(ROOT / "leave_one_out.tsv", sep="\t", index=False)


# ============================================================
# Combine and save
# ============================================================

primary_df = pd.DataFrame(results)

primary_df["BH_FDR_q"] = np.nan

all_results = pd.concat(
    [
        primary_df,
        feature_df
    ],
    ignore_index=True
)

all_results.to_csv(
    OUT_STATS,
    sep="\t",
    index=False
)


# ============================================================
# Print
# ============================================================

print()
print("==========================================")
print("O2 ARCHITECTURE STATISTICS")
print("==========================================")

print()
print("Input taxa:")
print(
    data[
        [
            "species",
            "O2_max_percent",
            "O2_sensitive_score"
        ]
    ].to_string(index=False)
)

print()
print("PRIMARY COMPOSITE TEST:")
print(
    primary_df.to_string(index=False)
)

print()
print("INDIVIDUAL FEATURES:")
print(
    feature_df[
        [
            "predictor",
            "rho",
            "exact_permutation_P",
            "BH_FDR_q",
            "n_taxa"
        ]
    ]
    .sort_values(
        "exact_permutation_P",
        na_position="last"
    )
    .to_string(index=False)
)

print()
print("LEAVE-ONE-TAXON-OUT SCORE CORRELATION:")
print(
    loo_df.to_string(index=False)
)

print()
print(
    "LOO rho range:",
    loo_df["rho"].min(),
    "to",
    loo_df["rho"].max()
)

print()
print("Saved:")
print(" input:", OUT_DATA)
print(" stats:", OUT_STATS)

