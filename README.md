# Figure 7A | Predicted metabolic vulnerability and reported oxygen concentrations

This repository reproduces the nine-species figure and the exact Spearman test for the seven species with reported oxygen values. It retains the earlier analysis so readers can trace the one input that changed between versions.

![Manuscript Figure 7A, including the nine-species cladogram, seven feature columns, scores and correlation](reference/manuscript/Fig7A.png)

## Reproduce the analysis

Use Python 3.12. From this directory, run the following in a fresh environment. These commands use the macOS and Linux convention for activating a virtual environment.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
python -m unittest -v
```

The manuscript panel is written to `build/manuscript/Fig7A.svg`. Each run also produces input, statistics and leave-one-species-out tables in `build/manuscript/` and `build/original/`. The earlier figure layout is written to `build/original/`. The tests compare the output with the archived tree, species order, statistical tables and manuscript SVG.

For a manuscript PDF and 600 dpi PNG, install [Inkscape](https://inkscape.org/) and use `python reproduce.py --export`. This option was tested with Inkscape 1.4. The SVG requests Arial. System fonts and renderer versions may affect the PDF and PNG.

## Which result corresponds to Figure 7A?

| Version | *B. fragilis* O₂ input | Species | Spearman’s ρ | Two-sided exact *P* |
| --- | ---: | ---: | ---: | ---: |
| Manuscript Figure 7A | 0.14% | 7 | −0.860151 | 57/2,520 = 0.022619 |
| Original analysis | 0.10% | 7 | −0.836364 | 59/2,520 = 0.023413 |

The original analysis assigns 0.10% to *B. fragilis*. The manuscript panel shows 0.14%, matching the upper end of the 0.10–0.14% interval reported for *B. fragilis*, *B. thetaiotaomicron* and *B. ovatus* by [García-Bayona et al. (2020), Fig. 1A](https://doi.org/10.1073/pnas.2009556117). This value represents a reported condition supporting growth. It does not establish the maximum oxygen concentration tolerated by the species. All nine composite scores and all other oxygen entries agree between versions.

## Inputs and analysis

- [O2_sensitivity_heatmap.tsv](data/O2_sensitivity_heatmap.tsv) contains the nine displayed rows of the original species-level table. Scores are supplied in the source and verified as the sum of the available numeric columns. The displayed score is the sum before any division by the number of evaluable features. The missing CarB entry for *C. jejuni* remains blank.
- [manuscript_species.tsv](data/manuscript_species.tsv) maps source labels, tree tips and manuscript names. The last column contains percentages as displayed in Figure 7A. Blank values exclude *B. eggerthii* and *B. cellulosilyticus* from the correlation. The historical metadata column in the heatmap table is retained for provenance and is unused in the test.
- [O2_9taxa_309SCO.treefile](data/O2_9taxa_309SCO.treefile) is the supplied IQ-TREE tree. The plotting code roots and orders it, then displays the topology as a cladogram. Analysis starts with the supplied tree and species-level features. The genome annotation and tree inference pipelines are outside this repository.
- Heatmap colors encode high (≥0.95), low (≤0.05), intermediate (between the cutoffs) and unavailable values. The column labeled PDH in the manuscript uses the original `No_PDH` variable. Higher values denote absence of PDH.
- Script 36 calculates Spearman’s correlation with log₁₀-transformed reported oxygen percentages. Ranks are unchanged by this transformation. The test counts unique permutations of the scores whose absolute correlation is at least as large as observed. Two equal scores reduce 7! permutations to 2,520 unique arrangements. The tests independently verify the result using all 5,040 labeled permutations.
- The primary composite test is separate from the Benjamini–Hochberg correction across the six variable individual features. PFOR is constant in this subset. The unadjusted species-level correlation is exploratory. It does not account for shared ancestry or differences among study conditions.

## Source code and provenance

[Script 35](scripts/35_plot_FINAL_grant_phylogeny_matrix.py) and [script 36](scripts/36_test_O2_architecture_score.py) are portable copies of the archived plotting and statistical scripts. Changes replace cluster paths, use a noninteractive plotting backend, specify the archived Newick precision and save the leave-one-out results. Script 36 retains the original oxygen values by default. The added `--manuscript` option reads the manuscript percentages. Both analyses use the same statistical routines.

[reproduce.py](reproduce.py) runs both versions and cross-checks scores, tree tips and species. [render_panel.py](scripts/render_panel.py) reconstructs the manuscript layout from the calculated results and the rooted tree. It does not read the archived artwork. The original code generated the earlier layout.

The [reference directory](reference/) contains original comparison files and the archived manuscript artwork. [SHA256SUMS.txt](reference/original/SHA256SUMS.txt) records hashes of the 13 files in the original source archive, before portability edits and subsetting.
