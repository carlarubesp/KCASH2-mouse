"""Generate a small *synthetic* dataset with the same format as the original
input files, so the pipeline can be run end to end without the private data.

The numbers are simulated (negative binomial counts with planted effects);
they are NOT the lab data and must not be interpreted biologically.

Usage (from the repository root):
    pip install numpy pandas openpyxl
    python example_data/make_example_data.py
    cp example_data/*.xlsx data/
"""

from pathlib import Path

import numpy as np
import pandas as pd

SEED = 42
N_BACKGROUND = 3000  # synthetic filler genes
OUT_DIR = Path(__file__).resolve().parent

rng = np.random.default_rng(SEED)

# Real mouse gene symbols, so that the Hedgehog heatmap (script 04) and the
# GO/KEGG enrichment (script 05) have something meaningful to map.
HEDGEHOG = ["Gli1", "Gli2", "Gli3", "Ptch1", "Ptch2", "Smo", "Shh", "Ihh",
            "Dhh", "Hhip", "Sufu", "Kctd21"]
PROLIFERATION = ["Mki67", "Top2a", "Ccnb1", "Ccnb2", "Cdk1", "Ccna2", "Bub1",
                 "Aurka", "Aurkb", "Plk1", "Mcm2", "Mcm3", "Mcm5", "Mcm6",
                 "Pcna", "Cdc20", "Ccne1", "E2f1", "Foxm1", "Kif11", "Kif20a",
                 "Cenpf", "Tpx2", "Birc5", "Rrm2"]
WNT_TUMOR = ["Axin2", "Lgr5", "Myc", "Ccnd1", "Sox9", "Ascl2", "Tcf7",
             "Lef1", "Mmp7", "Cd44", "Ephb2", "Wnt5a"]
INFLAMMATION = ["Il1b", "Il6", "Tnf", "Cxcl1", "Cxcl2", "Cxcl5", "S100a8",
                "S100a9", "Lcn2", "Reg3b", "Reg3g", "Saa3", "Mmp3", "Timp1",
                "Ptgs2", "Nos2"]
DIFFERENTIATION = ["Car1", "Car4", "Aqp8", "Slc26a3", "Muc2", "Krt20",
                   "Clca1", "Fabp2", "Cdx2", "Guca2a", "Guca2b", "Mep1a",
                   "Ces2a", "Cyp2c55", "Hmgcs2", "Retnlb"]
HOUSEKEEPING = ["Actb", "Gapdh", "Hprt", "Tbp", "B2m", "Ppia", "Rplp0",
                "Ywhaz", "Pgk1", "Tubb5"]

UP_IN_TUMOR = PROLIFERATION + WNT_TUMOR + INFLAMMATION
DOWN_IN_TUMOR = DIFFERENTIATION
# The only planted genotype effect is the knockout itself (Kctd21 = KCASH2
# strongly down in KO). No other KO effect is simulated.

real_genes = HEDGEHOG + UP_IN_TUMOR + DOWN_IN_TUMOR + HOUSEKEEPING
genes = real_genes + [f"Synth{i:05d}" for i in range(1, N_BACKGROUND + 1)]

# ---------------------------------------------------------------------------
# Sample design: 28 samples (IonCode_0101 .. IonCode_0128)
#   8 KO animals with tumor + normal, 5 WT animals with tumor + normal,
#   plus 1 unpaired T_WT and 1 unpaired N_KO.
#   IonCode_0103 and IonCode_0105 are simulated with low depth (the
#   pipeline removes them as outliers), which breaks two pairs and leaves
#   11 complete pairs (6 KO + 5 WT), as in the original study.
# ---------------------------------------------------------------------------
design = []
animal = 1
for genotype, n_pairs in (("KO", 8), ("WT", 5)):
    for _ in range(n_pairs):
        design.append((f"T_{genotype}", f"M{animal:02d}"))
        design.append((f"N_{genotype}", f"M{animal:02d}"))
        animal += 1
design.append(("T_WT", f"M{animal:02d}")); animal += 1
design.append(("N_KO", f"M{animal:02d}"))

samples = [f"IonCode_{101 + i:04d}" for i in range(len(design))]
metadata = pd.DataFrame({
    "sample": samples,
    "type": [t for t, _ in design],
    "Pairs": [a for _, a in design],
})

# IonCode_0103 and IonCode_0105 are the KO tumours of animals M02 and M03.
low_depth = {"IonCode_0103", "IonCode_0105"}

# ---------------------------------------------------------------------------
# Expression model
# ---------------------------------------------------------------------------
base_mean = np.exp(rng.normal(5.0, 1.8, size=len(genes)))  # wide dynamic range
base_mean[: len(real_genes)] = np.exp(rng.normal(6.5, 1.0, size=len(real_genes)))
for g in HOUSEKEEPING:
    base_mean[genes.index(g)] *= 20

animal_effect = {a: rng.normal(0, 0.25, size=len(genes))
                 for a in metadata["Pairs"].unique()}
dispersion = 0.08

counts = {}
for _, row in metadata.iterrows():
    tissue, genotype = row["type"].split("_")
    log_fc = animal_effect[row["Pairs"]].copy()
    if tissue == "T":
        for g in UP_IN_TUMOR:
            log_fc[genes.index(g)] += rng.normal(2.0, 0.4)
        for g in DOWN_IN_TUMOR:
            log_fc[genes.index(g)] -= rng.normal(2.0, 0.4)
    if genotype == "KO":
        log_fc[genes.index("Kctd21")] -= 3.0
    depth = 0.25 if row["sample"] in low_depth else rng.uniform(0.8, 1.2)
    mu = base_mean * np.exp(log_fc) * depth
    # Negative binomial via gamma-Poisson mixture
    lam = rng.gamma(shape=1 / dispersion, scale=mu * dispersion)
    counts[row["sample"]] = rng.poisson(lam)

counts_df = pd.DataFrame(counts, index=genes)
counts_df.index.name = "gene"
counts_df = counts_df.reset_index()

counts_df.to_excel(OUT_DIR / "raw_counts_mouse.xlsx", index=False)
metadata.to_excel(OUT_DIR / "metadata_mouse.xlsx", index=False)
print(f"Wrote {counts_df.shape[0]} genes x {len(samples)} samples to {OUT_DIR}")
