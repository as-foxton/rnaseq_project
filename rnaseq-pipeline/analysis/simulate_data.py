#!/usr/bin/env python3
"""
Generate realistic simulated RNA-seq count data for pipeline testing.
Uses negative binomial distribution (the true distribution of RNA-seq counts).
"""
import numpy as np
import pandas as pd
import os

np.random.seed(42)

N_GENES   = 2000
N_CONTROL = 3
N_TREATED = 3
N_DE      = 200       # genes that are truly differentially expressed
LFC_TRUE  = 2.0       # true log2 fold change for DE genes

genes   = [f"GENE_{i:05d}" for i in range(N_GENES)]
samples = (
    [f"control_{i+1}" for i in range(N_CONTROL)] +
    [f"treated_{i+1}" for i in range(N_TREATED)]
)

# Base mean expression (log-normal, typical RNA-seq range)
base_means = np.random.lognormal(mean=4.5, sigma=1.8, size=N_GENES).clip(5, 5000)

# Dispersion (higher for lowly expressed genes, as in real data)
dispersions = 0.1 + 2.0 / np.sqrt(base_means)

counts = np.zeros((N_GENES, N_CONTROL + N_TREATED), dtype=int)

for g in range(N_GENES):
    mu_ctrl = base_means[g]
    # Control samples
    for s in range(N_CONTROL):
        p   = 1 / (1 + dispersions[g] * mu_ctrl)
        n   = 1 / dispersions[g]
        counts[g, s] = np.random.negative_binomial(n, p)

    # Treated samples — DE genes get a fold change
    if g < N_DE:
        direction = 1 if g < N_DE // 2 else -1
        mu_trt = mu_ctrl * (2 ** (direction * LFC_TRUE))
    else:
        mu_trt = mu_ctrl

    for s in range(N_TREATED):
        p   = 1 / (1 + dispersions[g] * mu_trt)
        n   = 1 / dispersions[g]
        counts[g, N_CONTROL + s] = np.random.negative_binomial(n, p)

# Build featureCounts-style DataFrame (includes meta columns)
df = pd.DataFrame(counts, index=genes, columns=samples)
df.index.name = "Geneid"
# Add featureCounts metadata columns
df.insert(0, "Chr",    "chr1")
df.insert(1, "Start",  np.random.randint(1000, 1_000_000, size=N_GENES))
df.insert(2, "End",    df["Start"] + np.random.randint(500, 5000, size=N_GENES))
df.insert(3, "Strand", "+")
df.insert(4, "Length", df["End"] - df["Start"])

os.makedirs("data/raw", exist_ok=True)
df.to_csv("data/raw/counts.txt", sep="\t")
print(f"Saved simulated counts: {N_GENES} genes × {N_CONTROL + N_TREATED} samples")
print(f"  True DE genes: {N_DE} ({N_DE//2} up, {N_DE//2} down)")
print(f"  File: data/raw/counts.txt")
