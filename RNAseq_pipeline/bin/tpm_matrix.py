#!/usr/bin/env python3
"""
Build a transcript-level TPM matrix from kallisto quantification output.
Output: results/03b_tpm_matrix/tpm_matrix.tsv
"""

import sys, os
import pandas as pd

if len(sys.argv) < 4:
    print("Usage: python3 tpm_matrix.py <quant_dir> <out_dir> <meta_xlsx>")
    sys.exit(1)

QUANT_DIR = sys.argv[1]
OUT_DIR   = sys.argv[2]
META_PATH = sys.argv[3]

meta = pd.read_csv(META_PATH)
meta['corrected_sample'] = meta['corrected_sample'].str.replace('?', '', regex=False)
SAMPLES = dict(zip(meta['Sample_Name'], meta['corrected_sample']))

os.makedirs(OUT_DIR, exist_ok=True)

frames = []
for fastq_id, sample_name in SAMPLES.items():
    path = os.path.join(QUANT_DIR, fastq_id, "abundance.tsv")
    if not os.path.exists(path):
        print(f"Warning: Skipping {fastq_id} because abundance.tsv is missing!")
        continue
    df = pd.read_csv(path, sep="\t", usecols=["target_id", "tpm"])
    df = df.rename(columns={"tpm": sample_name})
    frames.append(df.set_index("target_id"))

tpm_matrix = pd.concat(frames, axis=1)

n_tx, n_samples = tpm_matrix.shape
print(f"TPM matrix shape: {n_tx} transcripts × {n_samples} samples")

out_path = os.path.join(OUT_DIR, "tpm_matrix.tsv")
tpm_matrix.to_csv(out_path, sep="\t")
print(f"Saved: {out_path}")
