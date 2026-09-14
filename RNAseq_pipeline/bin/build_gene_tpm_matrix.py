"""
Aggregate results/merged_tpm_matrix_all.tsv (transcript-level TPM) up to
protein-coding gene-level TPM.

TPM is additive across transcripts of the same gene within a sample (that's
the point of the "T" in TPM -- values in a sample sum to 1e6 regardless of
how you group them), so gene-level TPM = sum of its transcripts' TPM.

tx2gene.csv (from deseq2.R) maps real Ensembl transcripts unversioned
(e.g. "ENST00000000233") but the TPM matrix's target_id is versioned
(e.g. "ENST00000000233.10"), so those are matched after stripping the
version suffix. RSV ORF / GFP custom transcripts are their own gene 1:1
(tx_id == gene_id == gene_name already) and are matched by exact id only
-- never version-stripped -- so a real ORF name like "RA_L.21" can't be
mistaken for a versioned id and collide with "RA_L.23". Each ends up
summed with only itself, so its value is unchanged from the transcript
level, as expected for an already-gene-level id.

NOTE on a bug found in bin/deseq2.R's tx2gene.csv while building this:
its "add custom transcripts" step does setdiff(kallisto_target_id, tx_id)
to find RSV ORFs/GFP missing from the GTF, but kallisto's target_id is
*versioned* ("ENST00000463733.5") while the GTF-derived tx_id is not
("ENST00000463733") -- so setdiff misclassifies ~328,868 real human
transcripts as "custom" and adds bogus self-mapped rows
(tx_id=gene_id=gene_name="ENST00000463733.5") alongside the correct
GTF-derived row for the same transcript. Those bogus rows are filtered
out below (self-mapped AND matching the versioned-Ensembl pattern) --
genuine custom transcripts are self-mapped too but never match that
pattern, so they're unaffected. This doesn't appear to corrupt DESeq2's
own gene-level counts (tximport's ignoreTxVersion=TRUE seems to resolve
it internally there), but is worth fixing at the source in deseq2.R.

Run: docker compose run --rm rsv python3 bin/build_gene_tpm_matrix.py
"""

import re
import pandas as pd

TPM_MATRIX = "results/merged_tpm_matrix_all.tsv"
TX2GENE = "results/Project_2027/05_deseq2/tx2gene.csv"
OUT_FILE = "results/merged_gene_tpm_matrix.tsv"

ENST_VERSIONED = re.compile(r"^(ENST\d+)\.\d+$")

print(f"Loading {TX2GENE}...")
tx2gene = pd.read_csv(TX2GENE)
tx2gene = tx2gene[tx2gene["gene_biotype"] == "protein_coding"]

bogus = tx2gene["tx_id"].str.match(ENST_VERSIONED) & (tx2gene["tx_id"] == tx2gene["gene_id"])
print(f"  Dropping {bogus.sum()} bogus versioned-self-mapped rows from deseq2.R's tx2gene bug")
tx2gene = tx2gene[~bogus]

tx_to_gene = dict(zip(tx2gene["tx_id"], tx2gene["gene_id"]))
gene_to_name = dict(zip(tx2gene["gene_id"], tx2gene["gene_name"]))
print(f"  {len(tx_to_gene)} protein-coding transcripts -> {len(set(tx_to_gene.values()))} genes")

print(f"Loading {TPM_MATRIX}...")
tpm = pd.read_csv(TPM_MATRIX, sep="\t")

print("Mapping transcripts to genes (exact match, then de-versioned Ensembl fallback)...")


def map_gene(target_id):
    gene = tx_to_gene.get(target_id)
    if gene is not None:
        return gene
    m = ENST_VERSIONED.match(target_id)
    if m:
        return tx_to_gene.get(m.group(1))
    return None


tpm["gene_id"] = tpm["target_id"].map(map_gene)

n_total = len(tpm)
n_mapped = tpm["gene_id"].notna().sum()
print(f"  {n_mapped}/{n_total} transcripts mapped to a protein-coding gene "
      f"({n_total - n_mapped} dropped: non-coding or not in the reference)")

gene_tpm = tpm.dropna(subset=["gene_id"]).drop(columns=["target_id"]).groupby("gene_id").sum()
gene_tpm.insert(0, "gene_name", gene_tpm.index.map(gene_to_name))

print(f"Gene-level TPM matrix shape: {gene_tpm.shape}")

# Sanity check: RSV ORFs / GFP are 1:1 with their transcript, so their gene-level
# value must be byte-identical to the transcript-level value already in `tpm`.
custom_ids = [t for t in ["GFP_pMH", "RA_L.1"] if t in tx_to_gene and t in gene_tpm.index]
for cid in custom_ids:
    orig = tpm.loc[tpm["target_id"] == cid].drop(columns=["target_id", "gene_id"]).iloc[0]
    agg = gene_tpm.loc[cid].drop("gene_name")
    assert (orig.values == agg.values).all(), f"{cid} changed during aggregation!"
print(f"  Verified unchanged for custom transcripts: {custom_ids}")

gene_tpm.to_csv(OUT_FILE, sep="\t")
print(f"Saved: {OUT_FILE}")
