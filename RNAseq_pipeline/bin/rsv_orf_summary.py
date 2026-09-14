"""
Summarize RSV ORF alignment: estimated read counts per ORF per sample.

Reads est_counts from kallisto abundance.tsv, produced by quantifying
against the merged index (human transcriptome + RSV ORFs + GFP, see
02b_kallisto_index.sh / 03_kallisto_quant.sh). These are kallisto's
EM-estimated counts, redistributed across the full combined index, so
reads ambiguous between human and viral targets are resolved using the
whole-transcriptome context.

Output matrix: rows = 14 samples, columns = 216 (215 RSV ORFs + GFP_pMH).

Run on host:
  conda run -n rsv-lung python3 scripts/06b_rsv_orf_summary.py

Outputs (results/06_rsv_orf_kallisto/):
  orf_counts_matrix.csv     -- estimated read counts per ORF per sample
  orf_mapping_rates.csv     -- per-sample total pseudoalignment rate (vs.
                                the full combined index) and viral-specific
                                (RSV ORF + GFP) mapped read counts/rates
  orf_detection_heatmap.pdf -- heatmap (log2 scale) + viral mapped-reads bar chart
"""

import sys, os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from plot_helpers import plot_count_heatmap
import re

# RSV genome gene order, 3' to 5' (NS1 first, L last). Sort order: Empty/
# pMH_empty/GFP_pMH (the non-viral empty-vector reporter and its
# negative-control samples) first, then ALL of RSV-A across the whole
# genome, then ALL of RSV-B across the whole genome -- not interleaved
# gene-by-gene (RA_N, RB_N, RA_P, RB_P, ...). Same convention as
# bin/merge_tpm.py's merged TPM matrix ordering. G/F aren't in the
# ORFeome panel actually sequenced in either batch but are kept here so
# a future batch that includes them sorts correctly too.
GENOME_ORDER = ["NS1", "NS2", "N", "P", "M", "SH", "G", "F", "M2-1", "M2-2", "L"]


def gene_family(orf_or_sample):
    """RSV gene family (e.g. 'L', 'M2-1', 'NS1') from an ORF id ('RA_L.11')
    or a corrected_sample name ('RB_L.11-expressed', 'RA_L.21_GFP+')."""
    if orf_or_sample.startswith(("Empty", "pMH_empty", "GFP_pMH")):
        return None
    m = re.match(r'^R[AB]_([A-Za-z0-9-]+?)\.', orf_or_sample)
    return m.group(1) if m else orf_or_sample


def subtype_rank(name):
    if name.startswith(("Empty", "pMH_empty", "GFP_pMH")):
        return -1
    if name.startswith("RA"):
        return 0
    if name.startswith("RB"):
        return 1
    return 2


def genome_order_key(name):
    fam = gene_family(name)
    fam_rank = GENOME_ORDER.index(fam) if fam in GENOME_ORDER else len(GENOME_ORDER)
    return (subtype_rank(name), fam_rank, name)


def is_expressed_sample(sample):
    """True for GFP+/expressed samples, in either batch's naming convention
    (Project 1939: '...-expressed'; Project 2027: '..._GFP+'). A naive
    'expressed' in sample check silently misses every Project 2027 sample,
    since their raw corrected_sample names say GFP+/GFP-, not expressed/
    control (only the merged TPM matrix goes through that renaming)."""
    return 'expressed' in sample or 'GFP+' in sample


def sample_orf_id(sample):
    """Exact ORF id embedded in a corrected_sample name, for both naming
    conventions used across the two batches:
      Project 1939: '<orf>-expressed' / '<orf>-control[N]'
      Project 2027: '<orf>_GFP+' / '<orf>_GFP-[_repN]', or already
                    renamed '<orf>_expressed' / '<orf>_control[_repN]'
    Returns None if neither pattern matches.
    """
    m = re.match(r'^(.+?)-(?:expressed|control)\d*$', sample)
    if m:
        return m.group(1)
    m = re.match(r'^(.+?)_(?:GFP[+-]|expressed|control)(?:_rep\d+)?$', sample)
    if m:
        return m.group(1)
    return None

if len(sys.argv) < 5:
    print("Usage: python3 rsv_orf_summary.py <quant_dir> <out_dir> <orf_csv> <meta_xlsx>")
    sys.exit(1)

QUANT     = sys.argv[1]
OUT_DIR   = sys.argv[2]
CSV_PATH  = sys.argv[3]
META_PATH = sys.argv[4]

os.makedirs(OUT_DIR, exist_ok=True)

meta = pd.read_csv(META_PATH)
meta['corrected_sample'] = meta['corrected_sample'].str.replace('?', '', regex=False)
SAMPLE_MAP = list(zip(meta['Sample_Name'], meta['corrected_sample']))

# ── load ORFs, ordered by RSV genome gene order (see GENOME_ORDER above) ──────
excel    = pd.read_csv(CSV_PATH)
orf_ids  = sorted(excel['ID'].tolist() + ['GFP_pMH'], key=genome_order_key)

# ── process each sample ───────────────────────────────────────────────────────
rows, mapping_rows = [], []

for fq_id, sample in SAMPLE_MAP:
    sample_dir = os.path.join(QUANT, fq_id)
    info_path  = os.path.join(sample_dir, 'run_info.json')
    ab_path    = os.path.join(sample_dir, 'abundance.tsv')

    if not os.path.exists(ab_path):
        print(f"Missing: {sample} ({fq_id})")
        continue

    df     = pd.read_csv(ab_path, sep='\t')
    counts = df.set_index('target_id')['est_counts'].round().astype(int)
    orf_counts = {orf: counts.get(orf, 0) for orf in orf_ids}
    rows.append({'sample': sample, **orf_counts})

    info          = json.load(open(info_path))
    n_proc        = info['n_processed']
    n_total_map   = info['n_pseudoaligned']
    n_viral_map   = sum(orf_counts.values())
    mapping_rows.append({
        'sample':                  sample,
        'n_processed':             n_proc,
        'n_pseudoaligned_total':   n_total_map,
        'pct_pseudoaligned_total': round(n_total_map / n_proc * 100, 4) if n_proc > 0 else 0,
        'n_viral_mapped':          n_viral_map,
        'pct_viral_mapped':        round(n_viral_map / n_proc * 100, 4) if n_proc > 0 else 0,
    })
    print(f"{sample}: {n_viral_map:,} reads mapped to RSV ORFs/GFP "
          f"({n_viral_map/n_proc*100:.4f}% of {n_proc:,} total reads, "
          f"{n_total_map/n_proc*100:.2f}% pseudoaligned overall)"
          f"  non-zero ORFs: {int((counts > 0).sum())}")

# ── build and save count matrix (rows=samples, cols=ORFs) ─────────────────────
if not rows:
    print("No samples found. Run 02b_kallisto_index.sh and 03_kallisto_quant.sh first.")
    raise SystemExit(1)

counts_df = (pd.DataFrame(rows)
             .set_index('sample')
             .reindex(columns=orf_ids)
             .fillna(0).astype(int))

# Sample rows ordered by the same RSV genome gene order as the ORF columns
# (via the ORF embedded in each sample's own name), so both axes group by
# gene family the same way. Applied before saving, not just for the
# heatmap, so orf_counts_matrix.csv/orf_mapping_rates.csv are genome-ordered too.
sample_order = sorted(counts_df.index, key=lambda s: genome_order_key(sample_orf_id(s) or s))
counts_df = counts_df.reindex(sample_order)

counts_df.to_csv(os.path.join(OUT_DIR, 'orf_counts_matrix.csv'))

mapping_df = (pd.DataFrame(mapping_rows)
              .set_index('sample').reindex(sample_order).reset_index())
mapping_df.to_csv(os.path.join(OUT_DIR, 'orf_mapping_rates.csv'), index=False)

print(f"\nCount matrix shape: {counts_df.shape}  (samples × ORFs)")
nonzero = counts_df.loc[:, counts_df.gt(0).any()]
print(f"ORFs with any reads: {nonzero.shape[1]}")
print(nonzero[nonzero.gt(0).any(axis=1)].to_string())

# ── heatmap ───────────────────────────────────────────────────────────────────
id_col, gn_col = 'ID', 'Gene Name'
orf_label   = {r[id_col]: f"{r[id_col]} ({r[gn_col]})" for _, r in excel.iterrows()}
orf_label['GFP_pMH'] = 'GFP_pMH (GFP)'
all_labels  = [orf_label[o] for o in orf_ids]
plot_data   = counts_df  # already genome-ordered above

# detected ORFs only (at least one read across any sample), genome-ordered
detected_orfs = sorted([o for o in orf_ids if plot_data[o].sum() > 0], key=genome_order_key)
cond_labels   = [orf_label[o] for o in detected_orfs]

# build highlight map: sample -> exact ORF ID extracted from sample name
# (sample_orf_id handles both batches' naming conventions -- previously this
# only matched Project 1939's "-expressed/control" style, so Project 2027's
# "_GFP+/-" samples never got highlighted at all)
def expected_orf(sample, orf_id_set):
    orf = sample_orf_id(sample)
    if orf is None:
        return set()
    if orf in ('pMH_empty', 'Empty'):
        return {'GFP_pMH'}
    return {orf} if orf in orf_id_set else set()

orf_id_set = set(orf_ids)
highlight_map = {s: expected_orf(s, orf_id_set) for s in sample_order}

with PdfPages(os.path.join(OUT_DIR, 'orf_detection_heatmap.pdf')) as pdf:

    # page 1: full heatmap (all 278 ORFs)
    fig, ax = plt.subplots(figsize=(max(10, len(orf_ids) * 0.22),
                                    max(5, len(sample_order) * 0.45)))
    plot_count_heatmap(ax, plot_data.values, sample_order, all_labels,
                       title=f'RSV ORF read counts - all {len(orf_ids)} ORFs',
                       highlight_map=highlight_map, col_orf_ids=orf_ids)
    ax.set_xticklabels(all_labels, rotation=90, ha='center', fontsize=6)
    plt.tight_layout()
    pdf.savefig(fig, bbox_inches='tight')
    plt.close(fig)

    # page 2: condensed heatmap (detected ORFs only)
    fig, ax = plt.subplots(figsize=(max(6, len(detected_orfs) * 0.55),
                                    max(5, len(sample_order) * 0.5)))
    plot_count_heatmap(ax, plot_data[detected_orfs].values, sample_order, cond_labels,
                       title=f'RSV ORF read counts - {len(detected_orfs)} detected ORFs',
                       highlight_map=highlight_map, col_orf_ids=detected_orfs,
                       annotate_counts=True)
    plt.tight_layout()
    pdf.savefig(fig, bbox_inches='tight')
    plt.close(fig)

    # page 3: viral mapped-reads bar chart

    if not mapping_df.empty:
        fig, ax = plt.subplots(figsize=(10, 4))
        mdf    = mapping_df  # already genome-ordered above
        colors = ['#d7191c' if is_expressed_sample(s) else '#abd9e9'
                  for s in mdf['sample']]
        ax.bar(range(len(mdf)), mdf['n_viral_mapped'], color=colors, width=0.6)
        ax.set_xticks(range(len(mdf)))
        ax.set_xticklabels(mdf['sample'], rotation=45, ha='right', fontsize=8)
        ax.set_ylabel('Reads mapped to RSV ORFs + GFP (est_counts)', fontweight='bold')
        ax.set_title('Estimated reads mapped to viral ORFs/GFP per sample',
                     fontsize=11, fontweight='bold')
        ax.yaxis.set_major_formatter(
            plt.FuncFormatter(lambda x, _: f'{int(x):,}'.replace(',', ' ')))
        for spine in ['top', 'right']: ax.spines[spine].set_visible(False)
        ax.grid(axis='y', linestyle='--', alpha=0.4)
        ax.set_axisbelow(True)
        plt.tight_layout()
        pdf.savefig(fig, bbox_inches='tight')
        plt.close(fig)

print(f"\nSaved: {OUT_DIR}/orf_counts_matrix.csv  (rows=samples, cols=ORFs)")
print(f"Saved: {OUT_DIR}/orf_mapping_rates.csv")
print(f"Saved: {OUT_DIR}/orf_detection_heatmap.pdf")
