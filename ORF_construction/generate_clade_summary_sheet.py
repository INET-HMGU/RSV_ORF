#!/usr/bin/env python3
"""
Generate the RSV-A or RSV-B clade summary sheet from a summary_0.5.csv file,
with per-mutation prevalence percentages annotated from the _prevalence.csv files.

Output matches the RSV-A/RSV-B worksheet format in representative codon.xlsx:
  - Rows: one per clade, columns: Clade + 10 proteins (NS1 NS2 N P M SH M2-1 M2-2 L F; no G)
  - Each mutation annotated with its prevalence, e.g. "L8S(96.7%), N234T(96.7%)"
  - Bottom section: unique mutations, unique ORF count, unique ORF patterns

Usage:
    python src/generate_clade_summary_sheet.py \
        -i results/RSVB_2nd_aa_clean_aln/RSV_B_2nd_aa_clean_summary_0.5.csv \
        -p results/RSVB_2nd_aa_clean_aln \
        -o results/RSV_B_clade_summary.xlsx \
        --sheet RSV-B

    python src/generate_clade_summary_sheet.py \
        -i results/RSVA_2nd_aa_clean_aln/RSV_A_2nd_aa_clean_summary_0.5.csv \
        -p results/RSVA_2nd_aa_clean_aln \
        -o results/RSV_A_clade_summary.xlsx \
        --sheet RSV-A
"""

import argparse
import os
import re
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

PROTEINS = ['NS1', 'NS2', 'N', 'P', 'M', 'SH', 'M2-1', 'M2-2', 'L', 'F']

HEADER_FILL = PatternFill('solid', fgColor='D9E1F2')
SUMMARY_FILL = PatternFill('solid', fgColor='E2EFDA')

# Regex to parse individual residue+pct entries from "Other Residues(%)" column
# e.g. "S(96.67%)" or "S(96.67%), T(3.33%)"
_OTHER_RE = re.compile(r'([A-Za-z\-\*])\((\d+\.?\d*)%\)')

# Regex to parse a mutation string: optional leading '-', ref aa, position, alt aa
# Handles standard (L8S), deletion ref (-255S), and gap alt (Q311-)
_MUT_RE = re.compile(r'^(-?[A-Za-z])(\d+)([A-Za-z\-\*])$')


def clade_sort_key(clade):
    """Sort clades hierarchically: root before children, numeric subclades before letter subclades."""
    parts = str(clade).split('.')
    key = []
    for p in parts:
        if p.isdigit():
            key.append((0, int(p), ''))
        else:
            key.append((1, 0, p))
    return key


def parse_mutations(mutation_str):
    """Return list of individual mutation strings from a comma-separated cell."""
    if pd.isna(mutation_str) or str(mutation_str).strip() == '':
        return []
    return [m.strip() for m in str(mutation_str).split(',') if m.strip()]


def load_prevalence_index(prev_dir):
    """
    Load all _prevalence.csv files in prev_dir into a nested dict:
      prevalence_index[(protein, clade)][position] = {residue: pct, ...}
    Position is 1-based int; pct is float (0-100).
    """
    index = {}
    for fname in os.listdir(prev_dir):
        if not fname.endswith('_prevalence.csv'):
            continue
        # filename pattern: {protein}_{clade}_prevalence.csv
        stem = fname[:-len('_prevalence.csv')]
        # protein is everything before the first underscore that precedes a clade letter
        # clade starts with the virus letter (A or B)
        match = re.match(r'^(.+?)_((?:A|B)\..+|(?:A|B))$', stem)
        if not match:
            continue
        protein, clade = match.group(1), match.group(2)

        fpath = os.path.join(prev_dir, fname)
        try:
            prev_df = pd.read_csv(fpath)
        except Exception:
            continue

        pos_dict = {}
        for _, row in prev_df.iterrows():
            pos = int(row['Position'])
            other_str = str(row.get('Other Residues(%)', ''))
            residues = {}
            for m in _OTHER_RE.finditer(other_str):
                residues[m.group(1)] = float(m.group(2))
            if residues:
                pos_dict[pos] = residues
        index[(protein, clade)] = pos_dict

    return index


def get_prevalence(mut_str, protein, clade, prevalence_index):
    """
    Look up the prevalence % for a single mutation string (e.g. 'L8S').
    Returns float or None if not found.
    """
    m = _MUT_RE.match(mut_str)
    if not m:
        return None
    pos = int(m.group(2))
    alt = m.group(3)

    pos_dict = prevalence_index.get((protein, clade), {})
    residues = pos_dict.get(pos, {})
    return residues.get(alt)


def annotate_mutations(mutation_str, protein, clade, prevalence_index):
    """
    Return a string with each mutation annotated by prevalence, e.g.:
      'L8S(96.7%), N234T(96.7%), T518A(63.3%)'
    Mutations with no prevalence data are kept unannotated.
    """
    muts = parse_mutations(mutation_str)
    if not muts:
        return None
    parts = []
    for mut in muts:
        pct = get_prevalence(mut, protein, clade, prevalence_index)
        if pct is not None:
            parts.append(f'{mut}({pct:.1f}%)')
        else:
            parts.append(mut)
    return ', '.join(parts)


def build_annotated_pivot(df, prevalence_index):
    """Build the wide pivot table with prevalence-annotated mutation strings."""
    clades = sorted(df['clade'].unique(), key=clade_sort_key)

    rows = []
    for clade in clades:
        row = {'Clade': clade}
        for prot in PROTEINS:
            sub = df[(df['clade'] == clade) & (df['protein'] == prot)]
            if sub.empty:
                row[prot] = None
                continue
            mut_str = sub.iloc[0]['mutations']
            if prevalence_index:
                row[prot] = annotate_mutations(mut_str, prot, clade, prevalence_index)
            else:
                muts = parse_mutations(mut_str)
                row[prot] = ', '.join(muts) if muts else None
        rows.append(row)

    return pd.DataFrame(rows), clades


def build_unique_section(df, prevalence_index):
    """
    For each protein compute:
      - unique_muts: comma-joined string of all distinct individual mutations (with prevalence
        from the root/first-appearing clade where they appear)
      - unique_patterns: list of distinct mutation-set strings (unannotated, for readability)
    """
    unique_muts = {}
    unique_patterns = {}

    for prot in PROTEINS:
        sub = df[df['protein'] == prot][['clade', 'mutations']].copy()
        sub = sub[sub['mutations'].notna() & (sub['mutations'].str.strip() != '')]
        sub = sub.sort_values('clade', key=lambda s: s.map(clade_sort_key))

        seen_muts = []
        seen_mut_set = set()
        seen_patterns = []
        seen_pattern_set = set()

        for _, row in sub.iterrows():
            clade = row['clade']
            muts = parse_mutations(row['mutations'])
            for mut in muts:
                if mut not in seen_mut_set:
                    seen_mut_set.add(mut)
                    if prevalence_index:
                        pct = get_prevalence(mut, prot, clade, prevalence_index)
                        seen_muts.append(f'{mut}({pct:.1f}%)' if pct is not None else mut)
                    else:
                        seen_muts.append(mut)
            pattern = ', '.join(muts)
            if pattern not in seen_pattern_set:
                seen_pattern_set.add(pattern)
                seen_patterns.append(pattern)

        unique_muts[prot] = ', '.join(seen_muts)
        unique_patterns[prot] = seen_patterns

    return unique_muts, unique_patterns


def write_sheet(ws, pivot, unique_muts, unique_patterns):
    headers = ['Clade'] + PROTEINS

    def style_header(cell):
        cell.font = Font(bold=True)
        cell.fill = HEADER_FILL
        cell.alignment = Alignment(horizontal='center', wrap_text=True)

    def style_summary_label(cell):
        cell.font = Font(bold=True)
        cell.fill = SUMMARY_FILL

    # Row 1: column headers
    for col, h in enumerate(headers, 1):
        style_header(ws.cell(row=1, column=col, value=h))

    # Clade data rows
    for i, (_, row) in enumerate(pivot.iterrows(), start=2):
        ws.cell(row=i, column=1, value=row['Clade'])
        for j, prot in enumerate(PROTEINS, start=2):
            val = row.get(prot)
            ws.cell(row=i, column=j, value=None if pd.isna(val) else val)

    # Summary section (2 blank rows below last clade row)
    n_clades = len(pivot)
    summary_start = n_clades + 4

    # Repeated protein header row
    for col, h in enumerate(headers, 1):
        style_header(ws.cell(row=summary_start, column=col, value=None if col == 1 else h))

    # unique mutation row
    style_summary_label(ws.cell(row=summary_start + 1, column=1, value='unique mutation'))
    for j, prot in enumerate(PROTEINS, start=2):
        val = unique_muts.get(prot, '') or None
        ws.cell(row=summary_start + 1, column=j, value=val)

    # unique ORF count row
    style_summary_label(ws.cell(row=summary_start + 2, column=1, value='unique ORF count'))
    for j, prot in enumerate(PROTEINS, start=2):
        ws.cell(row=summary_start + 2, column=j, value=len(unique_patterns.get(prot, [])))

    # unique ORF rows: one distinct mutation pattern per row
    max_patterns = max((len(v) for v in unique_patterns.values()), default=0)
    for i in range(max_patterns):
        label = 'unique ORF' if i == 0 else None
        cell = ws.cell(row=summary_start + 3 + i, column=1, value=label)
        if i == 0:
            style_summary_label(cell)
        for j, prot in enumerate(PROTEINS, start=2):
            patterns = unique_patterns.get(prot, [])
            if i < len(patterns):
                ws.cell(row=summary_start + 3 + i, column=j, value=patterns[i])

    # Column widths and freeze
    ws.column_dimensions['A'].width = 16
    for col in range(2, len(headers) + 1):
        ws.column_dimensions[get_column_letter(col)].width = 55
    ws.freeze_panes = 'B2'


def main():
    parser = argparse.ArgumentParser(
        description='Generate RSV clade summary sheet from summary_0.5.csv with prevalence'
    )
    parser.add_argument('-i', '--input', required=True,
                        help='Path to summary_0.5.csv')
    parser.add_argument('-p', '--prevalence-dir', default=None,
                        help='Directory containing *_prevalence.csv files (same as alignment dir). '
                             'If omitted, mutations are written without prevalence annotation.')
    parser.add_argument('-o', '--output', required=True,
                        help='Output .xlsx file path')
    parser.add_argument('--sheet', default='Sheet1',
                        help='Worksheet name (e.g. RSV-A or RSV-B)')
    args = parser.parse_args()

    df = pd.read_csv(args.input)
    df = df[df['protein'].isin(PROTEINS)]

    prevalence_index = {}
    if args.prevalence_dir:
        print(f'Loading prevalence files from {args.prevalence_dir} ...')
        prevalence_index = load_prevalence_index(args.prevalence_dir)
        print(f'  Loaded {len(prevalence_index)} protein-clade prevalence tables')

    pivot, clades = build_annotated_pivot(df, prevalence_index)
    unique_muts, unique_patterns = build_unique_section(df, prevalence_index)

    wb = Workbook()
    ws = wb.active
    ws.title = args.sheet
    write_sheet(ws, pivot, unique_muts, unique_patterns)
    wb.save(args.output)

    print(f'Written: {args.output}  [{args.sheet}]  clades={len(clades)}')


if __name__ == '__main__':
    main()
