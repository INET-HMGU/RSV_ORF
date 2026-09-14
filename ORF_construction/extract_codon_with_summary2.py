#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Make a summary table for codon usage in a FASTA file

import argparse
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from collections import Counter
import re
import csv

def parse_mutation(mutation):
    """Extract the position number and initial and final mutation characters from mutation notation, e.g., 'H36Q'."""
    match = re.match(r"^([A-Za-z\-?]+)(\d+)([A-Za-z\-?]+)$", mutation)
    if match:
        return int(match.group(2)), match.group(1), match.group(3)
    else:
        return None, None, None

def read_first_codon(fasta_path, amino_acid_position):
    """Read the first sequence from a FASTA file and return the first codon based on position."""
    for record in SeqIO.parse(fasta_path, 'fasta'):
        sequence = str(record.seq).upper()
        nucleotide_start = (amino_acid_position - 1) * 3
        if len(sequence) > nucleotide_start + 2:
            return sequence[nucleotide_start:nucleotide_start + 3]
        return "N/A"  # Return "N/A" if the position is out of range
    return None  # In case there are no records

def extract_codons(records, amino_acid_position):
    """Extract codons from records based on the amino acid position."""
    codon_counter = Counter()
    for record in records:
        sequence = str(record.seq).upper()
        nucleotide_start = (amino_acid_position - 1) * 3
        if len(sequence) > nucleotide_start + 2:
            codon = sequence[nucleotide_start:nucleotide_start + 3]
            codon_counter[codon] += 1
    return codon_counter

def codon_to_aa(codon):
    """Translate codon to amino acid, handling invalid codons and None gracefully."""
    if codon is None or not isinstance(codon, str):
        return 'X'  # Return 'X' for any None or invalid input
    try:
        if len(codon) == 3 and all(base in 'ATCG' for base in codon):
            return Seq(codon).translate()
        else:
            return 'X'  # Return 'X' for any invalid or incomplete codons
    except CodonTable.TranslationError:
        return 'X'  # Also return 'X' if translation fails due to an invalid codon

def main():
    parser = argparse.ArgumentParser(description="Summarize codon usage based on protein mutations in FASTA files.")
    parser.add_argument('-t',"--mutation_table", type=str, help="Path to the mutation table (CSV format).")
    parser.add_argument('-f', "--fasta_dir", type=str, help="Path to the directory containing the fasta files.")
    parser.add_argument('-o', "--output_file", type=str, help="Path to save the output TSV file.")
    args = parser.parse_args()

    mutation_df = pd.read_csv(args.mutation_table)
    with open(args.output_file, 'w', newline='') as file:
        writer = csv.writer(file, delimiter='\t')
        writer.writerow(["clade", "RSV_protein", "mutation", "reference codon", "1-letter translate (ref)",
                         "1st mutate codon", "1-letter translate (1st_mutate)", "1st mutate count",
                         "2nd mutate codon", "second 1-letter translate (2nd_mutate)", "2nd mutate count",
                         "variance count", "ref_match", "mutate_match"])

        for _, row in mutation_df.iterrows():
            clade, protein, mutation = row['clade'], row['protein'], row['mutation']
            amino_acid_position, initial_aa, final_aa = parse_mutation(mutation)
            if amino_acid_position is None:
                # Handle the case where the mutation format is incorrect
                writer.writerow([clade, protein, mutation, 'N/A', 'N/A', 'N/A', 'N/A', 0,
                                 'N/A', 'N/A', 0, 0, 'Invalid mutation format', 'Invalid mutation format'])
                continue  # Skip the rest of the loop for this row
            
            fasta_path = f"{args.fasta_dir}/{protein}_{clade}.aln"
            first_codon = read_first_codon(fasta_path, amino_acid_position)
            records = list(SeqIO.parse(fasta_path, 'fasta'))
            codon_frequency = extract_codons(records, amino_acid_position)

            matching_records_len = len(records)
            if codon_frequency:
                most_common = codon_frequency.most_common(2)
                first_common = most_common[0]
                second_common = most_common[1] if len(most_common) > 1 else (None, 0)

                ref_aa = codon_to_aa(first_codon)
                first_mutate_aa = codon_to_aa(first_common[0])

                ref_match = 'Yes' if initial_aa == ref_aa else 'No'
                mutate_match = 'Yes' if final_aa == first_mutate_aa else 'No'

                writer.writerow([clade, protein, mutation, first_codon, ref_aa,
                                first_common[0], first_mutate_aa, first_common[1],
                                second_common[0] if second_common[0] else 'N/A',
                                codon_to_aa(second_common[0]) if second_common[0] != 'N/A' else 'X', second_common[1],
                                matching_records_len, ref_match, mutate_match])
            else:
                writer.writerow([clade, protein, mutation, first_codon, codon_to_aa(first_codon), 'None', 'X', 0,
                                'None', 'X', 0, 0, 'N/A', 'N/A'])

if __name__ == "__main__":
    main()
