#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Generate mutative constructs from FASTA files based on a mutation table

import pandas as pd
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import argparse
import re

def parse_mutation_position(mutation):
    """Extract the amino acid position from the mutation notation."""
    match = re.match(r"[A-Za-z]+(\d+)[A-Za-z]+$", mutation)
    return int(match.group(1)) if match else None

def modify_sequence(record, mutation_pos, new_codon):
    """Modify the sequence based on the mutation position and new codon.
       Includes both the reference and new codon in the return for detailed descriptions."""
    seq = str(record.seq)
    start = (mutation_pos - 1) * 3
    end = start + 3
    reference_codon = seq[start:end]  # Capture the original codon
    modified_seq = seq[:start] + new_codon + seq[end:]
    return modified_seq, reference_codon, new_codon

def parse_arguments():
    parser = argparse.ArgumentParser(description="Generate mutative constructs.")
    parser.add_argument('-t', "--mutation_table_path", type=str, help="Path to the mutation table.")
    parser.add_argument('-f', "--fasta_dir", type=str, help="Directory containing FASTA files.")
    parser.add_argument('-v', '--virus', type=str, help="Virus name.")
    return parser.parse_args()

def process_mutations(args):
    mutation_df = pd.read_csv(args.mutation_table_path)
    all_mutated_records = []
    
    for (protein, clade), group in mutation_df.groupby(['RSV_protein', 'clade']):
        fasta_path = f"{args.fasta_dir}/{protein}_{clade}.aln"
        records = list(SeqIO.parse(fasta_path, "fasta"))

        if records:
            record = records[0]  # Use the first sequence as the reference
            modified_seq = str(record.seq)
            mutation_details = []  # To store detailed mutation info with positions

            for _, row in group.iterrows():
                pos = parse_mutation_position(row['mutation'])
                if pos:
                    modified_seq, ref_codon, new_codon = modify_sequence(SeqRecord(Seq(modified_seq)), pos, row['1st mutate codon'])
                    mutation_detail = (pos, f"{row['mutation']} (ref: {ref_codon}, new: {new_codon})")
                    mutation_details.append(mutation_detail)

            # Sort mutations by position
            mutation_details.sort(key=lambda x: x[0])  # Sort by the position, which is the first element in each tuple

            # Create description from sorted mutation details
            description = "; ".join(detail[1] for detail in mutation_details)
            new_id = f"{protein}_{clade}"
            mutated_record = SeqRecord(Seq(modified_seq), id=new_id, description=description)
            all_mutated_records.append(mutated_record)

    return all_mutated_records

def main():
    args = parse_arguments()
    all_mutated_records = process_mutations(args)

    # Write the modified record to a new FASTA file
    output_path = f"{args.virus}_mutated_ORFs.fa"
    SeqIO.write(all_mutated_records, output_path, "fasta")

if __name__ == "__main__":
    main()
