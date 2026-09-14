#!/usr/bin/env python
# -*- coding: utf-8 -*-
# Calculate residue prevalence and export the output as a table

from Bio import AlignIO
import numpy as np
import pandas as pd
import argparse
import matplotlib.pyplot as plt
import os

def parse_fasta(file_path):
    """Parse FASTA formatted file and return a dictionary of sequences."""
    sequences = {}
    current_header = None
    with open(file_path, 'r') as file:
        for line in file:
            if line.startswith('>'):
                current_header = line[1:].strip()
                sequences[current_header] = []
            elif current_header is not None:  # Only append if the header has been set
                sequences[current_header].append(line.strip())
            else:
                # This else block handles the case where a line does not start with '>' and no header has been set
                print(f"Warning: Skipping line due to missing header: {line.strip()}")

    # Combine lines into single sequences
    for header in sequences:
        sequences[header] = ''.join(sequences[header])
    return sequences
    
def calculate_residue_prevalence(alignment_data):
    """Calculate residue prevalence for sequences in FASTA format and return a DataFrame."""
    # Parse the FASTA data
    sequences_dict = parse_fasta(alignment_data)
    sequences = list(sequences_dict.values())

    # Convert sequences to a list of lists (each sequence is a list of characters)
    seq_array = [list(seq) for seq in sequences]

    # Transpose to get columns as lists (each column is a list of characters from all sequences at that position)
    seq_array_transposed = list(zip(*seq_array))

    # Dictionary to hold all columns data before DataFrame creation
    data = {
        'Reference Residue': [], 
        'Other Residues': [], 
        'Prevalence': [],
        'Sequence Count': []
    }

    # Reference sequence (the first one)
    reference_seq = seq_array[0]  # First full sequence as reference

    # Calculate residue information
    protein_pos = 0
    for index, column in enumerate(seq_array_transposed):
        reference_residue = reference_seq[index]

        if reference_residue == '-':
            continue  # skip insertion columns; not a real reference position
        protein_pos += 1

        residue_counts = {}
        sequence_count = len(column)

        # Count residues
        for residue in column:
            residue_counts[residue] = residue_counts.get(residue, 0) + 1

        total_counts = len(column)
        other_residues_info = []

        # Collect info for non-reference residues
        for residue, count in residue_counts.items():
            prevalence = (count / total_counts) * 100
            if residue != reference_residue:
                other_residues_info.append(f"{residue}({prevalence:.2f}%)")

        # Store data
        data['Reference Residue'].append(reference_residue)
        data['Other Residues'].append(", ".join(other_residues_info))
        data['Prevalence'].append(residue_counts.get(reference_residue, 0) / total_counts * 100)
        data['Sequence Count'].append(sequence_count)

    # Create DataFrame
    prevalence_df = pd.DataFrame(data)
    prevalence_df.set_index('Reference Residue', inplace=True)  # Set reference residue as index

    # rename column and drop the unnecessary 'Prevalence' column
    prevalence_df.rename(columns={'Other Residues': 'Other Residues(%)'}, inplace=True)

    # Add gap-corrected position index (excludes reference gap columns)
    prevalence_df.reset_index(inplace=True)
    prevalence_df.index = range(1, len(prevalence_df) + 1)
    prevalence_df.index.name = 'Position'

    return prevalence_df

def export_prevalence_to_table(prevalence_df, csv_path):
    """Export residue prevalence DataFrame to a CSV file."""
    prevalence_df.to_csv(csv_path)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Calculate residue prevalence from a FASTA file.')
    parser.add_argument('directory_path', type=str, help='Path to the directory containing the alignment files')
    args = parser.parse_args()

    # Get all .aln files in the directory
    for file_name in os.listdir(args.directory_path):
        if file_name.endswith('.aln'):
            file_path = os.path.join(args.directory_path, file_name)
            prevalence_df = calculate_residue_prevalence(file_path)

            # Generate output file path based on the .aln file name
            output_file_path = os.path.join(args.directory_path, file_name.replace('.aln', '_prevalence.csv'))
            export_prevalence_to_table(prevalence_df, output_file_path)
