#!/usr/bin/env python
# -*- coding: utf-8 -*-
# reveal point mutation with more than 90% prevalence

from Bio import AlignIO
import numpy as np
import argparse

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
    
def calculate_mutation_prevalence(alignment_data):
    """Calculate mutation prevalence for sequences in FASTA format."""
    # Parse the FASTA data
    sequences_dict = parse_fasta(alignment_data)
    sequences = list(sequences_dict.values())

    # Convert sequences to a list of lists (each sequence is a list of characters)
    seq_array = [list(seq) for seq in sequences]

    # Transpose to get columns as lists (each column is a list of characters from all sequences at that position)
    seq_array_transposed = list(zip(*seq_array))

    # Reference sequence (the first one)
    reference_seq = seq_array[0]  # First full sequence as reference

    # Calculate mutation prevalence
    mutation_prevalence = {}
    for index, column in enumerate(seq_array_transposed):
        # Count residues at each position, excluding the reference residue in the calculations
        residue_counts = {}
        for residue in column:
            if residue != reference_seq[index]:  # Only count non-reference residues
                residue_counts[residue] = residue_counts.get(residue, 0) + 1
        
        # Calculate the prevalence of each mutation
        total_counts = len(column) - 1  # Exclude the reference itself
        prevalent_mutations = {res: count/total_counts for res, count in residue_counts.items() if count/total_counts > 0.9}
        
        # Store mutations with more than 90% prevalence
        if prevalent_mutations:
            # Find the most predominant mutation
            most_predominant = max(prevalent_mutations, key=prevalent_mutations.get)
            mutation_prevalence[index + 1] = f"{reference_seq[index]}{index + 1}{most_predominant}"

    return mutation_prevalence

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Calculate mutation prevalence from a FASTA file.')
    parser.add_argument('file_path', type=str, help='Path to the FASTA file containing the sequences')
    args = parser.parse_args()

    # Calculate and print mutation prevalence
    mutations = calculate_mutation_prevalence(args.file_path)
    for position, mutation in mutations.items():
        print(mutation)
