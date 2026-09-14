#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# cleanup non-genetic codon symbols

import os
import re
import argparse

def clean_sequence(sequence, sequence_type):
    """
    Remove non-genetic codon symbols from the sequence based on the sequence type.
    """
    if sequence_type.lower() == 'dna':
        valid_chars = re.compile('[^ATCGatcg]')
    elif sequence_type.lower() == 'protein':
        valid_chars = re.compile('[^ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy]')
    else:
        raise ValueError("Invalid sequence type. Please choose 'dna' or 'protein'.")

    # Remove invalid characters
    cleaned_sequence = re.sub(valid_chars, '', sequence)
    
    return cleaned_sequence

def read_fasta_file(filepath):
    """
    Read a FASTA file and return the sequences.
    Assumes that the FASTA file can contain multiple sequences.
    """
    sequences = {}
    header = None

    with open(filepath, 'r') as file:
        for line in file:
            line = line.strip()
            if line.startswith('>'):
                header = line[1:]
                sequences[header] = []
            elif header:
                sequences[header].append(line)

    # Concatenate the sequences
    for header in sequences:
        sequences[header] = ''.join(sequences[header])

    return sequences

def write_fasta_file(filepath, sequences):
    """
    Write cleaned sequences back to the FASTA file.
    """
    with open(filepath, 'w') as file:
        for header, sequence in sequences.items():
            file.write(f">{header}\n{sequence}\n")

def process_directory(directory, sequence_type):
    """
    Process all FASTA files in the given directory according to the sequence type.
    """
    for filename in os.listdir(directory):
        if filename.endswith(('.fasta', '.fas')):
            filepath = os.path.join(directory, filename)
            sequences = read_fasta_file(filepath)
            cleaned_sequences = {header: clean_sequence(seq, sequence_type) for header, seq in sequences.items()}
            write_fasta_file(filepath, cleaned_sequences)

def main():
    # Setup argparse
    parser = argparse.ArgumentParser(description="Clean non-genetic codon symbols from all DNA sequences in the directory.")
    parser.add_argument("directory", type=str, nargs='?', default='.', help="Directory containing FASTA files.")
    parser.add_argument("-t", "--type", type=str, required=True, choices=['dna', 'protein'], help="Type of the sequences: 'dna' or 'protein'.")
    args = parser.parse_args()
    
    # Process all FASTA files in the provided directory
    process_directory(args.directory, args.type)

if __name__ == "__main__":
    main()
