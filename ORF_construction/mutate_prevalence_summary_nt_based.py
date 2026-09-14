#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# reveal point mutation with more than 90% prevalence

from Bio.Seq import Seq
import argparse
import os
import csv  # Import the csv module

def parse_fasta(file_path):
    """Parse FASTA formatted file and return a dictionary of sequences."""
    sequences = {}
    current_header = None
    try:
        with open(file_path, 'r') as file:
            for line in file:
                if line.startswith('>'):
                    current_header = line[1:].strip()
                    sequences[current_header] = []
                elif current_header is not None:
                    sequences[current_header].append(line.strip())
    except Exception as e:
        print(f"Failed to read or parse {file_path}: {e}")
    for header in sequences:
        sequences[header] = ''.join(sequences[header])
    return sequences

def get_codon(sequence, position):
    """Extract the codon containing the given nucleotide position."""
    start = (position - 1) // 3 * 3
    return sequence[start:start+3]
def translate_codon(codon):
    """Translate a single codon to an amino acid, handling invalid codons gracefully."""
    try:
        # Only translate if the codon is complete and valid
        if len(codon) == 3 and all(base in 'ATCGatcg' for base in codon):
            return str(Seq(codon).translate())
        else:
            return 'X'  # Returns 'X' for any incomplete or invalid codon
    except Exception as e:  # Catching a more general exception if specific one is not imported
        print(f"Error translating codon {codon}: {e}")
        return 'X'
    
def calculate_mutations(sequences, ref_seq):
    """Calculate mutations with prevalence over 90%, identify non-synonymous mutations, and reformat output."""
    mutation_prevalence = {}
    transposed = list(zip(*sequences))
    for idx, column in enumerate(transposed):
        residue_counts = {}
        for residue in column:
            if residue != ref_seq[idx]:
                residue_counts[residue] = residue_counts.get(residue, 0) + 1

        total_counts = len(column) - 1
        prevalent_mutations = {res: count / total_counts for res, count in residue_counts.items() if count / total_counts > 0.9}
        
        if prevalent_mutations:
            most_predominant = max(prevalent_mutations, key=prevalent_mutations.get)
            amino_acid_pos = (idx // 3) + 1  # Convert nucleotide position to amino acid position
            codon_start = (idx // 3) * 3  # Calculate the start of the codon
            ref_codon = ref_seq[codon_start:codon_start+3]  # Get the reference codon
            ref_aa = translate_codon(ref_codon)  # Translate the reference codon
            
            # Calculate the mutated codon
            codon_pos = idx % 3  # Find the position within the codon
            mutated_codon = (
                ref_codon[:codon_pos] +
                most_predominant +
                ref_codon[codon_pos+1:]
            )
            mutated_aa = translate_codon(mutated_codon)  # Translate the mutated codon
            
            mutation_type = "non-synonymous" if ref_aa != mutated_aa else "synonymous"
            mutation_format = f"{ref_aa}{amino_acid_pos}{mutated_aa}"
            nucleotide_mutation = f"{ref_seq[idx]}{idx+1}{most_predominant}"
            if mutation_type == "synonymous":
                mutation_format = f"{ref_aa}{amino_acid_pos}{ref_aa}"
            mutation_prevalence[idx + 1] = {
                'nucleotide_change': nucleotide_mutation,
                'amino_acid_change': mutation_format,
                'mutation_type': mutation_type if mutation_type == "non-synonymous" else ""
            }
    
    return mutation_prevalence

def generate_report(directory):
    report = []
    for filename in os.listdir(directory):
        if filename.endswith('.aln'):
            file_path = os.path.join(directory, filename)
            protein, clade = filename.split('_')[0], filename.split('_')[1].split('.aln')[0]
            sequences = parse_fasta(file_path)
            ref_seq = list(sequences.values())[0]  # Assuming the first sequence is the reference
            mutations = calculate_mutations(list(sequences.values()), ref_seq)
            nucleotide_changes = ', '.join([m['nucleotide_change'] for m in mutations.values()])
            amino_acid_changes = ', '.join([m['amino_acid_change'] for m in mutations.values()])
            non_synonymous = ', '.join([m['amino_acid_change'] for m in mutations.values() if m['mutation_type']])
            report.append({
                'protein': protein,  # Ensure protein is correctly parsed from filename
                'clade': clade,     # Ensure clade is correctly parsed from filename
                'nucleotide_changes': nucleotide_changes,
                'amino_acid_changes': amino_acid_changes,
                'non_synonymous': non_synonymous
            })
    return report

def save_report_to_csv(report_data, output_file):
    """Save the report data to a CSV file."""
    if not report_data:
        print("No data to save.")
        return

    # Check the first item to determine fieldnames
    fieldnames = list(report_data[0].keys())

    with open(output_file, 'w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=fieldnames)
        writer.writeheader()
        for data in report_data:
            writer.writerow(data)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Calculate mutation prevalence across multiple .aln files')
    parser.add_argument('-o', '--output', type=str, default='mutation_report.csv', help='Output CSV file name')
    args = parser.parse_args()

    directory = os.getcwd()
    report_data = generate_report(directory)
    save_report_to_csv(report_data, args.output)
