#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# convert amino acid alignment back to nucleotide level

import sys
import re

def read_fasta(file_path):
    """Read a fasta file and return a dictionary of headers and sequences."""
    fasta_dict = {}
    with open(file_path, 'r') as file:
        header = None
        for line in file:
            line = line.strip()
            if line.startswith('>'):
                header = line[1:]
                fasta_dict[header] = ''
            else:
                fasta_dict[header] += line
    return fasta_dict

def standardize_headers(fasta_dict, pattern=re.compile(r'EPI_ISL_\d+')):
    """Standardize headers by extracting specific patterns."""
    standardized_dict = {}
    for header, seq in fasta_dict.items():
        match = pattern.search(header)
        if match:
            standardized_dict[match.group()] = seq
        elif 'NC_038235.1_Human_orthopneumovirus_Subgroup_A_complete_cds' in header:
            standardized_dict['NC_038235.1_Human_orthopneumovirus_Subgroup_A_complete_cds'] = seq
    return standardized_dict

def align_nucleotides(protein_alignment, nucleotide_fasta):
    """Align nucleotide sequences based on protein alignment."""
    nucleotide_aligned = {}
    for header, prot_seq in protein_alignment.items():
        if header in nucleotide_fasta:
            nucleotide_seq = nucleotide_fasta[header]
            aligned_seq = ''
            codon_index = 0
            for aa in prot_seq:
                if aa == '-':
                    aligned_seq += '---'
                else:
                    aligned_seq += nucleotide_seq[codon_index:codon_index+3]
                    codon_index += 3
            nucleotide_aligned[header] = aligned_seq
    return nucleotide_aligned

def main(nucleotide_fasta_path, protein_alignment_path, output_path):
    """Main function to process fasta files and save aligned sequences."""
    nucleotide_fasta = read_fasta(nucleotide_fasta_path)
    protein_alignment = read_fasta(protein_alignment_path)

    # Standardize headers
    nucleotide_fasta = standardize_headers(nucleotide_fasta)
    protein_alignment = standardize_headers(protein_alignment)

    # Align the nucleotide sequences
    nucleotide_aligned = align_nucleotides(protein_alignment, nucleotide_fasta)

    # Save aligned sequences
    with open(output_path, 'w') as file:
        for header, seq in nucleotide_aligned.items():
            file.write(f">{header}\n")
            file.write('\n'.join(seq[i:i+60] for i in range(0, len(seq), 60)))
            file.write('\n')

if __name__ == '__main__':
    if len(sys.argv) != 4:
        print("Usage: python script.py <nucleotide_fasta_path> <protein_alignment_path> <output_path>")
    else:
        main(sys.argv[1], sys.argv[2], sys.argv[3])
