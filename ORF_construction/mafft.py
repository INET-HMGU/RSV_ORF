#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# run MAFFT alignment for all .fas files in a directory

import subprocess
import os
import argparse

def run_mafft_on_directory(input, output):
    """Run MAFFT on all .fas files in the specified directory using all available CPU threads."""
    for filename in os.listdir(input):
        if filename.endswith('.fa'):
            input_path = os.path.join(input, filename)
            output_path = os.path.join(output, f'{os.path.splitext(filename)[0]}.aln')
            run_mafft(input_path, output_path)

def run_mafft(input_fasta_path, output_fasta_path):
    """Run MAFFT alignment on a specified FASTA file using all available CPU threads."""
    command = ['mafft', '--auto', '--thread', '-1', input_fasta_path]
    with open(output_fasta_path, 'w') as output_file:
        subprocess.run(command, stdout=output_file, check=True)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Run MAFFT alignment on all .fa files in a directory')
    parser.add_argument('input', type=str, help='The directory containing the .fa files')
    args = parser.parse_args()

    output = os.getcwd()
    run_mafft_on_directory(args.input, output)
