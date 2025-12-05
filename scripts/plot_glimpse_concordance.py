#!/usr/bin/env python3

import polars as pl
import matplotlib.pyplot as plt
import argparse

def parse_args():
    parser = argparse.ArgumentParser(description='Plot GLIMPSE concordance data')
    parser.add_argument('input', help='Input gzipped concordance file path')
    parser.add_argument('output', help='Output plot file path')
    return parser.parse_args()

def main():
    args = parse_args()
    
    df = pl.read_csv(
        args.input,
        separator=' ',
        has_header=False,
        new_columns=['col1', 'col2', 'maf', 'col4', 'r2']
    )
    
    # Create figure and axis
    fig, axs = plt.subplots(1)
    
    # Plot the data
    axs.semilogx(df['maf'][2:], df['r2'][2:], '--', marker='o', lw=1, 
                 label='Aggregate r2', markersize=10, alpha=0.8) # skipping first row af 0
    
    mybins = [0.0001 ,0.0002, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 
              0.10, 0.15, 0.20, 0.3, 0.4, 0.50, 0.60]
    labels = ['0.01', '0.02', '0.05', '0.1', '0.2', '0.5', '1', '2', '5', 
              '10', '15', '20', '30', '40', '50', '60']
    
    axs.set_xlabel('Minor allele frequency')
    axs.set_ylabel('$r^2$ imputed vs true genotypes')
    axs.grid(linestyle='--')
    #axs.legend(loc="lower right", prop={'size': 22})
    axs.set_ylim([0.0, 1.05])
    axs.set_xlim([0.001, 0.6])
    
    # Set figure size to letter size dimensions (8.5 x 11 inches)
    fig.set_size_inches(11, 8.5)
    fig.savefig(args.output, dpi=300)
    plt.close()

if __name__ == '__main__':
    main()