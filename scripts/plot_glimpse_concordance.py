#!/usr/bin/env python3

import polars as pl
import matplotlib.pyplot as plt
import argparse

def parse_args():
    parser = argparse.ArgumentParser(
        description='Plot GLIMPSE concordance data. By default each input gets its own '
                    'plot, written to the output at the same position; with --combine, '
                    'all inputs are panels of one figure saved to every output path.')
    parser.add_argument('-i', '--input', nargs='+', action='extend', required=True,
                        help='Input gzipped concordance file path(s)')
    parser.add_argument('-o', '--output', nargs='+', action='extend', required=True,
                        help='Output plot file path(s)')
    parser.add_argument('-l', '--label', nargs='+', action='extend',
                        help='Subtitle for each input, in the same order as --input')
    parser.add_argument('--combine', action='store_true',
                        help='Draw all inputs as stacked panels of a single figure')
    args = parser.parse_args()
    if not args.combine and len(args.output) != len(args.input):
        parser.error(f'got {len(args.output)} outputs for {len(args.input)} inputs '
                     '(use --combine to put all inputs in one figure)')
    if args.label is not None and len(args.label) != len(args.input):
        parser.error(f'got {len(args.label)} labels for {len(args.input)} inputs')
    return args

def read_concordance(path):
    return pl.read_csv(
        path,
        separator=' ',
        has_header=False,
        new_columns=['col1', 'col2', 'maf', 'col4', 'r2']
    )

def plot_concordance(ax, df, label=None):
    ax.semilogx(df['maf'][2:], df['r2'][2:], '--', marker='o', lw=1,
                label='Aggregate r2', markersize=10, alpha=0.8) # skipping first row af 0

    ax.set_xlabel('Minor allele frequency')
    ax.set_ylabel('$r^2$ imputed vs true genotypes')
    ax.grid(linestyle='--')
    #ax.legend(loc="lower right", prop={'size': 22})
    ax.set_ylim([0.0, 1.05])
    ax.set_xlim([0.001, 0.6])
    if label:
        ax.set_title(label, loc='center')

def main():
    args = parse_args()
    plt.rcParams.update({
        'font.size': 20,
        'axes.labelsize': 24,
        'axes.titlesize': 26,
        'xtick.labelsize': 20,
        'ytick.labelsize': 20,
    })
    labels =args.label or [None] * len(args.input)

    if not args.combine:
        # one plot per input
        for path, label, out in zip(args.input, labels, args.output):
            fig, ax = plt.subplots(1)
            plot_concordance(ax, read_concordance(path), label)
            # Set figure size to letter size dimensions (8.5 x 11 inches)
            fig.set_size_inches(11, 8.5)
            fig.savefig(out, dpi=300)
            plt.close(fig)
    else:
        # all inputs as panels of one figure, saved to each output
        n = len(args.input)
        fig, axs = plt.subplots(n, 1, squeeze=False)
        for ax, path, label in zip(axs[:, 0], args.input, labels):
            plot_concordance(ax, read_concordance(path), label)
        fig.set_size_inches(11, 8.5 * n)
        fig.tight_layout()
        for out in args.output:
            fig.savefig(out, dpi=300)
        plt.close(fig)

if __name__ == '__main__':
    main()
