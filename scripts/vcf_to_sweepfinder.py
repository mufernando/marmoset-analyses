import argparse
from cyvcf2 import VCF, Writer
import gzip
import os
def parse_samples(samples_file):
    if samples_file is None:
        return None
    with open(samples_file, 'rt') as f:
        return [line.strip() for line in f]

def parse_positions(file, bed=False):
    positions = set()
    if file is None:
        return positions
    open_func = gzip.open if file.endswith('.gz') else open
    def parse_bed(line):
        chrom, pos0, pos1 = line.strip().split()
        return (chrom, int(pos1))
    def parse_vcf(line):
        chrom, pos = line.strip().split()
        return (chrom, int(pos))
    parse_line = parse_bed if bed else parse_vcf
    with open_func(file, 'rt') as f:
        for line in f:
            positions.add(parse_line(line))
    return positions


def main(vcf_file, samples, swap_positions_file, polarizable_positions_file, output_file):
    samples = parse_samples(samples)
    positions_to_swap = parse_positions(swap_positions_file)
    positions_to_polarize = parse_positions(polarizable_positions_file, bed=True)
    positions_in_vcf = set()
    vcf_reader = VCF(vcf_file, samples=samples)
    out_fh = open(output_file, 'wt')

    print("position\tx\tn\tfolded", file=out_fh) # header for SweepFinder2 freq file

    for record in vcf_reader:
        positions_in_vcf.add((record.CHROM, record.POS))
        n = 2*record.num_called
        x = record.num_het + 2*record.num_hom_alt
        assert n >= x, "Number of alternate alleles cannot be greater than the number of called genotypes"
        folded = 1
        if (record.CHROM, record.POS) in positions_to_polarize:
            folded = 0
            if (record.CHROM, record.POS) in positions_to_swap:
                x = n - x
        if (x == 0 and folded == 0) or ((x == n or x == 0) and folded == 1): # skip invariants
            continue
        print(f"{record.POS}\t{x}\t{n}\t{folded}", file=out_fh)
    print("These should be fixed for the ref which is the derived allele.")
    substitutions_not_in_vcf = positions_to_swap - positions_in_vcf
    print(len(substitutions_not_in_vcf), "substitutions not in VCF")


    out_fh.close()
    vcf_reader.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Swap REF and ALT alleles in a VCF file for specified positions.")
    parser.add_argument("vcf_file", help="Input VCF file")
    parser.add_argument("output_file", help="Output freq counts file")
    parser.add_argument("--samples_file", help="File with samples to include", default=None)
    parser.add_argument("--swap_positions_file", help="File with positions to swap (format: CHROM POS)", default=None)
    parser.add_argument("--polarizable_positions_file", help="File with positions to polarize (format: CHROM POS-1 POS)", default=None)


    args = parser.parse_args()
    main(args.vcf_file, args.samples_file, args.swap_positions_file, args.polarizable_positions_file, args.output_file)