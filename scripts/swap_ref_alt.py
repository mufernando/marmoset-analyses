import argparse
from cyvcf2 import VCF, Writer
import gzip

def swap_alleles(record):
    # Swap REF and ALT
    record.REF, record.ALT = record.ALT[0], [record.REF] # Assumes biallelic
    
    # Swap genotypes
    genotypes = record.genotypes
    for i in range(len(genotypes)):
        if genotypes[i][0] != -1 and genotypes[i][1] != -1:  # Check if genotype is not missing
            genotypes[i] = sorted([1 - genotypes[i][0], 1 - genotypes[i][1]]) + [False] # False is the phasing indicator
    record.genotypes = genotypes

def main(vcf_file, positions_file, output_file):
    positions_to_swap = set()
    open_func = gzip.open if positions_file.endswith('.gz') else open

    with open_func(positions_file, 'rt') as f:
        for line in f:
            chrom, pos = line.strip().split()
            positions_to_swap.add((chrom, int(pos)))

    vcf_reader = VCF(vcf_file)
    vcf_writer = Writer(output_file, vcf_reader)

    for record in vcf_reader:
        if (record.CHROM, record.POS) in positions_to_swap:
            swap_alleles(record) # modifies in place
        vcf_writer.write_record(record)

    vcf_writer.close()
    vcf_reader.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Swap REF and ALT alleles in a VCF file for specified positions.")
    parser.add_argument("vcf_file", help="Input VCF file")
    parser.add_argument("positions_file", help="File with positions to swap (format: CHROM POS)")
    parser.add_argument("output_file", help="Output VCF file")

    args = parser.parse_args()
    main(args.vcf_file, args.positions_file, args.output_file)