from cyvcf2 import VCF, Writer
import numpy as np
import math
from scipy import stats
import argparse

def calculate_betabinom_pvalue(total_alt_depth, total_depth, alpha=10, beta=10):
    
    n = total_depth
    k = total_alt_depth
    
    probs = stats.betabinom.pmf(np.arange(n + 1), n, alpha, beta)
    
    observed_ab = k / n
    deviation_from_half = abs(observed_ab - 0.5)
    
    extreme_probs = probs[np.abs(np.arange(n + 1)/n - 0.5) >= deviation_from_half]
    p_value = np.sum(extreme_probs)
    
    if p_value > 0:
        phred = -10 * math.log10(p_value)
        return min(99, round(phred))
    return 99

def annotate_vcf(input_vcf, output_vcf, fail_threshold=15, samples_to_ignore=None):
    total_fail = 0
    vcf_in = VCF(input_vcf)
    
    ignore_indices = set()
    if samples_to_ignore:
        with open(samples_to_ignore) as f:
            samples_to_skip = [line.strip() for line in f]
        for i, sample in enumerate(vcf_in.samples):
            if sample in samples_to_skip:
                ignore_indices.add(i)
    
    # Add both INFO and FILTER headers
    vcf_in.add_info_to_header({
        'ID': 'Excess_AB',
        'Description': f'Phred-scaled p-value for allele balance deviation (across all heterozygous samples excluding {samples_to_ignore})',
        'Type': 'Integer',
        'Number': '1'
    })
    
    vcf_in.add_filter_to_header({
        'ID': 'ExtremeAB',
        'Description': f'Extreme allele balance deviation (Excess_AB > {fail_threshold})'
    })
    
    vcf_out = Writer(output_vcf, vcf_in)
    vcf_out.write_header()

    for record in vcf_in:
        total_depth = 0
        total_alt_depth = 0
        het_count = 0
        
        for i, (genotype, alt_depth, depth) in enumerate(zip(record.genotypes, record.gt_alt_depths, record.gt_depths)):
            if i in ignore_indices:
                continue
            genotype = genotype[:-1]
            
            if genotype == [0, 1] or genotype == [1, 0]:
                total_alt_depth += alt_depth
                total_depth += depth
                het_count += 1
                if depth == 0:
                    print(f"{record.CHROM} {record.POS} is heterozygous in sample {i} but has depth 0")

        
        # Only test sites with at least one het
        if het_count > 0 and total_depth > 0:
            phred = calculate_betabinom_pvalue(total_alt_depth, total_depth)
            record.INFO['Excess_AB'] = phred if phred is not None else 0
            if phred > fail_threshold:
                record.FILTER = 'ExtremeAB'
                total_fail += 1
        else:
            record.INFO['Excess_AB'] = 0
            
        vcf_out.write_record(record)

    vcf_in.close()
    vcf_out.close()
    return total_fail

def main():
    parser = argparse.ArgumentParser(description='Annotate VCF with allelic balance statistics')
    parser.add_argument('input_vcf', help='Input VCF file')
    parser.add_argument('output_vcf', help='Output VCF file')
    parser.add_argument('--fail_threshold', type=int, default=15, help='Threshold for failing sites')
    parser.add_argument('--samples_to_ignore', help='File containing sample names to ignore (one per line)')
    args = parser.parse_args()

    total_fail = annotate_vcf(
        args.input_vcf, 
        args.output_vcf, 
        fail_threshold=args.fail_threshold,
        samples_to_ignore=args.samples_to_ignore
    )
    print(f"Total sites failed: {total_fail}")

if __name__ == '__main__':
    main()