import sys
import argparse
from cyvcf2 import VCF, Writer

def remove_snp_clusters(vcf_file, output_file, reject_file, distance):
    vcf = VCF(vcf_file)
    vcf_out = Writer(output_file, vcf)
    vcf_reject = Writer(reject_file, vcf) if reject_file is not None else None

    prev_record = None
    prev_prev_record = None

    for record in vcf:
        if prev_record is None:
            prev_record = record
            continue
        
        if (record.CHROM != prev_record.CHROM) or (record.POS - prev_record.POS > distance):
            vcf_out.write_record(prev_record)
        else:
            if vcf_reject is not None:
                vcf_reject.write_record(prev_record)
        prev_prev_record = prev_record
        prev_record = record
    
    if prev_prev_record is not None:
        if (prev_record.CHROM != prev_prev_record.CHROM) or (prev_record.POS - prev_prev_record.POS > distance):
            vcf_out.write_record(prev_record)
        else:
            if vcf_reject is not None:
                vcf_reject.write_record(prev_record)

    vcf.close()
    vcf_out.close()
    if vcf_reject is not None:
        vcf_reject.close()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Remove SNP clusters from a VCF file.")
    parser.add_argument("input_vcf", help="Input VCF file")
    parser.add_argument("output_vcf", help="Output VCF file")
    parser.add_argument("--distance", "-d", default=10, type=int, help="Distance threshold for SNP clustering; default is 10 bp")
    parser.add_argument("--reject_vcf", default=None, help="Reject VCF file")

    args = parser.parse_args()

    remove_snp_clusters(args.input_vcf, args.output_vcf, args.reject_vcf, args.distance)