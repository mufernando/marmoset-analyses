import sys
import argparse
from cyvcf2 import VCF, Writer

def remove_snp_clusters(vcf_file, output_file, reject_file, distance):
    vcf = VCF(vcf_file)
    vcf_out = Writer(output_file, vcf)
    vcf_reject = Writer(reject_file, vcf) if reject_file is not None else None

    def emit(record, drop):
        if drop:
            if vcf_reject is not None:
                vcf_reject.write_record(record)
        else:
            vcf_out.write_record(record)

    # A record belongs to a cluster if it is within `distance` of *either*
    # neighbour, so we can only decide about a record once we have seen the
    # next one. Keep a one-record lookbehind plus whether that record was
    # already clustered with the record before it.
    prev_record = None
    prev_clustered = False

    for record in vcf:
        clustered = (
            prev_record is not None
            and record.CHROM == prev_record.CHROM
            and record.POS - prev_record.POS <= distance
        )
        if prev_record is not None:
            emit(prev_record, prev_clustered or clustered)
        prev_clustered = clustered
        prev_record = record

    # Last record (also covers the single-record case, where it is never clustered)
    if prev_record is not None:
        emit(prev_record, prev_clustered)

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