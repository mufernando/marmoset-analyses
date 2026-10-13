import argparse
from cyvcf2 import VCF, Writer
from taffy.lib import AlignmentReader
import re
import pyfastx
import pybedtools

def swap_alleles(record):
    # Swap REF and ALT
    record.REF, record.ALT = record.ALT[0], [record.REF] # Assumes biallelic
    
    # Swap genotypes, keeping each call in its original haplotype order and phase: the input
    # is phased, so sorting the alleles (and dropping the phase flag) would discard that.
    genotypes = record.genotypes
    for i in range(len(genotypes)):
        if genotypes[i][0] != -1 and genotypes[i][1] != -1:  # Check if genotype is not missing
            genotypes[i] = [1 - genotypes[i][0], 1 - genotypes[i][1], genotypes[i][2]] # third element is the phasing indicator
    record.genotypes = genotypes

    # AC counted the old ALT allele, which is now REF
    ac = record.INFO.get("AC", None)
    an = record.INFO.get("AN", None)
    if ac is not None and an is not None:
        if isinstance(ac, tuple):
            ac = ac[0] # assumes biallelic, as above
        record.INFO["AC"] = an - ac

def get_ref_pos_from_bed_interval(bed_interval):
    fourth_col = bed_interval[3]
    return int(fourth_col.split("-")[-1])

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def parse_ancestral_location(ancestral_location):
    """Accepts 'contig:start-end' or 'contig:start-end:strand' (strand defaults to '+')."""
    fields = ancestral_location.rsplit(":", 2)
    if len(fields) == 3 and fields[2] in ("+", "-", "."):
        chrom, str_start_end, strand = fields
    else:
        chrom, str_start_end = ancestral_location.rsplit(":", 1)
        strand = "+"
    start, end = str_start_end.split("-")
    return chrom, int(start), int(end), strand


def get_ancestral_state(anc_fasta, ancestral_location):
    if ancestral_location is None:
        return "N"
    #print(ancestral_location, flush=True)
    chrom, start, end, strand = parse_ancestral_location(ancestral_location)
    if strand == ".":
        # orientation of this alignment block could not be determined, so the base cannot
        # be read reliably in either orientation
        return "N"
    pos = end
    # pos needs to be 1-based
    base = anc_fasta.fetch(chrom, (pos,pos))
    if strand == "-":
        # the block maps to the ancestor on the minus strand, so the fetched base is the
        # complement of the ancestral allele
        base = base.translate(COMPLEMENT)
    return base

    
def annotate_vcf(input_vcf, ancestor_fasta, output_vcf, swap_ref_alt=False, filter_unpolarizable=False, remove_unpolarizable=False):
    count_unpol = 0
    count_ref_anc = 0
    count_alt_anc = 0
    count_total = 0
    print("Loading input VCF", flush=True)
    vcf_in = VCF(input_vcf)
    vcf_in.add_info_to_header({
        'ID': 'AA',
        'Description': f'Ancestral state at the given position',
        'Type': 'String',
        'Number': '1',
    })
    if filter_unpolarizable:
        vcf_in.add_filter_to_header({
            'ID': 'UNPOL',
            'Description': f'Sites that are not polarizable',
            'Type': 'Flag',
        })
    print("Loading output VCF", flush=True)
    vcf_out = Writer(output_vcf, vcf_in)
    vcf_out.write_header()
    print("Loading ancestral fasta", flush=True)
    anc_fasta = pyfastx.Fasta(ancestor_fasta)
    print("Annotating VCF", flush=True)
    for vcf_record in vcf_in:
        ancestral_state = get_ancestral_state(anc_fasta, vcf_record.INFO.get("ancestral_location"))
        vcf_record.INFO["AA"] = ancestral_state
        count_total += 1
        # lowercase marks low-confidence calls in the ancestral fasta, so compare on case
        upper_state = ancestral_state.upper()
        upper_ref = vcf_record.REF.upper()
        upper_alt = vcf_record.ALT[0].upper()
        if (upper_state != upper_ref) and (upper_state != upper_alt):
            #print(vcf_record.CHROM, vcf_record.POS, ancestral_state, vcf_record.REF, vcf_record.ALT[0], flush=True)
            count_unpol += 1
            if filter_unpolarizable:
                vcf_record.FILTER = ["UNPOL"]  # Set FILTER field to UNPOL
            if not remove_unpolarizable:
                vcf_out.write_record(vcf_record)
        else:
            if upper_state == upper_ref:
                count_ref_anc += 1
            elif upper_state == upper_alt:
                count_alt_anc += 1
                if swap_ref_alt:
                    swap_alleles(vcf_record)
            vcf_out.write_record(vcf_record)
    vcf_out.close()
    vcf_in.close()
    return count_unpol, count_ref_anc, count_alt_anc, count_total

def main():
    parser = argparse.ArgumentParser(description='Annotate VCF with ancestral states given an ancestral fasta and a bed file that converts the positions to ancestral coordinates. Assumes one chromosome per VCF and BED files. VCF and BED files must be sorted by position.')
    parser.add_argument('input_vcf', help='Input VCF file. Assumes biallelic.')
    parser.add_argument('ancestor_fasta', help='Path to the FASTA file with the ancestral genome')
    parser.add_argument('output_vcf', help='Output VCF file')
    parser.add_argument('--swap_ref_alt', action='store_true', help='Swap the REF and ALT alleles at the polarizable sites. Default: False')
    parser.add_argument('--filter_unpolarizable', action='store_true', help='Add a filter to the VCF file to mark unpolarizable sites. Default: False')
    parser.add_argument('--remove_unpolarizable', action='store_true', help='Removes unpolarizable sites, as defined by sites where the ancestral state is not REF or ALT. Default: False')
    args = parser.parse_args()
    print(args)
    count_unpol, count_ref_anc, count_alt_anc, count_total = annotate_vcf(args.input_vcf, args.ancestor_fasta, args.output_vcf, args.swap_ref_alt, args.filter_unpolarizable, args.remove_unpolarizable)
    print(f"Count of unpolarizable sites: {count_unpol}")
    print(f"Count of sites with REF ancestral state: {count_ref_anc}")
    print(f"Count of sites with ALT ancestral state: {count_alt_anc}")
    print(f"Total count of sites: {count_total}")

if __name__ == '__main__':
    main()