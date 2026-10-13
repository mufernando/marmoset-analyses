import argparse
from collections import defaultdict
from cyvcf2 import VCF
import numpy as np
import ray

@ray.remote
def process_chunk(chunk_str, vcf_file, samples, min_depth, polarized, min_mac):
    vcf_reader = VCF(vcf_file, gts012=True)
    chunk_vcf = vcf_reader(chunk_str)
    allele_counts_type = {sample: defaultdict(int) for sample in samples}
    allele_counts_pred = {sample: defaultdict(int) for sample in samples}
    het_counts_type = {sample: defaultdict(int) for sample in samples}
    het_counts_pred = {sample: defaultdict(int) for sample in samples}
    hom_counts_type = {sample: defaultdict(int) for sample in samples}
    hom_counts_pred = {sample: defaultdict(int) for sample in samples}
    site_stats = defaultdict(int)

    for variant in chunk_vcf:
        gts = variant.gt_types
        depths = variant.format('DP')
        ac = variant.INFO.get('AC', 0)
        an = variant.INFO.get('AN', 0)
        anc_allele = variant.INFO.get("AA","N")
        if isinstance(ac, tuple):
            ac = ac[0] # dealing with multiallelic sites, MAC filter is applied on the first allele
        mac = min([ac, an-ac])
        if mac < min_mac:
            continue
        sift_info = variant.INFO.get('SIFTINFO', '')
        if sift_info == '':
            continue
        splitted_sift = sift_info.split(",")[0].split('|')
        #Allele|Transcript|GeneId|GeneName|Region|VariantType|Ref_Amino_Acid/Alt_AminoAcid|Amino_position|SIFT_score|SIFT_median|SIFT_num_seqs|Allele_Type|SIFT_prediction
        score = splitted_sift[8]
        prediction = splitted_sift[12]
        variant_type = splitted_sift[5]

        if polarized:
            # the ancestral fasta is soft-masked: lowercase marks low-confidence calls
            anc_allele = anc_allele.upper()
            ref = variant.REF.upper()
            alts = [alt.upper() for alt in variant.ALT]
            if anc_allele == "N":
                site_stats["skipped_no_ancestral_state"] += 1
                continue
            if anc_allele != ref and anc_allele not in alts:
                # Ancestor carries a third allele: both observed alleles are derived, so unpolarizable.
                site_stats["skipped_ancestor_is_third_allele"] += 1
                continue
            # derived allele == ALT unless the site is polarized and REF is the derived allele
            derived_is_alt = (anc_allele == ref)
        else:
            derived_is_alt = True
        site_stats["counted"] += 1

        for i, sample in enumerate(samples):
            if (depths[i] < min_depth) or (gts[i] == 3):
                continue
            dosage = gts[i] if derived_is_alt else (2 - gts[i])
            allele_counts_type[sample][variant_type] += dosage
            allele_counts_pred[sample][prediction] += dosage
            if gts[i] == 1:
                het_counts_type[sample][variant_type] += 1
                het_counts_pred[sample][prediction] += 1
            elif dosage == 2:
                hom_counts_type[sample][variant_type] += 1
                hom_counts_pred[sample][prediction] += 1

    return (allele_counts_type, allele_counts_pred,
            het_counts_type, het_counts_pred,
            hom_counts_type, hom_counts_pred,
            site_stats)

def compute_allele_counts(vcf_file, chrom, out_file_prefix, min_depth, num_cpus, polarized, min_mac):
    vcf_reader = VCF(vcf_file)

    samples = vcf_reader.samples
    print(samples)

    idx = np.where(np.array(vcf_reader.seqnames) == chrom)[0][0]
    first_pos = 1
    print(idx)
    last_pos = vcf_reader.seqlens[idx]

    allele_counts_type = {sample: defaultdict(int) for sample in samples}
    allele_counts_pred = {sample: defaultdict(int) for sample in samples}
    het_counts_type = {sample: defaultdict(int) for sample in samples}
    het_counts_pred = {sample: defaultdict(int) for sample in samples}
    hom_counts_type = {sample: defaultdict(int) for sample in samples}
    hom_counts_pred = {sample: defaultdict(int) for sample in samples}

    vcf_reader = VCF(vcf_file)

    chunk_size = 10_000_000
    chunk_windows = []
    for start in range(first_pos, last_pos + 1, chunk_size):
        end = min(start + chunk_size, last_pos)
        chunk_windows.append((start, end))
        if end == last_pos:
            break
    print(chunk_windows)
    chunks_str  = [f"{chrom}:{start}-{end}" for start, end in chunk_windows]


    # Process each chunk in parallel
    ray.init(num_cpus=num_cpus)
    futures = [process_chunk.remote(chunk_str, vcf_file, samples, min_depth, polarized, min_mac) for chunk_str in chunks_str]
    results = ray.get(futures)
    ray.shutdown()

    site_stats = defaultdict(int)
    for (chunk_allele_counts_type, chunk_allele_counts_pred,
         chunk_het_counts_type, chunk_het_counts_pred,
         chunk_hom_counts_type, chunk_hom_counts_pred,
         chunk_site_stats) in results:
        for key, count in chunk_site_stats.items():
            site_stats[key] += count
        for sample in samples:
            for variant_type, count in chunk_allele_counts_type[sample].items():
                allele_counts_type[sample][variant_type] += count
            for prediction, count in chunk_allele_counts_pred[sample].items():
                allele_counts_pred[sample][prediction] += count
            for variant_type, count in chunk_het_counts_type[sample].items():
                het_counts_type[sample][variant_type] += count
            for prediction, count in chunk_het_counts_pred[sample].items():
                het_counts_pred[sample][prediction] += count
            for variant_type, count in chunk_hom_counts_type[sample].items():
                hom_counts_type[sample][variant_type] += count
            for prediction, count in chunk_hom_counts_pred[sample].items():
                hom_counts_pred[sample][prediction] += count

    total_sites = sum(site_stats.values())
    print(f"Sites considered (SIFT-annotated, passing MAC filter): {total_sites}")
    for key in sorted(site_stats):
        print(f"  {key}: {site_stats[key]} ({100*site_stats[key]/total_sites:.1f}%)" if total_sites else f"  {key}: {site_stats[key]}")

    with open(out_file_prefix + "type.tsv", 'w') as f:
        f.write("Sample\tChrom\tVariantType\tAlleleCount\tHetCount\tHomCount\n")
        for sample in samples:
            categories = set(allele_counts_type[sample]) | set(het_counts_type[sample]) | set(hom_counts_type[sample])
            for variant_type in categories:
                ac = allele_counts_type[sample].get(variant_type, 0)
                het = het_counts_type[sample].get(variant_type, 0)
                hom = hom_counts_type[sample].get(variant_type, 0)
                f.write(f"{sample}\t{chrom}\t{variant_type}\t{ac}\t{het}\t{hom}\n")
    with open(out_file_prefix + "pred.tsv", 'w') as f:
        f.write("Sample\tChrom\tPrediction\tAlleleCount\tHetCount\tHomCount\n")
        for sample in samples:
            categories = set(allele_counts_pred[sample]) | set(het_counts_pred[sample]) | set(hom_counts_pred[sample])
            for prediction in categories:
                ac = allele_counts_pred[sample].get(prediction, 0)
                het = het_counts_pred[sample].get(prediction, 0)
                hom = hom_counts_pred[sample].get(prediction, 0)
                f.write(f"{sample}\t{chrom}\t{prediction}\t{ac}\t{het}\t{hom}\n")

def main():
    parser = argparse.ArgumentParser(description="Compute windowed heterozygosity from a VCF file. Assumes ONE CHROMOSOME per VCF file.")
    parser.add_argument("vcf_file", help="Path to the input VCF file")
    parser.add_argument("out_file_prefix", help="Path to the output file with the allele counts")
    parser.add_argument("chrom", type=str, help="Chromosome to analyze")
    parser.add_argument("--min_depth", type=int, help="Minimum depth to include a variant", default=10)
    parser.add_argument("--num_cpus", type=int, help="Number of CPUs to use", default=6)
    parser.add_argument("--polarized", action="store_true", help="Whether the VCF is polarized")
    parser.add_argument("--min_mac", type=int, help="Minimum minor allele count to include a variant", default=0)
    args = parser.parse_args()

    compute_allele_counts(args.vcf_file, args.chrom, args.out_file_prefix, args.min_depth, args.num_cpus, args.polarized, args.min_mac)

if __name__ == "__main__":
    main()
