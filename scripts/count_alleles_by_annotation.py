import argparse
from collections import defaultdict
from cyvcf2 import VCF
import numpy as np
import ray

@ray.remote
def process_chunk(chunk_str, vcf_file, samples, min_depth, polarized):
    vcf_reader = VCF(vcf_file, gts012=True)
    chunk_vcf = vcf_reader(chunk_str)
    allele_counts_type = {sample: defaultdict(int) for sample in samples}
    allele_counts_pred = {sample: defaultdict(int) for sample in samples}
    
    for variant in chunk_vcf:
        gts = variant.gt_types
        depths = variant.format('DP')
        ac = variant.INFO.get('AC', 0)
        an = variant.INFO.get('AN', 0)
        anc_allele = variant.INFO.get("AA","N")
        if isinstance(ac, tuple):
            ac = ac[0] # dealing with multiallelic sites, MAC filter is applied on the first allele
        mac = min([ac, an-ac])
        sift_info = variant.INFO.get('SIFTINFO', '')
        if sift_info == '':
            continue
        splitted_sift = sift_info.split(",")[0].split('|')
        #Allele|Transcript|GeneId|GeneName|Region|VariantType|Ref_Amino_Acid/Alt_AminoAcid|Amino_position|SIFT_score|SIFT_median|SIFT_num_seqs|Allele_Type|SIFT_prediction
        score = splitted_sift[8]
        prediction = splitted_sift[12]
        variant_type = splitted_sift[5]
        for i, sample in enumerate(samples):
            if (depths[i] < min_depth) or (gts[i] == 3):
                continue
            if (not polarized):
                allele_counts_type[sample][variant_type] += 1 * gts[i]
                allele_counts_pred[sample][prediction] += 1 * gts[i]
            else:
                if anc_allele == "N":
                    continue
                if variant.REF == anc_allele:
                    allele_counts_type[sample][variant_type] += 1 * gts[i]
                    allele_counts_pred[sample][prediction] += 1 * gts[i]
                else:
                    allele_counts_type[sample][variant_type] += 1 * (2-gts[i])
                    allele_counts_pred[sample][prediction] += 1 * (2-gts[i])
    
    return allele_counts_type, allele_counts_pred

def compute_allele_counts(vcf_file, chrom, out_file_prefix, min_depth, num_cpus, polarized):
    vcf_reader = VCF(vcf_file)
    
    samples = vcf_reader.samples
    print(samples)
    
    idx = np.where(np.array(vcf_reader.seqnames) == chrom)[0][0]
    first_pos = 1
    print(idx)
    last_pos = vcf_reader.seqlens[idx]

    allele_counts_type = {sample: defaultdict(int) for sample in samples}
    allele_counts_pred = {sample: defaultdict(int) for sample in samples}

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
    futures = [process_chunk.remote(chunk_str, vcf_file, samples, min_depth, polarized) for chunk_str in chunks_str]
    results = ray.get(futures)
    ray.shutdown()

    for chunk_allele_counts_type, chunk_allele_counts_pred in results:
        for sample in samples:
            for variant_type, count in chunk_allele_counts_type[sample].items():
                allele_counts_type[sample][variant_type] += count
            for prediction, count in chunk_allele_counts_pred[sample].items():
                allele_counts_pred[sample][prediction] += count

    with open(out_file_prefix + "type.tsv", 'w') as f:
        f.write("Sample\tChrom\tVariantType\tCount\n")
        for sample in samples:
            for variant_type, count in allele_counts_type[sample].items():
                f.write(f"{sample}\t{chrom}\t{variant_type}\t{count}\n")
    with open(out_file_prefix + "pred.tsv", 'w') as f:
        f.write("Sample\tChrom\tPrediction\tCount\n")
        for sample in samples:
            for prediction, count in allele_counts_pred[sample].items():
                f.write(f"{sample}\t{chrom}\t{prediction}\t{count}\n")

def main():
    parser = argparse.ArgumentParser(description="Compute windowed heterozygosity from a VCF file. Assumes ONE CHROMOSOME per VCF file.")
    parser.add_argument("vcf_file", help="Path to the input VCF file")
    parser.add_argument("out_file_prefix", help="Path to the output file with the allele counts")
    parser.add_argument("chrom", type=str, help="Chromosome to analyze")
    parser.add_argument("--min_depth", type=int, help="Minimum depth to include a variant", default=10)
    parser.add_argument("--num_cpus", type=int, help="Number of CPUs to use", default=6)
    parser.add_argument("--polarized", action="store_true", help="Whether the VCF is polarized")
    args = parser.parse_args()

    compute_allele_counts(args.vcf_file, args.chrom, args.out_file_prefix, args.min_depth, args.num_cpus, args.polarized)

if __name__ == "__main__":
    main()