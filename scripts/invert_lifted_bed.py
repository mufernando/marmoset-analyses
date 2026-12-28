"""
Invert a halLiftover BED so it is keyed on reference coordinates, recording the
orientation of each ancestral contig.
Input  (halLiftover output): anc_contig  anc_start  anc_end  refchrom:refstart-refend
Output (this script):        refchrom  refstart  refend  anc_contig:anc_start-anc_end:strand
"""
import argparse
from collections import defaultdict


def parse_line(line):
    anc_contig, anc_start, anc_end, ref_location = line.split()
    ref_chrom, str_start_end = ref_location.rsplit(":", 1)
    ref_start, ref_end = str_start_end.split("-")
    return anc_contig, int(anc_start), int(anc_end), ref_chrom, int(ref_start), int(ref_end)


def infer_contig_strands(bed_file):
    """Return {anc_contig: '+'|'-'|'.'}; '.' when a contig has too few sites to call."""
    positions = defaultdict(list)
    with open(bed_file) as fh:
        for line in fh:
            anc_contig, anc_start, _, _, ref_start, _ = parse_line(line)
            positions[anc_contig].append((ref_start, anc_start))

    strands = {}
    for anc_contig, pairs in positions.items():
        if len(pairs) < 2:
            strands[anc_contig] = "."
            continue
        pairs.sort()
        increasing = sum(1 for i in range(1, len(pairs)) if pairs[i][1] > pairs[i - 1][1])
        decreasing = sum(1 for i in range(1, len(pairs)) if pairs[i][1] < pairs[i - 1][1])
        if increasing == decreasing:
            strands[anc_contig] = "."
        else:
            strands[anc_contig] = "+" if increasing > decreasing else "-"
    return strands


def invert(bed_file, out_file):
    strands = infer_contig_strands(bed_file)
    site_counts = defaultdict(int)
    with open(bed_file) as fh, open(out_file, "w") as out:
        for line in fh:
            anc_contig, anc_start, anc_end, ref_chrom, ref_start, ref_end = parse_line(line)
            strand = strands[anc_contig]
            site_counts[strand] += 1
            out.write(f"{ref_chrom}\t{ref_start}\t{ref_end}\t{anc_contig}:{anc_start}-{anc_end}:{strand}\n")

    contig_counts = defaultdict(int)
    for strand in strands.values():
        contig_counts[strand] += 1
    total_sites = sum(site_counts.values())
    print(f"Ancestral contigs: {len(strands)} "
          f"(plus: {contig_counts['+']}, minus: {contig_counts['-']}, uncallable: {contig_counts['.']})")
    for strand in ("+", "-", "."):
        pct = 100 * site_counts[strand] / total_sites if total_sites else 0
        print(f"  sites on '{strand}' contigs: {site_counts[strand]} ({pct:.1f}%)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("lifted_bed", help="halLiftover output BED (bedType 4)")
    parser.add_argument("out_bed", help="Inverted BED, keyed on reference coordinates")
    args = parser.parse_args()
    invert(args.lifted_bed, args.out_bed)


if __name__ == "__main__":
    main()
