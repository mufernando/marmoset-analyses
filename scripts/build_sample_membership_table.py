import polars as pl, os, glob, re
os.chdir("/mnt/scratch/rodrigmu/marmoset-analyses")
N = "mcc-838-fixed"

def norm(s):
    # the t2t / joanna2 panel VCFs spell Joanna's seq ids with an underscore
    s = re.sub(r"^(NEX\d)_", r"\1-", s)
    # MCC ids are 5 digits zero-padded everywhere (prime_subjects, genomics,
    # dnm.smk's zfill(5)) EXCEPT in the MCC_838 VCF header, which carries a bare
    # MCC1199. recoded_demo.tsv holds both spellings as duplicate rows for the
    # same animal. Pad 4-digit ids so the two collapse; MCC11199 is a different
    # animal (Rochester/NIMH) and is already 5 digits, so it is untouched.
    s = re.sub(r"^MCC(\d{4})$", lambda m: "MCC0" + m.group(1), s)
    return s

def rd(p):
    """Read a one-column sample list; returns a set of normalized ids."""
    if not os.path.exists(p): return set()
    with open(p) as f:
        return {norm(l.strip().split("\t")[0]) for l in f if l.strip()}

# ---- universe -------------------------------------------------------------
vcf838 = rd(f"output/vcfs/samples_{N}.tsv")   # rd() normalizes
joanna = pl.read_csv("data/meta/joanna_metadata.tsv", separator="\t")
joanna_seq = {norm(x) for x in joanna["seq_id"].to_list()}
# individuals that appear only in downstream analyses, not in the two source lists
extra = {
    "Baguette": "T2T",         # T2T assembly individual, mcc-refpanel-and-t2t panel only
    "Maisie":   "T2T",
}
universe = sorted(vcf838 | joanna_seq | set(extra))

# ids whose spelling in the MCC_838 VCF header differs from the canonical one
alias = {"MCC01199": "MCC1199 (spelling used in the MCC_838 VCF header)"}

# ---- metadata -------------------------------------------------------------
demo = pl.read_csv("data/meta/recoded_demo.tsv", separator="\t", infer_schema_length=100000)
src = {norm(i): v for i, v in zip(demo["id"].to_list(), demo["recoded_source"].to_list())}
jmap = {norm(r["seq_id"]): r for r in joanna.iter_rows(named=True)}

# ---- sample sets ----------------------------------------------------------
S = {}
S["all_vcf838"]        = vcf838
S["highcov"]           = rd(f"output/mosdepth/high_coverage_samples_{N}.txt")
S["lowcov"]            = rd(f"output/mosdepth/low_coverage_samples_{N}.txt")
S["ref_panel"]         = rd(f"output/ssets/highcov_notchimeric_samples_{N}.txt")
S["unrelated"]         = rd(f"output/refpanel/unrelated-samples_{N}.txt")
S["pca_downsampled"]   = rd(f"output/refpanel/downsampled-samples_{N}.txt")
S["chimeric"]          = rd(f"output/ssets/chimeric_samples_{N}.txt")
S["chimeric_highcov"]  = rd(f"output/ssets/chimeric_highcov_samples_{N}.txt")
S["samn"]              = rd(f"output/ssets/samn_samples_{N}.txt")
S["outgroup_highcov"]  = rd(f"output/ssets/sister-species_samples_{N}.txt")
S["trio"]              = rd(f"output/ssets/trio_samples_{N}.txt")
S["glimpse_imputed"]   = rd(f"output/glimpse/imputed_samples_{N}.txt")
S["imputation_test"]   = rd("output/refpanel/imputation_test_samples.txt")
S["moments_CIEA_NEPRC"]= rd("output/moments/win-4000000/popfile/CIEA-NEPRC.pop")

# momentsLD is a 2-pop analysis; keep the CIEA / NEPRC label from the popfile.
# Both window sizes (4Mb, 20Mb) use an identical popfile, so either one will do.
moments_pop = {}
_mp = "output/moments/win-4000000/popfile/CIEA-NEPRC.pop"
if os.path.exists(_mp):
    for line in open(_mp):
        if line.strip():
            sid, pop = line.rstrip("\n").split("\t")[:2]
            moments_pop[norm(sid)] = pop
S["panel_t2t"]         = rd(f"output/mcc-refpanel-and-t2t/vcfs/samples_mcc-refpanel-and-t2t.tsv")
S["panel_joanna2"]     = rd(f"output/mcc-refpanel-and-joanna2/vcfs/samples_mcc-refpanel-and-joanna2.tsv")

# ANGSD: bam list holds paths -> sample = basename without .cram
angsd_bams = {os.path.basename(p).replace(".cram","")
              for p in rd("output/angsd_newest/bam/bam_list.txt")}
S["angsd"] = angsd_bams
angsd_pop = {}
for p in glob.glob("output/angsd_newest/bam/*_list.txt"):
    pop = os.path.basename(p).replace("_list.txt","")
    if pop in ("bam","bam_list_with_meta"): continue
    for b in rd(p):
        angsd_pop[os.path.basename(b).replace(".cram","")] = pop

# SMC / GONE groups
smc_cluster, smc_pop = {}, {}
for p in glob.glob(f"output/refpanel/smc/cluster-*_samples_{N}.txt"):
    c = os.path.basename(p).split("_")[0].replace("cluster-","")
    for s in rd(p): smc_cluster[s] = c
for p in glob.glob(f"output/refpanel/smc/pop-*_samples_{N}.txt"):
    c = os.path.basename(p).split("_")[0].replace("pop-","")
    for s in rd(p): smc_pop[s] = c

# dadi pairs (only the double-dash files are the current naming)
dadi = {}
for p in glob.glob(f"output/refpanel/dadi/*--*_{N}_samples.txt"):
    pair = os.path.basename(p).split(f"_{N}")[0]
    for s in rd(p): dadi.setdefault(s, []).append(pair)

# Ultima sequencing: 28 animals have an Ultima CRAM, but only 24 of them form the 8
# complete trios dnm.smk calls on (MCC12373 / MCC12385 and their sires MCC05633 /
# MCC05639 are stranded because the dams were never sequenced on Ultima). Flag the
# sequencing itself separately from the DNM trio membership.
ULTIMA_CRAM_DIR = "/home/groups/ConradLab/gscratch/nhp_wgs/ultima/terra/crams"
S["ultima_sequenced"] = {norm(os.path.basename(c)[:-5])
                         for c in glob.glob(f"{ULTIMA_CRAM_DIR}/*.cram")}

# DNM trios -- only the QC-passing ("good_samples") trios from dnms_v2.ipynb, one file per
# sequencing run: dnm_good_trios.tsv (Illumina) and dnm_good_trios_ultima.tsv (Ultima).
# Regenerate both by rerunning the "Persist the QC-passing trios" cell in dnms_v2.ipynb.
good = pl.read_csv("output/meta/dnm_good_trios.tsv", separator="\t")
probands = {norm(x) for x in good["PROBAND"].to_list()}
parents = set()
for c in ("sire", "dam"):
    parents |= {norm(x) for x in good[c].to_list() if x}

good_ultima = (pl.read_csv("output/meta/dnm_good_trios_ultima.tsv", separator="\t")
              if os.path.exists("output/meta/dnm_good_trios_ultima.tsv") else None)
probands_ultima = {norm(x) for x in good_ultima["PROBAND"].to_list()} if good_ultima is not None else set()
parents_ultima = set()
if good_ultima is not None:
    for c in ("sire", "dam"):
        parents_ultima |= {norm(x) for x in good_ultima[c].to_list() if x}

# ---- assemble -------------------------------------------------------------
rows = []
for s in universe:
    j = jmap.get(s)
    rows.append({
        "sample_id":        s,
        "alt_id":           j["sample_id"] if j else alias.get(s, ""),
        "cohort":           extra.get(s, "Joanna" if j else "MCC_838"),
        "species":          (j["spp_id"] if j else "Callithrix jacchus"),
        "source":           (j["spp_loc"] if j else src.get(s, "")),
        "in_mcc838_vcf":            s in S["all_vcf838"],
        "high_coverage":            s in S["highcov"],
        "low_coverage":             s in S["lowcov"],
        "ref_panel":                s in S["ref_panel"],
        "unrelated_highcov":        s in S["unrelated"],
        "pca_downsampled":          s in S["pca_downsampled"],
        "smc_cluster":              smc_cluster.get(s, ""),
        "smc_gone_pop":             smc_pop.get(s, ""),
        "dadi_pairs":               ";".join(sorted(dadi.get(s, []))),
        "moments_CIEA_NEPRC":       s in S["moments_CIEA_NEPRC"],
        "moments_pop":              moments_pop.get(s, ""),
        "angsd":                    s in S["angsd"],
        "angsd_pop":                angsd_pop.get(s, ""),
        "glimpse_imputed":          s in S["glimpse_imputed"],
        "imputation_test":          s in S["imputation_test"],
        "outgroup_highcov":         s in S["outgroup_highcov"],
        "trio_samples":             s in S["trio"],
        "dnm_proband":              s in probands,
        "dnm_parent":               s in parents,
        "ultima_sequenced":         s in S["ultima_sequenced"],
        "dnm_proband_ultima":       s in probands_ultima,
        "dnm_parent_ultima":        s in parents_ultima,
        "chimeric":                 s in S["chimeric"],
        "chimeric_highcov":         s in S["chimeric_highcov"],
        "samn_external":            s in S["samn"],
        "panel_t2t":                s in S["panel_t2t"],
        "panel_joanna2":            s in S["panel_joanna2"],
    })

df = pl.DataFrame(rows)
df.write_csv("output/meta/sample_membership_table.tsv", separator="\t")
print(df.shape)
# summary counts
flags = [c for c,d in zip(df.columns, df.dtypes) if d == pl.Boolean]
for c in flags:
    print(f"{c:24s} {df[c].sum()}")
print("--- categorical ---")
for c in ["smc_cluster","smc_gone_pop","angsd_pop","moments_pop","cohort"]:
    print(c, df[c].value_counts().sort("count", descending=True).to_dicts())
