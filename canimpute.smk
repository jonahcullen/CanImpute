import os
import sys
import gzip
import itertools

singularity: config['sif']

# only autosomes are supported, males have a single copy of most of chrX and it would be imputed as diploid
for chrom in config['refgen'][config['refs']]['chroms']:
    if str(chrom).lower() in ["chrx", "x", "chr39", "39"]:
        sys.exit(f"ERROR: {chrom} is not supported, CanImpute only imputes autosomes (chr1-chr38)")

def read_list(path):
    with open(path) as f:
        return [line.strip() for line in f if line.strip()]

FILE_TYPES = {
    "FASTQ": (".fastq", ".fq", ".fastq.gz", ".fq.gz"),
    "BAM": (".bam", ".cram", ".sam"),
    "VCF": (".vcf", ".vcf.gz", ".vcf.bgz", ".bcf"),
    "PLINK": (".bed", ".bim", ".fam", ".ped", ".map")
}

def get_file_type(line):
    # bam lists can have a sample name in a second column, so only look at the path
    path = line.split()[0]
    for file_type, extensions in FILE_TYPES.items():
        if path.endswith(extensions):
            return file_type
    sys.exit(f"ERROR: unrecognized file type in sample files: {path}")

file_types = {get_file_type(line) for line in read_list(config['target_file_list'])}
if len(file_types) == 0:
    sys.exit("ERROR: target_file_list is empty")
if len(file_types) > 1:
    sys.exit("ERROR: mixed file types in target samples")
file_type = file_types.pop()

def vcf_gl_field(path):
    """returns PL or GL if the vcf/bcf header declares it, otherwise None"""
    with open(path, "rb") as f:
        gzipped = f.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rb") if gzipped else open(path, "rb")) as f:
        if f.peek(3)[:3] == b"BCF":
            f.read(5)
            header = f.read(int.from_bytes(f.read(4), "little")).decode()
        else:
            header = "".join(line.decode() for line in itertools.takewhile(lambda l: l.startswith(b"#"), f))
    for field in ["PL", "GL"]:
        if f"##FORMAT=<ID={field}," in header:
            return field
    return None

# bams/crams (or fastqs aligned to bams) go to glimpse as a list, vcfs go in with their likelihoods
if file_type == "BAM":
    include: "rules/clean_bam_list.smk"
    TARGET_KIND = "BAM"
    TARGET_FILE = "results/inputs/bams.list"
elif file_type == "FASTQ":
    include: "rules/process_files.smk"
    TARGET_KIND = "BAM"
    TARGET_FILE = "results/inputs/bams.list"
else:
    TARGET_KIND = "VCF"
    if file_type == "PLINK":
        include: "rules/plink_to_vcf.smk"
        GT_VCF = "results/inputs/target.plink.vcf.gz"
        GL_FIELD = None
    else:
        vcf_paths = read_list(config['target_file_list'])
        if len(vcf_paths) != 1:
            sys.exit("ERROR: VCF input must be a single multi-sample file")
        GT_VCF = vcf_paths[0]
        GL_FIELD = vcf_gl_field(GT_VCF)
    # genotype calls only, so make PL from them
    if GL_FIELD is None:
        include: "rules/vcf_to_gl.smk"
        TARGET_FILE = "results/inputs/target.pl.vcf.gz"
        GL_FIELD = "PL"
    else:
        TARGET_FILE = GT_VCF

rule all:
    input:
        glimpse_stages = expand("results/glimpse/{ref}/{ref}.{stage}.glimpse_imputed.vcf.gz",
            ref = config['refs'],
            stage = ["unfiltered", "filtered"])

include: "rules/glimpse_process.smk"