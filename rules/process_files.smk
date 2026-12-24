paths = read_list(config['target_file_list'])

# pair each R1 with its R2 by swapping the 1 for a 2
SAMPLES = {}
for r1 in paths:
    name = os.path.basename(r1)
    if "_R1" in name:
        sample = name.split("_R1")[0]
        r2 = r1.replace("_R1", "_R2")
    elif "_1." in name:
        sample = name.split("_1.")[0]
        r2 = r1.replace("_1.", "_2.")
    else:
        continue
    if r2 not in paths:
        sys.exit(f"ERROR: no mate found for {r1}")
    if sample in SAMPLES:
        sys.exit(f"ERROR: more than one FASTQ pair for {sample}, merge lanes first")
    SAMPLES[sample] = (r1, r2)

if len(paths) != 2 * len(SAMPLES):
    sys.exit("ERROR: some FASTQs are not part of an R1/R2 pair")

# the reference needs a bwa index next to it
rule align:
    input:
        r1 = lambda wildcards: SAMPLES[wildcards.sample][0],
        r2 = lambda wildcards: SAMPLES[wildcards.sample][1]
    output:
        bam = "results/inputs/{sample}.bam",
        bai = "results/inputs/{sample}.bam.bai"
    wildcard_constraints:
        sample = r"[^/]+"
    params:
        ref_fa = config['refgen'][config['refs']]['fasta'],
        rg = lambda wildcards: r"@RG\tID:{0}\tSM:{0}\tPL:ILLUMINA".format(wildcards.sample)
    threads: 8
    resources:
        time = 720,
        mem_mb = 32000
    shell:
        '''
            bwa mem -t {threads} -R '{params.rg}' {params.ref_fa} {input.r1} {input.r2} \
                | samtools sort -@ {threads} -o {output.bam} -
            samtools index {output.bam}
        '''

rule make_bam_list:
    input:
        bams = expand("results/inputs/{sample}.bam", sample = sorted(SAMPLES))
    output:
        bam_list = "results/inputs/bams.list"
    run:
        with open(output.bam_list, "w") as out:
            for bam in input.bams:
                out.write(os.path.abspath(bam) + "\n")
