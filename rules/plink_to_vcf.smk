# list should name the files of one plink dataset
paths = read_list(config['target_file_list'])
prefixes = {os.path.splitext(p)[0] for p in paths}
if len(prefixes) != 1:
    sys.exit("ERROR: PLINK input must be a single dataset")
PLINK_PREFIX = prefixes.pop()

if any(p.endswith((".ped", ".map")) for p in paths):
    PLINK_FLAG = "--pedmap"
    PLINK_FILES = [PLINK_PREFIX + ext for ext in [".ped", ".map"]]
else:
    PLINK_FLAG = "--bfile"
    PLINK_FILES = [PLINK_PREFIX + ext for ext in [".bed", ".bim", ".fam"]]

rule plink_to_vcf:
    input:
        plink_files = PLINK_FILES
    output:
        vcf = "results/inputs/target.plink.vcf.gz"
    params:
        flag = PLINK_FLAG,
        prefix = PLINK_PREFIX,
        ref_fa = config['refgen'][config['refs']]['fasta'],
        chr_map = config.get('chr_rename_map', ""),
        raw_prefix = "results/inputs/target.plink.raw"
    threads: 4
    resources:
        time = 120,
        mem_mb = 16000
    shell:
        '''
            plink2 {params.flag} {params.prefix} \
                --chr-set 38 \
                --fa {params.ref_fa} --ref-from-fa force \
                --export vcf bgz id-paste=iid \
                --output-chr chrM \
                --threads {threads} \
                --out {params.raw_prefix}
            if [ -n "{params.chr_map}" ]; then
                bcftools annotate --rename-chrs {params.chr_map} -Oz -o {output.vcf} {params.raw_prefix}.vcf.gz
            else
                mv {params.raw_prefix}.vcf.gz {output.vcf}
            fi
            rm -f {params.raw_prefix}.vcf.gz {params.raw_prefix}.log
        '''
