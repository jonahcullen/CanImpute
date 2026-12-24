rule vcf_to_gl:
    input:
        vcf = GT_VCF
    output:
        vcf = "results/inputs/target.pl.vcf.gz",
        index = "results/inputs/target.pl.vcf.gz.csi"
    params:
        phred = config.get('gt_error_phred', 30)
    threads: 2
    resources:
        time = 120,
        mem_mb = 8000
    shell:
        '''
            bcftools view -m2 -M2 {input.vcf} \
                | python {workflow.basedir}/scripts/gt_to_pl.py -p {params.phred} \
                | bcftools view -Oz -o {output.vcf}
            bcftools index {output.vcf}
        '''
