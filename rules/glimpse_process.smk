def parse_chunks(chunks_file):
    """Returns a dict of chunk_id:(input_region, output_region)"""
    chunks = {}
    with open(chunks_file) as f:
        for line in f:
            fields = line.split()
            chunks[fields[0]] = (fields[2], fields[3])
    return chunks

def split_output_name(prefix, input_region):
    """Returns the name GLIMPSE2_split_reference gives its output, prefix_chrom_start_end.bin"""
    chrom, coords = input_region.rsplit(":", 1)
    start, end = coords.split("-")
    return f"{prefix}_{chrom}_{start}_{end}.bin"

def get_chunk_ids(wildcards):
    """The chunks file is the output of chunk_reference named chunked_chrom, get it here and strip the first row as chunk names"""
    chunks_file = checkpoints.chunk_reference.get(**wildcards).output.chunked_chrom
    return list(parse_chunks(chunks_file).keys())

IMPUTE_RESOURCES = config.get('impute_chunk', {})

# need to convert our existing linkage map to one that fits the actual linkage map format expected by glimpse2
rule convert_link_map:
    output:
        chrom_link_map = "results/glimpse/{ref}/{chrom}/{ref}.{chrom}.link.map"
    params:
        linkage_map = lambda wildcards: config['link_map'][wildcards.ref]
    threads: 1
    resources:
        time = 60,
        mem_mb = 4000
    shell:
        '''
            python {workflow.basedir}/scripts/convert_link_map.py -i {params.linkage_map} -o {output.chrom_link_map} -r {wildcards.chrom}
        '''

checkpoint chunk_reference:
    input:
        chrom_link_map = "results/glimpse/{ref}/{chrom}/{ref}.{chrom}.link.map",
        phased_pop = lambda wildcards: config['refgen'][wildcards.ref]['phased_pop']
    output:
        chunked_chrom = "results/glimpse/{ref}/{chrom}/chunks.{ref}.{chrom}.tsv"
    threads: 4
    resources:
        time = 120,
        mem_mb = 16000
    shell:
        '''
            GLIMPSE2_chunk \
                --input {input.phased_pop} \
                --region {wildcards.chrom} \
                --map {input.chrom_link_map} \
                --window-mb 4.0 \
                --buffer-mb 0.5 \
                --threads {threads} \
                --sequential \
                --output {output.chunked_chrom}.raw.tsv
            python {workflow.basedir}/scripts/fix_chunk_triple_overlap.py \
                -i {output.chunked_chrom}.raw.tsv \
                -o {output.chunked_chrom}
            rm {output.chunked_chrom}.raw.tsv
        '''

# we have to do a lot of funky magic here, getting the name that will actually be output and renaming it to something sensible, so that later rules can just use the chunk id
rule split_reference:
    input:
        chunks_file = "results/glimpse/{ref}/{chrom}/chunks.{ref}.{chrom}.tsv",
        chrom_link_map = "results/glimpse/{ref}/{chrom}/{ref}.{chrom}.link.map",
        phased_pop = lambda wildcards: config['refgen'][wildcards.ref]['phased_pop']
    output:
        binary_ref = "results/glimpse/{ref}/{chrom}/split/binary_ref.{ref}.{chrom}.{chunk_id}.bin"
    params:
        input_region = lambda wildcards, input: parse_chunks(input.chunks_file)[wildcards.chunk_id][0],
        output_region = lambda wildcards, input: parse_chunks(input.chunks_file)[wildcards.chunk_id][1],
        prefix = "results/glimpse/{ref}/{chrom}/split/binary_ref.{ref}.{chrom}.{chunk_id}",
        glimpse_output = lambda wildcards, input: split_output_name(
            "results/glimpse/{ref}/{chrom}/split/binary_ref.{ref}.{chrom}.{chunk_id}".format(**wildcards),
            parse_chunks(input.chunks_file)[wildcards.chunk_id][0])
    threads: 4
    resources:
        time = 120,
        mem_mb = 16000
    shell:
        '''
            GLIMPSE2_split_reference \
                --reference {input.phased_pop} \
                --map {input.chrom_link_map} \
                --input-region {params.input_region} \
                --output-region {params.output_region} \
                --threads {threads} \
                --output {params.prefix}
            mv {params.glimpse_output} {output.binary_ref}
        '''

# we don't need the genetic map because it's written into the binary reference file, same for input/output regions
rule impute_chunk:
    input:
        binary_ref = "results/glimpse/{ref}/{chrom}/split/binary_ref.{ref}.{chrom}.{chunk_id}.bin",
        target_file = TARGET_FILE
    output:
        imputed_chunk = temp("results/glimpse/{ref}/{chrom}/imputed/imputed.{ref}.{chrom}.{chunk_id}.bcf"),
        imputed_chunk_index = temp("results/glimpse/{ref}/{chrom}/imputed/imputed.{ref}.{chrom}.{chunk_id}.bcf.csi")
    params:
        target_args = lambda wildcards, input: (
            f"--bam-list {input.target_file} --fasta {config['refgen'][wildcards.ref]['fasta']}"
            if TARGET_KIND == "BAM"
            else f"--input-gl {input.target_file} --impute-reference-only-variants" + (" --input-field-gl" if GL_FIELD == "GL" else ""))
    threads: IMPUTE_RESOURCES.get('threads', 16)
    resources:
        time = IMPUTE_RESOURCES.get('time', 1440),
        mem_mb = IMPUTE_RESOURCES.get('mem_mb', 128000)
    shell:
        '''
            GLIMPSE2_phase \
                {params.target_args} \
                --reference {input.binary_ref} \
                --threads {threads} \
                --output {output.imputed_chunk}
        '''

rule ligate_single_chrom:
    input:
        imputed_chunks = lambda wildcards: expand("results/glimpse/{ref}/{chrom}/imputed/imputed.{ref}.{chrom}.{chunk_id}.bcf", ref=wildcards.ref, chrom=wildcards.chrom, chunk_id=get_chunk_ids(wildcards)),
        imputed_chunk_index = lambda wildcards: expand("results/glimpse/{ref}/{chrom}/imputed/imputed.{ref}.{chrom}.{chunk_id}.bcf.csi", ref=wildcards.ref, chrom=wildcards.chrom, chunk_id=get_chunk_ids(wildcards))
    output:
        ligated = "results/glimpse/{ref}/{chrom}/imputed.{ref}.{chrom}.vcf.gz",
        chunk_list = temp("results/glimpse/{ref}/{chrom}/imputed_chunk_list.{ref}.{chrom}.txt")
    threads: 4
    resources:
        time = 1440,
        mem_mb = 64000
    shell:
        '''
            printf '%s\n' {input.imputed_chunks} > {output.chunk_list}
            # nothing to ligate if the contig is a single chunk
            if [ $(wc -l < {output.chunk_list}) -eq 1 ]; then
                bcftools view --threads {threads} -Oz -o {output.ligated} {input.imputed_chunks}
            else
                GLIMPSE2_ligate \
                    --input {output.chunk_list} \
                    --output {output.ligated} \
                    --threads {threads}
            fi
        '''

rule filter_glimpse_chroms:
    input:
        imputed_chrom = "results/glimpse/{ref}/{chrom}/imputed.{ref}.{chrom}.vcf.gz"
    output:
        filtered_chrom = "results/glimpse/{ref}/{chrom}/{chrom}.{ref}.imputed.filtered.vcf.gz",
        index = "results/glimpse/{ref}/{chrom}/{chrom}.{ref}.imputed.filtered.vcf.gz.tbi"
    params:
        info_threshold = config.get('info_threshold', 0.8)
    threads: 4
    resources:
        time = 720,
        mem_mb = 24000
    shell:
        '''
            bcftools view -i 'INFO/INFO>={params.info_threshold}' --threads {threads} -Oz -o {output.filtered_chrom} {input.imputed_chrom}
            tabix {output.filtered_chrom}
        '''

rule concat_unfiltered:
    input:
        imputed_chroms = lambda wildcards: expand("results/glimpse/{ref}/{chrom}/imputed.{ref}.{chrom}.vcf.gz", ref=wildcards.ref, chrom=config['refgen'][wildcards.ref]['chroms'])
    output:
        merged_vcf = "results/glimpse/{ref}/{ref}.unfiltered.glimpse_imputed.vcf.gz",
        index = "results/glimpse/{ref}/{ref}.unfiltered.glimpse_imputed.vcf.gz.tbi",
        file_list = temp("results/glimpse/{ref}/{ref}_unfiltered.txt")
    threads: 8
    resources:
        time = 1440,
        mem_mb = 8000
    shell:
        '''
            printf '%s\n' {input.imputed_chroms} > {output.file_list}
            bcftools concat \
                --threads {threads} \
                -Oz -o {output.merged_vcf} \
                -f {output.file_list}
            tabix {output.merged_vcf}
        '''

rule concat_filtered:
    input:
        filtered_chroms = lambda wildcards: expand("results/glimpse/{ref}/{chrom}/{chrom}.{ref}.imputed.filtered.vcf.gz", ref=wildcards.ref, chrom=config['refgen'][wildcards.ref]['chroms'])
    output:
        merged_vcf = "results/glimpse/{ref}/{ref}.filtered.glimpse_imputed.vcf.gz",
        index = "results/glimpse/{ref}/{ref}.filtered.glimpse_imputed.vcf.gz.tbi",
        file_list = temp("results/glimpse/{ref}/{ref}_filtered.txt")
    threads: 8
    resources:
        time = 1440,
        mem_mb = 8000
    shell:
        '''
            printf '%s\n' {input.filtered_chroms} > {output.file_list}
            bcftools concat \
                --threads {threads} \
                -Oz -o {output.merged_vcf} \
                -f {output.file_list}
            tabix {output.merged_vcf}
        '''
