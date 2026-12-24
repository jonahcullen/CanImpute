# glimpse needs exactly one space between the path and the optional sample name, and no blank lines
localrules: clean_bam_list

rule clean_bam_list:
    input:
        target_list = config['target_file_list']
    output:
        bam_list = "results/inputs/bams.list"
    run:
        with open(output.bam_list, "w") as out:
            for line in read_list(input.target_list):
                out.write(" ".join(line.split()) + "\n")
