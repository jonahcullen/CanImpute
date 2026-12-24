# CanImpute

**Download the container**

Due to the size of the included canine reference genomes and index files (and depending on your internet speed) this may take some time.

```
wget https://s3.msi.umn.edu/slopi/sif/canimpute.sif
```

or pull it from Docker Hub instead:

```
singularity pull canimpute.sif docker://hexive/slopi:2.1
```

**Set up Snakemake**

The SLURM profile needs Snakemake 7 and does not work with version 8 or later.

```
conda env create -f environment.yml
```

**Required inputs:**

A .txt list of the absolute paths of the sample files to impute, one file per line (see input types below)

A linkage map for your reference genome (see linkage map format below)

A reference genome (.fa) with a .fai index

A .vcf.gz phased reference panel with a tabix (.tbi) index

If using canFam4, the linkage map and .fa are optional

**Supported chromosomes**

CanImpute supports the canine autosomes (chr1-chr38). chrX is not supported, because males have a single copy of most of it and would be imputed as diploid. The pipeline stops with an error if chrX is listed in config.yaml.

**Input types**

All files in the list must be the same type.

- BAM/CRAM: each file must be indexed (.bai/.crai). A sample name can be added after the path, separated by a space. Otherwise the file name is used.
- FASTQ: list both files of each pair, named with `_R1`/`_R2` or `_1.`/`_2.`. Only one pair per sample is allowed, so merge lanes first. The reference .fa needs a bwa index next to it.
- VCF/BCF: a single, indexed, multi-sample file. PL or GL likelihoods are used if present, otherwise they are made from the genotype calls.
- PLINK: the files of one dataset (.bed/.bim/.fam or .ped/.map).

For VCF and PLINK input, sites found only in the reference panel are also imputed (`--impute-reference-only-variants`). GLIMPSE2 intends this for occasional missing sites, so check accuracy carefully with sparse data such as genotyping arrays.

**Linkage map format**

Four columns separated by tabs or spaces, with no header: chromosome, variant ID, position in cM, position in bp. It can be gzipped (.gz). Chromosome names must match the reference panel (chr1, not 1).

```
chr1	chr1_5461218	0.038993057	5461218
```

**To run the pipeline, update the fields in:**

config.yaml: 
    all relevant file locations, as well as the desired contigs in their desired order. Optional settings:

- `info_threshold`: minimum INFO score for the filtered VCF (default 0.8). INFO scores are meant for multi-sample cohorts and are not meaningful for a single sample, so use the unfiltered VCF in that case.
- `impute_chunk`: threads, memory (MB) and time (minutes) for each imputation job.
- `gt_error_phred`: phred-scaled confidence in genotype calls when likelihoods are made from them (default 30, a 1 in 1000 error rate).
- `chr_rename_map`: for PLINK input, a file with old and new chromosome names (one pair per line) if they don't match the reference panel.

submit_canimpute.slurm: 
    the supercomputer partitions for your cluster and user email address, as well as what folders to bind to singularity. Any folder holding input files, the reference panel, or your own .fa/linkage map must be bound.

profile/slurm/slurm-submit.py: 
    partitions for your supercomputer cluster and account name. If left blank, your cluster's defaults are used.
