import sys
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('-p', "--phred", type=int, default=30)
args = parser.parse_args()

# pl for 0/0, 0/1 and 1/1 calls, a wrong genotype one allele away costs phred
q = args.phred
pls = {0: f"0,{q},{2*q}", 1: f"{q},0,{q}", 2: f"{2*q},{q},0"}

for line in sys.stdin:
    if line.startswith("##"):
        sys.stdout.write(line)
    elif line.startswith("#CHROM"):
        print('##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods made from GT">')
        sys.stdout.write(line)
    else:
        line = line.strip().split('\t')
        gt_idx = line[8].split(':').index("GT")
        out = line[:8] + ["GT:PL"]
        for sample in line[9:]:
            gt = sample.split(':')[gt_idx]
            alleles = gt.replace('|', '/').split('/')
            # single copy calls (haploid) are treated as homozygous
            if len(alleles) == 1:
                alleles = alleles * 2
            # missing calls carry no information
            pl = "0,0,0" if "." in alleles else pls[alleles.count("1")]
            out.append(f"{gt}:{pl}")
        print('\t'.join(out))
