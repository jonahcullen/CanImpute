import sys
import gzip
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('-i', "--input")
parser.add_argument('-o', "--output")
parser.add_argument('-r', "--region")
args = parser.parse_args()

opener = gzip.open if args.input.endswith(".gz") else open

# input columns are chrom, id, cM, pos
rows = []
with opener(args.input, "rt") as infile:
    for line_num, line in enumerate(infile, 1):
        fields = line.split()
        if not fields or fields[0].startswith("#"):
            continue
        if len(fields) < 4:
            sys.exit(f"ERROR: {args.input} line {line_num} has {len(fields)} columns, expected 4 (chrom, id, cM, pos)")
        if fields[0] == args.region:
            rows.append(f"{fields[3]}\t{fields[0]}\t{fields[2]}")

if not rows:
    sys.exit(f"ERROR: no rows for {args.region} in {args.input}, check that the chromosome names match")

with open(args.output, "wt") as outfile:
    print("pos\tchr\tcM", file=outfile)
    for row in rows:
        print(row, file=outfile)
