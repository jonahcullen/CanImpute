#!/usr/bin/env python3
"""
Fix triple input-region overlaps in GLIMPSE2 chunk TSV files.

GLIMPSE2_ligate reads the input_region stored in each imputed BCF's header
and requires that no genomic position is covered by more than 2 chunks'
input regions simultaneously. When three consecutive chunks all overlap in
their input regions (which can happen when a middle chunk has an unusually
small output window, causing the flanking chunks' buffers to reach each
other), GLIMPSE2_ligate fails.

Fix strategy: for each consecutive triple (i, i+1, i+2) where chunk i's
input_end >= chunk i+2's input_start, trim both back to the midpoint between
chunk i's output_end and chunk i+2's output_start. This never cuts into an
output region and leaves both chunks some buffer. If the output regions leave
no room to do this, exit with an error.
"""

import sys
import argparse


def parse_region(region_str):
    """Parse 'chr:start-end' -> (chrom, start, end) with integer coords."""
    chrom, coords = region_str.rsplit(":", 1)
    start, end = coords.split("-")
    return chrom, int(start), int(end)


def format_region(chrom, start, end):
    return f"{chrom}:{start}-{end}"


def read_chunks(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            rows.append(line.split("\t"))
    return rows


def write_chunks(rows, path):
    with open(path, "w") as fh:
        for row in rows:
            fh.write("\t".join(row) + "\n")


def fix_triple_overlaps(rows):
    """
    Trim input regions so no three consecutive chunks share any genomic
    position in their input regions.

    Returns (fixed_rows, n_fixes).
    """
    rows = [list(r) for r in rows]  # deep copy
    n_fixes = 0

    # trimming only ever shrinks input regions, so one pass is enough
    for i in range(len(rows) - 2):
        c0_chrom, c0_in_s, c0_in_e = parse_region(rows[i][2])
        c2_chrom, c2_in_s, c2_in_e = parse_region(rows[i + 2][2])

        if c0_in_e < c2_in_s:
            continue

        _, _, c0_out_e = parse_region(rows[i][3])
        _, c2_out_s, _ = parse_region(rows[i + 2][3])

        if c2_out_s <= c0_out_e:
            sys.exit(
                f"ERROR: cannot fix triple input overlap for chunks "
                f"{rows[i][0]}, {rows[i+1][0]}, {rows[i+2][0]} "
                f"(trimming would cut into an output region). "
                f"Consider adjusting --window-mb / --buffer-mb."
            )

        mid = (c0_out_e + c2_out_s) // 2
        rows[i][2] = format_region(c0_chrom, c0_in_s, min(c0_in_e, mid))
        rows[i + 2][2] = format_region(c2_chrom, max(c2_in_s, mid + 1), c2_in_e)
        n_fixes += 1

    return rows, n_fixes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input",  required=True, help="Input chunk TSV (from GLIMPSE2_chunk)")
    parser.add_argument("-o", "--output", required=True, help="Output chunk TSV with overlaps fixed")
    args = parser.parse_args()

    rows = read_chunks(args.input)
    # GLIMPSE2_chunk exits successfully but writes nothing if it can't split the region
    if not rows:
        sys.exit(
            f"ERROR: GLIMPSE2_chunk made no chunks ({args.input} is empty). The chromosome "
            f"is probably too small or has too few variants in the reference panel."
        )

    fixed, n_fixes = fix_triple_overlaps(rows)

    if n_fixes:
        print(
            f"Fixed {n_fixes} triple input-region overlap(s) in {args.input}",
            file=sys.stderr,
        )
    else:
        print(f"No triple input-region overlaps found in {args.input}", file=sys.stderr)

    write_chunks(fixed, args.output)


if __name__ == "__main__":
    main()
