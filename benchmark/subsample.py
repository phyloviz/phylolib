#!/usr/bin/env python3
"""Draws random samples of several sizes from a real table of allelic profiles, for the benchmark's real-data runs.

The profiles are shuffled once, with the seed, and the file of each size holds the first n profiles of that order, so
a larger sample only adds profiles. The files are named profiles_<n>.tsv, as run.py expects. Columns that are not loci,
such as the cluster columns of a PubMLST download, are dropped with --drop.

Example, for a PubMLST cgMLST download whose last columns are cgc cluster labels:

    python3 subsample.py bigsdb.txt --drop '^Cjc_cgc_' --out real

Uses only the Python standard library.
"""

import argparse
import os
import random
import re


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("table", help="tab-separated profiles with a header line, the first column the profile id")
    parser.add_argument("--sizes", type=int, nargs="+", default=[1000, 2000, 5000, 10000, 20000],
                        help="numbers of profiles, one file for each (default: %(default)s)")
    parser.add_argument("--drop", default=None,
                        help="regular expression; columns whose names match it are left out (default: none)")
    parser.add_argument("--seed", type=int, default=1, help="seed of the shuffle (default: %(default)s)")
    parser.add_argument("--out", default="real", help="folder for the files (default: %(default)s)")
    args = parser.parse_args()

    with open(args.table) as f:
        header = f.readline().rstrip("\n").split("\t")
        lines = f.readlines()
    pattern = re.compile(args.drop) if args.drop else None
    keep = [0] + [j for j in range(1, len(header)) if not (pattern and pattern.search(header[j]))]
    sizes = sorted(n for n in set(args.sizes) if n <= len(lines))
    skipped = sorted(set(args.sizes) - set(sizes))
    order = list(range(len(lines)))
    random.Random(args.seed).shuffle(order)

    os.makedirs(args.out, exist_ok=True)
    files = {n: open(os.path.join(args.out, f"profiles_{n}.tsv"), "w") for n in sizes}
    head = "\t".join(header[j] for j in keep) + "\n"
    for f in files.values():
        f.write(head)
    for i, k in enumerate(order[:max(sizes, default=0)]):
        fields = lines[k].rstrip("\n").split("\t")
        line = "\t".join(fields[j] for j in keep) + "\n"
        for n, f in files.items():
            if i < n:
                f.write(line)
    for f in files.values():
        f.close()
    print(f"Kept {len(keep) - 1} of {len(header) - 1} columns; wrote samples of {', '.join(map(str, sizes))} of "
          f"{len(lines)} profiles to {args.out}" + (f"; skipped sizes larger than the table: {skipped}" if skipped else ""))


if __name__ == "__main__":
    main()
