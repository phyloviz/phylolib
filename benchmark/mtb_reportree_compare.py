#!/usr/bin/env python3
"""Compare ReporTree's clusters at 12 SNPs with the cluster bounds of mtb_example.py.

For each site filter (none, and the sites called in at least 95%, 99% and 100% of the genomes), the script
1. turns the alignment into a profile table as ReporTree's alignment_processing.py does: one column per site,
   A, C, G and T as 1 to 4 and every other character as 0 (missing), keeping the sites without gaps, with at
   least two bases among the called genomes and called in at least the given share of the genomes;
2. computes the SNP distances with cgmlst-dists on chunks of 2000 columns and sums them, as ReporTree's
   partitioning_HC.py does (the whole table is too wide for one cgmlst-dists call);
3. runs partitioning_HC.py of ReporTree on that matrix with single linkage at 12 SNPs;
4. compares ReporTree's partition with the possible and the certain clusters that mtb_example.py wrote.

ReporTree's own alignment_processing.py loads the whole alignment in pandas and needs much more than 8 GB of
memory for these 1787 genomes; steps 1 and 2 do the same computation in less memory.

Requirements: ReporTree (https://github.com/insapathogenomics/ReporTree, with its Python dependencies) and
cgmlst-dists (https://github.com/genpat-it/cgmlst-dists) on the PATH, numpy, and the results of mtb_example.py.

Usage: python3 mtb_reportree_compare.py --alignment MTb_original_align_profile.fasta \\
           --reportree /path/to/ReporTree --bounds results_mtb --out results_reportree
"""
import argparse, collections, csv, os, subprocess

import numpy as np

CUTOFF = 12
FILTERS = (None, 0.95, 0.99, 1.0)


def read_alignment(path):
    names, sequences, parts = [], [], []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if parts:
                    sequences.append("".join(parts))
                    parts = []
                names.append(line[1:].strip())
            else:
                parts.append(line.strip().upper())
    sequences.append("".join(parts))
    keep = [i for i, n in enumerate(names) if n != "Reference"]  # the reference is left out, as in mtb_example.py
    names = [names[i] for i in keep]
    data = np.frombuffer("".join(sequences[i] for i in keep).encode(), dtype=np.uint8).reshape(len(keep), -1)
    return names, data


def profile_table(names, data, share, path):
    code = np.zeros(256, dtype=np.uint8)
    for value, base in enumerate(b"ACGT", start=1):
        code[base] = value
    table = code[data]
    gap = (data == ord("-")).any(axis=0)
    called = (table > 0).sum(axis=0)
    variable = np.array([len(np.unique(column[column > 0])) >= 2 for column in table.T])
    keep = ~gap & variable & (called >= (share or 0) * len(names))
    table = table[:, keep]
    with open(path, "w") as f:
        f.write("FILE\t" + "\t".join(str(i + 1) for i in np.nonzero(keep)[0]) + "\n")
        for name, row in zip(names, table):
            f.write(name + "\t" + "\t".join(map(str, row.tolist())) + "\n")
    return int(keep.sum())


def distances(profile, path, work):
    with open(profile) as f:
        columns = len(f.readline().rstrip("\n").split("\t")) - 1
    total, names = None, None
    chunk, chunk_distances = os.path.join(work, "chunk.tsv"), os.path.join(work, "chunk_dist.tsv")
    for start in range(0, columns, 2000):
        fields = f"1,{start + 2}-{min(start + 2000, columns) + 1}"
        with open(chunk, "w") as out:
            subprocess.run(["cut", "-f", fields, profile], stdout=out, check=True)
        with open(chunk_distances, "w") as out:
            subprocess.run(["cgmlst-dists", chunk], stdout=out, stderr=subprocess.DEVNULL, check=True)
        with open(chunk_distances) as f:
            names = f.readline().rstrip("\n").split("\t")[1:]
            matrix = np.array([list(map(int, line.rstrip("\n").split("\t")[1:])) for line in f], dtype=np.int64)
        total = matrix if total is None else total + matrix
    with open(path, "w") as f:
        f.write("dists\t" + "\t".join(names) + "\n")
        for name, row in zip(names, total):
            f.write(name + "\t" + "\t".join(map(str, row)) + "\n")


def partition(pairs):
    groups = collections.defaultdict(set)
    for item, group in pairs:
        groups[group].add(item)
    return {frozenset(g) for g in groups.values()}


def clusters(p):
    big = [g for g in p if len(g) > 1]
    return len(big), sum(len(g) for g in big)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--alignment", required=True, help="MTb_original_align_profile.fasta")
    parser.add_argument("--reportree", required=True, help="folder of the ReporTree repository")
    parser.add_argument("--bounds", required=True, help="results folder of mtb_example.py")
    parser.add_argument("--out", default="results_reportree", help="folder for the results (default: %(default)s)")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    names, data = read_alignment(args.alignment)
    rows = [["setting", "sites", "ReporTree clusters (>=2)", "genomes in them", "same as possible clusters",
             "same as certain clusters"]]
    for share in FILTERS:
        tag = "nofilter" if share is None else str(share)
        profile = os.path.join(args.out, f"profile_{tag}.tsv")
        sites = profile_table(names, data, share, profile)
        matrix = os.path.join(args.out, f"distances_{tag}.tsv")
        distances(profile, matrix, args.out)
        prefix = os.path.join(args.out, f"reportree_{tag}")
        subprocess.run(["python3", os.path.join(args.reportree, "scripts", "partitioning_HC.py"), "-d_mx", matrix,
                        "-o", prefix, "--HC-threshold", f"single-{CUTOFF}"],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        with open(prefix + "_partitions.tsv") as f:
            reportree = partition((r[0], r[1]) for r in list(csv.reader(f, delimiter="\t"))[1:])
        with open(os.path.join(args.bounds, f"bounds_{tag}.tsv")) as f:
            bounds = list(csv.DictReader(f, delimiter="\t"))
        possible = partition((r["id"], r["possible"]) for r in bounds)
        certain = partition((r["id"], r["certain"]) for r in bounds)
        n, g = clusters(reportree)
        rows.append(["no filter" if share is None else f"filter loci {share}", sites, n, g,
                     reportree == possible, reportree == certain])
    with open(os.path.join(args.out, "comparison.tsv"), "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(rows)
    for row in rows:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
