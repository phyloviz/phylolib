#!/usr/bin/env python3
"""Real-data example of `cluster bounds` on SNP data: 1787 Mycobacterium tuberculosis genomes.

Data: Zenodo record 7772652 (https://zenodo.org/records/7772652), file MTb_original_align_profile.fasta:
the alignment of 1787 genomes (Walker et al. 2015) and the H37Rv reference over 88 562 variable sites,
N marking a missing site. The reference is left out.

For every site filter (none, and `filter loci --threshold=T` for T = 0.95, 0.99 and 1.0, the last being the
strict core alignment) the script runs
    phylolib [filter loci --threshold=T :] cluster bounds --cutoff=12
and reports the certain and possible clusters of two or more genomes and the undetermined pairs. It then counts
the strict-core clusters that join genomes which, with the sites called in 99% of the genomes, lie in different
possible clusters, that is, genomes more than 12 SNPs apart through every chain whatever the missing sites are.

Usage: python3 mtb_example.py --phylolib phylolib --alignment MTb_original_align_profile.fasta --out results
"""
import argparse, collections, csv, os, subprocess

CUTOFF = 12  # SNPs, the "transmission chain" level used by ReporTree for M. tuberculosis
FILTERS = (None, 0.95, 0.99, 1.0)


def name(threshold):
    return "no filter" if threshold is None else f"filter loci {threshold}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--phylolib", default="phylolib", help="PhyloLib command (default: %(default)s)")
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--out", default="results")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)

    genomes = os.path.join(args.out, "genomes.fasta")  # the alignment without the reference
    with open(args.alignment) as source, open(genomes, "w") as target:
        keep = True
        for line in source:
            if line.startswith(">"):
                keep = line.strip() != ">Reference"
            if keep:
                target.write(line)

    partitions, summary = {}, [["setting", "certain clusters (>=2)", "genomes in them", "possible clusters (>=2)",
                                "genomes in them", "undetermined pairs", "genomes in an undetermined pair"]]
    for threshold in FILTERS:
        output = os.path.join(args.out, f"bounds_{'nofilter' if threshold is None else threshold}.tsv")
        bounds = ["cluster", "bounds", f"--cutoff={CUTOFF}", f"--threads={args.threads}", f"--out=tsv:{output}"]
        if threshold is None:
            command = [args.phylolib] + bounds + [f"--dataset=fasta:{genomes}"]
        else:
            command = [args.phylolib, "filter", "loci", f"--threshold={threshold}", f"--dataset=fasta:{genomes}",
                       ":"] + bounds
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        with open(output) as f:
            rows = {r["id"]: r for r in csv.DictReader(f, delimiter="\t")}
        partitions[threshold] = rows
        certain = collections.Counter(r["certain"] for r in rows.values())
        possible = collections.Counter(r["possible"] for r in rows.values())
        summary.append([name(threshold),
                        sum(1 for v in certain.values() if v > 1), sum(v for v in certain.values() if v > 1),
                        sum(1 for v in possible.values() if v > 1), sum(v for v in possible.values() if v > 1),
                        sum(int(r["undetermined"]) for r in rows.values()) // 2,
                        sum(1 for r in rows.values() if int(r["undetermined"]) > 0)])

    core = collections.defaultdict(set)
    for genome, row in partitions[1.0].items():
        core[row["certain"]].add(genome)
    joined = [c for c in core.values() if len({partitions[0.99][g]["possible"] for g in c}) > 1]
    summary.append(["strict-core clusters joining separate 0.99 possible clusters", len(joined),
                    sum(len(c) for c in joined), "", "", "", ""])
    with open(os.path.join(args.out, "summary.tsv"), "w", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(summary)
    for row in summary:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
