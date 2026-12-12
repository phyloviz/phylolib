#!/usr/bin/env python3
"""Real-data example of `cluster bounds`: Listeria monocytogenes cgMLST profiles with outbreak labels.

Data: the 1874 L. monocytogenes isolates of Zenodo record 7230003 (https://zenodo.org/records/7230003):
profiles/Lm_profile.tsv (Pasteur cgMLST scheme, 1748 loci, called with chewBBACA; 0 = missing call)
and Lm_metadata.xlsx (column "Outbreak-related": PulseNet cluster code, or empty).

For each setting (no locus filter, and `filter loci --threshold=0.95`) the script runs
    phylolib [filter loci --threshold=T :] cluster bounds --cutoff=7
and reports, for every labelled set of two or more isolates, the other isolates that the usual
single-linkage clustering at 7 allelic differences (= the possible clusters) attributes to it, split into
those attributed whatever the missing calls are (same certain cluster) and those attributed only possibly.

Usage: python3 listeria_example.py --phylolib phylolib --profiles Lm_profile.tsv --metadata Lm_metadata.xlsx --out results
"""
import argparse, collections, csv, os, subprocess

import openpyxl

CUTOFF = 7  # cgMLST types of Moura et al. (2016): 7 allelic differences


def allele(value):
    value = value.lstrip("*")  # chewBBACA marks inferred alleles with *
    return int(value) if value.isdigit() else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--phylolib", default="phylolib", help="PhyloLib command (default: %(default)s)")
    parser.add_argument("--profiles", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--out", default="results")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)

    sheet = openpyxl.load_workbook(args.metadata, read_only=True).worksheets[0]
    rows = list(sheet.iter_rows(values_only=True))
    column = {name: i for i, name in enumerate(rows[0])}
    label = {r[column["SAMPLE"]]: r[column["Outbreak-related"]] for r in rows[1:]}
    st = {r[column["SAMPLE"]]: r[column["MLST_ST"]] for r in rows[1:]}

    with open(args.profiles) as f:
        header = f.readline().rstrip("\n").split("\t")
        profiles = {}
        for line in f:
            fields = line.rstrip("\n").split("\t")
            profiles[fields[0]] = [allele(v) for v in fields[1:]]
    n, loci = len(profiles), len(header) - 1
    called = [sum(1 for p in profiles.values() if p[i]) for i in range(loci)]
    sets = collections.defaultdict(list)
    for isolate in profiles:
        if label.get(isolate):
            sets[label[isolate]].append(isolate)
    sets = {k: v for k, v in sets.items() if len(v) >= 2}

    summary = [["setting", "loci", "missing calls", "certain clusters (>=2)", "possible clusters (>=2)",
                "undetermined pairs", "isolates in an undetermined pair", "sets certainly together",
                "isolates attributed to a set", "of which only possibly"]]
    detail = [["setting", "set", "isolates", "ST", "attributed isolate", "its label", "its ST",
               "attribution", "nearest set isolate", "D_min", "D_max", "U"]]
    for name, threshold in (("no filter", None), ("filter loci 0.95", 0.95)):
        output = os.path.join(args.out, f"bounds_{'nofilter' if threshold is None else threshold}.tsv")
        command = [args.phylolib]
        if threshold is not None:
            command += ["filter", "loci", f"--threshold={threshold}", f"--dataset=ml:{args.profiles}", ":",
                        "cluster", "bounds", f"--cutoff={CUTOFF}", f"--out=tsv:{output}"]
        else:
            command += ["cluster", "bounds", f"--cutoff={CUTOFF}", f"--dataset=ml:{args.profiles}",
                        f"--out=tsv:{output}"]
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        keep = [i for i in range(loci) if threshold is None or called[i] >= threshold * n]

        def bounds(x, y):
            d_min = u = 0
            for i in keep:
                a, b = profiles[x][i], profiles[y][i]
                if a and b:
                    d_min += a != b
                else:
                    u += 1
            return d_min, d_min + u, u

        with open(output) as f:
            result = list(csv.DictReader(f, delimiter="\t"))
        certain = {r["id"]: r["certain"] for r in result}
        possible = {r["id"]: r["possible"] for r in result}
        members = collections.defaultdict(list)
        for r in result:
            members[r["possible"]].append(r["id"])
        attributed, doubtful, together = set(), set(), 0
        for s, isolates in sorted(sets.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            own_certain = {certain[i] for i in isolates}
            together += len(own_certain) == 1
            for c in sorted({possible[i] for i in isolates}):
                for other in members[c]:
                    if label.get(other) == s:
                        continue
                    sure = certain[other] in own_certain
                    attributed.add(other)
                    if not sure:
                        doubtful.add(other)
                    nearest = min(isolates, key=lambda i: bounds(other, i)[:2])
                    d_min, d_max, u = bounds(other, nearest)
                    detail.append([name, s, len(isolates), "/".join(sorted({str(st[i]) for i in isolates})), other,
                                   label.get(other) or "", st[other], "certain" if sure else "possible",
                                   nearest, d_min, d_max, u])
        counts = collections.Counter(certain.values()), collections.Counter(possible.values())
        summary.append([name, len(keep), sum(1 for p in profiles.values() for i in keep if not p[i]),
                        sum(1 for v in counts[0].values() if v > 1), sum(1 for v in counts[1].values() if v > 1),
                        sum(int(r["undetermined"]) for r in result) // 2,
                        sum(1 for r in result if int(r["undetermined"]) > 0),
                        f"{together} of {len(sets)}", len(attributed), len(doubtful)])

    for path, table in (("summary.tsv", summary), ("attributions.tsv", detail)):
        with open(os.path.join(args.out, path), "w", newline="") as f:
            csv.writer(f, delimiter="\t").writerows(table)
    for row in summary:
        print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
