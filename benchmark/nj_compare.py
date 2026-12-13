#!/usr/bin/env python3
"""Compares PhyloLib's neighbour-joining trees with those of FastME, scikit-bio, Biopython and DecentTree.

For each case a random symmetric distance matrix is drawn, PhyloLib builds its tree from it, and so does each
reference tool that is installed. Two trees are the same when they have the same splits and every branch length
agrees to within --tolerance. Three kinds of matrix are drawn, 4 to 40 taxa each:

  continuous  distances drawn uniformly between 0.05 and 1, so that no two pairs tie;
  additive    the path lengths of a random tree, with a little noise added;
  integer     Hamming distances between random profiles of 12 loci with 3 alleles, so that many pairs tie.

PhyloLib's saitounei and studierkepler are compared with FastME (-m N), scikit-bio and Biopython; unj with FastME
(-m U) and DecentTree (-t UNJ). Every result is written to nj_compare.csv in the results folder, and a summary is
printed. The seed of case k is k, so the same cases are drawn on every run.

Uses NumPy; scikit-bio and Biopython are compared when they can be imported, FastME and DecentTree when their
commands are found. Results of the paper (Supplementary Section S18): with 40 cases of each kind, PhyloLib gives
FastME's tree in every case; scikit-bio and Biopython give the same trees in the 80 cases without ties, and differ
in some of the 40 integer cases, where they take another of the tied pairs.
"""

import argparse
import csv
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import numpy as np

MAIN = "net.phyloviz.phylolib.Main"
REFERENCES = {"saitounei": ["fastme", "skbio", "biopython"],
              "studierkepler": ["fastme", "skbio", "biopython"],
              "unj": ["fastme", "decenttree"]}
KINDS = ["continuous", "additive", "integer"]


def matrix(kind, seed):
    """The distance matrix of one case, as a list of rows, and the names of its taxa."""
    rng = np.random.default_rng(seed)
    n = int(rng.integers(4, 41))
    if kind == "continuous":
        d = rng.uniform(0.05, 1, (n, n))
        d = (d + d.T) / 2
    elif kind == "additive":
        parent = [-1] + [int(rng.integers(0, i)) for i in range(1, 2 * n)]
        length = rng.uniform(0.01, 0.5, 2 * n)

        def path(i):
            nodes = []
            while i != -1:
                nodes.append(i)
                i = parent[i]
            return set(nodes)

        leaves = [i for i in range(2 * n) if i not in parent][:n]
        n = len(leaves)
        paths = [path(leaf) for leaf in leaves]
        d = np.array([[sum(length[x] for x in paths[a] ^ paths[b]) for b in range(n)] for a in range(n)])
        d = d + np.triu(rng.uniform(0, 0.01, (n, n)), 1)
        d = np.triu(d, 1)
        d = d + d.T
    else:
        profiles = rng.integers(0, 3, (n, 12))
        d = (profiles[:, None] != profiles[None]).sum(-1).astype(float)
    np.fill_diagonal(d, 0)
    return d.tolist(), [f"t{i}" for i in range(len(d))]


# ---------------------------------------------------------------- trees

def parse_newick(text):
    """The edges (parent, child, length) of a Newick tree and the names of its leaves."""
    s = text.strip().rstrip(";")
    edges, names, pos, count = [], {}, 0, [0]

    def label():
        nonlocal pos
        m = re.match(r"('([^']*)'|[^:,();\[]*)(\[[^\]]*\])?(:(NaN|-?Infinity|[-+0-9.eE]+))?", s[pos:])
        pos += m.end()
        name = m.group(2) if m.group(2) is not None else m.group(1)
        return name, float(m.group(5)) if m.group(5) else 0.0

    def node():
        """Reads one subtree; the length of an internal node follows its closing parenthesis."""
        nonlocal pos
        count[0] += 1
        me = count[0]
        if s[pos] == "(":
            pos += 1
            while True:
                child, length = node()
                edges.append((me, child, length))
                if s[pos] == ",":
                    pos += 1
                    continue
                pos += 1
                break
            _, length = label()
            return me, length
        name, length = label()
        names[me] = name
        return me, length

    node()
    return edges, names


def splits(text):
    """The splits of an unrooted tree, each the set of leaves on the side without the first leaf, with its length."""
    edges, names = parse_newick(text)
    adjacent = defaultdict(dict)
    for a, b, length in edges:
        adjacent[a][b] = adjacent[a].get(b, 0) + length
        adjacent[b][a] = adjacent[a][b]
    changed = True
    while changed:  # a node of degree 2 that is not a leaf is not a split: join its two edges
        changed = False
        for v in list(adjacent):
            if v not in names and len(adjacent[v]) == 2:
                (x, lx), (y, ly) = adjacent[v].items()
                del adjacent[x][v], adjacent[y][v], adjacent[v]
                adjacent[x][y] = adjacent[x].get(y, 0) + lx + ly
                adjacent[y][x] = adjacent[x][y]
                changed = True
    leaves = sorted(names.values())

    def side(a, b):
        out, stack = set(), [(a, b)]
        while stack:
            p, v = stack.pop()
            if v in names:
                out.add(names[v])
            stack.extend((v, w) for w in adjacent[v] if w != p)
        return out

    result = {}
    for a in adjacent:
        for b, length in adjacent[a].items():
            if a < b:
                s = side(a, b)
                if leaves[0] in s:
                    s = set(leaves) - s
                key = frozenset(s)
                result[key] = result.get(key, 0) + length
    return result


def compare(tree, reference, tolerance):
    """"same", "topology" or "lengths", with the largest difference in branch length."""
    a, b = splits(tree), splits(reference)
    if set(a) != set(b):
        return "topology", ""
    worst = max(abs(a[k] - b[k]) for k in a)
    return ("same" if worst <= tolerance else "lengths"), f"{worst:.3g}"


# ---------------------------------------------------------------- tools

def write_phylip(d, ids, path, digits):
    with open(path, "w") as f:
        f.write(f"{len(ids)}\n")
        for i, name in enumerate(ids):
            f.write(name + " " + " ".join(f"{d[i][j]:.{digits}g}" for j in range(len(ids))) + "\n")


def run_phylolib(args, algorithm, d, ids, folder):
    path, out = os.path.join(folder, "m.txt"), os.path.join(folder, "p.nwk")
    with open(path, "w") as f:  # PhyloLib's symmetric format: the count, then each row's distances to the rows above
        f.write(f"{len(ids)}\n")
        for i, name in enumerate(ids):
            f.write(name + "".join(f"\t{d[i][j]!r}" for j in range(i)) + "\n")
    command = ["java", "-cp", os.path.join(args.phylolib, "lib", "*"), MAIN, "algorithm", algorithm,
               f"--matrix=symmetric:{path}", f"--out=newick:{out}"]
    run = subprocess.run(command, capture_output=True, text=True)
    if not os.path.exists(out):
        raise RuntimeError(f"PhyloLib wrote no tree: {run.stdout}{run.stderr}")
    with open(out) as f:
        return f.read()


def run_fastme(args, method, d, ids, folder):
    path, out = os.path.join(folder, "f.phy"), os.path.join(folder, "f.nwk")
    write_phylip(d, ids, path, 15)
    subprocess.run([args.fastme, "-i", path, "-o", out, "-m", method, "-w", "n", "-f", "15"], capture_output=True)
    with open(out) as f:
        return f.read()


def run_decenttree(args, d, ids, folder):
    path, out = os.path.join(folder, "d.phy"), os.path.join(folder, "d.nwk")
    write_phylip(d, ids, path, 17)
    subprocess.run([args.decenttree, "-in", path, "-out", out, "-t", "UNJ", "-f", "15", "-no-banner", "-q"],
                   capture_output=True)
    with open(out) as f:
        return f.read()


def run_skbio(d, ids):
    from skbio import DistanceMatrix
    from skbio.tree import nj
    return str(nj(DistanceMatrix(np.array(d), ids), neg_as_zero=False))


def run_biopython(d, ids):
    from Bio import Phylo
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    lower = [[d[i][j] for j in range(i + 1)] for i in range(len(ids))]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(list(ids), lower))
    for clade in tree.get_nonterminals():
        clade.name = None
    out = io.StringIO()
    Phylo.write(tree, out, "newick", format_branch_length="%.15g")
    return out.getvalue()


def available(args):
    """The reference tools that can be run here."""
    tools = set()
    if shutil.which(args.fastme):
        tools.add("fastme")
    if shutil.which(args.decenttree):
        tools.add("decenttree")
    for tool, module in (("skbio", "skbio"), ("biopython", "Bio")):
        try:
            __import__(module)
            tools.add(tool)
        except ImportError:
            pass
    return tools


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    parser.add_argument("--cases", type=int, default=40, help="cases of each kind of matrix (default: %(default)s)")
    parser.add_argument("--algorithms", nargs="+", choices=list(REFERENCES), default=list(REFERENCES),
                        help="PhyloLib algorithms to compare (default: all)")
    parser.add_argument("--tolerance", type=float, default=1e-6,
                        help="largest difference in a branch length for two trees to be the same (default: %(default)s)")
    parser.add_argument("--phylolib", default=os.path.join(here, "..", "PhyloLib", "build", "install", "phylolib"),
                        help="PhyloLib installation, as built by gradle installDist (default: %(default)s)")
    parser.add_argument("--fastme", default="fastme", help="FastME command (default: %(default)s)")
    parser.add_argument("--decenttree", default="decenttree", help="DecentTree command (default: %(default)s)")
    parser.add_argument("--results", default=os.path.join(here, "results"),
                        help="folder for nj_compare.csv (default: %(default)s)")
    args = parser.parse_args()

    tools = available(args)
    missing = sorted({t for refs in REFERENCES.values() for t in refs} - tools)
    if missing:
        print("not installed, so not compared:", ", ".join(missing), file=sys.stderr)
    os.makedirs(args.results, exist_ok=True)
    rows, summary = [], Counter()
    with tempfile.TemporaryDirectory() as folder:
        for algorithm in args.algorithms:
            for kind in KINDS:
                for seed in range(args.cases):
                    d, ids = matrix(kind, seed)
                    tree = run_phylolib(args, algorithm, d, ids, folder)
                    for tool in REFERENCES[algorithm]:
                        if tool not in tools:
                            continue
                        if tool == "fastme":
                            reference = run_fastme(args, "U" if algorithm == "unj" else "N", d, ids, folder)
                        elif tool == "decenttree":
                            reference = run_decenttree(args, d, ids, folder)
                        elif tool == "skbio":
                            reference = run_skbio(d, ids)
                        else:
                            reference = run_biopython(d, ids)
                        result, difference = compare(tree, reference, args.tolerance)
                        rows.append([algorithm, kind, seed, len(ids), tool, result, difference])
                        summary[(algorithm, kind, tool, result)] += 1
    with open(os.path.join(args.results, "nj_compare.csv"), "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["algorithm", "matrix", "seed", "taxa", "reference", "result", "largest_length_difference"])
        writer.writerows(rows)
    for key in sorted(summary):
        print(*key, summary[key])


if __name__ == "__main__":
    main()
