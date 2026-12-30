#!/usr/bin/env python3
"""Compares PhyloLib with the reference tools whose results it reproduces (Supplementary Section S18).

Each comparison is a subcommand; `all` runs every one. Each writes a CSV file to the results folder, one row per case,
and prints the count of each result. A reference tool that is not installed is left out, with a message.

  datasets    writes the test datasets that the other comparisons read, from PhyloLib's test data and simulate.py
  distances   p-distance, Kimura and Jukes-Cantor distances against scikit-bio and FastME, on random alignments
  nj          neighbour-joining and UNJ against FastME, scikit-bio, Biopython and DecentTree, on random matrices
  nni-spr     NNI and SPR after NJ and UNJ against FastME, on random matrices
  linkage     hierarchical clusterings against SciPy, on random matrices
  matrices    NJ, UNJ, NNI and SPR against FastME, on the distance matrices of the test datasets
  mstreev2    MSTree V2 against GrapeTree, on the test datasets and, if given, ReporTree's Listeria profiles
  snp         Hamming distances against snp-dists, and cluster bounds against single linkage, on random alignments
  bounds      cluster bounds on complete data with missing calls added: the true clusters must lie between the
              certain and the possible ones
  threads     every command with 1, 2 and 4 threads: outputs and messages must be identical

Random cases are drawn from fixed seeds, so every run draws the same cases.
"""

import argparse
import collections
import csv
import glob
import hashlib
import io
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = "net.phyloviz.phylolib.Main"


# ================================================================ running PhyloLib

class PhyloLib:
    """Runs PhyloLib commands. The installation is a folder with lib/ (gradle installDist) or a classpath."""

    def __init__(self, location, heap):
        lib = os.path.join(location, "lib")
        self.classpath = os.path.join(lib, "*") if os.path.isdir(lib) else location
        self.heap = heap

    def run(self, words, threads=None):
        """Runs one chain of commands, given as a list of words; returns (stdout + stderr) without Java's notices."""
        if threads:
            words = words[:2] + [f"--threads={threads}"] + words[2:]
        r = subprocess.run(["java", f"-Xmx{self.heap}", "-Xss64m", "-cp", self.classpath, MAIN] + words,
                           capture_output=True, text=True)
        return "\n".join(l for l in (r.stdout + r.stderr).splitlines() if not l.startswith("Picked up"))

    def tree(self, words, folder):
        """Runs a chain that ends in a tree and returns the Newick text."""
        out = os.path.join(folder, "phylolib.nwk")
        if os.path.exists(out):
            os.remove(out)
        log = self.run(words + [f"--out=newick:{out}"])
        if not os.path.exists(out):
            raise RuntimeError("PhyloLib wrote no tree: " + log[-500:])
        with open(out) as f:
            return f.read()

    def matrix(self, words, folder):
        """Runs a chain that ends in a symmetric matrix and returns it, or None and the messages if it stopped."""
        out = os.path.join(folder, "phylolib.txt")
        if os.path.exists(out):
            os.remove(out)
        log = self.run(words + [f"--out=symmetric:{out}"])
        if not os.path.exists(out):
            return None, log
        return read_symmetric(out)[1], log


def write_symmetric(d, ids, path):
    """PhyloLib's symmetric format: the count, then each row's distances to the rows above it."""
    with open(path, "w") as f:
        f.write(f"{len(ids)}\n")
        for i, name in enumerate(ids):
            f.write(name + "".join(f"\t{d[i][j]!r}" for j in range(i)) + "\n")


def read_symmetric(path):
    with open(path) as f:
        lines = [l for l in f.read().split("\n")[1:] if l.strip()]
    n = len(lines)
    ids, d = [], np.zeros((n, n))
    for i, line in enumerate(lines):
        parts = line.split("\t")
        ids.append(parts[0])
        for j, v in enumerate(p for p in parts[1:] if p.strip()):
            d[i, j] = d[j, i] = float(v)
    return ids, d


def write_phylip(d, ids, path, digits=17):
    with open(path, "w") as f:
        f.write(f"{len(ids)}\n")
        for i, name in enumerate(ids):
            f.write(name + " " + " ".join(f"{d[i][j]:.{digits}g}" for j in range(len(ids))) + "\n")


def write_fasta(ids, seqs, path):
    with open(path, "w") as f:
        for name, s in zip(ids, seqs):
            f.write(f">{name}\n{s}\n")


def read_fasta(path):
    ids, seqs = [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                ids.append(line[1:])
                seqs.append([])
            elif line:
                seqs[-1].append(line)
    return ids, ["".join(s) for s in seqs]


# ================================================================ trees

def parse_newick(text):
    """The edges (parent, child, length) of a Newick tree and the names of its named nodes."""
    s = text.strip().rstrip(";")
    edges, names, pos, count = [], {}, 0, [0]

    def label():
        nonlocal pos
        m = re.match(r"('([^']*)'|[^:,();\[]*)(\[[^\]]*\])?(:(NaN|-?Infinity|[-+0-9.eE]+))?", s[pos:])
        pos += m.end()
        name = m.group(2) if m.group(2) is not None else m.group(1)
        return name, float(m.group(5)) if m.group(5) else 0.0

    def node():
        """Reads one subtree; the name and length of an internal node follow its closing parenthesis."""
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
        name, length = label()
        if name:
            names[me] = name
        return me, length

    node()
    return edges, names


def splits(text):
    """The splits of an unrooted tree with leaf names, each the leaves on the side without the first leaf, with its length."""
    edges, names = parse_newick(text)
    leaves_of = {k for k in names if all(p != k for p, _, _ in edges)}
    names = {k: v for k, v in names.items() if k in leaves_of}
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


def compare_unrooted(tree, reference, tolerance):
    a, b = splits(tree), splits(reference)
    if set(a) != set(b):
        return "topology", ""
    worst = max(abs(a[k] - b[k]) for k in a)
    return ("same" if worst <= tolerance else "lengths"), f"{worst:.3g}"


def rooted_heights(text):
    """The height of each cluster of a rooted tree, as the set of its leaves."""
    edges, names = parse_newick(text)
    children = defaultdict(list)
    for a, b, length in edges:
        children[a].append((b, length))
    out = {}

    def visit(v):
        if not children[v]:
            return {names[v]}, 0.0
        leaves, height = set(), None
        for c, length in children[v]:
            cl, ch = visit(c)
            leaves |= cl
            if height is None:
                height = ch + length
        out[frozenset(leaves)] = height
        return leaves, height

    visit(1)
    return out


def path_metric(text):
    """The tree distance between every two named nodes, for trees whose internal nodes are profiles."""
    edges, names = parse_newick(text)
    adjacent = defaultdict(list)
    for a, b, length in edges:
        adjacent[a].append((b, length))
        adjacent[b].append((a, length))
    result = {}
    for s in names:
        dist, stack = {s: 0.0}, [s]
        while stack:
            u = stack.pop()
            for v, w in adjacent[u]:
                if v not in dist:
                    dist[v] = dist[u] + w
                    stack.append(v)
        result[names[s]] = {names[v]: round(d, 6) for v, d in dist.items() if v in names}
    return result


# ================================================================ random data

def random_matrix(kind, seed):
    """A random symmetric matrix of 4 to 40 taxa: continuous (no ties), additive (a tree metric with a little
    noise) or integer (Hamming distances of random profiles of 12 loci with 3 alleles, many ties)."""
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


AMBIGUOUS = "RYSWKMBDHVN"


def random_alignment(seed, n, length, divergence, missing):
    """Sequences that differ from a common root at a share `divergence` of their sites, transitions twice as likely
    as each transversion, with a share `missing` of the sites a gap, N or another IUPAC code, and one in three
    sequences in lower case."""
    rng = np.random.default_rng(seed)
    root = rng.choice(list("ACGT"), length)
    sequences = []
    for k in range(n):
        s = root.copy()
        for x in range(length):
            if rng.random() < divergence:
                b = s[x]
                ts = {"A": "G", "G": "A", "C": "T", "T": "C"}[b]
                s[x] = ts if rng.random() < 0.5 else rng.choice([c for c in "ACGT" if c not in (b, ts)])
            r = rng.random()
            if r < missing / 3:
                s[x] = "-"
            elif r < 2 * missing / 3:
                s[x] = "N"
            elif r < missing:
                s[x] = rng.choice(list(AMBIGUOUS))
        if k % 3 == 0:
            s = np.char.lower(s)
        sequences.append("".join(s))
    return [f"s{k}" for k in range(n)], sequences


# ================================================================ reference tools

def fastme_tree(args, d, ids, options, folder):
    path, out = os.path.join(folder, "fastme.phy"), os.path.join(folder, "fastme.nwk")
    write_phylip(d, ids, path)
    subprocess.run([args.fastme, "-i", path, "-o", out, "-w", "n", "-f", "17"] + options, capture_output=True)
    with open(out) as f:
        return f.read()


def fastme_matrix(args, ids, seqs, model, folder):
    path, out, tree = (os.path.join(folder, x) for x in ("fastme_in.phy", "fastme_m.txt", "fastme_t.nwk"))
    with open(path, "w") as f:
        f.write(f"{len(ids)} {len(seqs[0])}\n")
        for name, s in zip(ids, seqs):
            f.write(f"{name:<10} {s}\n")
    subprocess.run([args.fastme, "-i", path, "-d" + model, "-O", out, "-o", tree, "-f", "15"], capture_output=True)
    with open(out) as f:
        rows = [l.split() for l in f.read().split("\n")[1:] if l.strip()]
    return np.array([[float(x) for x in r[1:]] for r in rows])


def decenttree_tree(args, d, ids, folder):
    path, out = os.path.join(folder, "decenttree.phy"), os.path.join(folder, "decenttree.nwk")
    write_phylip(d, ids, path)
    subprocess.run([args.decenttree, "-in", path, "-out", out, "-t", "UNJ", "-f", "15", "-no-banner", "-q"],
                   capture_output=True)
    with open(out) as f:
        return f.read()


def skbio_tree(d, ids):
    from skbio import DistanceMatrix
    from skbio.tree import nj
    return str(nj(DistanceMatrix(np.array(d), ids), neg_as_zero=False))


def biopython_tree(d, ids):
    from Bio import Phylo
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
    lower = [[d[i][j] for j in range(i + 1)] for i in range(len(ids))]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(list(ids), lower))
    for clade in tree.get_nonterminals():
        clade.name = None
    out = io.StringIO()
    Phylo.write(tree, out, "newick", format_branch_length="%.15g")
    return out.getvalue()


def installed(args, tool):
    """Whether a reference tool can be run here; says so once if not."""
    if tool in args.checked:
        return args.checked[tool]
    if tool in ("skbio", "biopython", "scipy"):
        try:
            __import__({"skbio": "skbio", "biopython": "Bio", "scipy": "scipy"}[tool])
            ok = True
        except ImportError:
            ok = False
    else:
        ok = shutil.which(getattr(args, tool)) is not None
    if not ok:
        print(f"{tool} is not installed, so it is not compared", file=sys.stderr)
    args.checked[tool] = ok
    return ok


# ================================================================ output

class Results:
    """Collects the rows of one comparison, writes them to <name>.csv and prints the count of each result."""

    def __init__(self, args, name, header):
        self.path = os.path.join(args.results, f"{name}.csv")
        self.name, self.header, self.rows, self.count = name, header, [], Counter()

    def add(self, row, key):
        self.rows.append(row)
        self.count[key] += 1

    def close(self):
        with open(self.path, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(self.header)
            writer.writerows(self.rows)
        print(f"== {self.name} ({self.path})")
        for key in sorted(self.count, key=str):
            print("  ", *key, self.count[key])


# ================================================================ comparisons

def run_datasets(args):
    """Writes the test datasets to the data folder."""
    os.makedirs(args.data, exist_ok=True)
    source = os.path.join(HERE, "..", "..", "PhyloLib", "src", "test", "resources", "datasets", "1000.txt")
    with open(source) as f:
        lines = f.read().splitlines()
    for n in (500, 1000):  # real 7-locus MLST profiles from PhyloLib's test data
        with open(os.path.join(args.data, f"mlst{n}.tsv"), "w") as f:
            f.write("\n".join(lines[:n + 1]) + "\n")
    with tempfile.TemporaryDirectory() as tmp:  # simulated cgMLST profiles and alignments
        subprocess.run([sys.executable, os.path.join(HERE, "..", "simulate.py"), "--sizes", "300", "400", "1200",
                        "--seed", "1", "--out", tmp], check=True, capture_output=True)
        shutil.copy(os.path.join(tmp, "profiles_1200.tsv"), os.path.join(args.data, "cg1200.tsv"))
        shutil.copy(os.path.join(tmp, "alignment_300.fasta"), os.path.join(args.data, "aln300.fasta"))
        with open(os.path.join(tmp, "profiles_400.tsv")) as f:
            rows = [l.rstrip("\n").split("\t") for l in f]
    rng = random.Random(2)  # more missing calls: 5% of the calls of each profile
    for r in rows[1:]:
        for j in range(1, len(r)):
            if rng.random() < 0.05:
                r[j] = "0"
    with open(os.path.join(args.data, "miss400.tsv"), "w") as f:
        f.write("\n".join("\t".join(r) for r in rows) + "\n")
    with open(os.path.join(args.data, "hash400.tsv"), "w") as f:  # the same profiles with hashed alleles
        f.write("\t".join(rows[0]) + "\n")
        for r in rows[1:]:
            f.write("\t".join([r[0]] + ["-" if v in ("0", "-") else hashlib.md5(v.encode()).hexdigest()
                                        for v in r[1:]])
                    + "\n")
    print("Wrote", ", ".join(sorted(os.listdir(args.data))), "to", args.data)


def dataset(args, name):
    path = os.path.join(args.data, name)
    if not os.path.exists(path):
        sys.exit(f"{path} is missing: run the datasets subcommand first")
    return path


def run_distances(args, phylolib, folder):
    from skbio import DNA
    from skbio.sequence.distance import jc69, k2p, pdist
    results = Results(args, "distances", ["model", "seed", "sequences", "sites", "reference", "result",
                                          "largest_difference"])
    models = [("pdistance", ["distance", "pdistance"], pdist, "p"),
              ("kimura", ["distance", "kimura"], k2p, "K"),
              ("jukescantor", ["distance", "pdistance", ":", "correction", "jukescantor"], jc69, "J")]
    for seed in range(args.cases):
        rng = np.random.default_rng(1000 + seed)
        n, length = int(rng.integers(4, 21)), int(rng.choice([30, 100, 500, 2000]))
        divergence, missing = float(rng.choice([0.01, 0.05, 0.15, 0.3])), float(rng.choice([0, 0.05, 0.2, 0.4]))
        ids, seqs = random_alignment(seed, n, length, divergence, missing)
        path = os.path.join(folder, "a.fasta")
        write_fasta(ids, seqs, path)
        upper = [DNA(s.upper()) for s in seqs]
        for name, words, skbio_distance, fastme_model in models:
            mine, log = phylolib.matrix(words[:2] + [f"--dataset=fasta:{path}"] + words[2:], folder)
            if mine is None:  # a pair where the distance is undefined: PhyloLib stops, naming it
                results.add([name, seed, n, length, "", "PhyloLib stops: undefined distance", ""],
                            (name, "PhyloLib stops: undefined distance"))
                continue
            references = {"skbio": lambda: np.array([[0.0 if i == j else skbio_distance(upper[i], upper[j])
                                                      for j in range(n)] for i in range(n)])}
            references["fastme"] = lambda: fastme_matrix(args, ids, seqs, fastme_model, folder)
            for tool, compute in references.items():
                if not installed(args, tool):
                    continue
                worst = float(np.nanmax(np.abs(mine - compute())))
                result = "same" if worst <= args.tolerance else "different"
                results.add([name, seed, n, length, tool, result, f"{worst:.3g}"], (name, tool, result))
    results.close()


NJ_REFERENCES = {"saitounei": ["fastme", "skbio", "biopython"], "studierkepler": ["fastme", "skbio", "biopython"],
                 "unj": ["fastme", "decenttree"]}
KINDS = ["continuous", "additive", "integer"]


def run_nj(args, phylolib, folder):
    results = Results(args, "nj", ["algorithm", "matrix", "seed", "taxa", "reference", "result",
                                   "largest_length_difference"])
    for algorithm, tools in NJ_REFERENCES.items():
        for kind in KINDS:
            for seed in range(args.cases):
                d, ids = random_matrix(kind, seed)
                path = os.path.join(folder, "m.txt")
                write_symmetric(d, ids, path)
                tree = phylolib.tree(["algorithm", algorithm, f"--matrix=symmetric:{path}"], folder)
                for tool in tools:
                    if not installed(args, tool):
                        continue
                    if tool == "fastme":
                        reference = fastme_tree(args, d, ids, ["-m", "U" if algorithm == "unj" else "N"], folder)
                    elif tool == "decenttree":
                        reference = decenttree_tree(args, d, ids, folder)
                    elif tool == "skbio":
                        reference = skbio_tree(d, ids)
                    else:
                        reference = biopython_tree(d, ids)
                    # DecentTree computes in single precision, so its branch lengths agree to about 1e-7
                    tolerance = max(args.tolerance, 1e-6) if tool == "decenttree" else args.tolerance
                    result, worst = compare_unrooted(tree, reference, tolerance)
                    results.add([algorithm, kind, seed, len(ids), tool, result, worst], (algorithm, kind, tool, result))
    results.close()


def run_nni_spr(args, phylolib, folder):
    if not installed(args, "fastme"):
        return
    results = Results(args, "nni_spr", ["algorithm", "optimization", "matrix", "seed", "taxa", "result",
                                        "largest_length_difference"])
    for algorithm, method in (("studierkepler", "N"), ("unj", "U")):
        for optimization, options in (("nni", ["-nB"]), ("spr", ["-s"]), ("nni --spr", ["-nB", "-s"])):
            for kind in KINDS:
                for seed in range(args.cases):
                    d, ids = random_matrix(kind, seed)
                    path = os.path.join(folder, "m.txt")
                    write_symmetric(d, ids, path)
                    tree = phylolib.tree(["algorithm", algorithm, f"--matrix=symmetric:{path}", ":", "optimization"]
                                         + optimization.split(), folder)
                    reference = fastme_tree(args, d, ids, ["-m", method] + options, folder)
                    result, worst = compare_unrooted(tree, reference, args.tolerance)
                    results.add([algorithm, optimization, kind, seed, len(ids), result, worst],
                                (algorithm, optimization, kind, result))
    results.close()


LINKAGE = {"sl": "single", "cl": "complete", "upgma": "average", "wpgma": "weighted", "upgmc": "centroid",
           "wpgmc": "median"}


def linkage_matrix(n, kind, repetition):
    """A random matrix for the clustering comparison: continuous, Euclidean, or Hamming distances of random
    binary profiles of 3 or 10 loci, which tie often."""
    rng = np.random.default_rng(n * 31 + repetition * 5 + len(kind))
    if kind == "continuous":
        d = rng.uniform(0.05, 1, (n, n))
    elif kind == "euclidean":
        x = rng.normal(size=(n, 3))
        d = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1))
    else:
        x = rng.integers(0, 2, (n, 3 if kind == "integer3" else 10))
        d = (x[:, None] != x[None]).sum(-1).astype(float)
    d = np.triu(d, 1)
    return d + d.T


def scipy_heights(d, ids, method, squared):
    """SciPy's clustering as cluster heights; the centroid methods are given the distances and return squared ones,
    as PhyloLib, given the squared distances, does."""
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import squareform
    z = linkage(squareform(np.sqrt(d) if squared else d, checks=False), method=method)
    n = len(ids)
    clusters, out = {i: frozenset([ids[i]]) for i in range(n)}, {}
    for k, (a, b, h, _) in enumerate(z):
        c = clusters[int(a)] | clusters[int(b)]
        clusters[n + k] = c
        out[c] = (h * h if squared else h) / 2
    return out


def run_linkage(args, phylolib, folder):
    if not installed(args, "scipy"):
        return
    results = Results(args, "linkage", ["algorithm", "matrix", "taxa", "repetition", "result", "largest_height_difference"])
    for n in (2, 3, 4, 5, 7, 10, 16, 25, 40, 64, 100, 160, 300):
        for kind in ("continuous", "integer3", "integer10", "euclidean"):
            for repetition in range(3 if n <= 40 else 1):
                d = linkage_matrix(n, kind, repetition)
                ids = [f"t{i}" for i in range(n)]
                for algorithm, method in LINKAGE.items():
                    squared = algorithm in ("upgmc", "wpgmc")
                    given = d ** 2 if squared else d
                    path = os.path.join(folder, "m.txt")
                    write_symmetric(given.tolist(), ids, path)
                    mine = rooted_heights(phylolib.tree(["algorithm", algorithm, f"--matrix=symmetric:{path}"], folder))
                    reference = scipy_heights(given, ids, method, squared)
                    if set(mine) != set(reference):
                        result, worst = "topology", ""
                    else:
                        w = max(abs(mine[c] - reference[c]) for c in mine)
                        result, worst = ("same" if w <= args.tolerance * max(1, d.max() ** 2) else "heights"), f"{w:.3g}"
                    results.add([algorithm, kind, n, repetition, result, worst], (algorithm, kind, result))
    results.close()


def run_matrices(args, phylolib, folder):
    if not installed(args, "fastme"):
        return
    results = Results(args, "matrices", ["dataset", "distance", "algorithm", "optimization", "result",
                                         "largest_length_difference"])
    for name, distance, fmt in (("mlst1000.tsv", "hamming", "ml"), ("miss400.tsv", "hamming", "ml"),
                                ("aln300.fasta", "kimura", "fasta")):
        d, log = phylolib.matrix(["distance", distance, f"--dataset={fmt}:{dataset(args, name)}"], folder)
        ids = read_symmetric(os.path.join(folder, "phylolib.txt"))[0]
        path = os.path.join(folder, "m.txt")
        write_symmetric(d.tolist(), ids, path)
        for algorithm, method in (("saitounei", "N"), ("studierkepler", "N"), ("unj", "U")):
            for optimization, options in (("", []), ("nni", ["-nB"]), ("spr", ["-s"]), ("nni --spr", ["-nB", "-s"])):
                if optimization and algorithm == "saitounei":
                    continue
                words = ["algorithm", algorithm, f"--matrix=symmetric:{path}"]
                if optimization:
                    words += [":", "optimization"] + optimization.split()
                tree = phylolib.tree(words, folder)
                reference = fastme_tree(args, d.tolist(), ids, ["-m", method] + options, folder)
                result, worst = compare_unrooted(tree, reference, args.tolerance)
                results.add([name, distance, algorithm, optimization or "none", result, worst],
                            (name, algorithm, optimization or "none", result))
    results.close()


def grapetree_order(path, out):
    """Writes the profiles in the order GrapeTree sorts them: each locus's allele labels ranked as text, the rows
    sorted by these ranks with the last locus as the first key (NumPy's lexsort)."""
    with open(path) as f:
        rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    head, body = rows[0], rows[1:]
    ranks = np.array([np.unique(column, return_inverse=True)[1] for column in np.array([r[1:] for r in body]).T]).T
    with open(out, "w") as f:
        f.write("\t".join(head) + "\n")
        for i in np.lexsort(ranks.T):
            f.write("\t".join(body[i]) + "\n")


def run_mstreev2(args, phylolib, folder):
    """MSTree V2 against GrapeTree, on each dataset as given and in GrapeTree's own order of the profiles, with the
    harmonic tie-break of MSTree V2 and with the eBurst one."""
    if not installed(args, "grapetree"):
        return
    results = Results(args, "mstreev2", ["dataset", "order", "distance", "tiebreak", "pairs",
                                         "pairs_at_another_tree_distance", "phylolib_total_length",
                                         "grapetree_total_length", "result"])
    names = [dataset(args, n) for n in ("mlst500.tsv", "mlst1000.tsv", "miss400.tsv", "hash400.tsv", "cg1200.tsv")]
    if args.listeria:
        names.append(args.listeria)
    total = lambda text: round(sum(length for _, _, length in parse_newick(text)[0]), 6)
    for original in names:
        ordered = os.path.join(folder, "grapetree_order.tsv")
        grapetree_order(original, ordered)
        for order, path in (("as given", original), ("GrapeTree's", ordered)):
            for (distance, option), (tiebreak, heuristic) in [(d, t) for d in (("asymmetric", []),
                                                                               ("wgmlst", ["--wgMLST"]))
                                                              for t in (("harmonic", "harmonic"), ("eburst", "eBurst"))]:
                lbr = ["optimization", "lbr"] + (["--weights=eburst"] if tiebreak == "eburst" else [])
                words = ["distance", distance, f"--dataset=ml:{path}", ":", "algorithm", "edmonds",
                         f"--tiebreak={tiebreak}", "--shortcut=auto", ":"] + lbr + [":", "lengths", "hamming"]
                mine_text = phylolib.tree(words, folder)
                # GrapeTree's -m MSTreeV2 always uses the harmonic tie-break; with eBurst, MSTree V2 is MSTree on the
                # asymmetric distance with recrafting
                method = (["-m", "MSTreeV2"] if heuristic == "harmonic"
                          else ["-m", "MSTree", "-x", "asymmetric", "-t", heuristic, "--recraft"])
                theirs_text = subprocess.run([args.grapetree, "-p", path, "-n", "2"] + method + option,
                                             capture_output=True, text=True).stdout
                mine, theirs = path_metric(mine_text), path_metric(theirs_text)
                keys = sorted(mine)
                name = os.path.basename(original)
                if sorted(theirs) != keys:
                    results.add([name, order, distance, tiebreak, "", "", "", "", "different profiles"],
                                (name, order, distance, tiebreak, "different profiles"))
                    continue
                pairs = len(keys) * (len(keys) - 1) // 2
                bad = sum(1 for x in keys for y in keys if x < y and mine[x][y] != theirs[x][y])
                result = "same tree" if bad == 0 else "different tree"
                results.add([name, order, distance, tiebreak, pairs, bad, total(mine_text), total(theirs_text), result],
                            (name, order, distance, tiebreak, result))
    results.close()


def components(n, edges):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        parent[find(a)] = find(b)
    return [find(i) for i in range(n)]


def refines(a, b):
    """Whether partition a (a label per element) refines partition b."""
    seen = {}
    return all(seen.setdefault(x, y) == y for x, y in zip(a, b))


def same_partition(a, b):
    return refines(a, b) and refines(b, a)


def bounds_of(phylolib, words, ids, folder):
    """Runs cluster bounds; returns the certain and possible cluster of each isolate."""
    out = os.path.join(folder, "bounds.tsv")
    if os.path.exists(out):
        os.remove(out)
    phylolib.run(words + [f"--out=tsv:{out}"])
    with open(out) as f:
        rows = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:3] for l in f.read().splitlines()[1:]}
    return [rows[i][0] for i in ids], [rows[i][1] for i in ids]


def run_snp(args, phylolib, folder):
    if not installed(args, "snp_dists"):
        return
    results = Results(args, "snp", ["seed", "sequences", "sites", "cutoff", "check", "result"])
    for seed in range(args.cases):
        rng = np.random.default_rng(2000 + seed)
        n, length = int(rng.integers(4, 25)), int(rng.choice([30, 200, 1000]))
        divergence, missing = float(rng.choice([0.002, 0.01, 0.05])), float(rng.choice([0, 0.05, 0.2]))
        ids, seqs = random_alignment(seed, n, length, divergence, missing)
        path = os.path.join(folder, "a.fasta")
        write_fasta(ids, seqs, path)
        mine, _ = phylolib.matrix(["distance", "hamming", f"--dataset=fasta:{path}"], folder)
        out = subprocess.run([args.snp_dists, "-q", path], capture_output=True, text=True).stdout.splitlines()
        head = out[0].split("\t")[1:]
        snp = np.zeros((n, n))
        for line in out[1:]:
            p = line.split("\t")
            for name, v in zip(head, p[1:]):
                snp[ids.index(p[0]), ids.index(name)] = float(v)
        cutoff = int(np.median(snp[np.triu_indices(n, 1)]))
        results.add([seed, n, length, cutoff, "hamming equals snp-dists", bool(np.array_equal(mine, snp))],
                    ("hamming equals snp-dists", bool(np.array_equal(mine, snp))))
        missing_site = np.array([[c.upper() not in "ACGT" for c in s] for s in seqs])
        upper = np.array([list(s.upper()) for s in seqs])
        dmax = np.array([[0 if i == j else int(((upper[i] != upper[j]) | missing_site[i] | missing_site[j]).sum())
                          for j in range(n)] for i in range(n)])
        certain, possible = bounds_of(phylolib, ["cluster", "bounds", f"--cutoff={cutoff}", f"--dataset=fasta:{path}"],
                                      ids, folder)
        expected_certain = components(n, [(i, j) for i in range(n) for j in range(i + 1, n) if dmax[i, j] <= cutoff])
        expected_possible = components(n, [(i, j) for i in range(n) for j in range(i + 1, n) if snp[i, j] <= cutoff])
        for check, ok in (("certain = single linkage on D_max", same_partition(certain, expected_certain)),
                          ("possible = single linkage on snp-dists", same_partition(possible, expected_possible))):
            results.add([seed, n, length, cutoff, check, ok], (check, ok))
    results.close()


def bounds_case(phylolib, ids, true_distance, masked_path, fmt, cutoff, called, values, folder):
    """Checks one masked dataset: certain <= true <= possible, and how many isolates the usual clustering, which
    ignores missing calls pair by pair, puts in a wrong cluster."""
    n = len(ids)
    certain, possible = bounds_of(phylolib, ["cluster", "bounds", f"--cutoff={cutoff}", f"--dataset={fmt}:{masked_path}"],
                                  ids, folder)
    true = components(n, [(i, j) for i in range(n) for j in range(i + 1, n) if true_distance[i, j] <= cutoff])
    usual = components(n, [(i, j) for i in range(n) for j in range(i + 1, n)
                           if ((values[i] != values[j]) & called[i] & called[j]).sum() <= cutoff])

    def members(labels):
        groups = defaultdict(set)
        for i, l in enumerate(labels):
            groups[l].add(i)
        return [frozenset(groups[l]) for l in labels]

    t, u, c, p = members(true), members(usual), members(certain), members(possible)
    wrong = [i for i in range(n) if u[i] != t[i]]
    flagged = {i for i in range(n) if c[i] != p[i]}
    return refines(certain, true) and refines(true, possible), len(wrong), sum(i in flagged for i in wrong), len(flagged)


def run_bounds(args, phylolib, folder):
    results = Results(args, "bounds", ["data", "cutoff", "seed", "missing", "certain_true_possible",
                                       "isolates_wrong_when_missing_ignored", "of_these_flagged", "isolates_flagged"])
    if args.listeria:  # complete Listeria profiles, masked with the numbers of missing calls of real profiles
        with open(args.listeria) as f:
            rows = [l.rstrip("\n").split("\t") for l in f]
        rows = rows[1:]
        is_missing = lambda v: not v.isdigit() or int(v) == 0
        loci = len(rows[0]) - 1
        complete = [j for j in range(loci) if not any(is_missing(r[1 + j]) for r in rows)]
        ids = [r[0] for r in rows]
        full = np.array([[int(r[1 + j]) for j in complete] for r in rows])
        per_profile = [sum(is_missing(v) for v in r[1:]) for r in rows]
        n = len(ids)
        true_distance = np.array([(full != full[i]).sum(1) for i in range(n)])
        for seed, cutoff in ((1, 7), (2, 7), (3, 7), (1, 4), (1, 10)):
            rng = random.Random(seed)
            masked = full.copy()
            for i in range(n):
                k = min(per_profile[rng.randrange(n)], len(complete))
                masked[i, rng.sample(range(len(complete)), k)] = 0
            path = os.path.join(folder, "masked.tsv")
            with open(path, "w") as f:
                f.write("id\t" + "\t".join(f"l{k}" for k in range(len(complete))) + "\n")
                for i in range(n):
                    f.write(ids[i] + "\t" + "\t".join(map(str, masked[i])) + "\n")
            ok, wrong, caught, flagged = bounds_case(phylolib, ids, true_distance, path, "ml", cutoff, masked > 0,
                                                     masked, folder)
            results.add(["Listeria", cutoff, seed, "as in real profiles", ok, wrong, caught, flagged],
                        ("Listeria", "certain <= true <= possible", ok))
    ids, seqs = read_fasta(dataset(args, "aln300.fasta"))
    keep = [k for k, s in enumerate(seqs) if "-" not in s]  # the sequences without a run of gaps are complete
    ids, full = [ids[k] for k in keep], np.array([list(seqs[k]) for k in keep])
    n, length = full.shape
    true_distance = np.array([(full != full[i]).sum(1) for i in range(n)])
    upper = np.triu_indices(n, 1)
    for cutoff in sorted({max(1, int(np.percentile(true_distance[upper], q))) for q in (1, 5)}):
        for rate, seed in ((0.005, 1), (0.01, 2), (0.02, 3)):
            rng = random.Random(seed)
            masked = full.copy()
            for i in range(n):
                masked[i, rng.sample(range(length), int(rate * length))] = "N"
            path = os.path.join(folder, "masked.fasta")
            write_fasta(ids, ["".join(r) for r in masked], path)
            ok, wrong, caught, flagged = bounds_case(phylolib, ids, true_distance, path, "fasta", cutoff,
                                                     masked != "N", masked, folder)
            results.add(["simulated alignment", cutoff, seed, f"{rate:.1%} N", ok, wrong, caught, flagged],
                        ("simulated alignment", "certain <= true <= possible", ok))
    results.close()


def thread_cases(args):
    """Every command that computes distances, on the test datasets."""
    d = lambda name: dataset(args, name)
    cases = []
    for name, fmt in (("mlst500.tsv", "ml"), ("miss400.tsv", "ml"), ("hash400.tsv", "ml"), ("cg1200.tsv", "ml"),
                      ("aln300.fasta", "fasta")):
        source = f"--dataset={fmt}:{d(name)}"
        for distance in ("hamming", "missingasdifference", "pairdelete"):
            cases.append(f"distance {distance} {source} --out=symmetric:{{O}}")
        cases.append(f"distance asymmetric {source} --out=asymmetric:{{O}}")
        cases.append(f"distance hamming {source} : algorithm goeburst --out=newick:{{O}}")
        cases.append(f"distance hamming {source} : algorithm studierkepler --out=newick:{{O}}")
        cases.append(f"distance hamming {source} : algorithm upgma --out=newick:{{O}}")
        cases.append(f"distance asymmetric {source} : algorithm edmonds --tiebreak=harmonic --shortcut=auto : "
                     f"optimization lbr : lengths hamming --out=newick:{{O}}")
        cases.append(f"cluster bounds --cutoff=5 {source} --out=tsv:{{O}}")
    source = f"--dataset=fasta:{d('aln300.fasta')}"
    for distance in ("pdistance", "kimura", "f81", "f84", "tn93", "logdet"):
        cases.append(f"distance {distance} {source} --out=symmetric:{{O}}")
    cases.append(f"distance pdistance {source} : correction jukescantor : algorithm unj : optimization nni --spr "
                 f"--out=newick:{{O}}")
    cases.append(f"distance wgmlst --dataset=ml:{d('miss400.tsv')} --out=asymmetric:{{O}}")
    return cases


def run_threads(args, phylolib, folder):
    results = Results(args, "threads", ["command", "threads", "result"])
    for case in thread_cases(args):
        outputs = {}
        for threads in (1, 2, 4):
            out = os.path.join(folder, f"t{threads}.out")
            if os.path.exists(out):
                os.remove(out)
            words = case.replace("{O}", out).split()
            log = phylolib.run(words, threads if threads > 1 else None)
            messages = [re.sub(r"\d+(\.\d+)? seconds.*", "", l) for l in log.splitlines()
                        if "WARNING" in l or "SEVERE" in l]
            content = open(out, "rb").read() if os.path.exists(out) else None
            outputs[threads] = (content, messages)
        for threads in (2, 4):
            result = "same as 1 thread" if outputs[threads] == outputs[1] else "different"
            results.add([case.split(" --dataset")[0], threads, result], (threads, result))
    results.close()


COMPARISONS = {"distances": run_distances, "nj": run_nj, "nni-spr": run_nni_spr, "linkage": run_linkage,
               "matrices": run_matrices, "mstreev2": run_mstreev2, "snp": run_snp, "bounds": run_bounds,
               "threads": run_threads}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    parser.add_argument("comparison", choices=["datasets", "all"] + list(COMPARISONS),
                        help="what to compare; 'all' runs every comparison")
    parser.add_argument("--cases", type=int, default=40,
                        help="random cases of each kind, where a comparison draws them (default: %(default)s)")
    parser.add_argument("--tolerance", type=float, default=1e-9,
                        help="largest difference in a distance, branch length or height for two results to be the "
                             "same (default: %(default)s)")
    parser.add_argument("--phylolib", default=os.path.join(HERE, "..", "..", "PhyloLib", "build", "install", "phylolib"),
                        help="PhyloLib installation from gradle installDist, or a classpath (default: %(default)s)")
    parser.add_argument("--heap", default="4g", help="maximum Java heap for PhyloLib (default: %(default)s)")
    parser.add_argument("--data", default=os.path.join(HERE, "data"),
                        help="folder of the test datasets (default: %(default)s)")
    parser.add_argument("--listeria", help="ReporTree's examples/Listeria/input/Listeria_alleles.tsv, for the "
                                           "mstreev2 and bounds comparisons; left out if not given")
    parser.add_argument("--fastme", default="fastme", help="FastME command (default: %(default)s)")
    parser.add_argument("--decenttree", default="decenttree", help="DecentTree command (default: %(default)s)")
    parser.add_argument("--grapetree", default="grapetree", help="GrapeTree command (default: %(default)s)")
    parser.add_argument("--snp-dists", dest="snp_dists", default="snp-dists",
                        help="snp-dists command (default: %(default)s)")
    parser.add_argument("--results", default=os.path.join(HERE, "results"),
                        help="folder for the CSV files (default: %(default)s)")
    args = parser.parse_args()
    args.checked = {}
    if args.comparison == "datasets":
        run_datasets(args)
        return
    os.makedirs(args.results, exist_ok=True)
    phylolib = PhyloLib(args.phylolib, args.heap)
    names = list(COMPARISONS) if args.comparison == "all" else [args.comparison]
    with tempfile.TemporaryDirectory() as folder:
        for name in names:
            COMPARISONS[name](args, phylolib, folder)


if __name__ == "__main__":
    main()
