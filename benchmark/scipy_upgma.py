#!/usr/bin/env python3
"""Reference for the UPGMA case: reads a PhyloLib symmetric matrix and clusters it with SciPy's average linkage.

Usage: scipy_upgma.py <matrix> <output>

The matrix is PhyloLib's symmetric format: one line per profile, its name followed by its distances to the profiles
of the lines above it. The output holds SciPy's linkage, one merge per line. Reading the text takes part of the time,
as it does for PhyloLib, which reads the same file.
"""

import sys

import numpy as np
from scipy.cluster.hierarchy import linkage


def read_condensed(path):
    """Reads the matrix into SciPy's condensed form, with the profiles numbered from the last line to the first."""
    rows = []
    with open(path) as f:
        for line in f:
            name, _, distances = line.rstrip("\n").partition("\t")
            rows.append(np.fromstring(distances, sep="\t") if distances else np.empty(0))
    n = len(rows)
    # SciPy's condensed form lists the upper triangle by rows. Line j holds d(j, i) for i < j, so numbering the
    # profiles backwards, k = n - 1 - j, makes line j, read from its end, the row of k in that upper triangle.
    condensed = np.concatenate([rows[j][::-1] for j in range(n - 1, 0, -1)])
    return condensed, n


def main():
    matrix, output = sys.argv[1], sys.argv[2]
    condensed, n = read_condensed(matrix)
    tree = linkage(condensed, method="average")
    # back to the numbers of the lines: leaves are 0 to n - 1, merged clusters n and above
    for column in (0, 1):
        leaves = tree[:, column] < n
        tree[leaves, column] = n - 1 - tree[leaves, column]
    np.savetxt(output, tree)


if __name__ == "__main__":
    main()
