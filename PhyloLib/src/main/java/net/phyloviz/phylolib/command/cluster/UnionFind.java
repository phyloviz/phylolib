package net.phyloviz.phylolib.command.cluster;

/**
 * Disjoint sets over the integers 0 to n - 1, with union by size and path halving.
 */
final class UnionFind {

	private final int[] parent;
	private final int[] size;

	UnionFind(int n) {
		parent = new int[n];
		size = new int[n];
		for (int i = 0; i < n; i++) {
			parent[i] = i;
			size[i] = 1;
		}
	}

	int find(int i) {
		while (parent[i] != i) {
			parent[i] = parent[parent[i]];
			i = parent[i];
		}
		return i;
	}

	void union(int i, int j) {
		int a = find(i);
		int b = find(j);
		if (a == b)
			return;
		if (size[a] < size[b]) {
			int t = a;
			a = b;
			b = t;
		}
		parent[b] = a;
		size[a] += size[b];
	}

	/**
	 * Numbers the sets from 1, in the order in which their first member appears.
	 *
	 * @return the number of the set of each element
	 */
	int[] labels() {
		int n = parent.length;
		int[] byRoot = new int[n];
		int[] labels = new int[n];
		int next = 0;
		for (int i = 0; i < n; i++) {
			int root = find(i);
			if (byRoot[root] == 0)
				byRoot[root] = ++next;
			labels[i] = byRoot[root];
		}
		return labels;
	}

}
