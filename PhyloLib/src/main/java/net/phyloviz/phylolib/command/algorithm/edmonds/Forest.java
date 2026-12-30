package net.phyloviz.phylolib.command.algorithm.edmonds;

import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class Forest {

	// the forest's edges by their tree edge, in the order in which they were added
	private final Map<Edge, Integer> edges;
	// the number of buckets of the hash table in which the earlier versions kept them
	private final int buckets;
	private final EdgeNodes nodes;
	private final int[] pi;
	private final Set<Integer> rset;
	private final int[] max;

	Forest(int size, EdgeNodes nodes) {
		this.edges = new LinkedHashMap<>();
		this.buckets = buckets((long) size * size - size);
		this.nodes = nodes;
		this.pi = new int[size];
		this.rset = new HashSet<>();
		this.max = new int[size];
		for (int i = 0; i < size; i++) {
			this.max[i] = i;
			this.pi[i] = EdgeNodes.NONE;
		}
	}

	void add(int node) {
		edges.put(nodes.asEdge(node), node);
	}

	void addPi(int p, int node) {
		pi[p] = node;
	}

	void addEntryToRset(int root) {
		rset.add(root);
	}

	void updateMax(int p1, int p2) {
		max[p1] = max[p2];
	}

	Tree expansion(Matrix matrix) {
		Tree tree = new Tree(matrix.ids());
		List<Integer> roots = new ArrayList<>();
		for (int node : earlierOrder())
			if (nodes.isRoot(node))
				roots.add(node);
		for (int root : rset) {
			int node = pi[max[root]];
			if (node != EdgeNodes.NONE)
				removeFromRoots(node, roots);
		}
		while (!roots.isEmpty()) {
			int node = roots.remove(0);
			if (nodes.removed(node))
				continue;
			tree.add(nodes.asEdge(node));
			removeFromRoots(pi[nodes.to(node)], roots);
		}
		return tree;
	}

	/**
	 * Gets the forest's edges in the order in which the earlier versions went through them: they kept them in a
	 * {@link HashMap} created for n(n - 1) entries, which goes through its buckets in order and, within a bucket, through
	 * the entries in the order in which they were added. With at most 2n entries in so many buckets, that table is never
	 * resized nor are its buckets made trees, so this order is that of the bucket of each edge, and then of addition.
	 */
	private List<Integer> earlierOrder() {
		List<Map.Entry<Edge, Integer>> entries = new ArrayList<>(edges.entrySet());
		entries.sort(Comparator.comparingInt(entry -> bucket(entry.getKey())));
		List<Integer> order = new ArrayList<>(entries.size());
		for (Map.Entry<Edge, Integer> entry : entries)
			order.add(entry.getValue());
		return order;
	}

	private int bucket(Edge edge) {
		int h = edge.hashCode();
		return (h ^ (h >>> 16)) & (buckets - 1);
	}

	/**
	 * Gets the number of buckets of a {@link HashMap} created for the given number of entries: the smallest power of
	 * two not below it, from 1 to 2³⁰.
	 */
	static int buckets(long entries) {
		if (entries <= 1)
			return 1;
		if (entries >= 1 << 30)
			return 1 << 30;
		return Integer.highestOneBit((int) entries - 1) << 1;
	}

	private void removeFromRoots(int node, List<Integer> roots) {
		for (; node != EdgeNodes.NONE; node = nodes.parent(node)) {
			nodes.remove(node);
			for (int child = nodes.firstChild(node); child != EdgeNodes.NONE; child = nodes.nextSibling(child)) {
				nodes.parent(child, EdgeNodes.NONE);
				roots.add(child);
			}
		}
	}

}
