package pt.ist.phylolib.command.algorithm.edmonds;

import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.tree.Edge;
import pt.ist.phylolib.data.tree.Tree;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class Forest {

	// the forest's edges by their tree edge, so that it is expanded in the order of the earlier versions
	private final Map<Edge, Integer> edges;
	private final EdgeNodes nodes;
	private final int[] pi;
	private final Set<Integer> rset;
	private final int[] max;

	Forest(int size, EdgeNodes nodes) {
		this.edges = new HashMap<>(size * size - size);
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
		for (int node : edges.values())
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
