package net.phyloviz.phylolib.command.algorithm.edmonds;

/**
 * No longer used: Edmonds' algorithm now raises the weights of the edges themselves when it contracts a cycle (see
 * {@link Edmonds}). Kept until the code is cleaned up, then deleted.
 * <p>
 * A disjoint set whose sets each carry a weight, the amount added to the weight of every edge into the set.
 * <p>
 * The weight of an element is its own offset plus the offsets of its ancestors up to the representative of its set,
 * whose offset is the weight of the whole set; finding the set compresses the path and folds the offsets of the
 * skipped ancestors into the element, so that the weight of every element stays correct.
 */
@Deprecated
final class WeightedDisjointSet extends DisjointSet {

	private final double[] weight;

	WeightedDisjointSet(int n) {
		super(n);
		this.weight = new double[this.size];
	}

	/**
	 * Gets the weight of the given element: the weight of its set plus its own offset within the set.
	 */
	double findWeight(int i) {
		int root = findSet(i);
		return i == root ? weight[i] : weight[i] + weight[root];
	}

	/**
	 * Adds the given amount to the weight of the set of the given element, and so to every element of that set.
	 */
	void addWeight(int i, double w) {
		weight[findSet(i)] += w;
	}

	@Override
	int findSet(int i) {
		int parent = pi[i];
		if (parent == i)
			return i;
		int root = findSet(parent); // the depth is at most the logarithm of the size, as sets are joined by rank
		if (parent != root) {
			// the parent now points to the root, with its offset relative to the root: fold it into this element
			weight[i] += weight[parent];
			pi[i] = root;
		}
		return root;
	}

	@Override
	void unionSet(int i, int j) {
		i = findSet(i);
		j = findSet(j);
		if (i == j)
			return;
		int child = i, root = j;
		if (rank[i] > rank[j]) {
			child = j;
			root = i;
		} else if (rank[i] == rank[j])
			rank[j]++;
		// the elements of the child set keep their weights: their offsets become relative to the new root
		pi[child] = root;
		weight[child] -= weight[root];
	}

}
