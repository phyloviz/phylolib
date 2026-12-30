package net.phyloviz.phylolib.command.algorithm.edmonds;

import java.util.Arrays;

/**
 * No longer used: Edmonds' algorithm now keeps the edges into each vertex in a list, as Tarjan's version for dense
 * graphs does (see {@link Edmonds}). Kept until the code is cleaned up, then deleted.
 * <p>
 * Binomial heaps of edges, one per vertex, that can be joined, as Edmonds' algorithm needs. The edges are numbers and
 * the nodes of the heaps are kept in arrays indexed by them, so that the edges of a complete graph take little memory:
 * a node is an edge, its degree, its first child and its next sibling. The operations, and the order in which they
 * compare the edges, are those of the earlier binomial heap of objects, so that ties are broken in the same way.
 */
@Deprecated
final class BinomialHeaps {

	/**
	 * The order of the edges.
	 */
	interface Order {

		/**
		 * Compares two edges.
		 *
		 * @param a an edge
		 * @param b another edge
		 * @return a negative number, zero or a positive number as {@code a} comes before, with or after {@code b}
		 */
		int compare(int a, int b);

	}

	private static final int NONE = -1;

	private final int[] head;
	private final byte[] degree;
	private final int[] child;
	private final int[] sibling;
	private final Order order;

	/**
	 * Creates empty heaps.
	 *
	 * @param heaps the number of heaps
	 * @param edges the number of edges
	 * @param order the order of the edges
	 */
	BinomialHeaps(int heaps, int edges, Order order) {
		this.head = new int[heaps];
		this.degree = new byte[edges];
		this.child = new int[edges];
		this.sibling = new int[edges];
		this.order = order;
		Arrays.fill(head, NONE);
	}

	boolean isEmpty(int heap) {
		return head[heap] == NONE;
	}

	/**
	 * Adds an edge to a heap.
	 */
	void push(int heap, int edge) {
		degree[edge] = 0;
		child[edge] = NONE;
		sibling[edge] = NONE;
		head[heap] = join(head[heap], edge);
	}

	/**
	 * Moves every edge of another heap into a heap, leaving the other empty.
	 */
	void union(int heap, int other) {
		int roots = head[other];
		head[other] = NONE;
		head[heap] = join(head[heap], roots);
	}

	/**
	 * Removes the smallest edge of a non-empty heap: the first of the smallest roots.
	 *
	 * @return the edge
	 */
	int pop(int heap) {
		int min = head[heap];
		int minPrev = NONE;
		int next = sibling[min];
		int nextPrev = min;
		while (next != NONE) {
			if (order.compare(next, min) < 0) {
				min = next;
				minPrev = nextPrev;
			}
			nextPrev = next;
			next = sibling[next];
		}
		// remove the tree of the minimum and join its children, in reverse order, back into the heap
		if (min == head[heap])
			head[heap] = sibling[min];
		else
			sibling[minPrev] = sibling[min];
		int reversed = NONE;
		int node = child[min];
		while (node != NONE) {
			int following = sibling[node];
			sibling[node] = reversed;
			reversed = node;
			node = following;
		}
		head[heap] = join(head[heap], reversed);
		return min;
	}

	private void link(int root, int other) {
		sibling[other] = child[root];
		child[root] = other;
		degree[root]++;
	}

	/**
	 * Joins two lists of roots into the roots of one heap.
	 */
	private int join(int first, int second) {
		int newHead = merge(first, second);
		if (newHead == NONE)
			return NONE;
		int prev = NONE;
		int curr = newHead;
		int next = sibling[newHead];
		while (next != NONE) {
			if (degree[curr] != degree[next] || (sibling[next] != NONE && degree[sibling[next]] == degree[curr])) {
				prev = curr;
				curr = next;
			} else if (order.compare(curr, next) < 0) {
				sibling[curr] = sibling[next];
				link(curr, next);
			} else {
				if (prev == NONE)
					newHead = next;
				else
					sibling[prev] = next;
				link(next, curr);
				curr = next;
			}
			next = sibling[curr];
		}
		return newHead;
	}

	/**
	 * Merges two lists of roots by degree, the first list first among equal degrees.
	 */
	private int merge(int first, int second) {
		if (first == NONE)
			return second;
		if (second == NONE)
			return first;
		int head;
		if (degree[first] <= degree[second]) {
			head = first;
			first = sibling[first];
		} else {
			head = second;
			second = sibling[second];
		}
		int tail = head;
		while (first != NONE && second != NONE) {
			if (degree[first] <= degree[second]) {
				sibling[tail] = first;
				first = sibling[first];
			} else {
				sibling[tail] = second;
				second = sibling[second];
			}
			tail = sibling[tail];
		}
		sibling[tail] = first != NONE ? first : second;
		return head;
	}

}
