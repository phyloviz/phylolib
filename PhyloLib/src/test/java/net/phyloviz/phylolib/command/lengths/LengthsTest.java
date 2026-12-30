package net.phyloviz.phylolib.command.lengths;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Command;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.distance.Asymmetric;
import net.phyloviz.phylolib.command.distance.Distance;
import net.phyloviz.phylolib.command.distance.Hamming;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.tree.Edge;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertTrue;

public class LengthsTest {

	// Example of section 5 of the missing-data models document, one character per locus, a space being missing
	private static final Dataset EXAMPLE = new Dataset(Arrays.asList(
			new Profile("ST1", "1111"), new Profile("ST2", "1111"), new Profile("ST3", "121 "), new Profile("ST4", "12  ")));

	private static Lengths lengths(Distance distance) {
		Context context = new Context();
		Options options = new Options();
		context.setDataset(options, EXAMPLE);
		Lengths lengths = new Lengths(distance);
		try {
			lengths.init(context, options);
		} catch (Exception e) {
			throw new AssertionError(e);
		}
		return lengths;
	}

	private static Tree tree(String[] ids, Edge... edges) {
		return new Tree(ids, new ArrayList<>(Arrays.asList(edges)));
	}

	private static List<Edge> edges(Tree tree) {
		return tree.edges().toList();
	}

	@Test
	public void process_Hamming_KeepsEdgesAndSetsCounts() {
		String[] ids = EXAMPLE.ids();
		Tree tree = tree(ids, new Edge(0, 1, 0.5), new Edge(0, 2, 0.25), new Edge(2, 3, 0.75));

		Tree result = lengths(new Hamming()).process(tree);

		assertEquals(result.ids(), ids);
		assertEquals(edges(result), List.of(new Edge(0, 1, 0), new Edge(0, 2, 1), new Edge(2, 3, 0)));
	}

	@Test
	public void process_TreeInAnotherOrder_MatchesProfilesByName() {
		String[] ids = { "ST4", "ST1" };
		Tree tree = tree(ids, new Edge(1, 0, 0.5));

		Tree result = lengths(new Hamming()).process(tree);

		assertEquals(result.ids(), ids);
		assertEquals(edges(result), List.of(new Edge(1, 0, 1)));
	}

	@Test
	public void process_Asymmetric_UsesParentToChildAndWarns() {
		Lengths lengths = lengths(new Asymmetric());
		Tree tree = tree(EXAMPLE.ids(), new Edge(0, 3, 0));

		assertEquals(lengths.warnings(tree).size(), 1);
		// ST4 is the reference: loci 1 and 2 are compared and locus 2 differs
		assertEquals(edges(lengths.process(tree)), List.of(new Edge(0, 3, 0.5)));
	}

	@Test
	public void warnings_Symmetric_None() {
		assertTrue(lengths(new Hamming()).warnings(tree(EXAMPLE.ids())).isEmpty());
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void process_NodeNotInDataset_Fails() {
		lengths(new Hamming()).process(tree(new String[] { "ST1", "_" }, new Edge(0, 1, 1)));
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void process_InternalNodeWithoutId_Fails() {
		// as in a neighbour-joining tree, node 4 is an internal node that has no id
		lengths(new Hamming()).process(tree(EXAMPLE.ids(), new Edge(4, 0, 1), new Edge(4, 1, 1)));
	}

	@Test
	public void command_TypesAreTheDistances() throws Exception {
		Object type = Command.LENGTHS.type("hamming").newInstance();

		assertTrue(type instanceof Hamming);
		assertTrue(Command.LENGTHS.adapt(type) instanceof Lengths);
	}

}
