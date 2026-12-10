package net.phyloviz.phylolib.command.algorithm.edmonds;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.distance.Asymmetric;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.matrix.MatrixKind;
import net.phyloviz.phylolib.data.matrix.Scale;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.Arrays;
import java.util.Set;
import java.util.stream.Collectors;

import static org.testng.Assert.assertEquals;

public class EdmondsOptionsTest {

	// counts: a is 1 from b and c, d is 4 from c and 5 from a and b; by harmonic mean the order is a, c, b, d
	private static final Matrix COUNTS = new Matrix(false, new String[] { "a", "b", "c", "d" }, new double[][] {
			{ 0, 1, 1, 5 },
			{ 1, 0, 2, 5 },
			{ 1, 2, 0, 4 },
			{ 5, 5, 4, 0 } }).describedAs(new MatrixKind(Scale.COUNT, Origin.ALLELIC));

	private static Tree edmonds(Context context, Matrix matrix, String tiebreak, String shortcut) throws Exception {
		Options options = new Options();
		if (tiebreak != null)
			options.put(Option.TIEBREAK, tiebreak);
		if (shortcut != null)
			options.put(Option.SHORTCUT, shortcut);
		Edmonds edmonds = new Edmonds();
		edmonds.init(context, options);
		return edmonds.process(matrix);
	}

	private static Set<String> edges(Tree tree) {
		return tree.edges().map(e -> tree.ids()[e.from()] + "-" + tree.ids()[e.to()]).collect(Collectors.toSet());
	}

	@Test
	public void process_NoOptions_Exact() throws Exception {
		// the matrix is symmetric, so the optimum may be rooted anywhere: compare the edges without direction
		Tree tree = edmonds(new Context(), COUNTS, null, null);

		assertEquals(tree.edges().map(e -> Set.of(tree.ids()[e.from()], tree.ids()[e.to()])).collect(Collectors.toSet()),
				Set.of(Set.of("a", "b"), Set.of("a", "c"), Set.of("c", "d")));
	}

	@Test
	public void process_Tiebreak_SameTreeWhenNoTies() throws Exception {
		assertEquals(edges(edmonds(new Context(), COUNTS, "harmonic", null)), Set.of("a-b", "a-c", "c-d"));
	}

	@Test
	public void process_Shortcut_AttachesCloseProfilesToTheMoreCentral() throws Exception {
		// b and c are within 2 of a, the most central, and are attached to it first; a takes over their outgoing
		// edges, so d hangs from a, as in GrapeTree
		Tree tree = edmonds(new Context(), COUNTS, "harmonic", "auto");

		assertEquals(edges(tree), Set.of("a-b", "a-c", "a-d"));
		// the edges carry the lengths with which MSTree V2 builds the tree: a took over c's distance 4 to d
		assertEquals(tree.edges().filter(e -> e.to() == 3).findFirst().orElseThrow().distance(), 4.0);
	}

	@Test
	public void process_IdenticalProfiles_AttachedToTheFirstWithLengthZero() throws Exception {
		Dataset dataset = new Dataset(Arrays.asList(new Profile("ST1", "1111"), new Profile("ST2", "121 "),
				new Profile("ST3", "1111")), Origin.ALLELIC);
		Context context = new Context();
		context.setDataset(new Options(), dataset);

		Tree tree = edmonds(context, new Asymmetric().process(dataset), "harmonic", "auto");

		assertEquals(edges(tree), Set.of("ST1-ST2", "ST1-ST3"));
		assertEquals(tree.edges().filter(e -> e.to() == 2).findFirst().orElseThrow().distance(), 0.0);
	}

	@Test
	public void edmondsLength_AsGrapeTreeReadsItBack() {
		// round(d) + weight + 0.999995, written with five decimals, read in single precision, less 1
		assertEquals(Edmonds.edmondsLength(3, 0.25, true), 3.0);
		// from the most central profile, weight 0: 1.999995 is read back below 2, so the length is 1 less
		assertEquals(Edmonds.edmondsLength(1, 0, true), 0.0);
		// but 4.999995 is rounded up to 5 in single precision, so the length stays 4
		assertEquals(Edmonds.edmondsLength(4, 0, true), 4.0);
		assertEquals(Edmonds.shortcutLength(2, 0.5, true), 2.0);
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void process_ProportionsWithoutProfiles_Fails() throws Exception {
		Dataset dataset = new Dataset(Arrays.asList(new Profile("ST1", "1111"), new Profile("ST2", "121 ")),
				Origin.ALLELIC);

		edmonds(new Context(), new Asymmetric().process(dataset), "harmonic", null);
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void init_UnknownTiebreak_Fails() throws Exception {
		edmonds(new Context(), COUNTS, "other", null);
	}

}
