package net.phyloviz.phylolib.command.optimization;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.algorithm.edmonds.Edmonds;
import net.phyloviz.phylolib.command.distance.Asymmetric;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;

import static org.testng.Assert.assertEquals;

/**
 * Checks local branch recrafting against GrapeTree's MSTree V2, whose results these expected values are.
 */
public class LBRTest {

	// nine profiles of twelve loci, a space being a missing call
	private static final List<Profile> PROFILES = Arrays.asList(
			new Profile("p0", "112 1112 211"), new Profile("p1", "222221111122"), new Profile("p2", " 12212212211"),
			new Profile("p3", "221122211222"), new Profile("p4", "121222221211"), new Profile("p5", "121121112221"),
			new Profile("p6", "122111111121"), new Profile("p7", "221 21   111"), new Profile("p8", "2221122 2212"));

	private static Set<Set<String>> mstreev2(List<Profile> profiles) throws Exception {
		Dataset dataset = new Dataset(profiles, Origin.ALLELIC);
		Context context = new Context();
		Options none = new Options();
		context.setDataset(none, dataset);
		Matrix matrix = new Asymmetric().process(dataset);
		context.setMatrix(none, matrix);

		Options prepare = new Options();
		prepare.put(Option.TIEBREAK, "harmonic");
		prepare.put(Option.SHORTCUT, "auto");
		Edmonds edmonds = new Edmonds();
		edmonds.init(context, prepare);
		Tree tree = edmonds.process(matrix);

		LBR lbr = new LBR();
		lbr.init(context, new Options());
		Tree result = lbr.process(tree);
		return result.edges().map(e -> Set.of(result.ids()[e.from()], result.ids()[e.to()])).collect(Collectors.toSet());
	}

	private static Set<Set<String>> edges(String... pairs) {
		return Arrays.stream(pairs).map(p -> Set.of(p.split("-"))).collect(Collectors.toSet());
	}

	@Test
	public void process_SameTreeAsGrapeTree() throws Exception {
		// before recrafting, MSTree V2 has p0-p6 and p3-p4; recrafting moves them to p0-p5 and p4-p5
		assertEquals(mstreev2(PROFILES), edges("p0-p5", "p1-p6", "p2-p8", "p3-p5", "p3-p8", "p4-p5", "p5-p6", "p5-p7"));
	}

	@Test
	public void process_IdenticalProfiles_AttachedWithLengthZero() throws Exception {
		List<Profile> profiles = new ArrayList<>(PROFILES);
		profiles.add(new Profile("p0copy", "112 1112 211"));

		Set<Set<String>> expected = edges("p0-p5", "p1-p6", "p2-p8", "p3-p5", "p3-p8", "p4-p5", "p5-p6", "p5-p7",
				"p0-p0copy");
		assertEquals(mstreev2(profiles), expected);
	}

	@Test
	public void contemporary_SameAsGrapeTree() {
		// GrapeTree's contemporary(a0, a1, b, c, n) for these arguments
		assertEquals(LBR.contemporary(1, 1, 2, 2, 12), true);
		assertEquals(LBR.contemporary(2, 1, 3, 1, 12), false);
		assertEquals(LBR.contemporary(1, 2, 1, 3, 12), true);
		assertEquals(LBR.contemporary(3, 3, 2, 1, 12), true);
		assertEquals(LBR.contemporary(0, 0, 2, 2, 12), true);
		assertEquals(LBR.contemporary(1, 1, 6, 1, 12), false);
		assertEquals(LBR.contemporary(2, 5, 4, 3, 12), true);
		assertEquals(LBR.contemporary(4, 1, 3, 4, 100), false);
		assertEquals(LBR.contemporary(10, 20, 15, 12, 300), true);
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void init_UnknownWeights_Fails() throws Exception {
		Context context = new Context();
		context.setMatrix(new Options(), new Matrix(true, new String[] { "a" }, new double[][] { {} }));
		Options options = new Options();
		options.put(Option.WEIGHTS, "other");
		new LBR().init(context, options);
	}

}
