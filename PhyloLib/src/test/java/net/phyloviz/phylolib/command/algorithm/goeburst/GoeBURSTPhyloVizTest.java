package net.phyloviz.phylolib.command.algorithm.goeburst;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.command.distance.Hamming;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.tree.Tree;

import java.util.Arrays;
import java.util.Set;
import java.util.stream.Collectors;

import static org.testng.Assert.assertEquals;

/**
 * Checks goeBURST against the PHYLOViZ desktop application, whose results these expected values are.
 */
public class GoeBURSTPhyloVizTest {

	private static Tree goeburst(Dataset dataset, int level) {
		Context context = new Context();
		context.setDataset(new Options(), dataset);
		Options options = new Options();
		options.put(Option.LVS, String.valueOf(level));
		GoeBURST goeburst = new GoeBURST();
		goeburst.init(context, options);
		return goeburst.process(new Hamming().process(dataset));
	}

	private static Set<Set<String>> edges(Tree tree) {
		return tree.edges().map(e -> Set.of(tree.ids()[e.from()], tree.ids()[e.to()])).collect(Collectors.toSet());
	}

	@Test
	public void process_SameEdgesAsPhyloViz() {
		// the previous implementation linked 1 and 2 instead of 2 and 5: it counted variants over every profile and
		// chose among equal distances by the order in which Prim's algorithm reached the profiles
		Dataset dataset = new Dataset(Arrays.asList(new Profile("1", "11211"), new Profile("2", "12111"),
				new Profile("3", "21112"), new Profile("4", "12221"), new Profile("5", "21111")), Origin.ALLELIC);

		assertEquals(edges(goeburst(dataset, 2)),
				Set.of(Set.of("1", "4"), Set.of("1", "5"), Set.of("2", "5"), Set.of("3", "5")));
	}

	@Test
	public void process_IdenticalProfiles_OneSequenceTypeWithItsFrequency() {
		// B is a copy of A, so A stands for two isolates; D differs from A only where D has a missing call
		Dataset dataset = new Dataset(Arrays.asList(new Profile("A", "1111"), new Profile("B", "1111"),
				new Profile("C", "1211"), new Profile("D", "111 ")), Origin.ALLELIC);

		Tree tree = goeburst(dataset, 1);

		// A-D at distance 0 first; then A-C and C-D tie on variants, and A-C wins by the frequency of A
		assertEquals(edges(tree), Set.of(Set.of("A", "B"), Set.of("A", "D"), Set.of("A", "C")));
		assertEquals(tree.edges().filter(e -> tree.ids()[e.to()].equals("B")).findFirst().orElseThrow().distance(), 0.0);
	}

	@Test
	public void process_IdenticalProfilesAlone_SameClonalComplex() {
		// the previous implementation never linked profiles at distance 0, leaving A and B in different complexes
		Dataset dataset = new Dataset(Arrays.asList(new Profile("A", "1111"), new Profile("B", "1111"),
				new Profile("C", "2222")), Origin.ALLELIC);

		assertEquals(edges(goeburst(dataset, 1)), Set.of(Set.of("A", "B")));
	}

}
