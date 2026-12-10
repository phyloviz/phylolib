package net.phyloviz.phylolib.command.cluster;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.clustering.Clustering;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;

import java.util.Arrays;

import static org.testng.Assert.assertEquals;

public class BoundsTest {

	// Example of sections 5 and 13 of the missing-data models document, one character per locus, a space being missing
	private static final Dataset EXAMPLE = new Dataset(Arrays.asList(
			new Profile("ST1", "1111"), new Profile("ST2", "1111"), new Profile("ST3", "121 "), new Profile("ST4", "12  ")));

	private static Clustering bounds(Dataset dataset, String cutoff) {
		Options options = new Options();
		options.put(Option.CUTOFF, cutoff);
		Bounds bounds = new Bounds();
		bounds.init(null, options);
		return bounds.process(dataset);
	}

	@Test
	public void process_Cutoff1_CertainSplitsPossibleJoins() {
		Clustering clustering = bounds(EXAMPLE, "1");

		assertEquals(clustering.columns().get("certain"), new int[] { 1, 1, 2, 3 });
		assertEquals(clustering.columns().get("possible"), new int[] { 1, 1, 1, 1 });
		assertEquals(clustering.columns().get("undetermined"), new int[] { 2, 2, 3, 3 });
	}

	@Test
	public void process_Cutoff2_BothJoin() {
		Clustering clustering = bounds(EXAMPLE, "2");

		assertEquals(clustering.columns().get("certain"), new int[] { 1, 1, 1, 1 });
		assertEquals(clustering.columns().get("possible"), new int[] { 1, 1, 1, 1 });
		assertEquals(clustering.columns().get("undetermined"), new int[] { 1, 1, 0, 2 });
	}

	@Test
	public void process_Cutoff0_OnlyIdenticalCompleteProfiles() {
		Clustering clustering = bounds(EXAMPLE, "0");

		assertEquals(clustering.columns().get("certain"), new int[] { 1, 1, 2, 3 });
		assertEquals(clustering.columns().get("possible"), new int[] { 1, 1, 2, 2 });
	}

	@Test
	public void process_NoMissingCalls_CertainEqualsPossible() {
		Dataset complete = new Dataset(Arrays.asList(
				new Profile("a", "111"), new Profile("b", "112"), new Profile("c", "222"), new Profile("d", "223")));

		Clustering clustering = bounds(complete, "1");

		assertEquals(clustering.columns().get("certain"), clustering.columns().get("possible"));
		assertEquals(clustering.columns().get("certain"), new int[] { 1, 1, 2, 2 });
		assertEquals(clustering.columns().get("undetermined"), new int[] { 0, 0, 0, 0 });
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void init_NoCutoff_Fails() {
		new Bounds().init(null, new Options());
	}

}
