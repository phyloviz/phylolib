package net.phyloviz.phylolib.command.cluster;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Option;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.data.clustering.Clustering;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;

import java.util.Arrays;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertTrue;

public class BoundsTest {

	// Example of sections 5 and 13 of the missing-data models document, one character per locus, a space being missing
	private static final Dataset EXAMPLE = new Dataset(Arrays.asList(
			new Profile("ST1", "1111"), new Profile("ST2", "1111"), new Profile("ST3", "121 "), new Profile("ST4", "12  ")));

	private static Clustering bounds(Dataset dataset, String cutoff) {
		return bounds(dataset, cutoff, 1);
	}

	private static Clustering bounds(Dataset dataset, String cutoff, int threads) {
		Options options = new Options();
		options.put(Option.CUTOFF, cutoff);
		options.put(Option.THREADS, String.valueOf(threads));
		Context context = new Context();
		// the option is read and removed before the command is initialized, as the program does
		context.threads(options);
		Bounds bounds = new Bounds();
		bounds.init(context, options);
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

	@Test
	public void process_SeveralThreads_SameClustersAndCountsAsOneThread() {
		// 25 groups of 10 profiles, each group a pattern of its own, the profiles of a group differing at one locus
		// and one of them with a missing call: more pairs than the threshold below which they are compared in the
		// calling thread whatever --threads says
		Profile[] profiles = new Profile[250];
		for (int i = 0; i < profiles.length; i++) {
			char[] loci = new char[12];
			int pattern = i / 10 * 7919;
			for (int l = 0; l < loci.length; l++) {
				loci[l] = (char) ('1' + pattern % 5);
				pattern /= 5;
			}
			int member = i % 10;
			int locus = member % loci.length;
			loci[locus] = (char) ('1' + (loci[locus] - '1' + 1) % 5);
			if (member == 3)
				loci[locus + 1] = ' ';
			profiles[i] = new Profile("p" + i, new String(loci));
		}
		Dataset dataset = new Dataset(Arrays.asList(profiles));

		Clustering one = bounds(dataset, "2", 1);
		Clustering several = bounds(dataset, "2", 4);

		// the clusters are neither all one nor all apart, and some pairs are undetermined, so this can hold by chance
		assertTrue(count(one, "certain") > 1 && count(one, "certain") < profiles.length);
		assertTrue(count(one, "possible") > 1 && count(one, "possible") < count(one, "certain"));
		assertTrue(Arrays.stream(one.columns().get("undetermined")).sum() > 0);
		assertEquals(several.columns().get("certain"), one.columns().get("certain"));
		assertEquals(several.columns().get("possible"), one.columns().get("possible"));
		assertEquals(several.columns().get("undetermined"), one.columns().get("undetermined"));
	}

	private static int count(Clustering clustering, String column) {
		return Arrays.stream(clustering.columns().get(column)).max().orElse(0);
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void init_NoCutoff_Fails() {
		new Bounds().init(new Context(), new Options());
	}

}
