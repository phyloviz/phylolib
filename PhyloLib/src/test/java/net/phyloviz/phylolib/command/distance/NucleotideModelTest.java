package net.phyloviz.phylolib.command.distance;

import org.testng.annotations.Test;
import net.phyloviz.phylolib.command.correction.JukesCantor;
import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.data.dataset.Dataset;
import net.phyloviz.phylolib.data.dataset.Profile;
import net.phyloviz.phylolib.data.matrix.Matrix;
import net.phyloviz.phylolib.exception.UndefinedDistanceException;

import java.util.List;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertThrows;

/**
 * Compares the nucleotide models with scikit-bio 0.7 ({@code f81}, {@code f84}, {@code tn93}, {@code k2p},
 * {@code jc69} and {@code paralin}, given the base frequencies of the whole alignment), for profiles a and c of a small alignment, whose
 * base frequencies are A 0.2875, C 0.2125, G 0.2875 and T 0.2125.
 */
public class NucleotideModelTest {

	private static final double EPSILON = 1e-12;

	private static Dataset alignment() {
		return new Dataset(List.of(
				new Profile("a", "ACGTACGTACGTACGTAAGG"),
				new Profile("b", "ACGTACGTACGTATGTAAGA"),
				new Profile("c", "ATGTACGCACGTACGAAAGG"),
				new Profile("d", "ACGTTCGTACGTACGTCCGG")), Origin.SEQUENCE);
	}

	private static double ac(Distance distance) {
		return distance.process(alignment()).distance(0, 2);
	}

	@Test
	public void f81_AsScikitBio() {
		assertEquals(ac(new F81()), 0.16751006100662658, EPSILON);
	}

	@Test
	public void f84_AsScikitBio() {
		assertEquals(ac(new F84()), 0.17021431283784325, EPSILON);
	}

	@Test
	public void tn93_AsScikitBio() {
		assertEquals(ac(new TN93()), 0.19932966635604835, EPSILON);
	}

	@Test
	public void logDet_AsScikitBioParalin() {
		assertEquals(ac(new LogDet()), 0.2740962783733547, EPSILON);
	}

	@Test
	public void logDet_Identical_Zero() {
		Dataset same = new Dataset(List.of(new Profile("a", "ACGT"), new Profile("b", "ACGT")), Origin.SEQUENCE);

		assertEquals(new LogDet().process(same).distance(0, 1), 0.0);
	}

	@Test
	public void logDet_IdenticalWithoutEveryBase_Zero() {
		// sites holding only A and G: equal sequences are 0 apart, not an undefined distance
		Dataset same = new Dataset(List.of(new Profile("a", "AGAGAG"), new Profile("b", "AGAGAG")), Origin.SEQUENCE);

		assertEquals(new LogDet().process(same).distance(0, 1), 0.0);
	}

	@Test
	public void gamma_AsScikitBio() {
		F81 f81 = new F81();
		f81.gamma(Gamma.of(0.5));
		TN93 tn93 = new TN93();
		tn93.gamma(Gamma.of(0.5));
		Kimura kimura = new Kimura();
		kimura.gamma(Gamma.of(0.5));

		assertEquals(ac(f81), 0.2115589766044044, EPSILON);
		assertEquals(ac(tn93), 0.4163361828185902, EPSILON);
		assertEquals(ac(kimura), 0.22376543209876543, EPSILON);
	}

	@Test
	public void jukesCantorGamma_AsScikitBio() {
		Matrix proportions = new PDistance().process(alignment());
		JukesCantor jukesCantor = new JukesCantor();
		jukesCantor.gamma(Gamma.of(0.5));

		assertEquals(jukesCantor.process(proportions).distance(0, 2), 0.21093749999999992, EPSILON);
	}

	@Test
	public void identical_Zero() {
		Dataset same = new Dataset(List.of(new Profile("a", "ACGT"), new Profile("b", "ACGT")), Origin.SEQUENCE);

		assertEquals(new TN93().process(same).distance(0, 1), 0.0);
	}

	@Test
	public void missingBase_Throws() {
		Dataset noT = new Dataset(List.of(new Profile("a", "ACGA"), new Profile("b", "ACGG")), Origin.SEQUENCE);

		assertThrows(UndefinedDistanceException.class, () -> new F84().process(noT));
	}

	@Test
	public void tooDivergent_Throws() {
		Dataset far = new Dataset(List.of(new Profile("a", "AACCGGTT"), new Profile("b", "CCAATTGG")), Origin.SEQUENCE);

		// the distances are computed when they are first read, here all at once
		assertThrows(UndefinedDistanceException.class, () -> new F81().process(far).store());
	}

}
