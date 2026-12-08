package pt.ist.phylolib.command;

import org.testng.annotations.Test;
import pt.ist.phylolib.cli.Options;
import pt.ist.phylolib.command.algorithm.edmonds.Edmonds;
import pt.ist.phylolib.command.algorithm.gcp.SL;
import pt.ist.phylolib.command.algorithm.gcp.UPGMA;
import pt.ist.phylolib.command.algorithm.goeburst.GoeBURST;
import pt.ist.phylolib.command.algorithm.goeburst.GoeBURSTFullMST;
import pt.ist.phylolib.command.algorithm.nj.SaitouNei;
import pt.ist.phylolib.command.correction.JukesCantor;
import pt.ist.phylolib.command.distance.Asymmetric;
import pt.ist.phylolib.command.distance.Hamming;
import pt.ist.phylolib.command.distance.Kimura;
import pt.ist.phylolib.command.distance.PairDelete;
import pt.ist.phylolib.command.filter.Loci;
import pt.ist.phylolib.data.Origin;
import pt.ist.phylolib.data.dataset.Dataset;
import pt.ist.phylolib.data.dataset.FASTA;
import pt.ist.phylolib.data.dataset.ML;
import pt.ist.phylolib.data.dataset.Profile;
import pt.ist.phylolib.data.dataset.SNP;
import pt.ist.phylolib.data.matrix.Matrix;
import pt.ist.phylolib.data.matrix.MatrixKind;
import pt.ist.phylolib.data.matrix.Scale;

import java.util.List;
import java.util.stream.Stream;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertTrue;

public class ExpectationsTest {

	private static Dataset dataset(Origin origin) {
		return new Dataset(List.of(new Profile("1", "111"), new Profile("2", "12 "), new Profile("3", "2 2")), origin);
	}

	private static Matrix unknown() {
		return new Matrix(true, new String[] { "1", "2" }, new double[][] { { 0 }, { 0.5, 0 } });
	}

	@Test
	public void parse_Format_RecordsOrigin() {
		Dataset ml = new ML().parse(Stream.of("ST\ta\tb", "1\t1\t1", "2\t1\t2"), new Options());
		Dataset fasta = new FASTA().parse(Stream.of(">1", "ACGT", ">2", "ACGA"), new Options());
		Dataset snp = new SNP().parse(Stream.of("1\t0101", "2\t0111"), new Options());

		assertEquals(ml.origin(), Origin.ALLELIC);
		assertEquals(fasta.origin(), Origin.SEQUENCE);
		assertEquals(snp.origin(), Origin.BINARY);
	}

	@Test
	public void warnings_KimuraOnSequences_None() {
		assertTrue(new Kimura().warnings(dataset(Origin.SEQUENCE)).isEmpty());
	}

	@Test
	public void warnings_KimuraOnBinaryOrAllelic_One() {
		assertEquals(new Kimura().warnings(dataset(Origin.BINARY)).size(), 1);
		assertEquals(new Kimura().warnings(dataset(Origin.ALLELIC)).size(), 1);
	}

	@Test
	public void warnings_JukesCantorOnBinaryProportions_One() {
		assertEquals(new JukesCantor().warnings(new Asymmetric().process(dataset(Origin.BINARY))).size(), 1);
	}

	@Test
	public void process_Distance_RecordsScaleAndOrigin() {
		assertEquals(new Hamming().process(dataset(Origin.ALLELIC)).kind(), new MatrixKind(Scale.COUNT, Origin.ALLELIC));
		assertEquals(new Asymmetric().process(dataset(Origin.SEQUENCE)).kind(),
				new MatrixKind(Scale.PROPORTION, Origin.SEQUENCE));
		assertEquals(new PairDelete().process(dataset(Origin.ALLELIC)).kind().scale(), Scale.RESCALED);
	}

	@Test
	public void process_Filter_KeepsOrigin() {
		Options options = new Options();
		Loci loci = new Loci();
		loci.init(null, options);

		assertEquals(loci.process(dataset(Origin.ALLELIC)).origin(), Origin.ALLELIC);
	}

	@Test
	public void process_Correction_RecordsSubstitutionsAndKeepsOrigin() {
		// proportions below 3/4, where jukescantor is defined
		Matrix proportions = new Matrix(true, new String[] { "1", "2" }, new double[][] { { 0 }, { 0.25, 0 } })
				.describedAs(new MatrixKind(Scale.PROPORTION, Origin.SEQUENCE));

		assertEquals(new JukesCantor().process(proportions).kind(), new MatrixKind(Scale.SUBSTITUTIONS, Origin.SEQUENCE));
	}

	@Test
	public void warnings_GoeBURSTOnCounts_None() {
		Matrix counts = new Hamming().process(dataset(Origin.ALLELIC));

		assertTrue(new GoeBURST().warnings(counts).isEmpty());
		assertTrue(new GoeBURSTFullMST().warnings(counts).isEmpty());
	}

	@Test
	public void warnings_GoeBURSTOnAsymmetricProportions_Two() {
		Matrix proportions = new Asymmetric().process(dataset(Origin.ALLELIC));

		assertEquals(new GoeBURST().warnings(proportions).size(), 2);
		assertEquals(new GoeBURSTFullMST().warnings(proportions).size(), 2);
	}

	@Test
	public void warnings_GoeBURSTOnRescaled_One() {
		assertEquals(new GoeBURST().warnings(new PairDelete().process(dataset(Origin.ALLELIC))).size(), 1);
	}

	@Test
	public void warnings_JukesCantorOnAllelicCounts_Two() {
		assertEquals(new JukesCantor().warnings(new Hamming().process(dataset(Origin.ALLELIC))).size(), 2);
	}

	@Test
	public void warnings_JukesCantorOnSequenceProportions_None() {
		assertTrue(new JukesCantor().warnings(new Asymmetric().process(dataset(Origin.SEQUENCE))).isEmpty());
	}

	@Test
	public void warnings_UnknownMatrix_OnlySymmetryChecked() {
		assertTrue(new JukesCantor().warnings(unknown()).isEmpty());
		assertTrue(new GoeBURST().warnings(unknown()).isEmpty());
		assertTrue(new UPGMA().warnings(unknown()).isEmpty());
	}

	@Test
	public void warnings_ClockAndAdditivityOnAllelic_One() {
		Matrix counts = new Hamming().process(dataset(Origin.ALLELIC));

		assertEquals(new UPGMA().warnings(counts).size(), 1);
		assertEquals(new SaitouNei().warnings(counts).size(), 1);
		assertTrue(new SL().warnings(counts).isEmpty());
	}

	@Test
	public void warnings_ClockAndAdditivityOnSequence_None() {
		Matrix counts = new Hamming().process(dataset(Origin.SEQUENCE));

		assertTrue(new UPGMA().warnings(counts).isEmpty());
		assertTrue(new SaitouNei().warnings(counts).isEmpty());
	}

	@Test
	public void warnings_Edmonds_None() {
		assertTrue(new Edmonds().warnings(new Asymmetric().process(dataset(Origin.ALLELIC))).isEmpty());
	}

	@Test
	public void warnings_AsymmetricIntoSymmetricAlgorithms_Warned() {
		Matrix asymmetric = new Asymmetric().process(dataset(Origin.SEQUENCE));

		assertEquals(new SL().warnings(asymmetric).size(), 1);
		assertEquals(new SaitouNei().warnings(asymmetric).size(), 1);
	}

}
