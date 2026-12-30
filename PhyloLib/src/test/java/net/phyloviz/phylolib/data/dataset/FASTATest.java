package net.phyloviz.phylolib.data.dataset;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Options;

import java.util.stream.Stream;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertNull;

public class FASTATest {

	@DataProvider
	public Object[][] invalid() {
		return new Object[][] {
				{ Stream.empty() },
				{ Stream.of(" ") },
				{ Stream.of(">1", "TACGCAGT") },
				{ Stream.of(">1", "TACGCXGT", ">2", "TACGCAGT") }
		};
	}

	@Test(dataProvider = "invalid")
	public void parse_Invalid_Null(Stream<String> profiles) {
		assertNull(new FASTA().parse(profiles, new Options()));
	}

	@DataProvider
	public Object[][] valid() {
		return new Object[][] {
				{ "TACTGATC", "TACTGATC", ">A", "TATTG TC", ">B", "ATCTAGTC" },
				{ ">A", "TACTG TC", ">2 profile", ">B", "ATCTAGTC" },
				{ ">1", "", ">A", "TACTG TC", ">B", "TACTGATC" },
				{ ">1", "A", ">A", "TACTG TC", ">B", "ACTGGATC" },
				{ ">A", "ACTGG-TC", ">2", "TACT", ">B", "ACTGGATC" },
				{ ">A", "ACTGG TC", ">2 profile", "TACTGATC", "ACTGGATC", ">B", "ACTGGATC" },
				{ ">A", "ACTGG-TC", ">2 profile", "ACTGXATC", ">B", "TACTGATC" },
				{ ">A", "ACTGG TC", ">B", "TACTGATC" }
		};
	}

	@Test(dataProvider = "valid")
	public void parse_Valid_Success(String... profiles) {
		Stream<String> data = Stream.of(profiles);

		Dataset dataset = new FASTA().parse(data, new Options());

		assertEquals(dataset.size(), 2);
		assertEquals(dataset.profile(0).size(), 8);
		assertEquals(dataset.profile(0).id(), "A");
		assertNull(dataset.profile(0).locus(5));
		assertEquals(dataset.profile(1).size(), 8);
		assertEquals(dataset.profile(1).id(), "B");
	}

	@Test
	public void parse_LowerCase_ReadAsUpperCase() {
		Dataset dataset = new FASTA().parse(Stream.of(">A", "acgt", ">B", "ACGT"), new Options());

		assertEquals(dataset.size(), 2);
		for (int i = 0; i < 4; i++)
			assertEquals(dataset.profile(0).locus(i), dataset.profile(1).locus(i));
	}

	@DataProvider
	public Object[][] ambiguous() {
		return new Object[][] { { 'N' }, { 'n' }, { '?' }, { 'R' }, { 'Y' }, { 'S' }, { 'W' }, { 'K' }, { 'M' },
		                        { 'B' }, { 'D' }, { 'H' }, { 'V' } };
	}

	@Test(dataProvider = "ambiguous")
	public void parse_AmbiguousBase_MissingSite(char base) {
		Dataset dataset = new FASTA().parse(Stream.of(">A", "AC" + base + "T", ">B", "ACGT"), new Options());

		assertEquals(dataset.size(), 2);
		assertNull(dataset.profile(0).locus(2));
		assertEquals(dataset.profile(0).missing(), 1);
		assertEquals(dataset.profile(1).missing(), 0);
	}

	@Test
	public void parse_SequenceOverSeveralLines_Joined() {
		Dataset dataset = new FASTA().parse(Stream.of(">A", "AC", "nt", ">B", "ACGT"), new Options());

		assertEquals(dataset.profile(0).size(), 4);
		assertNull(dataset.profile(0).locus(2));
		assertEquals(dataset.profile(0).locus(3), dataset.profile(1).locus(3));
	}

}
