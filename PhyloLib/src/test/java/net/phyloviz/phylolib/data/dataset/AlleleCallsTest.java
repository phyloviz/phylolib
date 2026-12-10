package net.phyloviz.phylolib.data.dataset;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertNull;

public class AlleleCallsTest {

	@DataProvider
	public Object[][] alleles() {
		return new Object[][] {
				{ "1", "1" },
				{ "42", "42" },
				{ "007", "7" },
				{ "INF-15", "15" },
				{ "inf-15", "15" },
				{ "*15", "15" },
				{ " 3 ", "3" },
				{ "4294967296", "4294967296" }
		};
	}

	@Test(dataProvider = "alleles")
	public void parse_Allele_CanonicalLabel(String value, String allele) {
		AlleleCalls.Call call = AlleleCalls.parse(value);

		assertEquals(call.kind(), AlleleCalls.Kind.ALLELE);
		assertEquals(call.allele(), allele);
	}

	@DataProvider
	public Object[][] missing() {
		return new Object[][] {
				{ "" }, { " " }, { "-" }, { "?" }, { "N" }, { "n" }, { "NA" }, { "0" }, { "000" }, { "INF-0" },
				{ "LNF" }, { "PLNF" }, { "ASM" }, { "ALM" }, { "NIPH" }, { "NIPHEM" }, { "PLOT3" }, { "PLOT5" },
				{ "LOTSC" }, { "PAMA" }, { "lnf" }
		};
	}

	@Test(dataProvider = "missing")
	public void parse_MissingCode_Missing(String value) {
		AlleleCalls.Call call = AlleleCalls.parse(value);

		assertEquals(call.kind(), AlleleCalls.Kind.MISSING);
		assertNull(call.allele());
	}

	@DataProvider
	public Object[][] unrecognised() {
		return new Object[][] { { "x" }, { "-5" }, { "1.5" }, { "1_2" }, { "INF-" }, { "a1" } };
	}

	@Test(dataProvider = "unrecognised")
	public void parse_Unrecognised_Unrecognised(String value) {
		assertEquals(AlleleCalls.parse(value).kind(), AlleleCalls.Kind.UNRECOGNISED);
	}

}
