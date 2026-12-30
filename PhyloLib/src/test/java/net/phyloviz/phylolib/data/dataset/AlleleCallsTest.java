package net.phyloviz.phylolib.data.dataset;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertFalse;
import static org.testng.Assert.assertNotEquals;
import static org.testng.Assert.assertNull;
import static org.testng.Assert.assertTrue;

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
		assertTrue(call.numbered());
	}

	@DataProvider
	public Object[][] missing() {
		return new Object[][] {
				{ "" }, { " " }, { "-" }, { "?" }, { "N" }, { "n" }, { "NA" }, { "0" }, { "000" }, { "INF-0" },
				{ "LNF" }, { "PLNF" }, { "ASM" }, { "ALM" }, { "NIPH" }, { "NIPHEM" }, { "PLOT3" }, { "PLOT5" },
				{ "LOTSC" }, { "PAMA" }, { "lnf" },
				// what other programs write in place of a value
				{ "." }, { "NaN" }, { "nan" }, { "NULL" }, { "null" }, { "None" }, { "#N/A" }, { "#n/a" },
				{ "-1" }, { "-5" }, { " -12 " }, { "-007" }, { "-0" }
		};
	}

	@Test(dataProvider = "missing")
	public void parse_MissingCode_Missing(String value) {
		AlleleCalls.Call call = AlleleCalls.parse(value);

		assertEquals(call.kind(), AlleleCalls.Kind.MISSING);
		assertNull(call.allele());
	}

	@DataProvider
	public Object[][] labels() {
		return new Object[][] {
				{ "x", "x" }, { "1.5", "1.5" }, { "1_2", "1_2" }, { "INF-", "INF-" }, { "a1", "a1" },
				// a label that only begins like a missing code, or holds one, is an allele
				{ "NA12", "NA12" }, { "-1a", "-1a" }, { "nulla", "nulla" }, { "1-2", "1-2" },
				{ "c4ca4238a0b923820dcc509a6f75849b", "c4ca4238a0b923820dcc509a6f75849b" },
				{ " xMpCOKC5I4INzFCab3WEmw== ", "xMpCOKC5I4INzFCab3WEmw==" }
		};
	}

	@Test(dataProvider = "labels")
	public void parse_OtherValue_LabelAsWritten(String value, String allele) {
		AlleleCalls.Call call = AlleleCalls.parse(value);

		assertEquals(call.kind(), AlleleCalls.Kind.ALLELE);
		assertEquals(call.allele(), allele);
		assertFalse(call.numbered());
	}

	@Test
	public void parse_LabelsDifferingInCase_Different() {
		assertNotEquals(AlleleCalls.parse("aB3").allele(), AlleleCalls.parse("Ab3").allele());
	}

}
