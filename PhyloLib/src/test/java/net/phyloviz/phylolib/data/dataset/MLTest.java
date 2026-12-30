package net.phyloviz.phylolib.data.dataset;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.logging.Log;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Handler;
import java.util.logging.Level;
import java.util.logging.LogRecord;
import java.util.logging.Logger;
import java.util.stream.Stream;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertFalse;
import static org.testng.Assert.assertNotNull;
import static org.testng.Assert.assertNotEquals;
import static org.testng.Assert.assertNull;
import static org.testng.Assert.assertTrue;

public class MLTest {

	@DataProvider
	public Object[][] invalid() {
		return new Object[][] {
				{ Stream.empty() },
				{ Stream.of(" ") },
				{ Stream.of("ST\taroe\taroi", "1\t1\t1") },
				{ Stream.of("ST\taroe\taroi", "1\t1\t1", "2\t2") },
				{ Stream.of("ST\taroe\taroi", "1\t1\t1", "2\tLNF\t0") }
		};
	}

	@Test(dataProvider = "invalid")
	public void parse_Invalid_Null(Stream<String> profiles) {
		assertNull(new ML().parse(profiles, new Options()));
	}

	@DataProvider
	public Object[][] valid() {
		return new Object[][] {
				{ "ST\taroe\taroi\tarou", "", "1\t1\t2\t1\t1", "2\t \t2\t1\t1" },
				{ "ST\taroe\taroi\tarou", "1", "1\t1\t2\t1\t1", "2\t \t2\t1\t1" },
				{ "ST\taroe\taroi\tarou", "1\t1", "1\t1\t2\t1\t1", "2\t \t2\t1\t1" },
				{ "ST\taroe\taroi\tarou", "1\t1\t2\t1\t1", "2\t \t2\t1\t1", "3\t1\t2\t3" },
				{ "ST\taroe\taroi\tarou", "1\t1\t2\t1\t1", "2\t \t2\t1\t1", "3\t1\t2\t3\t4\t5" },
				{ "ST\taroe\taroi\tarou", "1\t1\t2\t1\t1", "2\t \t2\t1\t1", "3\t-\tLNF\t0\tN" },
				{ "ST\taroe\taroi\tarou", "1\t1\t2\t1\t1", "2\t \t2\t1\t1" },
				};
	}

	@Test(dataProvider = "valid")
	public void parse_Valid_Success(String... profiles) {
		Stream<String> data = Stream.of(profiles);

		Dataset dataset = new ML().parse(data, new Options());

		assertEquals(dataset.size(), 2);
		assertEquals(dataset.profile(0).size(), 4);
		assertEquals(dataset.profile(0).id(), "1");
		assertEquals(dataset.profile(1).size(), 4);
		assertEquals(dataset.profile(1).id(), "2");
		assertNull(dataset.profile(1).locus(0));
	}

	@Test
	public void parse_MissingCodes_Missing() {
		Dataset dataset = new ML().parse(Stream.of("ST\ta\tb\tc\td\te\tf\tg",
				"1\t1\t0\tLNF\tASM\tNIPH\tPLOT3\t?",
				"2\t1\t-\tN\tlnf\tNIPHEM\tPLOT5\tNA"), new Options());

		assertEquals(dataset.size(), 2);
		assertEquals(dataset.profile(0).missing(), 6);
		assertEquals(dataset.profile(1).missing(), 6);
		assertEquals(dataset.profile(0).locus(0), dataset.profile(1).locus(0));
	}

	@Test
	public void parse_CodesOfOtherPrograms_Missing() {
		Dataset dataset = new ML().parse(Stream.of("ST\ta\tb\tc\td\te\tf",
				"1\t1\tNaN\tNULL\t.\t-1\tNone",
				"2\t1\tnan\tnull\t.\t-12\t#N/A"), new Options());

		assertEquals(dataset.size(), 2);
		assertEquals(dataset.profile(0).missing(), 5);
		assertEquals(dataset.profile(1).missing(), 5);
		// the codes are not alleles the two profiles share, so the loci holding them are compared in neither
		assertNull(dataset.profile(0).locus(1));
		assertNull(dataset.profile(1).locus(1));
	}

	@Test
	public void parse_AlleleNotations_SameAllele() {
		Dataset dataset = new ML().parse(Stream.of("ST\ta\tb", "1\t7\t12", "2\tINF-7\t*12", "3\t007\t13"),
				new Options());

		assertEquals(dataset.size(), 3);
		assertEquals(dataset.profile(1).locus(0), dataset.profile(0).locus(0));
		assertEquals(dataset.profile(2).locus(0), dataset.profile(0).locus(0));
		assertEquals(dataset.profile(1).locus(1), dataset.profile(0).locus(1));
		assertNotEquals(dataset.profile(2).locus(1), dataset.profile(0).locus(1));
	}

	@Test
	public void parse_LargeAlleleLabels_Distinct() {
		Dataset dataset = new ML().parse(Stream.of("ST\ta\tb", "1\t4294967295\t1", "2\t4294967296\t1",
				"3\t4294967295\t1"), new Options());

		assertEquals(dataset.size(), 3);
		assertNotEquals(dataset.profile(1).locus(0), dataset.profile(0).locus(0));
		assertEquals(dataset.profile(2).locus(0), dataset.profile(0).locus(0));
	}

	@Test
	public void parse_TextValue_AlleleLabel() {
		Dataset dataset = new ML().parse(Stream.of("ST\ta\tb\tc", "1\t1\t2\t3", "2\tx\t2\t3", "3\tx\t2\t3"),
				new Options());

		assertEquals(dataset.size(), 3);
		assertNotNull(dataset.profile(1).locus(0));
		assertNotEquals(dataset.profile(1).locus(0), dataset.profile(0).locus(0));
		assertEquals(dataset.profile(2).locus(0), dataset.profile(1).locus(0));
	}

	@Test
	public void parse_HashedAlleles_ComparedAsWritten() {
		Dataset dataset = new ML().parse(Stream.of("FILE\tl1\tl2",
				"g1\tc4ca4238a0b923820dcc509a6f75849b\txMpCOKC5I4INzFCab3WEmw==",
				"g2\tc81e728d9d4c2f636f067f89cc14862c\txMpCOKC5I4INzFCab3WEmw==",
				"g3\tc4ca4238a0b923820dcc509a6f75849b\tXmPcokc5i4inZfcAB3weMW==",
				"g4\tLNF\t-"), new Options());

		assertEquals(dataset.size(), 3);
		assertEquals(dataset.profile(0).id(), "g1");
		assertNotEquals(dataset.profile(1).locus(0), dataset.profile(0).locus(0));
		assertEquals(dataset.profile(2).locus(0), dataset.profile(0).locus(0));
		assertEquals(dataset.profile(1).locus(1), dataset.profile(0).locus(1));
		assertNotEquals(dataset.profile(2).locus(1), dataset.profile(0).locus(1));
	}

	@Test
	public void parse_HashedAllelesWithoutHeader_FirstLineReportedAndWarnedAbout() {
		Dataset[] dataset = new Dataset[1];

		List<String> messages = logged(() -> dataset[0] = new ML().parse(
				Stream.of("g1\tc4ca4238a0b923820dcc509a6f75849b\txMpCOKC5I4INzFCab3WEmw==",
						"g2\tc81e728d9d4c2f636f067f89cc14862c\txMpCOKC5I4INzFCab3WEmw==",
						"g3\tc4ca4238a0b923820dcc509a6f75849b\tXmPcokc5i4inZfcAB3weMW=="), new Options()));

		assertEquals(dataset[0].size(), 2);
		assertEquals(dataset[0].profile(0).id(), "g2");
		assertTrue(messages.stream().anyMatch(message -> message.contains("Skipped the first line 'g1\t")));
		assertTrue(messages.stream().anyMatch(message -> message.contains("No allele call in this file is a number")));
	}

	@Test
	public void parse_NumberedAlleles_HeaderReportedWithoutWarning() {
		List<String> messages = logged(() -> new ML().parse(Stream.of("ST\ta\tb", "1\t1\t2", "2\t1\t3"), new Options()));

		assertTrue(messages.stream().anyMatch(message -> message.contains("Skipped the first line 'ST\ta\tb'")));
		assertFalse(messages.stream().anyMatch(message -> message.contains("No allele call in this file is a number")));
	}

	private static List<String> logged(Runnable action) {
		// Log reads the logging configuration when it is first used, which resets every logger, so it is used here
		// before its logger is given a handler
		Log.shorten("");
		List<String> messages = new ArrayList<>();
		Handler handler = new Handler() {

			@Override
			public void publish(LogRecord record) {
				messages.add(record.getMessage());
			}

			@Override
			public void flush() { }

			@Override
			public void close() { }

		};
		Logger logger = Logger.getGlobal();
		Level level = logger.getLevel();
		// the tests log only severe messages, so the messages read here have to be let through
		logger.setLevel(Level.ALL);
		logger.addHandler(handler);
		try {
			action.run();
		} finally {
			logger.removeHandler(handler);
			logger.setLevel(level);
		}
		return messages;
	}

	@Test
	public void parse_NoCalledLoci_ProfileIgnored() {
		Dataset dataset = new ML().parse(Stream.of("ST\ta\tb", "1\t1\t2", "2\t-\t0", "3\t1\t3"),
				new Options());

		assertEquals(dataset.size(), 2);
		assertEquals(dataset.profile(1).id(), "3");
	}

}
