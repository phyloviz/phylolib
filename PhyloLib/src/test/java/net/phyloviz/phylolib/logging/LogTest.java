package net.phyloviz.phylolib.logging;

import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertNull;

public class LogTest {

    @Test
    public void shorten_ShortText_KeepsIt() {
        String text = "a".repeat(Log.QUOTED);
        assertEquals(Log.shorten(text), text);
    }

    @Test
    public void shorten_LongText_KeepsItsStartAndLength() {
        String text = "b".repeat(Log.QUOTED) + "c".repeat(20);
        assertEquals(Log.shorten(text), "b".repeat(Log.QUOTED) + "... (" + (Log.QUOTED + 20) + " characters)");
    }

    @Test
    public void shorten_Null_GivesNull() {
        assertNull(Log.shorten(null));
    }


	@Test
	public void error_MessageWithPerCentAndNoParts_LoggedAsItIs() {
		// the message of an exception, such as a file name holding '%', is not a format
		Log.error("Cannot read file '/data/100%_core.tsv'");
		Log.warning("100% of the loci");
		Log.info("100% of the loci");
	}

}