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

}
