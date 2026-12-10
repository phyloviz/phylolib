package net.phyloviz.phylolib;

import org.testng.annotations.Test;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertFalse;

public class MainTest {

    @Test
    public void run_InvalidCommand_ReturnsNonZero() {
        assertEquals(Main.run(new String[] { "not-a-command" }), 1);
    }

    @Test
    public void run_Help_ReturnsZero() {
        assertEquals(Main.run(new String[] { "help" }), 0);
    }

    @Test
    public void run_UndefinedDistance_StopsBeforeWritingOutput() throws IOException {
        // a and b differ by a transition at 1 of their 2 sites: P = 1/2, so 1 - 2P - Q = 0
        Path directory = Files.createTempDirectory("phylolib");
        Path alignment = Files.writeString(directory.resolve("a.fasta"), ">a\nAC\n>b\nGC\n>c\nAC\n");
        Path output = directory.resolve("out.txt");

        int status = Main.run(new String[] { "distance", "kimura", "--dataset=fasta:" + alignment,
                "--out=symmetric:" + output });

        assertEquals(status, 1);
        assertFalse(Files.exists(output));
    }

    @Test
    public void run_UndefinedCorrection_StopsBeforeWritingOutput() throws IOException {
        // a and b differ at 1 of their 1 comparable sites: p = 1, beyond 3/4
        Path directory = Files.createTempDirectory("phylolib");
        Path alignment = Files.writeString(directory.resolve("a.fasta"), ">a\nA-\n>b\nG-\n>c\nAC\n");
        Path output = directory.resolve("out.txt");

        int status = Main.run(new String[] { "distance", "pdistance", "--dataset=fasta:" + alignment, ":",
                "correction", "jukescantor", "--out=symmetric:" + output });

        assertEquals(status, 1);
        assertFalse(Files.exists(output));
    }

}
