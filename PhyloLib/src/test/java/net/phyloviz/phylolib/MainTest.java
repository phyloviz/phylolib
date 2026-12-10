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

    @Test
    public void run_MissingInputFile_ReturnsNonZero() throws IOException {
        Path directory = Files.createTempDirectory("phylolib");
        Path output = directory.resolve("out.txt");

        int status = Main.run(new String[] { "distance", "hamming", "--dataset=ml:" + directory.resolve("none.tsv"),
                "--out=symmetric:" + output });

        assertEquals(status, 1);
        assertFalse(Files.exists(output));
    }

    @Test
    public void run_InputFileWithoutValidData_ReturnsNonZero() throws IOException {
        // a Newick tree that is never closed
        Path directory = Files.createTempDirectory("phylolib");
        Path tree = Files.writeString(directory.resolve("t.nwk"), "((a,b),c");
        Path dataset = Files.writeString(directory.resolve("p.tsv"), "id\tl1\na\t1\nb\t2\nc\t1\n");
        Path output = directory.resolve("out.nwk");

        int status = Main.run(new String[] { "lengths", "hamming", "--tree=newick:" + tree, "--dataset=ml:" + dataset,
                "--out=newick:" + output });

        assertEquals(status, 1);
        assertFalse(Files.exists(output));
    }

    @Test
    public void run_OutputInMissingFolder_ReturnsNonZero() throws IOException {
        Path directory = Files.createTempDirectory("phylolib");
        Path dataset = Files.writeString(directory.resolve("p.tsv"), "id\tl1\tl2\na\t1\t1\nb\t2\t1\nc\t1\t2\n");
        Path output = directory.resolve("none").resolve("out.txt");

        int status = Main.run(new String[] { "distance", "hamming", "--dataset=ml:" + dataset,
                "--out=symmetric:" + output });

        assertEquals(status, 1);
        assertFalse(Files.exists(output));
    }

}
