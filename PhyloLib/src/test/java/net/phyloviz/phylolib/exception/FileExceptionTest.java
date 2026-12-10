package net.phyloviz.phylolib.exception;

import org.testng.annotations.Test;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.charset.MalformedInputException;
import java.nio.file.AccessDeniedException;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;

import static org.testng.Assert.assertEquals;

public class FileExceptionTest {

    private static final Path PATH = Path.of("data", "profiles.tsv");

    @Test
    public void reading_NoSuchFile_SaysSo() {
        FileException exception = FileException.reading(PATH, new NoSuchFileException(PATH.toString()));
        assertEquals(exception.getMessage(), "Cannot read file '" + PATH + "': no such file");
    }

    @Test
    public void reading_UncheckedNotUtf8_SaysSo() {
        // Files.lines raises the decoding error lazily, wrapped in an UncheckedIOException
        Exception cause = new UncheckedIOException(new MalformedInputException(1));
        FileException exception = FileException.reading(PATH, cause);
        assertEquals(exception.getMessage(), "Cannot read file '" + PATH + "': it is not text in UTF-8");
    }

    @Test
    public void reading_OtherError_GivesItsMessage() {
        FileException exception = FileException.reading(PATH, new IOException("Is a directory"));
        assertEquals(exception.getMessage(), "Cannot read file '" + PATH + "': Is a directory");
    }

    @Test
    public void invalid_NamesTheData() {
        FileException exception = FileException.invalid(PATH, "dataset");
        assertEquals(exception.getMessage(),
                "Cannot read file '" + PATH + "': found no valid dataset in it in the format given");
    }

    @Test
    public void writing_MissingFolder_SaysSo() {
        FileException exception = FileException.writing(PATH, new NoSuchFileException(PATH.toString()));
        assertEquals(exception.getMessage(), "Cannot write file '" + PATH + "': its folder does not exist");
    }

    @Test
    public void writing_AccessDenied_SaysSo() {
        FileException exception = FileException.writing(PATH, new AccessDeniedException(PATH.toString()));
        assertEquals(exception.getMessage(), "Cannot write file '" + PATH + "': permission denied");
    }

}
