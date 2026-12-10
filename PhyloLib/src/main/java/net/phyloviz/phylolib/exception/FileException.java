package net.phyloviz.phylolib.exception;

import java.io.UncheckedIOException;
import java.nio.charset.CharacterCodingException;
import java.nio.file.AccessDeniedException;
import java.nio.file.FileSystemException;
import java.nio.file.NoSuchFileException;
import java.nio.file.NotDirectoryException;
import java.nio.file.Path;

/**
 * Signals that a file named in the command line cannot be read or written, such as an input file that does not exist,
 * an input file that holds no valid data in the format given, or an output file in a folder that does not exist.
 * PhyloLib stops with its message, which names the file and says why.
 */
public class FileException extends RuntimeException {

	private static final String READ = "Cannot read file '%s': %s";
	private static final String WRITE = "Cannot write file '%s': %s";
	private static final String INVALID = "found no valid %s in it in the format given";

	private FileException(String message, Throwable cause) {
		super(message, cause);
	}

	/**
	 * Creates the exception for an input file that could not be read.
	 *
	 * @param path  the path of the file
	 * @param cause the error raised while reading it
	 *
	 * @return the exception, whose message names the file and says why it could not be read
	 */
	public static FileException reading(Path path, Exception cause) {
		Throwable reason = unwrap(cause);
		String why = reason instanceof NoSuchFileException ? "no such file" : describe(reason);
		return new FileException(String.format(READ, path, why), cause);
	}

	/**
	 * Creates the exception for an input file that was read but holds no valid data of the expected kind.
	 *
	 * @param path the path of the file
	 * @param data the kind of data expected, such as {@code dataset}, {@code matrix} or {@code tree}
	 *
	 * @return the exception, whose message names the file and the kind of data expected
	 */
	public static FileException invalid(Path path, Object data) {
		return new FileException(String.format(READ, path, String.format(INVALID, data)), null);
	}

	/**
	 * Creates the exception for an output file that could not be written.
	 *
	 * @param path  the path of the file
	 * @param cause the error raised while writing it
	 *
	 * @return the exception, whose message names the file and says why it could not be written
	 */
	public static FileException writing(Path path, Exception cause) {
		Throwable reason = unwrap(cause);
		// creating a file raises NoSuchFileException when its folder does not exist
		String why = reason instanceof NoSuchFileException ? "its folder does not exist" : describe(reason);
		return new FileException(String.format(WRITE, path, why), cause);
	}

	private static Throwable unwrap(Throwable cause) {
		return cause instanceof UncheckedIOException unchecked ? unchecked.getCause() : cause;
	}

	private static String describe(Throwable reason) {
		if (reason instanceof AccessDeniedException)
			return "permission denied";
		if (reason instanceof NotDirectoryException)
			return "a part of its path is not a folder";
		if (reason instanceof CharacterCodingException)
			return "it is not text in UTF-8";
		if (reason instanceof FileSystemException system && system.getReason() != null)
			return system.getReason();
		String message = reason.getMessage();
		return message == null || message.isBlank() ? reason.getClass().getSimpleName() : message;
	}

}
