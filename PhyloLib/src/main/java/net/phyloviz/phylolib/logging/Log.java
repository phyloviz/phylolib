package net.phyloviz.phylolib.logging;

import java.io.IOException;
import java.util.logging.Level;
import java.util.logging.LogManager;
import java.util.logging.Logger;

/**
 * Responsible for the logging of information in the program.
 */
public final class Log {

	private static final Logger LOGGER = Logger.getGlobal();

	/**
	 * The most characters of a text that {@link #shorten} keeps.
	 */
	public static final int QUOTED = 80;

	static {
		try {
			LogManager.getLogManager().readConfiguration(Log.class.getClassLoader().getResourceAsStream("logging.properties"));
		} catch (SecurityException | IOException exception) {
			LOGGER.severe(exception.getMessage());
		}
	}

	/**
	 * Logs the given info message.
	 *
	 * @param message the message to log
	 * @param parts   the parts that compose the message
	 */
	public static void info(String message, Object... parts) {
		LOGGER.info(compose(message, parts));
	}

	/**
	 * Logs the given warning message.
	 *
	 * @param message the message to log
	 * @param parts   the parts that compose the message
	 */
	public static void warning(String message, Object... parts) {
		LOGGER.warning(compose(message, parts));
	}

	/**
	 * Logs the given error message.
	 *
	 * @param message the message to log
	 * @param parts   the parts that compose the message
	 */
	public static void error(String message, Object... parts) {
		LOGGER.severe(compose(message, parts));
	}

	/**
	 * Composes a message from its parts, and takes a message given without parts as it is, so that a message already
	 * built, such as the message of an exception, is logged even when it holds a per cent sign.
	 *
	 * @param message the message, a format when parts are given
	 * @param parts   the parts that compose the message, none to log the message as it is
	 *
	 * @return the message to log
	 */
	private static String compose(String message, Object... parts) {
		return parts.length == 0 ? message : String.format(message, parts);
	}

	/**
	 * Shortens a text to be quoted in a message, such as a line of an input file, to its first characters, so that a
	 * long line read in the wrong format does not fill the log.
	 *
	 * @param text the text to quote
	 *
	 * @return the text itself if it has at most {@value #QUOTED} characters, or else its first characters followed by
	 * {@code ...} and its length
	 */
	public static String shorten(String text) {
		if (text == null || text.length() <= QUOTED)
			return text;
		return text.substring(0, QUOTED) + "... (" + text.length() + " characters)";
	}

	/**
	 * Logs the given exception.
	 *
	 * @param exception the exception to log
	 */
	public static void exception(Exception exception) {
		LOGGER.log(Level.SEVERE, exception.getMessage(), exception);
	}

}
