package net.phyloviz.phylolib.command;

import net.phyloviz.phylolib.cli.Arguments;
import net.phyloviz.phylolib.cli.Command;
import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.cli.Parameters;
import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.data.Context;
import net.phyloviz.phylolib.exception.MissingInputException;
import net.phyloviz.phylolib.logging.Log;

import java.lang.reflect.InvocationTargetException;
import java.util.ArrayList;
import java.util.List;
import java.util.function.BiConsumer;

/**
 * Responsible for the common operations of a command.
 *
 * @param <T> the input data type for this command
 * @param <R> the output data type for this command
 */
public interface ICommand<T, R> {

	String COMMAND = "%s running command '%s' with type '%s'";
	String STARTED = "Started";
	String FINISHED = "Finished";
	String TIMING = "Completed command '%s' with type '%s' in %.3f seconds (%.0f ms)";
	String UNUSED = "Ignored unused option '%s'";

	/**
	 * Runs the specified command with that input getter and output setter for the
	 * given arguments and context.
	 *
	 * @param arguments the parsed arguments of the program
	 * @param context   the current context of the program
	 * @param command   the command to run
	 * @param getter    the getter for the data input
	 * @param setter    the setter for the data output
	 * @param <T>       the input type of the command
	 * @param <R>       the output type of the command
	 *
	 * @throws MissingInputException if a mandatory input is not provided in the
	 *                               arguments or context
	 */
	@SuppressWarnings("unchecked")
	static <T, R> void run(Arguments arguments, Context context, Command command, IGetter<T> getter,
			BiConsumer<Options, R> setter) throws MissingInputException {
		for (Parameters parameters : arguments.getOrDefault(command, new ArrayList<>()))
			try {
				Object instance = parameters.type().newInstance();
				ICommand<T, R> component = (ICommand<T, R>) command.adapt(instance);
				String type = instance.getClass().getSimpleName().toLowerCase();
				Log.info(COMMAND, STARTED, command, type);

				long startTime = System.nanoTime();

				Options options = parameters.options();
				context.threads(options); // for this command and the ones that follow

				// A matrix algorithm's distance scope must be known before its input
				// is loaded so storage planning remains a typed data-layer concern.
				if (component instanceof Algorithm algorithm)
					algorithm.configureRequiredDistanceScope(options);

				// Set current command in context before getting data
				context.setCurrentCommand(component);
				T data = getter.get(options);
				context.setCurrentCommand(null); // Clear after data is loaded

				component.init(context, options);
				for (String warning : component.warnings(data))
					Log.warning("%s", warning);
				R result = component.process(data);
				setter.accept(options, result);

				long endTime = System.nanoTime();
				double elapsedSeconds = (endTime - startTime) / 1_000_000_000.0;
				double elapsedMillis = (endTime - startTime) / 1_000_000.0;

				options.keys().forEach(option -> Log.warning(UNUSED, option));
				Log.info(COMMAND, FINISHED, command, type);
				Log.info(TIMING, command, type, elapsedSeconds, elapsedMillis);
			} catch (IllegalAccessException | InstantiationException | InvocationTargetException exception) {
				Log.exception(exception);
			}
	}

	/**
	 * Initializes this command with the given context and options.
	 *
	 * @param context the current context of the program
	 * @param options the options for this command
	 *
	 * @throws MissingInputException if a mandatory input is not provided in the
	 *                               context or in this command's options
	 */
	default void init(Context context, Options options) throws MissingInputException {
	}

	/**
	 * Processes this command's input data into an output data.
	 *
	 * @param data the input data of this command
	 *
	 * @return the output data resultant from processing the input data with this
	 *         command
	 */
	/**
	 * Checks the input of this command against what the command assumes, before it is processed. The command still
	 * runs; each problem found is logged as a warning.
	 * <p>
	 * By default, there is nothing to check.
	 *
	 * @param data the input of this command
	 * @return the warnings about the input, empty if there are none
	 */
	default List<String> warnings(T data) {
		return List.of();
	}

	R process(T data);

	/**
	 * Represents the input data getter for a command.
	 *
	 * @param <T> the input data type
	 */
	interface IGetter<T> {

		/**
		 * Gets the input data from the given options.
		 *
		 * @param options the options to retrieve the input data from
		 *
		 * @return the input data retrieved from the given options
		 *
		 * @throws MissingInputException if the input is not provided in the given
		 *                               options
		 */
		T get(Options options) throws MissingInputException;

	}

}
