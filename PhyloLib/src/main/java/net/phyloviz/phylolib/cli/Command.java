package net.phyloviz.phylolib.cli;

import net.phyloviz.phylolib.command.algorithm.Algorithm;
import net.phyloviz.phylolib.command.cluster.Cluster;
import net.phyloviz.phylolib.command.correction.Correction;
import net.phyloviz.phylolib.command.distance.Distance;
import net.phyloviz.phylolib.command.filter.Filter;
import net.phyloviz.phylolib.command.ICommand;
import net.phyloviz.phylolib.command.lengths.Lengths;
import net.phyloviz.phylolib.command.optimization.Optimization;
import net.phyloviz.phylolib.reflection.Types;

import java.lang.reflect.Constructor;
import java.util.Arrays;
import java.util.Map;
import java.util.function.Function;

/**
 * Enumerates the available commands with their respective repeatability and class.
 */
public enum Command {

	FILTER(true, Filter.class),
	CLUSTER(false, Cluster.class),
	DISTANCE(false, Distance.class),
	CORRECTION(false, Correction.class),
	ALGORITHM(false, Algorithm.class),
	OPTIMIZATION(true, Optimization.class),
	LENGTHS(false, Distance.class, type -> new Lengths((Distance) type));

	private final boolean repeatable;
	private final Class<?> command;
	private final Function<Object, ICommand<?, ?>> adapter;
	private Map<String, Constructor<?>> types;

	/**
	 * Creates a command corresponding to the given class.
	 *
	 * @param repeatable the indication of whether this command can be repeated or not
	 * @param command    the class corresponding to this command
	 */
	Command(boolean repeatable, Class<?> command) {
		this(repeatable, command, type -> (ICommand<?, ?>) type);
	}

	/**
	 * Creates a command whose types are those of the given class, each adapted into the command that runs, for a
	 * command that reuses the types of another, such as {@code lengths}, whose types are the distances.
	 *
	 * @param repeatable the indication of whether this command can be repeated or not
	 * @param command    the class whose subclasses are the types of this command
	 * @param adapter    the function that turns an instance of a type into the command that runs
	 */
	Command(boolean repeatable, Class<?> command, Function<Object, ICommand<?, ?>> adapter) {
		this.repeatable = repeatable;
		this.command = command;
		this.adapter = adapter;
	}

	/**
	 * Gets the command corresponding to the given name.
	 *
	 * @param name the name of the command
	 *
	 * @return the corresponding Command object
	 */
	public static Command get(String name) {
		return Arrays.stream(values()).filter(c -> name.equalsIgnoreCase(c.name())).findFirst().orElse(null);
	}

	@Override
	public String toString() {
		return name().toLowerCase();
	}

	/**
	 * Checks whether or not this Command is repeatable.
	 *
	 * @return true if this command is repeatable, false otherwise
	 */
	public boolean isRepeatable() {
		return repeatable;
	}

	/**
	 * Turns an instance of one of the types of this command into the command that runs.
	 *
	 * @param type an instance of one of the types of this command
	 *
	 * @return the command that runs
	 */
	public ICommand<?, ?> adapt(Object type) {
		return adapter.apply(type);
	}

	/**
	 * Gets the constructor of the specified type for this command.
	 *
	 * @param name the name of type for this command
	 *
	 * @return the constructor of the specified type for this command
	 */
	public Constructor<?> type(String name) {
		Constructor<?> constructor = (types == null ? types = Types.get(command) : types).get(name);
		Types.warnIfDeprecated(name, constructor);
		return constructor;
	}

}
