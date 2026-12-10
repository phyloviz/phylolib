package net.phyloviz.phylolib.reflection;

import org.reflections.Reflections;
import net.phyloviz.phylolib.logging.Log;

import java.lang.reflect.Constructor;
import java.lang.reflect.Modifier;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

/**
 * Responsible for the use of reflection to search for types of a command or data.
 */
public class Types {

	private static final String DEPRECATED = "Type '%s' is deprecated, use '%s' instead";

	/**
	 * Gets the names and constructors of the types inside specific packages that inherit from a specific type.
	 * <p>
	 * Each type is found under the lower-case name of its class and under any names given by its {@link Alias}.
	 *
	 * @param type the superclass the types should inherit from
	 *
	 * @return the names and constructors of the types
	 */
	public static Map<String, Constructor<?>> get(Class<?> type) {
		Map<String, Constructor<?>> types = new HashMap<>();
		Set<Class<?>> classes = new Reflections("net.phyloviz.phylolib").getSubTypesOf(type).stream()
				.filter(c -> !Modifier.isAbstract(c.getModifiers()))
				.collect(Collectors.toSet());
		for (Class<?> c : classes)
			types.put(name(c), c.getConstructors()[0]);
		for (Class<?> c : classes) {
			Alias alias = c.getAnnotation(Alias.class);
			if (alias != null)
				for (String name : alias.value())
					types.putIfAbsent(name, c.getConstructors()[0]);
		}
		return types;
	}

	/**
	 * Logs a warning if the given name is a deprecated {@link Alias} of the type built by the given constructor.
	 *
	 * @param name        the name used to find the type
	 * @param constructor the constructor found for that name, or {@code null} if none was found
	 */
	public static void warnIfDeprecated(String name, Constructor<?> constructor) {
		if (constructor == null)
			return;
		Class<?> c = constructor.getDeclaringClass();
		Alias alias = c.getAnnotation(Alias.class);
		if (alias != null && alias.deprecated() && Arrays.asList(alias.value()).contains(name))
			Log.warning(DEPRECATED, name, name(c));
	}

	private static String name(Class<?> c) {
		return c.getSimpleName().toLowerCase();
	}

}
