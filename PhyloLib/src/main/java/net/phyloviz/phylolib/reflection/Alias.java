package net.phyloviz.phylolib.reflection;

import java.lang.annotation.Documented;
import java.lang.annotation.ElementType;
import java.lang.annotation.Retention;
import java.lang.annotation.RetentionPolicy;
import java.lang.annotation.Target;

/**
 * Gives a type of command or data additional names, besides the lower-case name of its class, under which
 * {@link Types} finds it.
 * <p>
 * Use it to keep an old name working after a type is renamed: mark the alias as {@link #deprecated()} so that using it
 * logs a warning naming the current name.
 */
@Documented
@Retention(RetentionPolicy.RUNTIME)
@Target(ElementType.TYPE)
public @interface Alias {

	/**
	 * The additional names of the type, in lower case.
	 *
	 * @return the additional names
	 */
	String[] value();

	/**
	 * Whether these names are deprecated, so that using one of them logs a warning.
	 *
	 * @return true if the names are deprecated
	 */
	boolean deprecated() default false;

}
