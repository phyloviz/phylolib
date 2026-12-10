package net.phyloviz.phylolib.cli;

import java.util.Arrays;

/**
 * Enumerates the available options with their respective alias and format.
 */
public enum Option {

    OUT('o', Format.FILE),
    DATASET('d', Format.FILE),
    MATRIX('m', Format.FILE),
    TREE('t', Format.FILE),
    LVS('l', Format.NATURAL, "3"),
    FORCE_DENSE('f', Format.FLAG, "false"),
    THRESHOLD('\0', Format.PROPORTION, "0.95"),
    CUTOFF('\0', Format.NATURAL),
    TIEBREAK('\0', Format.NAME),
    SHORTCUT('\0', Format.NATURAL_OR_AUTO),
    WEIGHTS('\0', Format.NAME, "harmonic"),
    SPR('\0', Format.FLAG, "false"),
    GAMMA('\0', Format.POSITIVE),
    THREADS('\0', Format.NATURAL);

    private final String alias;
    private final Format format;
    private final String _default;

    /**
     * Creates an option with the given alias and value format.
     *
     * @param alias  the abbreviation for this option
     * @param format the format for the value of this option
     */
    Option(char alias, Format format) {
        this(alias, format, null);
    }

    /**
     * Creates an option with the given alias, value format and default value.
     *
     * @param alias    the abbreviation for this option
     * @param format   the format for the value of this option
     * @param _default the default value for this option
     */
    Option(char alias, Format format, String _default) {
        this.alias = alias != '\0' ? "-" + alias : null;
        this.format = format;
        this._default = _default;
    }

    /**
     * Gets the option corresponding to the given name or alias.
     *
     * @param name the name or alias of the option
     * @return the corresponding Option object
     */
    public static Option get(String name) {
        // Normalize incoming option name to accept both dashed and underscored forms
        String normalized = name.replace('-', '_');
        return Arrays.stream(values())
                .filter(option -> normalized.equals(option.toString().replace('-', '_')) || (name.equals(option.alias)))
                .findFirst()
                .orElse(null);
    }

    @Override
    public String toString() {
        return "--" + name().toLowerCase();
    }

    public Format format() {
        return format;
    }

    public String _default() {
        return _default;
    }

}
