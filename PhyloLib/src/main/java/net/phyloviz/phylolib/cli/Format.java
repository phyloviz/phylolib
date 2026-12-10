package net.phyloviz.phylolib.cli;

/**
 * Enumerates the available formats with their respective regex.
 */
public enum Format {

    FILE("^\\w+:.+$"),
    NATURAL("^\\d+$"),
    DISTANCE("^(\\d*(\\.\\d+(E-\\d+)?)?)$"),
    PROPORTION("^(0?\\.\\d+|0|1|1\\.0+|0\\.0+)$"),
    FLAG("^(?:true|false)?$"),
    NAME("^[A-Za-z]+$"),
    NATURAL_OR_AUTO("^(?:\\d+|auto)$"),
    POSITIVE("^(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?$");

    private final String regex;

    /**
     * Creates a format representing a specific type of data for a given regex.
     *
     * @param regex the regex corresponding to this format
     */
    Format(String regex) {
        this.regex = regex;
    }

    /**
     * Checks whether a String matches this format.
     *
     * @param data the string to be checked
     * @return true if the string matches this format, false otherwise
     */
    public boolean matches(String data) {
        return data.matches(regex);
    }

}
