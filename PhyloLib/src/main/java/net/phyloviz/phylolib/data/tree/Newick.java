package net.phyloviz.phylolib.data.tree;

import net.phyloviz.phylolib.cli.Options;
import net.phyloviz.phylolib.logging.Log;

import java.util.ArrayList;
import java.util.List;
import java.util.Stack;
import java.util.stream.Collectors;
import java.util.stream.IntStream;
import java.util.stream.Stream;

/**
 * Responsible for parsing {@link Tree phylogenetic trees} from and to Strings
 * in Newick format.
 */
public class Newick extends TreeParser {

    private static final String INVALID = "newick: %s";
    private static final java.util.regex.Pattern NUMBER =
            java.util.regex.Pattern.compile("[+-]?(\\d+\\.?\\d*|\\.\\d+)([eE][+-]?\\d+)?");
    private static final java.util.regex.Pattern UNQUOTED = java.util.regex.Pattern.compile("[^()\\[\\]':;,\\s]+");

    /**
     * Reads one or more trees in Newick format, following Gary Olsen's interpretation of the standard: labels may be
     * quoted ({@code 'a label'}, with {@code ''} for a quote inside), comments in square brackets are left out
     * anywhere, blanks may appear anywhere outside labels and branch lengths, and a branch length is any number, with
     * or without a sign, decimal point or exponent. A branch length given to the root is left out. Several trees are
     * read as one forest, and a tree of a single node is an isolated node of that forest, as written for a profile that
     * no edge links; a file whose trees have no edge at all is not read.
     * <p>
     * Nodes are numbered in the order in which they end: a leaf at its label, an internal node after its subtrees.
     *
     * @return the trees, or null with a warning that says what is wrong
     */
    @Override
    public Tree parse(Stream<String> data, Options options) {
        String newick = data.collect(Collectors.joining("\n"));
        try {
            return read(newick);
        } catch (IllegalArgumentException exception) {
            Log.warning(INVALID, exception.getMessage());
            return null;
        }
    }

    private static Tree read(String text) {
        Stack<List<Edge>> levels = new Stack<>();
        List<String> ids = new ArrayList<>();
        List<Edge> edges = new ArrayList<>();
        int[] position = { 0 };
        boolean expectsNode = true; // a label may follow '(' or ',', or ')' for an internal node
        while (true) {
            skip(text, position);
            if (position[0] >= text.length())
                break;
            char c = text.charAt(position[0]);
            if (c == '(') {
                if (!expectsNode)
                    throw new IllegalArgumentException("'(' after a node at " + where(text, position[0]));
                levels.push(new ArrayList<>());
                position[0]++;
            } else if (c == ',' || c == ';') {
                throw new IllegalArgumentException("'" + c + "' without a node before it at " + where(text, position[0]));
            } else {
                // a node: ')' closes an internal node, anything else starts a leaf
                List<Edge> children = null;
                if (c == ')') {
                    if (levels.isEmpty())
                        throw new IllegalArgumentException("')' without '(' at " + where(text, position[0]));
                    children = levels.pop();
                    position[0]++;
                    skip(text, position);
                } else if (!expectsNode)
                    throw new IllegalArgumentException("a label after a node at " + where(text, position[0]));
                String label = label(text, position);
                int id = ids.size();
                ids.add(label.isEmpty() ? "_" : label);
                if (children != null)
                    for (Edge child : children)
                        edges.add(new Edge(id, child.to(), child.distance()));
                skip(text, position);
                Double length = null;
                if (position[0] < text.length() && text.charAt(position[0]) == ':') {
                    position[0]++;
                    skip(text, position);
                    length = length(text, position, label);
                    skip(text, position);
                }
                if (position[0] >= text.length())
                    throw new IllegalArgumentException("the tree does not end with ';'");
                char next = text.charAt(position[0]);
                if (levels.isEmpty()) {
                    // the root: a length given to it has no branch and is left out
                    if (next != ';')
                        throw new IllegalArgumentException("expected ';' at " + where(text, position[0]));
                    // a root without subtrees is a profile that no edge links, as goeBURST writes for a profile
                    // of its own; it is kept as an isolated node, provided the file holds a tree with edges
                    position[0]++;
                    expectsNode = true;
                    continue;
                }
                levels.peek().add(new Edge(-1, id, length == null ? 0 : length));
                if (next == ',') {
                    position[0]++;
                    expectsNode = true;
                } else if (next == ')')
                    expectsNode = false;
                else
                    throw new IllegalArgumentException("expected ',' or ')' at " + where(text, position[0]));
            }
        }
        if (!levels.isEmpty())
            throw new IllegalArgumentException("'(' without ')'");
        if (edges.isEmpty())
            throw new IllegalArgumentException("no tree");
        return new Tree(ids.toArray(new String[0]), edges);
    }

    /** Skips blanks and comments, which may be nested. */
    private static void skip(String text, int[] position) {
        while (position[0] < text.length()) {
            char c = text.charAt(position[0]);
            if (Character.isWhitespace(c))
                position[0]++;
            else if (c == '[') {
                int depth = 0;
                do {
                    if (position[0] >= text.length())
                        throw new IllegalArgumentException("a comment '[' without ']'");
                    char d = text.charAt(position[0]++);
                    if (d == '[')
                        depth++;
                    else if (d == ']')
                        depth--;
                } while (depth > 0);
            } else
                return;
        }
    }

    private static String label(String text, int[] position) {
        if (position[0] < text.length() && text.charAt(position[0]) == '\'') {
            StringBuilder label = new StringBuilder();
            int i = position[0] + 1;
            while (true) {
                if (i >= text.length())
                    throw new IllegalArgumentException("a quoted label without its closing quote");
                char c = text.charAt(i++);
                if (c == '\'') {
                    if (i < text.length() && text.charAt(i) == '\'') {
                        label.append('\'');
                        i++;
                    } else
                        break;
                } else
                    label.append(c);
            }
            position[0] = i;
            return label.toString();
        }
        int start = position[0];
        while (position[0] < text.length() && "()[]':;,".indexOf(text.charAt(position[0])) < 0
                && !Character.isWhitespace(text.charAt(position[0])))
            position[0]++;
        return text.substring(start, position[0]);
    }

    private static double length(String text, int[] position, String label) {
        int start = position[0];
        while (position[0] < text.length() && "()[]':;,".indexOf(text.charAt(position[0])) < 0
                && !Character.isWhitespace(text.charAt(position[0])))
            position[0]++;
        String value = text.substring(start, position[0]);
        if (!NUMBER.matcher(value).matches())
            throw new IllegalArgumentException("invalid branch length '" + value + "'"
                    + (label.isEmpty() ? "" : " of '" + label + "'"));
        return Double.parseDouble(value);
    }

    private static String where(String text, int position) {
        int from = Math.max(0, position - 20);
        return "'" + (from > 0 ? "..." : "") + text.substring(from, Math.min(text.length(), position + 1)).replace('\n', ' ') + "'";
    }

    @Override
    public String parse(Tree tree) {
        List<Edge> edges = tree.edges().collect(Collectors.toList());
        // Dynamic allocation: estimate 30 chars per edge + 20 chars per ID node
        int estimatedSize = Math.max(256, (edges.size() * 30) + (tree.ids().length * 20));
        StringBuilder data = new StringBuilder(estimatedSize);
        List<Integer> visited = new ArrayList<>();
        while (!edges.isEmpty()) {
            int root = edges.stream().map(Edge::from).filter(i -> tree.edges().noneMatch(edge -> edge.to() == i))
                    .findFirst().orElseThrow();
            parse(edges, tree.ids(), root, data, visited);
            data.append(root >= tree.ids().length ? "_" : quote(tree.ids()[root])).append(";");
        }
        IntStream.range(0, tree.ids().length).filter(i -> !visited.contains(i))
                .forEach(i -> data.append(quote(tree.ids()[i])).append(";"));
        return data.toString();
    }

    private void parse(List<Edge> tree, String[] ids, int root, StringBuilder data, List<Integer> visited) {
        visited.add(root);
        List<Edge> edges = tree.stream().filter(e -> e.from() == root || e.to() == root).toList();
        tree.removeAll(edges);
        if (!edges.isEmpty()) {
            data.append('(');
            for (Edge edge : edges) {
                if (edge.to() == root)
                    edge = new Edge(edge.to(), edge.from(), edge.distance());
                parse(tree, ids, edge.to(), data, visited);
                data.append(edge.to() >= ids.length ? "_" : quote(ids[edge.to()])).append(':').append(edge.distance())
                        .append(',');
            }
            data.replace(data.length() - 1, data.length(), ")");
        }
    }

    /** Quotes a label that has a blank or a character with a meaning in Newick, doubling any quote in it. */
    private static String quote(String label) {
        return UNQUOTED.matcher(label).matches() ? label : "'" + label.replace("'", "''") + "'";
    }

    @Override
    public void streamParse(Tree tree, java.io.BufferedWriter writer) throws java.io.IOException {
        // For trees, we still use the string-based approach as the recursive structure
        // makes streaming complex. The StringBuilder optimization is sufficient.
        writer.write(parse(tree));
    }

}
