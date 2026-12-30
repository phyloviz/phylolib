package net.phyloviz.phylolib.data.tree;

import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import net.phyloviz.phylolib.cli.Options;

import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import static org.testng.Assert.assertEquals;
import static org.testng.Assert.assertNull;

public class NewickTest {

	@DataProvider
	public Object[][] invalid() {
		return new Object[][] {
				{ Stream.empty() },
				{ Stream.of("") },
				{ Stream.of(" ") },
				{ Stream.of(";") },
				{ Stream.of("1;") },
				{ Stream.of("((A:2.3,B:1.0:3.1,C:0.2)_;") },
				{ Stream.of("(A:2:2)B;") },
				{ Stream.of("(A:2)B:;") },
				{ Stream.of("(A:2)B") }
		};
	}

	@Test(dataProvider = "invalid")
	public void parse_Invalid_Null(Stream<String> data) {
		assertNull(new Newick().parse(data, new Options()));
	}

	@Test
	public void parse_IsolatedNode_ReadAsNodeWithoutEdges() {
		// the forest that goeBURST writes when no edge links profile C
		Tree tree = new Newick().parse(Stream.of("(B:1.0)A;C;"), new Options());

		assertEquals(tree.ids(), new String[] { "B", "A", "C" });
		assertEquals(tree.edges().count(), 1);
	}

	@Test
	public void parse_Valid_Success() {
		Stream<String> data = Stream.of("((A:2.3,B:1.0)_:3.1,C:0.2)_;(D:0.5)E;");

		Tree tree = new Newick().parse(data, new Options());

		List<Edge> edges = tree.edges().collect(Collectors.toList());

		assertEquals(edges.size(), 5);
		assertEquals(edges.get(0).from(), 2);
		assertEquals(edges.get(0).to(), 0);
		assertEquals(edges.get(0).distance(), 2.3);
		assertEquals(edges.get(1).from(), 2);
		assertEquals(edges.get(1).to(), 1);
		assertEquals(edges.get(1).distance(), 1);
		assertEquals(edges.get(2).from(), 4);
		assertEquals(edges.get(2).to(), 2);
		assertEquals(edges.get(2).distance(), 3.1);
		assertEquals(edges.get(3).from(), 4);
		assertEquals(edges.get(3).to(), 3);
		assertEquals(edges.get(3).distance(), 0.2);
		assertEquals(edges.get(4).from(), 6);
		assertEquals(edges.get(4).to(), 5);
		assertEquals(edges.get(4).distance(), 0.5);
	}

	@Test
	public void format_Empty_Empty() {
		assertEquals(new Newick().parse(new Tree(new String[0])), "");
	}

	@Test
	public void format_Valid_Success() {
		Tree tree = new Tree(new String[] { "A", "B", "C" });
		tree.add(new Edge(3, 0, 2.3));
		tree.add(new Edge(3, 1, 1));
		tree.add(new Edge(4, 3, 3.1));
		tree.add(new Edge(4, 2, 0.2));

		String data = new Newick().parse(tree);

		assertEquals(data, "((A:2.3,B:1.0)_:3.1,C:0.2)_;");
	}


	@DataProvider
	public Object[][] lengths() {
		return new Object[][] {
				{ "-0.009", -0.009 }, { "+2", 2.0 }, { "5", 5.0 }, { "5.", 5.0 }, { ".5", 0.5 }, { "1e-5", 1e-5 },
				{ "1E-5", 1e-5 }, { "1.0E7", 1e7 }, { "2.5e+3", 2500.0 }, { "-1.25E-2", -0.0125 }
		};
	}

	@Test(dataProvider = "lengths")
	public void parse_BranchLength_AnyNumber(String length, double value) {
		Tree tree = new Newick().parse(Stream.of("(A:" + length + ",B:1)_;"), new Options());

		assertEquals(tree.edges().filter(e -> e.to() == 0).findFirst().orElseThrow().distance(), value);
	}

	@DataProvider
	public Object[][] invalidLengths() {
		return new Object[][] { { "NaN" }, { "Infinity" }, { "1.5d" }, { "0x1p3" }, { "e5" }, { "-" }, { "1e" } };
	}

	@Test(dataProvider = "invalidLengths")
	public void parse_InvalidBranchLength_Null(String length) {
		assertNull(new Newick().parse(Stream.of("(A:" + length + ",B:1)_;"), new Options()));
	}

	@Test
	public void parse_QuotedLabelsCommentsAndBlanks_AsTheStandard() {
		Stream<String> data = Stream.of("[a comment] ( 'Staph aureus':1 [length], 'O''Brien' : 2 ,",
				"(C:3,D:4)95:0.5 ) root : 0.1 ;");

		Tree tree = new Newick().parse(data, new Options());

		assertEquals(tree.ids(), new String[] { "Staph aureus", "O'Brien", "C", "D", "95", "root" });
		assertEquals(tree.edges().count(), 5L);
	}

	@Test
	public void format_LabelsThatNeedQuotes_ReadBack() {
		Tree tree = new Tree(new String[] { "Staph aureus", "O'Brien", "C" });
		tree.add(new Edge(3, 0, -0.5));
		tree.add(new Edge(3, 1, 1e-7));
		tree.add(new Edge(3, 2, 2e7));

		Tree read = new Newick().parse(Stream.of(new Newick().parse(tree)), new Options());

		assertEquals(read.ids(), new String[] { "Staph aureus", "O'Brien", "C", "_" });
		assertEquals(read.edges().map(Edge::distance).toList(), List.of(-0.5, 1e-7, 2e7));
	}

}
