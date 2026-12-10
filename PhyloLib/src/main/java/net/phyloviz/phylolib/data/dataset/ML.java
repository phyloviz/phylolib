package net.phyloviz.phylolib.data.dataset;

import net.phyloviz.phylolib.data.Origin;
import net.phyloviz.phylolib.logging.Log;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.Iterator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Responsible for parsing {@link Dataset phylogenetic datasets} from Strings in MLST or MLVA format.
 * <p>
 * Each line is a profile id followed by one allele call per locus, separated by tabs. A first line without any allele
 * is a header naming the loci and is skipped. Calls are read with {@link AlleleCalls}: missing codes are missing
 * calls, and an unrecognised value is treated as a missing call at that locus and reported. Allele labels are mapped
 * to integer identifiers per locus, so labels of any size (such as hashed alleles) are supported; only equality
 * between labels is kept.
 */
public final class ML extends DatasetParser {

	private static final String UNRECOGNISED = "Treated %d unrecognised allele call(s) as missing, for example: %s";
	private static final int EXAMPLES = 5;

	private final List<Map<String, Integer>> alleles = new ArrayList<>();
	private final Set<String> examples = new LinkedHashSet<>();
	private boolean first;
	private int unrecognised;

	@Override
	protected void init(Iterator<String> iterator) {
		alleles.clear();
		examples.clear();
		first = true;
		unrecognised = 0;
	}

	@Override
	public Profile parse(Iterator<String> iterator) {
		String[] fields = iterator.next().split("\\t", -1);
		AlleleCalls.Call[] calls = new AlleleCalls.Call[fields.length - 1];
		boolean called = false;
		for (int l = 0; l < calls.length; l++) {
			calls[l] = AlleleCalls.parse(fields[l + 1]);
			called |= calls[l].kind() == AlleleCalls.Kind.ALLELE;
		}
		boolean header = first && !called;
		first = false;
		if (header)
			return null;
		Integer[] loci = new Integer[calls.length];
		for (int l = 0; l < calls.length; l++) {
			switch (calls[l].kind()) {
				case ALLELE -> loci[l] = identifier(l, calls[l].allele());
				case UNRECOGNISED -> {
					unrecognised++;
					if (examples.size() < EXAMPLES)
						examples.add(fields[l + 1].strip());
				}
				case MISSING -> { }
			}
		}
		return new Profile(fields[0], loci);
	}

	@Override
	protected void finish() {
		if (unrecognised > 0)
			Log.warning(UNRECOGNISED, unrecognised, String.join(", ", examples));
	}

	private Integer identifier(int locus, String allele) {
		while (alleles.size() <= locus)
			alleles.add(new HashMap<>());
		Map<String, Integer> labels = alleles.get(locus);
		Integer identifier = labels.get(allele);
		if (identifier == null) {
			identifier = labels.size() + 1;
			labels.put(allele, identifier);
		}
		return identifier;
	}

	@Override
	protected Origin origin() {
		return Origin.ALLELIC;
	}

}
