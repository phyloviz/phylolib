package net.phyloviz.phylolib.data.clustering;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;

/**
 * Represents the result of clustering profiles: their ids and, for each named column, one integer per profile, such
 * as the number of the cluster the profile belongs to.
 */
public final class Clustering {

	private final String[] ids;
	private final Map<String, int[]> columns;

	/**
	 * Creates a clustering of the profiles with the given ids.
	 *
	 * @param ids     the ids of the profiles
	 * @param columns the columns, in output order, each with one value per profile
	 */
	public Clustering(String[] ids, LinkedHashMap<String, int[]> columns) {
		for (Map.Entry<String, int[]> column : columns.entrySet())
			if (column.getValue().length != ids.length)
				throw new IllegalArgumentException("Column '" + column.getKey() + "' has " + column.getValue().length
						+ " values for " + ids.length + " profiles");
		this.ids = ids;
		this.columns = Collections.unmodifiableMap(columns);
	}

	public String[] ids() {
		return ids;
	}

	public int size() {
		return ids.length;
	}

	/**
	 * Gets the columns of this clustering, in output order.
	 *
	 * @return the columns, by name
	 */
	public Map<String, int[]> columns() {
		return columns;
	}

}
