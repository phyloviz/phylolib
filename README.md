# PhyloLib

PhyloLib is an open-source command-line library of efficient algorithms for distance-based phylogenetic analysis.

The project was originally developed in the scope of a master's thesis at Instituto Superior Técnico, divided into two
phases. The first phase consisted of an initial project report and presentation. The second phase resulted in the
master's thesis, an article, supplementary material, documentation, usage examples, and the first Docker-based
distribution of the library.

Since then, PhyloLib has continued to evolve under the PHYLOViZ organization. It provides a composable phylogenetic
workflow in which distance computation, distance correction, tree inference, and local optimization can be executed
independently or combined into a complete analysis pipeline.

The library supports data formats commonly used in microbial typing studies, handles missing and ambiguous characters,
and exposes multiple distance models and phylogenetic inference algorithms through a uniform command-line interface.

PhyloLib is implemented in Java 21 and includes unit and integration tests, continuous integration, example datasets,
Docker support, and a Nextflow pipeline for reproducible and containerized execution.

A pre-built [Docker image](https://hub.docker.com/r/phyloviz/phylolib) is available on Docker Hub.

The unit tests and benchmarks developed for this library are available in
the [test folder](https://github.com/phyloviz/phylolib/tree/master/PhyloLib/src/test/java/pt/ist/phylolib) of the code.

The Javadoc documentation of the library can be found [here](https://phyloviz.github.io/phylolib/).

## Usage

To execute a command of this command line application you should type the name of the library followed by the command
name, respective type and options. The usage of this command line application can be retrieved by running the command
```phylolib help``` and looks like the following:

```
Usage:
    phylolib help
    phylolib filter (loci|isolates) [options]
    phylolib distance (hamming|asymmetric|missingasdifference|asallele|pairdelete|kimura) [options]
    phylolib correction (jukescantor) [options]
    phylolib algorithm (goeburst|goeburstfullmst|edmonds|sl|cl|upgma|upgmc|wpgma|wpgmc|saitounei|studierkepler|unj) [options]
    phylolib optimization (lbr) [options]

Options:
    -o=<file>      --out=<file>       Output file as <format>:<location> with format being (asymmetric|symmetric|newick|nexus)
    -d=<file>      --dataset=<file>   Input dataset file as <format>:<location> with format being (fasta|ml|snp)
    -m=<file>      --matrix=<file>    Input distance matrix file as <format>:<location> with format being (asymmetric|symmetric)
    -t=<file>      --tree=<file>      Input phylogenetic tree file as <format>:<location> with format being (newick|nexus)
    -l=<number>    --lvs=<number>     Limit of locus variants to consider using goeBURST algorithm [default: 3]
    -f             --force-dense      Explicitly force heap-backed dense storage, overriding the automatic memory budget.
                   --threshold=<p>    Minimum proportion, from 0 to 1, of profiles calling a locus (filter loci) or of loci called in a profile (filter isolates) [default: 0.95]
```

`algorithm goeburst` remains the threshold-limited goeBURST implementation and uses `--lvs` (default: 3). When
estimated complete dense storage exceeds the automatic 320 MiB raw-distance budget, it may use threshold-filtered
storage retaining only distances through that bound; `--force-dense` retains all distances instead without changing
goeBURST's threshold semantics.
`algorithm goeburstfullmst` builds one complete goeBURST Full MST from a symmetric, complete matrix of positive
integral LV distances. Matrix-only input has equal-frequency tie semantics because profile frequencies are not stored
in the matrix format. When estimated complete dense storage exceeds the automatic 320 MiB raw-distance budget, it
requires `--force-dense`, because the only current complete-pairwise storage is heap-backed dense storage.
`--force-dense` changes storage only; it never changes an algorithm's distance scope.

### Allelic profiles and missing calls

In `ml` datasets each line is a profile id followed by one allele call per locus, separated by tabs; a first line
without any allele is a header and is skipped. Alleles are non-negative integers, also written as `INF-12` or `*12`
(leading zeros are ignored). The allele `0` and the codes `-`, `?`, `N`, `NA`, `LNF`, `PLNF`, `ASM`, `ALM`, `NIPH`,
`NIPHEM`, `PLOT3`, `PLOT5`, `LOTSC` and `PAMA` (in any case), as well as an empty field, are missing calls. Any other
value is treated as a missing call at that locus and reported as unrecognised. A profile without any called locus is
ignored. After reading, PhyloLib reports how many profiles and loci were read and how many calls are missing.

`distance hamming` compares only the loci called in both profiles and counts those that differ (pairwise deletion),
so a missing call never adds to the distance. `distance asymmetric` compares only the loci called in the second
profile of each pair, giving an asymmetric matrix of proportions: it is the asymmetric distance of GrapeTree's MSTree V2,
divided by the number of loci. Its former name, `grapetree`, still works but is deprecated and logs a warning.

Three more distances treat missing calls in other ways, for comparison: `distance missingasdifference` counts a
locus with a missing call in either profile as a difference (the largest distance any values of the missing calls
could give); `distance asallele` treats a missing call as one more allele, so two missing calls match (GrapeTree's
`-y 2`); and `distance pairdelete` takes the rate of differences over the loci called in both profiles and multiplies
it by the number of loci, with a pseudocount of 0.01 (GrapeTree's default `-y 0`). `hamming`, `missingasdifference`
and `asallele` give whole numbers; `pairdelete` does not.

### Filtering loci and isolates

`filter loci` keeps only the loci called in at least a proportion `--threshold` of the profiles, and `filter isolates`
keeps only the profiles with calls at no less than that proportion of the loci (default 0.95 for both). Filters run
before any distance, in the order given, and take the dataset, so pass `--dataset` to the first filter:

```
phylolib filter isolates --threshold=0.9 --dataset=ml:dataset.txt : filter loci --threshold=0.95 : distance hamming : algorithm goeburst --out=newick:tree.txt
```

`filter loci` followed by `distance hamming` is the usual cgMLST rule: a locus threshold, then pairwise deletion of the
missing calls that remain. With `--threshold=1` only loci called in every profile are kept (complete deletion).

### Warnings about combinations

Each distance records the scale of its values (whole-number counts, proportions, rescaled rates or substitutions per
site) and whether they come from allelic or sequence data. Before running, corrections and algorithms check what they
assume and log a warning when the input does not meet it; the run continues. For example, `goeburst` warns on an
asymmetric matrix or on distances that are not whole numbers, `jukescantor` warns on counts (it needs proportions) and
on allelic data, and the UPGMA and neighbour-joining families warn on allelic data, whose distances meet neither a
molecular clock nor additivity. A matrix read with `--matrix` has no recorded scale or origin, so only its symmetry is
checked.

You can also run multiple commands by concatenating them with a ":" character like this:

```
phylolib algorithm upgma --out=newick:tree.txt : distance hamming --dataset=ml:dataset.txt
```

The order in which the commands are executed is dictated by the phylogenetic analysis workflow, making the order in
which the commands are provided indifferent. Except for commands of the same type, that is, that can be executed
multiple times, as is the case of the optimization command, in which case the order of execution between them will be
dictated by the order in which they are provided.
For example, in the execution above, the order in which the commands would be executed would be distance and then
algorithm and not algorithm and then distance.

## Installation

To build a local command-line distribution with the `phylolib` executable, you should:

1. Install Java JDK21 or higher.
2. Open the terminal in the `PhyloLib` folder.
3. Run the command ```./gradlew installDist``` to build the distribution.
4. Run the command ```build/install/phylolib/bin/phylolib help``` to execute PhyloLib.

You can also run the JAR directly:

```
java -jar build/libs/PhyloLib-1.0.0.jar help
```

## Docker

To build a Docker image for this project and execute it, you should:

1. Install Docker and run ```./gradlew jar``` to compile the JAR.
2. Open the terminal in the `PhyloLib` folder.
3. Run the command ```docker build -t phylolib:1.0.0 .``` to build the Docker image.
4. Run the command
   ```docker run --rm -v $HOME/<DIRECTORY>/files:/files -v $HOME/<DIRECTORY>/logs:/logs phylolib:1.0.0 phylolib help``` to
   execute the Docker image.

Release images are published for both `linux/amd64` and `linux/arm64`. To build and publish a multi-platform image
manually, use Docker Buildx from the `PhyloLib` folder:

```
docker buildx build --platform linux/amd64,linux/arm64 -t phyloviz/phylolib:1.0.0 --push .
```

## License

PhyloLib is licensed under the [MIT License](LICENSE).
