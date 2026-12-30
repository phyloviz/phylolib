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
the [test folder](https://github.com/phyloviz/phylolib/tree/master/PhyloLib/src/test/java/net/phyloviz/phylolib) of the code.

The Javadoc documentation of the library can be found [here](https://phyloviz.github.io/phylolib/).

## Contents

- [Choosing a consistent path](#choosing-a-consistent-path)
- [Usage](#usage)
  - [Commands](#commands)
  - [Options](#options)
  - [Examples](#examples)
  - [goeBURST](#goeburst)
  - [Memory](#memory)
  - [Allelic profiles and missing calls](#allelic-profiles-and-missing-calls)
  - [Filtering loci and isolates](#filtering-loci-and-isolates)
  - [Branch lengths](#branch-lengths)
  - [GrapeTree's MSTree V2](#grapetrees-mstree-v2)
  - [Aligned sequences](#aligned-sequences)
  - [Neighbour joining and hierarchical clustering](#neighbour-joining-and-hierarchical-clustering)
  - [Improving neighbour-joining trees](#improving-neighbour-joining-trees)
  - [Distance bounds and certain clusters](#distance-bounds-and-certain-clusters)
  - [Warnings about combinations](#warnings-about-combinations)
- [Installation](#installation)
- [Testing](#testing)
- [Docker](#docker)
- [Reproducible Nextflow Pipeline](#reproducible-nextflow-pipeline)
- [License](#license)

## Choosing a consistent path

![PhyloLib's two pipelines, for allelic profiles and for aligned sequences, from the input to the output](images/overview.png)

The figure shows the two pipelines, for allelic profiles (left) and for aligned sequences or SNP matrices (right).
Each row is a step, from the input at the top to the result at the bottom, and each box names the PhyloLib command or
option for that step; follow one column down to choose a combination that fits together.

- **Blue boxes** are consistent paths.
- **Orange boxes** run, but rest on a strong assumption: counting a missing call as a difference, or a strict
  molecular clock for UPGMA and WPGMA.
- **Red text** marks where PhyloLib warns or stops, such as a Jukes-Cantor correction of allelic distances, or of a
  proportion of 3/4 or more.
- **Green boxes** are the certain and possible clusters of `cluster bounds`, between which the true clusters lie
  whatever the missing calls are.
- **Dashed boxes** are optional or skipped steps; grey boxes are data.

The sections below explain each step: [missing calls](#allelic-profiles-and-missing-calls),
[filtering](#filtering-loci-and-isolates), [MSTree V2](#grapetrees-mstree-v2),
[aligned sequences](#aligned-sequences), [neighbour joining and hierarchical
clustering](#neighbour-joining-and-hierarchical-clustering), [NNI and SPR](#improving-neighbour-joining-trees),
[distance bounds](#distance-bounds-and-certain-clusters) and the [warnings](#warnings-about-combinations) PhyloLib
gives for combinations that do not fit.

## Usage

A PhyloLib run is one or more commands joined by `:`. Each command is written as its name, its type and its options:

```
phylolib <command> <type> [options] : <command> <type> [options] : ...
```

Running `phylolib help` prints the commands and options:

```
Usage:
    phylolib help
    phylolib filter (loci|isolates) [options]
    phylolib cluster (bounds) [options]
    phylolib distance (hamming|asymmetric|wgmlst|missingasdifference|asallele|pairdelete|pdistance|kimura|f81|f84|tn93|logdet) [options]
    phylolib correction (jukescantor) [options]
    phylolib algorithm (goeburst|goeburstfullmst|edmonds|sl|cl|upgma|upgmc|wpgma|wpgmc|saitounei|studierkepler|unj) [options]
    phylolib optimization (lbr|nni|spr) [options]
    phylolib lengths (hamming|asymmetric|wgmlst|missingasdifference|asallele|pairdelete|pdistance|kimura|f81|f84|tn93|logdet) [options]

Options:
    -o=<file>      --out=<file>       Where to write the result of the command it is given to, as <format>:<location>, with format (asymmetric|symmetric) for a matrix, (newick|nexus) for a tree or (tsv) for clusters
    -d=<file>      --dataset=<file>   Profiles to analyse, as <format>:<location> with format (fasta|ml|snp); give it to the first command that uses profiles
    -m=<file>      --matrix=<file>    Distance matrix to use instead of computing one, as <format>:<location> with format (asymmetric|symmetric)
    -t=<file>      --tree=<file>      Tree to optimize or to give new branch lengths instead of inferring one, as <format>:<location> with format (newick|nexus)
    -l=<number>    --lvs=<number>     goeburst: links only profiles that differ at no more loci than this; ties are broken as in PHYLOViZ [default: 3]
    -f             --force-dense      algorithm, optimization: keeps every distance in memory even when the estimate exceeds the memory budget
                   --threshold=<p>    filter loci: smallest proportion, from 0 to 1, of profiles that must call a locus to keep it; filter isolates: smallest proportion of loci a profile must call to keep it [default: 0.95]
                   --cutoff=<number>  cluster bounds: largest number of differing loci between two profiles of the same cluster (required)
                   --tiebreak=<name>  edmonds: ranks the profiles from the most central (eburst|harmonic), rounds each distance to a whole number of loci and, among equal distances, prefers the edge from the more central profile, as GrapeTree's MSTree V2 (which uses harmonic)
                   --shortcut=<n>     edmonds: first attaches each profile to a more central profile at most n loci away, as GrapeTree's MSTree V2; auto is 2, 5, 10 or 20 by number of profiles
                   --weights=<name>   lbr: ranks the profiles from the most central (harmonic|eburst) to recraft branches, as GrapeTree's MSTree V2 [default: harmonic]
                   --spr              nni: also improves the same tree by SPR and keeps the shorter tree, as FastME's -nB -s [default: false]
                   --gamma=<alpha>    jukescantor, kimura, f81, f84, tn93: rates of the sites follow a gamma distribution of shape alpha, as FastME's -g
                   --threads=<n>      any command: computes the distances, and the pairs of cluster bounds, in n threads, for it and the commands after it; the results do not change [default: 1]
```

### Commands

Whatever the order in which they are written, commands run in the order of the workflow below. Commands of the same
kind that can be repeated, such as `filter` and `optimization`, run in the order given.

| Command | What it does | Takes | Gives |
|---|---|---|---|
| `filter` | removes loci or profiles with too many missing calls | profiles | profiles |
| `cluster` | groups profiles at a cutoff, telling which memberships hold whatever the missing calls are | profiles | clusters (`tsv`) |
| `distance` | computes the distance between every pair of profiles | profiles | matrix |
| `correction` | corrects distances for multiple substitutions at a site (sequence data) | matrix | matrix |
| `algorithm` | infers a tree or minimum spanning tree from the distances | matrix | tree |
| `optimization` | improves a tree by local rearrangements: `lbr` is the local branch recrafting of GrapeTree's MSTree V2; `nni` and `spr` improve a neighbour-joining tree under balanced minimum evolution, as FastME | tree | tree |
| `lengths` | keeps the edges of a tree and sets each branch length to the distance between the two profiles it joins | tree and profiles | tree |

Input comes from the option of the first command that needs it (`--dataset`, `--matrix` or `--tree`), and each later
command uses the result of the one before. A command writes its result only if it is given `--out`.

### Options

| Option | Used by | Purpose | Default |
|---|---|---|---|
| `-d`, `--dataset=<format>:<file>` | the first command that uses profiles | the profiles to analyse; `ml` for allelic profiles (MLST, cgMLST, wgMLST), `fasta` for aligned sequences (including alignments of SNP sites written with bases), `snp` for SNP matrices of presence and absence (`0` and `1`) | — |
| `-m`, `--matrix=<format>:<file>` | `correction`, `algorithm` | a distance matrix to use instead of computing one; `symmetric` or `asymmetric` | — |
| `-t`, `--tree=<format>:<file>` | `optimization`, `lengths` | a tree to optimize or to give new branch lengths instead of inferring one; `newick` or `nexus`, read as the Newick standard allows: quoted labels (`'S. aureus'`), comments in square brackets, and any number as a branch length, including negative ones, which neighbour joining can give, and exponents (`1e-5`) | — |
| `-o`, `--out=<format>:<file>` | any command | where to write that command's result: `symmetric` or `asymmetric` for a matrix, `newick` or `nexus` for a tree, `tsv` for clusters | not written |
| `--threshold=<p>` | `filter loci`, `filter isolates` | `filter loci` keeps a locus if at least this proportion of profiles call it; `filter isolates` keeps a profile if it calls at least this proportion of loci | 0.95 |
| `--cutoff=<n>` | `cluster bounds` | the largest number of differing loci between two profiles of the same cluster, such as an outbreak cut-off | required |
| `--tiebreak=<name>` | `edmonds` | ranks the profiles from the most central, by `eburst` (most single-locus variants, as goeBURST) or `harmonic` (smallest harmonic mean distance); rounds each distance to a whole number of loci and, among edges of equal length, prefers the one from the more central profile. GrapeTree's MSTree V2 uses `harmonic` | exact Edmonds |
| `--shortcut=<n>` | `edmonds` | before Edmonds, attaches each profile directly to a more central profile at most n loci away, as GrapeTree's MSTree V2 does; `auto` is 2, 5, 10 or 20 for fewer than 3000, 10000, 30000 or more profiles | none |
| `--weights=<name>` | `lbr` | how `lbr` ranks the profiles from the most central, `harmonic` or `eburst`, as for `--tiebreak` | harmonic |
| `--spr` | `nni` | also improves the same starting tree by SPR, and keeps the shorter of the two, as FastME's `-nB -s` | off |
| `--gamma=<α>` | `jukescantor`, `kimura`, `f81`, `f84`, `tn93` | lets the rates of the sites vary, following a gamma distribution of shape α (Jin and Nei 1990): the smaller α, the more the rates vary; as FastME's `-g` | equal rates |
| `--threads=<n>` | any command | computes the distances, and the pairs of `cluster bounds`, in n threads, for this command and the ones after it; the distances, trees, clusters and messages are the same as with one thread, only faster (see [Memory](#memory)) | 1 |
| `-l`, `--lvs=<n>` | `goeburst` | the level ℓ: links only profiles differing at no more than this many loci; each connected group is a clonal complex. Ties are broken as in PHYLOViZ (see below) | 3 |
| `-f`, `--force-dense` | `algorithm`, `optimization` | keeps every distance in memory even when the estimate exceeds the memory budget (see [Memory](#memory)) | off |

### Examples

**Clonal complexes from cgMLST profiles.** Keep the loci called in at least 95% of the isolates, ignore the remaining
missing calls pair by pair, and link profiles that differ at up to 7 loci with goeBURST:

```
phylolib filter loci --threshold=0.95 --dataset=ml:profiles.tsv : distance hamming : algorithm goeburst --lvs=7 --out=newick:goeburst.nwk
```

**Also drop poorly assembled isolates, before choosing the loci.** Remove isolates calling fewer than 90% of the loci
first, then keep the loci called in 95% of the remaining isolates, so that a few poor assemblies do not push good loci
below the threshold:

```
phylolib filter isolates --threshold=0.9 --dataset=ml:profiles.tsv : filter loci --threshold=0.95 : distance hamming : algorithm goeburst --out=newick:goeburst.nwk
```

**Also drop poorly assembled isolates, after choosing the loci (as ReporTree does).** Keep the loci called in 95% of
all isolates first, then remove the isolates calling fewer than 90% of those loci. This is ReporTree's
`--site-inclusion 0.95 --loci-called 0.9`, and keeps the same loci and isolates:

```
phylolib filter loci --threshold=0.95 --dataset=ml:profiles.tsv : filter isolates --threshold=0.9 : distance hamming : algorithm goeburst --out=newick:goeburst.nwk
```

**GrapeTree's MSTree V2.** The same tree as `grapetree -p profiles.tsv -m MSTreeV2`: the asymmetric distance, the
Edmonds tree prepared as MSTree V2 prepares it, local branch recrafting, and branches labelled in allelic differences:

```
phylolib distance asymmetric --dataset=ml:profiles.tsv : algorithm edmonds --tiebreak=harmonic --shortcut=auto : optimization lbr : lengths hamming --out=newick:mstreev2.nwk
```

**MSTree V2 for a wgMLST scheme.** Accessory loci may be truly absent rather than missing, so use the wgMLST variant
of the asymmetric distance, which charges a missing locus by how common that locus is (GrapeTree's `--wgMLST`):

```
phylolib distance wgmlst --dataset=ml:wgmlst_profiles.tsv : algorithm edmonds --tiebreak=harmonic --shortcut=auto : optimization lbr : lengths hamming --out=newick:mstreev2_wgmlst.nwk
```

**MSTree V2 without branch recrafting.** Leave out `optimization lbr` (GrapeTree's `-m MSTree -x asymmetric
--heuristic harmonic`):

```
phylolib distance asymmetric --dataset=ml:profiles.tsv : algorithm edmonds --tiebreak=harmonic --shortcut=auto : lengths hamming --out=newick:mst.nwk
```

**MSTree V2 ranking profiles as goeBURST does.** Rank the profiles by their single-, double-, … locus variants instead
of their harmonic mean distance, both to break ties and to recraft (GrapeTree's `-m MSTree -x asymmetric --heuristic
eBurst --recraft`):

```
phylolib distance asymmetric --dataset=ml:profiles.tsv : algorithm edmonds --tiebreak=eburst --shortcut=auto : optimization lbr --weights=eburst : lengths hamming --out=newick:mstreev2_eburst.nwk
```

**Branch lengths in allelic differences.** Choose the edges with the asymmetric distance but label each branch with
the number of loci, called in both profiles, at which the two profiles differ, as GrapeTree does:

```
phylolib distance asymmetric --dataset=ml:profiles.tsv : algorithm edmonds : lengths hamming --out=newick:mst.nwk
```

**Which outbreak clusters hold whatever the missing calls are.** Group isolates within 10 allelic differences and
write, for each isolate, its certain cluster, its possible cluster and how many of its pairs are undetermined:

```
phylolib filter loci --threshold=0.95 --dataset=ml:profiles.tsv : cluster bounds --cutoff=10 --out=tsv:clusters.tsv
```

**Compare missing-data models.** Write the matrix of each model and compare them, for example in a spreadsheet:

```
phylolib distance hamming --dataset=ml:profiles.tsv --out=symmetric:hamming.txt
phylolib distance missingasdifference --dataset=ml:profiles.tsv --out=symmetric:missingasdifference.txt
phylolib distance pairdelete --dataset=ml:profiles.tsv --out=symmetric:pairdelete.txt
```

**A tree from aligned sequences.** Compute Kimura two-parameter distances and join neighbours:

```
phylolib distance kimura --dataset=fasta:alignment.fasta : algorithm saitounei --out=newick:nj.nwk
```

Or compute p-distances, correct them with Jukes and Cantor's model, and join neighbours without weighting:

```
phylolib distance pdistance --dataset=fasta:alignment.fasta : correction jukescantor : algorithm unj --out=newick:unj.nwk
```

**A tree from an existing matrix.** Skip the distance step and read the matrix instead:

```
phylolib algorithm upgma --matrix=symmetric:distances.txt --out=newick:upgma.nwk
```

### goeBURST

`algorithm goeburst` computes goeBURST at level `--lvs` (default: 3) as the PHYLOViZ desktop application does, and
gives the same trees. Profiles at most ℓ loci apart are linked and each connected group is a clonal complex. Within
each clonal complex the edges are chosen, among those of equal distance, by the single-, double- and triple-locus
variants and the profiles further away, counted within the clonal complex, then by frequency and then by id.
Identical profiles, with the same calls at every locus, missing ones included, are handled as one sequence type whose
frequency is the number of isolates, and each copy is attached to it with a branch of length 0 (this needs
`--dataset`; with `--matrix` alone every profile has frequency 1). Profiles at distance 0 that are not identical,
because a missing call hides a difference, stay apart, joined by a branch of length 0.
`algorithm goeburstfullmst` builds one complete goeBURST Full MST from a symmetric, complete matrix of positive
integral LV distances, breaking ties by the variants at every level. Matrix-only input has equal-frequency tie semantics
because profile frequencies are not stored in the matrix format.

### Memory

Each distance is computed only once whenever the distances fit in memory, and a command that cannot fit stops before
it starts, saying how much memory it needs, instead of running out of memory midway. Before a command that reads a
matrix starts, PhyloLib estimates, without computing any distance, the memory it needs: every distance of the matrix,
8 bytes each (the lower triangle of a symmetric matrix), and what the command keeps besides, such as its own copy of the
distances. It compares the estimate with a budget of 90% of the maximum Java heap, and keeps the distances in one of
three ways:

| The command | The estimate fits | It does not fit, distances computed from `--dataset` | It does not fit, matrix read from `--matrix` |
|-------------|-------------------|------------------------------------------------------|---------------------------------------------|
| `goeburst`, which needs only the pairs up to ℓ loci apart (or 3, as the triple-locus variants are counted) | every distance, each computed once | only the distances up to ℓ, each computed once | only the distances up to ℓ |
| `goeburstfullmst`, which reads every pair a few times and in order | every distance, each computed once | none: each distance is computed when it is read | stops with an error |
| `sl`, `cl`, `upgma`, `wpgma`, `upgmc`, `wpgmc`, `saitounei`, `studierkepler`, `unj`, `edmonds`, and `optimization` `lbr`, `nni` and `spr`, which copy every distance into their own tables | every distance, each computed once | none: each distance is computed as the command copies it, if its own tables fit; otherwise it stops with an error | stops with an error |

The distances kept are passed on to the commands that follow, which do not compute them again. With `--threads=n`,
they are computed in n threads, each row of the matrix by one thread; the distances are the same, and an error, such
as an undefined distance, names the same pair as with one thread. The algorithms themselves run in one thread, so the
trees do not depend on the number of threads. `cluster bounds` stores no matrix, and compares the pairs of profiles
themselves in n threads, each keeping its own clusters until they are all done, so its clusters and counts do not
depend on the number either. For example, on a computer with 8 cores:

```
phylolib distance tn93 --threads=8 --dataset=fasta:alignment.fasta : algorithm studierkepler --out=newick:tn93.nwk
```

With `--force-dense`, `algorithm` and `optimization` keep every distance whatever the estimate, and may then run out
of memory. Writing a matrix with `--out` reads every distance before the file is opened, so that a distance that
cannot be computed, such as a corrected distance between saturated sequences, stops PhyloLib before it writes anything.

The maximum Java heap is set with `-Xmx`; by default, Java takes a quarter of the memory of the computer. For example,
with 16 GB for PhyloLib:

```
PHYLOLIB_OPTS=-Xmx16g build/install/phylolib/bin/phylolib distance hamming --dataset=ml:profiles.tsv : algorithm upgma --out=newick:upgma.nwk
java -Xmx16g -jar build/libs/PhyloLib-1.0.0.jar distance hamming --dataset=ml:profiles.tsv : algorithm upgma --out=newick:upgma.nwk
```

As a guide, a symmetric matrix of 10 000 profiles takes 400 MB; neighbour joining and the hierarchical clusterings
keep another 400 MB, and UNJ 800 MB. `edmonds` without `--tiebreak` and `--shortcut` keeps at most 12 bytes for
every ordered pair of profiles (1.2 GB for 10 000 profiles). MSTree V2 (`--tiebreak` or `--shortcut`) copies the
distances as GrapeTree does, which takes about 24 bytes for every ordered pair of profiles besides the matrix (2.4 GB
for 10 000 profiles, 9.6 GB for 20 000), and then 12 bytes for every ordered pair of the distinct profiles left after
its shortcuts. For example, MSTree V2 of 5000 simulated cgMLST profiles ran with a heap of 1 GB.

### Allelic profiles and missing calls

In `ml` datasets each line is a profile id followed by one allele call per locus, separated by tabs; a first line
without any numbered allele is a header and is skipped. The allele `0` and the codes `-`, `?`, `N`, `NA`, `LNF`,
`PLNF`, `ASM`, `ALM`, `NIPH`, `NIPHEM`, `PLOT3`, `PLOT5`, `LOTSC` and `PAMA` (in any case), as well as an empty field,
are missing calls, as are the values other programs write in place of one: `NaN`, `NULL`, `None`, `#N/A`, `.` and any
negative number, such as `-1`. Numbered alleles are non-negative integers, also written as `INF-12` or `*12` (leading
zeros are ignored). Any other value is an allele label, such as a hashed allele (for example from chewBBACA's
`--hash-profiles`), compared exactly as written: `aB` and `Ab` are different alleles, as hashes in Base64 can be.
PhyloLib reports how many calls are labels rather than numbers, with examples, so that a typing mistake in numbered
data can be seen. A file of hashed profiles needs a header line, or its first profile is read as one; the line skipped
as a header is reported, and a file in which no call at all is a number is warned about, since a profile of hashed
alleles cannot be told from a header. A profile
without any called locus is ignored. After reading, PhyloLib reports how many profiles and loci were read and how many calls are missing.

`distance hamming` compares only the loci called in both profiles and counts those that differ (pairwise deletion),
so a missing call never adds to the distance. `distance asymmetric` compares only the loci called in the second
profile of each pair, giving an asymmetric matrix of proportions: it is the asymmetric distance of GrapeTree's MSTree V2, on the scale
as GrapeTree writes it in its distance matrix. Its former name, `grapetree`, still works but is deprecated and logs a
warning.

`distance wgmlst` is the same asymmetric distance for wgMLST schemes, where an accessory locus can be truly absent
rather than missing (GrapeTree's `--wgMLST`). A locus missing in a profile but called in the reference does not count as
a full difference: it counts the proportion of pairs of distinct profiles that both call that locus, close to 1 for a
core locus and close to 0 for a rare accessory one. Identical profiles count once, as in GrapeTree. On the same data
its values match those of GrapeTree.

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
`filter loci` keeps the same loci as chewBBACA's `ExtractCgMLST` at the same threshold. The order of the filters
matters: isolates first judges the loci on the better isolates only, while loci first, as ReporTree does, judges the
isolates on the core loci only; both orders are shown in the examples above.

### Branch lengths

`lengths <distance>` keeps the edges of a tree and replaces each branch length by the distance between the two
profiles the branch joins, computed with any of the distances above. It runs after `algorithm` and `optimization`,
and needs the profiles, either from earlier in the run or from `--dataset`. It is useful when the distance that
chooses the edges is not the one that should be read on the branches: GrapeTree's MSTree V2 chooses the edges with
the asymmetric distance and then writes each branch as a `hamming` count. Every node of the tree must be a profile, as
in a minimum spanning tree; a tree with unnamed internal nodes, such as a neighbour-joining tree, stops with an error.
With an asymmetric distance each branch gets the distance from its parent to its child, and a warning is logged. To
relabel a tree read from a file:

```
phylolib lengths hamming --tree=newick:mst.nwk --dataset=ml:profiles.tsv --out=newick:mst_hamming.nwk
```

### GrapeTree's MSTree V2

MSTree V2 (Zhou et al., 2018) is built in PhyloLib from four steps, each usable on its own:

1. `distance asymmetric` (or `wgmlst`): the distance that chooses the edges;
2. `algorithm edmonds --tiebreak=harmonic --shortcut=auto`: identical profiles are handled as one, very close profiles
   are attached to a more central one, and the Edmonds tree is built on distances rounded to whole numbers of loci,
   preferring edges from more central profiles. With these options the branches carry the lengths with which MSTree
   V2 builds the tree (rounded, and taken after the shortcuts); GrapeTree keeps them internal, and they decide the
   order in which the next step treats the branches;
3. `optimization lbr`: local branch recrafting, which may move a branch to a profile that is more likely the ancestor
   or a contemporary of the other end;
4. `lengths hamming`: each branch is labelled with the number of loci, called in both profiles, at which they differ,
   the lengths GrapeTree writes.

Each step follows the corresponding function of GrapeTree's `grapetree/module/MSTrees.py`, including the rounding of
its internal lengths and its single-precision arithmetic. Where profiles are equally central, or edges equally long,
PhyloLib takes them in the order of the input, while GrapeTree first sorts the distinct profiles by their allele labels
read as text (the last locus first). When there are no such ties, as is usual with cgMLST, the whole pipeline gives
the same tree as GrapeTree 3.0 with its Edmonds program: so it did for 1200 cgMLST profiles, 865 *Listeria* cgMLST
profiles with missing calls, and simulated profiles with missing calls and repeated profiles. With
many ties, as with 7-locus MLST, the tree can differ from GrapeTree's; given the profiles in the order in which
GrapeTree sorts them, it is again the same. With `--tiebreak=eburst` and `lbr --weights=eburst` (GrapeTree's
`-m MSTree --heuristic eBurst --recraft`) the recrafting can also differ where GrapeTree's likelihood test is nearly
tied, because GrapeTree computes it in single precision with NumPy, whose logarithms may differ in the last digit
from one processor to another, and PhyloLib in double precision. Without its Edmonds program GrapeTree falls back to
another implementation, which can give a different tree.

`edmonds` uses the version of Edmonds' algorithm that Tarjan (1977) gave for dense graphs, as GrapeTree's Edmonds
program does, with the corrections of Camerini et al. (1979): the graph of a distance matrix is complete, so each
profile, and each contracted cycle, keeps the edges into it in a list, which takes about n² steps in all, instead of
the n² log n of the version with mergeable heaps for sparse graphs. Among edges of equal weight it chooses the one
with the smaller, then the larger, end, so its trees do not depend on the order in which the profiles are read
within the input.

### Aligned sequences

`--dataset=fasta:<file>` reads aligned nucleotide sequences, in upper or lower case. `A`, `C`, `G` and `T` are bases; a
gap (`-`), `N`, `?` and the IUPAC codes for two or more bases (`R Y S W K M B D H V`) are missing sites, and the number
of ambiguous bases read as missing is logged. Any other character, such as `X` or a digit, makes the whole sequence
invalid, and it is left out with a warning.

The distances for sequences compare only the sites called in both sequences (pairwise deletion):

| Command | What it computes | Same values as |
|---|---|---|
| `distance hamming` | The number of differing sites, the SNP distance. | snp-dists (default options) |
| `distance pdistance` | The proportion of differing sites, from 0 to 1. Works for allelic profiles too, as the proportion of differing loci. | scikit-bio `pdist`; FastME `-dp` |
| `distance pdistance : correction jukescantor` | The Jukes and Cantor (1969) estimate of substitutions per site, `−¾ ln(1 − 4p/3)`. | scikit-bio `jc69`; FastME `-dJ` |
| `distance kimura` | The Kimura (1980) two-parameter estimate, `−½ ln(1 − 2P − Q) − ¼ ln(1 − 2Q)`, with P and Q the proportions of transitions and transversions. | scikit-bio `k2p`; FastME `-dK` |
| `distance f81` | Felsenstein (1981): Jukes and Cantor with unequal base frequencies. | scikit-bio `f81`; FastME `-d1` |
| `distance f84` | F84 (Felsenstein 1984; Kishino and Hasegawa 1989): Kimura's two parameters with unequal base frequencies. | scikit-bio `f84`; FastME `-d4` |
| `distance tn93` | Tamura and Nei (1993): unequal base frequencies, and different rates for transitions between purines, transitions between pyrimidines and transversions. | scikit-bio `tn93`; FastME `-dT` |
| `distance logdet` | LogDet (Lockhart et al. 1994), or paralinear (Lake 1994), `−¼ (ln det F − ½ ln Π f · Π g)`: does not assume that base frequencies stay the same along the tree; no gamma form. | scikit-bio `paralin` (the formula is also that of PHYLIP's `dnadist`). FastME's `-dL` uses another formula, with `−½ ln det F` |

`kimura`, `jukescantor`, `f81`, `f84`, `tn93` and `logdet` model four nucleotides, so they warn on allelic profiles and on `snp` matrices of
presence and absence, whose sites have two states; `hamming`, `pdistance` and `cluster bounds` apply to both. A SNP
alignment written with bases, such as the core alignment of snippy or the output of snp-sites, is read with
`--dataset=fasta:`, and then all of them apply.

`f81`, `f84` and `tn93` use the base frequencies of the whole alignment, as FastME and ape do: the proportion of A, C,
G and T among all the bases, leaving out missing sites. When the alignment has missing sites, FastME divides the counts
by the number of all the sites instead, so that its frequencies do not add up to 1 and its values differ slightly;
scikit-bio gives the same values as PhyloLib when given these frequencies. `jukescantor`, `kimura`, `f81`, `f84` and
`tn93` take `--gamma=α` for rates that vary among sites:

```
phylolib distance tn93 --gamma=0.5 --dataset=fasta:alignment.fasta : algorithm studierkepler --out=newick:tn93.nwk
```

These estimates are undefined for a pair with no site called in both, or too divergent for the model (`p ≥ 3/4` for
Jukes and Cantor, `1 − 2P − Q ≤ 0` or `1 − 2Q ≤ 0` for Kimura). PhyloLib then stops with an error that names the pair,
before writing any output. Other tools differ here: scikit-bio gives `NaN`, and FastME writes 5.0. To go on, remove
one of the two sequences, or use `pdistance`, which is always defined when the pair shares a site.

### Neighbour joining and hierarchical clustering

These algorithms build a tree from any distance matrix. Each one was compared with a reference implementation on
random matrices, and gives the same trees, topology and branch lengths:

| Algorithm | What it does | Same trees as |
|---|---|---|
| `saitounei` | Neighbour joining as in Saitou and Nei (1987): the distance to a joined pair is the average of the two distances (eq. 5), and the branch above a joined pair is shortened by half the distance between the pair. | `studierkepler`; FastME `-m N -w none`; scikit-bio `nj`; Biopython `nj` |
| `studierkepler` | Neighbour joining as in Studier and Keppler (1988), the form most tools use: the branch lengths are subtracted from the distances to a joined pair. | FastME `-m N -w none`; scikit-bio `nj`; Biopython `nj` |
| `unj` | Unweighted neighbour joining (Gascuel 1997): a cluster counts as many profiles as it holds, so profiles in large clusters are not down-weighted. | FastME `-m U -w none`; DecentTree `-t UNJ` |
| `sl`, `cl`, `upgma`, `wpgma` | Single linkage, complete linkage, average linkage (UPGMA) and weighted average linkage (WPGMA). | SciPy `linkage` with `single`, `complete`, `average` and `weighted` |
| `upgmc`, `wpgmc` | Centroid linkage (UPGMC) and median linkage (WPGMC), with the Lance–Williams formulas applied to the distances as given. | SciPy `linkage` with `centroid` and `median`, which square Euclidean distances first: give PhyloLib squared Euclidean distances to get SciPy's trees |

`saitounei` and `studierkepler` are two forms of the same method and give the same trees (Gascuel 1994). The neighbour
joining trees are unrooted, and PhyloLib roots them at the midpoint. When several pairs have the same criterion, the
method allows any of them; PhyloLib joins the first in the order of the input (by the later profile, then by the
earlier), as FastME does, and the joined pair takes the place of the later profile. `studierkepler` and `unj` also
compute the branch lengths and the distances with FastME's formulas, in the same order, so they give FastME's trees
also when pairs tie. Other tools may pick other pairs then, and so give other trees that the method also allows.

The hierarchical clusterings find the clusters with the algorithms SciPy's `linkage` uses, ported from SciPy 1.18: the
minimum spanning tree for `sl` (Gower and Ross 1969), the nearest-neighbour chain for `cl`, `upgma` and `wpgma`
(Murtagh 1983; Müllner 2011), and Müllner's generic algorithm (2011) for `upgmc` and `wpgmc`. Each gives the hierarchy
that joining the closest pair at every step gives, in about n² steps instead of n³; among equal distances, they choose
as SciPy does, so `sl`, `cl`, `upgma` and `wpgma` give SciPy's trees, ties included. `upgmc` and `wpgmc` give SciPy's
trees on squared Euclidean distances up to rounding: SciPy takes square roots of the distances and squares them back,
which may break a tie the other way.

```
phylolib algorithm unj --matrix=symmetric:distances.txt --out=newick:unj.nwk
phylolib algorithm upgma --matrix=symmetric:distances.txt --out=newick:upgma.nwk
```

### Improving neighbour-joining trees

Neighbour joining joins one pair at a time and never goes back, so its tree is not always the shortest under the
criterion it follows, balanced minimum evolution. `optimization nni` and `optimization spr` improve the tree under that
criterion, as FastME does after building its tree, and give the same trees as FastME 2.1.6:

| Command | What it does | Same trees as |
|---|---|---|
| `optimization nni` | Nearest neighbour interchanges (Desper and Gascuel 2002): around each internal branch, two subtrees may swap; the swap that shortens the tree most is made, until none does. | FastME `-nB` |
| `optimization spr` | Subtree pruning and regrafting (Hordijk and Gascuel 2005): a subtree may be cut and joined to any other branch; the move that shortens the tree most is made, until none does. SPR includes the NNI moves and searches more widely. | FastME `-s` |
| `optimization nni --spr` | Both, each from the same tree, keeping the shorter tree. | FastME `-nB -s` |

The branches of an improved tree get the lengths of balanced minimum evolution. The steps need a binary tree whose
leaves are the profiles, such as a tree from `saitounei`, `studierkepler` or `unj`, and stop with an error on a
minimum spanning tree. They also run on a tree of the UPGMA family, but the result is then no longer ultrametric. Note
that FastME's `-n` without `B` after UNJ is the least-squares NNI, which PhyloLib does not have.

```
phylolib distance pdistance --dataset=fasta:alignment.fasta : correction jukescantor : algorithm studierkepler : optimization nni --spr --out=newick:me.nwk
```

As `studierkepler` and `unj` give FastME's trees, ties included, the improved trees are FastME's too, also when no
move shortens the tree and FastME keeps either the neighbour-joining lengths or the balanced ones by a rounding
difference in the last digits.

### Distance bounds and certain clusters

With missing calls, the true number of differing loci between two profiles is unknown but bounded: at least the
differences at loci called in both (`hamming`), at most that plus every locus missing in either (`missingasdifference`).
`cluster bounds --cutoff=t` uses both bounds at once. Two profiles are certainly linked if even the upper bound is at
most t, and possibly linked if the lower bound is. Grouping linked profiles gives the certain clusters, which hold
whatever the missing calls are, and the possible clusters, which no value of the missing calls can join; the true
clusters lie between them. The `tsv` output has one line per profile:

```
id      certain  possible  undetermined
ST1     1        1         2
ST3     2        1         3
```

`certain` and `possible` number the clusters; `undetermined` counts the pairs of that profile that are within t or
not depending on the missing calls. When `certain` and `possible` agree for a profile, its cluster does not depend on
missing data. With t equal to a goeBURST level, the clusters are the clonal complexes at that level. Filtering loci
first narrows the bounds.

The same holds for aligned sequences, with sites in place of loci: a missing site (a gap, `N`, `?` or an IUPAC code)
may or may not hide a SNP, so the bounds are numbers of SNPs, and the clusters are those of a threshold of t SNPs, as
used to find outbreak clusters. The bounds are for counts of differences only, not for `pdistance` or `kimura`:

```
phylolib cluster bounds --cutoff=12 --dataset=fasta:alignment.fasta --out=tsv:clusters.tsv
```

### Warnings about combinations

Each distance records the scale of its values (whole-number counts, proportions, rescaled rates or substitutions per
site) and whether they come from allelic or sequence data. Before running, corrections and algorithms check what they
assume and log a warning when the input does not meet it; the run continues. For example, `goeburst` warns on an
asymmetric matrix or on distances that are not whole numbers, `jukescantor` warns on counts (it needs proportions) and
on allelic data, and the UPGMA and neighbour-joining families warn on allelic data, whose distances meet neither a
molecular clock nor additivity. A matrix read with `--matrix` has no recorded scale or origin, so only its symmetry is
checked.

## Installation

To build a local command-line distribution with the `phylolib` executable, you should:

1. Install Java JDK21 or higher.
2. Open the terminal in the `PhyloLib` folder.
3. Run the command `./gradlew installDist` to build the distribution.
4. Run the command `build/install/phylolib/bin/phylolib help` to execute PhyloLib.

You can also run the JAR directly:

```
java -jar build/libs/PhyloLib-1.0.0.jar help
```

## Testing

To run the unit tests, open the terminal in the `PhyloLib` folder and run:

```
./gradlew test
```

Gradle prints a summary, and the full report is in `build/reports/tests/test/index.html`.

## Docker

PhyloLib can also run in a Docker container, without installing Java.

1. Install Docker, if you do not have it: [Docker Desktop](https://www.docker.com/products/docker-desktop/) on macOS
   and Windows, or [Docker Engine](https://docs.docker.com/engine/install/) on Linux. `docker --version` checks that it
   is installed.
2. Get the PhyloLib image, in one of two ways:
   - download a released version from [Docker Hub](https://hub.docker.com/r/phyloviz/phylolib), for example
     ```
     docker pull phyloviz/phylolib:1.0.0
     ```
   - or build it from this repository, in the `PhyloLib` folder:
     ```
     ./gradlew jar
     docker build -t phyloviz/phylolib:1.0.0 .
     ```
3. Run PhyloLib on the files of the current folder:
   ```
   docker run --rm -u "$(id -u):$(id -g)" -v "$PWD":/data -w /data phyloviz/phylolib:1.0.0 \
       phylolib distance hamming --dataset=ml:profiles.tsv : algorithm goeburst --out=newick:tree.nwk
   ```
   `-v "$PWD":/data` makes the current folder visible inside the container as `/data`, and `-w /data` runs PhyloLib
   there, so files are named as in the folder; `-u` makes the files PhyloLib writes belong to you rather than to the
   container's administrator; `--rm` removes the container when PhyloLib finishes. To give Java more memory, add
   `-e JAVA_TOOL_OPTIONS=-Xmx16g` before the image name. `docker run --rm phyloviz/phylolib:1.0.0` prints the help.

Release images are published for both `linux/amd64` and `linux/arm64`. To build and publish a multi-platform image
manually, use Docker Buildx from the `PhyloLib` folder:

```
docker buildx build --platform linux/amd64,linux/arm64 -t phyloviz/phylolib:1.0.0 --push .
```

## Reproducible Nextflow Pipeline

The repository includes a Nextflow pipeline for reproducible, containerized execution of the distance-based workflow.
The distance matrix is computed once and reused by every requested inference algorithm.

### Install requirements

Before running the pipeline, install the following tools.

1. Install Java 17 or higher. Nextflow requires Java 17 or higher.

```
java -version
```

2. Install Nextflow.

```
curl -s https://get.nextflow.io | bash
chmod +x nextflow
mkdir -p $HOME/.local/bin
mv nextflow $HOME/.local/bin/
```

Make sure `$HOME/.local/bin` is available in your `PATH`. Then confirm that Nextflow works:

```
nextflow info
```

3. Install Docker and confirm that it works.

```
docker --version
docker run hello-world
```

4. Confirm that the PhyloLib Docker image is available.

```
docker pull phyloviz/phylolib:1.0.1
docker run --rm phyloviz/phylolib:1.0.1 phylolib help
```

The Docker profile uses `phyloviz/phylolib:1.0.1` by default. That release has the distances `hamming`, `grapetree` and
`kimura` only; the others need an image built from this version of the code. If you are testing local changes before a release, build
the image as described in the Docker section and pass it with `--container`.

### Run the pipeline

The pipeline is defined in the repository root:

```
main.nf
nextflow.config
```

Run the pipeline from the repository root:

```
nextflow run main.nf -profile docker \
  --dataset profiles.tsv --dataset_format ml \
  --distance hamming \
  --algorithm goeburst,upgma,saitounei \
  --outdir results
```

### Outputs

The command creates:

```
results/
  execution_report.html
  matrix/
    matrix.txt
  trees/
    goeburst.newick
    upgma.newick
    saitounei.newick
```

The Docker profile uses `phyloviz/phylolib:1.0.1` by default. When testing a locally built image, override it with:

```
nextflow run main.nf -profile docker \
  --container <YOUR_LOCAL_IMAGE> \
  --dataset profiles.tsv --dataset_format ml \
  --distance hamming \
  --algorithm goeburst,upgma,saitounei \
  --outdir results
```

The most relevant parameters are:

```
--dataset          Input dataset path.
--dataset_format   Input dataset format: fasta, ml, or snp.
--distance         Distance model: hamming, asymmetric, wgmlst, missingasdifference, asallele, pairdelete, or kimura
                   (grapetree is the former name of asymmetric).
--algorithm        Comma-separated inference algorithms.
--matrix_format    Distance matrix format: symmetric or asymmetric. Default: asymmetric for the distances asymmetric,
                   grapetree and wgmlst, which the symmetric format cannot hold; symmetric for the others.
--tree_format      Tree output format: newick or nexus.
--lvs              goeBURST locus variant limit. Default: 3.
--force_dense      Force dense matrix mode. Default: false.
--outdir           Output directory. Default: results.
--container        Docker image used by the docker profile.
```

## License

PhyloLib is licensed under the [MIT License](LICENSE).
