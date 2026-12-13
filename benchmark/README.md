# Scalability benchmark

These scripts measure how PhyloLib's running time and memory grow with the number of samples, and compare them with
the tools PhyloLib reproduces: GrapeTree, FastME and SciPy. The data are simulated, so anyone can run the benchmark
again and get the same inputs.

There are three steps, each a script:

1. `simulate.py` writes allelic profiles and aligned sequences of each size.
2. `run.py` runs every case and records time and memory in `results/times.csv` and `results/heap.csv`.
3. `plot.py` draws the figures from those files.

## Requirements

- Java 21 and PhyloLib built with `./gradlew installDist` in the `PhyloLib` folder. `run.py` runs PhyloLib from
  `PhyloLib/build/install/phylolib`.
- Python 3. `simulate.py` and `run.py` use only its standard library.
- Optional, for the reference runs. A tool that is not installed is skipped, with a message.
  - GrapeTree, as `grapetree` (`pip install grapetree`), for MSTree V2 and for neighbour-joining of profiles.
  - FastME, as `fastme`, for neighbour-joining of sequences and for NNI and SPR. It can be installed with
    `conda install -c bioconda fastme`, which needs conda: if you do not have it, install it first, for example
    [Miniforge](https://github.com/conda-forge/miniforge).
  - NumPy and SciPy, for UPGMA.
- matplotlib, for `plot.py`.

## Running it

From this folder:

```
python3 simulate.py
python3 run.py
python3 plot.py
```

With the default sizes, up to 20 000 samples, the benchmark can take a day or more. Most of that time goes to the
largest size and to the reference tools. Running the small sizes first shows how long the large ones will take:

```
python3 run.py --sizes 1000 2000 5000
python3 run.py
```

The second command does not repeat the runs that the first one recorded. `run.py` always resumes this way. To run a
case again, delete its row from the CSV file, or delete the file.

To see the commands without running them:

```
python3 run.py --dry-run
```

## What `simulate.py` writes

For each size n, `data/profiles_<n>.tsv`, `data/alignment_<n>.fasta` and `data/alignment_<n>.phy` hold the first n
samples of one simulation, so a larger size only adds samples. The samples descend from one another along a random
tree: most differ from their closest relative at a few loci or sites, some are identical, and one in ten starts a
distant lineage.

- **Profiles** have missing calls (`-`). Most profiles miss 0.5% of their loci and one in ten misses 3%. In
  addition, 2% of the loci are poorly called and miss in a fifth of the profiles.
- **Sequences:** one in ten has a run of gaps.

| Option | Purpose | Default |
|---|---|---|
| `--sizes` | numbers of samples, one set of files for each | 1000 2000 5000 10000 20000 |
| `--loci` | loci of each profile (1748 is the size of the Listeria cgMLST scheme) | 1748 |
| `--length` | sites of each aligned sequence | 1000 |
| `--seed` | seed of the random choices; the same seed writes the same files | 1 |
| `--out` | folder for the files | `data` |

At 20 000 samples the profiles take about 70 MB and each alignment about 20 MB.

## What `run.py` measures

### Cases

Each case is run by PhyloLib and, where there is one, by its reference tool.

| Case | What it runs | Reference |
|---|---|---|
| `mstreev2` | MSTree V2 of the profiles | GrapeTree `--method MSTreeV2` |
| `goeburst` | goeBURST of the profiles | none |
| `nj_profiles` | neighbour-joining of the Hamming distances between profiles | GrapeTree `--method NJ` (which runs FastME) |
| `upgma_matrix` | UPGMA of the Hamming matrix, read from a file | SciPy `linkage(method="average")`, on the same file |
| `cluster_bounds_profiles` | `cluster bounds --cutoff=10` on the profiles | none |
| `nj_sequences` | neighbour-joining of TN93 distances between the sequences | FastME `-d T -m N` |
| `me_nni_spr` | neighbour-joining of Jukes-Cantor distances, improved by NNI and SPR, up to 5000 sequences | FastME `-d J -m N -n B -s` |
| `cluster_bounds_sequences` | `cluster bounds --cutoff=12` on the sequences | none |

The UPGMA case first writes the Hamming matrix of each size with PhyloLib, in `results/matrices`. At 20 000 profiles
this text file takes about 1.1 GB.

### The two measurements

- **Time and peak memory** (`results/times.csv`). Every case is run at every size and number of threads. Each row
  records:
  - `status`: `ok`, `timeout`, `out_of_memory` (Java ran out of heap), `killed` (stopped by the system, which on Linux
    usually means the computer ran out of memory) or `error` (the log in `results/logs` says why);
  - `seconds`: wall-clock time;
  - `peak_memory_mb`: the largest resident memory of the run, in MB;
  - `same_as_1_thread`: for PhyloLib with more than one thread, whether the output is identical to the output with
    one thread.

  Java takes memory up to the heap it is given, so the peak memory of a PhyloLib run is closer to its heap (`--heap`)
  than to what it needs. GrapeTree runs several processes with `--n_proc`, and only the largest one is counted.

- **Smallest Java heap** (`results/heap.csv`). For each PhyloLib case, up to `--heap-max-n` samples, the search runs
  the case with one thread and ever smaller heaps:
  - it halves the heap until a run fails, then narrows down between the last heap that worked and the first that
    failed;
  - a run counts only if it finishes and writes exactly the same output as the run with the full heap;
  - a run that finishes with a different output is reported in `note`;
  - `bytes_per_pair` divides the smallest heap by the number of pairs of samples. At the small sizes this is mostly
    Java's own fixed memory, so compare it across the sizes.

  This search runs each case about ten times, so it is the slow part of the benchmark.

### Options

| Option | Purpose | Default |
|---|---|---|
| `--sizes` | numbers of samples to run, among those `simulate.py` wrote | 1000 2000 5000 10000 20000 |
| `--threads` | numbers of threads for each case, for PhyloLib, GrapeTree and FastME | 1 2 4 |
| `--cases` | cases to run, by name | all |
| `--timeout` | seconds after which a run is stopped and recorded as `timeout` | 7200 |
| `--heap` | Java heap of the timed runs, as for `-Xmx` | three quarters of the computer's memory |
| `--heap-max-n` | largest size for the smallest-heap search | 10000 |
| `--heap-precision` | the search stops when the smallest heap is known to within this fraction | 0.05 |
| `--skip-heap` | only the timed runs | off |
| `--no-reference` | run PhyloLib only | off |
| `--phylolib` | PhyloLib as built by `./gradlew installDist` | `../PhyloLib/build/install/phylolib` |
| `--grapetree`, `--fastme` | commands of the reference tools | `grapetree`, `fastme` |
| `--data`, `--results` | folders of the inputs and of the results | `data`, `results` |
| `--dry-run` | print the commands without running them | off |

For example, only MSTree V2 and the clusters of profiles, with 1 and 8 threads, on a server with 64 GB:

```
python3 run.py --cases mstreev2 cluster_bounds_profiles --threads 1 8 --heap 48g
```

## Real data

The real profiles of the paper are the *Campylobacter jejuni/coli* cgMLST profiles of PubMLST (Jolley et al. 2018),
downloaded on 11 December 2026 from https://pubmlst.org/organisms/campylobacter-jejunicoli. The download is not part
of this repository; `paper_results/real/sample_cgST_ids.txt` lists the cgST ids of the largest sample, so the
samples can be drawn again from a new download.

`subsample.py` draws random samples of several sizes from a real table of allelic profiles, such as a profiles
download from PubMLST, and writes them as `profiles_<n>.tsv`, the names `run.py` expects. The profiles are shuffled
once with the seed, and each sample holds the first n profiles of that order, so a larger sample contains the smaller
ones. Columns that are not loci, such as the cgc cluster columns of a PubMLST cgMLST download, are left out with
`--drop`. Then `run.py` runs the cases of profiles on those files:

```
python3 subsample.py bigsdb.txt --drop '^Cjc_cgc_' --out real
python3 run.py --data real --results results_real --cases mstreev2 goeburst nj_profiles upgma_matrix cluster_bounds_profiles
python3 plot.py --results results_real --label "Campylobacter cgMLST, PubMLST"
```

| Option | Purpose | Default |
|---|---|---|
| `--sizes` | numbers of profiles, one file for each; sizes larger than the table are skipped | 1000 2000 5000 10000 20000 |
| `--drop` | regular expression; columns whose names match it are left out | none |
| `--seed` | seed of the shuffle; the same seed draws the same samples | 1 |
| `--out` | folder for the files | `real` |

## Cluster bounds examples

Two scripts apply `cluster bounds` to public outbreak and surveillance data and write the tables of the paper's
examples (Supplementary Sections S23 and S24). They run PhyloLib themselves, so give `--phylolib` the `phylolib`
command, for example the one `./gradlew installDist` builds.

### Listeria monocytogenes cgMLST profiles (`listeria_example.py`)

Download from Zenodo record 7230003 (https://zenodo.org/records/7230003) the files `profiles/Lm_profile.tsv`
(the cgMLST profiles of 1874 isolates, 1748 loci) and `Lm_metadata.xlsx` (its column `Outbreak-related` holds the
PulseNet cluster code of each isolate); the `assemblies` folder is not needed. The data are not part of this
repository: they come from the Zenodo record (INSA and BfR, 2022), which uses the cgMLST scheme of Moura et al. (2016). The script needs `openpyxl`
(`pip install openpyxl`) to read the metadata.

```
python3 listeria_example.py --phylolib ../PhyloLib/build/install/phylolib/bin/phylolib \
    --profiles Lm_profile.tsv --metadata Lm_metadata.xlsx --out results_listeria
```

It computes the cluster bounds at 7 allelic differences, without filtering and after `filter loci --threshold=0.95`,
and, for each cluster code with two or more isolates, which other isolates the usual clustering on the allelic
distance (the possible clusters) attributes to it, and whether certainly or only possibly.

| Option | Purpose | Default |
|---|---|---|
| `--phylolib` | the PhyloLib command | `phylolib` |
| `--profiles` | the profiles, `Lm_profile.tsv` | required |
| `--metadata` | the metadata, `Lm_metadata.xlsx` | required |
| `--out` | folder for the results | `results` |

It writes `bounds_nofilter.tsv` and `bounds_0.95.tsv` (the output of `cluster bounds`: certain and possible cluster
of each isolate, and the number of its undetermined pairs), `summary.tsv` (one row per setting) and
`attributions.tsv` (every isolate attributed to a code, with `D_min`, `D_max` and `U` to the nearest isolate of the
code).

### Mycobacterium tuberculosis SNP alignment (`mtb_example.py`)

Download from Zenodo record 7772652 (https://zenodo.org/records/7772652) the file
`MTb_original_align_profile.fasta` (158 MB: 1787 genomes and the H37Rv reference over 88 562 variable sites);
the full alignment `Core_MTB_1787_strs.full.aln` (8 GB) is not needed. The data are not part of this repository:
the alignment is that of Mixão et al. (2023), made from the genomes published by Walker et al. (2015).

```
python3 mtb_example.py --phylolib ../PhyloLib/build/install/phylolib/bin/phylolib \
    --alignment MTb_original_align_profile.fasta --out results_mtb
```

It leaves out the reference and computes the cluster bounds at 12 SNPs without filtering and after keeping the sites
called in at least 95%, 99% and 100% of the genomes (the last is the strict core alignment); each setting takes about
4 minutes with two threads. It then counts the strict-core clusters that join genomes in different possible clusters
with the 99% sites, that is, genomes more than 12 SNPs apart through every chain whatever the missing sites are.

| Option | Purpose | Default |
|---|---|---|
| `--phylolib` | the PhyloLib command | `phylolib` |
| `--alignment` | the alignment, `MTb_original_align_profile.fasta` | required |
| `--threads` | threads for the distances | 2 |
| `--out` | folder for the results | `results` |

It writes `genomes.fasta` (the alignment without the reference), one `bounds_<filter>.tsv` per setting and
`summary.tsv` (one row per setting, and the count of strict-core clusters that join separate possible clusters).

### Comparison with ReporTree (`mtb_reportree_compare.py`)

This script checks that the possible clusters of `mtb_example.py` are the clusters that ReporTree (Mixão et al. 2023)
gives at 12 SNPs, and that ReporTree's clusters with the strict core alignment are the certain ones. For each setting
of `mtb_example.py` it turns the alignment into a profile table as ReporTree's `alignment_processing.py` does (A, C, G
and T coded 1 to 4, every other character missing, sites with gaps or without variation left out), computes the SNP
distances with `cgmlst-dists` on blocks of 2000 sites and sums them, as ReporTree's `partitioning_HC.py` does, runs
`partitioning_HC.py` with single linkage at 12 SNPs, and compares its partition with the possible and the certain
clusters. ReporTree's own `alignment_processing.py` loads the whole alignment in pandas and needs much more than 8 GB of
memory for these genomes, which is why the script builds the table itself.

It needs ReporTree (https://github.com/insapathogenomics/ReporTree, with its Python dependencies), `cgmlst-dists`
(https://github.com/genpat-it/cgmlst-dists) on the `PATH`, `numpy`, and the results of `mtb_example.py`:

```
python3 mtb_reportree_compare.py --alignment MTb_original_align_profile.fasta \
    --reportree ../ReporTree --bounds results_mtb --out results_reportree
```

| Option | Purpose | Default |
|---|---|---|
| `--alignment` | the alignment, `MTb_original_align_profile.fasta` | required |
| `--reportree` | folder of the ReporTree repository | required |
| `--bounds` | results folder of `mtb_example.py` | required |
| `--out` | folder for the results | `results_reportree` |

It writes, for each setting, the profile table, the distance matrix and ReporTree's partition, and `comparison.tsv`:
the number of ReporTree's clusters and their genomes, and whether its partition equals the possible and the certain
clusters. It took about 8 minutes for the four settings.

## Neighbour-joining against other tools (`nj_compare.py`)

This script checks that PhyloLib's neighbour-joining gives the trees of other implementations, and shows where they
differ when distances tie. It draws random distance matrices of 4 to 40 taxa, of three kinds:

- `continuous`: distances drawn uniformly between 0.05 and 1, so that no two pairs tie;
- `additive`: the path lengths of a random tree, with a little noise;
- `integer`: Hamming distances between random profiles of 12 loci with 3 alleles, so that many pairs tie.

PhyloLib's `saitounei` and `studierkepler` are compared with FastME (`-m N`), scikit-bio and Biopython, and `unj` with
FastME (`-m U`) and DecentTree (`-t UNJ`). Two trees are the same when they have the same splits and every branch
length agrees within the tolerance. The seed of case k is k, so every run draws the same matrices.

It needs a PhyloLib build (`gradle installDist` in `PhyloLib`), `numpy`, and the tools to compare with: `fastme` and
`decenttree` (https://github.com/iqtree/decenttree) on the `PATH`, and the Python packages `scikit-bio` and
`biopython`. A tool that is not installed is left out, with a message.

```
python3 nj_compare.py                       # 40 cases of each kind, every algorithm and tool
python3 nj_compare.py --cases 10 --algorithms unj
```

| Option | Purpose | Default |
|---|---|---|
| `--cases` | cases of each kind of matrix | 40 |
| `--algorithms` | PhyloLib algorithms to compare: `saitounei`, `studierkepler`, `unj` | all three |
| `--tolerance` | largest difference in a branch length for two trees to be the same | 1e-6 |
| `--phylolib` | PhyloLib installation | `../PhyloLib/build/install/phylolib` |
| `--fastme`, `--decenttree` | commands of the reference tools | `fastme`, `decenttree` |
| `--results` | folder for `nj_compare.csv` | `results` |

It writes `nj_compare.csv`, one row per case and tool (the matrix, its seed and size, the result and the largest
difference in branch length), and prints the count of each result. The results of the paper (Supplementary Section
S18) are in `paper_results/validation/nj_compare.csv`, with scikit-bio 0.7.4, Biopython 1.88 and FastME 2.1.6.3:
PhyloLib gave FastME's tree in all 360 comparisons. scikit-bio, Biopython and DecentTree gave the same trees in the 80
cases without ties; with the tied integer distances, scikit-bio differed in 9 of 40 cases, Biopython in 4 and
DecentTree in 1, as they take another of the tied pairs, while PhyloLib and FastME take the first in the order of the
input.

## Figures

`plot.py` writes three figures, each as PDF and PNG, in `results`:

- `time`: time against the number of samples, one panel per case;
- `memory`: peak memory against the number of samples, one panel per case;
- `heap`: the smallest Java heap against the number of samples.

Both axes are logarithmic. Runs that did not finish have no point; `times.csv` says why. `--label` adds a text to
each title, such as the name of the data; `--caption` adds a line under it saying what the data are and how the
samples were drawn; `--runs` adds, to the time and memory figures, how many times each point was run; `--results`
chooses the folder. Each tool and number of threads keeps
the same colour in every figure.

## Comparing computers

Timings depend on the computer. When reporting them, give the processor, the memory, the operating system and the
Java version, for example with `java -version` and `uname -a` (and `sysctl -n machdep.cpu.brand_string` on macOS). Run
nothing else heavy on the computer during the benchmark.

## References

- Jolley, K.A., Bray, J.E. and Maiden, M.C.J. (2018) Open-access bacterial population genomics: BIGSdb software, the
  PubMLST.org website and their applications. *Wellcome Open Research*, 3, 124. https://doi.org/10.12688/wellcomeopenres.14826.1
- Mixão, V., Pinto, M., Sobral, D., Di Pasquale, A., Gomes, J.P. and Borges, V. (2023) ReporTree: a
  surveillance-oriented tool to strengthen the linkage between pathogen genetic clusters and epidemiological data.
  *Genome Medicine*, 15, 43. https://doi.org/10.1186/s13073-023-01196-1
- Mixão, V., Pinto, M., Sobral, D., Di Pasquale, A., Gomes, J.P. and Borges, V. (2023) Multiple Sequence Alignment of
  a diverse dataset with 1788 *Mycobacterium tuberculosis* isolates. Zenodo, record 7772652.
  https://zenodo.org/records/7772652
- Moura, A., Criscuolo, A., Pouseele, H. *et al.* (2016) Whole genome-based population biology and epidemiological
  surveillance of *Listeria monocytogenes*. *Nature Microbiology*, 2, 16185. https://doi.org/10.1038/nmicrobiol.2016.185
- National Institute of Health Doutor Ricardo Jorge (INSA) and German Federal Institute for Risk Assessment (BfR)
  (2022) Genome assemblies and respective cgMLST profiles of a diverse dataset comprising 1,874 *Listeria
  monocytogenes* isolates. Zenodo, record 7230003. https://zenodo.org/records/7230003
- Walker, T.M., Kohl, T.A., Omar, S.V. *et al.* (2015) Whole-genome sequencing for prediction of *Mycobacterium
  tuberculosis* drug susceptibility and resistance: a retrospective cohort study. *The Lancet Infectious Diseases*,
  15, 1193–1202. https://doi.org/10.1016/S1473-3099(15)00062-6
