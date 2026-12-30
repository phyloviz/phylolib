# Validation against reference tools

`validate.py` compares PhyloLib with the tools whose results it reproduces, and checks `cluster bounds` and
multithreading. Its results are those of Supplementary Section S18 (and of the threads paragraph of Section S16) of
the PhyloLib paper; the results of the paper are in `../paper_results/validation`.

Each comparison is a subcommand, and `all` runs every one. Each writes a CSV file to the results folder, one row per
case, and prints the count of each result. Random cases are drawn from fixed seeds, so every run draws the same
cases.

| Subcommand | What it compares | Reference | Data |
|---|---|---|---|
| `datasets` | writes the test datasets that the comparisons below read | | see below |
| `distances` | p-distance, Kimura (`distance kimura`) and Jukes-Cantor (`distance pdistance : correction jukescantor`) | scikit-bio, FastME (`-dp`, `-dK`, `-dJ`) | 40 random alignments (seeds 1000 to 1039) of 4 to 20 sequences and 30 to 2000 sites, with up to 40% gaps, N and other IUPAC codes |
| `nj` | `saitounei`, `studierkepler`, `unj` | FastME (`-m N`, `-m U`), scikit-bio and Biopython `nj`, DecentTree (`-t UNJ`) | 40 random matrices of 4 to 40 taxa of each kind: continuous (no ties), additive (a tree metric with a little noise), integer (many ties); seeds 0 to 39 |
| `nni-spr` | `optimization nni`, `spr`, `nni --spr` after `studierkepler` and `unj` | FastME (`-nB`, `-s`, `-nB -s`) | the matrices of `nj` |
| `linkage` | `sl`, `cl`, `upgma`, `wpgma`, `upgmc`, `wpgmc` | SciPy `linkage` | 124 random matrices of 2 to 300 taxa: continuous, Euclidean, and Hamming distances of binary profiles of 3 or 10 loci (many ties) |
| `matrices` | NJ, UNJ, NNI and SPR | FastME | the Hamming distances of `mlst1000.tsv` and `miss400.tsv`, and the Kimura distances of `aln300.fasta` |
| `mstreev2` | `distance asymmetric` (or `wgmlst`) `: algorithm edmonds --tiebreak=harmonic --shortcut=auto : optimization lbr : lengths hamming`, and the same with `--tiebreak=eburst` and `lbr --weights=eburst` | GrapeTree `-m MSTreeV2`; with eBurst, `-m MSTree -x asymmetric -t eBurst --recraft`, as GrapeTree's `-m MSTreeV2` always uses the harmonic tie-break (with `--wgMLST` for `wgmlst`) | the profiles of the test datasets, as given and in the order in which GrapeTree sorts them, and, with `--listeria`, ReporTree's *Listeria* example |
| `snp` | `distance hamming` on alignments; `cluster bounds` | snp-dists; single linkage on D_max and on the SNP distances | 40 random alignments (seeds 2000 to 2039) |
| `bounds` | `cluster bounds` on complete data with missing calls added: the true clusters must lie between the certain and the possible ones | the clusters of the complete data | with `--listeria`, the loci of ReporTree's *Listeria* profiles called in every profile, masked with the numbers of missing calls of the real profiles; and the complete sequences of `aln300.fasta`, with 0.5% to 2% of the sites set to N |
| `threads` | every command that computes distances, with 2 and 4 threads | the same command with 1 thread: outputs and messages must be identical | the test datasets |

Two trees from neighbour-joining are the same when they have the same splits and every branch length agrees within
the tolerance; two clusterings when they have the same clusters at the same heights; two spanning trees when every two
profiles are at the same distance in both trees. DecentTree computes in single precision, so its branch lengths are
compared within 1e-6.

## Test datasets

`python3 validate.py datasets` writes them to `data`:

- `mlst500.tsv`, `mlst1000.tsv`: the first 500 and 1000 7-locus MLST profiles of PhyloLib's test data
  (`PhyloLib/src/test/resources/datasets/1000.txt`), where ties are frequent;
- `cg1200.tsv`: 1200 simulated cgMLST profiles of 1748 loci, with missing calls and identical profiles, from
  `../simulate.py --seed 1`;
- `miss400.tsv`: the first 400 of these profiles, with 5% more of their calls missing (seed 2);
- `hash400.tsv`: the same profiles with each allele replaced by the MD5 hash of its number, as chewBBACA writes
  alleles, and each missing call by `-`;
- `aln300.fasta`: 300 simulated aligned sequences of 1000 sites, one in ten with a run of gaps, from
  `../simulate.py --seed 1`.

ReporTree's *Listeria* profiles are not copied here: they are `examples/Listeria/input/Listeria_alleles.tsv` in the
ReporTree repository (https://github.com/insapathogenomics/ReporTree; Mixão et al. 2023), and are given with
`--listeria`.

## Running it

It needs a PhyloLib build (`gradle installDist` in `PhyloLib`), NumPy, and the tools to compare with: FastME,
DecentTree (https://github.com/iqtree/decenttree), GrapeTree 3.0 (https://github.com/achtman-lab/GrapeTree) and
snp-dists (https://github.com/tseemann/snp-dists) as commands, and the Python packages scikit-bio, Biopython and SciPy.
A tool that is not installed is left out, with a message.

```
python3 validate.py datasets
python3 validate.py all --listeria ../../../ReporTree/examples/Listeria/input/Listeria_alleles.tsv
python3 validate.py nj --cases 10                 # one comparison, with fewer random cases
```

| Option | Purpose | Default |
|---|---|---|
| `--cases` | random cases of each kind, where a comparison draws them | 40 |
| `--tolerance` | largest difference in a distance, branch length or height for two results to be the same | 1e-9 |
| `--phylolib` | PhyloLib installation from `gradle installDist`, or a classpath | `../../PhyloLib/build/install/phylolib` |
| `--heap` | maximum Java heap for PhyloLib | `4g` |
| `--data` | folder of the test datasets | `data` |
| `--listeria` | ReporTree's `Listeria_alleles.tsv`, for `mstreev2` and `bounds`; left out if not given | none |
| `--fastme`, `--decenttree`, `--grapetree`, `--snp-dists` | commands of the reference tools | their names |
| `--results` | folder for the CSV files | `results` |

The whole comparison took about an hour on a computer with two cores.

## References

- Mixão, V., Pinto, M., Sobral, D., Di Pasquale, A., Gomes, J.P. and Borges, V. (2023) ReporTree: a surveillance-oriented
  tool to strengthen the linkage between pathogen genetic clusters and epidemiological data. *Genome Medicine*, 15, 43.
  https://doi.org/10.1186/s13073-023-01196-1
