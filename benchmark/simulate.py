#!/usr/bin/env python3
"""Simulates the allelic profiles and aligned sequences of the scalability benchmark.

The samples descend from one another along a random tree: each new sample copies an earlier one, chosen at random,
and changes a few loci or sites, so that the data hold close relatives, identical profiles and distant lineages, as
outbreak and surveillance collections do. The first n samples of the simulation are themselves a valid sample, so the
file for each size holds the first n samples of the largest one, and a larger size only adds samples.

Missing data are drawn for each sample on its own, not inherited: most profiles miss 0.5% of their loci, one in ten
misses 3%, and 2% of the loci are poorly called, missing in a fifth of the profiles. One in ten sequences has a run of
gaps. Every random choice comes from the seed, so the same arguments always write the same files.

Uses only the Python standard library.
"""

import argparse
import os
import random
from array import array

BASES = b"ACGT"
TRANSITION = {ord("A"): ord("G"), ord("G"): ord("A"), ord("C"): ord("T"), ord("T"): ord("C")}


def changes(rng, close, far):
    """Number of loci or sites that change on a branch: few for a close relative, many for a new lineage."""
    if rng.random() < 0.9:
        # geometric number of changes, with mean `close`, and 0 for identical samples
        p = 1 / (close + 1)
        k = 0
        while rng.random() > p:
            k += 1
        return k
    return rng.randint(*far)


def profiles(rng, n, loci):
    """Yields n allelic profiles, as arrays of allele numbers, along a random tree."""
    latest = array("i", [1] * loci)  # highest allele number given so far at each locus
    samples = [array("i", [1] * loci)]
    yield samples[0]
    for i in range(1, n):
        child = array("i", samples[rng.randrange(i)])
        for locus in rng.sample(range(loci), min(loci, changes(rng, 2, (20, 300)))):
            latest[locus] += 1
            child[locus] = latest[locus]
        samples.append(child)
        yield child


def sequences(rng, n, length):
    """Yields n aligned sequences, as byte arrays, along a random tree; two of three changes are transitions."""
    samples = [bytearray(rng.choice(BASES) for _ in range(length))]
    yield samples[0]
    for i in range(1, n):
        child = bytearray(samples[rng.randrange(i)])
        for site in rng.sample(range(length), min(length, changes(rng, 2, (10, 80)))):
            base = child[site]
            if rng.random() < 2 / 3:
                child[site] = TRANSITION[base]
            else:
                child[site] = rng.choice([b for b in BASES if b != base and b != TRANSITION[base]])
        samples.append(child)
        yield child


def write_profiles(path_for, sizes, rng, loci):
    largest = max(sizes)
    poor = set(rng.sample(range(loci), loci // 50))  # loci that are poorly called
    header = "ID\t" + "\t".join(f"locus_{j + 1:04d}" for j in range(loci)) + "\n"
    files = {n: open(path_for(n), "w") for n in sizes}
    for f in files.values():
        f.write(header)
    for i, profile in enumerate(profiles(rng, largest, loci)):
        calls = [str(a) for a in profile]  # a new list, so missing calls are not inherited
        rate = 0.03 if rng.random() < 0.1 else 0.005
        for locus in rng.sample(range(loci), round(rate * loci)):
            calls[locus] = "-"
        for locus in poor:
            if rng.random() < 0.2:
                calls[locus] = "-"
        line = f"s{i + 1:05d}\t" + "\t".join(calls) + "\n"
        for n, f in files.items():
            if i < n:
                f.write(line)
    for f in files.values():
        f.close()


def write_sequences(fasta_for, phylip_for, sizes, rng, length):
    largest = max(sizes)
    fastas = {n: open(fasta_for(n), "w") for n in sizes}
    phylips = {n: open(phylip_for(n), "w") for n in sizes}
    for n, f in phylips.items():
        f.write(f"{n} {length}\n")
    for i, sequence in enumerate(sequences(rng, largest, length)):
        if rng.random() < 0.1:
            # gaps on a copy, so that the descendants of this sample do not inherit them
            sequence = bytearray(sequence)
            start = rng.randrange(length)
            end = min(length, start + rng.randint(10, 100))
            sequence[start:end] = b"-" * (end - start)
        name = f"s{i + 1:05d}"
        text = sequence.decode()
        for n in sizes:
            if i < n:
                fastas[n].write(f">{name}\n{text}\n")
                phylips[n].write(f"{name} {text}\n")
    for f in list(fastas.values()) + list(phylips.values()):
        f.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sizes", type=int, nargs="+", default=[1000, 2000, 5000, 10000, 20000],
                        help="numbers of samples, one set of files for each (default: %(default)s)")
    parser.add_argument("--loci", type=int, default=1748,
                        help="loci of each profile; 1748 is the size of the Listeria cgMLST scheme (default: %(default)s)")
    parser.add_argument("--length", type=int, default=1000,
                        help="sites of each aligned sequence (default: %(default)s)")
    parser.add_argument("--seed", type=int, default=1, help="seed of the random choices (default: %(default)s)")
    parser.add_argument("--out", default="data", help="folder for the files (default: %(default)s)")
    args = parser.parse_args()

    os.makedirs(args.out, exist_ok=True)
    sizes = sorted(set(args.sizes))
    # separate generators, so that changing one kind of data does not change the other
    write_profiles(lambda n: os.path.join(args.out, f"profiles_{n}.tsv"), sizes, random.Random(args.seed), args.loci)
    write_sequences(lambda n: os.path.join(args.out, f"alignment_{n}.fasta"),
                    lambda n: os.path.join(args.out, f"alignment_{n}.phy"), sizes,
                    random.Random(args.seed + 1), args.length)
    print(f"Wrote profiles and alignments of {', '.join(map(str, sizes))} samples to {args.out}")


if __name__ == "__main__":
    main()
