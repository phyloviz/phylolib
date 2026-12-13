#!/usr/bin/env python3
"""Measures how PhyloLib's running time and memory grow with the number of samples, beside reference tools.

Two measurements, both written to CSV files in the results folder:

1. times.csv: every case at every size and number of threads, run by PhyloLib and, where installed, by its
   reference tool, with the wall-clock time and the peak memory (resident set size) of the run.
2. heap.csv: for PhyloLib, the smallest Java heap with which each case still finishes and writes the same output as
   with the full heap, found by halving the heap and then narrowing down. Java takes memory up to the heap it is
   given, so the peak memory of times.csv shows the heap allowed more than the memory needed; this search measures the
   memory needed.

Runs that take longer than --timeout are stopped and recorded as a timeout. Rows already in the CSV files are not run
again, so an interrupted benchmark resumes where it stopped; delete a row, or the file, to run it again.

Uses the Python standard library; the UPGMA reference also needs NumPy and SciPy.
"""

import argparse
import csv
import filecmp
import json
import os
import shlex
import shutil
import signal
import subprocess
import sys
import time

MAIN = "net.phyloviz.phylolib.Main"

# Each case: the data it reads, PhyloLib's commands, and the reference tool that does the same, if any.
# In the commands, {input} is the input file, {output} the output file and {threads} the threads option.
CASES = {
    "mstreev2": dict(
        data="profiles",
        phylolib="distance asymmetric {threads} --dataset=ml:{input} : algorithm edmonds --tiebreak=harmonic "
                 "--shortcut=auto : optimization lbr : lengths hamming --out=newick:{output}",
        reference="grapetree",
        about="MSTree V2 of allelic profiles; reference GrapeTree --method MSTreeV2"),
    "goeburst": dict(
        data="profiles",
        phylolib="distance hamming {threads} --dataset=ml:{input} : algorithm goeburst --out=newick:{output}",
        reference=None,
        about="goeBURST of allelic profiles; no reference tool"),
    "nj_profiles": dict(
        data="profiles",
        phylolib="distance hamming {threads} --dataset=ml:{input} : algorithm studierkepler --out=newick:{output}",
        reference="grapetree_nj",
        about="neighbour-joining of allelic profiles; reference GrapeTree --method NJ, which runs FastME"),
    "upgma_matrix": dict(
        data="matrix",
        phylolib="algorithm upgma {threads} --matrix=symmetric:{input} --out=newick:{output}",
        reference="scipy",
        about="UPGMA of a distance matrix read from a file; reference SciPy's average linkage"),
    "cluster_bounds_profiles": dict(
        data="profiles",
        phylolib="cluster bounds --cutoff=10 {threads} --dataset=ml:{input} --out=tsv:{output}",
        reference=None,
        about="certain and possible clusters of allelic profiles at 10 loci; no reference tool"),
    "nj_sequences": dict(
        data="alignment",
        phylolib="distance tn93 {threads} --dataset=fasta:{input} : algorithm studierkepler --out=newick:{output}",
        reference="fastme_nj",
        about="neighbour-joining of TN93 distances between sequences; reference FastME -d T -m N"),
    "me_nni_spr": dict(
        data="alignment",
        phylolib="distance pdistance {threads} --dataset=fasta:{input} : correction jukescantor : "
                 "algorithm studierkepler : optimization nni --spr --out=newick:{output}",
        reference="fastme_nni_spr",
        max_n=5000,
        about="neighbour-joining improved by NNI and SPR, on Jukes-Cantor distances; reference FastME -d J -m N -n B -s"),
    "nj_sequences_jc": dict(
        data="alignment",
        phylolib="distance pdistance {threads} --dataset=fasta:{input} : correction jukescantor : "
                 "algorithm studierkepler --out=newick:{output}",
        reference="decenttree",
        about="neighbour-joining of Jukes-Cantor distances between sequences; reference DecentTree -t NJ"),
    "cluster_bounds_sequences": dict(
        data="alignment",
        phylolib="cluster bounds --cutoff=12 {threads} --dataset=fasta:{input} --out=tsv:{output}",
        reference=None,
        about="certain and possible clusters of sequences at 12 differences; no reference tool"),
}

TIMES = ["case", "n", "tool", "threads", "status", "seconds", "peak_memory_mb", "same_as_1_thread", "output"]
HEAP = ["case", "n", "full_heap_mb", "smallest_heap_mb", "bytes_per_pair", "seconds_at_smallest_heap", "runs", "note"]


# ---------------------------------------------------------------------------------------------------------------
# measuring one run

def measure_child(timeout, stdout_path, log_path, command):
    """Runs a command in a process of its own and prints its exit status, time and peak memory as JSON.

    Runs inside a fresh Python process, so that the peak memory of its children is that of this command alone."""
    import resource
    start = time.monotonic()
    with open(stdout_path, "w") if stdout_path != "-" else open(os.devnull, "w") as out, open(log_path, "w") as log:
        process = subprocess.Popen(command, stdout=out, stderr=log, start_new_session=True)
        try:
            status = process.wait(timeout=timeout)
            # a negative status is a signal: the system stopped the process, as Linux does when memory runs out
            outcome = "ok" if status == 0 else "killed" if status < 0 else "error"
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            outcome = "timeout"
    seconds = time.monotonic() - start
    # ru_maxrss: the largest resident set of the children waited for, in bytes on macOS and in KiB on Linux
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    peak_mb = peak / 2 ** 20 if sys.platform == "darwin" else peak / 2 ** 10
    print(json.dumps(dict(status=outcome, seconds=seconds, peak_memory_mb=peak_mb)))


def measure(command, timeout, log_path, stdout_path="-"):
    result = subprocess.run([sys.executable, os.path.abspath(__file__), "--measure", str(timeout), stdout_path,
                             log_path, "--"] + command, capture_output=True, text=True)
    measured = json.loads(result.stdout)
    if measured["status"] == "error" and out_of_memory(log_path):
        measured["status"] = "out_of_memory"
    return measured


def out_of_memory(log_path):
    with open(log_path, errors="replace") as log:
        text = log.read()
    return "OutOfMemoryError" in text or "memory" in text.lower() and "SEVERE" in text


# ---------------------------------------------------------------------------------------------------------------
# commands

def phylolib_command(args, case, path, output, threads, heap_mb=None):
    heap = f"-Xmx{heap_mb}m" if heap_mb else f"-Xmx{args.heap}"
    options = f"--threads={threads}" if threads > 1 else ""
    text = CASES[case]["phylolib"].format(input=path, output=output, threads=options)
    return ["java", heap, "-cp", os.path.join(args.phylolib, "lib", "*"), MAIN] + text.split()


def reference_command(args, case, path, output, threads):
    """The reference tool's command and the file its tree goes to ("-" when the command names it)."""
    tool = CASES[case]["reference"]
    if tool in ("grapetree", "grapetree_nj") and shutil.which(args.grapetree):
        method = "MSTreeV2" if tool == "grapetree" else "NJ"
        return [args.grapetree, "--profile", path, "--method", method, "--n_proc", str(threads)], output
    if tool and tool.startswith("fastme") and shutil.which(args.fastme):
        options = ["-d", "T", "-m", "N"] if tool == "fastme_nj" else ["-d", "J", "-m", "N", "-n", "B", "-s"]
        threading = ["-T", str(threads)] if threads > 1 else []
        return [args.fastme, "-i", path, "-o", output] + options + threading, "-"
    if tool == "decenttree" and shutil.which(args.decenttree):
        return [args.decenttree, "-fasta", path, "-t", "NJ", "-nt", str(threads), "-no-banner", "-out", output], "-"
    if tool == "scipy" and threads == 1:
        return [sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "scipy_upgma.py"),
                path, output], "-"
    return None, None


REFERENCE_NAMES = {"grapetree": "GrapeTree", "grapetree_nj": "GrapeTree", "fastme_nj": "FastME",
                   "fastme_nni_spr": "FastME", "scipy": "SciPy",
                   "decenttree": "DecentTree"}


def input_file(args, case, n):
    data = CASES[case]["data"]
    if data == "profiles":
        return os.path.join(args.data, f"profiles_{n}.tsv")
    if data == "matrix":
        return os.path.join(args.results, "matrices", f"hamming_{n}.txt")
    return os.path.join(args.data, f"alignment_{n}.fasta")


def reference_input(args, case, n):
    # FastME reads PHYLIP; the others read the same file as PhyloLib
    if CASES[case]["reference"] in ("fastme_nj", "fastme_nni_spr"):
        return os.path.join(args.data, f"alignment_{n}.phy")
    return input_file(args, case, n)


# ---------------------------------------------------------------------------------------------------------------
# CSV files that resume

def read_rows(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def append_row(path, fields, row):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        if new:
            writer.writeheader()
        writer.writerow(row)


# ---------------------------------------------------------------------------------------------------------------
# the two measurements

def run_times(args, cases, sizes):
    path = os.path.join(args.results, "times.csv")
    done = {(r["case"], r["n"], r["tool"], r["threads"]) for r in read_rows(path)}
    outputs = os.path.join(args.results, "outputs")
    logs = os.path.join(args.results, "logs")
    for n in sizes:
        for case in cases:
            if n > CASES[case].get("max_n", n):
                continue
            if CASES[case]["data"] == "matrix" and not prepare_matrix(args, n):
                continue
            for threads in args.threads:
                runs = [("PhyloLib", None)]
                if not args.no_reference and CASES[case]["reference"]:
                    runs.append((REFERENCE_NAMES[CASES[case]["reference"]], "reference"))
                for tool, kind in runs:
                    key = (case, str(n), tool, str(threads))
                    if key in done:
                        continue
                    name = f"{case}_{n}_{tool}_t{threads}"
                    output = os.path.join(outputs, name + (".tsv" if "cluster" in case else ".out"))
                    log = os.path.join(logs, name + ".log")
                    if kind is None:
                        command, stdout = phylolib_command(args, case, input_file(args, case, n), output, threads), "-"
                    else:
                        command, stdout = reference_command(args, case, reference_input(args, case, n), output,
                                                            threads)
                        if command is None:
                            continue  # tool not installed, or no threads option
                    if args.dry_run:
                        print(shlex.join(command) + (f" > {shlex.quote(stdout)}" if stdout != "-" else ""))
                        continue
                    if os.path.exists(output):
                        os.remove(output)
                    m = measure(command, args.timeout, log, stdout)
                    same = ""
                    if kind is None and threads > 1 and m["status"] == "ok":
                        single = os.path.join(outputs, f"{case}_{n}_PhyloLib_t1" + os.path.splitext(output)[1])
                        if os.path.exists(single):
                            same = "yes" if filecmp.cmp(single, output, shallow=False) else "no"
                    row = dict(case=case, n=n, tool=tool, threads=threads, status=m["status"],
                               seconds=f"{m['seconds']:.2f}", peak_memory_mb=f"{m['peak_memory_mb']:.0f}",
                               same_as_1_thread=same, output=os.path.relpath(output, args.results))
                    append_row(path, TIMES, row)
                    print(f"{case:26} n={n:<6} {tool:10} threads={threads}  {m['status']:13} "
                          f"{m['seconds']:9.1f} s {m['peak_memory_mb']:8.0f} MB  {same}", flush=True)


def prepare_matrix(args, n):
    """Writes the Hamming matrix that the UPGMA case reads, with PhyloLib, unless it is already there."""
    matrix = input_file(args, "upgma_matrix", n)
    if os.path.exists(matrix):
        return True
    if args.dry_run:
        print(f"# the UPGMA case first writes {matrix} with PhyloLib's distance hamming")
        return True
    os.makedirs(os.path.dirname(matrix), exist_ok=True)
    partial = matrix + ".partial"
    command = ["java", f"-Xmx{args.heap}", "-cp", os.path.join(args.phylolib, "lib", "*"), MAIN, "distance",
               "hamming", f"--dataset=ml:{os.path.join(args.data, f'profiles_{n}.tsv')}",
               f"--out=symmetric:{partial}"]
    m = measure(command, args.timeout, os.path.join(args.results, "logs", f"matrix_{n}.log"))
    if m["status"] != "ok":
        print(f"Could not write the matrix of {n} profiles ({m['status']}); skipping the UPGMA case at this size")
        return False
    os.replace(partial, matrix)
    return True


def run_heap(args, cases, sizes):
    path = os.path.join(args.results, "heap.csv")
    done = {(r["case"], r["n"]) for r in read_rows(path)}
    times = {(r["case"], r["n"]): r for r in read_rows(os.path.join(args.results, "times.csv"))
             if r["tool"] == "PhyloLib" and r["threads"] == "1"}
    work = os.path.join(args.results, "heap_runs")
    os.makedirs(work, exist_ok=True)
    for n in sizes:
        if n > args.heap_max_n:
            continue
        for case in cases:
            if (case, str(n)) in done or n > CASES[case].get("max_n", n):
                continue
            full = times.get((case, str(n)))
            if full is None or full["status"] != "ok":
                continue  # the search compares with the output of the run with the full heap
            reference = os.path.join(args.results, full["output"])
            timeout = max(60.0, 5 * float(full["seconds"]))
            source = input_file(args, case, n)
            runs = 0

            def finishes(heap_mb):
                nonlocal runs
                runs += 1
                output = os.path.join(work, f"{case}_{n}" + os.path.splitext(reference)[1])
                if os.path.exists(output):
                    os.remove(output)
                command = phylolib_command(args, case, source, output, 1, heap_mb)
                m = measure(command, timeout, os.path.join(work, f"{case}_{n}_{heap_mb}.log"))
                if m["status"] != "ok":
                    return None, m
                if not filecmp.cmp(reference, output, shallow=False):
                    return False, m  # finished, but with a different output
                return True, m

            full_mb = parse_megabytes(args.heap)
            ok_mb, ok_m, fail_mb, note = full_mb, dict(seconds=float(full["seconds"])), None, ""
            # halve until a run fails, then narrow down between the last heap that worked and the first that failed
            heap_mb = full_mb // 2
            while heap_mb >= 8:
                result, m = finishes(heap_mb)
                if result is False:
                    note = f"different output with {heap_mb} MB"
                if result:
                    ok_mb, ok_m = heap_mb, m
                    heap_mb //= 2
                else:
                    fail_mb = heap_mb
                    break
            while fail_mb is not None and ok_mb - fail_mb > max(4, ok_mb * args.heap_precision):
                heap_mb = (ok_mb + fail_mb) // 2
                result, m = finishes(heap_mb)
                if result is False:
                    note = f"different output with {heap_mb} MB"
                if result:
                    ok_mb, ok_m = heap_mb, m
                else:
                    fail_mb = heap_mb
            if fail_mb is None:
                note = (note + "; " if note else "") + "finished even with the smallest heap tried"
            pairs = n * (n - 1) / 2
            row = dict(case=case, n=n, full_heap_mb=full_mb, smallest_heap_mb=ok_mb,
                       bytes_per_pair=f"{ok_mb * 2 ** 20 / pairs:.2f}", seconds_at_smallest_heap=f"{ok_m['seconds']:.2f}",
                       runs=runs, note=note)
            append_row(path, HEAP, row)
            print(f"{case:26} n={n:<6} smallest heap {ok_mb} MB ({row['bytes_per_pair']} bytes per pair), "
                  f"{ok_m['seconds']:.1f} s, {runs} runs {note}", flush=True)


def parse_megabytes(text):
    units = {"k": 1 / 1024, "m": 1, "g": 1024, "t": 1024 ** 2}
    text = text.strip().lower()
    return int(float(text[:-1]) * units[text[-1]]) if text[-1] in units else int(text) // 2 ** 20


def default_heap():
    """Three quarters of the computer's memory, as a Java heap size."""
    try:
        memory = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
        return f"{int(memory * 0.75 / 2 ** 20)}m"
    except (ValueError, OSError, AttributeError):
        return "4g"


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--measure":
        timeout, stdout, log = float(sys.argv[2]), sys.argv[3], sys.argv[4]
        return measure_child(timeout, stdout, log, sys.argv[6:])

    here = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                     epilog="cases: " + "; ".join(f"{k} ({v['about']})" for k, v in CASES.items()))
    parser.add_argument("--sizes", type=int, nargs="+", default=[1000, 2000, 5000, 10000, 20000],
                        help="numbers of samples, as written by simulate.py (default: %(default)s)")
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 2, 4],
                        help="numbers of threads for each case (default: %(default)s)")
    parser.add_argument("--cases", nargs="+", choices=list(CASES), default=list(CASES),
                        help="cases to run (default: all)")
    parser.add_argument("--timeout", type=float, default=7200,
                        help="seconds after which a run is stopped and recorded as a timeout (default: %(default)s)")
    parser.add_argument("--heap", default=default_heap(),
                        help="Java heap of the timed runs, as for -Xmx (default: three quarters of the memory, "
                             "%(default)s here)")
    parser.add_argument("--heap-max-n", type=int, default=10000,
                        help="largest size for the smallest-heap search, which runs each case several times "
                             "(default: %(default)s)")
    parser.add_argument("--heap-precision", type=float, default=0.05,
                        help="the search stops when the smallest heap is known to within this fraction "
                             "(default: %(default)s)")
    parser.add_argument("--skip-heap", action="store_true", help="only the timed runs, no smallest-heap search")
    parser.add_argument("--no-reference", action="store_true", help="run PhyloLib only")
    parser.add_argument("--phylolib", default=os.path.join(here, "..", "PhyloLib", "build", "install", "phylolib"),
                        help="PhyloLib as built by ./gradlew installDist (default: %(default)s)")
    parser.add_argument("--grapetree", default="grapetree", help="GrapeTree command (default: %(default)s)")
    parser.add_argument("--fastme", default="fastme", help="FastME command (default: %(default)s)")
    parser.add_argument("--decenttree", default="decenttree", help="DecentTree command (default: %(default)s)")
    parser.add_argument("--data", default=os.path.join(here, "data"),
                        help="folder of simulate.py's files (default: %(default)s)")
    parser.add_argument("--results", default=os.path.join(here, "results"),
                        help="folder for the CSV files, outputs and logs (default: %(default)s)")
    parser.add_argument("--dry-run", action="store_true", help="print the commands without running them")
    args = parser.parse_args()

    if not os.path.isdir(os.path.join(args.phylolib, "lib")):
        sys.exit(f"PhyloLib not found in {args.phylolib}: build it with ./gradlew installDist in the PhyloLib folder")
    for folder in ("outputs", "logs"):
        os.makedirs(os.path.join(args.results, folder), exist_ok=True)
    sizes = sorted(set(args.sizes))
    threads = sorted(set(args.threads))
    args.threads = threads
    for tool, command in (("GrapeTree", args.grapetree), ("FastME", args.fastme)):
        if not args.no_reference and not shutil.which(command):
            print(f"{tool} not found ({command}): its reference runs are skipped")
    run_times(args, args.cases, sizes)
    if not args.skip_heap and not args.dry_run:
        run_heap(args, args.cases, sizes)


if __name__ == "__main__":
    main()
