#!/usr/bin/env python3
"""Many small random genomes with SNPs, indels, inversions, repeats, moved pieces and several contigs. The checks are those of
run_tests.py: A + the reported changes = B, letter by letter, with the tables and with the VCF file; every base is counted
once; each row is right; the JSON file and the summary fit the tables. So a mistake that nobody planted is also found.

    python3 tests/random_genomes.py                      600 comparisons, about 25 seconds
    python3 tests/random_genomes.py --count 3000 --seed 7"""
import json
import os
import random
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import built
import old_and_new
import plant
import run_tests as tests

ONLY_KNOWN_LETTERS = {ord(x): "ACGT"[i % 4] for i, x in enumerate("NRYKMSWBDHV")}


def make(folder, seed, number):
    """The files of one case. Every fourth case keeps its unknown letters."""
    files = old_and_new.random_genomes(random.Random(f"{seed} {number}"), folder, number)
    if number % 4:
        for file in files:
            plant.write_fasta(file, [(name, seq.upper().translate(ONLY_KNOWN_LETTERS)) for name, seq in plant.read_fasta(file)])
    return files


def mistakes(engine, folder, seed, number):
    """The number of pairs that were tested letter by letter, and all mistakes."""
    files, out = make(folder, seed, number), os.path.join(folder, "t")
    done = subprocess.run([*engine, *files, "--threads", "2", "--quiet", "--json", out + ".json", "--tsv", out, "--vcf", out], capture_output=True, text=True)
    if done.returncode:                                   # too short: the changes can cut out most of a genome
        short = any(sum(seq.upper().count(x) for _, seq in plant.read_fasta(f) for x in "ACGT") < 1000 for f in files)
        return 0, [] if done.returncode == 2 and done.stderr.startswith("ERROR") and short else [f"exit code {done.returncode}: {done.stderr[:200]}"]
    with open(out + ".json", encoding="utf-8") as file:
        data = json.load(file)
    tables = [tests.read_table(f"{out}.{name}.tsv", columns) for name, columns in (("variants", plant.VAR_COLS), ("blocks", plant.BLOCK_COLS), ("segments", plant.SEG_COLS))]
    run = tests.Run(0, "", data, *tables, folder)
    genomes = {}
    for genome, file in zip(data["genomes"], files):      # 3GZ gives a second contig with the same name a number
        genomes[genome["label"]] = [(c["name"], seq.upper()) for c, (_, seq) in zip(genome["contigs"], [x for x in plant.read_fasta(file) if x[1]])]
    pairs, found = 0, []
    for pair, info in data["pairs"].items():
        if info["mode"] == "proteins":
            continue
        pairs += 1
        a, b = genomes[pair[0]], genomes[pair[1]]
        todo = [("every base once", lambda: tests.check_accounting(run, pair, a, b)), ("summary", lambda: tests.check_summary(run, pair))]
        if not any(set(seq) - set("ACGT") for _, seq in a + b):      # a pair of N and a base is not a change, so A + changes is not B there
            todo += [("replay", lambda: tests.check_replay(run, pair, a, b, 0)), ("rows", lambda: tests.check_rows(run, pair, a, b)),
                     ("JSON", lambda: tests.check_json(run, pair)), ("VCF", lambda: tests.check_vcf(run, pair, a, b))]
        for name, check in todo:
            try:
                check()
            except (tests.Fail, LookupError, ValueError, OSError) as problem:
                found.append(f"{pair}, {name}: {type(problem).__name__} {str(problem)[:300]}")
    return pairs, found


def main():
    arg = built.options(__doc__, ("--count", {"type": int, "default": 600, "metavar": "N"}), ("--seed", {"type": int, "default": 1}))
    pairs = failed = 0
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(3) as pool:
        def one(number):
            with tempfile.TemporaryDirectory(dir=folder) as own:
                return mistakes(arg.engine, own, arg.seed, number)
        for number, (tested, found) in enumerate(pool.map(one, range(arg.count))):
            pairs += tested
            failed += bool(found)
            for line in found:
                print(f"FAIL  case {number}, {line}", flush=True)
    enough = pairs >= arg.count // 2                       # if nearly all genomes were refused, the test proves nothing
    print(f"{'PASS' if enough and not failed else 'FAIL'}  {arg.count} random comparisons (seed {arg.seed}): {pairs} pairs tested letter by letter, {failed} cases with a mistake")
    return 0 if enough and not failed else 1


if __name__ == "__main__":
    sys.exit(main())
