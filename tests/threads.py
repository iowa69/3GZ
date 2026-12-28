#!/usr/bin/env python3
"""The number of threads must never change a result. Runs 3GZ with 1, 2, 3 and 8 threads, and some of them again,
and compares every byte: all tables, VCF, JSON, the report, the printed text, warnings and errors.

    python3 tests/threads.py                   the small genomes with reads, and the example
    python3 tests/threads.py --quick           the small genomes only"""
import gzip
import hashlib
import os
import re
import subprocess
import sys
import tempfile
import time

import built

HERE = os.path.dirname(os.path.abspath(__file__))
THREADS = (1, 2, 3, 8, 8, 3, 1)                             # some numbers two times: a race does not show each time
small = lambda name: os.path.join(HERE, "browser", name)


def run(engine, arguments, threads):
    """Everything that one run gives: exit code, printed text, and the checksum of each file."""
    with tempfile.TemporaryDirectory() as folder:
        out = os.path.join(folder, "r")
        start = time.time()
        done = subprocess.run([*engine, *arguments, "--threads", str(threads), "--json", out + ".json", "--html", out + ".html", "--tsv", out, "--vcf", out], capture_output=True)
        seconds = time.time() - start
        found = {"exit code": done.returncode, "printed text": done.stdout, "messages": done.stderr}
        for name in sorted(os.listdir(folder)):
            with open(os.path.join(folder, name), "rb") as file:
                data = file.read()
            if name.endswith(".html"):                      # only the time of the report may be different
                data = re.sub(rb"\d{4}-\d\d-\d\d \d\d:\d\d|\d+ [A-Z][a-z]+ \d{4} at \d\d:\d\d", b"TIME", data)
            found[name] = hashlib.sha256(data).hexdigest()
        return found, seconds


def main():
    arg = built.options(__doc__, ("--quick", {"action": "store_true"}))
    failed = 0
    with tempfile.TemporaryDirectory() as folder:
        with open(small("a.fna"), "rb") as file:
            data = bytearray(gzip.compress(file.read(), mtime=0))
        data[-6] ^= 255                                     # a wrong CRC-32: the error comes at the end of the file
        broken = [os.path.join(folder, name) for name in ("broken_1.fna.gz", "broken_2.fna.gz")]
        for name in broken:
            with open(name, "wb") as file:
                file.write(data)
        reads = ["--reads-a", small("a.fastq.gz"), "--reads-b", small("b.fastq.gz")]
        cases = [("two small genomes with reads", [small("a.fna"), small("b.fna"), *reads], 0),
                 ("three small genomes", [small("a.fna"), small("b.fna"), small("a.fna")], 0),
                 ("two damaged files: always the same message", broken, 2)]
        if not arg.quick:
            cases.append(("the example", ["--example"], 0))
        for name, arguments, code in cases:
            first, times, problem = None, [], ""
            for threads in THREADS:
                found, seconds = run(arg.engine, arguments, threads)
                times.append(f"{threads}: {seconds:.2f} s")
                if found["exit code"] != code:
                    problem = f"exit code {found['exit code']} with {threads} threads: {found['messages'][:300]!r}"
                first = first or found
                different = [key for key in {**first, **found} if first.get(key) != found.get(key)]
                if different and not problem:
                    problem = f"with {threads} threads this is different: {', '.join(different)}"
            failed += bool(problem)
            print(f"{'FAIL' if problem else 'PASS'}  {name}" + (f"   {problem}" if problem else f": {len(first) - 3} files, equal in {len(THREADS)} runs") + f"  [threads: {', '.join(times)}]", flush=True)
    print(f"\n{failed} FAILED" if failed else "\nAll passed.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
