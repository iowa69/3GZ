#!/usr/bin/env python3
"""Runs 3GZ on the example, on two small genomes with reads, and on three genomes of which one is too different
(there 3GZ compares only the proteins). The result must be the same on every computer:
the checksum that 3GZ prints, and every byte of its tables. The right values are in tests/expected.json.

    python3 tests/same_result.py               compare
    python3 tests/same_result.py --write       write new values. Do this only if you can explain the change."""
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import tempfile

import built

HERE = os.path.dirname(os.path.abspath(__file__))
EXPECTED = os.path.join(HERE, "expected.json")
small = lambda name: os.path.join(HERE, "browser", name)
genome = lambda name: os.path.join(HERE, "genomes", name)
CASES = {
    "reads": [small("a.fna"), small("b.fna"), "--reads-a", small("a.fastq.gz"), "--reads-b", small("b.fastq.gz")],
    "example": ["--example"],
    "mixed": [genome("GCF_000011465.1.fna.gz"), genome("GCF_047497115.1.fna.gz"), genome("GCF_000011485.1.fna.gz")],
}


def result(engine, arguments):
    with tempfile.TemporaryDirectory() as folder:
        out = os.path.join(folder, "r")
        run = subprocess.run([*engine, *arguments, "--json", out + ".json", "--tsv", out, "--vcf", out], capture_output=True, text=True, encoding="utf-8")
        if run.returncode:
            sys.exit(f"FAIL  exit code {run.returncode}: {run.stderr[:500]}")
        files = {}
        for name in sorted(os.listdir(folder)):
            with open(os.path.join(folder, name), "rb") as file:
                files[name] = hashlib.sha256(file.read()).hexdigest()
        return {"digest": re.search(r"digest (\w+)", run.stdout)[1], "files": files}


def main():
    arg = built.options(__doc__, ("--write", {"action": "store_true"}))
    found = {name: result(arg.engine, arguments) for name, arguments in CASES.items()}
    if arg.write:
        with open(EXPECTED, "w", encoding="utf-8", newline="\n") as file:
            file.write(json.dumps(found, indent=2) + "\n")
        print("New values are in tests/expected.json.")
        return 0
    with open(EXPECTED, encoding="utf-8") as file:
        expected = json.load(file)
    failed = 0
    for name, now in found.items():
        want = expected[name]
        wrong = [f for f in sorted({*now["files"], *want["files"]}) if now["files"].get(f) != want["files"].get(f)]
        good = now["digest"] == want["digest"] and not wrong
        failed += not good
        print(f"{'PASS' if good else 'FAIL'}  {name}: {now['digest']}" + ("" if now["digest"] == want["digest"] else f", expected {want['digest']}")
              + f", {len(now['files']) - len(wrong)} of {len(want['files'])} files are equal" + (f", not {', '.join(wrong)}" if wrong else "")
              + f"  ({platform.system()} {platform.machine()})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
