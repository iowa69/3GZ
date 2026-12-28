#!/usr/bin/env python3
"""Independent tests of the genome comparison program, written from docs/CONTRACT.md only.

    python3 tests/run_tests.py --quick      slices of 100-300 kb
    python3 tests/run_tests.py --full       whole genomes as well

One line per test: PASS, FAIL or SKIP. Exit code 1 if anything fails.
Useful options: --only TEXT (run the tests whose name contains TEXT), --keep DIR (keep all files),
--engine COMMAND (test this program, default: the newest 3GZ in build/), --jobs N.
"""
import argparse
import bisect
import collections
import concurrent.futures
import gzip
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time

import built
import plant as P

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXAMPLES = os.path.join(ROOT, "examples")
BSUB, BSUB2, NATTO = ("Bsubtilis_168.fna.gz", "Bsubtilis_168_second_assembly.fna.gz",
                      "Bsubtilis_natto_BEST195.fna.gz")
MED4, MED4_TURNED, MIT9313 = ("GCF_000011465.1.fna.gz", "GCF_047497115.1.fna.gz", "GCF_000011485.1.fna.gz")
EXTRA_DIRS = [os.path.join(HERE, "genomes")]

ZONES = {"clear", "repeat", "contig_end", "homopolymer", "cluster", "assembly_gap"}
READ_WORDS = {"supported", "contradicted", "mixed", "unclear", "not tested"}
EFFECTS = {"outside ORFs", "synonymous", "missense", "stop gained", "stop lost", "start codon", "frameshift",
           "in-frame indel", "gene cut or lost", "unknown"}
# What a crash, or a mistake that a sanitizer found, looks like on stderr.
TRACE = re.compile(r"terminate called|Assertion|Segmentation fault|[Cc]ore dumped|\w+Sanitizer|runtime error:|unexpected happened|"
                   r"^\w*(Exception|Traceback)\b", re.M)
JSON_FIELDS = ("mode snps ins del insBases delBases ani afA afB jaccard sharedKmers "
               "alignedA alignedB").split()


class Fail(Exception):
    pass


class Skip(Exception):
    pass


def need(ok, message):
    if not ok:
        raise Fail(message)


# ---------------------------------------------------------------- running the engine

Run = collections.namedtuple("Run", "code err json variants blocks segments out")


class Engine:
    def __init__(self, command, work, timeout):
        self.command, self.work, self.timeout = command, work, timeout
        self.lock, self.futures, self.count = threading.Lock(), {}, 0

    def run(self, files, reads=(), repeat=0, env=None, cwd=None):
        """Run once. The same call again gives the stored result, unless `repeat` is different."""
        key = (tuple(files), tuple(reads), repeat)
        with self.lock:
            mine = key not in self.futures
            if mine:
                self.futures[key] = concurrent.futures.Future()
                self.count += 1
                number = self.count
            future = self.futures[key]
        if mine:
            try:
                future.set_result(self._run(files, reads, env, cwd, number))
            except BaseException as e:
                future.set_exception(e)
        return future.result()

    def _run(self, files, reads, env, cwd, number):
        out = os.path.join(self.work, f"run{number}")
        os.makedirs(out)
        jpath = os.path.join(out, "results.json")
        cmd = self.command + list(files)
        for flag, path in reads:
            cmd += [flag, path]
        cmd += ["--json", jpath, "--tsv", os.path.join(out, "t"), "--vcf", os.path.join(out, "t")]
        try:
            r = subprocess.run(cmd, capture_output=True, timeout=self.timeout, cwd=cwd or out,
                               env={**os.environ, **(env or {})}, stdin=subprocess.DEVNULL)
        except subprocess.TimeoutExpired:
            raise Fail(f"no answer after {self.timeout} s")
        err = r.stderr.decode("utf-8", "replace")
        data, tables = None, [None] * 3
        if r.returncode == 0:
            if os.path.exists(jpath):
                with open(jpath, encoding="utf-8") as f:
                    data = json.load(f)
            for i, (part, cols) in enumerate((("variants", P.VAR_COLS), ("blocks", P.BLOCK_COLS),
                                              ("segments", P.SEG_COLS))):
                path = os.path.join(out, f"t.{part}.tsv")
                if os.path.exists(path):
                    tables[i] = read_table(path, cols)
        return Run(r.returncode, err, data, *tables, out)

    def good(self, files, **kw):
        """Run, and require a normal end with all output files."""
        r = self.run(files, **kw)
        need(r.code == 0, f"exit code {r.code}, expected 0: {first_line(r.err)}")
        need(not TRACE.search(r.err), f"a crash on stderr: {first_line(r.err)}")
        need(r.json is not None, "results.json was not written")
        for name in ("variants", "blocks", "segments"):
            need(getattr(r, name) is not None, f"PREFIX.{name}.tsv was not written")
        return r


def first_line(text):
    return (text.strip().splitlines() or ["(nothing on stderr)"])[0][:160]


NUMBERS = {"a_pos", "b_pos", "length", "a_start", "a_end", "b_start", "b_end", "matches", "mismatches",
           "start", "end"}


def read_table(path, cols):
    name = os.path.basename(path)
    with open(path, encoding="utf-8", newline="") as f:
        lines = [x.rstrip("\r\n").split("\t") for x in f if x.strip("\r\n") and not x.startswith("#")]
    head = lines[0] if lines else []
    need(head[:len(cols)] == cols and len(set(head)) == len(head),
         f"{name}: the header line does not start with the columns of the contract")
    rows = []
    for x in lines[1:]:
        need(len(x) == len(head), f"{name}: a row has {len(x)} columns, the header has {len(head)}")
        row = dict(zip(head, x))     # more columns are allowed, and kept by name
        for c in cols:
            if c in NUMBERS:
                need(re.fullmatch(r"\d+", row[c]), f"{name}: {c} is not a whole number: {row[c]!r}")
                row[c] = int(row[c])
        rows.append(row)
    return rows


def of_pair(rows, pair):
    return [r for r in rows if r["pair"] == pair]


def is_full(x):
    """The contract does not say if 'everything' is written 1 or 100. Both are accepted."""
    return x in (1, 100)


# ---------------------------------------------------------------- checks on one pair

def block_of(blocks, v):
    """The block a change belongs to. An insertion before the first base of a block is allowed too."""
    same = [b for b in blocks if b["a_contig"] == v["a_contig"] and b["b_contig"] == v["b_contig"]
            and b["strand"] == v["strand"]]
    inside = [b for b in same if b["a_start"] <= v["a_pos"] <= b["a_end"]
              and b["b_start"] - 1 <= v["b_pos"] <= b["b_end"] + 1]
    if not inside and v["type"] == "INS":
        inside = [b for b in same if v["a_pos"] == b["a_start"] - 1]
    need(inside, f"{v['type']} at {v['a_contig']}:{v['a_pos']} is not in any block")
    return inside[0]


def edit_text(seq, start, end, rows):
    """Apply rows to seq[start:end] (0-based). Knows nothing about how the rows were found."""
    out, at = [], start
    order = []
    for v in rows:
        if v["type"] == "INS":
            order.append((v["a_pos"], 0, 0, v["alt"], v))
        else:
            order.append((v["a_pos"] - 1, 1, len(v["ref"]), v["alt"] if v["type"] == "SNP" else "", v))
    for cut, _, n, letters, v in sorted(order, key=lambda x: x[:2]):
        where = f"{v['type']} at {v['a_contig']}:{v['a_pos']}"
        need(cut >= at, f"{where} overlaps the change before it")
        need(cut + n <= end, f"{where} goes past the end of its block")
        if n:
            need(seq[cut:cut + n] == v["ref"].upper(), f"{where}: `ref` is not what genome A has there")
        out += [seq[at:cut], letters.upper()]
        at = cut + n
    out.append(seq[at:end])
    return "".join(out)


def check_replay(run, pair, ga, gb, least=0.5):
    """A block + its reported changes must give B, letter by letter."""
    a, b = dict(ga), dict(gb)
    blocks, groups = of_pair(run.blocks, pair), collections.defaultdict(list)
    size = sum(x["a_end"] - x["a_start"] + 1 for x in blocks)
    need(size >= least * sum(map(len, a.values())),
         f"only {size:,} bases are in blocks, so this test would prove nothing")
    rows = of_pair(run.variants, pair)
    by_contig = collections.defaultdict(list)
    for bl in blocks:
        by_contig[bl["a_contig"]].append(bl)
    for v in rows:
        need(v["type"] in ("SNP", "INS", "DEL"), f"unknown type {v['type']!r}")
        groups[id(block_of(by_contig[v["a_contig"]], v))].append(v)
    for bl in blocks:
        need(bl["a_contig"] in a and bl["b_contig"] in b, f"block {bl['block']}: unknown contig name")
        need(bl["strand"] in ("+", "-"), f"block {bl['block']}: strand is {bl['strand']!r}")
        mine = groups[id(bl)]
        got = edit_text(a[bl["a_contig"]], bl["a_start"] - 1, bl["a_end"], mine)
        want = b[bl["b_contig"]][bl["b_start"] - 1:bl["b_end"]]
        if bl["strand"] == "-":
            want = P.revcomp(want)
        if got != want:
            at = next((i for i, (x, y) in enumerate(zip(got, want)) if x != y), min(len(got), len(want)))
            raise Fail(f"block {bl['block']} ({bl['a_contig']}:{bl['a_start']}-{bl['a_end']} {bl['strand']}): "
                       f"A + changes is not B, first difference after {at:,} bases")
        snps = sum(v["type"] == "SNP" for v in mine)
        lost = sum(len(v["ref"]) for v in mine if v["type"] == "DEL")
        need(bl["mismatches"] == snps, f"block {bl['block']}: mismatches={bl['mismatches']} but {snps} SNP rows")
        need(bl["matches"] == bl["a_end"] - bl["a_start"] + 1 - snps - lost,
             f"block {bl['block']}: `matches` does not fit the block length and its changes")
    return f"{len(blocks)} blocks, {len(rows)} changes, {size:,} bases rebuilt"


def check_accounting(run, pair, ga, gb):
    """Blocks + segments = every base of both genomes, exactly once."""
    blocks, segments = of_pair(run.blocks, pair), of_pair(run.segments, pair)
    for s in segments:
        need(s["genome"] in tuple(pair), f"segment of genome {s['genome']!r} in pair {pair}")
        need(s["length"] == s["end"] - s["start"] + 1, f"segment {s['contig']}:{s['start']}: wrong length")
    for letter, side, genome in ((pair[0], "a", ga), (pair[1], "b", gb)):
        spans = collections.defaultdict(list)
        for bl in blocks:
            spans[bl[side + "_contig"]].append((bl[side + "_start"], bl[side + "_end"], "block"))
        for s in segments:
            if s["genome"] == letter:
                spans[s["contig"]].append((s["start"], s["end"], "segment"))
        extra = set(spans) - {n for n, _ in genome}
        need(not extra, f"genome {letter}: contig {sorted(extra)[:1]} is not in the file")
        for name, seq in genome:
            at, before = 0, "start"
            for s, e, what in sorted(spans[name]):
                need(s <= e, f"genome {letter} {name}: {what} {s}-{e} is empty or reversed")
                need(s > at, f"genome {letter} {name}: base {s} is in two places ({before} and {what})")
                need(s == at + 1, f"genome {letter} {name}: bases {at + 1}-{s - 1} are not reported")
                at, before = e, what
            need(at == len(seq), f"genome {letter} {name}: ends at {at:,}, the contig has {len(seq):,}")
    return f"{len(blocks)} blocks + {len(segments)} segments"


def check_rows(run, pair, ga, gb):
    """Each row on its own: letters, positions, left-alignment, zone names."""
    a, b = dict(ga), dict(gb)
    rows = of_pair(run.variants, pair)
    taken = collections.defaultdict(set)
    for v in rows:
        n = 1 if v["type"] == "INS" else len(v["ref"])
        taken[v["a_contig"]].update((p, id(v)) for p in (v["a_pos"], v["a_pos"] + n - 1))
    places = {c: sorted(s) for c, s in taken.items()}
    edges = collections.defaultdict(list)
    for bl in of_pair(run.blocks, pair):
        edges[bl["a_contig"]] += [bl["a_start"], bl["a_end"]]

    def blocked(v, lo, hi):
        """Another change, or the edge of a block, can stop the shift of an indel."""
        lst = places[v["a_contig"]]
        i = bisect.bisect_left(lst, (lo - 1, 0))
        while i < len(lst) and lst[i][0] <= hi + 1:
            if lst[i][1] != id(v):
                return True
            i += 1
        return any(lo - 1 <= x <= hi + 1 for x in edges[v["a_contig"]])

    for v in rows:
        where = f"{v['type']} at {v['a_contig']}:{v['a_pos']}"
        need(v["a_contig"] in a and v["b_contig"] in b, f"{where}: unknown contig name")
        seq, other = a[v["a_contig"]], b[v["b_contig"]]
        zones = set(v["zone"].split(","))
        need(zones <= ZONES and (len(zones) == 1 or "clear" not in zones), f"{where}: zone {v['zone']!r}")
        need(v.get("effect", "missense") in EFFECTS, f"{where}: effect {v.get('effect')!r} is not in the contract")
        bases, effect = 0 if v["type"] == "SNP" else v["length"], v.get("effect")
        need(not (effect == "frameshift" and bases % 3 == 0) and not (effect == "in-frame indel" and (not bases or bases % 3))
             and not (effect in ("synonymous", "missense") and bases), f"{where}: length {v['length']} cannot be {effect!r}")
        for col in ("reads_a", "reads_b"):
            need(v.get(col, "not tested") == "not tested", f"{where}: {col} is {v.get(col)!r}, but no reads were given")
        if v["type"] == "SNP":
            need(len(v["ref"]) == len(v["alt"]) == 1 and v["ref"] != v["alt"], f"{where}: ref/alt not two letters")
            need(1 <= v["a_pos"] <= len(seq) and seq[v["a_pos"] - 1] == v["ref"], f"{where}: ref is not in A")
            need(1 <= v["b_pos"] <= len(other), f"{where}: b_pos is outside the contig")
            base = other[v["b_pos"] - 1]
            need((base if v["strand"] == "+" else P.revcomp(base)) == v["alt"],
                 f"{where}: B has {base} at b_pos {v['b_pos']} (strand {v['strand']}), alt says {v['alt']}")
            continue
        letters, empty = (v["alt"], v["ref"]) if v["type"] == "INS" else (v["ref"], v["alt"])
        need(empty == "-" and re.fullmatch("[A-Z]+", letters), f"{where}: wrong ref/alt")
        need(v["length"] == len(letters), f"{where}: length {v['length']} but {len(letters)} letters")
        cut = v["a_pos"] if v["type"] == "INS" else v["a_pos"] - 1
        lo, _, hi = P.shift_range(seq, cut, *((0, letters) if v["type"] == "INS" else (len(letters), "")))
        step = 0 if v["type"] == "INS" else 1
        lo, hi = lo + step, hi + step
        need(v["a_pos"] == lo or blocked(v, lo, v["a_pos"]), f"{where}: not left-aligned, it can start at {lo}")
        need(re.fullmatch(r"\d+", v["a_pos_last"]), f"{where}: a_pos_last is {v['a_pos_last']!r}")
        end = hi if v["type"] == "INS" else hi + len(letters) - 1
        need(int(v["a_pos_last"]) == hi or blocked(v, v["a_pos"], end),
             f"{where}: a_pos_last is {v['a_pos_last']}, expected {hi}")
    return f"{len(rows)} rows"


def check_json(run, pair):
    """The numbers in results.json must be the numbers one can count in the tables."""
    p = run.json["pairs"][pair]
    missing = [k for k in JSON_FIELDS if k not in p]
    need(not missing, f"results.json has no {', '.join(missing)} for {pair}")
    rows = of_pair(run.variants, pair)
    count = {t: sum(v["type"] == t for v in rows) for t in ("SNP", "INS", "DEL")}
    bases = {t: sum(v["length"] for v in rows if v["type"] == t) for t in ("INS", "DEL")}
    for key, want in (("snps", count["SNP"]), ("ins", count["INS"]), ("del", count["DEL"]),
                      ("insBases", bases["INS"]), ("delBases", bases["DEL"])):
        need(p[key] == want, f"{pair}.{key} is {p[key]}, the table has {want}")
    blocks = of_pair(run.blocks, pair)
    pure = sum(b["matches"] + b["mismatches"] for b in blocks)
    for key, side in (("alignedA", "a"), ("alignedB", "b")):
        span = sum(b[side + "_end"] - b[side + "_start"] + 1 for b in blocks)
        need(p[key] in (span, pure), f"{pair}.{key} is {p[key]}, the blocks give {span} (or {pure} without indels)")
    return f"{count['SNP']} SNPs, {count['INS']} insertions, {count['DEL']} deletions"


def read_vcf(path):
    """The records of a VCF file, after a check of its header."""
    with open(path, encoding="utf-8", newline="") as f:
        lines = f.read().split("\n")
    need(lines[0] == "##fileformat=VCFv4.3" and lines[-1] == "", "the VCF file has no correct first line or no last line end")
    head = [x for x in lines if x.startswith("#")]
    need(lines[:len(head)] == head and head[-1] == "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", "the VCF header is not correct")
    lengths = {m[1]: int(m[2]) for m in (re.match(r"##contig=<ID=([^,>]+),length=(\d+)", x) for x in head) if m}
    known = {kind: {m[1] for m in (re.match(rf"##{kind}=<ID=([^,>]+)", x) for x in head) if m} for kind in ("FILTER", "INFO")}
    records = []
    for x in lines[len(head):-1]:
        columns = x.split("\t")
        need(len(columns) == 8, f"a VCF line has {len(columns)} columns, expected 8")
        contig, pos, _, ref, alt, _, filters, info = columns
        where = f"VCF {contig}:{pos}"
        need(contig in lengths, f"{where}: this contig is not in the header")
        need(re.fullmatch("[ACGTN]+", ref) and re.fullmatch("[ACGTN]+", alt) and ref != alt, f"{where}: REF {ref[:20]!r}, ALT {alt[:20]!r}")
        need(1 <= int(pos) <= int(pos) + len(ref) - 1 <= lengths[contig], f"{where}: outside the contig")
        need(filters == "PASS" or set(filters.split(";")) <= known["FILTER"], f"{where}: FILTER {filters!r} is not in the header")
        need({part.split("=")[0] for part in info.split(";")} <= known["INFO"], f"{where}: INFO {info!r} is not in the header")
        records.append((contig, int(pos), ref, alt, dict(part.split("=", 1) for part in info.split(";"))))
    return records, lengths


def check_vcf(run, pair, ga, gb):
    """The VCF file alone, applied to genome A, must give B in every block. This does not use the table of variants."""
    a, b = dict(ga), dict(gb)
    records, lengths = read_vcf(os.path.join(run.out, f"t.{pair}.vcf"))
    need(lengths == {name: len(seq) for name, seq in ga}, "the contigs in the VCF header are not the contigs of A")
    order = [name for name, _ in ga]
    places = [(order.index(r[0]), r[1]) for r in records]
    need(places == sorted(places), "the VCF records are not sorted by contig and position")
    edits = collections.defaultdict(list)
    for contig, pos, ref, alt, info in records:
        need(a[contig][pos - 1:pos - 1 + len(ref)] == ref, f"VCF {contig}:{pos}: REF is not what genome A has there")
        start, end = pos - 1, pos - 1 + len(ref)
        if info["TYPE"] != "SNP":                           # one base next to the change is only there because VCF wants it
            first = ref[0] == alt[0] and not (pos == 1 and ref[-1] == alt[-1])
            need(first or ref[-1] == alt[-1], f"VCF {contig}:{pos}: REF and ALT share no base")
            start, end, alt = (start + 1, end, alt[1:]) if first else (start, end - 1, alt[:-1])
        edits[contig].append((start, end, alt))
    used = 0
    for bl in of_pair(run.blocks, pair):
        seq, out, at, stop = a[bl["a_contig"]], [], bl["a_start"] - 1, bl["a_end"]
        for start, end, alt in edits[bl["a_contig"]]:
            if start < at or end > stop or (start == end and start in (bl["a_start"] - 1, stop)):
                continue                                    # it belongs to another block: a block begins and ends with equal bases
            out += [seq[at:start], alt]
            at, used = end, used + 1
        out.append(seq[at:stop])
        want = b[bl["b_contig"]][bl["b_start"] - 1:bl["b_end"]]
        need("".join(out) == (want if bl["strand"] == "+" else P.revcomp(want)), f"block {bl['block']}: A + VCF is not B")
    need(used == len(records), f"{len(records) - used} VCF records are in no block")
    return f"{len(records)} records"


SUMMARY_COLUMNS = ["scope", "name", "value", "unit", "explanation"]


def check_summary(run, pair):
    """summary.tsv repeats the numbers of results.json, and its five groups of bases add up to the genome."""
    with open(os.path.join(run.out, "t.summary.tsv"), encoding="utf-8", newline="") as f:
        rows = [x.split("\t") for x in f.read().split("\n")]
    need(rows[0] == SUMMARY_COLUMNS and rows.pop() == [""], "summary.tsv: wrong header, or no last line end")
    need(all(len(r) == 5 and all(r) for r in rows), "summary.tsv: a row has an empty cell, or not 5 columns")
    table = {(r[0], r[1]): r[2] for r in rows[1:]}
    need(len(table) == len(rows) - 1, "summary.tsv: a name is used twice")
    p, scope, same = run.json["pairs"][pair], f"pair {pair}", 0
    need(table["all", "checksum"] == run.json["digest"], "summary.tsv has another checksum")
    for name, key, scale in (("snps", "snps", 1), ("insertions", "ins", 1), ("deletions", "del", 1), ("inserted_bases", "insBases", 1), ("deleted_bases", "delBases", 1),
                             ("ani", "ani", 1), ("shared_kmers", "sharedKmers", 1), ("jaccard", "jaccard", 1), ("blocks", "blocks", 1),
                             (f"aligned_part_{pair[0]}", "afA", 100), (f"aligned_part_{pair[1]}", "afB", 100), ("aai", "aai", 1)):
        text, want = table.get((scope, name), "-"), p[key]
        need((text == "-") == (want is None) and (want is None or abs(float(text) - want * scale) < 1e-9), f"summary.tsv: {name} is {text}, results.json has {want}")
        same += 1
    for i, g in enumerate(run.json["genomes"]):
        letter = "ABC"[i]
        if letter in pair:
            parts = [int(table[scope, f"bases_{kind}_{letter}"]) for kind in ("same", "different", "unknown", "in_indels", "unaligned")]
            need(sum(parts) == int(table[f"genome {letter}", "length"]), f"summary.tsv: the five groups of genome {letter} give {sum(parts)} bases")
    return f"{same} numbers are equal, {len(table)} numbers in the file"


# ---------------------------------------------------------------- the data

class Data:
    """Makes the input files. Everything is made before the tests start."""

    def __init__(self, work, full):
        self.work, self.full = work, full
        self.cache = {}

    def path(self, name):
        return os.path.join(self.work, name)

    def find(self, name):
        for d in [EXAMPLES] + EXTRA_DIRS:
            if os.path.exists(os.path.join(d, name)):
                return os.path.join(d, name)
        raise Skip(f"{name} is not on this computer (download it from NCBI and put it in tests/genomes)")

    def genome(self, name):
        if name not in self.cache:
            self.cache[name] = P.read_fasta(self.find(name))
        return self.cache[name]

    def fasta(self, name, contigs, **kw):
        P.write_fasta(self.path(name), contigs, **kw)
        return self.path(name), contigs

    def raw(self, name, data):
        with open(self.path(name), "wb") as f:
            f.write(data)
        return self.path(name)

    def planted(self, label, source, start, length, parts, seed):
        whole = self.genome(source)
        contigs = [("chromosome", whole[0][1])] if length is None else P.cut_slice(whole, start, length, parts)
        t = P.plant(contigs, seed)
        prefix = self.path(label)
        P.save(t, prefix)
        problems = P.verify(prefix)
        if problems:
            raise RuntimeError(f"the generator is wrong, do not trust this run: {problems[0]}")
        t["files"] = [prefix + ".A.fna", prefix + ".B.fna"]
        return t


def turned(contigs, share=0.37):
    """The same circles, cut at another place."""
    return [(n, s[int(len(s) * share):] + s[:int(len(s) * share)]) for n, s in contigs]


def flipped(contigs):
    return [(n, P.revcomp(s)) for n, s in contigs]


def renamed(contigs):
    return [(f"other_{i}", s) for i, (n, s) in enumerate(contigs)]


def shuffled(contigs):
    out = list(contigs)
    random.Random(5).shuffle(out)
    return out if out != list(contigs) else out[::-1]


# ---------------------------------------------------------------- the tests

class Tests:
    def __init__(self, engine, data, full):
        self.e, self.d, self.full = engine, data, full
        self.list = []

    def add(self, name, fn, *args):
        self.list.append((name, fn, args))

    # ---- the same genome
    def same(self, files, ga, gb, strands=None, plain=False):
        run = self.e.good(files)
        p = run.json["pairs"]["AB"]
        rows = of_pair(run.variants, "AB")
        need(not rows, f"{len(rows)} differences invented, first: "
                       + (" ".join(str(rows[0][k]) for k in ("type", "a_contig", "a_pos", "ref", "alt")) if rows else ""))
        for k in ("snps", "ins", "del", "insBases", "delBases"):
            need(p[k] == 0, f"{k} is {p[k]}, expected 0")
        need(p["mode"] == "letters", f"mode is {p['mode']!r}, expected 'letters'")
        need(is_full(p["ani"]), f"ani is {p['ani']}, expected 100%")
        total = sum(len(s) for _, s in ga)
        for k in ("alignedA", "alignedB"):
            need(p[k] == total, f"{k} is {p[k]:,}, expected {total:,}")
        for k in ("afA", "afB"):
            need(is_full(p[k]), f"{k} is {p[k]}, expected 100%")
        need(not of_pair(run.segments, "AB"), "some bases are not aligned")
        check_accounting(run, "AB", ga, gb)
        check_replay(run, "AB", ga, gb)
        if plain:
            need(is_full(p["jaccard"]), f"jaccard is {p['jaccard']}, expected 1")
        if strands:
            seen = {b["strand"] for b in run.blocks}
            need(seen == strands, f"strands are {sorted(seen)}, expected {sorted(strands)}")
        return f"0 differences, {total:,} bases aligned in {len(run.blocks)} blocks"

    # ---- planted changes
    def planted_clear(self, t):
        run = self.e.good(t["files"])
        rows = of_pair(run.variants, "AB")
        key = lambda v: (v["type"], v["a_contig"], v["a_pos"], v["ref"], v["alt"], v["strand"])
        truth = {key(v): v for v in t["variants"]}
        found = {key(v) for v in rows}
        clear = [k for k, v in truth.items() if v["zone"] == "clear"]
        missed = [k for k in clear if k not in found]
        # A wrong row counts if the engine calls it clear, OR if the generator knows the place is clear.
        wrong = [v for v in rows if key(v) not in truth]
        easy = self.easy_places(t, wrong)
        false = [v for v in wrong if v["zone"] == "clear" or id(v) in easy]
        text = (f"clear zone: {len(clear) - len(missed)} of {len(clear)} found, {len(false)} invented")
        if missed or false:
            k = missed[0] if missed else key(false[0])
            raise Fail(f"{text}; first {'missed' if missed else 'invented'}: "
                       f"{k[0]} {k[1]}:{k[2]} {k[3][:12]}>{k[4][:12]} strand {k[5]}")
        agree = sum(v["zone"] == "clear" for v in rows if key(v) in truth and truth[key(v)]["zone"] == "clear")
        return f"{text}; the engine also calls {agree} of them clear"

    def easy_places(self, t, rows):
        """Rows at a place with no repeat, no contig end, and no planted change near by."""
        if not rows:
            return set()
        names = {n: i for i, (n, _) in enumerate(t["a"])}
        near = collections.defaultdict(list)
        for v in t["variants"]:
            near[v["a_contig"]] += [(v["a_pos"] - P.BREAK_ZONE, v["a_pos"] + len(v["ref"]) + P.BREAK_ZONE)]
        for b in t["blocks"]:
            for x in (b["a_start"], b["a_end"]):
                near[b["a_contig"]].append((x - P.END_ZONE, x + P.END_ZONE))
        sites = {id(v): (names[v["a_contig"]], v["a_pos"]) for v in rows if v["a_contig"] in names
                 and not any(s <= v["a_pos"] <= e for s, e in near[v["a_contig"]])}
        rep = P.repeated_sites(t["a"], set(sites.values()))
        return {i for i, s in sites.items() if s not in rep}

    def planted_hard(self, t):
        run = self.e.good(t["files"])
        rows, segments = of_pair(run.variants, "AB"), of_pair(run.segments, "AB")
        a = dict(t["a"])
        key = lambda v: (v["type"], v["a_contig"], v["a_pos"], v["ref"], v["alt"], v["strand"])
        found = {key(v) for v in rows}
        score, silent, other = collections.defaultdict(lambda: [0, 0]), [], 0

        def inside(list_, contig, lo, hi):
            return [v for v in list_ if v["a_contig"] == contig and v["a_pos"] >= lo
                    and v["a_pos"] + (len(v["ref"]) if v["type"] != "INS" else 0) <= hi]

        def in_segment(v):
            for s in segments:
                if s["genome"] == "A" and s["contig"] == v["a_contig"] and s["start"] - 1 <= v["a_pos"] <= s["end"] + 1:
                    return True
                if v["type"] == "INS" and s["genome"] == "B" and s["contig"] == v["b_contig"] \
                        and s["start"] <= v["b_pos"] + v["length"] - 1 and v["b_pos"] <= s["end"]:
                    return True
            return False

        for v in t["variants"]:
            if v["zone"] == "clear" or v["length"] >= 500:
                continue
            ok = key(v) in found
            if not ok:
                lo, hi = max(1, v["a_pos"] - 60), min(len(a[v["a_contig"]]), v["a_pos"] + v["length"] + 60)
                try:   # the same result written in another way is not a miss
                    ok = edit_text(a[v["a_contig"]], lo - 1, hi, inside(t["variants"], v["a_contig"], lo, hi)) == \
                         edit_text(a[v["a_contig"]], lo - 1, hi, inside(rows, v["a_contig"], lo, hi))
                except Fail:
                    ok = False
                other += ok
            for z in v["zone"].split(","):
                score[z][0] += ok
                score[z][1] += 1
            flagged = any(r["zone"] != "clear" and abs(r["a_pos"] - v["a_pos"]) <= 50
                          for r in rows if r["a_contig"] == v["a_contig"])
            if not ok and not flagged and not in_segment(v):
                silent.append(v)
        text = "recall " + ", ".join(f"{z} {x}/{n}" for z, (x, n) in sorted(score.items()))
        if other:
            text += f" ({other} written in another, equal way)"
        need(not silent, f"{len(silent)} silent misses; {text}; first: " + (
            f"{silent[0]['type']} {silent[0]['a_contig']}:{silent[0]['a_pos']} ({silent[0]['zone']})" if silent else ""))
        return text

    def planted_flags(self, t):
        """The contract gives zone names but no limits. So only cases that nobody can doubt are used
        (an exact repeat of 1500 bases, 5 bases from an end, a run of 5 or more, SNPs side by side),
        and each zone name must be used at least once."""
        run = self.e.good(t["files"])
        key = lambda v: (v["type"], v["a_contig"], v["a_pos"], v["ref"], v["alt"], v["strand"])
        said = {key(v): v["zone"].split(",") for v in of_pair(run.variants, "AB")}
        text, never = [], []
        for zone in ("repeat", "contig_end", "homopolymer", "cluster"):
            there = [key(v) for v in t["variants"] if zone in v["zone"].split(",") and key(v) in said]
            yes = sum(zone in said[k] for k in there)
            text.append(f"{zone} {yes}/{len(there)}")
            if there and not yes:
                never.append(zone)
        need(not never, f"zone {', '.join(never)} is never used where it is certain; {', '.join(text)}")
        return "the engine gives the zone name: " + ", ".join(text)

    def planted_large(self, t):
        run = self.e.good(t["files"])
        rows, blocks, segments = (of_pair(x, "AB") for x in (run.variants, run.blocks, run.segments))
        done = []
        for ev in t["events"]:
            where = f"{ev['event']} at {ev['a_contig']}:{ev['a_start']}"
            if ev["event"].startswith("big"):
                v = next(v for v in t["variants"] if v["a_contig"] == ev["a_contig"] and v["a_pos"] == ev["a_start"]
                         and v["length"] >= 500)
                if any(all(r[k] == v[k] for k in ("type", "a_contig", "a_pos", "ref", "alt")) for r in rows):
                    done.append("row")
                    continue
                side, genome = ("a", "A") if v["type"] == "DEL" else ("b", "B")
                s, e = ev[side + "_start"], ev[side + "_end"]
                cover = sum(max(0, min(e, x["end"]) - max(s, x["start"]) + 1) for x in segments
                            if x["genome"] == genome and x["contig"] == ev[side + "_contig"])
                need(cover >= 0.95 * v["length"], f"{where}: {v['length']} bases, but no row and only {cover} in segments")
                done.append("segment")
            else:
                size = ev["a_end"] - ev["a_start"] + 1
                cover = sum(max(0, min(ev["a_end"], b["a_end"]) - max(ev["a_start"], b["a_start"]) + 1) for b in blocks
                            if b["a_contig"] == ev["a_contig"] and b["strand"] == ev["strand"]
                            and b["b_contig"] == ev["b_contig"]
                            and b["b_start"] >= ev["b_start"] - 50 and b["b_end"] <= ev["b_end"] + 50)
                need(cover >= 0.95 * size, f"{where}: only {cover} of {size} bases are in a block at the right "
                                           f"place of B on strand {ev['strand']}")
                done.append("block")
        return ", ".join(f"{e['event']}: {d}" for e, d in zip(t["events"], done))

    def on_pair(self, check, files, ga, gb):
        return check(self.e.good(files), "AB", ga, gb)

    def json_pair(self, files):
        return check_json(self.e.good(files), "AB")

    def summary_pair(self, files):
        return check_summary(self.e.good(files), "AB")

    # ---- A-B and B-A
    def symmetry(self, files):
        x = self.e.good(files).json["pairs"]["AB"]
        y = self.e.good(files[::-1]).json["pairs"]["AB"]
        need(x["snps"] is not None, "snps is null, nothing to compare")
        need(x["snps"] + x["ins"] + x["del"] > 0, "no differences found, this test would prove nothing")
        for k, j in (("snps", "snps"), ("ins", "del"), ("del", "ins"), ("insBases", "delBases"), ("delBases", "insBases")):
            need(x[k] == y[j], f"A-B has {k}={x[k]}, but B-A has {j}={y[j]}")
        return f"{x['snps']} SNPs both ways, {x['ins']} insertions and {x['del']} deletions change places"

    # ---- three genomes
    def three(self, files):
        run = self.e.good(files)
        need(set(run.json["pairs"]) == {"AB", "AC", "BC"}, f"pairs are {sorted(run.json['pairs'])}")
        for pair, i, j in (("AB", 0, 1), ("AC", 0, 2), ("BC", 1, 2)):
            two = self.e.good([files[i], files[j]])
            for k in JSON_FIELDS:
                x, y = run.json["pairs"][pair].get(k), two.json["pairs"]["AB"].get(k)
                need(x == y, f"{pair}.{k} is {x} with three genomes and {y} with two")
            for name in ("variants", "blocks", "segments"):
                one = [strip(r, pair) for r in of_pair(getattr(run, name), pair)]
                other = [strip(r, "AB") for r in of_pair(getattr(two, name), "AB")]
                need(sorted(one) == sorted(other), f"{pair}: the {name} table is not the same with two genomes")
        return ", ".join(f"{k} {run.json['pairs'][k]['snps']} SNPs" for k in ("AB", "AC", "BC"))

    # ---- digest
    def digest(self, files, changed):
        one = self.e.good(files)
        need(re.fullmatch("[0-9a-f]{64}", str(one.json.get("digest")), re.I), f"digest is {one.json.get('digest')!r}")
        # another folder, another time zone, another language
        two = self.e.good(files, repeat=1, cwd=self.d.work, env={"TZ": "Pacific/Auckland", "LC_ALL": "de_DE.UTF-8", "LANG": "de_DE.UTF-8"})
        need(one.json["digest"] == two.json["digest"], "a second run gives another digest")
        for name in ("variants", "blocks", "segments"):
            need(getattr(one, name) == getattr(two, name), f"a second run gives another {name} table")
        copies = []
        for i, f in enumerate(files):
            copies.append(self.d.path(f"renamed file {i}.fasta"))
            shutil.copyfile(f, copies[-1])
        need(self.e.good(copies).json["digest"] == one.json["digest"], "other file names give another digest")
        need(self.e.good(changed).json["digest"] != one.json["digest"], "one changed base gives the SAME digest")
        return one.json["digest"][:12]

    def proteins(self, files):
        run = self.e.good(files)
        p = run.json["pairs"]["AB"]
        need(p["mode"] == "proteins", f"mode is {p['mode']!r}, expected 'proteins'")
        need("snps" in p and p["snps"] is None, f"snps is {p.get('snps')!r}, expected null")
        need(not read_vcf(os.path.join(run.out, "t.AB.vcf"))[0], "the VCF file has records, but these genomes are too different")
        check_summary(run, "AB")
        check_accounting(run, "AB", *(P.read_fasta(f) for f in files))
        return f"mode proteins, snps null, all bases counted ({len(of_pair(run.variants, 'AB'))} rows in the variants table)"

    # ---- reads
    def reads_accepted(self, files, reads):
        self.e.good(files, reads=reads)
        return "two gzip FASTQ files for each genome, exit code 0"

    def warned(self, run):
        return {w["code"] for w in run.json["warnings"]}

    def reads_table(self, run, r, given):
        """The counts in results.json must be the counts in the table, for each genome with reads."""
        rows = of_pair(run.variants, "AB")
        for side, letter, i in (("reads_a", "A", 0), ("reads_b", "B", 1)):
            need(all(side in v for v in rows) and rows, f"no column {side} in the variants table")
            words = collections.Counter(v[side] for v in rows)
            need(set(words) <= READ_WORDS, f"{side} has unknown words: {sorted(set(words) - READ_WORDS)}")
            summary = run.json["pairs"]["AB"].get("reads") or {}
            if side not in given:
                need(set(words) == {"not tested"}, f"{side} is {dict(words)}, but genome {letter} has no reads")
                need(summary.get(letter) is None, f"pairs.AB.reads.{letter} exists, but genome {letter} has no reads")
                continue
            need("not tested" not in words, f"{side}: {words['not tested']} rows are 'not tested', but reads were given")
            for w in ("supported", "contradicted", "mixed", "unclear"):
                need(summary[letter][w] == words[w], f"pairs.AB.reads.{letter}.{w} is {summary[letter][w]}, "
                                                     f"the table has {words[w]}")
            info, (n, bases) = run.json["genomes"][i]["reads"], r["size"][side]
            need((info["reads"], info["bases"]) == (n, bases), f"genome {letter}: {info['reads']} reads and "
                 f"{info['bases']} bases counted, the files have {n} and {bases}")
            need(0 < info["seen"] <= 1 and info["kmerDepth"] > 0 and "qv" in info, f"genome {letter}: strange {info}")

    def reads_support(self, r):
        """Assembly A has planted errors. Its reads come from the true genome, so they must not agree."""
        run = self.e.good(r["files"], reads=r["right"])
        self.reads_table(run, r, {"reads_a", "reads_b"})
        key = lambda v: (v["type"], v["a_pos"], v["ref"], v["alt"])
        rows = {key(v): v for v in of_pair(run.variants, "AB")}
        for kind in ("errors", "differences"):
            lost = [k for k in r[kind] if k not in rows]
            need(not lost, f"{len(lost)} planted {kind} are not in the table, first: {lost[:1]}")
        said = {kind: collections.Counter(rows[k]["reads_a"] for k in r[kind]) for kind in ("errors", "differences")}
        text = (f"{len(r['errors'])} assembly errors in A: {words(said['errors'])}; "
                f"{len(r['differences'])} true differences: {words(said['differences'])}")
        bad = [k for k in r["errors"] if rows[k]["reads_a"] == "supported"]
        need(not bad, f"{text}; an error is supported: {bad[:1]}")
        need(said["errors"]["contradicted"] > 0, f"{text}; no error is contradicted")
        bad = [k for k in r["differences"] if rows[k]["reads_a"] != "supported"]
        need(not bad, f"{text}; a true difference is not supported: {bad[:1]}")
        bad = [k for k in rows if rows[k]["reads_b"] != "supported"]
        need(not bad, f"{text}; B is correct, but its reads do not support it at {bad[:1]} ({len(bad)} places)")
        wrong = self.warned(run) & {"low_depth", "reads_do_not_fit", "swapped_reads"}
        need(not wrong, f"{text}; false warning {sorted(wrong)}")
        return text

    def reads_repeat(self, files, reads, pos):
        """The assembler wrote the letter of the other copy. The reads show both letters, so nobody can be sure."""
        run = self.e.good(files, reads=reads)
        rows = of_pair(run.variants, "AB")
        need([(v["type"], v["a_pos"]) for v in rows] == [("SNP", pos)], f"expected one SNP at {pos}, got {len(rows)} rows")
        need(rows[0]["reads_a"] != "supported", "the wrong letter of A is 'supported', but it comes from the other copy")
        return f"reads_a says {rows[0]['reads_a']!r}, zone {rows[0]['zone']!r}"

    def reads_one_side(self, r):
        run = self.e.good(r["files"], reads=[x for x in r["right"] if x[0] == "--reads-a"])
        self.reads_table(run, r, {"reads_a"})
        return "reads_b is 'not tested', and there is no count for B"

    def reads_warning(self, files, reads, code):
        codes = self.warned(run := self.e.good(files, reads=reads))
        need(code in codes, f"no warning {code!r}, only {sorted(codes)}")
        need(re.search("^WARNING ", run.err, re.M), "no line 'WARNING ' on stderr")
        return f"warnings: {', '.join(sorted(codes))}"

    # ---- files
    def refused(self, orders, names, reads=()):
        for files in orders:
            r = self.e.run(files, reads=reads)
            need(not TRACE.search(r.err), f"a crash on stderr: {first_line(r.err)}")
            need(r.code == 2, f"exit code {r.code}, expected 2 ({first_line(r.err)})")
            errors = [x for x in r.err.splitlines() if x.startswith("ERROR ")]
            need(len(errors) == 1, f"{len(errors)} lines start with 'ERROR ', expected 1")
            need(len(errors[0]) > 20, "the ERROR line says nothing")
            for n in names:
                need(n in errors[0], f"the ERROR line does not name {n}: {errors[0][:120]}")
        return errors[0][:110]

    def accepted(self, files, ga, gb, warning=False):
        run = self.e.good(files)
        p = run.json["pairs"]["AB"]
        need(p["snps"] == p["ins"] == p["del"] == 0, f"snps={p['snps']} ins={p['ins']} del={p['del']}, expected 0")
        total = sum(len(s) for _, s in ga)
        need(p["alignedA"] == p["alignedB"] == total, f"{p['alignedA']:,} / {p['alignedB']:,} bases aligned, expected {total:,}")
        if warning:
            codes = run.json.get("warnings")
            need(isinstance(codes, list) and codes, "no warning in results.json")
            need(all(isinstance(w, dict) and w.get("code") and w.get("text") for w in codes), "a warning has no code or text")
            need(re.search("^WARNING ", run.err, re.M), "no line 'WARNING ' on stderr")
            return "warning: " + str(codes[0]["text"])[:90]
        # The contract does not say if a contig name is the first word or the whole header line.
        short = [[{k: v.split()[0] if k.endswith("contig") else v for k, v in r.items()} for r in table]
                 for table in (run.blocks, run.segments)]
        check_accounting(run._replace(blocks=short[0], segments=short[1]), "AB", ga, gb)
        return f"0 differences, {total:,} bases aligned"


def words(counter):
    return ", ".join(f"{n} {w}" for w, n in counter.most_common())


def strip(row, pair):
    """A row without the pair name and block number, so that AC can be compared with a two-genome run."""
    row = {k: v for k, v in row.items() if k not in ("pair", "block")}
    if "genome" in row:
        row["genome"] = pair.index(row["genome"]) if row["genome"] in pair else row["genome"]
    return tuple(str(x) for x in row.values())


# ---------------------------------------------------------------- the list of tests

def build(engine, data, full):
    t = Tests(engine, data, full)
    d = data
    bsub = d.genome(BSUB)

    # the same genome, dressed in other clothes
    base = P.cut_slice(bsub, 1000001, 200000, 4)
    f0, _ = d.fasta("base.fna", base)
    lower = [(n, s.lower()) for n, s in base]
    everything = renamed(shuffled(flipped(turned(base))))
    t.add("self: the same file", t.same, [f0, f0], base, base, {"+"}, True)
    for label, contigs, strands, kw in (
            ("cut at another place (rotated)", turned(base), {"+"}, {}),
            ("reverse-complemented", flipped(base), {"-"}, {}),
            ("lowercase", lower, {"+"}, {}),
            ("other line length", base, {"+"}, {"width": 61}),
            ("one long line", base, {"+"}, {"width": 10 ** 9}),
            ("contigs renamed", renamed(base), {"+"}, {}),
            ("contigs shuffled", shuffled(base), {"+"}, {}),
            ("all of this together", [(n, s.lower()) for n, s in everything], {"-"}, {"width": 83})):
        f, _ = d.fasta(f"self {label}.fna".replace(" ", "_"), contigs, **kw)
        t.add(f"self: {label}", t.same, [f0, f], base, [(n, s.upper()) for n, s in contigs], strands)
    if full:
        w0, _ = d.fasta("whole.fna", bsub)
        for label, contigs, strands in (("the same file", bsub, {"+"}), ("rotated", turned(bsub), {"+"}),
                                        ("reverse-complemented", flipped(bsub), {"-"}),
                                        ("rotated and reverse-complemented", flipped(turned(bsub)), {"-"})):
            f, _ = d.fasta(f"whole {label}.fna".replace(" ", "_"), contigs)
            t.add(f"self, whole genome: {label}", t.same, [w0, f], bsub, contigs, strands)

    # planted changes
    cases = [("B. subtilis 200 kb, 3 contigs", BSUB, 1000001, 200000, 3, 7),
             ("B. subtilis 300 kb, 1 contig", BSUB, 2500001, 300000, 1, 8),
             ("Prochlorococcus MED4 100 kb, 2 contigs", MED4, 500001, 100000, 2, 9)]
    if full:
        cases += [("whole B. subtilis", BSUB, 1, None, 1, 10), ("whole MED4", MED4, 1, None, 1, 11)]
        cases += [(f"B. subtilis 200 kb, seed {s}", BSUB, 150001 * s, 200000, 1 + s % 4, s) for s in range(12, 22)]
    first = None
    for i, (label, *how) in enumerate(cases):
        try:
            c = d.planted(f"planted{i}", *how)
        except Skip as e:
            def skip(e=e):
                raise e
            t.add(f"planted ({label})", skip)
            continue
        first = first or c
        t.add(f"planted, clear zone: 100% found, none invented ({label})", t.planted_clear, c)
        t.add(f"planted, other zones: no silent miss ({label})", t.planted_hard, c)
        t.add(f"planted, hard places are flagged ({label})", t.planted_flags, c)
        t.add(f"planted, large changes ({label})", t.planted_large, c)
        t.add(f"planted, replay A + changes = B ({label})", t.on_pair, check_replay, c["files"], c["a"], c["b"])
        t.add(f"planted, every base counted once ({label})", t.on_pair, check_accounting, c["files"], c["a"], c["b"])
        t.add(f"planted, each row correct ({label})", t.on_pair, check_rows, c["files"], c["a"], c["b"])
        t.add(f"planted, JSON = tables ({label})", t.json_pair, c["files"])
        t.add(f"planted, A + VCF = B ({label})", t.on_pair, check_vcf, c["files"], c["a"], c["b"])
        t.add(f"planted, summary = JSON ({label})", t.summary_pair, c["files"])
        t.add(f"planted, A-B against B-A ({label})", t.symmetry, c["files"])

    # real genomes
    real = {}
    for name, short in ((BSUB, "168"), (BSUB2, "168 second assembly"), (NATTO, "natto")):
        g = d.genome(name)
        real[short] = d.fasta(f"real {short}.fna".replace(" ", "_"), g if full else [(g[0][0], g[0][1][:200000])])
    pairs = [("168 - 168 second assembly", real["168"], real["168 second assembly"]), ("168 - natto", real["168"], real["natto"])]
    if full:
        try:
            pairs.append(("MED4 - MED4 turned", d.fasta("med4.fna", d.genome(MED4)), d.fasta("med4t.fna", d.genome(MED4_TURNED))))
        except Skip as e:
            def skip_turned(e=e):
                raise e
            t.add("real pair (MED4 - MED4 turned)", skip_turned)
    for label, (fa, ga), (fb, gb) in pairs:
        t.add(f"real pair, replay ({label})", t.on_pair, check_replay, [fa, fb], ga, gb)
        t.add(f"real pair, every base counted once ({label})", t.on_pair, check_accounting, [fa, fb], ga, gb)
        t.add(f"real pair, each row correct ({label})", t.on_pair, check_rows, [fa, fb], ga, gb)
        t.add(f"real pair, JSON = tables ({label})", t.json_pair, [fa, fb])
        t.add(f"real pair, A + VCF = B ({label})", t.on_pair, check_vcf, [fa, fb], ga, gb)
        t.add(f"real pair, summary = JSON ({label})", t.summary_pair, [fa, fb])
        t.add(f"real pair, A-B against B-A ({label})", t.symmetry, [fa, fb])
    t.add("three genomes = three pairs", t.three, [real[k][0] for k in ("168", "168 second assembly", "natto")])

    # digest
    s = first["b"][0][1]
    other = "ACGT"[("ACGT".index(s[50000]) + 1) % 4]
    fc, _ = d.fasta("one_base_changed.fna", [(first["b"][0][0], s[:50000] + other + s[50001:])] + first["b"][1:])
    t.add("digest: same input, same result", t.digest, first["files"], [first["files"][0], fc])

    # very different genomes
    def far():
        return t.proteins([d.find(MED4), d.find(MIT9313)])   # the files as NCBI gives them
    t.add("MED4 - MIT9313 ends in protein mode", far)

    # reads
    r = read_case(d, bsub)
    t.add("reads: accepted next to two assemblies", t.reads_accepted, r["files"], r["right"])
    t.add("reads: errors of assembly A are not supported, true differences are", t.reads_support, r)
    seq = bsub[0][1][3000000:3030000]
    wrong = seq[:20000] + seq[5000:6500] + seq[20000:]     # two equal copies of 1500 bases
    right = wrong[:20700] + P.revcomp(wrong[20700]) + wrong[20701:]
    files = [d.fasta("repeat_A_wrong.fna", [("asm", wrong)])[0], d.fasta("repeat_B_true.fna", [("true", right)])[0]]
    paths = P.simulate_reads([("true", right)], d.path("reads_repeat"), seed=8)
    t.add("reads: an error of assembly A inside a repeat is not supported", t.reads_repeat, files,
          [("--reads-a", p) for p in paths], 20701)
    t.add("reads: only genome A has reads", t.reads_one_side, r)
    turn = {"--reads-a": "--reads-b", "--reads-b": "--reads-a"}
    t.add("reads: the reads of A and B are swapped", t.reads_warning, r["clean"], [(turn[f], p) for f, p in r["right"]],
          "swapped_reads")

    def unrelated():
        strange = [("other", d.genome(MED4)[0][1][300000:360000])]
        paths = P.simulate_reads(strange, d.path("reads_of_MED4"), seed=5)
        return t.reads_warning(r["clean"], [("--reads-a", p) for p in paths], "reads_do_not_fit")
    t.add("reads: from an unrelated genome", unrelated)

    add_files(t, d, bsub)
    return t.list


def read_case(d, bsub):
    """Two genomes of 60 kb with reads (40x, 0.5% error).

    `a` is ASSEMBLY A. The TRUE genome A is `a` with the `errors` put right. Genome B differs from the
    true genome A by the `differences`. So A-B must show both kinds, and only the reads can tell them apart.
    """
    a = bsub[0][1][3000000:3060000]
    p = P.Planter([("asm", a)], seed=6)
    kinds = {}
    for kind, snps, indels in (("errors", 6, 4), ("differences", 30, 10)):
        for i in range(snps + indels):
            c, s = p.pick(6, 600, margin=2000)
            p.take(c, s, s + 6)
            if i < snps:
                p.snp(0, s)
            elif i % 2:
                p.edit(0, s, 1 + p.rng.randrange(6), "", "indel")
            else:
                p.edit(0, s, 0, p.random_seq(1 + p.rng.randrange(6)), "indel")
            kinds[p.edits[0][-1]] = kind
    out = {"errors": [], "differences": []}
    for (cut, dlen, ins, what), kind in kinds.items():
        if what == "SNP":
            out[kind].append(("SNP", cut + 1, a[cut], ins))
        else:
            lo, letters, _ = P.shift_range(a, cut, dlen, ins)
            out[kind].append(("DEL", lo + 1, letters, "-") if dlen else ("INS", lo, "-", letters))

    def build(use):
        text = a
        for cut, dlen, ins, _ in sorted((e for e, k in kinds.items() if k in use), reverse=True):
            text = text[:cut] + ins + text[cut + dlen:]
        return text
    true_a, true_b = [("true_a", build({"errors"}))], [("true_b", build({"errors", "differences"}))]
    fa, _ = d.fasta("assembly_A_with_errors.fna", [("asm", a)])
    fa_clean, _ = d.fasta("genome_A_true.fna", true_a)
    fb, _ = d.fasta("genome_B.fna", true_b)
    ra, rb = P.simulate_reads(true_a, d.path("reads_A"), seed=3), P.simulate_reads(true_b, d.path("reads_B"), seed=4)
    n = {side: 2 * (len(g[0][1]) * 40 // 300) for side, g in (("reads_a", true_a), ("reads_b", true_b))}
    out.update(files=[fa, fb], clean=[fa_clean, fb], size={k: (x, x * 150) for k, x in n.items()},
               right=[("--reads-a", x) for x in ra] + [("--reads-b", x) for x in rb])
    return out


def add_files(t, d, bsub):
    """Files that must be refused, and strange files that must be accepted."""
    good = [("good_1", bsub[0][1][2000000:2040000]), ("good_2", bsub[0][1][2040000:2050000])]
    fg, _ = d.fasta("good.fna", good)
    with open(fg, "rb") as f:
        text = f.read()
    packed = gzip.compress(text, mtime=0)
    broken = bytearray(packed)
    for i in range(len(packed) // 2, len(packed) // 2 + 8):
        broken[i] ^= 0xFF
    dna = good[0][1]
    rng = random.Random(1)
    protein = "".join("ACDEFGHIKLMNPQRSTVWY"[rng.randrange(20)] for _ in range(900))
    fq = "".join(f"@r{i}\n{dna[i * 50:i * 50 + 100]}\n+\n{'I' * 100}\n" for i in range(700))
    genbank = ("LOCUS       TEST01     600 bp    DNA     circular BCT 01-JAN-2024\nDEFINITION  Test.\n"
               "FEATURES             Location/Qualifiers\n     source          1..600\nORIGIN\n"
               + "".join(f"{i * 60 + 1:9d} " + " ".join(dna[i * 60 + j:i * 60 + j + 10].lower() for j in range(0, 60, 10)) + "\n"
                         for i in range(10)) + "//\n")
    html = "<!DOCTYPE html>\n<html><head><title>NCBI</title></head>\n<body><p>Please log in.</p></body></html>\n"

    for label, name, data in (
            ("empty file", "empty.fna", b""),
            ("header only", "header_only.fna", b">contig_1 nothing here\n"),
            ("sequence before the first header", "no_header.fna", dna[:5000].encode() + b"\n" + text),
            ("protein FASTA", "protein.faa", b">protein_1\n" + protein.encode() + b"\n"),
            ("GenBank file", "genome.gbk", genbank.encode()),
            ("HTML page named .fna", "page.fna", html.encode()),
            ("truncated gzip", "truncated.fna.gz", packed[:len(packed) // 2]),
            ("corrupted gzip", "corrupted.fna.gz", bytes(broken)),
            ("UTF-16 text", "utf16.fna", text.decode().encode("utf-16")),
            ("UTF-16 text without a byte-order mark", "utf16_no_mark.fna", text.decode().encode("utf-16-le")),
            ("FASTQ given as the assembly", "reads_as_assembly.fastq", fq.encode()),
            ("only N letters", "only_n.fna", b">contig_1\n" + b"N" * 40000 + b"\n")):
        f = d.raw(name, data)
        t.add(f"refused: {label}", t.refused, [[fg, f], [f, fg]], [name])
    missing = d.path("not_there.fna")
    t.add("refused: missing file", t.refused, [[fg, missing], [missing, fg]], ["not_there.fna"])
    t.add("refused: only one genome", t.refused, [[fg]], [])
    t.add("refused: four genomes", t.refused, [[fg, fg, fg, fg]], [])
    fr = d.raw("ok.fastq", fq.encode())
    t.add("refused: reads but no assembly", t.refused, [[]], [], [("--reads-a", fr)])
    lines = fq.split("\n")
    lines[4 * 350 + 3] = "I" * 93
    for label, name, data in (("FASTQ, quality shorter than sequence", "bad_quality.fastq", "\n".join(lines)),
                              ("truncated FASTQ", "truncated.fastq", fq[:-160])):
        f = d.raw(name, data.encode())
        t.add(f"refused: {label}", t.refused, [[fg, fg]], [name], [("--reads-a", f)])

    # strange but correct
    cut = len(text) // 2 + 7
    blank = b"\n\n" + text.replace(b"\n", b"\n\n", 40).replace(b">good_2", b"\n\n>good_2") + b"\n\n\n"
    for label, name, data in (
            ("Windows line ends", "crlf.fna", text.replace(b"\n", b"\r\n")),
            ("old-Mac line ends", "cr.fna", text.replace(b"\n", b"\r")),
            ("UTF-8 byte-order mark", "bom.fna", b"\xef\xbb\xbf" + text),
            ("blank lines", "blank.fna", blank),
            ("no line end after the last line", "no_end.fna", text.rstrip(b"\n")),
            ("lowercase", "lower.fna", b"".join(x if x[:1] == b">" else x.lower() for x in text.splitlines(True))),
            ("long NCBI header lines", "long_header.fna",
             text.replace(b">good_1", b">good_1 Bacillus subtilis subsp. subtilis str. 168, complete; 100% <b>&")),
            ("gzip named .fna", "gzip_inside.fna", packed),
            ("gzip in several parts", "parts.fna.gz", gzip.compress(text[:cut], mtime=0) + gzip.compress(text[cut:], mtime=0)),
            ("file name in Greek and Chinese", "Βάκιλος_枯草菌.fna", text)):
        f = d.raw(name, data)
        got = P.read_fasta(f)
        assert got == good, f"the test file {name} is wrong"
        t.add(f"accepted: {label}", t.accepted, [fg, f], good, good)
    codes = list(dna)
    for i, letter in enumerate("RYKMSWBDHVN"):
        codes[3000 + 3000 * i] = letter
    fi, gi = d.fasta("iupac.fna", [("codes", "".join(codes))])
    t.add("accepted: IUPAC codes", t.accepted, [fi, fi], gi, gi)
    double = [("same", good[0][1]), ("same", good[1][1])]
    fd, _ = d.fasta("double_names.fna", double)
    t.add("accepted: two contigs with one name, with a warning", t.accepted, [fg, fd], good, double, True)
    t.add("accepted: the same file twice", t.accepted, [fg, fg], good, good)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    size = ap.add_mutually_exclusive_group()
    size.add_argument("--quick", action="store_true", help="slices of 100-300 kb (default)")
    size.add_argument("--full", action="store_true", help="whole genomes as well")
    ap.add_argument("--only", default="", help="run the tests whose name contains this text")
    ap.add_argument("--keep", metavar="DIR", help="keep all files in this folder")
    ap.add_argument("--jobs", type=int, default=0, help="programs at the same time (default 3)")
    ap.add_argument("--timeout", type=int, default=0, help="seconds for one run (default 120, with --full 900)")
    built.add_option(ap)
    arg = ap.parse_args()
    command = built.command(arg.engine)
    if arg.keep:
        os.makedirs(arg.keep, exist_ok=True)
    work = tempfile.mkdtemp(prefix="genome_tests_", dir=arg.keep)
    start = time.time()
    count = collections.Counter()
    try:
        engine = Engine(command, work, arg.timeout or (900 if arg.full else 120))
        tests = [x for x in build(engine, Data(work, arg.full), arg.full) if arg.only.lower() in x[0].lower()]

        def one(test):
            name, fn, args = test
            t0 = time.time()
            try:
                result = "PASS", fn(*args) or ""
            except Skip as e:
                result = "SKIP", str(e)
            except Fail as e:
                result = "FAIL", str(e)
            except (KeyError, TypeError, ValueError, AttributeError) as e:
                result = "FAIL", f"the output does not follow the contract: {type(e).__name__} {e}"
            return (*result, time.time() - t0)

        with concurrent.futures.ThreadPoolExecutor(arg.jobs or 3) as pool:
            for (name, *_), (verdict, text, sec) in zip(tests, pool.map(one, tests)):
                count[verdict] += 1
                print(f"{verdict}  {name}  [{sec:.1f} s]  {text}", flush=True)
    finally:
        if not arg.keep:
            shutil.rmtree(work, ignore_errors=True)
    if not sum(count.values()):
        print("FAIL  no test has this name")
        return 1
    print(f"\n{count['PASS']} passed, {count['FAIL']} FAILED, {count['SKIP']} skipped (a skipped test proves nothing), "
          f"{engine.count} engine runs, {time.time() - start:.0f} s")
    # With --full nothing may be skipped: a missing file must not look like a success.
    return 1 if count["FAIL"] or (arg.full and count["SKIP"]) else 0


if __name__ == "__main__":
    sys.exit(main())
