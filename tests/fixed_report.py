#!/usr/bin/env python3
"""The numbers and texts that the report shows: the data of three genomes, new stop codons, gaps in an assembly (runs of N), dense windows,
sentences about several pairs, and the graph that belongs to a fact. Every test makes its own small genomes and calculates the right answer
itself, without the code of the engine. About 10 seconds.
    python3 tests/fixed_report.py [--engine COMMAND]"""
import base64
import csv
import glob
import gzip
import json
import math
import os
import random
import re
import struct
import subprocess
import sys
import tempfile

import built

ENGINE = built.options(__doc__).engine
R = random.Random(21)
bad = 0
SENSE = [x + y + z for x in "ACGT" for y in "ACGT" for z in "ACGT" if x + y + z not in ("TAA", "TAG", "TGA")]
STOPS = "CTAGCTAGCTAG"                                       # a stop codon in all six reading frames


def check(name, wrong, count=""):
    """wrong = a list of messages. An empty list is a PASS."""
    global bad
    bad += bool(wrong)
    print(("FAIL  " if wrong else "PASS  ") + name + (f" ({count})" if count else "") + "".join("\n      " + str(w)[:700] for w in wrong[:6]), flush=True)


def dna(n):
    return "".join(R.choices("ACGT", k=n))


def turn(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def other(*bases):
    return R.choice([x for x in "ACGT" if x not in bases])


def gene(n):
    return "ATG" + "".join(R.choices(SENSE, k=n - 1)) + "TAA"


def genome(n):
    """Genes on both strands, and random DNA between them."""
    out = ""
    while len(out) < n:
        g = gene(R.randint(150, 400))
        out += STOPS + dna(R.randint(30, 90)) + STOPS + R.choice((g, turn(g)))
    return out[:n]


def snps(s, places):
    s = list(s)
    for p in places:
        s[p] = other(s[p])
    return "".join(s)


class Result:
    def __init__(self, folder):
        read = lambda name: open(os.path.join(folder, name), encoding="utf-8").read()
        self.text, self.html = read("o.json"), read("o.html")
        self.json = json.loads(self.text)
        self.table = {k: list(csv.DictReader(read(f"o.{k}.tsv").splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)) for k in ("variants", "segments", "proteins", "summary")}
        self.vcf = read("o.AB.vcf")
        self.detail = json.loads(re.search(r'<script[^>]*id="?data-detail"?[^>]*>(.*?)</script>', self.html, re.S)[1])
        self.pair, self.conclusion = self.json["pairs"]["AB"], self.json["conclusion"]

    def value(self, scope, name):
        found = [r["value"] for r in self.table["summary"] if r["scope"] == scope and r["name"] == name]
        return found[0] if len(found) == 1 else None


def run(*genomes, threads=3):
    """A genome = a sequence, or a list of contigs."""
    csv.field_size_limit(1 << 30)
    with tempfile.TemporaryDirectory() as d:
        files = []
        for label, g in zip("abc", genomes):
            files.append(f"{d}/{label}.fna")
            with open(files[-1], "w", encoding="utf-8") as f:
                f.write("".join(f">{label}{i}\n{s}\n" for i, s in enumerate([g] if isinstance(g, str) else g)))
        subprocess.run([*ENGINE, *files, "--threads", str(threads), "--quiet", "--json", f"{d}/o.json", "--tsv", f"{d}/o", "--vcf", f"{d}/o", "--html", f"{d}/o.html"], check=True, capture_output=True)
        return Result(d)


def integers(text):
    raw = base64.b64decode(text)
    return list(struct.unpack(f"<{len(raw) // 4}i", raw))


# ---------------------------------------------------------------- the positions of three genomes in the data of the report

X = genome(60000)
places = R.sample(range(200, len(X) - 200), 400)
kinds = {"A": sorted(places[:60]), "B": sorted(places[60:160]), "C": sorted(places[160:340]), "all": sorted(places[340:])}
seqs = {k: list(X) for k in "ABC"}
for kind, positions in kinds.items():
    for p in positions:
        if kind == "all":
            seqs["B"][p] = other(X[p]); seqs["C"][p] = other(X[p], seqs["B"][p])
        else:
            seqs[kind][p] = other(X[p])
START = dna(37)                                              # only A has these bases, so the positions in A are 37 higher
for name, order in (("", (START + "".join(seqs["A"]), "".join(seqs["B"]), "".join(seqs["C"]))), (", B on the other strand", (START + "".join(seqs["A"]), turn("".join(seqs["B"])), "".join(seqs["C"])))):
    r = run(*order)
    three, counts = r.detail.get("three") or {}, r.json["three"]
    first = r.detail["genomes"][0]["contigs"][0]["start"]     # the place of the first base in the data
    got = {k: [p - first for p in integers(three.get(k, ""))] for k in kinds}
    want = {k: [p + 37 for p in v] for k, v in kinds.items()}
    wrong = [f"{k}: {len(got[k])} positions, planted {len(want[k])}, not equal: {sorted(set(got[k]) ^ set(want[k]))[:8]}" for k in kinds if got[k] != want[k]]
    wrong += [f"{k}: {len(got[k])} positions, but results.json has {counts[field]}" for k, field in (("A", "oddA"), ("B", "oddB"), ("C", "oddC"), ("all", "allDiffer")) if len(got[k]) != counts[field]]
    check(f"three genomes: the report has every planted position, in the coordinates of A{name}", wrong, f"{sum(map(len, want.values()))} positions")
r = run("".join(seqs["A"]), "".join(seqs["B"]))
check("two genomes: the report has no list of three genomes", ["three is there"] if "three" in r.detail else [])
r = run(X, snps(X, places[:9]), dna(50000))
check("three genomes that do not align: no list of three genomes", ["three is there"] if "three" in r.detail or r.json.get("three") else [])

# ---------------------------------------------------------------- stop codons

# Codons that need two or three changes to become a stop codon. All SNPs of such a codon together make one stop codon.
TWO = [(x, y) for x in SENSE for y in ("TAA", "TAG", "TGA") if sum(a != b for a, b in zip(x, y)) == 2]
ONE = [(x, y) for x in SENSE for y in ("TAA", "TAG", "TGA") if sum(a != b for a, b in zip(x, y)) == 1]
for strand in "+-":
    first, second, changes, codons = "", "", 0, 0
    for i in range(24):
        g = gene(300); at = 3 * R.randint(140, 160)
        first += STOPS + dna(60) + STOPS; second = second + first[-(60 + 2 * len(STOPS)):]
        old, new = R.choice(TWO if i % 3 == 0 else ONE) if i % 3 < 2 else ("GCA", "GCC")                     # one third: a change without a stop codon
        first += g[:at] + old + g[at + 3:]; second += g[:at] + new + g[at + 3:]
        changes += sum(a != b for a, b in zip(old, new)) if i % 3 < 2 else 0; codons += i % 3 < 2
    r = run(*((first, second) if strand == "+" else (turn(first), turn(second))))
    rows = [v for v in r.table["variants"] if v["effect"] == "stop gained"]
    seen = next(s for s in r.conclusion["chain"] if s["id"] == "proteins")["seen"][0]["text"]
    wrong = [f"{name}: {got}, expected {want}" for name, got, want in (("stopCodons", r.pair["stopCodons"], codons), ("summary.tsv", r.value("pair AB", "stop_codons"), str(codons)), ("SNPs that make a stop codon", len(rows), changes),
             ("genes and codons in variants.tsv", len({(v["orf"], v["codon"]) for v in rows}), codons)) if got != want]
    if f"{codons} codons became a stop codon" not in seen:
        wrong.append(seen)
    check(f"stop codons are counted, not SNPs, strand {strand}", wrong, f"{codons} codons, {changes} SNPs")

# ---------------------------------------------------------------- gaps in an assembly


def numbers_of(r):
    """What the program calls a difference: everything but the assembly gaps."""
    events = {k: r.value("pair AB", k) for k in ("only_A", "only_A_bases", "only_B", "only_B_bases", "divergent", "inverted", "moved", "small_indels", "indels_clear")}
    return {**events, "snps": r.pair["snps"], "indelLengths": r.pair["indelLengths"], "windows": sum(r.pair["windows"]["indels"]), "effects": {k: r.value("pair AB", k) for k in ("effect_frameshift", "effect_in_frame_indel", "effect_gene_cut_or_lost")}}


def gap_rows(r):
    """Bases at assembly gaps, from the tables: of A, and of B."""
    out = [0, 0]
    for v in r.table["variants"]:
        if v["zone"] == "assembly_gap":
            out[v["type"] == "INS"] += int(v["length"])
    for s in r.table["segments"]:
        if s["kind"] == "assembly_gap":
            out[s["genome"] == "B"] += int(s["length"])
    return out


BASE = genome(90000)
at = 41000
CASES = {   # name: A, B, bases of A and of B without a partner at the gap
    "300 N and 1,000 N for the same 500 bases": (BASE[:at] + "N" * 300 + BASE[at + 500:], BASE[:at] + "N" * 1000 + BASE[at + 500:], 0, 700),
    "2,000 N for 1,800 bases": (BASE[:at] + "N" * 2000 + BASE[at + 1800:], BASE, 200, 0),
    "100 N for 1,800 bases": (BASE[:at] + "N" * 100 + BASE[at + 1800:], BASE, 0, 1700),
    "2,000 N for 2,000 bases": (BASE[:at] + "N" * 2000 + BASE[at + 2000:], BASE, 0, 0),
    "100 N between two bases": (BASE[:at] + "N" * 100 + BASE[at:], BASE, 100, 0),
    "10 N for 25 bases": (BASE[:at] + "N" * 10 + BASE[at + 25:], BASE, 0, 15),
    "a scaffold and its two contigs": (BASE[:at] + "N" * 500 + BASE[at + 3000:], [BASE[:at], BASE[at:]], 0, 2500)}
for name, (a, b, wantA, wantB) in CASES.items():
    wrong = []
    for way in ("", "B on the other strand", "exchanged"):
        x, y, want = (b, a, [wantB, wantA]) if way == "exchanged" else (a, [turn(s) for s in ([b] if isinstance(b, str) else b)] if way else b, [wantA, wantB])
        r = run(x, y)
        got = numbers_of(r)
        told = [r.pair["gapsA"]["bases"], r.pair["gapsB"]["bases"]]
        table = [int(r.value("pair AB", f"assembly_gaps_{k}_bases")) for k in "AB"]
        if told != want or gap_rows(r) != want or table != want:
            wrong.append(f"{way}: bases at the gap: results.json {told}, tables {gap_rows(r)}, summary {table}, expected {want}")
        if any(v not in ("0", 0, None) for k, v in got.items() if k not in ("indelLengths", "effects")) or got["indelLengths"] or set(got["effects"].values()) != {"0"}:
            wrong.append(f"{way}: a gap is counted as a difference: {got}")
        if any(v["effect"] not in ("unknown", "outside ORFs") for v in r.table["variants"]):
            wrong.append(f"{way}: an effect on a gene: {[v['effect'] for v in r.table['variants']]}")
        filters = {line.split("\t")[6] for line in r.vcf.splitlines() if line and line[0] != "#"}
        if filters - {"assembly_gap"} or '##FILTER=<ID=assembly_gap,' not in r.vcf:
            wrong.append(f"{way}: VCF filters {filters}")
        if not any("(N)" in u["title"] and "of the assembly" in u["text"] for u in r.conclusion["unsure"]):
            wrong.append(f"{way}: the gap is not in what we cannot be sure about")
    check(f"assembly gap: {name}", wrong)

big = genome(9000)
r = run(BASE[:at] + big[:4000] + "N" * 100 + big[4000:] + BASE[at:], BASE)
check("a piece of 9,000 bases with a gap of 100 N inside is a real difference", [numbers_of(r)] if r.value("pair AB", "only_A") != "1" or r.pair["gapsA"]["bases"] else [])
r = run(BASE, BASE[:at] + "N" * 9 + BASE[at + 79:])
check("9 N are not a gap: the 70 missing bases are a difference", [numbers_of(r)] if r.value("pair AB", "only_A") != "1" or r.pair["gapsA"]["bases"] else [])

# Real differences, and gaps at other places: the gaps change no count of the real differences.
wrong = []
for turn_b in (False, True):
    second, spots = BASE, sorted(R.sample(range(2000, 88000, 1500), 40), reverse=True)
    for i, p in enumerate(spots):                            # from the end to the start, so the earlier positions stay
        kind = i % 4
        second = snps(second, [p]) if kind == 0 else second[:p] + second[p + R.randint(1, 90):] if kind == 1 else second[:p] + dna(R.randint(1, 90)) + second[p:] if kind == 2 else second
    broken, wantA, wantB = second, 0, 0
    marks = {}
    # Gaps in the second genome. An unchanged neighbourhood of 30 bases tells where the same place is in both genomes.
    for p in sorted((p + 700 for i, p in enumerate(spots) if i % 4 == 3), reverse=True):
        anchor = BASE[p - 30:p]
        q = broken.find(anchor) + 30
        if q < 30 or broken.count(anchor) != 1:
            continue
        lost, n = R.choice((0, 40, 500)), R.choice((10, 100, 700))
        broken = broken[:q] + "N" * n + broken[q + lost:]
        wantA, wantB = wantA + max(0, lost - n), wantB + max(0, n - lost)
    plain, gapped = (run(BASE, turn(s) if turn_b else s) for s in (second, broken))
    x, y = numbers_of(plain), numbers_of(gapped)
    if x != y:
        wrong.append({k: (x[k], y[k]) for k in x if x[k] != y[k]})
    if gap_rows(gapped) != [wantA, wantB] or gap_rows(plain) != [0, 0]:
        wrong.append(f"bases at gaps: {gap_rows(gapped)}, expected {[wantA, wantB]}")
check("real differences stay, and gaps at other places add none", wrong)

# A real genome as a draft with 150 gaps. Some gaps have the real length, some have 100 or 10 N for up to 5,000 lost bases.
full = "".join(line.strip() for line in gzip.open(os.path.join(built.ROOT, "tests", "genomes", "GCF_000011465.1.fna.gz"), "rt") if line[0] != ">").upper()
draft, wantA, wantB = full, 0, 0
for p in sorted(R.sample(range(5000, len(full) - 10000, 6500), 150), reverse=True):
    lost = R.choice((0, 30, 700, 5000)); n = R.choice((100, lost or 100, 10))
    draft = draft[:p] + "N" * n + draft[p + lost:]
    wantA, wantB = wantA + max(0, lost - n), wantB + max(0, n - lost)
r = run(full, draft)
got = numbers_of(r)
wrong = [f"bases at gaps: {gap_rows(r)}, expected {[wantA, wantB]}"] if gap_rows(r) != [wantA, wantB] or [r.pair["gapsA"]["bases"], r.pair["gapsB"]["bases"]] != [wantA, wantB] else []
if any(v not in ("0", 0) for k, v in got.items() if k not in ("indelLengths", "effects")) or got["indelLengths"] or set(got["effects"].values()) != {"0"}:
    wrong.append(got)
check("a real genome and the same genome with 150 gaps: no difference is invented", wrong, f"{wantA:,} and {wantB:,} bases at gaps")

# Predicted proteins without a partner that touch a gap
A, B = [], []
for i in range(30):
    g, before = gene(200), STOPS + dna(50) + STOPS
    A.append(before + g)
    B.append(before + (g[:60] + "N" * 480 + g[540:] if i % 5 == 0 else g))
a, b = "".join(A), "".join(B)
r = run(a, b)
unknown = [m.span() for m in re.finditer("N{10,}", b)]        # the same positions in both genomes
want = {}
for i, k in enumerate("ab"):
    first, genes = r.detail["genomes"][i]["contigs"][0]["start"], r.detail["orfs"][i]
    paired = {p[i] for p in r.detail["pairs"]["AB"]["proteins"]}
    spans = [(start - first, end - first) for start, end in zip(integers(genes["start"]), integers(genes["end"]))]
    want[k] = sum(any(start <= to and end >= from_ for from_, to in unknown) for g, (start, end) in enumerate(spans) if g not in paired)
got = {"a": r.pair["gapsA"]["proteins"], "b": r.pair["gapsB"]["proteins"]}
check("predicted proteins without a partner at a gap", [f"{got}, expected {want}"] if got != want or not got["a"] else [], got)
told = [u["text"] for u in r.conclusion["unsure"] if u["title"].startswith("Genes at gaps")]
check("the text names the number of these proteins", [told] if len(told) != 1 or any((f'{got[k]} of genome {k.upper()}' in told[0]) != (got[k] > 0) for k in "ab") else [])

# ---------------------------------------------------------------- windows with more SNPs than chance allows


def limit(windows):
    """The fewest SNPs in one window that chance alone puts into fewer than 0.01 windows of the genome (binomial distribution)."""
    used = [(n, k) for n, k in zip(windows["aligned"], windows["snps"]) if n >= 500]
    total = sum(k for _, k in used)
    if total < 20 or len(used) < 20:
        return None
    rate = total / sum(n for n, _ in used)
    log = lambda n, k: math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * math.log(rate) + (n - k) * math.log1p(-rate)
    sizes = {n: sum(m == n for m, _ in used) for n in {n for n, _ in used}}
    for c in range(1, 1001):
        if sum(count * sum(math.exp(log(n, k)) for k in range(c, min(n, c + 400) + 1)) for n, count in sizes.items()) < 0.01:
            return c


wrong, seen = [], []
for n in (0, 15, 30, 300, 2500, 6000):
    b = snps(BASE, R.sample(range(len(BASE)), n))
    if n == 300:
        b = snps(b, R.sample(range(30000, 33000), 150))
    r = run(BASE, b)
    want, got = limit(r.pair["windows"]), r.pair["denseSnps"]
    seen.append(got)
    text = next(s for s in r.conclusion["chain"] if s["id"] == "landscape")["seen"][0]["text"]
    if want != got or r.value("pair AB", "dense_window") != str("-" if want is None else want):
        wrong.append(f"{n} SNPs: {got}, calculated here {want}, summary {r.value('pair AB', 'dense_window')}")
    if (want is not None) != (f"{want} SNPs or more" in text):
        wrong.append(f"{n} SNPs: {text}")
check("the limit of SNPs in a window that chance almost never reaches", wrong, seen)

# ---------------------------------------------------------------- one sentence for several pairs

PARTS = r"\d+(?:,\d{3})*(?:\.\d+)?%?(?: of (?:the |these )?\d+(?:,\d{3})*(?:\.\d+)?%?)?"


def own_words(text, name, names):
    """What a text of three genomes says about one pair: [sentences]. "A and C, B and C: 3 and 5 SNPs." = 3 SNPs for A and C."""
    out = []
    for line in text.split("\n"):
        m = re.match(r"([ABC] and [ABC](?:, [ABC] and [ABC])*): (.*)", line)
        who, words = ([n.replace(" and ", "") for n in m[1].split(", ")], m[2]) if m else (names, line)
        if name in who:
            out.append(re.sub(f"{PARTS}(?:, {PARTS}){{{len(who) - 2}}} and {PARTS}", lambda x: re.findall(PARTS, x[0])[who.index(name)], words) if m and len(who) > 1 else words)
    return out


plain_letters = lambda text: re.sub(r"\b[ABC]\b", "X", text)
island, IS = genome(7000), dna(1200)
third = snps(BASE, R.sample(range(len(BASE)), 1500))
for p in (80000, 60000, 45000, 20000):
    third = third[:p] + IS + third[p:]
third = third[:30000] + island + third[34000:]
second = snps(BASE, R.sample(range(len(BASE)), 700))
second = second[:70000] + turn(second[70000:73000]) + second[73000:]
trio = [BASE, second, third]
all_three, wrong, compared = run(*trio).json["conclusion"], [], 0
for i, name in enumerate(("AB", "AC", "BC")):
    two = run(*(trio["ABC".index(k)] for k in name)).json["conclusion"]
    for reason in two["reasons"]:
        same = [q for q in all_three["reasons"] if q["id"] == reason["id"] and name in q["who"]]
        if len(same) != 1 or same[0]["status"] != reason["status"]:
            wrong.append(f"{name}, {reason['id']}: {[q['status'] for q in same]}, alone {reason['status']}")
            continue
        for key in ("supports", "against", "missing"):
            told = {(plain_letters(words), see) for text, see in zip(same[0][key], same[0]["see"][key]) for words in own_words(text, name, same[0]["who"])}
            want = {(plain_letters(text), see) for text, see in zip(reason[key], reason["see"][key])}
            compared += len(want)
            if told != want:
                wrong.append(f"{name}, {reason['id']}, {key}: {sorted(told ^ want)}")
    steps = {s["id"]: s for s in all_three["chain"]}
    for step in two["chain"]:
        for key in ("means", "brief"):
            if step["id"] not in ("kmers", "synteny", "landscape", "events", "letters", "proteins"):
                continue
            told, want = [plain_letters(w) for w in own_words(steps[step["id"]][key], name, ["AB", "AC", "BC"])], [plain_letters(step[key])]
            compared += 1
            if told != want:
                wrong.append(f"{name}, {step['id']}, {key}: {told}, alone {want}")
joined = sum(" and " in re.sub(r"^.*?: ", "", t) and re.match(r"[ABC] and [ABC], [ABC] and [ABC]", t) is not None for q in all_three["reasons"] for key in ("supports", "against") for t in q[key])
check("three genomes: each sentence about several pairs says the same as a comparison of only two genomes", wrong or ([] if joined > 3 else [f"only {joined} joined sentences"]), f"{compared} texts")
lines = [line for t in re.findall(r'"((?:[^"\\]|\\.)*)"', json.dumps(all_three)) for line in t.split("\\n")]
marks = [m[0].split(", ") for line in lines if (m := re.match(r"[ABC] and [ABC](?:, [ABC] and [ABC])+(?=: )", line))]
check("the names of the pairs always have the same order", [m for m in marks if m != sorted(m)] or ([] if marks else ["no line begins with names"]), f"{len(marks)} lines")
check('no text begins with "Each pair"', [t for t in re.findall(r'"([^"]*)"', json.dumps(all_three)) if t.startswith("Each pair")])

# ---------------------------------------------------------------- the graph or table that shows a fact

report = os.path.join(built.ROOT, "report")
if os.path.exists(os.path.join(report, "why.js")):
    code = "".join(open(f, encoding="utf-8").read() for f in glob.glob(os.path.join(report, "*.js")))
    source = open(os.path.join(built.ROOT, "engine", "conclusion.cpp"), encoding="utf-8").read()
    ids = re.findall(r'\*[A-Z_]+ = "([a-z-]+)"', source)
    drawn = lambda id: re.search(rf"""['"`]{id}['"`]|\b{id}\b(?=[^'`]*['`]\s*,\s*\(\) =>)|id="{id}""", code)
    check('every place in "see" is a graph, a table or a section of the report', [f"not in report/*.js: {id}" for id in ids if not drawn(id)] or ([] if len(ids) > 10 else [f"only {ids}"]), f"{len(ids)} places")
else:
    print('SKIP  the places in "see": the new report (report/why.js) is not here')

# ---------------------------------------------------------------- the same result with every number of threads

x, y, _, _ = CASES["100 N for 1,800 bases"]
one, many = run(x, [y[:50000], turn(y[50000:])], third, threads=1), run(x, [y[:50000], turn(y[50000:])], third, threads=7)
without_time = lambda html: re.sub(r'"made":"[^"]*"|Made on [^.<]*\.', "", html)          # the report says two times in which minute it was made
check("1 thread and 7 threads: the same results and the same report", [] if one.text == many.text and without_time(one.html) == without_time(many.html) else ["different"])

print("\nAll passed." if not bad else f"\n{bad} FAILED.")
sys.exit(1 if bad else 0)
