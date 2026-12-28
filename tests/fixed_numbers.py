#!/usr/bin/env python3
"""Proteins, effects, three genomes and tables. Each case was a wrong result in an earlier version.
Every test makes its own small genomes and calculates the right answer itself. About 10 seconds.
    python3 tests/fixed_numbers.py [--engine COMMAND]"""
import csv
import itertools
import json
import os
import random
import re
import subprocess
import sys
import tempfile

import built

ENGINE = built.options(__doc__).engine
R = random.Random(8)
bad = 0

AMINO = dict(zip(("".join(c) for c in itertools.product("TCAG", repeat=3)), "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
         "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "stop", "?": "unknown"}
STARTS = ("ATG", "GTG", "TTG")
SENSE = [c for c, a in AMINO.items() if a != "*"]
STOPS = "CTAGCTAGCTAG"                                       # a stop codon in all six reading frames


def check(name, good, info=""):
    global bad
    bad += not good
    print(("PASS  " if good else "FAIL  ") + name + ("" if good else f"   {str(info)[:600]}"), flush=True)


def dna(n):
    return "".join(R.choices("ACGT", k=n))


def turn(s):
    return s[::-1].translate(str.maketrans("ACGTNRYKM", "TGCANYRMK"))


def other(c):
    return R.choice([x for x in "ACGT" if x != c])


def snps(s, places):
    s = list(s)
    for p in places:
        s[p] = other(s[p])
    return "".join(s)


def coding(n):
    """n codons without a stop codon."""
    return "".join(R.choices(SENSE, k=n))


def gene(n):
    return "ATG" + coding(n - 1) + "TAA"


def between():
    return STOPS + dna(R.randint(30, 60)) + STOPS


def translate(s):
    """The protein, up to the first stop codon. ? = an unknown base."""
    out = ""
    for i in range(0, len(s) - 2, 3):
        a = AMINO.get(s[i:i + 3], "?")
        if a == "*":
            break
        out += a
    return out


def backwards(protein):
    """DNA for a protein. The codons are chosen at random."""
    return "".join(R.choice([c for c in SENSE if AMINO[c] == a]) for a in protein)


class Nothing:
    """A value that the program does not give. Every comparison with it is false."""
    __getitem__ = __add__ = __radd__ = __sub__ = __rsub__ = __mul__ = __rmul__ = __truediv__ = __rtruediv__ = __abs__ = lambda self, *_: self
    __eq__ = __lt__ = __le__ = __gt__ = __ge__ = lambda self, _: False
    __repr__ = lambda self: "nothing"


class Record(dict):
    __missing__ = lambda self, _: Nothing()


class Result:
    def __init__(self, folder, stderr, memory):
        read = lambda name: open(os.path.join(folder, name), encoding="utf-8").read()
        self.json = json.loads(read("o.json"), object_hook=Record)
        self.table = {k: [Record(row) for row in csv.DictReader(read(f"o.{k}.tsv").splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)] for k in ("variants", "blocks", "segments", "proteins", "summary")}
        self.vcf = {f[2:4]: read(f) for f in os.listdir(folder) if f.endswith(".vcf")}
        self.html, self.stderr, self.memory = read("o.html"), stderr, memory
        self.pair, self.three = self.json["pairs"]["AB"], self.json["three"]

    def value(self, scope, name):
        """One number of summary.tsv, or None."""
        found = [r["value"] for r in self.table["summary"] if r["scope"] == scope and r["name"] == name]
        return found[0] if len(found) == 1 else None


def run(*genomes, extra=(), reads=None):
    """A genome = a sequence, or a dictionary {contig name: sequence}. reads = {option: FASTQ text}"""
    csv.field_size_limit(1 << 30)
    with tempfile.TemporaryDirectory() as d:
        args = [*ENGINE]
        for i, g in enumerate(genomes):
            args.append(f"{d}/{'abc'[i]}.fna")
            with open(args[-1], "w", encoding="utf-8") as f:
                f.write("".join(f">{name}\n{s}\n" for name, s in ({f"{'abc'[i]}1": g} if isinstance(g, str) else g).items()))
        for option, text in (reads or {}).items():
            args += [option, f"{d}/{option}.fq"]
            with open(args[-1], "w", encoding="utf-8") as f:
                f.write(text)
        p = subprocess.Popen([*args, "--threads", "4", "--json", f"{d}/o.json", "--tsv", f"{d}/o", "--vcf", f"{d}/o", "--html", f"{d}/o.html", *extra], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True, encoding="utf-8")
        stderr, memory = p.stderr.read(), 0
        if hasattr(os, "wait4"):
            _, status, used = os.wait4(p.pid, 0)
            p.returncode, memory = os.waitstatus_to_exitcode(status), used.ru_maxrss * (1 if sys.platform == "darwin" else 1024)
        if p.wait():
            sys.exit(f"FAIL  exit code {p.returncode}: {stderr[:500]}")
        return Result(d, stderr, memory)


# ---------------------------------------------------------------- three genomes

def privates(result, names):
    t = result.three
    return dict(zip(names, (t["oddA"], t["oddB"], t["oddC"]))) | {"all": t["allDiffer"], "core": t["core"]}


def in_all_orders(name, genomes, want):
    """The same private SNPs and the same core for each genome, in all six orders of the files."""
    seen = {order: run(*(genomes[k] for k in order)) for order in itertools.permutations(genomes)}
    found = {order: privates(r, order) for order, r in seen.items()}
    first = found[tuple(genomes)]
    check(f"three genomes, {name}: the same in all six orders", all(f == first for f in found.values()), found)
    check(f"three genomes, {name}: the planted private SNPs, no others", all(first[k] == n for k, n in want.items()), (first, want))
    return seen[tuple(genomes)]


def exact(result):
    """Branches, distances and private SNPs are the same count, written in three ways."""
    t = result.three
    odd, half = [t["oddA"], t["oddB"], t["oddC"]], t["allDiffer"] / 2
    branches = all(abs(t["branch"][k] - (n + half) / t["core"]) < 1e-15 for k, n in zip("ABC", odd))
    return branches and [t["snps"][k] for k in ("AB", "AC", "BC")] == [odd[0] + odd[1] + t["allDiffer"], odd[0] + odd[2] + t["allDiffer"], odd[1] + odd[2] + t["allDiffer"]]


a = dna(60000)                                             # A and B differ only where C has nothing
b = snps(a, range(20100, 23000, 300))
c = snps(a, range(30000, 59000, 145))
r = run(a, b, c[:20000] + c[23000:])
t = r.three
check("no private SNP in A and B: their branches are 0", t["oddA"] == t["oddB"] == 0 and t["branch"]["A"] == t["branch"]["B"] == 0 and t["branch"]["C"] == t["oddC"] / t["core"] > 0, t["branch"])
c = snps(a, range(20000, 30000, 100))                      # C differs most where B has nothing: the branch of B was negative
r = run(a, a[:20000] + a[23000:], c)
t = r.three
check("no branch is below 0", t["oddA"] == t["oddB"] == 0 and t["branch"]["A"] == t["branch"]["B"] == 0 and t["branch"]["C"] > 0, t["branch"])

# A repeat with two copies in a and b, and one copy in c. For a the first copy is the nearest one, for b the second one.
left, middle, right, piece = dna(20000), dna(15000), dna(20000), dna(3000)
far = range(200, 2900, 90)
one = left + piece + middle + snps(piece, far) + right
two = left + snps(piece, far) + middle + piece + right
places = R.sample(range(100, 19900, 25), 58)               # private SNPs in the unique part, far from every indel
own = {"a": places[:7], "b": places[7:18], "c": places[18:]}
trio = {"a": snps(one, own["a"]), "b": snps(two, own["b"]), "c": snps(left, own["c"]) + piece + right}
r = in_all_orders("a repeat with different copies", trio, {"a": 7, "b": 11, "c": 40, "all": 0})
check("three genomes: the positions that are left out are counted", r.three["leftOut"] >= 2900 and r.three["core"] <= 43000 and exact(r), r.three)
check("three genomes: summary.tsv has the core, the bases left out, the distances and the branches", [r.value("three genomes", k) for k in ("core", "left_out", "core_snps_AB", "core_snps_AC", "core_snps_BC")]
      == [str(x) for x in (r.three["core"], r.three["leftOut"], *(r.three["snps"][k] for k in ("AB", "AC", "BC")))] and r.value("three genomes", "branch_A") is not None, r.table["summary"][-20:])

def evolve(s, step):
    """SNPs and small indels, all at different places, and unclear ones too: many indels stand in small repeats."""
    out, last = [], 0
    for p in sorted(R.sample(range(50, len(s) - 50, 7), len(s) // step)):
        out.append(s[last:p])
        kind, n = R.random(), R.randint(1, 6)
        if kind < .7:
            out.append(other(s[p])); last = p + 1
        elif kind < .8:
            last = p + n
        elif kind < .9:
            out.append(s[p - n:p]); last = p
        else:
            out.append(dna(n)); last = p
    return "".join(out) + s[last:]


unit = dna(9)
start = "".join(dna(1500) + R.choice((unit * 7, "A" * 9, "CT" * 8, unit[:4] * 6)) for _ in range(40))
trio = {k: evolve(start, step) for k, step in (("a", 90), ("b", 60), ("c", 45))}
trio["b"] = turn(trio["b"])
trio["c"] = trio["c"][:20000] + turn(trio["c"][20000:32000]) + trio["c"][32000:]
r = in_all_orders("many indels, repeats and turned strands", trio, {})
check("many indels: the branches are the counted private SNPs", exact(r) and r.three["allDiffer"] > 0, r.three)
pairs = [run(trio["a"], trio["c"]).pair, run(trio["c"], trio["a"]).pair]
check("A-B and B-A give the same differences", *(lambda x, y: (x == y, (x, y)))(*([p["snps"], p["matches"], *(p[k] for k in order)] for p, order in zip(pairs, (("ins", "del", "insBases", "delBases"), ("del", "ins", "delBases", "insBases"))))))

# ---------------------------------------------------------------- proteins

copy, unknown = gene(400), gene(300)
unknown = unknown[:301] + "N" + unknown[302:]
genes = [gene(R.randint(150, 400)) for _ in range(20)] + [copy] * 4 + [unknown]
R.shuffle(genes)
whole = "".join(between() + g for g in genes) + between()
r = run(whole, whole, whole)
p = r.pair
check("a genome against itself: every protein has a partner with 100% identity", p["proteinsA"] == len(genes) == p["proteinPairs"] and p["aai"] == 100, (p["proteinPairs"], p["proteinsA"], p["aai"]))
check("a genome three times: every protein group is in all three", r.json["proteinGroups"] == {"A": 0, "B": 0, "C": 0, "AB": 0, "AC": 0, "BC": 0, "ABC": len(genes)}, r.json["proteinGroups"])
at = whole.index(copy)
fewer = whole[:at] + whole[at + len(copy):] + between() + gene(200)
r = run(whole, fewer)
p = r.pair
check("one copy less, and one new gene: an extra copy, and no similar protein", p["proteinsAloneA"] == [1, 0, 0] and p["proteinsAloneB"] == [0, 0, 1] and r.value("pair AB", "proteins_alone_A_extra_copy") == "1", (p["proteinsAloneA"], p["proteinsAloneB"]))
check("an extra copy belongs to the group of its copies", r.json["proteinGroups"] == {"A": 0, "B": 1, "AB": len(genes) - 1}, r.json["proteinGroups"])


def identity(x, y):
    """Smith-Waterman without a band, written for this test: 11 + 1 for each gap, BLOSUM62. Returns the identity of the best alignment in percent."""
    letters = "ARNDCQEGHILKMFPSTWYV"
    rows = ("4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0|-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3|-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3|"
            "-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3|0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1|-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2|"
            "-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2|0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3|-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3|"
            "-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3|-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1|-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2|"
            "-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1|-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1|-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2|"
            "1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2|0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0|-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3|"
            "-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1|0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4").split("|")
    score = {(p, q): int(v) for p, row in zip(letters, rows) for q, v in zip(letters, row.split())}
    none = (-10 ** 6, 0, 0)                                # (score, equal pairs, columns) of the best alignment that ends here
    above, gap_y, best = [(0, 0, 0)] * (len(y) + 1), [none] * (len(y) + 1), (0, 0, 0)
    for p in x:
        row, gap_x = [(0, 0, 0)], none
        for j, q in enumerate(y, 1):
            s, same, n = above[j - 1]
            pair = (s + score[p, q], same + (p == q), n + 1)
            gap_y[j] = max(((v[0] - cost, v[1], v[2] + 1) for v, cost in ((gap_y[j], 1), (above[j], 12))), key=lambda v: v[0])
            gap_x = max(((v[0] - cost, v[1], v[2] + 1) for v, cost in ((gap_x, 1), (row[-1], 12))), key=lambda v: v[0])
            here = max(pair, gap_y[j], gap_x, key=lambda v: v[0])
            row.append(here if here[0] > 0 else (0, 0, 0))
            best = max(best, row[-1], key=lambda v: v[0])
        above = row
    return 100 * best[1] / best[2]


# 8 pairs of proteins with about 40% identity. Long proteins of the other genome share more words of 4 amino acids with each of them, but on many diagonals.
LETTERS = "ARNDCQEGHILKMFPSTWYV"
old = ["M" + "".join(R.choices(LETTERS, k=299)) for _ in range(8)]
new = ["M" + "".join(q if R.random() < .4 else R.choice(LETTERS) for q in p[1:]) for p in old]
long = []
for n in range(6):
    s = R.choices(LETTERS, k=2500)
    for k, p in enumerate(old):
        for i in range(12):                                # 12 words of each protein, each on another diagonal
            at, to = 20 * i + 5, 12 * (8 * i + k) * 2 + 40 + n
            to = (to * 7) % 2400
            s[to:to + 4] = p[at:at + 4]
    long.append("M" + "".join(s))
r = run(*("".join(between() + backwards(p) + "TAA" for p in ps) + between() for ps in (old, new + long)))
found = {(row["a_start"], row["b_start"]): float(row["identity"]) for row in r.table["proteins"]}
check("8 distant proteins find their partner between long proteins with more shared words", len(found) == 8 and all(row["b_amino_acids"] == "300" for row in r.table["proteins"]), r.table["proteins"])
want = sorted(identity(p, q) for p, q in zip(old, new))
check("their identities are those of a complete Smith-Waterman table", len(found) == 8 and all(abs(x - y) < 1 for x, y in zip(sorted(found.values()), want)), (sorted(found.values()), want))

if hasattr(os, "wait4"):                                   # one gene many times: the lists of candidates kept all their memory
    codons = R.choices(SENSE, k=105)
    copies = lambda part: "".join("ATG" + "".join(R.choice(SENSE) if R.random() < part else c for c in codons) + "TAA" + dna(30) for _ in range(6000))
    different, similar = (run(copies(part), copies(part)).memory for part in (1, .05))
    check("6,000 similar genes need about the same memory as 6,000 different genes", similar < 2 * different, f"{similar / 1e6:.0f} MB and {different / 1e6:.0f} MB")

# ---------------------------------------------------------------- effects

def effect_of(old_gene, new_gene):
    """What does a change of 3, 6, 9 ... bases do to this gene? By translation of the complete new gene."""
    if new_gene[:3] not in STARTS:
        return "start codon"
    before, after = len(translate(old_gene)), len(translate(new_gene))
    if len(new_gene) // 3 == after:                         # no stop codon at all
        return "stop lost"
    return "stop gained" if after < before + (len(new_gene) - len(old_gene)) // 3 and after < before else "in-frame indel"


def random_change(g):
    kind, at = R.randrange(8), 3 * R.randint(20, len(g) // 3 - 30) + R.randint(0, 2)
    extra = {0: "TAA", 1: "TAG", 2: "TGATAA", 3: "GCTGCTGCT", 4: dna(3 * R.randint(1, 8)), 5: dna(768)}.get(kind, "")
    lost = 0 if extra else 3 * R.randint(1, 12)
    return g[:at] + extra + g[at + lost:]


old, new, want = [], [], []
for _ in range(70):
    g = gene(R.randint(150, 250))
    changed = random_change(g)
    old.append(g); new.append(changed); want.append(effect_of(g, changed))
gaps = [between() for _ in range(71)]
build = lambda gs: "".join(x + g for x, g in zip(gaps, gs)) + gaps[-1]
A, B = build(old), build(new)
starts = [sum(len(x) + len(g) for x, g in zip(gaps[:i], old[:i])) + len(gaps[i]) for i in range(70)]
for strand, (x, y) in (("+", (A, B)), ("-", (turn(A), turn(B)))):
    r = run(x, y)
    got = [None] * 70
    for v in r.table["variants"]:
        p = int(v["a_pos"]) - 1 if strand == "+" else len(A) - int(v["a_pos"])
        i = max((k for k in range(70) if starts[k] <= p + 1), default=0)
        got[i] = v["effect"] if got[i] is None else "several"
    wrong = [(i, w, g) for i, (w, g) in enumerate(zip(want, got)) if w != g and g != "several"]
    check(f"70 indels of complete codons, strand {strand}: the effect is that of the translated gene", not wrong and got.count("several") < 5 and min(want.count("stop gained"), want.count("in-frame indel")) > 15, (wrong, got.count("several"), want.count("stop gained")))
    p = r.pair
    check(f"strand {strand}: the number of new stop codons is in results.json and summary.tsv", p["byEffect"][3] == got.count("stop gained") and r.value("pair AB", "effect_stop_gained") == str(p["byEffect"][3]), p["byEffect"])

g = gene(400)
for strand in "+-":
    side = turn if strand == "-" else lambda s: s
    around = lambda s: side(gaps[0] + dna_left + s + dna_right + gaps[1])
    dna_left, dna_right = "".join(between() + gene(150) for _ in range(12)) + STOPS, STOPS + "".join(between() + gene(150) for _ in range(12))
    cases = {"30,000 bases inside a gene": (g[:600] + dna(30000) + g[600:], "stop gained"),
             "a deletion of the start codon": (g[3:] if g[3:6] not in STARTS else g[6:], "start codon"),
             "a deletion of the stop codon": (g[:-3], "stop lost"),
             "a stop codon in front of the old one": (g[:-3] + "TAG" + g[-3:], "in-frame indel")}
    for name, (changed, effect) in cases.items():
        r = run(around(g), around(changed))
        found = [v["effect"] for v in r.table["variants"]]
        check(f"{name}, strand {strand}: {effect}", len(found) == 1 and found[0] in (effect, "gene cut or lost" if "deletion" in name else effect), [(v["type"], v["a_pos"], v["a_pos_last"], v["length"], v["effect"]) for v in r.table["variants"]])
at = 3 * 57
r = run(around(g), around(g[:at] + "GCTTAA" + g[at:]))
v = r.table["variants"][0]
check("an indel with a stop codon: the table shows where the protein ends", v["codon"] == str(len(translate(g[:at] + "GCTTAA")) + 1) and v["aa_to"] == "stop" and v["aa_from"] == "-", v)

# ---------------------------------------------------------------- tables

genes = [gene(200) for _ in range(12)]
changed, want = [], []
for g in genes:
    n = R.randint(5, 190)
    codon = R.choice([c for c in SENSE if AMINO[c] != AMINO[g[3 * n:3 * n + 3]] and sum(x != y for x, y in zip(c, g[3 * n:3 * n + 3])) == 1])
    changed.append(g[:3 * n] + codon + g[3 * n + 3:])
    want.append((str(n + 1), THREE[AMINO[g[3 * n:3 * n + 3]]], THREE[AMINO[codon]], "200"))
gaps = [between() for _ in range(13)]
x, y = ("".join(p + q for p, q in zip(gaps, gs)) + gaps[-1] for gs in (genes, changed))
fastq = "".join(f"@{i}\n{x[p:p + 100]}\n+\n{'I' * 100}\n" for i, p in enumerate(range(0, len(x) - 99, 5)))
r = run(x, y, reads={"--reads-a": fastq})
rows = r.table["variants"]
check("variants.tsv: codon, amino acids and protein length", [tuple(v[k] for k in ("codon", "aa_from", "aa_to", "protein_length")) for v in rows] == want, (rows[:1], want))
check("variants.tsv: the reads of each allele", all(10 <= float(v.get("reads_a_own", 0)) <= 20 and v["reads_a_other"] == "0" and v["reads_b_own"] == v["reads_b_other"] == "-" for v in rows), rows[:2])
check("VCF: the change of the amino acid, with its own key", re.findall(r"AACHANGE=([^;\s]+)", r.vcf["AB"]) == [f"{p}{n}{q}" for n, p, q, _ in want] and "##INFO=<ID=AACHANGE," in r.vcf["AB"], r.vcf["AB"][-300:])
check("summary.tsv: no row for a flag that SNPs never get", r.value("pair AB", "snps_homopolymer") is None and r.value("pair AB", "indels_homopolymer") == "0")
check("the share of bases in genes", abs(r.json["genomes"][0]["coding"] - 12 * 603 / len(x)) < 1e-12 and r.value("genome A", "bases_in_genes") is not None, r.json["genomes"][0]["coding"])
check("summary.tsv: length and GC content of each contig", r.value("contig 1 of genome B", "length") == str(len(y)) and r.value("contig 1 of genome B", "gc") is not None)

FIRST = {"R": "A", "Y": "C", "K": "G", "M": "A"}
g = dna(20000)
g = g[:5000] + "GCRACGTTGCY" + g[5011:12000] + "GCKACGTTGCM" + g[12011:]
b = g[:5004] + g[5008:12000] + "GCKACGTRCATTGCM" + g[12011:]
concrete = "".join(FIRST.get(c, c) for c in g)
for name, x, y in (("+", g, b), ("-", g, turn(b))):
    text = run(x, y).vcf["AB"]
    records = [l.split("\t") for l in text.splitlines() if l and l[0] != "#"]
    fits = all(concrete[int(v[1]) - 1:][:len(v[3])] == v[3] and set(v[3] + v[4]) <= set("ACGT") for v in records)
    changed = concrete
    for v in reversed(records):
        changed = changed[:int(v[1]) - 1] + v[4] + changed[int(v[1]) - 1 + len(v[3]):]
    check(f"VCF, strand {name}: an ambiguity code becomes its first base in the alphabet", fits and len(records) == 2 and changed == "".join(FIRST.get(c, c) for c in b), records)

names = ["=1+1", "+2", "-3", "@SUM(A1)", "plain=1"]
parts = {n: dna(3000) + gene(150) + STOPS for n in names}
r = run(parts, {n + "x": snps(s, [1500]) for n, s in parts.items()})
cells = {row[k] for kind in ("variants", "blocks", "proteins") for row in r.table[kind] for k in ("a_contig", "b_contig")} | {row["value"] for row in r.table["summary"] if row["name"] == "name"}
check("tables: a name that begins with = + - or @ is text, not a formula", cells >= {"'=1+1", "'+2", "'-3", "'@SUM(A1)", "plain=1", "'=1+1x"} and not any(c[:1] in "=+-@" for c in cells), cells)

# ---------------------------------------------------------------- genetic code, and the published limits

genes = [gene(300) for _ in range(40)]
code4 = [g[:3] + "".join("TGA" if R.random() < .05 or c == "TGG" else c for c in re.findall("...", g[3:-3])) + "TAA" for g in genes]
x, y = ("".join(between() + g for g in gs) + between() for gs in (genes, code4))
r = run(x, y)
codes = [w["text"] for w in r.json["warnings"] if w["code"] == "genetic_code"]
check("a genome with genetic code 4 gives a warning, a genome with code 11 does not", len(codes) == 1 and codes[0].startswith("Genome B") and "code 4" in codes[0], r.json["warnings"])

data = json.loads(re.search(r'<script[^>]*id="?data-settings"?[^>]*>(.*?)</script>', r.html, re.S)[1])
limit = next(l for l in data["limits"] if l["name"] == "genusAai")
check("the AAI of a genus is the limit of the cited paper", limit["value"] == 60 and "60% to 85%" in limit["text"], limit)
check("the report says which genetic code it uses", any(s["name"] == "geneticCode" and s["value"] == 11 and "Mycoplasma" in s["why"] for s in data["settings"]))

print("\nAll passed." if not bad else f"\n{bad} FAILED.")
sys.exit(1 if bad else 0)
