#!/usr/bin/env python3
"""Small genomes with a known answer, for all parts of 3GZ: positions, strands, codons, k-mers, warnings, three genomes, reads, tables, VCF, report.
    python3 tests/known_answers.py [--engine COMMAND] [--seed N]

Why this file exists: we put realistic mistakes into copies of the engine, for example "the position on the other strand is one too high" or
"one read file counts twice". Many of these mistakes were noticed by no test, or only by the frozen checksums of same_result.py. But a checksum
cannot say what is wrong, and "same_result.py --write" would accept the mistake. tests/README.md has the list of what is tested.

So here every number is calculated a second time, in Python, from the definition in docs/CONTRACT.md or in the summary table. No expected value
comes from 3GZ. The genomes are random, and --seed makes other ones: the answers must be right for every seed. About 10 seconds."""
import base64
import collections
import csv
import glob
import gzip
import itertools
import json
import math
import os
import random
import re
import statistics
import subprocess
import sys
import tempfile
import time

import built

ARG = built.options(__doc__, ("--seed", {"type": int, "default": 1, "help": "make other random genomes"}))
R = random.Random(ARG.seed)
START = time.time()
bad = 0

K = 21                                                       # length of a word (k-mer)
WINDOW = 1000                                                # bp
TURN = str.maketrans("ACGTN", "TGCAN")
# The genetic code 11 of the NCBI, in its own order: the first base changes slowest, T C A G
CODE = dict(zip(("".join(c) for c in itertools.product("TCAG", repeat=3)), "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
         "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val", "*": "stop"}
STARTS = ("ATG", "GTG", "TTG")
PARTNER = {"A": "G", "G": "A", "C": "T", "T": "C"}           # a transition changes a base into its partner
TRANSITIONS = {x + y for x, y in PARTNER.items()}
STOPS = "CTAGCTAGCTAG"                                       # a stop codon in all six reading frames


def check(name, wrong, count=""):
    """wrong = a list of messages. An empty list is a PASS."""
    global bad
    bad += bool(wrong)
    print(("FAIL  " if wrong else "PASS  ") + name + (f"  [{count}]" if count and not wrong else "") + "".join("\n        " + str(w)[:400] for w in wrong[:6]), flush=True)


def compare(pairs):
    """pairs = (name, found, expected). Decimal numbers may differ in the 9th digit."""
    def same(x, y):
        if isinstance(x, (list, tuple)) and isinstance(y, (list, tuple)):
            return len(x) == len(y) and all(map(same, x, y))
        if isinstance(x, bool) or isinstance(y, bool) or not isinstance(x, (int, float)) or not isinstance(y, (int, float)):
            return x == y
        return math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-9)
    return [f"{name}: 3GZ says {str(x)[:150]}, the right answer is {str(y)[:150]}" for name, x, y in pairs if not same(x, y)]


def sentence(name, pattern, text, *expected):
    """The numbers in a sentence of the conclusion. If the sentence is not there, this is a FAIL too: a test that tests nothing must not say PASS."""
    found = re.search(pattern, text)
    if not found:
        return [f"{name}: this sentence is not there: {pattern} - the text is: {text[:200]}"]
    return compare([(name, [float(x.replace(",", "")) for x in found.groups()], list(expected))])


# ---------------------------------------------------------------- DNA

def dna(n):
    return "".join(R.choices("ACGT", k=n))


def turn(s):
    """The other strand."""
    return s[::-1].translate(TURN)


def other(c):
    return R.choice([x for x in "ACGT" if x != c])


def edit(s, changes):
    """changes = (place, lost, new), sorted. At this place, the bases "lost" become "new". Returns the new sequence, and the place of each change in it."""
    out, at, length, places = [], 0, 0, []
    for place, lost, new in changes:
        assert place >= at and s[place:place + len(lost)] == lost
        out += [s[at:place], new]
        length += place - at
        places.append(length)
        length += len(new)
        at = place + len(lost)
    return "".join(out) + s[at:], places


def snp(s, p):
    return p, s[p], other(s[p])


def lost(s, p, n):
    """A deletion of n bases. The place moves until no other place gives the same sequence."""
    while s[p - 1] == s[p + n - 1] or s[p] == s[p + n]:
        p += 1
    return p, s[p:p + n], ""


def extra(s, p, n):
    """An insertion of n bases in front of place p, that can stand only there."""
    new = dna(n)
    while new[-1] == s[p - 1] or new[0] == s[p]:
        new = dna(n)
    return p, "", new


def words(contigs):
    """All 21-mers, with their number. A 21-mer and its reverse complement are one word. Words with an N do not count."""
    out = collections.Counter()
    for s in contigs:
        t, n = turn(s), len(s)
        for i in range(n - K + 1):
            w = s[i:i + K]
            if "N" not in w:
                out[min(w, t[n - i - K:n - i])] += 1
    return out


def word_at(s, i):
    return min(s[i:i + K], turn(s[i:i + K]))


# ---------------------------------------------------------------- 3GZ

class Result:
    def __init__(self, folder, done):
        read = lambda name: open(os.path.join(folder, name), encoding="utf-8", newline="").read()
        self.json, self.stdout, self.stderr = json.loads(read("o.json")), done.stdout, done.stderr
        table = lambda name: list(csv.DictReader(read(f"o.{name}.tsv").splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE))
        self.variants, self.blocks, self.segments, self.proteins = map(table, ("variants", "blocks", "segments", "proteins"))
        self.summary = {(row["scope"], row["name"]): row["value"] for row in table("summary")}
        self.vcf = {f[2:4]: read(f) for f in os.listdir(folder) if f.endswith(".vcf")}
        self.html = read("o.html")
        self.warnings = [w["code"] for w in self.json["warnings"]]
        self.chain = {step["id"]: step for step in self.json["conclusion"]["chain"]}

    def number(self, scope, name):
        """A value of the summary table: a number, a word, or None if there is no such row."""
        text = self.summary.get((scope, name))
        try:
            return float(text)
        except (TypeError, ValueError):
            return text

    def seen(self, step):
        """What this step of the conclusion sees."""
        return " ".join(x["text"] for x in self.chain[step]["seen"])

    def reason(self, name):
        """A possible reason for the differences: is it supported, possible or unlikely, and why?"""
        return next(x for x in self.json["conclusion"]["reasons"] if x["id"] == name)


def fasta(genome):
    """A genome = one sequence, or a dictionary {name of the contig: sequence}."""
    return "".join(f">{name}\n{s}\n" for name, s in ({"one": genome} if isinstance(genome, str) else genome).items())


def run(*genomes, reads=None, threads=4):
    """reads = {"a": [content of a FASTQ file, ...]}. A content of type bytes is written as it is."""
    csv.field_size_limit(1 << 30)
    with tempfile.TemporaryDirectory(prefix="3GZ ") as folder:
        def write(name, content):
            with open(os.path.join(folder, name), "wb") as f:
                f.write(content if isinstance(content, bytes) else content.encode())
            return os.path.join(folder, name)
        args = [write(f"{'abc'[i]}.fna", fasta(g)) for i, g in enumerate(genomes)]
        for letter, files in (reads or {}).items():
            for i, text in enumerate(files):
                args += [f"--reads-{letter}", write(f"{letter}{i}.fq", text)]
        at = os.path.join(folder, "o")
        done = subprocess.run([*ARG.engine, *args, "--threads", str(threads), "--json", at + ".json", "--tsv", at, "--vcf", at, "--html", at + ".html"],
                              capture_output=True, text=True, encoding="utf-8")
        if done.returncode:
            raise RuntimeError(f"exit code {done.returncode}: {done.stderr[:500]}")
        return Result(folder, done)


# ---------------------------------------------------------------- one genome: composition and words

def z_scores(contigs):
    """Teeling et al. 2004: how much more often is a word of 4 bases there than its two words of 3 bases suggest? Counted on both strands."""
    n = collections.Counter()
    for s in contigs:
        for part in s.split("N"):
            for strand in (part, turn(part)):
                for size in (2, 3, 4):
                    n.update(strand[i:i + size] for i in range(len(strand) - size + 1))
    out = []
    for w in map("".join, itertools.product("ACGT", repeat=4)):
        left, right, middle = n[w[:3]], n[w[1:]], n[w[1:3]]
        expected = left * right / middle if middle else 0
        variance = expected * (middle - left) * (middle - right) / middle ** 2 if middle else 0
        out.append((n[w] - expected) / math.sqrt(variance) if variance > 0 else 0)
    return out


def two_digits(x, y):
    """x / y in percent, with two decimals. An exact half goes up."""
    return (20000 * x + y) // (2 * y) / 100


def test_words():
    repeat = dna(700)
    first, second = dna(4300) + repeat + dna(4000), dna(1500) + repeat + dna(1800)
    first = first[:3100] + "N" * 60 + first[3160:3990] + "N" + first[3991:]
    change = lambda s, step: edit(s, [snp(s, p) for p in range(77, len(s) - 30, step) if s[p] != "N"])[0]
    genomes = [{"a1": first, "a2": second}, {"b1": change(first, 211) + dna(900), "b2": change(second, 173)}, {"c1": turn(change(first, 97)), "c2": dna(1200) + repeat}]
    r = run(*genomes)
    sets, wrong = [], []
    for i, genome in enumerate(genomes):
        g, contigs, scope = r.json["genomes"][i], list(genome.values()), f"genome {'ABC'[i]}"
        count = words(contigs)
        sets.append(set(count))
        whole = "".join(contigs)
        known = len(whole) - whole.count("N")
        gc = whole.count("G") + whole.count("C")
        once = 0                                             # bases that lie in at least one word that the genome has only once
        for s in contigs:
            covered = [False] * len(s)
            for p in range(len(s) - K + 1):
                if "N" not in s[p:p + K] and count[word_at(s, p)] == 1:
                    covered[p:p + K] = [True] * K
            once += sum(covered)
        windows = [s[p:p + WINDOW] for s in contigs for p in range(0, len(s), WINDOW)]
        track = [two_digits(w.count("G") + w.count("C"), len(w) - w.count("N")) if w.strip("N") else None for w in windows]
        wrong += compare([(f"{scope}, length", g["length"], len(whole)), (f"{scope}, unknown", g["unknown"], whole.count("N")), (f"{scope}, letters", g["count"], [whole.count(c) for c in "ACGT"]),
                          (f"{scope}, GC", g["gc"], 100 * gc / known), (f"{scope}, GC in the summary", r.number(scope, "gc"), 100 * gc / known),
                          (f"{scope}, GC of each contig", [c["gc"] for c in g["contigs"]], [100 * (s.count("G") + s.count("C")) / (len(s) - s.count("N")) for s in contigs]),
                          (f"{scope}, GC of each window", g["gcTrack"], track), (f"{scope}, different words", g["distinctKmers"], len(count)), (f"{scope}, all words", g["totalKmers"], sum(count.values())),
                          (f"{scope}, repeated part", g["repeated"], 1 - once / known), (f"{scope}, repeated part in the summary", r.number(scope, "repeated"), 100 - 100 * once / known)])
    check("one genome: letters, GC content, windows, words and repeats", wrong, "3 genomes with N, repeats and two contigs")
    only = lambda letters: len(set.intersection(*(sets["ABC".index(x)] for x in letters)) - set().union(*(s for x, s in zip("ABC", sets) if x not in letters)))
    wrong = compare([(f"words that are only in {x}", r.json["sharing"][x], only(x)) for x in ("A", "B", "C", "AB", "AC", "BC", "ABC")] + [(f"the same in the summary, {x}", r.number("all", f"kmers_{x}"), only(x)) for x in ("C", "BC")])
    z = [z_scores(g.values()) for g in genomes]
    for x, y in ((0, 1), (0, 2), (1, 2)):
        name = "ABC"[x] + "ABC"[y]
        p, scope, both = r.json["pairs"][name], f"pair {name}", len(sets[x] & sets[y])
        j = both / len(sets[x] | sets[y])
        mash = -math.log(2 * j / (1 + j)) / K                # Ondov et al. 2016
        in_y, in_x = both / len(sets[x]), both / len(sets[y])
        wrong += compare([(f"{name}, shared words", p["sharedKmers"], both), (f"{name}, Jaccard index", p["jaccard"], j), (f"{name}, Mash distance", p["mash"], mash), (f"{name}, Mash identity", p["mashIdentity"], 100 - 100 * mash),
                          (f"{name}, words of the first genome in the second one", p["containA"], in_y), (f"{name}, words of the second genome in the first one", p["containB"], in_x),
                          (f"{name}, identity from the smaller set", p["containIdentity"], 100 * max(in_x, in_y) ** (1 / K)), (f"{name}, tetranucleotides", p["tetra"], statistics.correlation(z[x], z[y])),
                          (f"{name}, summary, first in second", r.number(scope, f"kmers_of_{name[0]}_in_{name[1]}"), 100 * in_y), (f"{name}, summary, second in first", r.number(scope, f"kmers_of_{name[1]}_in_{name[0]}"), 100 * in_x),
                          (f"{name}, difference in GC", r.number(scope, "gc_difference"), abs(r.json["genomes"][x]["gc"] - r.json["genomes"][y]["gc"]))])
        text = next(x["text"] for x in r.chain["kmers"]["seen"] if x["who"] == name)
        wrong += sentence(f"{name}, the sentence about words", rf"([\d,]+) different 21-mers are in both genomes: ([\d.]+)% of those of {name[0]} and ([\d.]+)% of those of {name[1]}", text, both, float(f"{100 * in_y:.2f}"), float(f"{100 * in_x:.2f}"))
    check("three genomes: shared words, Mash distance, containment, tetranucleotides", wrong, "all seven groups of words, three pairs")


def test_n50():
    cases = {"half of the genome is exactly in the longest contig": ((20000, 50000, 10000, 20000), 50000), "an odd length": ((2001, 5000, 3000), 3000), "one contig": ((3000,), 3000),
             "equal contigs": ((2000,) * 5, 2000)}
    wrong = []
    for name, (lengths, n50) in cases.items():
        genome = {f"c{i}": dna(n) for i, n in enumerate(lengths)}
        r = run(genome, dna(1500))
        wrong += compare([(name, [r.json["genomes"][0]["n50"], r.number("genome A", "n50")], [n50, n50])])
    check("N50: half of the bases are in contigs of this length or longer", wrong, f"{len(cases)} assemblies")


# ---------------------------------------------------------------- the same sequence, ANI and mode

def test_same_sequence():
    chromosome, plasmid = dna(9000), dna(3000)
    genome = {"c": chromosome, "p": plasmid}
    changed = edit(chromosome, [snp(chromosome, 5000)])[0]
    cases = {"the same sequence": (genome, True, True), "other names and other lines": ({"x": chromosome, "y": plasmid}, True, True), "the circle starts at another point": ({"c": chromosome[4000:] + chromosome[:4000], "p": plasmid}, False, True),
             "the other strand": ({"c": turn(chromosome), "p": plasmid}, False, True), "another order of the contigs": ({"p": plasmid, "c": chromosome}, False, True),
             "all three": ({"p": turn(plasmid[100:] + plasmid[:100]), "c": turn(chromosome)}, False, True), "one SNP": ({"c": changed, "p": plasmid}, False, False), "one base less": ({"c": chromosome[:-1], "p": plasmid}, False, False)}
    wrong = []
    for name, (b, letters, circle) in cases.items():
        r = run(genome, b)
        p, yes = r.json["pairs"]["AB"], {True: "yes", False: "no"}
        wrong += compare([(f"{name}: the same letters", [p["sameLetters"], r.number("pair AB", "same_sequence")], [letters, yes[letters]]), (f"{name}: the same circle", [p["sameCircle"], r.number("pair AB", "same_circle")], [circle, yes[circle]]),
                          (f"{name}: the same SHA-256", r.number("genome A", "sha256") == r.number("genome B", "sha256"), letters)])
    check("two equal genomes are called identical, and only they", wrong, f"{len(cases)} cases")


def test_ani():
    a = dna(10000)
    places = sorted(R.sample([p for p in range(100, 9900, 40) if not 3950 < p < 4000 and not 5000 <= p < 5050], 30))
    b = edit(a, [snp(a, p) for p in places])[0]              # none next to the N: where the similarity ends, 3GZ does not list a SNP
    b = b[:4000] + "N" * 1000 + b[5000:]
    snps = sum(not 4000 <= p < 5000 for p in places)
    r = run(a, b)
    p, share = r.json["pairs"]["AB"], snps / 9000
    wrong = compare([("SNPs", p["snps"], snps), ("pairs with an unknown letter", p["unknownPairs"], 1000), ("ANI", [p["ani"], r.number("pair AB", "ani")], [100 - 100 * share] * 2), ("aligned part", p["afB"], 1), ("SNPs per 1,000 bases", r.number("pair AB", "snps_per_1000"), 1000 * share),
                     ("Jukes-Cantor distance", [p["distanceJC"], r.number("pair AB", "jukes_cantor_distance")], [-3 / 4 * math.log(1 - 4 / 3 * share)] * 2),
                     ("the five groups of bases in A", [p["ledgerA"][k] for k in ("same", "snp", "unknown", "indel", "unaligned")], [9000 - snps, snps, 1000, 0, 0])])
    check("ANI: an unknown letter (N) is no match and no difference", wrong, f"1,000 N, {snps} SNPs, ANI {100 - 100 * share:.4f}%")
    wrong = []
    for percent, mode in ((4, "letters"), (8, "letters"), (12, "caution"), (17, "caution"), (35, "proteins")):
        n = 30000
        far = edit(a := dna(n), [snp(a, p) for p in sorted(R.sample(range(n), n * percent // 100))])[0]
        r = run(a, far)
        p = r.json["pairs"]["AB"]
        wrong += compare([(f"{percent}% of the bases changed, mode", [p["mode"], r.number("pair AB", "mode")], [mode, mode]), (f"{percent}%: is there a list of SNPs", bool(r.variants), mode != "proteins"), (f"{percent}%: is there an ANI", p["ani"] is not None, mode != "proteins")])
        if mode != "proteins" and abs(p["ani"] - (100 - percent)) > 1:
            wrong.append(f"{percent}% changed, but the ANI is {p['ani']}")
    check("mode: letters down to 90%, caution down to 80%, then only proteins", wrong, "4%, 8%, 12%, 17% and 35% changed")
    whole = {"c": no_genes(8000)}
    r = run(whole, {"c": whole["c"].replace("T", "U")})
    p = r.json["pairs"]["AB"]
    check("RNA: the letter U is a T", compare([("SNPs, ANI, aligned part, the same letters", [p["snps"], p["ani"], p["afA"], p["afB"], p["sameLetters"]], [0, 100, 1, 1, True]), ("warnings", r.warnings, ["rna"])]))


# ---------------------------------------------------------------- warnings

def fastq(reads, quality=None, line_end="\n"):
    return "".join(f"@{i}{line_end}{s}{line_end}+{line_end}{quality[i] if quality else 'I' * len(s)}{line_end}" for i, s in enumerate(reads))


def tiles(s, length, step):
    """Reads that cover a sequence evenly, from both strands: (length - 20) / step reads for each 21-mer, but fewer at the two ends."""
    return [turn(s[p:p + length]) if i % 2 else s[p:p + length] for i, p in enumerate(range(0, len(s) - length + 1, step))]


def codon(*without):
    return R.choice([c for c, a in CODE.items() if a != "*" and c not in without])


def gene(codons, start="ATG", stop="TAA", inner_starts=True):
    return start + "".join(codon(*(() if inner_starts else STARTS)) for _ in range(codons - 1)) + stop


def shadow(g):
    """The longest row of codons without a stop codon in the five other reading frames of a gene."""
    out = 0
    for strand in (g, turn(g)):
        for frame in range(3):
            if strand is g and frame == 0:
                continue
            row = 0
            for i in range(frame, len(g) - 2, 3):
                row = 0 if CODE[strand[i:i + 3]] == "*" else row + 1
                out = max(out, row)
    return out


def quiet_gene(codons, *args):
    """A gene that has no second gene in its other reading frames."""
    while True:
        g = gene(codons, *args, inner_starts=False)
        if shadow(g) < min(codons, 99) - 9:
            return g


def no_genes(n):
    """DNA without any long reading frame, so 3GZ can say nothing about its genetic code."""
    return "".join(dna(188) + STOPS for _ in range(n // 200))


def between():
    return STOPS + dna(R.randint(40, 70)) + STOPS


def test_warnings():
    g = no_genes(6000)
    a = g[:3000] + "N" * 300 + g[3300:]                      # exactly 5% unknown letters: no warning
    more = g[:3000] + "N" * 301 + g[3301:]
    good, weak = tiles(g, 120, 10), tiles(g, 110, 10)        # a word has 10 reads, or 9
    genes = {f"g{i}": gene(R.randint(20, 40), R.choice(STARTS), R.choice(("TAA", "TAG", "TGA"))) for i in range(150)}
    turned = {k: turn(s) for k, s in genes.items()}
    lost_part = tiles(g[:5000], 120, 5)
    cut = f">one\n{g[:3000]}>two\n{g[3000:]}\n".encode()
    # name: (genome B, reads of B, the warnings that must be there, and words that one of them must have)
    cases = {"nothing special": (g, None, [], ""), "exactly 5% N": (a, None, [], ""), "more than 5% N": (more, None, ["many_n"], "5.0%"), "10% N": (g[:600] + "N" * 600 + g[1200:], None, ["many_n"], "10.0%"),
             "one record without sequence": ({"x": g, "empty": ""}, None, ["empty_contig"], "1 record has no sequence"), "three records without sequence": ({"0": "", "x": g, "1": "", "2": ""}, None, ["empty_contig"], "3 records have no sequence"),
             "a list of genes": (genes, None, ["genes_only"], ".fna"), "150 pieces that are no genes": (turned, None, [], ""), "1,000 contigs": ({f"c{i}": dna(30) for i in range(1000)}, None, [], ""),
             "1,001 contigs": ({f"c{i}": dna(30) for i in range(1001)}, None, ["many_contigs"], "1001 contigs"), "a header in the middle of a line": (cut, None, ["header_in_line"], '1 ">" is'),
             "two contigs with one name": (f">x\n{g[:3000]}\n>x\n{g[3000:]}\n".encode(), None, ["duplicate_name"], "1 contig has a name"), "reads with 10x": (g, good, [], ""), "reads with less than 10x": (g, weak, ["low_depth"], "only 9"),
             "a sixth of the assembly is not in the reads": (g, lost_part, ["reads_do_not_fit"], "of the assembly is not in the reads")}
    wrong = []
    for name, (b, reads, codes, text) in cases.items():
        with tempfile.TemporaryDirectory() as folder:        # some of these files cannot be written by run()
            files = [os.path.join(folder, x) for x in ("a.fna", "b.fna", "b.fq", "o.json")]
            for file, content in zip(files, (fasta(g), b if isinstance(b, bytes) else fasta(b), fastq(reads or []))):
                with open(file, "wb") as f:
                    f.write(content if isinstance(content, bytes) else content.encode())
            done = subprocess.run([*ARG.engine, *files[:2], *(["--reads-b", files[2]] if reads else []), "--threads", "2", "--quiet", "--json", files[3]], capture_output=True, text=True, encoding="utf-8")
            with open(files[3], encoding="utf-8") as f:
                found = json.load(f)["warnings"]
            lines = [line for line in done.stderr.splitlines() if line.startswith("WARNING ")]
            wrong += compare([(name, [w["code"] for w in found], codes), (f"{name}: lines in the terminal", len(lines), len(codes))])
            if text not in " ".join(w["text"] for w in found) or text not in done.stderr:
                wrong.append(f'{name}: no warning has the words "{text}": {done.stderr[:300]}')
    check("warnings: each one is there, and only where it must be", wrong, f"{len(cases)} files")
    engine, tests = "", ""
    for pattern in ("engine/*.cpp", "tests/*.py"):
        for path in glob.glob(os.path.join(built.ROOT, *pattern.split("/"))):
            with open(path, encoding="utf-8") as f:
                engine, tests = (engine + f.read(), tests) if pattern.startswith("engine") else (engine, tests + f.read())
    codes = set(re.findall(r'(?:warnings(?:\[\w+\])?\.push_back\(\{|\bwarn\()\s*"(\w+)"', engine))
    check("every warning code of the engine is in at least one test", [f"no test names the warning {c}" for c in sorted(codes) if not re.search(rf"\b{c}\b", tests)] if len(codes) > 9 else [f"only these codes were found: {codes}"], f"{len(codes)} codes")


# ---------------------------------------------------------------- positions, on both strands

def rows_of(contig, s, name_b, b_length, strand, changes, places):
    """The rows of variants.tsv for these changes: contig, position, type, bases, contig and position in B, strand.
    b_pos of a deletion = the base of B that stands opposite the base before the deletion. b_pos of an insertion = its lowest position on the forward strand."""
    out = []
    for (p, gone, new), q in zip(changes, places):           # p = place in A, q = place in B, read in the direction of A
        kind = "SNP" if gone and new else "DEL" if gone else "INS"
        first, last = {"SNP": (q, q), "DEL": (q - 1, q - 1), "INS": (q, q + len(new) - 1)}[kind]
        out.append((contig, str(p + (kind != "INS")), kind, gone or "-", new or "-", name_b, str(first + 1 if strand == "+" else b_length - last), strand))
    return out


def test_positions():
    a, b, want = {}, {}, []
    for number, (n, strand) in enumerate(((9000, "+"), (8000, "-"), (3000, "+"), (4000, "-"))):
        s = dna(n)
        kinds = [snp, snp, *(lambda s, p, n=n: lost(s, p, n) for n in (1, 2, 5, 30)), *(lambda s, p, n=n: extra(s, p, n) for n in (1, 3, 4, 40))]
        R.shuffle(kinds)
        step = (n - 700) // 14
        changes = [kind(s, 300 + i * step + R.randint(0, 40)) for i, kind in enumerate(kinds + [snp] * 4)]
        new, places = edit(s, changes)
        name = f"contig{number}"
        a[name], b[name + "b"] = s, new if strand == "+" else turn(new)
        want += rows_of(name, s, name + "b", len(new), strand, changes, places)
    b = dict(reversed(b.items()))                            # another order of the contigs, so the places are different too
    r = run(a, b)
    columns = ("a_contig", "a_pos", "type", "ref", "alt", "b_contig", "b_pos", "strand")
    found = [tuple(v[c] for c in columns) for v in r.variants]
    wrong = [f"3GZ has {x}, the right row is {y}" for x, y in zip(found, want) if x != y] + ([f"{len(found)} rows, expected {len(want)}"] if len(found) != len(want) else [])
    check("variants.tsv: the place of each change in both genomes, on both strands", wrong, f"{len(want)} changes")
    check("... each indel can stand only at one place, so a_pos_last = a_pos", [v for v in r.variants if v["a_pos_last"] != v["a_pos"]][:3])
    counts, letters = collections.Counter(row[2] for row in want), collections.Counter((row[3], row[4]) for row in want if row[2] == "SNP")
    p, scope = r.json["pairs"]["AB"], "pair AB"
    bases = lambda kind: sum(max(len(row[3]), len(row[4])) for row in want if row[2] == kind)
    transitions = sum(n for (x, y), n in letters.items() if x + y in TRANSITIONS)
    lengths = collections.Counter((len(row[4]) if row[2] == "INS" else -len(row[3])) for row in want if row[2] != "SNP")
    total_a, total_b, partners = sum(map(len, a.values())), sum(map(len, b.values())), sum(map(len, a.values())) - bases("DEL")
    wrong = compare([("SNPs", p["snps"], counts["SNP"]), ("insertions and deletions", [r.number(scope, x) for x in ("insertions", "deletions", "inserted_bases", "deleted_bases")], [counts["INS"], counts["DEL"], bases("INS"), bases("DEL")]),
                     ("transitions and transversions", [p["transitions"], p["transversions"], r.number(scope, "ts_tv")], [transitions, counts["SNP"] - transitions, transitions / max(1, counts["SNP"] - transitions)]),
                     ("lengths of the indels", p["indelLengths"], {f"{n:+d}": k for n, k in lengths.items()}), ("the difference of the lengths", r.number(scope, "length_difference"), abs(total_a - total_b)),
                     ("the aligned part of each genome", [r.number(scope, "aligned_part_A"), r.number(scope, "aligned_part_B"), p["afA"], p["afB"]], [100 * partners / total_a, 100 * partners / total_b, partners / total_a, partners / total_b]),
                     ("the groups of bases in B", [r.number(scope, f"bases_{x}_B") for x in ("same", "different", "unknown", "in_indels", "unaligned")], [partners - counts["SNP"], counts["SNP"], 0, bases("INS"), 0])]
                    + [(f"SNPs from {x} to {y}", r.number(scope, f"snps_{x}_to_{y}"), letters[x, y]) for x in "ACGT" for y in "ACGT" if x != y])
    check("the counts of these changes in results.json and summary.tsv", wrong, "SNPs by letter, indels by length, aligned parts")
    # VCF: the same places, but an indel has the base before it
    records = [line.split("\t") for line in r.vcf["AB"].splitlines() if line and line[0] != "#"]
    wrong = []
    for v, row in zip(records, want):
        contig, place, kind, gone, new, name_b, b_place, strand = row
        before = "" if kind == "SNP" else a[contig][int(place) - (1 if kind == "INS" else 2)]
        info = dict(x.split("=") for x in v[7].split(";"))
        wrong += compare([(f"{contig}:{place}", (v[0], int(v[1]), v[3], v[4]), (contig, int(place) - (kind == "DEL"), before + gone.strip("-"), before + new.strip("-"))), (f"{contig}:{place}, place in B", (info["B_CONTIG"], info["B_POS"], info["B_STRAND"], info["TYPE"]), (name_b, b_place, strand, kind))])
    check("VCF: the same changes at the same places", wrong + ([] if len(records) == len(want) else [f"{len(records)} records, expected {len(want)}"]), f"{len(records)} records")
    windows, snps, indels, offsets = [], [], [], []
    for name, s in a.items():
        marks = [1] * len(s)
        offsets.append(len(snps))
        snps += [0] * -(-len(s) // WINDOW); indels += [0] * -(-len(s) // WINDOW)
        for contig, place, kind, gone, *_ in want:
            if contig != name:
                continue
            at = int(place) - 1
            (snps if kind == "SNP" else indels)[offsets[-1] + at // WINDOW] += 1
            if kind == "DEL":
                marks[at:at + len(gone)] = [0] * len(gone)
        windows += [sum(marks[i:i + WINDOW]) for i in range(0, len(s), WINDOW)]
    check("SNPs, indels and aligned bases in windows of 1,000 bases, contig by contig", compare([("offsets", p["windows"]["offsets"], offsets), ("SNPs", p["windows"]["snps"], snps), ("indels", p["windows"]["indels"], indels), ("aligned", p["windows"]["aligned"], windows),
          ("windows without a SNP", [r.number(scope, "windows"), r.number(scope, "windows_without_snp")], [sum(x >= 500 for x in windows), sum(x >= 500 and not y for x, y in zip(windows, snps))])]), f"{len(windows)} windows")
    report(r, a, b, want)


def report(r, a, b, want):
    """The long lists inside the HTML report. report/pack.js reads them in the same way."""
    data = json.loads(re.search(r'<script[^>]*id="data-detail"[^>]*>(.*?)</script>', r.html, re.S)[1])
    numbers = lambda text: [int.from_bytes(raw[i:i + 4], "little", signed=True) for raw in [base64.b64decode(text)] for i in range(0, len(raw), 4)]
    wrong, starts = [], []
    for g, genome in zip(data["genomes"], (a, b)):
        bits, n = base64.b64decode(g["sequence"]["bits"]), g["sequence"]["length"]
        s = ["ACGT"[bits[i >> 2] >> (i & 3) * 2 & 3] for i in range(n)]
        runs = g["sequence"]["runs"]
        for start, length, code in zip(runs[::3], runs[1::3], runs[2::3]):
            s[start:start + length] = ("N" if code == 4 else "|") * length
        starts.append({c["name"]: c["start"] for c in g["contigs"]})
        wrong += compare([(f"the bases of genome {g['label']}", "".join(s), "|" + "|".join(genome.values()) + "|")] + [(c["name"], "".join(s[c["start"]:c["start"] + c["length"]]), genome[c["name"]]) for c in g["contigs"]])
    if want is not None:
        list_, letter = data["pairs"]["AB"]["variants"], lambda code: "-" if code < 0 else "ACGT"[code]
        rows = list(zip(*(numbers(list_[x]) for x in ("type", "a", "b", "ref", "alt"))))
        right = [(("SNP", "INS", "DEL").index(kind), starts[0][contig] + int(p) - 1, starts[1][name] + int(q) - 1, gone if kind == "SNP" else "-", new if kind == "SNP" else "-") for contig, p, kind, gone, new, name, q, _ in want]
        wrong += compare([(f"row {i + 1}", (*x[:3], letter(x[3]), letter(x[4])), y) for i, (x, y) in enumerate(zip(rows, right))] + [("number of rows", len(rows), len(right))])
    check("the report holds the same bases" + (" and the same changes" if want is not None else ", also N"), wrong)
    return data["pairs"]["AB"]


def test_flags():
    """The limits of the flags: 100 bases from the end of a contig, 21 bases to the next change, a run of 6 equal bases."""
    a, b, want = {}, {}, {}
    def add(name, s, changes, *flags):
        a[name], want[name] = s, list(flags)
        new = edit(s, changes)[0]
        b[name] = turn(new) if len(b) % 2 else new
    for copy in (1, 2):                                      # once on each strand
        for place, flag in ((99, "contig_end"), (100, "clear"), (1900, "contig_end"), (1899, "clear")):
            add(f"end{place}.{copy}", s := dna(2000), [snp(s, place)], flag)
        for distance, flag in ((20, "cluster"), (21, "clear"), (1, "cluster")):
            add(f"near{distance}.{copy}", s := dna(1500), [snp(s, 700), snp(s, 700 + distance)], flag, flag)
        for base in "AG":
            around = "C" if base == "A" else "T"
            for length, new, flag in ((6, 5, "homopolymer"), (5, 4, "clear"), (5, 6, "homopolymer"), (4, 5, "clear")):
                s = dna(700) + around + base * length + around + dna(700)
                change = (701, base, "") if new < length else (701, "", base)
                add(f"run{base}{length}{new}.{copy}", s, [change], flag)
    r = run(a, b)
    wrong = []
    for name, flags in want.items():
        rows = [v for v in r.variants if v["a_contig"] == name]
        wrong += compare([(f"{name}: flags", [v["zone"] for v in rows], flags)])
        if name.startswith("run") and rows:                  # one base of a run of equal bases: it can be each of them
            length, new = int(name[4]), int(name[5])
            first = 702 if new < length else 701             # the first base of the run, or the base before it
            wrong += compare([(f"{name}: first and last place", (rows[0]["a_pos"], rows[0]["a_pos_last"]), (str(first), str(first + length - (new < length))))])
    flat = [f for flags in want.values() for f in flags]
    pair = r.json["pairs"]["AB"]
    wrong += compare([("differences without and with a flag", [pair["byZone"]["clear"], pair["byZone"]["flagged"]], [flat.count("clear"), len(flat) - flat.count("clear")]),
                      ("indels in a run of equal bases", r.number("pair AB", "indels_homopolymer"), flat.count("homopolymer")), ("SNPs near the end of a contig", r.number("pair AB", "snps_contig_end"), flat.count("contig_end")), ("SNPs near another change", r.number("pair AB", "snps_cluster"), flat.count("cluster"))])
    filters = [line.split("\t")[6] for line in r.vcf["AB"].splitlines() if line and line[0] != "#"]
    wrong += compare([("the FILTER column of the VCF file", filters, ["PASS" if f == "clear" else f for f in flat])])
    check("flags: 100 bases from an end, 21 bases to the next change, a run of 6", wrong, f"{len(flat)} changes at the two sides of each limit")


# ---------------------------------------------------------------- blocks and pieces

def test_blocks():
    s = list(dna(40000))
    # The bases at both sides of each cut are chosen: no block can get longer by chance, so its first and last base are certain.
    for place, two in ((8000, "CA"), (11000, "AC"), (20000, "AC"), (24000, "CG"), (33000, "GT")):
        s[place - 1:place + 1] = two
    s = "".join(s)
    inverted = s[:8000] + turn(s[8000:11000]) + s[11000:]
    b = inverted[:20000] + inverted[24000:33000] + inverted[20000:24000] + inverted[33000:]
    r = run(s, b)
    found = [tuple(x[k] for k in ("a_start", "a_end", "b_start", "b_end", "strand", "inverted", "moved", "other_contig", "matches")) for x in r.blocks]
    want = [("1", "8000", "1", "8000", "+", "no", "no", "no", "8000"), ("8001", "11000", "8001", "11000", "-", "yes", "no", "no", "3000"), ("11001", "20000", "11001", "20000", "+", "no", "no", "no", "9000"),
            ("20001", "24000", "29001", "33000", "+", "no", "yes", "no", "4000"), ("24001", "33000", "20001", "29000", "+", "no", "no", "no", "9000"), ("33001", "40000", "33001", "40000", "+", "no", "no", "no", "7000")]
    wrong = [f"3GZ has {x}, the right row is {y}" for x, y in itertools.zip_longest(found, want) if x != y]
    names = {"inverted": 1, "inverted_bases": 3000, "moved": 1, "moved_bases": 4000, "inverted_blocks": 1, "moved_blocks": 1, "blocks": 6, "only_A": 0, "only_B": 0, "divergent": 0}
    wrong += compare([(f"summary, {name}", r.number("pair AB", name), n) for name, n in names.items()])
    check("blocks: one inverted and one moved piece, in the table and in the summary", wrong, "6 blocks, to the exact base")


def test_start_point():
    wrong = []
    s = dna(12000)
    for strand in "+-":
        for cut in (3000, 7777):
            b = s[cut:] + s[:cut]
            r = run(s, b if strand == "+" else turn(b))
            # base 1 of A stands at place len - cut + 1 of the turned circle; on the other strand we count from the other end
            place = 12000 - cut + 1 if strand == "+" else cut
            notes = {n["code"]: n for n in r.json["pairs"]["AB"]["notes"]}
            wrong += compare([(f"strand {strand}, cut at {cut}: notes", sorted(notes), ["start_point"] if strand == "+" else ["reverse_strand", "start_point"]), (f"strand {strand}, cut at {cut}: base {{}} of A in B", [notes.get("start_point", {}).get(k) for k in ("firstAlignedBaseOfA", "firstBaseOfAInB")], [1, place]),
                              ("the same in the summary", [v for (scope, name), v in r.summary.items() if scope == "pair AB" and name.startswith("start_point_")], [str(place)])])
    check("a circle with another start point: the place of the first base", wrong, "2 start points, both strands")


def test_pieces():
    """Pieces of 50 bases or more: only in A, only in B, or different DNA at the same place. On both strands."""
    left, right = dna(9000), dna(9000)
    wrong = []
    contig = dna(70000)                                      # a whole contig that B does not have, but 21-mers of its first part are in B again
    for strand in "+-":
        a = left[:4000] + dna(700) + left[4000:] + dna(1200) + right
        b = left[:6000] + dna(50) + left[6000:] + dna(1500) + right[:5000] + dna(3000) + right[5000:]
        second = {"b": b if strand == "+" else turn(b)}
        r = run({"a": a, "whole": contig}, second)
        s = {(x["genome"], x["kind"]): (int(x["start"]), int(x["length"])) for x in r.segments if int(x["length"]) >= 50}
        near = lambda x, y, by: x is not None and abs(x - y) <= by
        value = lambda name: r.number("pair AB", name)
        facts = {"only in A": (value("only_A"), value("only_A_bases"), 2, 70700), "only in B": (value("only_B"), value("only_B_bases"), 2, 3050), "different DNA": (value("divergent"), value("divergent_bases"), 1, 1200)}
        wrong += [f"strand {strand}, {name}: {n} pieces with {bases} bases, expected {k} with {m}" for name, (n, bases, k, m) in facts.items() if n != k or not near(bases, m, 25)]
        if not near(s.get(("A", "divergent"), (0, 0))[0], 9701, 25) or not near(s.get(("A", "divergent"), (0, 0))[1], 1200, 25):
            wrong.append(f"strand {strand}: the two pieces with different DNA are not one place: {s}")
        whole = [x for x in r.segments if x["contig"] == "whole"]
        wrong += compare([(f"strand {strand}, a contig without a partner", [(x["start"], x["end"], x["kind"], x["kmers_in_other_genome"], x["repeated"]) for x in whole], [("1", "70000", "whole_contig", "0.000", "0.000")])])
        wrong += sentence(f"strand {strand}, the sentence about pieces", r"Only in A: (\d+) pieces? \(([\d,]+) bases\)\. Only in B: (\d+) pieces? \(([\d,]+) bases\)", r.seen("events"), *(value(x) for x in ("only_A", "only_A_bases", "only_B", "only_B_bases")))
        lines = r.stdout.splitlines()
        shares = re.search(r"aligned ([\d.]+)% of A, ([\d.]+)% of B", lines[1])
        p = r.json["pairs"]["AB"]
        wrong += compare([(f"strand {strand}, the aligned parts in the short answer", shares and shares.groups(), (f"{100 * p['aligned' + 'A'] / (len(a) + 70000):.1f}", f"{100 * p['alignedA'] / len(b):.1f}"))])
        if not near(p["alignedA"], 18000, 25):
            wrong.append(f"strand {strand}: {p['alignedA']} aligned bases, expected 18000")
    check("pieces of 50 bases or more: only in A, only in B, or replaced", wrong, "both strands, and a contig without a partner")


# ---------------------------------------------------------------- codons and proteins

def effect_of(before, after, first):
    """What does a changed codon mean? first = it is the first codon of the gene."""
    old, new = CODE[before], CODE[after]
    return "start codon" if first else "synonymous" if old == new else "stop gained" if new == "*" else "stop lost" if old == "*" else "missense"


def silent_by_chance(genes, transitions, transversions):
    """All nine changes of each codon of these genes, without the start codon: which part keeps the amino acid? Weighted by the kinds of the real SNPs."""
    codons, chance = collections.Counter(g[i:i + 3] for g in genes for i in range(3, len(g), 3)), 0
    for kind, n in ((True, transitions), (False, transversions)):
        changes = [(k, CODE[c] == CODE[c[:i] + x + c[i + 1:]]) for c, k in codons.items() for i in range(3) for x in "ACGT" if x != c[i] and (c[i] + x in TRANSITIONS) == kind]
        chance += n / (transitions + transversions) * sum(k for k, same in changes if same) / sum(k for k, _ in changes)
    return chance


def test_codons():
    """All 64 codons and all their 576 single changes, against the table of the NCBI. Then two SNPs in one codon. Genes on both strands."""
    jobs = [(c, c[:i] + x + c[i + 1:]) for c in CODE for i in range(3) for x in "ACGT" if x != c[i] and CODE[c] != "*"]
    jobs += [(c, x + y + c[2]) for c in R.sample([c for c in CODE if CODE[c] != "*"], 40) for x, y in [(other(c[0]), other(c[1]))]]
    R.shuffle(jobs)
    genes, sections = [], [jobs[i:i + 20] for i in range(0, len(jobs), 20)]
    for i, section in enumerate(sections):                   # a gene has 20 changed codons, and 11 other codons between two of them
        old = [R.choice(STARTS)] + [codon() for _ in range(12 * 20 + 11)] + [R.choice(("TAA", "TAG", "TGA"))]
        new, rows = old[:], []
        for n, (x, y) in enumerate(section):
            at = 12 * (n + 1)
            old[at], new[at] = x, y
            rows.append((at, x, y))
        if i % 6 == 0:                                       # a changed stop codon: the gene loses it
            stop = R.choice([c for c in CODE if CODE[c] != "*" and sum(p != q for p, q in zip(c, old[-1])) == 1])
            new[-1] = stop
            rows.append((len(old) - 1, old[-1], stop))
        if i % 6 in (1, 4):                                  # a changed start codon. ATG, GTG and TTG at the start are read as methionine
            new[0] = "GTG" if i % 6 == 1 and old[0] != "GTG" else old[0][:2] + R.choice("ACT")
            rows.insert(0, (0, old[0], new[0]))
        genes.append(("".join(old), "".join(new), rows, "+-"[i % 2]))
    a, b, want, effects = "", "", [], collections.Counter()
    for number, (old, new, rows, strand) in enumerate(genes):
        gap = between()
        a += gap; b += gap
        start = len(a)
        a += old if strand == "+" else turn(old); b += new if strand == "+" else turn(new)
        for at, x, y in rows if strand == "+" else reversed(rows):
            for i in (0, 1, 2) if strand == "+" else (2, 1, 0):
                if x[i] == y[i]:
                    continue
                place = start + 3 * at + i if strand == "+" else start + len(old) - 1 - 3 * at - i
                letters = (x[i], y[i]) if strand == "+" else (turn(x[i]), turn(y[i]))
                effect = effect_of(x, y, at == 0)
                effects[effect] += 1
                amino = [THREE["M" if at == 0 and c in STARTS else CODE[c]] for c in (x, y)]
                want.append((str(place + 1), *letters, effect, str(at + 1), *amino, str(len(old) // 3 - 1)))
    end = between()
    r = run(a + end, b + end)
    found = [tuple(v[c] for c in ("a_pos", "ref", "alt", "effect", "codon", "aa_from", "aa_to", "protein_length")) for v in r.variants]
    wrong = [f"3GZ has {x}, the right row is {y}" for x, y in zip(found, want) if x != y] + ([f"{len(found)} rows, expected {len(want)}"] if len(found) != len(want) else [])
    check("the genetic code: each single change of each codon, and two SNPs in one codon", wrong, f"{len(want)} SNPs in {len(genes)} genes on both strands")
    p = r.json["pairs"]["AB"]
    wrong = compare([(f"effect {name}", [r.number("pair AB", "effect_" + name.replace(" ", "_")), p["byEffect"][i]], [effects[name]] * 2) for i, name in enumerate(("outside ORFs", "synonymous", "missense", "stop gained", "stop lost", "start codon"))])
    inside = [x + y for _, _, rows, _ in genes for at, old, new in rows if at > 0 for x, y in zip(old, new) if x != y]
    transitions = sum(x in TRANSITIONS for x in inside)
    chance = silent_by_chance([old for old, *_ in genes], transitions, len(inside) - transitions)
    n = sum(effects[x] for x in ("synonymous", "missense", "stop gained", "stop lost"))
    wrong += sentence("the sentence about the amino acids", r"([\d,]+) of ([\d,]+) SNPs in genes keep the amino acid \(([\d.]+)%, by chance: about (\d+)%\)", r.seen("proteins"), effects["synonymous"], n, float(f"{100 * effects['synonymous'] / n:.1f}"), round(100 * chance))
    # The same genes with other SNPs: 60 transitions, and no transversion
    genome, starts = "", []
    for old, *_ in genes:
        genome += between()
        starts.append(len(genome))
        genome += old
    genome += between()
    places = sorted(start + p for start, (old, *_) in zip(starts, genes) for p in (R.randrange(60, 300), R.randrange(330, len(old) - 60)))
    other_genome = edit(genome, [(p, genome[p], PARTNER[genome[p]]) for p in places])[0]
    same = sum(CODE[genome[c:c + 3]] == CODE[other_genome[c:c + 3]] for start, p in ((max(x for x in starts if x <= p), p) for p in places) for c in [p - (p - start) % 3])
    r = run(genome, other_genome)
    wrong += sentence("60 transitions in genes", r"([\d,]+) of ([\d,]+) SNPs in genes keeps? the amino acid \(([\d.]+)%, by chance: about (\d+)%\)", r.seen("proteins"), same, 60, float(f"{100 * same / 60:.1f}"), round(100 * silent_by_chance([old for old, *_ in genes], 60, 0)))
    check("... and the number of each effect", wrong, ", ".join(f"{n} {name}" for name, n in effects.items()))


def test_indels_in_genes():
    """In which codon does an indel begin? Counted in the direction of the gene."""
    gene_a, wrong = quiet_gene(300), []
    changes = [(lost if i % 2 else extra)(gene_a, 60 + 100 * i + i % 3, (1, 2, 4, 5)[i // 2 % 4]) for i in range(8)]
    gene_b, _ = edit(gene_a, changes)
    want = [(str(p // 3 + 1), "frameshift", str(max(len(x), len(y)))) for p, x, y in changes]
    left, right = between() + quiet_gene(320) + between(), between() + quiet_gene(340) + between() + quiet_gene(110) + between()
    for strand in "+-":
        put = (lambda g: left + g + right) if strand == "+" else (lambda g: turn(left + g + right))
        r = run(put(gene_a), put(gene_b))
        rows = [(v["codon"], v["effect"], v["length"]) for v in r.variants]
        number = "3"                                         # the longest gene has the number 1. Here the genes have 340, 320, 300 and 110 amino acids
        in_vcf = re.findall(r";GENE=([^;\t\n]+)", r.vcf["AB"])
        wrong += compare([(f"strand {strand}: codon, effect, length", rows if strand == "+" else rows[::-1], want), (f"strand {strand}: number of the gene in variants.tsv", {v["orf"] for v in r.variants}, {number}), (f"strand {strand}: number of the gene in the VCF file", in_vcf, [number] * 8)])
    check("an indel in a gene: the number of its gene and of its codon, on both strands", wrong, "4 insertions and 4 deletions")


def test_proteins():
    """The predicted genes, their places, and the identity of each pair."""
    genes = []
    for i in range(36):
        n, g = (100, 101, 150, 200, 260, 130)[i % 6], ""
        while not g or shadow(g) > n - 9:                    # 3GZ takes the longest reading frame first: this must be the gene
            g = gene(n, STARTS[i % 3], ("TAA", "TAG", "TGA")[i // 3 % 3], inner_starts=False)
        changed = R.sample(range(10, n - 10, 4), i % 5)      # other amino acids, far from each other: no gap can give a better alignment
        h = [g[3 * k:3 * k + 3] for k in range(n + 1)]
        for k in changed:
            h[k] = R.choice([c for c in CODE if CODE[c] not in ("*", CODE[h[k]]) and c not in STARTS])
        genes.append((g, "".join(h), "+-"[i // 2 % 2], n, 100 * (n - len(changed)) / n))
    long = gene(219, inner_starts=False)[:-3] + "TGG" + gene(181, inner_starts=False)[3:]
    genes.append((long, "ATG" + long[3 * 220:], "+", 400, 100))      # B has only the last 180 codons of this gene. W (TGG) does not fit to M, the new first amino acid
    tiny = quiet_gene(99)                                    # one amino acid too short for a predicted gene
    genes.append((tiny, tiny, "+", 99, 100))
    texts, coordinates = ["", ""], [[], []]
    for i, (g, h, strand, n, _) in enumerate(genes):
        gap = between()
        if i in (3, 20, 21):                                 # B has three more genes, so the numbers of the two genomes are different
            texts[1] += gap + quiet_gene(120)
        for side, x in enumerate((g, h)):
            texts[side] += gap
            coordinates[side].append((str(len(texts[side]) + 1), str(len(texts[side]) + len(x)), strand))
            texts[side] += x if strand == "+" else turn(x)
    r = run(texts[0] + between(), texts[1] + between())
    rows = {row["a_start"]: row for row in r.proteins}
    wrong, identities = [], []
    for i, (g, h, strand, n, identity) in enumerate(genes[:-1]):
        row = rows.pop(coordinates[0][i][0], None)
        if not row:
            wrong.append(f"no pair for the gene at {coordinates[0][i]}, {n} amino acids, start codon {g[:3]}")
            continue
        wrong += compare([(f"gene {i + 1}, place in A", tuple(row[x] for x in ("a_start", "a_end", "a_strand")), coordinates[0][i]), (f"gene {i + 1}, place in B", tuple(row[x] for x in ("b_start", "b_end", "b_strand")), coordinates[1][i]),
                          (f"gene {i + 1}, amino acids", (row["a_amino_acids"], row["b_amino_acids"]), (str(n), str(len(h) // 3 - 1)))])
        coverage = 100 if n < 400 else 100 * 180 / 181       # of the shorter protein
        wrong += compare([(f"gene {i + 1}, identity and coverage", (row["identity"], row["coverage"]), (f"{identity:.4f}", f"{coverage:.2f}"))])
        identities.append(identity)
    if rows:
        wrong.append(f"there are more pairs than genes, for example {next(iter(rows.values()))}")
    p = r.json["pairs"]["AB"]
    if not wrong:
        wrong += compare([("AAI", p["aai"], statistics.fmean(identities)), ("genes of A and of B", [r.number(f"genome {x}", "predicted_proteins") for x in "AB"], [37, 40]),
                          ("proteins with a partner, in percent of A and of B", [r.number("pair AB", f"proteins_of_{x}_with_partner") for x in "AB"], [100, 100 * 37 / 40]), ("identical pairs", p["proteinsIdentical"], sum(x == 100 for x in identities))])
    check("genes of 100 codons or more, with all three start codons, on both strands", wrong, f"{len(genes) - 1} genes, and one that is too short")


# ---------------------------------------------------------------- three genomes, and reads

def spaced(n, low, high, gap):
    """n places from low to high, with at least this gap between two of them, in random order."""
    free = high - low - (n - 1) * gap
    out = [low + p + i * gap for i, p in enumerate(sorted(R.choices(range(free), k=n)))]
    R.shuffle(out)
    return out


def test_three():
    """5, 3 and 2 private SNPs, and 1 position where all three differ, in many blocks and on both strands. Then the same with reads for each genome."""
    base = {"x": dna(14000), "y": dna(9000)}
    changes = [{"x": [], "y": []} for _ in "ABC"]
    want, shape = {"oddA": 5, "oddB": 3, "oddC": 2, "allDiffer": 1}, collections.Counter()
    kinds = [0] * 5 + [1] * 3 + [2] * 2 + [3] + ["lost"] * 3 + ["extra"] * 3
    errors = 4                                               # wrong bases in the file of genome A: its reads show the right ones
    places = [("x", p) for p in spaced(13, 300, 13700, 300)] + [("y", p) for p in spaced(8, 300, 8700, 300)]
    R.shuffle(places)
    core, true_a = sum(map(len, base.values())), {"x": [], "y": []}
    for i, (kind, (contig, p)) in enumerate(zip(kinds + ["error"] * errors, places)):
        s = base[contig]
        if kind == 3:
            x, y = R.sample([c for c in "ACGT" if c != s[p]], 2)
            changes[1][contig].append((p, s[p], x)); changes[2][contig].append((p, s[p], y))
        elif kind == "lost":
            change = lost(s, p, 3 + i % 4)
            changes[i % 3][contig].append(change)
            core -= len(change[1]); shape["AB"] += i % 3 in (0, 1); shape["AC"] += i % 3 in (0, 2); shape["BC"] += i % 3 in (1, 2)
        elif kind == "extra":
            changes[i % 3][contig].append(extra(s, p, 2 + i % 5))
            shape["AB"] += i % 3 in (0, 1); shape["AC"] += i % 3 in (0, 2); shape["BC"] += i % 3 in (1, 2)
        else:
            changes[0 if kind == "error" else kind][contig].append(snp(s, p))
            if kind != "error":
                continue
            true_a[contig].append(changes[0][contig][-1])
    want["oddA"] += errors
    build = lambda list_, turned: {c: turn(s) if c in turned else s for c, s in ((c, edit(base[c], sorted(list_[c]))[0]) for c in base)}
    turned = ("", "y", "x")
    genomes = [build(list_, t) for list_, t in zip(changes, turned)]
    results = {threads: run(*genomes, threads=threads) for threads in (1, 8)}
    wrong = []
    for threads, r in results.items():
        t, scope = r.json["three"], "three genomes"
        odd = [want[k] for k in ("oddA", "oddB", "oddC")]
        snps = [odd[x] + odd[y] + 1 for x, y in ((0, 1), (0, 2), (1, 2))]
        wrong += compare([(f"{threads} threads, {k}", t[k], n) for k, n in want.items()] + [(f"{threads} threads, positions in the core", t["core"], core), (f"{threads} threads, left out", t["leftOut"], 0), (f"{threads} threads, SNPs of the pairs", [t["snps"][k] for k in ("AB", "AC", "BC")], snps),
                         ("branches", [t["branch"][k] for k in "ABC"], [(n + 0.5) / core for n in odd]), ("the core in windows", sum(t["windows"]), core), ("summary, private SNPs", [r.number(scope, f"odd_{x}") for x in "ABC"], odd),
                         ("summary, core as a part of each genome", [r.number(scope, f"core_part_{x}") for x in "ABC"], [100 * core / sum(map(len, g.values())) for g in genomes]), ("summary, SNPs per 1,000 bases", [r.number(scope, f"core_snps_per_1000_{x}") for x in ("AB", "AC", "BC")], [1000 * n / core for n in snps])])
        wrong += sentence("the sentence about the three genomes", r"Only A is different at ([\d,]+), only B at ([\d,]+), only C at ([\d,]+), and all three at ([\d,]+)", r.seen("three"), *odd, 1)
    check("three genomes: the planted private SNPs, with 1 and with 8 threads", wrong, f"{'+'.join(str(want[k]) for k in want)} positions, core of {core:,} bases")
    # Reads of the real genomes. Only the file of A has errors.
    real = build({c: [x for x in changes[0][c] if x not in true_a[c]] for c in base}, "")
    reads = {letter: [fastq([t for s in g.values() for t in tiles(s, 120, 5)])] for letter, g in zip("abc", (real, genomes[1], genomes[2]))}
    r = run(*genomes, reads=reads)
    wrong = []
    for name, (x, y) in (("AB", (0, 1)), ("AC", (0, 2)), ("BC", (1, 2))):
        differences = [want["oddA"], want["oddB"], want["oddC"]][x] + [want["oddA"], want["oddB"], want["oddC"]][y] + 1 + shape[name]
        for letter in name:
            wrong_here = errors if letter == "A" else 0
            j = r.json["pairs"][name]["reads"][letter]
            wrong += compare([(f"{name}, reads of {letter}: supported, contradicted, mixed, unclear", [j[k] for k in ("supported", "contradicted", "mixed", "unclear")], [differences - wrong_here, wrong_here, 0, 0]),
                              (f"{name}, reads of {letter} in the summary", r.number(f"pair {name}", f"reads_{letter}_contradicted"), wrong_here)])
        for side, letter in enumerate("ab"):                 # 20 reads show the right base, and no read shows the other one
            values = {(v[f"reads_{letter}"], v[f"reads_{letter}_own"], v[f"reads_{letter}_other"]) for v in r.variants if v["pair"] == name}
            wrong += compare([(f"{name}, the {('first', 'second')[side]} genome: reads for each base", values, {("supported", "20", "0")} | ({("contradicted", "0", "20")} if name[side] == "A" else set()))])
    wrong += sentence("the conclusion about the errors", r"At (\d+) places the reads of genome A do not agree with their own assembly\. These are probably errors in assembly A\.", r.chain["reads"]["means"], errors)
    check("three genomes with reads: only the errors in assembly A are contradicted, and only by the reads of A", wrong, f"{errors} errors")


def read_facts(contigs, reads, qualities):
    """Everything that 3GZ says about one assembly and its reads, calculated from the words."""
    count, assembly = words(reads), words(contigs)
    single = [count[w] for w, n in assembly.items() if n == 1]
    missing, depth = sum(count[w] == 0 for w in assembly), statistics.median(single)
    known_words = sum(count.values())
    bases, letters = sum(map(len, reads)), collections.Counter("".join(reads))
    facts = {"reads": len(reads), "bases": bases, "unknown": letters["N"], "gc": letters["G"] + letters["C"], "words": known_words, "wordsFound": sum(n for w, n in count.items() if w in assembly),
             "minLength": min(map(len, reads)), "maxLength": max(map(len, reads)), "meanLength": bases / len(reads), "baseDepth": bases / sum(map(len, contigs)), "kmerDepth": depth, "missing": missing, "distinct": len(assembly),
             "seen": 1 - missing / len(assembly), "qv": -10 * math.log10(1 - (1 - missing / len(assembly)) ** (1 / K)) if missing else None, "threshold": max(3, math.ceil(depth / 10)),
             "meanError": sum(10 ** (-q / 10) for values in qualities for q in values) / bases}
    facts["foundShare"] = facts["wordsFound"] / known_words
    places = [[values[i] for values in qualities if i < len(values)] for i in range(min(500, max(map(len, reads))))]
    if len(places) == 500:                                   # the last point of the curve stands for all later bases of the reads
        places[-1] = [q for values in qualities for q in values[499:]]
    facts["quality"] = [(200 * sum(v) + len(v)) // (2 * len(v)) / 100 for v in places]
    facts["contigDepth"], stretches = [], []
    for number, s in enumerate(contigs):
        n = len(s) - K + 1
        here = [None if "N" in s[p:p + K] else count[word_at(s, p)] for p in range(n)]
        once = [here[p] for p in range(n) if here[p] is not None and assembly[word_at(s, p)] == 1]
        facts["contigDepth"].append(statistics.median(once) if once else None)
        covered = [False] * len(s)                           # bases that lie in a word of a read
        for p, x in enumerate(here):
            if x:
                covered[p:p + K] = [True] * K
        p = 0
        while p < n:                                         # rows of words that no read has
            if here[p] != 0:
                p += 1
                continue
            end = p
            while end < n and here[end] == 0:
                end += 1
            open_ = [i for i in range(p, end + K - 1) if not covered[i]]
            stretches.append({"contig": number, "start": open_[0] + 1 if open_ else None, "length": len(open_), "words": end - p})
            p = end
    facts["unsupportedCount"], facts["unsupportedBases"], facts["unsupported"] = len(stretches), sum(x["length"] for x in stretches), stretches
    return facts


def compare_reads(r, letter, contigs, reads, qualities):
    found, facts = r.json["genomes"]["ABC".index(letter)]["reads"], read_facts(contigs, reads, qualities)
    stretches = facts.pop("unsupported")
    order = lambda list_: sorted(((x["contig"], x["length"], x["words"], x["start"]) for x in list_), key=str)
    exact = [x for x in stretches if x["length"]]            # if a base is missing, every base still has a word: then the place is not exact
    wrong = compare([(name, found[name], value) for name, value in facts.items()] + [("places that no read supports", order(x for x in found["unsupported"] if x["length"]), order(exact))])
    scope = f"reads of genome {letter}"
    return wrong + compare([(f"summary, {name}", r.number(scope, name), facts[key] * scale if facts[key] is not None else "-") for name, key, scale in (("shortest_read", "minLength", 1), ("mean_read", "meanLength", 1), ("mean_error", "meanError", 1), ("depth", "baseDepth", 1),
                           ("kmer_depth", "kmerDepth", 1), ("assembly_in_reads", "seen", 100), ("missing_kmers", "missing", 1), ("reads_in_assembly", "foundShare", 100), ("qv", "qv", 1), ("allele_limit", "threshold", 1), ("unsupported_bases", "unsupportedBases", 1))])


def test_reads():
    """The numbers about the reads. One contig is deeper, some bases of the assembly are wrong, and the reads have errors, N and different lengths."""
    repeat = dna(400)
    chromosome, plasmid = dna(4000) + repeat + dna(3500) + repeat + dna(800), dna(1801)
    chromosome_file = edit(chromosome, sorted([snp(chromosome, 1500), snp(chromosome, 6000), lost(chromosome, 3000, 1), extra(chromosome, 7000, 5)]))[0]
    contigs = [chromosome_file[:3500] + "N" * 40 + chromosome_file[3540:4000] + "N" + chromosome_file[4001:], plasmid]
    reads = []
    for source, copies in ((chromosome, 1900), (plasmid, 1100)):
        for _ in range(copies):
            n = R.randint(60, 140)
            at = R.randint(0, len(source) - n)
            s = source[at:at + n]
            if R.random() < .2:
                s = edit(s, [snp(s, R.randrange(n))])[0]
            if R.random() < .05:
                s = s[:30] + "N" + s[31:]
            reads.append(turn(s) if R.random() < .5 else s)
    qualities = [[R.randint(2, 40) for _ in s] for s in reads]
    text = ["".join(chr(33 + q) for q in values) for values in qualities]
    genome = {"chromosome": contigs[0], "plasmid": plasmid}  # the assembly has unknown letters, but the reads know these bases
    changed = {"chromosome": edit(contigs[0], [snp(contigs[0], 2000)])[0], "plasmid": plasmid}
    unix, windows = fastq(reads, text), fastq(reads, text, "\r\n")
    r = run(genome, changed, reads={"a": [unix], "b": [unix]})
    check("reads: depth, quality value, missing words, unsupported places", compare_reads(r, "A", contigs, reads, qualities), f"{len(reads):,} reads, depth {r.json['genomes'][0]['reads']['kmerDepth']}x")
    j = r.json["pairs"]["AB"]["reads"]
    wrong = compare([("the reads of A and of B are the same file, and genome B has an error: A supported, B contradicted", [j["A"]["supported"], j["A"]["contradicted"], j["B"]["supported"], j["B"]["contradicted"]], [1, 0, 0, 1])])
    info = re.search(r"READS_1=(\w+);READS_2=(\w+)", r.vcf["AB"])
    wrong += compare([("the same in the VCF file", info and info.groups(), ("supported", "contradicted"))])
    if "At 1 place the reads of genome B do not agree with their own assembly. This is probably an error in assembly B." not in r.chain["reads"]["means"]:
        wrong.append(f"the conclusion does not speak about an error in assembly B: {r.chain['reads']['means']}")
    row, packed = r.variants[0], report(r, genome, changed, None)["variants"]
    first = {x: int.from_bytes(base64.b64decode(packed[x])[:4], "little") / 2 for x in ("readAOwn", "readAOther", "readBOwn", "readBOther")}
    support = lambda s, p, without: statistics.median(COUNT[w] for w in (word_at(s, i) for i in range(p - K + 1, p + 1)) if w not in without)
    COUNT, words_a, words_b = words(reads), words(contigs), words(changed.values())
    a_base, b_base = support(contigs[0], 2000, words_b), support(changed["chromosome"], 2000, words_a)
    wrong += compare([("reads for each base, in variants.tsv", [float(row[x]) for x in ("reads_a_own", "reads_a_other", "reads_b_own", "reads_b_other")], [a_base, b_base, b_base, a_base]),
                      ("the same in the report", [first[x] for x in ("readAOwn", "readAOther", "readBOwn", "readBOther")], [a_base, b_base, b_base, a_base])])
    check("reads: how many reads show each base, in the table, the VCF file and the report", wrong, f"{a_base:g} and {b_base:g} reads")
    wrong = []
    for name, content in (("Windows line ends", windows.encode()), ("Windows line ends and gzip", gzip.compress(windows.encode())), ("small letters", re.sub(r"(?m)^[ACGTN]{60,}$", lambda m: m[0].lower(), unix))):
        wrong += [f"{name}: {x}" for x in compare_reads(run(genome, genome, reads={"a": [content]}), "A", contigs, reads, qualities)]
    check("reads: a file with Windows line ends gives the same numbers", wrong, "plain and gzip")


def test_long_reads():
    """Reads of 600,000 bases: 3GZ cuts them into parts, and no word may be lost or counted twice between two parts."""
    s = dna(600000)
    s = s[:523000] + "N" + s[523001:]
    reads = [s, turn(s), s[1:], turn(s[:-7]), s[:524288], s[:131072]]
    r = run(s, s[:3000], reads={"a": [fastq(reads)]})
    x, letters = r.json["genomes"][0]["reads"], collections.Counter("".join(reads))
    count = sum(max(0, len(part) - K + 1) for t in reads for part in t.split("N"))
    check("very long reads: every word is counted once", compare([("missing words", x["missing"], 0), ("the assembly in the reads", x["seen"], 1), ("words in the reads", x["words"], count), ("words that the assembly has", x["wordsFound"], count),
          ("bases", x["bases"], sum(map(len, reads))), ("G and C", x["gc"], letters["G"] + letters["C"]), ("N", x["unknown"], letters["N"]), ("longest read", x["maxLength"], 600000), ("depth", x["baseDepth"], sum(map(len, reads)) / 600000)]), f"{len(reads)} reads")


def test_many_reads():
    """3GZ stops at a depth of 60x. With two files, each one gives half."""
    s, wrong = dna(5000), []
    reads = [(turn(x) if R.random() < .5 else x) for x in (s[p:p + 100] for p in R.choices(range(4901), k=8000))]
    for files, left in (((reads[:4000], reads[4000:]), reads[:1500] + reads[4000:5500]), ((reads,), reads[:3000]), ((reads[:2500],), reads[:2500])):
        r = run(s, s[:2000], reads={"a": [fastq(f) for f in files]})
        capped = len(left) < sum(map(len, files))
        x = r.json["genomes"][0]["reads"]
        wrong += [f"{len(files)} file(s), {sum(map(len, files))} reads: {w}" for w in compare_reads(r, "A", [s], left, [[40] * 100] * len(left)) + compare([("files", x["files"], len(files)), ("stopped before the end", x["capped"], capped)])]
    check("deep reads: 3GZ stops at 60x, and each of two files gives half", wrong, "80x in two files, 160x in one, 50x in one")


def test_verdicts():
    """What do the reads say if they show both bases, or if a place has no reads?"""
    s = dna(12000)
    places = [1000, 3000, 5000, 7000, 9000]
    b = edit(s, [snp(s, p) for p in places])[0]
    both = tiles(s[:1700], 121, 5) + tiles(b[:1700], 121, 5) # 20 reads for each base at the first place
    rare = tiles(s[2400:3600], 121, 5) + [b[2950:3071]] * 2 + tiles(b[4400:5600], 121, 5) + [s[4950:5071]] * 3
    rest = tiles(s[5700:6990], 121, 5) + tiles(s[7011:], 121, 5)      # no read lies over the fourth place
    r = run(s, b, reads={"a": [fastq(both + rare + rest)]})
    # place 2: 2 reads show the other base, this is not enough. Place 3: 3 reads show the own base, this is enough, and 20 show the other one
    want = [("mixed", 20, 20), ("supported", 20, 2), ("mixed", 3, 20), ("unclear", 0, 0), ("supported", 20, 0)]
    limit = r.json["genomes"][0]["reads"]["threshold"]
    found = [(v["reads_a"], float(v["reads_a_own"]), float(v["reads_a_other"])) for v in r.variants]
    check("reads that show both bases, or none: mixed and unclear", compare([("an allele needs this many reads", limit, 3), ("verdict, reads for the own base, reads for the other base", found, want), ("not tested", {v["reads_b"] for v in r.variants}, {"not tested"})]))


# ---------------------------------------------------------------- the conclusion

def test_clusters():
    """SNPs in windows of 1,000 bases: how many windows have more SNPs than chance allows? The limit comes from the binomial distribution."""
    n, wrong = 60, []
    s = dna(n * WINDOW)
    counts = [R.choice((0, 1, 1, 2, 3)) for _ in range(n)]
    for w in (10, 25, 40):
        counts[w] = 30
    for dense in (12, 13):                                   # two windows directly at the limit: with "more than" in place of "at least", one of them is lost
        limit = None
        while limit != counts[50]:
            counts[50] = limit or 5
            rate = sum(counts) / len(s)
            chance = [math.comb(WINDOW, k) * rate ** k * (1 - rate) ** (WINDOW - k) for k in range(WINDOW + 1)]
            limit = next(k for k in range(WINDOW + 1) if n * (1 - sum(chance[:k])) < 0.01)
        break
    places = sorted(p for w, k in enumerate(counts) for p in R.sample(range(w * WINDOW + 10, (w + 1) * WINDOW - 10, 22), k))
    changes = [(p, s[p], PARTNER[s[p]]) for p in places]
    r = run(s, edit(s, changes)[0])
    wrong += sentence("windows without a SNP, windows, by chance, dense windows, limit", r"([\d,]+) of (\d+) windows of 1,000 bases have no SNP \(by chance: about (\d+)\)\. (\d+) windows? ha\w+ (\d+) SNPs or more", r.seen("landscape"),
                      counts.count(0), n, math.floor(n * chance[0] + 0.5), sum(k >= limit for k in counts), limit)
    wrong += compare([("all SNPs are transitions", [r.json["pairs"]["AB"][x] for x in ("snps", "transitions", "transversions")], [len(places), len(places), 0])])
    share = sum(k for k in counts if k >= limit) / sum(counts)
    wrong += compare([("recombination", r.reason("recombination")["status"], "supported" if share >= 0.5 else "possible")])
    check("the conclusion: SNPs in clusters", wrong, f"{len(places)} SNPs, a window is dense if it has {limit} or more")


def test_kinds():
    """150 SNPs. By chance 50 of them are transitions, with a standard deviation of 5.8. More than 3 standard deviations (17.3) are "clearly" more or fewer."""
    wrong, s = [], dna(30000)
    places = range(200, 29800, 197)[:150]
    for transitions, words_ in ((67, "The number here fits this"), (68, "There are clearly more"), (33, "The number here fits this"), (32, "There are clearly fewer")):
        first = set(R.sample(places, transitions))
        b = edit(s, [(p, s[p], PARTNER[s[p]] if p in first else R.choice([x for x in "ACGT" if x not in (s[p], PARTNER[s[p]])])) for p in places])[0]
        r = run(s, b)
        wrong += compare([(f"{transitions} transitions", [r.json["pairs"]["AB"][x] for x in ("transitions", "transversions")], [transitions, 150 - transitions])])
        if words_ not in r.chain["letters"]["means"]:
            wrong.append(f'{transitions} transitions, but the conclusion does not say "{words_}": {r.chain["letters"]["means"]}')
    check("the conclusion: more or fewer transitions than by chance", wrong, "at the two sides of each limit")


def test_large_pieces():
    """4,000 bases of A, and other 6,000 bases at the same place of B: a large piece, also if only one of the two has 5,000 bases or more."""
    left, right = dna(9000), dna(9000)
    a, b = left + dna(4000) + right, left + dna(6000) + right
    wrong = []
    for name, x, y, large in (("6,000 in B", a, b, True), ("6,000 in A", b, a, True), ("4,000 and 4,900", a, left + dna(4900) + right, False)):
        reason = run(x, y).reason("plasmid_phage")
        if any(t.startswith("At 1 place the two genomes have different DNA over 5,000 bases or more") for t in reason["supports"]) != large:
            wrong.append(f"{name}: {'a large piece was replaced' if large else 'this is no large piece'}, but the conclusion has these arguments for a plasmid or a phage: {reason['supports']}")
    # which is more: bases in pieces, or SNPs?
    for name, extra_bases, snps, text in (("400 bases and 30 SNPs", 400, 30, "More bases differ because of whole pieces than because of SNPs."), ("60 bases and 100 SNPs", 60, 100, "Whole pieces have fewer bases than there are SNPs.")):
        s = left + right
        t = edit(s, [snp(s, p) for p in sorted(R.sample([p for p in range(100, 17900, 60) if abs(p - 9000) > 100], snps))])[0]
        r = run(s, t[:9000] + dna(extra_bases) + t[9000:])
        if text not in r.chain["events"]["means"]:
            wrong.append(f'{name}: the conclusion does not say "{text}": {r.chain["events"]["means"]}')
    check("the conclusion: large pieces, and pieces against SNPs", wrong, "at the two sides of 5,000 bases")


def test_borders():
    """3GZ works in parts: 256 differences, 65,536 bases, windows of 1,000 bases. Nothing may change at the border between two parts."""
    a, b, wrong = {}, {}, []
    want_snps, want_windows = [], 0
    for i, (n, places) in enumerate(((3000, (999, 1000)), (2500, (999, 1000)), (2499, (1999, 2000)), (4000, (0, 999, 3000, 3999)))):
        s = dna(n)
        a[f"c{i}"], b[f"c{i}"] = s, edit(s, [snp(s, p) for p in places if 0 < p < n - 1])[0]
        counts = [0] * math.ceil(n / WINDOW)
        for p in places:
            counts[p // WINDOW] += 0 < p < n - 1
        want_snps += counts
        used = [min(WINDOW, n - w * WINDOW) >= 500 for w in range(len(counts))]      # a window with fewer than 500 bases does not count
        want_windows += sum(used)
    r = run(a, b)
    empty = sum(not k and size >= 500 for k, size in zip(want_snps, (min(WINDOW, len(s) - p) for s in a.values() for p in range(0, len(s), WINDOW))))
    wrong += compare([("SNPs at the first and last base of a window", r.json["pairs"]["AB"]["windows"]["snps"], want_snps), ("windows with 500 bases or more", [r.number("pair AB", x) for x in ("windows", "windows_without_snp")], [want_windows, empty])])
    s = dna(100000)                                          # one SNP, and then 1,200 pairs of SNPs, 5 bases apart: each one is a neighbour of its partner
    places = [60] + [p + d for p in range(300, 300 + 1200 * 80, 80) for d in (0, 5)]
    for turned in (False, True):
        t = edit(s, [snp(s, p) for p in places])[0]
        r = run(s, turn(t) if turned else t, threads=8)
        wrong += compare([(f"strand {'+-'[turned]}: flags of 1,200 pairs of SNPs", collections.Counter(v["zone"] for v in r.variants), {"contig_end": 1, "cluster": 2400})])
    # A contig that B does not have. But 100 of its words are in B, in rows of 10, and one row is at the border of two parts
    s, whole = dna(6000), dna(66600)
    rest = "".join(dna(300) + whole[p:p + 30] for p in (5000, 12000, 21000, 33000, 41000, 48000, 55000, 60000, 65526, 66200)) + dna(300)
    r = run({"same": s, "whole": whole}, {"same": s, "rest": rest})
    there = set(words([s, rest]))
    share = sum(n for w, n in words([whole]).items() if w in there) / (len(whole) - K + 1)
    wrong += compare([("part of the words of a contig that is also in the other genome", [x["kmers_in_other_genome"] for x in r.segments if x["contig"] == "whole"], [f"{share:.3f}"])])
    check("no number changes at the border between two parts of the work", wrong, "windows, 2,401 SNPs, a contig of 66,600 bases")


def test_merged():
    """120 bases of A are replaced by 15 others. variants.tsv has two rows for this, but VCF has one record, with the flags of both rows."""
    a, b, new, old, wrong, records = {}, {}, {}, {}, [], 0
    for i in range(60):
        name, left, right = f"c{i}", dna(100), dna(400)
        old[name], new[name] = left[-1] + "G" + dna(118) + "A", left[-1] + "T" + dna(13) + "C"        # the first and the last bases do not fit
        a[name], b[name] = left + old[name][1:] + right, dna(40) + left + new[name][1:] + right       # 40 more bases: in B nothing is near the end
    r = run(a, b)
    for line in r.vcf["AB"].splitlines():
        f = line.split("\t")
        if line[0] == "#" or not f[7].startswith("TYPE=DELINS") or f[1] != "100":
            continue                                         # by chance, some bases in the middle can be equal: then there are other rows
        rows = [(v["type"], v["a_pos"], v["zone"]) for v in r.variants if v["a_contig"] == f[0]]
        if len(rows) != 2:
            continue
        records += 1                                         # the insertion is after base 100, in the zone of 100 bases. The first missing base is number 101
        wrong += compare([(f"{f[0]}: the two rows", rows, [("INS", "100", "contig_end,cluster"), ("DEL", "101", "cluster")]), (f"{f[0]}: REF, ALT and FILTER", (f[3], f[4], f[6]), (old[f[0]], new[f[0]], "contig_end;cluster"))])
    if records < 3:
        wrong.append(f"only {records} of 60 replaced pieces are one record with two rows, so this was not tested")
    check("VCF: one record for replaced bases, with the flags of both rows", wrong, f"{records} records")


def test_depth():
    """The median of an even number of values is the mean of the two middle ones. And a repeat does not count for the depth."""
    x, y = dna(1020), dna(1020)
    repeat = dna(500)
    z = dna(320) + repeat + dna(30) + repeat
    wrong = []
    for name, genome, reads, depth in (("half of the words 10 times, half 13 times", {"x": x, "y": y}, [x, turn(x)] * 5 + [y] * 13, (11.5, [10, 13])), ("two thirds of a contig are a repeat", {"z": z}, [z, turn(z)] * 6, (12, [12]))):
        r = run(genome, dna(2000), reads={"a": [fastq(reads)]})
        wrong += [f"{name}: {w}" for w in compare_reads(r, "A", list(genome.values()), reads, [[40] * len(s) for s in reads])]
        found = r.json["genomes"][0]["reads"]
        wrong += compare([(name, [found["kmerDepth"], found["contigDepth"]], list(depth))])
    check("reads: the median depth of a genome and of each contig", wrong, "11.5x from 10x and 13x")


def test_groups():
    """Proteins that match are one group, also a second copy in one genome. In which genomes is each group?"""
    want, genomes = collections.Counter(), [[], [], []]
    for owners, copies in (("ABC", ""), ("ABC", "B"), ("ABC", "C"), ("ABC", "A"), ("AB", "B"), ("AB", ""), ("AC", "C"), ("BC", "C"), ("BC", ""), ("BC", "B"), ("A", ""), ("B", ""), ("B", ""), ("C", ""), ("C", ""), ("C", "")):
        g = quiet_gene(R.randint(100, 180))
        want[owners] += 1
        for letter in owners + copies:
            genomes["ABC".index(letter)].append(g)
    same = no_genes(9000)                                    # so the three genomes can be aligned
    texts = []
    for list_ in genomes:
        R.shuffle(list_)
        texts.append(same + "".join(between() + (g if R.random() < .5 else turn(g)) for g in list_) + between())
    r = run(*texts)
    names = ("A", "B", "C", "AB", "AC", "BC", "ABC")
    check("groups of proteins: which genomes have them", compare([("genes", [r.number(f"genome {x}", "predicted_proteins") for x in "ABC"], [len(x) for x in genomes]), ("groups", {k: r.json["proteinGroups"][k] for k in names}, {k: want[k] for k in names}),
          ("groups in the summary", [r.number("all", f"protein_groups_{k}") for k in names], [want[k] for k in names])]), f"{want.total()} groups")


TESTS = [test_words, test_n50, test_same_sequence, test_ani, test_warnings, test_positions, test_flags, test_blocks, test_start_point, test_pieces, test_codons, test_indels_in_genes, test_proteins,
         test_groups, test_three, test_reads, test_depth, test_long_reads, test_many_reads, test_verdicts, test_clusters, test_kinds, test_large_pieces, test_borders, test_merged]


def main():
    for test in TESTS:
        R.seed(f"{ARG.seed} {test.__name__}")                # so a new test does not change the genomes of the others
        try:
            test()
        except Exception as problem:                         # a wrong number can also stop the test: then this is a FAIL, and the other tests go on
            check(test.__name__, [f"the test stopped: {type(problem).__name__}: {problem}"])
    print(f"\n{'All passed' if not bad else f'{bad} FAILED'}, {time.time() - START:.0f} s.")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
