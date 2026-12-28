#!/usr/bin/env python3
"""Which bases of A stand opposite which bases of B? Each case was a wrong result in an earlier version.
Every test makes its own small genomes, so the right answer is known. About 5 seconds.
    python3 tests/fixed_align.py [--engine COMMAND]"""
import csv
import json
import os
import random
import subprocess
import sys
import tempfile

import built

ENGINE = built.options(__doc__).engine
bad = 0
R = random.Random(5)


def dna(n):
    return "".join(R.choices("ACGT", k=n))


def turn(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def other(c):
    """Another base, chosen at random."""
    return R.choice([x for x in "ACGT" if x != c])


def snps(s, places):
    s = list(s)
    for p in places:
        s[p] = other(s[p])
    return "".join(s)


def run(a, b):
    """a and b = a sequence, or a list of contigs. Returns the pair in results.json, the three tables and the summary."""
    with tempfile.TemporaryDirectory() as d:
        files = []
        for name, contigs in (("a", a), ("b", b)):
            files.append(f"{d}/{name}.fna")
            contigs = [contigs] if isinstance(contigs, str) else contigs
            with open(files[-1], "w") as f:
                f.write("".join(f">{name}{i + 1}\n{s}\n" for i, s in enumerate(contigs)))
        p = subprocess.run([*ENGINE, *files, "--json", f"{d}/o.json", "--tsv", f"{d}/o", "--threads", "4"], capture_output=True, text=True)
        if p.returncode:
            sys.exit(f"FAIL  exit code {p.returncode}: {p.stderr[:500]}")
        table = lambda kind: list(csv.DictReader(open(f"{d}/o.{kind}.tsv"), delimiter="\t"))
        out = {kind: table(kind) for kind in ("variants", "blocks", "segments")}
        for rows in out.values():
            for row in rows:
                row.update({k: int(v) for k, v in row.items() if v.isdigit()})
        out["summary"] = {r["name"]: r["value"] for r in table("summary") if r["scope"] == "pair AB"}
        out["warnings"] = json.load(open(f"{d}/o.json"))["warnings"]
        return json.load(open(f"{d}/o.json"))["pairs"]["AB"], out


def check(name, good, info=""):
    global bad
    bad += not good
    print(("PASS  " if good else "FAIL  ") + name + ("" if good else f"   {info}"), flush=True)


def kinds(t):
    return [(v["type"], v["length"]) for v in t["variants"]]


def text(t):
    return kinds(t)[:12], [(s["genome"], s["length"], s["kind"]) for s in t["segments"]][:12]


g = dna(60000)

# ---------------------------------------------------------------- a long insertion next to replaced bases (44)
parts, at = [], 0
for i in range(16):                                      # every second one also replaces 30 bases
    place = 3000 + 3500 * i
    parts += [g[at:place], dna(3000)]
    at = place + 30 * (i % 2)
b = "".join(parts) + g[at:]
for name, x, y, kind in (("insertion", g, b, "INS"), ("deletion", b, g, "DEL")):
    p, t = run(x, y)
    long = [v for v in t["variants"] if v["length"] >= 50]
    few = [v for v in t["variants"] if v["type"] != "SNP" and v["length"] < 50]
    good = len(long) == 16 and all(v["type"] == kind and 2990 <= v["length"] <= 3010 for v in long) and p["snps"] == 0 and p["blocks"] == 1
    check(f"16 pieces of 3,000 bases, 8 of them replace 30 bases: 16 times one {name}", good and len(few) <= 8, kinds(t))
p, t = run(g, g[:20000] + dna(420) + g[20300:])
check("300 bases replaced by 420 others: one divergent place, no SNP", not t["variants"] and [s["kind"] for s in t["segments"]] == ["divergent"] * 2, text(t))
p, t = run(g, g[:20000] + dna(800) + g[20000:20040] + dna(900) + g[20040:])
check("40 equal bases between two insertions are real", kinds(t)[0][0] == kinds(t)[1][0] == "INS" and len(kinds(t)) == 2 and p["matches"] == len(g), text(t))

# ---------------------------------------------------------------- the zone "cluster" (48)
for name, place in (("before", 24000), ("after", 32020)):
    p, t = run(g, snps(g, [place])[:28001] + snps(g, [place])[32000:])
    want = "clear" if name == "before" else "cluster"
    check(f"a SNP {name} a deletion of 3,999 bases: {want}", len(t["variants"]) == 2 and all(v["zone"] == want for v in t["variants"]), t["variants"])
p, t = run(g, snps(g, [30000, 30021, 40000, 40020]))
check("SNPs 21 bases apart are clear, SNPs 20 bases apart are a cluster", [v["zone"] for v in t["variants"]] == ["clear"] * 2 + ["cluster"] * 2, [v["zone"] for v in t["variants"]])

# ---------------------------------------------------------------- different DNA at the same contig end (72)
for name, y in (("+", dna(300) + g + dna(240)), ("-", turn(dna(300) + g + dna(240)))):
    p, t = run([dna(280) + g + dna(260), dna(9000)], [dna(8000), y])
    ends = [s for s in t["segments"] if s["length"] < 1000]
    check(f"other DNA at both ends of the same contig, strand {name}: divergent, not 'only in'", len(ends) == 4 and all(s["kind"] == "divergent" for s in ends), text(t))
p, t = run(dna(300) + g, g + dna(300))
check("other DNA at different ends: not divergent", [s["kind"] for s in t["segments"]] == ["contig_edge"] * 2, text(t))

# ---------------------------------------------------------------- DNA that changes its contig (86)
plasmid = dna(12000)
for name, y in (("into the chromosome", [g[:25000] + plasmid[4000:] + plasmid[:4000] + g[25000:]]),
                ("into the chromosome, other strand", [g[:25000] + turn(plasmid) + g[25000:]]),
                ("to the first base of the chromosome", [plasmid[4000:] + plasmid[:4000] + g])):
    for x, z in ((([g, plasmid]), y), (y, [g, plasmid])):
        p, t = run(x, z)
        moved = sum(b["a_end"] - b["a_start"] + 1 for b in t["blocks"] if b["moved"] == "yes")
        check(f"a plasmid {name}{'' if z is y else ' (in A)'} is an event", moved == 12000 and int(t["summary"]["moved_bases"]) == 12000 and p["snps"] == 0, [list(b.values()) for b in t["blocks"]])
for strand in "+-":
    piece = g[20000:26000] if strand == "+" else turn(g[20000:26000])
    p, t = run([g, plasmid], [g[:20000] + g[26000:], plasmid[:5000] + piece + plasmid[5000:]])
    moved = [b for b in t["blocks"] if b["moved"] == "yes"]
    check(f"6,000 bases of the chromosome are in the plasmid, strand {strand}: an event", len(moved) == 1 and abs(moved[0]["a_start"] - 20001) < 9 and moved[0]["b_contig"] == "b2", [list(b.values()) for b in t["blocks"]])
insertion_sequence = dna(1300)
whole = g[:15000] + insertion_sequence + g[15000:30000] + insertion_sequence + g[30000:45000] + insertion_sequence + g[45000:]
cuts = sorted(R.sample(range(500, len(whole) - 500), 18))
draft = [whole[x:y - 60] for x, y in zip([0, *cuts], [*cuts, len(whole)])]
draft = [turn(s) if i % 3 == 0 else s for i, s in enumerate(draft)]
R.shuffle(draft)
p, t = run(whole, draft)
check("a draft assembly in 19 contigs: nothing moved", p["moved"] == p["inverted"] == 0 and p["snps"] == 0 and p["afB"] > 0.999, (p["moved"], p["inverted"], p["afB"]))

# 2,000 bases from the end of A lie at the start of the second contig. Only they moved, not the DNA around them.
long = dna(120000)
p, t = run(long, [long[:50000], long[90000:92000] + long[50000:70000], long[70000:90000] + long[92000:]])
found = [(b["a_start"], b["a_end"]) for b in t["blocks"] if b["moved"] == "yes"]
check("a piece moved to the start of another contig: this piece only", len(found) == 1 and abs(found[0][0] - 90001) < 10 and abs(found[0][1] - 92000) < 10 and p["snps"] == 0, found)
# A contig may lie across the start point of a circle.
p, t = run(long, [long[110000:] + long[:80000], long[80000:110000]])
check("a contig lies across the start point: nothing moved", p["moved"] == 0 and p["afA"] == p["afB"] == 1, p["moved"])
p, t = run([long[110000:] + long[:80000], long[80000:110000]], long)
check("the same with A and B exchanged", p["moved"] == 0 and p["afA"] == p["afB"] == 1, p["moved"])

# The last two bases of the second contig are different from A, but by chance equal to the two bases before its start.
x = whole[29998:30000]
odd = whole[:49998] + "".join(other(c) for c in x) + whole[50000:]           # so in A they are different for sure
p, t = run(odd, [odd[:20000], odd[30000:49998] + x])
check("two bases of a contig do not jump to its other end", p["moved"] == 0 and p["blocks"] == 2, [list(b.values())[1:8] for b in t["blocks"]])

# ---------------------------------------------------------------- the same sequence more than once (87, 98, 95)
small = [dna(n) for n in (5, 20, 21, 30, 60, 60, 64, 65, 90)]
two = plasmid[:5000]
for name, x, y in (("two equal contigs", [g, two, two], None),
                   ("two equal contigs, the second file has another order and strand", [g, two, two], [turn(two), g, two]),
                   ("the whole genome two times", [g, g], None),
                   ("a contig that is also a part of the chromosome", [g, g[10000:15000]], None),
                   ("contigs of 5 to 90 bases", [g, *small], None),
                   ("contigs of 5 to 90 bases, other order and strand", [g, *small], [turn(s) for s in small[::-1]] + [g]),
                   ("a plasmid in which everything is there twice", [g, two + two], None),
                   ("a contig of short repeats", [g, "ACGGT" * 400, "AC" * 700, "AC" * 700], None),
                   ("unknown bases at the ends of a contig", [g[:30000] + "N" * 40, "N" * 500 + g[30000:]], None)):
    y = y or x
    p, t = run(x, y)
    good = p["afA"] == p["afB"] == 1 and not t["variants"] and not t["segments"] and p["moved"] == p["inverted"] == 0 and p["mode"] == "letters"
    check(f"the same genome, {name}: every base aligned", good, (p["afA"], p["afB"], p["moved"], p["inverted"], text(t)))
copy = snps(two, range(300, 5000, 600))                  # 8 SNPs
for name, x, y in (("one copy in A, two in B", [g, two], [g, copy, copy]), ("two copies in A, one in B", [g, two, two], [g, copy]),
                   ("one copy in A, two copies in one contig in B", [g, two], [g, copy + copy])):
    p, t = run(x, y)
    extra = [(s["length"], s["kind"]) for s in t["segments"]]
    check(f"a plasmid with 8 SNPs, {name}: 8 SNPs and one extra copy", p["snps"] == 8 and extra == [(5000, "extra_copy")], text(t))
first, second = snps(two, range(100, 5000, 700)), snps(two, range(250, 5000, 700))
p, t = run([g, first, second], [second, g, first])
check("two different copies: each one finds its own partner", p["snps"] == 0 and p["afA"] == p["afB"] == 1, text(t))
p, t = run(g, g + g)
check("the genome is two times in one file: aligned once, an extra copy, and a warning", p["afA"] == 1 and p["afB"] == 0.5 and [(s["length"], s["kind"]) for s in t["segments"]] == [(60000, "extra_copy")]
      and any(w["code"] == "several_copies" for w in t["warnings"]), (p["afA"], p["afB"], text(t), t["warnings"]))

# ---------------------------------------------------------------- a copy that lies on the other strand (93)
x, y = (g[:20000] + insertion_sequence + g[20000:40000] + s + g[40000:] for s in (insertion_sequence, turn(insertion_sequence)))
p, t = run(x, y)
turned = [b for b in t["blocks"] if b["inverted"] == "yes"]
check("one of two equal elements is turned around: an inversion", len(turned) == 1 and turned[0]["a_end"] - turned[0]["a_start"] in range(1290, 1310) and p["snps"] == 0 and p["afA"] > 0.9998, text(t))

# ---------------------------------------------------------------- tandem repeats: the best alignment, no invented indels (88)
parts = [dna(1500)]
for i in range(700):
    parts += [dna(R.randint(9, 30)) * R.randint(3, 8), dna(300)]
x = "".join(parts)
y = snps(x, [i for i in range(100, len(x) - 100) if R.random() < 0.02])
p, t = run(x, y)
planted = sum(i != j for i, j in zip(x, y))
check(f"700 tandem repeats and {planted} SNPs: no invented indel", not p["ins"] and not p["del"] and p["snps"] == planted, (p["ins"], p["del"], p["snps"], [k for k in kinds(t) if k[0] != "SNP"]))

# ---------------------------------------------------------------- SNPs near a contig end (89), chance matches at the end of a block (92)
contigs = [dna(800) for _ in range(150)]
changed = []
for s in contigs:
    n = R.randint(12, 20)
    changed.append(snps(s, range(800 - n - 3, 800 - n)))
p, t = run([g, *contigs], [g, *changed])
check("three SNPs side by side, 12 to 20 bases before a contig end: never an indel", not p["ins"] and not p["del"] and p["snps"] >= 3 * 140, (p["ins"], p["del"], p["snps"]))
contigs = [dna(400) for _ in range(1500)]
p, t = run([s + dna(300) for s in contigs], [s + dna(300) for s in contigs])
check("1,500 places where equal DNA ends: no invented difference", not t["variants"] and p["blocks"] == 1500, (len(t["variants"]), p["blocks"]))
p, t = run([g, *(s[:300] for s in contigs[:60])], [g, *(snps(s[:300], [300 - 6 - i % 5]) for i, s in enumerate(contigs[:60]))])
check("one SNP 5 to 9 bases before a contig end is still found", p["snps"] == 60 and not p["ins"] and not p["del"], (p["snps"], p["ins"], p["del"]))

# ---------------------------------------------------------------- the start point (91)
extra = dna(5000)
for name, y, place in (("100 bases later", g[-100:] + g[:-100], 101), ("in the middle", g[20000:] + g[:20000], 40001), ("on the other strand", turn(g[20000:] + g[:20000]), 20000)):
    p, t = run(extra + g, y)
    note = [n for n in p["notes"] if n["code"] == "start_point"]
    first = len(note) == 1 and note[0].get("firstAlignedBaseOfA", 0), note and note[0]["firstBaseOfAInB"]
    check(f"A has 5,000 extra bases before the start point, B starts {name}: the note has the first pair",
          first[0] and abs(first[0] - 5001) < 6 and abs(first[1] - place) == abs(first[0] - 5001), note)     # some bases before it can be equal by chance

# ---------------------------------------------------------------- many conserved pieces between different DNA (97)
for name, pieces, size, gap, identity in (("300 equal pieces of 600 bases between unrelated DNA", 300, 600, 950, 1), ("150 pieces of 500 bases with 97% identity between DNA with 60%", 150, 500, 900, 0.97)):
    x, y = [dna(3000)], []
    y.append(x[0])
    for i in range(pieces):
        same, between = dna(size), dna(gap)
        x += [between, same]
        y += [dna(gap) if identity == 1 else "".join(c if R.random() < 0.6 else other(c) for c in between), snps(same, [i for i in range(size) if R.random() >= identity])]
    p, t = run("".join(x), "".join(y))
    good = p["mode"] == "letters" and p["blocks"] == pieces + 1 and p["matches"] + p["snps"] >= 0.985 * (3000 + pieces * size)
    check(f"{name}: all are found", good, (p["mode"], p["blocks"], p["matches"], p["snps"], p["afA"]))

# ---------------------------------------------------------------- a contig that crosses the start point by a few bases
# 50 bases have too few exact matches for a block of their own. They are found because the contig goes on behind the start point.
for new, name in (("", "50 bases"), (dna(8), "8 new bases and 50 bases")):
    crossing, rest = g[40000:] + new + g[:50], g[80:40000]
    for what, draft in (("first", [crossing, rest]), ("last", [rest, crossing]), ("first, on the other strand", [turn(crossing), rest])):
        for x, y in ((g, draft), (draft, g)):
            p, t = run(x, y)
            check(f"a contig crosses the start point by {name}, it is {what} in genome {'B' if x is g else 'A'}: found, and no variant",
                  p["matches"] == len(g) - 30 and not t["variants"] and p["moved"] == p["inverted"] == 0, (p["matches"], t["variants"][:1], text(t)))

print("\nAll passed." if not bad else f"\n{bad} FAILED")
sys.exit(bool(bad))
