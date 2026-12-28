#!/usr/bin/env python3
"""Compares 3GZ with its old version (JavaScript, cli.mjs), which was tested against MUMmer, minimap2 and others.

Both versions get the same files. The new version corrects mistakes of the old one, so some numbers are different.
This program lists every difference. Then it asks which version is right: for each base of the random genomes we know
from which base of the ancestor it comes. So we can count the pairs of bases that are true, and those that are wrong.

    python3 tests/old_and_new.py                      all cases, about 3 minutes (needs Node.js)
    python3 tests/old_and_new.py --fast               without the whole genomes
    python3 tests/old_and_new.py --random 300         more random genomes
    python3 tests/old_and_new.py A.fna B.fna [C.fna] [--reads-a A.fastq.gz ...]      your own files

It fails if a version accepts a file that the other one refuses, or if in all random genomes together the new version has
fewer true pairs or more wrong pairs. Not compared: the digest, the settings, the printed text, and everything that the
old version did not have.
"""
import argparse
import collections
import csv
import glob
import io
import json
import os
import random
import re
import subprocess
import sys
import tarfile
import tempfile

import built
import plant

ROOT = built.ROOT
OLD_COMMIT = "3e5822a"                                     # the last commit of the old version. It is only in the history of Git
TABLES = ("variants", "blocks", "segments")
NEW_FIELDS = {"variantCount", "coding", "proteinsAloneA", "proteinsAloneB", "proteinGroups", "conclusion", "firstAlignedBaseOfA", "contigDepth",
              "depthTrack", "unsupported", "unsupportedCount", "unsupportedBases", "leftOut", "snps", "windows"}
ZERO_IS_NEW = {"sharing", "byZone"}


def differences(old, new, path=""):
    """Every place where two JSON values are not exactly the same."""
    if isinstance(old, dict) and isinstance(new, dict):
        name = path.rsplit(".", 1)[-1]
        for key in list(old) + [k for k in new if k not in old]:
            here = f"{path}.{key}"
            if here in (".digest", ".settings") or (key in NEW_FIELDS and key not in old):
                continue
            if key not in new:
                yield f"{here}: missing in the new version (old: {str(old[key])[:80]})"
            elif key not in old:
                if not (name in ZERO_IS_NEW and new[key] == 0):
                    yield f"{here}: only in the new version ({str(new[key])[:80]})"
            else:
                yield from differences(old[key], new[key], here)
    elif isinstance(old, list) and isinstance(new, list):
        if len(old) != len(new):
            yield f"{path}: {len(old)} values in the old version, {len(new)} in the new one"
        for i, (x, y) in enumerate(zip(old, new)):
            yield from differences(x, y, f"{path}[{i}]")
    elif isinstance(old, bool) != isinstance(new, bool) or old != new:
        yield f"{path}: old {old!r}, new {new!r}"


def run(command, files, prefix):
    done = subprocess.run([*command, *files, "--json", prefix + ".json", "--tsv", prefix], capture_output=True)
    return {"exit code": done.returncode, "messages": done.stderr.decode().splitlines()}


def read(path):
    with open(path, "rb") as f:
        return f.read()


def rows(prefix, table):
    with open(f"{prefix}.{table}.tsv", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def old_version(folder):
    """Takes the old version out of the history of Git. Returns its command."""
    files = subprocess.run(["git", "-C", ROOT, "archive", OLD_COMMIT, "src", "cli.mjs", "build.mjs", "sources.mjs"], capture_output=True, check=True).stdout
    os.makedirs(folder)
    with tarfile.open(fileobj=io.BytesIO(files)) as tar:
        tar.extractall(folder, filter="data")
    return ["node", os.path.join(folder, "cli.mjs")]


def compare(old_command, engine, files, origins=None, total=None):
    """All differences between the two versions for one set of files. Adds the true and the wrong pairs of bases to `total`."""
    with tempfile.TemporaryDirectory() as folder:
        old, new = os.path.join(folder, "old"), os.path.join(folder, "new")
        said = run(old_command, files, old), run(engine, files, new)
        out = [f"{what}: old {said[0][what]}, new {said[1][what]}" for what in said[0] if said[0][what] != said[1][what]]
        if said[0]["exit code"] or said[1]["exit code"]:
            return out
        if origins:
            for version, prefix in (("old", old), ("new", new)):
                for numbers in true_pairs(prefix, origins).values():
                    total[version] = [x + y for x, y in zip(total[version], numbers)]
        out += differences(json.loads(read(old + ".json")), json.loads(read(new + ".json")))
        for table in TABLES:
            a, b = rows(old, table), rows(new, table)
            columns = list(a[0]) if a else []             # the new version has more columns
            a, b = (["\t".join(row[c] for c in columns) for row in t] for t in (a, b))
            if columns and a != b:
                gone, more = collections.Counter(a), collections.Counter(b)
                out.append(f"{table}.tsv: {len(a)} rows in the old version, {len(b)} in the new one, {sum((gone & more).values())} are the same")
        return out


# ---------------------------------------------------------------- the cases

def random_genomes(rng, folder, number, origins=None):
    """Two or three small genomes that come from one ancestor by many kinds of change. Returns the files.
    Each base is a pair: its letter, and a number for its origin. The reverse strand has the negative number. A changed
    base (SNP) and a copy keep the number. If you give a list `origins`, it gets the numbers: genome, contig, base."""
    made = 0

    def dna(n, letters="ACGT"):
        return "".join(rng.choice(letters) for _ in range(n))

    def new(text):
        nonlocal made
        made += len(text)
        return [(letter, made - len(text) + i + 1) for i, letter in enumerate(text)]

    def turned(seq):
        return [(plant.revcomp(letter), -origin) for letter, origin in reversed(seq)]

    def change(old, rate):
        seq = []
        for base in old:                                  # SNPs, short indels
            r = rng.random()
            if r < rate:
                seq.append((rng.choice("ACGT"), base[1]))
            elif r < rate * 1.1:
                seq += [base, *new(dna(1 + int(rng.expovariate(0.3))))]
            elif r >= rate * 1.2:
                seq.append(base)
        for _ in range(rng.randrange(6)):                 # large changes, unknown letters
            i = rng.randrange(max(1, len(seq)))
            piece = seq[i:i + rng.choice((30, 80, 300, 1000, 3000))]
            rest, kind = seq[:i] + seq[i + len(piece):], rng.randrange(7)
            j = rng.randrange(max(1, len(rest)))
            if kind == 0:
                seq = rest
            elif kind == 1:
                seq = seq[:i] + turned(piece) + seq[i + len(piece):]
            elif kind == 2:
                seq = rest[:j] + piece + rest[j:]
            elif kind == 3:
                seq = seq[:j] + piece + seq[j:]
            elif kind == 4:
                seq = seq[:i] + new(dna(rng.choice((25, 60, 500, 2500)))) + seq[i:]
            elif kind == 5:
                seq = seq[:i] + new(rng.choice("NNNRYacgt") * min(len(piece), 200)) + seq[i + len(piece):]
            else:
                seq = seq[:i] + new(dna(rng.choice((2, 3, 9))) * rng.choice((4, 30))) + seq[i:]
        return seq

    ancestor = new(dna(rng.choice((1500, 4000, 12000, 30000)), rng.choice(("ACGT", "ACGT", "AACGTT", "ACGGCT"))))
    if rng.random() < 0.3:                                # a genome with long repeats
        piece = ancestor[:rng.choice((100, 700, 1400))]
        ancestor = ancestor + piece + new(dna(500)) + piece
    files = []
    for g in range(rng.choice((2, 2, 3))):
        seq = change(ancestor, rng.choice((0, 0.001, 0.01, 0.05, 0.12, 0.3)))
        if rng.random() < 0.5:
            cut = rng.randrange(max(1, len(seq)))
            seq = seq[cut:] + seq[:cut]
        if rng.random() < 0.3:
            seq = turned(seq)
        cuts = sorted(rng.randrange(len(seq) + 1) for _ in range(rng.choice((0, 0, 1, 3))))
        contigs = [seq[a:b] for a, b in zip([0] + cuts, cuts + [len(seq)])]
        rng.shuffle(contigs)
        files.append(os.path.join(folder, f"random{number}{'ABC'[g]}.fna"))
        plant.write_fasta(files[-1], [(f"c{i % 3} part {i}", "".join(letter for letter, _ in s)) for i, s in enumerate(contigs)], width=rng.choice((60, 71, 10 ** 9)))
        if origins is not None:                           # 0 = an unknown letter
            origins.append([[origin if letter in "ACGT" else 0 for letter, origin in s] for s in contigs])
    return files


def true_pairs(prefix, origins):
    """Goes through all blocks of one result. Returns {pair: (true pairs of bases, wrong pairs, SNPs at a wrong pair)}."""
    result, variants, out = json.loads(read(prefix + ".json")), collections.defaultdict(list), {}
    place = {g["label"]: {c["name"]: i for i, c in enumerate(g["contigs"])} for g in result["genomes"]}
    for v in rows(prefix, "variants"):
        variants[v["pair"], v["a_contig"], v["b_contig"], v["strand"]].append((int(v["a_pos"]), v["type"], int(v["length"])))
    for block in rows(prefix, "blocks"):
        pair = block["pair"]
        if result["pairs"][pair]["mode"] == "proteins":   # such a pair has no list of indels
            continue
        a, b = (origins["ABC".index(letter)][place[letter][block[side + "_contig"]]] for letter, side in zip(pair, "ab"))
        first, last, start, end = (int(block[c]) for c in ("a_start", "a_end", "b_start", "b_end"))
        b = b[start - 1:end] if block["strand"] == "+" else [-x for x in reversed(b[start - 1:end])]
        i, j, true, wrong, wrong_snps, snps = first - 1, 0, 0, 0, 0, set()
        mine = [v for v in variants[pair, block["a_contig"], block["b_contig"], block["strand"]] if first <= v[0] <= last]
        too_long = len(b) - (last - first + 1) - sum(n if kind == "INS" else -n if kind == "DEL" else 0 for _, kind, n in mine)
        if too_long:                                      # the old version can begin a block with an insertion
            j = too_long
        for at, kind, n in [*sorted(mine), (last, "END", 0)]:
            if kind == "SNP":
                snps.add(at - 1)
                continue
            while i < (at - 1 if kind == "DEL" else at):
                if a[i] and b[j]:
                    true += a[i] == b[j]
                    wrong += a[i] != b[j]
                    wrong_snps += a[i] != b[j] and i in snps
                i, j = i + 1, j + 1
            i, j = i + n * (kind == "DEL"), j + n * (kind == "INS")
        out[pair] = tuple(x + y for x, y in zip(out.get(pair, (0, 0, 0)), (true, wrong, wrong_snps)))
    return out


def with_reads(rng, folder, files, number):
    """The same genomes, with a few reads of A, and sometimes of B."""
    out = list(files)
    for i, letter in enumerate("ab"[:rng.choice((1, 2))]):
        contigs = [(n, s) for n, s in plant.read_fasta(files[i]) if len(s) > 600 and not s.strip("ACGT")]
        if contigs:
            for path in plant.simulate_reads(contigs, os.path.join(folder, f"reads{number}{letter}"), seed=number, coverage=rng.choice((4, 25, 80))):
                out += [f"--reads-{letter}", path]
    return out


def wrong_inputs(folder, a, b, reads):
    """Input that must be refused, with the same words."""
    def file(name, text):
        path = os.path.join(folder, name)
        with open(path, "wb") as f:
            f.write(text)
        return path
    fasta = read(a)
    yield "no files", []
    yield "one genome", [a]
    yield "four genomes", [a, b, a, b]
    yield "a missing file", [a, os.path.join(folder, "missing.fna")]
    yield "reads without genomes", ["--reads-a", reads]
    yield "reads for genome C", [a, b, "--reads-c", reads]
    yield "the same reads twice", [a, b, "--reads-a", reads, "--reads-a", reads]
    yield "missing reads", [a, b, "--reads-b", os.path.join(folder, "missing.fastq")]
    yield "no file name after an option", [a, b, "--reads-a"]
    yield "an unknown option", [a, b, "--fast"]
    yield "reads as a genome", [a, reads]
    yield "a genome as reads", [a, b, "--reads-a", a]
    for name, text in (("empty", b""), ("protein", b">p\nMKLVEEFFPPQQ\n"), ("only_header", b">x\n"), ("short", b">x\nACGTACGT\n"), ("strange_letter", fasta[:900] + b"!" + fasta[900:]),
                       ("gap", fasta[:900] + b"-" + fasta[900:]), ("only_n", b">x\n" + b"N" * 5000), ("binary", bytes(range(256)) * 9)):
        yield f"wrong file ({name})", [a, file(name + ".fna", text)]
    twice = b">1\n" + fasta.split(b"\n", 1)[1].replace(b"\n", b"")
    yield "strange but correct file", [a, file("strange.fna", b"\xef\xbb\xbf" + fasta.replace(b"\n", b"\r\n") + b"\r\n>empty\r\n>x\r\nacgun" + b"\r\n>x\r\nACGT>x\r\nRYKM")]
    yield "the same sequence twice in one file", [a, file("twice.fna", twice + b"\n>2\n" + twice.split(b"\n", 1)[1] + b"\n")]


def strange_genomes(folder):
    """Correct files with an unusual sequence. Many of them have no unique 21-mer, or no 21-mer at all."""
    rng = random.Random(3)
    g = "".join(rng.choice("ACGT") for _ in range(6000))
    genomes = {
        "plain": [g], "no 21-mers": ["N".join(g[i:i + 20] for i in range(0, 6000, 20))], "contigs of 7 bases": [g[i:i + 7] for i in range(0, 6000, 7)],
        "contigs of 1 base": [*g[:1200], g[1200:]], "one letter": ["A" * 5000], "one letter, one SNP": ["A" * 4000 + "C" + "A" * 1000], "two letters": ["AC" * 3000],
        "nine copies": [(g[:700] + "T") * 9], "palindrome": [g[:3000] + plant.revcomp(g[:3000])], "smallest": [g[:1000]], "long gap": [g[:2000] + "N" * 4000 + g[2000:]],
        "turned": [plant.revcomp(g[2500:] + g[:2500])], "one base less": [g[:3000] + g[3001:]], "extra start": ["ACGTACGTTTGACCA" + g]}
    files = {}
    for i, (name, contigs) in enumerate(genomes.items()):
        files[name] = os.path.join(folder, f"strange{i}.fna")
        plant.write_fasta(files[name], [(f"contig{j}", c) for j, c in enumerate(contigs)])
    reads = os.path.join(folder, "strange.fastq")
    with open(reads, "w", newline="\n") as f:
        for i in range(0, 5900, 3):
            f.write(f"@r{i}\n{g[i:i + 100]}\n+\n{'I' * 100}\n")
    for name, file in files.items():
        yield f"strange genome: {name}", [file, files["plain"], "--reads-a", reads]
        yield f"strange genome: {name}, with itself", [file, file, "--reads-b", reads]
    yield "three strange genomes", [files["palindrome"], files["nine copies"], files["plain"], "--reads-c", reads]
    yield "three turned genomes", [files["turned"], files["one base less"], files["extra start"]]


def all_cases(folder, count, fast):
    small = [os.path.join(ROOT, "tests", "browser", n) for n in ("a.fna", "b.fna", "a.fastq.gz", "b.fastq.gz")]
    yield "small pair", small[:2]
    yield "small pair, reads of A", [*small[:2], "--reads-a", small[2]]
    yield "small pair, reads of both", [*small[:2], "--reads-a", small[2], "--reads-b", small[3]]
    yield "small pair, swapped reads", [*small[:2], "--reads-a", small[3], "--reads-b", small[2]]
    yield "small trio, reads of C", [*small[:2], small[0], "--reads-c", small[2]]
    yield from wrong_inputs(folder, small[0], small[1], small[2])
    yield from strange_genomes(folder)
    rng = random.Random(2026)
    for i in range(count):
        origins = []
        files = random_genomes(rng, folder, i, origins)
        yield f"random genomes {i + 1}", with_reads(rng, folder, files, i) if i % 4 == 3 else files, origins
    subtilis = sorted(glob.glob(os.path.join(ROOT, "examples", "*.fna.gz")))
    marine = sorted(glob.glob(os.path.join(ROOT, "tests", "genomes", "*.fna.gz")))
    planted = []
    for i, (source, start, length, parts) in enumerate(((subtilis[0], 1000001, 200000, 3), (subtilis[0], 2500001, 300000, 1), (marine[0], 500001, 100000, 2))):
        prefix = os.path.join(folder, f"planted{i}")
        plant.save(plant.plant(plant.cut_slice(plant.read_fasta(source), start, length, parts), 7 + i), prefix)
        planted.append([prefix + ".A.fna", prefix + ".B.fna"])
        yield f"planted changes {i + 1}", planted[-1]
    reads = [plant.simulate_reads(plant.read_fasta(f), f + ".reads", seed=5) for f in planted[0]]
    yield "planted changes 1, with reads", [*planted[0], *(w for letter, pair in zip("ab", reads) for path in pair for w in (f"--reads-{letter}", path))]
    if fast:
        return
    yield "three Bacillus subtilis", subtilis
    yield "three Bacillus subtilis, few reads", [*subtilis, "--reads-a", reads[0][0], "--reads-c", reads[1][0]]
    yield "three Prochlorococcus", marine


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    built.add_option(parser)
    parser.add_argument("--fast", action="store_true", help="without the whole genomes")
    parser.add_argument("--random", type=int, default=60, metavar="N", help="number of random cases (default: 60)")
    arg, files = parser.parse_known_args()
    engine, same, count, refused, kinds = built.command(arg.engine), 0, 0, 0, collections.Counter()
    total = {"old": [0, 0, 0], "new": [0, 0, 0]}
    with tempfile.TemporaryDirectory() as folder:
        old_command = old_version(os.path.join(folder, "old version"))
        for name, words, *origins in [("your files", files)] if files else all_cases(folder, arg.random, arg.fast):
            found = compare(old_command, engine, words, *origins, total=total)
            count += 1
            same += not found
            refused += any(line.startswith("exit code") for line in found)
            kinds.update({re.sub(r"\[\d+\]|\.pairs\...|(?<=indelLengths).*", "", line.split(":")[0]) for line in found})
            print(f"{'different' if found else 'the same '}  {name}", flush=True)
            for line in found[:20]:
                print("        " + line)
            if len(found) > 20:
                print(f"        ... and {len(found) - 20} more")
    print(f"\n{same} of {count} cases are the same in both versions. What is different, and in how many cases:")
    print("    " + ", ".join(f"{kind.strip('.')} {n}" for kind, n in kinds.most_common()))
    old, new = total["old"], total["new"]
    if any(old):
        print("Random genomes, all pairs of aligned bases (we know the origin of each base):")
        for name, (true, wrong, wrong_snps) in total.items():
            print(f"    {name} version: {true:,} true, {wrong:,} wrong ({100 * wrong / (true + wrong):.2f}%); {wrong_snps:,} SNPs at a wrong pair")
    failed = refused or new[0] < old[0] or new[1] > old[1]
    print("FAIL" if failed else "PASS")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
