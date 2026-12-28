#!/usr/bin/env python3
"""Plant known changes in a genome, and write down exactly what was changed.

    python3 plant.py GENOME.fna[.gz] --start 1000001 --length 200000 --contigs 3 --seed 7 --out PREFIX
    python3 plant.py --verify PREFIX

It writes PREFIX.A.fna (the slice, plus one exact repeat that we create), PREFIX.B.fna
(the changed copy) and the truth, in the table format of docs/CONTRACT.md:
PREFIX.truth.variants.tsv, .blocks.tsv, .segments.tsv, plus .events.tsv (the large changes).

The same seed always gives the same files. Python standard library only.
"""
import argparse
import bisect
import gzip
import random
import re
import sys

COMP = str.maketrans("ACGTacgtRYKMBVDHNSWrykmbvdhnsw", "TGCAtgcaYRMKVBHDNSWyrmkvbhdnsw")

# What the GENERATOR calls an easy place. The engine may use other limits for its own `zone`.
# A planted change is `clear` only if none of these is true.
END_ZONE = 500         # bases from a contig end
BREAK_ZONE = 300       # bases from the edge of a large change
REPEAT_K = 20          # a word of this length...
REPEAT_FLANK = 100     # ...this close to the change, that also occurs somewhere else in A
HOMOPOLYMER = 4        # an indel that touches a run of this many equal letters
CLUSTER = 100          # another change this close

SMALL_GAP = 150        # free space kept between two small changes
LARGE_GAP = 500        # free space kept around a large change

VAR_COLS = "pair a_contig a_pos type ref alt length b_contig b_pos strand zone a_pos_last".split()
BLOCK_COLS = "pair block a_contig a_start a_end b_contig b_start b_end strand matches mismatches".split()
SEG_COLS = "pair genome contig start end length kind".split()
EVENT_COLS = "event a_contig a_start a_end b_contig b_start b_end strand".split()


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    """[(name, SEQUENCE)]. The name is the first word of the header."""
    with open(path, "rb") as f:
        raw = f.read()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    out = []
    for line in raw.decode("utf-8-sig").splitlines():
        if line.startswith(">"):
            out.append(((line[1:].split() or [""])[0], []))
        elif line.strip():
            out[-1][1].append(line.strip())
    return [(n, "".join(p).upper()) for n, p in out]


def write_fasta(path, contigs, width=70):
    with open(path, "w", newline="\n") as f:
        for name, seq in contigs:
            f.write(f">{name}\n")
            for i in range(0, len(seq), width):
                f.write(seq[i:i + width] + "\n")


def write_tsv(path, cols, rows):
    with open(path, "w", newline="\n") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")


def read_tsv(path):
    with open(path) as f:
        lines = [x.rstrip("\n").split("\t") for x in f if x.strip() and not x.startswith("#")]
    return [dict(zip(lines[0], x)) for x in lines[1:]]


# ---------------------------------------------------------------- positions

def shift_range(seq, cut, dlen, ins):
    """All places where the same indel gives the same result.

    `cut` is 0-based: the deletion starts at seq[cut], the insertion goes before seq[cut].
    Returns (leftmost cut, its letters, rightmost cut).
    """
    if dlen:
        lo = cut
        while lo > 0 and seq[lo - 1] == seq[lo + dlen - 1]:
            lo -= 1
        hi = cut
        while hi + dlen < len(seq) and seq[hi] == seq[hi + dlen]:
            hi += 1
        return lo, seq[lo:lo + dlen], hi
    lo, left = cut, ins
    while lo > 0 and seq[lo - 1] == left[-1]:
        left = left[-1] + left[:-1]
        lo -= 1
    hi, right = cut, ins
    while hi < len(seq) and seq[hi] == right[0]:
        right = right[1:] + right[0]
        hi += 1
    return lo, left, hi


def repeated_sites(contigs, sites, k=REPEAT_K, flank=REPEAT_FLANK):
    """Which (contig index, 0-based position) are close to a word that occurs twice or more."""
    words = {}
    for site in sites:
        seq = contigs[site[0]][1]
        lo, hi = max(0, site[1] - flank), min(len(seq), site[1] + flank)
        words[site] = {min(w, revcomp(w)) for w in (seq[i:i + k] for i in range(lo, hi - k + 1))}
    wanted = set().union(*words.values()) if words else set()
    wanted |= {revcomp(w) for w in wanted}
    count = {}
    for _, seq in contigs:
        for i in range(len(seq) - k + 1):
            w = seq[i:i + k]
            if w in wanted:
                w = min(w, revcomp(w))
                count[w] = count.get(w, 0) + 1
    return {s for s, ws in words.items() if any(count.get(w, 0) > 1 for w in ws)}


# ---------------------------------------------------------------- planting

class Planter:
    def __init__(self, contigs, seed):
        self.rng = random.Random(seed)
        self.a = [list(c) for c in contigs]
        for name, seq in self.a:
            if re.search("[^ACGT]", seq):
                raise ValueError(f"{name}: choose a slice with only A, C, G and T")
        self.used = [[] for _ in self.a]     # sorted (start, end) of places already taken
        self.edits = [[] for _ in self.a]    # (cut, deleted length, inserted letters, kind)
        self.rejected = 0                    # draws that would have changed nothing

    def random_seq(self, n):
        return "".join("ACGT"[self.rng.randrange(4)] for _ in range(n))

    def is_free(self, c, s, e, gap, margin):
        if s < margin or e > len(self.a[c][1]) - margin:
            return False
        lst = self.used[c]
        i = bisect.bisect_left(lst, (s, e))
        return not (i > 0 and lst[i - 1][1] + gap > s) and not (i < len(lst) and lst[i][0] - gap < e)

    def pick(self, length, gap, contig=None, margin=END_ZONE):
        """A free random place, as (contig index, 0-based start). Long contigs are chosen more often."""
        choices = range(len(self.a)) if contig is None else [contig]
        total = sum(len(self.a[c][1]) for c in choices)
        for _ in range(100000):
            x = self.rng.randrange(total)
            for c in choices:
                if x < len(self.a[c][1]):
                    break
                x -= len(self.a[c][1])
            if self.is_free(c, x, x + length, gap, margin):
                return c, x
        raise ValueError("no room left for more changes: use a longer slice")

    def take(self, c, s, e):
        bisect.insort(self.used[c], (s, e))

    def edit(self, c, cut, dlen, ins, kind):
        """Record one change. Returns False, and records nothing, if it would change nothing."""
        if self.a[c][1][cut:cut + dlen] == ins:
            self.rejected += 1
            return False
        self.edits[c].append((cut, dlen, ins, kind))
        return True

    def snp(self, c, pos):
        while not self.edit(c, pos, 1, "ACGT"[self.rng.randrange(4)], "SNP"):
            pass


def plant(contigs, seed):
    """Returns a dict: a, b (contig lists), variants, blocks, segments, events, rejected."""
    p = Planter(contigs, seed)
    rng = p.rng
    total = sum(len(s) for _, s in contigs)

    # 1. An exact repeat of 1500 bp, made by us, inside A itself.
    rep = 1500
    seq = p.a[0][1]
    src = 3000 + rng.randrange(1000)
    dst = len(seq) // 2 + rng.randrange(1000)
    p.a[0][1] = seq[:dst] + seq[src:src + rep] + seq[dst:]
    p.take(0, src, src + rep)
    p.take(0, dst, dst + rep)
    a = [tuple(c) for c in p.a]
    # two SNPs in each copy, never at the same place of the two copies
    for start, offsets in ((src, (400, 900)), (dst, (650, 1100))):
        for off in offsets:
            p.snp(0, start + off)

    # 2. Large changes.
    last = len(a) - 1
    events = []
    inv_len, tra_len = 4000, 3000
    c, inv = p.pick(inv_len, 2 * LARGE_GAP, contig=0, margin=2000)
    p.take(0, inv, inv + inv_len)
    c, tra = p.pick(tra_len, 2 * LARGE_GAP, contig=0, margin=2000)
    p.take(0, tra, tra + tra_len)
    tc, target = p.pick(1, 2 * LARGE_GAP, contig=last, margin=2000)
    p.take(tc, target, target + 1)
    for n in (500, 5000):
        c, s = p.pick(n, LARGE_GAP)
        p.take(c, s, s + n)
        p.edit(c, s, n, "", "big deletion")
        c, s = p.pick(1, LARGE_GAP)
        p.take(c, s, s + 1)
        p.edit(c, s, 0, p.random_seq(n), "big insertion")

    # 3. Small changes inside the inverted and the moved piece (the hard part of the bookkeeping).
    for s, n in ((inv, inv_len), (tra, tra_len)):
        p.snp(0, s + n // 4)
        p.edit(0, s + n // 2, 7, "", "indel")
        p.edit(0, s + 5 * n // 8, 0, p.random_seq(6), "indel")
        p.snp(0, s + 3 * n // 4)

    # 4. One SNP with 5 bases between it and the end of a contig, and one at the start of a contig.
    n = len(a[0][1])
    p.snp(0, n - 6)
    p.take(0, n - 6, n - 5)
    p.snp(last, 5)
    p.take(last, 5, 6)

    # 5. One base more or less inside a run of 5 or more equal letters.
    runs = [(c, m.start(), m.end()) for c, (_, s) in enumerate(a)
            for m in re.finditer("A{5,}|C{5,}|G{5,}|T{5,}", s)]
    want = max(6, min(200, total // 20000))
    for i in range(want):
        for _ in range(100000):
            c, s, e = runs[rng.randrange(len(runs))]
            if p.is_free(c, s, e, SMALL_GAP, END_ZONE):
                break
        else:
            raise ValueError("no free run of equal letters: use a longer slice")
        p.take(c, s, e)
        mid = (s + e) // 2
        if i % 2:
            p.edit(c, mid, 1, "", "indel")
        else:
            p.edit(c, mid, 0, a[c][1][s], "indel")

    # 6. SNPs side by side, SNPs close together, and copies of the neighbour (tandem duplications).
    for size in (2, 2, 2, 3):
        c, s = p.pick(size, SMALL_GAP)
        p.take(c, s, s + size)
        for i in range(size):
            p.snp(c, s + i)
    c, s = p.pick(40, SMALL_GAP)
    p.take(c, s, s + 40)
    for off in (0, 11, 25, 39):
        p.snp(c, s + off)
    for unit in (3, 12):
        c, s = p.pick(unit, SMALL_GAP)
        p.take(c, s, s + unit)
        p.edit(c, s, 0, a[c][1][s:s + unit], "indel")

    # 7. Indels of 2 to 50 bases, and single SNPs, everywhere.
    for i in range(max(12, min(400, total // 10000))):
        n = 2 + rng.randrange(49)
        c, s = p.pick(n, SMALL_GAP)
        p.take(c, s, s + n)
        if i % 2:
            p.edit(c, s, n, "", "indel")
        else:
            p.edit(c, s, 0, p.random_seq(n), "indel")
    for _ in range(max(40, min(2500, total // 2000))):
        c, s = p.pick(1, SMALL_GAP)
        p.take(c, s, s + 1)
        p.snp(c, s)

    # 8. Order of the pieces of A in B. If there are two contigs or more, the last one is also
    #    written on the other strand.
    pieces = [[(c, 0, len(s), "+")] for c, (_, s) in enumerate(a)]

    def split(c, at):
        for lst in pieces:
            for i, (pc, s, e, d) in enumerate(lst):
                if pc == c and s < at < e:
                    lst[i:i + 1] = [(pc, s, at, d), (pc, at, e, d)]
                    return

    for cut in (inv, inv + inv_len, tra, tra + tra_len):
        split(0, cut)
    split(tc, target)
    pieces[0] = [(c, s, e, "-") if s == inv else (c, s, e, d) for c, s, e, d in pieces[0]]
    moved = (0, tra, tra + tra_len, "+")
    pieces[0].remove(moved)
    lst = pieces[tc]
    lst.insert([(c, s) for c, s, _, _ in lst].index((tc, target)), moved)
    if last > 0:
        flip = {"+": "-", "-": "+"}
        pieces[last] = [(c, s, e, flip[d]) for c, s, e, d in reversed(pieces[last])]
    if revcomp(a[0][1][inv:inv + inv_len]) == a[0][1][inv:inv + inv_len]:
        raise ValueError("the inversion changes nothing: use another seed")

    # 9. Write B and the truth.
    zones = Zones(a, p.edits, [(0, inv), (0, inv + inv_len), (0, tra), (0, tra + tra_len), (tc, target)])
    # In the truth every base is in a block, so the table of segments stays empty.
    b, variants, blocks, segments = [], [], [], []
    for bi, lst in enumerate(pieces):
        bname, done, parts = f"copy_{bi + 1}", 0, []
        for c, s, e, strand in lst:
            aname, aseq = a[c]
            out, at, size, rows, nsnp, ndel = [], s, 0, [], 0, 0
            for cut, dlen, ins, kind in sorted(x for x in p.edits[c] if s <= x[0] < e):
                hi = cut
                if kind != "SNP":
                    cut, letters, hi = shift_range(aseq, cut, dlen, ins)
                    ins = "" if dlen else letters
                out.append(aseq[at:cut] + ins)
                size += cut - at
                rows.append((cut, dlen, ins, kind, hi, size))
                size += len(ins)
                at = cut + dlen
                nsnp += kind == "SNP"
                ndel += 0 if kind == "SNP" else dlen
            out.append(aseq[at:e])
            size += e - at
            text = "".join(out)
            assert len(text) == size
            parts.append(text if strand == "+" else revcomp(text))
            blk = dict(pair="AB", block=len(blocks) + 1, a_contig=aname, a_start=s + 1, a_end=e,
                       b_contig=bname, b_start=done + 1, b_end=done + size, strand=strand,
                       matches=e - s - ndel - nsnp, mismatches=nsnp)
            blocks.append(blk)
            if c == 0 and s in (inv, tra):
                events.append(dict(blk, event="inversion" if s == inv else "translocation"))
            for cut, dlen, ins, kind, hi, off in rows:
                low = done + off if strand == "+" else done + size - off - len(ins)
                row = dict(pair="AB", a_contig=aname, b_contig=bname, strand=strand,
                           zone=zones.of(c, cut, kind, dlen, ins))
                if kind == "SNP":
                    row.update(type="SNP", a_pos=cut + 1, a_pos_last=cut + 1, ref=aseq[cut], alt=ins,
                               length=1, b_pos=low + 1)
                elif dlen:
                    row.update(type="DEL", a_pos=cut + 1, a_pos_last=hi + 1, ref=aseq[cut:cut + dlen],
                               alt="-", length=dlen, b_pos=low)
                else:
                    row.update(type="INS", a_pos=cut, a_pos_last=hi, ref="-", alt=ins,
                               length=len(ins), b_pos=low + 1)
                variants.append(row)
                if kind.startswith("big"):
                    events.append(dict(event=kind, a_contig=aname, a_start=row["a_pos"],
                                       a_end=row["a_pos"] + max(dlen - 1, 0), b_contig=bname,
                                       b_start=row["b_pos"], b_end=row["b_pos"] + max(len(ins) - 1, 0),
                                       strand=strand))
            done += size
        b.append((bname, "".join(parts)))
    variants.sort(key=lambda r: ([n for n, _ in a].index(r["a_contig"]), r["a_pos"]))
    return dict(a=a, b=b, variants=variants, blocks=blocks, segments=segments, events=events,
                rejected=p.rejected)


class Zones:
    """The generator's own idea of an easy or a hard place."""

    def __init__(self, a, edits, breaks):
        self.a = a
        self.cuts = [sorted(x[0] for x in e) for e in edits]
        self.breaks = [(c, x) for c, x in breaks]
        for c, e in enumerate(edits):
            for cut, dlen, _, kind in e:
                if kind.startswith("big"):
                    self.breaks += [(c, cut), (c, cut + dlen)]
        sites = [(c, x[0] + d) for c, e in enumerate(edits) for x in e for d in {0, x[1]}]
        # after left-alignment the position can move a little, so look the zone up by the nearest site
        self.repeated = repeated_sites(a, sites)

    def of(self, c, cut, kind, dlen, ins):
        seq, found = self.a[c][1], []
        if any(rc == c and abs(rp - cut) <= 60 for rc, rp in self.repeated):
            found.append("repeat")
        if cut < END_ZONE or cut + dlen > len(seq) - END_ZONE:
            found.append("contig_end")
        if kind != "SNP" and not kind.startswith("big"):
            letters = set(ins or seq[cut:cut + dlen])
            run = re.match(r"(.)\1*", seq[cut:cut + 60])
            if len(letters) == 1 and run.group(1) in letters and len(run.group()) >= HOMOPOLYMER:
                found.append("homopolymer")
            elif ins and shift_range(seq, cut, 0, ins)[2] - cut >= len(ins):
                found.append("tandem")
        near = [x for x in self.cuts[c] if abs(x - cut) <= CLUSTER]
        if len(near) > 1 and not kind.startswith("big"):
            found.append("cluster")
        if kind.startswith("big") or any(rc == c and abs(rp - cut) <= BREAK_ZONE for rc, rp in self.breaks):
            found.append("breakpoint")
        return ",".join(found) or "clear"


def save(result, prefix):
    write_fasta(prefix + ".A.fna", result["a"])
    write_fasta(prefix + ".B.fna", result["b"])
    write_tsv(prefix + ".truth.variants.tsv", VAR_COLS, result["variants"])
    write_tsv(prefix + ".truth.blocks.tsv", BLOCK_COLS, result["blocks"])
    write_tsv(prefix + ".truth.segments.tsv", SEG_COLS, result["segments"])
    write_tsv(prefix + ".truth.events.tsv", EVENT_COLS,
              [{k: r[k] for k in EVENT_COLS} for r in result["events"]])


# ---------------------------------------------------------------- independent check of the truth

def verify(prefix):
    """Rebuild B from A and the truth files only. Returns a list of problems (empty = good).

    This function does not use the planting code. It reads the files back from disk, works from
    right to left, and finds the possible positions of each indel by trying them all.
    """
    problems = []
    a, b = dict(read_fasta(prefix + ".A.fna")), dict(read_fasta(prefix + ".B.fna"))
    variants = read_tsv(prefix + ".truth.variants.tsv")
    blocks = read_tsv(prefix + ".truth.blocks.tsv")
    rebuilt = {name: ["?"] * len(seq) for name, seq in b.items()}
    covered = {name: bytearray(len(seq)) for name, seq in a.items()}
    used = 0
    for bl in blocks:
        s, e = int(bl["a_start"]), int(bl["a_end"])
        for i in range(s - 1, e):
            if covered[bl["a_contig"]][i]:
                problems.append(f"block {bl['block']}: base {i + 1} of A is used twice")
                break
        covered[bl["a_contig"]][s - 1:e] = b"\1" * (e - s + 1)
        text = list(a[bl["a_contig"]][s - 1:e])
        mine = [v for v in variants if v["a_contig"] == bl["a_contig"] and s <= int(v["a_pos"]) <= e]
        used += len(mine)
        for v in sorted(mine, key=lambda v: -int(v["a_pos"])):
            i, n = int(v["a_pos"]) - s, int(v["length"])
            if v["type"] == "INS":
                text[i] += v["alt"]
            else:
                if "".join(text[i:i + len(v["ref"])]) != v["ref"]:
                    problems.append(f"{v['type']} at {v['a_pos']}: ref letters are not in A")
                text[i:i + len(v["ref"])] = [v["alt"]] if v["type"] == "SNP" else [""] * n
        text = "".join(text)
        if bl["strand"] == "-":
            text = revcomp(text)
        bs, be = int(bl["b_start"]), int(bl["b_end"])
        if len(text) != be - bs + 1:
            problems.append(f"block {bl['block']}: wrong length in B")
        rebuilt[bl["b_contig"]][bs - 1:be] = list(text)
    if used != len(variants):
        problems.append(f"{len(variants)} changes listed but {used} used")
    for name, seq in b.items():
        if "".join(rebuilt[name]) != seq:
            problems.append(f"{name}: the rebuilt sequence is not equal to B")
    for name in a:
        if 0 in covered[name]:
            problems.append(f"{name}: some bases of A are in no block")
    for v in variants:
        seq, pos, n = a[v["a_contig"]], int(v["a_pos"]), int(v["length"])
        if v["type"] == "SNP":
            if v["ref"] == v["alt"]:
                problems.append(f"SNP at {pos} changes nothing")
            base = b[v["b_contig"]][int(v["b_pos"]) - 1]
            if (base if v["strand"] == "+" else revcomp(base)) != v["alt"]:
                problems.append(f"SNP at {pos}: b_pos does not point to the new base")
            continue
        lo, hi = max(1 if v["type"] == "DEL" else 0, pos - 150), min(len(seq), pos + 150)
        if v["type"] == "DEL":
            ws, we = max(0, lo - 1), min(len(seq), hi + n + 5)
            target = seq[ws:pos - 1] + seq[pos - 1 + n:we]
            same = [q for q in range(lo, hi + 1) if q - 1 + n <= we
                    and seq[ws:q - 1] + seq[q - 1 + n:we] == target]
        else:
            ws, we = max(0, lo - 1), min(len(seq), hi + 5)
            target = seq[ws:pos] + v["alt"] + seq[pos:we]
            same = [q for q in range(lo, hi + 1)
                    if seq[ws:q] == target[:q - ws] and seq[q:we] == target[q - ws + n:]]
        if (same[0], same[-1]) != (pos, int(v["a_pos_last"])):
            problems.append(f"{v['type']} at {pos}-{v['a_pos_last']}: by trial it is {same[0]}-{same[-1]}")
    return problems


# ---------------------------------------------------------------- simulated reads

def simulate_reads(contigs, prefix, seed, coverage=40, read_len=150, insert=350, error=0.005):
    """Paired reads from both strands, with substitution errors. Writes PREFIX_R1.fq.gz and _R2.fq.gz."""
    rng = random.Random(seed)
    files = [[], []]
    n = 0
    for name, seq in contigs:
        for _ in range(len(seq) * coverage // (2 * read_len)):
            s = rng.randrange(len(seq) - insert + 1)
            frag = seq[s:s + insert]
            if rng.randrange(2):
                frag = revcomp(frag)
            n += 1
            for out, read in zip(files, (frag[:read_len], revcomp(frag)[:read_len])):
                read = list(read)
                qual = ["I"] * read_len
                for i in range(read_len):
                    if rng.random() < error:
                        read[i] = "ACGT".replace(read[i], "")[rng.randrange(3)]
                        qual[i] = "+"
                out.append(f"@read{n}\n{''.join(read)}\n+\n{''.join(qual)}\n")
    paths = []
    for i, out in enumerate(files, 1):
        paths.append(f"{prefix}_R{i}.fq.gz")
        with open(paths[-1], "wb") as f:
            f.write(gzip.compress("".join(out).encode(), 1, mtime=0))
    return paths


def cut_slice(contigs, start, length, parts):
    """Take one slice of the first contig and cut it in `parts` pieces (each about half the one before)."""
    seq = contigs[0][1][start - 1:start - 1 + length]
    out, at, unit = [], 0, len(seq) / (2 ** parts - 1)
    for i in range(parts):
        end = len(seq) if i == parts - 1 else at + round(unit * 2 ** (parts - 1 - i))
        out.append((f"ctg{i + 1}", seq[at:end]))
        at = end
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fasta", nargs="?")
    ap.add_argument("--start", type=int, default=1)
    ap.add_argument("--length", type=int, default=200000)
    ap.add_argument("--contigs", type=int, default=2)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="planted")
    ap.add_argument("--verify", metavar="PREFIX", help="only check files made before")
    arg = ap.parse_args()
    if arg.verify:
        prefix = arg.verify
    elif arg.fasta:
        prefix = arg.out
        result = plant(cut_slice(read_fasta(arg.fasta), arg.start, arg.length, arg.contigs), arg.seed)
        save(result, prefix)
        zones = {}
        for v in result["variants"]:
            zones[v["zone"]] = zones.get(v["zone"], 0) + 1
        print(f"{len(result['variants'])} changes planted, {result['rejected']} draws rejected (no change)")
        print("zones:", ", ".join(f"{k} {n}" for k, n in sorted(zones.items())))
    else:
        ap.error("give a FASTA file, or --verify PREFIX")
    problems = verify(prefix)
    for p in problems[:20]:
        print("PROBLEM", p)
    print("truth check:", "FAILED" if problems else "A + truth list = B, exactly")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
