#!/usr/bin/env python3
"""Small cases from the independent code review. Each one was a real mistake in an earlier version.
    python3 tests/review_cases.py          (about 15 seconds; needs Node.js)"""
import csv, json, os, random, subprocess, sys, tempfile, gzip
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
R = random.Random(11); bad = 0
dna = lambda n: ''.join(R.choice('ACGT') for _ in range(n))
turn = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
other = lambda c: {'A': 'C', 'C': 'A', 'G': 'T', 'T': 'G'}[c]

def run(*genomes, reads=None, extra=()):
    with tempfile.TemporaryDirectory() as d:
        files = []
        for i, g in enumerate(genomes):
            files.append(f'{d}/{i}.fna'); open(files[-1], 'w').write(f'>c{i}\n{g}\n')
        args = ['node', f'{ROOT}/cli.mjs', *files, '--json', f'{d}/o.json', '--tsv', f'{d}/o', *extra]
        if reads: open(f'{d}/r.fq', 'w').write(reads); args += ['--reads-a', f'{d}/r.fq']
        p = subprocess.run(args, capture_output=True, text=True)
        if p.returncode: return p, None, None, None
        t = {k: list(csv.DictReader(open(f'{d}/o.{k}.tsv'), delimiter='\t')) for k in ('variants', 'blocks', 'segments')}
        return p, json.load(open(f'{d}/o.json')), t, None
def check(name, good, info=''):
    global bad; bad += not good; print(('PASS  ' if good else 'FAIL  ') + name + ('' if good else f'   {info}'))

g = dna(30000)
for n in (100, 500, 1500, 2000, 5000):                      # an inversion of any size is an inversion
    _, j, t, _ = run(g, g[:12000] + turn(g[12000:12000 + n]) + g[12000 + n:]); p = j['pairs']['AB']
    check(f'inversion of {n} bases', p['inverted'] == 1 and p['snps'] == 0 and p['afA'] > 0.999, (p['inverted'], p['snps'], p['afA']))

# a piece that moved to another place, of any size, on both strands
for n in (200, 1000, 3000, 8000):
    for strand in '+-':
        piece = g[5000:5000 + n]; rest = g[:5000] + g[5000 + n:]; b = rest[:15000] + (piece if strand == '+' else turn(piece)) + rest[15000:]
        _, j, t, _ = run(g, b); p = j['pairs']['AB']
        check(f'moved piece of {n} bases, strand {strand}', p['moved'] == 1 and p['snps'] == 0 and p['afA'] > 0.999 and p['afB'] > 0.999, (p['moved'], p['snps'], p['afA'], p['blocks']))

# real rRNA operons: the first 180 kb of B. subtilis 168 and natto have two copies each, at the same places
first = lambda name: ''.join(l.strip() for l in gzip.open(f'{ROOT}/examples/{name}', 'rt').read().split('>')[1].splitlines()[1:])[:180000]
_, j, t, _ = run(first('Bsubtilis_168.fna.gz'), first('Bsubtilis_natto_BEST195.fna.gz')); p = j['pairs']['AB']
check('rRNA operons find the partner at the same place', p['moved'] == 0 and p['afA'] > 0.99, (p['moved'], p['blocks'], p['afA']))

# different copies of a 5 kb repeat: each copy must find the copy at the same place
operon = dna(5000); mutate = lambda s, k: ''.join(other(c) if R.random() < k else c for c in s)
one, two, three = operon, mutate(operon, .02), mutate(operon, .02); left, mid, mid2, right = dna(20000), dna(20000), dna(20000), dna(20000)
_, j, t, _ = run(left + one + mid + two + mid2 + three + right, left + mutate(one, .002) + mid + mutate(two, .002) + mid2 + mutate(three, .002) + right); p = j['pairs']['AB']
check('different repeat copies: one block', p['moved'] == 0 and p['blocks'] == 1 and p['afA'] > 0.999, (p['moved'], p['blocks'], p['afA']))

# a piece moved to another place, and its middle part is inverted
big = g[4000:8000]; small = big[1000:3000]; rest = g[:4000] + g[8000:]
_, j, t, _ = run(g, rest[:16000] + big[:1000] + turn(small) + big[3000:] + rest[16000:]); p = j['pairs']['AB']
check('a piece inside the gap of a moved piece is found', p['inverted'] == 1 and p['moved'] == 3 and p['afA'] > 0.999 and p['afB'] > 0.999, (p['inverted'], p['moved'], p['afA']))

# the position of an inverted block in B, and its strand
_, j, t, _ = run(g, g[:12000] + turn(g[12000:14000]) + g[14000:]); v = [x for x in t['blocks'] if x['strand'] == '-']
check('an inverted block has the right place in B', len(v) == 1 and abs(int(v[0]['b_start']) - 12001) <= 5 and abs(int(v[0]['b_end']) - 14000) <= 5
      and int(v[0]['a_start']) - 12001 == 14000 - int(v[0]['b_end']), v)

# a file that contains the same genome twice
p, j, t, _ = run(g, g + g); check('the genome is twice in the file: a warning', j['pairs']['AB']['copies'] and any(w['code'] == 'several_copies' for w in j['warnings']), j['warnings'])
shared = g[9000:12000]; shared = ''.join(other(x) if i % 100 == 50 else x for i, x in enumerate(shared))
_, j, t, _ = run(g, dna(14000) + shared + dna(13000)); p = j['pairs']['AB']
check('only 10% aligns: no SNP list, and no "several copies"', p['mode'] == 'proteins' and p['alignedMismatches'] == 30 and not t['variants'] and not p['copies'], (p['mode'], p['alignedMismatches'], len(t['variants'])))

a = dna(6000); b = a[:3000] + 'N' * 10 + a[3010:]; c = a[:3005] + other(a[3005]) + a[3006:]
_, j, t, _ = run(a, b, c); check('three genomes: N in B is not "the same as A"', j['three']['core'] == 5990 and j['three']['oddC'] == 0, j['three'])
_, j, t, _ = run(a, c, b); check('three genomes: N in C is not "the same as A"', j['three']['core'] == 5990 and j['three']['oddB'] == 0, j['three'])

codons = [x + y + z for x in 'ACGT' for y in 'ACGT' for z in 'ACGT' if x + y + z not in ('TAA', 'TAG', 'TGA', 'ATG', 'GTG', 'TTG', 'TTA', 'CTA', 'TCA', 'CAT', 'CAC', 'CAA')]
gene = 'ATG' + ''.join(R.choice(codons) for _ in range(300)) + 'TAA'; a = dna(2000) + gene + dna(2000); s = 2000
_, j, t, _ = run(a, a[:s - 100] + a[s + len(gene) + 40:]); v = [x for x in t['variants'] if x['type'] == 'DEL']
check('a deleted gene is reported', len(v) == 1 and v[0]['effect'] == 'gene cut or lost', v)
_, j, t, _ = run(a, a[:s + 300] + a[s + 309:]); v = [x for x in t['variants'] if x['type'] == 'DEL']
check('9 bases inside a gene: in-frame', len(v) == 1 and v[0]['effect'] == 'in-frame indel', v)
q = s + 300; codon_n = a[:q + 2] + 'N' + a[q + 3:]; snp = lambda x: x[:q] + other(x[q]) + x[q + 1:]
for name, x, y in (('N in A', codon_n, snp(a)), ('N in B', a, snp(codon_n))):
    _, j, t, _ = run(x, y); v = [r for r in t['variants'] if r['type'] == 'SNP']; check(f'{name}: the effect in this codon is unknown', len(v) == 1 and v[0]['effect'] == 'unknown', v)

fq = lambda ch: ''.join(f'@r{i}\n{g[i * 50:i * 50 + 150]}\n+\n{ch * 150}\n' for i in range(590))
p, j, *_ = run(g, g, reads=fq('I')); check('reads that are all Q40: no Phred+64 warning', all(w['code'] != 'phred64' for w in j['warnings']), j['warnings'])
p, j, *_ = run(g, g, reads=fq('h')); check('old Illumina qualities: Phred+64 warning', any(w['code'] == 'phred64' for w in j['warnings']), j['warnings'])
p, *_ = run(g, g, extra=('--html', '/no/such/folder/x.html')); check('missing output folder: a clear message', p.returncode == 2 and p.stderr.startswith('ERROR') and ' at ' not in p.stderr, p.stderr[:200])
_, j, *_ = run(g[:3000], g); check('a small genome inside a large one is compared base by base', j['pairs']['AB']['mode'] == 'letters', j['pairs']['AB']['mode'])
def refuse(name, words, *args):
    p = subprocess.run(['node', f'{ROOT}/cli.mjs', *args], capture_output=True, text=True)
    check(name, p.returncode == 2 and p.stderr.startswith('ERROR') and words in p.stderr and '\n    at ' not in p.stderr, p.stderr[:200])
with tempfile.TemporaryDirectory() as d:
    f = f'{d}/a.fna'; open(f, 'w').write(f'>c\n{g}\n'); r = f'{d}/r.fq'; open(r, 'w').write(fq('I'))
    refuse('the output file is a folder: a clear message', 'cannot be written', f, f, '--json', d)
    refuse('an option without a file name', 'must follow', f, f, '--json')
    refuse('reads for a genome that is not there', 'no genome C', f, f, '--reads-c', r)
    refuse('the same reads twice', 'given twice', f, f, '--reads-a', r, '--reads-a', r)
    m = f'{d}/m.fq'; open(m, 'w', newline='').write(fq('I').replace('\n', '\r')); refuse('reads with very old line ends', 'line ends', f, f, '--reads-a', m)
    z = f'{d}/z.fna.gz'; open(z, 'wb').write(gzip.compress(gzip.compress(open(f, 'rb').read()))); refuse('gzip inside gzip', 'compressed twice', z, f)
    j2 = f'{d}/two.fna'; open(j2, 'w').write(f'>c\n{g[:9000]}>d\n{g[9000:]}\n')
    p = subprocess.run(['node', f'{ROOT}/cli.mjs', j2, f], capture_output=True, text=True); check('">" inside a line: a warning', p.returncode == 0 and 'middle of a line' in p.stderr, p.stderr[:200])
print('\nAll passed.' if not bad else f'\n{bad} FAILED'); sys.exit(bool(bad))
