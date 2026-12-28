#!/usr/bin/env python3
"""Makes the four small files of the browser test. They are simulated: no real organism.
    python3 tests/browser/make.py
B is A with 12 SNPs, one insertion and one deletion. Two more SNPs are only in the FASTA file of B, not in
its reads: they imitate assembly errors. The reads have 150 bases, 30x depth and 0.2% errors."""
import gzip, os, random
R = random.Random(2026); HERE = os.path.dirname(os.path.abspath(__file__)); N = 20000
turn = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA')); swap = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}
a = ''.join(R.choice('ACGT') for _ in range(N)); true_b = list(a)
for i in range(12): p = 800 + i * 1500; true_b[p] = swap[true_b[p]]
true_b[5000] += 'ACGGT'; true_b[12000:12007] = [''] * 7
b = list(true_b)
for p in (3100, 15100): b[p] = swap[b[p]]
def write_fasta(name, title, s): open(os.path.join(HERE, name), 'w', newline='\n').write(f'>{title}\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n')
def write_reads(name, s):
    out = []
    for i in range(len(s) * 30 // 150):
        p = R.randrange(len(s) - 150); r = s[p:p + 150]; r = turn(r) if R.random() < .5 else r
        out.append(f'@read{i + 1}\n' + ''.join(R.choice('ACGT') if R.random() < .002 else c for c in r) + '\n+\n' + 'I' * 120 + 'F' * 30 + '\n')
    with open(os.path.join(HERE, name), 'wb') as f: f.write(gzip.compress(''.join(out).encode(), 9, mtime=0))
write_fasta('a.fna', 'testA simulated genome A', a); write_fasta('b.fna', 'testB simulated genome B', ''.join(b))
write_reads('a.fastq.gz', a); write_reads('b.fastq.gz', ''.join(true_b))
