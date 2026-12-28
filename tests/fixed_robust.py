#!/usr/bin/env python3
"""Memory, threads, signals, files and options. Each case was a real mistake in an earlier version.
    python3 tests/fixed_robust.py [--engine COMMAND]
Some cases need Linux and a C compiler (cc): they make one request for memory or one thread fail."""
import gzip, json, os, random, shutil, signal, statistics, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
import built
ENGINE = built.options(__doc__).engine
HERE = os.path.dirname(os.path.abspath(__file__))
R = random.Random(23); bad = 0; K = 21
LINUX, POSIX = sys.platform.startswith('linux'), os.name == 'posix'
turn = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
other = lambda c: {'A': 'C', 'C': 'A', 'G': 'T', 'T': 'G'}[c]
swap = lambda s, *places: ''.join(other(c) if i in places else c for i, c in enumerate(s))
def dna(n): return R.getrandbits(8 * n).to_bytes(n, 'little').translate(bytes(b'ACGT'[i & 3] for i in range(256))).decode()

def check(name, good, info=''):
    global bad; bad += not good; print(('PASS  ' if good else 'FAIL  ') + name + ('' if good else f'   {str(info)[:600]}'), flush=True)
def skip(name): print('SKIP  ' + name)
def run(*words, limit=60, **more):
    """Exit code, output, messages. Code 'hangs' = it did not end in time."""
    try: p = subprocess.run([*ENGINE, *words], capture_output=True, stdin=subprocess.DEVNULL, timeout=limit, **more)
    except subprocess.TimeoutExpired: return 'hangs', '', ''
    return p.returncode, p.stdout.decode(), p.stderr.decode()
def write(path, *contigs):
    with open(path, 'w', newline='\n') as f: f.writelines(f'>{name}\n{s}\n' for name, s in contigs)
    return path
def read(path):
    with open(path, 'rb') as f: return f.read()

# ---------------------------------------------------------------- the depth along the genome, and places without support

def truth(contigs, reads, window):
    """The same numbers, counted in another way: a dictionary of all 21-mers, and one mark for each base."""
    canonical = lambda w: min(w, turn(w))
    def words(s): return ((i, canonical(s[i:i + K])) for i in range(len(s) - K + 1) if 'N' not in s[i:i + K])
    seen, copies = {}, {}
    for _, s in contigs:
        for _, w in words(s): copies[w] = copies.get(w, 0) + 1
    for s in reads:
        for _, w in words(s):
            if w in copies: seen[w] = seen.get(w, 0) + 1
    depth, track, places = [], [], []
    for c, (_, s) in enumerate(contigs):
        once, tested, supported, junction = [[] for _ in range(0, len(s), window)], [False] * len(s), [False] * len(s), []
        for i, w in words(s):
            if copies[w] == 1: once[i // window].append(seen.get(w, 0))
            tested[i:i + K] = [True] * K
            if w in seen: supported[i:i + K] = [True] * K
            elif i and s[i - 1:i + K].count('N') == 0 and canonical(s[i - 1:i - 1 + K]) not in seen: junction[-1][1] = i
            else: junction.append([i, i])
        everything = sum(once, [])
        depth.append(statistics.median(everything) if everything else None)
        track += [statistics.median(x) if x else None for x in once]
        for first, last in junction:                        # 21-mers in a row that no read has
            alone = [i for i in range(first, last + K) if tested[i] and not supported[i]]
            places.append((c, alone[0] + 1 if alone else None, len(alone), last - first + 1))
    return depth, track, places

def depth_cases(d):
    def sample(s, depth, size=100):                         # reads without errors, on both strands of a circle
        for _ in range(len(s) * depth // size):
            i = R.randrange(len(s)); r = (s + s[:size])[i:i + size]; yield turn(r) if R.random() < .5 else r
    chromosome, plasmid, repeat = dna(24000), dna(3000), dna(700)
    chromosome = chromosome[:4000] + repeat + chromosome[4700:9000] + repeat + chromosome[9700:]
    reads = [*sample(chromosome, 30), *sample(plasmid, 120)]
    wrong = swap(chromosome, 12000, 15000, 15010)           # one wrong base, then two that are near each other
    wrong = wrong[:18000] + wrong[18001:20000] + 'N' * 50 + wrong[20050:]   # one base is missing, and an unknown part
    contigs = [('chromosome', wrong), ('plasmid', plasmid), ('foreign', dna(1500)), ('short', plasmid[100:115])]
    write(f'{d}/a.fna', *contigs); write(f'{d}/b.fna', ('chromosome', chromosome))
    with gzip.open(f'{d}/a.fq.gz', 'wt', newline='\n', compresslevel=1) as f: f.writelines(f'@r\n{r}\n+\n{"I" * len(r)}\n' for r in reads)
    code, _, err = run(f'{d}/a.fna', f'{d}/b.fna', '--reads-a', f'{d}/a.fq.gz', '--json', f'{d}/o.json')
    genome = json.load(open(f'{d}/o.json'))['genomes'][0] if code == 0 else {}
    r = genome.get('reads', {})
    if 'contigDepth' not in r: check('reads: the depth of each contig and of each window, and unsupported places', False, err or 'they are not in the results'); return
    depth, track, places = truth(contigs, reads, genome['gcWindow'])
    check('reads: median depth of each contig', r['contigDepth'] == depth, (r['contigDepth'], depth))
    check('reads: a plasmid with 4 times the depth of the chromosome', 3.6 < depth[1] / depth[0] < 4.4 and depth[2] == 0 and depth[3] is None, depth)
    check('reads: depth in the windows of the GC graph', r['depthTrack'] == track and len(track) == len(genome['gcTrack']), (r['depthTrack'], track))
    found = [(u['contig'], u['start'] if u['length'] else None, u['length'], u['words']) for u in r['unsupported']]
    check('reads: all places without support, the longest first', sorted(found, key=str) == sorted(places, key=str) and found == sorted(found, key=lambda x: (-x[2], -x[3])), (found, places))
    check('reads: number of these places, and of their bases', (r['unsupportedCount'], r['unsupportedBases']) == (len(places), sum(x[2] for x in places)), r['unsupportedCount'])
    starts = {(u['contig'], u['start'], u['length']) for u in r['unsupported']}
    check('reads: one wrong base, two near each other, and a missing base are at the right place', {(0, 12001, 1), (0, 15001, 11), (0, 18001, 0), (2, 1, 1500)} <= starts, sorted(starts))

# ---------------------------------------------------------------- options and texts

def option_cases(d, a, b):
    code, out, _ = run('--help')
    check('--help does not promise that --json has all numbers', code == 0 and 'all numbers' not in out, out)
    for option in ('--html', '--json', '--tsv', '--vcf', '--reads-a'):
        code, _, err = run(a, b, option, '')
        check(f'{option} with an empty name is refused', code == 2 and err.startswith(f'ERROR {option}: ') and 'empty' in err, (code, err))
    for option in ('--html', '--json', '--tsv', '--vcf'):
        code, _, err = run(a, b, option, f'{d}/x1', option, f'{d}/x2')
        check(f'{option} two times is refused', code == 2 and 'twice' in err and not any(x.startswith('x') for x in os.listdir(d)), (code, err))
    if POSIX:
        gone = f'{d}/gone'; os.mkdir(gone)
        script = 'cd "$1" && rmdir "$1" && shift && exec "$@"'
        p = subprocess.run(['sh', '-c', script, 'sh', gone, *ENGINE, a, b, '--reads-a', 'r.fq', '--json', 'o.json'], capture_output=True, text=True)
        check('the folder of the terminal was deleted: a clear message', p.returncode == 2 and p.stderr.startswith('ERROR ') and 'unexpected' not in p.stderr, (p.returncode, p.stderr))
    # The answer in the terminal is never rounded up to "the same".
    s = dna(400000)
    code, out, _ = run(write(f'{d}/one.fna', ('c', s)), write(f'{d}/two.fna', ('c', swap(s, 200000) + 'A')))
    line = out.split('\n')[1]
    check('one SNP and one extra base: the terminal does not say 100', code == 0 and '; 1 SNP; 0 indels below' in line and '100.0' not in line and 'aligned 100% of A, >99.9% of B' in line and 'ANI 99.9' in line, line)
    line = run(f'{d}/one.fna', f'{d}/one.fna')[1].split('\n')[1]
    check('a genome against itself: the terminal says 100%', 'ANI 100%; aligned 100% of A, 100% of B; 0 SNPs;' in line, line)

# ---------------------------------------------------------------- input files

def input_cases(d, a, b):
    with gzip.open(f'{d}/empty.gz', 'wb'): pass
    for words, what in (((a, f'{d}/empty.gz'), 'FASTA'), ((a, b, '--reads-a', f'{d}/empty.gz'), 'FASTQ')):
        code, _, err = run(*words)
        check(f'gzip data of an empty {what} file', (code, err.replace('\r\n', '\n')) == (2, 'ERROR empty.gz: the file is empty.\n'), (code, err))
    if POSIX:
        os.mkfifo(f'{d}/pipe')
        for words, what in (((a, f'{d}/pipe'), 'a genome'), ((a, b, '--reads-b', f'{d}/pipe'), 'reads'), ((a, '/dev/null'), 'a genome (/dev/null)')):
            code, _, err = run(*words)
            check(f'a pipe or a device as {what}', code == 2 and 'not a normal file' in err and 'does not exist' not in err, (code, err))
        if os.geteuid():
            os.mkdir(f'{d}/closed'); shutil.copy(b, f'{d}/closed/b.fna'); os.chmod(f'{d}/closed', 0)
            code, _, err = run(a, f'{d}/closed/b.fna')
            os.chmod(f'{d}/closed', 0o700)
            check('a file in a folder without permission does not "not exist"', code == 2 and 'permission' in err, (code, err))
    # The largest genome: 20,000,000 bases, not counted with the places between the contigs. And still no block over two contigs.
    ends = [dna(400) for _ in range(4)]
    s = dna(20000000 - 1600); cuts = [len(s) * i // 1996 for i in range(1997)]
    contigs = [(f'c{i}', s[p:q]) for i, (p, q) in enumerate(zip(cuts, cuts[1:]))] + [(f'z{i}', e) for i, e in enumerate(ends)]
    write(f'{d}/large.fna', *contigs); write(f'{d}/ends.fna', ('all', ''.join(ends)))
    code, _, err = run(f'{d}/large.fna', f'{d}/ends.fna', '--tsv', f'{d}/large')
    blocks = [x.split('\t') for x in read(f'{d}/large.blocks.tsv').decode().split('\n')[1:-1]] if code == 0 else []
    got = sorted((x[2], x[3], x[4]) for x in blocks)
    check('20,000,000 bases in 2,000 contigs: accepted, and the contigs stay apart', code == 0 and got == [(f'z{i}', '1', '400') for i in range(4)], (code, err, got[:9]))
    with open(f'{d}/large.fna', 'a') as f: f.write('A\n')
    code, _, err = run(f'{d}/large.fna', b)
    check('20,000,001 bases: refused', code == 2 and 'larger than 20 million bases' in err, (code, err))
    # A header without a sequence does not change the checksum of the sequence.
    write(f'{d}/none.fna', ('x', ''), ('c', read(a).decode().split('\n')[1]), ('y', ''), ('z', ''))
    code, _, _ = run(a, f'{d}/none.fna', '--json', f'{d}/none.json')
    check('records without a sequence: still every letter is the same', code == 0 and json.load(open(f'{d}/none.json'))['pairs']['AB']['sameLetters'])

# ---------------------------------------------------------------- result files

def output_cases(d, a, b):
    d = os.path.join(d, 'out'); os.mkdir(d); at = lambda name: os.path.join(d, name)
    def refused(name, *words):
        before = {x: read(at(x)) for x in os.listdir(d)}
        code, out, err = run(a, *words)
        check(name, code == 2 and err.startswith('ERROR ') and before == {x: read(at(x)) for x in os.listdir(d)}, (code, err, os.listdir(d)))
    with open(at('r.json.3GZ-part'), 'w') as f: f.write('my notes')
    refused('NAME.3GZ-part of somebody else is never changed', b, '--json', at('r.json'))
    shutil.copy(b, at('q.json.3GZ-part'))
    refused('... also if it is an input', at('q.json.3GZ-part'), '--json', at('q.json'))
    refused('one result with the unfinished name of another', b, '--html', at('z'), '--json', at('z.3GZ-part'))
    if POSIX:
        with open(at('victim'), 'w') as f: f.write('my notes')
        os.symlink('victim', at('s.json.3GZ-part'))
        refused('... or a link to another file', b, '--json', at('s.json'))
        os.symlink('victim', at('l1')); os.symlink('victim', at('l2'))
        refused('two links to one file are one name', b, '--json', at('l1'), '--html', at('l2'))
        code, _, err = run(a, b, '--json', at('l1'))
        check('a link stays a link, and its file gets the result', code == 0 and os.path.islink(at('l1')) and read(at('victim')).startswith(b'{'), (code, err))
        import resource
        with open(at('old.html'), 'w') as f: f.write('old')
        small = lambda: resource.setrlimit(resource.RLIMIT_FSIZE, (50000, 50000))
        code, _, err = run(a, b, '--html', at('old.html'), '--json', at('new.json'), preexec_fn=small)
        check('no room for a complete file: a message, the old result stays, nothing new', code == 2 and err.startswith('ERROR ') and 'cannot be written' in err and read(at('old.html')) == b'old' and not os.path.exists(at('new.json')) and not os.path.exists(at('old.html.3GZ-part')), (code, err))
    if os.path.exists('/dev/full'):
        with open('/dev/full', 'w') as full: p = subprocess.run([*ENGINE, a, b], stdout=full, stderr=subprocess.PIPE, text=True)
        check('the answer cannot be printed, because the disk is full', p.returncode == 2 and 'the disk is full' in p.stderr, (p.returncode, p.stderr))

    # Two programs write the same results at the same time: never a mix of both, and always a clear end.
    tables = [f't.{x}.tsv' for x in ('variants', 'blocks', 'segments', 'proteins', 'summary')]
    kinds = []
    for x, y in ((a, b), (b, a)):
        run(x, y, '--tsv', at('t')); kinds.append([read(at(t)) for t in tables])
    problems = []
    for _ in range(60):
        two = [subprocess.Popen([*ENGINE, x, y, '--tsv', at('t'), '--threads', '2'], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True) for x, y in ((a, b), (b, a))]
        ends = [(p.communicate()[1], p.returncode) for p in two]
        clear = all(code == 0 or (code == 2 and 'Another 3GZ' in err) for err, code in ends) and any(code == 0 for _, code in ends)   # at least one of them is ready
        whole = [read(at(t)) for t in tables] in kinds
        if not clear or not whole or any(x.startswith('t.') and x not in tables for x in os.listdir(d)): problems.append((ends, whole))
    check('two programs with the same names of results: one complete set, and a message', not problems, (len(problems), problems[:1]))

# ---------------------------------------------------------------- Ctrl+C

def signal_cases(d, a, b):
    if not POSIX: skip('Ctrl+C'); return
    d = os.path.join(d, 'stop'); os.mkdir(d)
    place = {**os.environ, 'TMPDIR': d}
    def stopped(number, seconds, *words, ignore=False):
        p = subprocess.Popen([*ENGINE, *words, '--threads', '2'], env=place, cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
                             preexec_fn=lambda: signal.signal(number, signal.SIG_IGN if ignore else signal.SIG_DFL))      # also if the tests themselves run with nohup
        time.sleep(seconds); p.send_signal(number)
        start = time.time()
        try: err = p.communicate(timeout=300 if ignore else 30)[1]           # a program with a sanitizer is slow
        except subprocess.TimeoutExpired: p.kill(); err = 'hangs'; p.communicate()
        left = os.listdir(d)
        for x in left: shutil.rmtree(f'{d}/{x}', True) if os.path.isdir(f'{d}/{x}') else os.remove(f'{d}/{x}')
        return p.returncode, err, left, round(time.time() - start, 2)
    for number, name in ((signal.SIGINT, 'Ctrl+C'), (signal.SIGTERM, 'the end of a job (SIGTERM)'), (signal.SIGHUP, 'a closed terminal (SIGHUP)')):
        got = [stopped(number, seconds, '--example', '--html', 'c.html', '--tsv', 'c') for seconds in (.1, .3, .5)]
        # a fast computer can be ready before the signal: then all results are there
        check(f'{name}: it stops, says so, and leaves no file', all((code, err, left) == (130, 'Stopped. There is no result.\n', []) or (code == 0 and len(left) == 6) for code, err, left, _ in got) and any(x[0] == 130 for x in got), got)
        check(f'{name}: it takes less than 3 seconds', all(x[3] < 3 for x in got), got)
    code, err, left, _ = stopped(signal.SIGHUP, .1, '--example', '--json', 'c.json', ignore=True)
    check('nohup: a closed terminal does not stop it', code == 0 and left == ['c.json'], (code, err, left))

# ---------------------------------------------------------------- memory and threads

BROKEN = r'''
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
extern void* __libc_malloc(size_t);
static __thread long left __attribute__((tls_model("initial-exec"))) = -1;
static long number(const char* name) { const char* text = getenv(name); return text ? atol(text) : -1; }
static long at = -1, count = 0;
__attribute__((constructor)) static void start(void) { at = number("AT"); }
void* malloc(size_t size) {                     /* request number AT fails, or number FAIL after thread number AFTER, of the thread that made it */
  if (left >= 0 && left-- == 0) { errno = ENOMEM; return 0; }
  if (at >= 0 && __sync_fetch_and_add(&count, 1) == at) { errno = ENOMEM; return 0; }
  return __libc_malloc(size);
}
int pthread_create(pthread_t* t, const pthread_attr_t* a, void* (*f)(void*), void* x) {
  static int made = 0;
  static int (*real)(pthread_t*, const pthread_attr_t*, void* (*)(void*), void*) = 0;
  if (!real) *(void**)&real = dlsym(RTLD_NEXT, "pthread_create");
  const int n = __sync_add_and_fetch(&made, 1);
  if (number("THREADS") >= 0 && n > number("THREADS")) return EAGAIN;
  const int result = real(t, a, f, x);
  if (n == number("AFTER")) left = number("FAIL");
  return result;
}
static int broken(const char* file) {           /* opening the file CLOSED needs memory that is not there */
  const char* end = getenv("CLOSED");
  if (!end || !file || strlen(file) < strlen(end) || strcmp(file + strlen(file) - strlen(end), end)) return 0;
  errno = ENOMEM;
  return 1;
}
FILE* fopen(const char* file, const char* mode) { if (broken(file)) return 0; FILE* (*real)(const char*, const char*); *(void**)&real = dlsym(RTLD_NEXT, "fopen"); return real(file, mode); }
FILE* fopen64(const char* file, const char* mode) { if (broken(file)) return 0; FILE* (*real)(const char*, const char*); *(void**)&real = dlsym(RTLD_NEXT, "fopen64"); return real(file, mode); }
int open(const char* file, int flags, int mode) { if (broken(file)) return -1; int (*real)(const char*, int, int); *(void**)&real = dlsym(RTLD_NEXT, "open"); return real(file, flags, mode); }
int open64(const char* file, int flags, int mode) { if (broken(file)) return -1; int (*real)(const char*, int, int); *(void**)&real = dlsym(RTLD_NEXT, "open64"); return real(file, flags, mode); }
'''

def memory_cases(d, a, b):
    if not LINUX: skip('memory and threads'); return
    import resource
    limited = lambda kilobytes: lambda: resource.setrlimit(resource.RLIMIT_AS, (kilobytes * 1024, kilobytes * 1024))
    if 'Sanitizer' in run('--version', preexec_fn=limited(3000000))[2]: skip('memory and threads (a program with a sanitizer has its own memory)'); return
    got = [run('--example', '--threads', '256', '--quiet', preexec_fn=limited(4000000))[0] for _ in range(3)]
    check('256 threads and a limit of 4 GB: the example works', got == [0, 0, 0], got)
    most = resource.getrlimit(resource.RLIMIT_STACK)[1]; large = 65536 * 1024 if most == resource.RLIM_INFINITY else min(65536 * 1024, most)
    def servers(): resource.setrlimit(resource.RLIMIT_STACK, (large, most)); limited(4000000)()
    got = [run('--example', '--threads', '256', '--quiet', preexec_fn=servers)[0] for _ in range(3)]
    check('... also if the computer gives each thread a large stack (ulimit -s)', got == [0, 0, 0], (got, large))
    code, _, err = run('--example', '--threads', '24', preexec_fn=limited(300000))
    check('too little memory: the message says that fewer threads help', code == 3 and '--threads 4' in err and err.count('\n') == 1, (code, err))
    with open(f'{d}/r.fq', 'w') as f: f.writelines(f'@r\n{"ACGTTGCA" * 12}\n+\n{"I" * 96}\n' for _ in range(50))
    compiler = shutil.which('cc') or shutil.which('gcc') or shutil.which('clang')
    if not compiler: skip('one failing request for memory (there is no C compiler)'); return
    with open(f'{d}/broken.c', 'w') as f: f.write(BROKEN)
    library = f'{d}/broken.so'
    if subprocess.run([compiler, '-O1', '-shared', '-fPIC', f'{d}/broken.c', '-o', library, '-ldl'], capture_output=True).returncode: skip('one failing request for memory (it does not compile)'); return
    def broken(words=(), **what): return run(a, b, '--reads-a', f'{d}/r.fq', '--threads', '4', *words, limit=6, env={**os.environ, 'LD_PRELOAD': library, **{k: str(v) for k, v in what.items()}})
    want = broken()
    check('the test library changes nothing by itself', want[0] == 0 and '\ndigest ' in want[1] and 'LD_PRELOAD' not in want[2], want)
    with ThreadPoolExecutor(4) as pool:                     # threads 1 to 3 are the pool, number 4 unzips the reads
        places = [(after, fail) for after in (1, 2, 3, 4) for fail in range(4)]
        got = dict(zip(places, pool.map(lambda x: broken(AFTER=x[0], FAIL=x[1]), places)))
    good = lambda x: x == want or (x[0] == 3 and 'enough free memory' in x[2])
    for after, name in ((1, 'the first thread'), (2, 'the second thread'), (3, 'the last thread'), (4, 'the thread that unzips reads')):
        wrong = {k: v for k, v in got.items() if k[0] == after and not good(v)}
        check(f'no memory just after the start of {name}: no hang, no crash', not wrong, wrong)
    def everywhere(n):                                      # and once at any other place, also while the results are saved
        place = f'{d}/m{n}'; os.mkdir(place)
        code, _, err = broken(AT=n, words=('--json', f'{place}/r.json', '--tsv', f'{place}/r', '--html', f'{place}/r.html'))
        names = sorted(os.listdir(place)); same = code == 0 and len(names) == 7 and read(f'{place}/r.json')
        shutil.rmtree(place)
        return n, code, err[-150:], names if code else [], same
    with ThreadPoolExecutor(4) as pool: ends = list(pool.map(everywhere, range(25, 4000, 12)))
    whole = [x for x in ends if x[1] == 0]
    wrong = [x[:4] for x in ends if not ((x[1] == 0 and x[4] == whole[0][4]) or (x[1] == 3 and 'enough free memory' in x[2] and not x[3]))]
    check('one failing request at any place: the message or the right result, and no file is left', not wrong and len(ends) - len(whole) > 50, (len(wrong), len(whole), wrong[:3]))
    got = [broken(THREADS=n) for n in (0, 1, 3)]
    check('the system gives no more threads: the same result with fewer', got == [want] * 3, got)
    for name in ('/a.fna', '/r.fq'):
        code, _, err = broken(CLOSED=name)
        check(f'no memory to open {name[1:]}: not a problem of permissions', code == 3 and 'enough free memory' in err, (code, err))

with tempfile.TemporaryDirectory(prefix='3GZ_robust_') as folder:   # LD_PRELOAD does not allow a space in the path
    s = dna(6000)
    small = write(f'{folder}/a.fna', ('c', s)), write(f'{folder}/b.fna', ('c', swap(s, 3000)))
    option_cases(folder, *small)
    input_cases(folder, *small)
    output_cases(folder, *small)
    signal_cases(folder, *small)
    memory_cases(folder, *small)
    os.mkdir(f'{folder}/depth'); depth_cases(f'{folder}/depth')
print('\nAll passed.' if not bad else f'\n{bad} FAILED'); sys.exit(1 if bad else 0)
