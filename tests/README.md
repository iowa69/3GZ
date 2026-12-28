# Tests

## Build 3GZ first

    cmake -S . -B build
    cmake --build build --config Release --parallel

You need CMake 3.24 or newer and a C++20 compiler: Visual Studio 2022 or newer, Xcode 15 or newer, or GCC 12 or
newer. On Ubuntu and Debian you also need these packages:

    sudo apt install build-essential cmake libx11-dev libxext-dev libxft-dev libxinerama-dev libxcursor-dev \
                     libxfixes-dev libxrender-dev libfontconfig-dev

CMake downloads FLTK, the library for the window, and tests its checksum. Without internet, unpack FLTK 1.4.5
yourself and add `-DFETCHCONTENT_SOURCE_DIR_FLTK=/path/to/fltk-1.4.5`.

## Run the tests

You need Python 3.10 or newer, and nothing else. Every test uses the newest 3GZ in `build/`. To test another one,
add `--engine path/to/3GZ`.

| Command | What it does |
|---|---|
| `python3 tests/same_result.py` | The example, a small pair with reads and three genomes of which one is too different give the checksums in `tests/expected.json`: the checksum of the result and of each JSON, TSV and VCF file. They are the same on every system. |
| `python3 tests/review_cases.py` | 36 small cases. Each one was a mistake in an earlier version. |
| `python3 tests/fixed_align.py` | Which base stands opposite which base? Mistakes that the reviews found, for example repeats, plasmids and the start point of a circle. Small genomes, so the right answer is known. |
| `python3 tests/fixed_numbers.py` | The same for the numbers: core, branches, proteins and AAI, effects, reads. |
| `python3 tests/known_answers.py` | Small genomes with a known answer for all parts of 3GZ. Python calculates every number a second time, from its definition. `--seed 2` makes other genomes. See below. |
| `python3 tests/fixed_robust.py` | The same for wrong files, full disks, Ctrl+C, two programs at one time, and too little memory. |
| `python3 tests/fixed_report.py` | What the report needs from the engine: gaps in an assembly (runs of N), stop codons, positions of the three genomes, and the graph for each fact. |
| `python3 tests/fixed_window.py` | The program file, READ-ME-FIRST, the licences and the zips. |
| `python3 tests/random_genomes.py` | 600 comparisons of small random genomes. A + the reported changes = B, letter by letter, in the tables and in the VCF file. It finds mistakes that nobody planted. |
| `python3 tests/reasoning_cases.py` | The conclusion: all combinations of the classes, compared with a second program in Python, and 32 planted cases. The first part needs a C++ compiler. `docs/REASONING.md` has the rules. |
| `python3 tests/command_cases.py` | Options, output files, the short answer, VCF, summary, exit codes, file names in other languages, a full disk. |
| `python3 tests/threads.py` | 1, 2, 3 and 8 threads, and repeated runs, give the same bytes in every file. |
| `python3 tests/run_tests.py --quick` | Planted changes in slices, plus one pair of whole genomes. |
| `python3 tests/run_tests.py --full` | Whole genomes as well. |
| `build/3GZ --window-test pictures` | Uses the buttons of the real window, and saves pictures of it. It needs a screen. |
| `python3 tests/old_and_new.py` | Lists every difference to the old version in JavaScript. For random genomes we know the origin of each base, so it also counts which version pairs more bases correctly. It needs Node.js. |
| `node tests/report_test.mjs chrome example=report.html` | Opens a report of the example in a real browser. Checks the order of the parts, the conclusion, the first screen at 1366 x 768, every explanation, every closed box, every link and every saved table. Also edge, firefox and safari. With `--server` the report comes from a small local server and not from the disk. It needs Node.js 20 and the driver of the browser. |

To make your own test genome with known changes:

    python3 tests/plant.py examples/Bsubtilis_168.fna.gz --start 1000001 --seed 7 --out my_test

To search for mistakes in memory or in threads, make a second build and give it to the tests:

    cmake -S . -B build/memory -DSANITIZE=address,undefined
    cmake -S . -B build/race -DSANITIZE=thread
    python3 tests/run_tests.py --quick --engine "setarch -R build/race/3GZ"

GitHub runs these tests at every push (`.github/workflows/test.yml`), on Windows, Mac and Linux, but not
`old_and_new.py`. It tests the programs inside the zips: the same files that students download.

## What run_tests.py checks

These tests were written from `docs/CONTRACT.md` only, by an author who did not read the engine. They are in another
language than 3GZ, so the same mistake is less likely twice. The tests of the VCF file and of the summary came later.
Their author knew the code that writes these files, so these two are less independent.

| Test | What a PASS proves |
|---|---|
| self | A genome against itself has 0 differences and every base is aligned. This stays true if we cut the circle at another place, turn the strand, rename or shuffle contigs, or change the layout of the file. |
| planted, clear zone | We changed A in known places. In easy places every change is found, and nothing is invented. |
| planted, other zones | In hard places (repeats, contig ends, runs of one letter, changes close together) a change can be missed, but never in silence: the place is flagged or reported as not aligned. |
| planted, large changes | One inversion, one moved piece, and insertions and deletions of 500 and 5000 bases are reported. |
| replay | A + the reported changes = B, letter by letter, in every block. A wrong or forgotten change inside a block breaks this. |
| A + VCF = B | The same test with the VCF file alone. So another program that reads this file gets the right changes. |
| every base counted once | Blocks + segments cover both genomes, with no gap and no overlap. |
| each row / JSON = tables / summary = JSON | Letters, positions and left-alignment are right. The totals are the sums of the rows. The five groups of bases in the summary add up to the length of the genome. |
| A-B against B-A, three genomes, digest | The order of the files, a third genome, the file names, the time zone and the language of the computer do not change the result. |
| MED4 - MIT9313 | Genomes that are too different get no SNP count. |
| reads | Simulated reads (40x, 0.5% error). They do not support 10 errors that we planted in assembly A, and they support 40 true differences. An error inside a repeat is not called supported. Swapped reads and reads of another genome give a warning. |
| refused / accepted | Bad files give one clear ERROR line. Strange but correct files give the right result. |

## What known_answers.py checks

A test that passes proves little if it would also pass with a mistake in the engine. So we put 81 realistic mistakes
into copies of the engine, one in each copy. Many of them were noticed by no test, or only by the frozen checksums of
`same_result.py`. A checksum cannot say what is wrong, and `same_result.py --write` would accept the mistake.
`known_answers.py` notices 80 of the 81 copies. The last one gives the same result as the right engine, because the
changed line only counts something that is equal in both cases.

| Part | What a PASS proves |
|---|---|
| words | Different, repeated and shared 21-mers, Jaccard, Mash distance, containment, GC content (also with N) and tetranucleotides are the same as in a second calculation. |
| same sequence, N50, ANI, mode | Turned, reversed and reordered genomes are the same circle, one SNP is not. N is no match and no difference. 4% to 35% changed bases give the right mode, also `caution`. |
| warnings | Nine warnings are there if they must be, and a file just inside the limit has none. The other warnings are in other tests: this file also looks if any warning of the engine is in no test. |
| positions | SNP, INS and DEL on both strands have the right place in both genomes: in `variants.tsv`, in the VCF file, in the windows and in the data of the HTML report. |
| flags, blocks, pieces | The limits of `contig_end`, `cluster` and `homopolymer`, inverted and moved blocks to the exact base, and the start point of a circle. |
| codons and proteins | All 549 single changes of the 61 codons with an amino acid, against genetic code 11 of the NCBI, on both strands. Start codons, stop codons, indels, the smallest gene, identity and coverage. |
| three genomes | Private SNPs, core, branches and groups of proteins. |
| reads | Depth, quality value, missing words, places without support, very long reads, two files, Windows line ends, and the reads for each base. |
| conclusion | Clusters of SNPs, transitions, silent changes, and large pieces: the numbers in the sentences, and the words at the two sides of each limit. |

**What the tests do NOT prove**

- Read evidence on real reads. Our reads are simulated: even depth, only wrong letters, no contamination.
- That each reported change is real biology. The tests compare files, not cells.
- That blocks are the best possible ones. Replay also passes with other correct block borders.
- That the numbers of real genomes are exact. `known_answers.py` calculates them a second time, but for small random
  genomes. `docs/VALIDATION.md` compares real genomes with other tools.
- The identity of proteins with gaps in the alignment. `known_answers.py` only has proteins without gaps.
- The pictures of the HTML report. `known_answers.py` reads the bases, the differences and the read numbers in its
  data, not the page.
- That every possible mistake is noticed. We tried 81, and there are more.
- Comparison with an independent tool such as MUMmer. That is a separate check: see `docs/VALIDATION.md`.
- All genomes. The data is *B. subtilis* and *Prochlorococcus* only. The planted changes are random, real evolution is not.

## If the checksums change

If you change the engine or a setting, the checksums change. Then look at the numbers first. Run
`python3 tests/same_result.py --write` only if you can explain the change.

## Test data

`tests/browser/` has two small simulated genomes with reads. `tests/genomes/` has three *Prochlorococcus marinus*
genomes from NCBI: GCF_000011465.1 (MED4), GCF_047497115.1 (another assembly of MED4) and GCF_000011485.1 (MIT9313).
