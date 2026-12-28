# Tests

    python3 tests/run_tests.py --quick     # slices, plus one pair of whole genomes
    python3 tests/run_tests.py --full      # whole genomes as well
    python3 tests/plant.py examples/Bsubtilis_168.fna.gz --start 1000001 --seed 7 --out my_test

You need Python 3 and Node.js. The tests were written from `docs/CONTRACT.md` only. The author did
not read the engine. They are in another language, so the same mistake is less likely twice.

| Test | What a PASS proves |
|---|---|
| self | A genome against itself has 0 differences and every base is aligned. This stays true if we cut the circle at another place, turn the strand, rename or shuffle contigs, or change the layout of the file. |
| planted, clear zone | We changed A in known places. In easy places every change is found, and nothing is invented. |
| planted, other zones | In hard places (repeats, contig ends, runs of one letter, changes close together) a change can be missed, but never in silence: the place is flagged or reported as not aligned. |
| planted, large changes | One inversion, one moved piece, and insertions and deletions of 500 and 5000 bases are reported. |
| replay | A + the reported changes = B, letter by letter, in every block. A wrong or forgotten change inside a block breaks this. |
| every base counted once | Blocks + segments cover both genomes, with no gap and no overlap. |
| each row / JSON = tables | Letters, positions and left-alignment are right. The totals are the sums of the rows. |
| A-B against B-A, three genomes, digest | The order of the files, a third genome, the file names, the time zone and the language of the computer do not change the result. |
| MED4 - MIT9313 | Genomes that are too different get no SNP count. |
| reads | Simulated reads (40x, 0.5% error). They do not support 10 errors that we planted in assembly A, and they support 40 true differences. An error inside a repeat is not called supported. Swapped reads and reads of another genome give a warning. |
| refused / accepted | Bad files give one clear ERROR line. Strange but correct files give the right result. |

**What the tests do NOT prove**

- Read evidence on real reads. Our reads are simulated: even depth, only wrong letters, no contamination.
- The `effect` column (synonymous, missense...). Only the words, and that they fit the length, are tested.
- That each reported change is real biology. The tests compare files, not cells.
- That blocks are the best possible ones. Replay also passes with other correct block borders.
- The exact values of `ani`, `jaccard`, `sharedKmers`, `kmerDepth`, `seen`, `qv` and the protein results. Only the 100% case is tested.
- `caution` mode, and most numbers in the HTML report.
- Comparison with an independent tool such as MUMmer. That is a separate check.
- All genomes. The data is *B. subtilis* and *Prochlorococcus* only. The planted changes are random, real evolution is not.

## The other tests

    python3 tests/review_cases.py                        # 36 small cases from the code reviews (15 seconds)
    node tests/same_result.mjs                           # the result checksums in tests/expected.json
    node tests/browser_test.mjs chrome dist/3GZ.html     # the program in a real browser, needs its driver

`browser_test.mjs` works with chrome, edge, firefox and safari. It chooses files, runs the example, stops a
run, saves a report and opens the saved report again. `tests/browser/` has its small simulated files.

If you change the engine or a setting, the checksums change. Then look at the numbers first, and write the
new checksums into `tests/expected.json` only if you can explain the change.

## Test data

`tests/genomes/` has three *Prochlorococcus marinus* genomes from NCBI: GCF_000011465.1 (MED4),
GCF_047497115.1 (another assembly of MED4) and GCF_000011485.1 (MIT9313).
