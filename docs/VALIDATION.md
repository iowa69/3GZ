# Validation

What we tested, how, and what we did not test. Date: 28 December 2026. Version 1.0.0.

## 1. Planted changes

A separate agent wrote these tests in Python. It read only `docs/CONTRACT.md`, not the engine.
Run them with `python3 tests/run_tests.py --quick` or `--full`. Each takes less than one minute.
A second set, `python3 tests/review_cases.py`, has 36 small cases. Each one was a mistake that a reviewer found in an earlier version. The files `tests/fixed_*.py` have the mistakes that later reviews found.
A third set, `python3 tests/random_genomes.py`, makes small random genomes with SNPs, indels, inversions, repeats, moved pieces and several contigs. It tests every result letter by letter.

| Question | Result |
|---|---|
| A genome against itself, also rotated, turned or cut into contigs | 0 differences, every base aligned |
| Planted SNPs and indels in clear places | all found, none invented |
| Planted changes in difficult places | found, or flagged, or reported as not aligned |
| A + the reported changes = B | exact, letter by letter, in every block |
| Every base counted once | yes, in both genomes |
| Wrong files | one clear message, no crash |
| **Total, `--full`** | **239 of 239 pass** |
| **Total, `review_cases.py`** | **36 of 36 pass** |
| **Random genomes, `random_genomes.py --count 3000 --seed 7`** | **3,123 pairs of genomes: no mistake** |

In random genomes we also know from which base of the ancestor each base comes. So `python3 tests/old_and_new.py --random 900` counts how many pairs of aligned bases are true. The genomes have between 0% and 30% changed bases.

| | True pairs | Wrong pairs |
|---|---|---|
| This version | 11,045,881 | 122,650 (1.10%) |
| Old version for browsers | 10,901,171 | 127,089 (1.15%) |

1.10% is the mean of all these genomes. In a sample of 893 pairs of genomes, 0.11% of the pairs of bases were wrong if fewer than 2% of the bases are SNPs, and 3.6% if more than 10% are SNPs. The reason: next to an indel, or between many changes, several alignments are equally good. So in very different genomes a single SNP is less certain. The zone `cluster` marks SNPs that lie close to another change.

The tests were tested too, with the old version of 3GZ: 53 bugs were planted in a copy, one at a time. Each time the expected tests failed. We checked some of the newer cases in the same way.

## 2. Comparison with independent tools

Genomes: *B. subtilis* 168 (A), a second assembly of 168 (B), natto BEST195 (C).

| Measure | 3GZ | Other tool | Why they differ |
|---|---|---|---|
| SNPs, A and B | 24 | 22 (MUMmer 4.0.1 dnadiff) | All 22 are at the same positions. Our 2 extra SNPs are in two complex places, where MUMmer writes gaps. |
| Indel bases, A and B | 33 | 33 (dnadiff) | |
| SNPs, A and C | 46,624 | 46,745 (dnadiff) | dnadiff leaves out SNPs in repeats. MUMmer has 47,078 SNPs in total (`nucmer --maxmatch`, `delta-filter -1`). 45,452 are the same in both lists. 1,626 are only in MUMmer: 1,100 of them are outside our aligned blocks. 1,172 are only in our list: 639 of them are outside the alignments of MUMmer. |
| | | 47,264 (minimap2, asm20) | 45,341 are at the same position. |
| | | 41,256 (minimap2, asm5) | 41,188 are at the same position. asm5 does not align regions with many differences. |
| ANI, A and C | 98.71% | 98.58% (dnadiff) | dnadiff counts each indel base as an error. |
| | | 98.34% (skani 0.4.0), 98.46% without its correction | It estimates from k-mers. |
| | | 98.25% and 98.22% (FastANI) | It uses fragments of 3,000 bases. |
| Aligned part, A / C | 86.05% / 88.24% | 86.41% / 88.77% (dnadiff) | |
| | | 85.37% / 87.54% (skani) | |
| Jaccard index, A and C | 0.53228 (all k-mers) | 0.53134 (Mash, sketch of 100,000) | Mash takes a sample. The difference is within its sampling error (0.0016). |
| Inverted or moved blocks, A and C | 14 | 10 of them (MUMmer, `delta-filter -1`) | The other 4 are 56 to 496 bases long and 86-93% identical. MUMmer has no alignment there with the same place in C. |
| AAI, A and C | 98.379% (3,202 pairs of proteins) | 98.351% (3,203 pairs, exact Smith-Waterman) | 3GZ aligns each protein with its best 20 candidates, inside a band. The other program is our own: it aligns all proteins with each other, without a band. |
| Length, N50, GC | equal | equal (SeqKit 2.14.0) | |

## 3. Same result on every system

`tests/expected.json` has the checksums of three results: the example, a small pair with reads, and three genomes of which one is too different. At every push, GitHub builds 3GZ and runs `tests/same_result.py` on Windows, Mac and Linux. All must give these checksums. 1, 2, 3 and 8 threads give the same bytes in every file (`tests/threads.py`).

We tested on Linux before the push. For Windows and Mac, look at the last run on GitHub: only a green run is a proof.

## 4. Reads

We used simulated reads only (150 bases, 40x).
We planted 60 real SNPs and 8 assembly errors in genome B. The reads supported all 60 and contradicted all 8. Swapped read files and reads of another genome gave a warning.

## 5. Report

These checks were made with the old version for browsers.

- A separate agent compared 244 numbers of an earlier report with the result file: no difference. It also found 14 problems in texts, safety and interaction. We corrected them.
- A second agent tried to make 3GZ fail: strange files, 20 million bases, 292 MB of reads, a second run during a run, old browsers. We corrected the problems that a user can meet.
- We put two false errors into the program: one of our own, and one for missing memory. Both times the page shows a clear message, and it works again after that.
- A script opened every "Explain this" button in four reports. Each button opens its own text.

## 6. Not tested

- By hand on a real Windows or Mac computer, by a person. GitHub runs the tests there, but nobody looks at the window.
- Real sequencing reads. Real reads have uneven depth and contamination.
- Real genomes other than *Bacillus subtilis* and *Prochlorococcus*. For larger genomes (10 and 20 million bases) we tested only simulated sequences, for time and memory.
- The gene predictions against a real annotation.
- Screen readers.
