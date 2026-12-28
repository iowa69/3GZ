# Validation

What we tested, how, and what we did not test. Date: 28 December 2026. Version 1.0.0.

## 1. Planted changes

A separate agent wrote these tests in Python. It read only `docs/CONTRACT.md`, not the engine.
Run them with `python3 tests/run_tests.py --quick` (about 30 seconds) or `--full` (about 3 minutes).
A second set, `python3 tests/review_cases.py`, has 36 small cases. Each one was a mistake that a reviewer found in an earlier version.

| Question | Result |
|---|---|
| A genome against itself, also rotated, turned or cut into contigs | 0 differences, every base aligned |
| Planted SNPs and indels in clear places | all found, none invented |
| Planted changes in difficult places | found, or flagged, or reported as not aligned |
| A + the reported changes = B | exact, letter by letter, in every block |
| Every base counted once | yes, in both genomes |
| Wrong files | one clear message, no crash |
| **Total, `--full`** | **203 of 203 pass** |
| **Total, `review_cases.py`** | **36 of 36 pass** |

The tests were tested too: 53 bugs were planted in a copy, one at a time. Each time the expected tests failed. We checked some of the newer cases in the same way.

## 2. Comparison with independent tools

Genomes: *B. subtilis* 168 (A), a second assembly of 168 (B), natto BEST195 (C).

| Measure | 3GZ | Other tool | Why they differ |
|---|---|---|---|
| SNPs, A and B | 24 | 22 (MUMmer 4.0.1 dnadiff) | All 22 are at the same positions. Our 2 extra SNPs are in two complex places, where MUMmer writes gaps. |
| Indel bases, A and B | 33 | 33 (dnadiff) | |
| SNPs, A and C | 46,617 | 46,745 (dnadiff) | dnadiff leaves out SNPs in repeats. With all MUMmer SNPs (47,072 positions), 45,452 are at the same position. 1,620 are only in MUMmer: 1,131 of them are outside our aligned blocks. 1,165 are only in our list. |
| | | 47,240 (minimap2, asm20) | 45,311 are at the same position. |
| | | 41,124 (minimap2, asm5) | asm5 does not align regions with many differences. |
| ANI, A and C | 98.72% | 98.58% (dnadiff) | dnadiff counts each indel base as an error. |
| | | 98.34% (skani 0.4.0), 98.46% without its correction | It estimates from k-mers. |
| | | 98.25% and 98.22% (FastANI) | It uses fragments of 3,000 bases. |
| Aligned part, A / C | 86.08% / 88.26% | 86.41% / 88.77% (dnadiff) | |
| | | 85.37% / 87.54% (skani) | |
| Jaccard index, A and C | 0.53228 (all k-mers) | 0.53134 (Mash, sketch of 100,000) | Mash takes a sample. The difference is within its sampling error (0.0016). |
| Inverted or moved blocks, A and C | 14 | 10 of them (MUMmer, `delta-filter -1`) | The other 4 are 56 to 496 bases long and 86-93% identical. MUMmer has no alignment there with the same place in C. |
| Length, N50, GC | equal | equal (SeqKit 2.14.0) | |

## 3. Same result on every system

The checksum of the result is the same in Node.js 20, Chrome 151, Firefox 157 and WebKitGTK 2.52 (Safari uses the same engine family). We ran the real program with real file dialogs, with gzip files and with reads. All on Linux.

## 4. Reads

We used simulated reads only (150 bases, 40x).
We planted 60 real SNPs and 8 assembly errors in genome B. The reads supported all 60 and contradicted all 8. Swapped read files and reads of another genome gave a warning.

## 5. Report

- A separate agent compared 244 numbers of an earlier report with the result file: no difference. It also found 14 problems in texts, safety and interaction. We corrected them.
- A second agent tried to make 3GZ fail: strange files, 20 million bases, 292 MB of reads, a second run during a run, old browsers. We corrected the problems that a user can meet.
- We put two false errors into the program: one of our own, and one for missing memory. Both times the page shows a clear message, and it works again after that.
- A script opened every "Explain this" button in four reports. Each button opens its own text.

## 6. Not tested

- Windows, macOS, the real Safari, and Edge.
- Real sequencing reads. Real reads have uneven depth and contamination.
- Real genomes other than *Bacillus subtilis* and *Prochlorococcus*. For larger genomes (10 and 20 million bases) we tested only simulated sequences, for time and memory.
- A real lack of memory. Three distant genomes of 10 million bases needed 3.6 GB in Chrome.
- The gene predictions against a real annotation.
- Screen readers.
