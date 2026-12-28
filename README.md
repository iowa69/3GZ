# 3GZ - Trio Genome Zoom

[![Build and test](https://github.com/iowa69/3GZ/actions/workflows/test.yml/badge.svg)](https://github.com/iowa69/3GZ/actions/workflows/test.yml)

**Are these genomes the same? If not: how different are they, where, and why?**

3GZ compares two or three bacterial genome assemblies, and no more. It starts with the whole genome and zooms in, level by level, down to each SNP. It is made for teaching.

## Download

| System | File |
|---|---|
| Windows 10 and 11 | [3GZ-windows.zip](https://github.com/iowa69/3GZ/releases/latest/download/3GZ-windows.zip) |
| Mac, Apple Silicon and Intel | [3GZ-mac.zip](https://github.com/iowa69/3GZ/releases/latest/download/3GZ-mac.zip) |
| Linux | [3GZ-linux.zip](https://github.com/iowa69/3GZ/releases/latest/download/3GZ-linux.zip) |

1. Unzip the file and double-click `3GZ` (on Windows `3GZ.exe`). Nothing is installed, and it works offline.
   The first time, Windows and Mac show a warning, because 3GZ has no paid certificate. `READ-ME-FIRST.txt` in the zip says what to click.
2. Click **Open the example**, or choose two or three assemblies (FASTA, `.fna`, also `.gz`).
3. Add reads (FASTQ) if you have them. They are optional. Click **Compare the genomes**.
4. The window shows the answer first, then a table with all pairs, then how sure we are. Click **Open the report** to see everything.
5. Click **Save the report as...** to keep it. The report is one HTML file. It opens without 3GZ, and you can hand it in.

Your files never leave your computer.

3GZ is also a command, for example `3GZ A.fna B.fna --html report.html --tsv result`. `3GZ --help` shows all options.

## What the report shows

The report starts with the answer. Then it shows how we come to this answer, step by step. All genomes are always together on the page.

![The first screen: the conclusion, the three genomes with their SNPs, and the table with all results](docs/pictures/answer.png)

These are the answers for the example inside 3GZ: two assemblies of *Bacillus subtilis* 168 (A and B) and one of *B. subtilis* natto (C).

| Level | Question | Answer for the example | You see it in |
|---|---|---|---|
| - | Are these genomes the same? | A and B are almost identical. C is a different strain of the same species. | The first screen, and one table with all results |
| 1 | How big are the genomes, and what are they made of? | 4.11 to 4.22 million bases, with nearly the same GC content (43.5%). | Lengths, contigs, GC content, GC skew |
| 2 | How much sequence do they share? | A and B share nearly all words of 21 bases. A and C share 68-71% of them. | Shared k-mers, Jaccard index |
| 3 | Are the same pieces in the same order? | A and B: yes, in one block. A and C: mostly. 14 blocks are inverted or in another place. | Dot plot, map of the blocks |
| 4 | How many bases are different, and where? | A and B: 24 SNPs (ANI 99.999%). A and C: 46,624 SNPs (ANI 98.71%). | The moving zoom, SNP density |
| 5 | Which larger pieces are extra, missing or moved? | A and B: none of 50 bases or more. A and C: 270. The longest has 77,435 bases. | Map of all pieces, list with the sequences |
| 6 | Which bases changed, and how certain is each change? | A and C: most SNPs are transitions. 1.8% of all small changes are in difficult places. | Kinds of SNPs, lengths of indels, difficult places |
| 7 | What happens to the proteins? | A and C: 72.8% of the SNPs in genes keep the amino acid. By chance it would be about 28%. 302 indels shift the reading frame. | Protein identity, effects, list of the most important genes |
| - | Which genome is the odd one out? | C. It alone is different at 46,189 of 46,206 positions. | Three genomes: tree, shared pieces |
| - | Why do they differ? | A and C: single mutations and mobile elements fit well. 3GZ shows the facts for and against each reason, and never calls it a proof. | Table of eight possible reasons |

**Step by step.** Each step answers one question and leaves one open. The open point is the next question.

![The chain of eight steps, from the length of the genomes to the conclusion](docs/pictures/chain.png)

**The zoom.** Click "Play the whole way": the view flies from 4.2 million bases to one codon. Six boxes explain the difference: what, who, where, so what, how sure, and possible why.

![The zoom at one SNP: B has another base, and its protein gets another amino acid](docs/pictures/zoom.png)

**The map.** It joins the same regions of the three genomes. Purple blocks are inverted or in another place. White regions have no partner.

![The map of the three genomes: A and B have the same order, and between B and C 14 blocks are inverted or moved](docs/pictures/map.png)

Every graph has an "Explain this" button: what you see, how to read it, what it means here, and the method. Every level has questions with answers, more graphs, the settings, the sources and the Linux commands for the same analysis. You can save every table.

## Is it correct?

[docs/REASONING.md](docs/REASONING.md) has every rule behind the answer. See also [docs/VALIDATION.md](docs/VALIDATION.md): what we tested, the comparison with MUMmer, minimap2, skani, FastANI and Mash, and what we did **not** test. At every push, GitHub tests 3GZ on Windows, Mac and Linux. The result checksum must be the same everywhere.

## For developers

| Path | What it is |
|---|---|
| `engine/` | The comparison: C++20 with threads, no libraries. `engine/command.cpp` is the command: see `docs/CONTRACT.md`. |
| `window/` | The window, with the library FLTK. |
| `report/` | The report: plain JavaScript and CSS. The engine puts them into each report. |
| `packaging/` | Icons, licences, and `package.py`, which makes the zips. |
| `tests/` | Tests with planted changes, and a test in real browsers. `tests/README.md` also says how to build 3GZ. |
| `examples/` | The three example genomes. They are also inside 3GZ. |

    cmake -S . -B build
    cmake --build build --config Release --parallel

`engine/settings.hpp` holds every setting and every published limit, with its source. The engine files run in this order: `gzip` and `fasta` (read files), `kmers` (shared words), `anchors` (exact matches and chains), `align` (base by base), `variants` (SNPs, indels, segments), `proteins`, `reads`, `compare` (joins all steps), `conclusion` (the answer and its reasons), `tables` (TSV and VCF files), `report` (HTML).

## Author and licence

Giovanni Lorenzin, IOWA-BioTech. The code has the [MIT licence](LICENSE). The fonts and the example genomes have their own terms: see [THIRD-PARTY.md](THIRD-PARTY.md).
