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

| Level | Question |
|---|---|
| 1 | How big are the genomes, and what are they made of? |
| 2 | How much sequence do they share (k-mers)? |
| 3 | Are the same pieces in the same order (synteny)? |
| 4 | Where are the differences? |
| 5 | Which larger pieces are extra, missing or moved? |
| 6 | Which bases changed, and into what? |
| 7 | What happens to the proteins? |

Every graph has an "Explain this" button. Every level shows its method, its settings, its sources and the Linux commands for the same analysis.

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
