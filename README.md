# 3GZ - Trio Genome Zoom

[![Build and test](https://github.com/iowa69/3GZ/actions/workflows/test.yml/badge.svg)](https://github.com/iowa69/3GZ/actions/workflows/test.yml)

**Are these genomes the same? If not: how different are they, where, and why?**

3GZ compares two or three bacterial genome assemblies, and no more. It starts with the whole genome and zooms in, level by level, down to each SNP. It is made for teaching.

## Download

**This is a test version.** The first release comes after the review. What was tested: see the [page of this version](https://github.com/iowa69/3GZ/releases/tag/test-1).

| System | File |
|---|---|
| Windows 10 and 11 | [3GZ-windows.zip](https://github.com/iowa69/3GZ/releases/download/test-1/3GZ-windows.zip) |
| Mac, Apple Silicon and Intel | [3GZ-mac.zip](https://github.com/iowa69/3GZ/releases/download/test-1/3GZ-mac.zip) |
| Linux | [3GZ-linux.zip](https://github.com/iowa69/3GZ/releases/download/test-1/3GZ-linux.zip) |

1. Unpack the zip and double-click `3GZ`. It is a program with its own window. Nothing is installed, and it works offline.
2. Windows and Mac show a warning the first time, because 3GZ has no paid certificate. `READ-ME-FIRST.txt` in the zip shows what to click.
3. Click **Open the example**, or choose two or three assemblies (FASTA, `.fna`, also `.gz`). Reads (FASTQ) are optional.
4. Click **Open the report**. The report is one HTML file. It opens without 3GZ, and you can hand it in.

Your files never leave your computer.

> The text below and the code in this branch still describe the earlier browser version. The code of the new program is in the branch [`cpp`](https://github.com/iowa69/3GZ/tree/cpp).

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

See [docs/VALIDATION.md](docs/VALIDATION.md): what we tested, the comparison with MUMmer, minimap2, skani, FastANI and Mash, and what we did **not** test. At every push, GitHub tests 3GZ on Windows, Mac and Linux. The result checksum must be the same everywhere.

## For developers

| Path | What it is |
|---|---|
| `src/` | The source code: plain JavaScript, no libraries. |
| `build.mjs` | Joins the source files into the program: `node build.mjs`. |
| `package.mjs` | Makes the zips and their SHA-256: `node package.mjs`. |
| `cli.mjs` | The same engine as a command (Node.js 20 or newer). See `docs/CONTRACT.md`. |
| `tests/` | Tests with planted changes, and a test in real browsers. |
| `examples/` | The three example genomes. They are also inside the program. |

`src/config.js` holds every setting and every published limit, with its source. The engine files run in this order: `gzip` and `fasta` (read files), `kmers` (shared words), `anchors` (exact matches and chains), `align` (base by base), `variants` (SNPs, indels, segments), `proteins`, `reads`, `compare` (joins all steps), `tables` (TSV files).

**Why JavaScript in one HTML file?** Every computer already has a browser, so nothing must be installed. A program in C++ or Rust needs one file for each system, and Windows and Mac warn about unsigned programs. A Python program needs Python. The code in 3GZ.html is not compressed, so students can read the whole engine in a text editor.

## Author and licence

Giovanni Lorenzin, IOWA-BioTech. The code has the [MIT licence](LICENSE). The fonts and the example genomes have their own terms: see [THIRD-PARTY.md](THIRD-PARTY.md).
