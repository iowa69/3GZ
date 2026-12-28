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

1. Unzip the file and double-click `3GZ.html`. It opens in your browser. Nothing is installed, and it works offline.
2. Click **Open the example**, or choose two or three assemblies (FASTA, `.fna`, also `.gz`).
3. Add reads (FASTQ) if you have them. They are optional. Click **Compare the genomes**.
4. Click **Save report**. The report is one HTML file. It opens without 3GZ, and you can hand it in.

Your files never leave your computer. All zips contain the same `3GZ.html`. Only the READ-ME-FIRST text is different.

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
| `build.mjs` | Joins the source files into `dist/3GZ.html`: `node build.mjs`. |
| `package.mjs` | Makes the zips and their SHA-256: `node package.mjs`. |
| `cli.mjs` | The same engine as a command (Node.js 20 or newer). See `docs/CONTRACT.md`. |
| `tests/` | Tests with planted changes, and a test in real browsers. |
| `examples/` | The three example genomes. They are also inside `3GZ.html`. |

`src/config.js` holds every setting and every published limit, with its source. The engine files run in this order: `gzip` and `fasta` (read files), `kmers` (shared words), `anchors` (exact matches and chains), `align` (base by base), `variants` (SNPs, indels, segments), `proteins`, `reads`, `compare` (joins all steps), `tables` (TSV files).

**Why JavaScript in one HTML file?** Every computer already has a browser, so nothing must be installed. A program in C++ or Rust needs one file for each system, and Windows and Mac warn about unsigned programs. A Python program needs Python. The code in 3GZ.html is not compressed, so students can read the whole engine in a text editor.

## Author and licence

Giovanni Lorenzin, IOWA-BioTech. The code has the [MIT licence](LICENSE). The fonts and the example genomes have their own terms: see [THIRD-PARTY.md](THIRD-PARTY.md).
