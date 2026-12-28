# The report: how it is built, and how it reasons

This file is the contract for everybody who changes the report. The professor asked for four things:

1. **All genomes together.** Two or three genomes are side by side in every part of the report. Nobody has to switch between pairs.
2. **The answer first.** The first screen has the final conclusion and one table with all the information.
3. **Then the crescendo.** From the whole genome down to one base and one amino acid, level by level.
4. **What and why, as a chain.** Each step says why we ask, what we see, what it means, and what is still open. The open point is the reason for the next step. The logic must be correct.

## 1. The order of the page

| Part | Id | Content |
|---|---|---|
| The answer | `answer` | Genome names. The conclusion in one sentence for all genomes, 2 to 4 sentences with the numbers, how sure we are. One picture of all genomes together. |
| All results in one table | `all-results` | Two tables side by side: "Each genome" (columns A, B, C) and "Each pair" (columns A-B, A-C, B-C). The main results are bold and stand at the top. The number before each measure is its level, and a link to it. One button saves all rows in one file. Below the genomes: the circular map of the first genome that is mainly one contig. |
| The chain | `chain` | Seven steps (eight with reads or three genomes) on one screen. For each step: the question (a click opens the level), a short answer with badges, its most important number for each genome or pair as a bar, and the open point that leads to the next question. The last line is the conclusion again. The short answer is `brief` of the step, or the first sentence of `means`. |
| What we cannot be sure about | `unsure` | Short list. Closed box: how we choose the words for each pair, and the limit for windows with many SNPs. |
| Level 1 to 7 | `size` `kmers` `synteny` `landscape` `events` `letters` `proteins` | See section 2. |
| Reads (if given), Three genomes (if three) | `reads` `three` | Same pattern as a level. |
| Why do they differ? | `why` | Section 4. |
| Limits, methods, sources, how to repeat | `about` | |

The conclusion and the start of the table must be visible on a screen of 1366 x 768 without scrolling. The pair buttons at the top are gone.

## 2. The pattern of one level

1. **The step box**, always the same: "Why we ask" - "What we see" (one line for each genome or pair, with its coloured badges) - "What it means" - "Still open". The text comes from the engine (section 3).
2. **One or two key graphs with all genomes together**: one graph with all genomes, or one panel for each pair, side by side, with the same scale and the same axis.
3. **One table with all genomes or pairs as columns.**
4. **Questions and answers of this level.** Each question once, with the answers of all pairs together. No question of the old report is lost.
5. **"More graphs and tables (n)"**: everything else, closed at the start. Again all pairs together, with the same scale. Nothing of the old report is lost.
6. Method, settings, sources and Linux commands.

Rules for graphs with several pairs: same scale in all panels, and the text says so. If one pair has 24 SNPs and another 46,617, the panel with 24 must still show them: draw each SNP as a line, and write the number. Never draw an empty axis when there is data.

A pair that is too different to align does not close the level for the other pairs. Its place shows the reason in one sentence.

## 3. The reasoning is made in the engine

`engine/conclusion.cpp` makes the conclusion one time, from the numbers of the results. The report, the window and the terminal show this text. They do not make their own. `tests/reasoning_cases.py` tests it. In the results (JSON and report) it is the object `conclusion`:

```
conclusion: {
  headline:  "Genomes A and B are almost identical. Genome C is a different strain of the same species.",
  certainty: "sure" | "likely" | "open",          certaintyWhy: "one sentence",
  sentences: ["...", ...],                         2 to 4, each with its numbers
  groups:    [["A","B"],["C"]],                    genomes that are identical or almost identical; [] if this makes no sense
  pairs:     { AB: { code: "almost_identical", verdict: "Almost identical", words: "ANI is ..." }, ... },
  chain:     [ { id: "size", level: 1, question, because, seen: [ { who: "A" | "AB" | "ABC", text } ], means, open } ],
  reasons:   [ { id, title, who: ["AB"], status: "supported" | "possible" | "unlikely" | "not_tested",
                 supports: ["fact with number"], against: ["fact with number"], missing: ["what we do not know"], check: "how to test it" } ],
  unsure:    [ { title, text } ]
}
```

Texts are plain text (no HTML). Names from files are never inside these texts. All numbers use the same rounding as the rest of 3GZ. The texts are not part of the result checksum.

## 4. Correct reasoning: the rules

- **See, then conclude.** "What we see" has numbers only. "What it means" follows from these numbers and from a published limit, which is named. No new fact may appear in "what it means".
- **Because.** "Why we ask" uses the open point of the step before. It must be true for these genomes, not a general sentence.
- **No jump.** Two FASTA files show *that* genomes differ and *where*. They do not show the cause or the direction of a change.
- **Direction.** With three genomes, a base that only B has, while A and C agree, most simply changed on the branch to B, *if* C is the most distant genome. For a base that only the distant genome C has, we cannot say if C changed, or the ancestor of A and B. Two genomes alone never show the direction.
- **Same strain, same species.** Use the published limits, and say that they are conventions. ANI describes only the aligned part, so the aligned part always stands next to it. Never "same strain" from ANI alone if a large part does not align.
- **Not transitive.** If A is close to B, and B is close to C, A can still be on the other side of a limit from C. Every combination of the three pairs must give a true sentence.
- **Absence of evidence.** "We found none" is not "there is none". Without reads, nothing is confirmed. A test with too few SNPs is "not tested", not "no".
- **Reasons compete.** Each possible reason has facts for it, facts against it, what is missing, and how to check it. One observation often fits several reasons, and then the text says so. Reasons: assembly or sequencing error; choices of the assembly (start point, strand, contig breaks); different number of copies of a repeat; insertion sequence or other mobile element; plasmid or prophage gained or lost; recombination; slow change by single mutations; contamination or mixed files.
- **Statistics.** A ratio needs its counts next to it. Say what chance alone would give, before calling something high, low or clustered.

## 5. The zoom: one mutation, followed to the end

`landscape` has one moving view with **all genomes in rows** (A, B, C). It flies from the whole genome to a region, to the bases, to the codon and to the amino acid. A student can stop at each height, go back, take the next difference, or choose: all, only in A, only in B, only in C, changes a protein, structural.

For the chosen difference a chain of boxes stands below, and the current box is marked while the view moves:

**What** changed (bases of all genomes at this place) → **Who** has it (which genome alone, and what this says about the direction) → **Where** (gene and codon, or between genes) → **So what** (codon and amino acid before and after, effect) → **How sure** (difficult place, reads) → **Possible why** (only what fits this difference, for example an indel in a run of equal bases: a sequencing error or slippage).

The movement shows where a base is in the genome. It is not decoration. It stops if the system asks for less motion, and every state is also reachable with the keyboard.

## 6. Language and look

Master's students, many with English as a second language: short sentences, correct scientific terms, no idioms. "Explain this" keeps its four parts. Colours: A blue, B orange with stripes, C green with dots, plum = different, grey = the same. Colour is never the only sign. The page must work on a projector, in print, and at a width of 600 pixels.

## 7. Two files with the same name

Assemblies are often called `contigs.fasta`. If two genomes have the same file name, 3GZ shows the nearest folder that differs in front of it, for example `sample1/contigs.fasta`. It shows one folder name, never a longer path: students hand in the report, so it must not show the folders of their computer. If both inputs are the same file, or one folder is not enough to tell them apart, the plain file name stays. The letters A, B and C still tell the genomes apart.

The name is made one time, in the engine (`compareGenomes`), so the window, the messages, the report and the lists agree. Different file names give exactly the same output as before, and names are never part of the result checksum. A folder name comes from the user, so it needs the same escaping as a contig name: test `<b>x</b>`, a name with a tab or a line break, and a name that begins with `=`.
