# Command-line contract (used by the tests)

The engine is the same code as in the HTML file. Node.js is only needed for testing.

    node cli.mjs A.fa B.fa [C.fa] [--reads-a R.fq[.gz]] [--reads-b ...] [--reads-c ...]
                 [--json results.json] [--tsv PREFIX] [--html report.html]

- Mode `proteins`: ANI is below 80%, or less than 15% aligns in BOTH genomes. `letters`: ANI is 90% or more.
  `caution`: 80% to 90%.
- FASTA and FASTQ may be plain or gzip. `--reads-a` may be repeated (two files for paired reads).
- Exit code 0: finished. Exit code 2: the input was refused; one line starting `ERROR ` goes to stderr,
  in plain English, naming the file. Any other exit code is a bug. A stack trace is a bug.
- Warnings are in `results.json` under `warnings` (list of {code, text}) and on stderr as `WARNING `.

Each table may have more columns after the ones listed here. Read columns by name.

## PREFIX.variants.tsv
Tab separated, one header line, lines starting `#` are comments.
`pair a_contig a_pos type ref alt length b_contig b_pos strand zone a_pos_last`

- `pair`: AB, AC or BC. The first genome of the pair is the reference.
- A pair in mode `proteins` (too different to align) has no rows in this table.
- Positions are 1-based, on the forward strand of each genome.
- `type`: SNP, INS (extra bases in the second genome), DEL (missing bases in the second genome).
- SNP: `ref` and `alt` are one base, on the forward strand of the reference.
- INS: `a_pos` is the reference base just BEFORE the inserted bases (0 if before the first base);
  `ref` is `-`; `alt` is the inserted sequence, on the reference strand.
- DEL: `a_pos` is the FIRST missing base; `ref` is the missing sequence; `alt` is `-`.
- Indels are left-aligned on the reference. `a_pos_last` is the right-most equivalent `a_pos`.
- `reads_a`, `reads_b`: what the reads of the first / second genome say about its OWN allele:
  `supported`, `contradicted` (reads show the other allele: probably an assembly error), `mixed`,
  `unclear`, or `not tested` (no reads given).
- `effect`: `outside ORFs`, `synonymous`, `missense`, `stop gained`, `stop lost`, `start codon`, `frameshift`, `in-frame indel`,
  `gene cut or lost` (a deletion that goes over the end of a predicted gene, or removes it), `unknown` (N in the codon).
- `zone`: `clear`, or a comma list of `repeat`, `contig_end`, `homopolymer`, `cluster`.

## PREFIX.blocks.tsv
`pair block a_contig a_start a_end b_contig b_start b_end strand matches mismatches`
1-based, inclusive. Blocks never overlap in either genome.

## PREFIX.segments.tsv
Everything that is NOT in a block, so that blocks + segments = every base of both genomes.
`pair genome contig start end length kind` where `genome` is A, B or C.

## results.json (main fields)
`pairs.AB.mode` is `letters`, `caution` or `proteins`.
`pairs.AB.snps`, `.ins`, `.del`, `.insBases`, `.delBases`, `.ani`, `.afA`, `.afB`, `.jaccard`,
`.sharedKmers`, `.alignedA`, `.alignedB`. In `proteins` mode `snps` is null.
`pairs.AB.reads.A` (only if genome A has reads) counts `supported`, `contradicted`, `mixed`, `unclear`.
`genomes[0].reads`: `reads`, `bases`, `kmerDepth`, `seen` (share of assembly k-mers found in the reads), `qv`.
Warning codes for reads: `low_depth`, `reads_do_not_fit`, `swapped_reads`.
`digest`: SHA-256 of the results, without dates, paths or file names.
