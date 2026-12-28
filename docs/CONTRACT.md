# Command-line contract (used by the tests)

The window and the command are the same program with the same engine. `3GZ --help` shows all options.

    3GZ A.fna B.fna [C.fna] [--reads-a R.fq[.gz]] [--reads-b ...] [--reads-c ...]
        [--html report.html] [--tsv PREFIX] [--vcf PREFIX] [--json results.json]
        [--threads N] [--quiet]
    3GZ --example [the same options]

- Mode `proteins`: ANI is below 80%, or less than 15% aligns in BOTH genomes. `letters`: ANI is 90% or more.
  `caution`: 80% to 90%.
- FASTA and FASTQ may be plain or gzip. `--reads-a` may be repeated (two files for paired reads).
- Exit code 0: finished. Exit code 2: the input was refused; one line starting `ERROR ` goes to stderr,
  in plain English, naming the file. Exit code 3: not enough memory, or an unexpected problem.
  Exit code 130: stopped with Ctrl+C, or by a signal. Any other exit code is a bug. A stack trace is a bug.
- Warnings are in `results.json` under `warnings` (list of {code, text}) and on stderr as `WARNING `.
- A result file is complete or not there. While 3GZ writes it, its name is `NAME.3GZ-part`.
- `--threads N`: 1 to 256. Without it: all processor cores, at most 32. The number never changes a result.
- Two files with the same name: the messages and the results show the nearest folder that is different, for
  example `sample1/contigs.fasta`. If one folder is not enough, they show only the name.

The short answer on stdout: first the headline for all genomes, then one line for each pair, then the checksum.

    Genomes A and B are almost identical. Genome C is a different strain of the same species.
    A and C: Very similar. ANI 98.71%; aligned 86.1% of A, 88.2% of C; 46,624 SNPs; ...
    digest 98a3ed94...

Each table may have more columns after the ones listed here. Read columns by name.

## PREFIX.variants.tsv
Tab separated, one header line, lines starting `#` are comments.
`pair a_contig a_pos type ref alt length b_contig b_pos strand zone a_pos_last`, then
`orf effect reads_a reads_b codon aa_from aa_to protein_length reads_a_own reads_a_other reads_b_own reads_b_other`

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
  The genes are predicted with genetic code 11. A genome that seems to use code 4 gets the warning `genetic_code`.
- `zone`: `clear`, or a comma list of `repeat`, `contig_end`, `homopolymer`, `cluster`.

## PREFIX.blocks.tsv
`pair block a_contig a_start a_end b_contig b_start b_end strand matches mismatches inverted moved other_contig`
1-based, inclusive. Blocks never overlap in either genome. A block begins and ends with a pair of bases, and it never
goes over the end of a contig. `moved`: the block is not in the common order. `other_contig`: it lies in another contig
than the DNA around it, for example in a plasmid.

## PREFIX.segments.tsv
Everything that is NOT in a block, so that blocks + segments = every base of both genomes.
`pair genome contig start end length kind kmers_in_other_genome repeated` where `genome` is A, B or C.
`kind`: `whole_contig`, `contig_edge`, `inside` (between two blocks), `divergent` (both genomes have DNA here, but it is too
different to align), `extra_copy` (the other genome has this sequence too, but fewer copies of it).

## results.json (main fields)
`pairs.AB.mode` is `letters`, `caution` or `proteins`.
`pairs.AB.snps`, `.ins`, `.del`, `.insBases`, `.delBases`, `.ani`, `.afA`, `.afB`, `.jaccard`,
`.sharedKmers`, `.alignedA`, `.alignedB`. In `proteins` mode `snps` is null.
`pairs.AB.reads.A` (only if genome A has reads) counts `supported`, `contradicted`, `mixed`, `unclear`.
`genomes[0].reads`: `reads`, `bases`, `kmerDepth`, `seen` (share of assembly k-mers found in the reads), `qv`.
Warning codes for reads: `low_depth`, `reads_do_not_fit`, `swapped_reads`.
`conclusion`: the answer and its reasons, made from the numbers above: `headline`, `certainty` (`sure`, `likely` or `open`),
`certaintyWhy`, `sentences`, `groups`, `pairs`, `chain` (the steps of the reasoning), `reasons` (possible causes) and `unsure`.
`docs/REASONING.md` has all its rules.
`genomes[0].coding`: the part of the bases that lies in predicted genes. `proteinGroups`: how many proteins only one genome,
two genomes, or all genomes have. `three`: the common positions of three genomes (`core`), and on which genome each SNP lies.
`digest`: SHA-256 of the results, without dates, paths, file names, warnings and the texts of the conclusion.
