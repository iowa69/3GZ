# The reasoning of 3GZ: every rule, and why it is correct

`engine/conclusion.cpp` turns the numbers of a comparison into a conclusion. The report, the window and the terminal show its texts. This file explains each rule. `docs/REPORT.md` describes the structure of the result and the rules for good reasoning. `tests/reasoning_cases.py` tests the rules.

Three ideas are behind all rules:

1. **A sentence may say only what the numbers allow.** ANI describes the aligned part. So a statement about species also needs enough aligned sequence.
2. **Published limits are conventions.** The text names the limit and its source. Close to a limit, it says "close to the limit".
3. **"Close to" does not go on from genome to genome.** If A is close to B, and B is close to C, then A can still be far from C. So the three pairs are judged together.

## 1. One pair of genomes: twelve classes

3GZ tests the rows from top to bottom. The first row that fits gives the class. AF is the part of a genome that aligns. "Smaller AF" is the AF of the genome that aligns less.

| Class (`code`) | Rule | How sure | Why this is correct |
|---|---|---|---|
| Identical (`identical`) | The files contain the same letters (SHA-256) | sure | Every base was compared, not a sample |
| Identical, but written differently (`same_sequence`) | The same letters, if we ignore the start point, the strand and the order of the contigs. Or: every base has an equal partner in the same order, and only the contigs end at other places | sure | A circle has no first base, and DNA has two strands. These are choices of the assembly, not biology |
| Shared sequence, but in several copies (`copies`) | The engine found extra copies (setting `sharedCopies`). Or: ANI is 95% or more, each genome has at least 80% of the 21-mers of the other one, but the smaller AF is below 60% | open | The words are shared, but a base has no certain partner. The file can contain a contig two times |
| Too different to compare base by base (`too_different`) | Less than 15% of both genomes aligns, or the identity is below 80% | sure | This is outside the range of ANI (Shaw & Yu 2023, Jain et al. 2018). We compare proteins, and we say nothing about species |
| One genome is inside the other (`inside`) | ANI is 95% or more, the larger AF is 90% or more, and the smaller AF is below 60% | likely | The smaller sequence matches a part of the larger one. It can be a plasmid, a part of a genome or an incomplete assembly |
| Distantly related (`distant`) | ANI is below 90% | likely | Far below the species limit. Below 90%, an ANI from this kind of alignment is not reliable (Yoon et al. 2017), so we give no fine limits |
| Similar, but only in part (`partly_similar`) | The smaller AF is below 60% | open | For one species, at least 60% of both genomes must align (Varghese et al. 2015). Without this, ANI says nothing about species |
| Almost identical (`almost_identical`) | ANI is 99.99% or more, and the smaller AF is 99% or more | sure | The proposed limit for one strain (Rodriguez-R et al. 2024). These genomes usually share more than 99% of their genes |
| Almost identical where they align (`almost_identical_part`) | ANI is 99.99% or more, but the smaller AF is 60% to 99% | likely | The aligned part is clear. The rest is not: a lost plasmid and an incomplete assembly look the same |
| Very similar (`very_similar`) | ANI is 96% to 99.99% | likely | One species (95-96%, Richter & Rossello-Mora 2009), but below the proposed limit for one strain |
| Similar, at the species limit (`species_limit`) | ANI is 95% to 96% | open | The species limit is a zone, not a line. Inside this zone, ANI cannot decide |
| Related, but probably two species (`two_species`) | ANI is 90% to 95% | likely | Below the species limit |

We never write "the same strain". A strain limit is only a proposal, and two genomes from two patients can be identical.

**Close to a limit.** The answer is "open", and the text says so, if

- ANI is 99.9% to 99.99%. A few errors, or one region with many SNPs, can decide on which side it is. Rodriguez-R et al. 2024 also give this advice.
- ANI is less than 0.5 points away from the zone of 95-96%. Five ANI methods gave values up to 0.5 points apart for the same genomes (`docs/VALIDATION.md`).

## 2. Three genomes: all combinations of three pairs

There are 364 different combinations of three classes (12 x 13 x 14 / 6), and 1,728 if the order counts. Many are impossible for real genomes, for example "identical, identical, too different". They have a rule too, because the program must never print a false sentence. The first row that fits gives the headline.

| Rule | Combinations | Headline | Why this is correct |
|---|---|---|---|
| 1. All three pairs have the same class | 12 | One sentence for all, for example "The three genomes are three different strains of the same species." | The sentence was tested for each pair. If one pair is close to a limit, the sentence says so |
| 2. Two pairs are one species, and the third pair is not | 45 | "The three genomes do not form clear groups. Genome B is above the species limit with both others, but genomes A and C are below it." | A species is a group. Here, a limit cannot make groups: A = B and B = C would mean A = C. So the headline gives only the numbers of the pairs. The answer is always "open" |
| 3. One pair is more similar, and the third genome has the same class with both | 66 | "Genomes A and B are almost identical. Genome C is a different strain of the same species." | The second sentence was tested for A-C and for B-C |
| 4. All pairs are below the species limit | 1 | "The three genomes are probably three different species." | True for each pair |
| 5. One pair is more similar, and the third genome is below the species limit with both, but in two classes | 6 | "Genomes A and B are identical. Genome C is more distant, and probably another species." | The two classes are "related" and "distantly related". The sentence is true for both |
| 6. One genome is equally close to both others, but these two are less similar to each other | 30 | "Genome B is almost identical to both other genomes. But genomes A and C are less similar to each other, and below the proposed limit for one strain." | It names the genome in the middle, and it makes no group |
| 7. Everything else | 204 | One sentence for each pair | Each sentence was tested for its own pair. There is no common statement that is always true |

**Groups** (`groups`). Genomes are in one group if they are identical, written differently, or almost identical. If two pairs are close and the third is not, there are no groups (`[]`). There are also no groups if a pair is in the class "copies".

**How sure** (`certainty`). The weakest pair decides: a chain is as strong as its weakest link. "Sure" is possible only if every pair is identical, written differently, almost identical, or too different. All other classes depend on a convention or on DNA without a partner. If two pairs are close and the third is not, the answer is "open".

## 3. The chain

Each step has five parts: the question, why we ask it now, what we see, what it means, and what is still open. The open point is the reason for the next step.

There is also a short form for the table of the whole chain. `brief` is the direct answer to the question, in one short sentence for each pair. `openBrief` is the open point as one short question, and it leads to the next step. Every step has both, except the last one ("answer"). The short form follows the same rules: it has no number that is not in "what we see" (numbers can be rounded), and it says "may" or "probably" where the long text does.

| Step | What we see | What it can show | What it cannot show, so we go on |
|---|---|---|---|
| 1 size | length, contigs, GC content, unknown letters, gaps in the assembly | Different lengths: not identical. GC more than 1 point apart: a sign of two species (Meier-Kolthoff et al. 2014) | Equal numbers prove nothing |
| 2 kmers | shared 21-mers, Mash estimate | How much sequence is shared | Words have no position. A missing word can be one SNP or a missing piece |
| 3 synteny | aligned part, blocks, order, strand | Which parts belong together, and if a comparison of bases is fair | Bases inside a block can be different |
| 4 landscape | SNPs, ANI, windows with no SNP or with many SNPs | On which side of the limits the pair is, and if the SNPs are clustered | Bases without a partner are not in the ANI |
| 5 events | pieces of 50 bases or more: extra, replaced, moved. Pieces at gaps in an assembly are named, but not counted | If whole pieces or single bases make most of the difference | A pair does not show if a piece was gained or lost |
| 6 letters | kinds of changes, small indels, difficult places | How certain the calls are | If a change matters for a protein |
| 7 proteins | AAI, SNPs that keep the amino acid, new stop codons, shifts of the reading frame, cut genes | Signs of natural selection. For distant genomes: a guide to the genus | If a difference is real, or an error in an assembly |
| reads (if given) | bases that the reads show at each difference | Probable errors in an assembly | Systematic errors: the assembly was made from such reads |
| three (if three genomes) | positions where only one genome is different | The odd one out, and sometimes the direction of a change (section 5) | The cause |
| answer | the class of each pair | The headline | The cause: section 4 |

The chain depends on the genomes. All seven levels are always in the list. `needed: false` marks a level that has nothing to do:

| Situation | Chain |
|---|---|
| Identical, or written differently | Level 3 gives the answer. Levels 4 to 7 are not needed |
| Every base has a partner, and nothing moved | Level 5 is not needed |
| No SNP and no small indel | Level 6 is not needed |
| No pair aligns well enough | Levels 4 to 6 are not possible. Level 7 compares proteins, because they change more slowly than DNA |
| Several copies, and nothing aligns | Levels 4 to 6 are not possible, because a base has no certain partner. Level 7 shows if the proteins are the same |
| One of three genomes is too different | The other pair has all levels. The distant pairs have "Not counted", with the reason |

Two files can have no SNP, no indel and no piece of 50 bases or more, and still not be equal: for example one more base at the end of a contig, or an unknown letter (N). Then the text says "The files are not identical, because ...", with the number of these bases.

"What it means" has no number that is not in "what we see", except the published limits. The test checks this.

**One sentence for several pairs.** A statement that is true for all pairs has no names in front of it. If it is true for some pairs, their names come first: "A and C, B and C: Many words are only in one genome." If two statements have the same words and only the numbers are different, they become one sentence with both numbers. The numbers have the order of the names: "A and C, B and C: 85.9% and 86.3% of the SNPs are outside ..." In the texts of the steps, this is done only if the numbers are similar (the larger one is at most two times the smaller one), because 24 SNPs and 46,624 SNPs are not one statement.

**The order of contigs.** If a genome has several contigs, the file does not tell their order or their direction. So the text says "inside each contig, all blocks have the same order and direction". It never says that the whole genomes have the same order.

**Difficult places.** Three kinds of places are difficult: repeats, the ends of contigs, and runs of equal bases. In these places, errors are more frequent. Differences that are close to each other (clusters) are not a difficult place: recombination also makes clusters.

**Stop codons.** Two SNPs can be in one codon. So 3GZ counts codons (a gene and a codon number), not SNPs: "83 codons became a stop codon" (`stopCodons`). In the example of 3GZ (genomes A and C), 91 SNPs and indels did this.

### Gaps in an assembly

A run of 10 or more unknown letters (N) is a gap in the assembly (setting `unknownRun`). QUAST cuts scaffolds at the same number (Gurevich et al. 2013, and the manual of QUAST). Often the number of N is not the real length of the gap. So the length of the missing piece is unknown too.

An indel or a segment without a partner is an `assembly_gap`, and not a difference, in two cases:

1. At least half of its own letters are in such a run.
2. The other genome has such a run at the same place. Then the piece can be there too, but the assembly does not show it.

If two segments face each other and have a similar size, both are an assembly gap, or none of them.

An assembly gap has its own count and number of bases for each genome of a pair (`gapsA`, `gapsB`). It is not in the count of pieces, of small indels, of insertion sequences or of shifts of the reading frame, and it has no effect on a gene. Its bases stay in the balance of all bases, because every base must be counted once. It also stays in the AF: 3GZ cannot align unknown bases, so a genome with many gaps has a lower AF.

A large piece with a small gap inside is still a difference. For example: a plasmid of 60,000 bases that contains 100 N. Most of its bases are known, and the other genome has no gap where they could be hidden.

The text under "what we cannot be sure about" gives the number of unknown letters and gaps of each genome, and the number of predicted proteins without a partner whose genes touch a gap.

## 4. Why are they different? Eight possible reasons

For each reason and each pair, 3GZ gives facts for it, facts against it, what is missing, and how to check it. Pairs with the same status are one entry. One observation often fits two reasons. Then both reasons have it. Each fact names the graph or table of the report that shows it (`see`). `null` means that the report has no such graph, for example for "The number of SNPs gives no date".

| Status | Meaning |
|---|---|
| `supported` | The data show something that this reason predicts, and that chance or a simpler reason does not explain well. It is not a proof |
| `possible` | It fits the data, but other reasons fit equally well |
| `unlikely` | 3GZ tested it. It explains no difference, or only a small part |
| `not_tested` | The data cannot say anything: too few SNPs, or too little aligns |

| Reason (`id`) | Supported | Possible | Unlikely |
|---|---|---|---|
| Slow change by single mutations (`mutation`) | At least half of the SNPs are outside of dense windows, and there is a sign that the SNPs are real: ANI below 99.9%, or more SNPs that keep the amino acid than by chance, or reads for both genomes | Fewer SNPs, or most SNPs are in dense windows | No SNP |
| Recombination (`recombination`) | Dense windows hold at least half of the SNPs in at most 10% of the windows, and most of these SNPs are not in repeats | There are dense windows (Croucher et al. 2015) | No dense window, or most of their SNPs are in repeats |
| A plasmid or a prophage (`plasmid_phage`) | never: 3GZ does not know what the genes do | A whole contig, or a piece of 5,000 bases or more, is in one genome only, or was replaced | No such piece |
| A mobile element (`mobile_element`) | The same sequence of 700 to 2,500 bases (Mahillon & Chandler 1998) is an extra piece at two or more places | An extra piece has this size | No extra piece has this size |
| Number of copies of a repeat (`repeat_copies`) | An extra piece of 700 bases or more has a copy at another place in the other genome. Or the class is "copies" | Only shorter pieces have such a copy | No piece has a copy |
| Errors in an assembly (`assembly_error`) | The reads show another base than their own assembly | ANI is 99.9% or more. Two assemblies of the same cells almost always have an ANI above 99.99% (Rodriguez-R et al. 2024), so errors can explain a small number of differences | ANI is below 99.9%: errors explain only a small part. Or the reads of both genomes agree with at least 90% of the differences, and contradict none |
| Choices of the assembly (`assembly_choice`) | Another start point, another strand, or other ends of contigs | Pieces at the end of contigs, or another number of contigs | None of these. A choice never changes a base |
| Contamination, or mixed files (`contamination`) | The reads do not fit their assembly, or they fit the other one | A whole contig has no partner, or the reads show both bases, or most of both genomes has no partner | Every contig has a partner |

If the class is "identical", there is no difference, so there are no reasons. If it is "written differently", there is one reason: choices of the assembly.

**Are the SNPs clustered?** 3GZ counts the SNPs in windows of 1,000 bases with at least 500 aligned bases. It needs 20 SNPs and 20 windows. If the SNPs fell by chance, the number in a window of *n* aligned bases would follow a binomial distribution with *n* trials and the mean SNP rate. A window is *dense* if it has at least *c* SNPs. *c* is the smallest number for which chance gives fewer than 0.01 such windows in the whole genome (the sum over all windows). It is in the results as `denseSnps`, and it is `null` if the test is not possible. Genes that change faster than others also make dense windows, so they are a sign of recombination, but not a proof. Below 90% ANI, this effect is strong, and 3GZ does not make the test.

**Do SNPs keep the amino acid more often than by chance?** 3GZ tries all nine changes of each codon in the predicted genes of the first genome. It counts how many keep the amino acid, separately for transitions and transversions, and weights them as in the real SNPs. This is the value by chance. "More" means more than 3 standard errors, with at least 20 SNPs in genes.

**Transitions.** Four of the twelve possible changes of a base are transitions. So chance gives one third. 3GZ compares this only with 100 SNPs or more. A high number is common for mutations, but some errors also give it.

**Copies of a piece.** 3GZ looks for the 21-mers of a piece in the other genome, and a second time in its own genome. 80% or more means "a copy" (setting `copyShare`). For pieces above 2,500 bases it uses a fixed sample of one eighth of the 21-mers.

## 5. The direction of a change

Two genomes never show which one changed. With three genomes, 3GZ gives a direction only if one genome alone has more than half of the positions where the three do not agree. It is the odd one out, for example C. The text then says:

- "If C separated first, the simplest explanation is that A changed where only A is different, and B changed where only B is different." With C as the outgroup, one change on the way to A is enough. Any other explanation needs at least two changes.
- "Where only C is different, we cannot say if C changed, or the ancestor of A and B." One change is enough in both cases.

The first sentence has an "if", because three genomes without a known root do not prove that C separated first. An error in an assembly can look like a change, and the text says this too.

## 6. Our own limits

These limits have no publication. They are in `engine/conclusion.hpp` (namespace `R`).

| Name | Value | Why |
|---|---|---|
| `nearlyAll` | 0.9 | "Nearly all" of a genome aligns, or of its words are shared |
| `aniMargin` | 0.5 | Largest difference between five ANI methods in our tests |
| `nearStrain` | 99.9 | Ten times as many SNPs as at 99.99% |
| `aaiMargin` | 5 | Up to 5 points below the limit for a genus (60%), the text says "too close to the limit to decide" |
| `fewProteins` | 0.25 | With fewer matching proteins, the AAI describes only a small part of the genomes |
| `someWords` | 0.05 | Below this, "almost no word is shared" |
| `fewest` | 20 | Fewer SNPs or windows cannot show a pattern |
| `halfWindow` | 500 | A window needs half of its bases |
| `byChance` | 0.01 | In fewer than 1 of 100 genomes without clusters, chance gives a dense window |
| `forKinds` | 100 | Needed to compare transitions with one third |
| `sigmas` | 3 | Standard errors away from the value by chance |
| `mobileShort`, `mobileLong` | 700, 2500 | Usual size of an insertion sequence (Mahillon & Chandler 1998). Some are shorter or longer |
| `largePiece` | 5000 | Large enough for a plasmid, a prophage or a genomic island. Many plasmids are smaller |
| `gcGap` | 2 | GC points between a piece and its genome that count as a sign of other origin |
| `deeper` | 1.5 | A contig with this many times the depth of the genome can be a plasmid with several copies |
| `smallPart` | 0.1 | Up to this part, the text says "only" |

The published limits are in `engine/settings.hpp` (namespace `L`). `strainPart` (0.99) and `speciesHigh` (96) are also published: Rodriguez-R et al. 2024, and Richter & Rossello-Mora 2009.

## 7. How the rules are tested

Two programs test the rules. `python3 tests/reasoning_cases.py` has two parts.

1. **All combinations.** All 1,728 combinations of three classes, 2,500 combinations with pairs close to a limit, and 6,000 cases with random numbers go through the real code. A second program, in Python, was written from this file. It does not know the classes of the engine. It reads each sentence of the headline, and asks if the numbers of the pairs make this sentence true. A sentence that it does not know is a mistake. It also checks that each pair is described, that no species statements contradict each other, the groups, how sure we are, and the form of all steps and reasons. The short answers (`brief`) are read in the same way: each one must be a known sentence, and it must be true for the numbers.
2. **Planted genomes.** 38 cases with known changes, for example a lost plasmid, a gap in an assembly, a contig two times, three copies of a mobile element, three regions from another strain, and three genomes on both sides of a limit. Each case must give the expected headline and reasons.

`--show "a plasmid lost"` prints all texts of a case.

`python3 tests/fixed_report.py` calculates numbers again that the texts use: positions where one of three genomes is different, stop codons, bases at assembly gaps, and the limit for dense windows. It also compares three genomes, and then each pair alone. Every sentence about several pairs must say about each pair exactly what the comparison of two genomes says.

## 8. Known limits of this reasoning

- The classes depend on ANI and AF. Another ANI method can give another class near a limit.
- 3GZ does not know what genes do. So it cannot name a plasmid, a phage or a transposase.
- Recombination with a very similar strain leaves no dense window. Short regions can be missed.
- Contamination by a very similar strain is seen only with reads, and not always.
- A gap in an assembly hides differences. 3GZ says how many letters are unknown, but not what they hide. If a run of N stands inside a real difference, this difference is also named an assembly gap.
- "Unlikely" means "3GZ found no sign of it". It does not mean "impossible".
- The planted genomes are random DNA with artificial genes. Real evolution is more complex.
- The author of the Python checker also wrote the engine part. So the two are independent programs, but not from two independent people.

## Sources

Croucher et al. 2015, doi 10.1093/nar/gku1196 - Gurevich et al. 2013 (QUAST), 10.1093/bioinformatics/btt086. The number 10 is in the manual of QUAST, quast.sourceforge.net/docs/manual.html - Jain et al. 2018, 10.1038/s41467-018-07641-9 - Mahillon & Chandler 1998, 10.1128/MMBR.62.3.725-774.1998 - Meier-Kolthoff et al. 2014, Richter & Rossello-Mora 2009, Riesco & Trujillo 2024, Rodriguez-R et al. 2024, Shaw & Yu 2023, Yoon et al. 2017: see `SOURCES` in `engine/settings.hpp` - Varghese et al. 2015, 10.1093/nar/gkv657
