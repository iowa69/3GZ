// explain.js - the "Explain this" text of every graph.
//
// Fixed pattern, approved by the professor: what it shows, how to read it, what it cannot tell you, be careful.
// Rules: short sentences, one idea in each, the correct scientific term. Formulas belong in the Method box.
// c = { A, B: letters of the pair, p: the pair, bpPerPixel, n3: three genomes? }

const EXPLAIN = {
  ledger: c => ({
    shows: `Each bar is one genome. Its length is the true size. Every base is counted once. Grey bases are the same in both genomes. Plum bases are SNPs. The genome colour marks bases that have no partner in the other genome.`,
    read: [['Almost all grey', 'the genomes share nearly all their sequence.'],
      ['A long coloured part', 'this genome has sequence that the other one does not have, or the two are too different to align there.'],
      ['One bar longer than the other', 'one file has more DNA. One genome may have gained or lost DNA. In a draft assembly, a piece may also be missing from the file.']],
    cannot: `It has no positions. It shows how much differs, not where. Level 4 shows where. SNPs are often too few to see at this scale. The number is printed for that reason.`,
    careful: `High identity and a large coloured part can occur together. Always read the ANI and the aligned part together.` }),
  size: c => ({
    shows: `Each bar is one genome at true scale. A white line is the end of a contig. The line graph below shows the GC content along the genome.`,
    read: [['Bars of different length', 'the genomes differ in size. The difference can be a plasmid, a phage or many small insertions.'],
      ['Many white lines', 'this is a draft assembly in many contigs.'],
      ['A dip or a peak in GC', 'this region has another base composition. It may be DNA from another source, or an rRNA operon.']],
    cannot: `It cannot tell you if the sequences are the same. Two unrelated genomes can have equal size and equal GC.`,
    careful: `In a draft assembly the order of the contigs is not known. The GC line then has no true order either.` }),
  kmers: c => ({
    shows: `We cut each genome into all its words of 21 bases. These are called k-mers. The bar shows which words are found in ${c.n3 ? 'all three genomes, in two, or in one only' : 'both genomes, or in one only'}.`,
    read: [['A long grey part', 'most words are shared. The genomes are very similar.'],
      ['A long coloured part', 'many words are found only in this genome.'],
      ['Half of the words shared', 'this does not mean 50% identity. One SNP changes 21 words. At 98% identity, about one third of the words already differ.']],
    cannot: `It cannot tell you why a word is missing. One SNP and a lost gene both remove words. It also has no positions.`,
    careful: `The word length is a choice. Shorter words match by chance. Longer words break more easily.` }),
  mash: c => ({
    shows: `The horizontal axis is the identity that we measured by alignment (ANI). The vertical axis is the part of the k-mers that the two genomes share (the Jaccard index). The curve is the theory: it assumes that SNPs are the only difference. Each point is one pair of your genomes.`,
    read: [['The curve falls fast', 'a small loss of identity removes many shared k-mers.'],
      ['A point on the curve', 'SNPs explain the lost k-mers. Both genomes have nearly the same genes.'],
      ['A point below the curve', 'more k-mers are missing than SNPs can explain. One genome has DNA that the other does not have.']],
    cannot: `It cannot tell you which DNA is missing. Levels 3 and 5 show that.`,
    careful: `Mash uses almost the same curve to estimate the identity. If a point is below the curve, Mash gives an identity that is too low. A hollow point has no ANI. It is drawn at the Mash estimate.` }),
  dotplot: c => ({
    shows: `Genome ${c.A} is on the horizontal axis. Genome ${c.B} is on the vertical axis. Each line is a region that aligns between the two genomes.`,
    read: [['One unbroken diagonal', 'the two genomes have the same order. This is called synteny.'],
      ['A plum line that slopes against the grey lines', `the region is inverted in one genome.`],
      ['A plum line away from the grey lines', 'the region is in another place. This is called a translocation. A circle marks each plum line, because some are very short.'],
      ['All grey lines slope down', `the file of ${c.B} is written from the opposite strand. This is not an inversion.`],
      ['A gap', 'the region is missing in one genome, or it is too different to align.']],
    cannot: `It cannot show a SNP. One pixel covers about ${c.bpPerPixel} bases. A perfect diagonal can still hide thousands of SNPs. Level 6 lists them.`,
    careful: `Most bacterial genomes are circular. The start point in the file is a choice. A jump in the line can come from that choice, not from biology. Repeats are not drawn, because their true partner is not certain.` }),
  zoom: c => ({
    shows: `These are three views of the same place in genome ${c.A}. The top view is the whole genome. The middle view is 40,000 bases. The bottom view shows single bases. The yellow frame in each view marks the place that the next view shows. The sentence below the letters describes the selected difference.`,
    read: [['A high plum bar in the top view', 'many SNPs per 1,000 aligned bases.'],
      ['No bar, and grey below', 'the region is aligned, and it has no SNPs.'],
      ['No bar, and the genome colour below', 'the region is not aligned. No SNPs can be counted there. It is not "zero SNPs".'],
      ['A triangle in the middle view', `an indel. It points up if genome ${c.B} has extra bases, and down if genome ${c.A} has extra bases.`],
      ['A letter that changes its shape', 'a transversion. A transition keeps its shape: square stays square, round stays round.'],
      ['SNPs close together', 'a cluster. It can come from recombination, from a fast-changing region, or from a wrong alignment.']],
    cannot: `It cannot tell you which genome changed. A SNP only says that the two genomes differ. For that you need a third genome.`,
    careful: `The middle and bottom views show only one place. 3GZ first opens the window with the most SNPs. This place is not typical for the genome.` }),
  identity: c => ({
    shows: `We cut the aligned part of genome ${c.A} into windows of 1,000 bases. For each window we calculate the identity. The bars show how many windows have each identity.`,
    read: [['One high bar at 100%', 'most windows have no SNP.'],
      ['One narrow hill', 'the differences are spread evenly. This fits simple mutation over time.'],
      ['A long tail to the left, or two hills', 'some regions are much more different than others. This can come from recombination with another strain.']],
    cannot: `It cannot show regions that do not align. They have no identity value. So the graph looks better than the whole genome is.`,
    careful: `Windows with fewer than 500 aligned bases are left out. Their identity would be too uncertain.` }),
  events: c => ({
    shows: `Each dot is one difference of 50 bases or more. The horizontal axis is its size. This axis is logarithmic: each step is ten times larger.`,
    read: [['Dots at 1,000 to 2,000 bases', 'this is the typical size of an insertion sequence (a small mobile element).'],
      ['Dots above 10,000 bases', 'large pieces, for example a prophage, a plasmid or a genomic island.'],
      ['Dots in the row "divergent"', 'both genomes have DNA here, but its identity is below about 80%.']],
    cannot: `It cannot tell you if one genome gained the piece or the other one lost it. For that you need more genomes.`,
    careful: `In a draft assembly, a missing piece may only be missing from the assembly. The size alone does not prove what the piece is.` }),
  matrix: c => ({
    shows: `Each row is the base in genome ${c.A}. Each column is the base in genome ${c.B}. The number is how many SNPs have this change.`,
    read: [['High numbers for A-G and C-T', 'these are transitions. In most bacteria they are more frequent than transversions.'],
      ['The table is about equal on both sides of the diagonal', 'this is expected, because neither genome is the ancestor.'],
      ['One change is much higher than the others', 'this can come from a mutation bias, or from damaged DNA or a sequencing error.']],
    cannot: `It cannot tell you the direction of the change. "A to G" only means: A in genome ${c.A}, G in genome ${c.B}.`,
    careful: `With fewer than about 100 SNPs, these numbers change a lot by chance.` }),
  indels: c => ({
    shows: `Each bar is a length of indels. Bars above the line are extra bases in genome ${c.B} (insertions). Bars below the line are missing bases in genome ${c.B} (deletions).`,
    read: [['Many indels of 1 base', 'often in runs of the same base. Such indels can be real, but they are also a typical assembly error.'],
      ['Peaks at 3, 6, 9 and 12', 'lengths that keep the reading frame. This is expected if many indels are inside genes.']],
    cannot: `It cannot tell you if an indel is real. For that you need reads.`,
    careful: `In a repeat, an indel has several correct positions. We always report the left-most one. Your tool may report another one. Both are correct.` }),
  proteins: c => ({
    shows: `We predict the proteins of both genomes. Then we pair each protein with its best match. The bars show how many pairs have each identity. The mean of all pairs is the AAI.`,
    read: [['A very high bar at 100%', 'most proteins are exactly the same.'],
      ['A hill at 50-70%', 'the genomes are distant, but many proteins are still related.'],
      ['Few pairs', 'the two genomes share few genes.']],
    cannot: `It cannot tell you what a protein does. We do not use a database of functions.`,
    careful: `These are predicted open reading frames (ORFs), not confirmed genes. Genes shorter than 100 amino acids are missed. The start of a protein can be wrong.` }),
  effects: c => ({
    shows: `Each bar is a type of effect on the predicted proteins of genome ${c.A}.`,
    read: [['Synonymous', 'the codon changes, but the amino acid stays the same.'],
      ['Missense', 'the amino acid changes.'],
      ['Stop gained or frameshift', 'the protein may become shorter or change completely.'],
      ['Gene cut or lost', 'a deletion removes the gene, or goes over one of its ends.'],
      ['More synonymous than missense SNPs', 'this is common in bacteria, because many missense mutations are removed over time.']],
    cannot: `It cannot tell you if a change matters for the cell. We do not calculate dN/dS, because it misleads for closely related genomes.`,
    careful: `Many frameshifts in an assembly without reads are a warning sign. They may be assembly errors.` }),
  depth: c => ({
    shows: `The horizontal axis is how many times a k-mer of the assembly occurs in the reads. The vertical axis is how many k-mers have this count.`,
    read: [['One clear hill', 'the reads cover the genome evenly. The top of the hill is the typical depth.'],
      ['A bar at zero', 'parts of the assembly are not in the reads. They may be assembly errors, or the reads come from another sample.'],
      ['A second hill at half the depth', 'the sample may be a mixture of two strains.']],
    cannot: `It cannot find a sequence that is in the reads but missing in the assembly.`,
    careful: `The depth of k-mers is a little lower than the depth of bases. A read of 150 bases has only 130 k-mers of length 21.` }),
  quality: c => ({
    shows: `The horizontal axis is the position in the read. The vertical axis is the mean quality score (Phred). A score of 20 means 1 error in 100 bases. A score of 30 means 1 error in 1,000.`,
    read: [['A flat line above 30', 'good reads.'], ['A line that falls at the end', 'normal for Illumina reads.'], ['A sudden drop', 'a problem during sequencing.']],
    cannot: `It cannot tell you if the reads come from the right organism.`,
    careful: `The machine estimates these scores. They are not a measurement of real errors.` }),
  evidence: c => ({
    shows: `At each difference, we ask the reads which allele they show. The bar counts the answers.`,
    read: [['Supported', 'the reads show the base of their own assembly. This base is confirmed. The difference is real only if the reads of the other genome also support its base.'],
      ['Contradicted', 'the reads show the base of the other genome. This is probably an assembly error.'],
      ['Mixed', 'the reads show both bases. The sample may be a mixture, or the place is a repeat.'],
      ['Unclear', 'there are too few reads, or no k-mer is specific for this place.']],
    cannot: `It only tests differences that we already found. It cannot find new ones.`,
    careful: `Reads of genome ${c.A} test only genome ${c.A}. Genome ${c.B} needs its own reads.` }),
  three: c => ({
    shows: `We look at each base that is aligned in all three genomes. If two genomes agree and one differs, that one is the odd one out. The bars count these cases.`,
    read: [['One long bar', 'most differences belong to this genome. The other two are close to each other.'],
      ['Three equal bars', 'all three genomes are about equally distant.']],
    cannot: `It cannot tell you which base is the older one. The odd genome may have changed, or it may have kept the old base. For that you need an outgroup.`,
    careful: `Three genomes have only one possible unrooted tree. So we do not draw a "result" tree. The branch lengths are simple arithmetic from the three distances.` }),
};
