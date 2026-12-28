// explain.js - the "Explain this" text of every graph (EXPLAIN), and the questions and answers of every level (QUESTIONS).
//
// Fixed pattern, approved by the professor: what it shows, how to read it, what it cannot tell you, be careful.
// Rules: short sentences, one idea in each, the correct scientific term. Formulas belong in the Method box.
// c = { A, B: letters of the pair, p: the pair, bpPerPixel, n3: three genomes?, noun: what the UpSet graph counts, if not 21-mers }

const EXPLAIN = {
  answer: c => ({
    shows: `Each dot is one genome. Each line joins two genomes. The words on the line are the number of SNPs and the ANI, the mean identity of the aligned part.`,
    read: [['A dashed frame around two or three dots', 'these genomes are identical or almost identical.'], ['A thick grey line', 'the two genomes are in the same frame.'], ['A thin plum line', 'the two genomes differ more.'], ['A dotted line', 'the two genomes are too different to compare base by base.']],
    cannot: `It cannot show how the genomes evolved. This is not a tree, and the length of a line has no meaning.`,
    careful: `The ANI and the SNPs describe only the part that aligns. The table below shows how large this part is.` }),
  ledger: c => ({
    shows: `Each bar is one genome. Its length is the true size. Every base is counted once. Grey bases are the same in both genomes. Plum bases are SNPs. The genome colour marks bases that have no partner in the other genome.`,
    read: [['Almost all grey', 'the genomes share nearly all their sequence.'],
      ['A long coloured part', 'this genome has sequence that the other one does not have, or the two are too different to align there.'],
      ['One bar longer than the other', 'one file has more DNA. One genome may have gained or lost DNA. In a draft assembly, a piece may also be missing from the file.']],
    cannot: `It has no positions. It shows how much differs, not where. Level 4 shows where. SNPs are often too few to see at this scale. The number is printed for that reason.`,
    careful: `High identity and a large coloured part can occur together. Always read the ANI and the aligned part together.` }),
  size: c => ({
    shows: `Each bar is one genome at true scale. Its colours show which parts have a partner in the ${c.n3 ? 'other genomes' : 'other genome'}. The partners come from the alignment of level 3. The line graph below each bar shows the GC content at the same places.`,
    read: [['Bars of different length', 'the genomes differ in size. The difference can be a plasmid, a phage or many small insertions.'],
      ['A light grey part', `this part aligns with ${c.n3 ? 'both other genomes' : 'the other genome'}.`], ...(c.n3 ? [['A dark grey part', 'this part aligns with only one of the other genomes. The text below the bar says which one.']] : []),
      ['A part in the genome colour', 'this part has no partner. It is extra DNA, or it is too different to align.'],
      ['A column that is only partly coloured', `one column is about ${c.bin} bases. The height of the colour is the part of these bases.`],
      ['A dip or a peak in GC', 'this region has another base composition. If it has no partner either, it may be DNA from another source, for example a prophage.'],
      ['A vertical line through the bar', 'the end of a contig. Many lines mean a draft assembly.']],
    cannot: `It cannot show single SNPs. Two aligned parts can still have many different bases. Two unrelated genomes can also have equal size and equal GC.`,
    careful: `In a draft assembly the order of the contigs is not known. The GC line then has no true order either. A repeat with more copies in one genome can look like a part without a partner.` }),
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
      ['A point on the curve', 'SNPs alone can explain the lost k-mers. But extra DNA and clusters of SNPs can also cancel each other. Check the aligned part in level 3.'],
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
  kinds: c => ({
    shows: `Each bar is one kind of difference of 50 bases or more. Its length is the number of bases in all pieces of this kind. The text gives the bases and the number of pieces.`,
    read: [['"Only" one genome', 'the other genome has no partner for this DNA at this place. It can be extra DNA, or a copy of a repeat.'],
      ['"Divergent" (white bar with a plum frame)', 'both genomes have DNA here, but its identity is below about 80%.'],
      ['"Inverted" and "moved"', 'the DNA is in both genomes, but in another direction or at another place.']],
    cannot: `It cannot tell you if one genome gained the piece or the other one lost it. For that you need more genomes.`,
    careful: `One very large piece can make a long bar. Read the number of pieces, too. A block that is inverted and moved is counted once, as inverted.` }),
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
      ['The table is about equal on both sides of the diagonal', 'the changes in the two directions balance each other. So the aligned parts of both genomes have the same base composition. This does not tell you which genome changed.'],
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
    shows: `We predict the proteins of both genomes. Then we pair each protein with its best match. The height of a bar is the part of all pairs that have this identity, in percent. The mean of all pairs is the AAI.`,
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
    read: [['Supported', 'the reads show the base of their own assembly. A random error is unlikely here. A systematic error of the sequencing method is still possible, because the reads and the assembly have the same source. The difference is real only if the reads of the other genome also support its base.'],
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

  // ----- level 1 -----
  skew: c => ({
    shows: `The upper part of each graph shows the GC skew in windows: (G - C) / (G + C) on the strand that is in the file. A bar above the line means more G than C. The lower part is the cumulative GC skew. It adds up all the G and takes away all the C from the first base on.`,
    read: [['The cumulative line falls to its lowest point', 'here replication probably starts. This is the origin (ori). In the file, the line can be cut in two at this point.'],
      ['The cumulative line rises to its highest point', 'here replication probably ends. This is the terminus (ter).'],
      ['The two points are about half a genome apart', 'this is normal. Two replication forks start at the origin, and they meet on the other side of the circle.'],
      ['A sudden kink in the line', 'the region may have been inverted or inserted a short time ago.']],
    cannot: `It cannot prove where the origin is. It is a hint from base composition. The gene dnaA is often close to the origin, but we do not know gene names.`,
    careful: `In many bacteria the leading strand has more G than C. In some bacteria this signal is weak or missing. In a draft assembly the order of the contigs is not known, so we use the longest contig only.` }),
  nx: c => ({
    shows: `The contigs of each genome are sorted from long to short. The horizontal axis is the part of the assembly, in percent. The vertical axis is the length of the contig that we reach at this part. It is logarithmic: each step is ten times longer.`,
    read: [['The value at 50%', 'this is the N50. Half of all bases are in contigs of this length or longer.'],
      ['A flat, high line', 'the assembly has few, long contigs.'],
      ['A line that falls early', 'the assembly has many short contigs.']],
    cannot: `It cannot tell you if the contigs are correct. A wrong join makes a contig longer, and the N50 better.`,
    careful: `Do not compare the N50 of genomes with very different sizes. Each curve uses the size of its own assembly.` }),
  genes: c => ({
    shows: `The predicted proteins are sorted by length. The horizontal axis is the length in amino acids. The vertical axis is the number of proteins.`,
    read: [['Bars of equal height for all genomes', 'the genomes have a similar set of predicted proteins.'],
      ['More short proteins in one genome', 'some of its genes may be broken into pieces, for example by frameshifts in the assembly.'],
      ['A long tail to the right', 'very long proteins. In some bacteria these are large enzymes that make antibiotics.']],
    cannot: `It cannot show genes below 100 amino acids. We do not predict them, because many short open reading frames occur by chance.`,
    careful: `These are open reading frames (ORFs), not confirmed genes. The start can be wrong, so a protein can be a little too long.` }),
  tetra: c => ({
    shows: `Each dot is one word of four bases (a tetranucleotide) and its reverse complement. The horizontal axis is its z-score in genome ${c.A}. The vertical axis is its z-score in genome ${c.B}. The z-score compares how often the word occurs with how often we expect it.`,
    read: [['Dots on the diagonal line', 'both genomes use this word in the same way.'],
      ['A dot far to the right and far up', 'the word is more frequent than expected in both genomes.'],
      ['A dot far to the left and far down', 'the word is avoided in both genomes. It can be a target of the restriction enzymes of the cell.'],
      ['A wide cloud', 'the two genomes have a different "signature". They are probably not close relatives.']],
    cannot: `It cannot tell you if two strains are the same. Close relatives nearly always have the same signature. It is a test for distant genomes.`,
    careful: `Long genomes give larger z-scores than short ones. So compare the shape of the cloud, not the size of the values. Below about 100,000 bases the scores are not certain.` }),
  // ----- level 2 -----
  upset: c => ({
    shows: `Each column is one group of ${c.noun || '21-mers'}. The filled dots below the column tell you which genomes have this group. The height of the bar is the size of the group. The bars on the left are the totals of each genome.`,
    read: [['The column with all dots filled is the highest', `the genomes share most of their ${c.noun || '21-mers'}.`],
      ['A high column with one filled dot', 'this genome has much that the others do not have.'],
      ['A high column with two filled dots', 'these two genomes are closer to each other than to the third one.']],
    cannot: c.noun ? `It cannot tell you what these proteins do. We do not use a database of functions.` : `It cannot tell you why a 21-mer is missing: a SNP, or a lost piece of DNA.`,
    careful: c.noun ? `Broken or wrongly predicted genes count as missing. In a draft assembly some genes are cut at the contig ends.` : `Each different 21-mer is counted once, even if it occurs many times in the genome.` }),
  methods: c => ({
    shows: `Each row is one pair of genomes. The horizontal axis is the identity in percent. Each symbol is one way to measure it: by alignment (ANI), or by shared 21-mers (Mash and containment).`,
    read: [['The three symbols are close together', 'the methods agree. You can trust the value.'],
      ['Mash is much lower than ANI', 'one genome has DNA that the other one does not have. Mash reads this as more SNPs.'],
      ['Containment is higher than Mash', 'containment looks at the smaller set only. So extra DNA in one genome changes it less.']],
    cannot: `It cannot tell you which method is "right". They answer different questions. ANI uses only the DNA that aligns.`,
    careful: `The k-mer methods assume that the SNPs are spread evenly. If the SNPs are close together, they break fewer 21-mers, and the identity looks higher.` }),
  // ----- level 3 -----
  map: c => ({
    shows: `Each thick bar is one genome at true scale. Each band joins a region of one genome with its partner in the genome below.${c.n3 ? ' Genome B is in the middle, so you can follow a region from A over B to C.' : ''}`,
    read: [['Bands that go straight down', 'the genomes have the same order.'],
      ['Plum bands', 'inverted or moved regions. An inverted band is twisted like an hourglass.'],
      ['White gaps between the bands', 'DNA without a partner. Level 5 lists these pieces.'],
      ['All bands lean to the same side', 'one genome has extra DNA before this place, or its file starts at another point of the circle.']],
    cannot: `It cannot show very short blocks. A block of 1,000 bases is thinner than one pixel.`,
    careful: `Contigs are drawn in the order of the file. In a draft assembly this order is not known. Then many crossing bands are not biology.` }),
  blocks: c => ({
    shows: `We sort the blocks into groups by length. Each row is one group of blocks. The bar is the number of aligned bases in these blocks. The text at its end gives the number of blocks and their part of all aligned bases.`,
    read: [['Most bases in blocks of 100,000 bases or more', 'the genomes are collinear over long distances.'],
      ['Many short blocks with few bases', 'small pieces between larger differences. They are frequent, but they hold little DNA.'],
      ['Most bases in short blocks', 'the order has changed often, or one assembly has many contigs.']],
    cannot: `It cannot tell you why a block ends. It can be a rearrangement, a large insertion, a region with many SNPs, or the end of a contig.`,
    careful: `The number of blocks depends on our settings. The part of the bases in long blocks changes much less.` }),
  // ----- level 4 -----
  density: c => ({
    shows: `The horizontal axis is the position in genome ${c.A}. The height is the number of SNPs per 1,000 aligned bases. The numbers 1 to 10 mark the ten windows with most SNPs. The table has the same numbers.`,
    read: [['Low bars everywhere', 'the SNPs are spread over the genome.'],
      ['High, narrow peaks', 'SNPs in clusters. Recombination with another strain is one possible reason.'],
      ['Several numbers at the same place', 'one long region with many SNPs, for example a gene cluster of the cell surface.']],
    cannot: `It cannot tell you the reason for a peak. Look at the genes, and at the zone of the SNPs.`,
    careful: `Only windows with 500 aligned bases or more can be in the list. A region that does not align at all is even more different. Look for it in level 5.` }),
  poisson: c => ({
    shows: `We count the SNPs in each window of 1,000 bases. The bars show how many windows have this number of SNPs. The rings show how many windows we expect if chance alone places the SNPs (Poisson distribution).`,
    read: [['Bars and rings agree', 'the SNPs are spread by chance. This fits a steady, slow accumulation of mutations.'],
      ['More windows without SNPs, and more windows with many SNPs than the rings', 'the SNPs are clustered.'],
      ['Index of dispersion near 1', 'no clusters. The larger the index, the stronger the clusters.']],
    cannot: `It cannot tell you the reason for the clusters. Recombination, different mutation rates, selection and wrong alignments all make clusters.`,
    careful: `Selection alone also makes the SNPs uneven, because important genes change more slowly. So an index above 1 does not prove recombination.` }),
  spacing: c => ({
    shows: `For each SNP we measure the distance to the next SNP. The horizontal axis is this distance in bases. From 3 bases on, each group is twice as wide as the one before. The rings show what we expect if chance alone places the same number of SNPs.`,
    read: [['More pairs at short distances than expected', 'SNPs come in groups.'],
      ['More pairs at very long distances than expected', 'there are long stretches with few or no SNPs between the groups.'],
      ['Many pairs at a distance of 3 bases', 'typical for genes: the third base of neighbouring codons changes most easily.']],
    cannot: `It cannot tell you if the SNPs of a group came in one event or one by one.`,
    careful: `SNPs that stand side by side can also be one wrong alignment. Look at the zone "cluster" in level 6.` }),
  // ----- level 5 -----
  places: c => ({
    shows: `Each genome has its own bar, and all bars have the same scale. Below the bar there is one row for each other genome. Each pin is one piece of 50 bases or more: its place, and its size. The height is logarithmic: each line is one hundred times larger than the line below.`,
    read: [['Pins over the whole genome', 'many separate events.'],
      ['High pins', 'large pieces. A prophage has often 10,000 to 50,000 bases.'],
      ['Many pins at one place', 'a region that changes often.']],
    cannot: `It cannot show which genome gained or lost the piece.`,
    careful: `In a draft assembly the contigs are drawn in the order of the file. Neighbours in the graph may not be neighbours in the cell.` }),
  sizes: c => ({
    shows: `The pieces are sorted into groups by size. The height is the number of pieces. The colours tell you which genome has the piece.`,
    read: [['Many pieces of 700 to 2,500 bases', 'this is the usual size of insertion sequences (IS). An IS is a short mobile element with one or two genes.'],
      ['Many of these pieces occur again in the same genome', 'an IS copies itself, so this is another hint for an IS.'],
      ['Many pieces below 200 bases', 'small insertions and deletions, often in repeats between genes.'],
      ['One colour is much higher', 'one genome has more extra pieces than the other one.']],
    cannot: `It cannot tell you that a piece is an insertion sequence. The size and the copies are only hints. Search the piece in the ISfinder database to be sure.`,
    careful: `Two events at the same place are counted as one piece.` }),
  // ----- level 6 -----
  classes: c => ({
    shows: `DNA has two strands. A change from C to T on one strand is a change from G to A on the other strand. So the 12 kinds of SNP make 6 classes. The bars show how many SNPs each class has. The table gives also the rate: SNPs for 1,000 base pairs of this type.`,
    read: [['The two transition classes are the highest', 'normal for most bacteria.'],
      ['C:G to T:A and T:A to C:G are about equal', 'the aligned parts of both genomes have the same GC content.'],
      ['One class is much higher than its opposite', 'the aligned parts of the two genomes have a different GC content, or one sample had damaged DNA.']],
    cannot: `It cannot show the direction of evolution. "C:G to T:A" only means: C:G in genome ${c.A}, T:A in genome ${c.B}.`,
    careful: `A genome with little GC has fewer C:G pairs, so its rate for C:G is higher for the same count. Compare counts inside one genome. Use the rate only to compare genomes with a different GC content.` }),
  codon: c => ({
    shows: `These are only the SNPs inside predicted genes of genome ${c.A}. The bars show at which place of the codon they are.`,
    read: [['The third position is much higher', 'normal. Many changes at the third position do not change the amino acid, so they stay in the population.'],
      ['The three bars are about equal', 'there is no sign of selection. The genes may be broken, or the predicted reading frame may be wrong.'],
      ['The second position is the lowest', 'each change at the second position changes the amino acid (or makes a stop codon).']],
    cannot: `It cannot measure selection for a single gene. There are too few SNPs in one gene.`,
    careful: `If a SNP lies in two overlapping genes, we use the longer gene. With fewer than about 50 SNPs, the bars change a lot by chance.` }),
  reading: c => ({
    shows: `The two bars compare indels inside predicted genes with indels between genes. The grey part has a length of 3, 6, 9 ... bases. The plum part has another length.`,
    read: [['Much grey inside genes, little grey between genes', 'most frameshifts in genes were lost over time. This is a sign that the predicted genes are real.'],
      ['The two bars are about equal', 'the lengths of the indels are the same inside and between genes. We see no sign of selection against frameshifts. Many may be assembly errors, or there are too few to see a pattern.'],
      ['The dashed line at one third', 'the value if all lengths were equally frequent. This is not the case: indels of one base are the most frequent. So compare the two bars with each other.']],
    cannot: `It cannot tell you if one indel is harmful. Two frameshifts close together can restore the reading frame.`,
    careful: `Many frameshifts in genes, together with many homopolymer indels, are typical for assemblies from older long reads.` }),
  zones: c => ({
    shows: `Each bar is one kind of place. The number is how many SNPs and indels are in such places.`,
    read: [['Clear', 'we have no reason to doubt the call.'],
      ['Repeat', 'the same sequence occurs more than once. The call may compare two different copies.'],
      ['Contig end', 'the ends of contigs have more assembly errors.'],
      ['Homopolymer', 'the indel is in a run of equal bases. This is a typical sequencing error.'],
      ['Cluster', 'another difference is less than 21 bases away. The exact alignment is less certain here.']],
    cannot: `It cannot tell you which calls are wrong. A call in a difficult place can be correct.`,
    careful: `In distant genomes nearly all SNPs are in a cluster, because they are close together everywhere. Then this flag is not a warning.` }),
  // ----- level 7 -----
  track: c => ({
    shows: `Each dot is one protein pair. The horizontal axis is the place of the gene in genome ${c.A}. The vertical axis is the identity of the two proteins. The bars at the bottom mark genes without a partner in genome ${c.B}.`,
    read: [['Most dots at the top', 'most proteins are the same or nearly the same.'],
      ['A group of low dots at one place', 'a gene cluster that changes fast, or that came from another strain.'],
      ['Many bars side by side', 'an island of genes that genome ' + c.B + ' does not have, for example a prophage.']],
    cannot: `It cannot tell you what the proteins do. Take the position from the table, and look at the annotation of the genome.`,
    careful: `A gene without a partner may still exist in genome ${c.B}. It may be broken, shorter than 100 amino acids, or cut at the end of a contig.` }),
  inside: c => ({
    shows: `The bars show the number of SNPs per 1,000 aligned bases, inside and outside of the predicted genes of genome ${c.A}.`,
    read: [['Fewer SNPs inside genes', 'expected. Many mutations in genes are harmful, and they are lost over time.'],
      ['About equal, or more SNPs inside genes', 'the genomes separated a short time ago, or the DNA outside also changes slowly. RNA genes are often outside, and many of them change very slowly.']],
    cannot: `It cannot tell you which genes are under selection.`,
    careful: `The DNA between genes also has important parts, for example promoters and RNA genes. We do not predict RNA genes, so rRNA genes are counted as "outside".` }),
  // ----- three genomes -----
  branch: c => ({
    shows: `Three genomes always have one common point. Each line goes from this point to one genome. Its length is the part of the bases that changed along this branch.`,
    read: [['One long line and two short ones', 'the genome with the long line has most of the changes.'],
      ['Three lines of similar length', 'no genome is special. The three separated at about the same time, or they change at different speeds.']],
    cannot: `It cannot tell you where the ancestor was. This tree has no root. For a root you need a fourth, more distant genome.`,
    careful: `The three ANI values do not use exactly the same bases. So a very short branch is not exact, and it can even be a little below zero.` }),
  private: c => ({
    shows: `All three graphs use the positions of genome A. Each graph shows the places where only one genome has another base, as SNPs per 1,000 aligned bases.`,
    read: [['One graph is high everywhere', 'this genome is the most distant one.'],
      ['A peak in one graph only', 'only this genome differs here. It may have received DNA from another strain.'],
      ['Peaks at the same place in more graphs', 'this region changes fast in all genomes.']],
    cannot: `It cannot show DNA that genome A does not have. For that, look at the pair of genomes B and C.`,
    careful: `"Only genome B differs" does not mean that genome B has the new base. Genomes A and C may both have the new one. An outgroup can answer this.` }),
};

// ----- small helpers for sentences
const cap = t => t[0].toUpperCase() + t.slice(1);
const listOf = items => (items.length < 2 ? items.join('') : `${items.slice(0, -1).join(', ')} and ${items[items.length - 1]}`);
const strong = t => `<b>${t}</b>`;
const isAre = n => (n === 1 ? 'is' : 'are');
const allOf = (n, one) => (n === 1 ? `The only ${one}` : `All ${many(n, one)}`);

// The questions of every level. Each entry: q = question, a = direct answer with the numbers of these genomes,
// more = what this means, or its limit (only shown inside the level), at = id of the graph or table, see = its name.
// c = the numbers of the report: see "facts" in report.js. The answers are HTML; c.place() is already safe HTML.
const QUESTIONS = {
  size: c => {
    const G = c.G, name = g => `genome ${g.label}`, long = G.reduce((m, g) => (g.length > m.length ? g : m)), short = G.reduce((m, g) => (g.length < m.length ? g : m)), extra = long.length - short.length;
    const gc = G.map(g => g.gc), gcGap = Math.max(...gc) - Math.min(...gc), pieces = G.filter(g => g.contigs.length > 1), unknown = G.filter(g => g.unknown), skews = G.map(g => [g, c.skew(g.label)]), clear = skews.filter(([, s]) => s.clear);
    const genes = G.map(g => [g, c.genes(g.label)]), few = genes.every(([, q]) => !q.lengths.length);
    return [
      { q: 'How long are the genomes, and how big is the difference?',
        a: extra ? `${cap(listOf(G.map(g => `${name(g)} has ${strong(num(g.length))} bases`)))}. The longest one (${long.label}) has ${strong(many(extra, 'base'))} more than the shortest one (${short.label}). This is ${pct(extra / short.length)} of the length of genome ${short.label}.` : `All genomes have the same length: ${strong(num(long.length) + ' bases')}.`,
        more: 'The length does not tell you which sequence is extra. Level 5 lists the pieces.', at: 'fig-size', see: 'Graph: size, shared parts and GC content' },
      { q: 'Is each assembly complete, or is it in pieces?',
        a: `${cap(listOf(G.map(g => `${name(g)} has ${strong(many(g.contigs.length, 'contig'))}${g.contigs.length > 1 ? ` (N50: ${num(g.n50)} bases)` : ''}`)))}. ${unknown.length ? cap(listOf(unknown.map(g => `${name(g)} has ${many(g.unknown, 'unknown letter')} (N)`))) + '.' : 'There are no unknown letters (N).'}`,
        more: pieces.length ? 'In an assembly with many contigs, a missing gene may only be missing from the file.' : 'One contig fits a finished genome. But the file does not prove that the genome is complete.', at: pieces.length ? 'fig-nx' : 'tab-size', see: pieces.length ? 'Graph: contig lengths' : 'Table: size and composition' },
      { q: 'Do the genomes have the same base composition?',
        a: `The GC content is ${listOf(G.map(g => `${strong(fix(g.gc) + '%')} in ${name(g)}`))}. The largest difference is ${strong(fix(gcGap) + ' percentage points')}. ${gcGap <= LIMITS.gcSpecies.value ? 'This is inside the usual range for one species (about 1 point).' : 'This is more than the usual range for one species (about 1 point).'}`,
        more: `${c.p.tetra === null ? '' : `The correlation of the tetranucleotides of ${c.a} and ${c.b} is ${correlationText(c.p.tetra)}. `}A similar composition proves nothing: unrelated genomes can have the same GC content.`, at: 'fig-tetra', see: 'Graph: tetranucleotides' },
      { q: 'How much of the sequence codes for proteins?',
        a: few ? 'We found no open reading frame of 100 amino acids or more.' : `Predicted genes cover ${listOf(genes.map(([g, q]) => `${strong(pct(q.covered / g.length, 1))} of ${name(g)}`))}. ${cap(listOf(genes.map(([g, q]) => `${name(g)} has ${many(g.orfs, 'predicted protein')}`)))}.`,
        more: 'We only count open reading frames of 100 amino acids or more. So the true part is a little higher. Most of the DNA of bacteria codes for proteins.', at: 'fig-genes', see: 'Graph: length of the proteins' },
      { q: 'Where does DNA replication probably start and end?',
        a: clear.length ? `The origin is probably near base ${listOf(clear.map(([g, s]) => `${strong(c.place(g.label, s.low.p))} in ${name(g)}`))}. The terminus is probably near base ${listOf(clear.map(([g, s]) => `${strong(c.place(g.label, s.high.p))} in ${name(g)}`))}. The cumulative GC skew is lowest and highest there.`
          : skews.some(([, s]) => s.long) ? 'We cannot say. The GC skew of these genomes gives no clear signal.' : `We cannot say. For this question we need a contig of ${num(SKEW.shortest)} bases or more.`,
        more: 'This is a hint from the base composition, not a proof.', at: 'fig-skew', see: 'Graph: GC skew' },
      { q: 'How much of the sequence is repeated?',
        a: `Repeated sequence makes up ${listOf(G.map(g => `${strong(pct(g.repeated))} of ${name(g)}`))}.`,
        more: 'Repeats are the places where assemblies and alignments make most of their errors. We flag every SNP and indel in a repeat.', at: 'tab-size', see: 'Table: size and composition' },
    ];
  },

  kmers: c => {
    const { p, a, b } = c, all = Object.values(c.results.sharing).reduce((s, v) => s + v, 0), core = c.results.sharing['ABC'.slice(0, c.G.length)] || 0, [own, [, next]] = c.G.map(g => [g, c.results.sharing[g.label] || 0]).sort((x, y) => y[1] - x[1]);
    const keep = p.ani === null ? null : power(p.ani / 100, S.k), theory = keep === null ? null : keep / (2 - keep), high = Math.max(p.containA, p.containB);
    return [
      { q: 'How many words of 21 bases (21-mers) do the genomes share?',
        a: `The genomes have ${num(all)} different 21-mers. ${strong(num(core))} of them (${pct(core / Math.max(1, all), 1)}) are in ${c.three ? 'all three genomes' : 'both genomes'}.`,
        more: 'One SNP changes up to 21 words. So a small number of SNPs already removes many shared words.', at: 'fig-upset', see: 'Graph: groups of 21-mers' },
      { q: 'How similar are the genomes, if we look at the words only?',
        a: p.mash === null ? `${a} and ${b} share no 21-mer. So we cannot estimate an identity.` : `The Jaccard index is ${strong(correlationText(p.jaccard))}. This gives an identity of ${strong(identityText(p.mashIdentity))} (Mash method). ${p.ani === null ? 'There is no ANI for this pair.' : `The alignment gives an ANI of ${identityText(p.ani)}.`}`,
        more: p.jaccard < 0.01 ? 'With so few shared words, this identity is not reliable.' : 'The k-mer method needs no alignment. So it is a second, nearly independent check of the ANI.', at: 'fig-methods', see: 'Graph: identity by three methods' },
      { q: 'Do SNPs alone explain the missing words?',
        a: theory === null ? 'We cannot test this, because there is no ANI for this pair.' : p.jaccard === 1 ? 'No word is missing. Both genomes have exactly the same words.'
          : `If SNPs were the only difference, and if they were spread evenly, the Jaccard index would be ${strong(correlationText(theory))}. We measure ${strong(correlationText(p.jaccard))}. ${p.jaccard < 0.97 * theory ? 'So more words are missing: at least one genome has DNA that the other one does not have.' : p.jaccard > 1.03 * theory ? 'So more words are shared than expected: many SNPs are close together and break the same words.' : 'The two values are close.'}`,
        more: 'Two effects work against each other: extra DNA removes shared words, and clusters of SNPs save them. Levels 4 and 5 show both.', at: 'fig-mash', see: 'Graph: Jaccard index against identity' },
      { q: 'Is one genome contained in the other one?',
        a: `${strong(pct(p.containA, 1))} of the words of genome ${a} are in genome ${b}, and ${strong(pct(p.containB, 1))} of the words of genome ${b} are in genome ${a}. ${high === 1 && Math.min(p.containA, p.containB) === 1 ? 'Both sets of words are the same.' : Math.min(p.containA, p.containB) >= 0.9 ? 'So the two genomes have almost the same words.' : high >= 0.95 && Math.min(p.containA, p.containB) < 0.7 ? `So nearly all of genome ${p.containA > p.containB ? a : b} is inside genome ${p.containA > p.containB ? b : a}.` : 'So no genome is simply a part of the other one.'}`,
        more: 'This is called containment. It is better than the Jaccard index if the genomes have different sizes.', at: 'tab-kmers', see: 'Table: k-mers of each pair' },
      { q: 'Which genome has most words of its own?',
        a: own[1] && own[1] === next ? `No genome has most of them. Genomes ${listOf(c.G.filter(g => c.results.sharing[g.label] === own[1]).map(g => g.label))} have ${strong(num(own[1]))} own words each.` : own[1] ? `Genome ${own[0].label}: ${strong(num(own[1]))} of its words (${pct(own[1] / own[0].distinctKmers, 1)}) are in no other genome of this report.` : 'None. Every word is also in another genome.',
        more: 'These words come from SNPs, or from DNA that only this genome has.', at: 'fig-kmers', see: 'Graph: words of each genome' },
    ];
  },

  synteny: c => {
    const { p, a, b } = c, s = c.blocks(), d = c.detail, odd = d.blocks.filter(v => v.inverted || v.moved), oddBases = sumOf(odd.map(v => v.lengthA)), gap = c.longestGap();
    if (!d.blocks.length) return [{ q: 'Which pieces of the two genomes belong together?', a: `None. We found no block that aligns between genome ${a} and genome ${b}.`, more: 'These two genomes are only very distantly related: their DNA has changed too much to align. Compare the proteins in level 7.', at: 'proteins', see: 'Level 7: proteins' }];
    return [
      { q: 'How much of each genome can be aligned?',
        a: `${strong(pct(p.afA, 1))} of genome ${a} and ${strong(pct(p.afB, 1))} of genome ${b}. These are ${num(p.alignedA)} pairs of bases in ${many(s.lengths.length, 'block')}.`,
        more: 'The part that does not align is missing in the other genome, or it is too different (below about 80% identity).', at: 'fig-dotplot', see: 'Graph: dot plot' },
      { q: 'Are the pieces in the same order and direction?',
        a: odd.length ? `Not all. ${strong(many(p.inverted, 'block'))} ${isAre(p.inverted)} inverted and ${strong(many(p.moved, 'block'))} ${isAre(p.moved)} in another place. Together they have ${many(oddBases, 'base')}. This is ${pct(oddBases / s.total, 1)} of the aligned bases.` : `Yes. ${s.lengths.length === 1 ? 'There is only one block, so nothing changed its place.' : `${s.lengths.length === 2 ? 'Both' : `All ${num(s.lengths.length)}`} blocks have the same order and direction in both genomes.`}`,
        more: odd.length ? 'A block in another place can also be one copy of a repeat, or a wrong join in one assembly.' : 'The same order is called synteny, or collinearity.', at: 'fig-map', see: 'Graph: map of the blocks' },
      { q: 'Are there a few long blocks, or many short ones?',
        a: s.lengths.length === 1 ? `One block holds everything: ${strong(many(s.total, 'base'))} of genome ${a}.` : `Half of the aligned bases are in ${strong(many(s.half, 'block'))}, and 90% are in ${strong(many(s.most, 'block'))}. The longest block has ${num(s.lengths[0])} bases (${pct(s.lengths[0] / s.total, 1)}).`,
        more: 'Long blocks mean that large parts of the chromosome stayed together.', at: 'fig-blocks', see: s.lengths.length === 1 ? 'Table: the longest blocks' : 'Graph: length of the blocks' },
      { q: 'Do the two files start at the same point, and on the same strand?',
        a: p.notes.length ? `No. ${p.notes.slice(0, 4).map(n => (n.code === 'reverse_strand' ? `Contig ${esc(cutText(n.contigB, 40))} of genome ${b} is written from the opposite strand.` : `Contig ${esc(cutText(n.contigA, 40))} of genome ${a} begins at base ${strong(num(n.firstBaseOfAInB))} of contig ${esc(cutText(n.contigB, 40))} of genome ${b}.`)).join(' ')}${p.notes.length > 4 ? ` There are ${num(p.notes.length - 4)} more notes of this kind at the top of level 3.` : ''}` : Math.max(p.afA, p.afB) < 0.5 ? `We cannot decide this, because only ${pct(Math.max(p.afA, p.afB), 1)} of the genomes aligns.` : 'Yes. We found no other start point and no other strand for the main contigs.',
        more: 'The start point of a circular genome is a choice of the person who made the file. It is not biology.', at: 'fig-dotplot', see: 'Graph: dot plot' },
      { q: 'What is the longest part of the first genome without a partner?',
        a: gap ? `A piece of ${strong(many(gap.length, 'base'))} at position ${c.place(a, gap.start)}.` : `There is none. Genome ${b} has a partner for every part of genome ${a}.`,
        more: !gap ? '' : gap.length >= S.largeEvent ? 'Level 5 shows its genes, and if it is found elsewhere.' : 'This is short. Level 5 lists only pieces of 50 bases or more.', at: gap && gap.length >= S.largeEvent ? 'tab-events' : 'fig-map', see: gap && gap.length >= S.largeEvent ? 'Table: the largest pieces' : 'Graph: map of the blocks' },
    ];
  },

  landscape: c => {
    const { p, a, b } = c;
    if (p.mode === 'proteins') return c.closed();
    const s = c.spread(), g = c.gaps(), top = c.topWindows()[0], mean = g.gaps.length ? sumOf(g.gaps) / g.gaps.length : 0, expected = mean > 1 ? Math.max(1, Math.ceil(-0.6931471805599453 / ln(1 - 1 / mean))) : 1, near = middle(g.gaps);
    return [
      { q: 'How many SNPs are there on average?',
        a: p.snps ? `${strong(fix(1000 * p.snps / (p.matches + p.snps), p.snps / (p.matches + p.snps) < 0.0001 ? 4 : 2))} SNPs per 1,000 aligned bases. This is one SNP every ${num((p.matches + p.snps) / p.snps)} bases. The ANI is ${strong(identityText(p.ani))}.` : `${strong('None')}. All ${num(p.matches)} aligned bases are the same. The ANI is 100%.`,
        more: 'The ANI (average nucleotide identity) counts only the aligned bases. Always read it together with the aligned part.', at: 'tab-landscape', see: 'Table: distances' },
      { q: 'Are the SNPs spread evenly along the genome?',
        a: !p.snps ? 'There is no SNP, so there is nothing to spread.' : !s.testable ? `We cannot test this. ${many(s.total, 'SNP')} in ${many(s.count, 'window')} ${isAre(s.total)} too few.`
          : `${s.index > 1 + s.noise ? 'No.' : s.index < 1 - s.noise ? 'Yes, even more evenly than chance.' : 'Yes. Chance alone could give this pattern.'} The index of dispersion is ${strong(fix(s.index, 1))}. Chance alone gives about 1 (from ${fix(Math.max(0, 1 - s.noise))} to ${fix(1 + s.noise)}). ${s.mean >= 3 ? `Half of the SNPs are in only ${strong(pct(s.half / s.count, 1))} of the windows.` : `No window has more than ${many(s.most, 'SNP')}.`}`,
        more: 'An index far above 1 means clusters. Recombination, selection and different mutation rates can all make clusters.', at: 'fig-poisson', see: 'Graph: observed and expected windows' },
      { q: 'Which window has the most SNPs?',
        a: top && top.snps === 1 ? `No window has more than ${strong('1 SNP')}. The first one with a SNP is from base ${strong(c.place(a, top.from))} to ${c.place(a, top.to - 1)} of genome ${a}.` : top ? `The window from base ${strong(c.place(a, top.from))} to ${c.place(a, top.to - 1)} of genome ${a}. It has ${strong(many(top.snps, 'SNP'))} in ${many(top.aligned, 'aligned base')}, an identity of ${identityText(100 - 100 * top.snps / top.aligned)}.` : 'None. No window has a SNP.',
        more: top ? 'The table lists the ten windows with most SNPs, and the genes in them.' : '', at: 'fig-density', see: 'Graph and table: SNPs along the genome' },
      { q: 'How close is one SNP to the next one?',
        a: g.gaps.length ? `The median distance is ${strong(many(near, 'base'))}. ${g.gaps.length >= 20 ? `If chance alone placed the SNPs, it would be about ${many(expected, 'base')}.` : ''}` : 'We cannot measure a distance, because no block has two SNPs.',
        more: g.gaps.length >= 20 ? 'A smaller median than expected means that many SNPs come in groups.' : '', at: 'fig-spacing', see: 'Graph: distance to the next SNP' },
      { q: 'What is the longest stretch without any difference?',
        a: g.free.length ? `${strong(many(g.free.length, 'base'))}, from position ${c.place(a, g.free.a)} of genome ${a}. In this stretch there is no SNP and no indel.` : 'There is none.',
        more: 'In genomes of one outbreak or one laboratory strain, such stretches are very long.', at: 'fig-zoom', see: 'Graph: one place, three scales' },
      { q: 'How many windows have no SNP at all?',
        a: s.count ? `${strong(num(s.none))} of ${many(s.count, 'window')} of 1,000 bases (${pct(s.none / s.count, 1)}). ${s.testable ? `If chance alone placed the SNPs, we would expect ${num(chanceWindows(s, 1)[0])}.` : ''}` : 'We cannot say. No window has 500 aligned bases or more.',
        more: `Windows with fewer than 500 aligned bases are not counted. Genome ${b} may miss this DNA.`, at: 'fig-identity', see: 'Graph: identity of the windows' },
    ];
  },

  events: c => {
    const { p, a, b } = c, list = c.pieces(), only = l => list.filter(e => e.kind === `only ${l}`), both = [a, b].map(l => [l, only(l)]), div = list.filter(e => e.kind === 'divergent'), turned = list.filter(e => e.kind === 'inverted' || e.kind === 'moved');
    const again = c.mobile(a).again + c.mobile(b).again, own = list.filter(e => e.kind.startsWith('only ')), big = own[0], copies = own.filter(e => e.copy), is = own.filter(e => e.length >= IS_SIZE[0] && e.length <= IS_SIZE[1]), genes = l => sumOf(only(l).map(e => e.genes));
    if (!list.length) return [
      { q: 'Are there extra, missing or moved pieces of 50 bases or more?', a: `${strong('No')}. The two genomes have the same pieces in the same order.`, more: 'Smaller insertions and deletions are in level 6.', at: 'letters', see: 'Level 6: SNPs and indels' },
      { q: 'Does one genome have genes that the other one does not have?', a: 'No large piece is missing, so no gene is missing for this reason. But a small change can still break a gene.', more: '', at: 'proteins', see: 'Level 7: proteins' },
      { q: 'Can a piece be missing from both files?', a: 'Yes. If both assemblies miss the same plasmid or the same repeat, this report cannot see it.', more: 'Only the reads could show this.', at: 'about', see: 'Limits' }];
    return [
      { q: 'How many pieces of 50 bases or more differ, and how much DNA is this?',
        a: `${cap(listOf(both.map(([l, q]) => `${strong(many(q.length, 'piece'))} (${bp(sumOf(q.map(e => e.length)))}) ${isAre(q.length)} only in genome ${l}`)))}. ${div.length ? `At ${strong(many(div.length, 'place'))} both genomes have DNA, but it is too different to align (${bp(sumOf(div.map(e => e.length)))} in ${a}, ${bp(sumOf(div.map(e => e.partner)))} in ${b}).` : ''}`,
        more: p.mode === 'proteins' ? 'Most pieces are in this list because the genomes do not align.' : 'We cannot say if one genome gained a piece, or if the other one lost it.', at: 'fig-events', see: 'Graph: pieces by size' },
      { q: 'What is the largest piece that only one genome has?',
        a: big ? `${strong(many(big.length, 'base'))} in genome ${big.label}, at position ${c.place(big.label, big.start)}. It has ${strong(many(big.genes, 'predicted gene'))} and a GC content of ${fix(big.gc, 1)}% (whole genome: ${fix(c.genome(big.label).gc, 1)}%).` : 'There is none. No piece is found in one genome only.',
        more: big ? 'A piece with another GC content than the genome may come from another organism, for example from a phage. This is a hint, not a proof.' : '', at: 'tab-events', see: 'Table: the largest pieces' },
      { q: 'Is the extra DNA unique, or is it another copy of something?',
        a: own.length && !copies.length ? `${strong('Unique')}. ${own.length === 1 ? 'The piece is' : `None of the ${num(own.length)} pieces is`} ${own.length === 1 ? 'not ' : ''}found elsewhere in the other genome (80% or more of the 21-mers).` : own.length ? `${strong(num(copies.length))} of the ${many(own.length, 'piece')} ${isAre(copies.length)} also found elsewhere in the other genome (80% or more of the 21-mers). ${own.length - copies.length ? `The other ${num(own.length - copies.length)} ${isAre(own.length - copies.length)} mostly absent from the other genome.` : ''}` : 'There is no extra DNA of 50 bases or more in one genome.',
        more: 'An extra copy is often an insertion sequence or an rRNA operon.', at: 'tab-events', see: 'Table: the largest pieces' },
      { q: 'How many predicted genes are in these pieces?',
        a: `${cap(listOf([a, b].map(l => `${strong(many(genes(l), 'predicted gene'))} ${isAre(genes(l))} in the pieces of genome ${l}`)))}.`,
        more: 'We count a gene if at least half of it is inside the piece.', at: 'fig-places', see: 'Graph: where the pieces are' },
      { q: 'Do some pieces have the size of an insertion sequence (IS)?',
        a: !own.length ? 'There is no extra piece of 50 bases or more in one genome.'
          : `${own.length === 1 ? `The only extra piece ${is.length ? 'has ' : 'is not in the range of '}` : `${is.length ? strong(num(is.length)) : 'None'} of the ${num(own.length)} extra pieces ${is.length > 1 ? 'have' : 'has'} `}700 to 2,500 bases. This is the usual size of an IS, a short mobile element.${is.length ? ` ${is.length === 1 ? `It ${again ? 'occurs' : 'does not occur'} again in its own genome.`
            : `${cap(listOf([a, b].filter(l => c.mobile(l).all).map(l => `${strong(num(c.mobile(l).again))} of the ${num(c.mobile(l).all)} from genome ${l}`)))} ${again === 1 ? 'occurs' : 'occur'} again in ${c.mobile(a).all && c.mobile(b).all ? 'their own genome' : 'this genome'}.`}` : ''}`,
        more: is.length ? 'An IS often has many copies in one genome. But size and copies do not prove it. Search the sequence in the ISfinder database.' : '', at: 'fig-sizes', see: 'Graph: size groups' },
      { q: 'Are there inverted or moved pieces?',
        a: turned.length ? `Yes: ${strong(many(turned.length, 'block'))} of 50 bases or more. The longest one has ${many(turned[0].length, 'base')}, at position ${c.place(a, turned[0].start)} of genome ${a}.` : c.detail.blocks.length ? 'No. All blocks have the same order and direction.' : 'We cannot say, because no block aligns.',
        more: turned.length ? 'Level 3 shows them in the dot plot.' : '', at: turned.length ? 'fig-map' : 'fig-dotplot', see: turned.length ? 'Graph: map of the blocks' : 'Graph: dot plot' },
    ];
  },

  letters: c => {
    const { p, a, b } = c;
    if (p.mode === 'proteins') return c.closed();
    const total = p.ins + p.del, q = c.changes(), best = [...c.classes()].sort((x, y) => y.count - x.count)[0], lost = p.snpsByChange, at = lost[4] + lost[7] + lost[8] + lost[11], gc = lost[1] + lost[2] + lost[13] + lost[14];
    const inGenes = q.frame.inside[0] + q.frame.inside[1], third = q.codon[2], most = q.codon.indexOf(Math.max(...q.codon)), tops = [0, 1, 2].filter(i => q.codon[i] === q.codon[most]), coding = sumOf(q.codon), hard = c.detail.variants.filter(v => v.zone & ~ZONE.cluster).length, small = c.detail.variants.length;
    if (!small) return [
      { q: 'How many SNPs and indels are there?', a: `${strong('None')}. We compared ${num(p.matches)} pairs of bases, one by one.`, more: 'The result is exact. We do not use a sample of the genome.', at: 'fig-ledger', see: 'Graph: every base, counted once' },
      { q: 'Does this prove that the two samples are the same?', a: 'No. It shows that the aligned parts of the two files are the same. An assembly can miss a plasmid, a repeat or a rare variant.', more: 'Look at the aligned part in level 3, too.', at: 'fig-dotplot', see: 'Graph: dot plot' },
      { q: 'Could both files have the same error?', a: `Yes. ${[a, b].some(l => c.genome(l).reads) ? 'The part "Reads" of this report tests this.' : 'Only the reads (FASTQ) can show this. You did not give reads for this pair.'}`, more: '', at: 'about', see: 'Limits' }];
    return [
      { q: 'How many SNPs and indels are there?',
        a: `${strong(many(p.snps, 'SNP'))}, ${strong(many(p.ins, 'insertion'))} (${many(p.insBases, 'base')} only in ${b}) and ${strong(many(p.del, 'deletion'))} (${many(p.delBases, 'base')} only in ${a}).`,
        more: `"Insertion" and "deletion" only describe genome ${b} against genome ${a}. They do not say what happened in evolution.`, at: 'tab-calls', see: 'Table: list of the differences' },
      { q: 'Are transitions more frequent than transversions?',
        a: !p.snps ? 'There is no SNP.' : p.transversions ? `${p.transitions > p.transversions ? 'Yes.' : 'No.'} We count ${many(p.transitions, 'transition')} and ${many(p.transversions, 'transversion')}. The Ts/Tv ratio is ${strong(fix(p.transitions / p.transversions))}. If all changes were equally likely, it would be 0.50.` : `${p.snps === 1 ? 'The only SNP is a transition' : `All ${many(p.snps, 'SNP')} are transitions`}. There is no transversion, so there is no ratio.`,
        more: p.snps && p.snps < 100 ? 'With fewer than 100 SNPs, this ratio changes a lot by chance.' : 'A ratio above 0.5 is normal for real mutations. But it is not a proof: errors of nanopore reads are often transitions, too.', at: 'fig-matrix', see: 'Graph: SNPs by type of change' },
      { q: 'Which kind of change is the most frequent?',
        a: p.snps ? `${strong(`${best.from} in ${a}, ${best.to} in ${b}`)}: ${many(best.count, 'SNP')} (${pct(best.count / p.snps, 1)}). ${at + gc ? `At ${many(at, 'SNP')}, genome ${a} has G or C and genome ${b} has A or T. At ${many(gc, 'SNP')} it is the other way round.` : 'No SNP changes the GC content.'}` : 'There is no SNP.',
        more: 'In bacteria, new mutations go more often from C:G to T:A than from T:A to C:G. Two genomes alone cannot show the direction.', at: 'fig-classes', see: 'Graph: six classes of SNPs' },
      { q: 'Which position of the codon changes most?',
        a: coding ? `The ${listOf(tops.map(i => ['first', 'second', 'third'][i]))} position: ${strong(pct(q.codon[most] / coding, 1))}${tops.length > 1 ? ' each,' : ''} of the ${many(coding, 'SNP')} in predicted genes. ${tops.includes(2) ? '' : `At the third position it is ${pct(third / coding, 1)}. `}Without selection we would expect about 33% at each position.` : 'No SNP is inside a predicted gene.',
        more: !coding ? '' : coding < 50 ? 'With so few SNPs, this can be chance.' : 'A change at the third position often keeps the amino acid. So it stays in the population more often.', at: 'fig-codon', see: 'Graph: position in the codon' },
      { q: 'Do the indels in genes keep the reading frame?',
        a: inGenes ? `${strong(num(q.frame.inside[0]))} of ${many(inGenes, 'indel')} inside predicted genes (${pct(q.frame.inside[0] / inGenes, 1)}) ${q.frame.inside[0] === 1 ? 'has' : 'have'} a length of 3, 6, 9 ... bases. ${q.frame.outside[0] + q.frame.outside[1] ? `Between the genes it is ${pct(q.frame.outside[0] / (q.frame.outside[0] + q.frame.outside[1]), 1)}.` : ''}` : total ? 'No indel is completely inside a predicted gene.' : 'There is no indel.',
        more: !inGenes ? '' : 'Short indels are the most frequent, so the value between the genes is the best comparison. A higher value inside genes is a sign of selection against frameshifts.', at: 'fig-reading', see: 'Graph: reading frame' },
      { q: 'How many of these calls are less certain?',
        a: `${strong(num(hard))} of ${many(small, 'difference')} (${pct(hard / small, 1)}) ${isAre(hard)} in a repeat, near a contig end, or in a run of equal bases.`,
        more: 'A flag is a warning, not an error. The reads are the best way to test such a place.', at: 'fig-zones', see: 'Graph: how certain is each call' },
    ];
  },

  proteins: c => {
    const { p, a, b } = c, far = p.mode === 'proteins', alone = [c.alone(0), c.alone(1)], lone = alone[0].list.length + alone[1].list.length, lost = alone[0].lost + alone[1].lost, q = far ? null : c.changes(), e = p.byEffect, inCodons = e[1] + e[2] + e[3] + e[4], silent = c.silent(a), broken = q ? e[3] + e[6] + e[8] : 0, top = q ? c.changedGenes()[0] : null, inside = far ? null : c.inside();
    // what the reads say about exactly these changes
    const tested = broken ? [[a, 'readA'], [b, 'readB']].map(([l, key]) => [l, q.broken.filter(v => v.effect !== 4 && v[key])]).filter(x => x[1].length) : [], wrong = tested.filter(([l, list]) => list.some(v => v[l === a ? 'readA' : 'readB'] === 2));
    const evidence = !tested.length ? 'Without reads we cannot say if these changes are real or assembly errors.' : `${tested.map(([l, list]) => `The reads of genome ${l} support ${num(list.filter(v => v[l === a ? 'readA' : 'readB'] === 1).length)} of the ${num(list.length)} tested`).join('. ')}.${wrong.length ? ' If the reads contradict a change, it is probably an assembly error.' : ''}${tested.length === 1 ? ' The other genome was not tested.' : ''}`;
    if (!p.proteinsA && !p.proteinsB) return [{ q: 'How similar are the proteins?', a: 'We found no open reading frame of 100 amino acids or more in these genomes. So we cannot compare proteins.', more: 'The sequences may be too short for this level.', at: 'proteins', see: 'Level 7' }];
    const out = [
      { q: 'How similar are the proteins?',
        a: p.aai === null ? 'We found no pair of matching proteins.' : `The mean amino acid identity (AAI) of ${many(p.proteinPairs, 'pair')} is ${strong(identityText(p.aai))}. ${strong(num(p.proteinsIdentical))} pairs (${pct(p.proteinsIdentical / p.proteinPairs, 1)}) are exactly the same.`,
        more: `${p.ani != null && p.aai !== null && p.aai < p.ani && Math.min(p.afA, p.afB) < 0.95 ? 'Here the AAI is a little lower than the ANI. The reason: the AAI also counts genes whose DNA is too different to align. The ANI leaves this DNA out. ' : ''}Between distant genomes, proteins are more similar than DNA, because many changes in the DNA do not change the protein. So this level still works if there is no ANI.`, at: 'fig-proteins', see: 'Graph: identity of the protein pairs' },
      { q: 'How many proteins have no partner in the other genome?',
        a: `${cap(listOf([[a, alone[0], p.proteinsA], [b, alone[1], p.proteinsB]].map(([l, q2, n]) => `${strong(num(q2.list.length))} of ${num(n)} in genome ${l}`)))}. ${lone ? `${lost ? `For ${strong(num(lost))} of them, the DNA of the gene does not align either. ` : ''}${far || lost === lone ? '' : `For ${lost ? `the other ${num(lone - lost)}` : lone === 1 ? 'this gene' : `these ${num(lone)}`}, the DNA is there, but the gene is broken, shorter or predicted in another way.`}` : ''}`,
        more: 'A gene without a partner is not always a new gene. Check the DNA first.', at: 'tab-alone', see: 'Table: proteins without a partner' }];
    if (far) return out.concat([
      { q: 'Why is there no list of changed proteins?', a: c.closed()[0].a.replace(' Please read level 7 (proteins).', ''), more: '', at: 'fig-track', see: 'Graph: identity along the genome' }]);
    return out.concat([
      { q: 'Do the SNPs change the proteins?',
        a: inCodons ? `${strong(pct(e[1] / inCodons, 1))} of the SNPs in genes are synonymous: they keep the amino acid. ${strong(num(e[2]))} ${e[2] === 1 ? 'changes' : 'change'} an amino acid (missense). If every change were equally likely, only about ${pct(silent, 0)} would be synonymous.` : 'No SNP is inside a predicted gene.',
        more: inCodons ? 'Many missense mutations are harmful, and natural selection removes them. So a high part of synonymous SNPs is normal.' : '', at: 'fig-effects', see: 'Graph: effects on the proteins' },
      { q: 'How many genes may be broken?',
        a: broken ? `${cap(listOf([[e[3], 'new stop codon'], [e[6], 'frameshift'], [e[8], 'deletion that cuts or removes a gene', 'deletions that cut or remove a gene']].filter(x => x[0]).map(x => strong(many(...x)))))}. ${e[3] + e[6] + e[8] === 1 ? 'It is' : 'They are'} in ${many(q.brokenGenes, 'predicted gene')}.` : `${strong('None')}. There is no new stop codon and no frameshift in a predicted gene.`,
        more: broken ? evidence : '', at: 'tab-broken', see: 'Table: genes that may be broken' },
      { q: 'Which gene has changed most?',
        a: top ? `Protein ${strong(num(top.i + 1))} at position ${c.place(a, top.start)}. It has ${strong(many(top.snps, 'SNP'))} and ${many(top.indels, 'indel')} in ${num(top.length)} bases (${fix(top.rate, 1)} per 1,000 bases).` : 'None. No predicted gene has a SNP or an indel.',
        more: top ? 'A gene with many SNPs may have come from another strain, or it may be under diversifying selection.' : '', at: 'tab-changed', see: 'Table: genes with most changes' },
      { q: 'Do genes have fewer SNPs than the DNA between them?',
        a: !p.snps ? 'There is no SNP.' : inside.inBases && inside.outBases ? `${!inside.clear ? 'We see no clear difference.' : inside.inRate < inside.outRate ? 'Yes.' : 'No, they have more.'} Inside predicted genes there are ${strong(fix(inside.inRate, inside.digits))} SNPs per 1,000 aligned bases. Outside there are ${strong(fix(inside.outRate, inside.digits))}.` : 'We cannot compare them here.',
        more: p.snps ? 'Fewer SNPs in genes would be a sign of selection. The test also uses the clusters of SNPs, see the Method box.' : '', at: 'fig-inside', see: 'Graph: SNPs inside and outside of genes' }]);
  },

  reads: c => c.G.filter(g => g.reads && (g.label === c.a || g.label === c.b)).flatMap(g => {
    const r = g.reads, l = g.label, j = c.p.reads[l], sum = j ? j.supported + j.contradicted + j.mixed + j.unclear : 0, good = power(1 - r.meanError, S.k), errors = r.qv === null ? 0 : g.length * power(10, -r.qv / 10);
    return [
      { q: `Are there enough reads for genome ${l}?`,
        a: `The mean depth is ${strong(fix(r.baseDepth, 1) + 'x')} (${many(r.reads, 'read')}). ${r.baseDepth >= LIMITS.goodDepth.value ? 'This is at least the recommended 50x.' : r.kmerDepth < 10 ? 'This is very low. The evidence of these reads is weak.' : 'This is below the recommended 50x.'}`,
        more: 'More reads make each answer more certain. They do not help against systematic errors. Reads of a second technology are the best test.', at: 'fig-depth', one: true, see: 'Graph: depth' },
      { q: `Does assembly ${l} fit its own reads?`,
        a: `${strong(pct(r.seen, 3))} of its different 21-mers are in the reads. ${r.qv === null ? 'No word is missing, so we found no sign of an error.' : `The quality value is ${strong(`QV ${fix(r.qv, 1)}`)}. This means about ${many(Math.max(1, Math.round(errors)), 'wrong base')} in ${num(g.length)} bases that the reads can show.`}`,
        more: 'A missing word can also come from a place that the reads do not cover.', at: 'fig-depth', one: true, see: 'Graph: depth' },
      { q: `Do the reads of genome ${l} support the differences?`,
        a: !j ? 'This pair does not align, so the reads cannot test a difference.' : sum ? `${strong(num(j.supported))} of ${many(sum, 'difference')} ${isAre(j.supported)} supported. ${j.contradicted ? `${strong(num(j.contradicted))} ${isAre(j.contradicted)} contradicted: here genome ${l} probably has an assembly error.` : `${strong('None')} is contradicted.`}` : 'There is no difference to test.',
        more: 'One set of reads tests one genome only. A real difference needs support from the reads of both genomes.', at: j ? 'fig-evidence' : 'fig-depth', see: j ? 'Graph: evidence of the reads' : 'Graph: depth' },
      { q: `Is there other DNA in the reads of genome ${l}?`,
        a: `${strong(pct(r.foundShare, 1))} of the 21-mers in the reads are also in the assembly. From the quality scores we expect that about ${pct(good, 1)} of them have no sequencing error. ${r.foundShare < good - 0.1 ? 'So there may be DNA in the sample that is not in the assembly.' : 'So there is no sign of much other DNA.'}`,
        more: 'The quality scores are estimates of the machine. So this is only a rough test.', at: 'fig-quality', one: true, see: 'Graph: quality of the reads' }];
  }),

  three: c => {
    const t = c.results.three, f = c.families(), names = c.pairNames, all = sumOf(Object.values(f));
    const value = k => c.results.pairs[k].ani ?? null, known = names.filter(k => value(k) !== null), aai = names.filter(k => c.results.pairs[k].aai !== null);
    const [close, how] = known.length ? [known.reduce((m, k) => (value(k) > value(m) ? k : m), known[0]), 'ANI'] : aai.length ? [aai.reduce((m, k) => (c.results.pairs[k].aai > c.results.pairs[m].aai ? k : m), aai[0]), 'AAI'] : [null, ''];
    const same = known.length === 3 && known.every(k => value(k) === value(known[0])), shown = k => `${k[0]} and ${k[1]}: ${how === 'ANI' ? (value(k) === null ? 'no ANI' : identityText(value(k))) : identityText(c.results.pairs[k].aai)}`;
    return [
      { q: 'Which genome is the odd one out?', a: c.oddOne(), more: t ? 'We count only the bases that align in all three genomes.' : '', at: t ? 'fig-three' : 'tab-triangle', see: t ? 'Graph: odd one out' : 'Table: the three pairs' },
      { q: 'Which two genomes are the closest?', a: close === null ? 'We cannot say. No pair has an ANI or an AAI.' : same ? `All three pairs have the same ANI: ${strong(identityText(value(known[0])))}.` : `Genomes ${strong(`${close[0]} and ${close[1]}`)}. ${how}: ${listOf(names.map(shown))}.`, more: 'The ANI looks only at the aligned part. Two genomes with high ANI can still have different genes.', at: 'tab-triangle', see: 'Table: the three pairs' },
      { q: 'How many SNPs belong to one genome alone?', a: t ? `At ${listOf([['A', t.oddA], ['B', t.oddB], ['C', t.oddC]].map(([l, v]) => `${strong(num(v))} places only genome ${l}`))} has another base. ${t.allDiffer ? `At ${many(t.allDiffer, 'place')} all three genomes differ.` : 'There is no place where all three genomes differ.'}` : 'We cannot count this for these three genomes. See the first answer.', more: 'A base that only one genome has is called a private allele.', at: t ? 'fig-private' : 'tab-triangle', see: t ? 'Graph: private SNPs along the genome' : 'Table: the three pairs' },
      { q: 'How many predicted proteins do all three genomes share?', a: all ? `${strong(num(f.ABC))} groups of matching proteins are in all three genomes. ${cap(listOf(['A', 'B', 'C'].map(l => `${num(f[l])} ${isAre(f[l])} only in genome ${l}`)))}.` : 'There are no predicted proteins.', more: 'The shared part is called the core genome. All groups together are the pan-genome. Three genomes give only a first idea of both.', at: 'fig-families', see: 'Graph: shared proteins' },
    ];
  },
};
