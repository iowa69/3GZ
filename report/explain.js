// explain.js - the "Explain this" text of every graph (EXPLAIN), and the questions and answers of every level (QUESTIONS).
//
// Fixed pattern, approved by the professor: what it shows, how to read it, what it cannot tell you, be careful.
// Rules: short sentences, one idea in each, the correct scientific term. Formulas belong in the Method box.
// The texts of the moving view (zoom) and of the SNP density are in zoom.js. c = { A, B: letters of the pair, p: the pair, bpPerPixel, n3: three genomes?, noun: what the UpSet graph counts, if not 21-mers }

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
      ['One bar longer than the other', 'one file has more DNA. One genome may have gained DNA, or the other one lost it. In a draft assembly, a piece may also be missing from the file.']],
    cannot: `It has no positions. It shows how much differs, not where. Level 4 shows where. SNPs are often too few to see at this scale, so the number is printed.`,
    careful: `High identity and a large coloured part can occur together. Always read the ANI and the aligned part together.` }),
  size: c => ({
    shows: `Each bar is one genome at true scale. Its colours show which parts have a partner in the ${c.n3 ? 'other genomes' : 'other genome'}. The partners come from the alignment of level 3. The line graph below each bar shows the GC content at the same places.`,
    read: [['Bars of different length', 'the genomes differ in size. The difference can be a plasmid, a phage or many small insertions.'],
      ['A light grey part', `this part aligns with ${c.n3 ? 'both other genomes' : 'the other genome'}.`], ...(c.n3 ? [['A dark grey part', 'this part aligns with only one of the other genomes. The text below the bar says which one.']] : []),
      ['A part in the genome colour', 'this part has no partner. It is extra DNA, or it is too different to align.'],
      ['A column that is only partly coloured', `one column is about ${c.bin} bases. The height of the colour is the part of these bases.`],
      ['A dip or a peak in GC', 'this region has another base composition. rRNA genes make such peaks. If the region also has no partner, it may be DNA from another source, for example a prophage.'],
      ['A vertical line through the bar', 'the end of a contig. Many lines mean a draft assembly.']],
    cannot: `It cannot show single SNPs. Two aligned parts can still have many different bases. Two unrelated genomes can also have equal size and equal GC.`,
    careful: `In a draft assembly the order of the contigs is not known. The GC line then has no true order either. A repeat with more copies in one genome can look like a part without a partner.` }),
  circle: c => ({
    shows: `One turn of the circle is genome ${c.A}, or its longest contig. We cut it into ${c.parts} equal parts of about ${c.bin} bases. Each ring shows one value for each part. Move the mouse over a part to read all its values. Click it to see the place in level 4.`,
    read: [['A gap in a ring "aligned with"', `the other genome has no partner for this part of ${c.A}.`],
      ['High plum bars', 'a region with many SNPs. If the bars are high on both sides of a gap, the region is variable.'],
      ['The GC skew changes from inside to outside, and back', 'these two places are usually the origin and the terminus of replication.'],
      ['Most genes on one strand in one half, and on the other strand in the other half', 'many genes point in the same direction as the replication.'],
      ['A gap where the GC content is also different', 'the DNA may come from another source, for example from a phage.']],
    cannot: `It cannot show exact values. The outer rings look larger than the inner rings, and curved bars are hard to compare. Use a graph with a straight line (level 4) or the exact numbers for this.`,
    careful: `The file does not prove that the DNA is a circle. We draw one, because most bacterial chromosomes are circular. Base 1 of the file is at the top. A part without a partner has no SNPs, so read the rings together.` }),
  kmers: c => ({
    shows: `We cut each genome into all its words of 21 bases. These are called k-mers. The bar shows which words are found in ${c.n3 ? 'all three genomes, in two, or in one only' : 'both genomes, or in one only'}.`,
    read: [['A long grey part', 'most words are shared. The genomes are very similar.'],
      ['A long coloured part', 'many words are found only in this genome.'],
      ['Half of the words shared', 'this does not mean 50% identity. One SNP changes up to 21 words. At 98% identity, about one third of the words of each genome are already different.']],
    cannot: `It cannot tell you why a word is missing. One SNP and a lost gene both remove words. It also has no positions.`,
    careful: `The word length is a choice. Shorter words match by chance. Longer words are lost more easily, because each one covers more SNPs.` }),
  mash: c => ({
    shows: `The horizontal axis is the identity that we measured by alignment (ANI). The vertical axis is the part of the k-mers that the two genomes share (the Jaccard index). The curve is the theory: it assumes that SNPs are the only difference. Each point is one pair of your genomes.`,
    read: [['The curve falls fast', 'a small loss of identity removes many shared k-mers.'],
      ['A point on the curve', 'SNPs alone can explain the lost k-mers. But extra DNA and clusters of SNPs can also cancel each other. Check the aligned part in level 3.'],
      ['A point below the curve', 'more k-mers are missing than SNPs can explain. At least one genome has DNA that the other one does not have.'],
      ['A point above the curve', 'fewer k-mers are missing. Many SNPs stand close together, so they change the same words.']],
    cannot: `It cannot tell you which DNA is missing. Levels 3 and 5 show that.`,
    careful: `Mash uses almost the same curve to estimate the identity. So if a point is below the curve, the Mash identity is lower than the ANI. A hollow point has no ANI. It is drawn at the Mash estimate.` }),
  dotplot: c => ({
    shows: `Genome ${c.A} is on the horizontal axis. Genome ${c.B} is on the vertical axis. Each line is a region that aligns between the two genomes.`,
    read: [['One unbroken diagonal', 'the two genomes have the same order. This is called synteny.'],
      ['A plum line that slopes against the grey lines', `the region is inverted in one genome.`],
      ['A plum line away from the grey lines', 'the region is in another place. This is called a translocation. A circle marks each plum line, because some are very short.'],
      ['All grey lines slope down', `the file of ${c.B} is written from the opposite strand. This is not an inversion.`],
      ['A gap', 'the region is missing in one genome, or it is too different to align.']],
    cannot: `It cannot show a SNP. One pixel covers many bases, in a bacterial genome often thousands. A perfect diagonal can still hide thousands of SNPs. Level 6 lists them.`,
    careful: `Most bacterial genomes are circular. The start point in the file is a choice. A jump in the line can come from this choice, not from biology. Repeats are not drawn, because their true partner is not certain.` }),
  identity: c => ({
    shows: `We cut the aligned part of genome ${c.A} into windows of 1,000 bases. For each window we calculate the identity. The bars show how many windows have each identity.`,
    read: [['One high bar at 100%', 'most windows have no SNP.'],
      ['One narrow hill', 'the windows are about equally different. This fits single mutations that add up over time.'],
      ['A long tail to the left, or two hills', 'some regions are much more different than others. This can come from recombination with another strain.']],
    cannot: `It cannot show regions that do not align. They have no identity value. So the two genomes look more similar here than they are.`,
    careful: `Windows with fewer than 500 aligned bases are left out. Their identity would be too uncertain.` }),
  kinds: c => ({
    shows: `Each bar is one kind of difference of 50 bases or more. Its length is the number of bases in all pieces of this kind. The text gives the bases and the number of pieces. All pairs have the same scale.`,
    read: [['"Extra"', 'the other genome has no partner for this DNA at this place. It can be DNA that only one genome has, or one more copy of a repeat.'],
      ['"Divergent" (white bar with a plum frame)', 'both genomes have DNA here, but it does not align at 80% identity. It is the same region after many changes, or two pieces that are not related.'],
      ['"Inverted" and "moved"', 'the DNA is in both genomes, but in another direction or at another place.']],
    cannot: `It cannot tell you if one genome gained the piece or the other one lost it. A third, more distant genome can help: DNA that this genome also has is probably older.`,
    careful: `One very large piece can make a long bar. Read the number of pieces, too. A block that is inverted and moved is counted once, as inverted.` }),
  events: c => ({
    shows: `Each mark is one difference of 50 bases or more. The horizontal axis is its size. This axis is logarithmic: each step is ten times larger. The marks have small steps up and down, so that they do not hide each other.`,
    read: [['Marks in the yellow band (700 to 2,500 bases)', 'this is the usual size of an insertion sequence (a small mobile element).'],
      ['Marks above 10,000 bases', 'large pieces, for example a prophage, a plasmid or a genomic island.'],
      ['Rings in the row "divergent"', 'both genomes have DNA here, but it does not align at 80% identity. It is the same region after many changes, or two pieces that are not related.']],
    cannot: `It cannot tell you what a piece is. The size alone is only a hint. Save the sequence (FASTA) and search it in a database.`,
    careful: `In a draft assembly, a missing piece may only be missing from the assembly. It may still be in the cell.` }),
  matrix: c => ({
    shows: `Each row is the base in genome ${c.A}. Each column is the base in genome ${c.B}. Each field gives the number of SNPs with this change, and its part of all SNPs of the pair. The colour compares this part with chance: 12 kinds of change, so 8.3% for each.`,
    read: [['Dark fields with a thick frame', 'transitions (A-G and C-T) are more frequent than by chance. This is normal for most bacteria.'],
      ['The table is about equal on both sides of the diagonal', 'the changes in the two directions balance each other. So the aligned parts of both genomes have the same base composition. This does not tell you which genome changed.'],
      ['One change is much higher than its opposite', 'the base composition of the two genomes moves apart, or one sample has damaged DNA or many errors of one kind.']],
    cannot: `It cannot tell you the direction of the change. "A to G" only means: A in genome ${c.A}, G in genome ${c.B}.`,
    careful: `The same colour can come from 3 SNPs or from 10,000 SNPs. With fewer than 100 SNPs, chance alone makes some fields dark. Read the number first.` }),
  indels: c => ({
    shows: `Each bar is a length of indels. Bars above the line are extra bases in genome ${c.B} (insertions). Bars below the line are extra bases in genome ${c.A} (deletions). The height is the part of all indels of the pair, so pairs with few and with many indels have the same scale.`,
    read: [['Many indels of 1 base', 'normal: short indels are the most frequent ones. Many of them are in runs of the same base. There, real mutations are frequent, and assembly errors too.'],
      ['Peaks at 3, 6, 9 and 12', 'lengths that keep the reading frame. Selection removes many other indels from genes, so such peaks are expected.']],
    cannot: `It cannot tell you if an indel is real. For that you need reads.`,
    careful: `In a repeat, an indel has several correct positions. We always report the left-most one. Another tool may report another position. Both are correct.` }),
  proteins: c => ({
    shows: `We predict the proteins of both genomes. Then we look for pairs: each protein must be the best match of the other one (reciprocal best hits). The height of a bar is the part of all pairs that have this identity, in percent. The mean of all pairs is the AAI.`,
    read: [['A very high grey bar at 100%', 'most proteins are the same in both genomes.'],
      ['A hill at 50-70%', 'the genomes are distant, but many proteins are still related.'],
      ['Few pairs', 'the two genomes share few genes, or the proteins are too different to find their partners.']],
    cannot: `It cannot tell you what a protein does. We do not use a database of functions.`,
    careful: `100% means: the aligned part is the same. If one protein is shorter, for example because of a new stop codon, the pair can still have 100%. The title line counts only the pairs that are the same from the first to the last amino acid. All genes are predicted open reading frames (ORFs) of 100 amino acids or more.` }),
  effects: c => ({
    shows: `Each bar is a type of effect on the predicted proteins of genome ${c.A}. Its length is the part of all SNPs and indels of the pair.`,
    read: [['Synonymous', 'the codon changes, but the amino acid stays the same.'],
      ['Missense', 'the amino acid changes.'],
      ['Stop gained or frameshift', 'the protein may become shorter, or its amino acids change from this place on.'],
      ['Gene cut or lost', 'a deletion removes the gene, or goes over one of its ends.'],
      ['Outside genes', 'no predicted gene is hit. Genes cover most of a bacterial genome, so by chance alone this part is small.']],
    cannot: `It cannot tell you if a change matters for the cell. We do not calculate dN/dS, because it misleads for closely related genomes.`,
    careful: `The effects use the genes that we predict in genome ${c.A}. Many frameshifts between close relatives are a warning sign: they may be assembly errors. Reads can test this.` }),
  change: c => ({
    shows: `Rows 1 to 3 use only the SNPs in codons: which part keeps the amino acid, changes it, or makes a stop codon. Rows 4 to 6 use only the indels in genes. So each group has its own 100%, and a pair with few differences has the same scale as a pair with many.`,
    read: [['Synonymous SNPs far above the dashed line', 'many SNPs that changed an amino acid were lost. Natural selection removes harmful changes, but this takes time.'],
      ['Synonymous SNPs near the dashed line', 'no sign of selection. The genomes may have separated a short time ago, or many SNPs may be errors.'],
      ['Many frameshifts, but few SNPs', 'a warning sign: indels of one base are typical errors of long-read assemblies.']],
    cannot: `It cannot tell you if one change is harmful, or which gene is under selection.`,
    careful: `A white bar comes from fewer than 20 SNPs or indels. Chance alone changes it a lot, so do not compare it. A few SNPs remove a stop codon, and a few indels make one. So the sum of three rows can be a little below 100%.` }),
  depth: c => ({
    shows: `We use only the 21-mers that occur once in the assembly. The horizontal axis is how many times such a 21-mer occurs in the reads. The vertical axis is how many 21-mers have this count.`,
    read: [['One clear hill', 'the reads cover the genome evenly. The top of the hill is the typical depth.'],
      ['A bar at zero', 'these parts of the assembly are not in the reads. They may be assembly errors, places with too few reads, or the reads come from another sample.'],
      ['A second hill at a lower depth', 'the sample may be a mixture of two strains. Or a plasmid has fewer copies than the chromosome.'],
      ['A second hill at a higher depth', 'a plasmid with several copies in each cell, or a repeat that the assembly joined into one copy.']],
    cannot: `It cannot find a sequence that is in the reads but missing in the assembly. For this, read the row "21-mers of the reads found in the assembly" in the table.`,
    careful: `The depth of 21-mers is lower than the depth of bases. A read of 150 bases has only 130 words of 21 bases, and one sequencing error changes up to 21 of them.` }),
  depthmap: c => ({
    shows: `The horizontal axis is the position in the genome. Each bar is one window. Its height is the median depth of the window, divided by the median of the whole genome. So 1x is the typical depth.`,
    read: [['A slow change from one side to the other', 'normal for cells that grow fast: the DNA near the origin of replication is copied first, so it has more reads.'],
      ['One window or contig at 2x or more', 'this DNA has more copies in the cell than in the file: a plasmid, a phage, or a repeat that the assembly joined.'],
      ['One contig far below 1x', 'it may be contamination, or a plasmid that only some of the cells have.'],
      ['A gap', 'this window has no 21-mer that occurs once in the assembly, for example in a long repeat.']],
    cannot: `It cannot show places that are missing in the assembly. The reads of such places have no position here.`,
    careful: `The depth of short reads also changes with the GC content. So a small difference has no meaning.` }),
  quality: c => ({
    shows: `The horizontal axis is the position in the read. The vertical axis is the mean quality score (Phred). A score of 20 means 1 error in 100 bases. A score of 30 means 1 error in 1,000.`,
    read: [['A flat line above 30', 'good reads.'], ['A line that falls at the end', 'normal for Illumina reads.'], ['A sudden drop', 'a problem during sequencing.']],
    cannot: `It cannot tell you if the reads come from the right organism.`,
    careful: `The machine estimates these scores. They are not a measurement of real errors.` }),
  evidence: c => ({
    shows: `At each difference, we ask the reads which allele they show. The bar counts the answers.`,
    read: [['Supported', 'the reads show the base of their own assembly. A random error is unlikely here. For a real difference, the reads of the other genome must support its base, too.'],
      ['Contradicted', 'the reads show the base of the other genome. This is probably an error in the assembly.'],
      ['Mixed', 'the reads show both bases. The sample may be a mixture, or the place is a repeat.'],
      ['Unclear', 'there are too few reads, or no k-mer is specific for this place.']],
    cannot: `It only tests the differences between the genomes. An error that both assemblies have stays hidden. The table "Places without support by reads" can show some of these errors.`,
    careful: `The reads of one genome test only this genome. And if the assembly was made from the same reads, it can have the systematic errors of these reads. Reads of a second technology are the best test.` }),
  three: c => ({
    shows: `We use only the positions where the three alignments agree. We call them the core. If two genomes have the same base and one has another base, this one is the odd one out. The bars count these positions.`,
    read: [['One long bar', 'most differences belong to this genome. The other two are closer to each other.'],
      ['Three equal bars', 'all three genomes are about equally distant.'],
      ['A short bar of one of the two close genomes', 'if the third genome separated first, this genome probably has the new base. The third genome then works as an outgroup.']],
    cannot: `For the longest bar, it cannot tell you which base is the older one. Either this genome changed, or the common ancestor of the other two did. For this you need a fourth, more distant genome.`,
    careful: `A SNP that only one genome has can also be an error in its assembly. This is important if a bar has only a few positions.` }),

  // ----- level 1 -----
  skew: c => ({
    shows: `The upper part of each graph shows the GC skew in windows: (G - C) / (G + C) on the strand that is in the file. A bar above the line means more G than C. The lower part is the cumulative GC skew. It adds up all the G and takes away all the C from the first base on.`,
    read: [['The lowest point of the cumulative line', 'here replication probably starts. This is the origin (ori). Many files begin at the origin. Then the lowest point is at the start or at the end of the line.'],
      ['The highest point of the cumulative line', 'here replication probably ends. This is the terminus (ter).'],
      ['The two points are about half a genome apart', 'this is normal. Two replication forks start at the origin, and they meet on the other side of the circle.'],
      ['A sudden kink in the line', 'the region may have been inverted or inserted, not long ago. A wrong join in the assembly makes the same picture.']],
    cannot: `It cannot prove where the origin is. It is a hint from base composition. The gene dnaA is often close to the origin, but we do not know gene names.`,
    careful: `In many bacteria the leading strand has more G than C. In some bacteria this signal is weak or missing. In a draft assembly the order of the contigs is not known, so we use the longest contig only.` }),
  nx: c => ({
    shows: `The contigs of each genome are sorted from long to short. Then we add their lengths, from left to right. The horizontal axis is the part of the assembly that we have reached, in percent. The vertical axis is the length of the contig at this point. It is logarithmic: each step is ten times longer.`,
    read: [['The value at 50%', 'this is the N50. Half of all bases are in contigs of this length or longer.'],
      ['A flat, high line', 'the assembly has few, long contigs.'],
      ['A line that falls early', 'the assembly has many short contigs.']],
    cannot: `It cannot tell you if the contigs are correct. A wrong join makes a contig longer, and the N50 better.`,
    careful: `Do not compare the N50 of genomes with very different sizes. Each curve uses the size of its own assembly.` }),
  genes: c => ({
    shows: `The predicted proteins are sorted by length. The horizontal axis is the length in amino acids. The vertical axis is the number of proteins.`,
    read: [['Bars of equal height for all genomes', 'the genomes have a similar set of predicted proteins.'],
      ['More short proteins in one genome', 'some of its genes may be broken into pieces, for example by frameshifts or by contig ends in the assembly.'],
      ['A long tail to the right', 'very long proteins. In some bacteria these are large enzymes that make antibiotics.']],
    cannot: `It cannot show genes below 100 amino acids. We do not predict them, because many short open reading frames occur by chance.`,
    careful: `These are open reading frames (ORFs), not confirmed genes. The start can be wrong, so a protein can be a little too long.` }),
  tetra: c => ({
    shows: `Each dot is one word of four bases (a tetranucleotide) and its reverse complement. The horizontal axis is its z-score in genome ${c.A}. The vertical axis is its z-score in genome ${c.B}. The z-score compares how often the word occurs with how often we expect it.`,
    read: [['Dots on the diagonal line', 'both genomes use this word in the same way.'],
      ['A dot far to the right and far up', 'the word is more frequent than expected in both genomes.'],
      ['A dot far to the left and far down', 'the word is rarer than expected in both genomes. Some of these words are targets of restriction enzymes.'],
      ['A wide cloud', 'the two genomes have a different "signature". They are probably not close relatives.']],
    cannot: `It cannot tell you if two strains are the same. Close relatives nearly always have the same signature, and some species that are not close relatives have a similar one.`,
    careful: `Long genomes give larger z-scores than short ones. So compare the shape of the cloud, not the size of the values. Below about 100,000 bases the scores are not certain.` }),
  // ----- level 2 -----
  upset: c => ({
    shows: `Each column is one group of ${c.noun || '21-mers'}. The filled dots below the column tell you which genomes have this group. The height of the bar is the size of the group. The bars on the left are the totals of each genome.`,
    read: [['The column with all dots filled is the highest', `the genomes share most of their ${c.noun || '21-mers'}.`],
      ['A high column with one filled dot', 'this genome has much that the others do not have.'],
      ['A high column with two filled dots', 'these two genomes are closer to each other than to the third one.']],
    cannot: c.noun ? `It cannot tell you what these proteins do. We do not use a database of functions.` : `It cannot tell you why a genome does not have a 21-mer. The reason can be a SNP, or a piece of DNA that is missing.`,
    careful: c.noun ? `Broken or wrongly predicted genes count as missing. In a draft assembly some genes are cut at the contig ends.` : `Each different 21-mer is counted once, even if it occurs many times in the genome.` }),
  methods: c => ({
    shows: `Each row is one pair of genomes. The horizontal axis is the identity in percent. Each symbol is one way to measure it: by alignment (ANI), or by shared 21-mers (Mash and containment).`,
    read: [['The three symbols are close together', 'the value does not depend on the method.'],
      ['Mash is much lower than ANI', 'one genome has DNA that the other one does not have. Mash reads this as more SNPs.'],
      ['Containment is higher than Mash', 'containment looks only at the genome with fewer words. So extra DNA in the other genome does not change it.']],
    cannot: `It cannot tell you which method is "right". They answer different questions. ANI uses only the DNA that aligns.`,
    careful: `The k-mer methods assume that the SNPs are spread evenly. If many SNPs are close together, they change fewer 21-mers. Then the k-mer identity is higher than the ANI.` }),
  // ----- level 3 -----
  map: c => ({
    shows: `Each thick bar is one genome at true scale. Each band joins a region of one genome with its partner in the genome below.${c.n3 ? ' Genome B is in the middle, so you can follow a region from A over B to C.' : ''}`,
    read: [['Bands that do not cross', 'the genomes have the same order.'],
      ['Plum bands', 'inverted or moved regions. An inverted band is twisted like an hourglass.'],
      ['White gaps between the bands', 'DNA without a partner. Level 5 lists these pieces.'],
      ['All bands lean to the same side', 'one genome has extra DNA before this place, or its file starts at another point of the circle.']],
    cannot: `It cannot show very short blocks. A block of 1,000 bases is thinner than one pixel.`,
    careful: `${c.drafts ? 'The order of the contigs in a draft assembly is not known. We sorted and turned them for this picture, so the map cannot show a real change between two contigs.' : 'Contigs are drawn in the order of the file. If a file has many contigs, this order is not biology.'} The tables always use the order and the positions of the file.` }),
  blocks: c => ({
    shows: `We sort the blocks into groups by length. Each row is one group of blocks. The bar is the number of aligned bases in these blocks. The text at its end gives the number of blocks and their part of all aligned bases.`,
    read: [['Most bases in blocks of 100,000 bases or more', 'the genomes are collinear over long distances.'],
      ['Many short blocks with few bases', 'small pieces between larger differences. They are frequent, but they hold little DNA.'],
      ['Most bases in short blocks', 'the order has changed often, or one assembly has many contigs.']],
    cannot: `It cannot tell you why a block ends. It can be a rearrangement, a large insertion, a region with many SNPs, or the end of a contig.`,
    careful: `The number of blocks depends on our settings. The part of the bases in long blocks changes much less.` }),
  // ----- level 4 -----
  poisson: c => ({
    shows: `We count the SNPs in each window of 1,000 bases. The bars show how many windows have this number of SNPs. The rings show how many windows we expect if chance alone places the SNPs. This is nearly a Poisson distribution.`,
    read: [['Bars and rings agree', 'chance alone can explain the pattern. This fits single mutations that add up over time.'],
      ['More windows without SNPs, and more windows with many SNPs than the rings', 'the SNPs are clustered.'],
      ['Index of dispersion near 1', 'no sign of clusters. The larger the index, the stronger the clusters. But the index also grows with the number of SNPs, so compare it only between pairs with a similar number of SNPs.']],
    cannot: `It cannot tell you the reason for the clusters. Recombination, different mutation rates, selection and wrong alignments all make clusters.`,
    careful: `Important genes change more slowly than others. This alone makes the SNPs uneven. So an index above 1 does not prove recombination.` }),
  spacing: c => ({
    shows: `For each SNP we measure the distance to the next SNP. The horizontal axis is this distance in bases. From 3 bases on, each group is twice as wide as the one before. The rings show what we expect if chance alone places the same number of SNPs.`,
    read: [['More pairs at short distances than expected', 'SNPs come in groups.'],
      ['More pairs at very long distances than expected', 'there are long stretches with few or no SNPs between the groups.'],
      ['Many pairs at a distance of 3, 6 or 9 bases', 'typical for genes: most SNPs that stay are at the third base of a codon.']],
    cannot: `It cannot tell you if the SNPs of a group came in one event or one by one.`,
    careful: `SNPs that stand side by side can also be one wrong alignment. Look at the zone "cluster" in level 6.` }),
  // ----- level 5 -----
  places: c => ({
    shows: `Each genome is one grey bar, and all bars have the same scale. The coloured parts of a bar are its pieces, at true size. Above the bar, each pin is one piece of 50 bases or more: its place, and its size. The height is logarithmic: each line is one hundred times larger than the line below.${c.n3 ? ' Pins are in one row if the same genomes differ at these places.' : ''}`,
    read: [['Pins over the whole genome', 'many separate events.'],
      ['High pins', 'large pieces. A prophage often has 10,000 to 50,000 bases.'],
      ['Many pins at one place', 'a region that changes often. In "More graphs and tables", one graph tests if chance alone can explain this.'],
      ...(c.n3 ? [['The same pins in two genomes', 'these two genomes have the piece, and the third one does not. This is one event, not two.']] : [])],
    cannot: `It cannot show which genome gained or lost the piece.${c.n3 ? ' If two genomes have a piece and the third does not, both explanations are possible.' : ''}`,
    careful: `In a draft assembly the contigs are drawn in the order of the file. Neighbours in the graph may not be neighbours in the cell.` }),
  clumps: c => ({
    shows: `If genome ${c.A} has n pieces, we cut it into n equal parts. So there is one piece for each part, on average. The bars show how many parts have no piece, one piece, two pieces, and so on. The dashed lines show the result if chance alone places the pieces.`,
    read: [['The bars agree with the dashed lines', 'chance alone can explain the places. Even then, about 37% of the parts have no piece.'],
      ['More empty parts, and more parts with 4 or more', 'the pieces sit close together. Some regions take up new DNA more often, for example near tRNA genes or prophages.'],
      ['Fewer empty parts', 'the pieces are spread more evenly than by chance. This is rare.']],
    cannot: `It cannot tell you why the pieces sit close together. One event can also give several pieces, if parts of the new DNA align.`,
    careful: `The test uses only the pieces that have a place in the first genome of the pair. With fewer than 20 pieces we do not judge: chance changes the picture too much.` }),
  sizes: c => ({
    shows: `The pieces are sorted into groups by size. The length of a bar is the number of pieces. The colours tell you which genome has the piece. A white bar with a plum frame means: both genomes have DNA here, but it does not align.`,
    read: [['Many pieces of 700 to 2,500 bases', 'this is the usual size of insertion sequences (IS). An IS is a short mobile element with one or two genes.'],
      ['Many of these pieces occur again in the same genome', 'many IS have several copies in a genome, so this is another hint.'],
      ['Many pieces below 200 bases', 'small insertions and deletions, for example another number of copies in a short tandem repeat.'],
      ['One colour has much longer bars', 'one genome has more extra pieces than the other one.']],
    cannot: `It cannot tell you that a piece is an insertion sequence. The size and the copies are only hints. Search the piece in the ISfinder database to be sure.`,
    careful: `Two events at the same place are counted as one piece. Then the piece looks larger than each event was.` }),
  // ----- level 6 -----
  classes: c => ({
    shows: `DNA has two strands. A change from C to T on one strand is a change from G to A on the other strand. So the 12 kinds of SNP make 6 classes. Each bar is the part of all SNPs of the pair. The dashed line is the part by chance alone. It depends on how many C:G and T:A pairs the genomes have.`,
    read: [['The two transition classes pass the dashed line', 'normal for most bacteria.'],
      ['C:G to T:A and T:A to C:G are about equal', 'the changes balance each other, so the GC content of the aligned parts is about the same.'],
      ['One class is much higher than its opposite', 'the aligned parts of the two genomes have a different GC content, or one sample had damaged DNA.']],
    cannot: `It cannot show the direction of evolution. "C:G to T:A" only means: C:G in genome ${c.A}, T:A in genome ${c.B}.`,
    careful: `A white bar comes from fewer than 100 SNPs. Then a difference between the bar and the dashed line can be chance.` }),
  codon: c => ({
    shows: `These are only the SNPs inside predicted genes of genome ${c.A}. The bars show at which place of the codon they are. By chance alone, each place has one third of the SNPs (dashed line).`,
    read: [['The third position is much higher', 'normal. Many changes at the third position keep the amino acid, so selection does not remove them.'],
      ['The three bars are about equal', 'no sign of selection. The genomes may have separated a short time ago, there may be too few SNPs, or many SNPs may be errors.'],
      ['The second position is the lowest', 'each change at the second position changes the amino acid (or makes a stop codon).']],
    cannot: `It cannot measure selection for a single gene. There are too few SNPs in one gene.`,
    careful: `If a SNP lies in two overlapping genes, we use the longer gene. A white bar comes from fewer than 50 SNPs: it changes a lot by chance.` }),
  reading: c => ({
    shows: `Each bar is a part of the indels: those with a length of 3, 6, 9 ... bases. These lengths keep the reading frame. We compare indels inside predicted genes with indels between genes.`,
    read: [['The bars inside genes are longer than the bars between genes', 'most frameshifts in genes were lost over time. This is a sign that the predicted genes are real.'],
      ['The bars are about equal', 'the lengths of the indels are the same inside and between genes. We see no sign of selection against frameshifts. Many may be assembly errors, or there are too few to see a pattern.'],
      ['The dashed line at one third', 'the value if all lengths were equally frequent. This is not the case: indels of one base are the most frequent. So compare the two bars with each other.']],
    cannot: `It cannot tell you if one indel is harmful. Two frameshifts close together can restore the reading frame.`,
    careful: `Many frameshifts in genes, together with many homopolymer indels, are typical for assemblies from older long reads.` }),
  zones: c => ({
    shows: `Each bar is one kind of place. Its length is the part of all SNPs and indels of the pair that are in such places. One difference can have more than one flag, so the bars can have a sum above 100%.`,
    read: [['Clear', 'we have no reason to doubt the call.'],
      ['Repeat', 'the same sequence occurs more than once. The call may compare two different copies.'],
      ['Contig end', 'the ends of contigs have more assembly errors.'],
      ['Homopolymer', 'the indel is in a run of equal bases. Real indels are frequent there, and sequencing errors too.'],
      ['Cluster', 'another difference is less than 21 bases away. The exact alignment is less certain here.']],
    cannot: `It cannot tell you which calls are wrong. A call in a difficult place can be correct.`,
    careful: `In distant genomes nearly all SNPs are in a cluster, because they are close together everywhere. Then this flag is not a warning.` }),
  // ----- level 7 -----
  track: c => ({
    shows: `Each dot is one protein pair. The horizontal axis is the place of the gene in genome ${c.A}. The vertical axis is the identity of the two proteins. The lines at the bottom mark genes without a partner in genome ${c.B}.`,
    read: [['Most dots at the top', 'most proteins are the same or nearly the same.'],
      ['A group of low dots at one place', 'a gene cluster that changes fast, or genes that came from another strain.'],
      ['Many lines side by side', 'an island of genes that genome ' + c.B + ' does not have, for example a prophage. Compare the place with the map of level 5.']],
    cannot: `It cannot tell you what the proteins do. Take the position from the table, and look at the annotation of the genome.`,
    careful: `A gene without a partner may still exist in genome ${c.B}. It may be broken, shorter than 100 amino acids, or cut at the end of a contig.` }),
  inside: c => ({
    shows: `We count the SNPs per 1,000 aligned bases, inside and outside of the predicted genes of genome ${c.A}. Then we divide by the mean of the pair. So the dashed line at 1 means: SNPs are spread evenly. The number at the bar is the real rate.`,
    read: [['Fewer SNPs inside genes', 'expected. Many mutations in genes are harmful, and they are lost over time.'],
      ['About equal, or more SNPs inside genes', 'the genomes may have separated a short time ago, or the DNA outside also changes slowly. RNA genes are often outside, and many of them change very slowly.'],
      ['White bars', 'the difference is smaller than 2 standard errors. Chance and clusters of SNPs can explain it.']],
    cannot: `It cannot tell you which genes are under selection.`,
    careful: `The DNA between genes also has important parts, for example promoters and RNA genes. We do not predict RNA genes, so rRNA genes are counted as "outside".` }),
  // ----- three genomes -----
  branch: c => ({
    shows: `Three genomes always have one common point. Each line goes from this point to one genome. The solid part is true to scale: its length is the number of changes per base of the core on this branch. The dotted part only leads to the name.`,
    read: [['One long line and two short ones', 'the genome with the long line is the most distant one.'],
      ['Three lines of similar length', 'no genome is special. They separated at about the same time, or they changed at different speeds.'],
      ['No solid line', 'this genome has the same bases as the common point, or the branch is too short to see. The number shows it.']],
    cannot: `It cannot tell you where the oldest ancestor was. This tree has no root. For a root you need a fourth, more distant genome.`,
    careful: `Three genomes have only one possible tree without a root. So this graph is not a result about their history. It is only another way to draw the three distances.` }),
  private: c => ({
    shows: `All three graphs use the positions of genome A. Each graph shows the places where only one genome has another base. If they are few, each line is one SNP. If they are many, a bar is the number of SNPs per 1,000 bases of the core.`,
    read: [['One graph is high everywhere', 'this genome is the most distant one.'],
      ['A peak in one graph only', 'only this genome differs here. It may have received DNA from another strain.'],
      ['Peaks at the same place in more graphs', 'this region changes fast in all genomes, or its alignment is difficult, for example in a repeat.'],
      ['An empty place in all graphs', 'the three genomes are the same here, or this place is not in the core. Level 1 shows which parts align.']],
    cannot: `It cannot show DNA that genome A does not have. For that, look at the pair B and C in level 5.`,
    careful: `"Only genome B differs" does not always mean that genome B has the new base. Genomes A and C may both have the new one. Click a line to see the bases in level 4.` }),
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
    const genes = G.map(g => [g, c.genes(g.label)]), few = genes.every(([, q]) => !q.lengths.length), tetra = c.pairNames.filter(k => (c.results.pairs[k].tetra ?? null) !== null);
    return [
      { q: 'How long are the genomes, and how big is the difference?',
        a: extra ? `${cap(listOf(G.map(g => `${name(g)} has ${strong(num(g.length))} bases`)))}. The longest one (${long.label}) has ${strong(many(extra, 'base'))} more than the shortest one (${short.label}). This is ${pct(extra / short.length)} of the length of genome ${short.label}.` : `All genomes have the same length: ${strong(num(long.length) + ' bases')}.`,
        more: 'The length does not tell you which sequence is extra. Level 5 lists the pieces.', at: 'fig-size', see: 'Graph: size, shared parts and GC content' },
      { q: 'Is each assembly complete, or is it in pieces?',
        a: `${cap(listOf(G.map(g => `${name(g)} has ${strong(many(g.contigs.length, 'contig'))}${g.contigs.length > 1 ? ` (N50: ${num(g.n50)} bases)` : ''}`)))}. ${unknown.length ? cap(listOf(unknown.map(g => `${name(g)} has ${many(g.unknown, 'unknown letter')} (N)`))) + '.' : 'There are no unknown letters (N).'}`,
        more: pieces.length ? 'In an assembly with many contigs, a missing gene may only be missing from the file.' : 'One contig fits a finished genome. But the file does not prove that the genome is complete.', at: pieces.length ? 'fig-nx' : 'tab-size', see: pieces.length ? 'Graph: contig lengths' : 'Table: size and composition' },
      { q: 'Do the genomes have the same base composition?',
        a: `The GC content is ${listOf(G.map(g => `${strong(c.gcText(g))} in ${name(g)}`))}. The largest difference is ${strong(fix(gcGap, gcGap && gcGap < 0.1 ? 3 : 2) + ' percentage points')}. ${gcGap <= LIMITS.gcSpecies.value ? 'This is inside the usual range for one species (about 1 point).' : 'This is more than the usual range for one species (about 1 point).'}`,
        more: `${tetra.length ? `The correlation of the tetranucleotides is ${listOf(tetra.map(k => `${strong(correlationText(c.results.pairs[k].tetra))}${c.three ? ` for ${k[0]} and ${k[1]}` : ''}`))}. ` : ''}A similar composition does not prove that genomes are related: unrelated genomes can have the same GC content.`, at: 'fig-tetra', see: 'Graph: tetranucleotides' },
      { q: 'How much of the sequence codes for proteins?',
        a: few ? 'We found no open reading frame of 100 amino acids or more.' : `Predicted genes cover ${listOf(genes.map(([g, q]) => `${strong(pct(q.covered / g.length, 1))} of ${name(g)}`))}. ${cap(listOf(genes.map(([g, q]) => `${name(g)} has ${many(g.orfs, 'predicted protein')}`)))}.`,
        more: 'We only count open reading frames of 100 amino acids or more. So the true part is usually a little higher. Most of the DNA of bacteria codes for proteins.', at: 'fig-genes', see: 'Graph: length of the proteins' },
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
        more: p.mash === null ? '' : p.jaccard < 0.01 ? 'With so few shared words, this identity is not reliable.' : 'The k-mer method needs no alignment. So it is a second, nearly independent check of the ANI.', at: 'fig-methods', see: 'Graph: identity by three methods' },
      { q: 'Do SNPs alone explain the missing words?',
        a: theory === null ? 'We cannot test this, because there is no ANI for this pair.' : p.jaccard === 1 ? 'No word is missing. Both genomes have exactly the same words.'
          : `If SNPs were the only difference, and if they were spread evenly, the Jaccard index would be ${strong(correlationText(theory))}. We measure ${strong(correlationText(p.jaccard))}. ${p.jaccard < 0.97 * theory ? 'So more words are missing: at least one genome has DNA that the other one does not have.' : p.jaccard > 1.03 * theory ? 'So more words are shared than expected: many SNPs are close together and change the same words.' : 'The two values are close.'}`,
        more: theory === null || p.jaccard === 1 ? '' : 'Two effects work against each other. Extra DNA lowers the index, and clusters of SNPs raise it. Level 4 shows the clusters, and level 5 the extra DNA.', at: 'fig-mash', see: 'Graph: Jaccard index against identity' },
      { q: 'Is one genome contained in the other one?',
        a: `${strong(pct(p.containA, 1))} of the words of genome ${a} are in genome ${b}, and ${strong(pct(p.containB, 1))} of the words of genome ${b} are in genome ${a}. ${high === 1 && Math.min(p.containA, p.containB) === 1 ? 'Both sets of words are the same.' : Math.min(p.containA, p.containB) >= 0.9 ? 'So the two genomes have almost the same words.' : high >= 0.95 && Math.min(p.containA, p.containB) < 0.7 ? `So nearly all of genome ${p.containA > p.containB ? a : b} is inside genome ${p.containA > p.containB ? b : a}.` : 'So no genome is simply a part of the other one.'}`,
        more: 'This is called containment. If the genomes have different sizes, it says more than the Jaccard index.', at: 'tab-kmers', see: 'Table: k-mers of each pair' },
      { q: 'Which genome has most words of its own?',
        a: own[1] && own[1] === next ? `No genome has most of them. Genomes ${listOf(c.G.filter(g => c.results.sharing[g.label] === own[1]).map(g => g.label))} have ${strong(num(own[1]))} own words each.` : own[1] ? `Genome ${own[0].label}: ${strong(num(own[1]))} of its words (${pct(own[1] / own[0].distinctKmers, 1)}) are in no other genome of this report.` : 'None. Every word is also in another genome.',
        more: 'These words come from SNPs, or from DNA that only this genome has.', at: 'fig-kmers', see: 'Graph: words of each genome' },
    ];
  },

  synteny: c => {
    const { p, a, b } = c, s = c.blocks(), d = c.detail, odd = d.blocks.filter(v => v.inverted || v.moved), oddBases = sumOf(odd.map(v => v.lengthA)), both = odd.filter(v => v.inverted && v.moved).length, free = c.pieces(), longest = [[a, free.filter(e => e.kind === `only ${a}` || e.kind === 'divergent')[0]], [b, free.filter(e => e.kind === `only ${b}`)[0]]].map(([l, e]) => [l, e]), other = Math.max(0, ...free.filter(e => e.kind === 'divergent').map(e => e.partner)), lone = longest[1][1]?.length || 0;
    const drafts = [a, b].filter(l => c.genome(l).contigs.length > 1), turned = p.notes.filter(n => n.code === 'reverse_strand'), shifted = p.notes.filter(n => n.code !== 'reverse_strand'), many3 = p.notes.length > 2;
    const lonely = [a, b].map((l, i) => { const list = c.partners()[i], poor = list.filter(q => q.aligned < 0.5 * q.length); return { l, all: list.length, poor: poor.length, bases: sumOf(poor.map(q => q.length)) }; }).filter(v => v.poor);
    if (!d.blocks.length) return [{ q: 'Which pieces of the two genomes belong together?', a: `None. We found no block that aligns between genome ${a} and genome ${b}.`, more: 'These two genomes are only very distantly related: their DNA has changed too much to align. Compare the proteins in level 7.', at: 'proteins', see: 'Level 7: proteins' }];
    return [
      { q: 'How much of each genome can be aligned?',
        a: `${strong(pct(p.afA, 1))} of genome ${a} and ${strong(pct(p.afB, 1))} of genome ${b}. These are ${num(p.alignedA)} pairs of bases in ${many(s.lengths.length, 'block')}.`,
        more: p.afA === 1 && p.afB === 1 ? '' : 'The part that does not align is missing in the other genome, or it is too different (below about 80% identity).', at: 'fig-dotplot', see: 'Graph: dot plot' },
      { q: 'Are the pieces in the same order and direction?',
        a: Math.max(p.afA, p.afB) < LIMITS.minAf.value ? `We cannot decide this, because only ${pct(Math.max(p.afA, p.afB), 1)} of the genomes aligns.` : odd.length ? `Not all. ${strong(many(p.inverted, 'block'))} ${isAre(p.inverted)} inverted and ${strong(many(p.moved, 'block'))} ${isAre(p.moved)} in another place${both ? ` (${num(both)} of them ${both === 1 ? 'is' : 'are'} both)` : ''}. Together they have ${many(oddBases, 'base')}. This is ${pct(oddBases / s.total, 1)} of the aligned bases.` : drafts.length ? `Yes. Inside each contig, all blocks have the same order and direction. The file does not tell the order of the ${drafts.map(l => `${num(c.genome(l).contigs.length)} contigs of genome ${l}`).join(' and the ')}.` : `Yes. ${s.lengths.length === 1 ? 'There is only one block, so nothing changed its place.' : `${s.lengths.length === 2 ? 'Both' : `All ${num(s.lengths.length)}`} blocks have the same order and direction in both genomes.`}`,
        more: odd.length ? 'A block in another place can also be one copy of a repeat, or a wrong join in one assembly.' : 'The same order is called synteny, or collinearity.', at: 'fig-map', see: 'Graph: map of the blocks' },
      { q: 'Are there a few long blocks, or many short ones?',
        a: s.lengths.length === 1 ? `One block holds everything: ${strong(many(s.total, 'base'))} of genome ${a}.` : `Half of the aligned bases are in ${strong(many(s.half, 'block'))}, and 90% are in ${strong(many(s.most, 'block'))}. The longest block has ${num(s.lengths[0])} bases (${pct(s.lengths[0] / s.total, 1)}).`,
        more: 'Long blocks mean that large parts of the chromosome stayed together.', at: 'fig-blocks', see: s.lengths.length === 1 ? 'Table: the longest blocks' : 'Graph: length of the blocks' },
      { q: 'Do the two files start at the same point, and on the same strand?',
        a: p.notes.length ? `Not everywhere. ${turned.length === 1 ? `Contig ${esc(cutText(turned[0].contigB, 40))} of genome ${b} is written from the opposite strand. ` : turned.length ? `${strong(many(turned.length, 'contig'))} of genome ${b} are written from the opposite strand. ` : ''}${shifted.length === 1 ? `Contig ${esc(cutText(shifted[0].contigA, 40))} of genome ${a} begins at base ${strong(num(shifted[0].firstBaseOfAInB))} of contig ${esc(cutText(shifted[0].contigB, 40))} of genome ${b}.` : shifted.length ? `${strong(many(shifted.length, 'contig'))} of genome ${a} begin at another point of their partner.` : ''}${many3 ? ' The table names every contig, its partner and its strand.' : ''}` : Math.max(p.afA, p.afB) < 0.5 ? `We cannot decide this, because only ${pct(Math.max(p.afA, p.afB), 1)} of the genomes aligns.` : 'Yes. We found no other start point and no other strand for the main contigs.',
        more: 'The start point of a circular genome, and the strand in the file, are choices. They are not biology.', at: many3 ? 'tab-partners' : 'fig-dotplot', see: many3 ? 'Table: each contig and its partner' : 'Graph: dot plot' },
      ...(drafts.length ? [{ q: 'Does every contig have a partner?',
        a: lonely.length ? lonely.map(v => `In genome ${v.l}, ${strong(`${num(v.poor)} of ${many(v.all, 'contig')}`)} ${v.poor === 1 ? 'is' : 'are'} less than half aligned with genome ${v.l === a ? b : a} (${many(v.bases, 'base')}).`).join(' ') : 'Yes. At least half of every contig aligns with the other genome.',
        more: lonely.length ? 'A contig without a partner can be a plasmid, extra DNA or contamination. Look at its GC content and its depth.' : '', at: 'tab-partners', see: 'Table: each contig and its partner' }] : []),
      { q: 'What is the longest part without a partner?',
        a: longest[0][1] || lone || other ? `In genome ${a}: ${longest[0][1] ? `${strong(many(longest[0][1].length, 'base'))} at position ${c.place(a, longest[0][1].start)}` : 'none of 50 bases or more'}. In genome ${b}: ${lone >= other && lone ? `${strong(many(lone, 'base'))} at position ${c.place(b, longest[1][1].start)}` : other ? `${strong(many(other, 'base'))}, where genome ${a} has other DNA` : 'none of 50 bases or more'}.` : `There is none of 50 bases or more. Each genome has a partner for nearly every part of the other one.`,
        more: 'Level 5 lists these pieces, with their genes.', at: 'fig-map', see: 'Graph: map of the blocks' },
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
        more: 'An index far above 1 means clusters. Recombination, selection, different mutation rates and wrong partners in repeats can all make clusters.', at: 'fig-poisson', see: 'Graph: observed and expected windows' },
      { q: 'Which window has the most SNPs?',
        a: top && top.snps === 1 ? `No window has more than ${strong('1 SNP')}. The first one with a SNP is from base ${strong(c.place(a, top.from))} to ${c.place(a, top.to - 1)} of genome ${a}.` : top ? `The window from base ${strong(c.place(a, top.from))} to ${c.place(a, top.to - 1)} of genome ${a}. It has ${strong(many(top.snps, 'SNP'))} in ${many(top.aligned, 'aligned base')}, an identity of ${identityText(100 - 100 * top.snps / top.aligned)}.` : 'None. No window has a SNP.',
        more: top ? 'The table lists the ten windows with most SNPs, and the genes in them.' : '', at: 'fig-density', see: 'Graph and table: SNPs along the genome' },
      { q: 'How close is one SNP to the next one?',
        a: g.gaps.length ? `The median distance is ${strong(many(near, 'base'))}. ${g.gaps.length >= 20 ? `If chance alone placed the SNPs, it would be about ${many(expected, 'base')}.` : ''}` : 'We cannot measure a distance, because no block has two SNPs.',
        more: g.gaps.length >= 20 ? 'A smaller median than expected means that many SNPs come in groups.' : '', at: 'fig-spacing', see: 'Graph: distance to the next SNP' },
      { q: 'What is the longest stretch without any difference?',
        a: g.free.length ? `${strong(many(g.free.length, 'base'))}, from position ${c.place(a, g.free.a)} of genome ${a}. In this stretch there is no SNP and no indel.` : 'There is none.',
        more: 'In genomes of one outbreak or one laboratory strain, such stretches are very long.', at: 'fig-zoom', see: 'The moving view' },
      { q: 'How many windows have no SNP at all?',
        a: s.count ? `${strong(num(s.none))} of ${many(s.count, 'window')} of 1,000 bases (${pct(s.none / s.count, 1)}). ${s.testable ? `If chance alone placed the SNPs, we would expect ${num(chanceWindows(s, 1)[0])}.` : ''}` : 'We cannot say. No window has 500 aligned bases or more.',
        more: 'Windows with fewer than 500 aligned bases are not counted. The other genome may not have this DNA.', at: 'fig-identity', see: 'Graph: identity of the windows' },
    ];
  },

  events: c => {
    const { p, a, b } = c, list = c.pieces(), only = l => list.filter(e => e.kind === `only ${l}`), both = [a, b].map(l => [l, only(l)]), div = list.filter(e => e.kind === 'divergent'), turned = list.filter(e => e.kind === 'inverted' || e.kind === 'moved');
    const again = c.mobile(a).again + c.mobile(b).again, extra = list.filter(e => e.kind.startsWith('only ')), own = extra.filter(e => e.gc !== null), unknown = extra.length - own.length, big = own[0], copies = own.filter(e => e.copy), is = own.filter(e => e.length >= IS_SIZE[0] && e.length <= IS_SIZE[1]), genes = l => sumOf(only(l).map(e => e.genes)), clumps = c.clumps();
    // the places where both genomes have other DNA, and the genes there
    const side = l => c.detail.segments[l === a ? 0 : 1].filter(s => s.kind === 'divergent' && s.length >= S.largeEvent), here = l => new Set(side(l).flatMap(s => c.genesIn(l, s.start, s.start + s.length, 0.5))), inA = here(a), inB = here(b), matched = c.detail.proteins.filter(q => inA.has(q.a) && inB.has(q.b)).length, wide = div[0], also = div.length ? ` At ${many(div.length, 'more place')}, both genomes have DNA that does not align. These places are not counted here.` : '';
    if (!list.length) return [
      { q: 'Are there extra, missing or moved pieces of 50 bases or more?', a: `${strong('No')}. The two genomes have the same pieces in the same order.`, more: 'Smaller insertions and deletions are in level 6.', at: 'letters', see: 'Level 6: SNPs and indels' },
      { q: 'Does one genome have genes that the other one does not have?', a: 'Not because of a large piece. But a small change can still break a gene.', more: '', at: 'proteins', see: 'Level 7: proteins' },
      { q: 'Can a piece be missing from both files?', a: 'Yes. If the same plasmid or repeat is missing from both assemblies, this comparison cannot see it.', more: 'The reads can give a hint: then many of their 21-mers are not in the assembly.', at: 'about', see: 'Limits' }];
    return [
      { q: 'How many pieces of 50 bases or more differ, and how much DNA is this?',
        a: `${cap(listOf(both.map(([l, q]) => `${strong(many(q.length, 'piece'))} (${bp(sumOf(q.map(e => e.length)))}) ${isAre(q.length)} only in genome ${l}`)))}. ${div.length ? `At ${strong(many(div.length, 'place'))} both genomes have DNA that does not align (${bp(sumOf(div.map(e => e.length)))} in ${a}, ${bp(sumOf(div.map(e => e.partner)))} in ${b}).` : ''}`,
        more: p.mode === 'proteins' ? 'Most pieces are in this list because the genomes do not align.' : 'We cannot say if one genome gained a piece, or if the other one lost it.', at: 'fig-events', see: 'Graph: pieces by kind' },
      { q: 'What is the largest piece that only one genome has?',
        a: `${big ? `${strong(many(big.length, 'base'))} in genome ${big.label}, at position ${c.place(big.label, big.start)}. It has ${strong(many(big.genes, 'predicted gene'))} and a GC content of ${fix(big.gc, 1)}% (whole genome: ${fix(c.genome(big.label).gc, 1)}%).` : 'There is none. No piece is found in one genome only.'}${wide ? ` The largest place where both genomes have DNA that does not align has ${num(wide.length)} bases in ${a} and ${num(wide.partner)} in ${b}.` : ''}`,
        more: big ? 'If the GC content of a piece is different from the rest of the genome, the piece may come from another organism, for example from a phage. This is a hint, not a proof.' : '', at: 'tab-events', see: 'Table: the largest pieces' },
      { q: 'Is the extra DNA unique, or is it another copy of something?',
        a: own.length && !copies.length ? `${strong('Unique')}. ${own.length === 1 ? 'The piece is' : `None of the ${num(own.length)} pieces is`} ${own.length === 1 ? 'not ' : ''}found elsewhere in the other genome (80% or more of the 21-mers).` : own.length ? `${strong(num(copies.length))} of the ${many(own.length, 'piece')} ${isAre(copies.length)} also found elsewhere in the other genome (80% or more of the 21-mers). ${own.length - copies.length ? `The other ${num(own.length - copies.length)} ${isAre(own.length - copies.length)} not.` : ''}` : 'There is no extra DNA of 50 bases or more in one genome.',
        more: `An extra copy is often an insertion sequence or an rRNA operon.${also}${unknown ? ` ${many(unknown, 'more piece')} ${unknown === 1 ? 'has' : 'have'} only unknown letters (N). ${unknown === 1 ? 'This is a gap' : 'These are gaps'} of the assembly, not extra DNA.` : ''}`, at: 'tab-events', see: 'Table: the largest pieces' },
      { q: 'Where both genomes have DNA that does not align: is it the same region, or another piece?',
        a: !div.length ? 'There is no such place of 50 bases or more.' : inA.size && inB.size ? `Genome ${a} has ${strong(many(inA.size, 'predicted gene'))} at ${div.length === 1 ? 'this place' : `these ${num(div.length)} places`}, and genome ${b} has ${strong(num(inB.size))}. Of the genes of ${a}, ${strong(num(matched))} ${matched === 1 ? 'has' : 'have'} a matching protein there. ${matched >= 0.5 * Math.min(inA.size, inB.size) ? 'So most of this DNA is probably the same region after many changes.' : matched ? 'So a part of this DNA is the same region after many changes, and other parts are pieces with other genes.' : 'So one genome probably has other genes here.'}` : 'We cannot say. There are too few predicted genes at these places.',
        more: div.length ? 'A region can change so much by many mutations, by recombination with a distant strain, or because one piece replaced another one.' : '', at: 'fig-events', see: 'Graph: pieces by kind' },
      ...(p.mode === 'proteins' ? [] : [{ q: 'Are the pieces spread evenly, or do they sit close together?',
        a: !clumps.n ? `Genome ${a} has no such piece.` : !clumps.testable ? `We cannot test this. ${many(clumps.n, 'piece')} ${isAre(clumps.n)} too few.` : `${clumps.close ? 'They sit close together.' : clumps.even ? 'They are spread more evenly than by chance.' : 'Chance alone could give this pattern.'} We cut genome ${a} into ${num(clumps.n)} equal parts, one for each piece. ${strong(num(clumps.seen[0]))} parts have no piece. By chance it would be about ${num(clumps.n * clumps.chance[0])}.`,
        more: clumps.testable && clumps.close ? 'Places that change often are called hotspots. Prophages and genomic islands often insert at the same places.' : '', at: 'fig-clumps', see: 'Graph: are the pieces spread by chance' }]),
      { q: 'How many predicted genes are in the extra pieces?',
        a: `${cap(listOf([a, b].map(l => `${strong(many(genes(l), 'predicted gene'))} ${isAre(genes(l))} in the pieces of genome ${l}`)))}.`,
        more: 'We count a gene if at least half of it is inside the piece.', at: 'fig-places', see: 'Graph: map of the pieces' },
      { q: 'Do some pieces have the size of an insertion sequence (IS)?',
        a: !own.length ? 'There is no extra piece of 50 bases or more in one genome.'
          : `${own.length === 1 ? `The only extra piece ${is.length ? 'has ' : 'is not in the range of '}` : `${is.length ? strong(num(is.length)) : 'None'} of the ${num(own.length)} extra pieces ${is.length > 1 ? 'have' : 'has'} `}700 to 2,500 bases. This is the usual size of an IS, a short mobile element.${is.length ? ` ${is.length === 1 ? `It ${again ? 'occurs' : 'does not occur'} again in its own genome.`
            : `${cap(listOf([a, b].filter(l => c.mobile(l).all).map(l => `${strong(num(c.mobile(l).again))} of the ${num(c.mobile(l).all)} from genome ${l}`)))} ${again === 1 ? 'occurs' : 'occur'} again in ${c.mobile(a).all && c.mobile(b).all ? 'their own genome' : 'this genome'}.`}` : ''}`,
        more: is.length ? 'An IS often has many copies in one genome. But size and copies do not prove it. Search the sequence in the ISfinder database.' + also : '', at: 'fig-sizes', see: 'Graph: size groups' },
      { q: 'Are there inverted or moved pieces?',
        a: turned.length ? `Yes: ${strong(many(turned.length, 'block'))} of 50 bases or more. The longest one has ${many(turned[0].length, 'base')}, at position ${c.place(a, turned[0].start)} of genome ${a}.` : c.detail.blocks.length ? 'No. All blocks have the same order and direction.' : 'We cannot say, because no block aligns.',
        more: turned.length ? 'Level 3 shows them in the dot plot.' : '', at: turned.length ? 'fig-map' : 'fig-dotplot', see: turned.length ? 'Graph: map of the blocks' : 'Graph: dot plot' },
    ];
  },

  letters: c => {
    const { p, a, b } = c;
    if (p.mode === 'proteins') return c.closed().slice(0, 1);       // level 4 has the two other questions
    const total = p.ins + p.del, q = c.changes(), best = [...c.classes()].sort((x, y) => y.count - x.count)[0], lost = p.snpsByChange, at = lost[4] + lost[7] + lost[8] + lost[11], gc = lost[1] + lost[2] + lost[13] + lost[14];
    const inGenes = q.frame.inside[0] + q.frame.inside[1], third = q.codon[2], most = q.codon.indexOf(Math.max(...q.codon)), tops = [0, 1, 2].filter(i => q.codon[i] === q.codon[most]), coding = sumOf(q.codon), hard = c.detail.variants.filter(v => v.zone & ~ZONE.cluster).length, small = c.detail.variants.length;
    if (!small) return [
      { q: 'How many SNPs and indels are there?', a: `${strong('None')}. We compared ${num(p.matches)} pairs of bases, one by one.`, more: 'The result is exact. We do not use a sample of the genome.', at: 'fig-ledger', see: 'Graph: every base, counted once' },
      { q: 'Does this prove that the two samples are the same?', a: 'No. It shows that the aligned parts of the two files are the same. An assembly can miss a plasmid, a repeat or a rare variant.', more: 'Look at the aligned part in level 3, too.', at: 'fig-dotplot', see: 'Graph: dot plot' },
      { q: 'Could both files have the same error?', a: `Yes. ${[a, b].some(l => c.genome(l).reads) ? 'The part "Reads" of this report can show some of these errors.' : 'Only the reads (FASTQ) can show this. There are no reads for this pair.'}`, more: '', at: 'about', see: 'Limits' }];
    return [
      { q: 'How many SNPs and indels are there?',
        a: `${strong(many(p.snps, 'SNP'))}, ${strong(many(p.ins, 'insertion'))} (${many(p.insBases, 'base')} only in ${b}) and ${strong(many(p.del, 'deletion'))} (${many(p.delBases, 'base')} only in ${a}).`,
        more: `"Insertion" and "deletion" only describe the second genome of a pair against the first one. They do not say what happened in evolution.`, at: 'tab-calls', see: 'Table: list of the differences' },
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
        a: `${strong(num(hard))} of ${many(small, 'SNP or indel', 'SNPs and indels')} of all sizes (${pct(hard / small, 1)}) ${isAre(hard)} in a repeat, near a contig end, or in a run of equal bases.`,
        more: 'A flag is a warning, not an error. The reads are the best way to test such a place.', at: 'fig-zones', see: 'Graph: how certain is each call' },
    ];
  },

  proteins: c => {
    const { p, a, b } = c, far = p.mode === 'proteins', same = c.sameProteins(), alone = [c.alone(0), c.alone(1)], lone = alone[0].list.length + alone[1].list.length, lost = alone[0].lost + alone[1].lost, q = far ? null : c.changes(), e = p.byEffect, inCodons = e[1] + e[2] + e[3] + e[4], silent = c.silent(), stops = q ? q.stops : 0, broken = q ? stops + e[6] + e[8] : 0, top = q ? c.changedGenes()[0] : null, inside = far ? null : c.inside();
    // what the reads say about exactly these changes
    const tested = broken ? [[a, 'readA'], [b, 'readB']].map(([l, key]) => [l, q.broken.filter(v => v.effect !== 4 && v[key] > 0)]).filter(x => x[1].length) : [], wrong = tested.filter(([l, list]) => list.some(v => v[l === a ? 'readA' : 'readB'] === 2));
    const evidence = !tested.length ? 'Without reads we cannot say if these changes are real or assembly errors.' : `${tested.map(([l, list]) => `The reads of genome ${l} support ${num(list.filter(v => v[l === a ? 'readA' : 'readB'] === 1).length)} of the ${num(list.length)} tested`).join('. ')}.${wrong.length ? ' If the reads contradict a change, it is probably an assembly error.' : ''}${tested.length === 1 ? ' The other genome was not tested.' : ''}`;
    if (!p.proteinsA && !p.proteinsB) return [{ q: 'How similar are the proteins?', a: 'We found no open reading frame of 100 amino acids or more in these genomes. So we cannot compare proteins.', more: 'The sequences may be too short for this level.', at: 'proteins', see: 'Level 7' }];
    const out = [
      { q: 'How similar are the proteins?',
        a: p.aai === null ? 'We found no pair of matching proteins.' : `The mean amino acid identity (AAI) of ${many(p.proteinPairs, 'pair')} is ${strong(identityText(p.aai))}. ${strong(num(same.whole))} pairs (${pct(same.whole / p.proteinPairs, 1)}) are exactly the same${same.part ? `. ${num(same.part)} more ${same.part === 1 ? 'pair has' : 'pairs have'} 100% identity, but one end is different` : ''}.`,
        more: `${p.ani != null && p.aai !== null && p.aai < p.ani && Math.min(p.afA, p.afB) < 0.95 ? 'Here the AAI is lower than the ANI. One reason: the AAI also counts genes whose DNA is too different to align. The ANI leaves this DNA out. ' : ''}Many changes in the DNA do not change the protein. So proteins still match when the DNA is too different to align, and this level works without an ANI.`, at: 'fig-proteins', see: 'Graph: identity of the protein pairs' },
      { q: 'How many proteins have no partner in the other genome?',
        a: `${cap(listOf([[a, alone[0], p.proteinsA], [b, alone[1], p.proteinsB]].map(([l, q2, n]) => `${strong(num(q2.list.length))} of ${num(n)} in genome ${l}`)))}. ${lone ? `${lost ? `For ${strong(num(lost))} of them, the DNA of the gene does not align either. ` : ''}${far || lost === lone ? '' : `For ${lost ? `the other ${num(lone - lost)}` : lone === 1 ? 'this gene' : `these ${num(lone)}`}, the DNA is there, but we found no pair: the gene is broken, too different, predicted in another way, or an extra copy.`}` : ''}`,
        more: 'A gene without a partner is not always a new gene. Check the DNA first.', at: 'tab-alone', see: 'Table: proteins without a partner' }];
    if (far) return out.concat([
      { q: 'Why is there no list of changed proteins?', a: c.closed()[0].a.replace(' Please read level 7 (proteins).', ''), more: '', at: 'fig-track', see: 'Graph: identity along the genome' }]);
    return out.concat([
      { q: 'Do the SNPs change the proteins?',
        a: inCodons ? `${strong(pct(e[1] / inCodons, 1))} of the SNPs in genes are synonymous: they keep the amino acid. ${strong(num(e[2]))} ${e[2] === 1 ? 'changes' : 'change'} an amino acid (missense). ${silent === null || silent === undefined ? '' : `Without selection, chance would give about ${pct(silent, 0)}.`}` : 'No SNP is inside a predicted gene.',
        more: !inCodons ? '' : inCodons < 20 ? 'With so few SNPs, the difference between the two values can be chance.' : silent !== null && e[1] / inCodons > silent + 2 * Math.sqrt(silent * (1 - silent) / inCodons) ? 'Many missense mutations are harmful, and natural selection removes them. So more synonymous SNPs than by chance are normal. The value for chance uses the codons of the genes, and the transitions and transversions that we counted.' : 'This is no sign of selection. The two genomes may have separated a short time ago, or some of the SNPs are errors.', at: 'fig-change', see: 'Graph: what the differences do to the proteins' },
      { q: 'How many genes may be broken?',
        a: broken ? `${cap(listOf([[stops, 'new stop codon'], [e[6], 'frameshift'], [e[8], 'deletion that cuts or removes a gene', 'deletions that cut or remove a gene']].filter(x => x[0]).map(x => strong(many(...x)))))}. ${broken === 1 ? 'It is' : 'They are'} in ${many(q.brokenGenes, 'predicted gene')}.` : `${strong('None')}. There is no new stop codon and no frameshift in a predicted gene.`,
        more: `${broken ? evidence + ' ' : ''}We look at the genes that we predict in the first genome of the pair. A gene that is already broken there is not counted.`, at: 'tab-broken', see: 'Table: genes that may be broken' },
      { q: 'Which gene has changed most?',
        a: top ? `Gene ${strong(num(top.i + 1))} at position ${c.place(a, top.start)}. It has ${strong(many(top.snps, 'SNP'))} and ${many(top.indels, 'indel')} in ${num(top.length)} bases (${fix(top.rate, 1)} per 1,000 bases).` : 'None. No predicted gene has a SNP or an indel.',
        more: !top ? '' : top.snps < 5 ? 'With so few changes in one gene, this can be chance.' : 'A gene with many SNPs may have come from another strain, or it may be under diversifying selection.', at: 'tab-changed', see: 'Table: genes with most changes' },
      { q: 'Do genes have fewer SNPs than the DNA between them?',
        a: !p.snps ? 'There is no SNP.' : inside.inBases && inside.outBases ? `${!inside.clear ? 'We see no clear difference.' : inside.inRate < inside.outRate ? 'Yes.' : 'No, they have more.'} Inside predicted genes there are ${strong(fix(inside.inRate, inside.digits))} SNPs per 1,000 aligned bases. Outside there are ${strong(fix(inside.outRate, inside.digits))}.` : 'We cannot compare them here.',
        more: p.snps ? 'Fewer SNPs in genes can be a sign of selection. But errors in repeats outside of genes, for example in rRNA genes, make the same picture.' : '', at: 'fig-inside', see: 'Graph: SNPs inside and outside of genes' }]);
  },

  // The reads: one line for each genome that has reads. The answers are the same for all pairs, so each question stands there one time.
  reads: c => {
    const list = c.G.filter(g => g.reads), each = f => list.map(g => (list.length > 1 || c.G.length > 1 ? `<span class="nowrap"><b>Genome ${g.label}:</b></span> ` : '') + f(g, g.reads, g.label)).join('<br>');
    const judged = l => c.pairNames.map(k => [k, c.results.pairs[k].reads?.[l]]).filter(q => q[1]), sum = j => j.supported + j.contradicted + j.mixed + j.unclear, good = r => power(1 - r.meanError, S.k);
    const odd = r => { const w = (r.depthTrack || []).filter(v => v !== null && r.kmerDepth > 0).map(v => v / r.kmerDepth); return [w.filter(v => v < 0.5).length, w.filter(v => v > 1.5).length, w.length]; };
    return [
      { q: 'Do the reads support the differences?',
        a: each((g, r, l) => { const j = judged(l); return !j.length ? 'its pairs do not align, so the reads cannot test a difference.' : !sumOf(j.map(q => sum(q[1]))) ? 'there is no difference to test.' : j.filter(q => sum(q[1])).map(([k, q]) => `${c.three ? `against ${k.replace(l, '')}, ` : ''}${strong(num(q.supported))} of ${many(sum(q), 'difference')} ${isAre(q.supported)} supported, and ${strong(num(q.contradicted))} ${isAre(q.contradicted)} contradicted`).join('; ') + '.'; }),
        more: 'Contradicted means that the reads show the base of the other genome. Then the assembly is probably wrong there. A real difference needs support from the reads of both genomes.', at: 'fig-evidence', see: 'Graph: evidence of the reads' },
      { q: 'Are there enough reads?',
        a: each((g, r) => `the mean depth is ${strong(fix(r.baseDepth, 1) + 'x')} (${many(r.reads, 'read')}). ${r.baseDepth >= LIMITS.goodDepth.value ? 'This is at least the recommended 50x.' : r.kmerDepth < 10 ? 'This is very low, so the evidence is weak.' : 'This is below the recommended 50x.'}`),
        more: 'More reads help against random errors. They do not help against systematic errors. Reads of a second technology are the best test.', at: 'tab-reads', see: 'Table: the reads in numbers' },
      { q: 'Does each assembly fit its own reads?',
        a: each((g, r) => `${strong(pct(r.seen, 3))} of its different 21-mers are in the reads. ${r.qv === null ? 'No word is missing, so we found no sign of an error.' : `The quality value is ${strong(`QV ${fix(r.qv, 1)}`)}. This means about ${many(Math.max(1, Math.round(g.length * power(10, -r.qv / 10))), 'wrong base')} in ${num(g.length)} bases.`}`),
        more: 'A missing word can also come from a place that the reads do not cover, for example the end of a contig. Then the QV is too low.', at: 'fig-depth', see: 'Graph: depth' },
      { q: 'Are there places in an assembly that no read supports?',
        a: each((g, r) => (r.unsupportedCount ? `${strong(many(r.unsupportedCount, 'place'))} with ${many(r.unsupportedBases, 'base')}. The longest one has ${many(r.unsupported[0].length, 'base')}.` : `${strong('none')}.`)),
        more: 'This also tests places where the genomes are the same. A wrong base, a wrong join, or a place without reads can be the reason.', at: 'tab-unsupported', see: 'Table: places without support' },
      { q: 'Is the depth the same along the genome?',
        a: each((g, r) => { const [low, high, n] = odd(r); return !n ? 'the depth is too low to test this.' : low + high ? `${strong(num(low))} of ${many(n, 'window')} ${isAre(low)} below half of the median, and ${strong(num(high))} ${isAre(high)} above 1.5 times the median.` : `yes. All ${many(n, 'window')} are between 0.5 and 1.5 times the median.`; }),
        more: 'A high window can be a plasmid, or a repeat that the assembly joined into one copy.', at: 'fig-depthmap', see: 'Graph: depth along the genome' },
      { q: 'Is there other DNA in the reads?',
        a: each((g, r) => `${strong(pct(r.foundShare, 1))} of the 21-mers in the reads are also in the assembly. From the quality scores we expect about ${pct(good(r), 1)}. ${r.foundShare < good(r) - 0.1 ? 'So there may be DNA in the sample that is not in the assembly.' : 'So there is no sign of much other DNA.'}`),
        more: 'The machine estimates the quality scores. So this is only a rough test.', at: 'fig-quality', see: 'Graph: quality of the reads' }];
  },

  three: c => {
    const t = c.results.three, f = c.families(), names = c.pairNames, all = sumOf(Object.values(f)), pair = k => c.results.pairs[k];
    const known = names.filter(k => pair(k).ani !== null), aai = names.filter(k => pair(k).aai !== null), [list, how] = known.length ? [known, 'ani'] : [aai, 'aai'], best = list.length ? Math.max(...list.map(k => pair(k)[how])) : 0, closest = list.filter(k => pair(k)[how] === best);
    const value = k => `${k[0]} and ${k[1]} ${how === 'aai' ? identityText(pair(k).aai) : pair(k).ani === null ? 'no ANI' : `${identityText(pair(k).ani)} (${['at least ' + pct(Math.min(pair(k).afA, pair(k).afB), 1)].map(q => q.replace('at least >', 'more than '))[0]} of each genome aligns)`}`;
    // The genome with more than half of the positions, as in conclusion.cpp. Only then the other two are clearly closer to each other.
    const odd = t ? ['A', 'B', 'C'].find(l => 2 * t['odd' + l] > t.oddA + t.oddB + t.oddC + t.allDiffer) : null, near = ['A', 'B', 'C'].filter(l => l !== odd), at = t ? 'fig-three' : 'tab-triangle', see = t ? 'Graph: which genome has another base' : 'Table: the three genomes';
    return [
      { q: 'Which genome is the odd one out?', a: c.oddOne(), more: t ? `We count only the core: ${num(t.core)} positions where the three alignments agree.` : '', at, see },
      { q: 'Can we say in which genome a base changed?',
        a: !t ? 'No. For this, all three genomes must align.' : !odd ? 'No. No genome is clearly the most distant one, so we have no outgroup.'
          : `For some positions. Genomes ${near[0]} and ${near[1]} are closer to each other than to ${odd}. If ${odd} separated first, it works as an outgroup: ${near.map(l => `${l} probably changed at the ${strong(many(t['odd' + l], 'position'))} where only ${l} differs`).join(', and ')}. At the ${strong(num(t['odd' + odd]))} positions where only ${odd} differs, we cannot say if ${odd} changed, or the ancestor of ${near[0]} and ${near[1]}.`,
        more: t && odd ? 'For these positions you need a fourth genome that is more distant than all three. And a few changes can also be errors in an assembly.' : '', at: t ? 'fig-branch' : 'tab-triangle', see: t ? 'Graph: distance from the common point' : 'Table: the three genomes' },
      { q: 'Which two genomes are the closest?', a: !list.length ? 'We cannot say. No pair has an ANI or an AAI.' : `${closest.length === 1 ? `Genomes ${strong(`${closest[0][0]} and ${closest[0][1]}`)}.` : closest.length === 3 ? 'All three pairs are equally close.' : `${listOf(closest.map(k => strong(`${k[0]} and ${k[1]}`)))} are equally close.`} ${how.toUpperCase()}: ${listOf(names.filter(k => how === 'ani' || pair(k).aai !== null).map(value))}.`, more: 'The ANI looks only at the aligned part. Two genomes with a high ANI can still have different genes.', at: 'tab-triangle', see: 'Table: the three genomes' },
      { q: 'How many SNPs belong to one genome alone?', a: t ? `Only genome A has another base at ${strong(many(t.oddA, 'position'))}, only genome B at ${strong(num(t.oddB))}, and only genome C at ${strong(num(t.oddC))}. ${t.allDiffer ? `At ${many(t.allDiffer, 'position')} all three genomes differ.` : 'There is no position where all three genomes differ.'}` : 'We cannot count this for these three genomes, because not all pairs align.', more: t ? 'A base that only one genome has is called a private allele.' : '', at: t ? 'fig-private' : 'tab-triangle', see: t ? 'Graph: private SNPs along the genome' : 'Table: the three genomes' },
      { q: 'How many predicted proteins do all three genomes share?', a: all ? `${strong(num(f.ABC))} of ${many(all, 'group')} of matching proteins (${pct(f.ABC / all, 1)}) are in all three genomes. ${cap(listOf(['A', 'B', 'C'].map(l => `${num(f[l])} ${isAre(f[l])} only in genome ${l}`)))}.` : 'There are no predicted proteins.', more: 'The shared genes are called the core genome. All groups together are the pan-genome. Three genomes give only a first idea of both.', at: 'fig-families', see: 'Graph: shared proteins' },
    ];
  },
};
