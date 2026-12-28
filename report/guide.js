// guide.js - the Linux commands, the values to compare them with, and the known limits that the report prints.
// The commands were run on B. subtilis 168 (A.fna) and natto BEST195 (B.fna) with: SeqKit 2.14.0, Mash 2.3, MUMmer 4.0.1, skani 0.4.0, FastANI 1.34,
// minimap2 2.31, BCFtools 1.24. Three genomes: 168, its second assembly and natto. Reads: tests/browser, with samtools 1.25.
// Proteins: Prodigal 2.6.3 with DIAMOND 2.2.1, and again without Prodigal with DIAMOND 2.1.8.

const LINUX = {
  size: ['# work on copies in your own folder, because some tools write files beside your FASTA file', '# unzip first: gunzip -k genome.fna.gz', 'seqkit stats -a A.fna B.fna', '# length, GC content and GC skew (in %) of each contig, then in windows of 10,000 bases:', 'seqkit fx2tab -n -i -l -g -G A.fna', 'seqkit sliding -W 10000 -s 10000 A.fna | seqkit fx2tab -n -i -g -G'],
  kmers: ['mash sketch -k 21 -s 100000 -o AB A.fna B.fna', 'mash dist AB.msh AB.msh', '# columns: genome, genome, Mash distance, p-value, shared k-mers'],
  synteny: ['nucmer --maxmatch -p AB A.fna B.fna', 'delta-filter -1 AB.delta > AB.1delta', 'show-coords -THrcl AB.1delta', '# a line with start > end in B is on the other strand'],
  landscape: ['dnadiff -p AB A.fna B.fna', 'grep -E "AlignedBases|AvgIdentity|TotalSNPs|TotalIndels" AB.report', '# there are two lines "AvgIdentity". The first one is for one-to-one alignments:', '# compare this one with the ANI of 3GZ', 'skani dist A.fna B.fna', 'fastANI -q A.fna -r B.fna -o AB.fastani', '# the windows of 1,000 bases with most SNPs (AB.vcf comes from level 6):',
    `bcftools query -i 'TYPE="snp"' -f '%CHROM\\t%POS\\n' AB.vcf | awk '{n[$1"\\t"int(($2-1)/1000)*1000+1]++} END {for (w in n) print w"\\t"n[w]}' | sort -k3,3nr | head`],
  events: ['# first run dnadiff (level 4), then:', 'show-diff -rH AB.1delta      # differences on genome A', 'show-diff -qH AB.1delta      # differences on genome B'],
  letters: ['minimap2 -cx asm20 --cs A.fna B.fna | sort -k6,6 -k8,8n > AB.paf', 'paftools.js call -l1000 -L1000 -f A.fna AB.paf > AB.vcf', 'bcftools norm -f A.fna AB.vcf | bcftools stats | grep -E "^(SN|TSTV|ST|IDD)"', '# SN: counts, TSTV: Ts/Tv ratio, ST: kinds of SNPs, IDD: indels by length', '# try asm5 and asm10 too, and compare the number of SNPs'],
  proteins: ['# there is no single standard for this level. One common way: predict proteins, then keep reciprocal best hits', 'for G in A B; do', '  prodigal -i $G.fna -a $G.faa -f gff -o $G.gff -q', "  sed 's/\\*$//' $G.faa | seqkit seq -m 100 > $G.100.faa      # proteins of 100 amino acids or more", '  diamond makedb --in $G.100.faa -d $G', 'done',
    "F='qseqid sseqid pident length qcovhsp scovhsp bitscore'", 'diamond blastp -q A.100.faa -d B -o AB.tsv --very-sensitive -k 1 -f 6 $F', 'diamond blastp -q B.100.faa -d A -o BA.tsv --very-sensitive -k 1 -f 6 $F',
    "awk 'NR==FNR {best[$1]=$2; next} best[$2]==$1 && $3>=30 && ($5>=70 || $6>=70) {n++; sum+=$3; same+=($3==100)} END {print n, sum/n, same}' BA.tsv AB.tsv", '# three numbers: protein pairs, mean identity (AAI), pairs with 100% identity'],
  reads: ['# short reads (Illumina). The same for genome B', 'seqkit stats -a a.fastq.gz', 'minimap2 -ax sr A.fna a.fastq.gz | samtools sort -o A.bam', 'samtools index A.bam', 'samtools coverage A.bam      # column "meandepth"', '# places where the reads show another base than their own assembly:', 'bcftools mpileup -f A.fna A.bam | bcftools call --ploidy 1 -mv | bcftools view -H', '# other tools: FastQC (quality of the reads), Merqury (quality value from k-mers)'],
  three: ['# first make AB.vcf, AB.paf, AC.vcf and AC.paf with the commands of level 6. Then:', 'for P in AB AC; do', '  bcftools view -v snps -Oz -o $P.vcf.gz $P.vcf; bcftools index $P.vcf.gz', '  cut -f6,8,9 $P.paf > $P.bed      # the aligned parts of genome A', 'done',
    '# only A differs: the same SNP in both lists', "bcftools isec -n=2 -w1 -c none AB.vcf.gz AC.vcf.gz | grep -vc '^#'", '# only B differs: a SNP of the first list, but no SNP against C', 'bcftools isec -C -c all -w1 AB.vcf.gz AC.vcf.gz | bcftools view -H -T AC.bed | wc -l', '# only C differs', 'bcftools isec -C -c all -w1 AC.vcf.gz AB.vcf.gz | bcftools view -H -T AB.bed | wc -l'],
};

// "Check your own work": the output of these commands, and the value of 3GZ for the same thing.
// Each row: [what to read, why another value is normal, value for one genome g, or null, value for one pair (p, k), or null]. c = { results, D, events }
const CHECKS = {
  size: () => [['seqkit stats: sum_len', 'must be equal', g => num(g.length)], ['seqkit stats: N50', 'must be equal', g => num(g.n50)], ['seqkit stats: GC(%)', 'equal, if there are no unknown letters (N)', g => fix(g.gc)]],
  kmers: () => [['mash dist: column 3', 'Mash takes a sample of the k-mers. 3GZ uses all of them', null, p => (p.mash === null ? 'not defined' : p.mash.toFixed(5))], ['mash dist: column 5, as a number between 0 and 1', 'this is the Jaccard index of the sample', null, p => correlationText(p.jaccard)]],
  synteny: () => [['show-coords: number of lines', 'nucmer ends an alignment at a long gap, so it gives more and shorter blocks', null, p => many(p.blocks, 'block')], ['show-coords: lines with start > end in the second genome', 'if a whole file is written from the other strand, nearly all lines look like this', null, p => `${num(p.inverted)} inverted`]],
  landscape: () => [['AB.report: AlignedBases', 'other rules for the end of an alignment', null, (p, k) => `${pct(p.afA)} of ${k[0]}<br>${pct(p.afB)} of ${k[1]}`], ['AB.report: AvgIdentity, first line', 'dnadiff counts each base in an indel as an error. Our ANI counts SNPs only', null, p => identityText(p.ani)],
    ['skani: ANI, and fastANI: column 3', 'skani estimates the ANI from k-mers. FastANI cuts one genome into fragments of 3,000 bases', null, p => identityText(p.ani)]],
  events: () => [['show-diff: lines "GAP" with 50 or more in column 5', 'MUMmer also counts repeats here, and it cuts a region into more pieces', null, (p, k, c) => `${num(c.events(k).filter(e => e.kind === 'only ' + k[0] || e.kind === 'divergent').length)} pieces of ${k[0]}`]],
  letters: () => [['bcftools stats: number of SNPs', 'minimap2 with asm20 also aligns regions that we call divergent', null, p => num(p.snps)], ['bcftools stats: number of indels', 'the same reason. One tool can also write one long indel where another tool writes two short ones', null, p => num(p.ins + p.del)], ['bcftools stats: TSTV, ratio in column 5', '', null, p => (p.transversions ? fix(p.transitions / p.transversions) : 'no transversion')],
    ['AB.report of dnadiff: TotalSNPs', 'dnadiff leaves out SNPs in repeats', null, p => num(p.snps)], ['AB.report of dnadiff: TotalIndels', 'dnadiff counts the bases, not the indels. And nucmer ends an alignment at a long gap. So compare it only with the bases in our indels below 50 bases', null, (p, k, c) => `${many(sumOf(c.D(k).variants.filter(v => v.type !== SNP && v.length < S.largeEvent).map(v => v.length)), 'base')}<br>in ${many(c.D(k).variants.filter(v => v.type !== SNP && v.length < S.largeEvent).length, 'indel')}`]],
  proteins: () => [['awk: number 1, the protein pairs', 'Prodigal predicts other start points and a few other genes', null, p => num(p.proteinPairs)], ['awk: number 2, the AAI', '-k 1 keeps one best hit. If two hits are equal, the choice can differ', null, p => (p.aai === null ? 'not available' : identityText(p.aai))], ['awk: number 3, pairs with 100% identity', '100% over the aligned part. The two proteins can still have different lengths', null, p => num(p.proteinsIdentical)]],
  reads: () => [['samtools coverage: meandepth', '3GZ divides all bases of the reads by the genome length. samtools counts only the reads that map', g => (g.reads ? `${fix(g.reads.baseDepth, 1)}x` : '')], ['bcftools view: number of lines', 'bcftools looks at the whole assembly. 3GZ tests only the differences between two genomes', null, (p, k) => [...k].filter(l => p.reads?.[l]).map(l => `${num(p.reads[l].contradicted)} contradicted in ${l}`).join('<br>') || 'not tested']],
  three: c => (c.results.three ? [['bcftools isec: the three counts', 'the commands do not check if the three alignments agree. So a few more positions are usual, most of them in repeats', g => num(c.results.three['odd' + g.label])]] : []),
};

const KNOWN_LIMITS = [
  '<b>Repeats.</b> In a long exact repeat, the true partner of a copy is not certain. We flag these SNPs and indels with "repeat".',
  '<b>Distant genomes.</b> Below 90% identity our ANI is too high, because only the similar parts align. Below 80%, or if less than 15% aligns, we give no ANI and no SNP list.',
  ...(S.unknownRun ? [`<b>Assembly gaps.</b> At a run of ${S.unknownRun} or more unknown letters (N), nobody knows which bases stand there, and often not how many. So an indel or a piece at such a gap is not counted as a difference.`] : []),
  '<b>Contig ends.</b> A SNP in the last few bases of a contig, or at the start point of a circular genome, may not be listed. These bases are counted as not aligned.',
  '<b>The 80% rule.</b> A long stretch below 80% identity (for example 200 bases at 70%) is one "divergent" segment. A shorter one stays a group of SNPs and indels. The exact ends of such a segment depend on our settings.',
  '<b>Short inversions.</b> An inversion shorter than about 100 bases may be listed as a group of SNPs and indels, not as one inversion. Look for the note "close to another difference".',
  '<b>Genes are predictions.</b> We do not read annotation files (GFF or GenBank). Genes below 100 amino acids and RNA genes are missed. Start positions are uncertain.',
  '<b>Genetic code.</b> We use genetic code 11, the code of most bacteria. In bacteria with another code, for example Mycoplasma (code 4), many proteins are cut at a wrong stop codon. 3GZ warns if it finds signs of this.',
  '<b>Overlapping genes.</b> If a base is in two predicted genes, we give the effect on the longer one only.',
  '<b>Reads.</b> We do not map them. They test the differences between the genomes, and they show places of an assembly that no read supports. We tested this part with simulated reads only.',
  '<b>Reasons.</b> 3GZ knows no gene names and no database. So it cannot prove a reason. It lists the facts for and against each one.',
  '<b>Plasmids.</b> A FASTA file does not say if a contig is a plasmid. We treat every contig as a possible circle when we compare start points.',
  '<b>Size.</b> At most 20 million bases per genome, and at most three genomes.',
  // LEAD: please check this entry before each release. It must say only what was really tested. The second sentence is true until the new version has run on these systems.
  '<b>Tested on.</b> The version before this one ran on Windows 11 (ARM), Windows Server 2025, macOS on Apple Silicon and Intel, and Ubuntu 24.04 and 26.04. This version is not tested on all these systems yet. The same files must give the same result checksum on every system. If they do not, please tell us.',
];

// Sources of the methods that only the report uses: [citation, DOI, what it is used for]
const EXTRA_SOURCES = {
  viver2024:    ['Viver et al. 2024, Nature Communications', '10.1038/s41467-023-44622-z', 'one strain: ANI above 99.99%, and more than 99.0% shared genes'],
  lobry1996:    ['Lobry 1996, Molecular Biology and Evolution', '10.1093/oxfordjournals.molbev.a025626', 'GC skew changes at the origin and the terminus of replication'],
  grigoriev1998:['Grigoriev 1998, Nucleic Acids Research', '10.1093/nar/26.10.2286', 'cumulative skew diagrams'],
  rocha2004:    ['Rocha 2004, Microbiology', '10.1099/mic.0.26974-0', 'genes and the leading strand'],
  lex2014:      ['Lex et al. 2014, IEEE Transactions on Visualization and Computer Graphics', '10.1109/TVCG.2014.2346248', 'the UpSet graph'],
  fisher1922:   ['Fisher, Thornton & Mackenzie 1922, Annals of Applied Biology', '10.1111/j.1744-7348.1922.tb05962.x', 'index of dispersion for counts'],
  mahillon1998: ['Mahillon & Chandler 1998, Microbiology and Molecular Biology Reviews', '10.1128/MMBR.62.3.725-774.1998', 'insertion sequences and their sizes'],
  hershberg2010:['Hershberg & Petrov 2010, PLoS Genetics', '10.1371/journal.pgen.1001115', 'mutation in bacteria is biased towards A and T'],
  nei1986:      ['Nei & Gojobori 1986, Molecular Biology and Evolution', '10.1093/oxfordjournals.molbev.a040410', 'counting synonymous and nonsynonymous changes'],
  rocha2006:    ['Rocha et al. 2006, Journal of Theoretical Biology', '10.1016/j.jtbi.2005.08.037', 'why dN/dS misleads for closely related genomes'],
};
