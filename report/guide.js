// guide.js - the Linux commands and the known limits that the report prints.
// The commands were run on B. subtilis 168 (A.fna) and natto BEST195 (B.fna) with: SeqKit 2.14.0,
// Mash (bioconda, December 2026), MUMmer 4.0.1, skani 0.4.0, FastANI 1.34, minimap2 2.31, BCFtools 1.24.

const LINUX = {
  size: ['# unzip first: gunzip -k genome.fna.gz', 'seqkit stats -a A.fna B.fna', '# length, GC content and GC skew (in %) of each contig, then in windows of 10,000 bases:', 'seqkit fx2tab -n -i -l -g -G A.fna', 'seqkit sliding -W 10000 -s 10000 A.fna | seqkit fx2tab -n -i -g -G'],
  kmers: ['mash sketch -k 21 -s 100000 -o AB A.fna B.fna', 'mash dist AB.msh AB.msh', '# columns: genome, genome, Mash distance, p-value, shared k-mers'],
  synteny: ['nucmer --maxmatch -p AB A.fna B.fna', 'delta-filter -1 AB.delta > AB.1delta', 'show-coords -THrcl AB.1delta', '# a line with start > end in B is on the other strand'],
  landscape: ['dnadiff -p AB A.fna B.fna', 'grep -E "AlignedBases|AvgIdentity|TotalSNPs|TotalIndels" AB.report', 'skani dist A.fna B.fna', 'fastANI -q A.fna -r B.fna -o AB.fastani', '# the windows of 1,000 bases with most SNPs (AB.vcf comes from level 6):',
    `bcftools query -i 'TYPE="snp"' -f '%CHROM\\t%POS\\n' AB.vcf | awk '{n[$1"\\t"int(($2-1)/1000)*1000+1]++} END {for (w in n) print w"\\t"n[w]}' | sort -k3,3nr | head`],
  events: ['# first run dnadiff (level 4), then:', 'show-diff -rH AB.1delta      # differences on genome A', 'show-diff -qH AB.1delta      # differences on genome B'],
  letters: ['minimap2 -cx asm20 --cs A.fna B.fna | sort -k6,6 -k8,8n > AB.paf', 'paftools.js call -l1000 -L1000 -f A.fna AB.paf > AB.vcf', 'bcftools norm -f A.fna AB.vcf | bcftools stats | grep -E "^(SN|TSTV|ST|IDD)"', '# SN: counts, TSTV: Ts/Tv ratio, ST: kinds of SNPs, IDD: indels by length', '# try asm5 and asm10 too, and compare the number of SNPs'],
  proteins: ['# this level has no single standard command. One common way:', '# 1. predict proteins with Prodigal   2. compare them with BLASTP or DIAMOND in both directions', '# 3. keep reciprocal best hits         4. take the mean identity'],
  reads: ['# we did not test commands for this level. Common tools: FastQC (quality), minimap2 or BWA (mapping),', '# samtools depth (depth), Merqury (quality value from k-mers)'],
};

const KNOWN_LIMITS = [
  '<b>Repeats.</b> In a long exact repeat, the true partner of a copy is not certain. We flag these SNPs and indels with "repeat".',
  '<b>Distant genomes.</b> Below 90% identity our ANI is too high, because only the similar parts align. Below 80%, or if less than 15% aligns, we give no ANI and no SNP list.',
  '<b>Contig ends.</b> A SNP in the last few bases of a contig, or at the start point of a circular genome, may not be listed. These bases are counted as not aligned.',
  '<b>Overlapping genes.</b> If a base is in two predicted genes, we give the effect on the longer one only.',
  '<b>The 80% rule.</b> A long stretch below 80% identity (for example 200 bases at 70%) is one "divergent" segment. A shorter one stays a group of SNPs and indels. The exact ends of such a segment depend on our settings.',
  '<b>Short inversions.</b> An inversion shorter than about 100 bases may be listed as a group of SNPs and indels, not as one inversion. Look for the note "close to another difference".',
  '<b>Genes are predictions.</b> We do not read annotation files (GFF or GenBank). Genes below 100 amino acids and RNA genes are missed. Start positions are uncertain.',
  '<b>Reads test known differences only.</b> They do not find new ones, and we do not map them. We tested this part with simulated reads only.',
  '<b>Plasmids.</b> A FASTA file does not say if a contig is a plasmid. We treat every contig as a possible circle when we compare start points.',
  '<b>Size.</b> At most 20 million bases per genome, and at most three genomes.',
  '<b>Tested on.</b> We tested this version on Linux. The same files must give the same result checksum on every system. If they do not, please tell us.',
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
