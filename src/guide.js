// guide.js - the Linux commands and the known limits that the report prints.
// The commands were run on B. subtilis 168 (A.fna) and natto BEST195 (B.fna) with: SeqKit 2.14.0,
// Mash (bioconda, December 2026), MUMmer 4.0.1, skani 0.4.0, FastANI 1.34, minimap2 2.31, BCFtools 1.24.

const LINUX = {
  size: ['# unzip first: gunzip -k genome.fna.gz', 'seqkit stats -a A.fna B.fna'],
  kmers: ['mash sketch -k 21 -s 100000 -o AB A.fna B.fna', 'mash dist AB.msh AB.msh', '# columns: genome, genome, Mash distance, p-value, shared k-mers'],
  synteny: ['nucmer --maxmatch -p AB A.fna B.fna', 'delta-filter -1 AB.delta > AB.1delta', 'show-coords -THrcl AB.1delta', '# a line with start > end in B is on the other strand'],
  landscape: ['dnadiff -p AB A.fna B.fna', 'grep -E "AlignedBases|AvgIdentity|TotalSNPs|TotalIndels" AB.report', 'skani dist A.fna B.fna', 'fastANI -q A.fna -r B.fna -o AB.fastani'],
  events: ['# first run dnadiff (level 4), then:', 'show-diff -rH AB.1delta      # differences on genome A', 'show-diff -qH AB.1delta      # differences on genome B'],
  letters: ['minimap2 -cx asm20 --cs A.fna B.fna | sort -k6,6 -k8,8n > AB.paf', 'paftools.js call -l1000 -L1000 -f A.fna AB.paf > AB.vcf', 'bcftools norm -f A.fna AB.vcf | bcftools stats | grep "^SN"', '# try asm5 and asm10 too, and compare the number of SNPs'],
  proteins: ['# this level has no single standard command. One common way:', '# 1. predict proteins with Prodigal   2. compare them with BLASTP or DIAMOND in both directions', '# 3. keep reciprocal best hits         4. take the mean identity'],
  reads: ['# we did not test commands for this level. Common tools: FastQC (quality), minimap2 or BWA (mapping),', '# samtools depth (depth), Merqury (quality value from k-mers)'],
};

const KNOWN_LIMITS = [
  '<b>Repeats.</b> In a long exact repeat, the true partner of a copy is not certain. We flag these SNPs and indels with "repeat".',
  '<b>Distant genomes.</b> Below 90% identity our ANI is too high, because only the similar parts align. Below 80%, or if less than 15% aligns, we give no ANI and no SNP list.',
  '<b>Contig ends.</b> A SNP in the last few bases of a contig, or at the start point of a circular genome, may not be listed. These bases are counted as not aligned.',
  '<b>Overlapping genes.</b> If a base is in two predicted genes, we give the effect on the longer one only.',
  '<b>The 80% rule.</b> A stretch below 80% identity is one "divergent" segment. The exact ends of such a segment depend on our settings.',
  '<b>Genes are predictions.</b> We do not read annotation files (GFF or GenBank). Genes below 100 amino acids and RNA genes are missed. Start positions are uncertain.',
  '<b>Reads test known differences only.</b> They do not find new ones, and we do not map them. We tested this part with simulated reads only.',
  '<b>Plasmids.</b> A FASTA file does not say if a contig is a plasmid. We treat every contig as a possible circle when we compare start points.',
  '<b>Size.</b> At most 20 million bases per genome, and at most three genomes.',
  '<b>Tested on.</b> Linux only, with Chrome 151, Firefox 157, WebKitGTK 2.52 and Node.js 20. All four gave the same result checksum. It is written for Windows and Mac too, but nobody has tested it there yet.',
];
