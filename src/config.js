// config.js - every setting and every limit used by 3GZ, in one place.
//
// Each entry says where its value comes from:
//   "published"  the value, or the reason for it, is in the cited paper
//   "tool"       the default of a well-known tool; we copied it so results can be compared
//   "ours"       our own engineering choice; the tests show what it does

const PROGRAM = '3GZ', FULL_NAME = '3GZ - Trio Genome Zoom';
const VERSION = '1.0.0';

const SETTINGS = {
  k:               { value: 21,      origin: 'published', why: 'k-mer length. At 21 a random match between two bacterial genomes is rare.', source: 'ondov2016' },
  chainGap:        { value: 20000,   origin: 'ours',      why: 'Largest gap (bp) between two exact matches in one chain. It must be longer than an rRNA operon (about 5,000 bp). Otherwise a repeat breaks the chain, and its copies can get the wrong partner.' },
  lookBack:        { value: 100,     origin: 'ours',      why: 'A match can continue a chain from one of this many matches before it.' },
  minBlock:        { value: 65,      origin: 'tool',      why: 'Smallest chain: at least this many bases in exact matches (nucmer default, -c 65). A block can be shorter, because divergent stretches are cut out later.', source: 'marcais2018' },
  stitchGap:       { value: 100000,  origin: 'ours',      why: 'Two neighbouring blocks in the same order are joined if the gap between them is at most this long (bp).' },
  match:           { value: 2,       origin: 'tool',      why: 'Alignment score for a match (BLASTN default).', source: 'camacho2009' },
  mismatch:        { value: -3,      origin: 'tool',      why: 'Alignment score for a mismatch (BLASTN default).', source: 'camacho2009' },
  gapOpen:         { value: 5,       origin: 'tool',      why: 'Cost to open a gap (BLASTN default).', source: 'camacho2009' },
  gapExtend:       { value: 2,       origin: 'tool',      why: 'Cost for each base in a gap (BLASTN default).', source: 'camacho2009' },
  breakIdentity:   { value: 0.80,    origin: 'published', why: 'A stretch below this identity is called "divergent", not a list of SNPs. ANI methods are only meant for 80-100%.', source: 'jain2018' },
  breakScore:      { value: 100,     origin: 'ours',      why: 'How bad a divergent stretch must be (match +1, mismatch -4): for example 200 bp at 70% identity.' },
  endMismatch:     { value: 8,       origin: 'ours',      why: 'Past the last exact match, a mismatch costs 8 (match +2). The score then only grows above 80% identity.' },
  endGapOpen:      { value: 8,       origin: 'ours',      why: 'Cost to open a gap past the last exact match.' },
  endWindow:       { value: 300,     origin: 'ours',      why: 'Past the last exact match we align in steps of this many bases.' },
  splitCells:      { value: 250000,  origin: 'ours',      why: 'If the table of a gap is larger than this, we first look for local 21-mers inside the gap.' },
  maxCells:        { value: 1000000, origin: 'ours',      why: 'Largest table for one exact gap alignment. Larger gaps are split at local 21-mers; if there are none, the gap is a divergent segment.' },
  searchRounds:    { value: 20,      origin: 'ours',      why: 'We search again inside the gaps of the blocks until nothing new is found, at most this many times.' },
  sharedCopies:    { value: 0.80,    origin: 'ours',      why: 'If the genomes do not align, but one contains at least this part of the 21-mers of the other, the sequence is there in several copies.' },
  endZone:         { value: 100,     origin: 'ours',      why: 'A variant this close (bp) to a contig end is flagged "contig_end".' },
  homopolymer:     { value: 6,       origin: 'ours',      why: 'An indel in a run of at least this many equal bases is flagged "homopolymer".' },
  largeEvent:      { value: 50,      origin: 'ours',      why: 'Indels and segments of at least this size (bp) are listed as structural events.' },
  copyShare:       { value: 0.80,    origin: 'ours',      why: 'A segment is "also found elsewhere" if at least this part of its 21-mers is in the other genome.' },
  pairedSize:      { value: 0.50,    origin: 'ours',      why: 'Two facing segments are one "divergent" event if the shorter one has at least this part of the longer one.' },
  minOrf:          { value: 100,     origin: 'ours',      why: 'Shortest open reading frame (amino acids) that we use as a predicted protein.' },
  orfOverlap:      { value: 60,      origin: 'ours',      why: 'Largest overlap (bp) allowed between two predicted genes. An overlap below 10% of the gene is also allowed.' },
  protCandidates:  { value: 4,       origin: 'ours',      why: 'At most this many candidates are aligned for each protein: those with most shared words of 4 amino acids (at least 2, and at least a quarter of the best candidate).' },
  protGapOpen:     { value: 11,      origin: 'tool',      why: 'Cost to open a gap in a protein alignment (BLASTP default).', source: 'camacho2009' },
  protGapExtend:   { value: 1,       origin: 'tool',      why: 'Cost for each amino acid in a gap (BLASTP default).', source: 'camacho2009' },
  protIdentity:    { value: 0.30,    origin: 'published', why: 'Smallest protein identity for a pair of matching proteins.', source: 'rost1999' },
  protCoverage:    { value: 0.70,    origin: 'published', why: 'The alignment must cover this part of the shorter protein.', source: 'luo2014' },
  protBand:        { value: 40,      origin: 'ours',      why: 'Proteins are aligned within 40 positions of the diagonal that has most shared words.' },
  minGenome:       { value: 1000,    origin: 'ours',      why: 'Smallest number of known bases in a genome file.' },
  maxGenome:       { value: 20000000,origin: 'ours',      why: 'Largest genome (bases). 3GZ is made for bacteria and archaea.' },
  readDepthCap:    { value: 60,      origin: 'ours',      why: 'Reads are used until this depth, then we stop. More depth does not change the answer much.' },
  minReadSupport:  { value: 3,       origin: 'ours',      why: 'An allele needs at least this many reads, and at least 10% of the median depth.' },
};
const S = Object.fromEntries(Object.entries(SETTINGS).map(([name, entry]) => [name, entry.value]));

// Limits used to interpret the numbers. They are conventions from papers, not laws of nature.
const LIMITS = {
  speciesAni:   { value: 95,   text: 'Two genomes of one species usually have ANI of 95-96% or more.', source: 'richter2009', critic: 'murray2021' },
  gapLow:       { value: 83,   text: 'Different species usually have ANI below 83%. Few pairs fall between 83% and 95%.', source: 'jain2018', critic: 'murray2021' },
  strainAni:    { value: 99.99,text: 'A proposed limit for "the same strain". It is a proposal, not a rule.', source: 'rodriguez2024' },
  lettersAni:   { value: 90,   text: 'Below 90% identity, ANI from MUMmer-type alignments becomes unreliable.', source: 'yoon2017' },
  minAni:       { value: 80,   text: 'Nucleotide ANI is only meant for pairs of about 80-100%.', source: 'jain2018' },
  minAf:        { value: 0.15, text: 'If less than 15% aligns in both genomes, ANI is not reported.', source: 'shaw2023' },
  gcSpecies:    { value: 1,    text: 'Within one species, GC content differs by at most about 1 percentage point. A small difference proves nothing.', source: 'meier2014' },
  tetra:        { value: 0.99, text: 'Tetranucleotide correlation above 0.99 supports one species, but only together with ANI.', source: 'richter2009' },
  genusAai:     { value: 65,   text: 'AAI for one genus is often above about 65%. The value changes between families.', source: 'riesco2024' },
  goodDepth:    { value: 50,   text: 'Recommended read depth for a genome assembly: 50x or more.', source: 'riesco2024' },
};

const SOURCES = {
  ondov2016:    ['Ondov et al. 2016, Genome Biology', '10.1186/s13059-016-0997-x'],
  marcais2018:  ['Marcais et al. 2018, PLoS Comput Biol (MUMmer4)', '10.1371/journal.pcbi.1005944'],
  camacho2009:  ['Camacho et al. 2009, BMC Bioinformatics (BLAST+)', '10.1186/1471-2105-10-421'],
  gotoh1982:    ['Gotoh 1982, J Mol Biol', '10.1016/0022-2836(82)90398-9'],
  tan2015:      ['Tan et al. 2015, Bioinformatics (indel normalisation)', '10.1093/bioinformatics/btv112'],
  teeling2004:  ['Teeling et al. 2004, BMC Bioinformatics', '10.1186/1471-2105-5-163'],
  richter2009:  ['Richter & Rossello-Mora 2009, PNAS', '10.1073/pnas.0906412106'],
  goris2007:    ['Goris et al. 2007, IJSEM', '10.1099/ijs.0.64483-0'],
  jain2018:     ['Jain et al. 2018, Nature Communications (FastANI)', '10.1038/s41467-018-07641-9'],
  murray2021:   ['Murray et al. 2021, Nature Communications', '10.1038/s41467-021-24128-2'],
  rodriguez2024:['Rodriguez-R et al. 2024, mBio', '10.1128/mbio.02696-23'],
  yoon2017:     ['Yoon et al. 2017, Antonie van Leeuwenhoek', '10.1007/s10482-017-0844-4'],
  shaw2023:     ['Shaw & Yu 2023, Nature Methods (skani)', '10.1038/s41592-023-02018-3'],
  meier2014:    ['Meier-Kolthoff et al. 2014, IJSEM', '10.1099/ijs.0.056994-0'],
  riesco2024:   ['Riesco & Trujillo 2024, IJSEM', '10.1099/ijsem.0.006300'],
  rost1999:     ['Rost 1999, Protein Engineering', '10.1093/protein/12.2.85'],
  luo2014:      ['Luo et al. 2014, Nucleic Acids Research', '10.1093/nar/gku169'],
  rhie2020:     ['Rhie et al. 2020, Genome Biology (Merqury)', '10.1186/s13059-020-02134-9'],
  rocap2003:    ['Rocap et al. 2003, Nature', '10.1038/nature01947'],
  fitch1967:    ['Fitch & Margoliash 1967, Science', '10.1126/science.155.3760.279'],
};

// An input problem that we can explain to the user. Everything else is a bug.
class InputError extends Error {}
