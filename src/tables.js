// tables.js - the lists as tab-separated text (TSV). The report and the command line use the same code.

const place = (genome, p) => { const i = contigAt(genome, Math.max(p, genome.contigs[0].start)), c = genome.contigs[i]; return [c.name, p - c.start + 1]; };

function variantAlleles(v, genomeA, genomeB, strand) {
  if (v.type === SNP) return [BASES[v.ref], BASES[v.alt]];
  if (v.type === DEL) return [letters(genomeA.seq, v.a, v.a + v.length), '-'];
  const inserted = genomeB.seq.slice(v.b, v.b + v.length);
  return ['-', letters(strand ? reverseComplement(inserted) : inserted, 0, v.length)];
}

function variantsTsv(name, pair, genomeA, genomeB) {
  const rows = ['pair\ta_contig\ta_pos\ttype\tref\talt\tlength\tb_contig\tb_pos\tstrand\tzone\ta_pos_last\torf\teffect\treads_a\treads_b'];
  for (const v of pair.variants) {
    const strand = pair.blocks[v.block].strand, [contigA, posA] = place(genomeA, v.a), [contigB, posB] = place(genomeB, v.b);
    rows.push([name, contigA, posA, TYPE_NAME[v.type], ...variantAlleles(v, genomeA, genomeB, strand), v.length, contigB, posB, strand ? '-' : '+', zoneText(v.zone),
      posA + v.last - v.a, v.orf >= 0 ? v.orf + 1 : '-', EFFECT[v.effect], VERDICT[v.readA || 0], VERDICT[v.readB || 0]].join('\t'));
  }
  return rows.join('\n') + '\n';
}

function blocksTsv(name, pair, genomeA, genomeB) {
  const rows = ['pair\tblock\ta_contig\ta_start\ta_end\tb_contig\tb_start\tb_end\tstrand\tmatches\tmismatches\tinverted\tmoved'];
  pair.blocks.forEach((x, i) => {
    const [contigA, startA] = place(genomeA, x.a), [contigB, startB] = place(genomeB, x.forwardB);
    rows.push([name, i + 1, contigA, startA, startA + x.lengthA - 1, contigB, startB, startB + x.lengthB - 1, x.strand ? '-' : '+', x.matches, x.mismatches, x.inverted ? 'yes' : 'no', x.moved ? 'yes' : 'no'].join('\t'));
  });
  return rows.join('\n') + '\n';
}

function segmentsTsv(name, pair, genomeA, genomeB) {
  const rows = ['pair\tgenome\tcontig\tstart\tend\tlength\tkind\tkmers_in_other_genome\trepeated'];
  pair.segments.forEach((list, side) => {
    const genome = side ? genomeB : genomeA;
    for (const s of list) {
      const [contig, start] = place(genome, s.start);
      rows.push([name, genome.label, contig, start, start + s.length - 1, s.length, s.kind, s.elsewhere === null ? '-' : s.elsewhere.toFixed(3), s.repeated.toFixed(3)].join('\t'));
    }
  });
  return rows.join('\n') + '\n';
}
