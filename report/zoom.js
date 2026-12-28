// zoom.js - level 4: one moving view, from the whole genome down to one codon, with all genomes in rows.
//
// The "base line" is one genome (A, if the others align with it). Every row is drawn along it, so there is only one coordinate: the column.
// column = position in the base line + the extra bases that other genomes have before it. The view is { u, w }: its middle and its width in columns.
// A "site" is one difference in the base line, with all genomes that take part. The chain below the view explains the chosen site.
// Other parts open a place with R.openPlace("AB", position): the position is a base of the first genome of the pair.
EXPLAIN.zoom = c => ({
  shows: `The view flies from the whole genome to one codon. Each row is one genome. All rows follow the positions of one genome, usually genome A. The yellow band marks the same place in all rows. The thin bar at the top is always the whole genome, and its yellow frame shows which part you see.`,
  read: [['A mark in one row only', c.n3 ? 'only this genome is different here, and the other two agree.' : 'this genome has bases that the other one does not have.'],
    [c.n3 ? 'A mark in two or three rows' : 'A mark in both rows', c.n3 ? 'these genomes differ from each other, and no third genome can show which one is unusual.' : 'the two genomes differ here. Two genomes cannot show which one changed.'],
    ['A filled circle, an empty circle', 'a SNP that changes a protein, and a SNP that does not. A triangle is an indel. A square is a piece of 50 bases or more.'],
    ['Plum bars instead of single marks', 'there are too many differences for single marks. The height is the number of differences per 1,000 bases.'],
    ['A letter that changes its shape', 'a transversion. A transition keeps its shape: a square stays a square (A, G), and a circle stays a circle (C, T).'],
    ['Arrows below the letters', 'codons and amino acids. The tip shows the direction of reading. Each genome is read with its own bases, in its own predicted gene. A thin line means: no gene is read here, for example after a new stop codon. An arrow with a plum frame has another amino acid.']],
  cannot: `It cannot tell you the cause of a difference. "Possible why" gives reasons that fit this place. A reason that fits is not a proof.`,
  careful: `One place is not typical for the whole genome. 3GZ chooses the first place with points: one point each for a place without a warning, a changed protein, a SNP${c.n3 ? ', a difference that only one genome has, and a genome that is not the most distant one' : ''}. If places have the same points, 3GZ takes the first one that all genomes read in the same reading frame.` });
EXPLAIN.density = c => ({
  shows: `The horizontal axis is the position in the first genome of the pair, here genome ${c.A}. The height is the number of SNPs per 1,000 aligned bases. If a pair has few SNPs, each line is one SNP. The numbers mark the windows with most SNPs, ten at most. The table "Windows with most SNPs" has the same numbers.`,
  read: [['Low bars everywhere', 'the SNPs are spread over the genome.'], ['High, narrow peaks', 'SNPs in clusters. Recombination with another strain is one possible reason.'],
    ['Several numbers at the same place', 'one long region with many SNPs, for example a gene cluster of the cell surface.']],
  cannot: `It cannot tell you the reason for a peak. Look at the genes in the table, and fly to the place in the moving view.`,
  careful: `Only windows with 500 aligned bases or more can be in the list. A region that does not align at all is even more different. Look for it in level 5.` });

const CALM_MOTION = typeof matchMedia === 'undefined' ? { matches: true } : matchMedia('(prefers-reduced-motion: reduce)');
// The number of entries of a sorted list that are not larger than v
const upTo = (list, v) => { let lo = 0, hi = list.length; while (lo < hi) { const mid = lo + hi >> 1; if (list[mid] <= v) lo = mid + 1; else hi = mid; } return lo; };
// The smoothest way between two views (van Wijk and Nuij 2003): it goes up, moves, and goes down. length = the way that the eye travels.
function smoothWay(from, to) {
  const rho = Math.SQRT2, d = to.u - from.u, D = Math.abs(d);
  if (D < 1e-3 * Math.min(from.w, to.w)) { const all = Math.log(to.w / from.w); return { length: Math.abs(all) / rho, at: t => ({ u: from.u + d * t, w: from.w * Math.exp(all * t) }) }; }
  const b = (w, sign) => (to.w * to.w - from.w * from.w + sign * 4 * d * d) / (2 * w * 2 * D), r0 = -Math.asinh(b(from.w, 1)), r1 = -Math.asinh(b(to.w, -1)), length = (r1 - r0) / rho;
  return { length, at: t => { const s = rho * t * length + r0; return { u: from.u + Math.sign(d) * from.w / 2 * (Math.cosh(r0) * Math.tanh(s) - Math.sinh(r0)), w: from.w * Math.cosh(r0) / Math.cosh(s) }; } };
}

PARTS.landscape = R => {
  const { results, G, labels, three, pairNames, openPairs, genome, seqOf, orfsOf, P, D, isOpen, badge, once, spread, gaps, events, atGap, indelsOf, genesIn, geneNames, windowPlace, topWindows, snpRate, rateText,
    span, xOf, where, cell, goTo, goMark, cite, farWords, density, rateTip, highest, poissonRows, toggle, saveTable,
    noGraph, panel, none, together, forEqual, pairTables, wideTable, explain, method, section, fastaButton, listenFasta } = R;
  const pairOf = (l, m) => (l < m ? l + m : m + l), others = l => labels.filter(m => m !== l && isOpen(pairOf(l, m)));
  const HOME = [...labels].sort((x, y) => others(y).length - others(x).length || (x < y ? -1 : 1))[0];       // the usual base line
  const EXTRA = 1, MISSING = 2, LOST = 3, OWN = 4, DIVERGENT = 5, TURNED = 6, MOVED = 7;                    // kinds of sites; 0 = SNP. EXTRA = another genome has more bases, MISSING = the base line has more bases
  const GAP = -1, OFF = -2;                                                                              // no base inside a block, no partner at all
  // The genome that alone has more than half of the positions where the three genomes do not agree: the most distant one. The same rule as in the engine.
  const distant = (() => { const t = results.three; if (!t) return ''; const all = t.oddA + t.oddB + t.oddC + t.allDiffer; return labels.find(l => 2 * t['odd' + l] > all) || ''; })();

  // ----- the base line and its columns -----
  const lineOf = ref => once('line ' + ref, () => {
    const line = { ref, near: others(ref), rows: {}, seq: seqOf(ref).seq, size: span(ref) }, extra = new Map();
    for (const l of line.near) {
      const k = pairOf(ref, l), first = k[0] === ref, end = seqOf(k[1]).seq.length - 1, runs = [], more = new Map();
      // runs = stretches without a gap: base r + i of the base line stands against base o + i of the other genome (or o + n - 1 - i, if it is turned)
      eachRun(D(k), indelsOf(k), (a, b, n, block) => { const low = block.strand ? end - b - n + 1 : b; runs.push(first ? { r: a, o: low, n, turn: block.strand, block } : { r: low, o: a, n, turn: block.strand, block }); });
      runs.sort((x, y) => x.r - y.r);
      const list = D(k).variants.map(v => {
        if (v.type === SNP) return { k, l, v, kind: 0, r: first ? v.a : v.b, o: first ? v.b : v.a, n: 1 };
        const mine = (v.type === DEL) === first;             // the base line has the extra bases
        if (mine) return { k, l, v, kind: MISSING, r: first ? v.a : v.b, o: first ? v.b : v.a, n: v.length };
        const q = { k, l, v, kind: EXTRA, r: first ? v.a : v.b - (D(k).blocks[v.block].strand ? 1 : 0), o: first ? v.b : v.a, n: v.length, turn: D(k).blocks[v.block].strand };
        more.set(q.r, q); extra.set(q.r, Math.max(extra.get(q.r) || 0, q.n));
        return q;
      });
      line.rows[l] = { k, runs, starts: Int32Array.from(runs, q => q.r), list, more };
    }
    line.at = Int32Array.from([...extra.keys()].sort((x, y) => x - y)); line.wide = Int32Array.from(line.at, r => extra.get(r));
    line.sum = [0]; line.wide.forEach((n, i) => line.sum.push(line.sum[i] + n));
    line.from = Int32Array.from(line.at, (r, i) => r + line.sum[i]);                                       // the column of the base before each group of extra columns
    line.column = p => p + line.sum[upTo(line.at, p - 1)];
    line.base = u => { const i = upTo(line.from, u - 1); return i && u <= line.from[i - 1] + line.wide[i - 1] ? { p: line.at[i - 1], j: u - line.from[i - 1] } : { p: u - line.sum[i], j: 0 }; };
    line.total = line.column(line.size);
    return line;
  });
  const runAt = (line, l, p) => { const q = line.rows[l], i = upTo(q.starts, p) - 1; return { run: q.runs[i], next: q.runs[i + 1], inside: i >= 0 && p < q.runs[i].r + q.runs[i].n }; };
  const partner = (run, p) => (run.turn ? run.o + run.n - 1 - (p - run.r) : run.o + p - run.r);
  const seen = (l, x, turn) => { const c = seqOf(l).seq[x]; return turn && c < 4 ? 3 - c : c; };
  // Genome l in one column: { code, x, turn, block }. code = 0 to 3 (ACGT on the strand of the base line), 4 = unknown, GAP or OFF. x = its own position.
  function look(line, l, p, j = 0) {
    if (l === line.ref) return j ? { code: GAP } : { code: line.seq[p] > 4 ? OFF : line.seq[p], x: p, turn: 0 };
    const { run, next, inside } = runAt(line, l, p);
    if (!j) return inside ? { code: seen(l, partner(run, p), run.turn), x: partner(run, p), turn: run.turn, block: run.block } : { code: run && next && run.block === next.block ? GAP : OFF };
    const q = line.rows[l].more.get(p);
    if (q && j <= q.n) { const x = q.turn ? q.o + q.n - j : q.o + j - 1; return { code: seen(l, x, q.turn), x, turn: q.turn, block: D(q.k).blocks[q.v.block] }; }
    return { code: look(line, l, p).code === OFF || look(line, l, p + 1).code === OFF ? OFF : GAP };
  }
  // A base x of genome l, on the base line: its position, or null
  const lift = (line, l, x) => { if (l === line.ref) return x; const q = byPartner(line, l), run = q.runs[upTo(q.starts, x) - 1]; return run && x < run.o + run.n ? { p: run.turn ? run.r + run.o + run.n - 1 - x : run.r + x - run.o, turn: run.turn } : null; };
  const byPartner = (line, l) => once(`partner ${line.ref} ${l}`, () => { const runs = [...line.rows[l].runs].sort((x, y) => x.o - y.o); return { runs, starts: Int32Array.from(runs, q => q.o) }; });
  const covered = (line, l, from, to) => { let n = 0; for (let i = Math.max(0, upTo(line.rows[l].starts, from) - 1), run; (run = line.rows[l].runs[i]) && run.r < to; i++) n += Math.max(0, Math.min(to, run.r + run.n) - Math.max(from, run.r)); return n / Math.max(1, to - from); };
  // The bases that genome l has in an EXTRA site, on the strand of the base line
  const extraLetters = q => { const s = letters(seqOf(q.l).seq, q.o, q.o + Math.min(q.n, 5000)); return q.turn ? [...s].reverse().map(c => ({ A: 'T', C: 'G', G: 'C', T: 'A' }[c] || c)).join('') : s; };

  // ----- the sites: every difference between the base line and another genome -----
  // odd = the genomes that are alone here: ['B'] = only B is different, all three = three different bases, null = the third genome cannot tell us.
  const sitesOf = ref => once('sites ' + ref, () => {
    const line = lineOf(ref), near = line.near, list = [], large = [], known = new Map();
    for (const l of near) for (const q of line.rows[l].list) if (!atGap(q.v)) {
      const key = q.kind ? `${q.kind} ${q.r} ${q.n}` : q.r, old = known.get(key);
      if (old && !old.seen.some(s => s.l === l) && (q.kind !== EXTRA || extraLetters(q) === extraLetters(old.seen[0]))) { old.seen.push(q); continue; }
      const site = { kind: q.kind, r: q.r, n: q.n, seen: [q], odd: null };
      if (!old) known.set(key, site);
      list.push(site);
    }
    // pieces outside of the blocks, and blocks that are inverted or moved
    for (const l of near) {
      const k = pairOf(ref, l), mine = k[0] === ref;
      for (const e of events(k)) {
        if (e.indel) continue;
        const q = { l, k, e, o: e.start, n: e.length, kind: e.kind === 'inverted' ? TURNED : e.kind === 'moved' ? MOVED : e.kind === 'divergent' ? DIVERGENT : e.label === ref ? LOST : OWN };
        const block = q.kind >= TURNED ? D(k).blocks.find(b => b.a === e.start && b.lengthA === e.length) : null;
        if (block) { q.r = mine ? block.a : block.forwardB; q.n = mine ? block.lengthA : block.lengthB; }
        else if (e.label === ref) q.r = e.start;
        else {                                               // the place in the base line: next to the partner of its neighbour
          const left = e.start > 1 ? lift(line, l, e.start - 1) : null, right = left ? null : lift(line, l, e.start + e.length), by = left || right;
          if (!by) continue;
          q.r = !!left === !by.turn ? by.p : by.p - 1;          // the last base before the piece
          if (q.kind === DIVERGENT) { q.n = e.partner; q.r = !!left === !by.turn ? by.p + 1 : by.p - e.partner; }
        }
        const twin = q.kind !== OWN && large.find(s => s.kind === q.kind && s.r === q.r && s.n === q.n);
        if (twin) twin.seen.push(q); else large.push({ kind: q.kind, r: q.r, n: q.n, seen: [q], odd: null });
      }
    }
    list.push(...large);
    const sure = ref === 'A' && R.detail.three ? new Map(Object.entries(R.detail.three).flatMap(([x, places]) => Array.from(places, p => [p, x]))) : null;
    for (const s of list) {
      if (near.length === 2) {
        const l = s.seen[0].l, m = near.find(x => x !== l);
        if (s.seen.length === 2) s.odd = s.kind || look(line, l, s.r).code === look(line, m, s.r).code ? [ref] : labels.slice();
        else if (s.kind === 0) s.odd = look(line, m, s.r).code === line.seq[s.r] ? [l] : null;
        else if (s.kind === EXTRA || s.kind === OWN) { const q = runAt(line, m, s.r); s.odd = q.inside && s.r + 1 < q.run.r + q.run.n ? [l] : null; }
        else if (s.kind === MISSING) { const q = runAt(line, m, s.r); s.odd = q.inside && s.r + s.n <= q.run.r + q.run.n ? [l] : null; }
        else s.odd = covered(line, m, s.r, s.r + s.n) >= 0.9 ? [l] : null;
        // The engine has a list of the SNPs that all three alignments confirm. Without it, the bases of the two other genomes must be partners of each other
        if (sure && s.kind === 0) { const x = sure.get(s.r); s.odd = x ? (x === 'all' ? labels.slice() : [x]) : null; s.conflict = !x && look(line, m, s.r).code >= 0; }
        else if (s.odd && s.kind <= MISSING && isOpen(pairOf(l, m))) {
          const p = s.kind === MISSING ? s.r - 1 : s.r, x = look(line, l, p), y = look(line, m, p), z = x.x && y.x ? look(lineOf(l), m, x.x) : y;
          if (z.x !== y.x) { s.odd = null; s.conflict = true; }
        }
      }
      s.rows = s.odd || [ref, ...s.seen.map(q => q.l)].sort();                                             // the rows that get a mark
      s.from = s.kind === OWN ? line.column(s.r) + 0.5 : line.column(s.r) + (s.kind === EXTRA ? 1 : 0);
      s.to = s.kind === OWN ? s.from + 1 : s.kind === EXTRA ? s.from + s.n : line.column(s.r + s.n - 1) + 1;
      s.changes = s.seen.some(q => q.v && q.v.effect >= 2 && q.v.effect <= 8); s.zone = s.seen.reduce((z, q) => z | (q.v ? q.v.zone : 0), 0); s.large = s.kind > MISSING || (s.kind && s.n >= S.largeEvent);
      s.points = (s.zone ? 0 : 1) + (s.changes ? 1 : 0) + (s.kind ? 0 : 1) + (s.odd?.length === 1 ? 1 + (distant && s.odd[0] !== distant ? 1 : 0) : 0);
    }
    list.sort((x, y) => x.from - y.from || x.kind - y.kind || x.n - y.n);
    const marks = Object.fromEntries([ref, ...near].map(l => { const own = list.filter(s => s.rows.includes(l)); return [l, { list: own, at: Float64Array.from(own, s => s.from) }]; }));
    return { list, marks, at: Float64Array.from(list, s => s.from), longest: list.reduce((n, s) => Math.max(n, s.to - s.from), 0) };
  });
  const FILTERS = [['all', 'all differences', () => true], ...(three && HOME && others(HOME).length === 2 ? labels.map(l => [l, `only in ${l}`, s => s.odd?.length === 1 && s.odd[0] === l]) : []), ['protein', 'changes a protein', s => s.changes], ['snp', 'SNPs', s => !s.kind],
    ['indel', `indels below ${S.largeEvent} bases`, s => s.kind && !s.large], ['large', `structural: ${S.largeEvent} bases or more`, s => s.large], ['hard', 'difficult places: repeat, contig end, run of equal bases', s => s.zone & (ZONE.repeat | ZONE.contig_end | ZONE.homopolymer)]];
  const chosenSites = (ref, name) => once(`filter ${ref} ${name}`, () => sitesOf(ref).list.filter(FILTERS.find(f => f[0] === name)[2]));

  // ----- genes and codons -----
  // The predicted genes of genome l on the base line, in order. A gene can have more than one part, if it lies in more than one block.
  const genesOn = (line, l) => once(`genes ${line.ref} ${l}`, () => {
    const out = [], add = (i, o, from, to, left) => out.push({ i, from, to, left, aa: (o.end - o.start) / 3 - 1 });
    if (l === line.ref) orfsOf(l).forEach((o, i) => add(i, o, line.column(o.start), line.column(o.end - 1) + 1, !!o.strand));
    else {
      const { runs, starts } = byPartner(line, l);
      orfsOf(l).forEach((o, i) => {
        let part = null;
        const close = () => { if (part && part.to - part.from >= 30) add(i, o, line.column(part.from), line.column(part.to - 1) + 1, !!o.strand !== !!part.run.turn); };
        for (let n = Math.max(0, upTo(starts, o.start) - 1), run; (run = runs[n]) && run.o < o.end; n++) {
          const a = Math.max(o.start, run.o), b = Math.min(o.end, run.o + run.n) - 1;
          if (b < a) continue;
          const p = partner({ r: run.o, o: run.r, n: run.n, turn: run.turn }, a), q = partner({ r: run.o, o: run.r, n: run.n, turn: run.turn }, b), from = Math.min(p, q), to = Math.max(p, q) + 1;
          if (part && part.run.block === run.block) { part.from = Math.min(part.from, from); part.to = Math.max(part.to, to); } else { close(); part = { from, to, run }; }
        }
        close();
      });
      // the genes inside extra pieces of l: they lie on the extra columns
      const parts = new Map(); for (const g of out) parts.set(g.i, [...(parts.get(g.i) || []), g]);
      for (const q of line.rows[l].more.values()) if (q.n >= S.largeEvent) for (const i of genesIn(l, q.o, q.o + q.n)) {
        const o = orfsOf(l)[i], a = Math.max(o.start, q.o), b = Math.min(o.end, q.o + q.n) - 1, at = x => line.column(q.r) + (q.turn ? q.o + q.n - x : x - q.o + 1), from = Math.min(at(a), at(b)), to = Math.max(at(a), at(b)) + 1;
        const g = (parts.get(i) || []).find(g => g.from <= to + 1 && g.to >= from - 1);
        if (g) { g.from = Math.min(g.from, from); g.to = Math.max(g.to, to); } else if (to - from >= 30) add(i, o, from, to, !!o.strand !== !!q.turn);
      }
    }
    out.sort((x, y) => x.from - y.from);
    return { list: out, at: Float64Array.from(out, g => g.from), longest: out.reduce((n, g) => Math.max(n, g.to - g.from), 0) };
  });
  // Long stretches of columns where genome l has no base. A gene that goes over such a hole is drawn with a thin line there
  const holesOf = (line, l) => once(`holes ${line.ref} ${l}`, () => {
    const list = [], hole = (from, to) => { if (to - from >= S.largeEvent) list.push({ from, to }); };
    line.at.forEach((r, i) => { const n = l === line.ref ? 0 : line.rows[l].more.get(r)?.n || 0; hole(line.from[i] + 1 + n, line.from[i] + 1 + line.wide[i]); });
    if (l !== line.ref) for (const q of line.rows[l].list) if (q.kind === MISSING) hole(line.column(q.r), line.column(q.r + q.n - 1) + 1);
    list.sort((x, y) => x.from - y.from);
    return { list, at: Float64Array.from(list, q => q.from), longest: list.reduce((n, q) => Math.max(n, q.to - q.from), 0) };
  });
  const inView = ({ list, at, longest }, u0, u1) => { const out = []; for (let i = upTo(at, u0 - longest - 1); i < list.length && list[i].from < u1; i++) if (list[i].to > u0) out.push(list[i]); return out; };
  const aminoAt = (a, b, c, first) => (a > 3 || b > 3 || c > 3 || a < 0 || b < 0 || c < 0 ? 'X' : first && a !== 1 && b === 3 && c === 2 ? 'M' : CODE[a << 4 | b << 2 | c]);     // ATG, GTG and TTG at the start are read as Met
  // Reads codons from the base `first` on, forward (way = 1) or on the reverse strand (way = -1). code 5 = behind the end of the contig
  const letterReader = (s, first, way) => {
    const code = n => { const c = s[first + way * n]; return c === undefined || c > 4 ? 5 : c > 3 ? 4 : way < 0 ? 3 - c : c; };
    return { code, codon: c => { const q = [code(3 * c), code(3 * c + 1), code(3 * c + 2)]; return { letters: q.map(v => BASES[Math.min(v, 4)]).join(''), aa: aminoAt(...q, c === 0) }; } };
  };
  // How genome l reads gene i of the base line from the same start, with its own bases: count(x) = place of its base x in the gene, from 0.
  // The start is the first base of the gene that l has in this block. So an indel before x moves the reading frame of all codons after it.
  const readOn = (line, l, i, block) => once(`reading ${line.ref} ${l} ${i} ${block ? block.a : ''}`, () => {
    const o = orfsOf(line.ref)[i], s = seqOf(l).seq;
    let way = o.strand ? -1 : 1, x0 = o.strand ? o.end - 1 : o.start, i0 = 0;
    if (l !== line.ref) {
      const parts = line.rows[l].runs.filter(q => q.block === block && q.r < o.end && q.r + q.n > o.start);
      if (!parts.length) return null;
      const run = o.strand ? parts[parts.length - 1] : parts[0], p = o.strand ? Math.min(o.end, run.r + run.n) - 1 : Math.max(o.start, run.r);
      i0 = o.strand ? o.end - 1 - p : p - o.start; x0 = partner(run, p); way = !!o.strand === !!run.turn ? 1 : -1;
    }
    const { code, codon } = letterReader(s, x0 - way * i0, way);
    let stop = Math.floor(i0 / 3);
    for (const end = stop + (o.end - o.start) / 3 + 2000; stop < end && codon(stop).aa !== '*'; stop++) if (code(3 * stop) > 4) break;   // the end of the contig
    return { count: x => (x - x0) * way + i0, codon, stop: codon(stop).aa === '*' ? stop : null, codons: (o.end - o.start) / 3, late: i0 > 2 };
  });
  // How genome l reads its base x in the direction of gene i of the base line: in its own predicted gene, if it has one here. If not, it reads on from the start of gene i.
  const ownRead = (l, n) => once(`own ${l} ${n}`, () => { const o = orfsOf(l)[n], way = o.strand ? -1 : 1, first = o.strand ? o.end - 1 : o.start; return { own: n, count: x => (x - first) * way, codon: letterReader(seqOf(l).seq, first, way).codon, stop: (o.end - o.start) / 3 - 1, codons: (o.end - o.start) / 3 }; });
  function reading(line, l, i, q) {
    const o = orfsOf(line.ref)[i];
    if (l === line.ref) return ownRead(l, i);
    const strand = (o.strand ? 1 : 0) ^ (q.turn ? 1 : 0), list = genesIn(l, q.x, q.x + 1).filter(n => (orfsOf(l)[n].strand ? 1 : 0) === strand);
    return list.length ? ownRead(l, Math.min(...list)) : readOn(line, l, i, q.block);
  }
  // The codon c of gene i of the base line, base by base in the same columns: the codon of each genome, or null
  const codonOf = (line, l, i, c) => { const o = orfsOf(line.ref)[i], q = [0, 1, 2].map(n => { const v = look(line, l, o.strand ? o.end - 1 - 3 * c - n : o.start + 3 * c + n).code; return o.strand && v >= 0 && v < 4 ? 3 - v : v; }); return q.some(v => v < 0) ? null : { letters: q.map(v => BASES[v]).join(''), aa: aminoAt(...q, c === 0) }; };
  const geneAt = (line, p) => { const all = genesIn(line.ref, p, p + 1); return all.length ? Math.min(...all) : -1; };
  // The gene of a site: from the engine if it knows the genes of the base line in this pair
  const geneOf = (line, s) => { const q = s.seen.find(x => x.v && x.k[0] === line.ref); return q ? q.v.orf : s.n && s.kind !== OWN ? geneAt(line, s.r) : -1; };

  // ----- the chosen place, and its chain -----
  const at = { ref: HOME, p: 1, site: null, filter: 'all', u: 1, w: 100, station: 'what', playing: false };
  const STATIONS = [['what', 'What is different?'], ['who', 'Who is different?'], ['where', 'Where is it?'], ['so', 'So what?'], ['sure', 'How sure are we?'], ['why', 'Possible why']];
  const names = list => listOf([...list]), badges = list => `<span class="nowrap">${[...list].map(badge).join('')}</span>`;
  const rowsNear = line => labels.filter(l => l === line.ref || line.near.includes(l));
  const GROUP = { G: 'nonpolar', A: 'nonpolar', P: 'nonpolar', V: 'nonpolar', L: 'nonpolar', I: 'nonpolar', M: 'nonpolar', F: 'aromatic', Y: 'aromatic', W: 'aromatic', S: 'polar', T: 'polar', C: 'polar', N: 'polar', Q: 'polar', K: 'positively charged', R: 'positively charged', H: 'positively charged', D: 'negatively charged', E: 'negatively charged' };
  const haveHas = list => (list.length > 1 ? 'have' : 'has'), isSnp = s => s.kind === 0, short = t => (t.length > 12 ? t.slice(0, 12) + '...' : t);
  // SNPs of one window that chance alone would give in fewer than 0.01 windows. The same limit as in the step box.
  const dense = k => once('dense ' + k, () => { const s = spread(k); if (!s.testable) return null; const top = Math.max(20, s.most + 1), out = chanceWindows(s, top); let c = top, tail = out[top]; while (c > 1 && tail + out[c - 1] < 0.01) tail += out[--c]; return c; });
  const snpsOf = (line, l) => once(`snps ${line.ref} ${l}`, () => Int32Array.from(line.rows[l].list.filter(q => !q.kind).map(q => q.r).sort((x, y) => x - y)));
  // The position of the place in genome l, as text
  const spot = (line, l, s) => {
    const own = s.seen.find(q => q.l === l), end = (x, n) => (n > 1 ? `${cell(l, x)} to ${cell(l, x + n - 1)}` : cell(l, x)), turned = q => (q.turn ? ', reverse strand' : '');
    if (l === line.ref) return s.kind === EXTRA || s.kind === OWN ? `after ${cell(l, s.r)}` : end(s.r, s.n);
    if (own && (own.kind === OWN || own.kind === EXTRA)) return end(own.o, own.n) + (own.turn ? ', reverse strand' : '');
    if (own?.kind >= TURNED) { const b = D(own.k).blocks.find(q => q.a === own.e.start && q.lengthA === own.e.length), first = own.k[0] === l; return end(first ? b.a : b.forwardB, first ? b.lengthA : b.lengthB); }
    const q = look(line, l, s.r), before = look(line, l, s.r - 1);
    if (s.kind === EXTRA || (own && s.kind === MISSING)) { const x = s.kind === EXTRA ? q : before; return x.x === undefined ? 'no partner' : `${s.kind === MISSING ? 'no base, next to' : x.turn ? 'before' : 'after'} ${cell(l, x.x)}${turned(x)}`; }
    if (q.x === undefined) return q.code === GAP ? 'no base here' : 'no partner';
    const far = s.n > 1 ? look(line, l, s.r + s.n - 1) : q;
    return s.n > 1 && far.x !== undefined ? `${end(Math.min(q.x, far.x), Math.abs(far.x - q.x) + 1)}${turned(q)}` : cell(l, q.x) + turned(q);
  };
  function geneText(line, i, p) {
    const o = orfsOf(line.ref)[i], c = Math.floor((o.strand ? o.end - 1 - p : p - o.start) / 3) + 1, all = (o.end - o.start) / 3;
    return { c, all, text: `In predicted protein ${num(i + 1)} of ${line.ref} (${o.strand ? 'reverse' : 'forward'} strand), at codon ${num(Math.min(all, Math.max(1, c)))} of ${num(all)}.` };
  }
  // The predicted genes on both sides of the bases first..last of the base line. The distance counts bases of the base line only, not extra bases of the others
  const between = (line, first, last = first) => {
    const { list, at } = genesOn(line, line.ref), g = seqOf(line.ref), home = contigAt(g, last), i = upTo(at, line.column(last)), orf = q => orfsOf(line.ref)[q.i], near = q => q && contigAt(g, orf(q).start) === home;
    let left = null; for (let n = i - 1; n >= Math.max(0, i - 6); n--) if (near(list[n]) && (!left || list[n].to > left.to)) left = list[n];
    const right = near(list[i]) ? list[i] : null, say = (q, d, starts) => `protein ${num(q.i + 1)} (${d > 0 ? many(d, 'base') + ' away' : 'directly beside it'}${starts ? ', its start is on this side' : ''})`;
    return [left && say(left, first - orf(left).end, left.left), right && say(right, orf(right).start - last - 1, !right.left)].filter(Boolean);
  };
  // Who has which codon: [{ who: 'AB', letters, aa }]
  const codonGroups = (line, i, c) => { const out = []; for (const l of rowsNear(line)) { const q = codonOf(line, l, i, c); if (!q) continue; const g = out.find(x => x.letters === q.letters); if (g) g.who += l; else out.push({ who: l, ...q }); } return out; };
  // Does genome l read the same codon at the base p of the base line? '' = yes, or the reason why not
  function otherFrame(line, l, i, p) {
    const q = look(line, l, p), o = orfsOf(line.ref)[i], mine = o.strand ? o.end - 1 - p : p - o.start;
    if (l === line.ref || q.x === undefined) return '';
    const r = reading(line, l, i, q);
    if (!r) return '';
    if ((r.count(q.x) - mine) % 3) return 'shift';
    return r.stop !== null && r.count(q.x) >= 3 * r.stop + 3 ? 'stop' : '';
  }

  function story() {
    const line = lineOf(at.ref), s = at.site, out = {}, near = rowsNear(line), farOnes = labels.filter(l => !near.includes(l));
    if (!s) {
      const cells = near.map(l => [l, look(line, l, at.p)]), i = geneAt(line, at.p), groups = [], noOneKnows = cells.some(([, q]) => q.code === 4), next = sitesOf(at.ref).list.length ? 'Press "Fly to the next difference" to follow a difference.' : '';
      for (const [l, q] of cells) { const v = q.code === 4 ? 'the letter <b>N</b>' : q.code >= 0 ? `the base <b>${BASES[q.code]}</b>` : q.code === GAP ? 'no base' : 'no partner'; const g = groups.find(x => x.v === v); if (g) g.who += l; else groups.push({ who: l, v }); }
      out.what = `${noOneKnows ? 'N means: nobody knows this base.' : groups.length > 1 ? 'Not all genomes have a base here.' : 'There is no difference at this base.'} ${groups.map(g => `${badges(g.who)} ${haveHas(g.who)} ${g.v}`).join(', ')}.`;
      out.who = groups.length > 1 ? 'We cannot compare all genomes here.' : 'All genomes of the view agree.';
      out.where = `${i >= 0 ? geneText(line, i, at.p).text : 'Between predicted genes.'}<span class="spots">${cells.filter(q => q[1].x !== undefined).map(([l, q]) => `<span>${badge(l)} ${cell(l, q.x)}${q.turn ? ', reverse strand' : ''}</span>`).join('')}</span>`;
      if (i >= 0) { const g = codonGroups(line, i, geneText(line, i, at.p).c - 1); out.so = g.map(q => `${badges(q.who)} <b>${q.letters}</b> = ${AMINO3[q.aa]}`).join(', ') + '.'; } else out.so = 'No predicted protein is here.';
      out.sure = noOneKnows ? 'We cannot know if there is a difference here. So 3GZ does not count one.' : groups.length > 1 ? 'This base has no partner in every genome, so there is no second base to compare.' : 'There is no difference, so there is nothing to test.';
      out.why = `${noOneKnows ? 'Assembly programs write N for a base that is not clear, and a run of N between two pieces that they joined.' : groups.length > 1 || next ? '' : 'There is nothing to explain.'} ${next}`.trim() || 'Level 5 shows the pieces without a partner.';
      return out;
    }
    const q0 = s.seen[0], v0 = q0.v, l0 = q0.l, ref = line.ref, seenBy = s.seen.map(q => q.l), i = geneOf(line, s), bases = many(s.n, 'base');
    // 1 What
    if (isSnp(s)) {
      const groups = [], rest = [];
      for (const l of near) { const c = look(line, l, s.r).code; if (c < 0 || c > 3) { rest.push(l); continue; } const g = groups.find(x => x.c === c); if (g) g.who += l; else groups.push({ who: l, c }); }
      out.what = `One base is different: a SNP. ${groups.map(g => `${badges(g.who)} ${haveHas(g.who)} the base <b>${BASES[g.c]}</b>`).join(', ')}.${rest.length ? ` ${badges(rest)} ${haveHas(rest)} no base to compare.` : ''}`;
    } else if (s.kind === EXTRA || s.kind === MISSING) {
      const has = s.kind === EXTRA ? seenBy : near.filter(l => !seenBy.includes(l) && s.odd), lacks = s.kind === EXTRA ? near.filter(l => !seenBy.includes(l) && s.odd) : seenBy, own = has.length ? has : [ref], none = lacks.length ? lacks : [ref];
      out.what = `An indel of ${bases}. ${badges(own)} ${haveHas(own)} <b>${short(s.kind === EXTRA ? extraLetters(q0) : letters(line.seq, s.r, s.r + Math.min(s.n, 13)))}</b>, ${badges(none)} ${haveHas(none)} no base here.`;
      // a third genome that agrees with none of the two
      for (const l of near.filter(l => !own.includes(l) && !none.includes(l))) {
        const q = s.kind === EXTRA ? line.rows[l].more.get(s.r) : null, cells = s.kind === MISSING && s.n <= 13 ? Array.from({ length: s.n }, (_, n) => look(line, l, s.r + n).code) : [];
        if (q) out.what += ` ${badge(l)} has <b>${short(extraLetters(q))}</b>.`;
        else if (look(line, l, s.r).code === OFF) out.what += ` ${badge(l)} has no partner here.`;
        else if (s.kind === EXTRA) out.what += ` ${badge(l)} has no base here.`;
        else if (cells.length) out.what += ` ${badge(l)} has <b>${cells.map(v => (v < 0 ? '-' : BASES[v])).join('')}</b>.`;
      }
    } else if (s.kind === LOST) out.what = `A piece of ${bases} of ${badge(ref)} has no partner in ${badges(seenBy)}.`;
    else if (s.kind === OWN) out.what = `${badge(l0)} has ${bases} here that do not align with ${badge(ref)}.`;
    else if (s.kind === DIVERGENT) out.what = `A piece is too different to align (below ${100 * S.breakIdentity}% identity). It has ${many(q0.k[0] === ref ? q0.e.length : q0.e.partner, 'base')} in ${badge(ref)} and ${many(q0.k[0] === ref ? q0.e.partner : q0.e.length, 'base')} in ${badge(l0)}.`;
    else out.what = s.kind === TURNED ? `A block of ${bases} is inverted: in ${badges(seenBy)} it stands on the other strand.` : `A block of ${bases} stands at another place in ${badges(seenBy)}.`;
    // 2 Who
    const third = near.length === 3 ? near.find(l => l !== ref && !seenBy.includes(l)) : '', one = s.odd?.length === 1 ? s.odd[0] : '', rest = near.filter(l => l !== one);
    if (near.length < 3) out.who = `${names(near)} differ. Two genomes cannot show which one changed.${farOnes.length ? ` ${farOnes.map(l => `Genome ${l}`).join(', ')} is too different to compare, so it cannot help.` : ''}`;
    else if (!s.odd) out.who = `${names([ref, ...seenBy].sort())} differ. ${s.conflict ? 'The partner of this base is not certain, because the three alignments do not agree here or an indel stands next to it. So we cannot say which one changed.' : `${third} ${look(line, third, s.r).code >= 0 ? 'is different in another way' : 'has no partner here'}, so it cannot show which one changed.`}`;
    else if (!one) out.who = 'All three genomes differ from each other. We cannot say which one changed.';
    else out.who = `Only ${badge(one)} is different. ${names(rest)} agree. ${!distant ? 'No genome is clearly the most distant one, so this shows no direction.' : one === distant ? `${one} is also the most distant genome. So we cannot say if ${one} changed, or the ancestor of ${names(rest)}.` : `${distant} is the most distant genome. So the simplest explanation is a change on the branch to ${one}.`}`;
    // 3 Where
    const spots = `<span class="spots">${near.map(l => `<span>${badge(l)} ${spot(line, l, s)}</span>`).join('')}</span>`, inside = i >= 0 ? geneText(line, i, v0 && v0.codon && q0.k[0] === ref ? s.r : Math.min(Math.max(s.r, orfsOf(ref)[i].start), orfsOf(ref)[i].end - 1)) : null, genes = s.large && s.n > 1 && s.kind !== OWN && s.kind !== EXTRA ? genesIn(ref, s.r, s.r + s.n, 0.5) : [];
    if (inside && !isSnp(s) && v0?.codon && q0.k[0] === ref && v0.effect !== 3) { inside.c = v0.codon; inside.text = inside.text.replace(/at codon [\d,]+/, `at codon ${num(v0.codon)}`); }
    out.where = `${genes.length ? `It covers ${many(genes.length, 'predicted gene')} of ${ref}.` : inside ? inside.text : (n => (n.length ? `${n.length > 1 ? 'Between predicted genes' : 'Next to a predicted gene'}: ${n.join(', ')}.` : 'Outside of predicted genes.'))(s.kind === EXTRA || s.kind === OWN ? between(line, s.r + 1, s.r) : between(line, s.r, s.r + s.n - 1))}${spots}`;
    // 4 So what
    const effect = v0 && q0.k[0] === ref ? v0.effect : null, aas = inside ? inside.all - 1 : 0;
    if (i >= 0 && isSnp(s)) {
      const c = inside.c - 1, g = codonGroups(line, i, c), kinds = [...new Set(g.map(x => x.aa))], stops = g.filter(x => x.aa === '*').map(x => x.who).join(''), two = g.length > 1 && [0, 1, 2].filter(n => g.some(x => x.letters[n] !== g[0].letters[n])).length > 1;
      out.so = `${g.map(x => `${badges(x.who)} <b>${x.letters}</b> = ${AMINO3[x.aa]}`).join(', ')}. `;
      if (kinds.includes('X')) out.so += 'One letter of this codon is unknown, so the amino acid is not known.';
      else if (c === 0) out.so += kinds.length > 1 ? 'This is the start codon. Without it, the protein may start at another place.' : 'This is the start codon, and all of these codons can start a protein.';
      else if (stops && kinds.length > 1) out.so += c === aas ? `The stop codon is lost in ${names(g.filter(x => x.aa !== '*').map(x => x.who).join(''))}, so the protein becomes longer.` : [...stops].every(l => otherFrame(line, l, i, s.r)) ? `In the reading frame of ${ref}, this is a stop codon (nonsense).` : `A stop codon (nonsense): the protein of ${names(stops)} ends here. In ${ref}, ${many(aas - c, 'more amino acid')} ${aas - c === 1 ? 'follows' : 'follow'}.`;
      else if (kinds.length === 1) out.so += 'Another codon, but the same amino acid (synonymous). The protein does not change here.';
      else out.so += `Another amino acid (missense).${kinds.length === 2 ? (GROUP[kinds[0]] === GROUP[kinds[1]] ? ` Both are ${GROUP[kinds[0]]}.` : ` ${AMINO3[kinds[0]]} is ${GROUP[kinds[0]]}, ${AMINO3[kinds[1]]} is ${GROUP[kinds[1]]}.`) : ''}`;
      if (two) out.so += ' Two or more bases of this codon differ.';
      for (const [reason, words] of [['shift', 'an indel in the same gene gives another reading frame'], ['stop', 'an earlier stop codon ends the protein']]) { const list = near.filter(l => otherFrame(line, l, i, s.r) === reason); if (list.length) out.so += ` But in ${names(list)}, ${words}, so this codon is not read.`; }
    } else if (effect === 6) {
      const ends = near.map(l => { const x = s.kind === MISSING ? look(line, l, s.r - 1).block || look(line, l, s.r + s.n).block : look(line, l, s.r).block, r = l === ref || x ? readOn(line, l, i, x) : null; return r && !r.late && r.stop !== null ? [l, r.stop] : null; }).filter(Boolean), sizes = [...new Set(ends.map(e => e[1]))];
      out.so = `${bases} ${isAre(s.n)} not a multiple of 3. So the reading frame shifts, and all codons after this place are different.${ends.length > 1 ? ` Read from the same start, the protein has ${sizes.map(n => `${num(n)} amino acids in ${names(ends.filter(e => e[1] === n).map(e => e[0]))}`).join(', ')}.` : ''}`;
    } else if (effect === 7) out.so = `${bases} = ${many(s.n / 3, 'codon')}. The reading frame stays the same. The protein becomes ${many(s.n / 3, 'amino acid')} longer or shorter.`;
    else if (effect === 3) out.so = `The reading frame stays the same, but the new codons hold a stop codon at codon ${num(v0.codon)}. The protein ends there.`;
    else if (effect === 4) out.so = 'The indel changes the stop codon. The protein becomes longer.';
    else if (effect === 5) out.so = 'The indel changes the start of the gene. The protein may start at another place.';
    else if (effect === 8 || genes.length) out.so = genes.length ? `${genes.length === 1 ? 'Protein' : 'Proteins'} ${geneNames(genes)} of ${ref} ${s.kind >= TURNED ? `${isAre(genes.length)} on another strand or at another place, but the genes can still work` : `${isAre(genes.length)} missing or very different in ${names(seenBy)}`}.` : `The missing piece cuts protein ${num(i + 1)} of ${ref}.`;
    else if (s.kind === OWN || (s.kind === EXTRA && s.large)) { const n = genesIn(l0, q0.o, q0.o + q0.n, 0.5); out.so = n.length ? `This piece holds ${many(n.length, 'predicted gene')} of ${l0}: ${geneNames(n)}. ${names(near.filter(l => !seenBy.includes(l)))} ${near.length - seenBy.length === 1 ? 'does' : 'do'} not have ${n.length === 1 ? 'it' : 'them'} at this place.` : `This piece holds no complete predicted gene of ${l0}.`; }
    else if (i >= 0) out.so = `It changes a part of protein ${num(i + 1)} of ${ref}.`;
    else out.so = 'No predicted protein changes. A signal between genes, for example a promoter, can change. 3GZ does not test this.';
    // 5 How sure
    const warn = [], tested = [];
    if (s.zone & ZONE.repeat) warn.push('a repeat (the wrong copy can be aligned)');
    if (s.zone & ZONE.contig_end) warn.push('the end of a contig (assemblies have more errors there)');
    if (s.zone & ZONE.homopolymer) warn.push('a run of equal bases (its length is hard to read)');
    if (s.zone & ZONE.cluster) warn.push(`another difference within ${S.k} bases (the alignment can be wrong here)`);
    for (const q of s.seen) if (q.v) for (const [key, l] of [['readA', q.k[0]], ['readB', q.k[1]]]) if (q.v[key] > 0 && !tested.some(t => t[0] === l)) tested.push([l, `Reads of ${l}: ${VERDICT[q.v[key]]}${(q.v[key + 'Own'] ?? -1) >= 0 && (q.v[key + 'Other'] ?? -1) >= 0 ? ` (${q.v[key + 'Own']} show its own bases, ${q.v[key + 'Other']} the other)` : ''}.`]);
    out.sure = s.kind > MISSING ? 'The edges are the places where our alignment stops. The true edges can be some bases away.' : warn.length ? `Be careful, this place has ${listOf(warn)}.` : 'No warning here: no repeat, no contig end, no other difference close to it.';
    if (v0 && v0.last > v0.a) out.sure += ` The same indel can also be written up to ${many(v0.last - v0.a, 'base')} to the right.`;
    out.sure += ` ${tested.length ? tested.map(t => t[1]).join(' ') : 'No reads were given, so the bases are not tested.'}`;
    // 6 Possible why: only what fits this difference
    const why = [], pair = P(q0.k), limit = dense(q0.k), around = l => { const r = snpsOf(line, l); return upTo(r, s.r + 500) - upTo(r, s.r - 501); }, close = pair.ani >= 99.9;
    if (isSnp(s)) {
      const c = [line.seq[s.r], look(line, l0, s.r).code], transition = (c[0] + c[1]) % 2 === 0, n = around(l0);
      if (s.zone & ZONE.repeat) why.push('The wrong copy of a repeat in one assembly, or an exchange between two copies.');
      if (limit && n >= limit) why.push(`${num(n)} SNPs lie in the 1,001 bases around it, and chance alone almost never gives ${num(limit)} or more. Recombination, a region that changes fast, or a wrong alignment can do this.`);
      else if (s.zone & ZONE.cluster) why.push('Several differences side by side: one event can change more than one base, or the alignment is wrong here.');
      if (!(s.zone & ZONE.repeat)) why.push(transition ? `${BASES[Math.min(...c)]} and ${BASES[Math.max(...c)]}: a transition, the most common kind of mutation. One single mutation can explain it.` : `${BASES[Math.min(...c)]} and ${BASES[Math.max(...c)]}: a transversion. One single mutation can explain it, but this kind is less common.`);
      if (s.zone & ZONE.contig_end) why.push('An error at the end of a contig.');
    } else if (s.kind === EXTRA || s.kind === MISSING) {
      const text = s.kind === EXTRA ? extraLetters(q0) : letters(line.seq, s.r, s.r + Math.min(s.n, 5000)), room = v0.last - v0.a;
      if (s.zone & ZONE.homopolymer) why.push(`The indel is in a run of ${text[0]}: an error of the sequencing, or slippage when the DNA was copied.`);
      else if (room >= s.n) why.push('The same bases stand again next to it: slippage when the DNA was copied, or a wrong number of copies in one assembly.');
      if (s.zone & ZONE.repeat) why.push('A wrong copy of a repeat in one assembly.');
    }
    if (s.kind && !(s.kind >= TURNED)) {
      if (s.n >= IS_SIZE[0] && s.n <= IS_SIZE[1] && s.kind !== DIVERGENT) why.push(`${bases} is the usual size of an insertion sequence (700 to 2,500 bases). Look for a transposase in it.`);
      else if (s.n > 10000 && s.kind !== DIVERGENT) why.push('A long piece: a prophage, a genomic island or a plasmid that one genome gained, or a region that the other one lost.');
      else if (s.kind === DIVERGENT) why.push('An old difference, or DNA from another strain (recombination).');
      else if (s.large) why.push('A gain or a loss of DNA, or a different number of copies of a repeat.');
    }
    if (s.kind === TURNED) why.push('An inversion between two copies of a repeat, or a contig that an assembler turned.');
    if (s.kind === MOVED) why.push('A real move of DNA, another copy of a repeat, or another order of the pieces in one assembly.');
    if (!why.length) why.push('A small error when the DNA was copied.');
    if (close && !tested.length && s.kind <= MISSING && !(s.zone & (ZONE.repeat | ZONE.homopolymer))) why.push('These genomes are almost identical, so an error in one assembly is also possible.');
    out.why = `${why.slice(0, 3).join(' ')} <i>This fits, but it is not a proof.</i>`;
    return out;
  }
  // The chosen place in one line, for the counter and for screen readers
  const KIND_WORDS = ['SNP', 'indel', 'indel', 'piece without a partner', 'extra piece', 'divergent piece', 'inverted block', 'moved block'];
  const label = () => { const s = at.site; return s ? `${cap(KIND_WORDS[s.kind])}${s.kind ? ` of ${many(s.n, 'base')}` : ''} at ${where(at.ref, s.r)} of genome ${at.ref}` : `Position ${where(at.ref, at.p)} of genome ${at.ref}`; };

  // ----- drawing -----
  const YELLOW = 'rgba(240,165,0,.24)', AMBER = '#8A5A00', NEXT = "'Atkinson Hyperlegible Next', Verdana, sans-serif", MONO = "'Atkinson Hyperlegible Mono', Consolas, monospace";
  const part = (v, from, to) => Math.max(0, Math.min(1, (v - from) / (to - from)));
  const round = (v, up) => { const x = Math.max(1, v), t = Math.pow(10, Math.floor(Math.log10(x) + 1e-9)); return t * (up ? [1, 2, 5, 10].find(m => m * t >= x * 0.999) : [5, 2, 1].find(m => m * t <= x * 1.001)); };      // 1, 2, 5, 10, 20 ... just above or just below v
  const TILE = {};                                         // the patterns of the genomes: B has stripes, C has dots
  function fillFor(c, l, scale) {
    if (l === 'A') return COLOR.A;
    const key = l + scale;
    if (!TILE[key]) {
      const q = document.createElement('canvas'), n = q.width = q.height = Math.round(8 * scale), g = q.getContext('2d');
      g.fillStyle = COLOR[l]; g.fillRect(0, 0, n, n); g.fillStyle = g.strokeStyle = 'rgba(255,255,255,.5)'; g.lineWidth = n / 6;
      if (l === 'B') { g.beginPath(); for (const x of [-n, 0, n]) { g.moveTo(x - 2, n + 2); g.lineTo(x + n + 2, -2); } g.stroke(); } else { g.beginPath(); g.arc(n / 2, n / 2, n / 5, 0, 7); g.fill(); }
      TILE[key] = q;
    }
    // Safari cannot use a picture as a pattern on some computers. Then the row has one plain colour, and its letter still names the genome
    try { const p = c.createPattern(TILE[key], 'repeat'); p.setTransform(new DOMMatrix().scale(1 / scale)); return p; } catch { return COLOR[l]; }
  }
  const geometry = (W, H, rows) => { const x0 = W < 560 ? 36 : 46, top = 84, foot = 30; return { x0, x1: W - 6, width: W - 6 - x0, top, row: (H - top - foot) / rows, foot: H - foot }; };
  // The highest number of differences per 1,000 bases in 300 parts of the whole genome: the top of the plum bars
  const topRate = ref => once('top rate ' + ref, () => { const line = lineOf(ref), n = 300, size = line.total / n; let m = 1; for (const l of rowsNear(line)) { const { at: x } = sitesOf(ref).marks[l]; for (let i = 0; i < n; i++) m = Math.max(m, 1000 * (upTo(x, (i + 1) * size) - upTo(x, i * size)) / size); } return niceTicks(m, 3).slice(-1)[0]; });

  // Draws the view { u, w } on a canvas of W x H (CSS pixels). It keeps no state, so the pictures for the printer use it too.
  function paint(c, W, H, { u, w }, scale, station = '') {
    const line = lineOf(at.ref), sites = sitesOf(at.ref), g = geometry(W, H, labels.length), s = g.width / w, u0 = u - w / 2, u1 = u + w / 2, X = v => g.x0 + (v - u0) * s, near = rowsNear(line), site = at.site;
    const tiles = part(s, 2.5, 6), glyphs = part(s, 7.6, 9.6), codons = part(s, 4.5, 7.5), genes = 1 - part(Math.log(w), Math.log(90000), Math.log(260000)), far = part(Math.log(w), Math.log(260000), Math.log(600000));
    const type = (size, bold, font = NEXT) => { c.font = `${bold ? '700 ' : ''}${size}px ${font}`; };
    const say = (t, x, y, { size = 14, bold, fill = COLOR.ink, align = 'left', halo } = {}) => { type(size, bold); c.textAlign = align; if (halo) { c.lineWidth = 4; c.strokeStyle = '#fff'; c.strokeText(t, x, y); } c.fillStyle = fill; c.fillText(t, x, y); };
    const box = (x, y, a, b, fill, r = 0, stroke, thick = 1) => { c.beginPath(); if (r) c.roundRect(x, y, a, b, r); else c.rect(x, y, a, b); if (fill) { c.fillStyle = fill; c.fill(); } if (stroke) { c.strokeStyle = stroke; c.lineWidth = thick; c.stroke(); } };
    c.save(); c.setTransform(scale, 0, 0, scale, 0, 0); c.clearRect(0, 0, W, H); c.fillStyle = '#fff'; c.fillRect(0, 0, W, H); c.textBaseline = 'alphabetic'; c.lineJoin = 'round';
    const slot = l => { const y = g.top + labels.indexOf(l) * g.row, marks = 24 + (g.row - 62) * far, body = 28 - 10 * far; return { y, marks, body: y + marks + 2, high: body, genes: y + marks + body + 7, geneHigh: 22 }; };

    // the whole genome, always at the top, with a frame around the part below
    const O = v => g.x0 + g.width * v / line.total, xa = O(Math.max(0, u0)), xb = Math.max(xa + 3, O(Math.min(line.total, u1)));
    say(`The whole genome ${at.ref}: ${num(genome(at.ref).length)} bases`, g.x0, 13, { size: 14 });
    box(g.x0, 20, g.width, 18, COLOR.same);
    c.fillStyle = COLOR.diff;
    if (sites.list.length <= 300) for (const q of sites.list) c.fillRect(O(q.from), 20, 1.5, 18);
    else { const n = Math.floor(g.width / 2), size = line.total / n, most = topRate(at.ref); for (let i = 0; i < n; i++) { const v = 1000 * (upTo(sites.at, (i + 1) * size) - upTo(sites.at, i * size)) / size; if (v) { const h = Math.max(1, 18 * Math.min(1, Math.sqrt(v / most))); c.fillRect(g.x0 + 2 * i, 38 - h, 1.6, h); } } }
    c.beginPath(); c.moveTo(xa, 41); c.lineTo(xb, 41); c.lineTo(g.x1, 60); c.lineTo(g.x0, 60); c.closePath(); c.fillStyle = YELLOW; c.fill();
    box(xa - 1, 17, xb - xa + 2, 24, xb - xa > g.width / 3 ? '' : 'rgba(240,165,0,.3)', 2, AMBER, 2);

    // the scale: positions of the base line, contig by contig
    c.save(); c.beginPath(); c.rect(g.x0, 58, g.width, H); c.clip();
    const contigs = seqOf(at.ref).contigs, p0 = line.base(Math.max(1, Math.floor(u0))).p, every = round(110 / s, true);
    for (let i = contigAt(seqOf(at.ref), Math.max(1, p0)), shown = 0; i < contigs.length && shown < 60; i++, shown++) {
      const q = contigs[i], from = X(line.column(q.start));
      if (from > g.x1) break;
      if (i) { c.fillStyle = COLOR.soft; c.fillRect(from - 1, 62, 1.5, g.foot - 62); }
      if (contigs.length > 1 && X(line.column(q.start + q.length - 1)) - Math.max(from, g.x0) < 130) continue;
      const first = Math.max(0, Math.ceil((p0 - q.start + 1) / every) * every);
      for (let v = first, n = 0; v <= q.length && n < 40; v += every, n++) { const p = Math.max(1, v), x = X(line.column(q.start + p - 1) + 0.5); if (x > g.x1 - 4) break; c.fillStyle = COLOR.soft; c.fillRect(x - 0.5, 77, 1, 5); say(every >= 100000 ? (v ? bp(v) : '1') : num(p), Math.min(g.x1 - 2, Math.max(x, g.x0 + 4)), 74, { size: 13, fill: COLOR.soft, align: x < g.x0 + 28 ? 'left' : x > g.x1 - 28 ? 'right' : 'center' }); }
    }
    // the chosen place
    const bandEnd = l => { const y = slot(l); return Math.max(genes, codons) > 0 ? y.genes + y.geneHigh + 3 : y.body + y.high + 4; };
    const bands = []; for (const l of near) { const old = bands[bands.length - 1], top = slot(l).y - 1; if (old && labels.indexOf(l) === old.last + 1) { old.end = bandEnd(l); old.last++; } else bands.push({ top, end: bandEnd(l), last: labels.indexOf(l) }); }
    const [ba, bb] = site ? [X(site.from), X(site.to)] : [X(line.column(at.p)), X(line.column(at.p) + 1)], middleOf = (ba + bb) / 2, half = Math.max(4, (bb - ba) / 2 + 1.5);
    c.fillStyle = YELLOW; for (const q of bands) c.fillRect(middleOf - half, q.top, 2 * half, q.end - q.top);

    const from = Math.max(1, Math.floor(u0)), to = Math.min(line.total, Math.ceil(u1)), columns = tiles > 0 ? Array.from({ length: Math.max(0, to - from + 1) }, (_, i) => ({ u: from + i, ...line.base(from + i) })) : [];
    const mainGene = site ? geneOf(line, site) : geneAt(line, at.p), ownGenes = genes > 0 ? inView(genesOn(line, at.ref), u0, u1) : [];
    const geneOfBase = p => { let best = -1; for (const q of ownGenes) { const o = orfsOf(at.ref)[q.i]; if (p >= o.start && p < o.end) { if (q.i === mainGene) return q.i; if (best < 0 || q.i < best) best = q.i; } } return best; };
    const owner = codons > 0 ? columns.map(q => { const i = geneOfBase(q.p); return i >= 0 && q.j && geneOfBase(q.p + 1) !== i ? -1 : i; }) : [];
    const wide = Math.min(23, Math.max(12.5, s)), labelsLast = [];

    for (const l of labels) {
      const y = slot(l);
      if (!near.includes(l)) { box(g.x0, y.body, g.width, y.high, '#fff', 3, COLOR.soft); say(`Genome ${l} is too different from genome ${at.ref} to align base by base.`, g.x0 + 10, y.body + y.high / 2 + 5, { fill: COLOR.soft }); continue; }
      const own = l === at.ref, mid = y.body + y.high / 2;
      // the body: grey = aligned, a thin line = no base here, empty = no partner
      c.fillStyle = COLOR.same; c.globalAlpha = 1 - 0.55 * tiles;
      const bar = (a, b) => { const x = Math.max(g.x0 - 2, X(a)), e = Math.min(g.x1 + 2, X(b)); if (e > x) c.fillRect(x, y.body, Math.max(0.5, e - x), y.high); };
      const thin = (a, b) => { const x = Math.max(g.x0 - 2, X(a)), e = Math.min(g.x1 + 2, X(b)); if (e - x > 1) { c.save(); c.globalAlpha = 1; c.fillStyle = '#fff'; c.fillRect(x, y.body, e - x, y.high); c.fillStyle = COLOR.soft; c.fillRect(x, mid - 0.75, e - x, 1.5); c.restore(); } };
      // the extra columns of the other genomes: genome l has no base there
      const empty = () => { for (let i = Math.max(0, upTo(line.from, u0) - 1); i < line.from.length && line.from[i] < u1; i++) { const n = own ? 0 : line.rows[l].more.get(line.at[i])?.n || 0; if ((line.wide[i] - n) * s > 1 && look(line, l, line.at[i]).code >= 0) thin(line.from[i] + 1 + n, line.from[i] + 1 + line.wide[i]); } };
      if (own) {
        for (let i = contigAt(seqOf(l), Math.max(1, p0)); i < contigs.length && X(line.column(contigs[i].start)) < g.x1; i++) bar(line.column(contigs[i].start), line.column(contigs[i].start + contigs[i].length - 1) + 1);
      } else {
        const { runs, starts } = line.rows[l], n0 = Math.max(0, upTo(starts, line.base(from).p) - 1);
        for (let i = n0; i < runs.length; i++) {
          const q = runs[i], a = line.column(q.r), b = line.column(q.r + q.n - 1) + 1;
          if (a > u1) break;
          bar(a, b);
          if (runs[i + 1]?.block === q.block) thin(b, line.column(runs[i + 1].r));
          if (q.turn && (b - a) * s > 26 && tiles < 1) { c.fillStyle = COLOR.soft; type(16, true); c.textAlign = 'center'; for (let x = Math.max(g.x0, X(a)) + 14; x < Math.min(g.x1, X(b)) - 6; x += 46) c.fillText('‹‹', x, mid + 5); c.fillStyle = COLOR.same; }
        }
      }
      empty();
      c.globalAlpha = 1;
      // every difference of this row in the body
      const mine = sites.marks[l], a = upTo(mine.at, u0 - sites.longest - 1), i0 = upTo(mine.at, u0 - 1), i1 = upTo(mine.at, u1), many1 = i1 - i0, dots = 1 - part(Math.log(many1 + 1), Math.log(220), Math.log(420)), bars = 1 - dots;
      if (dots > 0 || i0 - a < 2000) for (let i = i0 - a < 2000 ? a : i0; i < i1; i++) {
        const q = mine.list[i], hit = q.seen.find(k => k.l === l);
        if (q.to < u0 || (dots === 0 && !q.large)) continue;
        const x = X(q.from), e = X(q.to), has = q.kind === EXTRA ? !own && hit : q.kind === MISSING || q.kind === LOST ? own : false;
        if (q.kind === 0) { c.globalAlpha = dots; c.fillStyle = COLOR.diff; c.fillRect(e - x < 2 ? (x + e) / 2 - 1 : x, y.body, Math.max(2, e - x), y.high); }
        else if (has) { c.globalAlpha = 1; c.fillStyle = fillFor(c, l, scale); c.fillRect(x, y.body, Math.max(2, e - x), y.high); }
      }
      c.globalAlpha = 1;
      // letters
      if (tiles > 0) {
        const cells = columns.map(q => look(line, l, q.p, q.j)), ys = y.body, hs = y.high;
        columns.forEach((q, i) => {
          const v = cells[i].code, x = X(q.u), lone = v >= 0 && near.every(m => m === l || look(line, m, q.p, q.j).code < 0) && near.some(m => m !== l && look(line, m, q.p, q.j).code === GAP);
          c.globalAlpha = tiles;
          if (v === OFF) { c.fillStyle = COLOR.line; for (let k = 0; k < 3; k++) c.fillRect(x + s * (0.15 + k * 0.33), ys + 3, Math.max(1, s * 0.1), hs - 6); return; }
          if (v === GAP) { c.fillStyle = '#fff'; c.fillRect(x, ys, s + 0.5, hs); if (glyphs > 0) { c.globalAlpha = glyphs; type(wide, true, MONO); c.textAlign = 'center'; c.fillStyle = COLOR.soft; c.fillText('-', x + s / 2, mid + wide * 0.35); } return; }
          const codes = near.map(m => look(line, m, q.p, q.j).code), rest = codes.filter((k, n) => near[n] !== l && k >= 0 && k < 4), odd = v < 4 && rest.length && !rest.includes(v);
          const fill = lone ? fillFor(c, l, scale) : odd ? COLOR.diff : '#fff', inset = Math.min(1, s * 0.06);
          box(x + inset, ys + 0.5, s - 2 * inset, hs - 1, fill, v % 2 ? Math.min(s, hs) * 0.46 : Math.min(3, s * 0.2), lone || odd ? '' : '#A9B3C2', 1);
          if (glyphs > 0) { c.globalAlpha = glyphs; type(wide, true, MONO); c.textAlign = 'center'; if (lone) { c.lineWidth = 3; c.strokeStyle = 'rgba(0,0,0,.45)'; c.strokeText(BASES[v], x + s / 2, mid + wide * 0.35); } c.fillStyle = lone || odd ? '#fff' : COLOR.ink; c.fillText(BASES[v], x + s / 2, mid + wide * 0.35); }
        });
        c.globalAlpha = 1;
        // codons and amino acids: each genome is read with its own bases
        if (codons > 0) {
          c.globalAlpha = codons;
          const groups = [];
          columns.forEach((q, i) => {
            const gene = owner[i], v = cells[i];
            if (gene < 0 || v.x === undefined) return;
            const r = reading(line, l, gene, v); if (!r) return;
            const n = r.count(v.x), k = Math.floor(n / 3), old = groups[groups.length - 1];
            if (n < 0 || k >= r.codons + 3000) return;
            if (old && old.gene === gene && old.k === k && old.r === r) old.to = q.u + 1; else groups.push({ gene, k, r, from: q.u, to: q.u + 1, p: q.p });
          });
          for (const q of groups) {
            const after = q.r.stop !== null && q.k > q.r.stop, x = X(q.from) + 0.5, e = X(q.to) - 0.5, m = (Math.max(x, g.x0) + Math.min(e, g.x1)) / 2, high = y.geneHigh;
            if (after) { c.fillStyle = COLOR.line; c.fillRect(x, y.genes + high / 2 - 1, e - x, 2); continue; }
            const v = q.r.codon(q.k), o = orfsOf(at.ref)[q.gene], mineBase = own ? null : Math.floor((o.strand ? o.end - 1 - q.p : q.p - o.start) / 3), other = own ? null : codonOf(line, at.ref, q.gene, mineBase), odd = other && other.aa !== v.aa, stop = v.aa === '*';
            // a box with a tip: it shows the direction in which the gene is read
            const tip = Math.min(5, (e - x) / 4), top = y.genes, left = !!o.strand;
            c.beginPath(); c.moveTo(left ? x + tip : x, top); c.lineTo(left ? e : e - tip, top); c.lineTo(left ? e - tip : e, top + high / 2); c.lineTo(left ? e : e - tip, top + high); c.lineTo(left ? x + tip : x, top + high); c.lineTo(left ? x : x + tip, top + high / 2); c.closePath();
            c.fillStyle = stop ? COLOR.ink : odd ? '#F8DDE8' : q.k % 2 ? '#DFE5EE' : '#F4F6FA'; c.fill(); c.strokeStyle = odd ? COLOR.diff : COLOR.soft; c.lineWidth = odd ? 2.5 : 1; c.stroke();
            const t = e - x > 92 ? `${v.letters} ${AMINO3[v.aa]}` : e - x > 26 ? AMINO3[v.aa] : e - x > 12 ? v.aa : '';
            type(e - x > 92 ? 15 : 13, true);
            if (t && Math.min(e, g.x1) - Math.max(x, g.x0) >= c.measureText(t).width + (x < g.x0 || e > g.x1 ? 8 : 0)) say(t, m, y.genes + 16, { size: e - x > 92 ? 15 : 13, bold: true, align: 'center', fill: stop ? '#fff' : odd ? COLOR.diff : COLOR.ink });
          }
          c.globalAlpha = 1;
        }
      }
      // predicted genes as arrows
      if (genes > 0 && codons < 1) {
        c.globalAlpha = genes * (1 - codons);
        const holes = inView(holesOf(line, l), u0, u1).filter(q => (q.to - q.from) * s > 3);
        const here = inView(genesOn(line, l), u0, u1), main = own ? here.find(q => q.i === mainGene) : null;
        for (const q of main ? [...here.filter(q => q !== main), main] : here) {          // the gene of the chosen place lies on top
          const x = Math.max(g.x0 - 20, X(q.from)), e = Math.min(g.x1 + 20, X(q.to)), high = y.geneHigh - 2, top = y.genes + 1, tip = Math.min(9, (e - x) / 2), chosen = own && q.i === mainGene;
          if (e - x < 1) { c.fillStyle = COLOR.soft; c.fillRect(x, top, 1, high); continue; }
          c.beginPath();
          if (q.left) { c.moveTo(e, top); c.lineTo(e, top + high); c.lineTo(x + tip, top + high); c.lineTo(x, top + high / 2); c.lineTo(x + tip, top); } else { c.moveTo(x, top); c.lineTo(x, top + high); c.lineTo(e - tip, top + high); c.lineTo(e, top + high / 2); c.lineTo(e - tip, top); }
          c.closePath(); c.fillStyle = chosen ? '#FFF3C9' : '#EDF0F5'; c.fill(); c.strokeStyle = chosen ? COLOR.ink : COLOR.soft; c.lineWidth = chosen ? 2 : 1; c.stroke();
          const empty = holes.filter(k => k.from < q.to && k.to > q.from).map(k => [Math.max(x, X(k.from)), Math.min(e, X(k.to))]);
          for (let [a, b] of empty) { if (a < x + 1) a -= 1.5; if (b > e - 1) b += 1.5; c.fillStyle = '#fff'; c.fillRect(a, top - 1.5, b - a, high + 3); c.fillStyle = COLOR.soft; c.fillRect(a, top + high / 2 - 0.75, b - a, 1.5); }
          if (empty.length) continue;
          type(13, chosen);                                // the longest name that has room beside the yellow band, never under it
          const under = main && q !== main && q.from < main.to && q.to > main.from, a = Math.max(x, g.x0, under && q.from >= main.from ? X(main.to) + 4 : 0) + tip / 2, b = Math.min(e, g.x1, under && q.from < main.from ? X(main.from) - 4 : W) - tip / 2;
          if (b - a > 26) for (const name of [`protein ${num(q.i + 1)} of ${l}, ${num(q.aa)} amino acids`, `protein ${num(q.i + 1)}`, num(q.i + 1)]) {
            const long = c.measureText(name).width / 2 + 5, clear = half > 30 || Math.abs((a + b) / 2 - middleOf) > long + half;
            const free = (clear ? [[a, b]] : [[a, Math.min(b, middleOf - half)], [Math.max(a, middleOf + half), b]]).map(([m, n]) => [(m + n) / 2, n - m]).filter(q => q[1] > 2 * long).sort((m, n) => n[1] - m[1])[0];
            if (free) { say(name, free[0], top + 15, { size: 13, align: 'center', bold: chosen }); break; }
          }
        }
        c.globalAlpha = 1;
      }
      // marks above the body: bars for many differences, single marks for few
      const base = y.body - 1;
      if (bars > 0) {
        c.globalAlpha = bars; c.fillStyle = COLOR.diff;
        const n = Math.ceil(g.width / 3), size = 3 / s, most = topRate(at.ref);
        let old = upTo(mine.at, u0);
        for (let i = 0; i < n; i++) { const next = upTo(mine.at, u0 + (i + 1) * size), v = 1000 * (next - old) / size; old = next; if (v) { const h = Math.max(1.5, (y.marks - 2) * Math.min(1, v / most)); c.fillRect(g.x0 + 3 * i, base - h, 2.4, h); } }
        if (far > 0.4) { c.fillStyle = COLOR.soft; c.fillRect(g.x0, y.y + 2, g.width, 0.75); say(`${num(most)} per 1,000 bases`, g.x0 + 4, y.y + 16, { size: 13, fill: COLOR.soft, halo: true }); }
        c.globalAlpha = 1;
      }
      if (dots > 0) {
        const show = dots * (1 - part(s, 2, 3)), top = y.y + 7 + (y.marks - 24) * 0.6;
        if (show > 0) for (let i = i0; i < i1; i++) {
          const q = mine.list[i], x = (X(q.from) + X(q.to)) / 2, on = q === site, r = on ? 6 : 4;
          c.globalAlpha = show; c.strokeStyle = COLOR.diff; c.lineWidth = on ? 2.5 : 1.4; c.beginPath(); c.moveTo(x, base); c.lineTo(x, top + r); c.stroke();
          c.beginPath(); if (q.large) c.rect(x - r, top - r + 1, 2 * r, 2 * r); else if (q.kind) { c.moveTo(x - r - 1, top - r + 1); c.lineTo(x + r + 1, top - r + 1); c.lineTo(x, top + r + 1); c.closePath(); } else c.arc(x, top, r, 0, 7);
          c.fillStyle = q.changes || q.large ? COLOR.diff : '#fff'; c.fill(); c.lineWidth = 1.8; c.stroke();
        }
        c.globalAlpha = 1;
      }
      // the position of the chosen place in this genome
      const label1 = part(s, 3, 4);                       // the marks above the body are gone before the words come
      if (label1 > 0) {
        c.globalAlpha = label1; type(14, true);
        const q = look(line, l, site ? site.r : at.p), t = `${site ? (site.rows.includes(l) ? 'different' : 'same') + ', ' : ''}${q.x === undefined ? (q.code === GAP ? 'no base' : 'no partner') : where(l, q.x) + (q.turn ? ', reverse strand' : '')}`, room = c.measureText(t).width / 2 + 5, x = Math.max(g.x0 + room, Math.min(g.x1 - room, middleOf));
        labelsLast.push([t, x, y.y + 18, room, label1, site && site.rows.includes(l) ? COLOR.diff : COLOR.ink]); c.globalAlpha = 1;
      }
      // words in a large empty place
      if (!own && tiles === 0) for (const q of inView({ list: site && site.kind >= MISSING ? [site] : [], at: [site?.from ?? 0], longest: sites.longest }, u0, u1)) if ([LOST, DIVERGENT, MISSING].includes(q.kind) && q.seen.some(k => k.l === l) && X(q.to) - X(q.from) > 190) say(`no partner for ${many(q.n, 'base')}`, (Math.max(g.x0, X(q.from)) + Math.min(g.x1, X(q.to))) / 2, mid + 5, { align: 'center', halo: true });
    }
    // the frame of the chosen place, and what the present box of the chain speaks about
    c.strokeStyle = AMBER; c.lineWidth = 2; c.globalAlpha = 1 - tiles; for (const q of bands) c.strokeRect(middleOf - half, q.top, 2 * half, q.end - q.top);
    c.globalAlpha = tiles; c.lineWidth = 3; if (tiles > 0) for (const l of near) { const y = slot(l); c.strokeRect(middleOf - half, y.body - 1.5, 2 * half, y.high + 3); }
    c.globalAlpha = 1;
    if (site && station === 'who') for (const l of site.rows.filter(m => near.includes(m))) { const y = slot(l); c.strokeStyle = COLOR.ink; c.lineWidth = 3; c.strokeRect(g.x0 + 1.5, y.y + 2, g.width - 3, g.row - 6); }
    const o = mainGene >= 0 ? orfsOf(at.ref)[mainGene] : null, drawn = ownGenes.find(q => q.i === mainGene), frameAt = (x, e, l) => { const y = slot(l); x = Math.max(x, g.x0 + 2); e = Math.min(e, g.x1 - 2); if (e > x) { c.strokeStyle = COLOR.ink; c.lineWidth = 3; c.strokeRect(x, y.genes - 3, e - x, y.geneHigh + 6); } };
    if (station === 'where' && drawn) frameAt(X(drawn.from) - 2, X(drawn.to) + 2, at.ref);
    if (station === 'so' && drawn && site && site.kind <= MISSING && !site.large) {
      if (site.kind) for (const l of near) { if (o.strand) frameAt(g.x0, X(site.to), l); else frameAt(X(site.from), g.x1, l); }       // an indel: everything after it, in the direction of the gene
      else { const n = Math.floor((o.strand ? o.end - 1 - site.r : site.r - o.start) / 3), p = o.strand ? o.end - 3 * n - 3 : o.start + 3 * n; for (const l of near) frameAt(X(line.column(p)) - 2, X(line.column(p + 2) + 1) + 2, l); }
    }
    for (const [t, x, y, room, alpha, fill] of labelsLast) { c.globalAlpha = alpha; box(x - room, y - 14, 2 * room, 19, 'rgba(255,255,255,.94)', 4); say(t, x, y, { bold: true, align: 'center', fill }); }
    c.globalAlpha = 1;
    c.restore();

    // the names of the rows
    for (const l of labels) { const y = slot(l), b = W < 560 ? 26 : 30; box(2, y.body + y.high / 2 - 15, b, 30, fillFor(c, l, scale), 5); c.lineWidth = 3; type(19, true); c.textAlign = 'center'; c.strokeStyle = 'rgba(0,0,0,.4)'; c.strokeText(l, 2 + b / 2, y.body + y.high / 2 + 7); c.fillStyle = '#fff'; c.fillText(l, 2 + b / 2, y.body + y.high / 2 + 7); }
    // how high are we? the width of the view in words, and a ruler
    const long = round(Math.min(170, g.width * 0.3) / s, false), size = long * s, y = H - 9;
    const ruler = many(long, 'base'), whole = w >= line.total * 0.98, kind = whole ? 'The whole genome' : heightWords(w), wideNow = whole ? kind : `${kind}: ${many(Math.round(w), 'base')} across`;
    type(15, true);
    const roomLeft = g.width - size - c.measureText(ruler).width - 24, title = [wideNow, wideNow.replace(' across', ''), kind].find(t => c.measureText(t).width < roomLeft);
    if (title) say(title, g.x0, y, { size: 15, bold: true });
    c.fillStyle = COLOR.ink; c.fillRect(g.x1 - size, y - 5, size, 3); c.fillRect(g.x1 - size, y - 11, 2, 15); c.fillRect(g.x1 - 2, y - 11, 2, 15);
    say(ruler, g.x1 - size - 8, y, { size: 15, bold: true, align: 'right' });
    c.restore();
  }
  const HEIGHT_WORDS = [[150000, 'A large region'], [8000, 'A region with genes'], [2600, 'A few genes'], [260, 'One gene'], [26, 'Single bases'], [0, 'Codons']], heightWords = w => HEIGHT_WORDS.find(q => w > q[0])[1];

  // ----- the figure: canvas, buttons, height slider, chain -----
  let box = null, canvas = null, size = { W: 0, H: 0, scale: 1 }, flight = 0, waiting = 0, due = 0;       // flight = the running animation
  const $ = q => box.querySelector(q), heightOf = () => { const n = labels.length; return 116 + n * (n === 2 ? 92 : 84); };
  const lowest = () => Math.max(9, geometry(size.W, size.H, labels.length).width / 50), widest = () => lineOf(at.ref).total;
  const toSlider = w => Math.round(1000 * Math.log(w / lowest()) / Math.log(widest() / lowest())), fromSlider = v => lowest() * Math.exp(v / 1000 * Math.log(widest() / lowest()));
  const extent = () => { const line = lineOf(at.ref), s = at.site; return s ? [s.from, s.to] : [line.column(at.p), line.column(at.p) + 1]; };
  // The view that answers each question of the chain
  function stationView(name) {
    const line = lineOf(at.ref), s = at.site, [a, b] = extent(), n = b - a, wide = geometry(size.W, size.H, labels.length).width, mid = (a + b) / 2, big = n > wide / 18, fit = (u, w) => ({ u, w: Math.min(line.total, Math.max(lowest(), w)) });
    if (name === 'top') return { u: line.total / 2, w: line.total };
    const i = s ? geneOf(line, s) : geneAt(line, at.p), o = i >= 0 ? orfsOf(at.ref)[i] : null;
    if (name === 'where') { if (o && !big) { const x = line.column(o.start), y = line.column(o.end); return fit((x + y) / 2, 1.25 * (y - x)); } return fit(mid, Math.max(3000, 2.2 * n)); }
    if (name === 'why') return fit(mid, Math.max(20000, 6 * n));
    if (big) return name === 'sure' ? fit(a, wide / 16) : fit(mid, 1.5 * n);
    if (name === 'who') return fit(mid, Math.max(wide / 24, 1.6 * n));
    if (name === 'so') { if (!o) return fit(mid, 400); if (n > 1 || s?.kind) return fit(mid + (o.strand ? -1 : 1) * wide / 100, wide / 30); const c = Math.floor((o.strand ? o.end - 1 - line.base(Math.floor(a)).p : line.base(Math.floor(a)).p - o.start) / 3), x = line.column(o.strand ? o.end - 3 * c - 2 : o.start + 3 * c + 1); return fit(x + 0.5, wide / 48); }
    if (name === 'sure') return fit(mid, wide / 10);
    return fit(mid, Math.max(wide / 15.5, 1.6 * n));       // what
  }
  const heights = () => [['Whole genome', stationView('top').w], ...(widest() > 150000 ? [['Region', 40000]] : []), ['Gene', Math.min(widest() / 3, 2500)], ['Bases', stationWidth()], ['Codon', lowest()]];
  const stationWidth = () => geometry(size.W, size.H, labels.length).width / 15.5;

  function keepInside(v) { const t = widest(), w = Math.max(lowest(), Math.min(t, v.w)); return { w, u: w >= t ? 1 + (t - 1) / 2 : Math.max(1 + w / 2 - w * 0.05, Math.min(t + 1 - w / 2 + w * 0.05, v.u)) }; }
  function draw() {
    due = 0;
    if (!canvas || !size.W) return;
    Object.assign(at, keepInside(at));
    paint(canvas.getContext('2d'), size.W, size.H, at, size.scale, at.station);
    const slider = $('#height'), v = toSlider(at.w);
    slider.setAttribute('aria-valuetext', at.w >= widest() * 0.98 ? 'The whole genome' : `${heightWords(at.w)}, ${many(Math.round(at.w), 'base')} across`);
    if (Number(slider.value) !== v) slider.value = v;
    mark();
  }
  const redraw = () => { if (!due) due = requestAnimationFrame(draw); };
  // The present box of the chain: the station that we fly to, or the station whose height is nearest
  let marked = '';
  function mark() {
    const now = at.station || STATIONS.map(([id]) => [Math.abs(Math.log(stationView(id).w / at.w)), id]).sort((x, y) => x[0] - y[0])[0][1];
    if (now === marked) return;
    marked = now;
    box.querySelectorAll('.way li').forEach(q => { const on = q.dataset.station === now; q.classList.toggle('now', on); if (on) q.setAttribute('aria-current', 'step'); else q.removeAttribute('aria-current'); });
  }
  // One movement for everything: the same way and the same easing. With "reduce motion", the view jumps.
  function flyTo(goal, then) {
    cancelAnimationFrame(flight); flight = 0;
    const from = keepInside(at), to = keepInside(goal), way = smoothWay(from, to), long = Math.max(350, Math.min(5200, way.length * 480));
    const land = () => { flight = 0; Object.assign(at, to); draw(); then?.(); };
    if (CALM_MOTION.matches || !(way.length > 0.002) || document.hidden) return land();
    let begin = 0;
    const move = now => {
      begin = begin || now;
      const t = Math.min(1, (now - begin) / long), e = t < 0.5 ? 4 * t * t * t : 1 - Math.pow(2 - 2 * t, 3) / 2, eased = 0.35 * t + 0.65 * e;      // slow, fast, slow
      if (t >= 1) return land();
      Object.assign(at, way.at(eased)); flight = requestAnimationFrame(move); draw();
    };
    flight = requestAnimationFrame(move);
  }
  function stop() { at.playing = false; clearTimeout(waiting); cancelAnimationFrame(flight); flight = 0; if (box) { const b = $('[data-fly="play"]'); if (b) { b.textContent = 'Play the whole way'; } $('.way')?.classList.remove('playing'); } }
  const goStation = (name, then) => { at.station = name; flyTo(stationView(name), then); };
  // From the whole genome down to the base, and then from question to question
  function play() {
    stop(); at.playing = true; $('[data-fly="play"]').textContent = 'Stop'; $('.way').classList.add('playing');
    const queue = STATIONS.map(q => q[0]), wait = (ms, f) => { waiting = setTimeout(() => { if (at.playing) f(); }, ms); };
    const next = () => { const name = queue.shift(); if (!name) return stop(); goStation(name, () => { if (!at.playing) return; const words = $(`.way li[data-station="${name}"]`).innerText.length, ms = Math.max(3000, Math.min(8000, 1400 + 26 * words)); box.style.setProperty('--stay', `${ms}ms`); wait(ms, next); }); };
    at.station = 'what'; flyTo(stationView('top'), () => wait(900, next));
  }

  // ----- the text under the view -----
  function tell() {
    const line = lineOf(at.ref), words = story(), list = chosenSites(at.ref, at.filter), i = at.site ? list.indexOf(at.site) : -1, name = FILTERS.find(f => f[0] === at.filter)[1];
    for (const [id] of STATIONS) $(`.way li[data-station="${id}"] .answer-of`).innerHTML = words[id];
    $('#zoom-count').textContent = `${label()}. ${!sitesOf(at.ref).list.length ? '' : i >= 0 ? `Number ${num(i + 1)} of ${num(list.length)} (${name}).` : `${many(list.length, 'place')} in the list "${name}".`}${at.ref === HOME ? '' : ` The rows follow genome ${at.ref} now, because genome ${HOME} does not have this DNA.`}`;
    canvas.setAttribute('aria-label', `Moving view of the genomes ${labels.join(', ')}. ${label()}. The chain and the letters below give the same facts as text. Keys: left and right move, up and down change the height, plus goes closer and minus goes away, Enter goes to the nearest difference.`);
    const options = $('#zoom-filter');
    if (options && options.dataset.ref !== at.ref) { options.dataset.ref = at.ref; options.innerHTML = FILTERS.map(([id, words]) => { const n = chosenSites(at.ref, id).length; return `<option value="${id}"${n ? '' : ' disabled'}${id === at.filter ? ' selected' : ''}>${words} (${num(n)})</option>`; }).join(''); }
    $('#zoom-letters').innerHTML = letterTable(line);
    marked = ''; mark();
    // the yellow marks in the dot plots
    document.querySelectorAll('[data-lens]').forEach(q => { const on = q.dataset.lens === at.ref; q.setAttribute('visibility', on ? 'visible' : 'hidden'); if (on) q.setAttribute('x', (Number(q.dataset.x0) + ((at.site ? at.site.r : at.p) - 1) / Number(q.dataset.per)).toFixed(1)); });
  }
  // The letters around the chosen place as text: 30 columns on each side
  const around = (line, count = 15) => { const [a, b] = extent(), from = Math.max(1, Math.floor(a) - count), to = Math.min(line.total, Math.min(Math.ceil(b) - 1, Math.floor(a) + 60) + count); return Array.from({ length: to - from + 1 }, (_, i) => ({ u: from + i, ...line.base(from + i) })); };
  // A position without the name of its contig, if the base before it in the row has the same contig
  const shortCell = (l, x, first) => { const g = seqOf(l), i = contigAt(g, x); return i === contigAt(g, first) ? num(x - g.contigs[i].start + 1) : cell(l, x); };
  function letterTable(line) {
    const columns = around(line), [a, b] = extent(), i = at.site ? geneOf(line, at.site) : geneAt(line, at.p), show = v => (v.code === GAP ? '-' : v.code === OFF ? '.' : BASES[v.code]);
    const rows = rowsNear(line).map(l => {
      const cells = columns.map(q => look(line, l, q.p, q.j)), own = cells.filter(q => q.x !== undefined), chosen = cells.filter((q, n) => columns[n].u >= Math.floor(a) && columns[n].u < b && q.x !== undefined), base = chosen[0];
      const r = i >= 0 && base ? reading(line, l, i, base) : null, c = r ? Math.floor(r.count(base.x) / 3) : -1, v = r && c >= 0 ? r.codon(c) : null;
      return [badge(l), own.length ? cell(l, own[0].x) : '-', `<code class="around">${cells.map((q, n) => (columns[n].u >= Math.floor(a) && columns[n].u < b ? `<mark>${show(q)}</mark>` : show(q))).join('')}</code>`, own.length ? shortCell(l, own[own.length - 1].x, own[0].x) : '-', own.length ? (own[0].turn ? 'reverse' : 'forward') : '-', v ? `<span class="nowrap">${v.letters} ${AMINO3[v.aa]} (codon ${num(c + 1)})</span>` : '-'];
    });
    return `<div class="scroll"><table><thead><tr>${['Genome', 'First base', 'Letters', 'Last base', 'Strand', 'Codon here'].map(h => `<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr>${r.map((c, n) => (n ? `<td>${c}</td>` : `<th scope="row">${c}</th>`)).join('')}</tr>`).join('')}</tbody></table></div><p class="small">A dash (-) means: no base here. A dot means: not aligned. The letters are on the forward strand of genome ${at.ref}. ${i >= 0 ? `The last column is the codon that each genome reads at the marked place (protein ${num(i + 1)} of ${at.ref}). ` : ''}At most 60 bases of the difference are shown.</p>`;
  }

  // ----- moving to a place -----
  const select = (site, p) => { at.site = site; at.p = site ? Math.max(1, site.r) : p; };
  function show(ref, p, fly = true) {
    const g = seqOf(ref), c = g.contigs[contigAt(g, Math.max(1, p))], q = Math.max(c.start, Math.min(c.start + c.length - 1, Math.round(p))), old = at.ref;
    at.ref = ref;
    const { list } = sitesOf(ref), here = list.filter(s => s.r === q).sort((x, y) => (x.kind === 0 ? 0 : 1) - (y.kind === 0 ? 0 : 1) || y.n - x.n)[0];
    select(here || null, q);
    arrive('what', fly && old === ref);
  }
  function arrive(station, fly = true) {
    if (!box) return;
    stop(); at.station = station; tell();
    if (fly) goStation(station); else { Object.assign(at, stationView(station)); draw(); }
  }
  // k = "AB": p is a base of genome A. The place moves to the usual base line, if it has a partner there: then all genomes are in rows.
  // But a difference that only the own base line shows (for example in a repeat, where the alignments do not agree) stays on its own base line.
  R.openPlace = (k, p) => {
    const l = k[0], q = Math.round(p), home = l !== HOME && isOpen(pairOf(l, HOME)) ? lift(lineOf(HOME), l, q) : null;
    if (home && (sitesOf(HOME).list.some(s => Math.abs(s.r - home.p) <= 1) || !sitesOf(l).list.some(s => s.r === q))) show(HOME, home.p); else show(l, q);
  };
  R.nextPlace = by => {
    const list = chosenSites(at.ref, at.filter), [a] = extent();
    if (!list.length) return;
    let i = at.site ? list.indexOf(at.site) : -1;
    if (i >= 0) i += by; else i = by > 0 ? list.findIndex(s => s.from > a) : list.length - 1 - [...list].reverse().findIndex(s => s.from < a);
    select(list[(i + list.length) % list.length] || list[0]); arrive('what');
  };
  // "Go to position": a number, or contig name:number. Wrong input gets an answer, never silence.
  R.typedPlace = () => {
    const input = document.getElementById('goto'), note = document.getElementById('goto-note'), l = document.getElementById('goto-genome').value, g = seqOf(l), m = /^(?:(.+):)?\s*(\d[\d, ]*)$/.exec(input.value.trim());
    const say = t => { note.textContent = t; };
    if (!m) return say(`Please type a position, for example 1200${g.contigs.length > 1 ? ` or ${g.contigs[0].name}:500` : ''}.`);
    const c = m[1] ? g.contigs.find(q => q.name.toLowerCase() === m[1].trim().toLowerCase()) : g.contigs[0], p = Number(m[2].replace(/[, ]/g, ''));
    if (!c) return say(`Genome ${l} has no contig with the name "${m[1]}".`);
    if (p < 1 || p > c.length) return say(`${g.contigs.length > 1 ? c.name : 'Genome ' + l} has positions 1 to ${num(c.length)}.`);
    say(''); R.openPlace(l + (others(l)[0] || ''), c.start + p - 1);
  };
  // One height up or down
  function climb(by) {
    const list = heights().map(q => q[1]), next = by > 0 ? [...list].reverse().find(w => w > at.w * 1.15) : list.find(w => w < at.w / 1.15);
    stop(); if (!next) return;
    at.station = ''; const [a, b] = extent(); flyTo({ u: next >= widest() ? widest() / 2 : by > 0 || Math.abs(at.u - (a + b) / 2) < at.w / 2 ? (a + b) / 2 : at.u, w: next });
  }

  // ----- mouse, touch and keys -----
  const under = event => { const r = canvas.getBoundingClientRect(), g = geometry(size.W, size.H, labels.length), x = event.clientX - r.left, y = event.clientY - r.top; return { x, y, u: y < 50 ? (x - g.x0) / g.width * widest() : at.u + (x - g.x0) / g.width * at.w - at.w / 2, top: y < 50, row: labels[Math.floor((y - g.top) / g.row)], s: (y < 50 ? g.width / widest() : g.width / at.w), inside: x >= g.x0 - 2 && x <= g.x1 + 2 }; };
  const nearest = (u, reach, row) => { const q = sitesOf(at.ref), list = (row && q.marks[row]) || q; let best = null; const n = upTo(list.at, u); for (let i = Math.max(0, n - 40); i < Math.min(list.list.length, n + 40); i++) { const s = list.list[i], d = u >= s.from && u <= s.to ? 0 : Math.min(Math.abs(u - s.from), Math.abs(u - s.to)); if (d <= reach && (!best || d < best.d || (d === best.d && s.n < best.s.n))) best = { s, d }; } return best?.s; };
  function listen() {
    let drag = null;
    box.addEventListener('click', event => {
      const b = event.target.closest('[data-fly]'), li = event.target.closest('.way li');
      if (b) { if (b.dataset.fly === 'play') { if (at.playing) stop(); else play(); } else if (b.dataset.fly === 'up') climb(1); else { const h = heights()[Number(b.dataset.fly)]; stop(); at.station = ''; const [x, y] = extent(); flyTo({ u: h[1] >= widest() ? widest() / 2 : (x + y) / 2, w: h[1] }); } } else if (li && !String(getSelection())) { stop(); goStation(li.dataset.station); }
    });
    box.addEventListener('change', event => { if (event.target.id === 'zoom-filter') { stop(); at.filter = event.target.value; tell(); } });
    $('#height').addEventListener('input', event => { stop(); at.station = ''; const [a, b] = extent(), w = fromSlider(Number(event.target.value)); at.u = Math.abs(at.u - (a + b) / 2) < Math.max(at.w, w) ? (a + b) / 2 : at.u; at.w = w; redraw(); });
    canvas.addEventListener('pointerdown', event => { if (event.button) return; drag = { x: event.clientX, u: at.u, moved: false, id: event.pointerId }; });
    canvas.addEventListener('pointermove', event => {
      if (drag) {
        const dx = event.clientX - drag.x;
        if (!drag.moved && Math.abs(dx) > 5) { drag.moved = true; stop(); at.station = ''; canvas.setPointerCapture(drag.id); }
        if (drag.moved) { at.u = drag.u - dx * at.w / geometry(size.W, size.H, labels.length).width; redraw(); }
        return;
      }
      const q = under(event), line = lineOf(at.ref);
      let words = '';
      if (q.inside && !flight && q.u >= 1 && q.u < line.total + 1) {
        const s = nearest(q.u, q.top ? 0 : 5 / q.s, q.row), p = line.base(Math.floor(q.u)).p, i = at.w < 200000 ? geneAt(line, p) : -1;
        words = s && !q.top ? `${cap(KIND_WORDS[s.kind])}${s.kind ? ` of ${many(s.n, 'base')}` : ''} at ${where(at.ref, s.r)}. Click to follow it.` : `Position ${where(at.ref, Math.min(line.size, p))} of ${at.ref}${i >= 0 ? `, protein ${num(i + 1)}` : ''}. Click to fly there.`;
      }
      if (words) canvas.dataset.tip = words; else delete canvas.dataset.tip;
    });
    canvas.addEventListener('pointercancel', () => { drag = null; });
    canvas.addEventListener('pointerup', event => {
      const moved = drag?.moved; drag = null;
      if (moved || event.button) return;
      const q = under(event), line = lineOf(at.ref);
      if (!q.inside || q.u < 1 || q.u >= line.total + 1) return;
      const s = q.top ? null : nearest(q.u, 5 / q.s, q.row), close = !q.top && at.w <= stationWidth() * 1.6;
      if (s && (close || at.w < 60000)) { select(s); return arrive('what'); }
      select(null, line.base(Math.floor(q.u)).p); stop(); at.station = close ? 'what' : ''; tell();
      const down = heights().map(h => h[1]).find(w => w < at.w / 1.15) || at.w;
      flyTo({ u: line.column(at.p) + 0.5, w: q.top ? Math.min(40000, widest() / 3) : close ? at.w : down });
    });
    canvas.addEventListener('keydown', event => {
      const k = event.key;
      if (k === 'ArrowUp' || k === '-' || k === 'PageUp') climb(1); else if (k === 'ArrowDown' || k === '+' || k === 'PageDown') climb(-1);
      else if (k === 'ArrowLeft' || k === 'ArrowRight') { stop(); at.station = ''; at.u += (k === 'ArrowLeft' ? -1 : 1) * Math.max(1, at.w / 12); redraw(); }
      else if (k === 'Home') { stop(); at.station = ''; flyTo(stationView('top')); } else if (k === 'Enter') { const { list, at: x } = sitesOf(at.ref), i = upTo(x, at.u), s = [list[i - 1], list[i]].filter(Boolean).sort((a, b) => Math.abs(a.from - at.u) - Math.abs(b.from - at.u))[0]; if (s) { select(s); arrive('what'); } } else return;
      event.preventDefault(); event.stopPropagation();
    });
    const fit = () => {
      const W = canvas.parentElement.clientWidth, scale = Math.min(2, Math.max(1, window.devicePixelRatio || 1));
      if (!W || (W === size.W && scale === size.scale)) return;
      size = { W, H: heightOf(), scale }; canvas.width = Math.round(W * scale); canvas.height = Math.round(size.H * scale); canvas.style.height = size.H + 'px';
      $('.heights').innerHTML = heights().map(([name, w], i) => `<button data-fly="${i}" style="top:${(100 - toSlider(w) / 10).toFixed(1)}%">${name}</button>`).join('');
      if (!flight && at.station) Object.assign(at, stationView(at.station));
      draw();
    };
    fit();
    if (typeof ResizeObserver !== 'undefined') new ResizeObserver(fit).observe(canvas.parentElement);
    document.fonts?.load?.("700 20px 'Atkinson Hyperlegible Mono'").then(() => document.fonts.load("14px 'Atkinson Hyperlegible Next'")).then(redraw, () => {});
    // on paper: four still pictures of the chosen place
    window.addEventListener('beforeprint', stills);
  }
  function stills() {
    const W = 760, H = size.H || heightOf(), keep = { ...at }, old = size, out = $('.stills');
    size = { W, H, scale: 2 }; out.innerHTML = '';
    let last = Infinity;
    for (const name of ['top', 'why', 'where', 'what', 'so']) {
      const v = keepInside(stationView(name));
      if (v.w > last / 1.6) continue;                      // a large piece has the same view at some stations
      last = v.w;
      const words = v.w >= widest() * 0.98 ? 'The whole genome' : heightWords(v.w), q = document.createElement('canvas'); q.width = W * 2; q.height = H * 2;
      paint(q.getContext('2d'), W, H, v, 2, name === 'top' ? '' : name);
      const f = document.createElement('div'), p = document.createElement('p'); p.className = 'viewname'; p.textContent = `${words}. ${label()}.`; f.append(p, q); out.append(f);
    }
    size = old; Object.assign(at, keep);
  }
  function zoomFigure() {
    if (!openPairs.length) return noGraph('fig-zoom', 'One place, from the whole genome to one codon', [...new Set(pairNames.map(farWords))].join('<br>'));
    const [button, words] = explain('zoom'), numbers = toggle('The letters as text', 'Close the letters', 'numbers', `<div id="zoom-letters"></div>${saveTable('letters_here')}${fastaButton('place', 'Save this place of all genomes (FASTA)', placeFasta)}`), any = sitesOf(HOME).list.length;
    const step = any ? '<button data-fly="play" class="primary">Play the whole way</button><button data-step="1">Fly to the next difference</button><button data-step="-1">Previous</button>' : '';
    return `<figure class="zoomer" id="fig-zoom"><figcaption>${any ? 'Follow one difference: from the whole genome to one codon' : 'Fly through the genomes: from the whole genome to one codon'}</figcaption>
      <div class="steps">${step}<button data-fly="up">Back up</button>${any ? '<label>Show <select id="zoom-filter"></select></label>' : ''}<span class="goto-box"><label>Go to position <input id="goto" size="11" autocomplete="off"></label><label>of <select id="goto-genome" aria-label="Genome of the position">${labels.filter(l => others(l).length).map(l => `<option${l === HOME ? ' selected' : ''}>${l}</option>`).join('')}</select></label><button data-goto>Go</button></span><span id="goto-note" role="status"></span><span id="zoom-count" role="status"></span></div>
      <div id="zoomer"><div class="stage"><canvas tabindex="0" role="img"></canvas></div><div class="altitude"><input type="range" id="height" min="0" max="1000" aria-label="Height: up is the whole genome, down is one codon"><div class="heights"></div></div></div>
      <p class="zoom-key"><span class="key"><i class="dot-full"></i>changes a protein</span><span class="key"><i class="dot-open"></i>does not</span><span class="key"><i class="tri"></i>indel</span><span class="key"><i class="sq"></i>${S.largeEvent} bases or more</span><span class="key"><i style="background:${COLOR.same}"></i>aligned</span><span class="key"><i class="own"></i>extra bases (colour of the genome)</span><span class="key"><i class="empty"></i>no partner</span></p>
      <ol class="way">${STATIONS.map(([id, q], i) => `<li data-station="${id}"><button><span class="number">${i + 1}</span> ${q}</button><div class="answer-of"></div></li>`).join('')}</ol>
      <div class="stills" aria-hidden="true"></div><div class="under">${button}${numbers[0]}</div>${words}${numbers[1]}</figure>`;
  }
  // The place and 500 bases on each side, for all genomes that have a partner there
  function placeFasta() {
    const line = lineOf(at.ref), [a, b] = extent(), columns = [Math.max(1, Math.floor(a) - 500), Math.min(line.total, Math.ceil(b) + 499)].map(u => line.base(u).p);
    return rowsNear(line).map(l => {
      const xs = []; let turn = 0;
      for (let p = columns[0]; p <= columns[1]; p++) { const q = look(line, l, p); if (q.x !== undefined) { xs.push(q.x); turn = q.turn; } }
      if (!xs.length) return null;
      const from = xs.reduce((m, x) => Math.min(m, x), Infinity), to = xs.reduce((m, x) => Math.max(m, x), 0), s = letters(seqOf(l).seq, from, to + 1);
      return [`${l}|${where(l, from)}-${where(l, to).replace(/^.*:/, '')}|${turn ? 'reverse' : 'forward'}`, turn ? [...s].reverse().map(c => ({ A: 'T', C: 'G', G: 'C', T: 'A' }[c] || c)).join('') : s];
    }).filter(Boolean);
  }
  // The first place: the one with most points (see "Explain this"). With the same points: the first one that all genomes read in the same frame
  function firstPlace() {
    const { list } = sitesOf(HOME);
    const most = list.reduce((m, s) => Math.max(m, s.points), 0), top = list.filter(s => s.points === most), line = lineOf(HOME);
    if (top.length) return select(top.find(s => { const i = geneOf(line, s); return i >= 0 && !rowsNear(line).some(l => otherFrame(line, l, i, s.r)); }) || top[0]);
    const c = seqOf(HOME).contigs[0], g = orfsOf(HOME)[0];
    select(null, g ? g.start + 1 : c.start + (c.length >> 1));
  }

  // ----- the graphs of all pairs: side by side with three genomes, one wide graph for a pair -----
  const slim = openPairs.length > 1, W = slim ? 340 : 1000, isFew = k => P(k).snps <= 200, highestOf = list => Math.max(1, ...list.filter(k => !isFew(k)).map(k => highest(density(k, slim ? 170 : 500).rate)));
  const densityFigure = () => {
    const high = highestOf(openPairs), bars = slim ? 170 : 500, rowsOf = k => { const xs = []; return [...topWindows(k)].sort((u, v) => u.from - v.from).map(w => { const x = Math.min(W - 11, Math.max(11, xOf(k[0], (w.from + w.to) / 2, W))); let r = 0; while (xs[r] !== undefined && x - xs[r] < 23) r++; xs[r] = x; return { ...w, x, r }; }); };
    const most = Math.max(0, ...openPairs.filter(k => !isFew(k)).map(k => Math.max(...rowsOf(k).map(m => m.r)) + 1)), above = most * 22 + 8, base = above + (slim ? 130 : 170);
    const ticks = a => (slim ? niceTicks(genome(a).length, 3).filter(t => t < genome(a).length * 0.9) : niceTicks(genome(a).length, 8).filter(t => t < genome(a).length * 0.985)).map(t => { const x = xOf(a, t + 1, W); return text(Math.max(1, x), base + 20, t ? bp(t) : '1', t ? 'middle' : 'start', 'tick'); }).join('') + text(W, base + 20, bp(genome(a).length), 'end', 'tick');
    return together('fig-density', { name: `SNPs per 1,000 aligned bases along the genome: the mean is ${forEqual(k => (P(k).snps ? rateText(snpRate(P(k))) : '0'), openPairs)}`, key: 'density', side: slim,
      words: `${slim ? 'All panels have the same scale. The horizontal axis is the first genome of the pair. ' : ''}${openPairs.every(isFew) ? 'Click a line to fly there.' : 'The numbers mark the windows with most SNPs. They are in the table "Windows with most SNPs". Click a bar or a line to fly there.'}` }, k => {
      const p = P(k), a = k[0];
      if (!p.snps) return none(`There is no SNP between ${a} and ${k[1]}. We compared ${num(p.matches)} bases.`);
      if (isFew(k)) {
        const s = D(k).variants.filter(v => v.type === SNP).map(v => { const x = xOf(a, v.a, W); return line(x, above, x, base, COLOR.diff, 2) + `<rect x="${(x - 4).toFixed(1)}" y="${above - 4}" width="8" height="${base - above + 6}" fill="transparent"${goMark(k, v.a)} data-tip="${esc(`SNP at ${where(a, v.a)} in ${a}`)}"/>`; }).join('');
        return panel(`${many(p.snps, 'SNP')}. Each line is one SNP`, '', svg(W, base + 26, `The SNPs along genome ${a}`, s + line(0, base, W, base, COLOR.soft, 1.5) + ticks(a)));
      }
      // the numbers 1 to 10 stand in rows above the graph, so that they never cover each other
      const { rate, bars: n } = density(k, bars), marks = rowsOf(k), t = niceTicks(high, 3), slot = W / rate.length, y = v => base - (base - above) * Math.min(1, v / Math.max(high, t[t.length - 1])), tip = rateTip(a, rate, ' SNPs per 1,000 aligned bases');
      let s = t.map(v => line(0, y(v), W, y(v))).join('');
      rate.forEach((v, i) => { if (v) s += rect(i * slot, Math.min(y(v), base - 1), slot * 0.85, Math.max(1, base - y(v)), COLOR.diff); });
      s += t.filter(v => v).map(v => text(2, y(v) - 4, String(v), 'start', 'tick halo')).join('');
      rate.forEach((v, i) => { s += rect(i * slot, above, slot, base - above, 'transparent', tip(i), goMark(k, Math.min(span(a), 1 + Math.floor(span(a) * (i + 0.5) / rate.length)))); });
      for (const m of marks) s += line(m.x, m.r * 22 + 20, m.x, base - 2, COLOR.ink, 1, 'stroke-dasharray="2 4" pointer-events="none"') + `<g${goMark(k, m.from)} data-tip="${esc(`Number ${m.rank}: ${many(m.snps, 'SNP')} in the window from ${where(a, m.from)}`)}"><circle cx="${m.x.toFixed(1)}" cy="${m.r * 22 + 11}" r="10.5" fill="${COLOR.ink}"/><text x="${m.x.toFixed(1)}" y="${m.r * 22 + 16}" text-anchor="middle" class="onfill">${m.rank}</text></g>`;
      return panel(`${many(p.snps, 'SNP')}. Each bar is ${n === bars ? `1/${bars} of the genome` : 'one window'}. The highest window has ${num(topWindows(k)[0]?.snps ?? 0)}`, '', svg(W, base + 26, `SNP density along genome ${a}`, s + line(0, base, W, base, COLOR.soft, 1.5) + ticks(a)));
    });
  };
  const windowTables = () => pairTables('tab-windows', 'Windows with most SNPs', openPairs.some(k => P(k).snps) ? 'Windows of 1,000 bases, ten at most. Click a row to fly to its first base in the moving view. The genes are the numbers of the predicted proteins.' : '', k => {
    const top = topWindows(k), a = k[0];
    if (!top.length) return none(`There is no SNP between ${a} and ${k[1]}.`);
    const w = P(k).windows, head = ['No.', `Position in ${a}`, 'SNPs', 'Indels', 'Aligned bases', 'Identity', `Genes of ${a}`];
    const all = { count: w.snps.length, head: ['Contig', 'From', 'To', 'SNPs', 'Indels', 'Aligned bases'], rows: () => w.snps.map((n, i) => { const q = windowPlace(k, i), g = seqOf(a), c = g.contigs[contigAt(g, q.from)]; return [c.name, q.from - c.start + 1, q.to - c.start, n, w.indels[i], w.aligned[i]]; }) };
    return { head, all, rows: top.map(q => ({ go: goTo(k, q.from), cells: [q.rank, `${cell(a, q.from)} to ${cell(a, q.to - 1)}`, num(q.snps), num(q.indels), num(q.aligned), identityText(100 - 100 * q.snps / q.aligned), geneNames(genesIn(a, q.from, q.to))] })) };
  });
  const chart = q => barChart({ ...q, width: W, height: slim ? 260 : 300, left: slim ? 48 : 74 });
  function identityFigure(k) {
    const w = P(k).windows, low = 80, bins = Array.from({ length: 41 }, (_, i) => ({ from: low + i * 0.5, value: 0 }));
    let used = 0, perfect = 0;
    w.aligned.forEach((n, i) => { if (n < 500) return; used++; const id = 100 - 100 * w.snps[i] / n; if (w.snps[i] === 0) perfect++; bins[Math.max(0, Math.min(40, Math.floor((id - low) * 2)))].value++; });
    if (!used) return none('No window of 1,000 bases has 500 aligned bases or more.');
    const name = i => (i === 40 ? '100%' : i === 0 ? 'below 80.5%' : `${bins[i].from}% to ${bins[i].from + 0.5}%`), every = slim ? 10 : 4;
    const items = bins.map((b, i) => ({ value: b.value, label: i % every === 0 ? b.from + '%' : '', fill: i === 40 ? COLOR.same : COLOR.diff, tip: `${many(b.value, 'window')}: ${name(i)}` }));
    return panel(`${num(perfect)} of ${many(used, 'window')} (${pct(perfect / used, 1)}) ${perfect === 1 ? 'has' : 'have'} no SNP${perfect ? ' (grey bar)' : ''}`,
      '', chart({ items, xTitle: 'Identity of the window', yTitle: 'Windows', label: 'Identity of windows' }), 'identity', [['Identity', 'Windows', 'Part of all windows'], bins.map((b, i) => [name(i), num(b.value), pct(b.value / used)]).filter((q, i) => bins[i].value)]);
  }
  function poissonFigure(k) {
    const s = spread(k), p = P(k);
    if (!s.testable) return none(p.snps ? `There ${p.snps === 1 ? 'is' : 'are'} only ${many(s.total, 'SNP')} in ${many(s.count, 'window')} with 500 aligned bases or more. We need at least 20 SNPs and 20 windows for this test.` : 'There is no SNP. So there is nothing to test.');
    const { rows, none: zero } = poissonRows(k);
    const every = Math.ceil(rows.length / (slim ? 6 : 14)), few = v => (v < 0.05 ? '<0.1' : v < 100 ? fix(v, 1) : num(v));
    const items = rows.map((r, i) => ({ value: r.value, mark: r.mark, label: r.last ? `${r.first}+` : i % every === 0 && i < rows.length - (slim ? 3 : 2) ? String(r.first) : '', fill: COLOR.diff, tip: `${r.name} SNPs: ${many(r.value, 'window')}, ${few(r.mark)} expected by chance` }));
    const verdict = s.index > 1 + s.noise ? 'the SNPs are clustered' : s.index < 1 - s.noise ? 'the SNPs are spread more evenly than by chance' : 'chance alone can explain the pattern';
    return panel(`Index of dispersion ${fix(s.index, 1)}: ${verdict}`, `By chance, ${few(zero)} windows would have no SNP. We see ${num(s.none)}.`,
      chart({ items, xTitle: 'SNPs in a window of 1,000 bases', yTitle: 'Windows', label: 'Windows by number of SNPs, observed and expected' }), 'poisson', [['SNPs in the window', 'Windows observed', 'Windows expected by chance'], rows.map(r => [r.name, num(r.value), few(r.mark)])]);
  }
  function spacingFigure(k) {
    const g = gaps(k).gaps;
    if (g.length < 20) return none(g.length ? `There ${g.length === 1 ? 'is' : 'are'} only ${many(g.length, 'pair')} of neighbouring SNPs in one block. We need at least 20 for this graph.` : 'There are no neighbouring SNPs in one block.');
    const rate = g.length / sumOf(g), edges = [1, 2, 3], rows = [];
    for (let v = 4; v <= g[g.length - 1]; v = (v - 1) * 2 + 1) edges.push(v);
    const beyond = d => (rate >= 1 ? (d < 1 ? 1 : 0) : power(1 - rate, d));       // part of the distances above d, if chance alone places the SNPs
    edges.forEach((from, i) => { const to = i + 1 < edges.length ? edges[i + 1] - 1 : from < 4 ? from : (from - 1) * 2; rows.push({ from, to, value: g.filter(v => v >= from && v <= to).length, mark: g.length * (beyond(from - 1) - beyond(to)) }); });
    const near = middle(g), mean = sumOf(g) / g.length, close = rows.slice(0, 5), seenNow = sumOf(close.map(r => r.value)), chance = sumOf(close.map(r => r.mark)), name = r => (r.from === r.to ? String(r.from) : `${num(r.from)}-${num(r.to)}`), every = slim ? Math.ceil(rows.length / 5) : rows.length > 14 ? 2 : 1;
    return panel(`Median distance ${many(near, 'base')}, mean ${num(Math.round(mean))}`, `${num(seenNow)} pairs are ${close[close.length - 1].to} bases apart or closer. By chance it would be ${chance < 0.1 ? 'fewer than 0.1' : num(chance)}.`,
      chart({ items: rows.map((r, i) => ({ value: r.value, mark: r.mark, label: i % every ? '' : num(r.from), fill: COLOR.diff, tip: `${name(r)} bases: ${many(r.value, 'pair')}, ${fix(r.mark, 1)} expected by chance` })), xTitle: slim ? 'Distance to the next SNP (bases)' : 'Distance to the next SNP (bases). The number is the start of each group.', yTitle: 'Pairs of neighbouring SNPs', label: 'Distances between neighbouring SNPs' }), 'spacing', [['Distance (bases)', 'Pairs observed', 'Pairs expected by chance'], rows.map(r => [name(r), num(r.value), r.mark < 0.05 ? '<0.1' : fix(r.mark, 1)])]);
  }
  const landscapeTable = () => {
    const row = (name, pair, note, closed) => ({ name, pair, note, closed });
    return wideTable('tab-landscape', 'The distance between the genomes', `A window has 1,000 bases, and 500 or more of them are aligned. An index of dispersion of 1 means: spread by chance.`, [row('ANI (our method)', p => identityText(p.ani)), row('Aligned part', (p, k) => `${pct(p.afA, 1)} of ${k[0]}, ${pct(p.afB, 1)} of ${k[1]}`, '', true), row('SNPs', p => num(p.snps)), row('SNPs per 1,000 aligned bases', p => (p.snps ? rateText(snpRate(p)) : '0')),
      row('Jukes-Cantor distance', p => (p.distanceJC === null ? 'not available' : p.distanceJC ? fix(p.distanceJC, 6) : '0')), row('Windows without a SNP', (p, k) => (spread(k).count ? `${num(spread(k).none)} of ${num(spread(k).count)}` : '-')),
      row('Index of dispersion', (p, k) => (spread(k).testable ? fix(spread(k).index, 1) : 'not tested')), row('Longest equal stretch', (p, k) => (gaps(k).free.length ? `${many(gaps(k).free.length, 'base')}, at ${cell(k[0], gaps(k).free.a)} of ${k[0]}` : 'none'))]);
  };
  const how = () => method(['The moving view needs no internet. It reads the sequences in this file, and it calculates each letter, codon and amino acid at the moment when it draws them. All rows follow one genome (the base line). Extra bases of another genome get their own columns.',
    'Between two anchors we align every base with dynamic programming (affine gaps). A stretch below 80% identity is not used for SNPs. It becomes a "divergent" segment (level 5). At the ends of a block we continue base by base with a stricter score. If a contig ends there, we also try its other end, because the genome may be a circle.',
    `${LIMITS.speciesAni.text} ${cite('richter2009')}, ${cite('goris2007')}. ${LIMITS.gapLow.text} ${cite('jain2018')}. This limit is debated: ${cite('murray2021')}. ${LIMITS.strainAni.text} ${cite('rodriguez2024')}. ${LIMITS.lettersAni.text} ${cite('yoon2017')}. ${LIMITS.minAf.text} ${cite('shaw2023')}.`,
    `The index of dispersion compares the variation between windows with the variation that chance gives (${cite('fisher1922')}). We use windows with 500 aligned bases or more.`],
    ['ANI = 100 x matches / (matches + SNPs). Indels are not in this number', 'Jukes-Cantor distance = -3/4 x ln(1 - 4/3 x p), p = SNPs / aligned bases', `Gap alignment: ${cite('gotoh1982')}`,
      'Index of dispersion = sum of (x - e)^2 / (e x (1 - r)) over all windows with 500 aligned bases or more, divided by (windows - 1). x = SNPs in the window, e = r x aligned bases of the window, r = SNPs / aligned bases of these windows', 'Range by chance: 1 plus or minus (2 x square root of 2 / (windows - 1) + 2 / SNPs). The last part corrects for small numbers: one single pair of SNPs in one window is no cluster', 'Expected windows with k SNPs = sum over all windows of the binomial probability of k, with n = aligned bases of the window and the probability r',
      'Expected pairs with a distance above d = pairs x (1 - q)^d, with q = 1 / mean distance'], ['match', 'mismatch', 'gapOpen', 'gapExtend', 'endMismatch', 'endGapOpen', 'endWindow', 'splitCells', 'maxCells', 'breakIdentity', 'breakScore'], LINUX.landscape,
    ['dnadiff counts every indel base as an error in its AvgIdentity, so its value is lower', 'FastANI and skani use fragments or k-mers, and skani corrects its value with a trained model', 'each tool decides in its own way which divergent regions still align', 'another window size gives another index of dispersion']);

  return {
    draw: () => section('landscape', { key: zoomFigure(), table: landscapeTable(),
      extra: openPairs.length ? [['fig-density', densityFigure], ['fig-poisson', () => together('fig-poisson', { name: 'Are the SNPs clustered? Windows by their number of SNPs', side: slim, words: `Bars: windows that we see. <span class="key"><i class="ring dark"></i>windows that we expect if chance alone places the SNPs</span>${slim ? ' Each panel has its own scale.' : ''}` }, poissonFigure)],
        ['fig-spacing', () => together('fig-spacing', { name: 'Distance to the next SNP', side: slim, words: `Bars: pairs of neighbouring SNPs that we see. <span class="key"><i class="ring dark"></i>expected if chance alone places the SNPs</span>${slim ? ' The number is the start of each group. Each panel has its own scale.' : ''}` }, spacingFigure)],
        ['fig-identity', () => together('fig-identity', { name: 'Identity of the windows of 1,000 bases', side: slim, words: `Each bar is the number of windows with this identity. A long tail to the left means that some regions are much more different than others.${slim ? ' All panels have the same horizontal axis. Each panel has its own vertical scale.' : ''}` }, identityFigure)], ['tab-windows', windowTables]] : [], method: how() }),
    after: root => {
      box = root.querySelector('#fig-zoom.zoomer'); if (!box) return;
      canvas = box.querySelector('canvas'); listenFasta(box); firstPlace(); at.station = 'what'; tell(); listen();      // first the words, then the picture
    },
  };
};
