#!/usr/bin/env python3
"""The reasoning of 3GZ (engine/conclusion.cpp, docs/REASONING.md): does the conclusion say only what the numbers allow?
    python3 tests/reasoning_cases.py [--engine COMMAND] [--show CASE ...]
Part 1: all combinations of the classes of two and three pairs, and random numbers. It needs a C++ compiler (c++, g++ or clang++).
Part 2: small planted genomes. We know what was changed, so we know what the texts must say.
--show prints all texts of a case of part 2, for people who want to read them; "--show list" prints the names of the cases.

The checker below was written from docs/REASONING.md. It does not use the code or the classes of the engine: it reads each
sentence of the headline, and asks if the numbers of the pairs make this sentence true. A sentence that it does not know is a FAIL."""
import argparse, itertools, json, os, random, re, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
import built
parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
built.add_option(parser); parser.add_argument('--show', nargs='+', metavar='CASE', default=[])
OPTIONS = parser.parse_args(); ENGINE = built.command(OPTIONS.engine)
ROOT = built.ROOT; HERE = os.path.join(ROOT, 'tests'); R = random.Random(11); bad = 0; START = time.time()

def check(name, wrong, count=''):
    """wrong = list of messages; an empty list is a PASS."""
    global bad; bad += bool(wrong)
    print(('FAIL  ' if wrong else 'PASS  ') + name + (f' ({count})' if count else '') + ''.join('\n      ' + str(w)[:900] for w in wrong[:5]), flush=True)

# ---------------------------------------------------------------- what is true for one pair (docs/REASONING.md, table 1)

class Pair:
    """The numbers of one pair, and the statements that they allow. ani = None: it was not possible to measure it."""
    def __init__(p, name, letters, circle, copies, mode, ani, af, contain, aai=0, share=0):
        p.name, p.letters, p.circle, p.copies, p.mode, p.ani, p.af, p.contain, p.aai, p.share = name, letters, circle, copies, mode, ani or None, af, contain, aai, share
        p.low, p.high = min(af), max(af)
        p.equal = letters or circle
        p.measured = not p.equal and not copies and mode != 'proteins' and p.ani is not None
        p.repeated = not p.equal and (copies or p.measured and p.low < .6 and p.ani >= 95 and min(contain) >= .8)
        p.judged = p.measured and not p.repeated and p.low >= .6                # the ANI may say something about strains and species
        a = p.ani or 0
        p.almost = p.judged and a >= 99.99 and p.low >= .99
        p.almost_part = p.judged and a >= 99.99 and p.low < .99
        p.very = p.judged and 96 <= a < 99.99
        p.zone = p.judged and 95 <= a < 96
        p.distant = p.measured and not p.repeated and a < 90
        p.two = p.judged and 90 <= a < 95
        p.inside = p.measured and not p.repeated and p.low < .6 and p.high >= .9 and a >= 95
        p.partly = p.measured and not p.repeated and p.low < .6 and not p.inside and a >= 90
        p.far = not p.equal and not p.repeated and not p.measured
        p.same_species = p.equal or p.almost or p.almost_part or p.very
        p.other_species = p.two or p.distant
        p.near_strain, p.near_species = p.very and a >= 99.9, p.very and a < 96.5 or p.two and a >= 94.5
        p.larger = name[0] if af[0] < af[1] else name[1]                        # less of the larger genome aligns
        p.close = p.equal or p.almost
    CLASSES = {'identical': 'letters', 'same_sequence': 'circle', 'almost_identical': 'almost', 'almost_identical_part': 'almost_part', 'very_similar': 'very',
               'species_limit': 'zone', 'two_species': 'two', 'distant': 'distant', 'partly_similar': 'partly', 'inside': 'inside', 'copies': 'repeated', 'too_different': 'far'}
    def code(p):
        return 'identical' if p.letters else 'same_sequence' if p.circle else next(c for c, f in p.CLASSES.items() if c not in ('identical', 'same_sequence') and getattr(p, f))

# ---------------------------------------------------------------- the sentences of a headline, and when each one is true

G = '([ABC])'
def rule(text, true, claim=None): return re.compile(text.replace('X', G).replace('Y', G)), true, claim
SAME, OTHER = 'one species', 'two species'
PAIR = [   # about genomes X and Y
    rule('Genomes X and Y are identical', lambda p: p.letters),
    rule('Genomes X and Y have the same sequence, but the files are written differently', lambda p: p.circle and not p.letters),
    rule('Genomes X and Y are almost identical', lambda p: p.almost),
    rule('Genomes X and Y are almost identical where they align, but a part of the sequence has no partner', lambda p: p.almost_part),
    rule('Genomes X and Y are very similar', lambda p: p.very),
    rule('Genomes X and Y are very closely related, just below the proposed limit for one strain', lambda p: p.near_strain, SAME),
    rule('Genomes X and Y are probably different strains of the same species, but close to the species limit', lambda p: p.very and p.near_species, SAME),
    rule('Genomes X and Y are different strains of the same species', lambda p: p.very and not p.near_species and not p.near_strain, SAME),
    rule('Genomes X and Y are similar, and exactly at the limit between one and two species', lambda p: p.zone),
    rule('Genomes X and Y are related, but below the usual species limit', lambda p: p.two),
    rule('Genomes X and Y are related, and probably two different species, but close to the species limit', lambda p: p.two and p.near_species, OTHER),
    rule('Genomes X and Y are related, but probably two different species', lambda p: p.two and not p.near_species, OTHER),
    rule('Genomes X and Y are only distantly related', lambda p: p.distant),
    rule('Genomes X and Y are only distantly related, and probably two different species', lambda p: p.distant, OTHER),
    rule('Genomes X and Y are similar only in a part of their sequence', lambda p: p.partly),
    rule('Genomes X and Y share most of their sequence, but one file probably contains the same sequence more than once', lambda p: p.repeated and min(p.contain) >= .8),
    rule('Genomes X and Y are too different to compare base by base', lambda p: p.far),
    rule('But genomes X and Y are written differently', lambda p: p.circle and not p.letters),
    rule('But genomes X and Y are not identical to each other, only almost identical', lambda p: p.almost),
]
PAIR += [(re.compile(form.pattern.replace('Genomes', 'But genomes')), true, claim) for form, true, claim in PAIR if form.pattern.startswith('Genomes')]
part_of = lambda p, small, large: p.inside and p.larger == large
FROM_TO = [   # about genomes X and Y, in this order
    rule('(?:Genome|But genome) X matches a part of genome Y, which has much more sequence', part_of),
    rule('(?:Most|But most) of the sequence of genome X is also in genome Y, but one file probably contains the same sequence more than once', lambda p, x, y: p.repeated and p.contain[p.name.index(x)] >= .8),
]
BOTH = [   # about genome X and each of the other two
    rule('Genome X is identical to both other genomes', lambda p, x: p.letters),
    rule('Genome X has the same sequence as both other genomes, but the files are written differently', lambda p, x: p.circle and not p.letters),
    rule('Genome X is almost identical to both other genomes', lambda p, x: p.almost),
    rule('Genome X is almost identical to both other genomes where they align, but a part of the sequence has no partner', lambda p, x: p.almost_part),
    rule('Genome X is very similar to both other genomes', lambda p, x: p.very),
    rule('Genome X is very closely related to both, close to the proposed limit for one strain', lambda p, x: p.very, SAME),
    rule('Genome X is probably a different strain of the same species, but close to the species limit', lambda p, x: p.very, SAME),
    rule('Genome X is a different strain of the same species', lambda p, x: p.very and not p.near_species and not p.near_strain, SAME),
    rule('Genome X is similar to both, and exactly at the limit between one and two species', lambda p, x: p.zone),
    rule('Genome X is related, but probably another species', lambda p, x: p.two and not p.near_species, OTHER),
    rule('Genome X is related, and probably another species, but close to the species limit', lambda p, x: p.two, OTHER),
    rule('Genome X is only distantly related, and probably another species', lambda p, x: p.distant, OTHER),
    rule('Genome X is more distant, and probably another species', lambda p, x: p.other_species, OTHER),
    rule('Genome X is similar to both other genomes only in a part of the sequence', lambda p, x: p.partly),
    rule('Genome X shares most of its sequence with both, but one file probably contains the same sequence more than once', lambda p, x: p.repeated and min(p.contain) >= .8),
    rule('Genome X is too different from both to compare base by base', lambda p, x: p.far),
    rule('Genome X matches a part of both other genomes, which have much more sequence', lambda p, x: p.inside and p.larger != x),
    rule('Both match a part of genome X, which has much more sequence', lambda p, x: p.inside and p.larger == x),
]
ALL = [   # about all three pairs
    rule('The three genomes are identical', lambda p: p.letters),
    rule('The three genomes have the same sequence, but the files are written differently', lambda p: p.circle and not p.letters),
    rule('The three genomes are almost identical', lambda p: p.almost),
    rule('The three genomes are almost identical where they align, but parts of the sequence have no partner', lambda p: p.almost_part),
    rule('The three genomes are very closely related', lambda p: p.very, SAME),
    rule('The three genomes are probably different strains of the same species, but at least one pair is close to the species limit', lambda p: p.very, SAME),
    rule('The three genomes are three different strains of the same species', lambda p: p.very and not p.near_species and not p.near_strain, SAME),
    rule('The three genomes are similar', lambda p: p.zone),
    rule('The three genomes are related, but probably three different species', lambda p: p.two and not p.near_species, OTHER),
    rule('The three genomes are related, and probably three different species, but at least one pair is close to the species limit', lambda p: p.two, OTHER),
    rule('The three genomes are probably three different species', lambda p: p.other_species and not p.near_species, OTHER),
    rule('The three genomes are probably three different species, but at least one pair is close to the species limit', lambda p: p.other_species, OTHER),
    rule('The three genomes are only distantly related, and probably three different species', lambda p: p.distant, OTHER),
    rule('The three genomes are similar only in a part of their sequence', lambda p: p.partly),
    rule('The three genomes share most of their sequence, but at least one file probably contains the same sequence more than once', lambda p: p.repeated and min(p.contain) >= .8),
    rule('The three genomes are too different to compare base by base', lambda p: p.far),
]
def judge_headline(text, pairs):
    try: return judge_sentences(text, pairs)
    except KeyError as e: return [f'a sentence about a pair that does not exist ({e}): {text}']

def judge_sentences(text, pairs):
    """All mistakes of a headline. pairs = {'AB': Pair, ...}"""
    wrong, told, claims, names = [], set(), {}, ''.join(sorted(set(''.join(pairs))))
    pair = lambda x, y: pairs[''.join(sorted(x + y))]
    def say(list_of_pairs, true, claim, sentence):
        for p in list_of_pairs:
            told.add(p.name)
            if not true(p): wrong.append(f'not true for {p.name}: {sentence}')
            if claim: claims[p.name] = claim
    for sentence in filter(None, text.rstrip('.').split('. ')):
        about = lambda x: [p for p in pairs.values() if x in p.name]
        for form, true, claim in PAIR:
            if m := form.fullmatch(sentence): say([pair(*m.groups())], true, claim, sentence); break
        else:
            for form, true, claim in FROM_TO:
                if m := form.fullmatch(sentence): say([pair(*m.groups())], lambda p: true(p, *m.groups()), claim, sentence); break
            else:
                for form, true, claim in BOTH:
                    if (m := form.fullmatch(sentence)) and len(names) == 3: say(about(m[1]), lambda p: true(p, m[1]), claim, sentence); break
                else:
                    for form, true, claim in ALL:
                        if form.fullmatch(sentence) and len(names) == 3: say(pairs.values(), true, claim, sentence); break
                    else:
                        if sentence == 'The three genomes do not form clear groups': continue
                        if m := re.fullmatch('Genome X is above the species limit with both others, but genomes X and X are (below it|exactly at this limit)'.replace('X', G), sentence):
                            say(about(m[1]), lambda p: p.same_species, None, sentence)
                            say([pair(m[2], m[3])], lambda p: p.other_species if m[4] == 'below it' else p.zone, None, sentence)
                        elif m := re.fullmatch('But genomes X and Y are less similar to each other, and below the proposed limit for one strain'.replace('X', G).replace('Y', G), sentence):
                            p = pair(*m.groups()); say([p], lambda p: p.very, None, sentence)
                            if not all(q.equal or (q.ani or 0) > (p.ani or 100) for q in pairs.values() if q is not p): wrong.append('not less similar: ' + sentence)
                        elif sentence == 'All three pairs are exactly at the limit between one and two species': say(pairs.values(), lambda p: p.zone, None, sentence)
                        elif sentence == 'At least one pair is just below the proposed limit for one strain':
                            if not any(p.near_strain for p in pairs.values()): wrong.append('no pair is near: ' + sentence)
                        else: wrong.append('unknown sentence: ' + sentence)
    if told != set(pairs): wrong.append(f'the headline says nothing about {sorted(set(pairs) - told)}: {text}')
    if ('close to the species limit' in text) and not any(p.near_species for p in pairs.values()): wrong.append('no pair is close to the species limit: ' + text)
    if ('close to the proposed limit for one strain' in text) and not any(p.near_strain for p in pairs.values()): wrong.append('no pair is close to the strain limit: ' + text)
    # "One species" goes on from genome to genome. So a claim of one species must never meet a pair that is not above the limit.
    if SAME in claims.values() or OTHER in claims.values():
        species = {x: x for x in names}
        for name, claim in claims.items():
            if claim == SAME or pairs[name].same_species: a, b = species[name[0]], species[name[1]]; species = {x: a if s == b else s for x, s in species.items()}
        for name, p in pairs.items():
            if species[name[0]] == species[name[1]] and (p.other_species or claims.get(name) == OTHER): wrong.append(f'the species statements contradict each other at {name}: {text}')
    return wrong

def judge(d, pairs):
    """All mistakes of a conclusion that we can see from the numbers of the pairs."""
    wrong = judge_headline(d['headline'], pairs)
    for name, p in pairs.items():
        if d['pairs'][name]['code'] != p.code(): wrong.append(f'{name}: class {d["pairs"][name]["code"]}, but the numbers say {p.code()}')
    conventions = [p for p in pairs.values() if not (p.close or p.far)]
    unsettled = [p for p in pairs.values() if p.near_strain or p.near_species or p.zone or p.partly or p.repeated]
    close = [p for p in pairs.values() if p.close]
    if d['certainty'] == 'sure' and conventions: wrong.append(f'"sure", but {conventions[0].name} depends on a convention or on missing DNA')
    if d['certainty'] != 'open' and (unsettled or len(pairs) == 3 and len(close) == 2): wrong.append(f'"{d["certainty"]}", but the case is open')
    if d['certainty'] == 'open' and not unsettled and len(close) != 2 and not any(p.same_species for p in pairs.values()): wrong.append('"open" without a reason')
    if len(pairs) == 3 and sum(p.same_species for p in pairs.values()) == 2 and any(p.other_species or p.zone for p in pairs.values()):
        if d['certainty'] != 'open' or 'do not form clear groups' not in d['headline']: wrong.append('two pairs are one species and the third is not, but the text does not say so: ' + d['headline'])
    names = sorted(set(''.join(pairs))); groups = d['groups']
    if any(p.repeated for p in pairs.values()) or len(pairs) == 3 and len(close) == 2:
        if groups: wrong.append(f'groups {groups}, but no groups are possible')
    else:
        if sorted(sum(groups, [])) != names: wrong.append(f'groups {groups} do not hold each genome one time')
        for name, p in pairs.items():
            if p.close != any(name[0] in g and name[1] in g for g in groups): wrong.append(f'groups {groups} do not fit {name}')
    return wrong + judge_form(d, pairs)

STEPS = ['size', 'kmers', 'synteny', 'landscape', 'events', 'letters', 'proteins']
# Numbers in "what it means" that are published limits or our own limits (docs/REASONING.md), and not results
KNOWN = {'95', '96', '99', '99.99', '90', '80', '60', '15', '1', '21', '20', '25', '100', '50', '3'}      # 3 = the 3 of 3GZ
numbers = lambda text: set(re.findall(r'\d+(?:,\d{3})*(?:\.\d+)?', re.sub(r'\([^()]*(?:19|20)\d\d\)|, [^,()]* et al\. \d{4}\)', '', text)))
def judge_form(d, pairs):
    """The rules for every conclusion: the order of the chain, no empty text, no new number in "what it means", no proof."""
    wrong, chain, three = [], d['chain'], len(pairs) == 3
    ids = [s['id'] for s in chain]; equal = all(p.equal for p in pairs.values()); names = set(''.join(pairs)) | set(pairs) | {'ABC'}
    if [i for i in ids if i != 'reads'] != STEPS + ['three'] * three + ['answer']: wrong.append(f'wrong steps: {ids}')
    if [s['level'] for s in chain[:7]] != list(range(1, 8)) or any(s['level'] for s in chain[7:]): wrong.append('wrong levels')
    if chain[-1]['means'] != d['headline']: wrong.append('the last step is not the conclusion')
    for s in chain:
        for key in ('question', 'because', 'means', 'open'):
            if not s[key].strip() and not (key == 'open' and equal and not s['needed']): wrong.append(f'{s["id"]}: "{key}" is empty')
        if not s['seen'] or any(x['who'] not in names or not x['text'] for x in s['seen']): wrong.append(f'{s["id"]}: wrong "seen"')
        if s['id'] in ('size', 'answer'): continue
        new = {n for n in numbers(s['means']) - KNOWN if not any(n in numbers(x['text']) for x in s['seen'])}
        if new: wrong.append(f'{s["id"]}: "what it means" has new numbers {sorted(new)}: {s["means"]}')
    if equal and any(s['needed'] for s in chain[3:7]): wrong.append('a step after "identical" is not needed')
    if not 2 <= len(d['sentences']) <= 4: wrong.append(f'{len(d["sentences"])} sentences: {d["sentences"]}')
    for r in d['reasons']:
        need = {'supported': 'supports', 'possible': 'supports', 'unlikely': 'against', 'not_tested': 'missing'}[r['status']]
        if not r[need]: wrong.append(f'reason {r["id"]} is "{r["status"]}" without a fact in "{need}"')
        if not r['who'] or not set(r['who']) <= set(pairs) or not r['check']: wrong.append(f'reason {r["id"]} is not complete')
    for name, p in pairs.items():
        n = sum(name in r['who'] for r in d['reasons'])
        if n != (0 if p.letters else 1 if p.circle else 8): wrong.append(f'{n} reasons for {name}')
    wrong += judge_briefs(chain, pairs) + judge_places(d)
    everything = json.dumps(d, ensure_ascii=False)
    for word in (r'\bproved\b', r'\bproven\b', r'\bcertainly\b', r'\bdefinitely\b', 'same strain', r'\bnan\b', r'\binf\b', r'  ', r'\.\.', r' ,', r'\b1 (?:SNPs|bases|indels|pieces|windows|contigs)\b', r'[^0-9.,]0 SNP\b', 'Each pair'):
        if m := re.search(word, everything): wrong.append(f'the texts contain "{m[0]}": ...{everything[max(0, m.start() - 80):m.end() + 40]}')
    return wrong

# ---------------------------------------------------------------- the short answers ("brief"), and when each one is true

NUMBER = r'\d+(?:,\d{3})*(?:\.\d+)?%?'; PARTS = f'{NUMBER}(?: of (?:the |these )?{NUMBER})?'
def voices(text, pairs):
    """{pair: [its own lines]}. "A and C, B and C: 3 and 5 SNPs." = 3 SNPs for A and C, and 5 SNPs for B and C. A line without names is true for all pairs."""
    out = {k: [] for k in pairs}
    for line in filter(None, text.split('\n')):
        m = re.match(r'([ABC] and [ABC](?:, [ABC] and [ABC])*): (.*)', line)
        names, words = ([n.replace(' and ', '') for n in m[1].split(', ')], m[2]) if m else (list(pairs), line)
        listed = re.compile(f'{PARTS}(?:, {PARTS}){{{len(names) - 2}}} and {PARTS}') if m and len(names) > 1 else None        # one number for each pair
        for i, name in enumerate(names): out[name].append(listed.sub(lambda x: re.findall(PARTS, x[0])[i], words) if listed else words)
    return out

opened = lambda p: not p.equal and not p.far and p.mode != 'proteins' and p.ani is not None                 # single bases can be compared
same_order = lambda p: opened(p) and not (p.partly or p.inside or p.repeated)
CLOSED = [('No difference', lambda p: p.equal), ('Not counted, because some pieces have several copies', lambda p: p.repeated and not opened(p)), ('Not counted, because no region aligns', lambda p: p.far and p.high == 0),
          ('Not counted, because the identity is too low', lambda p: p.far and p.high >= .15), ('Not counted, because too little aligns', lambda p: p.far and p.high < .15)]
BRIEFS = {   # step: [(the words, true for this pair?)]. N = a number
    'size': [(r'(?:(?:Both|All) have N bases|About N (?:million )?bases each|N to N (?:million )?bases), (?:and the same|with nearly the same|with different) GC content', lambda p: True)],
    'kmers': [('They share all words of 21 bases', lambda p: min(p.contain) >= 1), ('They share nearly all words of 21 bases', lambda p: .9 <= min(p.contain) < 1),
              ('Nearly all words of [ABC] are also in [ABC], but not the other way round', lambda p: min(p.contain) < .9 <= max(p.contain)), (r'They share (?:about |up to |\d+-)N of the words of 21 bases', lambda p: .05 <= max(p.contain) < .9),
              ('They share almost no words of 21 bases', lambda p: 0 < max(p.contain) < .05), ('They share no word of 21 bases', lambda p: max(p.contain) < .0001)],
    'synteny': [('Yes, every base is the same', lambda p: p.letters), ('Yes, the sequence is the same. Only the files are written differently', lambda p: p.circle and not p.letters), ('Not clear, because some pieces have several copies', lambda p: p.repeated),
                ('No region aligns', lambda p: p.far and p.high == 0), ('No, only a small part aligns', lambda p: p.far and p.high < .15), ('The aligned parts are too different to say', lambda p: p.far and p.high >= .15),
                ('Genome [ABC] matches a part of genome [ABC]', lambda p: p.inside), ('Only in part. Less than 60% of genome [ABC] aligns', lambda p: p.partly), ('Mostly. N blocks? (?:is|are) inverted or in another place(?:, N of them below 50 bases)?', same_order),
                ('Yes, inside each contig', same_order), ('Yes, all blocks have the same order and direction', same_order), ('Yes, all aligned bases are in one block', same_order)],
    'landscape': [*CLOSED, ('No aligned base is different', lambda p: opened(p) and round(1000 * p.low * (100 - p.ani)) == 0),          # part 1 has genomes of 100,000 bases
                  (r'N SNPs? \(ANI N\). (?:Too few to see a pattern|Some are in clusters|They are not clustered)', lambda p: opened(p) and p.ani < 100)],
    'events': [*CLOSED, ('None. Every base has a partner in the same order', lambda p: opened(p) and p.low == 1), ('None of 50 bases or more', opened), ('None that is certain. The assembly has gaps', opened),
               ('N (?:extra piece|replaced piece|turned or moved block)s?(?:(?:, | and )N (?:replaced piece|turned or moved block)s?){0,2}', opened)],
    'letters': [*CLOSED, ('No SNP and no small indel', opened), ('(?:Most SNPs are transitions. )?(?:(?:N|Less than N) of all changes are in difficult places|No change is in a difficult place)', opened),
                ('(?:N SNPs?|N small indels?|N SNPs? and N small indels?). (?:None is in a difficult place|It is in a difficult place|N is in a difficult place|(?:All|N) are in difficult places)', opened)],
    'proteins': [('No protein is different', lambda p: p.equal), ('No pair of matching proteins was found', lambda p: not p.aai), (r'Only (?:N|less than N) of the proteins have a partner \(AAI N\)', lambda p: not opened(p) and p.share < .25 and p.aai),
                 ('The AAI of the matching proteins is N', lambda p: not opened(p) and p.share >= .25 and p.aai),
                 ('AAI N. (?:No SNP or indel is in a predicted gene|(?:Most SNPs in genes are synonymous. )?(?:No gene is broken|One gene may be broken|Some genes may be broken))', lambda p: opened(p) and p.aai)],
    'reads': [('There is no difference to test', lambda p: p.equal), ('The reads have no difference to test', lambda p: True), ('These two genomes have no reads', opened), ('The reads cannot decide', opened),
              ('At N places? they do not. (?:This is probably an error|These are probably errors) in an assembly', opened), ('Yes, but they cannot decide every place', opened), ('Yes, at every difference', opened)],
    'three': [('Not counted, because not all three pairs align', lambda p: True), ('None. The shared part is the same in all three genomes', lambda p: True),
              ('None. No genome has more than half of the N positions?', lambda p: True), ('Genome [ABC]. It alone is different at N of N positions?', lambda p: True)]}
BRIEFS = {step: [(re.compile(re.sub(r'\bN\b', lambda _: NUMBER, words)), true) for words, true in [*rules, ('No difference. The sequences are the same', lambda p: p.equal)]] for step, rules in BRIEFS.items()}
ADDED = {'size', 'kmers', 'events', 'reads'}                                # here the numbers are rounded, or they are sums. counts() and tests/fixed_report.py test them
def judge_briefs(chain, pairs):
    """Every step but the last has a short answer and one short question. The answer is true for each pair, and it has no source and no new number."""
    wrong = []
    for s in chain:
        if s['id'] == 'answer':
            if 'brief' in s or 'openBrief' in s: wrong.append('the step "answer" has a short answer')
            continue
        brief, question = s.get('brief') or '', s.get('openBrief') or ''
        if not question.endswith('?') or len(question) > 90 or '\n' in question or question.count('?') != 1: wrong.append(f'{s["id"]}: not one short question: "{question}"')
        if 'et al.' in brief + question: wrong.append(f'{s["id"]}: a source in the short answer: {brief}')
        own = voices(brief, pairs)
        if any(len(words) != 1 for words in own.values()): wrong.append(f'{s["id"]}: not one short answer for each pair: "{brief}"'); continue
        for name, p in pairs.items():
            words = own[name][0]; found = [true(p) for form, true in BRIEFS[s['id']] if form.fullmatch(words.removesuffix('.'))]
            if len(words) > 75 or not words.endswith('.'): wrong.append(f'{s["id"]}, {name}: the short answer is too long, or no sentence: "{words}"')
            if not found: wrong.append(f'{s["id"]}, {name}: unknown short answer "{words}"')
            elif not any(found): wrong.append(f'{s["id"]}: not true for {name}: "{words}"')
            seen = set().union({'21', '60'}, *(numbers(x['text']) for x in s['seen'] if x['who'] in (name, 'ABC')))
            new = numbers(re.sub(r'(?:L|l)ess than [\d.]+%|[\d.]+% of all changes|Only \d+%', '', words)) - seen
            if s['id'] not in ADDED and new: wrong.append(f'{s["id"]}, {name}: the short answer has new numbers {sorted(new)}: "{words}"')
    return wrong

# ---------------------------------------------------------------- the graph or table that shows a fact ("see")

SEE = {'tab-calls', 'tab-landscape', 'fig-density', 'fig-zones', 'fig-effects', 'fig-proteins', 'tab-kmers', 'fig-dotplot', 'tab-partners', 'fig-map', 'events', 'tab-events', 'fig-sizes', 'fig-ledger', 'fig-evidence', 'tab-reads', 'tab-contigdepth'}
def judge_places(d):
    wrong, reads = [], any(s['id'] == 'reads' for s in d['chain'])
    for r in d['reasons']:
        for key in ('supports', 'against', 'missing'):
            see = r['see'][key]
            if len(see) != len(r[key]): wrong.append(f'{r["id"]}: {len(see)} places for {len(r[key])} facts in "{key}"')
            for fact, place in zip(r[key], see):
                if place is None and key != 'missing': wrong.append(f'{r["id"]}: no graph or table for the fact: {fact}')
                if place is not None and place not in SEE: wrong.append(f'{r["id"]}: unknown place "{place}"')
                if place in ('fig-evidence', 'tab-reads', 'tab-contigdepth') and not reads: wrong.append(f'{r["id"]}: a graph of reads without reads: {fact}')
    return wrong

# ---------------------------------------------------------------- part 1: all combinations

# class -> letters, circle, copies, mode, ANI, aligned parts, shared words, AAI, part of the proteins
EXAMPLES = {
    'identical': (1, 1, 0, 'letters', 100, (1, 1), (1, 1), 100, 1), 'same_sequence': (0, 1, 0, 'letters', 100, (1, 1), (.9999, .9999), 100, 1),
    'almost_identical': (0, 0, 0, 'letters', 99.998, (.999, .995), (.99, .99), 99.99, .99), 'almost_identical_part': (0, 0, 0, 'letters', 99.995, (.85, .999), (.85, .99), 99.9, .9),
    'very_similar': (0, 0, 0, 'letters', 98.2, (.86, .88), (.68, .7), 98, .88), 'species_limit': (0, 0, 0, 'letters', 95.4, (.8, .82), (.4, .4), 95, .8),
    'two_species': (0, 0, 0, 'letters', 92, (.7, .75), (.2, .2), 91, .7), 'distant': (0, 0, 0, 'caution', 85, (.5, .55), (.05, .05), 80, .6),
    'partly_similar': (0, 0, 0, 'letters', 97, (.4, .45), (.3, .3), 90, .4), 'inside': (0, 0, 0, 'letters', 99.2, (.3, .97), (.28, .9), 99, .5),
    'copies': (0, 0, 1, 'proteins', 0, (0, 0), (.99, .99), 99.9, .7), 'too_different': (0, 0, 0, 'proteins', 0, (.01, .01), (.001, .001), 55, .5)}
NEAR = {'near one strain': (0, 0, 0, 'letters', 99.95, (.99, .99), (.98, .98), 99.9, .99), 'above the species limit': (0, 0, 0, 'letters', 96.2, (.85, .85), (.5, .5), 96, .9),
        'below the species limit': (0, 0, 0, 'letters', 94.8, (.8, .8), (.4, .4), 94, .8), 'inside, the other way': (0, 0, 0, 'letters', 99.2, (.97, .3), (.9, .28), 99, .5),
        'copies in one direction': (0, 0, 1, 'proteins', 0, (.01, .1), (.05, .95), 99, .1), 'distant, much aligned': (0, 0, 0, 'caution', 88, (.9, .9), (.1, .1), 85, .8),
        'copies that align': (0, 0, 1, 'letters', 100, (1, .5), (1, 1), 100, .7), 'nothing in common': (0, 0, 0, 'proteins', 0, (0, 0), (0, 0), 0, 0)}
def anything():
    """Random numbers, often close to a limit."""
    if R.random() < .1: return EXAMPLES[R.choice(('identical', 'same_sequence', 'copies', 'too_different'))]
    ani = R.choice((R.uniform(80, 100), R.uniform(94, 97), R.uniform(99.8, 100), R.choice((90, 94.5, 95, 96, 96.5, 99.9, 99.99, 100)) + R.choice((0, -1e-5, 1e-5, -.004, .004))))
    ani = min(100, ani); af = [min(1, R.choice((R.uniform(.15, 1), R.uniform(.9, 1), R.choice((.6, .9, .99)) + R.choice((0, -1e-6, 1e-6))))) for _ in 'xy']
    return 0, 0, 0, 'letters' if ani >= 90 else 'caution', ani, tuple(af), (R.random(), R.random()), R.uniform(50, 100), R.random()

def table(folder):
    compiler = next((c for c in map(shutil.which, (os.environ.get('CXX') or 'c++', 'c++', 'g++', 'clang++')) if c), None)
    if not compiler: print('SKIP  part 1: no C++ compiler was found (c++, g++ or clang++)'); return
    program = os.path.join(folder, 'table')
    def build(source):
        out = os.path.join(folder, os.path.basename(source) + '.o'); p = subprocess.run([compiler, '-std=c++20', '-O1', '-c', os.path.join(ROOT, source), '-o', out], capture_output=True, text=True); return out, p.stderr if p.returncode else ''
    with ThreadPoolExecutor(3) as pool: objects = list(pool.map(build, ('tests/reasoning_table.cpp', 'engine/conclusion.cpp', 'engine/core.cpp')))
    errors = [e for _, e in objects if e] or [p.stderr for p in [subprocess.run([compiler, *(o for o, _ in objects), '-o', program, '-pthread', *(['-static'] if os.name == 'nt' else [])], capture_output=True, text=True)] if p.returncode]
    if errors: check('the program for part 1 can be compiled', errors); return
    single = {**EXAMPLES, **NEAR}
    sets = {'two genomes: every class': [(n,) for n in single], 'three genomes: all 12 x 12 x 12 combinations of the classes': list(itertools.product(EXAMPLES, repeat=3)),
            'three genomes: classes close to a limit, or in the other direction': R.sample([t for t in itertools.product(single, repeat=3) if any(n in NEAR for n in t)], 2500)}
    sets = {name: [[single[n] for n in t] for t in tuples] for name, tuples in sets.items()}
    sets['two genomes: random numbers, many close to a limit'] = [[anything()] for _ in range(2500)]
    sets['three genomes: random numbers, many close to a limit'] = [[anything() for _ in range(3)] for _ in range(3500)]
    line = lambda case: ' '.join(str(v) for l, c, copies, mode, ani, af, contain, aai, share in case for v in (l, c, copies, mode, repr(ani), *map(repr, (*af, *contain, aai, share))))
    def ask(cases):
        p = subprocess.run([program], input='\n'.join(map(line, cases)) + '\n', capture_output=True, text=True)
        return p.stdout.splitlines(), f'exit code {p.returncode} {p.stderr[-300:]}'
    for name, cases in sets.items():
        parts = [cases[i::4] for i in range(4)]
        with ThreadPoolExecutor(4) as pool: answers = list(pool.map(ask, parts))
        wrong = []
        for part, (texts, end) in zip(parts, answers):
            if len(part) != len(texts): wrong.append(f'the program stopped after {len(texts)} of {len(part)} cases, {end}'); continue
            for case, text in zip(part, texts):
                pairs = {n: Pair(n, *c) for n, c in zip(('AB', 'AC', 'BC'), case)}; d = json.loads(text)
                wrong += [f'{w}   [{", ".join(p.code() for p in pairs.values())}]' for w in judge(d, pairs)]
        check(name, wrong, f'{len(cases):,} cases')

# The checker must also find mistakes: headlines that claim too much.
def test_checker():
    pairs = lambda *names: {n: Pair(n, *({**EXAMPLES, **NEAR}[c])) for n, c in zip(('AB', 'AC', 'BC'), names)}
    false = [('Genomes A and B are identical.', pairs('almost_identical')), ('Genomes A and B are different strains of the same species.', pairs('near one strain')),
             ('Genomes A and B are almost identical.', pairs('almost_identical_part')), ('Genomes A and B are different strains of the same species.', pairs('partly_similar')),
             ('Genome A matches a part of genome B, which has much more sequence.', pairs('inside')), ('Genomes A and B are almost identical.', pairs('almost_identical', 'very_similar', 'very_similar')),
             ('The three genomes are three different strains of the same species.', pairs('very_similar', 'two_species', 'very_similar')),
             ('Genomes A and B are different strains of the same species. Genome C is a different strain of the same species.', pairs('very_similar', 'very_similar', 'two_species')),
             ('Genomes A and B are different strains of the same species. Genomes B and C are different strains of the same species. Genomes A and C are related, but below the usual species limit.', pairs('very_similar', 'two_species', 'very_similar')),
             ('Genomes A and B are one clone.', pairs('almost_identical'))]
    check('the checker finds false headlines', ['not found: ' + text for text, p in false if not judge_headline(text, p)], f'{len(false)} false headlines')

# ---------------------------------------------------------------- part 2: planted genomes

SENSE = [x + y + z for x in 'ACGT' for y in 'ACGT' for z in 'ACGT' if x + y + z not in ('TAA', 'TAG', 'TGA')]
turn = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
def dna(n): return ''.join(R.choices('ACGT', k=n))
def genes(n):
    """About n bases with genes on both strands, like a small chromosome."""
    parts, size = [], 0
    while size < n:
        gene = 'ATG' + ''.join(R.choices(SENSE, k=R.randrange(150, 450))) + 'TAA'
        parts += [dna(R.randrange(30, 120)) + 'AGGAGG' + dna(7), gene if R.random() < .5 else turn(gene)]; size += len(parts[-1]) + len(parts[-2])
    return ''.join(parts)[:n]
def snps(s, count, start=0, end=None):
    """Changes single bases at random places: two transitions for each transversion."""
    s = list(s)
    for p in R.sample(range(start, end or len(s)), count): s[p] = {'A': 'GGCT', 'G': 'AACT', 'C': 'TTAG', 'T': 'CCAG'}[s[p]][R.randrange(4)]
    return ''.join(s)
def put(s, piece, *places):
    for p in sorted(places, reverse=True): s = s[:p] + piece + s[p:]
    return s
X = genes(120000); IS = genes(1300); PIECE = genes(10000)
def silent(s, count):
    """Changes that keep the amino acid (third base, T-C and A-G in codons where both are the same amino acid), and a few others."""
    pairs = re.compile('(?=(?:[CG][TCG]|[AT]C|G[TCG]|C[TCG])[ACGT])'); places = [m.start() + 2 for m in pairs.finditer(s)]; s = list(s)
    for p in R.sample(places, count): s[p] = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}[s[p]]
    return ''.join(s)
def recombined():
    s = snps(X, 100)
    for start in (10000, 50000, 90000): s = snps(s, 120, start, start + 3000)
    return s
CASES = {   # name: genomes, each a list of contigs
    'itself': [[X], [X]],
    'rotated and reversed': [[X], [turn(X[50000:] + X[:50000])]],
    'cut into contigs': [[X], [X[:40000], X[40000:90000], X[90000:]]],
    'one SNP': [[X], [snps(X, 1)]],
    'unknown letters': [[X], [X[:40000] + 'N' * 300 + X[40300:]]],
    'one more base at the end': [[X], [X + 'A']],
    'a plasmid lost': [[X, dna(9000)], [snps(X, 5)]],
    'a deletion': [[X], [X[:30000] + X[38000:]]],
    'a contig two times': [[X], [X, X]],
    'one inside the other': [[X], [snps(X[20000:60000], 200)]],
    'unrelated': [[X], [dna(100000)]],
    '85%': [[X], [snps(X, 20400)]], '93%': [[X], [snps(X, 8400)]], '94.7%': [[X], [snps(X, 6360)]], '95.5%': [[X], [snps(X, 5400)]], '96.3%': [[X], [snps(X, 4440)]],
    '98%': [[X], [snps(X, 2400)]], '99.95%': [[X], [snps(X, 60)]],
    'half in common': [[X[:50000] + genes(80000)], [snps(X[:50000], 1000) + genes(70000)]],
    'a mobile element': [[put(X, IS, 5000)], [put(snps(X, 300), IS, 5000, 30000, 60000, 90000)]],
    'recombination': [[X], [recombined()]],
    'an inversion': [[X], [X[:40000] + turn(X[40000:60000]) + X[60000:]]],
    # Runs of 10 or more N are assembly gaps. At such a place, nobody knows if a piece is missing
    'gaps of two sizes': [[X[:40000] + 'N' * 300 + X[40500:]], [X[:40000] + 'N' * 1000 + X[40500:]]],
    'a short gap for a long piece': [[X], [X[:40000] + 'N' * 100 + X[41800:]]],
    'a long gap for a short piece': [[X[:40000] + 'N' * 2000 + X[41800:]], [turn(X)]],
    'a scaffold and its contigs': [[X[:40000] + 'N' * 500 + X[43000:]], [X[:40000], X[40000:]]],
    'a large piece with a small gap': [[X], [X[:40000] + PIECE[:5000] + 'N' * 100 + PIECE[5000:] + X[40000:]]],
    'a deletion and five unknown letters': [[X], [X[:40000] + 'N' * 5 + X[40065:]]],
    'three: all the same': [[X], [X], [X]],
    'three: two the same, one unrelated': [[X], [X], [dna(100000)]],
    'three: all unrelated': [[X], [dna(100000)], [dna(110000)]],
    'three: above and below the species limit': [[snps(X, 3600)], [X], [snps(X, 3600)]],
    'three: above and below the strain limit': [[snps(X, 9)], [X], [snps(X, 9)]],
    'three: C is the distant one': [[snps(X, 6)], [snps(X, 5)], [snps(X, 1800)]],
    'three: a part of both': [[X], [snps(X, 8)], [X[30000:60000]]],
}
FILES = {'reads': [f'{HERE}/browser/a.fna', f'{HERE}/browser/b.fna', '--reads-a', f'{HERE}/browser/a.fastq.gz', '--reads-b', f'{HERE}/browser/b.fastq.gz'],
         'reads of one genome': [f'{HERE}/browser/a.fna', f'{HERE}/browser/b.fna', '--reads-a', f'{HERE}/browser/a.fastq.gz'],
         'three: Prochlorococcus': [f'{HERE}/genomes/GCF_{n}.fna.gz' for n in ('000011465.1', '047497115.1', '000011485.1')]}

def compare(folder, name):
    if name in FILES: files = FILES[name]
    else:
        files = []
        for label, contigs in zip('abc', CASES[name]):
            files.append(os.path.join(folder, f'{list(CASES).index(name)}{label}.fna'))
            with open(files[-1], 'w') as f: f.write(''.join(f'>{label}{i}\n{c}\n' for i, c in enumerate(contigs)))
    out = os.path.join(folder, re.sub(r'\W', '_', name) + '.json')
    p = subprocess.run([*ENGINE, *files, '--threads', '2', '--quiet', '--json', out, '--tsv', out], capture_output=True, text=True)
    if p.returncode: return name, None, p.stderr
    with open(out, encoding='utf-8') as f: d = json.load(f)
    with open(out + '.summary.tsv', encoding='utf-8') as f: d['summary'] = {tuple(line.split('\t')[:2]): line.split('\t')[2] for line in f if line.count('\t') >= 2}
    return name, d, ''

def pairs_of(d):
    """The numbers of the results. Every base has an equal partner in the same order = the same sequence, only the contigs end at other places."""
    same = lambda p: p['ani'] == 100 and p['afA'] == p['afB'] == 1 and not (p['snps'] or p['ins'] or p['del'] or p['unknownPairs'] or p['inverted'] or p['moved'])
    return {n: Pair(n, p['sameLetters'], p['sameCircle'] or same(p), p['copies'], p['mode'], p['ani'], (p['afA'], p['afB']), (p['containA'], p['containB']), p['aai'] or 0, p['proteinShare']) for n, p in d['pairs'].items()}

def counts(d):
    """The numbers in the texts are the numbers of the results."""
    wrong, text = [], {s['id']: ' '.join(x['text'] for x in s['seen']) for s in d['conclusion']['chain']}
    for g in d['genomes']:
        if f'{g["length"]:,} bases' not in text['size']: wrong.append(f'the length of {g["label"]} is not in level 1')
    for name, p in d['pairs'].items():
        if p['snps'] and p['mode'] != 'proteins' and not all(f'{p["snps"]:,} SNP' in text[i] for i in ('landscape', 'letters')): wrong.append(f'{name}: {p["snps"]:,} SNPs are not in levels 4 and 6')
        # The structural differences are counted a second time by engine/tables.cpp, for the table "summary"
        events = [d['summary'].get((f'pair {name}', kind), '-') for kind in (f'only_{name[0]}', f'only_{name[1]}', 'divergent', 'inverted', 'moved')]
        told = re.search(r'(no|[\d,]+) structural difference', d['conclusion']['pairs'][name]['words'])
        if told and told[1].replace('no', '0').replace(',', '') != str(sum(map(int, events))): wrong.append(f'{name}: {told[0]}, but the summary has {events}')
    step = {s['id']: s for s in d['conclusion']['chain']}; brief = {id: voices(s.get('brief', ''), d['pairs']) for id, s in step.items()}
    lengths = [g['length'] for g in d['genomes']]; first = [float(n.replace(',', '')) * (1e6 if 'million' in step['size']['brief'] else 1) for n in re.findall(NUMBER, step['size']['brief'])]
    if abs(first[0] - min(lengths)) > 5000 or abs(first[-1] - max(lengths)) > 5000: wrong.append('level 1: ' + step['size']['brief'])
    for name, p in d['pairs'].items():
        words, parts = brief['kmers'][name][0], [100 * min(p['containA'], p['containB']), 100 * max(p['containA'], p['containB'])]
        if m := re.fullmatch(r'They share (about |up to |(\d+)-)(\d+)% of the words of 21 bases.', words):
            if abs(int(m[3]) - parts[1]) > .5001 or abs(int(m[2] or (0 if m[1] == 'up to ' else m[3])) - parts[0]) > .5001: wrong.append(f'{name}, level 2: {words} {parts}')
        rows = {k: int(d['summary'].get((f'pair {name}', k), '0').replace('-', '0')) for k in (f'only_{name[0]}', f'only_{name[1]}', 'divergent', 'inverted', 'moved')}; a, b, facing, inverted, moved = rows.values()
        want = {'extra': a + b, 'replaced': facing, 'turned': inverted + moved}; words = brief['events'][name][0]
        if p['mode'] != 'proteins' and {k: int(m[1].replace(',', '')) if (m := re.search(rf'({NUMBER}) {k}', words)) else 0 for k in want} != want: wrong.append(f'{name}, level 5: {words} {rows}')
        if p.get('reads') and (m := re.match('At (\\d+) place', brief['reads'][name][0])) and int(m[1]) != sum(j['contradicted'] for j in p['reads'].values()): wrong.append(f'{name}, reads: {m[0]} {p["reads"]}')
    t = d.get('three')
    if t and not all(p['sameLetters'] or p['sameCircle'] for p in d['pairs'].values()) and not all(f'{t[k]:,}' in text['three'] for k in ('core', 'oddA', 'oddB', 'oddC') if t['core']): wrong.append('the numbers of the three genomes are not in the step "three"')
    return wrong

def show(d):
    c = d['conclusion']
    print(f'{c["headline"]}\n  {c["certainty"]}: {c["certaintyWhy"]}\n  groups: {c["groups"]}'); [print('  *', s) for s in c['sentences']]
    for name, p in c['pairs'].items(): print(f'  {name} {p["code"]} | {p["verdict"]} | {p["words"]}')
    for s in c['chain']:
        print(f'\n{s["level"] or "-"} {s["id"]}{"" if s["needed"] else " (not needed)"}: {s["question"]}')
        for title, text in (('why we ask', s['because']), *((x['who'], x['text']) for x in s['seen']), ('means', s['means']), ('open', s['open'])): print(f'  {title:>10}  ' + text.replace('\n', '\n' + ' ' * 14))
    for r in c['reasons']:
        print(f'\n[{r["status"]}] {r["title"]} {r["who"]}'); [print(f'   {sign} {t}') for sign, key in (('+', 'supports'), ('-', 'against'), ('?', 'missing')) for t in r[key]]; print('   check: ' + r['check'])
    print(); [print(f' ! {u["title"]} | {u["text"]}') for u in c['unsure']]

ALMOST = 'Genomes A and B are almost identical'
PART = ' where they align, but a part of the sequence has no partner.'
STRAINS = 'Genomes A and B are different strains of the same species.'
GAPS = {'plasmid_phage': 'unlikely', 'mobile_element': 'unlikely', 'repeat_copies': 'unlikely', 'assembly_error': 'possible', 'mutation': 'unlikely'}
# name: the headline, and reasons with their status. We planted the changes, so we know the right answer
EXPECTED = {
    'itself': ('Genomes A and B are identical.', {}),
    'rotated and reversed': ('Genomes A and B have the same sequence, but the files are written differently.', {'assembly_choice': 'supported'}),
    'cut into contigs': ('Genomes A and B have the same sequence, but the files are written differently.', {'assembly_choice': 'supported'}),
    'one SNP': (ALMOST + '.', {'mutation': 'possible', 'assembly_error': 'possible', 'recombination': 'not_tested', 'mobile_element': 'unlikely'}),
    'unknown letters': (ALMOST + '.', {'assembly_error': 'possible', 'mutation': 'unlikely', 'recombination': 'unlikely'}),
    'one more base at the end': (ALMOST + '.', {'assembly_error': 'possible', 'mutation': 'unlikely'}),
    'a plasmid lost': (ALMOST + PART, {'plasmid_phage': 'possible', 'contamination': 'possible', 'assembly_error': 'possible', 'repeat_copies': 'unlikely'}),
    'a deletion': (ALMOST + PART, {'plasmid_phage': 'possible', 'contamination': 'unlikely', 'mutation': 'unlikely'}),
    'a contig two times': ('Genomes A and B share most of their sequence, but one file probably contains the same sequence more than once.', {'repeat_copies': 'supported', 'mutation': 'unlikely', 'mobile_element': 'unlikely'}),
    'one inside the other': ('Genome B matches a part of genome A, which has much more sequence.', {'assembly_error': 'unlikely'}),
    'unrelated': ('Genomes A and B are too different to compare base by base.', {'contamination': 'possible', 'mutation': 'not_tested', 'assembly_error': 'not_tested'}),
    '85%': ('Genomes A and B are only distantly related, and probably two different species.', {'recombination': 'not_tested', 'assembly_error': 'unlikely'}),
    '93%': ('Genomes A and B are related, but probably two different species.', {'assembly_error': 'unlikely'}),
    '94.7%': ('Genomes A and B are related, and probably two different species, but close to the species limit.', {}),
    '95.5%': ('Genomes A and B are similar, and exactly at the limit between one and two species.', {}),
    '96.3%': ('Genomes A and B are probably different strains of the same species, but close to the species limit.', {}),
    '98%': (STRAINS, {'mutation': 'supported', 'recombination': 'unlikely', 'assembly_error': 'unlikely', 'assembly_choice': 'unlikely'}),
    '99.95%': ('Genomes A and B are very closely related, just below the proposed limit for one strain.', {'assembly_error': 'possible'}),
    'half in common': ('Genomes A and B are similar only in a part of their sequence.', {'plasmid_phage': 'possible'}),
    'a mobile element': (STRAINS, {'mobile_element': 'supported', 'repeat_copies': 'supported', 'plasmid_phage': 'unlikely'}),
    'recombination': (STRAINS, {'recombination': 'supported', 'mutation': 'possible'}),
    'an inversion': (ALMOST + '.', {'mutation': 'unlikely'}),
    **{name: (ALMOST + (PART if size > 1200 else '.'), GAPS) for name, size in (('gaps of two sizes', 700), ('a short gap for a long piece', 1700), ('a long gap for a short piece', 200), ('a scaffold and its contigs', 2500))},     # more than 1% has no partner
    'a large piece with a small gap': (ALMOST + PART, {'plasmid_phage': 'possible', 'assembly_error': 'possible'}),
    'a deletion and five unknown letters': (ALMOST + '.', {'assembly_error': 'possible', 'mobile_element': 'unlikely'}),
    'three: all the same': ('The three genomes are identical.', {}),
    'three: two the same, one unrelated': ('Genomes A and B are identical. Genome C is too different from both to compare base by base.', {}),
    'three: all unrelated': ('The three genomes are too different to compare base by base.', {}),
    'three: above and below the species limit': ('The three genomes do not form clear groups. Genome B is above the species limit with both others, but genomes A and C are below it.', {}),
    'three: above and below the strain limit': ('Genome B is almost identical to both other genomes. But genomes A and C are less similar to each other, and below the proposed limit for one strain.', {}),
    'three: C is the distant one': (ALMOST + '. Genome C is a different strain of the same species.', {}),
    'three: a part of both': (ALMOST + '. Genome C matches a part of both other genomes, which have much more sequence.', {}),
    'reads': ('Genomes A and B are very closely related, just below the proposed limit for one strain.', {'assembly_error': 'supported'}),
    'reads of one genome': ('Genomes A and B are very closely related, just below the proposed limit for one strain.', {'assembly_error': 'possible'}),
    'three: Prochlorococcus': (ALMOST + '. Genome C is too different from both to compare base by base.', {}),
}
def more_facts(name, c):
    """Facts about single texts."""
    step, wrong = {s['id']: s for s in c['chain']}, []
    def must(id, key, text, there=True):
        if (text in step[id][key]) != there: wrong.append(f'{id}, "{key}": {"without" if there else "with"} "{text}": {step[id][key]}')
    if name == 'three: C is the distant one':
        must('three', 'means', 'Genome C is the odd one out'); must('three', 'means', 'Where only C is different, we cannot say if C changed'); must('three', 'means', 'If C separated first')
    if name.startswith('three: above'): must('three', 'means', 'we cannot say in which genome a base changed'); must('three', 'means', 'separated first', False)
    if 'reads' in name: must('proteins', 'open', 'no reads were given', False); must('reads', 'means', 'A systematic error is still possible')
    elif 'reads' in step: wrong.append('a step about reads without reads')
    if name == 'reads': must('reads', 'means', 'errors in assembly B')
    if name == 'an inversion' and step['events']['needed'] is False: wrong.append('an inversion is an event, but level 5 is "not needed"')
    if name == 'unknown letters' and 'unknown letter' not in json.dumps(c['pairs']): wrong.append('the unknown letters are not named')
    if name == 'one more base at the end':
        must('events', 'means', 'at the end of a contig')
        for text in (c['sentences'][0], c['pairs']['AB']['words']):
            if 'The files are not identical, because 1 base of genome B has no partner.' not in text: wrong.append('no SNP and no indel, but the text does not say why the files are not identical: ' + text)
    gaps = {'gaps of two sizes': ('B', 700), 'a short gap for a long piece': ('A', 1700), 'a long gap for a short piece': ('A', 200), 'a scaffold and its contigs': ('B', 2500)}
    if name in gaps:
        genome, size = gaps[name]
        if step['events']['brief'] != 'None that is certain. The assembly has gaps.': wrong.append('level 5: ' + step['events']['brief'])
        must('events', 'means', 'At a gap in an assembly, nobody can see if a piece is really extra or missing.'); must('events', 'means', 'was gained, lost or moved')
        for text in (c['sentences'][0], c['pairs']['AB']['words']):
            if 'no structural differences' not in text or not re.search(f'{size:,} bases of genome {genome} are at a gap in an assembly', text): wrong.append(f'the gap of {size} bases of {genome} is not in the text: {text}')
        if not any('of the assembly' in u['text'] for u in c['unsure']): wrong.append('the gap is not in "unsure"')
    elif name in ('a large piece with a small gap', 'a deletion and five unknown letters') and '1 structural difference' not in c['pairs']['AB']['words']: wrong.append('one structural difference is expected: ' + c['pairs']['AB']['words'])
    if name == 'a contig two times': must('proteins', 'because', 'too different', False)
    if name in ('one inside the other', 'half in common', 'a contig two times', 'unrelated'):
        for text in (c['headline'], *c['sentences'], *(p['words'] for p in c['pairs'].values())):
            if 'same species' in text or 'usual limit for one species' in text: wrong.append('a statement about species is not allowed here: ' + text)
    return wrong

def compare_all(names):
    with tempfile.TemporaryDirectory() as folder, ThreadPoolExecutor(3) as pool: return list(pool.map(lambda n: compare(folder, n), names))

def planted(results):
    for name, d, error in results:
        if not d: check(name, [error]); continue
        c = d['conclusion']
        if OPTIONS.show: print(f'\n######## {name}'); show(d); continue
        headline, reasons = EXPECTED[name]; wrong = judge(c, pairs_of(d)) + counts(d) + more_facts(name, c)
        if c['headline'] != headline: wrong.append(f'headline: {c["headline"]}\n      expected: {headline}')
        for id, status in reasons.items():
            got = {r['status'] for r in c['reasons'] if r['id'] == id}
            if got != {status}: wrong.append(f'reason {id} is {sorted(got)}, expected {status}')
        check(name, wrong)

if OPTIONS.show == ['list']: sys.exit(print('\n'.join(EXPECTED)))
if unknown := set(OPTIONS.show) - set(EXPECTED): sys.exit(f'unknown case: {sorted(unknown)}. --show list prints all names')
with ThreadPoolExecutor(1) as pool:                                              # both parts at the same time
    results = pool.submit(compare_all, OPTIONS.show or list(EXPECTED))
    if not OPTIONS.show:
        test_checker()
        with tempfile.TemporaryDirectory() as folder: table(folder)
    planted(results.result())
if not OPTIONS.show: print(f'\n{"FAILED" if bad else "All tests passed"}: {bad} mistakes, {time.time() - START:.0f} s'); sys.exit(bool(bad))
