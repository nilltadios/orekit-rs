#!/usr/bin/env python3
"""A table of what tools/compare-far.sh has compared: tools/compare_far_table.py target/far/<code> [<another> ...] [check]

One line per comparison: its seeds, its runs, the cases, values and calls of the library in all of them together, and the result. The numbers are those that the
comparisons print in their lines with PASS, added up. Where a comparison prints how many cases it has but not how many values, the values are those that it counted
(the line COUNTED, from Counted.java); a + behind the values says that some lines have cases only, so that there are more. A dash: not counted.
check: only tells for which comparisons two seeds have given the same lines, apart from times, so that the seed does nothing there, and which count no values."""
import collections, csv, pathlib, re, sys

NUMBER = r'(?<![\w.,^-])(\d{1,3}(?:,\d{3})+|\d+)'
VALUES = r'(?:values?|bytes|numbers|coefficients|entries|characters|answers|derivatives)\b'
CASES = (r'(?:cases|satellites|dates|orbits|propagators|propagations|pairs|searches|files|questions|impulses|messages|almanacs|states|places|paths|directions|points|flights|'
         r'changes|calls|frames|filters|fits|measurements|models|names|texts|lines|samples|steps|events|results|triples|stations|builders|maneuvers|manoeuvres|transfers|sets|'
         r'tables|days|maps|positions|intervals|forces|systems|passes|ways|combinations|transforms|rotations|tries|headers|streams|moves|trees|elements)\b')
number = lambda text: int(text.replace(',', ''))


def count(line):
    """Cases and values of one line; None for what it does not say."""
    cases = values = None
    of = re.search(NUMBER + r' of ' + NUMBER + r' (\w+) differ', line)
    if of: 
        if re.match(CASES, of[3]): cases = number(of[2])
        else: values = number(of[2])
    rest = re.sub(NUMBER + r' (?:of ' + NUMBER + r' )?(?:\w+ ){0,2}differ\b', ' ', line)
    rest = re.sub(r'\([^()]*\)', ' ', rest)  # what was refused or left out
    if values is None and (m := re.search(NUMBER + r' ' + VALUES, rest)): values = number(m[1])
    if cases is None and (m := re.search(NUMBER + r' ' + CASES, rest)): cases = number(m[1])
    return cases, values


def read(folder):
    last = {}
    for row in csv.DictReader(open(folder / 'results.tsv'), delimiter='\t', quoting=csv.QUOTE_NONE): last[row['run']] = row
    for row in last.values():
        text = (folder / row['log']).read_text(errors='replace')
        row['lines'] = [line for line in text.splitlines() if line.startswith('PASS')]
        row['cases'] = row['values'] = row['open'] = 0
        for line in row['lines']:
            cases, values = count(line)
            row['cases'] += cases or 0
            row['values'] += values or 0
            row['open'] += values is None
        counted = re.search(r'^COUNTED ([\d,]+) calls of the library(?:, ([\d,]+) values compared)?', text, re.M)
        row['calls'] = number(counted[1]) if counted else 0
        if counted and counted[2] and number(counted[2]) > row['values']: row['values'], row['open'] = number(counted[2]), 0
        row['same'] = re.sub(r'(COUNTED|speed|time).*|[\d.,]+ (?:ns|µs|us|ms|s)\b|ratio [\d.]+|[\d.]+x', '', '\n'.join(row['lines']))
        yield row


def main():
    folders = [pathlib.Path(a) for a in sys.argv[1:] if a != 'check']
    if not folders: sys.exit(__doc__)
    runs = collections.defaultdict(list)
    for folder in folders:
        for row in read(folder): runs[row['run'].split()[0]].append(row)
    if 'check' in sys.argv:
        for name, rows in sorted(runs.items()):
            seeded = [r for r in rows if re.fullmatch(r'\w+ seed=\d+', r['run'])]
            if len(seeded) > 1 and len({r['same'] for r in seeded}) == 1: print('seeds change no count:', name)
            if not any(r['values'] for r in rows): print('no values counted:', name)
        return
    show = lambda n, more='': f'{n:,}{more}' if n else '-'
    print('| Comparison | Seeds | Runs | Cases | Values | Calls of the library | Result | Commit |\n|---|---|---:|---:|---:|---:|---|---|')
    total = collections.Counter()
    for name, rows in sorted(runs.items()):
        seeds = []
        for r in rows:
            seed = m[1] if (m := re.search(r'seed=(\d+)', r['run'])) else 'usual'
            if seed not in seeds: seeds.append(seed)
        bad = [f'{r["state"]} `{r["run"]}`' for r in rows if r['state'] != 'PASS']
        sums = {k: sum(r[k] for r in rows) for k in ('cases', 'values', 'calls')}
        for k, v in sums.items(): total[k] += v
        total['runs'] += len(rows)
        total['bad'] += len(bad)
        total['lines'] += sum(len(r['lines']) for r in rows)
        commits = sorted({r['commit'] for r in rows})
        print(f'| {name.removesuffix("Parity")} | {", ".join(seeds)} | {len(rows)} | {show(sums["cases"])} | {show(sums["values"], "+" * any(r["open"] for r in rows))} | '
              f'{show(sums["calls"])} | {"; ".join(bad) or "identical"} | {", ".join(commits)} |')
    print(f'\n{len(runs)} comparisons in {total["runs"]:,} runs, {total["bad"]} of them not identical: {total["lines"]:,} lines with PASS, {total["cases"]:,} cases, '
          f'{total["values"]:,} values and {total["calls"]:,} calls of the library.')


main()
