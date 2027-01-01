#!/usr/bin/env python3
"""Medians of what tools/bench.sh has measured: tools/bench_table.py target/bench/<commit> [part of a program's name]

The same line of each round differs only in its numbers. Each number that changes between the rounds is printed as its median with the smallest and the largest one."""
import collections, pathlib, re, statistics, sys

NUMBER = re.compile(r'(?<![\w.])-?\d[\d,]*(?:\.\d+)?(?:e[+-]?\d+)?')

def value(text):
    return float(text.replace(',', ''))

def lines(file):
    """Lines without their numbers, and the numbers; a line that comes again gets a count."""
    seen = collections.Counter()
    for line in file.read_text(errors='replace').splitlines():
        if line.startswith(('Picked up', 'waiting', 'waited')) or not re.search(r'\d', line):
            continue
        form = re.sub(r' +', ' ', NUMBER.sub('#', line))
        seen[form] += 1
        yield (form, seen[form]), re.sub(r' +', ' ', line), [m for m in NUMBER.findall(line)]

def main():
    folder = pathlib.Path(sys.argv[1])
    wanted = sys.argv[2] if len(sys.argv) > 2 else ''
    programs = sorted({f.name.rsplit('.', 1)[0] for f in folder.glob('*.[0-9]*') if not f.name.endswith('.now')})
    for program in programs:
        if wanted not in program:
            continue
        rounds = sorted(folder.glob(program + '.[0-9]*'))
        found, order = collections.defaultdict(list), []
        for file in rounds:
            for key, line, numbers in lines(file):
                if key not in found:
                    order.append((key, line))
                found[key].append(numbers)
        print(f'== {program}, {len(rounds)} rounds')
        for key, line in order:
            rows = found[key]
            if not any('.' in n for n in rows[0]) or len(rows) < 2:
                continue
            columns, parts = list(zip(*rows)), iter(range(len(rows[0])))
            def told(match):
                column = columns[next(parts)]
                if len(set(column)) == 1:
                    return match.group()
                numbers = [value(x) for x in column]
                return f'{statistics.median(numbers):.4g} [{min(numbers):.4g}..{max(numbers):.4g}]'
            print(NUMBER.sub(told, line))

main()
