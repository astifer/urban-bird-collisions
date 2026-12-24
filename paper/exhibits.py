"""Generate the tabular values and TikZ drawing commands from the archived CSVs."""
import csv
import gzip
import math
from pathlib import Path

import stations

ROOT = Path(__file__).resolve().parent


def rows(file):
    with (ROOT / 'results' / file).open(encoding='utf-8', newline='') as source:
        return list(csv.DictReader(source))


def one(table, **keys):
    row, = [r for r in table if all(r[k] == v for k, v in keys.items())]
    return row


def interval(row, digits=3):
    values = [f'{float(row[key]):.{digits}f}' for key in ('ratio', 'lo', 'hi')]
    return values[0] + r'\,\bounds{' + values[1] + ', ' + values[2] + '}'


def macro(name, lines):
    return '\\newcommand{\\' + name + '}{%\n  ' + '%\n  '.join(lines) + '%\n}\n'


def shows(rows):
    return [r' & '.join(row) + r' \\' for row in rows]


def build():
    output = ['% Derived by exhibits.py from data/ and results/. Edit the generator to change these values.\n']
    with gzip.open(ROOT / 'data/reports.csv.gz', 'rt', encoding='utf-8') as f:
        reports = [r for r in csv.DictReader(f) if r['date'] == '2018-04-28'
                   and 0.33 <= float(r['phase_adj']) < 0.66]
    assert [int(r['code']) for r in reports] == [1067, 1067, 22000, 22000]
    example = []
    for r in reports:
        time, code = r['utc'][-4:], int(r['code'])
        kind = {'FM-15': 'Routine', 'FM-16': 'Special'}[r['type']]
        meaning = 'Unlimited' if code == 22000 else f'{code:,}~m'
        example.append([time[:2] + ':' + time[2:], kind, f'{code:05}', meaning])
    output.append(macro('caseRows', shows(example)))

    audit = rows('audit.csv')
    coverage = []
    for season, label in [('spring', 'Spring'), ('fall', 'Autumn')]:
        a = one(audit, season=season, sample='main')
        coverage.append([label] + [f'{int(float(a[k])):,}' for k in
                                    ('n', 'finite', 'mixed', 'all_U', 'birds')])
    output.append(macro('coverageRows', shows(coverage)))

    comparison = []
    for row in stations.summarize():
        area, name = stations.SITES[row['station']]
        comparison.append([
            area, name, f"{row['first_year']}–{row['last_year']}",
            f"{row['nights']:,}", f"{row['r_squared']*100:.1f}\\%",
            f"{row['above_10000_with_22000']}/{row['above_10000']}",
        ])
    output.append(macro('stationRows', shows(comparison)))

    bins = [[0, 0, 0] for _ in range(23)]
    for r in rows('reconciliation.csv'):
        if r['season'] == 'spring':
            u = float(r['U'])
            bins[int(float(r['raw']) // 1000)][0 if u == 0 else 2 if u == 1 else 1] += 1
    assert [sum(series) for series in zip(*bins)] == [731, 263, 411]
    bars = []
    for i, counts in enumerate(bins):
        base = 0
        for value, ink in zip(counts, ['measured', 'mixed', 'unlimited']):
            if value:
                bars.append(r'\fill[' + ink + f'] ({i+.06:.2f},{base}) rectangle ({i+.94:.2f},{base+value});')
            base += value
    output.append(macro('histBars', bars))

    posterior = rows('original.csv')
    table = []
    for term, label in [('alpha.cloud', 'Cloud ceiling code'), ('alpha.cloud.light', r'Code \(\times\) lighted area')]:
        table.append([label] + [interval(one(posterior, season=s, coefficient=term))
                                for s in ('spring', 'fall')])
    output.append(macro('posteriorRows', shows(table)))

    spring = [r for r in rows('contrasts.csv') if r['season'] == 'spring']
    table = []
    for sample, model, label in [
        ('main', 'split', 'All valid reports'),
        ('unshifted', 'split', 'Unadjusted solar times'),
        ('routine', 'split', 'Routine reports only'),
        ('main', 'finite', 'Only nights with a measured ceiling throughout'),
        ('main', 'log', 'Logarithm of measured height'),
    ]:
        r = one(spring, sample=sample, model=model, contrast='4v1', light='L95')
        table.append([label, f"{int(r['n']):,}", interval(r, 2)])
    output.append(macro('sensitivityRows', shows(table)))

    # Coordinates are in TeX points. Use the unrounded estimates on the log scale.
    def position(value):
        return 98 + 184 * math.log(float(value)/.16) / math.log(1.65/.16)

    marks = []
    for value in (.2, .3, .5, .7, 1, 1.5):
        x = position(value)
        style = 'black!70, line width=.65pt' if value == 1 else 'black!23, line width=.3pt'
        marks.append(f'\\draw[{style}] ({x:.4f},-6) -- ({x:.4f},-131);')
        marks.append(f'\\node[below] at ({x:.4f},-133) {{{value}}};')
    marks.append(r'\node[anchor=east,font=\bfseries\footnotesize] at (388,0) {Estimate [95\% CI]};')
    for j, (contrast, heading, ink) in enumerate([('4v1','4 km vs 1 km','measured'),
                                                 ('Uv1','All unlimited vs 1 km','unlimited')]):
        marks.append(f'\\node[anchor=west,font=\\bfseries\\small] at (0,{-68*j}) {{{heading}}};')
        for i, (level, desc) in enumerate([('L05',r'51.85\% lit'),('L95',r'100\% lit'),
                                            ('interaction','Ratio of ratios')]):
            r = one(spring, sample='main', model='split', contrast=contrast, light=level)
            a, b, c = (position(r[k]) for k in ('lo','ratio','hi'))
            y = -(i+1)*17 - 68*j
            weight = r'\bfseries ' if i == 2 else ''
            marks.extend([
                f'\\node[anchor=west] at (7,{y}) {{{weight}{desc}}};',
                f'\\draw[{ink},line width=1.15pt] ({a:.4f},{y}) -- ({c:.4f},{y});',
                f'\\draw[{ink},line width=.65pt] ({a:.4f},{y-2}) -- ++(0,4) ({c:.4f},{y-2}) -- ++(0,4);',
                f'\\node[anchor=east] at (388,{y}) {{{weight}{interval(r)}}};',
            ])
            shape = '++(0,4) -- ++(4,-4) -- ++(-4,-4) -- ++(-4,4) -- cycle' if i == 2 else 'circle (2.8pt)'
            marks.append(f'\\fill[{ink}] ({b:.4f},{y}) {shape};')
    output.append(macro('forestMarks', marks))
    (ROOT / 'numbers.tex').write_text(''.join(output), encoding='utf-8')


if __name__ == '__main__':
    build()
