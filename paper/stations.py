"""Spring weather-code diagnostics, one observation per station and morning."""
import csv
import gzip
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SITES = {
    'MDW': ('Chicago', 'Midway'),
    'ORD': ('Chicago', 'O’Hare'),
    'CYYZ': ('Toronto', 'Pearson'),
    'CYTZ': ('Toronto', 'Billy Bishop'),
    'LGA': ('New York', 'LaGuardia'),
    'JFK': ('New York', 'John F. Kennedy'),
    'EWR': ('New York', 'Newark Liberty'),
}


def series():
    """Return (number of reports, sum of codes, number of unlimited reports)."""
    records = {key: {} for key in SITES}
    with (ROOT / 'data/nights.csv').open() as f:
        spring = {r['date'] for r in csv.DictReader(f) if r['season'] == 'spring'}
    codes = defaultdict(list)
    with gzip.open(ROOT / 'data/reports.csv.gz', 'rt') as f:
        for r in csv.DictReader(f):
            if r['date'] in spring and .33 <= float(r['phase_adj']) < .66:
                codes[r['date']].append(int(r['code']))
    for date, c in codes.items():
        records['MDW'][date] = len(c), sum(c), c.count(22000)
    with (ROOT / 'data/station_nights.csv').open() as f:
        for r in csv.DictReader(f):
            key, date = r['station'], r['date']
            if key == 'MDW' or date in records[key]:
                raise ValueError(f'Unexpected or duplicate observation at {key} on {date}')
            records[key][date] = tuple(int(r[k]) for k in ('reports', 'sum_codes', 'unlimited'))
    if set(records['MDW']) != spring or set(records['ORD']) != spring:
        raise ValueError('Chicago dates do not match the study sample')
    return records


def summarize():
    summary = []
    for station, dates in series().items():
        n, total, u = zip(*dates.values())
        if not all(k > 0 and 0 <= a <= k and 22000*a <= s <= 22000*k
                   for k, s, a in dates.values()):
            raise ValueError(f'Invalid totals for {station}')
        c = [s / k for s, k in zip(total, n)]
        fraction = [a / k for a, k in zip(u, n)]
        # Use the integer totals to apply a strict threshold before rounding.
        high = [a for k, s, a in dates.values() if s > 10000 * k]
        summary.append(dict(station=station, first_year=min(dates)[:4], last_year=max(dates)[:4],
                            nights=len(c), r_squared=statistics.correlation(c, fraction) ** 2,
                            above_10000=len(high), above_10000_with_22000=sum(a > 0 for a in high)))
    with (ROOT / 'results/stations.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=summary[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(summary)
    return summary


if __name__ == '__main__':
    summarize()
