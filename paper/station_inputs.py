"""Optional offline raw conversion for the six stations outside the Midway archive."""
import csv
import gzip
import hashlib
import sys
from datetime import timedelta
from pathlib import Path
from zoneinfo import ZoneInfo

from astral import Observer
from astral.sun import sunrise, sunset
import pandas as pd

ROOT = Path(__file__).resolve().parent


def checked_files(folder):
    files = {}
    with (ROOT / 'data/station_sources.csv').open(encoding='utf8') as src:
        for item in csv.DictReader(src):
            path = folder / item['folder'] / item['file']
            if not path.exists():
                path = folder / item['file']  # flat cache also supported
            if hashlib.sha256(path.read_bytes()).hexdigest() != item['sha256']:
                raise ValueError(f'Unexpected SHA-256 for {path.name}')
            files[path.name] = path
    return files


def middle_third(data, dates, observer, zone):
    # All sites are in North America. The dates refer to local mornings.
    # Use absolute time differences across daylight-saving transitions.
    tz = ZoneInfo(zone)
    windows = pd.DataFrame({
        'date': dates,
        'start': [sunset(observer, d.date() - timedelta(days=1), tz) for d in dates],
        'end': [sunrise(observer, d.date(), tz) for d in dates],
    })
    data = data.merge(windows, on='date', validate='many_to_one')
    phase = (data.time - data.start) / (data.end - data.start)
    return data[(phase >= .33) & (phase < .66)]


def american(files, ord_dates, station):
    if station == 'ORD':
        paths = [files[f'ord{y}.csv'] for y in range(2000, 2021)]
        kinds = ['FM-15']
    else:
        sid = {'LGA': '72503014732', 'JFK': '74486094789', 'EWR': '72502014734'}[station]
        paths = [files[f'{sid}_{y}.csv'] for y in range(2022, 2025)]
        kinds = ['FM-15', 'FM-16']
    fields = ['DATE', 'LATITUDE', 'LONGITUDE', 'REPORT_TYPE', 'CIG']
    w = pd.concat([pd.read_csv(f, usecols=fields) for f in paths], ignore_index=True)
    w = w[w.REPORT_TYPE.isin(kinds)].copy()
    w['time'] = pd.to_datetime(w.DATE, utc=True)
    w['date'] = (w.time + pd.Timedelta(hours=6)).dt.tz_localize(None).dt.normalize()
    if station == 'ORD':
        # O'Hare is a station substitution on the Chicago observation dates.
        w = middle_third(w, ord_dates, Observer(41.786, -87.752), 'America/Chicago')
    else:
        dates = [d for year in (2022, 2023, 2024)
                 for d in pd.date_range(f'{year}-03-02', f'{year}-05-31')]
        site = Observer(w.LATITUDE.median(), w.LONGITUDE.median())
        w = middle_third(w, dates, site, 'America/New_York')
        w = w[w.CIG.str.split(',').str[1].isin(['1', '5'])]
    w = w.copy()
    w['code'] = w.CIG.str[:5].astype(int)
    return w[w.code != 99999]


def canadian(files, dates, sid):
    rows = []
    for year in range(2009, 2019):
        with gzip.open(files[f'{sid}-99999-{year}.gz'], 'rt', encoding='latin1') as raw:
            for s in raw:
                if s[25:27] != '00' or s[41:46].strip() not in ('FM-15', 'AUTO', 'SY-MT'):
                    continue
                if 'METAR ' in s:
                    rows.append((s[15:27], int(s[70:75]), s[75], int(s[78:84]), s[84]))
    w = pd.DataFrame(rows, columns=['utc', 'code', 'qc', 'vis', 'vq'])
    w['time'] = pd.to_datetime(w.utc, format='%Y%m%d%H%M', utc=True)
    w['date'] = (w.time + pd.Timedelta(hours=4)).dt.tz_localize(None).dt.normalize()
    w = middle_third(w, dates, Observer(43.74, -79.37), 'America/Toronto').drop_duplicates('time')
    good_vis = w.loc[w.vq.isin(['1', '5']) & (w.vis < 999999), 'date']
    w = w[w.date.isin(good_vis) & w.qc.isin(['1', '5']) & (w.code <= 22000)]
    return w[w.groupby('date').code.transform('size') >= 2]


def convert(folder):
    files = checked_files(folder)
    chicago = pd.read_csv(ROOT / 'data/nights.csv', parse_dates=['date'])
    dates = chicago.loc[chicago.season == 'spring', 'date']
    toronto = pd.read_csv(files['toronto.csv'], parse_dates=['date'])
    mask = ((toronto.season == 'spring') & toronto.date.dt.month.between(3, 6)
            & (toronto.collisions > 0))
    tor_dates = toronto.loc[mask].dropna(subset=['night_wind', 'night_wdir']).date
    frames = []
    for station in ('ORD', 'CYYZ', 'CYTZ', 'LGA', 'JFK', 'EWR'):
        if station in ('CYYZ', 'CYTZ'):
            w = canadian(files, tor_dates, {'CYYZ': 716240, 'CYTZ': 712650}[station])
        else:
            w = american(files, dates, station)
        assert w.code.between(0, 22000).all()
        g = w.assign(u=w.code.eq(22000)).groupby('date')
        df = g.agg(reports=('code', 'size'), sum_codes=('code', 'sum'), unlimited=('u', 'sum'))
        df.insert(0, 'station', station)
        frames.append(df.reset_index())
    table = pd.concat(frames, ignore_index=True)
    table.to_csv(ROOT / 'data/station_nights.csv', index=False)
    print('Rebuilt', len(table), 'station-nights from', len(files), 'verified files.')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python station_inputs.py DIRECTORY_WITH_RAW_FILES')
    convert(Path(sys.argv[1]))
