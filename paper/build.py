"""Rebuild the paper and its standalone archive, without network access."""
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import exhibits

ROOT = Path(__file__).resolve().parent
BUILD = ROOT / '.build'
PAPER = 'Chicago-ceiling-note.pdf'
ARCHIVE = 'Chicago-ceiling-reproduction.zip'

# Only the selected inputs, outputs and code belong in the reproducibility package.
FILES = [
    'article.tex', 'paper.sty', 'latexmkrc', 'numbers.tex', 'build.py', 'exhibits.py',
    'README.md', 'requirements.txt', 'analyze.py', 'calibration.py',
    'verify.py', 'refresh.py', 'reconstruct.py', 'run.py',
    'stations.py', 'station_inputs.py', 'data/station_nights.csv',
    'data/station_sources.csv', 'results/stations.csv',
    'data/nights.csv', 'data/reports.csv.gz', 'data/draws.csv.gz',
    'results/audit.csv', 'results/calibration.csv', 'results/clock_discrepancies.csv',
    'results/contrasts.csv', 'results/leave_year_out.csv', 'results/original.csv',
    'results/reconciliation.csv', 'results/restrictions.csv',
]


def build_pdf():
    BUILD.mkdir(exist_ok=True)
    exhibits.build()
    for _ in range(2):
        result = subprocess.run(
            ['xelatex', '-no-shell-escape', '-interaction=nonstopmode', '-halt-on-error',
             '-output-directory=.build', 'article.tex'],
            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if result.returncode:
            raise SystemExit(result.stdout[-2500:])
    log = (BUILD / 'article.log').read_text(encoding='utf-8', errors='replace')
    bad = [s for s in log.splitlines()
           if re.search(r'Overfull \\[hv]box|Missing character|undefined (references|citations)|'
                        r'undefined on input|Rerun to get|multiply defined', s, re.I)]
    if bad:
        raise SystemExit('\n'.join(bad))
    shutil.copyfile(BUILD / 'article.pdf', ROOT / PAPER)
    print(PAPER)


def package():
    files = {name: (ROOT / name).read_bytes() for name in sorted(FILES)}
    checksums = ''.join(f'{hashlib.sha256(data).hexdigest()}  {name}\n'
                        for name, data in files.items())
    files['SHA256SUMS'] = checksums.encode()
    target = BUILD / ARCHIVE
    with ZipFile(target, 'w') as archive:
        for name, data in files.items():
            item = ZipInfo(name)
            item.external_attr = 0o100644 << 16
            archive.writestr(item, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(target) as archive:
        if archive.testzip() is not None or archive.namelist() != list(files):
            raise RuntimeError('Archive verification failed')
    target.replace(ROOT / ARCHIVE)
    print(ARCHIVE)


if __name__ == '__main__':
    build_pdf()
    package()
