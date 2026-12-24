"""Optional raw-source step. Pass an existing published data.tar.gz. No networking."""
import sys,hashlib,tarfile,shutil,subprocess,tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
archive=Path(sys.argv[1]).resolve()
sha=hashlib.sha256()
with archive.open('rb') as f:
    for chunk in iter(lambda:f.read(2**21),b''):sha.update(chunk)
if sha.hexdigest()!='e92510f0bcbc7ffe140eadbc2561531d1efcd285b89987ac923582c2b5b163d8':
    raise SystemExit('Expected Mendeley data.tar.gz v1. File digest differs.')
allowed={f'cached_analyses/{n}' for n in ['BLISS_spr_9Apr2021.rds','BLISS_fall_9Apr2021.rds','data.df.sp_11Apr2021.rds','data.df.fa_11Apr2021.rds']}
allowed.update(f'weather/isd/direct/725340-14819-{y}' for y in range(2000,2021))
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    with tarfile.open(archive,'r|gz',bufsize=2**20) as tar:
        for m in tar:
            if not m.isfile() or not m.name.startswith('data/final_analysis/'):continue
            rel=m.name.removeprefix('data/final_analysis/')
            if rel not in allowed:continue
            dest=root/rel
            dest.parent.mkdir(exist_ok=True,parents=True)
            with dest.open('wb') as out:shutil.copyfileobj(tar.extractfile(m),out)
            allowed.remove(rel)
            if not allowed:break
    if allowed:raise RuntimeError(allowed)
    subprocess.run([sys.executable,str(HERE/'reconstruct.py'),str(root)],check=True)
