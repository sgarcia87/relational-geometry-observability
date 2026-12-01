"""Integrity check and optional isolated main-script replay."""
from pathlib import Path, PurePosixPath
from hashlib import sha256
import argparse, tempfile, shutil, subprocess, sys, zipfile
ROOT=Path(__file__).resolve().parent

def verify_manifest(raw, read):
    n=0
    for line in raw.decode('utf-8').splitlines():
        if not line.strip(): continue
        h,name=line.split(None,1)
        name=name.lstrip('*').removeprefix('./')
        assert sha256(read(name)).hexdigest()==h, name
        n+=1
    return n

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--replay',action='store_true'); a=ap.parse_args()
    count=verify_manifest((ROOT/'SHA256SUMS').read_bytes(),lambda name:(ROOT/name).read_bytes())
    print(f'Snapshot manifest: {count} entries OK',flush=True)
    for z in sorted((ROOT/'archive').glob('*.zip')):
        with zipfile.ZipFile(z) as f:
            assert f.testzip() is None,z.name
            c=0
            for m in f.namelist():
                if m.endswith('SHA256SUMS'):
                    c+=verify_manifest(f.read(m),lambda name:f.read(str(PurePosixPath(m).parent/name)))
            print(f'{z.name}: {c} manifest entries OK',flush=True)
    if a.replay:
        failed=False
        for d in sorted((ROOT/'phases').iterdir()):
            with tempfile.TemporaryDirectory() as td:
                temp=Path(td)/d.name; shutil.copytree(d,temp)
                r=subprocess.run([sys.executable,'-I','verify.py'],cwd=temp,stdout=subprocess.PIPE,check=True)
                results=(temp/'results.json').read_bytes()==(d/'results.json').read_bytes()
                log=r.stdout==(d/'run.log').read_bytes()
                print(f'{d.name}: exact JSON={results}; exact stdout={log}',flush=True)
                failed|=not(results and log)
        if failed: raise SystemExit('One or more exact byte comparisons differ; inspect numeric tolerances and counts.')
if __name__=='__main__': main()
