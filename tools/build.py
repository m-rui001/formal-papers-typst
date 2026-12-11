"""Final build: verify + repair every unit, assemble the volumes, build the index and summary.

Usage: python tools/build.py [--skip-verify]
"""
from __future__ import annotations
import json, os, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def run(cmd, **kw):
    t0 = time.time()
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, encoding='utf-8', errors='replace')
    out = (r.stdout or '').strip()
    print(f'$ {" ".join(cmd)}  [{time.time() - t0:.0f}s, rc={r.returncode}]')
    if out:
        print('\n'.join(out.splitlines()[-12:]))
    if r.returncode and r.stderr.strip():
        print(r.stderr.strip()[-600:])
    return r.returncode


def main():
    if '--skip-verify' not in sys.argv:
        run([sys.executable, 'tools/fixfailing.py', '--all'])
    run([sys.executable, 'tools/overview.py'])
    run([sys.executable, 'tools/assemble.py'])
    run([sys.executable, 'tools/index.py'])
    vols = json.load(open(os.path.join(ROOT, 'paper/volumes.json'), encoding='utf-8'))
    units = json.load(open(os.path.join(ROOT, 'paper/units.json'), encoding='utf-8'))['units']
    have = {f[:-4] for f in os.listdir(os.path.join(ROOT, 'paper/units')) if f.endswith('.typ')}
    missing = [u['id'] for u in units if u['id'] not in have]
    pdfs = sorted(f for f in os.listdir(os.path.join(ROOT, 'paper/pdf')) if f.endswith('.pdf'))
    size = sum(os.path.getsize(os.path.join(ROOT, 'paper/pdf', f)) for f in pdfs)
    print(f'\nunits {len(have)}/{len(units)} (missing {len(missing)}), volumes {len(vols)}, '
          f'sections {sum(v["sections"] for v in vols)}, pdfs {len(pdfs)}, {size / 1e6:.0f} MB')
    if missing:
        print('missing sample:', missing[:10])


if __name__ == '__main__':
    main()
