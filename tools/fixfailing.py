"""Verify all units, then run the compile-driven repair on exactly the failing ones.

`tools/repair.mjs` compiles every unit it is given, so it is only worth calling with the
handful of ids that `tools/verify.py` reports as broken.

Usage: python tools/fixfailing.py [--all]   (--all re-verifies every unit, not just new ones)
"""
from __future__ import annotations
import glob, json, os, shutil, subprocess, sys

VERIFY = 'tools/verify.py'
REPAIR = 'tools/repair.mjs'


def bun_exe() -> str:
    """`bun` on PATH is a .cmd shim that CreateProcess cannot exec; resolve the real .exe."""
    if os.name == 'nt':
        for shim in glob.glob(os.path.join(os.path.expanduser('~'), 'AppData', 'Roaming', 'npm', 'bun.cmd')):
            exe = os.path.join(os.path.dirname(shim), 'node_modules', 'bun', 'bin', 'bun.exe')
            if os.path.isfile(exe):
                return exe
    return shutil.which('bun') or 'bun'


def main():
    args = ['--all'] if '--all' in sys.argv else []
    r = subprocess.run([sys.executable, VERIFY, *args], capture_output=True, text=True, encoding='utf-8', errors='replace')
    print(r.stdout.strip().splitlines()[0] if r.stdout.strip() else r.stderr[-400:])
    state = json.load(open('.work/verify.json', encoding='utf-8'))
    bad = sorted(k for k, v in state.items() if not v['ok'])
    if not bad:
        print('nothing to repair')
        return
    print('repairing', len(bad), 'units')
    r = subprocess.run([bun_exe(), REPAIR, *bad], capture_output=True, text=True, encoding='utf-8', errors='replace')
    print(r.stdout.strip()[-1500:] or r.stderr[-800:])
    r = subprocess.run([sys.executable, VERIFY, '--all'], capture_output=True, text=True, encoding='utf-8', errors='replace')
    print('\n'.join(r.stdout.strip().splitlines()[:6]))


if __name__ == '__main__':
    main()
