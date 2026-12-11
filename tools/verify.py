"""Verify every authored unit: compiles standalone, has a `==` title, no Lean/Markdown leakage.

Usage: python tools/verify.py [--all]     (default: only units not yet verified)
Writes .work/verify.json (unit -> {ok, zh, bytes, issues}) and prints a summary.
"""
from __future__ import annotations
import os, re, sys, json, subprocess
from concurrent.futures import ThreadPoolExecutor

SRC = 'paper/units'
CHK = '.work/check'
STATE = '.work/verify.json'

PATTERNS = {
    'backtick': r'`', 'PaperLib': r'PaperLib', 'Type*': r'Type\*', 'sorry': r'\bsorry\b', 'Lean': r'Lean',
    'formalization': r'形式化', 'md_heading': r'^\s*#{1,6}\s', 'md_bold': r'\*\*', 'md_bullet': r'^\s*\*\s',
    'cite': r'\\cite|\\ref|\\label', 'references': r'参考文献|References', 'import': r'^\s*#import|^\s*#set',
    'fence': r'```', 'abstract': r'^\s*摘要\s*$',
}


def check(uid: str):
    p = os.path.join(SRC, uid + '.typ')
    t = open(p, encoding='utf-8').read()
    issues = []
    if not re.match(r'\s*==\s+\S', t):
        issues.append('no == title')
    # markdown markup is only a problem outside math: `$a^(**)$` is a Typst superscript
    prose = re.sub(r'\$[^$]*\$', '$$', t)
    for k, pat in PATTERNS.items():
        m = re.search(pat, prose, re.M)
        if m:
            i = m.start()
            issues.append(f'{k}: …{t[max(0, i - 30):i + 40]}…'.replace('\n', ' '))
    os.makedirs(CHK, exist_ok=True)
    w = os.path.join(CHK, uid + '.typ')
    open(w, 'w', encoding='utf-8').write('#import "/paper/lib/preamble.typ": *\n' + t)
    r = subprocess.run(['typst', 'compile', w, os.path.join(CHK, uid + '.pdf'), '--root', '.', '--diagnostic-format', 'short'],
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        issues.append('compile: ' + (r.stderr.strip().splitlines() or ['?'])[0][-160:])
    zh = len(re.findall(r'[\u4e00-\u9fff]', t))
    return {'ok': not issues, 'zh': zh, 'bytes': len(t.encode('utf-8')), 'issues': issues}


def main():
    ids = sorted(f[:-4] for f in os.listdir(SRC) if f.endswith('.typ'))
    state = json.load(open(STATE, encoding='utf-8')) if os.path.isfile(STATE) and '--all' not in sys.argv else {}
    todo = [i for i in ids if i not in state or not state[i].get('ok') or '--all' in sys.argv]
    with ThreadPoolExecutor(8) as ex:
        for uid, res in zip(todo, ex.map(check, todo)):
            state[uid] = res
    json.dump(state, open(STATE, 'w', encoding='utf-8'), ensure_ascii=False)
    bad = {k: v for k, v in state.items() if not v['ok']}
    zh = sorted(v['zh'] for v in state.values())
    print(f'units {len(state)}: ok {len(state) - len(bad)}, with issues {len(bad)}')
    if zh:
        print(f'zh chars: min {zh[0]} median {zh[len(zh) // 2]} max {zh[-1]} total {sum(zh):,}')
        print(f'bytes total {sum(v["bytes"] for v in state.values()) / 1e6:.1f} MB')
    for k, v in list(bad.items())[:25]:
        print(' ', k, '|', ' ; '.join(v['issues'])[:220])


if __name__ == '__main__':
    main()
