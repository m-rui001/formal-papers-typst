"""Assemble authored unit sections into volumes and compile them to PDF.

A volume holds at most MAX_SECTIONS consecutive sections of one area, in dependency order.
Every volume has a title page, a table of contents, the sections, and a page-count metadata
item used by the index volume.

Usage:
  python tools/assemble.py            # write paper/volumes/*.typ and compile paper/pdf/*.pdf
  python tools/assemble.py --no-pdf   # only write the Typst sources
"""
from __future__ import annotations
import os, re, sys, json, subprocess, collections
from concurrent.futures import ThreadPoolExecutor

UNITS = 'paper/units.json'
SRC = 'paper/units'
OVER = 'paper/overviews'
VOL = 'paper/volumes'
PDF = 'paper/pdf'
MAX_SECTIONS = 60
MAX_BYTES = 1_400_000

AREA_ZH = {
    'Meta': '元数学与形式化基础设施', 'Logic': '数理逻辑', 'SetTheory': '集合论', 'Order': '序理论',
    'CategoryTheory': '范畴论', 'Algebra': '代数学', 'RingTheory': '环论', 'FieldTheory': '域论',
    'LinearAlgebra': '线性代数', 'GroupTheory': '群论', 'RepresentationTheory': '表示论',
    'Topology': '拓扑学', 'MeasureTheory': '测度论', 'Analysis': '分析学',
    'AlgebraicTopology': '代数拓扑', 'AlgebraicGeometry': '代数几何', 'NumberTheory': '数论',
    'Combinatorics': '组合数学', 'Probability': '概率论', 'Statistics': '统计学',
    'InformationTheory': '信息论', 'Dynamics': '动力系统', 'Geometry': '几何学',
    'Optimization': '最优化', 'NumericalAnalysis': '数值分析', 'Computability': '可计算性理论',
    'ModelTheory': '模型论', 'KnotTheory': '纽结理论', 'LowDimTopology': '低维拓扑', 'Data': '数据结构',
}
AREA_EN = {
    'Meta': 'Metamathematics', 'Logic': 'Logic', 'SetTheory': 'Set Theory', 'Order': 'Order Theory',
    'CategoryTheory': 'Category Theory', 'Algebra': 'Algebra', 'RingTheory': 'Ring Theory',
    'FieldTheory': 'Field Theory', 'LinearAlgebra': 'Linear Algebra', 'GroupTheory': 'Group Theory',
    'RepresentationTheory': 'Representation Theory', 'Topology': 'Topology',
    'MeasureTheory': 'Measure Theory', 'Analysis': 'Analysis', 'AlgebraicTopology': 'Algebraic Topology',
    'AlgebraicGeometry': 'Algebraic Geometry', 'NumberTheory': 'Number Theory',
    'Combinatorics': 'Combinatorics', 'Probability': 'Probability', 'Statistics': 'Statistics',
    'InformationTheory': 'Information Theory', 'Dynamics': 'Dynamical Systems', 'Geometry': 'Geometry',
    'Optimization': 'Optimization', 'NumericalAnalysis': 'Numerical Analysis',
    'Computability': 'Computability Theory', 'ModelTheory': 'Model Theory', 'KnotTheory': 'Knot Theory',
    'LowDimTopology': 'Low-Dimensional Topology', 'Data': 'Data Structures',
}


def section_title(text: str) -> str:
    m = re.match(r'\s*==\s+(.+)', text)
    return m.group(1).strip() if m else '(无标题)'


def load_sections(units):
    out, missing = [], []
    for u in units:
        p = os.path.join(SRC, u['id'] + '.typ')
        if not os.path.isfile(p):
            missing.append(u['id'])
            continue
        body = open(p, encoding='utf-8').read().strip()
        if not body:
            missing.append(u['id'])
            continue
        if not re.match(r'\s*==\s', body):
            body = '== ' + section_title(body) + '\n' + body
        out.append((u['id'], body))
    return out, missing


def main():
    os.makedirs(VOL, exist_ok=True)
    os.makedirs(PDF, exist_ok=True)
    data = json.load(open(UNITS, encoding='utf-8'))
    order = data['area_order']
    by_area = collections.defaultdict(list)
    for u in data['units']:
        by_area[u['area']].append(u)
    for old in os.listdir(VOL):
        os.remove(os.path.join(VOL, old))
    vols, missing = [], []
    for area in order:
        if area not in by_area:
            continue
        secs, miss = load_sections(by_area[area])
        missing += miss
        if not secs:
            continue
        zh, en = AREA_ZH.get(area, area), AREA_EN.get(area, area)
        chunks, cur, size = [], [], 0
        for uid, body in secs:
            if cur and (len(cur) >= MAX_SECTIONS or size + len(body) > MAX_BYTES):
                chunks.append(cur)
                cur, size = [], 0
            cur.append((uid, body))
            size += len(body)
        if cur:
            chunks.append(cur)
        for k, chunk in enumerate(chunks, 1):
            part = f'（{k}/{len(chunks)}）' if len(chunks) > 1 else ''
            head = [
                '#import "/paper/lib/preamble.typ": *',
                f'#let unit-label = "{zh}"',
                f'#set document(title: "{zh}{part}——{en}", author: "Formal Papers")',
                '#counter(page).update(1)',
                '#block(height: 62%)[#align(center + horizon)[',
                '  #text(size: 11pt, fill: luma(90))[#series]',
                '  #v(1.2em)',
                f'  #text(size: 26pt, weight: "bold")[{zh}{part}]',
                '  #v(0.5em)',
                f'  #text(size: 13pt, fill: luma(80))[{en}]',
                '  #v(1.5em)',
                f'  #text(size: 9pt, fill: luma(110))[{len(chunk)} 节]',
                ']]',
                '#pagebreak()',
                '#outline(title: [目录], depth: 2, indent: 0em)',
                '#pagebreak()',
            ]
            over = os.path.join(OVER, area + '.typ')
            if k == 1 and os.path.isfile(over):
                # inlined, not `#include`d: an included file runs in its own scope where the
                # preamble bindings (theorem environments, series) are not visible
                head.append(open(over, encoding='utf-8').read().strip())
                head.append('#pagebreak()')
            out = os.path.join(VOL, f'{len(vols) + 1:02d}-{area}-{k}.typ')
            with open(out, 'w', encoding='utf-8') as f:
                f.write('\n'.join(head) + '\n')
                for i, (uid, body) in enumerate(chunk):
                    f.write(body + '\n')
                    if i + 1 < len(chunk):
                        f.write('\n')
                f.write('#context metadata(counter(page).get().first()) <pages>\n')
            vols.append({'n': len(vols) + 1, 'area': area, 'part': k, 'parts': len(chunks), 'src': out,
                         'sections': len(chunk), 'bytes': size, 'units': [u for u, _ in chunk]})
    json.dump(vols, open('paper/volumes.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('volumes', len(vols), 'sections', sum(v['sections'] for v in vols), 'missing units', len(missing))
    if missing:
        print('  missing sample', missing[:10])
    if '--no-pdf' in sys.argv:
        return
    fails = []

    def compile_one(v):
        pdf = os.path.join(PDF, os.path.basename(v['src'])[:-4] + '.pdf')
        r = subprocess.run(['typst', 'compile', v['src'], pdf, '--root', '.', '--diagnostic-format', 'short'],
                           capture_output=True, text=True, encoding='utf-8', errors='replace')
        return (v['src'], r.returncode, r.stderr.strip())

    with ThreadPoolExecutor(8) as ex:
        for src, rc, err in ex.map(compile_one, vols):
            if rc:
                fails.append((src, err.splitlines()[:3]))
    print('compiled', len(vols) - len(fails), 'of', len(vols))
    for src, err in fails:
        print('FAIL', src, err)
    total = sum(os.path.getsize(os.path.join(PDF, f)) for f in os.listdir(PDF) if f.endswith('.pdf'))
    print('pdf total MB %.1f' % (total / 1e6))


if __name__ == '__main__':
    main()
