"""Build the two non-unit volumes: the index volume (front) and the summary volume (back).

  paper/volumes/00-index.typ     series title, list of volumes with page counts, reading map
  paper/volumes/99-summary.typ   the closing summary part (paper/overviews/summary.typ)

Page counts come from the compiled PDFs, so run after `tools/assemble.py`.
"""
from __future__ import annotations
import os, re, sys, json, subprocess

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from assemble import AREA_ZH, AREA_EN, VOL, PDF  # noqa: E402

SUMMARY = 'paper/overviews/summary.typ'
TITLE = [
    '#import "/paper/lib/preamble.typ": *',
    '#counter(page).update(1)',
    '#block(height: 62%)[#align(center + horizon)[',
    '  #text(size: 11pt, fill: luma(90))[#series]',
    '  #v(1.2em)',
    '  #text(size: 28pt, weight: "bold")[#paper-title]',
    '  #v(0.6em)',
]


def pages_of(pdf: str) -> int:
    data = open(pdf, 'rb').read()
    return len(re.findall(rb'/Type\s*/Page[^s]', data))


def compile(src: str) -> bool:
    pdf = os.path.join(PDF, os.path.basename(src)[:-4] + '.pdf')
    r = subprocess.run(['typst', 'compile', src, pdf, '--root', '.', '--diagnostic-format', 'short'],
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        print('FAIL', src, r.stderr.strip()[:400])
    return r.returncode == 0


def main():
    vols = json.load(open('paper/volumes.json', encoding='utf-8'))
    rows = []
    for v in vols:
        pdf = os.path.join(PDF, os.path.basename(v['src'])[:-4] + '.pdf')
        rows.append((v, pages_of(pdf) if os.path.isfile(pdf) else 0))
    total_pages = sum(pg for _, pg in rows)
    sections = sum(v['sections'] for v, _ in rows)

    lines = TITLE + [
        '  #text(size: 12pt, fill: luma(80))[总目录]',
        '  #v(1.5em)',
        f'  #text(size: 9pt, fill: luma(110))[{len(rows)} 卷 · {sections} 节 · {total_pages} 页]',
        ']]',
        '#pagebreak()',
        '== 全书结构',
        '全书按依赖关系组织：先建立基础（逻辑、集合、序、范畴、代数、线性代数、拓扑、测度），再进入分析、代数几何、数论、组合、概率及其应用领域。每一卷内部，章节同样按依赖顺序排列，前一章的概念在后一章中使用。最后一卷是全书的总结。',
        '',
        '#table(',
        '  columns: (auto, 1fr, auto, auto),',
        '  inset: (x: 6pt, y: 4pt),',
        '  align: (right, left, right, right),',
        '  stroke: (x, y) => if y == 0 { (bottom: 0.6pt + luma(120)) } else { (bottom: 0.2pt + luma(220)) },',
        '  table.header[卷][内容][节数][页数],',
    ]
    for v, pg in rows:
        zh = AREA_ZH.get(v['area'], v['area'])
        en = AREA_EN.get(v['area'], v['area'])
        part = f'（{v["part"]}/{v["parts"]}）' if v['parts'] > 1 else ''
        lines.append(f'  [{v["n"]}], [{zh}{part} #text(size: 8pt, fill: luma(110))[{en}]], [{v["sections"]}], [{pg}],')
    lines += [
        f'  [{len(rows) + 1}], [总结 #text(size: 8pt, fill: luma(110))[Summary]], [1], [—],',
        ')',
        '',
        '== 各领域起始卷',
    ]
    seen = {}
    for v, _ in rows:
        seen.setdefault(v['area'], v['n'])
    lines.append('、'.join(f'{AREA_ZH.get(a, a)}（第 {n} 卷）' for a, n in seen.items()) + '。')
    lines.append('')
    idx = os.path.join(VOL, '00-index.typ')
    open(idx, 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
    ok1 = compile(idx)

    body = open(SUMMARY, encoding='utf-8').read().strip() if os.path.isfile(SUMMARY) else '== 总结\n（待补）'
    out = os.path.join(VOL, '99-summary.typ')
    with open(out, 'w', encoding='utf-8') as f:
        f.write('\n'.join([
            '#import "/paper/lib/preamble.typ": *',
            '#let unit-label = "总结"',
            '#set document(title: "总结——Lean 形式化数学全书", author: "Formal Papers")',
            '#counter(page).update(1)',
        ]) + '\n' + body + '\n')
    ok2 = compile(out)
    print('index volume:', 'ok' if ok1 else 'FAILED', '| summary volume:', 'ok' if ok2 else 'FAILED',
          '| volumes', len(rows), '| sections', sections, '| pages', total_pages)


if __name__ == '__main__':
    main()
