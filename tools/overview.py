"""Generate a short data-driven overview for each area: paper/overviews/<area>.typ.

The overview opens the first volume of the area. It lists what the area covers (subareas in
dependency order, with Chinese names from paper/overviews/subarea_zh.json when available) and
how much of it is written (modules, sections). Only authored sections are counted.
"""
from __future__ import annotations
import os, re, json, collections

UNITS = 'paper/units.json'
SRC = 'paper/units'
OUT = 'paper/overviews'
ZH = 'paper/overviews/subarea_zh.json'
TOP = 16


def readable(name: str) -> str:
    """Fallback for a name with no translation: split CamelCase into words."""
    out = re.sub(r'(?<=[a-z0-9])(?=[A-Z])', ' ', name)
    out = re.sub(r'(?<=[A-Z])(?=[A-Z][a-z])', ' ', out)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    data = json.load(open(UNITS, encoding='utf-8'))
    units = data['units']
    zh = json.load(open(ZH, encoding='utf-8')) if os.path.isfile(ZH) else {}
    written = {f[:-4] for f in os.listdir(SRC) if f.endswith('.typ')}
    by_area = collections.defaultdict(list)
    for u in units:
        if u['id'] in written:
            by_area[u['area']].append(u)
    for area, us in by_area.items():
        mods = [m for u in us for m in u['modules']]
        sub = collections.OrderedDict()
        for m in mods:
            parts = m.split('/')
            key = parts[1] if len(parts) > 2 else None
            if key:
                sub[key] = sub.get(key, 0) + 1
        top = sorted(sub.items(), key=lambda kv: (-kv[1], kv[0]))
        shown = top[:TOP]
        names = '、'.join(zh.get(k) or readable(k) for k, _ in shown)
        lines = ['== 本章范围', '']
        tail = f'等 {len(top)} 个方向' if len(top) > TOP else f'共 {len(top)} 个方向'
        lines.append(f'本章按依赖顺序叙述 {len(mods)} 个模块的内容，分为 {len(us)} 节，涵盖 {names}，{tail}。'
                     '各节先给出定义，再给出主要结果。')
        lines.append('')
        lines.append('#remark[规模][' + '；'.join(f'{zh.get(k) or readable(k)} {v} 个模块' for k, v in shown) + '。]')
        lines.append('')
        # no source list: the paper carries no citations
        open(os.path.join(OUT, area + '.typ'), 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
    print('overviews written', len(by_area), '| translated names available', len(zh))


if __name__ == '__main__':
    main()
