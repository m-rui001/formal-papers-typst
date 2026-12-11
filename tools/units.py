"""Group PaperLib modules into authoring units and order them by the import DAG.

Outputs
  .work/units.json            [{id, area, path, modules:[...], bytes, rank}]
  .work/units/<id>.md         digest text of the unit's modules, dependency order
"""
from __future__ import annotations
import os, re, sys, json, collections, heapq

DIGEST = '.work/digest.jsonl'
OUTDIR = '.work/units'
MAXMOD = 30
MAXBYTES = 170_000
MINMOD = 12

# foundational areas first; used only to break ties in the area dependency order
FOUNDATION = ['Logic', 'SetTheory', 'Order', 'CategoryTheory', 'Algebra', 'RingTheory', 'FieldTheory',
              'LinearAlgebra', 'GroupTheory', 'RepresentationTheory', 'Topology', 'MeasureTheory',
              'Analysis', 'AlgebraicTopology', 'AlgebraicGeometry', 'NumberTheory', 'Combinatorics',
              'Probability', 'Statistics', 'InformationTheory', 'Dynamics', 'Geometry', 'Optimization',
              'NumericalAnalysis', 'Computability', 'ModelTheory', 'KnotTheory', 'LowDimTopology', 'Data', 'Meta']


def main():
    rows = [json.loads(l) for l in open(DIGEST, encoding='utf-8')]
    by_path = {r['path']: r for r in rows}
    for r in rows:
        r['bytes'] = len(r['digest'])
    # import graph over modules (module names from paths)
    name_of = {p: 'PaperLib.' + p.replace('/', '.') for p in by_path}
    path_of = {v: k for k, v in name_of.items()}
    deps = {}
    for p, r in by_path.items():
        deps[p] = {path_of[m] for m in r['imports'] if m in path_of and path_of[m] != p}
    # topological rank: rank = 1 + max(rank of deps); cycles broken by iteration cap
    indeg = {p: len(d) for p, d in deps.items()}
    rev = collections.defaultdict(list)
    for p, ds in deps.items():
        for d in ds:
            rev[d].append(p)
    rank = {}
    heap = [(0, p) for p, v in indeg.items() if v == 0]
    heapq.heapify(heap)
    left = dict(indeg)
    while heap:
        _, p = heapq.heappop(heap)
        rank[p] = rank.get(p, 0)
        for q in rev[p]:
            left[q] -= 1
            if left[q] == 0:
                rank[q] = max(rank[q] if q in rank else 0, rank[p] + 1)
                heapq.heappush(heap, (rank[q], q))
    cyc = [p for p in by_path if p not in rank]
    for p in cyc:  # modules inside import cycles: place after their resolved dependencies
        seen, stack, mx = set(), [p], 0
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            if x in rank:
                mx = max(mx, rank[x])
            stack.extend(deps[x] - seen)
        rank[p] = mx + 1
    print('modules', len(by_path), 'in cycles', len(cyc), 'max rank', max(rank.values()))

    # area dependency weights
    area_of = {p: p.split('/')[0] for p in by_path}
    adep = collections.Counter()
    for p, ds in deps.items():
        for d in ds:
            if area_of[d] != area_of[p]:
                adep[(area_of[p], area_of[d])] += 1
    areas = sorted(set(area_of.values()))
    fpos = {a: i for i, a in enumerate(FOUNDATION)}
    # topological order of areas with foundation order as priority
    indeg_a = {a: 0 for a in areas}
    rev_a = collections.defaultdict(list)
    for (a, b), c in adep.items():
        if c >= 3:  # ignore stray imports
            indeg_a[a] += 1
            rev_a[b].append(a)
    heap = [(fpos.get(a, 99), a) for a in areas if indeg_a[a] == 0]
    heapq.heapify(heap)
    order = []
    seen = set()
    while heap:
        _, a = heapq.heappop(heap)
        if a in seen:
            continue
        seen.add(a)
        order.append(a)
        for x in rev_a[a]:
            indeg_a[x] -= 1
            if indeg_a[x] == 0:
                heapq.heappush(heap, (fpos.get(x, 99), x))
    for a in sorted(areas, key=lambda x: fpos.get(x, 99)):
        if a not in seen:
            order.append(a)
    print('area order:', order)

    # directory tree: leaf directories hold modules, intermediate ones are nodes only
    dirs = collections.defaultdict(list)
    for p in by_path:
        dirs[p.rsplit('/', 1)[0] if '/' in p else '.'].append(p)
    for d in list(dirs):
        parts = d.split('/')
        for i in range(1, len(parts)):
            dirs.setdefault('/'.join(parts[:i]), [])
    total_n = collections.Counter()
    total_b = collections.Counter()

    def acc(d):
        if d in total_n:
            return total_n[d], total_b[d]
        n = len(dirs.get(d, []))
        b = sum(by_path[p]['bytes'] for p in dirs.get(d, []))
        for c in children(d):
            cn, cb = acc(c)
            n += cn
            b += cb
        total_n[d], total_b[d] = n, b
        return n, b

    child_map = collections.defaultdict(set)
    for d in dirs:
        if d == '.':
            continue
        parts = d.split('/')
        parent = '/'.join(parts[:-1]) if len(parts) > 1 else '.'
        child_map[parent].add(d)

    def children(d):
        return sorted(child_map.get(d, ()))

    def units(d):
        n, b = acc(d)
        if n <= MAXMOD and b <= MAXBYTES:
            return [d]
        kids = children(d)
        if not kids:
            # leaf directory holding more than one unit's worth of modules: slice it
            if n > MAXMOD or b > MAXBYTES:
                direct = sorted(dirs[d])
                return [f'{d}#{i // MAXMOD}' for i in range(0, len(direct), MAXMOD)]
            return [d]
        out, buf, bn, bb = [], [], 0, 0
        for c in kids:
            cn, cb = acc(c)
            if cn > MAXMOD or cb > MAXBYTES:
                if buf:
                    out.append('/'.join(buf) if d == '.' else d + '/' + '+'.join(x.split('/')[-1] for x in buf))
                    buf, bn, bb = [], 0, 0
                out += units(c)
            else:
                buf.append(c)
                bn += cn
                bb += cb
                if bn >= MINMOD or bb >= MAXBYTES // 2:
                    out.append('/'.join(buf) if d == '.' else d + '/' + '+'.join(x.split('/')[-1] for x in buf))
                    buf, bn, bb = [], 0, 0
        if buf:
            out.append('/'.join(buf) if d == '.' else d + '/' + '+'.join(x.split('/')[-1] for x in buf))
        if dirs.get(d):
            # modules sitting directly in d alongside subdirectories
            direct = dirs[d]
            if len(direct) > MAXMOD or sum(by_path[p]['bytes'] for p in direct) > MAXBYTES:
                for i in range(0, len(direct), MAXMOD):
                    out.append(f'{d}#{i // MAXMOD}')
            else:
                out.append(d + '#')
        return out

    def members(u):
        """Modules of a unit path. `dir#k` holds the k-th slice of modules lying directly in
        `dir`; `dir#` holds all of them; a plain path holds everything below it."""
        base, hash_, tag = u.partition('#')
        if hash_:
            direct = sorted(dirs.get(base, []))
            if tag == '':
                return direct
            k = int(tag)
            return direct[k * MAXMOD:(k + 1) * MAXMOD]
        if base == '.':
            return list(dirs.get('.', []))
        # a path with '+' joins several sibling directories by their last segment
        parts = base.split('+')
        if len(parts) > 1:
            # generated paths look like `dir/First+Second+…`: only the first segment is absolute
            parent = parts[0].rsplit('/', 1)[0] if '/' in parts[0] else '.'
            parts = [parts[0]] + [part if parent == '.' else parent + '/' + part for part in parts[1:]]
        paths = []
        for full in parts:
            paths += [p for d in dirs if d == full or d.startswith(full + '/') for p in dirs[d]]
        return paths

    all_units = []
    for a in order:
        root = a if a in child_map or a in dirs else None
        if root is None:
            continue
        for u in units(root):
            ms = sorted(set(members(u)), key=lambda p: (rank[p], p))
            if not ms:
                continue
            all_units.append({'area': a, 'path': u, 'modules': ms, 'bytes': sum(by_path[p]['bytes'] for p in ms),
                              'rank': min(rank[p] for p in ms)})
    all_units.sort(key=lambda u: (order.index(u['area']), u['rank'], u['path']))
    os.makedirs(OUTDIR, exist_ok=True)
    idx = collections.Counter()
    for u in all_units:
        idx[u['area']] += 1
        u['id'] = f"{u['area'].lower()}-{idx[u['area']]:03d}"
        with open(os.path.join(OUTDIR, u['id'] + '.md'), 'w', encoding='utf-8') as f:
            f.write(f"# 单元 {u['id']}　{u['path']}　模块数 {len(u['modules'])}\n\n")
            f.write('本单元按依赖顺序给出各模块的摘要；每个模块先给概述，再给主要声明的数学陈述（★ 为模块自己列出的主要结果）。\n\n')
            for p in u['modules']:
                f.write((by_path[p].get('brief') or by_path[p]['digest']).rstrip() + '\n\n')
    covered = collections.Counter(p for u in all_units for p in u['modules'])
    missing = sorted(set(by_path) - set(covered))
    dup = [p for p, n in covered.items() if n > 1]
    print('coverage: missing', len(missing), 'duplicated', len(dup))
    if missing:
        print('  missing sample', missing[:5])
    json.dump({'area_order': order, 'units': all_units}, open('.work/units.json', 'w', encoding='utf-8'), ensure_ascii=False)
    print('units', len(all_units), 'modules covered', sum(len(u['modules']) for u in all_units))
    sizes = sorted(len(u['modules']) for u in all_units)
    bs = sorted(u['bytes'] for u in all_units)
    print('modules/unit: median', sizes[len(sizes) // 2], 'p90', sizes[int(len(sizes) * .9)], 'max', sizes[-1])
    print('bytes/unit: median', bs[len(bs) // 2], 'p90', bs[int(len(bs) * .9)], 'max', bs[-1])
    print('units per area', collections.Counter(u['area'] for u in all_units).most_common())


if __name__ == '__main__':
    main()
