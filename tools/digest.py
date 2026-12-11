"""Build a compact per-module digest from the PaperLib Lean sources.

For every module: source works (from annotations), the module docstring (narrative + main
declarations/results, minus reference/label bookkeeping), and the Lean signatures of the
documented declarations together with their section variables.

Output: .work/digest.jsonl  (one JSON object per module, dependency order not applied)
"""
from __future__ import annotations
import os, re, sys, json, collections, difflib
from multiprocessing import Pool

SRC = '.work/src'
ROOT = SRC + '/PaperLib'
ANN = SRC + '/annotations/PaperLib'
OUT = '.work/digest.jsonl'
sys.path.insert(0, SRC + '/scripts')
import read_lean as RL  # noqa: E402
from lean_source import strip_comments_and_strings  # noqa: E402

DROP_SECTIONS = re.compile(r'^(references?|tags?|source correspondence|axioms?|implementation notes|literature.*|source notes?)$', re.I)
MAIN_SECTIONS = re.compile(r'^main (declarations|results|definitions)', re.I)
CITE_RE = re.compile(r'\\(?:cite[tp]?|citeyear|ref|eqref|label|autoref|cref|Cref|pageref|nameref|hyperref)\s*(?:\[[^\]]*\])?\s*\{[^}]*\}')
BETWEEN = re.compile(r'^(?:\s|@\[.*?\]|--[^\n]*\n|(?:private|protected|public|noncomputable|scoped|local|partial|unsafe|meta|nonrec)\b)*$', re.S)
IMPORT = re.compile(r'^(?:public\s+)?import\s+(PaperLib\.[^\s]+)', re.M)
NAMED = re.compile(r'^\s*(«[^»]+»|[^\s:({\[]+)')
KIND_LABEL = {
    'theorem': 'theorem', 'lemma': 'lemma', 'megatheorem': 'megatheorem', 'def': 'def', 'abbrev': 'abbrev',
    'structure': 'structure', 'class': 'class', 'class inductive': 'class inductive', 'class abbrev': 'class abbrev',
    'inductive': 'inductive', 'coinductive': 'coinductive', 'opaque': 'opaque', 'axiom': 'axiom', 'instance': 'instance',
}
BODY_KINDS = {'def', 'abbrev', 'structure', 'class', 'class inductive', 'class abbrev', 'inductive', 'coinductive', 'opaque', 'axiom'}
MAX_DECL_TEXT = 500
DOC_STATEMENT_CAP = 420
CAP = 4200
NARRATIVE_CAP = 350
BRIEF_DEF_CAP = 220
BRIEF_THM_CAP = 240
BRIEF_CAP = 1200


def dedent(text: str) -> str:
    lines = text.split('\n')
    while lines and not lines[0].strip():
        lines.pop(0)
    while lines and not lines[-1].strip():
        lines.pop()
    indents = [len(l) - len(l.lstrip()) for l in lines[1:] if l.strip()]
    cut = min(indents) if indents else 0
    return '\n'.join([lines[0]] + [l[cut:] if len(l) >= cut else l for l in lines[1:]])


def parse_module_doc(src: str):
    m = re.search(r'/-!(.*?)-/', src, re.S)
    if not m:
        return '', {}
    body = dedent(m.group(1))
    title = ''
    tm = re.match(r'#\s+(.+?)\n', body)
    if tm:
        title = tm.group(1).strip()
        body = body[tm.end():]
    secs = collections.OrderedDict()
    cur = None
    for line in body.split('\n'):
        hm = re.match(r'##\s+(.+?)\s*$', line)
        if hm:
            cur = hm.group(1).strip()
            secs[cur] = []
        elif cur is None:
            secs.setdefault('', []).append(line)
        else:
            secs[cur].append(line)
    return title, {k: '\n'.join(v).strip() for k, v in secs.items()}


# A "Main declarations" bullet is a list of Lean names followed by a prose description.
# The names are Lean identifiers, not mathematics: keep only the description.
NAME_RUN = re.compile(r'^\s*(?:[-*+]|\d+[.)])?\s*(?:`[^`]*`(?:\s*(?:,|，|and|、)\s*|\s+)?)+:?\s*')


def strip_name_lists(text: str) -> str:
    out = []
    for block in re.split(r'\n(?=\s*(?:[-*+]|\d+[.)])\s)', text):
        m = NAME_RUN.match(block)
        if m:
            rest = block[m.end():].strip()
            if rest:
                out.append('- ' + rest)
        elif block.strip():
            out.append(block.strip())
    return '\n'.join(out)


def parse_module(path: str):
    src = open(path, encoding='utf-8', errors='replace').read()
    try:
        src.encode('utf-8')
    except UnicodeEncodeError:
        src = src.encode('utf-8', 'surrogatepass').decode('utf-8', 'replace')
    clean = strip_comments_and_strings(src)
    lines = clean.split('\n')
    starts = RL._line_starts(clean)
    total = len(clean)
    title, secs = parse_module_doc(src)
    main_names = set()
    narrative = []
    kept = []
    for k, v in secs.items():
        base = k.split(':')[0].strip().rstrip('.').strip()
        if DROP_SECTIONS.match(base):
            continue
        if not v or v.lower() in ('none.', 'none'):
            continue
        if MAIN_SECTIONS.match(base):
            # names first (they are about to be stripped), then keep the prose descriptions
            main_names.update(re.findall(r'`([A-Za-z_][\w.!?\'₀-₉]*)`', v))
            v = strip_name_lists(v)
            if not v:
                continue
        if k == '':
            narrative.append(v)
        else:
            kept.append((k, v))
    header_names = set()
    for _, v in kept:
        header_names.update(re.findall(r'`([A-Za-z_][\w.!?\'₀-₉]*)`', v))
    # the module summary names declarations by their fully qualified name while the source
    # writes them inside a namespace: match on the last segment
    main_leaves = {n.split('.')[-1] for n in main_names}
    header_leaves = {n.split('.')[-1] for n in header_names}

    # scope stack: variables / universes active at each point
    scopes = [[]]
    scope_marks = []  # (offset, text) for context changes
    for i, line in enumerate(lines):
        sm = RL._SCOPE_LINE_RE.match(line)
        if not sm:
            continue
        if sm.group('ns') or sm.group('sec'):
            scopes.append([])
        elif sm.group('end'):
            if len(scopes) > 1:
                scopes.pop()
        elif sm.group('ctx'):
            cmd = sm.group('ctx').split()[-1]
            if cmd in ('variable', 'variables', 'universe', 'universes'):
                end = RL._find_decl_bound(lines, starts, i + 1, RL._indent_width(sm.group('indent')), total)
                text = src[starts[i]:end].strip()
                if text:
                    scopes[-1].append(text)
                    scope_marks.append((starts[i], text))

    decls = []
    for m in RL._ANY_DECL_RE.finditer(clean):
        kind = m.group('kind')
        mods = m.group('mods') or ''
        if 'private' in mods.split():
            continue
        indent = RL._indent_width(m.group('indent'))
        nm = NAMED.match(m.group('rest') or '')
        name = nm.group(1) if nm else ''
        # signature starts right after the name (skip modifiers, attributes, and the docstring)
        sig0 = m.end('kind') + (nm.end() if nm else 0)
        line0 = RL.bisect_right(starts, m.start()) - 1
        end = RL._find_decl_bound(lines, starts, line0 + 1, indent, total)
        rel, opener = RL._find_sig_body_opener(clean[m.end():end], min_bar_indent=indent, require_colon_for_bar=True)
        sig_end = m.end() + rel if rel is not None else end
        # docstring immediately preceding
        doc = ''
        j = src.rfind('/-', 0, m.start())
        if j >= 0:
            k = src.find('-/', j)
            if 0 <= k < m.start() and src[j + 2:k] and src[j + 2] == '-' and BETWEEN.match(src[k + 2:m.start()]):
                doc = dedent(src[j + 3:k])
        leaf = name.split('.')[-1]
        mentioned = name in header_names or leaf in main_leaves or leaf in header_leaves
        # keep what a mathematical account needs: declarations named in the module's own
        # summary, plus definitions/structures carrying a docstring. Everything else is
        # routine API surface that the paper should skip.
        keep = mentioned or (bool(doc) and kind in BODY_KINDS)
        if not keep:
            continue
        # `_ANY_DECL_RE` starts at the line start (with modifiers/attributes); the declaration
        # text begins at the keyword, since the preceding docstring has to be cut off.
        # the bound extends to the next declaration, so cut at the next docstring opener
        nxt = re.compile(r'^[ \t]*/--', re.M).search(src, sig0, end)
        if nxt:
            end = nxt.start()
            sig_end = min(sig_end, end)
        if kind in BODY_KINDS:
            doc = CITE_RE.sub('', doc)
            text = src[sig0:end].strip()
            if len(text) > MAX_DECL_TEXT:
                text = (src[sig0:sig_end].strip() + ' := …') if sig_end > sig0 else text[:MAX_DECL_TEXT] + ' …'
            text = re.sub(r'[ \t]+', ' ', text)
            doc1 = re.sub(r'\s+', ' ', doc)[:200]
        else:
            text = ''
            doc1 = re.sub(r'\s+', ' ', CITE_RE.sub('', doc))[:DOC_STATEMENT_CAP]
        decls.append({'off': m.start(), 'kind': kind, 'name': name, 'text': text, 'doc': doc1, 'main': mentioned})

    # context variables in force at each declaration
    marks = sorted(scope_marks)
    mi = 0
    active = []
    out_decls = []
    for d in decls:
        while mi < len(marks) and marks[mi][0] <= d['off']:
            active.append(marks[mi][1])
            mi += 1
        d['ctx'] = list(active)
        out_decls.append(d)

    rel_path = os.path.relpath(path, ROOT).replace('\\', '/')[:-5]
    imports = sorted(set(IMPORT.findall(clean)))
    return {
        'path': rel_path, 'title': title, 'narrative': '\n\n'.join(narrative).strip(),
        'sections': kept, 'decls': out_decls, 'imports': imports,
    }


def decl_line(d) -> str:
    star = '★ ' if d.get('main') else ''
    kind = KIND_LABEL.get(d['kind'], d['kind'])
    if d['text']:
        line = f'{star}{kind}：{d["text"]}'
        if d['doc']:
            line += f'\n    说明：{d["doc"]}'
    else:
        line = f'{star}{kind}：{d["doc"]}' if d['doc'] else f'{star}{kind}：（无陈述）'
    return line


def render(rec, works) -> str:
    """Author brief for one module: where it comes from, what it is about, and its main
    statements. Lean signatures appear only for definitions, where the type is the content."""
    out = [f'# {rec["path"]}']
    if works:
        agg = collections.defaultdict(lambda: [0, set()])
        for (wk, role), cnt in works.items():
            agg[wk][0] += cnt
            agg[wk][1].add(role)
        ws = []
        for (tid, ttitle, author, year), (cnt, roles) in sorted(agg.items(), key=lambda kv: -kv[1][0])[:5]:
            ws.append(f'{ttitle}（{author} {year}）')
        out.append('背景文献：' + '；'.join(ws))
    if rec['title']:
        out.append('标题：' + rec['title'])
    if rec['narrative']:
        out.append(rec['narrative'])
    for k, v in rec['sections']:
        out.append(f'## {k}\n{v}')
    decls = sorted(rec['decls'], key=lambda d: (not d['main'], d['off']))
    body = [decl_line(d) for d in decls]
    if body:
        out.append('## 声明\n' + '\n'.join(body))
    text = '\n\n'.join(out)
    if len(text) > CAP:
        head, _, _ = text.partition('## 声明\n')
        kept, size = [], len(head)
        for d in decls:
            s = len(decl_line(d)) + 2
            if size + s > CAP and not d['main']:
                break
            kept.append(d)
            size += s
        dropped = len(decls) - len(kept)
        text = head + '## 声明\n' + '\n'.join(decl_line(d) for d in kept) + (f'\n（另有 {dropped} 条略）' if dropped else '')
    return text


def _cut(text: str, cap: int) -> str:
    """Truncate at a word boundary, never inside a math span when that can be avoided."""
    if len(text) <= cap:
        return text
    cut = text.rfind(' ', 0, cap)
    if cut < cap // 2:
        cut = cap
    head = text[:cut].rstrip()
    if head.count('$') % 2:  # an odd number of `$`: fall back to the last complete math span
        last = head.rfind('$')
        head = head[:last].rstrip()
    return head + ' …'


_NORM_RE = re.compile(r'`[^`]*`|\$[^$]*\$|[^a-z0-9]+')


def _norm(text: str) -> str:
    return _NORM_RE.sub(' ', text.lower()).strip()


def _restates(line: str, prevs) -> bool:
    """True when `line` is the same statement as an earlier one, up to the identifiers it
    instantiates (`for X` / `for Y` variants of one theorem).

    `quick_ratio` is linear; the quadratic `ratio` only runs on pairs that already look alike.
    """
    n = _norm(line)
    if not n:
        return True
    for p in prevs:
        if n == p:
            return True
        if len(n) > 40 and len(p) > 40 and (n in p or p in n):
            return True
        if difflib.SequenceMatcher(None, n, p).quick_ratio() > 0.9 and difflib.SequenceMatcher(None, n, p).ratio() > 0.9:
            return True
    return False


def _brief_line(d) -> str:
    star = '★ ' if d['main'] else ''
    kind = KIND_LABEL.get(d['kind'], d['kind'])
    if d['text']:
        return f'{star}{kind}：{_cut(d["text"], BRIEF_DEF_CAP)}' + (f'\n    说明：{_cut(d["doc"], 160)}' if d['doc'] else '')
    if d['doc']:
        return f'{star}{kind}：{_cut(d["doc"], BRIEF_THM_CAP)}'
    return ''


def render_brief(rec, works) -> str:
    """Compact authoring brief: narrative plus the main statements in mathematical prose.

    The source list and the "Main declarations" bullets of `render` are dropped (they repeat
    the docstrings), and statements that only re-instantiate an earlier one (the same theorem
    for a second predicate class, say) are removed.
    """
    out = [f'# {rec["path"]}']
    if rec['title']:
        out.append('标题：' + rec['title'])
    if rec['narrative']:
        out.append(_cut(rec['narrative'], NARRATIVE_CAP))
    decls = sorted(rec['decls'], key=lambda d: (not d['main'], d['off']))
    kept, norms = [], []
    size = sum(len(x) for x in out)
    for d in decls:
        line = _brief_line(d)
        if not line:
            continue
        n = _norm(line)
        if _restates(line, norms):
            continue
        if size + len(line) > BRIEF_CAP and not d['main']:
            continue
        kept.append(line)
        norms.append(n)
        size += len(line)
    dropped = len(decls) - len(kept)
    if kept:
        out.append('## 声明\n' + '\n'.join(kept) + (f'\n（另有 {dropped} 条略）' if dropped > 0 else ''))
    return '\n\n'.join(out)


def ann_worker(path):
    res = collections.defaultdict(collections.Counter)
    try:
        fh = open(path, encoding='utf-8')
    except OSError:
        return {}
    for line in fh:
        line = line.strip()
        if not line:
            continue
        try:
            r = json.loads(line)
        except ValueError:
            continue
        works = []
        for s in r.get('subject') or []:
            if isinstance(s, dict) and s.get('citation'):
                c = s['citation']
                au = c.get('author') or []
                first = (au[0].get('family') or au[0].get('name') or '') if au and isinstance(au[0], dict) else ''
                yr = ''
                try:
                    yr = str(c['issued']['date-parts'][0][0])
                except Exception:
                    pass
                works.append(((c.get('id') or c.get('title') or '', (c.get('title') or '').strip(), first, yr), s.get('role') or ''))
        if not works:
            continue
        for o in r.get('object') or []:
            if isinstance(o, dict) and o.get('type') == 'lean':
                mod = (o.get('location') or {}).get('module')
                if mod:
                    for w, role in works:
                        res[mod][(w, role)] += 1
    return dict(res)


def work(path):
    try:
        rec = parse_module(path)
    except Exception as e:  # never let one module kill the run
        rec = {'path': os.path.relpath(path, ROOT).replace('\\', '/')[:-5], 'title': '', 'narrative': '',
               'sections': [], 'decls': [], 'imports': [], 'brief': '', 'error': f'{type(e).__name__}: {e}'[:200]}
    return rec


def main():
    mods = []
    for dp, dn, fn in os.walk(ROOT):
        for f in fn:
            if f.endswith('.lean'):
                mods.append(os.path.join(dp, f))
    briefs_only = '--briefs-only' in sys.argv
    works = collections.defaultdict(collections.Counter)
    if briefs_only:
        # the source list per module is already in the previous digest; only briefs change
        for line in open(OUT, encoding='utf-8'):
            r = json.loads(line)
            mod = 'PaperLib.' + r['path'].replace('/', '.')
            for w in r.get('works', []):
                for role in w['roles']:
                    works[mod][((w['id'], w['title'], w['author'], w['year']), role)] += 1
        print('modules', len(mods), 'briefs only; modules with works', len(works), flush=True)
    else:
        ann_files = []
        for dp, dn, fn in os.walk(ANN):
            for f in fn:
                if f.endswith('.jsonl'):
                    ann_files.append(os.path.join(dp, f))
        print('modules', len(mods), 'annotation files', len(ann_files), flush=True)
        with Pool(16) as pool:
            for d in pool.imap_unordered(ann_worker, ann_files, chunksize=32):
                for mod, c in d.items():
                    works[mod].update(c)
        print('annotations done; modules with works', len(works), flush=True)
    if True:
        pool = Pool(16)
        n = 0
        with open(OUT + ('.new' if briefs_only else ''), 'w', encoding='utf-8') as f:
            for rec in pool.imap_unordered(work, mods, chunksize=16):
                mod = 'PaperLib.' + rec['path'].replace('/', '.')
                w = works.get(mod)
                if w:
                    agg = collections.defaultdict(set)
                    for (wk, role), _cnt in w.items():
                        agg[wk].add(role)
                    rec['works'] = [{'id': k[0], 'title': k[1], 'author': k[2], 'year': k[3], 'roles': sorted(v)} for k, v in agg.items()]
                else:
                    rec['works'] = []
                rec['digest'] = render(rec, w)
                rec['brief'] = render_brief(rec, w)
                rec['ndecl'] = len(rec['decls'])
                del rec['decls']
                f.write(json.dumps(rec, ensure_ascii=False) + '\n')
                n += 1
                if n % 5000 == 0:
                    print('  digested', n, flush=True)
    if briefs_only:
        os.replace(OUT + '.new', OUT)
    print('wrote', n, 'records to', OUT)


if __name__ == '__main__':
    main()
