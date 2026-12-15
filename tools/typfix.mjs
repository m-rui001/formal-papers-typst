// Compile-driven repair of Typst math slips in authored sections.
// The section body is compiled inside the real preamble; each error that has a known
// mechanical cause is fixed and the body recompiled, until it compiles or an unknown error remains.

export const SYMBOL_FIX = {
  // sets / logic
  'sect': 'inter', 'sect.big': 'inter.big', 'sect.sq': 'inter.sq', 'sect.sq.big': 'inter.sq.big',
  'sect.double': 'inter.double', 'implies': '=>', 'impliedby': '<=', 'iff': '<=>', 'cong': 'tilde.equiv',
  'nmid': 'divides.not', 'lnot': 'not', 'alef': 'aleph', 'amalg': 'product.co', 'coproduct': 'product.co',
  'pr': 'Pr', 'ellipsis': 'dots.h', 'hslash': 'planck', 'ddagger': 'dagger.double', 'paragraph': 'pilcrow',
  'curlyvee': 'or.curly', 'curlywedge': 'and.curly', 'bigsqcap': 'inter.sq.big',
  // circled operators
  'plus.circle': 'plus.o', 'times.circle': 'times.o', 'dot.circle': 'dot.o', 'minus.circle': 'minus.o',
  'plus.circle.big': 'plus.o.big', 'times.circle.big': 'times.o.big', 'dot.circle.big': 'dot.o.big',
  'ast.circle': 'ast.op', 'tensor': 'times.o',
  // arrows
  'harpoon.r': 'harpoon.rt', 'harpoon.l': 'harpoon.lt', 'harpoon.t': 'harpoon.tr', 'harpoon.b': 'harpoon.br',
  'arrow.r.squiggle': 'arrow.r.squiggly', 'arrow.squiggle': 'arrow.r.squiggly',
  'leadsto': 'arrow.r.squiggly', 'twoheadrightarrow': 'arrow.r.twohead', 'rightarrowtail': 'arrow.r.tail',
  'hookrightarrow': 'arrow.r.hook', 'hookleftarrow': 'arrow.l.hook', 'rightsquigarrow': 'arrow.r.squiggly',
  // delimiters
  'angle.l': 'chevron.l', 'angle.r': 'chevron.r', 'lVert': 'norm(', 'rVert': ')', 'lvert': 'abs(', 'rvert': ')',
  'llbracket': 'bracket.l.double', 'rrbracket': 'bracket.r.double',
  'lbrace': '{', 'rbrace': '}', 'lbrack': '[', 'rbrack': ']',
  // accents / fonts
  'widehat': 'hat', 'widetilde': 'tilde', 'mathring': 'circle', 'check': 'caron', 'ddot': 'dot.double',
  'varkappa': 'kappa.alt', 'bm': 'bold', 'boldsymbol': 'bold', 'mathbbm': 'bb', 'mathds': 'bb',
  // black shapes
  'blacksquare': 'square.filled', 'blacklozenge': 'lozenge.filled', 'blackdiamond': 'diamond.filled',
  'Diamond': 'diamond', 'Box': 'qed',
  // operators that Typst lacks as symbols
  'varprojlim': 'op("varprojlim")', 'varinjlim': 'op("varinjlim")', 'colim': 'op("colim")',
  'varlimsup': 'op("varlimsup")', 'varliminf': 'op("varliminf")', 'coloneqq': ':=', 'cfrac': 'frac',
  'mathord': '', 'mathopen': '', 'mathclose': '', 'mathrel': '', 'mathbin': '', 'mathop': '',
  'none': '#none', 'true': '#true',
};

// LaTeX commands that leak into the output: map them to Typst instead of splitting them.
export const LATEX_FIX = {
  'ldots': 'dots.h', 'cdots': 'dots.c', 'vdots': 'dots.v', 'ddots': 'dots.down', 'dots': 'dots.h',
  'frac': 'frac', 'dfrac': 'frac', 'tfrac': 'frac', 'sqrt': 'sqrt', 'binom': 'binom', 'vec': 'arrow',
  'mathbb': 'bb', 'mathcal': 'cal', 'mathfrak': 'frak', 'mathscr': 'scr', 'mathrm': 'upright',
  'mathbf': 'bold', 'mathsf': 'sans', 'mathtt': 'mono', 'mathit': 'italic', 'operatorname': 'op',
  'text': 'upright', 'mbox': 'upright', 'textbf': 'bold', 'textit': 'italic', 'textrm': 'upright',
  'leq': '<=', 'geq': '>=', 'neq': '!=', 'ne': '!=', 'le': '<=', 'ge': '>=', 'to': '->', 'rightarrow': '->',
  'leftarrow': '<-', 'Rightarrow': '=>', 'Leftarrow': '<=', 'Leftrightarrow': '<=>', 'leftrightarrow': '<->',
  'mapsto': '|->', 'infty': 'infinity', 'emptyset': 'emptyset', 'varnothing': 'emptyset',
  'cup': 'union', 'cap': 'inter', 'setminus': 'without', 'subset': 'subset', 'subseteq': 'subset.eq',
  'supset': 'supset', 'supseteq': 'supset.eq', 'in': 'in', 'notin': 'in.not', 'ni': 'in.rev',
  'forall': 'forall', 'exists': 'exists', 'neg': 'not', 'lnot': 'not', 'land': 'and', 'wedge': 'and',
  'lor': 'or', 'vee': 'or', 'times': 'times', 'cdot': 'dot.op', 'circ': 'circle.small',
  'partial': 'partial', 'nabla': 'nabla', 'sum': 'sum', 'prod': 'product', 'int': 'integral',
  'iint': 'integral.double', 'iiint': 'integral.triple', 'oint': 'integral.cont',
  'lim': 'lim', 'limsup': 'limsup', 'liminf': 'liminf', 'sup': 'sup', 'inf': 'inf', 'max': 'max', 'min': 'min',
  'log': 'log', 'ln': 'ln', 'exp': 'exp', 'sin': 'sin', 'cos': 'cos', 'tan': 'tan', 'det': 'det',
  'dim': 'dim', 'ker': 'ker', 'deg': 'deg', 'gcd': 'gcd', 'arg': 'arg', 'hom': 'hom',
  'alpha': 'alpha', 'beta': 'beta', 'gamma': 'gamma', 'delta': 'delta', 'epsilon': 'epsilon.alt',
  'varepsilon': 'epsilon', 'zeta': 'zeta', 'eta': 'eta', 'theta': 'theta', 'vartheta': 'theta.alt',
  'iota': 'iota', 'kappa': 'kappa', 'lambda': 'lambda', 'mu': 'mu', 'nu': 'nu', 'xi': 'xi', 'pi': 'pi',
  'varpi': 'pi.alt', 'rho': 'rho', 'varrho': 'rho.alt', 'sigma': 'sigma', 'varsigma': 'sigma.alt',
  'tau': 'tau', 'upsilon': 'upsilon', 'phi': 'phi.alt', 'varphi': 'phi', 'chi': 'chi', 'psi': 'psi',
  'omega': 'omega', 'Gamma': 'Gamma', 'Delta': 'Delta', 'Theta': 'Theta', 'Lambda': 'Lambda', 'Xi': 'Xi',
  'bigcup': 'union.big', 'bigcap': 'inter.big', 'bigvee': 'or.big', 'bigwedge': 'and.big',
  'bigoplus': 'plus.o.big', 'bigotimes': 'times.o.big', 'bigodot': 'dot.o.big', 'coprod': 'product.co',
  'pmod': 'mod', 'bmod': 'mod', 'pod': 'mod',
  'Pi': 'Pi', 'Sigma': 'Sigma', 'Upsilon': 'Upsilon', 'Phi': 'Phi', 'Psi': 'Psi', 'Omega': 'Omega',
  'ell': 'ell', 'hbar': 'planck', 'aleph': 'aleph', 'wp': 'weierstrass', 'Re': 'Re', 'Im': 'Im',
  'quad': 'quad', 'qquad': 'wide', 'left': 'lr(', 'right': ')', 'bigl': 'lr(', 'bigr': ')',
  'Bigl': 'lr(', 'Bigr': ')', 'biggl': 'lr(', 'biggr': ')', 'middle': 'mid',
  'langle': 'chevron.l', 'rangle': 'chevron.r', 'lfloor': 'floor.l', 'rfloor': 'floor.r',
  'lceil': 'ceil.l', 'rceil': 'ceil.r', 'top': 'top', 'bot': 'bot', 'vdash': 'tack.r', 'dashv': 'tack.l',
  'models': 'models', 'perp': 'perp', 'parallel': 'parallel', 'mid': 'divides', 'sim': 'tilde',
  'simeq': 'tilde.eq', 'approx': 'approx', 'equiv': 'equiv', 'cong': 'tilde.equiv', 'propto': 'prop',
  'pm': 'plus.minus', 'mp': 'minus.plus', 'oplus': 'plus.o', 'ominus': 'minus.o', 'otimes': 'times.o',
  'odot': 'dot.o', 'star': 'star', 'ast': 'ast', 'bullet': 'bullet', 'circ': 'circle.small',
  'bigcirc': 'circle.big', 'diamond': 'diamond', 'square': 'square', 'triangle': 'triangle.t',
  'angle': 'angle', 'degree': 'degree', 'prime': 'prime', 'flat': 'flat', 'natural': 'natural',
  'sharp': 'sharp', 'dag': 'dagger', 'ddag': 'dagger.double', 'S': 'section', 'P': 'pilcrow',
  'colon': ':', 'dotsc': 'dots.c', 'dotsb': 'dots.c', 'dotsm': 'dots.c', 'dotso': 'dots.h',
  'cdotp': 'dot.op', 'centerdot': 'dot.op', 'ltimes': 'times.l', 'rtimes': 'times.r',
  'trianglelefteq': 'lt.tri.eq', 'trianglerighteq': 'gt.tri.eq', 'unlhd': 'lt.tri.eq',
  'unrhd': 'gt.tri.eq', 'lhd': 'triangle.l', 'rhd': 'triangle.r', 'bigsqcup': 'union.sq.big',
  'bigsqcap': 'inter.sq.big', 'sqcup': 'union.sq', 'sqcap': 'inter.sq', 'wr': 'wreath',
  'divideontimes': 'times.div', 'circledast': 'ast.circle', 'intercal': 'top',
  'leqslant': 'lt.eq.slant', 'geqslant': 'gt.eq.slant', 'nmid': 'divides.not',
  'nparallel': 'parallel.not', 'nsim': 'tilde.not', 'ncong': 'tilde.equiv.not',
  'nsubseteq': 'subset.eq.not', 'nsupseteq': 'supset.eq.not', 'subsetneq': 'subset.neq',
  'supsetneq': 'supset.neq', 'precsim': 'prec.tilde', 'succsim': 'succ.tilde',
  'preccurlyeq': 'prec.eq', 'succcurlyeq': 'succ.eq', 'asymp': 'asymp', 'doteq': 'eq.dot',
  'coloneqq': ':=', 'triangleq': 'eq.delta', 'bigtriangleup': 'triangle.t',
  'bigtriangledown': 'triangle.b', 'triangleleft': 'triangle.l', 'triangleright': 'triangle.r',
  'square': 'square', 'blacksquare': 'square.filled', 'lozenge': 'lozenge', 'mho': 'ohm.inv',
};

// Multi-letter names that are notation, not products: quote them instead of splitting.
export const OPERATOR_NAMES = new Set([
  'Spec', 'Proj', 'Hom', 'End', 'Aut', 'Gal', 'Tor', 'Ext', 'Der', 'Lie', 'Ad', 'Tr', 'Pic', 'Div', 'Cl',
  'Res', 'Ind', 'Coind', 'Frac', 'Ann', 'supp', 'char', 'ord', 'vol', 'Mor', 'Nat', 'Fun', 'Set', 'Ab',
  'Grp', 'Ring', 'Mod', 'Alg', 'Sob', 'Bes', 'Frob', 'Verschiebung', 'Ad', 'ad', 'ev', 'coev', 'rk', 'corank',
  'codim', 'cohom', 'Lie', 'Sym', 'Alt', 'GL', 'SL', 'SO', 'SU', 'Sp', 'O', 'U', 'Gal', 'Frob', 'Weil',
  'Jac', 'Cl', 'Pic', 'Br', 'Et', 'Nis', 'zar', 'h', 'wt', 'deg', 'ord', 'res', 'ind', 'coind', 'tr', 'rk',
  'sgn', 'sgn', 'argmax', 'argmin', 'supp', 'Spec', 'Spf', 'Pro', 'Hilb', 'Quot', 'Sym', 'GIT', 'Hodge',
  'Frob', 'Versch', 'div', 'curl', 'grad', 'laplacian', 'Lap', 'Hess', 'Hessian', 'grad', 'div',
  'obstruction', 'index', 'Index', 'ind', 'Ind', 'Coind', 'coind', 'res', 'Res', 'coker', 'coim', 'im',
  'Pr', 'Sq', 'Sym', 'Alt', 'Inn', 'Out', 'Der', 'Lie', 'ad', 'Ad', 'tr', 'Tr', 'vol', 'Vol', 'Cov', 'Var',
  'bias', 'Bias', 'MSE', 'KL', 'TV', 'Lip', 'Holder', 'Per', 'Ent', 'Cap', 'Rate', 'Rel', 'Ent',
  'Hom', 'Ext', 'Tor', 'Ann', 'rad', 'nil', 'Ass', 'Supp', 'Spec', 'Proj', 'Pic', 'Div', 'Cl', 'CH', 'K',
  'rk', 'rank', 'nullity', 'corank', 'codim', 'coh', 'dim', 'trdeg', 'trdeg', 'mult', 'length',   'reg', 'reg', 'reg', 'depth', 'pd', 'idim', 'gdim', 'irr', 'red', 'sat', 'rad', 'soc', 'cen', 'center',
  'snr', 'sinr', 'awgn', 'bsc', 'bmc', 'mac', 'dpc', 'csi', 'dof', 'mmse', 'mrc', 'zf', 'neu', 'elu',
  'selu', 'gelu', 'softmax', 'relu', 'reattach', 'gcd', 'lcm', 'argmin', 'argmax', 'ess', 'inf', 'sup',
]);

const ERR_RE = /:(\d+):(\d+): error: (.*)$/;

// Typst names that may compose an accidentally glued identifier (`\Omega\tau` → `Omegatau`).
const TYPST_NAMES = new Set([
  ...Object.values(LATEX_FIX).filter(v => /^[A-Za-z]{2,}$/.test(v)),
  ...Object.values(SYMBOL_FIX).filter(v => /^[A-Za-z]{2,}$/.test(v)),
  ...OPERATOR_NAMES,
  'alpha', 'beta', 'gamma', 'delta', 'epsilon', 'zeta', 'eta', 'theta', 'iota', 'kappa', 'lambda', 'mu',
  'nu', 'xi', 'pi', 'rho', 'sigma', 'tau', 'upsilon', 'phi', 'chi', 'psi', 'omega',
  'Gamma', 'Delta', 'Theta', 'Lambda', 'Xi', 'Pi', 'Sigma', 'Upsilon', 'Phi', 'Psi', 'Omega',
  'bb', 'cal', 'frak', 'scr', 'op', 'upright', 'bold', 'sans', 'mono', 'italic', 'lr', 'abs', 'norm',
  'floor', 'ceil', 'sqrt', 'root', 'frac', 'binom', 'mat', 'cases', 'arrow', 'chevron', 'dots', 'dot',
  'circle', 'square', 'triangle', 'star', 'ast', 'harpoon', 'bracket', 'brace', 'paren',
  'sinh', 'cosh', 'tanh', 'arcsin', 'arccos', 'arctan', 'arcsinh', 'arccosh', 'arctanh', 'argmax', 'argmin',
  'liminf', 'limsup', 'infinity', 'emptyset', 'without', 'subset', 'supset', 'union', 'inter', 'div', 'mod',
  'image', 'im', 'ker', 'coker', 'rank', 'trace', 'span', 'supp', 'codim', 'dim', 'top', 'bot', 'in', 'not',
  'and', 'or', 'quad', 'wide', 'thin', 'times', 'plus', 'minus', 'eq', 'lt', 'gt', 'neq', 'approx', 'equiv',
]);

// Splits an unknown identifier into known mathematical names and free letters, space-separated:
// `Omegatau` → `Omega tau`, `Dphi` → `D phi`, `xy` → `x y`. Words that do not decompose
// (`Stab`, `snr`) are quoted as upright names instead.
function splitIdent(name) {
  if (OPERATOR_NAMES.has(name) && name.length > 1) return `"${name}"`;
  const parts = [];
  let singles = 0, known = 0, i = 0;
  while (i < name.length) {
    let hit = null;
    for (let len = Math.min(name.length - i, 12); len >= 2; len--) {
      const w = name.slice(i, i + len);
      if (TYPST_NAMES.has(w)) { hit = w; break; }
    }
    if (hit) { parts.push(hit); i += hit.length; known++; }
    else { parts.push(name[i]); singles++; i += 1; }
  }
  if (parts.length === 1) return null;
  if (!known) {
    if (name.length <= 3) return parts.join(' ');          // products: xy, rw, UCV, DP
    return name.length <= 12 ? `"${name}"` : null;          // Stab, snr -> upright name
  }
  if (singles > 2) return `"${name}"`;
  return parts.join(' ');
}

export function splitMath(body) {
  // returns [{math: bool, text}]
  const out = [];
  let cur = '', inMath = false;
  for (let i = 0; i < body.length; i++) {
    const c = body[i];
    if (c === '\\') { cur += c + (body[i + 1] ?? ''); i++; continue; }
    if (c === '$') { out.push({ math: inMath, text: cur }); cur = ''; inMath = !inMath; continue; }
    cur += c;
  }
  out.push({ math: inMath, text: cur });
  return out;
}

function mapMath(body, fn) {
  return splitMath(body).map(s => (s.math ? fn(s.text) : s.text)).join('$');
}

// LaTeX commands that leaked into authored math. Typst reads `\mu` as the literal letters
// "mu" and `\varphi` as an escape of "v" plus the unknown identifier "arphi", so a leaked
// command both renders wrong and defeats the unknown-variable repairs. Convert them before
// compiling, using the guide's conventions (Greek names as in author_guide.md).
function latexCommand(name) {
  if (LATEX_FIX[name] !== undefined) return LATEX_FIX[name];
  if (SYMBOL_FIX[name] !== undefined) return SYMBOL_FIX[name];
  return undefined;
}

function spacedRepl(str, off, len, repl) {
  if (repl === '') return '';
  const before = str[off - 1], after = str[off + len];
  const lead = /^[A-Za-z0-9]/.test(repl) && before && /[A-Za-z0-9]/.test(before) ? ' ' : '';
  const trail = /[A-Za-z0-9]$/.test(repl) && after && /[A-Za-z0-9]/.test(after) ? ' ' : '';
  return lead + repl + trail;
}

export function normalizeMath(body) {
  return mapMath(body, t => t
    // `\frac12` shorthand: `frac(1, 2)`
    .replace(/\\(?:d|t)?frac[ \t]*([0-9A-Za-z])[ \t]*([0-9A-Za-z])/g, (m, a, b) => `frac(${a}, ${b})`)
    // `\La m b d a` / `\va r p h i`: Typst ate the first one or two letters as an escape and
    // the repair then split the rest into single letters. Rejoin and convert the real command.
    .replace(/\\([A-Za-z]+)((?:[ \t]+[A-Za-z]){1,})/g, (m, head, rest, off, str) => {
      const word = head + rest.replace(/[ \t]+/g, '');
      const r = latexCommand(word);
      return r === undefined ? m : spacedRepl(str, off, m.length, r);
    })
    // plain leak: `\mu`, `\mathbb`, `\ldots`; keep a word boundary next to neighbouring letters
    .replace(/\\([A-Za-z]+)/g, (m, name, off, str) => spacedRepl(str, off, m.length, latexCommand(name) ?? name)));
}

function escapeRe(s) {
  return s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
}

function replaceToken(body, token, replacement) {
  // word-boundary replacement inside math only; never inside string literals
  // Typst math identifiers are letters, digits and dots; `_` is the subscript operator, so it
  // is not part of the token. A digit run directly before a letter run (`2mK`) is a separate
  // token in Typst, hence digits are allowed on the left boundary.
  const re = new RegExp(`(?<![A-Za-z."])${escapeRe(token)}(?![A-Za-z0-9."])`, 'g');
  return mapMath(body, t => {
    let out = '', i = 0;
    while (i < t.length) {
      if (t[i] === '"') {
        const j = t.indexOf('"', i + 1);
        const end = j < 0 ? t.length : j + 1;
        out += t.slice(i, end); i = end; continue;
      }
      const m = re.exec(t.slice(i));
      if (!m) { out += t.slice(i); break; }
      out += t.slice(i, i + m.index) + replacement;
      i += m.index + token.length;
      re.lastIndex = 0;
    }
    return out;
  });
}

function tokenAt(body, line, col) {
  const lines = body.split('\n');
  const chars = Array.from(lines[line - 1] ?? '');
  const isWord = c => /[A-Za-z0-9_.]/.test(c);
  let s = Math.min(col, chars.length - 1), e = Math.min(col, chars.length - 1);
  while (s > 0 && isWord(chars[s - 1])) s--;
  while (e < chars.length && isWord(chars[e])) e++;
  return chars.slice(s, e).join('').replace(/\.+$/, '');
}

function replaceAt(body, line, col, token, replacement) {
  // positional fallback for when the boundary-aware replace did not match the reported token
  const lines = body.split('\n');
  const chars = Array.from(lines[line - 1] ?? '');
  const at = chars.join('').indexOf(token, Math.max(0, col - 1));
  if (at < 0) return body;
  chars.splice(at, token.length, replacement);
  lines[line - 1] = chars.join('');
  return lines.join('\n');
}

// `#lemma[标题] 正文` (one argument) -> `#lemma[标题][正文]`: the statement runs to the end of
// the paragraph, i.e. up to the next blank line or the next environment/proof call.
const ENV_CALL = /^(\s*)#(definition|theorem|lemma|proposition|corollary|example|remark)(\[[^\]]*\])[ \t]*(\S.*)$/;

function addMissingBody(body, line) {
  const lines = body.split('\n');
  const i = line - 1;
  const m = ENV_CALL.exec(lines[i] ?? '');
  if (!m) return null;
  let j = i + 1;
  while (j < lines.length && lines[j].trim() !== '' && !/^\s*#/.test(lines[j])) j++;
  const stmt = [m[4], ...lines.slice(i + 1, j)].join('\n').trim();
  if (!stmt) return null;
  lines.splice(i, j - i, `${m[1]}#${m[2]}${m[3]}[${stmt}]`);
  return lines.join('\n');
}

// An unescaped `#` inside math starts a code expression: `$t_# mu$` fails with "expected
// expression". Escape the `#` at the reported position.
function escapeHashAt(body, line, col) {
  const lines = body.split('\n');
  const chars = Array.from(lines[line - 1] ?? '');
  for (const at of [col - 1, col, col - 2]) {
    if (chars[at] === '#' && chars[at - 1] !== '\\') {
      chars[at] = '\\#';
      lines[line - 1] = chars.join('');
      return lines.join('\n');
    }
  }
  return null;
}

function tryFix(body, line, col, msg) {
  if (/^expected expression/.test(msg)) {
    const alt = escapeHashAt(body, line, col);
    if (alt && alt !== body) return { body: alt, what: 'escape #' };
    return null;
  }
  if (/^missing argument: body/.test(msg)) {
    const alt = addMissingBody(body, line);
    if (alt && alt !== body) return { body: alt, what: 'env body' };
    return null;
  }
  let m = msg.match(/^unknown variable: (\S+)/);
  if (m) {
    const name = m[1].replace(/[`,;].*$/, '');
    if (LATEX_FIX[name] !== undefined) return { body: replaceToken(body, name, LATEX_FIX[name]), what: `${name}→${LATEX_FIX[name]}` };
    if (SYMBOL_FIX[name] !== undefined) return { body: replaceToken(body, name, SYMBOL_FIX[name]), what: `${name}→${SYMBOL_FIX[name]}` };
    if (/^[A-Za-z]+$/.test(name) && name.length > 1) {
      if (OPERATOR_NAMES.has(name)) return { body: replaceToken(body, name, `"${name}"`), what: `${name}→"${name}"` };
      const sp = splitIdent(name);
      if (!sp) return null;
      return { body: replaceToken(body, name, sp), what: `${name}→${sp}` };
    }
    let mm = name.match(/^([A-Za-z]+)(\d+)$/);
    if (mm) {
      const letters = mm[1];
      const repl = letters.length === 1 ? `${letters}_${mm[2]}` : `${letters.split('').join(' ')}_${mm[2]}`;
      return { body: replaceToken(body, name, repl), what: `${name}→${repl}` };
    }
    mm = name.match(/^([A-Za-z]\d+)([A-Za-z]+)$/);
    if (mm) return { body: replaceToken(body, name, `${mm[1]} ${mm[2].split('').join(' ')}`), what: `${name} split` };
    return null;
  }
  if (/unknown symbol modifier|does not contain field/.test(msg)) {
    const tok = tokenAt(body, line, col);
    if (tok && SYMBOL_FIX[tok] !== undefined) return { body: replaceToken(body, tok, SYMBOL_FIX[tok]), what: `${tok}→${SYMBOL_FIX[tok]}` };
    return null;
  }
  m = msg.match(/^unknown (?:function|variable): (\S+)/);
  if (m && SYMBOL_FIX[m[1]] !== undefined) return { body: replaceToken(body, m[1], SYMBOL_FIX[m[1]]), what: m[1] };
  return null;
}

export async function compileCheck(id, body, dir = '.work/check') {
  await Bun.write(`${dir}/${id}.typ`, `#import "/paper/lib/preamble.typ": *\n${body}`);
  const p = Bun.spawn(['typst', 'compile', `${dir}/${id}.typ`, `${dir}/${id}.pdf`, '--root', '.', '--diagnostic-format', 'short'], { stderr: 'pipe' });
  const err = (await new Response(p.stderr).text()).trim();
  return { code: await p.exited, err };
}

export function firstError(err, bodyLineOffset = 1) {
  // returns {line (1-based in body), col, msg, raw} or null
  for (const ln of err.split('\n')) {
    const m = ERR_RE.exec(ln.trim());
    if (m) return { line: Number(m[1]) - bodyLineOffset, col: Number(m[2]), msg: m[3], raw: ln.trim() };
  }
  return null;
}

export async function fixAndCompile(id, body, maxIter = 25) {
  const fixes = [];
  const normalized = normalizeMath(body);
  if (normalized !== body) { body = normalized; fixes.push('normalize latex'); }
  for (let i = 0; i < maxIter; i++) {
    const r = await compileCheck(id, body);
    if (r.code === 0) return { ok: true, body, fixes };
    const e = firstError(r.err);
    if (!e) return { ok: false, body, fixes, err: r.err.split('\n').slice(0, 3).join(' | ') };
    let f = tryFix(body, e.line, e.col, e.msg);
    if (f && f.body === body) {
      // the token sits where the boundary regex cannot see it (after a digit, say): use the position
      const m = e.msg.match(/^unknown variable: (\S+)/);
      const tok = m ? m[1].replace(/[`,;].*$/, '') : tokenAt(body, e.line, e.col);
      const repl = /^[A-Za-z]+$/.test(tok) ? splitIdent(tok) : null;
      if (repl) {
        const alt = replaceAt(body, e.line, e.col, tok, repl);
        if (alt !== body) f = { body: alt, what: `${tok}→${repl} (at)` };
      }
    }
    if (!f) return { ok: false, body, fixes, err: `${e.raw}`, line: e.line };
    if (f.body === body) return { ok: false, body, fixes, err: `${e.raw}`, line: e.line };
    body = f.body;
    fixes.push(f.what);
  }
  const r = await compileCheck(id, body);
  return { ok: r.code === 0, body, fixes, err: r.err.split('\n').slice(0, 2).join(' | ') };
}
