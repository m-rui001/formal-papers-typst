== 积分算子与实根多项式的交错

设 $(alpha, mu)$、$(beta, nu)$ 为测度空间，$bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$E$ 为赋范空间，$L^p(mu; E)$ 记 $E$-值函数的 $p$ 次可积空间。

#definition[乘法算子与积分核算子][
  对 $a in L^infinity(mu)$，由 $(M_a f)(x) = a(x) f(x)$ 定义的算子 $M_a : L^p(mu; E) -> L^p(mu; E)$ 称为符号 $a$ 的乘法算子。对几乎处处强可测的核 $K : alpha times beta -> bb(K)$，形式积分
  $ T_K u (x) = integral_beta K(x, y) u(y) dif nu(y) $
  称为 $K$ 的积分核算子。
]

乘法算子由 Hölder 不等式延拓到整个 $L^p(mu; E)$，并对 $1 <= p <= infinity$ 一致有界。

#theorem[乘子算子的范数][
  设 $mu$ 为 $sigma$-有限测度，$E$ 非平凡，$1 <= p <= infinity$，$a in L^infinity(mu)$。则 $norm(M_a) = norm(a)_(L^infinity)$，且 $a ↦ M_a$ 是单射的代数同态。反之，若 $L^p(mu; E)$ 上的有界线性算子几乎处处由强可测函数 $b$ 的逐点乘法给出，则 $b in L^infinity(mu)$，且该算子恰为 $M_b$。
]

#proof[范数的上界由逐点估计得到；反向不等式用示性函数试验。反向结论则由对 $L^p$ 中示性函数的检验与 $sigma$-有限性推出。]

乘法算子的复合对应符号相乘，因而彼此交换，多项式函数演算也逐点成立：$F(M_a) f$ 几乎处处等于 $x ↦ F(a(x)) f(x)$。对有限测度的可测集 $S_1, S_2$，若 $f$ 与每个 $x in L^p(mu)$ 的乘积在 $S_1$ 与 $S_2$ 上积分总相等，则 $f = g$ 几乎处处，此判别对任意测度与 $0 <= p <= infinity$ 成立。$[0, 1]$ 的示性函数给出范数为 $1$ 的非零乘法算子，而 $t ↦ t$ 不属于 $L^infinity(bb(R))$，故不诱导有界乘法算子。

#theorem[Hille–Tamarkin 定理][
  设 $1 < p, q < infinity$ 互为共轭指数，核 $K$ 在 $mu times nu$ 上几乎处处强可测，且
  $ norm(K)_(L^p(mu; L^q(nu))) = lr(( integral_alpha lr(( integral_beta norm(K(x, y))^q dif nu(y) ))^(p / q) dif mu(x) ))^(1 / p) < infinity . $
  则 $T_K$ 延拓为有界线性算子 $L^p(nu) -> L^p(mu)$，且 $norm(T_K) <= norm(K)_(L^p(mu; L^q(nu)))$。
]

#proof[对每个固定的 $x$ 用 Hölder 不等式，再对 $x$ 取 $L^p$ 范数并用 Fubini 定理。]

Schur 检验给出另一类有界核：若行积分与列积分分别几乎处处不超过 $A, B$，则 $T_K$ 在 $L^p$ 上有界，范数不超过 $max(A, B)$。任一 Hille–Tamarkin 核以及由 $a in L^p(mu)$、$c in L^q(nu)$ 构成的秩一核 $a(x) c(y)$ 都满足 Krasnosel'skii 正则性，即存在常数 $C$ 使
$ norm(x ↦ integral_beta norm(K(x, y)) g(y) dif nu(y))_(L^p) <= C norm(g)_(L^p) $
对一切非负可测 $g$ 成立，正则核同样诱导有界算子。加权 Schur 检验借助一对权函数与分解 $delta_1 + delta_2 = 1$ 给出 $L^p(nu) -> L^q(mu)$ 的有界性（$1 < p <= q < infinity$）；非对角的 $(p_1, q_1, p_2)$ 混合范数条件则给出 $L^(p_1)(nu) -> L^(p_2)(mu)$ 的有界性，其中 $p_2$ 可以小于 $p_1$。核的迭代 $K_0 = K$、$K_(m+1)(t, s) = integral K(t, tau) K_m(tau, s) dif mu(tau)$ 与算子的幂相对应：若 $K$ 正则且算子 $A$ 由 $K$ 表示，则 $A^(m+1)$ 由 $K_m$ 表示，其界为 $C^(m+1)$。

#theorem[核算子的紧性][
  设 $(alpha, mu)$、$(beta, nu)$ 为 $sigma$-有限测度空间，$1 < p, q < infinity$ 互为共轭。则每个 Hille–Tamarkin 核的积分算子在 $L^p$ 上是紧算子。特别地，$L^2(mu times mu)$ 中的平方可积核给出 $L^2(mu)$ 上的紧算子；当 $overline(K(y, x)) = K(x, y)$ 时该算子自伴。
]

#proof[有限个矩形示性核的线性组合在 Hille–Tamarkin 范数中稠密，而秩一核算子的值域至多一维，故紧；紧算子按算子范数收敛的极限仍紧。自伴性由 Fubini 定理与伴随核的共轭转置得到。]

在紧度量测度空间 $(Omega, mu)$ 上，若核 $w$ 的每个截面可积且 $x ↦ w(x, dot.c)$ 在 $L^1(mu)$ 中连续，则 $T_w$ 是连续函数空间上的紧算子，范数恰为 $op("sup")_x integral norm(w(x, y)) dif mu(y)$，并在某点达到。在有限测度空间上，Harris 条件要求非负有界可测核 $m$ 的某个迭代核被正常数夹住：$0 < c_1 <= K_(k_0)(x, y) <= c_2$。此时存在正数 $rho$ 与非负可积的右特征函数，使 $rho$ 等于 $L^p(mu)$ 上核算子的谱半径，且 $rho$ 关于核逐点单调。

#definition[根的交错][
  设 $f, g in bb(R)[X]$ 的根全为实数，按降序计重数排列为 $a_0 >= dots.h >= a_(m-1)$ 与 $b_0 >= dots.h >= b_(n-1)$。若 $n = m$ 或 $n = m+1$，且 $a_i <= b_i$、$b_(i+1) <= a_i$（下标在范围内），则称 $f$ 与 $g$ 的根交错。若 $f, g$ 的首项系数都为正且根交错，记作 $f lt.double g$；并约定零多项式与任何首项系数为正的实根多项式满足此关系。有限族 $(f_i)$ 称为交错序列，若 $i < j$ 时 $f_i lt.double f_j$。
]

#theorem[Obreschkoff 定理][
  设 $f, g in bb(R)[X]$ 首项系数为正且根全为实数。则每个实线性组合 $alpha f + beta g$ 的根全为实数，当且仅当 $f lt.double g$ 或 $g lt.double f$。此时对 $alpha, beta >= 0$ 且 $alpha + beta > 0$，有 $f lt.double alpha f + beta g lt.double g$。
]

#proof[必要性来自根处的符号交错判据与 Wronskian $W(g, f) = g' f - g f'$ 的非负性；充分性则由正锥上的交错逐次逼近。]

交错的判据有多种等价形式：若 $g$ 的根均为单根 $b_0 > dots.h > b_(n-1)$，则 $f lt.double g$ 等价于符号交错 $(-1)^k f(b_k) >= 0$，也等价于 Wronskian 在实轴上非负。Wagner 引理给出交错的保持性：若 $h lt.double f$ 且 $h lt.double g$，则对 $alpha, beta >= 0$ 有 $h lt.double alpha f + beta g$；若 $f lt.double h$ 且 $g lt.double h$，则 $alpha f + beta g lt.double h$；对根全为非正的多项式，$f lt.double g$ 等价于 $g lt.double X f$。Liu–Wang 定理断言，若 $g lt.double f$ 且 $F = a f + b g$、$G = c f + d g$ 首项系数为正、次数相近，则在适当的符号条件下 $G lt.double F$；其微分递推形式给出一族次数递增的多项式保持实根性。

实根性还有若干保持性结论。首项系数为正的实根多项式的导数仍实根，且 $p' lt.double p$。有限族首项系数为正的实根多项式称为相容的，若每个非平凡非负线性组合仍非零且根全为实数；这等价于存在公共的实根多项式 $h$，使每个成员的根都与 $h$ 的根交错。基变换 $X^k ↦ ⟨X⟩_k$、$X^k ↦ S_(k, 2)(X)$ 与广义上升阶乘 $(X | mu)_k$ 都保持根全为非正的性质，后两者还保证根为单根；矩形加法卷积保持根全为非负的性质。若 $p$ 的根全为互异负实数，则其系数序列严格超对数凹；根全为非正时系数超对数凹因而单峰。Hirzebruch 步进算子 $q ↦ (1 + a X) q + X (1 - X) q'$ 在 $q$ 的根为互异负实数且 $op("deg") q < a$ 时保持这一性质并与 $X q$ 交错，由此得到 Hirzebruch–Eulerian 多项式 $p_m$ 具有互异负实根且 $p_(m+1) lt.double X p_m$。复平面中沿实仿射直线 $beta + bb(R) gamma$ 的根坐标给出与实轴情形等价的交错概念，二者由仿射拉回互相转化。
