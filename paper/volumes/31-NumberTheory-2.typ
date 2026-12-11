#import "/paper/lib/preamble.typ": *
#let unit-label = "数论"
#set document(title: "数论（2/3）——Number Theory", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[数论（2/3）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Number Theory]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 代数函数域的 zeta 级数与单位群

设 $F/k$ 为代数函数域，其常数域 $k$ 为 $q$ 元有限域，$g$ 为 $F$ 的亏格。记 $"Div"(F)$ 为除子群，$ell(D)$ 为 Riemann–Roch 空间 $L(D)$ 的维数，$h_F$ 为零次除子类群 $"Cl"^0(F)$ 的阶。

#definition[有效除子的分层与 Hasse–Weil zeta 级数][
对 $n in bb(N)$，令 $"Eff"_n(F/k) = lr(\{ D in "Div"(F) | D >= 0 and op("deg")(D) = n \})$，并记 $A_n(F/k) = abs("Eff"_n(F/k))$。整系数形式幂级数 $Z_(F/k)(T) = sum_(n=0)^infinity A_n(F/k) T^n$ 称为 $F/k$ 的 Hasse–Weil zeta 级数。令 $P_(F/k)(T) = (1 - T)(1 - q T) Z_(F/k)(T)$，并取其前 $2g + 1$ 项得 $L_(F/k)(T) = sum_(i=0)^(2g) lr([T^i]) P_(F/k)(T) T^i$，称为 $L$-多项式。
]

#theorem[除子类的计数公式][
若 $k$ 是 $F$ 的全常数域，则 $[z] arrow.r "div"(z) + D$ 给出 $bb(P)_k(L(D))$ 与完全线性系 $norm(D)$ 之间的双射，且 $(q - 1) norm(D) = q^(ell(D)) - 1$。对每个 $n$ 按除子类分组，得到
$ (q - 1) A_n(F/k) = sum_(op("deg")(c) = n) (q^(ell(c)) - 1) $。
]

当 $n >= 2g - 1$ 时，Riemann–Roch 定理给出闭式 $(q - 1) A_n(F/k) = h_F (q^(n + 1 - g) - 1)$。在 $0 <= n <= 2g - 2$ 的范围内，典范类 $W$ 给出对合 $c arrow.r [W] - c$，它把次数为 $n$ 的类映为次数为 $2g - 2 - n$ 的类，由此得到对偶公式
$ q^(g - 1) (q - 1) A_n(F/k) - q^n (q - 1) A_(2g - 2 - n)(F/k) = h_F (q^n - q^(g - 1)) $。

#theorem[有理性与函数方程][
清除后的级数从 $2g + 1$ 次起系数为零，故 $Z_(F/k)(T) = L_(F/k)(T) / ((1 - T)(1 - q T))$。$L$-多项式的次数恰为 $2g$，其系数满足 $q^i L_(2g - i) = q^g L_i$（$0 <= i <= 2g$）。对任意特征零的域 $E$ 及 $t in E^times$，有
$ L_(F/k)(t) = q^g t^(2g) L_(F/k)(1 / (q t)) $。
此外 $L_(F/k)(1) = h_F$。
]

对有理函数域 $k(X)$，有 $A_n(k(X)/k) = sum_(j=0)^n q^j$，故 $(1 - T)(1 - q T) Z_(k(X)/k)(T) = 1$，其 $L$-多项式为 $1$。

设 $S$ 为 $F$ 的有限位置集。$S$-单位群 $U_S$ 是 $F^times$ 中除子支集落在 $S$ 内的元素所成的子群；赋值同态 $U_S -> product_(P in S) bb(Z)$ 把 $u$ 送到 $P arrow.r op("ord")_P(u)$。

#theorem[函数域的 Dirichlet 单位定理][
设 $S$ 非空。赋值同态的核是全常数域的单位群，当 $k$ 为 $F$ 的全常数域时即为 $k^times$；其像的秩为 $abs(S) - 1$。因此 $U_S$ 同构于全常数域的单位群与 $bb(Z)^(abs(S) - 1)$ 的直积；特别地，$U_S$ 有限生成。当 $k$ 有限时，核恰好是挠子群。
]

若 $O$ 是 $F/k$ 的 Dedekind 仿射模型，其有限位置恰为 $S$ 的补，则 $O^times$ 与 $U_S$ 典范同构。当 $S = \{P_0\}$ 只含一个位置时，$S$-单位就是常数单位，故在精确常数域的情形 $O^times tilde.eq k^times$。设 $w_1 != w_2$ 次数相同，两位置调整子 $R(w_1, w_2)$ 定义为类 $[w_1 - w_2]$ 在 $"Cl"(F)$ 中的阶；它整除 $abs("Cl"^0(F))$，在 $k$ 有限时为正，并整除每个 $\{w_1, w_2\}$-单位在 $w_1$ 处的赋值。此时存在基本单位 $epsilon$，满足 $op("ord")_(w_1)(epsilon) = - R(w_1, w_2)$，使每个 $\{w_1, w_2\}$-单位唯一地写成 $c epsilon^m$，其中 $c in k^times$，$m in bb(Z)$。例如在 $bb(F)_3(X)$ 上取 $S = \{infinity, (X)\}$ 时 $R = 1$。

#theorem[Stickelberger–Swan 定理][
设 $bb(F)$ 为奇特征有限域，$f in bb(F)[X]$ 非零。则
$ chi(op("disc")(f)) = (-1)^(op("deg")(f)) mu(f) $，
其中 $chi$ 为二次特征，$mu$ 为多项式环上的 Möbius 函数。特别地，$mu(f) = 0$ 当且仅当 $f$ 不是无平方因子的。
]

由此，判别式为平方的示性函数等于 $(1 + (-1)^(op("deg")(f)) mu(f) + bb(1)_(mu(f) = 0)) / 2$。Möbius 反演在此有两种形式：对首一因式求和 $sum_(d divides f) mu(d)$ 在 $f$ 为常数时为 $1$，否则为 $0$；而对满足 $d^2 divides f$ 的首一 $d$ 求和则得到 $mu(f)^2$。两者都有按次数分层的变体。在 $bb(F)_3$ 上，$X^2 + 1$、$X^2 - 1$ 与 $X^2$ 分别给出定理两侧取 $-1$、$1$ 与 $0$ 的例子；在 $bb(F)_2$ 上，$X^2 + X + 1$ 说明奇特征的假设不可去掉。

#proposition[移位单位的最大公因式][
设 $u, v in F^times$，且 $1 - u$ 与 $1 - v$ 均非零。记 $(1 - u)_0$ 为 $1 - u$ 的零除子，$H_(F/k)(u)$ 为 $u$ 的全局高度。则 $op("deg")((1 - u)_0) = H_(F/k)(u)$，从而
$ op("deg")(op("gcd")((1 - u)_0, (1 - v)_0)) <= min(H_(F/k)(u), H_(F/k)(v)) $。
]

若 $u, v$ 模 $k^times$ 乘性无关，即 $u^a v^b in k$ 蕴含 $a = b = 0$，则 $op("supp")(u) union op("supp")(v)$ 至少含有三个位置，穿孔曲线的 Euler 特征 $op("deg")(op("supp")(u) union op("supp")(v)) + 2g - 2$ 至少为 $1$。设 $k$ 为完全的全常数域且 $F = k⟮x, y⟯$，$x, y$ 均在 $k$ 上超越，则 Castelnuovo 界给出 $g <= (H_(F/k)(x) - 1)(H_(F/k)(y) - 1)$；而对不可约二元多项式 $phi$ 定义出的函数域，$x$ 的高度不超过 $phi$ 关于相应变量的次数。位置特化界及其在 Corvaja–Zannier 定理的小特征与有界高度基本情形中的应用也成立。

最后考虑二次函数域 $K = bb(F)_q(X)(sqrt(D))$，其中 $q$ 为奇数，$D in bb(F)_q[X]$ 无平方因子且次数为正。对非零 $B$，将 $B$ 归一化为首一后定义二次 Kronecker 符号 $lr((D / B))_2 in \{0, 1, -1\}$。无穷远处的特征在 $op("deg")(D)$ 为偶数时依首项系数是否为平方取 $1$ 或 $-1$，为奇数时取 $0$。$L$-级数的 $n$ 次系数为 $sum_(op("deg")(f) = n) lr((D / f))_2$，求和遍历次数为 $n$ 的首一多项式。有限位置处的分裂由 $D$ 模该位置是否为平方决定：$p divides D$ 时分歧，$D mod p$ 为非零平方时完全分裂。

== 高斯和的互反律与椭圆曲线的惯性作用

#definition[高斯和与雅可比和][设 $F$ 为有限域。对 $F$ 上取值于交换环的乘法特征 $chi_1, chi_2$ 与加法特征 $psi$，定义雅可比和与高斯和
$ J(chi_1, chi_2) = sum_(x in F) chi_1(x) chi_2(1 - x), quad g(chi, psi) = sum_(x in F) chi(x) psi(x). $
对整数 $a, b, c$ 与正整数 $C$，定义广义二次高斯和与半周期和
$ G(a, b, c) = sum_(n=0)^(abs(c)-1) exp(2 pi i (a n^2 + b n)/c), quad S(A, B, C) = sum_(n=0)^(C-1) exp(pi i (A n^2 + B n)/C). $]

特征为素数 $p$ 的有限域上有典范加法特征 $psi_0(x) = exp(2 pi i "Tr"(x)/p)$，其中 $"Tr"$ 为到 $bb(F)_p$ 的迹映射。它非平凡且本原，并满足 $psi_0(x^p) = psi_0(x)$，因而 $g(chi^p, psi_0) = g(chi, psi_0)$。其完全正交关系为
$ sum_(x in F) psi_0(b x) = cases(abs(F) & "若" b = 0, 0 & "否则"), $
在 $F^times$ 上求和则在 $b != 0$ 时给出 $-1$。此外，若 $op("gcd")(m, abs(F) - 1) = 1$，则幂映射 $u mapsto u^m$ 是 $F^times$ 的自同构。

#theorem[雅可比和的赋值][设 $K$ 为域且 $abs(F)$ 在 $K$ 中非零。若 $chi_1 chi_2 != 1$ 且 $psi != 1$，则
$ J(chi_1, chi_2) = frac(g(chi_1, psi) g(chi_2, psi), g(chi_1 chi_2, psi)). $
取 $K = bb(C)$：若 $chi_1, chi_2, chi_1 chi_2$ 均非平凡，则 $abs(J(chi_1, chi_2)) = sqrt(abs(F))$；若 $chi_1 chi_2 = 1$ 而 $chi_1 != 1$，则其模为 $1$。只要 $chi_1, chi_2$ 之一非平凡，就有 $abs(J(chi_1, chi_2)) <= sqrt(abs(F))$。]

#proof[将 $g(chi_1, psi) g(chi_2, psi)$ 按和式 $x + y$ 分组并作变量替换，即得商公式；再取复共轭并利用乘法特征的正交关系即得模平方恒等式，退化情形由 $J(chi_1, chi_1^(-1)) = -chi_1(-1)$ 单独算出。]

把乘法特征换成幂函数即可把雅可比和化为多项式幂和：若环同态把 $chi_1(x)$ 映为 $x^A$、把 $chi_2(x)$ 映为 $x^B$，则 $J$ 的像等于 $sum_(x in F) x^A (1 - x)^B$。当 $1 <= A$ 且 $A + B < abs(F) - 1$ 时该和为零，当 $A + B = abs(F) - 1$ 时等于 $-(-1)^B$，在分裂素数 $p equiv 1 mod M$ 处它还可用升阶乘多项式的取值表示。

#theorem[二次高斯和的模与非零判别][设 $q > 0$ 且 $op("gcd")(abs(a), q) = 1$。若 $q$ 为奇数，则 $abs(G(a, b, q)) = sqrt(q)$；若 $q$ 为偶数，则当 $q/2 mod 2 != b mod 2$ 时 $G(a, b, q) = 0$，否则 $abs(G(a, b, q)) = sqrt(2 q)$。特别地，总有 $abs(G(a, b, q)) <= sqrt(2 q)$。]

#proof[先按 $op("gcd")(abs(a), abs(c))$ 作公因子约化，再用中国剩余定理把模分解为互素因子，最后在奇模与 $2$ 的幂模上分别配方并用 Kronecker 符号求值。]

二次相位 $exp(2 pi i (p_i m + p_1 m^2)/q)$ 的每个离散傅里叶系数在奇模时模为 $1/sqrt(q)$，一般模时不超过 $sqrt(2)/sqrt(q)$。对长度为 $q$ 的二次 Weyl 和，只要 $abs(t - a/q) <= 1/q^2$，便有 $abs(W_q(x, t)) <= 5 sqrt(q (1 + log q))$。

#definition[Dedekind 和][记 $tilde(B)_1(x) = x - floor(x) - 1/2$ 为周期伯努利函数，整数处取 $-1/2$。对整数 $a, c$ 定义
$ s(a, c) = sum_(k=0)^(abs(c)-1) tilde(B)_1(k/abs(c)) tilde(B)_1(a k/abs(c)). $]

它对模为偶函数、对分子为奇函数，且只依赖分子模 $c$ 的剩余类；$s(1, c) = frac((c-1)(c-2), 12 c)$。

#theorem[两类互反律][对正整数 $A, C$ 与整数 $B$，若 $2 divides A C + B$，则
$ S(A, B, C) = sqrt(frac(C, A)) exp(pi i/4) exp(- pi i B^2/(4 A C)) S(-C, -B, A). $
对互素正整数 $a, c$，有
$ s(a, c) + s(c, a) = -1/4 + frac(a^2 + c^2 + 1, 12 a c). $]

#proof[前半由把一半周期和写成完整和的差并对模作变量替换得到，后半由周期伯努利函数的傅里叶展开与部分分式求和得到。]

Dedekind 互反律使 Rademacher 函数 $Phi: "SL"_2(bb(Z)) -> bb(Z)$ 取整数值，并满足上同调律
$ Phi(A B) = Phi(A) + Phi(B) - 3 op("sgn")(c(A) c(B) c(A B)). $
它还给出余切公式 $sum_(j=1)^(p-1) op("cot")(pi j/p) op("cot")(pi q j/p) = 4 p s(q, p)$，以及 $c^2 equiv -1 mod b$ 时 $s(c, b) = 0$ 的消失引理。对反对称化的移位高斯和 $F(c, a, r) = f(c, a, r) - f(c, a, -r)$，换模 $c <-> a$ 给出 Gauss–Dedekind 公式，并把指标为 $2$ 的 Jacobi–Kloosterman 和之差精确约化为 Dedekind 相位。

#theorem[半稳定椭圆曲线的惯性作用][设 $E$ 为 $bb(Q)$ 上的椭圆曲线，$p$ 为奇素数，$H$ 为 $E[p]$ 的非平凡真 $"Gal"(overline(bb(Q))/bb(Q))$ 不变子群。若 $E$ 在 $p$ 处半稳定，则 $p$ 处的惯性群在 $H$ 上平凡作用，或在商 $E[p]/H$ 上平凡作用；若 $v$ 是不整除 $p$ 的半稳定素数，则 $v$ 处的惯性群在 $H$ 与 $E[p]/H$ 上均平凡作用。若 $H$（或 $E[p]/H$）在每个有限素数处的惯性作用都平凡，则伽罗瓦群在其上的作用处处平凡。]

#proof[野惯性情形依赖形式群 $[p]$ 级数在局部域上的 Weierstrass 分解与半稳定约化的惯性像结构；驯惯性情形由半稳定曲线的 Tate 曲线型描述给出；最后对处处非分歧的特征应用 Minkowski 定理。]

相关的局部结论还有：若特征零非阿基米德局部域的剩余域特征为 $p$ 且 $p$ 为一致化子，则良约化且约化为超奇异的椭圆曲线在约化核中除零外没有 $p$-挠点；在 $p >= 5$ 且 $v divides.not p$ 时，势良约化保证 $p$ 不整除模 $p$ 惯性像的阶。整体上，若两条椭圆曲线的模 $p$ 表示不可约且在几乎所有 $v divides.not p$ 处 Frobenius 迹相同，则这两个表示同构。

== 数的几何：约化基、凸体与转移原理

设 $E$ 为有限维实内积空间。$E$ 中离散且满秩的 $bb(Z)$-子模称为格，记作 $Lambda$；其对偶格为 $Lambda^* = lr(\{ y in E | forall x in Lambda, chevron.l x, y chevron.r in bb(Z) \})$，余体积记作 $op("covol")(Lambda)$。对含原点的凸体 $K$，记 $lambda_i(Lambda, K)$ 为 $Lambda$ 关于 $K$ 的第 $i$ 个逐次极小，即使 $Lambda$ 中有 $i+1$ 个线性无关向量落入 $t K$ 的最小 $t$。整矩阵的列所生成的格在右乘幺模矩阵时不变；满行秩整矩阵经幺模列变换可化为下三角 Hermite 标准形，其对角元为正，行列式为对角元之积。

设 $b_0, dots, b_(d-1)$ 为线性无关的向量，其 Gram–Schmidt 正交化记作 $b_i^*$，系数为 $mu_(i j) = chevron.l b_i, b_j^* chevron.r / norm(b_j^*)^2$。

#definition[约化基][称该族为尺寸约化的，若对一切 $j < i$ 有 $abs(mu_(i j)) <= 1/2$。若它尺寸约化，且对每个 $i$ 有 $ (delta - mu_(i+1, i)^2) norm(b_i^*)^2 <= norm(b_(i+1)^*)^2 $，则称它以参数 $delta$ 为 Lovász 约化；把后一条件换成 $norm(b_i^*)^2 <= 2 norm(b_(i+1)^*)^2$，则称 Siegel 约化。参数 $delta >= 3/4$ 时，Lovász 约化蕴含 Siegel 约化。]

#theorem[约化基的存在性][设 $B$ 为列线性无关的整矩阵，$1/4 < delta <= 1$。则存在幺模矩阵 $U$，使 $B U$ 的列构成参数为 $delta$ 的 Lovász 约化基。令 $alpha(delta) = 4/(4 delta - 1)$，则对任何非零整系数组合 $v$ 有 $norm(b_0) <= alpha(delta)^((d-1)/2) norm(v)$；更一般地，各基向量与相应逐次极小之比也受同一底的幂控制。]

#proof[以前 $k$ 列的 Gram 行列式之积为位势，相邻两列互换使位势严格下降，故过程有限步终止；尺寸约化由不改变任何 Gram–Schmidt 向量的幺模列变换完成。]

在边界 $delta = 1/4$ 处不存在这样的逼近常数：矩阵 $mat(delim: "(", 2 C, C; 0, 1)$ 的一族例子表明，约化基首向量与最短格向量之比无界。与约化基相配的是最近向量与最短向量的枚举：把残差投影到前 $k$ 个 Gram–Schmidt 向量所张成空间的正交补上，其平方范数满足向下递推式，柱面剪枝后的候选集总是有限；沿每个陪集取最近整数的 Babai 最近平面舍入以及 Schnorr–Euchner 折线枚举给出相应的算法。Minkowski 约化基可由贪心逐步扩充得到，并满足 $norm(b_i) <= (3/2)^i lambda_i(Lambda)$；正交缺陷 $product_i norm(b_i)^2 / norm(b_i^*)^2$ 恒不小于 $1$。

#theorem[Minkowski 定理与 Hermite 常数][设 $Lambda subset.eq bb(R)^d$，$d > 0$，$B_d$ 为闭单位球。则 $lambda_0(Lambda, B_d)^d op("vol")(B_d) <= 2^d op("covol")(Lambda)$，特别地 $lambda_0(Lambda, B_d) <= sqrt(d) op("covol")(Lambda)^(1/d)$；并且 $op("covol")(Lambda) <= product_i lambda_i(Lambda, B_d) <= sqrt(d)^d op("covol")(Lambda)$。记 $gamma_d$ 为 $lambda_0^2/op("covol")^(2/d)$ 对所有格取上确界，则 $gamma_1 = 1$，$gamma_4 >= sqrt(2)$，且 $gamma_d <= 2/3 d$。]

#proof[体积论证给出第一个不等式，单位球所含立方体的体积给出 $sqrt(d)$ 形式；乘积下界是 Hadamard 不等式，上界是 Minkowski 第二定理。Hermite 常数的线性界由第二定理的精确形式经各向异性伸缩得到。]

若以 $ell_1$ 范数代替欧氏范数，相应的 Hermite 常数夹在 $1$ 与 $(n!)^(1/n)$ 之间，且不小于 $(n!)^(1/n)/2$（$n >= 2$），故其阶为 $n$；Rankin 的上界给出更精细的渐近常数。又若实矩阵 $A$ 的列线性无关，则集合 $lr(\{ x | A x in [-1/2, 1/2]^kappa \})$ 的体积不小于 $op("det")(A^top A)^(-1/2)$。Mahler 紧性定理断言：行列式有界且最短非零向量有统一下界的可逆矩阵列，经幺模右乘后可取收敛子列；格点对原点处的 Voronoi 胞腔构成基本域，其体积即余体积。

#theorem[转移原理][设 $K$ 为含原点于内部的对称凸体，$K^"pol"$ 为其极体，$n = dim E$。则 $1 <= lambda_i(Lambda, K) lambda_(n-1-i)(Lambda^*, K^"pol") <= (n!)^2$。欧氏情形有更精细的界：以单位球为凸体时，$1 <= lambda_j(Lambda) lambda_(m-1-j)(Lambda^*) <= m$。]

#proof[下界由极体的规范函数所满足的 Cauchy–Schwarz 型不等式与 Auerbach 双正交基得到，上界归结为体积乘积的夹逼 $4^n/(n!)^2 <= op("vol")(K) op("vol")(K^"pol") <= 4^n$；欧氏情形的上界则借助格的高斯和与 Poisson 求和。]

非齐次问题有 Cassels 的转移定理：若非奇异方阵 $M$ 满足齐次容许性，即对每个非零整向量 $u$ 有 $max_i abs((M u)_i) >= 1$，则对任意目标 $c$ 存在整向量 $u$ 使 $max_i abs((M u)_i - c_i) < (abs(op("det") M) + 1)/2$。伪复合平行六面体给出另一形式的转移：对偶格在坐标半长为 $eta_i^(-1) product_j eta_j$ 的盒中含非零点时，原格在坐标盒 $lr(\{ z | abs(z_i) <= eta_i \})$ 中含非零短向量。

#theorem[高斯 theta 级数的互反律][设 $B$ 为正定实对称矩阵。对任意平移 $y$，theta 级数 $theta(pi B, y) = sum_(x in bb(Z)^n) op("exp")(-chevron.l x - y, B (x - y) chevron.r)$ 等于 $op("det")(B)^(-1/2)$ 乘以对偶矩阵 $B^(-1)$ 的 theta 级数在相应平移处的值。对格的高斯和 $theta_Lambda(tau, v) = sum_(u in Lambda) op("exp")(-tau norm(u - v)^2)$，有 $theta_Lambda(tau, v) <= theta_Lambda(tau, 0) <= op("exp")(tau op("dist")(v, Lambda)^2) theta_Lambda(tau, v)$。]

#proof[用 Schur 补配方并逐维作一维高斯函数的 Poisson 求和；第二个不等式是在每个格点与最近格点之间逐项比较。]

#theorem[多点 Blichfeldt 原理与 Van der Corput 定理][设 $L$ 为 $bb(R)^d$ 中的可数加法子群，$F$ 为其加法基本域，$mu$ 为 Haar 测度。若 $mu(F) k 2^d < mu(s)$，其中 $s$ 为凸的对称集，则 $s$ 含 $L$ 中 $2k+1$ 个点。]

#proof[沿轨道对示性函数求和并在基本域上积分，得到重数的精确恒等式；由此得到 $k+1$ 个平移的公共交非空，再取两两之差并作无对径点的差集分解。]

平面开矩形 $(-1,1) times (-k,k)$ 的体积恰为 $4k$，却只含有限多个整点，说明严格不等式与紧性条件不可省。计数方面：秩 $2$ 的整平面格 $bb(Z)^3 inter lr(\{ (x,y,z) | a x + b y + c z = 0 \})$ 的余体积为 $sqrt(a^2+b^2+c^2)/op("gcd")(a,b,c)$，其格点多边形的面积满足 Pick 定理；边界属于显式 Lipschitz 类的有界集，其格点数与体积之差由图的个数、Lipschitz 常数与最短向量长度显式控制；坐标逐个周期的子集在正象限单形 $lr(\{ z >= 0 | sum_i z_i <= x \})$ 中的格点数密度趋于周期内的比例，而该单形的体积为 $x^d/d!$；三变元齐次线性方程在长方体内的本原解个数亦有显式上界。

== 格点计数与 Hermite–Rankin 不变量

设 $E$ 为 $D$ 维实赋范空间，$L subset E$ 为满离散格，$mu$ 为 $E$ 上的加性 Haar 测度。记 $R P = lr(\{ R x | x in P \})$，并以 $N_L(R, P)$ 表示 $L inter R P$ 的基数；离散性保证有界集与 $L$ 的交是有限集。计数问题的标准假设是：$P$ 有界且 $mu(partial P) = 0$。

标准格 $bb(Z)^d$ 的情形来自半开立方体：把每个格点 $u$ 换成以 $u / R$ 为顶点、边长 $1 / R$ 的半开立方体，这些立方体两两不交，其并的体积恰为格点数除以 $R^d$。这是把离散计数换成体积计算的常用手段。连续线性等价保持边界的零测性，也保持满离散格的结构，故结论可搬到任意满离散格。

#theorem[][若 $P subset E$ 有界且 $mu(partial P) = 0$，则
$ lim_(R -> infinity) N_L(R, P) / R^D = mu(P) / op("covol")(L, mu) . $]

#proof[用上述半开立方体覆盖 $R P$ 并精确计算其并的体积；落在 $R P$ 之外的立方体都靠近边界，其总体积由 $mu(partial P) = 0$ 控制。]

#definition[本原格点][格 $L$ 的非零向量 $v$ 称为本原的，若它不是 $L$ 中任何向量的非平凡正整数倍；本原向量全体记为 $L_"prim"$。相对于有限 $bb(Z)$-基，这等价于其坐标的最大公因数为 $1$。]

自由模中的每个非零向量唯一地分解为 $v = k w$，其中 $k >= 1$ 而 $w in L_"prim"$，这使本原格点的计数可以按倍数分层。离散格的非零向量长度有正的最小值，因而下面的反演和式只有有限项非零，这一有限性是从有限和过渡到无穷级数的关键。以 $N_L^"prim"(R, P)$ 记 $L_"prim" inter R P$ 的基数。

#theorem[][设 $D >= 2$。若 $P subset E$ 有界且 $mu(partial P) = 0$，则
$ lim_(R -> infinity) N_L^"prim"(R, P) / R^D = mu(P) / (zeta(D) op("covol")(L, mu)) . $]

#proof[由径向分解按倍数 $k$ 分拆计数，再作 Möbius 反演，得 $N_L^"prim"(R, P) = sum_(k >= 1) mu(k) N_L(R / k, P)$；代入格点计数，并用 $D >= 2$ 时绝对收敛的恒等式 $sum_(k >= 1) mu(k) / k^D = 1 / zeta(D)$ 即得。]

对标准格 $bb(Z)^2$ 与左闭右开的单位正方形，密度为 $6 / pi^2$；四维时为 $90 / pi^4$。零测边界的假设不可去：有理切片单位正方形的测度为零，其归一化本原计数仍趋于 $6 / pi^2$。维数假设同样不可去：一维时本原向量只有 $1$ 与 $-1$，零维时去掉零向量的归一化计数为 $0$。

以下设 $E$ 为实内积空间。对离散加法子群 $L$，商空间 $E / L$ 上的度量由 $op("dist")([a], [b]) = op("inf")_(g in L) norm(a - b - g)$ 给出，在完备赋范空间中该下确界可以取到。Gram 行列式等于 Gram–Schmidt 正交化向量长度平方之积，故 $L$ 的余体积等于任一 $bb(Z)$-基的 Gram–Schmidt 向量长度之积。以 $op("vol")(x_1, dots, x_r)$ 记 $r$ 个向量张成的欧氏体积。

#definition[Hermite 与 Rankin 不变量][设 $0 <= r <= D$。令 $x_1, dots, x_r$ 遍历 $L$ 中线性无关的向量组，定义
$ gamma_(D, r)(L) = op("inf")_x ( op("vol")(x_1, dots, x_r) / op("covol")(L)^(r / D) )^2 . $]

$r = 0$ 与 $r = D$ 时该不变量等于 $1$；$r = 1$ 时即 Hermite 不变量 $gamma_D(L) = op("inf")_(x in L without lr(\{ 0 \})) norm(x)^2 / op("covol")(L)^(2 / D)$。这些下确界都在 $L$ 的某个 $bb(Z)$-基的相应前缀上取到，故不变量严格为正；沿线性等距的拉回保持它们不变。

#theorem[][对 $D$ 维满离散格 $L$ 有 $gamma_(D, 1)(L) <= 1 + D / 4$。若以 $gamma_(D, r)$ 记 $D$ 维满离散格上 $gamma_(D, r)(L)$ 的上确界，则 $gamma_(D, 1) = gamma_D$，且 $gamma_D <= 1 + D / 4$、$gamma_(D, r) > 0$。]

#proof[Minkowski 凸体定理断言，对称凸体体积超过 $2^D op("covol")(L)$ 时含有非零格点；取适当半径的球即得线性上界。不变量在非零格点上取到，故为正。]

#theorem[Rankin 对偶][设 $L^*$ 为 $L$ 的对偶格。对 $0 <= r <= D$，
$ gamma_(D, D - r)(L^*) = gamma_(D, r)(L), quad gamma_(D, D - r) = gamma_(D, r) . $]

#proof[对一组 $bb(R)$-基及其内积对偶基，子格体积满足块行列式对偶恒等式；将 $L$ 的 $r$ 个线性无关格点与 $L^*$ 的 $D - r$ 个线性无关格点配对并取下确界即得。]

此外有统一的 Minkowski 上界 $gamma_(D, r)(L) <= D^r$，以及 $gamma_(D, D - 1)(L) <= gamma_D$。还存在这样的 $bb(Z)$-基：其前若干个向量使相应维数的子格体积最小，而末位 Gram–Schmidt 向量的长度由下一维的 Hermite 常数给出下界。

== 整体 Brauer 可容许性与局部–整体判别

#definition[亚循环群与 Brauer 可容许性][
群 $G$ 称为#emph[亚循环群]，若它有正规循环子群 $N$ 使商群 $G/N$ 仍为循环群；等价地，$G$ 是循环群对循环群的扩张。若对每个素数 $p$，$G$ 的每个 Sylow $p$-子群都是亚循环群，则称 $G$ 具有#emph[亚循环 Sylow 子群]。设 $L/K$ 为域扩张。若 $L/K$ 是有限 Galois 扩张，且 $L$ 可作为 $K$-代数嵌入某个有限维中心除环，则称 $L/K$ 是#emph[Brauer 可容许的]。群 $G$ 称为#emph[$K$-可容许的]，若存在 Brauer 可容许的 Galois 扩张 $L/K$ 使 $"Gal"(L/K) tilde.eq G$。
]

亚循环性对子群、商群与群同构封闭，阶互素的两个亚循环群的直积仍为亚循环群。

#lemma[指数为素数的亚循环群][
亚循环群是亚交换群：其换位子群为循环群，故二阶导群平凡。若 $p$ 为素数，亚循环群 $G$ 满足对所有 $g in G$ 都有 $g^p = 1$，则 $G$ 有限且其阶整除 $p^2$。反之，秩为三的初等交换 $p$-群 $(bb(Z)/p bb(Z))^3$ 不是亚循环群，因而也不具有亚循环 Sylow 子群。
]

#proof[
商群 $G/N$ 交换，故换位子群落在循环群 $N$ 中。在指数为 $p$ 的情形，$N$ 与 $G/N$ 的阶都至多为 $p$，于是 $G$ 的阶至多为 $p^2$。秩三初等交换群中任一正规循环子群所给的商群都不是循环群。
]

#theorem[局部可容许性][
设 $K$ 为非阿基米德局部域，其剩余特征为 $p$。则扩张 $L/K$ 是 Brauer 可容许的当且仅当它是有限维 Galois 扩张；相应地，群 $G$ 是 $K$-可容许的当且仅当它是某个有限 Galois 扩张的 Galois 群。局部可容许群皆可解，并且对任意素数 $ell != p$，其 Sylow $ell$-子群都是亚循环群。
]

#proof[
有限扩张的分歧滤链中，正深度下分歧群是 $p$-群，而驯分歧商是循环的未分歧商对循环的驯惯性商的扩张，故为亚循环群。与 $p$ 互素的素数 $ell$ 的子群与野惯性群交为平凡，因而嵌入驯分歧商。局部域上的中心单代数由 Hasse 不变量分类，由此得到可容许性的刻画。
]

#theorem[周期与指数][
设 $K$ 为域，$x$ 为 Brauer 群 $"Br"(K)$ 的元素，记其周期为 $op("per")(x)$，Schur 指数为 $op("ind")(x)$。则 $op("per")(x)$ 整除 $op("ind")(x)$，且对每个素数 $q$ 有 $q divides op("ind")(x)$ 当且仅当 $q divides op("per")(x)$；若 $op("ind")(x)$ 与 $op("ind")(y)$ 互素，则 $op("ind")(x y) = op("ind")(x) op("ind")(y)$。当 $K$ 为非阿基米德局部域或数域时，更有 $op("per")(x) = op("ind")(x)$。
]

#proof[
标量扩张与上同调意义下的 Brauer 比较同构相容，故若有限可分扩张 $L/K$ 分裂 $x$，则 $x^[L : K] = 1$；周期与指数的整除关系及素因子刻画由此推出。局部情形由 Hasse 不变量给出：局部 Brauer 群同构于 $bb(Q)/bb(Z)$，且基变换把不变量乘以局部次数。整体情形是 Albert–Brauer–Hasse–Noether 定理：整体类由其全部局部不变量决定，且和为零的局部不变量族皆可实现。
]

#theorem[Schacher 的双位置判别][
设 $L/K$ 为数域的有限 Galois 扩张，次数为 $n$，并记 $G = "Gal"(L/K)$。则 $L/K$ 是 Brauer 可容许的，当且仅当对 $n$ 的每个素因子 $p$，存在两个不同的有限位置 $v_1 != v_2$，使得这两个位置上的分解群都含有 $G$ 的 Sylow $p$-子群。
]

#proof[
必要性来自可容许性对中间域的继承以及局部–整体分裂判别：若 $L$ 嵌入中心除环 $D$，则 $D$ 的指数为 $n$ 的类必须在至少两个位置上有达到的局部次数。充分性则在这样两个位置上取相反的局部不变量，构造出指数为 $n$ 的整体 Brauer 类，再由相应的交叉积得到除环。
]

由 Chebotarev 定理，循环扩张在无穷多个有限位置上有完全局部次数，故数域上的每个有限循环 Galois 扩张都是 Brauer 可容许的，每个有限循环群也都是可容许群。进一步地，可容许性对商群封闭；若 $G$ 是数域 $K$ 上的可容许群而 $H$ 为其子群，则存在次数为 $[G : H]$ 的数域扩张 $L/K$，使 $H$ 在 $L$ 上可容许。

#theorem[Sonn 定理][
有限可解群 $G$ 是 $bb(Q)$-可容许的，当且仅当它的每个 Sylow 子群都是亚循环群。
]

#proof[
必要性是 Schacher 的 Sylow 亚循环性定理在 $bb(Q)$ 上的形式。充分性对群的阶作归纳：有限亚循环 $p$-群是分裂亚循环群的同态像，而在 $bb(Q)$ 的可分闭包中可以实现任意次数的未分歧全实循环 $p$-幂扩张；借助局部驯特征与 Chebotarev 素数构造等变的 idele 类同态，用 $S$-单位与二阶上同调上的两次鸽巢原理使其基本类前推为零，最后由 Shafarevich 分裂定理实现为有限 Galois 扩张。
]

作为例子，$bb(C)/bb(R)$ 是 Brauer 可容许的，它实现为实四元数除环的极大子域，因此 $bb(R)$-可容许群恰为阶整除 $2$ 的有限群；$bb(F)_4/bb(F)_2$ 则不可容许。四元群在 $bb(Q)$ 上可容许，而秩三初等交换 $2$-群不可容许；无限循环群对任何域都不可容许。

== 广义调和数与 Euler 和

#definition[广义调和数与奇调和数][设 $p in bb(N)$，$s in bb(R)$。称
  $ H_(p,s) = sum_(k=1)^p k^(-s) $
为广义调和数，称
$ h_(p,s) = sum_(k=1)^p (2k - 1)^(-s) $
为奇广义调和数。当 $s = 1$ 时前者即经典调和数 $H_p$；当 $s = -q$（$q in bb(N)$）时它给出幂和，例如 $H_(p,-1) = p(p+1)/2$。另记斜调和数 $tilde(H)_p = sum_(k=1)^p (-1)^(k-1)/k$。]

有限和的分解是后面所有恒等式的来源。对有限指标集上的任意族 $v_i$，
$ (sum_i v_i)^2 = sum_i v_i^2 + sum_i sum_(j != i) v_i v_j = sum_i v_i^2 + 2 sum_(j < i) v_i v_j $，
三次幂的类似分解则含对角立方项、两倍交叉项与互异三元组项。取 $v_k = k^(-s)$ 即得
$ H_(p,s)^2 = H_(p,2s) + 2 sum_(1 <= j < k <= p) (k j)^(-s) $，
而奇偶拆分给出 $H_(2p,s) = h_(p,s) + 2^(-s) H_(p,s)$。又有 $tilde(H)_(2n) = H_(2n) - H_n$ 且 $tilde(H)_n -> log 2$。

#lemma[对数比较][对任意 $x > 0$ 有 $1/(x+1) < log(x+1) - log x$。于是对 $2 <= A <= B$，
  $ log((B+1)/A) < sum_(n=A)^B 1/n < log(B/(A-1)) $。
特别地 $H_N <= 1 + log N$，且 $N >= 2$ 时严格不等号成立。]

#proof[将 $1/x$ 在相邻整数区间上的积分与端点值比较并逐项相加，区间和便望远镜相消；平移中点界与纯有理界等变体由同一比较得到。]

#theorem[调和数的 Euler–Maclaurin 展开][设 $c_0 = gamma$，$c_1 = 1/2$，$c_r = -B_r / r$（$r >= 2$），其中 $gamma$ 为 Euler–Mascheroni 常数，$B_r$ 为 Bernoulli 数。则对任意 $m >= 1$ 与 $N >= 1$ 有精确余项恒等式
  $ H_N - log N - sum_(r=0)^m c_r N^(-r) = integral_N^infinity tilde(B)_m(x) / x^(m+1) dif x $，
其中 $tilde(B)_m$ 为周期 Bernoulli 核。特别地
$ abs(H_N - log N - gamma - 1/(2N)) <= 1/(6 N^2) $；
对每个 $M$ 有 $H_N - log N - sum_(r=0)^M c_r N^(-r) = O(N^(-(M+1)))$，而由于 $c_(2q+1) = 0$，偶数阶截断的误差改善为 $O(N^(-(2q+2)))$。]

#proof[对 $1/x$ 反复使用带周期 Bernoulli 核的 Euler–Maclaurin 求和公式，余项恰为所给积分；再由 $tilde(B)_m(x)/x^(m+1)$ 在 $(N, infinity)$ 上的可积性及其积分估计得到显式界。二阶倒数和 $sum_(k=1)^N k^(-2)$ 的同型恒等式与界由同一论证给出。]

#corollary[广义 Euler–Mascheroni 常数][对 $alpha > 0$，偏差序列 $E_alpha(n) = H_(n,alpha) - integral_1^n x^(-alpha) dif x$ 单调不增并收敛，记其极限为 $gamma_alpha$；且 $E_alpha(n) - gamma_alpha <= n^(-alpha)$。有 $gamma_1 = gamma$，而当 $alpha > 1$ 时 $gamma_alpha = zeta(alpha) - 1/(alpha - 1)$。]

有限和分解的收敛性论证常借助双变量的 Hurwitz–Euler 双重级数
$W_(x,y)(a,b) = sum_(j,r >= 0) 1/(x_j^a (x_j + y_r)^b)$。在非负项的情形，行可和蕴含外层可和且求和次序可交换，Cauchy 平移重排则把严格三角部分改写为对角部分；取 $x_j = j+1$、$y_r = r+1$ 时有 $W(a,b) = S_(a,b) - zeta(a+b)$，这正是 Euler 和与 zeta 值之间的桥梁。奇 zeta 尾 $R_s(N) = sum_(k=N)^infinity (2k+1)^(-s)$ 则由望远镜比较给出两侧有理界 $1/(2(s-1)(2N+1)^(s-1)) <= R_s(N) <= 1/(2(s-1)(2N-1)^(s-1))$，高阶中点界为其精细化。

同一比较方法也适用于对数加权：$u_N = sum_(b=1)^N (log b)/b - (log N)^2/2$ 在 $N >= 3$ 时严格递减，其极限即第一 Stieltjes 常数，且偏差不超过 $(log N)/N$。将 $H_p$ 解析延拓为 $H_x = psi(x+1) + gamma$ 后，可得 Gauss 部分分式级数与半整数取值 $H_(n-1/2) = 2 h_(n,1) - 2 log 2$。

#theorem[线性 Euler 和][设 $S_(n,m) = sum_(k=0)^infinity H_(k+1,n)/(k+1)^m$。该级数收敛当且仅当 $n >= 1$ 且 $m >= 2$，此时它等于多重 zeta 值 $zeta^*(m,n)$；当 $n, m >= 2$ 时有反射公式
  $ S_(n,m) + S_(m,n) = zeta(n) zeta(m) + zeta(n+m) $。
Euler 公式给出 $S_(1,2q) = (q+1) zeta(2q+1) - sum_(k=1)^(q-1) zeta(2k) zeta(2q+1-2k)$；更一般地，只要 $p + q$ 为奇数，$S_(p,q)$ 就是 $zeta(p+q)$ 与偶数权 zeta 值之积的有理线性组合。]

#proof[收敛性由 $H_(k,n) = O(log k)$（$n=1$）或 $H_(k,n) = O(1)$（$n >= 2$）与 $p$ 级数的比较得到；反射公式是双重求和的乘积分解在无穷级数上的极限。Euler 公式与奇数权情形则由双重级数的部分分式展开及奇偶过滤导出，例如 $S_(1,2) = 2 zeta(3)$、$S_(2,2) = 7/4 zeta(4)$。]

二次型 $Q_(p,q) = sum_(k=0)^infinity H_(k+1,p)^2/(k+1)^q$ 的收敛阈值同为 $p >= 1$、$q >= 2$，Au-Yeung 的求值为 $Q_(1,2) = 17/4 zeta(4)$；奇调和二次和则有 $Q^("odd")_(1,4) = 315/32 zeta(6) - 49/8 zeta(3)^2$。二层奇调和和 $T^1_(1,2m)$、$O_(1,2m)$、$M_(1,2m)$ 有含 $lambda(s) = (1 - 2^(-s)) zeta(s)$ 与 $log 2$ 的闭式，交错和满足 $A_(p,q) = (1 - 2^(-(p+q-1))) S_(p,q) - 2^(-(q-1)) T^1_(p,q)$。

#remark[zeta 子代数][记 $cal(Z) = bb(Q)[zeta(2), zeta(3), dots]$。所有奇数权线性 Euler 和及 $Q^("odd")_(1,2m)$ 属于 $cal(Z)$，而 $O_(1,2m)$ 与 $M_(1,2m)$ 属于 $bb(Q)[log 2, zeta(2), zeta(3), dots]$。由于 $cal(Z)$ 可数，它是 $bb(R)$ 的真子代数。]

在函数一侧，经典调和数有 Euler 积分表示 $H_n = integral_0^1 (1 - x^n)/(1-x) dif x$。以负分数幂节点 $-k^(1/m)$ 的标准 Weierstrass 初等因子作乘积，可得整函数 $tilde(f)_m$，其零点恰为 $lr(\{ -k^(1/m) | k >= 1 \})$；以 $-1$ 的 $m_1$ 次复根代入，即得有理指数 Dirichlet 乘积按根分解的表达式。

平行的 $q$-模拟同样成立：$cal(H)_n(q) = sum_(k=1)^n 1/[k]_q$ 在 $q = 1$ 时回到 $H_n$，并满足 $cal(H)_n(q) - q cal(H)_n(q^(-1)) = n(1-q)$；带参数的和 $cal(H)_(n,q)(x) = sum_(i=1)^n q^i/(1 - x q^i)$、几何插值节点上的倒数和与移位 $q$-Pochhammer 恒等式都是上述分解的 $q$-形变，其乘积多项式的对数导数则给出相应的部分分式展开。

== L 函数的竖直增长与代数数的高度

设 $f$ 是定义在复平面某区域上的复值函数。它沿竖直线 $"Re" s = sigma$ 在无穷远处的增长速度，是控制解析函数及其导数的核心量。

#definition[林德勒夫增长指数][设 $f : bb(C) -> bb(C)$，$sigma in bb(R)$。若存在常数 $C > 0$ 与 $T_0 >= 1$，使当 $|t| >= T_0$ 时有 $norm(f(sigma + t i)) <= C |t|^k$，则称 $f$ 沿竖直线 $"Re" s = sigma$ 有至多 $k$ 阶的增长。定义
$ mu_f (sigma) = inf lr(\{ k >= 0 | f "沿该竖直线有至多" k "阶的增长" \}) . $]

半带上的 Phragmén–Lindelöf 原理是研究这一指数的主要工具：全纯函数在半带两条竖直边界上的增长阶可以线性插值到整个半带，下半带的情形由 Schwarz 反射得到。

#theorem[林德勒夫凸性定理][设 $f$ 在半平面 $lr(\{ z | a < "Re" z \})$ 内全纯，并且在每个紧竖直带上具有多项式增长。则 $mu_f$ 在 $(a, infinity)$ 上是凸函数且连续；对任意紧带 $[sigma_1, sigma_2] subset (a, infinity)$ 与 $epsilon > 0$，存在常数 $C$、$T_0$，使当 $sigma in [sigma_1, sigma_2]$ 且 $|t| >= T_0$ 时有
$ norm(f(sigma + t i)) <= C |t|^(mu_f(sigma) + epsilon) . $]
#proof[乘以适当的消去多项式去掉极点，在上下半带上分别应用 Phragmén–Lindelöf 原理，得到边界增长阶的线性插值；对插值不等式取下确界即得凸性，一致界由紧带上的紧性推出。]

柯西估计表明各阶导数不增加增长指数，即对每个 $k >= 0$ 有 $mu_(f^((k)))(sigma) <= mu_f(sigma)$。常值函数的指数恒为 $0$，单项式 $s^n$ 的指数恰为 $n$，而 $(s - 1)^(-1)$ 的指数为 $0$。

#theorem[Hecke L 函数的凸性界][设 $K$ 为数域，$chi$ 为酉 Hecke 特征（包括无限阶的 Grössencharakter）。则 $L(s, chi)$ 亚纯延拓到整个复平面，其林德勒夫指数 $mu_L$ 在 $bb(R)$ 上凸且连续；当 $sigma >= 1$ 时 $mu_L(sigma) = 0$，当 $sigma <= 0$ 时 $mu_L(sigma) <= [K : bb(Q)] (1/2 - sigma)$，而当 $0 <= sigma <= 1$ 时
$ mu_L(sigma) <= [K : bb(Q)] frac(1 - sigma, 2) . $
特别地，对任意 $epsilon > 0$ 存在常数 $C$ 与 $T_0$，使当 $0 <= sigma <= 1$、$|t| >= T_0$ 时有
$ norm(L(sigma + t i, chi)) <= C |t|^( [K : bb(Q)] frac(1 - sigma, 2) + epsilon ) . $]
#proof[右半平面的界来自 Dirichlet 级数的绝对收敛，左半平面的界由函数方程及 gamma 因子的 Stirling 型估计给出，再用 Phragmén–Lindelöf 原理在临界带内插值。]

同一论证适用于各阶导数，指数不变；射线类 L 函数、Dedekind zeta 函数与 Dirichlet L 函数都是其特例，临界线上得到 $1/4$ 次幂加 $epsilon$ 的界。与零自由区域有关的工具包括同心圆盘上的 Borel–Carathéodory 导数估计、由零自由上界推出的对数导数界，以及由此得到的 $1$ 线上模的多项式下界。

在算术一侧，函数域上的高度最为简单。设 $F / k$ 是单变量代数函数域，$P$ 为 $F$ 的一个位。规范绝对值 $abs(x)_P = exp(-deg(P) "ord"_P (x))$ 满足超度量三角不等式，非零常数在每个位处的取值均为 $1$，且对非零元只有有限多个位取值不为 $1$。乘积公式 $product_(P) abs(x)_P = 1$ 成立，由此得到 Weil 高度：非零元 $z$ 满足 $h(z) = deg((z)_infinity)$，超越元 $x$ 满足 $h(x) = [F : k(x)]$。函数域的 Kronecker 定理断言 $h(x) = 0$ 当且仅当 $x$ 在 $k$ 上代数；Northcott 性质成立当且仅当常数域 $k$ 有限。

数域情形的基本问题是 Lehmer 猜想：存在绝对常数 $C > 0$，使每个非零且不是单位根的代数数 $alpha$ 都满足 $C / deg(alpha) < h(alpha)$。已知的最有效的无条件结果如下。

#theorem[Voutier 的有效下界][设 $x$ 是特征零域中的代数数，次数 $d = [bb(Q)(x) : bb(Q)] >= 2$，且 $x$ 不是单位根。记 $M(x)$ 为其 Mahler 测度，则
$ log M(x) > frac(1, 4) lr(( frac(log log d, log d) )^3) , quad h(x) > frac(1, 4 d) lr(( frac(log log d, log d) )^3) . $]
#proof[首项系数至少为 $2$ 的情形与二次情形分别由首项系数和 Kronecker 定理处理，$d >= 3$ 的情形是 Voutier 对 Dobrowolski 界的精化。]

单位根的假设不可省略：五次本原单位根的 Mahler 测度为 $1$，却不满足上述下界。多项式的 Mahler 测度还控制根的分离程度：$n$ 次可分复多项式满足 $sqrt(3) norm("disc"(f)) / (n^((n+2)/2) M(f)^(n-1)) < "sep"(f) <= n^(1/(n-1)) M(f)^(2/n)$。此外，Lenstra 的间隙定理给出系数代数、指数差足够大的 Laurent 多项式在非单位根代数数处不为零的判别法；对满足系数同余条件的整系数多项式，也有无条件的 Mahler 测度下界。

#theorem[Silverman 的相对判别式不等式][设 $E / F$ 是数域的有限扩张，$alpha in E$ 满足 $F(alpha) = E$。则相对判别式理想满足
$ N(frak(d)_(E/F)) <= [E : F]^([E : bb(Q)]) H(alpha)^(2([E:F]-1)) , $
从而 $log N(frak(d)_(E/F)) / [E : bb(Q)] <= 2([E : F] - 1) h(alpha) + log [E : F]$。]
#proof[把 $alpha$ 的共轭根之差的乘积与理想范数比较，再用差积的 Hadamard 型估计控制各项。]

这一不等式反过来给出生成元高度的下界。例如取 $F = bb(Q)$，即得 $abs(Delta_E) <= (2 H(alpha)^2)^([E:bb(Q)]([E:bb(Q)]-1))$。

最后考虑高度的有限性。称代数扩张 $L / bb(Q)$ 具有 Northcott 性质，如果每个有界高度子集都是有限集；该性质对子集遗传，并在有限扩张下保持。

#proposition[Bombieri–Zannier 局部判别法][设 $L / bb(Q)$ 是伽罗瓦扩张，$S(L)$ 为使 $L$ 可嵌入 $bb(Q)_p$ 的某个有限扩张的素数 $p$ 的集合，$e_p$、$f_p$ 分别为局部闭包 $bb(Q)_p (iota(L))$ 相对于 $bb(Q)_p$ 的分歧指数与惯性次数。若级数 $sum_(p in S(L)) log p / (e_p (p^(f_p) + 1))$ 发散，则 $L$ 具有 Northcott 性质。]
#proof[若高度有界的元素有无穷多个，则有限素数集上的高度贡献有统一上界，迫使上述级数的部分和一致有界。]

该判别法在 $bb(Q)$ 上给出通常的 Northcott 定理，而代数闭包不具有这一性质。更一般地，若 $L$ 具有 Northcott 性质而 $F / L$ 代数，则对每个 $d$ 集合 $lr(\{ alpha in F | [L(alpha) : L] <= d \})$ 仍具有 Northcott 性质。

== Hilbert 符号与整体 idelic zeta 函数

设 $K$ 为域。对 $a, b in K^times$，范数方程 $b = x^2 - a y^2$ 的可解性只依赖于 $a, b$ 所在的平方类。记 $N(a) = lr(\{ x^2 - a y^2 | x, y in K \})$，称为 $a$ 的二次范数子群。

#definition[Hilbert 符号][对 $a, b in K^times$，当 $b in N(a)$ 时令 $(a, b)_K = 1$，否则令 $(a, b)_K = -1$。若 $2 != 0$，则 $(a, b)_K = 1$ 当且仅当三元二次型 $a X^2 + b Y^2 = Z^2$ 在 $K$ 上有非零解。]

Hilbert 符号沿域同态 $f : K -> L$ 具有函子性：$(a, b)_K = 1$ 蕴含 $(f(a), f(b))_L = 1$，故 $L$ 上的非平凡符号值下降为 $K$ 上的障碍。若 $L slash K$ 为奇次有限扩张且 $2$ 在 $K$ 中可逆，则符号在扩张下保持不变；偶次情形不成立，如 $(-1, -1)_bb(R) = -1$ 而 $(-1, -1)_bb(C) = 1$。又 $(-1, -1)_K = 1$ 当且仅当 $-1$ 是两个平方之和，因此在半实域上该符号恒为 $-1$；在有序域上，两个严格负的单位的符号值亦为 $-1$。在特征 $2$ 的域上，$a$ 为平方时 $(a, b)_K = 1$ 当且仅当 $b$ 为平方；平方映射为满射、符号恒平凡、符号对称以及 $(1, b)_K = 1$ 恒成立，这几条互相等价，但在 $bb(F)_2(t)$ 上符号并不对称。有限域上符号恒为 $1$。

#theorem[Kaplansky 根与 Hilbert 域][设 $2$ 在 $K$ 中可逆。Kaplansky 根 $cal(R)(K) = inter.big_(b in K^times) N(b)$ 满足：$a in cal(R)(K)$ 当且仅当 $(a, b)_K = 1$ 对一切 $b in K^times$ 成立。称 $K$ 为 Hilbert 域，若每个非平方 $a$ 满足 $lr([K^times : N(a)]) = 2$；此时符号在两个变元上均乘法，且平方类群上的配对 $K^times slash (K^times)^2 times K^times slash (K^times)^2 -> bb(Z) slash 2 bb(Z)$ 非退化，反之非退化性也刻画 Hilbert 域。]

实闭域上的情形完全显式：$a$ 为非平方当且仅当 $-a$ 为平方，故 $(a, b)_K = -1$ 当且仅当 $a, b$ 均为非平方；若域带序，这又等价于 $a < 0$ 且 $b < 0$。有理数域既非 Hilbert 域，其符号也不满足双乘法。

#theorem[局部符号与二次幂剩余符号][设 $K$ 为数域，$v$ 为奇有限位。若 $v(a) = 1$ 而 $v(b)$ 为奇数，则 $(a, b)_v = (a / v)_2$，右端为 $a$ 模 $v$ 的二次幂剩余符号；一般地 $(a, b)_v = (a / v)_2^(v(b))$。若 $2$ 在 $K slash bb(Q)$ 中惰性，则在相应的二进位处符号对局部单位模 $4$ 不变、对一般元素模 $8$ 不变，并在 $K$ 的自同构下不变；若 $[K : bb(Q)]$ 为奇数，则该处 $(-1, -1)_v = -1$。]

对互素且均与 $2$ 互素的整数 $a, b$，所有奇有限位上的局部符号之积等于 $(a / (b))_2 (b / (a))_2$。其余局部变体（局部单位模 $4$ 的平凡性、整数版本等）不再赘述。

设 $K$ 为数域，$bb(A)_K^times$ 为 idele 群，$C_K$ 为 idele 类群，$abs(x)_K$ 为 idelic 范数。范数落在闭区间 $[a, b]$ 内的 idele 类在 $a > 0$ 时构成紧集，这来自分裂 $C_K tilde.eq C_K^1 times bb(R)_(>0)^times$。给定连续范数截面 $tau$，$C_K^1$ 的特征 $omega$ 给出拟特征流形 $Omega(C_K)$ 的一个连通分支，分支上的拟特征由 $s in bb(C)$ 唯一参数化。整体 adelic Schwartz–Bruhat 空间 $cal(S)(bb(A)_K)$ 的元素在阿基米德部分是混合空间上的 Schwartz 函数，在有限部分是局部常值且有紧支集；其自对偶 Fourier 变换由有限 adelic 加法特征 $psi_"fin"$ 与阿基米德部分的自对偶变换给出，满足 $hat(hat(f))(x) = f(-x)$。

#theorem[整体 adelic 泊松求和与 theta 反演][对任意 $f in cal(S)(bb(A)_K)$ 与 $g in bb(A)_K^times$，级数 $sum_(q in K) f(g q)$ 绝对收敛，且
$ sum_(q in K) f(g q) = abs(g)_K^(-1) sum_(r in K) hat(f)(g^(-1) r) . $
记 $Phi_K(f)(g) = sum_(q in K^times) f(g q)$，则 $Phi_K(f)(g) + f(0) = abs(g)_K^(-1) lr(( Phi_K(hat(f))(g^(-1)) + hat(f)(0) ))$，且该等式下降到 $C_K$ 上。]

#theorem[theta 函数的衰减][函数 $Phi_K(f)$ 在 $C_K$ 上连续。对每个 $N in bb(N)$ 存在 $C >= 0$，使 $norm(Phi_K(f)(x)) <= C abs(x)_K^(-N)$ 对所有 $abs(x)_K >= 1$ 成立；而在 $abs(x)_K <= 1$ 时有 $norm(Phi_K(f)(x)) <= C abs(x)_K^(-1)$，若 $f(0) = hat(f)(0) = 0$，则后者改进为任意次幂的快速衰减。]

在 $C_K^1$ 上取概率 Haar 测度，在 $bb(R)_(>0)^times$ 上取 $dif t slash t$，二者经截面 $tau$ 给出 $C_K$ 上的乘积测度，且与截面的选取无关。对特征 $omega$ 定义等型 theta 函数 $Phi_(K, omega)(f)(x) = integral_(C_K^1) Phi_K(f)(u x) omega(u) dif mu_1(u)$；当 $omega != 1$ 时它满足齐次函数方程 $Phi_(K, omega)(f)(x) = abs(x)_K^(-1) Phi_(K, omega^(-1))(hat(f))(x^(-1))$，并在 $0$ 附近快速衰减。对拟特征 $c$，整体 idelic zeta 积分 $L(f, c) = integral_(C_K) Phi_K(f)(x) c(x) dif mu(x)$ 在 $Omega(C_K)_(>1)$ 上绝对收敛，并可亚纯延拓到全平面，满足函数方程 $L(f, c) = L(hat(f), hat(c))$，其中 $hat(c)(x) = abs(x)_K c(x)^(-1)$；截断在紧壳层上的积分则全纯。

取标准 Gaussian 与整 adelic 特征函数张成的测试函数，上述构造给出数域的 Dedekind zeta 函数。清除极点的函数 $s(s-1) zeta_K(s)$ 是整函数，在 $s = 1$ 处给出留数；借助 Gamma 因子的 Stirling 估计与 Phragmén–Lindelöf 原理，它以及完备 zeta 函数在每条闭竖直带上一致多项式增长。$K = bb(Q)$ 时即得 Riemann zeta 函数的相应结论。

== 整格、Reed–Solomon 格与 Iwasawa 模

设 $a, b in bb(N)$ 且 $b != 0$。记 $c(a, b)$ 为 $b$ 的与 $a$ 互素的最大因子；它整除 $b$，且对素数 $p$ 有 $p divides c(a, b) <=> (p divides b) and (p divides.not a)$。互素性给出乘法恒等式 $op("gcd")(a x, b y) op("gcd")(x, y) = op("gcd")(a x, y) op("gcd")(x, b y)$（$a$ 与 $b$ 互素）。在整数上，若 $a$ 与 $c$ 互素，则 $k arrow.r c k - b$ 模 $a$ 在 $lr([0, a))$ 上为双射；若 $b$ 与 $c$ 也互素，借助 $c(abs(a), abs(c))$ 可把条件 $op("gcd")(a, c x - b) = 1$ 约化到较小模数，并给出显式的 Bézout 见证。此外，若 $x$ 与 $y$ 互素，则 $op("gcd")(a x + b y, c y)$ 整除 $abs(a c)$。

#definition[矩阵的最大公因数与本原部分][设 $M$ 为整矩阵，$g(M)$ 为其全部元素绝对值的最大公因数。对有理矩阵 $Q$，令 $q_Q$ 为各元素分母的最小公倍数，$Q_0$ 为清除分母后得到的整矩阵，并置 $Q^* = Q_0 / g(Q_0)$。称 $g(Q_0) / q_Q$ 为 $Q$ 的有理最大公因数，称 $Q^*$ 为其本原整部分。]

于是 $Q = (g(Q_0) / q_Q) Q^*$，且 $Q != 0$ 时 $g(Q^*) = 1$。对 $2 times 2$ 矩阵还有辛恒等式 $M J M^"T" = op("det")(M) J$，其中 $J = mat(delim: "(", 0, -1; 1, 0)$。

#theorem[有理矩阵的原像子格][对任意有理 $2 times 2$ 矩阵 $Q$，格 $L_Q = lr(\{ v in bb(Z)^2 | Q v in bb(Z)^2 \})$ 有一组显式构造的整基矩阵 $T_Q$，其行列式为 $q_Q^2 / op("gcd")(q_Q, abs(op("det") Q^*))$，且 $T_Q$ 的列格恰为 $L_Q$。任何以 $L_Q$ 为列格的整矩阵都是 $T_Q$ 右乘一个 $op("GL")_2(bb(Z))$ 矩阵；当行列式为正时，该矩阵可取自 $op("SL")_2(bb(Z))$。]

#proof[先对线性同余 $a v_0 + b v_1 in c bb(Z)$ 构造基矩阵并算出其行列式，再按 $Q_0$ 的秩分三种情形把问题化为线性同余；唯一性由列格相同的非退化整矩阵相差一个幺模右因子得到。]

设 $q$ 为素数。Reed–Solomon 格 $Lambda_(q, m)$ 由满足 $sum_i i^j v_i$ 被 $q$ 整除（$0 <= j < m$）的整向量组成，它关于 $m$ 反向单调并包含 $q bb(Z)^q$；Craig 格 $cal(C)_(q, m)$ 是它与坐标和为零的超平面的交。两者都是 $bb(R)^q$ 中的离散格，且 $cal(C)_(q, m)$ 的秩为 $q - 1$。

#theorem[最小距离下界][设 $q$ 为素数，$1 <= m$ 且 $2 m <= q$。则 $Lambda_(q, m)$ 的任一非零向量 $x$ 满足 $2 m <= sum_i abs(x_i)$，从而 $norm(x)_2 >= sqrt(2 m)$；对 $cal(C)_(q, m)$ 亦然。]

#proof[把 $x$ 的坐标按模 $q$ 的剩余类分组，用牛顿恒等式与 Vieta 公式估计各幂和。两个假设都不可去：$q = 3$、$m = 2$ 时全 1 向量违反下界，合数模 $q = 6$、$m = 3$ 时向量 $(2, 0, 0, -2, 0, 0)$ 亦然。]

以 $y$ 记前 $h$ 个坐标为 1、其余为 0 的向量。二进陪集 $S = lr(\{ x in (Lambda_(q, k) + y) inter lr(\{0, 1\}^q) | norm(x)_1 = h \})$ 是有限集，$k = 1$ 时其基数恰为 $binom(q, h)$，且 $h <= q$ 时 $y$ 本身属于其中。在 Wan 的显式有限 $q$ 下界成立的假设下，取 $k = floor(alpha q^(1/4) / 2)$ 可得次指数估计 $abs(S) >= 2^(Omega(q^(1/4) op("log") q))$；$k = 1, 2$ 时该下界无须假设。

设 $A$ 为 Dedekind 整环，$E$ 为其上的 Weierstrass 曲线，$u$ 为 $A$ 的高度一素理想且 $E$ 的判别式不属于 $u$。则约化映射是点群上的同态，而 $E$ 的整点集与约化核不相交。

#theorem[好约化处的挠点整除性][设 $E$ 为整 Weierstrass 曲线，素数 $p$ 不整除其判别式。则对 $p divides.not n$ 有 $abs(E(bb(Q))[n])$ 整除 $abs(E(bb(F)_p))$；当 $p$ 为奇素数时，$E(bb(Q))$ 的挠子群的阶整除 $abs(E(bb(F)_p))$，而 $p = 2$ 时整除 $2 abs(E(bb(F)_2))$。]

#proof[挠点与整点一样避开约化核，故约化在 $p$-部分之外是单射；$p = 2$ 处的因子 2 来自可能非整的 2-挠点。]

判别式为 3025 的曲线 $y^2 + x y + y = x^3 + 2 x^2 - 3 x - 1$ 在 2 处有好约化，其有理挠子群阶为 4 而约化点数为 2，说明因子 2 不可去。若两个奇素数处的约化点数互素，则有理挠子群平凡；$y^2 + y = x^3 - x$ 即是一例。

现设 $(cal(O), frak(m))$ 为局部交换环，$Lambda = cal(O)[[X]]$。$Lambda$ 的极大理想由常数项落在 $frak(m)$ 中的幂级数组成。若 $M$ 为有限生成 $Lambda$-模，$g$ 属于该极大理想且 $M = g M$，则 $M = 0$；特别地，$M / X M = 0$ 蕴涵 $M = 0$。当 $cal(O)$ 为整环时，$M / X M$ 为挠 $cal(O)$-模可推出 $M$ 为挠 $Lambda$-模，Weierstrass 分解给出 $g$-余不变量情形的相应结论。

记 $omega_(p, n) = (1 + X)^(p^n) - 1$，$nu_(p, m, n) = product_(k = m)^(n - 1) Phi_(p^(k + 1))(X + 1)$。则 $nu_(p, m, n) omega_(p, m) = omega_(p, n)$；$nu_(p, m, n)$ 首一，次数为 $p^n - p^m$，常数项为 $p^(n - m)$，并等于 $sum_(i < p^(n - m)) (1 + X)^(i p^m)$。它满足上链恒等式，在第 $n$ 层坐标映射下变为群环中的范数元，而该坐标的核为主理想 $(omega_(p, n))$。

#theorem[Iwasawa 增长公式][设 $cal(O)$ 为特征 0 的完备离散赋值环，剩余域有限，$p$ 为剩余特征。若有限生成 $Lambda$-模 $M$ 的余不变量 $M / omega_(p, n) M$ 对每个 $n$ 都有限，则 $M$ 为挠模，且存在整数 $mu$、$lambda$、$nu$，使充分大的 $n$ 满足 $abs(M / omega_(p, n) M) = p^(mu p^n + lambda n + nu)$；这样的三元组唯一。]

#proof[先对在 $frak(m)$ 处特异的多项式 $G$ 证明水平 Weierstrass 块在 $n_0 > e op("deg")(G)$ 时的单射性与有限性并计算其基数，再把一般挠模分解为有限个水平块与垂直块。]

$p$-进整数加法群的闭子群恰为 $p^n bb(Z)_p$（$n in bb(N) union lr(\{ infinity \})$），且都是拓扑特征子群。Galois 扩张 $L / K$ 称为 $bb(Z)_p$-扩张，若其 Galois 群拓扑同构于 $bb(Z)_p$；此时中间域与 $bb(N) union lr(\{ infinity \})$ 序同构，第 $n$ 层 $K_n$ 是固定 $p^n bb(Z)_p$ 的子域。有限扩张不可能是 $bb(Z)_p$-扩张，而有理分圆塔是 $bb(Z)_p$-扩张，其 $bb(Z)_2$ 情形的第 $m$ 层同构于 $bb(Q)(zeta_(2^(m + 2)))$ 的最大实子域，第一层为 $bb(Q)(sqrt(2))$。

对数域的 Galois 扩张 $E / k_0$，存在 $E$ 的 2-Hilbert 类域：它对 $k_0$ 为 Galois、对 $E$ 为阿贝尔、在一切有限与无限素点处非分歧，并具有泛性质。有限交换群对其奇数阶子群取商不改变 2-秩。$bb(Z)_2$-扩张的每一层在无限素点处非分歧，而任意 $bb(Z)_p$-扩张必在某个有限层的某个有限素点处分歧。

#theorem[类群 2-秩的稳定化][设 $K / k$ 为数域的 $bb(Z)_2$-扩张，并设 $k$ 中每个在某个有限层分歧的素点在 $K_(n_0)$ 之上完全分歧。则类群的 2-秩沿该塔稳定。特别地，若 $k_0$ 含 $sqrt(-1)$、不含平方为 2 的元素，且 $k_0$ 中 2 之上的素点的分歧指数不超过 2，则 $k_0$ 与有理分圆 $bb(Z)_2$-塔的合成塔满足上述假设。]

#proof[完全分歧使这些素点之上的素理想类的 2-部分在高层不再变化；结合 2-Hilbert 类域的刻画、奇数阶商保 2-秩以及合成塔各层的显式描述即得结论。]

== Jacobsthal 函数与 Kloosterman 和

记 $omega(n)$ 为正整数 $n$ 的不同素因子个数，$P_r = product_(i < r) p_i$ 为前 $r$ 个素数之积。

#definition[Jacobsthal 函数][对 $n >= 1$，$j(n)$ 是最小的正整数 $L$，使得任意 $L$ 个连续整数中都含有与 $n$ 互素的数；等价地，$j(n) - 1$ 是使得存在这么多个连续整数均与 $n$ 不互素的最大长度。]

$j(n)$ 只依赖于 $n$ 的根，即 $j("rad"(n)) = j(n)$；对素数 $p$ 与 $k >= 1$ 有 $j(p^k) = 2$，对奇数 $m$ 有 $j(2m) <= 2 j(m)$，而用一个不整除 $m$ 的素数相乘会使其严格增大；此外 $m divides n$ 时 $j(n) <= j(m)$，于是 $r |-> j(P_r)$ 严格递增。这些事实都可由连续整数块在中国剩余定理下的刻画读出，例如 $j(2) = 2$。

#theorem[Kanold 界与 Brun 多项式界][对一切 $n >= 1$ 有 $j(n) <= 2^(omega(n))$。令 $H(r) = "max" lr(\{ j(n) | omega(n) = r \})$，则该上确界由某个 $n$ 取到，且 $H(r) <= 2^r$，$r <= 3$ 时的值可以精确求出。另一方面，存在由筛的基阶显式给出的常数 $K, C$，使 $j(n) <= K (omega(n) + 1)^C$ 对一切 $n >= 1$ 成立；特别地 $j(P_r) <= K r^C$。]

#proof[前一个界对素因子个数归纳：设 $n = p m$，取 $2 j(m)$ 个连续整数，其中至少有两个与 $m$ 互素，而这两个数中至多有一个被 $p$ 整除，故所需长度至多加倍。后一个界则把问题化为下界平方根 Brun 组合筛对算术级数中与 $n$ 互素的数的计数。]

#definition[Kloosterman 和][设 $R$ 为有限交换环，$psi : R -> S$ 为加法特征，$chi$ 为乘法特征，$a, b in R$。置 $ K(psi; a, b) = sum_(u in R^times) psi(a u + b u^(-1)) $ 与 $ K(psi, chi; a, b) = sum_(u in R^times) chi(u) psi(a u + b u^(-1)) $。当 $R$ 为有限域而 $chi$ 为二次特征时，后者称为 Salié 和，记作 $T(psi; a, b)$。]

这些和在环同构与系数环同态下相容，对直积环相乘，并满足参数对称 $K(psi, chi; a, b) = K(psi, chi^(-1); b, a)$、单位转移 $K(psi, chi; a v, b) = chi^(-1)(v) K(psi, chi; a, b v)$ 以及 Frobenius 不变性；未扭曲的复值和为实数。取 $psi_c(u) = "exp"(2 pi upright("i") u / c)$ 即得整数 Kloosterman 和 $S(a, b; c)$，它满足中国剩余分解 $S(a, b; q_1 q_2) = S(a, b overline(q)_2^2; q_1) S(a, b overline(q)_1^2; q_2)$。

在有限域上各阶矩有精确公式：$sum_(b in F) norm(K(psi, chi; a, b))^2 = |F|(|F| - 1)$，而 $sum_((a, b) in F times F) norm(K(psi; a, b))^4 = |F|^2 |cal(N)(F)|$，其中 $cal(N)(F)$ 是满足 $u + v = x + y$ 且 $u^(-1) + v^(-1) = x^(-1) + y^(-1)$ 的单位四元组集合，奇特征下其基数为 $3(|F| - 1)(|F| - 2)$，特征 $2$ 下为 $(|F| - 1)(3|F| - 5)$。乘法 Mellin 变换给出 $sum_(x in F^times) chi(x) K(psi; 1, x) = g(chi, psi)^2$。高维的 $k$ 重 Kloosterman 和 $sum_(u_1 ... u_k = c) psi(u_1 + ... + u_k)$ 满足卷积递推，其均方根不超过 $|F|^(k/2)$。

#theorem[有限域上的 Weil 界][设 $F$ 为有限域，$psi$ 为非平凡复加法特征，$chi$ 为任意乘法特征。若 $(a, b) != (0, 0)$，则 $ norm(K(psi; a, b)) <= 2 sqrt(|F|) $ 且 $ norm(K(psi, chi; a, b)) <= 2 sqrt(|F|) $。对 Salié 和有 $norm(T(psi; a, b)) <= 2 sqrt(|F|)$；当 $a b$ 不是平方时它为零，当 $a b$ 为平方时有显式闭式。]

#proof[Carlitz 的多项式特征给出扩张恒等式：若 $alpha + beta = -K(psi; a, b)$，$alpha beta = |F|$，则把 $psi$ 沿迹拉回到次数为 $n$ 的扩张上所得的和等于 $-(alpha^n + beta^n)$。在偶数次数的扩张上，用去极点的 Hasse 导数与 Artin–Schreier 辅助多项式的非零性作 Stepanov 论证，可把迹纤维的重数控制在 $|E|$ 的平方根量级，从而 $|alpha| = |beta| = sqrt(|F|)$。]

#theorem[素数幂与合数模的界][设 $p$ 为奇素数，$m >= 2$，且 $a, b$ 不同时被 $p$ 整除，则 $norm(S(a, b; p^m)) <= 2 sqrt(p^m)$；若 $a, b$ 不同时为偶数，则 $norm(S(a, b; 2^m)) <= 2 sqrt(2) sqrt(2^m)$。对任意 $c >= 1$ 有 $ norm(S(a, b; c)) <= tau(c) sqrt("gcd"(a, b, c)) sqrt(c) $，且当 $32 divides.not c$ 时可把 $tau(c)$ 换成 $2^(omega(c))$。]

证明的思路是：平稳相方法把 $S(a, b; p^m)$ 限制到满足 $a u equiv b u^(-1) mod p^(floor(m/2))$ 的单位上，由 Hensel 提升，该同余式至多有两个单位根，故和等于 $p^(floor(m/2))$ 乘以有限个相位之和，无解时和为零；随后用互素模数的中国剩余分解逐个素数幂归纳。例如 $S(a, b; 4) = 2 "cos"(pi(a + b) / 2)$，而 $S(1, 9; 64) = 16 sqrt(2) "cos"(pi / 16) > 16$，说明二进情形中的因子 $sqrt(2)$ 不可略去。

最后考虑特征 $2$ 的有限域 $F$，记 $m = [F : bb(F)_2]$，并置 $cal(K)_(2^m)(a) = 1 + sum_(x in F^times) (-1)^("Tr"_(F / bb(F)_2)(x^(-1) + a x))$。则 $cal(K)_(2^m)(0) = 0$ 且 $cal(K)_(2^m)(a^2) = cal(K)_(2^m)(a)$；当 $m >= 2$ 且 $a != 0$ 时 $4 divides cal(K)_(2^m)(a)$；当 $m >= 3$ 时 $8 divides cal(K)_(2^m)(a)$ 当且仅当 $ "Tr"_(F / bb(F)_2)(a) = 0 $；当 $m >= 4$ 时 $16$ 整除它当且仅当绝对迹与二次子迹同时为零。其证明是把和提升到 2-典型 Witt 向量中，利用 Teichmüller 代表的乘法性与模 $8$ 的和分解读出前两个 Witt 分量。若 $E / K$ 为特征 $2$ 有限域的真扩张且 $a in K^times$，则 $cal(K)_(|E|)(a) = 0$ 当且仅当 $[E : bb(F)_2] = 4$ 且 $a = 1$；特别地 $cal(K)_(16)(1) = 0$。

== L 函数的阿基米德因子、零点分布与显式公式

Tate 论文与 Langlands 分类中出现的复阿基米德部分，可以统一地写成下面的特征与因子。

#definition[复阿基米德特征与 Artin 因子][设 $t in bb(C)$、$k in bb(Z)$。对 $z in bb(C)$，令 $psi_(t,k)(z) = norm(z)^(2t) (z / norm(z))^k$，并在 $z = 0$ 处取 $0$。与之相配的复阿基米德因子为 $ L_bb(C)(u, psi_(t,k)) = Gamma_bb(C)(u + t + abs(k) / 2) $。]

该特征在 $bb(C)^times$ 上是乘法函数，同时取负参数即取逆。若 $p, q in bb(Z)$，则对 $z != 0$ 有 $psi_((p + q) / 2, p - q)(z) = z^p overline(z)^q$，可见代数特征被这一族参数穷尽。伽马因子的基本关系是 $Gamma_bb(C)(s) / Gamma_bb(C)(s + 1) = 2 pi / s$。相应地，秩一交织核 $(1 + norm(z)^2)^(-s-1)$ 在 $0 < op("Re") s$ 时可积，且 $ integral_(bb(C)) (1 + norm(z)^2)^(-s - 1) dif z = pi / s $，对自对偶测度 $2 dif x dif y$ 则为 $2 pi / s$。因子 $L_bb(C)(u, psi_(t,k))$ 全纯当且仅当 $u + t + abs(k) / 2$ 不是非正整数。

Riemann zeta 的函数方程因子由实伽马因子给出。

#theorem[函数方程因子][令 $X(s) = Gamma_bb(R)(1 - s) / Gamma_bb(R)(s)$。则 $zeta(s) = X(s) zeta(1 - s)$，$X(1 - s) = X(s)^(-1)$，$X(overline(s)) = overline(X(s))$；$X$ 在全平面亚纯，在每个正奇数处有单极点，在 $op("Re") s < 1$ 上全纯，在非正偶数处取零，在临界线上 $norm(X(s)) = 1$。]

#proof[由 $Gamma_bb(R)$ 的函数方程与表示 $X(s) = 2^s pi^(s - 1) op("sin")(pi s / 2) Gamma(1 - s)$ 逐项读出；零点的完整刻画以及 $X(2) = - 2 pi^2$ 等具体取值由同一表示直接验证。]

在有界竖带 $a <= sigma <= b$、$t >= 1$ 上，Stirling 渐近一致地给出
$ X(1 - (sigma + i t)) = e^(- i pi / 4) (t / (2 pi))^(sigma - 1 / 2) op("exp")(i t op("log")(t / (2 pi e))) (1 + O(1 / t)) $，
从而 $norm(X(1 - (sigma + i t))) <= C t^(sigma - 1 / 2)$；下半平面的情形由共轭对称性得到。

#theorem[成对 Hadamard 部分分式][设 $Lambda_0$ 为阶不超过 $1$ 的自对偶完备 $L$ 函数，其零点 $rho$ 的重数记为 $m(rho)$。则在 $Lambda_0$ 的零点之外，对数导数可展成关于 $rho$ 与 $1 - rho$ 成对的收敛部分分式级数；若 $1 < op("Re") s$ 且零点都满足 $0 <= op("Re") rho <= 1$，则 $ op("Re") (Lambda_0' / Lambda_0)(s) = sum_rho m(rho) op("Re") (1 / (s - rho)) $。]

#proof[关键在于 $sum_rho m(rho) norm(rho)^(-p)$ 对每个 $p > 1$ 收敛，于是 $sum_rho m(rho) (w - rho)^(-2)$ 绝对收敛；对其积分并利用自对偶性把 $rho$ 与 $1 - rho$ 配对，即得所述展开。]

转向 Dirichlet 情形。设 $chi$ 为模 $q$ 的非主本原特征，其 $L$ 函数记为 $L(s, chi)$。在 $op("Re") s >= 2$ 上有 $1 / 4 <= norm(L(s, chi))$；在任意竖带上有多项式界 $norm(L(s, chi)) <= C (q (abs(t) + 4))^A$，常数与 $q$、$chi$ 无关。零点 $rho$ 或者满足 $0 < op("Re") rho < 1$，或者是非正实轴上的平凡零点（偶特征在 $0$、奇特征在 $-1$ 处各有一个单零点）；重数在 $rho |-> 1 - overline(rho)$ 下保持不变。闭球 $overline(B)(3 + i t, 5)$ 中零点的重数和不超过 $C op("log")(q (abs(t) + 4))$，单位高度带内的计数同样如此。对数导数的局部部分分式展开与水平线避零技巧，都以这一计数为输入。

#theorem[截断显式公式][设 $chi$ 为模 $q$ 的非主本原特征，$psi_0(x, chi)$ 为在素数幂处取半跃变的特征扭曲 Chebyshev 函数。则存在绝对常数 $C$，使对 $x >= 2$、$T >= 2$，
$ norm(psi_0(x, chi) + sum_(abs(op("Im") rho) <= T) m(rho) x^rho / rho - C^*(chi) + (1 + chi(-1)) / 2 op("log") x) <= C E(x, T, q) $，
其中 $C^*(chi) = (L' / L)(1, overline(chi)) + op("log")(q / (2 pi)) - gamma$，而 $E$ 是截断 Perron 公式的定量误差。]

#proof[将截断 Perron 积分从 $op("Re") s = 2$ 左移并逐个收集零点处的留数；$s = 0$ 处的留数按奇偶性统一为上述常数，左半平面的贡献由对数导数的一致界控制，最近素数幂的距离给出误差中的额外节省。]

竖直方向的振荡积分则以函数方程因子为核。

#theorem[Gonek 积分的鞍点渐近][对 $1 / 100 <= c <= 2$、$T >= 1$、$r > 0$，令 $ R(r, c, T) = (2 pi)^(-1) integral_1^T r^(-c - i t) X(1 - c - i t) dif t $。则当 $r <= T / (2 pi)$ 时主项为 $e^(- 2 pi i r)$，否则主项为 $0$，且主项与 $R(r, c, T)$ 之差不超过 $C r^(-c) (T^(c - 1 / 2) + 1)$。]

#proof[把 $X(1 - c - i t)$ 写成 Stirling 主因子乘以 $1 + O(1 / t)$，其相位在 $t_0 = 2 pi r$ 处驻定；远离鞍点处用分部积分得到 $O(T^(c - 1 / 2) + 1)$，鞍点附近用 Fresnel 型估计，振幅替换的误差由对数导数控制。$c < 1 / 2$ 时边界项不可省。]

上述工具进一步给出零点自由区域与各类矩估计。模素数幂的本原特征的 $L$ 函数有 Korobov–Vinogradov 型零点自由区域，由 3-4-1 三角不等式与 Blaschke–Borel–Carathéodory–Landau 引理推出；对固定的 $q$，有四次矩上界 $sum_(chi mod q) integral_(-T)^T norm(L(1 / 2 + i t, chi))^4 dif t <= C(epsilon) (q T)^(1 + epsilon)$，以及本原特征上短 Dirichlet 多项式扭曲的二次矩渐近。Riemann zeta 在 $op("Re") s >= 1 - 2^(-ell)$ 上有 Hardy–Littlewood–Weyl 次凸界。条件性结果包括：广义 Riemann 假设等价于光滑紧支检验函数加权的扭曲 von Mangoldt 和的平方根量级估计，以及 Legendre 符号在素数上的对数分布定理；$L$ 函数倒数的界则由零点自由区域与广义准 Riemann 假设分别给出。

== L 函数的解析结构：乘积、Postnikov 相位与零点分布

#definition[完备 L 函数数据][一个完备 L 函数数据由 Dirichlet 系数 $(a_n)_(n >= 1)$、导数 $q$、实 Gamma 平移多重集与复 Gamma 平移多重集、根数 $w$、完备函数 $cal(L)(s)$ 以及取值于自然数的极点阶函数组成，算术规范的数据还要求 $a_0 = 0$。两个数据 $d_1, d_2$ 的直积 $d_1 * d_2$ 取系数为 Dirichlet 卷积，导数与根数分别为 $q_1 q_2$ 与 $w_1 w_2$，Gamma 平移多重集取两者之和，完备函数逐点相乘，极点阶逐点相加。]

直积以平凡数据为单位元，在算术规范下构成交换幺半群，并与同权的规范变换相容；用 Legendre 倍元公式把每个复平移 $nu$ 拆成实平移对 $nu$ 与 $nu + 1$ 不改变未完备的 L 函数。各项解析性质都对直积封闭：平均系数增长、Dirichlet 级数的一致性、亚纯延拓、函数方程与有限阶均保持，极点阶精确相加，故无需非消去假设，经修正的整函数完备化逐点相乘。$zeta$ 与自身之积是次数为 $2$、在 $0$ 与 $1$ 处有二重极点的例子，与一个在 $0$ 处有单零点的整数据相乘则说明极点阶可以相消。若未完备的 L 函数除 $s = 1$ 外全纯且在 $1$ 处至多有一阶极点，则其典范留数 $r$ 满足 $r = 0$ 当且仅当它在 $1$ 处全纯，且 $(s - 1) L(s)$ 在 $1$ 处补值 $r$ 后成为整函数；配合函数方程、有限阶与平均系数增长，Phragmén–Lindelöf 原理给出竖直带上的多项式增长。

#theorem[主单位群上的截断 p 进对数][设 $p$ 为素数，$kappa >= 2$，$gamma > kappa$，$K >= 1$，并令 $M_K$ 为 $1, dots, K$ 的最小公倍数。截断 p 进对数 $ell(m) = sum_(j < K) c_j m^(j + 1)$ 的系数 $c_j$ 取值于 $bb(Z) slash p^(gamma - kappa) bb(Z)$。若 $gamma + nu_p(M_K) <= kappa (K + 1)$，其中 $nu_p$ 为 p 进赋值，则 $ell$ 把主单位的乘法映为加法，且在模 $p^(gamma - kappa)$ 意义下为单射，从而是双射。]

#proof[展开 $(1 + p^kappa m)(1 + p^kappa n)$ 并代入截断级数，交叉项由 $nu_p(M_K) <= kappa (K + 1) - gamma$ 控制；单射性则由最低次项的系数为单位得到。]

于是每个模 $p^gamma$ 的 Dirichlet 特征都可写成多项式相位：存在 $A < p^(gamma - kappa)$ 使 $chi(1 + p^kappa m) = e(A ell(m))$，其中 $e(x) = exp(2 pi i x)$。把 $m$ 换成 $a^(-1) m$（$a$ 与 $p$ 互素）即得算术级数 $a + p^kappa m$ 上的表示，其相位系数是分母为 $p$ 的幂的有理数。

#lemma[Korobov 双线性 Weyl 和不等式][对实数 $theta_1, dots, theta_K$ 令
$ S = sum_(x < X) sum_(y < Y) e(sum_(j = 1)^K theta_j (x y)^(j + 1)) $
则对每个整数 $s >= 1$，$abs(S)^(4 s^2)$ 不超过 $(X Y)^(4 s^2 - 2 s)$、两个 Vinogradov 型均值 $J_(s, K)(X)$ 与 $J_(s, K)(Y)$ 以及各坐标上的截断倒数距离和之积。]

#proof[对相位作二进分解，用 Linnik–Karatsuba–Vinogradov 均值定理控制解的个数，再对每个坐标的有理逼近应用几何和估计 $abs(sum_(abs(v) <= V) e(alpha v)) <= min(V, 1 slash (2 norm(alpha)))$，其中 $norm(alpha)$ 表示 $alpha$ 到最近整数的距离。]

#theorem[素数幂模扭曲特征和的统一界][对每个素数 $p$ 存在常数 $c_0, C_0 > 0$ 与 $H_0 >= 4$，使得对一切 $gamma$（含 $gamma = 0$ 的平凡特征）以及模 $p^gamma$ 的本原特征 $chi$，当 $H = max(p^gamma, abs(t) + 3) >= H_0$ 且 $N < M <= 2 N$ 时，二进区间上的扭曲和 $sum_(N < n <= M) chi(n) n^(-i t)$ 不超过 $C_0 H^(c_0) N^(1 - delta)$，其中 $delta > 0$ 给出相对平凡界的幂次节省。]

#proof[证明分三个区域：$N$ 相对导数足够大时用 Abel 分部与 Pólya–Vinogradov 界；中等范围用 Postnikov 相位表示把特征和化为双线性 Weyl 和，再用上述引理在足够多的坐标上提取指数节省；小导数而 $abs(t)$ 很大时用 Taylor 展开与 Weyl–van der Corput 差分。]

以此为输入，分部求和给出 $7 slash 8 <= op("Re")(s) <= 2$ 上素数幂模本原 L 函数的 Richert 型竖直带上界，常数只依赖于 $p$；$gamma = 0$ 的情形即 $zeta$ 的无条件上界。

#theorem[zeta 的 Korobov–Vinogradov 无零点区域][存在 $c_0 > 0$，使得对 $H = max(abs(op("Im")(s)), 3)$，只要
$ op("Re")(s) >= 1 - c_0 slash ((op("log") H)^(2 slash 3) (op("log") op("log") H)^(1 slash 3)) $
就有 $zeta(s) != 0$。]

#proof[由竖直带上界出发，结合 zeta 的对数导数与标准的零点检测论证，把零点排除在上述区域之外。]

#theorem[Ingham 零点密度定理][对每个 $epsilon > 0$ 存在只依赖于 $epsilon$ 的常数 $C > 0$，使得对一切模数 $l >= 1$、$1 slash 2 <= sigma <= 1$ 与 $T >= 1$，模 $l$ 的所有 Dirichlet L 函数在 $op("Re")(rho) >= sigma$、$abs(op("Im")(rho)) <= T$ 内的零点按重数计的总数，由只依赖于 $sigma$ 的 Ingham 上界控制，其上界形如 $C (l T)^(A(sigma) + epsilon)$。]

#proof[先用固定模数的四次矩估计与零点检测，把带内零点的个数转化为临界线附近短区间内 L 函数四次积分的下界，再对特征求和。]

其余结论沿同一批工具展开。广义 Riemann–Siegel 函数 $theta(t, chi)$ 满足极坐标恒等式 $e^(i theta(t, chi)) L(1 slash 2 + i t, chi) = Z_chi(t)$ 及对 $q$ 与 $chi$ 一致的 Stirling 竖直渐近，误差为 $O(1 slash t)$；由此得到严格递增趋于无穷的广义 Gram 点序列，相邻 Gram 点若使 $op("Re")(L(1 slash 2 + i g, chi))$ 同号，则其间临界线上有零点；沿 Gram 点列，闭式估计量分别收敛到 $q$、相位与奇偶性，故模数与奇偶性由最终共享的 Gram 点唯一确定。显式公式一侧，对 $x >= 2$ 与 $2 <= T <= x$，半跳跃规范化的 Chebyshev 函数 $psi_0(x)$ 等于 $x - sum_(abs(op("Im")(rho)) <= T) m_rho x^rho slash rho$ 加上由 $x$ 与 $T$ 的对数幂控制的误差，且 $psi_0$ 与 Chebyshev 函数 $Psi(x)$ 相差不超过 $op("log") x$。Stechkin 核不等式给出右半平面上的二阶渐近 $abs(psi(z) - op("log") z + 1 slash (2 z)) <= 1 slash (sqrt(2) abs(z)^2)$，并推出广义的 Stechkin–McCurley 差分不等式；实二次 L 函数的临界线凸性界则给出 $1 slash 4$ 这一可容许的导数指数。二维矩形 Epstein zeta 函数经 theta 级数的象限 Poisson 求和得到模反演、Mellin 表示与解析延拓，并可求出 $s = 0$ 处的值 $1 slash 4$。最后，Klingen–Siegel 定理断言全实数域 $K$ 的 Dedekind zeta 在正偶整数 $2 m$ 处的值是 $pi^(2 m [K : bb(Q)]) slash sqrt(abs(d_K))$ 的正有理数倍，由函数方程即得它在 $1 - 2 m$ 处为非零有理数。

== Hasse 导数与 Stepanov 辅助多项式特征和估计

设 $F$ 为有限域，特征为素数 $q$，记 $Q = abs(F)$。本节在任意有限域上建立乘法特征和
$ sum_(x in F) psi(f(x)) $
的 $d$ 阶 Stepanov 辅助多项式估计，其中 $psi$ 是 $F^times$ 上的乘法特征，$f in F[X]$ 是正次数首一多项式。方法的要点是用 Hasse 导数代替通常的高阶导数来度量零点的重数，再把特征和的估计归结为若干取值纤维的计数。

#definition[乘法特征的阶][
设 $d >= 2$。称 $psi : F^times -> bb(C)^times$ 为 $d$ 阶乘法特征，如果它是群同态，$psi^d = 1$，并且 $d$ 是使该等式成立的最小正整数。约定 $psi(0) = 0$，于是 $f(x) = 0$ 的项对特征和没有贡献。
]

在特征为 $q$ 的域上，通常的高阶导数会退化：$q$ 次幂的导数恒为零，因而无法用它区分 $X^q$ 与常数的零点重数。Hasse 导数避免了这一缺陷。

#definition[Hasse 导数][
对 $P(X) = sum_(i >= 0) a_i X^i in F[X]$ 与 $j in bb(N)$，定义
$ D^((j)) P (X) = sum_(i >= j) binom(i, j) a_i X^(i - j) $
并约定 $D^((0)) P = P$。这些导数由 $P$ 的平移展开 $P(X + T) = sum_(j >= 0) D^((j)) P (X) T^j$ 刻画，因而 $D^((j)) P$ 恰当地表达了 $P$ 在一点处零点的重数。
]

特征和按 $f(x)$ 的取值展开后，其各项由 $f$ 的各个取值纤维的基数决定。

#definition[陪集纤维][
对 $f in F[X]$、$E in bb(N)$ 与 $zeta in F$，定义
$ S(f, E, zeta) = lr(\{ x in F | f(x) != 0 and f(x)^E = zeta \}) $
即 $f$ 的取值非零且其 $E$ 次幂等于 $zeta$ 的那些点。
]

把特征和按 $f(x)$ 的取值分组，非零值 $y$ 贡献 $psi(y)$ 乘以纤维 $lr(\{ x in F | f(x) = y \})$ 的基数，而零值处的项依约定消失。对固定的 $E$，$F^times$ 中满足 $y^E = zeta$ 的元素构成一个乘法陪集，因此陪集纤维 $S(f, E, zeta)$ 正是这些取值纤维按陪集的合并。取 $E = d$ 时，Stepanov 界所说的正是这种均匀性：各纤维的基数与 $Q / d$ 的偏差被控制在 $sqrt(Q)$ 的常数倍以内。

Stepanov 方法的做法是：取二元辅助多项式 $P(X, Y) in F[X, Y]$，令 $G(X) = P(X, f(X))$，并要求对每个 $x in F$ 及 $0 <= j < D$ 都有 $D^((j)) G (x) = 0$，即 $G$ 在 $F$ 的每一点处按 Hasse 导数至少有 $D$ 重零点。由于 $"deg" G$ 由 $P$ 的次数与 $"deg" f$ 控制，只要它相对于 $D$ 与 $Q$ 足够小，所有点处的零点重数之和就会超过次数，从而得到关于 $G$ 的刚性结论；$f$ 首一且不是 $q$ 次幂的假设正是排除了这一论证失效的退化情形。把这一结论与各陪集纤维的计数合起来，即得特征和的界，其误差相对于 $sqrt(Q)$ 是常数量级。

#theorem[乘法特征和的 Stepanov 界][
设 $psi$ 为 $d$ 阶乘法特征，$d >= 2$，$f in F[X]$ 为正次数首一多项式，且 $f$ 不是 $F[X]$ 中的 $q$ 次幂。设 $D$ 为辅助多项式方法中的重数参数。则当域的大小超过显式阈值
$ (4 (d + 1) (D + 2))^2 $
时，特征和 $sum_(x in F) psi(f(x))$ 满足 $d$ 阶 Stepanov 辅助多项式界：存在只依赖于 $d$ 与 $D$ 的常数 $C(d, D)$，使该和与其主项的偏差由 $C(d, D) sqrt(Q)$ 控制。
]

#proof[
取辅助多项式 $P(X, Y)$ 使 $G(X) = P(X, f(X))$ 在 $F$ 的每一点处按 Hasse 导数有 $D$ 重零点；由 $f$ 首一且不是 $q$ 次幂，所得的 $G$ 不恒为零，于是比较零点重数之和与 $"deg" G$ 即得所需的刚性。再把特征和按 $f(x)$ 的取值展开，并对相应的陪集纤维计数，即得所述的界。
]

#remark[显式常数][
估计中的常数可显式取为
$ C(d, D) = (d + 1) (6 (d + 1) (D + 1) + 4) + (D + 1) $
它用来控制 $E = d$ 时陪集纤维的基数与 $Q / d$ 的偏差除以 $sqrt(Q)$ 所得的量；相应地，域大小的阈值为 $(4 (d + 1) (D + 2))^2$，随 $d$ 与 $D$ 的平方增长。阈值与常数都只依赖于特征的阶与重数参数，因此对任意有限域、任意满足上述非退化条件的多项式 $f$，估计以统一的形式成立；把常数代入即得到特征和的显式界。
]

== Dirichlet 级数的解析理论：延拓、特殊值与零点

设 $a : bb(N) -> bb(C)$ 为算术函数，记 $L(a, s) = sum_(n >= 1) a(n) n^(-s)$，并以 $sigma_a (a)$、$sigma_c (a)$ 分别表示绝对收敛与寻常收敛的横坐标。对正整数 $q$，指标的乘法扩张定义为 $(D_q a)(n) = a(n/q)$（当 $q divides n$）否则为 $0$；它满足 $D_q a * D_r b = D_(q r) (a * b)$，并且对一切 $s in bb(C)$ 有 $L(D_q a, s) = q^(-s) L(a, s)$。以 $n^(-z)$ 扭转系数相当于把求值点平移到 $s + z$，并把 $sigma_a$ 平移 $-op("Re") z$。由此可通过减去扩张来改造 Euler 因子，例如 $L(1 - 2 D_2 1, s) = (1 - 2^(1 - s)) zeta(s)$。经典乘法函数的情形由 Euler 乘积给出：$L(sigma_k, s) = zeta(s) zeta(s - k)$，$L(phi, s) = zeta(s - 1)/zeta(s)$，$L(psi, s) = zeta(s) zeta(s - 1)/zeta(2s)$；无平方因子示性函数与 Liouville 函数分别给出 $zeta(s)/zeta(2s)$ 与 $zeta(2s)/zeta(s)$，而除数函数的乘积 $sigma_a dot sigma_b$ 的 Dirichlet 级数在 $op("Re") s > 1 + a + b$ 时绝对收敛并可表为四个 zeta 函数之积。最大公因数扭曲的级数同样可分解：$sum_(c >= 1) op("gcd")(c, d)^k / c^(s + k) = zeta(s + k) product_(p divides d) E_(p, d) (s, k)$，其中 $E_(p, d)$ 是显式的局部因子。

#definition[整延拓][若存在整函数在绝对收敛半平面上与 $L(a, s)$ 相等，则称 $a$ 具有整延拓，并记这唯一的整函数为 $E_a$；否则约定 $E_a = 0$。]

整延拓对加法、数乘与 Dirichlet 卷积封闭，且 $E_(D_q a) (s) = q^(-s) E_a (s)$，而系数为 $a(n) op("log") n$ 的级数的整延拓是 $s mapsto -(E_a)'(s)$。反之，若 $L(a, s)$ 在某点的邻域内具有极点，则 $a$ 不可能有整延拓；于是常数列没有整延拓，而交错列的整延拓在 $s != 1$ 处等于 $(1 - 2^(1 - s)) zeta(s)$，在 $s = 1$ 处取值 $op("log") 2$。

#theorem[Stolz 扇形上的 Abel 定理][设 $L(a, s_0)$ 寻常收敛，$K >= 0$，并令 $cal(S)(s_0, K) = lr(\{ s in bb(C) | op("Re") s_0 <= op("Re") s, norm(s - s_0) <= K (op("Re") s - op("Re") s_0) \})$。则 Dirichlet 部分和在 $cal(S)(s_0, K)$ 上一致收敛于有序和 $L_"ord" (a, s)$；因此 $L_"ord"$ 在该扇形上连续，且当 $s -> s_0$ 时 $L_"ord" (a, s) -> L_"ord" (a, s_0)$。]

#proof[对部分和作离散的 Abel 分部求和，并用增量估计 $abs(n^(-z) - (n + 1)^(-z)) <= norm(z)/op("Re") z dot (n^(-op("Re") z) - (n + 1)^(-op("Re") z))$ 控制余项。]

在开半平面 $lr(\{ s | sigma_c (a) < op("Re") s \})$ 上，$L_"ord"$ 全纯，其 $m$ 阶导数为 $(-1)^m L_"ord" (n mapsto a(n) (op("log") n)^m, s)$，从而是 $L(a, s)$ 的解析延拓。横坐标由 Cahen 公式刻画：令 $alpha(a) = op("limsup")_(N -> infinity) op("log") norm(sum_(k = 1)^N a(k)) / op("log") N$，则 $op("max")(0, sigma_c (a)) = op("max")(0, alpha(a))$；若 $L(a, 0)$ 寻常收敛，则 $sigma_c (a)$ 等于尾项 $L_"ord" (a, 0) - sum_(k = 1)^N a(k)$ 的对数增长指数。Mertens 定理表明：若 $L(a, s)$ 绝对可和而 $L(b, s)$ 寻常收敛，则 $L(a * b, s)$ 寻常收敛且 $L_"ord" (a * b, s) = L(a, s) L_"ord" (b, s)$。

Perron 公式把部分和与竖直积分联系起来。对 $c > 0$、$T > 0$，截断的位移 Perron 积分为 $(2 pi)^(-1) integral_(-T)^T L(a, s + c + i t) x^(c + i t)/(c + i t) dif t$。当 $x$ 不是整数时，它与 $sum_(n < x) a(n) n^(-s)$ 之差由逐项截断核误差控制，其总量为 $x^c/(pi T)$ 乘以绝对收敛和；若截点为正整数 $N$，则应加上端点项 $a(N) N^(-s)/2$，相应误差由 $norm(a(N)) N^(-op("Re") s) c/(pi T)$ 控制。把系数界与绝对收敛横坐标的增长界合并，即得带显式常数的有效 Perron 公式。对严格递增的正频率列 $t_n -> infinity$，广义 $t$-Dirichlet 级数 $D_(a, t) (s) = sum_(n >= 0) a_n t_n^(-s)$ 满足相应的截断与极限 Perron 公式，其半权部分和为 $sum_(t_n < x) a_n + (1/2) sum_(t_n = x) a_n$；在系数非负、部分和二次增长的基准情形，$D_(a, t) (2 sigma)$ 收敛当且仅当 $sigma > 1$，并在 $sigma -> 1^+$ 时发散到 $+infinity$，故 $s = 1$ 是极点。

#proposition[幂—对数卷积转移][设 $sum_(n <= x) a(n) = sum_(i in iota) alpha_i x^(lambda_i) + O(x^(lambda_("err")) (op("log")(x + 1))^mu)$，且 $sum_(n <= x) norm(b(n)) = O(x^nu)$，其中 $lambda_("err"), mu, nu >= 0$。则卷积 $a * b$ 的部分和具有同型的主项：当 $nu < op("Re") lambda_i$ 时相应首项系数为 $alpha_i L(b, lambda_i)$，而误差的对数指数依 $nu$ 与 $lambda_("err") $、$op("Re") lambda_i$ 的相对位置分别取 $mu$、$mu + 1$ 或 $1$。]

#proof[对 $a$ 的部分和渐近式作部分求和，再把 $b$ 的 Dirichlet 级数在 $lambda_i$ 处求值；共振情形中的对数因子来自 $sum_(n <= x) 1/n$。取 $a = b = zeta$ 时误差指数 $1$ 不可改进。]

#theorem[分数部分积分表示][对 $op("Re") s > 0$ 且 $s != 1$，有 $zeta(s) = 1 + 1/(s - 1) - s integral_1^infinity lr(\{ t \}) t^(-s - 1) dif t$，且右端的积分在右半平面上全纯；特别地 $zeta(1/2)$ 是实数。]

Hurwitz zeta 函数可整体定义如下：取自适应阶数 $K(s) = ceil(2 - op("Re") s) + 2$，从 $(n + a)^(-s)$ 的二项式展开中减去前 $K(s)$ 项并补以正则化的系数 $c_j (s)$（即 $binom(-s, j) zeta(s + j)$ 越过可去奇点 $s = 1 - j$ 的延拓），所得表达式与截断阶数无关，在 $op("Re") s > 1$ 时化为 $sum_(n >= 0) (n + a)^(-s)$。当 $a in.not -bb(N)$ 时它关于 $s$ 全纯（$s != 1$），在 $s = 1$ 有留数为 $1$ 的单极点，并满足 $zeta(s, a + 1) = zeta(s, a) - a^(-s)$ 与 $zeta(-k, a) = -B_(k + 1) (a)/(k + 1)$；由此得到非正整数处的反射 $zeta(-k, 1 - a) = (-1)^(k + 1) zeta(-k, a)$ 以及双边级数 $sum_(m in bb(Z)) (m + a)^(-s) = zeta(s, a) + e^(pi i s) zeta(s, 1 - a)$（整数 $s >= 2$）。在互素的有理位移处，特征正交性给出反演 $zeta(s, a/N) = (N^s/phi(N)) sum_chi chi^(-1)(a) L(s, chi)$。

模 $4$ 的非主特征 $chi_4$ 是导数为 $4$ 的本原奇特征，其 Gauss 和为 $2 i$、根数为 $1$，且 $L(s, chi_4) = 4^(-s) (zeta(s, 1/4) - zeta(s, 3/4))$；于是 $L(1, chi_4) = pi/4$、$L(0, chi_4) = 1/2$，在非正整数处 $L(-n, chi_4) = E_n/2$。一般地，本原奇特征满足 $L(0, chi) = -B_(1, chi) != 0$，而偶特征在 $s = 0$ 有平凡零点，其导数可写成对数正弦的有限和 $L'(0, chi) = -sum_(1 <= a <= N/2, op("gcd")(a, N) = 1) chi(a) op("log")(2 sin(pi a/N))$；由此推出 $pi$、$op("log") 2$ 与各 $op("log")(2 sin(pi a/p^n))$ 在 $overline(bb(Q))$ 上线性无关。虚二次域的解析类数公式即 $h_K = (w_K/2) L(0, chi_K)$。

#theorem[Dirichlet L-函数的零点][对每个 Dirichlet 特征 $chi$，$L(s, chi)$ 在开临界带 $0 < op("Re") s < 1$ 内的零点都落在直线 $op("Re") s = 1/2$ 上；特别地，当 $op("Re") s > 1/2$ 且 $s != 1$ 时 $L(s, chi) != 0$，而非主特征的 $L$-函数在 $op("Re") s > 0$ 上由其有序 Dirichlet 和给出。]

零点的整体分布由零点密度估计控制：记 $cal(N)(Q, sigma, T)$ 为模不超过 $Q$ 的本原非主特征的 $L$-函数在矩形 $sigma <= op("Re") s < 1$、$abs(op("Im") s) <= T$ 中的零点总数（计重数），则存在 $B_1 in bb(N)$ 与 $C > 0$，使在 $99/100 <= sigma <= 1$、$T >= 1$ 时 $cal(N)(Q, sigma, T)$ 不超过 $C Q^(B_1)$ 与 $T$、$op("log") Q$ 的固定幂次之积；模数变化时的例外特征个数也有统一的上界。相关的大值估计由 Halász–Montgomery 对偶性给出，并用于 $L$-函数四阶矩的界。另一方面，Ingham 的积分显式公式表明，对 $x > 1$ 有 $integral_0^x psi(t) dif t = x^2/2 - op("Re") sum_rho x^(rho + 1)/(rho (rho + 1)) - x op("log")(2 pi) + R(x)$，其中 $R(x)$ 为显式的低阶项而非平凡零点级数绝对收敛；在黎曼假设下 $integral_0^x psi(t) dif t - x^2/2 = O(x^(3/2))$，从而 $psi(x) - x = O(sqrt(x) (op("log") x)^2)$。

#definition[Chowla–Milnor 猜想][对整数 $q > 1$ 与 $n > 2$，称参数 $(q, n)$ 满足 Chowla–Milnor 猜想，若实数族 $op("Re") zeta(q, m/n)$（$1 <= m < n$，$op("gcd")(m, n) = 1$）在 $bb(Q)$ 上线性无关；其等价表述是这些数张成的 $bb(Q)$-子空间 $V_q (n)$ 满足 $dim_(bb(Q)) V_q (n) = phi(n)$。]

当 $q >= 2$ 时，$a mapsto op("Re") zeta(q, a)$ 在 $(0, 1]$ 上严格递减。Gun–Murty–Rath 的等价性断言：对每个 $n >= 1$，参数 $(2n + 1, 4)$ 处的 Chowla–Milnor 猜想成立当且仅当 $op("Re") zeta(2n + 1)/pi^(2n + 1)$ 是无理数；模 $4$ 的情形对所有 $q > 1$ 成立即推出上述无理性。模 $4$ 的生成元张成的空间满足 $1 <= dim_(bb(Q)) V_q (4) <= 2$；在 $q = 2$、$n = 4$ 时猜想等价于 Catalan 常数除以 $pi^2$ 的无理性，而 $zeta(2, 1/2) = 3 zeta(2)$ 给出无条件成立的基例。假设 $q > 1$ 是必要的：$q = 0$ 时 $zeta(0, 1/4) + zeta(0, 3/4) = 0$。

== Hurwitz–Lerch zeta 函数与 L 函数的解析延拓

Hurwitz zeta 函数 $zeta(s, x)$（$x > 0$）在 $"Re"(s) > 1$ 上由 $sum_(n=0)^infinity (n+x)^(-s)$ 定义。给它乘上几何因子 $e^(2 pi i alpha n)$ 得到 Lerch zeta 函数，再把单位根换成任意复数 $z$，便得到三参数的 Hurwitz–Lerch zeta 函数，它把 Hurwitz zeta 函数、Lerch zeta 函数、Riemann zeta 函数与多重对数函数统一为同一个对象。

#definition[Hurwitz–Lerch zeta 函数][设 $a in.not {0, -1, -2, dots}$，$z, s in bb(C)$，定义
$ Phi(z, s, a) = sum_(n=0)^infinity z^n / (n+a)^s . $
当 $norm(z) < 1$ 时该级数对任意 $s$ 绝对收敛；当 $norm(z) <= 1$ 且 $z != 1$ 时，它在 $"Re"(s) > 1$ 上绝对收敛。取 $z = e^(2 pi i alpha)$ 得 Lerch zeta 函数 $phi(alpha, a; s)$，取 $z = 1$ 得 $zeta(s, a)$，取 $a = 1$ 得 $z Phi(z, s, 1) = "Li"_s (z)$。]

延拓所用的工具是 Euler–Maclaurin 求和、反复的 Abel 分部求和以及 Laplace–Mellin 积分：前者把 $zeta(s, x)$ 延拓到去掉 $s = 1$ 的全平面，后两者把 $Phi(z, s, a)$ 关于 $s$ 延拓为整函数。

#theorem[解析延拓与特殊值][对任意 $x > 0$，$zeta(s, x)$ 是 $bb(C) without {1}$ 上的亚纯函数，在 $s = 1$ 处有单极点；$zeta(-n, x) = -B_(n+1)(x)/(n+1)$，特别地 $zeta(0, x) = 1/2 - x$，而 $zeta'(0, x) = op("log") Gamma(x) - (1/2) op("log")(2 pi)$。当 $norm(z) <= 1$、$z != 1$ 时，$Phi(z, s, a)$ 是 $s$ 的整函数，$Phi(z, 0, a) = 1/(1-z)$，$Phi(-1, s, 1) = (1 - 2^(1-s)) zeta(s)$。]
#proof[在 Euler–Maclaurin 公式中代入非正整数即得伯努利多项式的取值；减去极点主部后对 $s$ 求导，并与 $Gamma$ 函数的 Euler 乘积比较，得到零点处的导数公式。反复分部求和给出 $Phi$ 的整性，其余等式由级数直接计算。]

#theorem[Lerch 泛函方程][设 $0 < x < 1$，$0 < a <= 1$。Lerch zeta 函数 $phi(x, a; s)$ 可延拓到全平面，当 $x in.not bb(Z)$ 时为整函数；它满足 Lerch 泛函方程，即 $phi(x, a; 1-s)$ 是 $phi(-a, x; s)$ 与 $phi(a, 1-x; s)$ 的线性组合，系数由 Gamma 函数与单位根的指数给出。]
#proof[把 $phi$ 按奇偶性分解为偶部与奇部，二者分别是偶 theta 核与奇 theta 核的 Mellin 变换；两个核各自满足一条 theta 变换关系，取 Mellin 变换并作变量替换即得结论。]

完备 L 函数的自对偶性决定了中心点处消失阶的奇偶性。记 $Lambda(s) = N^(s/2) gamma(s) L(s)$，$Lambda_0$ 为去掉极点后的整函数，$Omega$ 为极点的总重数。

#theorem[自对偶性与中心消失阶][若完备 L 函数自对偶，则其根数 $epsilon$ 等于 $1$ 或 $-1$，且 $Lambda_0(1-s) = (-1)^Omega epsilon Lambda_0(s)$。若 $Lambda_0$ 在中心点 $s = 1/2$ 处的消失阶 $m$ 有限，则 $(-1)^m = (-1)^Omega epsilon$；特别地，无极点的自对偶 L 函数在中心点有奇数阶零点，当且仅当 $epsilon = -1$。]
#proof[对偶性把 $Lambda(1-s)$ 与 $overline(Lambda(overline(s)))$ 联系起来，在中心点比较 $Lambda_0$ 的 Taylor 展开首项，即得消失阶的奇偶性。]

未完备的 L 函数由 $L(s) = N^(-s/2) gamma(s)^(-1) Lambda(s)$ 定义，其中 $gamma^(-1)$ 取为整函数；取亚纯正规形可知它在全平面亚纯，且其亚纯阶等于 $gamma^(-1)$ 的阶与 $Lambda$ 的阶之和。由此得到平凡零点的完整描述：Riemann zeta 函数在 $s = 1$ 有单极点，在 $s = 0$ 取值 $-1/2$，负偶整数都是单零点；对非主本原 Dirichlet 特征 $chi$，$L(chi, 0) = 0$ 当且仅当 $chi$ 为偶特征，此时零点是一阶的。

#theorem[Perron–Riesz 反演公式][设 $r >= 1$，$c > 0$，$x > 0$，且 $sum_n norm(u(n)) n^(-c) < infinity$。则
$ sum_(n <= x) u(n) (1 - n/x)^r = 1/(2 pi i) integral_(c - i infinity)^(c + i infinity) (sum_(n=1)^infinity u(n) n^(-s)) x^s / (product_(j=0)^r (s+j)) dif s . $
若该 Dirichlet 级数亚纯延拓到带域 $b <= "Re"(s) <= c$，则积分可平移到竖线 $"Re"(s) = b$，并得到由极点留数与水平边贡献组成的显式误差界。]
#proof[先对单个幂函数证明标量核恒等式，再以绝对收敛的 Dirichlet 级数作线性组合；围道平移的误差界来自对矩形四边的积分估计。]

把它用于 $zeta$ 的对数导数并把围道推到左半平面，得到 Ingham 的积分显式公式：对 $x > 1$，
$ integral_0^x psi(t) dif t = x^2/2 - "Re" sum_rho x^(rho+1)/(rho(rho+1)) - x op("log")(2 pi) + dots . $

#theorem[Ikehara–Delange 定理][设 $a_n >= 0$，$alpha > 0$，$w > 0$，且 Dirichlet 级数在 $"Re"(s) > alpha$ 上等于 $g(s)/(s-alpha)^w + h(s)$，其中 $g, h$ 在闭半平面 $"Re"(s) >= alpha$ 的邻域内解析。则
$ sum_(n <= x) a_n = g(alpha)/(alpha Gamma(w)) x^alpha (op("log") x)^(w-1) + o(x^alpha (op("log") x)^(w-1)) . $]
#proof[借助 Mellin–Laplace 恒等式把 Dirichlet 级数写成 Laplace 变换，再应用带解析余项的 Ikehara–Delange 定理；系数的非负性用于控制余项。]

边界上的收敛性有一批精确结果。对非平凡的 Dirichlet 特征，$sum_(n>=1) chi(n) mu(n) n^(-s) = L(chi, s)^(-1)$ 在 $"Re"(s) >= 1$ 上全纯，其按序部分和在 $s = 1$ 处收敛到 $L(chi, 1)^(-1)$；主特征的情形以及 $sum_(n<=K) mu(n)/n$ 的极限都是 $0$。按特征的奇偶性把这些和分解到模 $n$ 的剩余类上，并与 $pi cot(pi u/n)$ 的有限 Fourier 展开配对，得到权 $1$ 的双线性正交关系；权 $r >= 2$ 时相应级数绝对收敛，关系化为 $2(delta_(u,v) + (-1)^r delta_(u,-v))$。Ramanujan 和 $c_N(a)$ 的两个 Dirichlet 级数分别为 $sum_N c_N(a) N^(-s) = sigma_(1-s)(abs(a))/zeta(s)$（$a != 0$）与 $sum_n c_N(n) n^(-s) = zeta(s) sum_(d divides N) mu(N/d) d^(1-s)$，绝对收敛横坐标都是 $1$；当 $N >= 2$ 时后者可延拓为整函数，在 $s = 1$ 处按序收敛到 $-Lambda(N)$。

估计方面，Weyl 差分法给出临界线上的次凸界 $abs(zeta(1/2 + i t)) <= C (abs(t)+2)^(1/6) op("log")(abs(t)+2)$；素数幂模上本原特征的部分和 $sum_(N < n <= M) chi(n) n^(-i t)$ 有 Korobov–Vinogradov 型界。Gallagher 的混合乘法大筛给出 Dirichlet 多项式的特征平均二阶矩的界，其离散形式适用于虚部 $1$-分离的复指数，并导出除数有界系数的大值估计。其余工具还包括非负函数 Mellin 变换的 Landau 定理、开矩形上全纯函数的原函数定理、振荡 Dirichlet 级数的分部求和延拓，以及 Selberg 积分辐角函数 $S_1(t) = integral_0^t S(u) dif u$ 的连续性与 Backlund 界。

最后，Riemann 假设在本节中被无条件地证明：完备 zeta 函数的零点全部位于临界线 $"Re"(s) = 1/2$ 上，等价地，$zeta(s)$ 在 $"Re"(s) > 1/2$ 上不为零。结合积分显式公式，这给出加权 von Mangoldt 和、Gauss 核平滑的 Chebyshev 误差与素数 Euler 乘积对数的 Mertens 型渐近，例如 $psi(x) - theta(x) = sqrt(x) + O(sqrt(x)/op("log") x)$。

== 黎曼 zeta 函数的 Mellin 恒等式与比值猜想

设 $zeta(s)$ 为黎曼 zeta 函数，并记 $zeta_1(s) = (s - 1) zeta(s)$。它在 $s = 1$ 处的奇点可去，延拓后是整函数，且 $zeta_1(1) = 1$。本节先收集 $zeta_1$ 的 Mellin 变换与 Dirichlet 级数恒等式，再叙述左半平面上的零点与增长估计，最后给出 Conrey 与 Snaith 的二比二 zeta 比值猜想。

#lemma[Mellin 变换与分部积分][
设 $X_1 > 1$。若 $g : bb(R) -> bb(R)$ 在 $(1, X_1]$ 上有界可测，则
$ s mapsto integral_1^{X_1} g(t) t^{-s} dif t $
是整函数；若 $g$ 在 $(X_1, infinity)$ 上有界可测，则在 $"Re" s > 1$ 处可以在积分号下求导。又当 $"Re" s > 1$ 时，
$ (s - 1) integral_{X_1}^{infinity} log(log t) t^{-s} dif t = X_1^{1-s} log(log X_1) + integral_{X_1}^{infinity} (log t)^{-1} t^{-s} dif t. $
此外，若 $X_1 >= 10$ 且在 $(X_1, infinity)$ 上有 $abs(h(t)) <= B / log t$，则
$ lim_(sigma -> 1^+) (sigma - 1) integral_{X_1}^{infinity} h(t) t^{-sigma} dif t = 0. $
]

#proof[
在有限区间上，被积函数对 $s$ 是整函数，且对 $s$ 的局部变化一致有界，故求导可与积分交换；在无穷区间上，$t^{-"Re" s} (log t)^k$ 的可积性给出同样的结论。分部积分后的边界项在无穷远处消失，而衰减式的证明把积分拆成 $log t$ 的若干个倍区间，在每个区间上用 $abs(h(t)) <= B / log t$ 估计，再令 $sigma -> 1$。
]

#theorem[Dirichlet 级数与对数导数][
记 $L(s)$ 为以主特征的对数 Euler 系数为系数的 Dirichlet 级数，$Lambda(t)$ 为 von Mangoldt 函数的对数部分和，$psi(t)$ 为 Chebyshev 函数。则当 $"Re" s > 1$ 时，
$ L(s) = (s - 1) integral_1^{infinity} Lambda(t) t^{-s} dif t, quad L'(s) = - frac(1, s - 1) + frac(zeta_1'(s), zeta_1(s)), $
并且
$ integral_1^{infinity} (psi(t) - t) t^{-(s+1)} dif t = - frac(1, s) lr(( frac(zeta_1'(s), zeta_1(s)) + 1 )). $
]

#proof[
把 Dirichlet 级数逐项积分并与 $Lambda(t)$ 的定义比较，即得第一式。对它求导并与 $zeta_1$ 的对数导数相减，余下的部分正是第三式中的积分。
]

上述恒等式之后还要用到两个一般事实。其一，若开轴平行矩形 $R$ 上的两个函数在 $R$ 上导数相同，并在某点 $z_0 in R$ 取值相同，则它们在 $R$ 上处处相等。其二是一个局部奇点矛盾：若整函数 $f$ 在非零点 $rho_0$ 处有零点而在其附近不恒为零，则把 $f$、$f'$、$f''$ 与辅助函数 $J$ 所满足的恒等式在 $rho_0$ 附近展开为幂级数，会得到奇点与整性的矛盾。此外，对任意 $b > 0$ 存在 $epsilon > 0$，使 $zeta_1$ 在
$ lr(\{ s in bb(C) | b < "Re" s < 2, abs("Im" s) < epsilon \}) $
内没有零点；这是 $[b, 2]$ 上紧性的直接推论。矩形唯一性用来把不同区域上分别得到的表达式拼接起来，局部奇点矛盾则保证所构造的辅助函数不会在非零点处产生新的奇性，二者合起来是研究 $zeta_1$ 的标准工具。

#theorem[左半平面的零点与增长][
在左半平面 $"Re" s <= 0$ 上，$zeta(s)$ 的零点恰为负偶数处的平凡零点。函数在 $s = 1$ 处有单极点，对数导数在每个零点与极点处的留数等于相应的阶数。进一步，在半整数竖直线上且远离实轴处有
$ - frac(zeta'(s), zeta(s)) = O(log(norm(s) + 4)). $
]

#proof[
前半部分由函数方程与 gamma 因子在负整数处的行为得到，非平凡零点因此只能落在临界带内。对数导数的估计则把 $zeta$ 的函数方程与 Euler 乘积给出的右半平面估计搬到左半平面，再用半整数这一条件避开零点。
]

#definition[比值 Euler 乘积][
对复数 $alpha, beta, gamma, delta$ 与素数 $p$，令
$ A_p(alpha, beta, gamma, delta) = frac((1 - p^{-1-gamma-delta})(1 - p^{-1-beta-gamma} - p^{-1-alpha-delta} + p^{-1-gamma-delta}), (1 - p^{-1-beta-gamma})(1 - p^{-1-alpha-delta})), $
并定义
$ cal(A)(alpha, beta, gamma, delta) = product_(p) A_p(alpha, beta, gamma, delta). $
在对角情形 $beta = delta = b$、$gamma = a$ 下，只要 $"Re"(1 + alpha + b) > 0$ 且 $"Re"(1 + a + b) > 0$，每个局部因子都等于 $1$。
]

#definition[显式主因子][
令 $eta(s) = frac(s - 1, zeta_1(s))$，它是 $1 / zeta(s)$ 越过 $s = 1$ 的单极点后的解析延拓。显式主因子定义为
$ cal(Y)(alpha, beta, gamma, delta) = zeta(1 + alpha + beta) zeta(1 + gamma + delta) eta(1 + alpha + delta) eta(1 + beta + gamma) cal(A)(alpha, beta, gamma, delta), $
其中 $1 + alpha + delta = 1$ 或 $1 + beta + gamma = 1$ 处的可去奇点按解析延拓取值。
]

#remark[受限一致二比二比值猜想][
对实数 $t$ 令
$ W(t) = frac(zeta(1/2 + alpha + i t) zeta(1/2 + beta - i t), zeta(1/2 + gamma + i t) zeta(1/2 + delta - i t)). $
Conrey 与 Snaith 的猜想（带实参数 $theta, nu$ 的受限一致形式）断言：对任意 $epsilon > 0$，存在常数 $C > 0$ 与 $U_0 >= 1$，使得当 $U >= U_0$ 且 $alpha, beta, gamma, delta$ 的实部都落在 $lr([3/64, 5/64])$ 内时，$W$ 在 $lr([-U, U])$ 上的积分由显式主因子 $cal(Y)(alpha, beta, gamma, delta)$ 乘以相应的模型积分给出，误差由 $U$ 的幂次控制，且常数对参数一致。该猜想至今未被证明。
]

== Barnes zeta 函数、Beurling 广义素数与 Dirichlet beta、eta 函数

设 $iota$ 为有限指标集，$omega : iota -> bb(R)$ 为频率族，$a in bb(C)$，并记
$ a^* = a - sum_(omega_i < 0) omega_i $ 与钥匙孔半径
$ r_omega = pi / (sum_i abs(omega_i) + 1) $。
生成核 $ K_omega (a, t) = e^(-a t) / product_i (1 - e^(-omega_i t)) $ 在右半平面之外以及以原点为心的去心小圆盘上全纯，在正实轴上按 $a^*$ 的实部指数衰减。

#definition[Barnes zeta 函数][
  设 $cal(C)_r$ 为绕正实轴、缺口半径为 $r$ 的钥匙孔围道。定义
  $ zeta_iota (s, a | omega) = frac(i Gamma(1 - s), 2 pi) integral.cont_(cal(C)_(r_omega)) z^(s - 1) K_omega (a, z) dif z $。
]

若每个 $omega_i != 0$ 且 $"Re" a^* > 0$，则右端与半径的选取无关；这一半径不变性由圆环上的微积分基本定理与 Fubini 定理得到。

#theorem[Barnes zeta 的解析性与级数表示][
  在上述条件下，$s |-> zeta_iota (s, a | omega)$ 在去掉正整数集 $bb(Z)_(>= 1)$ 的复平面上全纯；若所有 $omega_i > 0$ 且 $"Re" s > op("card") iota$，则
  $ zeta_iota (s, a | omega) = sum_(n in bb(N)^iota) (a + sum_i n_i omega_i)^(-s) $。
]

#proof[
  射线积分的绝对收敛由核的指数衰减给出，对 $s$ 在积分号下求导即得全纯性；多重级数表示则由核按几何级数展开后逐项积分得到。
]

在非正整数 $-m$ 处，$zeta_iota (-m, a | omega)$ 是 $a$ 的加权 Nörlund–Bernoulli 多项式；把一部分频率换成相反数可得反射公式，例如单位频率时
$ zeta_d (-m, d - a | bold(1)_d) = (-1)^(d + m) zeta_d (-m, a | bold(1)_d) $。
一维单位频率的 Barnes zeta 与 Hurwitz zeta 函数一致，且
$ partial_s zeta_1 (0, a | 1) = log Gamma(a) - frac(1, 2) log(2 pi) $。

#definition[Beurling 素数集][
  子集 $P subset bb(R)$ 称为 Beurling 素数集，若其元素均大于 $1$，且每个区间 $(1, x]$ 只含有限多个 $P$ 中的元素。它生成的乘法子幺半群 $bb(N)_P = lr(chevron.l P chevron.r)$ 的元素称为 Beurling 整数。
]

Beurling 整数有唯一素因子分解：$e |-> product_(p in P) p^(e(p))$ 是从 $P$ 上有限支撑的自然数值函数到 $bb(N)_P$ 的乘法同构。非空时 $bb(N)_P$ 有唯一的严格递增枚举 $(nu_n)$，计数函数为 $pi_P (x) = op("card"){p in P : p <= x}$ 与 $N_P (x) = op("card"){nu in bb(N)_P : nu <= x}$；普通素数给出的枚举是 $nu_n = n + 1$。丢番图逼近方面，指数 $r > 0$ 称为 $x$ 的 Beurling 逼近指数，若只有有限多对 $mu, nu in bb(N)_P$ 满足 $abs(x - mu / nu) < nu^(-r)$；其下确界 $mu_P (x)$ 关于 $P$ 单调，在 Beurling 有理数处为 $+infinity$，在负数处为 $0$。

对非负、严格递增且趋于 $+infinity$ 的频率序列 $lambda$ 与复系数 $a_n$，考虑广义 Dirichlet 级数 $sum_n a_n e^(-lambda_n s)$。由 Abel 分部求和，若级数在 $s_0$ 处收敛，则在 $"Re" s > "Re" s_0$ 上局部一致收敛，故和函数在收敛横坐标 $sigma_c$ 的右侧全纯，并且
$ sigma_c (lambda, a) <= sigma_u (lambda, a) <= sigma_a (lambda, a) $，
系数非负时 $sigma_c = sigma_a$。频率间隙条件形成层级
$ "Bohr" => "Landau" => "Bayart" $，
其中 Bohr 条件为 $lambda_(n + 1) - lambda_n >= c_1 e^(-c_2 lambda_(n + 1))$；序列 $lambda_n = sqrt(log(n + 3))$ 满足 Landau 条件而不满足 Bohr 条件。

#theorem[Bohr 定理][
  设 $lambda$ 满足 Bohr 间隙条件。若广义 Dirichlet 级数可全纯延拓为半平面 $"Re" s > theta$ 上的有界函数 $F$，则其部分和在每个更靠右的闭半平面上一致收敛于 $F$，特别地 $sigma_u (lambda, a) <= theta$。
]

#proof[
  用高斯平滑的 Perron 反演核截取部分和；Bohr 条件使核的误差项可求和，从而把解析延拓的边界行为传回部分和。
]

#theorem[Beurling zeta 的 Euler 乘积][
  设 $P$ 为 Beurling 素数集，$sigma_c (zeta_P)$ 为级数 $sum_(nu in bb(N)_P) nu^(-sigma)$ 的收敛横坐标。则当 $"Re" s > sigma_c (zeta_P)$ 时
  $ zeta_P (s) = sum_(nu in bb(N)_P) nu^(-s) = product_(p in P) (1 - p^(-s))^(-1) != 0 $，
  且 $zeta_P (s)^(-1) = sum_(nu in bb(N)_P) mu_P (nu) nu^(-s)$，其中 $mu_P$ 为 Beurling Möbius 函数。
]

#proof[
  乘积展开由唯一素因子分解给出，绝对收敛则由素数级数 $sum_(p in P) norm(p^(-s))$ 的可和性保证。
]

删去有限多个素数 $S$ 相当于把 $zeta_P$ 乘以 $product_(p in S) (1 - p^(-s))$。若枚举满足多项式间隙 $nu_(n + 1) - nu_n >= c_1 nu_(n + 1)^(-C)$，则 $sigma_c (zeta_P) <= max(C, 0) + 1$；普通素数的情形给出 $sigma_c = 1$ 与 $zeta_(P_"ord") (s) = zeta(s)$。

#theorem[Dirichlet beta 函数][
  设 $chi_4$ 为模 $4$ 的非主奇二次特征。则 $beta(s) = L(s, chi_4)$ 是整函数，满足 $beta(bar(s)) = bar(beta(s))$ 与 $beta(-2n - 1) = 0$；当 $"Re" s > 0$ 时
  $ beta(s) = sum_(n = 0)^infinity frac((-1)^n, (2n + 1)^s) $，
  且 $beta(1) = pi / 4$，$beta(2k + 1) = frac((-1)^k E_(2k) pi^(2k + 1), 2^(2k + 2) (2k)!)$。
]

#proof[
  配对项满足 $norm((4k + 1)^(-s) - (4k + 3)^(-s)) <= 2 norm(s) / (4k + 1)^("Re" s + 1)$，故配对级数在右半平面上一致收敛，由此从 $"Re" s > 1$ 解析延拓；奇整数值公式来自 $B_(2k + 1) (1 / 4) = -frac(2k + 1, 2^(4k + 2)) E_(2k)$。
]

特别地 $beta(3) = pi^3 / 32$，而 $beta(2) = G = "Im" "Li"_2 (i)$ 是 Catalan 常数；对任意 $sigma > 0$ 有 $"Re" beta(sigma) > 0$。

#theorem[Dirichlet eta 函数][
  令 $eta(s) = (1 - 2^(1 - s)) zeta(s)$（$s != 1$）且 $eta(1) = log 2$。则 $eta$ 是整函数，在直线 $"Re" s = 1$ 之外与 $zeta$ 有相同的零点，而在该直线上其零点恰为 $s_k = 1 + frac(2 pi i k, log 2)$（$k != 0$）；并且当 $"Re" s > 0$、$x > 0$ 时
  $ integral_0^infinity frac(t^(s - 1), e^(x t) + 1) dif t = x^(-s) Gamma(s) eta(s) $。
]

#proof[
  因子 $1 - 2^(1 - s)$ 在 $s = 1$ 处的单零点抵消了 $zeta$ 的单极点；Mellin 恒等式由展开 $1 / (e^t + 1) = sum_n (-1)^(n - 1) e^(-n t)$ 后逐项积分得到。
]

在非正整数处 $eta(-n) = (2^(n + 1) - 1) frac(B'_(n + 1), n + 1)$，例如 $eta(-1) = 1 / 4$、$eta(-3) = -1 / 8$；导数满足 $eta'(s) = (log 2) 2^(1 - s) zeta(s) + (1 - 2^(1 - s)) zeta'(s)$。对实 $s > 0$，尾级数 $eta_n (s) = sum_(k >= n) (-1)^(k + 1) k^(-s)$ 的符号为 $(-1)^(n + 1)$。最后，$0 < sigma < 1$ 时 $zeta(sigma) < 0$，结合 Landau 振荡定理可知 Liouville 部分和 $sum_(n <= N) lambda(n) / sqrt(n)$ 不可能最终非负。

== Hurwitz zeta 函数、素数 zeta 函数与 Klingen–Siegel 定理

Hurwitz zeta 函数 $zeta(s, x)$ 是 Riemann zeta 函数 $zeta(s) = zeta(s, 1)$ 沿参数平移得到的推广，它在 $s = 1$ 之外全纯。其最基本的对称性是 Gauss 乘法公式。

#theorem[Gauss 乘法公式][设 $k >= 1$，$x in [0, 1/k]$，$s != 1$。则
$ sum_(j=0)^(k-1) zeta(s, x + j/k) = k^s zeta(s, k x). $
取 $x = 1/k$ 得分配公式 $sum_(n=1)^k zeta(s, n/k) = k^s zeta(s)$；$k = 2$ 时为倍角公式 $zeta(s, x) + zeta(s, x + 1/2) = 2^s zeta(s, 2x)$。该公式在极点 $s = 1$ 处失效：正则化取值满足 $zeta(1, 1/2) = zeta(1) + 2 log 2$，因此乘法公式在 $s = 1$ 处是尖锐的。]

#proof[把各个 $zeta(s, x + j/k)$ 的 Dirichlet 级数按模 $k$ 的剩余类重新分组，在 $op("Re")(s) > 1$ 上逐项比较即得恒等式，再由解析延拓推广到 $s != 1$。]

有理位移处的特例为
$ zeta(s, 1/2) = (2^s - 1) zeta(s), quad zeta(s, 1/3) + zeta(s, 2/3) = (3^s - 1) zeta(s), $
$ zeta(s, 1/4) + zeta(s, 3/4) = (4^s - 2^s) zeta(s), quad zeta(s, 1/6) + zeta(s, 5/6) = (6^s - 3^s - 2^s + 1) zeta(s). $
偶数权 Hurwitz zeta 函数的相应特例及其变体同样成立。

实变量方面，记 $zeta(s) = op("Re") zeta_(bb(C))(s)$（$s in bb(R)$）。它满足 $zeta(0) = -1/2$，在负偶整数处取零，且 $zeta(2) = pi^2/6$。当 $s > 1$ 时有 $zeta(s) = sum_(n=1)^infinity n^(-s)$，并且可以逐项求导。

#lemma[][对 $s > 1$ 与 $m in bb(N)$，
$ zeta^((m))(s) = (-1)^m sum_(n=1)^infinity (log n)^m n^(-s). $
因此 $zeta$ 在 $(1, infinity)$ 上实解析且严格递减，并且 $lim_(s -> 1^+) zeta(s) = infinity$，$lim_(s -> infinity) zeta(s) = 1$。]

#proof[在 $s > 1$ 上级数绝对收敛且其各阶导数级数一致收敛，故可逐项求导；单调性与两个极限由正项级数的逐项比较得到。]

据此定义负对数导数 $L(s) = -zeta'(s)/zeta(s)$ 与 Zipf Fisher 信息 $I(s) = zeta''(s)/zeta(s) - (zeta'(s)/zeta(s))^2$。

#theorem[][对 $s > 1$，
$ L(s) = frac(sum_(n=1)^infinity (log n) n^(-s), zeta(s)) > 0, quad I(s) = frac(1, zeta(s)) sum_(n=1)^infinity (log n - L(s))^2 n^(-s) > 0, $
且 $L'(s) = -I(s)$。于是 $L$ 在 $(1, infinity)$ 上严格递减且实解析，$lim_(s -> 1^+) L(s) = infinity$，$lim_(s -> infinity) L(s) = 0$；$I$ 亦实解析，其导数是 $log n$ 在 Zipf 分布下的三阶中心矩的相反数。]

#proof[两个级数表示由上一引理对 $m = 1, 2$ 代入并整理得到；$I(s)$ 是 $log n$ 在概率分布 $n^(-s)/zeta(s)$ 下的方差，故为正，由此 $L$ 严格递减。]

由于 $L$ 从 $infinity$ 严格递减到 $0$，对每个 $y > 0$ 存在唯一的 $s(y) > 1$ 使 $L(s(y)) = y$。反函数 $y mapsto s(y)$ 在 $(0, infinity)$ 上连续、严格递减且实解析，其导数为 $-1/I(s(y))$，并且 $lim_(y -> 0^+) s(y) = infinity$，$lim_(y -> infinity) s(y) = 1$；例如 $L(2) < 4$。

素数 zeta 函数定义为 $P(s) = sum_p p^(-s)$，其中 $p$ 遍历全体素数；实变量版本记作 $P_(bb(R))(s) = sum_p p^(-s)$。

#theorem[素数 zeta 函数的收敛与比较][级数 $sum_p p^(-s)$ 可和当且仅当 $op("Re")(s) > 1$，在收敛半平面之外按不可和级数的约定取 $0$。对实数 $s$，$P_(bb(R))(s) = op("Re") P(s) >= 0$；在 $(1, infinity)$ 上 $P_(bb(R))$ 严格递减，且 $0 < P_(bb(R))(s) < zeta(s) - 1$，特别地 $1/4 < P_(bb(R))(2) < zeta(2) - 1$。]

#proof[与 $sum_n n^(-s)$ 比较给出收敛范围；上界来自 $zeta(s) - 1 = sum_(n >= 2) n^(-s)$ 中素数项的子级数，下界由前若干个素数的贡献给出。]

为研究 $P$ 的解析延拓，引入高次幂尾级数 $T(s) = sum_(m=2)^infinity P(m s)/m$ 与其交错变体 $T_"alt"(s) = sum_(m=2)^infinity (-1)^m P(m s)/m$，二者在 $op("Re")(s) > 1/2$ 上无条件收敛。

#proposition[][对 $op("Re")(s) > 1/2$，
$ exp(T(s) + T_"alt"(s)) = zeta(2s); $
对 $op("Re")(s) > 1$，
$ exp(P(s) + T(s)) = zeta(s), quad exp(-P(s) + T_"alt"(s)) = frac(zeta(2s), zeta(s)). $
此外，在 $op("Re")(s) > 1$ 上验证了素数 zeta 函数的指数积分极限，其极限常数为 $P(s)$。]

#proof[对 Euler 乘积取对数得 $log zeta(s) = sum_(m=1)^infinity P(m s)/m$，按 $m$ 的奇偶分拆即得各恒等式。]

形式幂级数方面，设 $R$ 为半环。称 $f$ 是稀疏的，若其系数为零的指标集具有渐近自然密度 $1$，等价地其系数支撑具有密度 $0$。正平方级数 $sum_(x=1)^infinity X^(x^2)$ 是稀疏的，而几何级数不是。

#definition[移位形式 Lambert 级数][给定 $a_m in R$ 与 $s(m) in bb(N)$，移位形式 Lambert 级数 $sum_(m=1)^infinity a_m X^(s(m))/(1 - X^m)$ 按系数定义：其 $n$ 次系数是满足 $1 <= m <= n$ 且 $m divides n - s(m)$ 的那些 $a_m$ 之和。当 $m <= s(m)$ 时，有限部分和的系数在次数充分大时已经稳定，故它也是系数拓扑下的无穷和。]

#theorem[Euler 的 Lambert 级数恒等式][对任意半环 $R$，经典 Lambert 级数 $sum_(m=1)^infinity a_m X^m/(1 - X^m)$ 的 $n$ 次系数等于 $sum_(d divides n) a_d$。特别地，
$ sum_(m=1)^infinity phi.alt(m) X^m/(1 - X^m) = X (sum_(n=0)^infinity X^n)^2, $
其 $n$ 次系数等于 $n$。]

#proof[展开 $(1 - X^m)^(-1) = sum_(k >= 0) X^(m k)$ 并按 $X^n$ 收集项；后一结论由 Euler 的除数求和恒等式得到。]

最后设 $K$ 为全实数域，$[K : bb(Q)] = d$，$cal(O)_K$ 为其整数环，$I$ 为非零分式理想。Hecke 正则化的 Hilbert Eisenstein 级数
$ G_(m, I)(tau, s) = (op("Im") tau)^(s d) sum_(p) E_(m, I)(tau, s; p) $
按 $cal(O)_K^times$ 在 $I without \{0\}$ 中的轨道求和，并且对每个 $m >= 1$ 与 $gamma in "SL"(2, bb(Z))$ 在权 $2 m d$ 的 slash 作用下不变。其 Fourier 展开依赖三类分析工具：一维 Hecke 核
$ K_(m, s)(eta) = integral_(v in bb(R)) (v + i)^(-2m) (v^2 + 1)^(-s) e^(-2 pi i eta v) dif v $
及其零频消失估计；由单位锥代表元给出的一致下界 $c_K abs(N(x))^(1/d) <= abs((u x)_w)$；以及整理想的因子个数不超过其绝对范数这一计数界，它们共同保证理想格上乘积函数的受控 Poisson 求和公式成立。

#theorem[Klingen–Siegel 定理][设 $d >= 2$，$m >= 1$。对 $0 < s <= 1$，$N(I)^(2m) G_(m, I)(tau, s)$ 有精确的 Poisson 分解：零项、来自 $(c != 0, mu = 0)$ 的常数项，以及来自 $(c != 0, mu != 0)$ 的对偶格和。令 $s -> 0^+$，所得 Fourier 展开结合有理常数项判别法给出 Klingen–Siegel 定理，即该极限的常数项满足 Siegel 的有理性关系。]

#proof[按单位轨道分解后，对每个 $c$ 施行受控 Poisson 求和，把格和化为对偶格和，Hecke 核的 Fourier 恒等式给出各项的 Fourier 系数；$s -> 0^+$ 时非零频部分由核的消失估计控制，常数项则由有理常数项关系确定。]

== 实二次域的 Shintani 锥分解与锥 zeta 函数

设 $F$ 为实二次域，$sigma_1, sigma_2$ 为它的两个实嵌入。取单位 $epsilon in cal(O)_F^times$，使 $sigma_1(epsilon) > 1$ 且 $sigma_1(epsilon) sigma_2(epsilon) = 1$，以下把 $sigma_1(epsilon)$ 仍记作 $epsilon$。Shintani 锥分解在正象限中取出一块基本区域，使单位 $epsilon$ 的幂把正象限切成互不相交的锥。

#definition[Shintani 锥与边界射线][
对 $epsilon > 1$，由 $(1,1)$ 与 $(epsilon, epsilon^(-1))$ 张成的开锥为
$ C_epsilon = lr(\{ (l_1 + l_2 epsilon, l_1 + l_2 epsilon^(-1)) | l_1 > 0, l_2 > 0 \}) $，
其边界射线为 $D = lr(\{ (x, x) | x > 0 \})$。当 $epsilon > 1$ 时 $C_epsilon$ 与 $D$ 不相交，并且 $C_epsilon$ 可由一组显式不等式刻画。
]

#theorem[基本区域][
对 $bb(R)_+^2$ 中每一点 $p$，存在唯一的整数 $k$，使
$ (epsilon^k p_1, epsilon^(-k) p_2) in C_epsilon union D $。
]

#proof[
沿双曲线 $x y = p_1 p_2$ 移动时，$k$ 的取值使点依次穿过一串相邻的锥，而 $C_epsilon union D$ 恰为其中一个基本区间，唯一性由 $epsilon > 1$ 时该移动的单调性得到。
]

把上述分解搬到代数整数上。记 $C_1$ 为嵌入对落在 $C_epsilon$ 中的代数整数所成的集合，$C_2$ 为落在 $D$ 中的那些，并令 $C = C_1 union C_2$。则 $cal(O)_F$ 中全正元素在 $lr(chevron.l epsilon chevron.r)$ 作用下的每个轨道在 $C$ 中恰有一个代表元。为把 $C_1$ 与 $C_2$ 中的元素写成显式的格点参数，对正整数 $p$ 引入两个平移集：$R_1$ 由 $bb(Q) inter (0,1]$ 中的数对 $(r_1, r_2)$ 组成，满足 $r_1 + r_2 epsilon in (1/p) cal(O)_F$；$R_2$ 由满足 $r_3 in (1/p) cal(O)_F$ 的 $r_3 in bb(Q) inter (0,1]$ 组成。二者都是有限集。

#proposition[格点参数化][
映射 $((r_1, r_2), n_1, n_2) arrow.r.bar p((n_1 + r_1) + (n_2 + r_2) epsilon)$ 给出 $R_1 times bb(N) times bb(N)$ 到 $C_1$ 的双射；$R_2$ 给出 $C_2$ 的类似参数化。两者合起来，便得到全正代数整数的 $lr(chevron.l epsilon chevron.r)$ 轨道与这些格点参数之间的一一对应。
]

格点参数中的平移量正是下列两级数中的平移。

#definition[射线 zeta 级数与锥 zeta 级数][
对 $r > 0$，令
$ Z_(r)(s) = sum_(n=0)^infinity (n + r)^(-2 s) $；
对 $r_1, r_2 > 0$ 与 $epsilon > 1$，令
$ Z_(r_1, r_2, epsilon)(s) = sum_(m, n = 0)^infinity (m + r_1 + epsilon (n + r_2))^(-s) (m + r_1 + epsilon^(-1) (n + r_2))^(-s) $。
]

当 $r > 0$ 且 $op("Re") s > 1 slash 2$ 时第一级数绝对收敛，当 $r_1, r_2 > 0$、$epsilon > 1$ 且 $op("Re") s > 1$ 时第二级数绝对收敛；二者分别在各自半平面上全纯。

要把它们延拓到收敛半平面之外，需把级数写成 Mellin 积分。令
$ g(r, -u) = frac(u e^(-r u), 1 - e^(-u)) $，在 $u = 0$ 处取值为 $1$；又令
$ a(v) = epsilon v + epsilon^(-1) (1 - v) $，并置
$ K(v, u) = frac(g(r_1, -u) g(r_2, -a(v) u), a(v)) $。
射线情形的核减去一阶项 $1 - B_1(r) u$ 后，余项在 $r in [0,1]$、$u in [0,1]$ 上被 $u^2$ 控制。锥情形的核减去二次 Taylor 多项式
$ P_0(v) + P_1(v) u + P_2(v) u^2 $ 后，余项在 $v in [0,1]$、$u in [0, epsilon^(-1)]$ 上被 $C(epsilon) u^3$ 一致控制，其中
$ P_0(v) = a(v)^(-1) $，$ P_1(v) = -B_1(r_1) slash a(v) - B_1(r_2) $，
$ P_2(v) = B_2(r_1) slash (2 a(v)) + B_1(r_1) B_1(r_2) + B_2(r_2) a(v) slash 2 $。而在 $u >= epsilon^(-1)$ 上，核 $K$ 关于 $u$ 指数衰减。

#theorem[Mellin 延拓][
设 $r, r_1, r_2 in (0, 1]$，$epsilon > 1$。把上述核的 Mellin 积分分别在 $u = 1$（射线情形）与 $u = epsilon^(-1)$（锥情形）处分裂，并分别除以 $op("Gamma")(2 s)$ 与 $op("Gamma")(s)^2$，所得积分给出 $Z_(r)$ 与 $Z_(r_1, r_2, epsilon)$ 的延拓；射线延拓在 $op("Re") s > 0$ 上除 $s = 1 slash 2$ 外全纯，锥延拓除 $s = 1 slash 2$ 与 $s = 1$ 外全纯。
]

#proof[
二次与三次余项界使 $u = 0$ 附近的积分在 $op("Re") s > 0$ 上绝对收敛，指数衰减处理 $u -> infinity$ 的尾部；被减去的低阶项给出有限个有理项，其极点由积分与 $op("Gamma")$ 因子补足。
]

在原收敛半平面上，延拓与级数一致：当 $op("Re") s > 1 slash 2$ 时延拓等于 $Z_(r)(s)$，当 $op("Re") s > 1$ 时延拓等于 $Z_(r_1, r_2, epsilon)(s)$。证明只需在积分表示中交换求和与积分。

延拓在 $s = 0$ 处的行为由 Bernoulli 多项式的值给出。

#theorem[特殊值与极点][
设 $r, r_1, r_2 in (0, 1]$，$epsilon > 1$。记射线与锥的延拓分别为 $M_("ray")(r, s)$ 与 $M_("cone")(r_1, r_2, epsilon, s)$。则
$ lim_(s -> 0^+) M_("ray")(r, s) = -B_1(r) $，
$ lim_(s -> 0^+) M_("cone")(r_1, r_2, epsilon, s) = frac(B_2(r_1) + B_2(r_2), 4) (epsilon + epsilon^(-1)) + B_1(r_1) B_1(r_2) $。
此外 $M_("ray")(1, 2) = pi^4 slash 90$，与 $op("zeta")(4)$ 一致；对每个 $r in (0,1]$，当 $s -> (1 slash 2)^+$ 时 $abs(M_("ray")(r, s)) -> infinity$，故 $s = 1 slash 2$ 是真极点。
]

同一批结果还包含短区间上所需的解析估计。区间 $[-a, a]$ 上的一维 Sobolev 不等式用 $f$ 与 $f'$ 的 $L^2$ 范数控制 $C^1$ 函数 $f$ 的逐点大小；把它与带三角帽权的 Dirichlet 多项式的均方估计结合，再对 Euler–Maclaurin 余项与 $op("zeta")'(s)$ 应用 Cauchy 导数估计，即得 $op("zeta")(s)$ 减去其部分和的竖直平移 $L^2$ 界。这些估计构成 $op("Re") s = 1$ 上短区间 $L^1$ 渐近式上界一半的解析输入。

== Deligne 超 Kloosterman 和的界

设 $p$ 为素数，$bb(C)_p$ 为 $bb(Q)_p$ 的代数闭完备化。Artin–Hasse 指数级数
$ E_p(X) = op("exp")(sum_(m >= 0) X^(p^m) / p^m) $
的系数由递推 $k c_k = sum_(p^m <= k) c_(k - p^m)$ 唯一确定，并满足函数方程 $E_p(X)^p = op("exp")(p X) E_p(X^p)$。

#theorem[Artin–Hasse 级数的整性][
对每个素数 $p >= 2$，$E_p(X)$ 及其逆级数 $E_p(X)^(-1)$ 的全部系数都属于 $bb(Z)_((p))$，因而落在 $bb(C)_p$ 的赋值环中。
]
#proof[
对系数递推作归纳，并用 $p$-进赋值控制递推中出现的各 $p^m$ 项；逆级数的整性由同一递推的对偶形式得到。
]

Dwork 的分裂函数来自 Artin–Hasse 级数的一个根。取 $pi in bb(C)_p$ 使 $pi^(p-1) = -p$；在闭球 $norm(u - 1) <= p^(-1)$ 上，由 $pi$ 的各次幂构成的级数给出一个压缩自映射，其唯一不动点 $u^*$ 给出 $gamma = pi u^*$，满足 $sum_(m >= 0) gamma^(p^m) / p^m = 0$。相应的分裂函数 $theta^+(y)$ 满足
$ theta^+(y)^p = op("exp")(p gamma y) op("exp")(sum_(m >= 0) (gamma y)^(p^(m+1)) / p^m) $，
并且 $theta^+(1)^p = 1$ 而 $theta^+(1) != 1$；这给出 Teichmüller 提升与加性特征的构造。权指数 $b = 1/(p-1) + 1/4$ 与 $c = 3/(4(p-1))$ 决定了后文 Koszul 复形与 Frobenius 算子的收敛半径。

#definition[Dwork 过收敛空间][
设 $n >= 1$，$rho > 0$。Dwork 空间 $cal(D)_(p, n, rho)$ 是 $bb(C)_p$ 上由多元幂级数 $sum_v a_v x^v$ 构成的 Banach 代数，其条件为 $norm(a_v) p^(rho sum_j v_j) -> 0$，其中 $v$ 遍历 $n$ 重指标。
]

在 $n = m + 1$ 维时，以 $cal(D)_(p, m+1, rho)$ 为系数构造 Koszul 复形，其第 $r$ 次微分为 $r$-形式上的 Koszul 微分，并满足 $d_(r+1) d_r = 0$。对符号 $s in bb(Z)^times$ 作扭曲后，相对算子为 $D_(i,s) - D_(m,s)$，首选同伦与余项的复合满足压缩估计 $norm(d_R s_L) <= p^(-1/4) < 1$，于是超度量 Neumann 级数给出同伦算子以及到上同调的投影。由此定义 Frobenius 矩阵 $A_p^s(t)$ 与 $A_q^s(t)$。

#theorem[Dwork 迹公式][
设 $d, r >= 1$，$s in bb(Z)^times$。Frobenius 矩阵 $A_(p^(d r))^s(t)$ 在 Teichmüller 提升 $t_0$ 处的迹，等于 $(-1)^m$ 乘以 $bb(F)_(p^(d r))$ 上 $(m+1)$ 维超 Kloosterman 和。
]
#proof[
把 Frobenius 算子按 Koszul 上同调的循环基展开，再用分裂函数在 Teichmüller 纤维上的取值展开迹；余项由压缩估计控制。
]

解析方面需要加权 $c_0$ Banach 空间上的核算子理论。核算子的第 $m$ 个 Fredholm 系数为 $(-1)^m$ 乘以所有 $m$ 阶主子式之和，所得的 $op("det")(1 - T u)$ 是 $p$-进整幂级数，并可由有限秩截断逼近。整幂级数在非零点 $z$ 处可被 $1 - z^(-1) X$ 整除，零点重数唯一，并在重标度下严格增加。

#theorem[Serre–Riesz 谱定理][
设 $u$ 为加权 $c_0$ Banach 空间上的核算子。若 $op("det")(1 - z u) = 0$ 且 $z != 0$，则 $z^(-1)$ 是 $u$ 的特征值。
]

代数方面使用 Picard–Vessiot 理论。设 $(L, D)$ 为特征零的微分域，常数域 $K$ 代数闭。Picard–Vessiot 代数由基本矩阵的元素 $Z_(i j) = sum_k Phi^(-1)_(i k) times.o_L Phi_(k j)$ 生成，它带有典范的交换 Hopf 代数结构，其 $K$-点群与微分 Galois 群典范同构。对被其分裂的微分模 $(M, nabla)$，解空间 $V(M) = op("ker")(nabla_E)$ 上有 Galois 作用，且微分于模与不变子空间一一对应。

#theorem[微分半单性的 Galois 判别][
设 $(M, nabla)$ 为被 Picard–Vessiot 域分裂的有限维微分模。则 $M$ 微分半单，当且仅当 $V(M)$ 上的微分 Galois 群表示半单。
]
#proof[
不变子空间与微分子模的对应把不变补空间翻译为微分直和分解；反向由表示的完全可约性得到。
]

作为其推论，半单微分模对直和、微分子模、张量积与对偶封闭。另一条代数线索是幂零 Jordan 块的 $frak("sl")_2$ 纯性，它与张量矩阵代数的乘法性、迹与转置恒等式一起控制了 Dwork 联络的残余。

最后，Borel–Dwork 判别法以 Hankel 行列式刻画幂级数的有理性：Hankel 行列式最终为零的序列对应有理幂级数。有限域模型给出 $bb(F)_(p^(d m))$ 的典范实现，以及 $2k$ 次矩的精确整性。

#theorem[Deligne 界][
设 $q$ 为素数幂，$n >= 1$。对每个 $a in bb(F)_q^times$，$n$ 维超 Kloosterman 和的绝对值被 $q^(n/2)$ 乘以一个只依赖于 $n$ 的常数控制；经典界为 $(n+1) q^(n/2)$。
]
#proof[
Dwork 联络的 Koszul 上同调由压缩同伦给出，其 Frobenius 矩阵的迹由迹公式等同于超 Kloosterman 和，$n = 1$ 的情形直接计算。联络的微分半单性来自幂零块的纯性与张量积的半单性，因而 Frobenius 作用是纯的；结合 Borel–Dwork 有理性与整幂级数零点重数的估计即得所述界。
]

== 微分模、Picard–Vessiot 理论与 Dwork 纯性的刚性

设 $K$ 为特征零的代数闭域，$L$ 为其上的域，带有 $K$-导子 $D$，并设 $K$ 恰为 $(L, D)$ 的常数域，即 $D x = 0$ 时必有 $x in K$。系数在 $L$ 中的线性微分方程组 $D(Y) = A Y$（$A$ 为 $n$ 阶方阵）的代数理论以微分模为基本对象。

#definition[微分模][设 $M$ 为 $L$-模。$M$ 上的联络是加性算子 $nabla : M -> M$，满足 Leibniz 法则
$ nabla (f m) = D(f) m + f nabla m . $
若每个微分子模都有微分补模，则称 $M$ 是微分半单的。]

微分模对子模、商模、直和与张量积封闭，张量积上的联络由 $nabla (m_1 times.o m_2) = nabla m_1 times.o m_2 + m_1 times.o nabla m_2$ 给出。微分半单性对同构与直和封闭；它与 Lie 代数表示的完全可约性相配合，是后文纯性刚性的代数来源。

方程组 $D(Y) = A Y$ 的 Picard–Vessiot 环是含有基本矩阵 $Phi$（满足 $D Phi = A Phi$）的微分 $L$-代数，其常数域仍为 $K$；记其分式域为 $F$。

#theorem[微分 Galois 群与固定域定理][微分 Galois 群 $G$ 是上述 Picard–Vessiot 环的微分 $L$-代数自同构群。由 $sigma(Phi) = Phi C(sigma)$ 得到忠实表示
$ G arrow.r.hook op("GL")_n(K) , $
每个 $sigma in G$ 延拓为 $F$ 的 $L$-代数自同构，且 $F$ 中被 $G$ 固定的部分恰为 $L$。]

#proof[特征零域上的有限生成整环 $R$ 满足 $R times.o_L R$ 既约，由此 $G$ 的作用可线性化；基本矩阵的线性无关性给出表示的忠实性，固定域的等式则由 $F$ 由基本矩阵的元素生成推出。]

#lemma[Weyl 完全可约性][设 $frak(g)$ 为特征零域上的半单 Lie 代数，$M$ 为有限维 $frak(g)$-模。则 $M$ 完全可约：每个子模都有补模，等价地，$M$ 由不可约子模生成。若 $M$ 与 $N$ 完全可约，则 $M times.o N$ 亦完全可约。]

#proof[对维数作归纳：取极小非零子模，构造与它相补的不变子模，再对商模重复上述步骤；张量积情形则由不可约分解与中心作用的同时对角化得到。]

中心在模上的作用可同时对角化这一条件在张量积下保持，因而与完全可约性一起刻画了所需的张量积半单性。

#definition[带权 $c_0$ 空间与 Tate 圆盘代数][设 $p$ 为素数，$I$ 为指标集，$w : I -> bb(R)_(>0)$ 为权。带权 $c_0$ 空间由满足 $norm(f_i) w_i -> 0$（沿余有限滤子）的函数 $f : I -> bb(C)_p$ 组成，它是超度量 Banach 空间，坐标向量构成无条件 Schauder 基。半径 $r > 0$ 的 Tate 圆盘代数 $cal(T)_r$ 由满足 $norm(a_k) r^k -> 0$ 的级数 $sum_k a_k T^k$ 组成。]

超度量 Neumann 级数给出：若算子的幂趋于零，则恒等算子与它之差可逆。$cal(T)_r$ 上有 Weierstrass 除法与分解：每个非零元可写成 $f = u P$，其中 $u$ 为单位而 $P$ 为 Weierstrass 多项式，其次数称为 Weierstrass 次数；$f$ 为单位当且仅当该次数为零。系数的下移与低次截断是连续线性算子；当 $r > 1$ 时相应的 Laurent 环带代数由双向级数给出，留数幂零的微分方程的正则性也在此建立。

#theorem[Riesz 重数定理][设 $u$ 为带权 $c_0$ 空间上的核算子，$z != 0$。令
$ E_r = op("ker") (1 - z u)^r , $
即 $u$ 对应于特征值 $z^(-1)$ 的第 $r$ 个广义特征空间。则 $E_r$ 随 $r$ 稳定，其稳定值有限维，维数恰为该特征值的代数重数。]

#proof[核性使 $(1 - z u)$ 的幂零部分限制在有限秩范围内，再用超度量 Neumann 级数控制核的维数增长。此论证不依赖 $bb(C)_p$ 的紧性，并给出与 Frobenius 交织的算子的特征向量定理。]

#theorem[Dwork 纯性的刚性][设 $q$ 为素数幂，$sigma_q : f(T) |-> f(T^q)$ 为过收敛环上的 Frobenius，$r_q$ 为相应的半径。若各单因子微分模不可约，并且张量积满足 Picard–Vessiot 半单性，则 $cal(T)_(r_q)$ 上水平 Frobenius 特征向量的纯性是刚性的：半单性假设迫使其中的幂零部分消失。]

#proof[将单因子情形与完全可约性给出的张量积半单性结合，再按广义特征空间分解水平特征向量；Riesz 重数定理保证各分量的重数恰为代数重数，故不出现额外的幂零分量。]

最后，$bb(C)_p$ 的赋值环 $cal(O) = lr(\{ x in bb(C)_p | norm(x) <= 1 \})$ 的极大理想为 $frak(m) = lr(\{ x | norm(x) < 1 \})$，其剩余域 $k_p = cal(O) / frak(m)$ 是特征 $p$ 的代数闭域。约化同态与 $overline(bb(F)_p) -> k_p$ 的泛同态合起来给出乘法性的 Teichmüller 提升 $overline(bb(F)_p) -> bb(C)_p$。

== 勒让德符号与二次特征和

设 $F$ 为奇特征的有限域，记 $q = abs(F)$，$chi_F$ 为其二次特征：$chi_F(0) = 0$，而对非零元 $a$，$chi_F(a) = 1$ 当且仅当 $a$ 是 $F$ 中的平方。它对除法保持乘法性，并在域同构下不变。以 $Z_d(F)$ 记 $F$ 中 $d$ 次单位根之集，则 $abs(Z_d(F)) = op("gcd")(d, q - 1)$，而 $F$ 的非零平方集正是 $Z_((q-1)/2)(F)$。对整数 $n$ 与奇素数 $p$ 记勒让德符号 $lr((n/p))$；对正奇数 $m$，雅可比符号 $J(n, m)$ 是 $m$ 的各素因子处勒让德符号之积。Kronecker 符号 $lr((a/b))$ 则是勒让德符号向任意整数分母的延拓，在 $-1$、$2$ 与奇素数处取已知的值。

对 $f in F[X]$ 记完全特征和 $S(f) = sum_(a in F) chi_F(f(a))$，其值为整数。一般多项式的特征和由其平方自由部分控制。

#theorem[二次特征和的 Weil 界][设 $f in F[X]$ 的次数至少为 $1$，且 $f$ 不能写成 $c g^2$ 的形式，其中 $c in F$，$g in F[X]$。则 $abs(S(f)) <= (op("deg") f - 1) sqrt(q)$。]

证明时将 $f$ 写成 $D h^2$，其中 $D$ 平方自由，于是 $S(f) = S(D)$；对平方自由的 $D$ 应用 Hasse–Weil 界即可，偶次数的情形还有更精细的形式。

低次多项式的特征和可以精确求出。

#proposition[低次与三次特征和的精确值][对 $c in F$ 有
$ S(X^2 - c) = cases(q - 1 & "若" c = 0, -1 & "若" c != 0), $
而当 $c != 0$ 时 $sum_(a, b in F) chi_F((a^2 - b^2)^2 - c) = q chi_F(-c) - q + 1$；若 $q equiv 3 (mod 4)$，则 $S(X^4 - c^2) = -1$。令 $T(d) = sum_(s in F) chi_F(s(s - 1)(d s - 1))$，则 $d != 0$ 时 $T(d^(-1)) = chi_F(d) T(d)$，$T(0) = -chi_F(-1)$，且 $q equiv 3 (mod 4)$ 时 $T(2) = 0$。]

三次和的平方可写成以 $1 + chi_F(s^2 - 4 p_0)$ 加权的双重和，其基础是恒等式 $f_d (x) f_d (y) = x y (x y - (x + y) + 1)(d^2 x y - d(x + y) + 1)$，其中 $f_d (x) = x(x - 1)(d x - 1)$。

Stepanov 的辅助多项式方法给出特征取值的多重性界。设 $f$ 为首一非平方多项式，$op("deg") f = d$，且 $4 d^3 + 10 d^2 + 12 d + 4 <= q$，则使 $f(a)$ 为非零平方的 $a in F$ 有只依赖于 $d$ 的正下界；论证的核心是 Hasse 导数的恒等式 $partial^(k)(g(X^q) h) = g(X^q) partial^(k) h$（$k < q$）。由此，当 $q equiv 3 (mod 4)$ 时，次数为 $q - 2$ 的首一可分分裂多项式不可能在两个不同点同时取非零平方值。

模素数幂的平方由模素数的平方决定。对奇素数 $p$、$e >= 1$ 与 $p divides.not a$，$a$ 是模 $p^e$ 的平方当且仅当 $lr((a/p)) = 1$；奇数 $a$ 对每个 $e >= 1$ 都是模 $2^e$ 的平方当且仅当 $a equiv 1 (mod 8)$。整系数多项式在每个正整数模下有根，当且仅当它在每个素数幂模下有根。

#theorem[Frobenius–Zolotarev 定理][设 $n$ 为正奇数，$a$ 与 $n$ 互素。则剩余类环 $bb(Z)/n bb(Z)$ 上置换 $x arrow.r a x$ 的符号等于雅可比符号 $J(a, n)$。]

#proof[先对奇素数 $p$ 证明：乘以原根的置换是一条长为 $p - 1$ 的循环，故符号为 $-1$，而符号同态的核恰由平方元组成；再利用符号同态对奇数分母的乘法性。]

互反律在 Kronecker 符号的框架下取得最一般的形式。记 $a^*$ 为整数 $a$ 的带符号奇部，即从 $abs(a)$ 中除去最高的 $2$ 的幂后所得的因子；它完全乘法。一般二次互反律把 $lr((a/b))$ 与 $lr((b/a))$ 联系起来：指数由 $a^*, b^*$ 模 $4$ 的剩余决定，并且当 $a, b$ 均为负时还多出一个符号因子，该因子不能略去。Kronecker 符号由以下性质唯一确定：对非零分母乘法，并且在 $-1$、$2$ 与奇素数处取已知的值。作为特例，$d equiv 3 (mod 4)$ 时有带符号的雅可比互反律 $J(d, k) = chi_4(k) J(k, abs(d))$，其中 $k$ 为正奇数。此外，对 $P in bb(Z)[X]$，完全雅可比和 $S_P(q) = sum_(a=1)^q J(P(a), q)$ 对互素模数相乘，并满足递推 $S_P(p, alpha + 2) = p^2 S_P(p, alpha)$。

Eisenstein 的正弦乘积公式给出勒让德符号的三角表示：对奇素数 $p$ 与整数 $j$，
$ lr((j/p)) = product_(n=1)^((p-1)/2) frac(op("sin")(2 pi n j / p), op("sin")(2 pi n / p)). $
模 $3$ 时，若 $w$ 是域中满足 $w^2 + w + 1 = 0$ 且 $w - w^(-1) != 0$ 的元，则 $lr((j/3)) = frac(w^j - w^(-j), w - w^(-1))$；条件 $w - w^(-1) != 0$ 不可省去，在 $bb(Z)/3 bb(Z)$ 中取 $w = 1$ 即失效。

#theorem[二次高斯和与 Cohen 定理][对整数 $a, m$ 令 $G(a, m) = sum_(x=0)^(m-1) op("exp")(2 pi upright("i") a x^2 / m)$。若 $m$ 为奇数且 $a$ 与 $m$ 互素，则 $abs(G(a, m))^2 = m$；并且 $G(1, m)$ 等于 $sqrt(m)$ 乘以 $1$ 或 $upright("i")$，视 $(m - 1)/2$ 的奇偶而定。若 $D$ 为基本判别式，则 $sum_(x in bb(Z)/abs(D) bb(Z)) lr((D/x)) op("exp")(2 pi upright("i") x / abs(D)) = sqrt(D)$。]

特别地，对奇素数 $p$ 与 $p divides.not a$，勒让德特征的高斯和等于 $lr((a/p)) G(1, p)$；对奇平方自由 $m$，雅可比特征的高斯和等于 $G(1, m)$。每个基本判别式形如 $D_0$、$-4 D_0$、$8 D_0$ 或 $-8 D_0$，其中 $D_0$ 由奇平方自由整数给出。

最后考虑平方差集。设 $q equiv 1 (mod 4)$，在 $F$ 上以“$a != b$ 且 $a - b$ 为平方”为邻接关系定义 Paley 图。

#corollary[Paley 图的 Seidel 矩阵][设 $C_(x y) = -chi_F(x - y)$。则 $C^T C = q I - J$，$C^3 = q C$，且 $C$ 的欧氏算子范数恰为 $sqrt(q)$，并在 $e_a - e_b$（$a != b$）上取到。]

当 $q equiv 3 (mod 4)$ 时 $C$ 为反对称矩阵且 $C^2 = J - q I$，范数仍为 $sqrt(q)$；特征为 $2$ 时行和不再为零。单色平方差集即所有两两之差同为平方或同为非平方的集合，它在 Paley 图中恰为团或独立集。Erdős–Szekeres 型论证给出：存在单色平方差集 $A$ 满足 $abs(A) >= op("log")_4 q + 1$。

Filaseta–Richman 的刻画表明：有限个非零整数 $a_1, dots, a_r$ 对每个不整除其乘积的素数都含有二次剩余，当且仅当存在奇数个下标，其对应乘积是 $bb(Z)$ 中的平方；特别地，存在素数 $p != 2, 3$，使 $2$ 与 $3$ 都是模 $p$ 的非剩余。Sárközy 猜想则断言：当 $p > 3$ 时，$bb(F)_p$ 的非零平方集不能写成两个基数至少为 $2$ 的集合之和。该断言在 $p = 5, 7$ 时成立；作为对照，对 $p >= 5$ 整个单位群却有分解 ${0, (p-1)/2} + {1, dots, (p-1)/2}$。

== Lehmer 序列及其本原素因子

设 $R$ 为交换环，$a_1, a_2, u_1 in R$。以 $u_0 = 0$、$u_1$ 为初值、$u_(k+2) = a_1 u_(k+1) + a_2 u_k$ 定义齐次二阶线性递推序列 $(u_k)_(k >= 0)$。设 $alpha, beta in bb(C)$ 满足 $alpha + beta = a_1$、$alpha beta = -a_2$。若 $alpha beta != 0$ 且 $alpha \/ beta$ 不是单位根，则对一切 $k >= 0$ 有广义 Binet 公式
$ u_k = frac(alpha^k - beta^k, alpha - beta) u_1 . $
反之，当 $alpha != beta$ 且 $a_2, u_1 != 0$ 时，$u_k != 0$ 对一切 $k >= 1$ 成立，当且仅当 $(alpha \/ beta)^m != 1$ 对一切 $m >= 1$ 成立。

#definition[Lehmer 对与 Lehmer 序列][设 $zeta, eta in bb(C)$，$c_1, c_2 in bb(Z)$，称 $(zeta, eta, c_1, c_2)$ 为 Lehmer 对，若 $c_1 = (zeta + eta)^2$，$c_2 = zeta eta$，$(zeta + eta)^2$ 与 $(zeta - eta)^2$ 是互素的非零整数，它们的商不是单位根，并约定取法使 $abs(zeta) >= abs(eta)$。整数 Lehmer 序列 $(tilde(u)_k)_(k >= 0)$ 由 $tilde(u)_0 = 0$、$tilde(u)_1 = 1$ 及
$ tilde(u)_(k+2) = cases(tilde(u)_(k+1) - c_2 tilde(u)_k & "若" k "为偶数", c_1 tilde(u)_(k+1) - c_2 tilde(u)_k & "若" k "为奇数") $
确定；其伴随序列记为 $(tilde(v)_k)$。]

对 Lehmer 对，恒有严格主根模长 $|zeta| > 1$，且 Binet 恒等式给出 $(tilde(u)_k : bb(C)) = (zeta^k - eta^k) \/ (zeta - eta)$（$k$ 为奇数）或 $(zeta^k - eta^k) \/ (zeta^2 - eta^2)$（$k$ 为偶数）。特别地 $tilde(u)_k != 0$ 对一切 $k >= 1$ 成立。又有倍增恒等式 $tilde(u)_(2k) = tilde(u)_k tilde(v)_k$ 与范数恒等式 $tilde(v)_k^2 - c_1 (c_1 - 4 c_2) tilde(u)_k^2 = 4 c_2^k$（$k$ 为偶数）。

#theorem[强整除性][对任意 Lehmer 对及一切 $k, h >= 0$，
$ gcd(tilde(u)_k, tilde(u)_h) = abs(tilde(u)_(gcd(k, h))) . $
特别地，$d divides k$ 时 $tilde(u)_d divides tilde(u)_k$；$gcd(k, h) = 1$ 时 $tilde(u)_k$ 与 $tilde(u)_h$ 互素。此外 $gcd(abs(tilde(u)_k), abs(c_2)) = 1$，而同时整除 $tilde(u)_k$ 与 $tilde(v)_k$ 的素数只能是 $2$。]

#proof[由 Binet 公式把 $tilde(u)_(d r)$ 看作以 $zeta^d, eta^d$ 为特征根的递推序列，再用整数环上的欧几里得算法对指标作归纳，即得最大公因子的指标公式。]

定义分圆 Lehmer 数
$ phi_k(zeta, eta) = product_(1 <= h <= k, gcd(h,k) = 1) (zeta - e^(2 pi i h \/ k) eta) , $
它满足 $product_(d divides k) phi_d(zeta, eta) = zeta^k - eta^k$，故由 Möbius 反演 $phi_k = product_(d divides k) (zeta^d - eta^d)^(mu(k \/ d))$。对 Lehmer 对及 $k >= 3$，后一乘积可换成整数项：$phi_k = product_(d divides k) tilde(u)_d^(mu(k \/ d))$，从而 $phi_k$ 是整数，并且 $tilde(u)_n = product_(d divides n) phi_d$。于是对每个素数 $p$ 有 $sum_(d divides n) nu_p(phi_d) = nu_p(tilde(u)_n)$。$phi_n$ 与 $c_2$ 互素。

#definition[出现秩与进入赋值][对 $m >= 1$ 且 $gcd(m, abs(c_2)) = 1$，令 $rho.alt(m)$ 为使 $m divides tilde(u)_k$ 的最小正指标 $k$；令 $kappa(p) = nu_p(tilde(u)_(rho.alt(p)))$。]

由鸽巢原理，对每个与 $abs(c_2)$ 互素的 $m >= 1$ 存在正指标 $k$ 使 $m divides tilde(u)_k$，故 $rho.alt(m)$ 为正，且 $m divides tilde(u)_k$ 当且仅当 $rho.alt(m) divides k$。

#theorem[出现秩的 Fermat 分类][设 $p$ 为奇素数且 $gcd(p, abs(c_2)) = 1$。则 $rho.alt(p)$ 恰为下列之一：$p$（若 $p divides c_1 - 4 c_2$）、$2 p$（若 $p divides c_1$ 而 $p divides.not c_1 - 4 c_2$），或 $rho.alt(p) divides p - 1$，或 $rho.alt(p) divides p + 1$。此外，$rho.alt(p)$ 的每个素因子 $q$ 都满足 $q <= p$。]

#proof[关键步骤是素数指标同余 $p divides tilde(u)_p - (c_1 - 4 c_2)^((p-1)\/2)$，它由伴随序列的奇指标二项式展开给出；再按判别式 $c_1 - 4 c_2$ 是否为模 $p$ 的平方分类讨论，即得四种可能。]

对奇素数 $p$，提升指数引理给出 $nu_p(tilde(u)_(t d)) = nu_p(tilde(u)_d) + nu_p(t)$，于是 $rho.alt(p^k) = p^(k - kappa(p))rho.alt(p)$；$2$-进情形有平行的公式，基点为 $rho.alt(4) in {4, 8}$。相应地，分圆 Lehmer 数的赋值剖面为 $nu_p(phi_(rho.alt(p) t)) = kappa(p)$（$t = 1$）、$1$（$t = p^e$，$e >= 1$），其余情形为 $0$；$p = 2$ 时按 $rho.alt(4) =rho.alt(2)$ 或 $rho.alt(4) = 2rho.alt(2)$ 分两种形状。

经典 Lucas 序列 $L_m(P, Q)$ 是 Lehmer 序列的特例：当 $m$ 为奇数时 $L_m(P, Q) = tilde(u)_m(P^2, Q)$，当 $m$ 为偶数时 $L_m(P, Q) = P tilde(u)_m(P^2, Q)$。Lucas 对总给出一个 Lehmer 对（必要时交换两个特征根）。若 $p divides.not P$，则 Lucas 序列的出现秩 $m_p$ 等于相应 Lehmer 序列的 $rho.alt(p)$。Carmichael 定理由此读出：$p divides Q$ 时 $p divides.not L_m$；$p divides.not Q$ 时 $p divides L_m$ 当且仅当 $m_p divides m$；$p divides P^2 - 4Q$ 时 $m_p = p$；判别式为模 $p$ 平方时 $m_p divides p - 1$。

#theorem[Stewart 外界因子界][对任意 Lehmer 对及 $k >= 13$，令 $Pi_k = product_(rho.alt(p) = k) p^(kappa(p))$，$lambda_k = abs(phi_k) \/ Pi_k$。则 $abs(phi_k) = lambda_k Pi_k$，且
$ lambda_k divides P^+(k \/ gcd(k, 3)) , $
其中 $P^+$ 表示最大素因子；特别地 $lambda_k = 1$ 或 $lambda_k = P^+(k \/ gcd(k, 3))$。]

#proof[若素数 $p divides phi_k$ 而 $rho.alt(p) != k$，则 $rho.alt(p) divides k$，且 $p$ 必须整除 $k \/ gcd(k, 3)$ 的某个素因子；对这些素数的赋值作精细估计后取乘积即得。]

#theorem[本原素因子定理][设 $(zeta, eta, c_1, c_2)$ 为 Lehmer 对。若 $k >= 5$ 且 $k != 6$，则 $tilde(u)_k$ 有本原素因子，除非符号规范化的三元组 $(k, abs(c_1), c_2)$ 落在有限个例外表之中；这些例外在 $k >= 13$ 时恰为 $17$ 个零散三元组。特别地，$k >= 31$ 时 $tilde(u)_k$ 必有本原素因子；对实 Lehmer 对（$c_1 > 0$ 且 $c_1 - 4 c_2 > 0$），$k >= 13$ 即足够。]

#proof[Stewart 的外界因子界把 $abs(phi_k) > 1$ 化为一个阿基米德下界：把 $log abs(phi_k)$ 按 Möbius 分解为 $phi.alt(k) log abs(zeta)$ 加一个由 $abs(log abs(1 - (eta\/zeta)^d))$ 控制的误差，再用 $tau(r) log(r+1) <= A phi.alt(r)$ 控制除数和；$k >= 13$ 时外界因子界严格小于 $abs(phi_k)$，故 $Pi_k > 1$。小指标与零散情形由初等分类表逐一验证。]

#corollary[Fibonacci 与 Lucas 数列][取参数 $(c_1, c_2) = (1, -1)$，则 $tilde(u)_k$ 即 Fibonacci 数 $F_k$，伴随序列即 Lucas 数 $L_k$。于是对 $n >= 1$，$F_n$ 有本原素因子当且仅当 $n in.not {1, 2, 6, 12}$；对 $n >= 7$，$L_n$ 有奇素数 $p > 5$ 满足 $rho.alt(p) = 2 n$。界 $k >= 13$ 是精确的：$Pi_12 = 1$。]

此外，若 $k >= 5$ 且 $p$ 是 $tilde(u)_k$ 的本原素因子，则 $p != 2$ 且 $k divides p - 1$ 或 $k divides p + 1$；在 Lucas 情形这给出 $m divides ell - 1$ 或 $m divides ell + 1$。实根序列 $U_n(r) = L_n(r, -1)$（$r >= 1$）满足 $alpha_r^(n-2) <= U_n(r) <= alpha_r^(n-1)$，其中 $alpha_r = (r + sqrt(r^2 + 4)) \/ 2$，并同样具有强整除性。

== 非阿基米德局部域的分类与局部分析

设 $K$ 为非阿基米德局部域，记 $cal(O)_K$ 为其赋值环，$frak(m)_K$ 为极大理想，$kappa_K$ 为剩余域，$q = abs(kappa_K)$。剩余域是有限域，其特征 $p$ 为素数。比较 $K$ 的特征与 $p$ 得到二分：$K$ 的特征为 $0$（混合特征），或等于 $p$（等特征）。混合特征时，存在唯一的连续单射环同态 $bb(Z)_p -> cal(O)_K$，并唯一地扩张为闭嵌入 $bb(Q)_p -> K$。若 $f_K = [kappa_K : bb(F)_p]$，则 $p cal(O)_K = frak(m)_K^(v_K(p))$，且 $[K : bb(Q)_p] = v_K(p) f_K$。

#theorem[非阿基米德局部域的完全分类][
  每个非阿基米德局部域恰属于下列两类之一：混合特征时，它同构于 $bb(Q)_p$ 的一个有限扩张；等特征时，它同构于某个特征为 $p$ 的有限域 $k$ 上的形式 Laurent 级数域 $k((X))$。反之，$bb(Q)_p$ 的每个有限扩张与每个这样的 $k((X))$ 都自然带有非阿基米德局部域的结构。两类局部域之间不存在任何方向的环同态。
]

#proof[混合特征时，由 $bb(Z)_p$ 到 $cal(O)_K$ 的唯一环同态得到 $bb(Q)_p$ 的嵌入，再利用剩余域的有限性推出扩张有限；等特征时，Teichmüller 提升把 $kappa_K[[X]]$ 送到赋值环并过渡到分式域。]

固定一致化元 $omega in cal(O)_K$。对每个 $x in cal(O)_K$，$x$ 减去其剩余类的 Teichmüller 提升后可被 $omega$ 整除，商唯一；反复迭代得到余项与数字 $d_(omega, n)(x) in kappa_K$，并有截断恒等式
$ x = sum_(n < N) omega_K(d_(omega, n)(x)) omega^n + omega^N r_(omega, N)(x) $
令 $N -> infinity$ 得 $x = sum_(n=0)^infinity omega_K(d_(omega, n)(x)) omega^n$，该级数无条件收敛，且数字由 $x$ 唯一确定。因此 $cal(O)_K$ 与离散空间 $kappa_K$ 的可数乘积同胚；等特征时此同胚升级为保持赋值关系的拓扑域同构 $kappa_K((X)) tilde.eq K$。

素数阶分圆扩张给出混合特征的基本例子：移位分圆多项式 $"Phi"_p(X+1)$ 在 $bb(Q)_p$ 上是 Eisenstein 的，故 $bb(Q)_p(zeta_p)$ 全分歧，相对分歧指数为 $p - 1$，剩余次数为 $1$；$zeta_p - 1$ 是一致化元，并且存在满足 $pi^(p-1) = -p$ 的 Dwork 一致化元。此时 $cal(O)_K$ 的每个元素有唯一的 $pi$ 进数字展开 $sum_(n=0)^infinity a_n pi^n$，$a_n in bb(F)_p$；前 $N$ 位全为零当且仅当该元素属于 $frak(m)_K^N$。类似地，若素数 $ell$ 在 $K$ 中非零且 $K$ 含 $ell$ 次本原单位根，则素数次数 Kummer 扩张 $K(gamma^(1\/ell))$ 的分歧类型与判别式指数由 $v_K(ell)/(ell-1)$ 及单位模 $ell$ 次幂的最大逼近深度精确给出。

Krasner 有限性定理断言：若 $n >= 1$ 在 $K$ 中非零，则 $K$ 的可分闭包中次数为 $n$ 的中间域只有有限多个；这是因为生成元在足够深的赋值球内的扰动不改变所生成的扩张。特别地，当 $K$ 特征为零时，代数闭包中次数不超过给定上界的有限维中间域只有有限多个，任何次数有界的子集都包含在某个有限 Galois 扩张之中。等特征情形则相反：若 $p$ 整除 $n$，则次数为 $n$ 的中间域有无穷多个。有限中间域的整数环是紧集。

在主单位群 $U(K, 1)$ 上，对数级数处处收敛，给出连续的 $bb(Z)_p$ 线性群同态 $log : U(K, 1) -> K$；其核恰为 $p$ 幂次单位根所成的子群，故两个主单位的对数相等当且仅当其商为 $p$ 幂次单位根。当绝对分歧指数不超过 $p - 1$ 时，对数取值落入 $frak(m)_K$，且其像在 $frak(m)_K$ 中指数有限。

取满足 $mu_K(cal(O)_K) = 1$ 的加法 Haar 测度与满足 $mu_K^times(cal(O)_K^times) = 1$ 的乘法 Haar 测度。赋值球的体积为 $q^(-n)$，赋值球面的体积为 $(1 - q^(-1)) q^(-n)$。记 $zeta_K(s) = (1 - q^(-s))^(-1)$，则 Tate 的非分歧局部 zeta 积分为
$ integral_(u in cal(O)_K^bullet) abs(u)_K^s dif mu_K^times(u) = zeta_K(s), quad integral_(x in cal(O)_K without {0}) abs(x)_K^(s-1) dif mu_K(x) = (1 - q^(-1)) zeta_K(s) $
其中 $cal(O)_K^bullet$ 为 $K^times$ 中赋值非负的部分；两式在 $op("Re")(s) > 0$ 时成立，这正是可积的条件。

#theorem[局部 Fourier–Plancherel 对偶][
  设 $F$ 为非阿基米德局部域，$psi : F -> bb(C)^times$ 为光滑非平凡酉加法特征，$B$ 为 $F^d$ 上的非退化双线性型。存在唯一的一对互为对偶的 Haar 测度 $(mu, mu')$，使 Fourier 变换 $hat(f)(y) = integral_(F^d) f(x) psi(B(x, y)) dif mu(x)$ 是 Schwartz–Bruhat 空间 $C_c^infinity(F^d)$ 的自反等距同构，并延拓为 $L^2(F^d, mu)$ 与 $L^2(F^d, mu')$ 之间的等距同构；零积分的 Schwartz 子空间在 $L^2(F^d, mu)$ 中稠密。
]

#proof[先在紧开集的特征函数上验证对偶关系，再用局部常值函数逼近一般的 Schwartz–Bruhat 函数，等距延拓由完备性得到。]

在 $K^n$ 上，坐标球 $B_m(a) = a + (omega^m cal(O)_K)^n$ 既开又闭且紧，任意两个坐标球或互相包含或互不相交，并生成 Borel $sigma$ 代数。归一化的乘积 Haar 测度满足 $mu(B_m(a)) = q^(-m n)$，线性自同构 $L$ 把测度伸缩 $abs(op("det") L)_K$ 倍，而局部解析换元公式在 Jacobian 行列式非零的点的充分小坐标球上成立。每个紧 $p$ 进解析 $n$ 维流形都容许处处非零的解析 $n$ 形式，其总体积是 $q$ 进有理数，模 $q - 1$ 的剩余类与形式的选取无关，这就是 Serre 不变量。

#theorem[紧 $p$ 进解析流形的 Serre 分类][
  每个非空紧 $p$ 进解析 $n$ 维流形都解析同构于 $r$ 个单位多圆盘的无交并。对 $r, r' >= 1$ 与 $n >= 1$，$r$ 个单位多圆盘的无交并与 $r'$ 个单位多圆盘的无交并解析同构，当且仅当 $r$ 与 $r'$ 模 $q - 1$ 同余。
]

#proof[坐标球的有限分割满足块数模 $q - 1$ 同余于 $1$，故总体积的剩余类与分解无关，并给出必要条件；充分性由逐坐标按剩余类切分得到。]

== Mahler 测度、Markoff 数、模群与 Lucas 序列

设 $sigma$ 为有限指标集，$bb(T) = bb(R) slash bb(Z)$ 为单位圆群。多元多项式的 Mahler 测度由环面上的积分给出。

#definition[Mahler 测度][
设 $P in bb(C)[X_1, dots, X_sigma]$ 且 $P != 0$。其对数 Mahler 测度为
$ m(P) = integral_(bb(T)^sigma) log norm(P(e^(2 pi i theta_1), dots, e^(2 pi i theta_sigma))) dif theta_1 dots dif theta_sigma $，
并记 $M(P) = exp(m(P))$。
]

一元的稀疏情形有与次数无关的次水平集估计：若 $Q$ 至多有 $K$ 个非零项，则存在只依赖于 $K$ 的常数 $C_K >= 1$，使圆周上的 Haar 概率测度满足
$ mu(lr(\{ theta | norm(Q(e^(2 pi i theta))) <= y \})) <= C_K y^(alpha_K) $，
其中 $alpha_K = 1/(2^K - 1)$。更一般地，若概率空间上的非负可测函数 $f$ 满足幂次次水平集估计 $mu(lr(\{ f <= y \})) <= C y^alpha$（$alpha > 0$），则其零点集为零测集，且 $log f$ 的各阶矩有一致上界。测度的另一端是判别式：次数为 $d$ 的整系数多项式 $f$ 满足 $abs(op("disc")(f)) <= d^d M(f)^(2 d - 2)$，由此得到整本原元与数域根判别式的相应界。

为把一元结果搬到多元情形，对 $r in bb(Z)^sigma$ 定义格 Boyd 高度 $beta(r)$ 为所有满足 $sum_i v_i r_i = 0$ 的非零整向量 $v$ 的 $norm(v)_infinity$ 的下确界。高度超过多项式的指数直径时，Kronecker 代换 $X_i arrow.r X^(r_i)$ 在支集上是单射，故保持非零项数与系数上确界范数。

#theorem[Boyd–Lawton 定理][
设 $P != 0$。对 $r in bb(Z)^sigma$，令 $tilde(P)^((r))$ 为清除负指数后的 Kronecker 特化。则当 $beta(r) -> infinity$ 时，
$ m(tilde(P)^((r))) -> m(P) $，等价地 $M(tilde(P)^((r))) -> M(P)$。
]

#proof[
特化沿单项式曲线 $theta arrow.r (r_i theta)_i$ 取值，故其模与 $P$ 在该曲线上的值一致；稀疏次水平集估计给出对数矩的一致可积性，再结合连续环面上的均分布即得极限。
]

正整数解 $a^2 + b^2 + c^2 = 3 a b c$ 称为正 Markoff 三元组。沿最大坐标作 Vieta 下降，可把任意三元组化为最大坐标不超过 $6$ 的情形；反向的 Vieta 上升则说明 Markoff 数有无穷多个。

#definition[Markoff 数][
整数 $q$ 称为 Markoff 数，如果它是某个正 Markoff 三元组的坐标。每个 Markoff 数都为正，并且可作为某个有序解 $0 < a <= b <= q$ 的最大坐标出现。
]

#theorem[Markoff 数的算术性质][
正 Markoff 三元组的任意两个不同坐标互素，且没有坐标被 $3$ 整除。若 $q$ 为 Markoff 数，则 $-1$ 是模 $q$ 的平方，$q$ 的每个奇素因子都模 $4$ 余 $1$；特别地，$q$ 是两个自然数平方之和，且模 $4$ 余 $1$ 或 $2$。
]

Frobenius 猜想断言：Markoff 数 $q$ 唯一确定有序解中的 $(a, b)$，等价地，最大坐标相同的两个正三元组只相差坐标置换。该断言对不超过 $5$ 的整数成立；$1, 2, 5, 29, 34$ 是 Markoff 数，而 $3$ 不是。去掉正性或最大坐标条件时结论失效。

设 $bb(H)$ 为上半平面，$S$ 与 $T$ 为模群 $op("SL")_2(bb(Z))$ 的标准生成元。

#theorem[模群的自由积分解][
$ bb(Z) slash 2 bb(Z) * bb(Z) slash 3 bb(Z) arrow.l.r.double op("PSL")_2(bb(Z)) $，同构由 $S$ 与 $T S$ 的像诱导。特别地，$op("PSL")_2(bb(Z))$ 的中心平凡，其有限阶元素共轭于 $1$、$S$、$U$ 或 $U^2$，可实现的阶恰为 $1, 2, 3$；而 $op("SL")_2(bb(Z))$ 中有限阶元素的阶只能是 $1, 2, 3, 4, 6$。
]

Ford 圆把尖点 $p slash q$ 对应到圆心为 $p slash q + i slash (2 q^2)$、半径为 $1 slash (2 q^2)$ 的圆。互素分数 $p_1 slash q_1$ 与 $p_2 slash q_2$ 所对应的两圆相切，当且仅当 $abs(p_1 q_2 - p_2 q_1) = 1$；此时切点为 $(p_1 q_1 + p_2 q_2 + i) slash (q_1^2 + q_2^2)$，并且它们都与中间分数对应的圆相切。这些圆在上半平面中即 horoball，其定义在模群作用下协变。

同余子群方面，$Gamma_0(2)$ 由 $T$、$S T^2 S$ 与 $-1$ 生成；theta 子群 $Gamma_theta$ 在模群中指数为 $3$，主同余子群 $Gamma(2)$ 指数为 $6$，且 $Gamma_theta$ 模 $Gamma(2)$ 的指数为 $2$。相应的基本域为标准域 $cal(D)$、$cal(F)_3$ 以及 $cal(F)_6 = cal(F)_3 union S cal(F)_3$，边界粘合由 $T$、$S$、$T^2$ 及水平剪切给出。标准域在高度 $y >= 1$ 处截断后，双曲面积为 $pi slash 3 - 1 slash y$，且标准域中的点在轨道上取得最大虚部。射影群 $op("PGL")_2(bb(Z))$ 有表示 $chevron.l R, S, N | S^2 = (R S)^3 = N^2 = (N R)^2 = (N S)^2 = 1 chevron.r$；其上的整 metaplectic 双覆盖是三股辫群模去全扭转四次幂的商，核由 $S^4$ 生成，奇 theta 子群在其中指数为 $3$，并含有秩二的自由 Sanov 子群。

最后考虑二阶递推给出的 Lucas 序列 $U_n(P, Q)$ 与 $V_n(P, Q)$。

#theorem[强整除性][
设 $P, Q in bb(Z)$ 互素，则对任意 $m, n$，
$ op("gcd")(U_m(P, Q), U_n(P, Q)) = abs(U_(op("gcd")(m, n))(P, Q)) $。
特别地，相邻两项互素；$P >= 2$、$Q = 1$ 时序列非退化。
]

模奇素数 $p$ 且 $p divides.not Q$ 时，$U_p(P, Q)$ 模 $p$ 等于判别式 $P^2 - 4 Q$ 的 Legendre 符号，$V_p(P, Q)$ 模 $p$ 等于 $P$；出现阶 $r(p)$ 整除 $p$ 减去该符号的绝对值，判别式模 $p$ 为零时 $r(p) = p$，而 $p divides P$ 时 $r(p) = 2$。二进指标满足 $V_(2^(k+1))(P, Q) = V_(2^k)(P, Q)^2 - 2 Q^(2^k)$；当 $P = 2 c$、$Q = 1$ 时有 $V_(2^k)(2 c, 1) = 2 S_k(c)$，其中 $S_(k+1)(c) = 2 S_k(c)^2 - 1$，且这些迭代多项式两两互素。经典 Lucas 数 $L_n$ 满足 $L_n = phi^n + psi^n$ 与 $phi^(n-1) <= L_n <= phi^(n+1)$。一个未解决的猜想是：若 $n >= 2$ 且存在 $1 <= k < 2^n - 1$ 使 Fermat 数 $F_n$ 整除 $V_(2^k)(6, 1)$，则 $F_n$ 为素数。

== 模形式专题：微分算子、eta 乘子与 Hilbert 模形式

设 $bb(H)$ 为 Poincaré 上半平面，$q = e^(2 pi i tau)$。归一化全纯导数 $D f = (2 pi i)^(-1) f'$ 的迭代 $D^n$ 保持上半平面上的全纯性与在 $i infinity$ 处的有界性，并满足 Leibniz 法则。引入 $g in "GL"_2^+(bb(R))$ 的连接因子
$ Lambda_g (z) = (2 pi i)^(-1) g_(1 0) / (g_(1 0) z + g_(1 1)), $
则 $D Lambda_g = - Lambda_g^2$，且 $D(Lambda_g^m) = -m Lambda_g^(m+1)$。对任意整数权 $w$，$D^n$ 与斜作用的交换关系由系数
$ B_(w, n, r) = (-1)^(n-r) binom(n, r) (w + r)_(n-r) $
给出，它们满足两项 Pascal–Pochhammer 递推，并在 $w = -k$、$n = k+1$ 时全部消失。

#theorem[Bol 恒等式][设 $F$ 在 $bb(H)$ 上全纯，$k in bb(N)$，$g in "GL"_2^+(bb(R))$。则
$ D^(k+1) (F |_(-k) g) = (op("det") g)^(-(k+1)) ((D^(k+1) F) |_(k+2) g). $
特别地，对 $gamma in "SL"_2(bb(Z))$，$D^(k+1)$ 把权 $-k$ 的斜不变函数变为权 $k+2$ 的斜不变函数。]
#proof[对 $n$ 归纳，把 $D^n$ 作用在 $F |_w g$ 的乘积表达式上，并代入 $Lambda_g$ 各次幂的导数公式；系数在负权处的消失使两端只余下最高阶一项。]

因此，对任意 $Gamma subset.eq "SL"_2(bb(Z))$，$D^(k+1)$ 是 $bb(C)$-线性算子 $M_(-k)(Gamma) -> S_(k+2)(Gamma)$，它把模形式映为在 $Gamma$ 的每个尖点处消失的尖点形式，并使相应的周期缺陷消失。

水平一的情形由 $E_4$ 与 $E_6$ 完全决定。记
$ I_k = lr(\{ (a, b) in bb(N)^2 | 4a + 6b = k \}). $

#definition[Eisenstein 单项式基][单项式 $E_4^a E_6^b$（$(a, b) in I_k$）构成 $M_k("SL"_2(bb(Z)))$ 的 $bb(C)$-基；对 $k >= 12$，$Delta E_4^a E_6^b$（$4a + 6b = k - 12$）构成 $S_k("SL"_2(bb(Z)))$ 的基。奇数权与权 $2$ 时相应集合为空。]

#theorem[Sturm 判定][若两个权 $k$ 的水平一尖点形式在 $infinity$ 处的 $q$-展开在所有指标 $i <= k / 12$ 上相同，则二者相等。]
#proof[两者之差仍为尖点形式，其展开的前 $k/12 + 1$ 项为零；用单项式基与 $Delta$ 在 $infinity$ 处的阶数逐项比较系数即得它恒为零。]

对一般水平，$Gamma_0(N)$ 的尖点轨道数为 $sum_(d | N) phi(gcd(d, N / d))$，价公式给出无条件上界
$ dim S_k(Gamma_0(N)) + epsilon_infinity (N) <= (k ["SL"_2(bb(Z)) : Gamma_0(N)]) / 12 + 1, $
当紧化模曲线的亏格至少为 $1$ 且 $12 divides k mu(N)$ 时可去掉常数 $1$。若某个由 $q$-展开系数组成的方阵行列式非零，则相应的尖点形式线性无关。水平 $2$、$3$、$4$ 的 Sturm 长度以及 $E_2$、$E_4$、$E_6$ 之间的具体恒等式亦已逐一确定。

Dedekind 函数 $eta(tau) = q^(1/24) product_(n >= 1) (1 - q^n)$ 的变换律由一个单位根乘子给出。

#theorem[Petersson–Knopp 变换律][对每个 $gamma = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$，当 $c > 0$ 时存在 $24$ 次单位根 $epsilon(gamma)$ 使 $eta(gamma tau) = epsilon(gamma) sqrt(c tau + d) eta(tau)$；当 $c = 0$ 时则为平移律 $eta(tau + n) = e^(pi i n / 12) eta(tau)$。模的变换 $norm(eta(gamma tau)) = norm(c tau + d)^(1/2) norm(eta(tau))$ 对一切 $gamma$ 成立。]
#proof[对 $c$ 作 Euclid 下降，归结为生成元 $S$ 与 $T$ 的情形；奇数 $c$ 与奇数 $d$ 的两种显式公式由二次互反律相容。]

对指数函数 $r$ 与水平 $N$，$eta$-商 $eta_(r, N)(tau) = product_(d | N) eta(d tau)^(r(d))$ 在上半平面全纯且处处非零。Newman 条件保证它在 $Gamma_0(N)$ 上以权 $k$ 变换，其特征由 Kronecker 符号给出。Ligozat 公式给出它在各尖点处的阶；当 $sum_(d | N) d r(d) = 24 v$ 时，其 $q$-展开自 $q^v$ 起且系数全为整数。广义 $eta$ 函数 $eta_(N, g)$ 满足伸缩、平移与反射恒等式，Yang 的十二次单位根乘子给出它在 $Gamma_0(N)$ 下的变换以及任意尖点处的首项阶。

正定对称矩阵 $u$ 的 Epstein zeta 函数 $cal(E)(u, s) = sum_(x in bb(Z)^n without {0}) (x^top u x)^(-s)$ 在 $op("Re") s > n / 2$ 时绝对收敛，该半平面是精确的。

#theorem[theta 反演与函数方程][对正定对称的 $u$ 与 $t > 0$，
$ theta_u (1 / t) = (op("det") u)^(-1/2) t^(n/2) theta_(u^(-1)) (t). $
于是 $Lambda_u (s) = pi^(-s) Gamma(s) cal(E)(u, s)$ 可亚纯延拓到全平面，并满足 $Lambda_u (s) = Lambda_(u^(-1))(n / 2 - s)$。格 $u^(1/2) bb(Z)^n$ 的余体积为 $sqrt(op("det") u)$，其对偶格为 $u^(-1/2) bb(Z)^n$。]
#proof[把 $u$ 分解为 $A^top A$，对 theta 级数应用 Poisson 求和公式，再作 Mellin 变换。]

在解析方面，于 $infinity$ 与 $0$ 处消失的正权模形式，其完备 $L$-函数是整函数并等于 $t mapsto f(i t)$ 的 Mellin 变换，升水平满足 $Lambda(V_d f, s) = d^(-s) Lambda(f, s)$；带非平凡特征的 Eisenstein 级数的未完备 $L$-函数在全平面上分解为两个 Dirichlet $L$-函数之积。

对 $k >= 4$，Bergman 核 $B_k (z, w) = sum_gamma b_gamma (z, w)^k$，其中 $b_gamma (z, w) = 2 i / ((w + gamma z)(c z + d))$，绝对收敛。

#theorem[再生性质][对 $k >= 4$、$w in bb(H)$ 与 $f in S_k("SL"_2(bb(Z)))$，$z mapsto B_k(z, J w)$ 是权 $k$ 的尖点形式，且 Petersson 内积满足
$ chevron.l B_k(dot, J w), f chevron.r = (8 pi / (k - 1)) f(w). $]
#proof[把核展开为尖点形式的标准正交基即得；也可由单位圆盘上的 Cayley 变换与 Cauchy 积分公式直接推出。]

由此得到标准正交基展开、对角线上的非负性、逐点 Cauchy–Schwarz 估计，以及截断基本域上的紧上界 $y^(k/2) norm(f(z)) <= 8 sqrt(Y k) norm(f)_P$。

在全实数域 $K$ 上，平行权 $2$ 的 Hilbert 模形式是乘积上半平面上的全纯函数族，满足以行列式的各实嵌入为权的斜作用。Hecke 算子由高度一素理想处代表矩阵的左陪集给出，$q divides.not n$ 时陪集有限；退化提升给出旧形式子空间。Newform 的系数域是数域，剩余模性、水平下降的分解以及模 $p$ Galois 表示的不可约性与惰性群像也一并建立。

#theorem[有理数域上的对应][对任意 $N >= 1$，$bb(Q)$ 上水平 $(N)$ 的平行权 $2$ Hilbert 尖点形式与经典空间 $S_2(Gamma_0(N))$ 之间存在 $bb(C)$-线性同构，并保持首项 Fourier 系数；在此同构下，$q divides.not (N)$ 处的 Hilbert Hecke 算子与素数 $p = "Nm"(q)$ 处的经典算子一致。]
#proof[限制与提升互为逆映射，且两者都由同一组 Hecke 陪集代表元定义。]

特别地，水平 $(2)$ 的权 $2$ Hilbert 尖点形式恒为零，$bb(Q)$ 上全水平不存在权 $2$ 的 Hilbert newform；Hecke 特征形式在两个方向上互相对应，由椭圆曲线的经典 newform 亦可构造出相应的 Hilbert newform。

其余专题包括：Faber 多项式 $Phi_m(j)$ 的 Grunsky 对称性与弱全纯模函数的典范展开，Ramanujan 恒等式 $D Delta = E_2 Delta$ 与 $D j = - E_4^2 E_6 / Delta$，权 $4$ Faber 基的 Hecke 生成 $T_n F_1 = n^3 F_n$ 与 Harvey–Moore 恒等式；Jacobi 导数公式 $theta'(tau, 0) = -2 pi eta(tau)^3$、Weierstrass 准周期以及 Hecke 技巧给出的非全纯权 $2$ Eisenstein 级数；Hurwitz 与 Mertens–Rolen 的递推；参数为 $1/12$、$5/12$、$1$ 的超几何函数在 $1728 / j$ 处等于 $E_4^(1/4)$ 的 Fricke–Klein 恒等式；实 Jacobi 参数 $lambda(t)$ 与 Ramanujan 的椭圆函数公式；正定二元二次型的权 $1$ theta 级数及其水平，整格 theta 级数的 Fricke 特征形式律；双调和 Maass 形式与 Wirtinger 分解；以及 $Delta^(-1) = q^(-1) sum_(h >= 0) N_(upright("YZ"))(h) q^h$ 与 K3 有理曲线计数。Hecke 算子、Fricke 算子与椭圆点作用的显式坐标公式亦已给出。

== 模形式、theta 级数与模单位

设 $bb(H)$ 为上半平面，$q = e^(2 pi i tau)$。权 12 的 1 级尖点形式判别式
$ Delta(tau) = q product_(m=1)^infinity (1 - q^m)^24 = sum_(n=1)^infinity tau(n) q^n $
的系数定义 Ramanujan 函数 $tau$，其前几项为 $tau(1) = 1$、$tau(2) = -24$、$tau(3) = 252$。

#theorem[判别式的算术性质][$tau$ 是乘性函数：若 $op("gcd")(m, n) = 1$，则 $tau(m n) = tau(m) tau(n)$；对素数 $p$ 与 $r in bb(N)$ 有
$ tau(p^(r+2)) = tau(p) tau(p^(r+1)) - p^11 tau(p^r) $。
1 级 Hecke 算子 $T_n$ 作用于 $Delta$ 相当于乘以 $tau(n)$，并且权 12 的 1 级尖点形式等于 $Delta$ 当且仅当其首个 $q$ 系数等于 1。]

#proof[把 $Delta$ 的 $q$ 展开代入 Hecke 算子的定义并比较系数，即得乘性与素数幂递推；末一断言由权 12 尖点形式空间的一维性给出。]

#definition[Lehmer 猜想][对每个整数 $n >= 1$，$tau(n) != 0$。]

由乘性与递推，该猜想等价于对每个素数 $p$ 与每个指数 $r$ 有 $tau(p^r) != 0$；特别地，若 $tau(p) != 0$，则所有 $tau(p^r)$ 皆非零。由于 $tau(0) = 0$，下界 $n >= 1$ 不可去掉。

记 $p(n)$ 为分拆数，$E(X) = sum_(k in bb(Z)) (-1)^k X^(k(3k-1)/2)$ 为欧拉五边形级数。恒等式 $Delta(X) = X E(X)^24$ 把判别式与分拆生成函数联系起来，而权 2、4、6 的 Eisenstein 级数的整系数 $q$ 展开满足 Ramanujan 的微分恒等式。

#theorem[Ramanujan 分拆同余][对一切 $n in bb(N)$，有 $5 divides p(5 n + 4)$，$7 divides p(7 n + 5)$，$11 divides p(11 n + 6)$。]

#proof[将上述微分恒等式模相应素数约化，所得关系迫使分拆生成函数在 $(5,4)$、$(7,5)$、$(11,6)$ 剖分下的分量恒为零。]

设 $Gamma$ 为 $"SL"_2(bb(Z))$ 的子群。权 $k$、深度至多 $p$ 的拟模形式，是指其权 $k$ 的 slash 变换可写成联络 1-上链 $Lambda_gamma(tau) = (2 pi i)^(-1) gamma_(1 0) / (gamma_(1 0) tau + gamma_(1 1))$ 的次数不超过 $p$ 的多项式，且各系数分量全纯并在尖点处有界的函数；深度 0 的情形正是经典模形式。Serre 导数保持深度并把权提高 2。

#theorem[Kaneko–Zagier 分解][设 $Gamma$ 为有限指数子群，则分解
$ product_(j=0)^p M_(k - 2 j)(Gamma) tilde.eq tilde(M)_k^(<= p)(Gamma) $
是典范的线性同构；特别地 $dim_(bb(C)) tilde(M)_k^(<= p)(Gamma) = sum_(j=0)^p dim_(bb(C)) M_(k - 2 j)(Gamma)$。此外 $E_2$ 是权 2、深度 1 的拟模形式而不属于深度 0，且 $E_2, E_4, E_6$ 代数无关。]

#proof[分解由分量映射的线性无关性得到，后者依赖二元多项式在有限指数子群上的 Zariski 稠密性；$E_2$ 的非模性由其 slash 变换的联络项不为零推出。]

对正定实矩阵 $S$ 与 $u in bb(C)^d$，多变量矩阵 theta 级数
$ Theta_S(u; tau) = sum_(n in bb(Z)^d) exp(pi i n^t S n tau + 2 pi i u^t n) $
绝对收敛，关于 $u$ 整纯，并对整向量平移不变。格上的多变量 Jacobi theta 函数是 $S$ 取偶正定整 Gram 矩阵的特例，并带有 Böcherer–Kohnen slash 作用与 Bringmann–Raum–Richter 升权算子。

#theorem[矩阵 theta 反演][对任意维数 $d$ 与正定实矩阵 $S$，$Theta_S(u / tau; -1 / tau)$ 等于因子 $(-i tau)^(d/2) exp(pi i u^t S^(-1) u / tau)$ 与对偶矩阵 $S^(-1)$ 在 $S^(-1) u$ 处的 theta 级数之积。]

#proof[对高斯型函数作 Poisson 求和并配方；正定性保证级数与积分的绝对收敛。]

Maass 升算子 $R_(tau, k) = 2 i partial_tau + k / v$ 与降算子 $L_tau = -2 i v^2 partial_(bar(tau))$ 满足 $Delta_k = - R_(tau, k-2) L_tau$ 及相应的换位关系，并在 $"GL"_2^+(bb(R))$ 的 slash 作用下等变。借助影子算子与权 $k$ 双曲 Laplace 算子可以定义调和弱 Maass 形式，其全纯部分即 mock 模形式；Zwegers 的非全纯补全 $R(u; tau)$ 与 Mordell 积分
$ h(u; tau) = integral_(bb(R)) exp(pi i x^2 tau - 2 pi x u) / op("cosh")(pi x) dif x $
由 $S$ 变换公式相联系，而 $h$ 由它的两个拟周期函数方程与整函数的 Liouville 唯一性刻画。

设 $X_H$ 为子群 $H$ 的紧化模曲线。模单位是 $X_H$ 上在上半平面内既无零点也无极点的亚纯函数单位，其主除子给出到零次尖点除子的嵌入，核恰为非零常数；解析上，模单位就是在 $bb(H)$ 上全纯无零点、$H$ 不变且在每个尖点至多指数增长的函数。

#theorem[Kubert–Lang 定理][设 $N >= 1$ 与 6 互素，且 $N = 1$ 或 $N$ 为素数幂。则 $X(N)$ 上的模单位恰为非零常数与 Siegel 函数 $g_a$（$a in (bb(Z) / N bb(Z))^2 without lr(\{ 0 \})$）之积，其指数向量满足 Kubert–Lang 的四条二次与线性同余条件。]

#proof[正向由 Siegel 函数在尖点处的阶公式及同余条件给出 $Gamma(N)$ 不变性；反向把模单位的除子与 Siegel 函数乘积的除子逐尖点比较。条件与 6 互素是本质的：$N = 2$ 时同余条件已不足以保证不变性。]

最后，模曲线上的下降理论说明：算术行列式 1 子群在 $"PSL"_2(bb(R))$ 中的投影是余有限 Fuchsian 群，其紧化商紧致；同权模形式之比下降为模曲线上的亚纯函数，其阶由上半平面内的消失阶与稳定子阶算出。权 2 挠 Eisenstein 级数有显式全纯原函数，其周期给出 1-上链；奇 Jacobi theta 函数的对数导数与 Weierstrass $zeta$ 函数相联系，并给出 Legendre 拟周期关系。Iseki 的三变量对数级数满足 $Lambda_3(alpha, beta, w) = Lambda_3(1 - beta, alpha, w^(-1)) + g_0(alpha, beta, w)$。可复制函数的 Grunsky 系数对称并满足 Norton 递推，Norton 猜想断言整系数可复制 $q$ 级数只能是模虚构或亏格零的主模函数；而在 $bb(Q)$ 上，权 2 Hilbert 尖形式与 $Gamma_0(N)$ 上的经典权 2 尖形式线性同构，由此得到椭圆曲线的 Hilbert 模性。

== 戴德金 eta 函数的乘子、Appell–Lerch 函数与艾森斯坦级数的零点

设 $bb(H)$ 为庞加莱上半平面，$eta(tau)$ 为戴德金 eta 函数。为写出它的模变换律，Knopp 引入修正符号 $epsilon(x)$：当 $x < 0$ 时取 $-1$，其余情形取 $1$。对奇数 $c$ 记 $lr((frac(d, c)))_ast = lr((frac(d, abs(c))))$；对任意整数 $c, d$ 记 $lr((frac(c, d)))_ast = lr((frac(c, abs(d))))$，当 $c, d$ 皆为负时再乘以 $-1$。这些符号与修正符号之间有显式的幂次关系。

#definition[Knopp 乘子][
对 $M = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$，当 $c$ 为奇数时令
$ nu_eta(M) = lr((frac(d, c)))_ast exp(frac(pi i, 12) ((a + d) c - b d (c^2 - 1) - 3 c)) $，
当 $c$ 为偶数时取相应的显式表达式。则 $nu_eta(M)$ 的模为 $1$，并且是 $24$ 次单位根。
]

#theorem[eta 函数的模变换律][
对任意 $M = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$ 与 $tau in bb(H)$，
$ eta(M dot tau) = nu_eta(M) sqrt(c tau + d) eta(tau) $。
]

#proof[先验证生成元 $T$ 与 $S$ 的情形，再用乘子在左乘 $T$、$S$ 下的上同调关系以及取负矩阵时的规律推到一般矩阵。]

乘子在单位矩阵与 $T$ 处的取值有显式公式，取负矩阵时它与原值相差一个由 $M$ 决定的符号。

水平 $m > 0$ 的 Kac–Wakimoto theta 级数与秩 $1$ Appell–Lerch 函数是 Jacobi 形式理论的基本对象。

#definition[Kac–Wakimoto theta 级数与秩 1 Appell–Lerch 函数][
对实数 $r, m$（$m > 0$）、$tau in bb(H)$ 与 $z in bb(C)$，令
$ theta_(r, m)(tau, z) = sum_(j in bb(Z)) exp(2 pi i m (j + frac(r, 2 m)) z + 2 pi i m (j + frac(r, 2 m))^2 tau) $。
对 $sigma in bb(C)$、实数 $m, s$ 与 $z_1, z_2, t in bb(C)$，令 $Phi_1^((sigma)[m,s])(tau, z_1, z_2, t)$ 为以 $sigma^j$ 为权、以 $z_1, z_2, t$ 的线性式与 $j^2 tau$ 的二次式为指数的双无限和式，并令
$ Phi_2^((sigma)[m,s])(tau, z_1, z_2, t) = Phi_1^((sigma)[m,s])(tau, -z_2, -z_1, t) $，
$ Phi^((sigma)[m,s]) = Phi_1^((sigma)[m,s]) - Phi_2^((sigma)[m,s]) $。
]

这些级数与带特征的 Jacobi theta 函数一致，例如
$ theta_(r, m)(tau, z) = exp(frac(pi i r^2 tau, 2 m) + pi i r z) theta_(00)(2 m tau, m z + r tau) $。高斯恒等式给出
$ theta_(0, m)(tau, 0) = frac(eta(2 m tau)^5, eta(m tau)^2 eta(4 m tau)^2) $，故它在 $z = 0$ 处不为零。指标按 $2m$ 周期，并满足反射律、有理平移律与椭圆位移律；模变换 $T$ 给出乘子 $exp(pi i n^2 / (2 m))$，$S$ 变换把指标按模混合。Appell–Lerch 函数在反对角线 $z_1 = -z_2$ 上消失；$Phi_1^([1,0])$ 在 $z_1 = 0$ 处有简单极点，留数为 $-(2 pi i)^(-1)$，乘以 $theta(tau, z_1)$ 后成为可去奇点；它对 $z_1$ 以 $1$ 为周期，并沿 $tau$ 满足拟周期关系。半周期倍增恒等式与半整数水平的约化一并成立，由此得到仿射李超代数 $hat("sl")(2|1)$ 的分母恒等式。

设 $S_k(Gamma_0(N))$ 为权 $k$ 的尖点形式空间，$S_k^("old")$ 与 $S_k^("new")$ 分别为旧形式与新形式子空间。

#theorem[Atkin–Lehner–Li 分解][
对 $N >= 1$ 有 $S_k(Gamma_0(N)) = S_k^("old")(Gamma_0(N)) plus.o S_k^("new")(Gamma_0(N))$，并且
$ op("dim")_(bb(C)) S_k(Gamma_0(N)) = sum_(M divides N) d(N / M) op("dim")_(bb(C)) S_k^("new")(Gamma_0(M)) $。
]

#proof[每个旧形式块由 $V_e g$（$e divides N / M$）张成，维数为 $d(N / M)$；这些块相互独立且张成整个空间，对水平求和即得。]

新空间的维数等于该水平上特征平凡的归一化本原新形式的个数，莫比乌斯平方卷积给出它的反演公式，维数沿 $M divides N$ 单调。

#theorem[Shimura 维数公式][
对 $N >= 1$ 与整数 $k >= 1$，
$ op("dim")_(bb(C)) S_(2k)(Gamma_0(N)) = frac(2k - 1, 12) psi(N) - frac(1, 2) nu_infinity(N) + c_2(k) nu_2(N) + c_3(k) nu_3(N) + delta(k) $，
其中 $psi(N) = lr([ "SL"_2(bb(Z)) : Gamma_0(N) ])$，$nu_infinity(N)$、$nu_2(N)$、$nu_3(N)$ 分别为尖点、阶 $2$ 与阶 $3$ 椭圆点的个数，$c_2(k) = floor(2 k / 4) - (2 k - 1) / 4$，$c_3(k) = floor(2 k / 3) - (2 k - 1) / 3$，$delta(k)$ 仅在 $k = 1$ 时非零。
]

#proof[把尖点与椭圆点的计数同亏格的黎曼–胡尔维茨公式比较；新空间情形再对水平作莫比乌斯平方卷积。]

奇数权与非正权的尖点形式恒为零，条件 $k >= 1$ 是精确的：在 $(N, k) = (2, 0)$ 处表达式给出 $-1$，而实际维数为 $0$。在无平方因子水平上，归一化的 Atkin–Lehner 算子 $cal(W)_d$ 保持旧空间并可限制到新空间，符号模式与 $lr(\{ 1, -1 \})^omega(N)$ 一一对应，空间按同时符号模式直和分解，并满足相应的迹–维数公式。Yamauchi–Skoruppa–Zagier 迹公式断言：当 $d parallel N$、$d != 1$、$k >= 1$ 时，$op("Tr")_(S_(2k)(Gamma_0(N)))(cal(W)_d)$ 等于 $frac((-1)^k, 2)$ 与 $N / d$ 的 Hurwitz 类数因子及局部因子之积，该迹在 $k$ 中以 $12$ 为周期。Martin 猜想：$lr(\{ op("dim")_(bb(C)) S_2^("new")(Gamma_0(N)) : N >= 1 \})$（它含 $0$）具有渐近密度 $0$。

最后考虑水平 $1$ 上偶数权 $k >= 4$ 的艾森斯坦级数 $E_k$。记 $cal(F)$ 为严格标准基本域：$abs(z) >= 1$ 且 $0 <= "Re" z <= 1 / 2$，或 $abs(z) > 1$ 且 $-1 / 2 < "Re" z < 0$；每条轨道在其中恰有一个代表点。令 $F_k(theta) = exp(i k theta / 2) E_k(exp(i theta))$，$theta in (0, pi)$，它在 $(0, pi)$ 上连续且取实值，其零点与 $E_k$ 在单位圆上的零点一致。Rankin–Swinnerton-Dyer 的估计给出：对偶数 $k >= 12$ 与 $theta in [pi / 3, pi / 2]$，
$ abs(F_k(theta) - 2 cos(k theta / 2)) <= 1 + frac(1, 64) + frac(32, 729) < 2 $，
故 $F_k$ 在 $cos(k theta / 2) = 1$ 处为正，在 $cos(k theta / 2) = -1$ 处为负。

#theorem[Rankin–Swinnerton-Dyer 零点定理][
设 $k >= 4$ 为偶数。$E_k$ 在 $cal(F)$ 中的零点全部落在单位圆弧上；它在 $i$ 处的阶为 $1$（若 $k equiv 2 mod 4$），否则为 $0$，在 $rho$ 处的阶为 $k mod 3$；其余零点均为单零点，其个数为 $floor(k / 12)$，当 $k equiv 2 mod 12$ 时再减 $1$。
]

#proof[把圆弧估计给出的变号与水平 $1$ 的赋值公式比较阶数，即得零点的位置与个数。]

$E_k$ 在 $cal(F)$ 中有唯一的高度最大的零点 $z_0$。当 $k >= 12$ 且 $4 divides k$ 时，Kohnen 的角度界把 $z_0 = exp(pi i phi / 2)$ 的辐角限制在一个显式区间内。换到 $q$ 坐标，$E_k$ 在单位圆盘内的零点都满足 $abs(q) >= abs(q(z_0))$；等号情形是：$k equiv 2 mod 4$ 时唯一最小模零点为 $q(i) = e^(-2 pi)$，$k in lr(\{ 4, 8 \})$ 时为 $q(rho + 1) = -e^(-pi sqrt(3))$，$k >= 12$ 且 $4 divides k$ 时为一对共轭点 $q(z_0)$ 与 $overline(q(z_0))$。除 $k = 8$ 时最大高度零点为二阶外，其余情形均为单零点。特殊值方面，$E_8 = E_4^2$、$E_10 = E_4 E_6$，且
$ E_4 = frac(1, 2) (theta_2^8 + theta_3^8 + theta_4^8) $，于是
$ E_4(i) = frac(3 Gamma(1 / 4)^8, (2 pi)^6) > 0 $；伯努利数的符号 $B_(4 m) < 0$ 与 $B_(4 m + 2) > 0$ 一并成立。

== 半整权模形式、Jacobi Θ 函数与 Appell–Lerch 级数

Jacobi Θ 函数把模形式、无穷乘积与格点高斯和连在一起。设 $tau$ 位于上半平面，$z in bb(C)$，令
$ theta(z, tau) = sum_(n in bb(Z)) e^(2 pi i n z + pi i n^2 tau) . $
实变量情形取 $x > 0$，记
$ theta_3 (x) = sum_(n in bb(Z)) e^(- pi n^2 x) , quad theta_4 (x) = sum_(n in bb(Z)) (-1)^n e^(- pi n^2 x) , quad theta_2 (x) = sum_(n in bb(Z)) e^(- pi (n + 1/2)^2 x) , $
并令 $psi(x) = sum_(n >= 0) e^(- pi (n+1)^2 x)$，于是 $theta_3 (x) = 1 + 2 psi(x)$。

#theorem[Jacobi 三重积][
设 $abs(x) < 1$、$y != 0$，则
$ product_(m = 0)^infinity (1 - x^(2(m+1)))(1 + x^(2m+1) y^2)(1 + x^(2m+1) y^(-2)) = sum_(n in bb(Z)) x^(n^2) y^(2n) . $
在上半平面上取 $x = e^(pi i tau)$、$y = e^(pi i z)$，即得 $theta$ 的无穷乘积展开；再取特殊值便分别得到 Euler 五边形数定理 $sum_(n in bb(Z)) (-1)^n q^(n(3n-1)/2) = product_(n >= 1) (1 - q^n)$ 与 Gauss 三角数恒等式。
]
#proof[
把 $theta$ 平移到其零点处，用四分之一周期倍元恒等式 $theta(1/4, tau) = theta(1/2, 4 tau)$ 定出比例常数，余下的等式由比较 Fourier 系数得到。
]

#theorem[零点轨迹与单零点][
设 $op("Im") tau > 0$。则 $theta(z, tau) = 0$ 当且仅当 $z + (1 + tau)/2 in bb(Z) tau + bb(Z)$，并且每个零点都是单零点；特别地 $theta'(-(1+tau)/2, tau) != 0$。
]
#proof[
逐项积分给出 $integral_0^1 theta(x, tau) dif x = 1$，故 $theta$ 不恒为零；由平移后的乘积展开读出零点，再在零点处求导验明导数非零。
]

四个带半整数特征的 Θ 函数 $theta_(a b) (tau, z)$（$a, b in lr(\{0, 1\})$）由 $theta$ 经平移与乘以指数因子得到。它们满足 $2$-同源公式
$ theta_(00)(tau, z) theta_(01)(tau, z) = frac(eta(tau)^2, eta(2 tau)) theta_(01)(2 tau, 2 z) $
以及模变换 $theta_(00)(tau + 1, z) = theta_(01)(tau, z)$、$theta_(00)(-1/tau, z/tau) = (-i tau)^(1/2) e^(pi i z^2 / tau) theta_(00)(tau, z)$。三重积还给出 $theta_(11)'(tau, 0) = - 2 pi eta(tau)^3$，而对数导数在竖直带内可展开为余切项与一个绝对收敛的 Fourier 级数，并满足 Jacobi–Weierstrass 四项加法公式。

#definition[半整权尖点形式][
设 $N, k$ 为正整数，$f$ 为上半平面上的全纯函数。若对每个 $gamma = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$ 有
$ f(gamma z) = j(gamma, z)^(2k+1) f(z) , quad j(gamma, z) = frac(c, d) epsilon_d^(-1) (c z + d)^(1/2) , $
其中 Kronecker 符号 $op("Kron")(c, d)$ 与 $epsilon_d$ 按 $d$ 模 $4$ 的剩余类取值（余 $1$ 时 $epsilon_d = 1$，余 $3$ 时 $epsilon_d = i$，$d$ 为偶数时 $epsilon_d = 0$），并且 $f$ 在 $Gamma_0 (4N)$ 的每个尖点处消失，则称 $f$ 为权 $k + 1/2$、级 $4N$ 的尖点形式。在任一尖点处它都有以 $e^(2 pi i z/(8N))$ 为变量的展开，且常数项为零。
]

#theorem[Fourier 系数的估计][
设 $f$ 为权 $k + 1/2$、级 $4N$ 的尖点形式，$a_n (f)$ 为其在尖点 $infinity$ 处的第 $n$ 个 Fourier 系数。则存在常数 $A, C > 0$，使得对一切 $z$ 与 $M >= 1$ 有
$ abs(f(z)) <= frac(A, (op("Im") z)^(k/2 + 1/4)) , quad sum_(n <= M) abs(a_n (f))^2 <= C M^(k + 1/2) , quad abs(a_n (f)) <= C n^(k/2 + 1/4) . $
]
#proof[
尖点处的展开绝对收敛且常数项为零，由 Petersson 内积的平方可积性得到平均平方界，再经部分求和推出单个系数的界。
]

#theorem[Poisson 求和与四元恒等式][
对 $x > 0$ 有 $theta_3 (1/x) = sqrt(x) theta_3 (x)$ 与 $theta_2 (x)^4 + theta_4 (x)^4 = theta_3 (x)^4$。更一般地，令 $theta (X; Y) = sum_(n in bb(Z)) e^(- pi n^2 X) cos(2 pi n Y)$，则
$ theta (X; Y) = X^(-1/2) sum_(n in bb(Z)) e^(- pi (n - Y)^2 / X) > 0 , $
并且 $partial_Y theta (X; Y)$ 在 $sin(2 pi Y) > 0$ 时为负。
]
#proof[
第一个等式是 Poisson 求和公式，右端的正性由此直接可见；四元恒等式由三重积取特殊值得到，导数的符号则由两端分别用 Fourier 展开与 Poisson 展开作界得到。
]

实 Θ 函数与 $zeta$ 函数由 Mellin 变换相连：当 $op("Re") s > 1$ 时
$ integral_0^infinity x^(s/2 - 1) psi(x) dif x = Lambda(s) = pi^(-s/2) Gamma(s/2) zeta(s) , $
而折叠积分 $integral_1^infinity (x^(s/2 - 1) + x^((1-s)/2 - 1)) psi(x) dif x$ 给出 $Lambda_0$ 的整函数表示。算术–几何平均恒等式 $"AGM"(theta_3 (x)^2, theta_4 (x)^2) = 1$ 给出双纽线值 $theta_3 (1) = frac(Gamma(1/4), sqrt(2) pi^(3/4))$，以及 $sum_(n in bb(Z)) n^2 e^(- pi n^2) = frac(theta_3 (1), 4 pi)$。

#theorem[格 Θ 函数的极小性][
对 $alpha > 0$ 与上半平面中的 $z$，令
$ theta(alpha; z) = sum_((m, n) in bb(Z)^2) e^(- pi alpha abs(m z + n)^2 / op("Im") z) , quad z_0 = frac(1, 2) + i frac(sqrt(3), 2) . $
则 $theta(alpha; z_0) <= theta(alpha; z)$，且等号成立当且仅当 $z$ 或 $- overline(z)$ 落在 $z_0$ 的模群轨道中。
]
#proof[
把格 Θ 函数按一个周期方向求和化为 Jacobi Θ 级数，再利用 $theta_3$ 的严格递减性以及基本域上水平、竖直方向的单调性；六角点由对称性是唯一的临界点。
]

Appell–Lerch 型 mock Θ 级数由
$ Phi_1 (tau, z_1, z_2, t; m, s) = e^(- 2 pi i m t) sum_(j in bb(Z)) frac(e^(2 pi i (m j (z_1 + z_2) + s z_1) + 2 pi i (m j^2 + s j) tau), 1 - e^(2 pi i (z_1 + j tau))) $
及其伴随级数之差给出。把分母换成平方得到高阶版本，它与前者由差分恒等式相连。这些级数在避开格点极点的区域上具有整数平移、变量交换与反号对称性，并满足模 $T$ 与 $S$ 变换；Zwegers 的非全纯修正给出模完备化，在 $m = 1$ 且 $s$ 为整数时修正项消失，完备化化为 Dedekind $eta$ 函数与 Jacobi Θ 函数的商。

形式幂级数一侧，令 $f_m (X) = product_(n >= 1) (1 - X^(m n))$。Frobenius 同余给出模 $p$ 时的 $f(X)^p = f(X^p)$ 与模 $p^k$ 时的 $f_m^(p^k) = f_(m p)^(p^(k-1))$。$eta$ 商的 $2$-剖分形如
$ frac(1, f_1^2) = frac(f_8^5, f_2^5 f_(16)^2) + 2 X frac(f_4^2 f_(16)^2, f_2^5 f_8) , $
其余各次幂的剖分形式相同，并由此得到 Ramanujan 恒等式 $phi(X)^2 = phi(X^2)^2 + 4 X Psi(X^4)^2$。超 Virasoro 真空特征式的奇数阶矩由椭圆对称性消失，其二阶矩在尖点 $1/2$ 处有乘积型恒等式，而对数导数给出系数的递推 $n a_n = sum_(d = 1)^n c_A (d) a_(n - d)$，其中 $a_n$ 为相应级数的第 $n$ 项系数，$c_A (d)$ 由 $d$ 的按奇偶分组的除数和给出。

== 马斯形式、庞加莱级数、Theta 函数与月影群

设 $cal(H) = lr(\{ z in bb(C) | op("Im") z > 0 \})$，并写 $z = x + i y$。其上的双曲拉普拉斯算子为
$ Delta_"hyp" = -y^2 (partial_x^2 + partial_y^2). $
它对实平移与正伸缩不变，而幂函数 $z arrow.r y^s$ 是它的特征函数，特征值为 $s(1 - s)$，这只需直接求导即得。尖点处的增长条件是区分各类自守函数的关键。

#definition[Maass 形式与 Maass 尖点形式][设 $Gamma$ 为 $op("GL")_2(bb(R))$ 的子群。$cal(H)$ 上的光滑函数 $f$ 称为 $Gamma$ 的、特征值为 $lambda$ 的 Maass 形式，若 $f$ 在 $Gamma$ 下不变，满足 $Delta_"hyp" f = lambda f$，并且在 $Gamma$ 的每个尖点处至多多项式增长。若此外 $f$ 在每个尖点处快速衰减，且在每个尖点处的常数 Fourier 项消失，则称 $f$ 为 Maass 尖点形式。]

此处“多项式增长”“快速衰减”与“常数项消失”均指把尖点拉回无穷远点后，对虚部趋于无穷的函数 $y arrow.r f(x + i y)$ 逐个成立。

设 $k >= 3$ 为整数，$m in bb(Z)$。一级庞加莱级数是最基本的全纯模形式构造之一。

#definition[一级庞加莱级数][对互素整数对 $(c, d)$，任取 $gamma in op("SL")_2(bb(Z))$ 使其第二行为 $(c, d)$，并令
$ G_k(z, m) = frac(1, 2) sum_(lr((c, d) in bb(Z)^2, op("gcd")(c, d) = 1)) frac(e^(2 pi i m gamma(z)), (c z + d)^k). $
该定义与 $gamma$ 的选取无关。]

对任意整数指标 $m$，该级数在上半平面全纯，并在斜作用下是权 $k$ 的模形式；当 $m = 0$ 时它就是归一化的 Eisenstein 级数。偶权且 $m >= 1$ 时它是尖点形式；偶权且 $m <= 0$ 时，乘以判别式的 $-m$ 次幂即可消去其极点，而由于判别式在上半平面不为零，这一乘积的零点与 $G_k(z, m)$ 的零点相同。当 $m >= 1$ 或 $m = 0$ 时，$G_k(z, m)$ 在无穷远点的主部恰为指数项 $e^(2 pi i m z)$。

为了研究 $G_k$ 的零点，取单位圆弧 $z = e^(i theta)$，$0 < theta < pi$，并作实值化
$ H_(k,m)(theta) = e^(2 pi m sin theta) e^(i k theta slash 2) G_k(e^(i theta), m), $
其中取实部。偶权 $k >= 3$ 时有精确分解
$ H_(k,m)(theta) = 2 cos b_(k,m)(theta) + T_(k,m)(theta), quad b_(k,m)(theta) = frac(k theta, 2) + 2 m pi cos theta. $
摄动项 $T_(k,m)$ 由来自 $(c, d) = plus.minus (1, 1)$ 与 $(c, d) = plus.minus (1, -1)$ 的两个显式包络项以及范数 $c^2 + d^2 >= 5$ 的尾项组成，后者在 $theta in [pi slash 2, 2 pi slash 3]$ 上由 Chebyshev 壳层给出的一致界控制。当 $m <= 0$ 时相位 $b_(k,m)$ 在该弧上严格递增，且有 $abs(T_(k,m)(theta)) < 2$，只要 $k >= 4$ 为偶数且 $m <= -1$ 或 $k >= 10$。

将偶数 $k$ 写成 $k = 12 m(k) + s$，其中 $s in lr(\{0, 4, 6, 8, 10, 14\})$，并令 $r_k = k op("mod") 4$。变号点 $beta_(k,m)^(j)$ 由
$ b_(k,m)(beta_(k,m)^(j)) = lr((frac(k + r_k, 4) + j)) pi $
确定，在这些点上 $cos b_(k,m)$ 的符号为 $(-1)^((k + r_k) slash 4 + j)$。它们与余弦主项的零点严格交错。

#theorem[单位圆弧上零点的唯一性与局部化][设 $k >= 4$ 为偶数，$m <= 0$，且 $m <= -1$ 或 $k >= 10$。对每个 $1 <= i <= m(k) - m$，$H_(k,m)$ 在开区间 $(beta_(k,m)^(i-1), beta_(k,m)^(i))$ 内恰有一个零点；这些零点给出 $H_(k,m)$ 在 $(pi slash 2, 2 pi slash 3)$ 内的全部零点，并且都是单零点。]

#proof[在相邻变号点处 $H_(k,m)$ 的符号相反，故每个区间中至少有一个零点；又 $abs(T_(k,m)) < 2$ 排除了余弦主项的额外零点。另一方面，对乘以判别式幂所得模形式应用价公式，可知非椭圆标准代表元上的零点阶数之和不超过 $m(k) - m$，从而每个区间中的零点恰好一个。]

由此还可得到标准基本域内全部零点的完整定位，并给出一类保号位移判据，用以比较精确零点与余弦主项零点之间的距离。

Kac 的自守斜作用作用于 $cal(H) times V times bb(C)$ 上的函数，其在偶整数权下满足上同调关系。借助它可以统一处理 Dedekind eta 函数与各类 theta 函数。

#definition[Kac Theta 函数与带特征标的 Mumford Theta 函数][对正整数 $m$ 及整数 $j, a, b$，定义
$ theta_(j, m)(tau, z) = sum_(n in bb(Z)) e^(2 pi i m (n + frac(j, 2m)) z + 2 pi i m (n + frac(j, 2m))^2 tau), $
$ theta_(a, b)(tau, z) = sum_(n in bb(Z)) e^(pi i (n + a slash 2)^2 tau + 2 pi i (n + a slash 2)(z + b slash 2)). $
二者的级数均绝对收敛。]

指标 $j$ 以 $2m$ 为周期，且 $theta_(j,m)(tau, -z) = theta_(-j, m)(tau, z)$；它们在 $z$ 的平移与拟周期变换下满足通常的椭圆变换律。Mumford theta 函数则有 Jacobi 三重积表示，并由此得到一般的非消失判据：$theta_(a,b)(tau, z) != 0$，只要 $z$ 避开相应的平移格点。半整数特征标的四种特例 $theta_(00), theta_(01), theta_(10), theta_(11)$ 满足
$ theta_00(tau, z)^2 + theta_01(tau, z)^2 = 2 theta_00(2 tau, 0) theta_00(2 tau, 2 z) $
等倍角公式，以及 Jacobi 导数公式 $theta'_11(tau, 0) = -2 pi eta(tau)^3$。在生成元 $S$、$T$ 及 $S T^2 S$ 下，eta 函数、Kac theta 函数与特征标 $a, b in lr(\{0, 1\})$ 的 Mumford theta 函数都满足显式的模变换公式；偶数水平的相应公式由二次 Gauss 和给出。

最后考虑由 Atkin–Lehner 对合扩充得到的算术群。

#definition[月影群][设 $N in bb(N)$。对每个精确除数 $e parallel N$ 及相应的 Atkin–Lehner 整矩阵 $M$，作行列式为一的重标度 $W_e = e^(-1 slash 2) M in op("GL")_2(bb(R))$。所有这样的 $W_e$ 构成的子群记作 $Gamma_0(N)^+$，称为水平 $N$ 的月影群。]

恒有 $Gamma_0(N) subset Gamma_0(N)^+$，且指数为 $[Gamma_0(N)^+ : Gamma_0(N)] = 2^(omega(N))$，其中 $omega(N)$ 是 $N$ 的不同素因子个数。当 $N$ 无平方因子时，$Gamma_0(N)^+$ 恰为 $Gamma_0(N)$ 在 $op("GL")_2(bb(R))$ 中的行列式为一的正规化子；其射影像为余有限的 Fuchsian 群，且只有一个尖点轨道。此时 $X_0(N) -> X_0(N)^+$ 是次数 $2^(omega(N))$ 的 Galois 覆盖，并满足 Riemann–Hurwitz 公式
$ 2 g(X_0(N)) - 2 = 2^(omega(N)) (2 g(X_0(N)^+) - 2) + R. $
椭圆轨道的稳定子阶只取 $1, 2, 3, 4, 6$ 五个值，其中二阶轨道的个数可由 Hurwitz 类数与迹为零的 Atkin–Lehner 矩阵的分类显式计算。结合 Gauss–Bonnet 面积公式与椭圆亏格之和，便得到 $X_0(N)^+$ 亏格的可计算有理表达式，并可与由函数域定义的代数亏格相等同。

#theorem[素数水平月影群的低亏格分类][对素数 $p$，$g(Gamma_0(p)^+) <= 3$ 当且仅当 $p$ 属于下列四组之一：
$ lr(\{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 47, 59, 71\}), $
$ lr(\{37, 43, 53, 61, 79, 83, 89, 101, 131\}), $
$ lr(\{67, 73, 103, 107, 167, 191\}), $
$ lr(\{97, 109, 113, 127, 139, 149, 151, 179, 239\}), $
它们分别对应亏格 $0, 1, 2, 3$。特别地，$p > 239$ 时亏格至少为 $4$。]

#proof[将椭圆轨道计数代入亏格的有理公式，逐个素数计算即可；四个列表外的素数给出非负亏格中的更大值。]

== 实解析 Eisenstein 级数、类不变量与 Atkin–Lehner 迹公式

设 $g in "GL"_2^(+)(bb(R))$ 通过分式线性变换作用于上半平面 $cal(H)$，记 $u = sqrt(op("det") g)$，并写 $g dot i = x + i y$，其中 $y > 0$。

#definition[二维 Iwasawa 分解][存在唯一的 $u > 0$、$x in bb(R)$、$y > 0$ 与 $theta in bb(R)$，使得
$ g = u dot mat(delim: "(", sqrt(y), x / sqrt(y); 0, 1 / sqrt(y)) dot mat(delim: "(", cos theta, -sin theta; sin theta, cos theta)) $，
其中 $u = sqrt(op("det") g)$，$x + i y = g dot i$，而旋转因子由 $g$ 的第二行 $(c, d)$ 给出为 $e^(i theta) = (d - i c) / sqrt(c^2 + d^2)$。]

对整数 $q$ 与复数 $s_1, s_2$，Montoro 的特征函数为 $f_(q, s_1, s_2)(g) = u^(s_1 + s_2) y^((s_1 - s_2 + 1) / 2) e^(i q theta)$。它关于左乘正抛物子群 $Gamma_(+)^infinity = chevron.l T chevron.r$ 的元素不变，因而下降为陪集空间 $Gamma_(+)^infinity without "SL"_2(bb(Z))$ 上的函数；求和即得实解析 Eisenstein 级数
$ E f_q(g, s_1, s_2) = sum_(gamma in Gamma_(+)^infinity without "SL"_2(bb(Z))) f_(q, s_1, s_2)(gamma g) $，
其 zeta 完备化为 $E^("♯") f_q = op("zeta")(s_1 - s_2 + 1) E f_q$，单变量截面为 $s |-> E f_q(g, s - 1/2, -s + 1/2)$。

对 $z = x + i y in cal(H)$，平面格 $Lambda_z = bb(Z) z + bb(Z) subset bb(C)$ 的余面积为 $y$，其对偶格为 $Lambda_z^star = (i / y) Lambda_z$。相应的矩阵 $u_z = y^(-1) mat(delim: "(", x^2 + y^2, x; x, 1)$ 对称正定、行列式为 $1$，并满足 $u_z^(-1) = J^T u_z J$，其中 $J = mat(delim: "(", 0, 1; -1, 0)$。在 $op("Re")(s) > 1$ 时，权 $0$ 的截面正是 $u_z$ 的 Epstein zeta 函数。调和 Gaussian theta 级数
$ Theta_(z, +)^(k)(t) = sum_(v in Lambda_z) overline(v)^(2k) "exp"(- pi t abs(v)^2 / y) $
及其以 $v^(2k)$ 代替 $overline(v)^(2k)$ 的变体满足自对偶反演 $Theta_(z, +)^(k)(1 / t) = t^(2k + 1) Theta_(z, +)^(k)(t)$；当 $k >= 1$ 时它们在 $(0, infinity)$ 上连续并在 $t -> infinity$ 时指数衰减，因而与自身组成权 $2k + 1$、根数 $1$ 的强函数方程对。

#theorem[实解析 Eisenstein 级数的解析延拓与函数方程][完备函数 $Lambda_q(g, s)$ 在 $q$ 为奇数时恒为零，在 $q = 0$ 时为 $u_(g dot i)$ 的完备 Epstein zeta 函数，其余情形由 $Gamma$ 因子与 $y$ 的幂给出。它在 $bb(C)$ 上亚纯并满足 $Lambda_q(g, s) = Lambda_q(g, 1 - s)$。相应的 $E^("♯")_("cont") f_q(g, s)$ 在 $q != 0$ 时为整函数；在 $q = 0$ 时于 $s = 1$ 有留数为 $pi$ 的单极点，于 $s = 0$ 取值 $-1$，并在负整数处有平凡零点。当 $q$ 为非零偶数时，平凡零点位于 $-n - abs(q) / 2$。延拓在其整个定义域上仍对左乘 $"SL"_2(bb(Z))$ 不变。]

#proof[权 $0$ 情形归结为 Epstein zeta 函数的延拓与函数方程；一般权由调和 theta 级数的 Poisson 反演给出。奇数权的消失与右旋转等变性来自特征函数中旋转因子的奇偶性。]

Jacobi 的 theta 常数给出椭圆模函数 $lambda(tau) = theta_2(0, e^(pi i tau))^4 / theta_3(0, e^(pi i tau))^4$，它在上半平面处处非零，并可写成水平 $2$ 的 Siegel 函数的四次幂之商。Klein 绝对不变量为 $J(tau) = 4 / 27 dot (1 - lambda(tau) + lambda(tau)^2)^3 / (lambda(tau)^2 (1 - lambda(tau))^2)$。沿虚轴 $tau = i sqrt(r)$，记奇异值 $lambda^*(r) = theta_2(0, e^(-pi sqrt(r)))^2 / theta_3(0, e^(-pi sqrt(r)))^2$，则 $lambda(i sqrt(r)) = lambda^*(r)^2$。Ramanujan 的类不变量 $G_r$ 及其伴侣 $g_r$ 由这些 theta 常数的无穷乘积给出。

#theorem[类不变量与奇异值][对任意 $r > 0$，有 $1728 J(tau) = j(tau)$，从而
$ j(i sqrt(r)) = 64 (4 G_r^24 - 1)^3 / G_r^24 $，且 $lambda^*(r) = sqrt(g_r^24 + 1) - g_r^12$。此外 $G_(1 / r) = G_r$，$g_(4 r) = 2^(1 / 4) g_r G_r$，$lambda^*(r / 4) = 2 sqrt(lambda^*(r)) / (1 + lambda^*(r))$，并且 $lambda^*(1) = 1 / sqrt(2)$、$G_1 = 1$。]

#proof[由 Jacobi 三重积公式与水平 $2$ 的 Siegel 函数的变换律，把 $j$ 表成 $lambda$ 的有理函数，再代入虚轴上的乘积表达式；各恒等式随之化为乘积的代数变形。]

转向模曲线。设 $N >= 1$，$X_0(N)$ 为 $Gamma_0(N)$ 作用于上半平面并添入尖点所得的紧化模曲线，$j_(Gamma_0(N)) : X_0(N) -> hat(bb(C))$ 为经由 $X(1) tilde.eq hat(bb(C))$ 的有限全纯覆盖。拉回给出函数域的嵌入 $bb(C)(j) arrow.r.hook cal(M)(X_0(N))$，Fricke 扭曲则给出模函数 $j_N = j compose W_N$。每点 $x in X_0(N)$ 的局部环给出一个代数位置，由此得到双射 $X_0(N) tilde.eq op("Place")(cal(M)(X_0(N)) / bb(C))$；函数域的代数亏格与曲面亏格一致并有闭公式，其典范 Weil 微分除子等同于 $j_(Gamma_0(N))^*(d t)$ 的除子。

#theorem[Riemann–Roch 同构][设 $k >= 1$。权 $2$ 的亚纯微分形式 $j'(tau) = (d j) / (d tau)$ 在上半平面全纯并满足权 $2$ 的变换律，其在 $tau in cal(H)$ 处的消失阶为 $op("ord")_tau (j') = abs(op("Stab")_("PSL"_2(bb(Z)))(tau)) - 1$，在尖点 $infinity$ 处 $q$ 展开的阶为 $-1$。令 $D_(2 k)$ 为由尖点与 $j'$ 的零点按 $k$ 加权所得的除子，则 $f |-> f / (j')^(k)$ 给出线性同构 $S_(2 k)(Gamma_0(N)) tilde.eq L(D_(2 k))$；$k = 1$ 时 $D_2$ 即典范除子。]

#proof[尖点处 $j'$ 的阶为 $-1$，而 $f$ 在尖点至少一阶消失，故 $f / (j')^(k)$ 落在 $L(D_(2 k))$ 中；反向由上半平面内 $j'$ 的零点阶与 $Gamma_0(N)$ 的椭圆点稳定子阶数相容得到。]

对 $D_(2 k)$ 的次数应用 Riemann–Roch 定理，即得 $dim_(bb(C)) S_(2 k)(Gamma_0(N))$ 的闭式维数公式；例如 $dim_(bb(C)) S_2(Gamma_0(11)) = 1$。

最后设 $N$ 无平方因子，$d parallel N$ 且 $d != 1$。行列式为 $d$、左下元为正的迹零 Atkin–Lehner 矩阵，与判别式 $-4 d$ 且满足 $N divides a$、$2 d divides b$ 的正定二元二次型一一对应；左陪集 $"SL"_2(bb(Z)) / Gamma_0(N)$ 又与各素因子 $p divides N$ 处的射影直线坐标组一一对应。因此这类矩阵的 $Gamma_0(N)$-共轭类有限，其 Hurwitz 和 $sum_M 2 / abs(op("Stab")_(Gamma_0(N))(M))$ 可由二次型枚举。每个这样的 $d$ 给出 $X_0(N)$ 上的 Atkin–Lehner 双全纯对合 $w_d$，它非平凡且不固定任何尖点；内部点被 $w_d$ 固定，当且仅当它由某个 Atkin–Lehner 矩阵的不动点代表。阶 $2$ 的椭圆点仅在 $d = 2$ 时被固定，且从不被迹零矩阵固定；阶 $3$ 的椭圆点恰在 $d = 3$ 时被固定，被迹零矩阵固定也当且仅当 $d = 3$。$w_d$ 的不动点集有限，其基数与带符号的不动点和由上述 Hurwitz 和与椭圆点计数给出。

#theorem[Atkin–Lehner 迹公式][设 $N >= 1$ 无平方因子，$d parallel N$，$d != 1$，$k >= 1$。归一化 Atkin–Lehner 算子 $W_d$ 在 $S_(2 k)(Gamma_0(N))$ 上的迹，等于 $w_d$ 在 $X_0(N)$ 上的带符号不动点之和，即由迹零 Atkin–Lehner 矩阵的 Hurwitz 和以及阶 $2$、阶 $3$ 椭圆点的贡献给出。]

#proof[经 Riemann–Roch 同构把尖点形式看作 $L(D_(2 k))$ 中的截面，在 $w_d$ 的不动点集上作 Lefschetz 型计算；不动点数据由二次型枚举与椭圆点分类给出。]

== 椭圆曲线的模性、Siegel 模形式与费马大定理

设 $E$ 为 $bb(Q)$ 上的 Weierstrass 曲线，$a_n(E)$ 为其 $L$-函数在 $n$ 处的 Dirichlet 系数，新形式 $f$ 的 Fourier 系数记为 $a_n(f)$。

#definition[模性][称 $bb(Q)$ 上的椭圆曲线 $E$ 是模的，若存在正整数 $N$ 以及权 $2$、级 $N$、特征标平凡的新形式 $f$，使得 $a_n(f) = a_n(E)$ 对一切 $n >= 1$ 成立。]

由于权 $2$ 的级 $1$ 尖点形式空间为零，不存在级 $1$ 的权 $2$ 新形式，故模级必满足 $N >= 2$，而此下界是锐的。判别式 $Delta$ 给出级 $1$、权 $12$ 的 Hecke 特征形式；奇权新形式不可能具有平凡特征标，因为特征标在 $-1$ 处的值为 $(-1)^k$。

#theorem[强重数一与系数域][设 $f$ 与 $g$ 是权 $2$、特征标平凡的新形式，其 Fourier 系数都与同一个 $bb(Q)$ 上椭圆曲线 $E$ 的 $a_n(E)$ 相等。则 $f = g$，且它们的系数域等于 $bb(Q)$。]

#proof[重数一由 Hecke 算子在几乎所有素数处作用相同推出；系数域的有理性则由 Hecke 递推与 $a_n(E)$ 的有理性得到。]

椭圆曲线的光滑性不可省略：尖点三次曲线 $Y^2 = X^3$ 的判别式为零，其局部 Euler 因子恒为 $1$，而 Hecke 递推 $a_(p^2) = a_p^2 - p^(k-1)$ 在素数 $p > N$ 处与之矛盾，因此任何级与权的新形式都不能与它匹配。

#theorem[Katz 奇偶判别][设 $W$ 为数域 $K$ 上的椭圆曲线。若 $W$ 有 $K$-有理的 $2$-挠点，则在每个不整除 $2$ 的良约化素位 $v$ 处，局部 Frobenius 迹 $a_v(W)$ 为偶数；若 $W$ 没有 $K$-有理的 $2$-挠点，则在任意给定的有限素位集之外存在 $v$ 使 $a_v(W)$ 为奇数。]

#proof[偶数情形由有理 $2$-挠点给出模 $2$ 表示的不动直线得到；奇数情形用 Chebotarev 密度定理取到迹为 $1$ 的 Frobenius。]

限制 $5 <= p$ 是锐的：对任意特征零域，曲线 $y^2 = x^3 - x$ 以 $(0, 0)$ 为有理 $2$-挠点，其模 $2$ 表示可约；在全实域上，$y^2 = x^3 - x$ 与 $y^2 = x^3 + 4x$ 构成一对 $2$-同源、良约化且各素位 Frobenius 迹相同的曲线。

一般理论方面，设 $bb(H)_g$ 为 $g$ 阶 Siegel 上半空间。给定表示 $rho : "GL"_g(bb(C)) -> "GL"(V)$ 与 $gamma in "Sp"_(2g)(bb(R))$，权 $rho$ 的 slash 算子为

$ (F mid_rho gamma)(tau) = rho(J(gamma, tau))^(-1) F(gamma tau) $

它满足右作用律 $(F mid_rho gamma_1) mid_rho gamma_2 = F mid_rho (gamma_1 gamma_2)$；标量权 $k$ 时取 $op("det")(C tau + D)^(-k)$。全纯且具有收敛 Fourier 展开的函数称为 Siegel 模形式，其展开支撑在半整正半定矩阵上；尖形式还要求在退化边界上消失。Siegel $Phi$-算子由 $(Phi F)(tau') = lim_(t -> infinity) F("diag"(tau', i t))$ 定义，它把 Fourier 系数 $a(T)$ 送到 $a("diag"(T', 0))$，与分块辛嵌入交换，并在尖形式上恒为零。亏格为 $1$ 时，$"Sp"_2(bb(R))$ 与 $"SL"_2(bb(R))$ 自然同构，权 $k$ 的 Siegel 模形式与尖形式分别线性同构于经典模形式与尖形式。

Jacobi 形式是 $bb(H) times bb(C)$ 上同时满足 Eichler–Zagier 的权 $k$、指数 $m$ slash 作用与 Heisenberg 平移作用的函数。平移的一般复合律带有相位因子 $e^(4 pi upright("i") m mu_1 nu_2)$，在整格上该相位消失。指数为零时，Jacobi 形式与 $z$ 无关并等同于经典模形式，而 Jacobi 尖形式只能为零。

设 $p >= 5$ 为素数，$K = bb(Q)(zeta_p)$，$K^+$ 为复共轭的不动域即最大实子域。则 $K^+$ 全实，$[K^+ : bb(Q)] = frac(p-1, 2)$，单位秩为 $frac(p-3, 2)$，挠子群阶为 $2$，且 $K^+ slash bb(Q)$ 阿贝尔。对 $a in (bb(Z)/p bb(Z))^times$，分圆单位 $xi_a = zeta_p^(e_a) (1 - zeta_p^a)/(1 - zeta_p)$ 属于 $cal(O)_(K^+)^times$。取 $(bb(Z)/p bb(Z))^times$ 的生成元 $g$，令 $v_k = product_(b) (sigma_b xi_g)^(n_b)$，其中 $n_b$ 是 $b^(p-1-k)$ 的标准代表，Kummer 单位定义为 $eta_k = v_k^(p-1)$；它落在分圆单位群中，并张成模 $p$ 次幂的 $omega_p^k$-特征空间。

#lemma[Kummer 同余][设 $p >= 5$ 为素数，$2 <= k <= p-3$ 为偶数。若 $p$ 整除 Bernoulli 数 $B_k$ 的分子，则在 $cal(O)_K$ 中有 $eta_k - 1 in (zeta_p - 1)^p cal(O)_K$。]

截断指数同态 $cal(O)_K -> (bb(Z)/p bb(Z))[X]/(X^(p-1))$ 与 Teichmüller 特征给出上述特征空间的下降；处处非分歧阿贝尔扩张的 Artin 映射 $op("Cl")(K) -> "Gal"(L/K)$ 为满射，并关于底域自同构的共轭等变。

称权 $2$ 的 Hilbert 新形式 $f$ 有匹配椭圆曲线，若存在全实域 $K$ 上的椭圆曲线，其局部 $L$-因子与 $f$ 的 Hecke 特征值处处相同；Eichler–Shimura 猜想断言 $K$ 上每个特征值域为 $bb(Q)$ 的权 $2$ Hilbert 新形式都有匹配椭圆曲线。系数域严格大于 $bb(Q)$ 的新形式不可能有匹配椭圆曲线，这是基例处的阻碍。

#theorem[Hilbert 模性][全实数域上的每条椭圆曲线都是 Hilbert 模的。全实域上每个特征值域为 $bb(Q)$ 的权 $2$ Hilbert 新形式都有匹配椭圆曲线；特别地，当次数为奇数时 Eichler–Shimura 猜想成立。]

#proof[模性提升定理给出模 $p$ 表示的提升；结合 Katz 的 $m = 2$ 奇偶判别排除缺少 $2$-挠点的匹配曲线，再由水平下降与模 $p$ 不可约性定理处理余下的级。]

回到 $bb(Q)$：每条椭圆曲线都有导子级模性，因而其 $L$-函数整延拓到 $bb(C)$。Gross–Zagier–Kolyvagin 定理进一步断言，解析秩为 $0$ 时有理点群与 Tate–Shafarevich 群均有限，解析秩为 $1$ 时有理点群的秩为 $1$ 且 Tate–Shafarevich 群有限；在 BSD 猜想下，秩为零当且仅当中心值不为零。

#corollary[费马大定理][对每个整数 $n >= 3$，方程 $x^n + y^n = z^n$ 没有非零整数解；等价地，若 $x^n + y^n = z^n$，则 $x y z = 0$。]

#proof[由有理数域上的模性定理、Frey 曲线模 $p$ 表示的不可约性以及 Hilbert 模形式的水平下降，得到模性提升所需的条件，从而排除非平凡解。]

下界 $n >= 3$ 是锐的：$(3, 4, 5)$ 是 $n = 2$ 的非零解，$(1, 1, 2)$ 是 $n = 1$ 的非零解；在 $bb(R)$ 上，对每个非零 $n$ 都有解 $(1, 1, 2^(1/n))$；在 $bb(Z)/5bb(Z)$ 中，$(1, 2, 4)$ 是 $n = 3$ 的非零解。

== 乘法特征与 Möbius 函数的渐近分析

乘法特征既是有限群上的正交基，又是 L 级数的系数。本节先给出乘法特征的代数结构与正交关系，再转向 Möbius 函数的和式估计。

#definition[乘法特征][设 $M$ 为交换幺半群，$R$ 为带零元的交换幺半群。$M$ 上取值于 $R$ 的乘法特征是满足 $chi(1)=1$ 与 $chi(x y)=chi(x)chi(y)$ 的映射 $chi : M -> R$，并且当 $x$ 不是 $M$ 的单位时 $chi(x)=0$。全体乘法特征在逐点乘法下构成交换幺半群。]

特征沿反映单位的幺半群同态拉回，并沿乘法等价与有限直积协变地搬运：直积上的特征与各因子上特征的外部乘积一一对应，外部乘积的阶是各因子阶的最小公倍数。拉回要求同态反映单位，这一条件不可去除，整数环到有理数域的嵌入便是反例。满足 $chi(-1)=1$ 的特征称为偶特征，它们构成一个子群；在 $2 != 0$ 的整环上，若存在奇特征，则该子群在特征群中的指数为 $2$。

#theorem[Dedekind 线性无关性][设 $R$ 为整环，$M$ 为交换幺半群。不同的 $R$-值乘法特征 $chi_1, dots, chi_n$ 在函数空间 $M -> R$ 中线性无关；限制到单位群后仍线性无关。若 $M^times$ 有限，则 $M$ 上的 $R$-值乘法特征不超过 $op("card") M^times$ 个。]

#proof[设存在非平凡关系并取项数最少者，其系数均非零。取 $a$ 使 $chi_1(a) != chi_n(a)$，将关系在 $a x$ 处取值后减去原关系乘以 $chi_n(a)$，便得到不含 $chi_n$ 而 $chi_1$ 的系数仍非零的更短关系，矛盾。]

#theorem[列正交性][设 $M^times$ 有限，$R$ 为含有阶为 $M^times$ 的指数的单位根的交换环。则特征群与 $M^times$ 等势，并且对任意 $a,b in M$，
$ sum_chi chi(a) chi^(-1)(b) = cases(op("card") M^times & "若" a=b "是单位", 0 & "其余情形") . $]

由此得到乘法 Fourier 变换的卷积定理、反演公式与 Parseval 恒等式。单位群子群 $H$ 的零化子与商群 $M^times slash H$ 的特征群典范同构，相应的示性公式给出 $H$ 的指数；$n$-挠特征则给出 $n$ 次幂的示性函数。设 $chi$ 的阶为 $n$，$u$ 为单位且 $chi(u)$ 的阶为 $d_u$，则 Galois 迹有闭式
$ sum_(0 <= r < n, "gcd"(r,n)=1) chi^r(u) = mu(d_u) frac(phi(n), phi(d_u)) , $
且同轨道的两个 Galois 迹的二阶矩为 $phi(n) op("card") M^times$，异轨道时为零。

#theorem[Davenport–Hasse 关系][设 $E slash K$ 为有限域的有限扩张，$R$ 为整环，$chi$ 为 $K$ 上取值于 $R$ 的乘法特征，$psi$ 为加法特征，二者不同时平凡。记 $chi_E$、$psi_E$ 为分别与范数、迹复合所得的特征，$g$ 为 Gauss 和，则
$ g(chi_E, psi_E) = (-1)^([E:K]-1) g(chi, psi)^([E:K]) . $
对满足 $chi_1 chi_2 != 1$ 的乘法特征，Jacobi 和满足同样的关系。]

#proof[以 $chi$ 与 $psi$ 扭曲首一多项式，相应的形式级数在非平凡情形退化为一次式；把 Gauss 和的幂按 $E$ 中元素的最小多项式分组，并与不可约多项式的除子和比较，即得所需关系。]

多变量 Jacobi 和 $J(chi_1, dots, chi_m) = sum_(x_1+dots+x_m=1) product_(i=1)^m chi_i(x_i)$ 满足 Gauss–Jacobi 分解与递推；非平凡复特征满足 Weil 界 $abs(J) <= q^((m-1)/2)$，当 $product_i chi_i != 1$ 时取等号。由此，仿射对角超曲面的点数可展开为 Jacobi 和，并得到相应的 Hasse–Weil 界。

#theorem[Möbius 函数的渐近估计][记 $M(x) = sum_(n<=x) mu(n)$。存在 $C,c>0$，使对一切 $x>=3$ 有 $abs(M(x)) <= C x e^(-c sqrt("log" x))$。因此对每个实数 $A$ 存在 $C_A>0$ 使 $abs(M(x)) <= C_A x slash ("log" x)^A$，并且 $sum_(n=1)^infinity mu(n)/n = 0$，其部分和以任意多对数阶衰减。]

#proof[用截断 Perron 公式把 $M(x)$ 表示为 $1 slash zeta$ 的积分，在 de la Vallée Poussin 零点自由带上使用 $1 slash zeta$ 的对数增长界并将积分路径左移，即得指数型节省。]

同样方法给出 Siegel–Walfisz 型估计：对每个 $A>0$，当 $x>=3$、$q <= ("log" x)^A$ 且 $chi$ 为模 $q$ 的非主特征时，$abs(sum_(n<=x) mu(n)chi(n)) <= C x e^(-c sqrt("log" x))$；限制于与 $q$ 互素的整数或任意算术级数时结论相同，因而 $sum_("gcd"(n,q)=1) mu(n)/n = 0$。另一方面，Littlewood 的等价定理断言，黎曼猜想成立当且仅当对每个 $epsilon>0$ 有 $M(x) = O(x^(1/2+epsilon))$。Vaughan 恒等式把 $mu$ 分解为两个短区间和、一个第一类卷积与一个双线性项，其中第一类权被除数函数控制且支集有限，由此得到有理逼近附近的指数和估计与劣弧上的消去。

#theorem[Davenport 的一致估计][对每个实数 $A$ 存在 $C>0$，使对一切 $X>=3$ 与 $alpha in bb(R)$，
$ abs(sum_(n<=X) mu(n) e(n alpha)) <= C X slash ("log" X)^A , $
其中 $e(t)=e^(2 pi i t)$。又记 $tilde(B)_1$ 为第一周期 Bernoulli 函数，则级数 $sum_(k>=1) frac(mu(k), k) tilde(B)_1(k theta)$ 在 $bb(R)$ 上一致收敛于 $-frac("sin"(2 pi theta), pi)$。]

#proof[把 Vaughan 的双线性分解与 Siegel–Walfisz 型估计结合，并按 $alpha$ 的有理逼近区分优弧与劣弧。锯齿级数则用截断 Fourier 和的估计 $abs(tilde(B)_1(t)-S_M(t)) <= 1/(2 M norm(t))$ 与二进块估计拼接，得到一致的 Cauchy 收敛。]

== 多重 zeta 值及其变体

设 $s = (s_1, dots, s_r)$ 为正整数的指标。

#definition[多重 zeta 值与星值][
$ zeta(s_1, dots, s_r) = sum_(n_1 > n_2 > dots > n_r >= 1) frac(1, n_1^(s_1) dots n_r^(s_r)) $
把严格不等号换成弱不等号 $n_1 >= n_2 >= dots >= n_r >= 1$ 所得的和记作 $zeta^ast(s_1, dots, s_r)$，称为多重 zeta 星值。
]

深度一的情形与黎曼 zeta 函数一致：$s >= 2$ 时 $zeta(s) > 0$，且它就是黎曼 zeta 函数在 $s$ 处的值。按首指标分层，可引入有界反序元组的嵌套调和和
$ S(n, r) = frac(1, n+1) sum_(n >= m_1 >= dots >= m_r >= 0) product_(i=1)^r frac(1, m_i + 1) . $

由平方根望远镜求和可得增长界 $S(n, r) <= frac(2^r, sqrt(n+1))$；因此对 $k >= 1$ 级数 $sum_(n=0)^infinity frac(S(n, r), (n+1)^k)$ 收敛，并且
$ zeta^ast(k+1, 1, dots, 1) = sum_(n=0)^infinity frac(S(n, r), (n+1)^k) , $
其中指标末尾的 $1$ 重复 $r$ 次。

#proof[把反序元组按首指标分层，对每一层用平方根望远镜求和即得增长界；收敛性与求和公式随即由分层展开得到。]

#theorem[深度二的调和 stuffle 关系][
若 $s_1 >= 2$、$s_2 >= 1$，则
$ zeta^ast(s_1, s_2) = zeta(s_1, s_2) + zeta(s_1 + s_2) . $
]
#proof[将反序对 $(n_1, n_2)$ 分成 $n_1 > n_2$ 与 $n_1 = n_2$ 两类：前者给出 $zeta(s_1, s_2)$，后者给出 $zeta(s_1 + s_2)$。]

特别地 $zeta^ast(s_1, s_2)$ 严格不同于 $zeta(s_1, s_2)$。在积分一侧，沿直线的迭代积分 $integral_a^b f_p(t) dif t dots f_1(t) dif t$ 由单步积分递推定义；它对各个形式是线性的，可以与级数交换，并满足路径反演对称。单项式核与对数幂核的积分可以精确求出，由此得到多重 polylogarithm 的迭代积分表示，例如
$ integral_0^z frac(dif t, 1 - t) dots frac(dif t, 1 - t) = frac((-log(1 - z))^r, r!) . $
实 polylogarithm $"Li"_k(z) = sum_(n=1)^infinity frac(z^n, n^k)$ 在 $k >= 2$ 时于 $[-1, 1]$ 上连续，$"Li"_2(1) = pi^2 / 6$，并满足欧拉反射恒等式。Arakawa–Kaneko zeta 函数定义为
$ zeta_k(s) = frac(1, Gamma(s)) integral_0^infinity frac(t^(s-1), e^t - 1) "Li"_k(1 - e^(-t)) dif t , $
其两变量 Hurwitz 型扩张只需在被积函数中乘上 $e^(-w t)$。

#theorem[Arakawa–Kaneko 函数在正整数处的值][
对 $k >= 1$ 与 $m >= 1$，有 $zeta_k(m) = zeta^ast(k+1, 1, dots, 1)$，其中末尾的 $1$ 重复 $m-1$ 次。特别地 $zeta_k(1) = zeta(k+1)$，而 $zeta_k(2) = zeta^ast(k+1, 1) != zeta(k+1, 1)$。
]
#proof[展开 $"Li"_k(1 - e^(-t))$ 后逐项积分，展开项的积分恰为某个 $S(n, r)$，再与上面的分层展开比较。]

带符号指标取自 $bb(N)_+ union overline(bb(N)_+)$，相应的交错欧拉和与星和定义为有限交错多重调和和的极限；当首项权的绝对值不小于 $2$ 时级数绝对收敛。深度一的情形可以完全求出：$zeta(overline(1)) = -log 2$，$zeta(overline(s)) = (2^(1-s) - 1) zeta(s)$，其中 $s >= 2$。

#theorem[全二指标的生成乘积][
对 $|z| < 1$，
$ sum_(l=0)^infinity zeta^ast(2, dots, 2) z^(2l) = product_(k=1)^infinity lr((1 - frac(z^2, k^2)))^(-1) = frac(pi z, sin(pi z)) , $
其中指标由 $l$ 个 $2$ 组成。
]
#proof[有限区间上的生成函数是乘积 $product_(k=m)^n (1 - z^2 / k^2)^(-1)$，令 $n$ 趋于无穷再代入欧拉正弦乘积公式。]

同一乘积给出 $zeta(2, dots, 2) = pi^(2m) / (2m+1)!$（$m$ 个 $2$）以及 $zeta^ast(2, dots, 2) = -2 zeta(overline(2m))$。另一方面，Nielsen 型值有积分表示
$ zeta(k+2, 1, dots, 1) = integral_0^1 frac((-log t)^k, k!) frac((-log(1-t))^(n+1), (n+1)!) frac(dif t, t) , $
其中末尾的 $1$ 重复 $n$ 次；分部积分给出对偶 $zeta(k+2, 1, dots, 1) = zeta(n+2, 1, dots, 1)$，其特例为欧拉恒等式 $zeta(2, 1) = zeta(3)$。

#definition[有限多重 zeta 值][
设 $cal(A)$ 是环族 $product_p bb(Z) / p bb(Z)$ 对有限支撑理想作商所得的 Kontsevich–Kaneko–Zagier 环。对半域 $K$ 令
$ H_M^(K)(k_1, dots, k_r) = sum_(1 <= n_1 < dots < n_r <= M) product_(j=1)^r n_j^(-k_j) , $
则 $zeta_(cal(A))(k_1, dots, k_r)$ 是由 $H_(p-1)^(bb(Z) / p bb(Z))(k_1, dots, k_r)$ 逐素数表示的元；把上界换成 $(p-1)/2$ 即得二阶版本 $zeta_(cal(A))^(2)$。
]

#theorem[有限多重 zeta 值的双 shuffle 关系][
在 Hoffman 代数 $frak(H) = bb(Q) chevron.l x, y chevron.r$ 的子代数 $frak(H)^1 = bb(Q) + y frak(H)$ 上，
$ zeta_(cal(A))(f * g) = zeta_(cal(A))(f) zeta_(cal(A))(g), quad zeta_(cal(A))(f "sh" g) = zeta_(cal(A))(f rho(g)) , $
其中 $*$ 是调和 stuffle 积，$"sh"$ 是 shuffle 积，$rho$ 是带符号的指标反演；stuffle 关系对二阶版本同样成立。
]
#proof[对截断多重调和和在半域中逐项展开乘积与 shuffle 和，再对素数逐个作商。]

深度一的经典有限值满足 $zeta_(cal(A))(k) = 0$（$k >= 1$）；二阶版本在偶数权处消失，并满足 $zeta_(cal(A))^(2)(k) = (2 - 2^k) Z_(cal(A))(k)$，其中 $Z_(cal(A))(n)$ 由伯努利数 $B_(p-n) / n$ 逐素数给出，而 $zeta_(cal(A))(1, n-1) = n Z_(cal(A))(n)$。在由若干个 $2$ 夹着一个 $1$ 的块指标上，二阶有限值有显式的二项式闭式。

在 Hoffman 代数的形式幂级数环上，shuffle 积与 stuffle 积按系数延拓，并有 Ihara–Kaneko–Zagier 自同构 $Phi_(c t)^("sh")$ 与 $Phi_(c t)^(*)$，满足
$ F "sh" (1 - c y t)^(-1) = Phi_(c t)^("sh")(F) (1 - c y t)^(-1), quad F * (1 - c y t)^(-1) = Phi_(c t)^(*)(F) (1 - c y t)^(-1) . $

分圆多重 $q$-调和和有精确闭式
$ z_n(2, dots, 2; zeta) = frac((-1)^r, n(r+1)) binom(n+r, 2r+1) (1 - zeta)^(2r) , $
指标由 $r$ 个 $2$ 组成；全三的情形由类似的二项式系数给出。当所有指数至少为 $2$ 时，$n -> infinity$ 的极限是多重 zeta 值的显式双线性组合。最后，重复三次指标的生成函数 $sum_(l=0)^infinity zeta(3, dots, 3) t^l = product_(j=1)^infinity (1 + t / j^3)$ 的零点恰为负立方数 $-m^3$，且都是单零点；而在动机欧拉和代数中，若 $overline(1)$ 不出现在指标中，则一阶无穷小余作用为零，并且有 Zhao 的交错求值 $8^ell zeta(\{1, overline(2)\}_ell) = zeta(\{3\}_ell)$，其首例为 $8 zeta(1, overline(2)) = zeta(3)$。

== 带标号偏序集积分、多重调和和与多重 zeta 值的正则化

设 $X$ 为有限偏序集。其开序多面体为 $Delta_X = lr(\{ t : X -> bb(R) | t_x in (0, 1), thin y < x => t_x < t_y \})$。

#definition[带标号偏序集积分][
设 $L$ 为标号集，$delta : X -> L$，$Omega : L -> bb(R) -> bb(C)$。令
$ J(X, delta) = integral_(Delta_X) product_(x in X) Omega(delta(x))(t_x) dif t . $
]

该积分对序同构不变，在不交并上分解为两个积分之积，在空偏序集上取值 $1$，在单点集上退化为一维积分，并对每个顶点处的密度逐点线性。若各顶点的密度在 $(0, 1)$ 上连续，且在非极大元处为 $O(u^(-1))$、在非极小元处为 $O((1-u)^(-1))$，则积分收敛；特别地，对多重对数的标准密度，当 $norm(delta(x)) <= 1$、极小元处 $delta(x) != 1$、极大元处 $delta(x) != 0$ 时可积。

#theorem[偏序集积分的洗牌分裂与顶点剥离][
设 $a, b in X$ 不可比较且被积函数在 $Delta_X$ 上可积。则零测的超平面 $t_a = t_b$ 把 $Delta_X$ 分成两块，$J(X, delta)$ 等于分别在添加关系 $a < b$ 与 $b < a$ 所得偏序集上的积分之和。给 $X$ 添加一个新的极小元后，先对新顶点的坐标积分，即可把积分化为原偏序集上的积分，密度换成在相应区间上的积分；添加极大元的情形类似。
]

#proof[
零测超平面不影响积分，两侧的区域分别等同于两个扩张偏序集的序多面体；顶点剥离则是对新增坐标应用 Fubini 定理。
]

有限多重调和和是上述积分的离散对应物。设 $R$ 为交换半环，$f_1, dots, f_r : bb(N) -> R$，递归地令
$ Z_n(f_1, f_2, dots, f_r) = sum_(m=1)^n f_1(m) Z_(m-1)(f_2, dots, f_r) , $
空列时取 $1$，并以 $Z_n^star$ 记允许指标相等的星和。二者满足上端点的步进递推，等同于严格递减指标组上的求和，并由 Sakugawa–Seki 反演恒等式相互联系。取全部 $f_i = 1$ 得到重复单位多重调和数 $H_n^{[r]}$，它满足 $H_(n+1)^[r+1] = H_n^[r+1] + H_n^[r]/(n+1)$，非负，且当 $k >= 2$ 时 $sum_n H_n^{[r]}/(n+1)^k$ 收敛。

#definition[多重 q-调和和与分圆特化][
设 $K$ 为域，$q in K$。对指标 $bold(s) = (s_1, dots, s_r)$ 与 $bold(t) = (t_1, dots, t_r)$，令
$ H_n(bold(s); bold(t); q) = sum_(1 <= k_1 < dots < k_r <= n) product_(i=1)^r frac(q^(k_i t_i), [k_i]_q^(s_i)) , quad [k]_q = frac(1 - q^k, 1 - q) . $
若 $zeta$ 为 $n$ 次本原单位根，则分圆多重 q-调和和为 $z_n(bold(s); zeta) = H_(n-1)(bold(s); bold(s) - bold(1); zeta)$。
]

在 $n$ 次本原单位根处，$[k]_zeta$ 对 $1 <= k < n$ 不为零，并有反射关系 $[n-k]_zeta = -zeta^(-k)[k]_zeta$ 与乘积恒等式 $product_(k=1)^(n-1)(1 - zeta^k) = n$。同权情形有闭式 $z_n(\{1\}^r; zeta) = frac(1, n) binom(n, r+1)(1 - zeta)^r$；多重 q-二项式对偶恒等式把这类和表示为带 q-二项式权的反向和，并在本原单位根处给出 $z_n$ 的显式表示。

#theorem[分圆多重 q-调和和的极限][
设 $zeta_n = e^(2 pi i / n)$。对任意 $a, b in bb(N)$，极限 $xi(\{1\}^a, 2, \{1\}^b) = lim_(n -> infinity) z_n(\{1\}^a, 2, \{1\}^b; zeta_n)$ 存在，且
$ xi(\{1\}^r) = frac((-2 pi i)^r, (r+1)!), quad xi(\{3\}^r) = frac(1 + (-1)^r, (r+1)(3r+2)!) (-2 pi i)^(3r), quad xi(2) = pi^2 / 3 . $
]

#proof[
把外层求和按携带权 $2$ 的指标分组，并利用弦长下界 $abs([k]_(zeta_n)) >= frac(2, pi) min(k, n-k)$ 与 $n(1 - zeta_n) -> -2 pi i$，即可得到各项的一致可和估计。
]

复多重对数 $op("Li")_(s_1, dots, s_r)(z)$ 在深度 $1$ 时与经典多对数一致。Nielsen 多对数 $S_(n,p)(z) = op("Li")_(n+1, \{1\}^(p-1))(z)$ 在单位圆盘内满足 $op("Li")_(k+1, \{1\}^r)'(z) = op("Li")_(k, \{1\}^r)(z)/z$ 与 $op("Li")_(\{1\}^r)(z) = (-log(1-z))^r/r!$，沿圆周与径向的导数和积分公式给出它与 zeta 值的联系。实多对数满足同一微分递推、倍角恒等式 $op("Li")_k(z) + op("Li")_k(-z) = 2^(1-k) op("Li")_k(z^2)$、Landen 的双对数与三对数函数方程及负半轴反演公式；特别地 $op("Li")_2(1)^2 = frac(5,2) op("Li")_4(1)$，且 $integral_0^1 log(1+x)^2 / x dif x = frac(1,4) zeta(3)$。

Hoffman 的多重 t 值只取奇数分母，可写成偏移为 $-1/2$ 的升序多重 Hurwitz zeta 值乘以 $2^(-k_1-dots-k_r)$；它们在可容许指标上绝对收敛，被对应的多重 zeta 值控制，并满足 $t(k) = (1 - 2^(-k)) zeta(k)$、$t(1,2) = -frac(1,2) t(3) + t(2) log 2$ 与 $t(\{2\}^n) = pi^(2n)/(2^(2n)(2n)!)$。在 $0 < q < 1$ 时，Bradley–Zhao 与 Schlesinger–Zudilin 的两种 q-多重 zeta 值分别由 $product_i q^((m_i+1)(k_i-1))/(1-q^(m_i+1))^(k_i)$ 与 $product_i q^((m_i+1)k_i)/(1-q^(m_i+1))^(k_i)$ 在严格递减指标组上求和得到，二者绝对收敛，且 $lim_(q -> 1) (1-q)^("wt"(bold(k))) zeta_q^("BZ")(bold(k)) = zeta(bold(k))$；相应的两种指标对偶均为对合。

交错块欧拉和由指标列 $(1, overline(2))$ 重复 $ell$ 次给出。记 $T_ell(k)$ 为其第 $k$ 个部分和，生成多项式 $S_k(t) = sum_(ell=0)^k (8t)^ell T_ell(k)$ 满足
$ (k+1)(k+2)^2 S_(k+2)(t) = (k+1)(2k+3) S_(k+1)(t) + ((k+1)^3 + (-1)^k 8t) S_k(t) . $
在非负实轴上相邻两项之比被夹在 $1 + 2t/m^2$ 与 $3 + 2t/m^2$ 之间，由此得到乘积型上界；而在每个负立方 $t = -m^3$ 处，$S_k(t)$ 随 $k -> infinity$ 趋于 $0$。

#theorem[交错块欧拉和的求值][
生成函数 $G(t) = sum_(ell=0)^infinity (8t)^ell zeta(\{1, overline(2)\}_ell)$ 对每个 $t in bb(C)$ 绝对收敛，在每个负立方 $-m^3$ 处为零，且当 $8 norm(t) <= M^3$ 时有 $norm(G(t)) <= exp(5M)$。特别地，对每个 $ell in bb(N)$ 有 $8^ell zeta(\{1, overline(2)\}_ell) = zeta(\{3\}_ell)$。
]

#proof[
由二阶递推与正半轴上的乘积型上界可知 $S_k(t)$ 收敛到 $G(t)$；负立方处的消失来自构造次数不超过 $2(m-1)$ 的多项式解并作秩–零化度论证。再把 $G$ 与三重块 zeta 值的生成函数比较并逐项比较系数。
]

多重 zeta 值在收敛区域之外需要正则化。设 $frak(H)$ 为由字母 $x, y$ 生成的无交换代数，$frak(H)^0$ 为由不以 $x$ 开头的字生成的子代数，$cal(Z)$ 为多重 zeta 值生成的 $bb(Q)$-代数。调和正则化 $zeta^*(thin; T) : frak(H)^1 -> cal(Z)[T]$ 是满足 $zeta^*(f * g; T) = zeta^*(f; T) zeta^*(g; T)$ 的线性映射，其常数项 $zeta^*$ 是 $frak(H)$ 上的乘法同态；代数洗牌正则化 $zeta^("sh")$ 由两侧洗牌投影复合而成。二者各自由 $zeta^*(y; T) = T$、$zeta^("sh")(x) = zeta^("sh")(y) = 0$ 及相应的乘法性唯一确定，并由比较恒等式 $zeta^*(u y^m; T) = sum_(a=0)^m zeta^("sh")(u y^a) zeta^*(y^(m-a); T)$ 相联系；其解析依据是有限多重调和和与 $zeta^*(f; H_(N-1))$ 之差在 $N -> infinity$ 时趋于 $0$。收敛指标上的洗牌乘积公式是这一构造的起点。

#theorem[重复单位指标的正则化值][
对 $n in bb(N)$ 有
$ (n+1) zeta^*(\{1\}^(n+1)) = sum_(k=2)^(n+1) (-1)^(k-1) zeta^*(k) zeta^*(\{1\}^(n+1-k)) , $
从而在形式幂级数环中 $sum_(n>=0) zeta^*(\{1\}^n) X^n = exp(sum_(k>=2) (-1)^(k-1) zeta^*(k) X^k / k)$，并在 $norm(z) < 1$ 时收敛到 $1/(e^(gamma z) Gamma(1+z))$。深度二的线性约化给出 $2 zeta(1, n-1) + zeta(n) = n zeta(n) - sum_(j=2)^(n-2) zeta(j) zeta(n-j)$，其中 $n >= 3$。
]

将 $cal(Z)$ 模去主理想 $pi^2 cal(Z)$，得到 Kaneko–Zagier 的对称多重 zeta 值代数。其上的对称和 $zeta_(cal(S))$ 保持乘法关系，深度一的对称值恒为零，$Z_(cal(S))(2k) = 0$，且 $zeta_(cal(S))(1, n-1) = n Z_(cal(S))(n)$。

== 多重 Eisenstein 级数与多重除数生成级数

设 $q$ 为满足 $abs(q) < 1$ 的复数，$tau$ 为上半平面中的复数。指标组 $(k_1, dots, k_r)$ 中的指标均取正整数，$r = 0$ 时视为空指标组。

#definition[多重除数生成级数][
$ g_(k_1, dots, k_r)(q) = sum_(m_1 > dots > m_r > 0, n_1, dots, n_r > 0) product_(i=1)^r frac(n_i^(k_i - 1), (k_i - 1)!) q^(m_i n_i), $
其中 $m_i$ 严格递减，而 $n_i$ 各自独立地取遍正整数；空指标组给出 $g_emptyset(q) = 1$。
]

深度一与深度二的级数分别记作 $g_k(q)$ 与 $g_(a,b)(q)$，其中
$ g_k(q) = sum_(m, n > 0) frac(n^(k-1), (k-1)!) q^(m n). $
归一化系数 $A_r(q) = r! g_(r+1)(q)$ 与 $A_(r,s)(q) = r! s! g_(r+1,s+1)(q)$ 是下文双变量恒等式的基本系数；把 $T(X)$ 中的 $X$ 换成 $X + Y$ 时，其系数由 $g_(n+1)(q)$ 乘以二项式系数给出。

#definition[多重 Eisenstein 级数][
正锥 $bb(H) union bb(R)_(>0)$ 由虚部为正、或虚部为零而实部为正的复数组成；记 $lambda_1 succ lambda_2$ 当且仅当 $lambda_1 - lambda_2$ 属于该正锥。对 $tau in bb(H)$，把 $(m, n) in bb(Z) times bb(Z)$ 送到 $m tau + n$，并令
$ G_(k_1, dots, k_r)(tau) = sum_(lambda_1 succ dots succ lambda_r succ 0, lambda_i in bb(Z) tau + bb(Z)) product_(i=1)^r lambda_i^(-k_i). $
深度一与深度二的情形分别记作 $G_k(tau)$ 与 $G_(a,b)(tau)$。这一定义采取下降约定：格点按正锥给出的严格序排列，最外层指标对应最大的格点。当 $r = 0$ 时级数恒等于 $1$。
]

格点序的选取同时决定了与多重 zeta 值及多重除数级数相联系的方式。绝对收敛的权重条件 $k_1 >= 3$、$k_2, dots, k_r >= 2$ 保证了逐项运算与重排的合法性。

#theorem[绝对收敛与除数和展开][
若 $k_1 >= 3$ 且 $k_2, dots, k_r >= 2$，则定义多重 Eisenstein 级数的多重和在 $tau in bb(H)$ 上无条件绝对收敛。对任意深度与任意正整数指标组，多重除数生成级数在 $abs(q) < 1$ 内无条件绝对收敛；特别地
$ g_k(q) = frac(1, (k-1)!) sum_(n=1)^infinity sigma_(k-1)(n) q^n, quad sigma_(k-1)(n) = sum_(d divides n) d^(k-1). $
]

#proof[正锥中的格点按虚部与实部的大小分别估计，各重求和的绝对值由首项指数 $k_1 >= 3$ 与其余指数 $k_i >= 2$ 控制。除数级数的绝对收敛来自 $abs(q)^(m n)$ 的几何估计，展开式则把 $q^(m n)$ 的同类项按乘积 $m n$ 合并。]

#theorem[Fourier 展开][
对 $k >= 3$ 与 $tau in bb(H)$，令 $q = e^(2 pi i tau)$，则 $abs(q) < 1$ 且
$ G_k(tau) = "zeta"(k) + (-2 pi i)^k g_k(q). $
对 $a >= 3$ 与 $b >= 2$，$G_(a,b)(tau)$ 展开为常数项 $"zeta"(a,b)$ 与一个 $q$-幂级数之和，该幂级数的系数由二重除数生成级数及其变体给出。
]

#proof[把格点按 $m tau + n$ 中 $m$ 的符号分成两部分：$m = 0$ 的部分给出 zeta 值，其余部分按 $q$ 的幂次逐项比较。深度二的情形对两层格点重复同一分解，其中用到 $"zeta"(2) = pi^2 / 6$。]

在形式幂级数环 $bb(C)[[X, Y]]$ 中令
$ T(X) = sum_(r >= 0) g_(r+1)(q) X^r, quad T(X, Y) = sum_(r, s >= 0) g_(r+1, s+1)(q) X^r Y^s, $
并记
$ Delta(X, Y) = sum_(u, v_1, v_2 > 0) e^(v_1 X + v_2 Y) q^(u (v_1 + v_2)), quad R_0(X + Y) = sum_(m > 0) e^(m (X + Y)) frac(q^m, (1 - q^m)^2). $
其中 $R_0$ 是 shuffle 型恒等式的余项级数，深度一的相应余项为 $frac(1, r!) sum_(m, u >= 1) u m^r q^(u m)$。这些级数在 $abs(q) < 1$ 时绝对收敛，因而可以看成 $bb(C)[[X, Y]]$ 中的元素；$T(X + Y)$ 的系数由 $T(X)$ 的系数经二项式展开得到。

#proposition[Bachmann–Kühn 恒等式][
对 $abs(q) < 1$，在 $bb(C)[[X, Y]]$ 中有
$ T(X) T(Y) = T(X, Y) + T(Y, X) + Delta(X, Y). $
]

#proof[比较两侧 $X^r Y^s$ 的系数。左侧的和按 $m_1$ 与 $m_2$ 的大小关系分成三种情形：$m_1 > m_2$ 与 $m_2 > m_1$ 分别给出 $T(X, Y)$ 与 $T(Y, X)$，而 $m_1 = m_2$ 给出对角项 $Delta$。]

最后在两个字母生成的有理自由结合代数 $frak(H) = bb(Q) chevron.l x, y chevron.r$ 中采用下降约定：$z_k = x^(k-1) y$，指标列 $(k_1, dots, k_r)$ 对应字 $x^(k_1-1) y dots x^(k_r-1) y$，相应的下降多重 zeta 值为
$ "zeta"(k_1, dots, k_r) = sum_(m_1 > dots > m_r > 0) m_1^(-k_1) dots m_r^(-k_r). $
字母反转 $w mapsto w^("rev")$ 给出 $frak(H)$ 上的对合线性映射。子代数 $frak(H)^(>=2) = bb(Q) chevron.l z_2, z_3, dots chevron.r$ 由指标不小于二的生成元张成，而 $frak(H)^1_("desc") = bb(Q) + frak(H) y$。任意定义在指标列上的函数都唯一延拓为线性映射，它把 $1$ 送到空指标组上的值、把下降字送到相应指标列上的值。深度一的 shuffle 乘积可以显式算出：对 $a, b >= 1$，
$ z_a op("sh") z_b = sum_(j=0)^(a-1) binom(b-1+j, j) z_(b+j) z_(a-j) + sum_(j=0)^(b-1) binom(a-1+j, j) z_(a+j) z_(b-j). $

#theorem[双 shuffle 关系][
记 $u * v$ 与 $u op("sh") v$ 分别为下降的 stuffle 乘积与 shuffle 乘积，并令 $op("ds")(u, v) = u * v - u op("sh") v$。则对 $u, v in frak(H)^(>=2)$ 有 $"zeta"(op("ds")(u, v)) = 0$，更一般的下降子空间中的元素满足同一关系。
]

#proof[把 $u$ 与 $v$ 展开为下降字的线性组合。stuffle 乘积由级数中求和指标的重合与分离得到，shuffle 乘积由同一多重 zeta 值的另一种分解得到，两者在可容许指标上逐项相等。]

== 随机乘法函数、临界乘法混沌与环面挠点

设 $(Omega, mu)$ 为概率空间。Steinhaus 分布是单位圆周上的 Haar 概率测度在 $bb(C)$ 中的像，Rademacher 分布是 $1/2 (delta_1 + delta_(-1))$。二者都是支集在单位圆周上、对共轭不变的概率测度，其上单项式 $z^a overline(z)^b$ 两两正交，一切模的幂的期望均为 $1$。

#definition[随机乘法函数][随机函数 $f : bb(N) -> Omega -> bb(C)$ 称为 Steinhaus 型的，若 $f(0) = 0$、$f(1) = 1$、$f(m n) = f(m) f(n)$，且各 $f(p)$ 独立并服从 Steinhaus 分布；称为 Rademacher 型的，若乘法性只在 $m$、$n$ 互素时要求、非无平方因子处取零，各 $f(p)$ 独立并服从 Rademacher 分布。]

两类过程在无穷乘积空间上典范地存在，其联合分布由素数处的取值唯一确定；恒等于 $1$ 的函数不是其中任何一种。

#theorem[正交性与短区间四阶矩][在 Steinhaus 情形有 $integral f(m) overline(f(n)) dif mu = 1_(m = n)$，在 Rademacher 情形右端还需加上 $m$ 无平方因子的限制；故对任意有限集 $J$ 与复权 $a_n$ 有 $integral norm(sum_(n in J) a_n f(n))^2 dif mu <= sum_(n in J) norm(a_n)^2$。此外，对整数 $0 <= u <= v$、$v >= 1$，有
$ integral norm(M_f(v) - M_f(u))^4 dif mu <= 2^70 v^(2/3) (v - u)^(4/3) (log(2 v))^(52/3). $]

#proof[一、二阶矩的恒等式由素数取值的独立性与单项式正交性直接展开得到；四阶矩展开后归结为乘积相等的除数四元组计数，再按最大素因子逐层分解并对二进区间求和。]

记 $P(n)$ 为 $n$ 的最大素因子，$F_y(s) = sum_(P(n) <= y) f(n) n^(-s)$ 为截断随机欧拉乘积。

#theorem[截断欧拉乘积的均方][设 $y >= 1$。在 Steinhaus 情形，当 $"Re"(s) > 0$ 时有 $F_y(s) = product_(p <= y) (1 - f(p) p^(-s))^(-1)$；在 Rademacher 情形，对一切 $s$ 有 $F_y(s) = product_(p <= y) (1 + f(p) p^(-s))$。量 $C_f(y) = bb(E)[norm(F_y(1/2 + i t))^2]$ 与 $t$ 无关，并分别等于 $product_(p <= y) (1 - 1/p)^(-1)$ 与 $product_(p <= y) (1 + 1/p)$。]

光滑部分和 $Psi_f(z, y) = sum_(n <= z, P(n) <= y) f(n)$ 关于由小素数取值生成的 $sigma$-代数族构成鞅；整条临界线上的能量则满足离散展开与 Parseval 恒等式。

#definition[局部欧拉能量][对整数 $N$ 与 $y > 1$，令
$ H_N(y) = 1/(log y) integral_(N - 1/2)^(N + 1/2) norm(F_y(1/2 + i t))^2 dif t, $
并以 $H_N^circle.small(y)$ 表示在同一区间上删去 $abs(t) <= (log log y)^(-1/2)$ 后所得的穿孔局部欧拉能量。]

#theorem[分数阶矩界][存在绝对常数 $C$，使对两种模型、$y >= 16$、$2/3 <= q < 1$ 及 $N in bb(Z)$，有
$ bb(E)[H_N^circle.small(y)^q] <= C (C_f(y) / log y)^q / ((1 - q) sqrt(log log y)). $
此外 $bb(E)[H_N(y)] = C_f(y) / log y$，故对 $0 <= q <= 1$ 有 $bb(E)[H_N(y)^q] <= (C_f(y) / log y)^q$。]

#proof[先以一维 Sobolev 不等式把区间上的上确界化为能量与导数能量的平均，再对每个素数的倾斜测度应用对数障碍的选票界与定量的 Lindeberg 上尾不等式，最后按二进分解与 Mertens 型界拼合。]

#corollary[几乎必然的大涨落][对任意满足 $V(x) -> infinity$ 的函数 $V$，几乎必然存在无穷多个 $x$ 使 $abs(M_f(x)) >= sqrt(x) V(x)$；特别地，$abs(M_f(x)) / sqrt(x)$ 几乎必然无界。]

$V$ 不趋于无穷时该结论失效。二进最大四阶矩不等式与超指数网格 $x_i = floor(exp(i^(c_0)))$ 上的稀疏网格插值给出从短区间到整条实轴的一致控制。

#theorem[乘法环面上的 Manin–Mumford 定理][设 $sigma$ 为有限指标集，$V subset sigma -> bb(C)$ 为 Zariski 闭且不可约的仿射子簇。若挠点集 $V inter mu_infinity^sigma$ 在 $V$ 中 Zariski 稠密，则 $V$ 是由有限多个 Laurent 二项式方程 $product_(k in sigma) z_k^(a_(i k)) = zeta_i$ 所定义的乘法陪集，其中各 $zeta_i$ 为单位根。]

#proof[先作圆分下降，把在挠点上消失的 Laurent 多项式的系数压到某个有限圆分域；再由 Mann 定理与不可约性刚性定出指数格的正交环面，最后利用二项式理想的有限生成性得出结论。]

在平面上这给出 Ihara–Serre–Tate 定理；一维情形可直接验证，不可约性与稠密性两个假设均不可去。

#theorem[定量素数定理][对任意 $A > 0$，存在 $C > 0$，使对一切 $y >= 2$ 有 $abs(theta(y) - y) <= C y / (log y)^A$。]

#proof[对 von Mangoldt 函数的二阶 Riesz 平均应用 Perron 公式，把围道移入经典的零自由矩形，并以 $log((s - 1) zeta(s))$ 的整体全纯分支的对数增长界控制复阶数 Hankel 展开的误差。]

其输入包括两侧的 Mertens 界 $c_1 log y <= product_(p <= y) (1 - 1/p)^(-1) <= c_2 log y$ 与 Chebyshev 型的加权素数和界。

== 多二次域的二次子域、ζ 函数分解与类数公式

设 $K$ 为 $bb(Q)$ 的有限 Galois 扩张，并设其 Galois 群 $G = "Gal"(K / bb(Q))$ 的每个元素的阶都整除 $2$。此时 $G$ 交换，这样的扩张称为初等交换 $2$-扩张。多二次域 $bb(Q)(sqrt(d_1), dots, sqrt(d_n))$ 是其典型例子：若 $d_1, dots, d_n$ 的平方类无关，则 $[K : bb(Q)] = 2^n$。

#definition[二次子域与子域特征][
记 $cal(Q)(K)$ 为 $K / bb(Q)$ 的全体二次中间域。对每个 $F in cal(Q)(K)$，以 $D_F = "discr"(F)$ 记其基本判别式，并以 $chi_(D_F)$ 记导数为 $abs(D_F)$ 的本原二次 Dirichlet 特征。]

#theorem[二次子域的计数与符号][
初等交换 $2$-扩张 $K / bb(Q)$ 恰有 $[K : bb(Q)] - 1$ 个二次子域，它们与非平凡复特征 $G -> bb(C)^times$ 一一对应。若 $K$ 为数域，则 $K$ 全实当且仅当每个 $F in cal(Q)(K)$ 的判别式为正，全虚当且仅当至少有一个 $F in cal(Q)(K)$ 的判别式为负；全虚时判别式为负的二次子域恰有 $[K : bb(Q)] / 2$ 个，判别式为正的恰有 $[K : bb(Q)] / 2 - 1$ 个。]

#proof[指标为 $2$ 的子群与非平凡二次特征一一对应，Galois 对应又把前者等同于二次中间域。$G$ 传递地作用在无穷位上，故实嵌入的存在性可由二次子域判定；全虚时 $G$ 中有非平凡的复共轭自同构，实二次子域恰对应含该自同构的指标 $2$ 子群，计数随之得出。]

此外，$K$ 的单位秩等于各二次子域单位秩之和；单位群挠子群的阶 $w(K)$ 整除 $24$，且 $w(K) in \{2, 4, 6, 8, 12, 24\}$，上界由 $bb(Q)(i, sqrt(2), sqrt(-3)) = bb(Q)(zeta_(24))$ 取到。

#theorem[子域乘积判别式公式][
对初等交换 $2$-扩张 $K / bb(Q)$，有
$ abs("discr"(K)) = product_(F in cal(Q)(K)) abs("discr"(F)) $。
特别地，双二次域的判别式等于其三个二次子域判别式之积；例如 $"discr"(bb(Q)(i, sqrt(2))) = 256$，$"discr"(bb(Q)(sqrt(2), sqrt(3))) = 2304$。]

#proof[判别式等于各非平凡特征导数之积，而 $chi_(D_F)$ 的导数正是 $abs(D_F)$。两个例子分别用到 $-4, 8, -8$ 与 $8, 12, 24$ 三组二次子域判别式。]

在这样的数域中，任一素理想的剩余次数只能是 $1$ 或 $2$，$2$ 上方素理想的分歧指数整除 $4$。若 $p$ 上方有 $g$ 个素理想、剩余次数同为 $f$，则 $p$ 在其中不分歧的二次子域恰有 $g f - 1$ 个，并且局部 Euler 因子满足
$ (1 - X^f)^g = (1 - X) product_(F in cal(Q)(K)) (1 - chi_(D_F)(p) X) $。

#theorem[Brauer–Kuroda 分解][
设 $K / bb(Q)$ 为初等交换 $2$-扩张。则在 $"Re"(s) > 1$ 上
$ zeta_K(s) = zeta(s) product_(F in cal(Q)(K)) L(s, chi_(D_F)) $；
若 $[K : bb(Q)] > 1$，还有
$ zeta_K(s) zeta(s)^([K : bb(Q)] - 2) = product_(F in cal(Q)(K)) zeta_F(s) $。
两式都作为亚纯函数恒等式在 $s != 1$ 处逐点成立，且 $"Res"_(s = 1) zeta_K(s) = product_(F in cal(Q)(K)) L(1, chi_(D_F))$。]

#proof[把局部 Euler 因子恒等式逐素数相乘，并注意二次子域的 Dedekind ζ 函数等于 $zeta$ 与对应 $L$-函数之积，即得两式；再由解析延拓推广到 $s != 1$，在 $s = 1$ 处取留数。]

记 $E_"sub"(K)$ 为各 $cal(O)_F^times$（$F in cal(Q)(K)$）在 $cal(O)_K^times$ 中生成的子群，$mu(K)$ 为挠子群，并令 $Q(K) = [cal(O)_K^times : E_"sub"(K) mu(K)]$。Brauer–Kuroda 群环恒等式给出：$cal(O)_K^times$ 中每个单位的 $2^(n-1)$ 次幂都属于 $E_"sub"(K)$，故 $Q(K)$ 有限，且当 $[K : bb(Q)] = 2^n$ 时有 $Q(K) divides 2^((n - 1) r(K))$，其中 $r(K)$ 为单位秩。

#theorem[Kuroda 类数公式][
设 $[K : bb(Q)] = 2^n$。若 $K$ 全实，则
$ 2^(n(2^(n-1) - 1)) h(K) = Q(K) product_(F in cal(Q)(K)) h(F) $。
双二次情形给出 Herglotz 公式：全实时 $4 h(K) = Q(K) product_(F in cal(Q)(K)) h(F)$ 且 $Q(K) in \{1, 2, 4\}$；全虚且 $w(K) = 2$ 时 $2 h(K) = Q(K) product_(F in cal(Q)(K)) h(F)$ 且 $Q(K) in \{1, 2\}$。]

#proof[对 $K$ 及每个二次子域分别使用解析类数公式，再代入留数分解、判别式乘积公式以及符号与虚二次子域的计数；全实时还需用调节子恒等式 $Q(K) R(K) = 2^(n(2^(n-1) - 1)) product_(F in cal(Q)(K)) R(F)$ 消去调节子。全虚情形须按挠子群的阶加权，当 $K$ 既不含 $sqrt(-1)$ 也不含 $sqrt(-3)$ 时权化为 $1$。]

例如 $bb(Q)(sqrt(2), sqrt(3))$ 的三个二次子域类数均为 $1$ 且 $Q(K) = 4$，故 $h(K) = 1$；$bb(Q)(i, sqrt(5))$ 与 $bb(Q)(i, sqrt(2)) = bb(Q)(zeta_8)$ 的整数环均为主理想整环，而在 $bb(Q)(i, sqrt(3)) = bb(Q)(zeta_(12))$ 中单位 $eta = frac((1 + sqrt(3))(1 + i), 2)$ 给出 $Q(K) = 2$。

记 $S(K) = sum_(F in cal(Q)(K)) cal(O)_F subset cal(O)_K$ 为各子域整数之和构成的格，$R_"sub"(K)$ 为由这些 $cal(O)_F$ 生成的 $bb(Z)$-子代数。每个二次域有整基 $lr(\{1, omega_F\})$，其中 $omega_F = frac(D_F + sqrt(D_F), 2)$，于是 $S(K)$ 有一组显式整基，并且
$ [cal(O)_K : S(K)] = 2^(n 2^(n-1) + 1 - 2^n) $。
因此 $n >= 2$ 时该指数大于 $1$，双二次时等于 $2$；若双二次域有两个二次子域的判别式互素，则 $R_"sub"(K) = cal(O)_K$。在 $bb(Q)(sqrt(2), sqrt(3))$ 中，代数整数 $frac(sqrt(2) + sqrt(6), 2)$ 不属于 $S(K)$，说明指数 $2$ 确可达到。

称数域 $K$ 单生成，若存在代数整数 $theta$ 使 $bb(Z)[theta] = cal(O)_K$；若素数 $p$ 整除每个 $bb(Z)[theta]$ 在 $cal(O)_K$ 中的指数，则称 $p$ 为 $K$ 的公共指数因子。这两个性质在数域同构下不变。

#theorem[完全分裂障碍与多二次域判据][
若素数 $p < [K : bb(Q)]$ 在数域 $K$ 中完全分裂，则 $p$ 是 $K$ 的公共指数因子，因而 $K$ 不是单生成的。特别地，设 $K = bb(Q)(sqrt(d_1), dots, sqrt(d_n))$ 且 $d_i$ 平方类无关：若奇素数 $p < [K : bb(Q)]$ 不整除任何 $d_i$，且每个非空子集 $S$ 的乘积 $product_(i in S) d_i$ 都是模 $p$ 的平方，则 $K$ 不是单生成的；若 $d_i equiv 1 ("mod" 8)$ 且 $n >= 2$，则 $2$ 是公共指数因子，$K$ 也不是单生成的。]

#proof[完全分裂时 $(p)$ 分解为 $[K : bb(Q)]$ 个剩余次数为 $1$ 的素理想，而 $bb(F)_p[X]$ 中的首一线性多项式只有 $p$ 个，由 Dedekind 指数定理即得。二次特征在 $p$ 处的取值表明上述同余条件等价于 $p$ 在每个二次子域中完全分裂；$d_i equiv 1 ("mod" 8)$ 时 $2$ 在每个二次子域中完全分裂。]

例如 $bb(Q)(sqrt(7), sqrt(13))$ 不是单生成的，$3$ 是其公共指数因子；而 $bb(Q)(i, sqrt(2)) = bb(Q)(zeta_8))$ 是单生成的，说明上述条件不可略去。

== 牛顿多边形、截断指数级数与正规数

设 $K$ 为带加法赋值 $v$ 的环，$v$ 取值于 $bb(R) union {infinity}$。对非零多项式 $f = sum_(n=0)^d a_n X^n$，其牛顿多边形 $cal(N)_v(f)$ 是点集 $lr(\{ (n, v(a_n)) | 0 <= n <= d \})$ 的下凸包，记 $cal(N)_v(f)(n)$ 为它在横坐标 $n$ 处的值；每条有限边贡献一个斜率，全部有限斜率连同重数组成多重集 $cal(S)_v(f)$。

#theorem[超度量 Rouché 稳定性][若 $g$ 的每个系数赋值都不低于 $cal(N)_v(f)$，并且在 $cal(N)_v(f)$ 的每个有限接触点处严格大于 $v(a_n)$，则 $f + g$ 与 $f$ 有相同的牛顿多边形，因而有相同的有限斜率多重集。]
#proof[接触点处的严格不等式保证 $f + g$ 在这些点取到与 $f$ 相同的支撑值，其余系数落在凸包之上，故下凸包不变。]

牛顿多边形对两种变换有协变性。以 $s$ 缩放 $f$ 的根（$v(s)$ 有限）给多边形加上仿射剪切 $n mapsto (d - n) v(s)$，使每个有限斜率平移 $-v(s)$。单项式展开 $f mapsto f(X^q)$（$q > 0$）使 $cal(N)_v(f(X^q))(q n) = cal(N)_v(f)(n)$，即横坐标按 $q$ 伸缩，每个斜率 $m$ 换成 $q$ 个 $m / q$。

若 $v$ 在非零元上取整数值，则每个有限斜率都是有理数，且斜率 $q$ 的重数被 $q$ 的既约分母整除。称该重数除以分母所得的商为 $q$ 的原始格点重数；它沿多项式乘法可加，由此得到因式次数按有理斜率的分解。

#theorem[Dumas 不可约判别法][设 $f in bb(Z)[X]$ 为次数 $n >= 1$ 的首一多项式，$p$ 为素数，常数项非零，$k = v_p(f(0))$。若 $op("gcd")(k, n) = 1$，且对每个 $0 < j < n$，$v_p(a_j)$ 都不低于连接 $(0, k)$ 与 $(n, 0)$ 的线段在 $j$ 处的高度，则 $f$ 在 $bb(Q)[X]$ 与 $bb(Z)[X]$ 中均不可约。]
#proof[此时 $cal(N)_(v_p)(f)$ 是斜率 $-k / n$ 的单一线段，其上除端点外没有格点，故任何因子的牛顿多边形只能是它的整段，而既约性排除了非平凡分解。]

设 $cal(O)$ 为离散赋值环，$K$ 为其分式域。对有理斜率 $q$，$f$ 的剩余多项式是剩余域上由斜率 $q$ 的边上的系数给出的多项式；它对乘法可乘，并与一致化子的更换相容。

#theorem[Ore 剩余不可约性][设 $f in K[X]$ 常数项非零且次数为正。若 $f$ 的全部有限牛顿斜率都等于 $q in bb(Q)$，且 $f$ 在斜率 $q$ 处的剩余多项式在剩余域上不可约，则 $f$ 在 $K[X]$ 中不可约。]
#proof[纯斜率段的因子数不超过其剩余多项式的因子数，故剩余多项式的不可约性排除了非平凡因子。]

若 $cal(O)$ 是 Hensel 环，则剩余多项式的每个非零单根可提升为 $f$ 在 $K$ 中的根，其赋值等于相应的整数斜率。

赋值可延拓到代数扩张上，故可用根的赋值计算结式与判别式。热带结式给出普遍下界 $cal(T)_v(f, g) <= v(op("Res")(f, g))$，当两者的有限斜率多重集不交时取等号。若 $f$ 的次数为 $d >= 2$，常数项非零，斜率排序为 $lambda_0 <= dots <= lambda_(d-1)$，则
$ (2 d - 2) v("lc" f) + sum_(j=0)^(d-1) 2 j (- lambda_j) <= v(op("disc") f) . $

对形式幂级数 $f in K lr([[X]])$，Hoffmann 的斜率宽度函数 $f^*(s)$ 记录斜率 $s$ 的有限面的水平投影长度，并令 $S(f) = sup {s | f^*(s) != 0}$。乘积定理断言：若 $S(f) <= S(g)$，则对每个 $t < S(f)$ 有 $(f g)^*(t) = f^*(t) + g^*(t)$；而在 $S(f)$ 处，若 $f^* + g^*$ 只在有限多个斜率上非零，则乘积的宽度为无穷大。

Kummer 公式 $v_p(binom(p^k, n)) = k - v_p(n)$（$1 <= n <= p^k$）是素数幂情形计算的基础。由此 $Phi_(p^k)(X + 1)$ 在 $bb(Q)_p$ 上纯斜率 $-1 / phi(p^k)$，重数为 $phi(p^k)$，从而不可约；而 $(X + 1)^(p^k) - 1$ 的有限斜率多重集由 $p^(i+1) - p^i$ 个 $-1 / (p^(i+1) - p^i)$（$0 <= i < k$）组成。$p$-进指数级数的牛顿多边形恰是射线 $n mapsto -n / (p - 1)$，收敛半径为 $p^(-1 / (p - 1))$；对数级数在 $[p^k, p^(k+1)]$ 上是斜率 $-1 / (p^(k+1) - p^k)$ 的线性段，重数为 $phi(p^(k+1))$。

记 $E_n(X) = sum_(k=0)^n X^k / k!$ 与 $F_n = n! E_n$。恒等式 $F_n' = F_n - X^n$ 给出 $op("disc")(F_n) = (-1)^(n(n-1)/2) (n!)^n$ 与 $op("disc")(E_n) = (-1)^(n(n-1)/2) (n!)^(2 - n)$。Coleman 的底 $p$ 斜率为 $q_(p, j) = -(p^j - 1) / ((p - 1) p^j)$，它严格递减，既约分母为 $p^j$。

#theorem[Coleman–Schur 截断指数不可约性][对任意素数 $p$ 与 $m >= 1$，$E_(p^m)$ 在 $bb(Q)_p[X]$ 中不可约；对任意 $n >= 1$，$E_n$ 与 $F_n$ 在 $bb(Q)[X]$ 中不可约。]
#proof[当 $n = p^m$ 时，$E_n$ 的牛顿多边形是单一线段，其斜率的既约分母为 $p^m$，与次数互素，Dumas 判别法给出 $bb(Q)_p$ 上的不可约性。一般次数则由 Coleman 斜率公式、原始格点重数的可加性与 Lucas 同余推出。]

#definition[正规序列][设 $b >= 2$，$s$ 为字母表 $lr(\{0, dots, b - 1\})$ 上的无穷序列。称 $s$ 在底 $b$ 下正规，如果对每个长度 $n >= 1$ 的字 $w$，$w$ 在 $s$ 的前 $N$ 位中出现的起始位置数 $A(N; s, w)$ 满足 $A(N; s, w) / N -> b^(-n)$。]

正规性在有限平移与修改有限项之下不变，常值序列不正规；若每个字的下渐近密度至少为 $b^(-n)$，则 $s$ 正规。把正整数的标准 $b$ 进制表示依次连接即得 Champernowne 序列 $c_b$。

#theorem[Champernowne 定理][对每个底 $b >= 2$，$c_b$ 在底 $b$ 下正规。]
#proof[按位数分块计数：每个字在充分长的 $k$ 位数字段中的出现次数与段长之比有正下界，于是下界判别准则适用。]

对实数 $alpha$，记其贪心 $b$ 进制小数数字序列为 $d_b(alpha)$。Pillai 判别法指出：$alpha$ 在底 $b$ 下正规，当且仅当 $d_b(alpha)$ 是正规序列；这又等价于对每个 $n > 0$ 与 $m >= 0$，$b^m alpha$ 在底 $b^n$ 下简单正规。长度 $n$ 的前缀柱集是半开区间 $[w / b^n, (w + 1) / b^n)$，其 Lebesgue 测度为 $b^(-n)$；把数字按 $k$ 位分块，则底 $r$ 的数字序列变为底 $r^k$ 的数字序列。以 $c_b$ 为小数展开的 Champernowne 常数 $C_b$ 在底 $b$ 下正规，故为无理数。任何有理数都不正规。

若每个有限字都在 $d_b(alpha)$ 中出现，称 $alpha$ 在底 $b$ 下析取。正规蕴含析取，最终周期的数字序列不析取，故有理数不析取。对每个 $b >= 2$，非析取实数的集合测度为零；存在在所有底 $b >= 2$ 下都析取的实数。

== 数域的单位、判别式与理想计数

设 $K$ 为代数数域，$cal(O)_K$ 为其整数环，$r_1(K)$、$r_2(K)$ 分别为其实无穷位与复无穷位个数，$d = [K : bb(Q)]$ 为其次数，$d_K$ 为其判别式。单位的结构由对数嵌入刻画：由乘积公式，一个单位在全体无穷位上的对数坐标之和为零。若 $r_1(K) > 0$，则全实正单位（在每个实嵌入下均为正数的单位）构成 $cal(O)_K^times$ 的子群。设 $U$ 为这样的子群，记 $Lambda(U)$ 为 $U$ 在实位对数投影下的像；称 $U$ 是可容许的，若其 $bb(Z)$-秩等于 $r_1(K)$ 且 $Lambda(U)$ 是 $bb(R)^(r_1(K))$ 中的满秩离散格。

#theorem[可容许单位子群][若 $r_1(K) > 0$ 且 $r_2(K) > 0$，则 $K$ 有可容许单位子群。对任意可容许子群 $U$，实对数投影在 $U$ 上是单射，$Lambda(U)$ 落在任意闭球中的元素只有有限多个，且存在 $R > 0$，使每个向量都能被 $Lambda(U)$ 的某个元素平移到范数不超过 $R$ 之处。]

#proof[在全实正单位中取一组实对数坐标线性无关的单位，它们的对数像生成满秩格；单射性与有限性随即由格的离散性得到。]

例如 $K = bb(Q)[X]/(X^3 - X^2 + 1)$ 的判别式为 $-23$，恰有一个实位与一个复位，而 $theta^2 - theta$ 是其基本单位，生成的循环子群可容许。定量方面，若 $r$ 为单位秩，$H_K$ 为相对乘法高度，则高度不超过 $B$ 的单位个数为 $C_K (log B)^r + o((log B)^r)$，高度不超过 $B$ 的代数整数个数不超过 $C B (max(1, log B))^r$。对全实三次域中的任意序 $cal(O)$，调节器满足 $R(cal(O)) >= (1/16) (log (Delta(cal(O)) / 4))^2$，特别地 $Delta(cal(O)) >= 21$。

判别式还控制整数环的算术性质。设 $cal(O)$ 为 $K$ 中的一个序，$p$ 为有理素数，则 $cal(O)$ 的每个元素模 $p cal(O)$ 都同余于一个 $p$ 次幂，当且仅当 $cal(O)/p cal(O)$ 是既约环，也当且仅当 $p$ 与 $cal(O)$ 的判别式互素。记 $i(K)$ 为 $K$ 的整本原元的指数的最大公因数。

#theorem[Hensel 公因指数判据][素数 $p$ 整除 $i(K)$ 当且仅当存在正整数 $m$，使 $cal(O)_K$ 中位于 $p$ 之上且剩余次数为 $m$ 的素理想个数严格多于 $bb(F)_p[X]$ 中 $m$ 次首一不可约多项式的个数。]

#definition[例外序列与 Lenstra 常数][交换环 $R$ 中的 $m$ 元组 $(omega_1, dots, omega_m)$ 称为例外序列，若 $i != j$ 时 $omega_i - omega_j$ 都是单位。$L(R)$ 是使 $R$ 含有长度 $m$ 的例外序列的 $m$ 的上确界。]

#theorem[Lenstra 范数欧几里得判据][设 $M_K = (4/pi)^(r_2(K)) d! / d^d sqrt(abs(d_K))$。若 $cal(O)_K$ 含有长度 $m > M_K$ 的例外序列，则 $cal(O)_K$ 是欧几里得整环，$alpha |-> abs(N(alpha))$ 是其欧几里得函数，且 $K$ 是范数欧几里得的。]

#proof[把 $K$ 的任一元素与例外序列逐项作差，利用 Minkowski 凸体定理比较范数与体积，得到某个整数使差的范数小于 $1$；有限多个差的抽屉原理给出余数的存在。]

于是 $cal(O)_(bb(Q)(sqrt(5)))$ 是范数欧几里得的，其 Lenstra 常数为 $4$，而 $L(bb(Z)) = 2$；$cal(O)_(bb(Q)(sqrt(-19)))$ 是主理想整环却没有任何欧几里得函数；$cal(O)_(bb(Q)(sqrt(-5)))$ 的类数为 $2$。这里 Dedekind–Hasse 函数是指满足 $phi(a) = 0 <=> a = 0$ 的函数 $phi : R -> bb(N)$，使得对 $b != 0$ 恒有 $b divides a$ 或存在 $s, t$ 使 $0 < phi(s a + t b) < phi(b)$；整环是主理想整环，当且仅当其上存在这类函数。

对有限扩张 $L/K$ 与 $L$ 的分式理想 $I$，相对理想判别式 $frak(d)_(L/K)(I)$ 是由所有含于 $I$ 的 $K$-基的判别式生成的 $cal(O)_K$ 的分式理想。记 $"rd"(K) = abs(d_K)^(1/d)$，$"rd"(L/K) = N(frak(d)_(L/K))^(1/[L : bb(Q)])$。

#theorem[范数–判别式恒等式与根判别式塔公式][对任意分式理想 $I$ 有 $frak(d)_(L/K)(I) = frak(d)_(L/K) dot N_(L/K)(I)^2$。因而 $"rd"(L) = "rd"(K) dot "rd"(L/K)$，故 $"rd"(K) <= "rd"(L)$，等号成立当且仅当 $L/K$ 在所有素理想处非分歧；特别地 $"rd"(H_K) = "rd"(K)$。]

此外 $"rd"(K) >= d^2 / ((4/pi)^(2 r_2(K)/d) (d!)^(2/d))$，故次数大于 $1$ 时 $"rd"(K) > 1$。

最后考虑素理想的分裂与理想的计数。对有限扩张 $E/K$，记 $S(E/K)$ 为 $cal(O)_K$ 中在 $E$ 中完全分裂的素理想之集，即其上恰有 $[E : K]$ 个素理想。

#theorem[Bauer 定理][设 $M/K$ 为有限伽罗瓦扩张，$E_1$、$E_2$ 为其中间域且 $E_2/K$ 正规。则 $E_1 subset.eq E_2$ 当且仅当 $S(E_2/K) subset.eq S(E_1/K)$，也当且仅当 $S(E_2/K) without S(E_1/K)$ 有限，还当且仅当该差集的 Dirichlet 密度为零。特别地，正规中间域由其完全分裂素理想集唯一确定。]

#proof[由 Chebotarev 定理，$S(E/K)$ 恰为恒等元的 Frobenius 纤维，其密度为 $1/[E^"nc" : K]$，其中 $E^"nc"$ 是 $E$ 在 $M$ 中的正规闭包；子群的包含关系随即翻译为素理想集的包含关系。]

分裂集对中间域的包含是反变的，并对合成域表现为求交；$X^3 - 2$ 的分裂域说明正规性假设不可省，其中有两个非正规的中间域具有相同的分裂集。对模 $frak(m)$ 与射线类 $c$，记 $cal(H)_K^frak(m)(x; c)$ 为 $cal(O)_K$ 中属于类 $c$ 且绝对范数不超过 $x$ 的非零整理想个数。

#theorem[Landau–Narkiewicz 理想计数][对每个模 $frak(m)$ 与射线类 $c$，有 $cal(H)_K^frak(m)(x; c) = rho_K^frak(m) x + O(x^(1 - delta(frak(m))))$，其中平凡模与窄模时 $delta = 2/(d+1)$，一般模时 $delta = 1/d$。求和即得 $cal(O)_K$ 的非零整理想总数的同类渐近。]

#proof[主项来自同余格上的几何数论；余项则把射线类特征的 L 函数写成 Mellin–Riesz 积分，沿竖线移动围道，用前向差分与迭代区间积分消去低次极点，再以 Abel 分部求和与稳定相位估计控制剩余积分。]

主项密度不能再改进：对任何 $kappa != rho_K^frak(m)$，差 $cal(H)_K^frak(m)(x; c) - kappa x$ 不再具有上述量级的界。$d = 1$ 时 $bb(Q)$ 上计数函数恰为 $floor(x)$，说明指数零是精确的。

== 指数形式、域指数与 Cohen–Lenstra 测度

设 $p$ 为素数。$bb(Z)_p$ 作为紧致加法群带有归一化的 Haar 概率测度；取 $n^2$ 个独立副本之积便得到 $M_n(bb(Z)_p)$ 上的 Haar 概率测度，逐项模 $p^m$ 约化把它推前为 $M_n(bb(Z) slash p^m bb(Z))$ 上的均匀分布，对矩阵的 $k$ 元组亦然。对矩阵 $A$ 记其列张成的子模为 $op("colSpan")(A) <= bb(Z)_p^n$。有限指数的子模都是秩 $n$ 的自由 $bb(Z)_p$-模；指数为 $p^m$ 的子模 $L$ 可由满足 $E E' = E' E = p^m I_n$ 的矩阵对刻画，其中 $E$ 的列恰好张成 $L$。对 $k$ 个矩阵，其部分乘积的余核在余核中给出一条上升子群旗。

#theorem[固定格的列张成概率][设 $L <= bb(Z)_p^n$ 的指数为 $p^m$。在 $M_n(bb(Z)_p)$ 的 Haar 概率测度下，事件 $op("colSpan")(B) = L$ 的概率可精确计算，它由模 $p^(m+1)$ 约化下该事件的原像计数给出。]

#proof[列张成等于 $L$ 等价于 $B$ 落入 $L$ 的基矩阵的左乘轨道；对模 $p^(m+1)$ 的均匀分布作陪集计数，再取极限。]

有限交换 $p$-群按分拆分类：每个阶为 $p^n$ 的有限交换 $p$-群同构于唯一分拆 $lambda tack.r n$ 所对应的群，其 Ulm 不变量就是各部件的重数。自同构群满足普遍下界 $(p-1) abs(A) <= p abs(op("Aut")(A))$，即 $abs(op("Aut")(A)) >= (1 - 1/p) abs(A)$，等号在 $p = 2$、$A = bb(Z) slash 2 bb(Z)$ 时取到。记 $eta_infinity(p) = product_(k >= 1) (1 - p^(-k))$，它收敛且为正数；有限交换群 $A$ 的 Cohen–Lenstra 权重为 $w_p(A) = eta_infinity(p) slash abs(op("Aut")(A))$，它同构不变，且对任意实数 $s > 0$，$sum_(A) abs(op("Aut")(A))^(-s)$ 收敛。

#theorem[Hall 恒等式][对每个素数 $p$，$sum_([A]) 1 slash abs(op("Aut")(A)) = eta_infinity(p)^(-1)$，其中求和遍历有限交换 $p$-群的同构类代表。于是 $sum_([A]) w_p(A) = 1$，即 $w_p$ 是同构类集合上的概率分布，且在每个同构类上取正值。]

#proof[记 $c(N, p^n)$ 为 $bb(Z)^N$ 中指数为 $p^n$ 的子群个数，则有递推 $c(N+1, p^n) = sum_(a=0)^n p^(n-a) c(N, p^(n-a))$，从而 $sum_n c(N, p^n) p^(-N n) = product_(k=1)^N (1 - p^(-k))^(-1)$。另一方面，商同构于 $A$ 的子群个数乘以 $abs(op("Aut")(A))$ 等于满同态 $bb(Z)^N arrow.r.twohead A$ 的个数，而满同态密度随 $N$ 趋于 $1$；令 $N$ 趋于无穷即得所求。]

现设 $O$ 为交换环，带有秩 $n$ 的 $bb(Z)$-基 $b = (b_0, dots, b_(n-1))$。对坐标向量 $x in bb(Z)^n$ 令 $alpha = sum_i x_i b_i$。

#definition[指数形式][$I_b(x) = det_b (1, alpha, alpha^2, dots, alpha^(n-1)) in bb(Z)$，即幂组在基 $b$ 下的坐标矩阵的行列式。]

把 $x$ 换成变量便得到多元多项式 $I_b(X) in bb(Z)[X_0, dots, X_(n-1)]$，其齐次次数为 $n(n-1)/2$，当 $b_0 = 1$ 时与第零个坐标无关；坐标向量乘以 $t$ 时指数形式乘以 $t^(n(n-1)/2)$。于是 $op("disc")(1, alpha, dots, alpha^(n-1)) = I_b(x)^2 op("disc")(b)$。对数域 $K$ 的整基 $omega$ 与复嵌入 $sigma$，Kronecker–Hensel 基本形式为 $L^(sigma)(X) = sum_i sigma(omega_i) X_i$，其基本判别式 $product_(i<j) (L^(e_i)(X) - L^(e_j)(X))^2$ 由 Hensel 恒等式与指数形式多项式相联系；若 $theta$ 为整本原元，则相应的指数形式恰为 $theta$ 的指数 $[cal(O)_K : bb(Z)[theta]]$。三次情形下 $I_b$ 由结构常数给出显式的齐次三次式。

#theorem[Hensel 判别式–指数恒等式][设 $K$ 为数域，$alpha_1, dots, alpha_n in cal(O)_K$ 线性无关，$M$ 为它们张成的 $bb(Z)$-子模，则 $op("disc")(alpha_1, dots, alpha_n) = [cal(O)_K : M]^2 d_K$。]

#proof[判别式等于嵌入矩阵行列式的平方；把整基与 $alpha_i$ 互相表示，过渡矩阵行列式的平方即为指数的平方。]

每个数域都有整本原元。

#definition[域指数][$i(K) = gcd lr(\{ [cal(O)_K : bb(Z)[theta]] | theta in cal(O)_K, K = bb(Q)(theta) \})$。]

$i(K)$ 是正整数，整除每个整本原元的指数；$d divides i(K)$ 当且仅当 $d$ 整除所有整本原元的指数。对每个素数 $p$，存在整本原元，其指数的 $p$-进赋值恰为 $i(K)$ 的 $p$-进赋值。

#theorem[Hensel 公指数因子判别准则][有理素数 $p$ 不整除 $i(K)$，当且仅当对每个正整数 $d$，$cal(O)_K$ 中位于 $p$ 之上且剩余次数为 $d$ 的素理想个数不超过 $bb(F)_p$ 上次数为 $d$ 的首一不可约多项式的个数。]

交换环 $O$ 称为单生成的，若存在 $alpha$ 使 $O = bb(Z)[alpha]$；这样的 $alpha$ 称为单生成元，按 $alpha tilde plus.minus alpha + c$（$c in bb(Z)$）分成等价类，其等价类称为 $O$ 的单生成化。数域 $K$ 单生成当且仅当 $cal(O)_K$ 作为环单生成，此时 $1, xi, dots, xi^(n-1)$ 构成幂整基，$xi$ 的最小多项式的判别式等于该整环的判别式。

对 Shanks 最简三次多项式 $f_n(X) = X^3 - (n-1) X^2 - (n+2) X - 1$，$n >= 2$，它不可约并有三个实根 $r_2 < r_1 < r_0$，其中 $r_0 in (n + 1/n, n + 2/n)$，$r_1 = -1/(r_0+1)$，$r_2 = -(r_0+1)/r_0$；三个根的绝对对数 Weil 高度均为 $h(r_i) = (log(r_0+1))/3 < log n$。证明只需注意变换 $t mapsto -1/(t+1)$ 循环置换三根，并由模 $2$ 无整根得到不可约性。

最后设 $f(x) = x^4 + a_1 x^3 + a_2 x^2 + a_3 x + a_4$，$alpha$ 为其根，$delta = X alpha + Y alpha^2 + Z alpha^3$。把 $(1, delta, delta^2, delta^3)$ 用 $(1, alpha, alpha^2, alpha^3)$ 表示的过渡矩阵的行列式分解为二元三次预解式 $F(U, V)$ 在两个三元二次型 $Q_1, Q_2$ 处的值；当 $f(x) = x^4 - s$ 时它等于 $(X^2 - s Z^2)((X^2 - s Z^2)^2 + 4 s (Y^2 - X Z)^2)$。设 $m < 0$ 无平方因子且模 $4$ 不同余于 $1$。Gaál 的猜想断言：$bb(Q)(m^(1/8))$ 的每个幂整基生成元都与 $alpha = m^(1/8)$ 等价，仅在 $m = -1$ 时还需容许 $alpha^5, alpha^3, alpha^7$。

== 数值半群

#definition[数值半群及其不变量][设 $S subset.eq bb(N)$ 含 $0$ 且对加法封闭。若 $bb(N) without S$ 有限，则称 $S$ 为数值半群，并记亏格 $g(S) = |bb(N) without S|$，Frobenius 数 $F(S) = max (bb(N) without S)$，导子 $c(S) = F(S) + 1$，其中约定 $bb(N)$ 本身的 $F$ 为 $-1$。$S$ 的最小正元称为重数 $m(S)$，极小生成元的个数称为嵌入维数 $e(S)$。对正元 $d in S$，其 Apéry 集定义为 $op("Ap")(S, d) = lr(\{ s in S | s - d in.not S \})$。伪 Frobenius 数是满足 $x in.not S$ 且对一切非零 $s in S$ 有 $x + s in S$ 的整数，其个数称为类型 $t(S)$。]

余集有限这一条件使数值半群的结构相当刚性。

#theorem[结构定理与 Apéry 分解][$bb(N)$ 的加法子半群 $A$ 或为 $lr(\{0\})$，或含正元。后一情形下存在正整数 $d$，使 $A subset.eq d bb(N)$ 且 $d bb(N) without A$ 有限；这样的 $d$ 唯一，即 $A$ 中全体元素的最大公因数。特别地，$A$ 有限生成，且 $A$ 为数值半群当且仅当该最大公因数等于 $1$。若 $S$ 为数值半群而 $d in S$ 为正元，则 $S$ 是 $op("Ap")(S, d)$ 与 $S + d$ 的不交并，$|op("Ap")(S, d)| = d$，并且
$ F(S) = op("max") op("Ap")(S, d) - d, quad g(S) = sum_(w in op("Ap")(S, d)) floor(w / d). $]

#proof[把 $A$ 的元素按模 $d$ 分类，可得每类中的最小元及其后的全部倍数；Apéry 分解则来自 $S$ 中每个元素唯一地写成 $q d + w$。]

整数环上的情形同样可完全分类：$bb(Z)$ 的非空加法子半群恰为 $lr(\{0\})$、$d bb(Z)$、$d bb(N)$ 的余有限子集或 $-d bb(N)$ 的余有限子集，其中 $d > 0$，且四种情形互斥。

#theorem[刚性定理][设 $S_1, S_2$ 为数值半群。任意加法半群同态 $S_1 -> S_2$ 都是乘以某个固定的自然数 $d$；若该同态为满射，则 $d = 1$。于是两个同构的数值半群必相等，每个数值半群的加法自同构群平凡。]

其要点在于：因 $S_1$ 的余集有限，任意两个元素在充分大的倍数下可以互相比较，故同态在 $S_1$ 上必为乘法；满射时 $S_2$ 的最大公因数为 $1$，迫使 $d = 1$。

生成函数把这些不变量统一起来。记间隙多项式 $Phi_S(X) = sum_(g in.not S) X^g$，Hilbert 级数 $H_S(X) = sum_(s in S) X^s$，则 $H_S(X) + Phi_S(X) = 1 / (1 - X)$，且 $(1 - X^d) H_S(X) = sum_(w in op("Ap")(S, d)) X^w$。对生成元次数族 $d_i$，Hilbert 分子 $Q_S = product_i (1 - X^(d_i)) H_S(X)$ 是多项式；由 Apéry 多项式与间隙多项式的恒等式，间隙的任意次幂和都可用 Apéry 集的元素表示，而 $lr(chevron.l a, b chevron.r)$ 的分子即 $1 - X^(a b)$。

余集有限这一假设不可去：$bb(N)$ 与 $2 bb(N)$ 由 $x mapsto 2x$ 同构却不相等。

不可约性由间隙关于 $F(S)$ 的反射性质刻画。称数值半群 $S$ 不可约，如果它不能写成两个严格更大的数值半群的交；则 $S$ 不可约当且仅当 $c(S) = 2 g(S)$ 或 $c(S) + 1 = 2 g(S)$，这两种情形分别称为对称与伪对称，等价地说，对每个间隙 $x$ 都有 $F(S) - x in S$ 或 $2x = F(S)$。两个生成元的情形是显式的：若 $a, b$ 互素，则 $lr(chevron.l a, b chevron.r)$ 对称，$F = a b - a - b$，$g = (a - 1)(b - 1) / 2$，关于 $a$ 的 Apéry 集为 $lr(\{0, b, 2b, dots, (a-1)b\})$。例如 $lr(chevron.l 2, 3 chevron.r)$ 对称，$lr(chevron.l 3, 4, 5 chevron.r)$ 伪对称，而 $lr(chevron.l 4, 6, 7, 9 chevron.r)$ 可约。每个数值半群都可分解为有限多个不可约数值半群的交，其最少分量数不超过大伪 Frobenius 数的个数。

Wilf 猜想至今未决，它断言 $F(S) <= e(S) n(S) - 1$，其中 $n(S)$ 是 $S$ 中小于 $F(S)$ 的元素个数。该不等式在下列情形成立：$S$ 对称；$S$ 具有极大嵌入维数；$t(S) + 1 <= e(S)$；$e(S) <= 3$；以及 $c(S) <= 3 m(S)$。此外恒有
$ 2 n(S) + t(S) <= c(S) + 1, quad 2 c(S) <= 2 e(S) n(S) + (e(S) - 2)(m(S) - 1), $
前式取等当且仅当 $S$ 几乎对称。

亏格分层还带有一棵自然的树。记 $cal(S)_g$ 为亏格 $g$ 的数值半群全体，$N(g) = |cal(S)_g|$。对 $S in cal(S)_g$，大于 $F(S)$ 的极小生成元称为有效生成元，其个数记为 $h(S)$；映射 $(S, s) mapsto S without lr(\{s\})$ 给出带标记的半群与 $cal(S)_{g+1}$ 之间的双射，故 $sum_(S in cal(S)_g) h(S) = N(g+1)$。

#theorem[亏格的渐近计数][集合 $cal(S)_g$ 有限且 $N(g) <= 2^(2g)$。令 $phi = (1 + sqrt(5)) / 2$，则存在常数 $C > 0$ 使
$ lim_(g -> infinity) N(g) / phi^g = C. $
若 $t(g, h)$ 表示 $cal(S)_g$ 中恰有 $h$ 个有效生成元的半群个数，则
$ phi^(-g) sum_(h >= 0) |t(g, h) - C phi^(g - h - 2)| -> 0 quad (g -> infinity). $]

#proof[在以有效生成元为边的半群树上逐层求和，可得有效生成元个数的分布收敛到一个公比为 $phi^(-1)$ 的几何分布；对 $h$ 求和即得 $N(g)$ 的渐近式。]

满足 $c(S) <= 2 m(S)$ 的亏格 $g$ 的半群恰有 Fibonacci 数 $F_(g+1)$ 个，因此 $C >= phi / sqrt(5)$，相邻亏格的个数之比趋于 $phi$，而有效生成元的平均个数趋于 $phi$。Bras-Amorós 的猜想 $N(g-1) + N(g-2) <= N(g)$ 蕴含 $N(g)$ 的单调性。

== p 进对数、数字展开与赋值树

设 $p$ 为素数，$bb(Q)_p$ 为 p 进数域，$bb(Z)_p$ 为其整数环。本节汇集 p 进分析中几类相互呼应的构造：对数与指数的插值、规范数字展开、Haar 测度、Morita 的 Gamma 函数以及整多项式的赋值树。

#definition[p 进对数的收敛盘][
称 $a in bb(Q)_p$ 位于对数—指数收敛盘中，若 $norm(a) <= p^(-1)$（$p$ 为奇素数），或 $norm(a) <= 4^(-1)$（$p = 2$）。此时对数级数
$ L(a) = sum_(n=1)^infinity (-1)^(n-1) a^n / n $
收敛，并且 $norm(L(a)) = norm(a)$；指数级数在同一点与它互为逆映射。
]

#theorem[Cassels 插值定理][
设 $a$ 位于上述收敛盘中，令
$ f_a (X) = sum_(k=0)^infinity L(a)^k / k! X^k $。
则 $f_a$ 是半径 $1$ 的受限幂级数，在闭单位圆盘 $norm(s) <= 1$ 上满足加法函数方程 $f_a (s + t) = f_a (s) f_a (t)$，且对每个整数 $s$ 有 $f_a (s) = (1 + a)^s$。
]
#proof[由 $norm(L(a)^k / k!)$ 的一致几何衰减得到受限性；函数方程先在稠密的自然数子环上由二项型恒等式验证，再取连续延拓。相应的唯一性由 Strassmann 判别给出：若 $norm(1 - c) <= norm(a)$，则方程 $f_a (s) = c$ 在单位圆盘中至多有一个解。]

每个 $x in bb(Z)_p$ 有唯一的规范数字展开 $x = sum_(n=0)^infinity d_n (x) p^n$，其中 $d_n (x) in lr(\{0, dots, p - 1\})$，而移位算子 $T_p (x) = (x - d_0 (x)) / p$ 使数字的下标整体平移。

#theorem[数字展开的有理性判别][
设 $x in bb(Z)_p$。其规范数字序列最终周期，当且仅当 $x$ 属于 $bb(Q)$ 在 $bb(Q)_p$ 中的像；纯周期当且仅当 $x$ 表示一个满足 $-1 <= q <= 0$ 且分母不被 $p$ 整除的有理数 $q$。同样的判别对 $bb(Q)_p$ 上的规范 Laurent 数字展开也成立。
]
#proof[数字与移位算子的一一对应把周期性化为 $(p^T - 1) x$ 为整数的条件，再与有理数的有限位展开比较。对 Laurent 展开，先提取单位部分 $x p^(-v_p (x))$，即可化归到整数环上的论证。作为反例，三角型稀疏级数 $sum_k p^(k (k+1) / 2)$ 的数字不最终周期，因而是无理数。]

在 $bb(Q)_p^n$ 上取使闭单位球测度为 $1$ 的加法 Haar 测度 $mu$。闭球 $B_k (a) = lr(\{ x in bb(Q)_p^n | norm(x - a) <= p^k \})$ 的测度为 $p^(n k)$，闭球同时是半径 $p^(k+1)$ 的开球，而非零向量空间可数地分解为各球面 $S_k (0)$ 的不交并。

#theorem[随机 p 进矩阵的满射概率][
按 Haar 测度随机取 $a times c$ 矩阵 $M in M_(a times c)(bb(Z)_p)$，它作为线性映射 $bb(Z)_p^c -> bb(Z)_p^a$ 满射的概率为
$ product_(i = c - a + 1)^c (1 - p^(-i)) $。
特别地，$n times n$ 奇异矩阵构成的集合测度为零。
]
#proof[满射当且仅当模 $p$ 的约化满射，这由 Nakayama 判别给出；于是问题化为有限域上逐列选取的行线性无关计数，取极限即得乘积公式。]

Morita 的 p 进 Gamma 函数是符号阶乘序列 $g_p (n) = (-1)^n product_(1 <= j < n, p divides.not j) j$ 在 $bb(Z)_p$ 上的唯一连续延拓，其值恒为 $bb(Z)_p$ 中的单位。

#theorem[Morita Gamma 函数的函数方程与反射公式][
对任意 $x in bb(Z)_p$，有 $Gamma_p (x + 1) = -x Gamma_p (x)$（当 $x$ 为单位）与 $Gamma_p (x + 1) = -Gamma_p (x)$（当 $p divides x$）。若 $p$ 为奇素数，则
$ Gamma_p (x) Gamma_p (1 - x) = (-1)^a $，
其中 $a$ 是 $x$ 模 $p$ 在 $lr(\{1, dots, p\})$ 中的代表。
]
#proof[两条关系先对自然数由阶乘的定义直接验证，再利用连续性与 $bb(N)$ 在 $bb(Z)_p$ 中的稠密性延拓；反射公式是 Gauss 的素数幂 Wilson 定理在连续延拓下的形式。乘积公式与上升 Pochhammer 公式 $(a)_n Gamma_p (a) = (-1)^n Gamma_p (a + n)$ 由同一函数方程反复迭代得到。]

对整系数多项式 $Q$ 可定义其 p 进赋值树：第 $ell$ 层的顶点是模 $p^ell$ 的代表元 $r$，若 $v_p (Q(x))$ 在同余类 $r + p^ell bb(Z)$ 上恒定且 $Q$ 在其上不取零，则称该顶点终结；非终结顶点分裂为 $p$ 个子顶点。

#theorem[赋值树与 p 进根][
设 $Q$ 为整系数多项式，$p$ 为素数。则 $Q$ 的 p 进赋值树的顶点集无限，当且仅当 $Q$ 在 $bb(Z)_p$ 中有根；等价地，$Q$ 在 $bb(Z)_p$ 中有根当且仅当对每个 $N$ 都有整数 $x$ 使 $p^N divides Q(x)$。对二元整多项式，其赋值树中的无限非终结分支与 $bb(Z)_p^2$ 中的零点一一对应。
]
#proof[每层的非终结顶点有限，树上的一条无限分支给出模 $p^ell$ 的相容解系，由紧致性收敛为 $bb(Z)_p$ 中的根；反之，一个根的各级截断给出这样的分支。]

其余结果处于同一图景之中。Cassels 嵌入定理断言：特征零的有限生成域扩张可嵌入 $bb(Q)_p$，且这样的素数有无穷多个，并可把预先指定的有限集分别送入 $bb(Z)_p$ 及其单位群。二阶差商有界时的 Newton 迭代在 $bb(Z)_p$ 上收敛到唯一的根。Mazur 的正则化 Bernoulli 测度给出 Kummer 同余与 Kubota–Leopoldt zeta 伪测度，而 Kim 的费米 q 积分给出 Carlitz q-Euler 多项式的积分表示。

== $p$-进提升、多项式赋值序列与 Gross–Koblitz 公式

设 $p$ 为素数，$l >= 1$，$G = (G_0, dots, G_(m-1))$ 是 $n$ 个变量的整系数多项式组，$y in bb(Z)^n$ 满足 $G_i(y) equiv 0 (mod p^l)$。记 $J(G, y)$ 为模 $p$ 的雅可比矩阵，其 $(i, j)$ 元是 $frac(partial G_i, partial X_j)$ 在 $y$ 处的值模 $p$。提升集 $cal(L)_(l,k)$ 由所有 $z in (bb(Z)/p^k bb(Z))^n$ 组成，使得对每个 $i$ 都有 $G_i(y + p^l z) equiv 0 (mod p^(l+k))$；其定义与 $z$ 的代表元的选取无关。

#theorem[多元 Hensel 提升的计数][若 $J(G, y)$ 的秩为 $m$，则 $cal(L)_(l,k)$ 恰有 $p^(k(n-m))$ 个元素；一般地，其元素个数不超过 $p^(k n)$。]

#proof[将 $G_i(y + p^l z)$ 模 $p^(2l)$ 作一阶多元 Taylor 展开，得到 $G_i(y) + p^l sum_j partial_j G_i(y) z_j$，故每一步提升等价于在 $bb(F)_p$ 上解线性方程组 $J(G, y) z = c$。行满秩时该方程组恰有 $p^(n-m)$ 个解，逐层提升 $k$ 次即得结论。]

扩张赋值 $v_p$ 在 $bb(Q)$ 上取值于 $bb(Z) union lr(\{ infinity \})$，它在 $0$ 处取 $infinity$，在非零有理数处与通常的 $p$-进赋值一致，并把乘法变为加法：$v_p(q_1 q_2) = v_p(q_1) + v_p(q_2)$，$v_p(q^k) = k v_p(q)$。对 $P in bb(Z)[X]$ 考虑赋值序列 $a(n) = v_p(P(n))$。合同式 Hensel 引理断言：若 $v_p(P(x_0)) >= N > 2 v_p(P'(x_0))$，则 $P$ 在 $bb(Z)_p$ 中有唯一根 $xi$，且 $v_p(xi - x_0) >= N - v_p(P'(x_0))$。

#theorem[赋值序列的周期性二分][设 $P in bb(Z)[X]$ 非零。序列 $n |-> v_p(P(n))$ 周期当且仅当 $P$ 在 $bb(Z)_p$ 中没有根，此时它的最小正周期是 $p$ 的幂；若 $P$ 不可约，则该序列或者周期，或者无界。]

若 $P$ 在 $bb(Z)_p$ 中有根，则取自然数逼近该根可使 $v_p(P(n))$ 任意大，故序列不周期；反之，无根时 $v_p(P(x))$ 在紧集 $bb(Z)_p$ 上一致有界，而界 $B$ 蕴含序列以 $p^(B+1)$ 为周期，因为 $P(n)$ 模 $p^(B+1)$ 只依赖于 $n$ 模 $p^(B+1)$。例如 $X^2 + 1$ 的 $2$-进赋值序列的最小周期为 $2$，而 $X^2 - 17$ 的赋值序列无界，因为 $17$ 在 $bb(Z)_2$ 中是平方；一般地，整数 $a$ 是 $bb(Z)_2$ 中某个单位的平方当且仅当 $a equiv 1 (mod 8)$，其余剩余类给出的多项式在 $bb(Z)_2$ 中无根。

在模 $p^r$ 的层面，$x in bb(Z)/p^r bb(Z)$ 的截断赋值在 $x = 0$ 时取 $r$，否则取其代表的 $p$-进赋值，向量的赋值取两个坐标的最小值。于是每个 $bold(x) in (bb(Z)/p^r bb(Z))^2$ 有唯一的原始分解 $bold(x) = p^(v_(bold(x))) tilde(bold(x))$，其中 $tilde(bold(x))$ 至少有一个坐标不被 $p$ 整除。记 $norm(bold(x)) = x_0^2 + x_1^2$，并令 $C_(j,r)$ 为范数等于 $j$ 的向量之集。群 $"SO"_2(bb(Z)/p^r bb(Z))$ 是交换群，它与单位圆 $C_(1,r)$ 之间有典范双射；对奇素数 $p$ 与 $s <= r$，约化同态 $rho_(r,s)$ 满射，其核的阶为 $p^(r-s)$。

#theorem[轨道的分类与基数][设 $p equiv 3 (mod 4)$，$r >= 1$。则 $"SO"_2(bb(Z)/p^r bb(Z))$ 的阶为 $p^(r-1)(p+1)$。对非零的 $bold(x)$，记 $v = v_(bold(x))$，则 $bold(x)$ 的轨道等于缩放圆 $p^v C_(norm(tilde(bold(x))), r-v)$，其基数为 $p^(r-v-1)(p+1)$，而其稳定子的阶为 $p^v$。]

证明由缩放等变性 $g dot (p^v u) = p^v (rho_(r, r-v)(g) dot u)$ 与轨道–稳定子恒等式得到；对任意奇素数，只要 $norm(tilde(bold(x)))$ 是单位，同样的轨道刻画仍然成立。

对轨道 $O_(bold(m))$，定义差能量 $E_r(bold(m), bold(z))$ 为满足 $bold(x) - bold(x') = bold(z)$ 的有序对 $(bold(x), bold(x')) in O_(bold(m))^2$ 的个数。它满足缩放等变性 $E_r(p^v bold(u), p^v bold(z)) = E_(r-v)(bold(u), bold(z))$，并在 $bold(z)$ 不落在缩放子格时为零。当 $norm(tilde(bold(m)))$ 为单位时有一致界 $E_r(bold(m), bold(z)) <= 2 p^(r - v_(bold(m)) - 1)$。在轨道上取归一化测度 $upright("d") sigma_(V_(bold(m)))$，并定义曲面扩张算子
$ cal(E)_(bold(m)) f (bold(y)) = abs(O_(bold(m)))^(-1) sum_(bold(x) in O_(bold(m))) f(bold(x)) psi(lr(chevron.l bold(x), bold(y) chevron.r)) $。
把上述能量界代入四阶矩恒等式，即得 $L^2$–$L^4$ 扩张估计；对 $p equiv 3 (mod 4)$ 与非各向同性轨道分别有相应的显式形式。

最后转向 Gauss 和的计算。Teichmüller 提升给出乘法特征 $omega_p$，它把非零剩余类送到 $bb(Z)_p$ 中唯一的 $(p-1)$ 次单位根，并在 $0$ 处取零；Morita 的 $p$-进 Gamma 函数 $Gamma_p$ 满足 Gauss–Morita 乘法公式，其特例给出六次与三次恒等式 $Gamma_p(1/6) Gamma_p(5/6) = (3/p) Gamma_p(1/3) Gamma_p(2/3)$。在 $bb(C)_p$ 中取本原 $p$ 次单位根 $zeta$，Dwork 一致化子 $pi$ 是满足 $pi^(p-1) + p = 0$ 与 $norm(pi - (zeta - 1)) <= norm(zeta - 1)^2$ 的唯一元素，其范数为 $norm(pi) = p^(-1/(p-1))$，且 $pi in bb(Q)_p(zeta)$。分裂级数 $theta_pi (X) = exp(pi (X - X^p))$ 的系数满足 $norm(c_n) <= p^(-((p-1)/p^2) n)$，因而过收敛，并在 Teichmüller 根上取值为 $theta_pi (omega_p(x)) = zeta^x$；Artin–Hasse 指数 $E_p(X) = exp(sum_(k >= 0) X^(p^k)/p^k)$ 则满足 $E_p(X)^p = E_p(X^p) exp(p X)$，且其系数均为 $p$-整的。

#theorem[Gross–Koblitz 公式][设 $zeta in bb(C)_p$ 为本原 $p$ 次单位根，$psi_zeta$ 为对应的加法特征，$pi$ 为其 Dwork 一致化子。对 $0 <= j <= p-2$，
$ g(omega_p^(-j), psi_zeta) = - pi^j Gamma_p(j/(p-1)) $；
对任意整数 $j$，右端的 $j/(p-1)$ 换成它的小数部分，指数换成 $(p-1)$ 乘以该小数部分。]

#proof[以系数 $(-pi)^(-m) (alpha)_m$ 构造移位线性泛函 $Lambda_alpha$。在 $alpha = j/(p-1)$ 处逐项相消得到 Gauss 和，在负整数处由 $Gamma_p$ 给出，并在 $bb(Z)_p$ 上作 $p$-进插值。]

== 整系数多项式、周期序列与部分 zeta 函数

设 $b > 1$ 为整数。以 $-b$ 为基，每个整数都有唯一的规范展开 $z = sum_(j=0)^(ell-1) u_j (-b)^j$，其中数字 $u_j in lr(\{0, dots, b-1\})$，且 $ell = 1$ 或最高位 $u_(ell-1) != 0$；称 $ell$ 为负基长度。存在性来自以 $-b$ 作带余除法并对商迭代，唯一性由最高位数字归纳得到。长度带有明显的算术含义：$z != 0$ 时长度为奇数当且仅当 $z >= 0$；长度为 $2k+1$ 的整数恰好充满区间 $lr([(b^(2k)+b)/(b+1), (b^(2k+2)-1)/(b+1)])$；它在非负整数上递增，在负整数上递减，且每个正整数都出现为某个整数的长度。两数之和的长度不超过两者长度的最大者或恰为其加 $2$，两个非零整数之积的长度与长度之和相差 $lr(\{-3,-1,1\})$ 中之一。

首一整系数多项式若其全部复根都在闭单位圆盘内，称为 Kronecker 多项式。

#theorem[Kronecker 定理][Kronecker 多项式的非零复根都是单位根，因而每个 Kronecker 多项式在 $bb(Z)[X]$ 中分解为 $X^r product_(d in S) Phi_d(X)^(b(d))$，其中 $S$ 为有限正整数集，$b(d) >= 1$。]

#proof[根是代数整数且其共轭的绝对值均不超过 $1$；若某个根不是单位根，则其各次幂给出无穷多个共轭数，与共轭个数有限矛盾。]

此类多项式对乘积、幂与首一因子封闭。常数项非零时，首一多项式 $K$ 是 Kronecker 多项式当且仅当存在 $t > 1$、$s >= 1$ 使 $K$ 整除 $(X^t - 1)^s$；此时它还整除某个系数属于 $lr(\{-1,0,1\})$、常数项非零的首一多项式 $product_s (X^(N_s) - 1)$，而常数项为零的多项式不能整除任何这样的多项式。系数属于 $lr(\{0,1\})$ 且常数项为 $1$ 的多项式称为 Newman 多项式，其根都落在开环 $phi^(-1) < abs(alpha) < phi$ 内（$phi$ 为黄金比），且 $X - 1$ 不整除任何 Newman 多项式。在整数基 $b >= 2$ 处，若 $a, c in bb(Z)[X]$ 的系数同属一个长度为 $b$ 的连续整数区间且 $a(b) = c(b)$，则 $a = c$；区间宽度放宽到 $b + 1$ 时不再成立。

记 $N(f, r)$ 为 $f(x) equiv 0 mod r$ 在 $bb(Z)/r bb(Z)$ 中的解数。它对互素模数相乘，在平移 $X mapsto X + c$ 下不变，且 $N(f, r) <= r$；$p$ 为素数且 $f not equiv 0 mod p$ 时有 Lagrange 界 $N(f, p) <= op("deg") f$。按模 $p^k$ 的根纤维分解可得 $N(f, p^e) <= p^(e-k) N(f, p^k)$。Thue 引理断言：$m >= 2$ 且 $op("gcd")(a, m) = 1$ 时存在整数 $x, y$ 满足 $1 <= abs(x) <= sqrt(m)$、$1 <= abs(y) < sqrt(m)$ 与 $a x equiv y mod m$。对有限变量集 $sigma$ 上的多项式组 $F$，令 $phi_F(n)$ 计数 $x in (bb(Z)/n bb(Z))^sigma$，使 $F$ 中至少有一个多项式在 $x$ 处模 $n$ 的每个素因子均不为零；它是乘法函数，且 $phi_F(p^r) = p^((r-1) abs(sigma)) (p^(abs(sigma)) - N_F(p))$，从而有欧拉乘积 $phi_F(n) = n^(abs(sigma)) product_(p divides n) (1 - N_F(p)/p^(abs(sigma)))$。要求每个 $f(x)$ 都与 $n$ 互素的强形式可由容斥得到，两者对 $F = lr(\{X\})$ 都退化为欧拉函数。

#theorem[素数幂模的根数界][设 $f in bb(Z)[X]$ 的次数为 $D >= 1$，$p$ 为素数且 $f not equiv 0 mod p$。则对一切 $e >= 0$，
$ N(f, p^e) <= D p^(floor(((D-1) e)/D)) . $
此界精确：$f = X^D$ 时取等号；若 $D = 2$ 且 $p$ 不整除判别式，则 $N(f, p^e) <= 2$。]

#proof[对模 $p^k$ 的每个根，用 $f(x_0 + p^k X)$ 的 $p$-进赋值控制其纤维中的根数，再对 $e$ 归纳；单根情形即 Hensel 提升。]

设 $D, N in bb(Z)$。广义 Pell 方程 $X^2 - D Y^2 = N$ 的解是 $bb(Z)[sqrt(D)]$ 中范数为 $N$ 的元素，范数为 $1$ 的解构成的群通过乘法作用于解集，沿轨道的坐标满足二阶递推并由 Chebyshev 多项式 $T_n$、$U_(n-1)$ 表出。若 $D = c^2 D'$，则 $X^2 - c^2 D' Y^2 = N$ 与 $X^2 - D' Y'^2 = N$ 的解一一对应。方程 $x^2 - D y^2 = 1$ 的解不会两个坐标同为偶数；$D$ 为奇数时 $x$ 为奇数当且仅当 $y$ 为偶数，两个坐标皆奇则 $8 divides D$；正解若满足 $a_x < 2D + 1$ 即为基本解。若 $D$ 非平方且 $a_x > 1$，则每个解轨道含有满足 $a_y abs(s_x) <= (a_x - 1) s_y$ 的代表，由 Stolt–Nagell–Robertson 估计其坐标有界，故解集在 $a$ 的整数次幂作用下只有有限多个轨道。

记 $F_n$、$L_n$ 为斐波那契数与卢卡斯数，$pi(d)$、$pi_L(d)$ 为其模 $d$ 的最小正周期。则 $pi_L(d) divides pi(d)$，$5 divides.not d$ 时二者相等，$d = 5$ 时分别为 $20$ 与 $4$；周期对模数有整除单调性，且 $pi(F_(2j)) = 4j$（$j >= 2$）。记 $z(d)$ 为使 $d divides F_n$ 的最小正整数 $n$，则 $d divides F_n$ 当且仅当 $z(d) divides n$，并且 $pi(d)/z(d) in lr(\{1,2,4\})$，等于 $4$ 当且仅当 $z(d)$ 为奇数。更一般地，对 $W_0 = 0$、$W_1 = 1$、$W_(n+2) = a W_(n+1) + b W_n$ 及与 $b$ 互素的模数 $m$，记 $alpha$ 为使 $m divides W_n$ 的最小正指标，$omega$ 为 $W_(alpha+1)$ 模 $m$ 的剩余类，则周期为 $alpha beta$，其中 $beta$ 是 $omega$ 的乘法阶，只可能取 $r$ 或 $2r$，$r$ 为 $(-b)^alpha$ 模 $m$ 的阶；$b = 1$ 时 $beta divides 4$。

数域 $K$ 的理想类 $A$ 的部分 Dedekind zeta 函数 $zeta_K(s, A)$ 在 $bb(C) without lr(\{1\})$ 上全纯，在 $op("Re")(s) > 1$ 时等于类 $A$ 中整理想的范数级数，并按未分歧特征展开为 $zeta_K(s, A) = 1/abs("Cl"(cal(O)_K)) sum_chi chi(A)^(-1) L(s, chi)$；对所有理想类求和恢复 $zeta_K(s)$，二次域中还有 $zeta_K(s, A^(-1)) = zeta_K(s, A)$。实二次域在 $s = -1$ 处的值由 Lang 公式给出，特别地属于 $bb(Q)$；若判别式为 $D = 4d$，Siegel–Zagier 公式给出 $zeta_K(-1) = 1/60 sum_(abs(ell) < sqrt(d)) sigma_1(d - ell^2)$。

记 $M(alpha)$ 为代数数 $alpha$ 的 Mahler 测度。

#theorem[Voutier 下界][设 $alpha$ 是次数 $d >= 2$ 的代数数且不是单位根，则 $op("log") M(alpha) > 2/(op("log")(3d))^3$。]

#proof[若 $alpha$ 的极小多项式不是首一且常数项绝对值为 $1$，则 $M(alpha) >= 2$，而 $d >= 2$ 时右端小于 $op("log") 2$。非互反的代数单位由 Blaschke 乘积给出 $32/25 < M(alpha)$。互反情形先用素数幂降次化归，再按次数分别处理：低次用 Newton 幂和恒等式与 Chebyshev 多项式，高次用合流 Vandermonde 行列式的 Hadamard 估计，其中 Rodrigues 多项式控制列向量的平方和，素数幂之和由 Chebyshev 的 30 恒等式估计。]

于是次数不超过 $n$ 的代数整数若不是单位根，必有共轭数 $beta$ 满足 $abs(beta) > 1 + 1/(30 n^2 op("log")(6n))$；又若 $P = P_0 + X^r P_1$ 的两段在 Weil 高度上相差足够大，则 $P(alpha) != 0$。

== 素数的取值、表示与分布

整数多项式的素数取值问题始于 Bunyakovsky。称 $f in bb(Z)[X]$ 无固定素因子，若整除所有 $f(n)$（$n >= 1$）的正整数只有 $1$；这等价于对每个素数 $p$ 存在整数 $n$ 使 $p divides.not f(n)$，并蕴含 $f$ 本原。实用判据是：若 $op("gcd")(f(a), f(b))$ 的每个素因子都不整除某个 $f(c)$，则 $f$ 无固定素因子。

#definition[Bunyakovsky 多项式][设 $f in bb(Z)[X]$ 的首项系数为正、在 $bb(Z)$ 上不可约且无固定素因子，则称 $f$ 为 Bunyakovsky 多项式。]

三个条件都不可省：首项系数为负的非常数多项式只取有限多个正值，非平凡分解 $f = g h$ 的值最终全为合数，有固定素因子时素数值至多有限多个。一次情形即 Dirichlet 定理，故猜想在一次多项式上成立；一般情形即 Bunyakovsky 猜想，它蕴含 $n^2 + 1$ 型素数有无穷多个。

#theorem[Schinzel 假设 H][设 $S$ 是有限个首项系数为正、不可约的整系数多项式，且乘积 $product_(f in S) f$ 无固定素因子，则有无穷多个正整数 $n$，使每个 $f in S$ 在 $n$ 处取正素数值。]

可容许性对取子族封闭，单元素族正是 Bunyakovsky 条件。乘积条件不可省：$X$ 与 $X + 1$ 各自可容许，但 $2$ 整除每个 $n(n+1)$，二者仅在 $n = 2$ 处同时为素数。线性形式 $a_i n + b_i$ 的相应断言是 Dickson 猜想；其定量形式为素数 $k$-元组猜想，可容许 $k$ 元组的计数函数渐近于 $c x / (op("log") x)^k$，$k = 1$ 由算术级数中的素数定理证实。孪生素数猜想是 $k = 2$ 的特例，精确形式为 $pi_2(X) tilde.equiv 2 C_2 X / (op("log") X)^2$，其中 $C_2 = product_(p > 2) (1 - 1/(p - 1)^2) > 0$。

Goldbach 问题考察素数对的加法表示。记 $G(m)$ 为使 $m - p$ 亦为素数的素数 $p$ 之集，它在 $p mapsto m - p$ 下封闭且有限；$m$ 是两素数之和当且仅当 $G(m)$ 非空。奇数 $m$ 是两素数之和当且仅当 $m - 2$ 为素数，而 $m <= 3$ 时 $G(m) = emptyset$。强 Goldbach 猜想断言每个大于 $2$ 的偶数都是两素数之和，它等价于这些 $G(m)$ 皆非空，并蕴含每个大于 $5$ 的自然数是三个素数之和。三素数问题已获无条件解决。

#theorem[Vinogradov 三素数定理][每个充分大的奇数都是三个素数之和，且可要求三个素数两两不同；更强地，存在常数 $c > 0$，使充分大的奇数 $N$ 满足 $R_3(N) >= c N^2 / (op("log") N)^3$。]

#proof[证明走圆方法：主弧上由 Siegel–Walfisz 逼近给出奇异级数，其截断部分对奇数一致地不小于 $1/2$；次弧上由三次指数和的相消控制误差。阈值不能低于 $6$，而三个互异素数之和的阈值不能低于 $12$。]

素数间隙与短区间方面，Chebyshev 的五项阶乘恒等式给出显式界：记 $A = 1/2 op("log") 2 + 1/3 op("log") 3 + 1/5 op("log") 5 - 1/30 op("log") 30$，则 $921/1000 <= A <= 922/1000$，且对 $x >= 30$ 有 $A x - 5 op("log")(x + 1) - 1 <= psi(x)$，对一切 $x >= 0$ 有 $psi(x) <= 6/5 A x + 5/2 (op("log")(x + 1))^2$。

#theorem[短区间中的素数][对每个实数 $x >= 396738$，区间 $(x, x(1 + 1/(25 (op("log") x)^2))]$ 中含有素数；对每个 $x >= "exp"(3 "exp"(32.892))$，区间 $(x, x + 3 x^(2/3)]$ 中含有素数。]

系数是精确的：把 $3 x^(2/3)$ 换成 $x^(2/3)$ 在 $x = 7$ 处失效。Cramér 猜想断言存在 $C > 0$ 使 $p_(n+1) - p_n <= C (op("log") p_n)^2$，它蕴含 $C sqrt(p_n) op("log") p_n$ 型界。

#theorem[偶完全数的刻画][自然数 $n$ 为偶完全数，当且仅当存在素数 $p$ 使 $2^p - 1$ 也为素数且 $n = 2^(p-1)(2^p - 1)$；这样的 $p$ 唯一。]

记 $M(x)$ 为小于 $x$ 的 Mersenne 素数指数的个数。Lenstra–Pomerance–Wagstaff 猜想断言 $M(x) tilde.equiv (e^gamma / op("log") 2) op("log") x$，它特别蕴含 Mersenne 素数有无穷多个，且常数由渐近式唯一确定。

Proth–Gilbreath 三角形由素数序列反复作相邻绝对差得到，猜想其左边除首项外恒为 $1$；内射线上的项无条件为偶数，其模 $4$ 的分布被猜想为渐近均匀。对映射 $p mapsto 2p + 1$ 反复迭代，每个素数恰属于一条完备 Cunningham 链，链头有无穷多个，而平凡链在链头中占比趋于 $1$。

#proposition[幂剩余的超平面覆盖判据][设 $q$ 为奇素数，$a_0, dots, a_(l-1)$ 为非零且非 $q$ 次幂的整数，并取 $k >= 2$ 个互不相同的素数 $p_0, dots, p_(k-1)$。则该族模几乎所有素数含有 $q$ 次幂剩余，当且仅当相应的坐标超平面覆盖 $bb(F)_q^k$。]

#proof[依据是分圆域 $bb(Q)(zeta_q)$ 上的 Kummer 理论：非零整数在该域中为 $q$ 次幂当且仅当在 $bb(Z)$ 中为 $q$ 次幂，互异素数的像在 $K^times / (K^times)^q$ 中 $bb(F)_q$-线性无关，故添加 $q$ 次根所得扩张的相对次数为 $q^k$，绝对次数为 $(q - 1) q^k$。例如 $q = 3$ 时，$lr(\{ 2, 5, 10, 20 \})$ 的四个超平面覆盖 $bb(F)_3^2$，而 $lr(\{ 2, 5, 10 \})$ 不覆盖。]

== 素数簇与素数计数的精细估计

设 $k$ 个整系数线性形式为 $L_i (n) = u_i n + v_i$，其中 $u_i >= 1$。称该族#emph[可容许]，若对每个素数 $p$ 都存在整数 $m$，使 $p$ 不整除任何一个 $L_i (m)$；这等价于对每个素数 $p$，同余式 $u_i m + v_i equiv 0 (mod p)$ 的解数严格小于 $p$。可容许性在重新编号与整体平移下保持，并且蕴含 $op("gcd")(u_i, v_i) = 1$。位移族 $n$、$n + 1$ 不可容许，而 $(0, 2, 6)$ 给出可容许的例子。

#definition[二进区间上的素数簇计数][
设 $cal(A) subset.eq bb(Z)$，$cal(P) subset.eq bb(N)$ 为素数集。记
$ cal(A)[x] = \#\{ n in cal(A) : x <= n < 2x \}, quad cal(A)[x; q, a] = \#\{ n in cal(A) : x <= n < 2x, n equiv a (mod q) \}, $
以及素数簇计数
$ cal(N)_(cal(A), m)[x] = \#\{ n in cal(A) : x <= n < 2x, \#\{ i : L_i (n) in cal(P) \} >= m \}. $
Maynard 的良分布假设由 $cal(A)[x; q, a]$ 关于模数 $q$ 的分布估计与各形式 $L_i$ 的素数值计数估计两部分组成。
]

Dickson 猜想断言：对任意单射的可容许位移族 $a_1, dots, a_k$，存在无穷多个 $n$ 使所有 $n + a_i$ 同时为素数，其定量形式允许 $k$ 随 $x$ 增长。$k = 1$ 的情形无条件成立，而位移对 $(0, 1)$ 说明可容许性不可省去。

#proposition[可容许子族的提取][
存在绝对常数 $c > 0$，使任意由 $s >= 5$ 个两两不同且系数互素的线性形式组成的族，都含有基数不小于 $c s / log s$ 的可容许子族。
]
#proof[逐个素数筛去使所有形式同时为零的剩余类，被筛去的比例由 Mertens 第三定理控制。]

分析方面的输入是 Dirichlet 特征均分：Landau–Page 定理断言，对充分大的 $x$ 存在不超过 $exp(c_1 sqrt(log x))$ 的异常模数 $B$，使除该模数之外，带特征的 Chebyshev 和在模数的平方根范围内均分；其证明工具是复合模数上的 Vaughan 四项分解与 Pólya–Vinogradov 界。

#theorem[稠密素数簇定理][
设 $alpha > 0$，$theta in (0, 1)$，整数集 $cal(A)$ 满足关于 $(cal(P), (L_i), B, x, theta)$ 的 Maynard 良分布假设，且形式族 $(L_i)$ 可容许、两两不同。则存在常数 $C, c > 0$，使当 $x$ 充分大且 $m <= c log log x$ 时，
$ cal(N)_(cal(A), m)[x] >= C frac(x, (log x)^k). $
]
#proof[这是 Maynard 的多维筛法定理，由加权筛法作用于良分布序列得到。]

与可容许子族的提取相结合，可把可容许性假设换成“两两不同且系数互素”。两个假设都不能去掉：$L_0 (n) = n$ 与 $L_1 (n) = n + 1$ 在 $n >= 3$ 时不可能同时为素数，而常值形式族在每个 $n$ 处至多给出一个值。

记 $theta(x) = sum_(p <= x) log p$，$psi(x) = sum_(p^k <= x) log p$，$pi(x)$ 为不超过 $x$ 的素数个数。

#theorem[Chebyshev 界与 Mertens 估计][
存在正常数 $c_1, c_2, a, b$，使对一切 $x >= 2$，
$ c_1 x <= theta(x) <= psi(x) <= c_2 x, quad a frac(x, log x) <= pi(floor(x)) <= b frac(x, log x). $
此外，$sum_(p <= x) frac(log p, p) - log x = O(1)$，且 $product_(p <= x) (1 - 1/p)$ 与 $1 / log x$ 同阶。
]
#proof[从恒等式 $log(n!) = sum_(m=1)^n psi(n/m)$ 出发作部分求和，结合 $n!$ 的素因子分解与显式 Euler 乘积估计。]

由素数定理，第 $k$ 个素数满足 $p_k tilde k log k$，前 $k$ 个素数之积 $P_k$ 满足 $log P_k tilde k log k$。令
$ S(x) = sum_(p <= x) log frac(p, p - 1), quad R(x) = S(x) - log log x - gamma, quad Q(x) = S(x) - log log theta(x) - gamma, $
并记 Chebyshev 尾积分
$ H(x) = integral_x^infinity (theta(t) - t) frac(log t + 1, t^2 (log t)^2) dif t. $
Stieltjes–Abel 分部积分给出 $R(x) = frac(theta(x) - x, x log x) - H(x) - sum_(p > x) d_p$，其中 $d_p = log frac(p, p - 1) - frac(1, p)$；由 $log log$ 的凹性还得到 $Q(x) >= -H(x) - sum_(p > x) d_p$。尾积分 $H(x)$ 在 $[2, infinity)$ 上连续、有界并趋于零。

#theorem[Gronwall 定理与 Robin 判据][
记 $G(n) = frac(sigma_1 (n), n log log n)$。则 $limsup_(n -> infinity) G(n) = e^gamma$，并且 $G("lcm"(1, dots, m)) -> e^gamma$。若黎曼猜想成立，则对每个整数 $n > 5040$ 有 $G(n) < e^gamma$；Robin 不等式对所有 $n > 5040$ 成立又等价于黎曼猜想。
]
#proof[上界与下界分别由 Mertens 乘积估计和高度合成数的构造给出；Robin 的判据则把显式公式的误差项与 $sigma_1$ 的乘积展开相比较。]

常数 $e^gamma$ 不可减小，阈值 $5040$ 也不可放宽，因为 $e^gamma < G(5040)$；不等式对 $n = 5041$ 以及一切素数 $p >= 23$ 无条件成立。

#theorem[Schoenfeld 判据与 Mertens 余项的振荡][
无条件地存在常数 $C_0, C_1 > 0$，使 $abs(theta(x) - x) < C_0 x / log x$，且 $p_(k+1) - p_k < C_1 p_k / log p_k$。黎曼猜想成立当且仅当对每个 $epsilon > 0$ 存在 $C > 0$ 使 $abs(theta(x) - x) < C x^(1/2 + epsilon)$ 对一切 $x > 1$ 成立，也当且仅当存在 $X_0 > 0$ 使 $abs(theta(x) - x) < sqrt(x) (log x)^2 / (8 pi)$ 对一切 $x > X_0$ 成立。若黎曼猜想不成立，则存在 $0 < b < 1/2$ 与 $delta > 0$，使 $Q(x)$ 与 $H(x)$ 在任意远处都取得大于 $delta x^(-b)$ 与小于 $- delta x^(-b)$ 的值。
]
#proof[两个等价性来自显式公式的误差估计与零点存在性的反证；振荡结论则是 Landau 振荡定理应用于 $H(x)$ 的 Mellin 变换。]

在黎曼猜想下，$abs(Q(x)) < log x / (3 pi sqrt(x))$，且 $abs(R(x) - Q(x)) < (1 + epsilon) log x / (8 pi sqrt(x))$，其中 $x$ 充分大。

== 伪余图、极图与伪素数的算术结构

设 $G$ 是顶点集为 $V$ 的简单图，$G^c$ 为其补图，$G[W]$ 为顶点子集 $W$ 诱导的子图，$P_4$ 为四个顶点的路。

#definition[余图、伪余图与极图][
  称 $G$ 为#emph[余图]，若它不含诱导的 $P_4$；称 $G$ 为#emph[伪余图]，若删去至多一个顶点后是余图。称 $G$ 为#emph[簇图]，若邻接关系在相异顶点上传递；称 $G$ 为#emph[极图]，若存在 $A subset V$，使 $G[A]$ 是完全多部图而 $G[V without A]$ 是簇图；$A$ 可取为独立集时称 $G$ 为#emph[单极图]，顶点集可分成一个团与一个独立集时称 $G$ 为#emph[分裂图]。
]

余图对模块化构造封闭：以余图 $H$ 为底、余图为纤维的字典和仍是余图，非空纤维时反之亦然；不交并与完全连接则各分量皆为余图。Seinsche 的二分断言有限图 $G$ 是余图，当且仅当对每个非平凡的 $s subset V$，$G[s]$ 与 $G^c[s]$ 中至少一个不连通；整数集上以“两个相异整数相邻当且仅当其最小值为偶数”定义的图说明有限性不可省。

#theorem[极图的层次与二分][
  分裂图、簇图与二部图都是单极图，单极图与完全多部图都是极图，取补保持分裂性与极性。$G$ 与 $H$ 的不交并是极图，当且仅当两者都是单极图，或其中一个是极图而另一个是簇图；完全连接的判别由对偶给出。
]
#proof[
  各条包含关系由取 $A$ 为独立集或单点集得到，补图对偶来自完全多部图与簇图的互换；二分则对两个分量的极分解作分类讨论。
]

至多四个顶点的图都是单极图，而四轮图与 $P_3$ 的不交并是八个顶点的非极余图。

#theorem[五顶点障碍与顶点传递刚性][
  五个顶点上的图不是伪余图，当且仅当它同构于五边形 $C_5$。对任意顶点集，顶点传递的图是伪余图，当且仅当它是余图；循环图亦然。
]
#proof[
  删去任一顶点后仍留有诱导 $P_4$ 的五顶点图只有五边形；刚性由传递性把被删去的顶点送到任意顶点，再利用 $P_4$ 的自补性得到。
]

伪余图对诱导子图、同构与取补封闭；$G$ 与 $H$ 的不交并与完全连接是伪余图，当且仅当一个是余图而另一个是伪余图。张量积给出另一种障碍：若 $G$ 含一条边而 $H$ 含三角形，则 $G times.o H$ 不是余图；若两个因子都含三角形，则 $K_3 times.o K_3$ 是其诱导子图，故该图不是极图。

在 $bb(Z)/n bb(Z)$ 上定义酉 Cayley 图 $X_n$：两个相异剩余类相邻当且仅当其差是单位；整循环最大公因数图 $"ICG"_n(D)$ 则以 $op("gcd")(op("val")(x-y), n) in D$ 作为相邻条件。

#theorem[酉 Cayley 图的算术分类][
  $X_n$ 是余图，当且仅当 $n = 1$ 或 $n$ 是素数幂，此时 $X_n$ 是完全多部图；当 $n$ 为偶数时 $X_n$ 是二部图。对互素的 $m, n >= 2$，有 $X_(m n) tilde.eq X_m times.o X_n$。对素数 $p$、$k in bb(N)$ 及任意 $D subset bb(N)$，$"ICG"_(p^k)(D)$ 是余图。
]
#proof[
  模 $p^k$ 时，同一剩余类模 $p$ 中的顶点互不相邻，不同剩余类之间完全相连；一般情形用中国剩余定理分解出两个都含三角形的因子，由张量积障碍得到必要性。
]

设 $Gamma(M)$ 为交换幺半群 $M$ 的非零零因子上的零因子图，相异两点相邻当且仅当其乘积为零。对 $M = bb(Z)/n bb(Z)$，按 $op("gcd")(x, n) = d$ 分层，真因子 $d$ 的层恰有 $phi(n/d)$ 个元素，第 $d$ 层的 $x$ 与第 $d'$ 层的 $y$ 相邻当且仅当 $n divides d d'$。于是 $bb(Z)/(p q)bb(Z)$ 的零因子图同构于 $K_(q-1, p-1)$，素数幂的零因子图是分裂图，$bb(Z)/(p^2 q)bb(Z)$ 的零因子图是伪余图当且仅当 $p = 2$ 或 $q = 2$；四个真因子依次相邻而不两两配对时，它不是余图。

#theorem[Pocklington 素性判别法][
  设 $n > 1$，$F divides n - 1$，且对 $F$ 的每个素因子 $q$ 存在 $a in bb(Z)/n bb(Z)$，使 $a^(n-1) = 1$ 且 $a^((n-1)/q) - 1$ 是单位。则 $n$ 的每个素因子 $r$ 满足 $F divides r - 1$；若更有 $n < (F+1)^2$，则 $n$ 是素数。
]
#proof[
  模 $r$ 考察 $a$ 的阶：它整除 $n - 1$ 却不整除 $(n-1)/q$，故 $F divides r-1$。于是 $n$ 的每个素因子至少为 $F+1$，而 $n < (F+1)^2$ 排除了两个这样的因子。
]

这些条件可用快速模幂检验：取 $F = 2 · 3^2$、底 $5$ 可证 $73$ 为素数；而 $n = 15$、$F = 2$、$a = -1$ 说明界不可放宽。

再设 $n > 1$ 与 $a$ 互素。若对每个整除 $n$ 且大于 $1$ 的 $d$ 都有 $op("ord")_d(a) = op("ord")_n(a)$，称 $n$ 为以 $a$ 为底的 primover 数，其合数情形称为#emph[超伪素数]。奇数 $n > 1$ 与 $b$ 互素且 $b^((n-1)/2) equiv J(b, n) mod n$ 时，称 $n$ 为以 $b$ 为底的 Euler–Jacobi 概素数，其合数情形称为 Euler–Jacobi 伪素数，$J$ 为 Jacobi 符号。

#theorem[伪素数的层级][
  Euler–Jacobi 概素数都是 Fermat 概素数。与 $a$ 互素的素数都是 primover 数，且 $n$ 是 primover 数当且仅当对 $n$ 的每个素因子 $q$ 都有 $op("ord")_q(a) = op("ord")_n(a)$；此时 $op("ord")_n(a) divides n - 1$，故 $n$ 是 Fermat 概素数，而奇 primover 数是 Euler–Jacobi 概素数。两类伪素数都是 Fermat 伪素数。
]

例如 $2047$ 与 $121$ 分别是以 $2$、$3$ 为底的超伪素数，而 $341$ 是以 $2$ 为底的 Fermat 伪素数却不是 Euler–Jacobi 概素数。

最后，模 $M$ 的平方可取到与 $M$ 互素的代表元，而对有限个奇素数可同时指定 $c equiv 3 mod 4$ 与 $c equiv 2 mod r$。Matomäki 的二次剩余子群技巧把 Carmichael 数的构造化为乘积群 $G_1 times G_2$ 中的组合问题：两个因子的指数分别整除 $e_1, e_2$ 且 $op("gcd")(e_1, e_2) divides 2$ 时，充分大的取值族中有子族的乘积落入二次剩余子群；配合光滑素数的分布下界与筛法估计，即得 Carmichael 数在二次剩余数列中的下界。

== 形式 q-级数、theta 乘积与多重求和恒等式

设 $R$ 为交换环，形式幂级数环 $R[[X]]$ 赋予逐系数拓扑。记 $(a;q)_n = product_(i=0)^(n-1) (1 - a q^i)$；当 $q$ 的常数项为零时，$(a;q)_infinity$ 是这些有限乘积的系数稳定极限。取 $q = X$ 得 Euler 乘积 $E(X) = (X; X)_infinity$。Ramanujan 的 theta 级数满足 $phi(X) = sum_(m in bb(Z)) X^(m^2) = 1 + 2 sum_(m >= 1) X^(m^2)$，并记 $psi(X) = sum_(m >= 0) X^(m(m+1)/2)$。以下恒等式都在任意交换环上成立，因而不含特征假设。

#definition[剖分与 theta 括号][
设 $d >= 1$，$r in bb(Z)$，$f = sum_(k in bb(Z)) a_k X^k in R((X))$。$f$ 的 $(d,r)$-剖分是 $D_(d,r) f = sum_(k in bb(Z)) a_(d k + r) X^k$，而 $r mod d$ 分量是 $sum_k a_(d k + r) X^(d k + r)$。对可逆元 $u$、整数 $x$ 与正整数 $y$，定义双边 theta 括号
$ lr(chevron.l u X^x, X^y chevron.r)_infinity = sum_(k in bb(Z)) (-u)^k X^(k x + y k(k-1)/2) . $
]

#proof[指数 $k x + y k(k-1)/2$ 关于 $k$ 有下界，故对每个次数 $n$ 只有有限多个 $k$ 贡献，括号与剖分都在 $R((X))$ 中良定。]

#lemma[投影公式][
对 $d >= 1$ 与 $0 <= r < d$ 有 $D_(d,r)(f(X^d) g(X)) = f(X) D_(d,r) g(X)$，并且
$ f(X) = sum_(r=0)^(d-1) X^r (D_(d,r) f)(X^d) . $
]

#proof[两式均逐系数比较即得；第一个等式说明代入 $X mapsto X^d$ 与剖分可交换。]

#theorem[Jacobi 三重积恒等式][
双边 theta 级数 $Theta(z,q) = sum_(r in bb(Z)) z^r q^(r(r+1)/2)$ 在 $R[z, z^(-1)][[X]]$ 中满足
$ Theta(z,q) = (q;q)_infinity (-z q; q)_infinity (-z^(-1); q)_infinity . $
等价地，在完备赋范域上，当 $norm(q) < 1$ 且 $z != 0$ 时，
$ sum_(k in bb(Z)) (-z)^k q^(k(k-1)/2) = (z;q)_infinity (frac(q, z); q)_infinity (q;q)_infinity . $
]

#proof[取 $N >= 2n + 2$，则有限乘积 $product_(i=0)^(N-1) (1 - q^(i+1))(1 + z q^(i+1))(1 + z^(-1) q^i)$ 的 $q^n$ 次系数已与 $Theta(z,q)$ 的相同；用有限 Gauss 二项式定理展开该乘积，再令 $N$ 趋于无穷即得。]

#theorem[五重积与 Liu–Yang 恒等式][
五重积级数满足
$ Q(X^x, X^y) = lr(chevron.l -X^(3x+y), X^(3y) chevron.r)_infinity - X^x lr(chevron.l -X^(3x+2y), X^(3y) chevron.r)_infinity = sum_(k in bb(Z)) X^(y k(3k-1)/2 + 3 k x) (1 - X^(x + k y)) . $
又设 $p = m^2 + n^2$ 且 $m$ 与 $n$ 互素。若 $u,v$ 为可逆元，$A,B in bb(Z)$，$c >= 1$，并令 $S = 2A - c$、$T = 2B - c$，则乘积 $lr(chevron.l -u X^A, X^c chevron.r)_infinity lr(chevron.l -v X^B, X^c chevron.r)_infinity$ 等于一个按 $k = 0, dots, p-1$ 编号的有限和，其中每一项是 theta 括号与 $X$ 的幂的乘积。
]

#proof[第一式把两个 theta 括号的展开按指数整理即可。后一式的关键是格点双射 $(k, r, s) mapsto (k + m r + n s, n r - m s)$，它把 $bb(Z)^3$ 一一对应到 $bb(Z)^2$；代入三重积的展开并按模 $p$ 的剩余类归并，即得所述有限和。]

#theorem[Andrews–Gordon 恒等式][
设 $1 <= i <= r$，令 $C_(r,i)$ 为满足 $j equiv 0$、$j equiv i$ 或 $j equiv -i$ 模 $2r+1$ 的正整数 $j$ 之集。则无穷乘积 $product_(j in C_(r,i)) (1 - X^j)$ 等于 Andrews 的 $(r-1)$ 重级数在 $x = 1$ 处的特化；特别地，它是把 $n$ 分拆成互异部分且各部分属于 $C_(r,i)$ 的分拆数的生成函数。
]

#proof[对 Andrews 的双变量级数逐次使用 $q$-差分递推
$ H_(r,i)(x,q) - H_(r,i-1)(x,q) = (x q)^(i-1) (1 - x q) H_(r,r-i+1)(x q, q) , $
归纳得到乘积形式，再取 $x = 1$。]

#corollary[Borwein 三次 theta 恒等式][
记 $a(q) = sum_(m,n in bb(Z)) q^(m^2 + m n + n^2)$，$c_0(q) = sum_(m,n in bb(Z)) q^(m^2 + m n + n^2 + m + n)$。则
$ a(q) = a(q^3) + 2 q c_0(q^3) , quad c_0(q) E(q) = 3 E(q^3)^3 , quad E(q)^3 = a(q^3) E(q^3) - 3 q E(q^9)^3 , $
并且 $Theta(z,q)^3 = a(q) Theta(z^3,q^3) + c_0(q)(S_1(z,q) + S_2(z,q))$，其中 $S_1,S_2$ 是 $Theta^3$ 按 $z$ 的指数模 $3$ 分类所得的两个非零分量；清除分母后有 $a(q)^3 E(q)^3 E(q^3)^3 = E(q)^(12) + 27 q E(q^3)^(12)$。
]

#proof[把 $Theta(z,q)^3$ 按 $z$ 的指数模 $3$ 分组，再用三重积把各分量写成 $a$ 与 $c_0$ 的倍数；其余等式由同一分解比较系数得到。]

五重积级数还满足位移律 $Q(X^(x + t y), X^y) = X^(-(3 t x + y t(3t-1)/2)) Q(X^x, X^y)$ 与反射对称 $Q(X^(y-x), X^y) = -X^(2x-y) Q(X^x, X^y)$，并在 $y$ 整除 $x$ 时为零。由三重积取常数项可得 Jacobi 恒等式 $E(q)^3 = sum_(k >= 0) (-1)^k (2k+1) q^(k(k+1)/2)$，以及平方公式 $Theta(z,q)^2 = phi(q) Theta(z^2, q^2) + 2 psi(q^2) sum_r z^(2r+1) q^((r+1)^2)$。剖分引理给出 $phi(X) = phi(X^9) + 2 X xi(X^3)$，其中 $xi(q) = sum_(k in bb(Z)) q^(3k^2+2k)$；配合 Gauss 恒等式 $phi(-X)(X^2; X^2)_infinity = (X; X)_infinity^2$ 与倍角律 $phi(-X) phi(X) = phi(-X^2)^2$，可得无穷二进乘积 $phi(-X)^(-1) = product_(i >= 0) phi(X^(2^i))^(2^i)$。

Borwein 商多项式 $B_(n,k)(X) = product_(j=1)^(k-1) (X^j; X^k)_n$ 满足 $(X^k; X^k)_n B_(n,k)(X) = (X; X)_(k n)$，其常数项为 $1$，次数为 $frac(k(k-1), 2) n^2$，且当 $k$ 为奇数时是回文多项式。围绕它的符号分节有若干猜想；其中模 $7$ 的符号模式猜想在 $n = 2$ 处被反例推翻，因为 $[X^43] B_(2,7)(X) = 1$。

在域 $K$ 上设 $q != 0$ 且对一切 $n$ 有 $1 - q^(n+1) != 0$。由有限 $q$-Chu–Vandermonde 恒等式与一个三重和恒等式出发，沿 Bailey 树归纳可得 Warnaar 的有理 $A_2^((1))$ 型 Rogers–Ramanujan 多重和恒等式：对深度 $k$、残差 $epsilon.alt in {-1, 0, 1}$ 及满足 $c_0 + c_1 + c_2 = 3(k+1) + epsilon.alt$、$0 <= c_1, c_2 <= k+1$ 的秩 $3$ 柱形分拆轮廓，辅助的 $3 times 3$ 行列式和等于一个多重和，其被加项由相邻高斯 $q$-二项式系数之积、修正因子与 $q$-Pochhammer 倒数组成。迭代的双边 Bailey 引理给出同一变换的无穷长度极限。

形式恒等式可通过绝对收敛求值桥接到解析情形：在完备赋范域上当 $norm(q) < 1$ 时，形式 theta 括号与五重积级数分别收敛到 $(z;q)_infinity (frac(q,z); q)_infinity (q;q)_infinity$ 与解析五重积，而在复平面的去心单位圆盘上，由取值处处相等可推出形式 Laurent 级数相等。算术方面，对 $n >= 1$ 与 $r,s < n$ 有 $binom(a n + r, b n + s)_X equiv binom(a, b) binom(r, s)_X$ 模 $Phi_n(X)$，并有模 $Phi_n(X)^2$ 的二次加强以及 Liu 的中心 $q$-二项式同余；Dedekind eta 函数的模反演恒等式及其在 Stolz 角内的渐近则给出另一条解析线索。

== 形式幂级数与 q-级数恒等式

设 $R$ 为交换环。本节的恒等式都在形式幂级数环 $R[[X]]$ 中陈述，其拓扑取逐系数收敛拓扑。记 $(a; q)_m = product_(k=0)^(m-1) (1 - a q^k)$，并以 $(a; q)_infinity$ 表示相应的无穷乘积。对正整数 $s$，几何级数 $sum_(k >= 0) X^(s k)$ 是 $1 - X^s$ 的逆，其系数全为非负；两个系数非负的级数之积仍逐系数非负，当其中一个的常数项为正时，严格正性也得以保持。这些初等事实是下文一切正性与同余论证的共同基础。

#definition[限制分拆生成级数][设 $P$ 是正整数上的性质，$p_P (n)$ 为 $n$ 的分拆中每个部分 $m$ 都满足 $P(m)$ 的分拆个数。称 $F_P (X) = sum_(n >= 0) p_P (n) X^n$ 为 $P$-限制分拆的生成级数。]

欧拉乘积原理在这里的形式是：$F_P (X)$ 与无穷乘积 $product_(m >= 1, thin P(m)) (1 - X^m)$ 互为逆元，只需对有限截断逐系数比较即可。对互不相容的两个性质，带符号的互异分拆级数分解为乘积；若 $P$ 蕴含 $Q$，则在 $F_Q$ 中约去 $P$ 对应的因子，恰得其余部分的限制分拆级数。

#lemma[Frobenius 正性][若 $P$ 在两个互素的正整数 $x, y$ 上成立，则对一切满足 $x y < n + x + y$ 的 $n$ 有 $p_P (n) > 0$。]

#proof[由 Sylvester–Frobenius 硬币定理，$n$ 可写成 $a x + b y$，再结合 $F_P$ 的系数非负性即得。]

欧拉五边形级数 $E(X) = sum_(k in bb(Z)) (-1)^k X^(k (3k-1)/2) = (X; X)_infinity$ 是单位元，其逆即全体分拆的生成级数。以 Jacobi 三重积为桥梁，可得 Ramanujan 的 theta 级数的乘积表示，例如 $phi(X) = sum_(k in bb(Z)) X^(k^2) = (-X; X^2)_infinity^2 (X^2; X^2)_infinity$、$psi(X) = sum_(k >= 0) X^(k(k+1)/2) = (-X; X)_infinity (X^2; X^2)_infinity$，以及 Gauss 恒等式 $(X; X)_infinity psi(X) = (X^2; X^2)_infinity^2$。

#theorem[五重积恒等式][设 $R$ 为 Hausdorff 拓扑交换环，$z$ 为 $R$ 的可逆元，$q in R[[X]]$ 的常数项为零。则双边级数 $sum_(k in bb(Z)) (z^(3k) - z^(-3k-1)) q^(k(3k+1)/2)$ 等于五个无穷 $q$-Pochhammer 乘积之积。取 $q = X$ 并在 $z = 1$ 处作微分，得到 Euler 五次幂恒等式 $ (X; X)_infinity^5 = (X^2; X^2)_infinity^2 sum_(k in bb(Z)) (1 - 6k) X^(k(3k-1)/2) $。]

#proof[先把 $z$ 看成形式变量，在有限截断的 Laurent 多项式环中逐系数比较，再取极限；微分特例则比较 $z = 1 + epsilon$ 的一阶项。]

#theorem[Rogers–Ramanujan 恒等式][在任意 Hausdorff 拓扑交换环 $R$ 上有
$ sum_(n >= 0) frac(X^(n^2), (X; X)_n) = frac(1, (X; X^5)_infinity (X^4; X^5)_infinity) $
与
$ sum_(n >= 0) frac(X^(n(n+1)), (X; X)_n) = frac(1, (X^2; X^5)_infinity (X^3; X^5)_infinity) $。]

#proof[将欧拉乘积按模 5 的剩余类分解，再用两个模 5 的 Jacobi 三重积分子恒等式把出现的双边级数化为乘积。]

这两个恒等式有组合解释：若把既无重复部分又无相邻部分的分拆称为间隔二分拆，则减去奇阶梯 $(2k-1, 2k-3, dots, 1)$ 给出它与“部分数不超过 $k$ 的分拆”之间的双射，再经 Young 图共轭即得 MacMahon 的组合形式，从而第一恒等式表明 $n$ 的间隔二分拆数等于部分模 5 余 1 或 4 的分拆数。

现在固定部分集 ${1, 4, 5}$。记 $a(t)$ 为 $t$ 的这种分拆的个数，则 $a(t) = sum_(j=0)^(floor(t/5)) (floor((t - 5j)/4) + 1)$，并且存在周期为 20 的整数列 $delta$ 使 $40 a(t) = (t+5)^2 + delta(t mod 20)$；其生成级数是 $frac(1, (1-X)(1-X^4)(1-X^5))$。

#theorem[(1,4,5) 五边形尾商的正性][设 $g_k = k(3k+1)/2$，$T_k (X) = (-1)^k (E(X) - sum_(r=1-k)^k (-1)^r X^(r(3r-1)/2))$，并令 $B_k (X) = frac(T_k (X), (1-X)(1-X^4)(1-X^5))$。则对每个 $k >= 1$ 与每个 $n >= 0$，$B_k$ 的 $X^n$ 系数非负；且当 $0 <= t < 2k+1$ 时该系数等于 $a(t)$。]

#proof[尾部递推 $T_k + T_(k+1) = X^(g_k) - X^(g_k+2k+1)$ 给出开头一段系数；随后把 $40 a(t)$ 的精确拟多项式公式代入，并按剩余类逐一验证余项非负。]

#corollary[分拆同余][对一切 $n$ 有 $p(5n+4) equiv 0 mod 5$ 与 $p(7n+5) equiv 0 mod 7$；对三着色分拆函数 $p_(-3)$ 有 $p_(-3)(25n+22) equiv 0 mod 5$，以及 $p_(-3)(49n+7m+1) equiv 0 mod 7$，其中 $m in {2, 4, 5, 6}$。]

#proof[模 5 的情形由欧拉乘积的五剖分（经 Rogers–Ramanujan 连分式的五次展开）得到；其余情形在有限素域上对 $E(X)$ 的适当次幂作模素数剖分，再还原到整数系数。]

在解析一侧，$q in (0, 1)$ 时二次型矩阵正定的 Nahm 型级数 $sum_(n in bb(N)^k) q^(frac(1, 2) n^T A n + n^T B + C) / product_i (q^(J_i); q^(J_i))_(n_i)$ 绝对收敛且恒正，而正定性的假设不可去除。完备赋范域上还有 Bailey–Daum 求和、Ramanujan 的一般 theta 函数 $f(a, b)$ 及其乘法公式、Slater 的模 16 型恒等式，以及 Macdonald 的 $A_2^((1))$ theta 恒等式；形式幂级数一侧则有由四元数范数三元化得到的 $phi(X)^4$ 的四次分解恒等式。

== 整二次型的合成、普遍性与局部–整体原理

设 $f(x, y) = a x^2 + b x y + c y^2$ 为整二元二次型，判别式记为 $D(f)$。判别式相同的本原型 $f_1, f_2$ 称为 Dirichlet 协调的，若 $a_1, a_2$ 非零且互素；若进一步
$ op("gcd")(op("gcd")(a_1, a_2), (b_1 + b_2)/2) = 1 $，
则称为 Dirichlet 联合的，此时满足 Arndt 同余式的中间系数存在。

#definition[联合合成与歧义边界][
设 $f_1, f_2$ 为 Dirichlet 联合的一对整二元二次型。对满足 Arndt 同余式的整数 $N$，令
$ f_1 circle.small_N f_2 = lr(chevron.l a_1 a_2, N, (N^2 - D(f_1)) / (4 a_1 a_2) chevron.r) $。
在区间 $[0, abs(2 a_1 a_2))$ 中恰有一个这样的 $N$，记为 $N(f_1, f_2)$，并定义典范联合合成
$ f_1 circle.small f_2 := f_1 circle.small_(N(f_1, f_2)) f_2 $。
若整型 $f = lr(chevron.l a, b, c chevron.r)$ 满足 $b = 0$、$b = a$ 或 $a = c$，则称 $f$ 为歧义边界型；判别式 $-n$ 的歧义本原约化型，是本原约化且满足此条件的型。
]

其基础是符号取负的 Diophantus–Brahmagupta 恒等式
$ (x_1^2 + d y_1^2)(x_2^2 + d y_2^2) = (x_1 x_2 - d y_1 y_2)^2 + d (x_1 y_2 + x_2 y_1)^2 $。
对任意交换环 $R$ 及满足 Arndt 同余式的 $N$，有
$ f_1(x_1, y_1) f_2(x_2, y_2) = (f_1 circle.small_N f_2)(X_N, Y) $，
其中 $X_N, Y$ 是 $x_i, y_i$ 的整系数双线性型；典范合成与 $N$ 的选取无关，且是交换的。

#theorem[Gauss 亏格计数][
设 $-n$ 为负基本判别式，$n != 0$，$omega(n)$ 为 $n$ 的相异素因子个数。判别式 $-n$ 的歧义本原约化型共有 $2^(omega(n) - 1)$ 个；等价地，正定真类群的 $2$-挠子群与这些型一一对应，并通过型–理想对应与二次阶的 Picard 群的 $2$-挠子群同构。
]
#proof[
正定真类群与二次阶的理想类群乘法同构，Gauss 约化限制在 $2$-挠类上给出与歧义约化型的双射，而亏格的局部符号由 $n$ 的素因子决定，由此得到所述计数。
]

Hamilton 四元数环 $bb(H)_R$ 在交换环 $R$ 上由基 $1, i, j, k$ 生成，范数取为
$ N(q) = q_1^2 + q_2^2 + q_3^2 + q_4^2 $。
$q$ 是双边单位当且仅当 $N(q)$ 是 $R$ 中的单位。整数坐标的四元数构成 Lipschitz 子环，其单位恰为 $1, -1, i, -i, j, -j, k, -k$；环同态与环同构逐坐标延拓。

#theorem[Lipschitz 四元数的范数同余][
设 $q = q_1 + q_2 i + q_3 j + q_4 k in bb(H)_(bb(Z))$。则 $4 divides N(q)$ 当且仅当四个坐标模 $2$ 两两同余；$8 divides N(q)$ 当且仅当四个坐标全为偶数，且模 $4$ 余 $2$ 的坐标个数属于 $lr(\{0, 2, 4\})$；并且 $N(q) equiv sum_(i=1)^4 q_i quad (mod 2)$。
]
#proof[
平方数模 $2$ 与自身同余，故最后一个断言由逐坐标计算得到；后两个判别只需考察坐标的奇偶性与模 $4$ 的剩余类。模 $2$ 的齐次奇偶性对共轭与变号封闭。
]

设 $L$ 为 $bb(Q)$ 上的整对称格，$L^*$ 为其对偶。记 $L[1/p : p divides d]$ 为被仅以 $d$ 的素因子为素因子的正整数乘入 $L$ 的向量所成的模，Atkin–Lehner 部分对偶为
$ L^(\#, d) = L^* inter L[1/p : p divides d] $，
并满足合成律 $ (L^(\#, d_1))^(\#, d_2) = L^(\#, d_1 d_2) $。
正整数 $N$ 称为整 Gram 矩阵 $S$ 的水平倍数，若 $op("det") S$ 整除 $N$ 乘以 $S$ 的伴随矩阵的每个元素，且 $2 op("det") S$ 整除其对角元；此时 $N S^(-1)$ 由整矩阵 $lr((N op("adj")(S)) / (op("det") S))$ 表示，非退化整格的水平即其 Gram 矩阵的最小正水平倍数。二次 Kronecker 特征
$ d mapsto lr(( (-1)^k op("det") S "/" d )) $
与基的选取无关；当 $k$ 为偶数且 $op("det") S = s^2$ 时，它在与 $s$ 互素的正整数上恒等于 $1$。

三元型方面，判别式不超过 $15$ 的正定整三元二次型都表示 $1$；判别式恰为 $15$ 时共有三个 $op("GL")_3(bb(Z))$-等价类，伴随矩阵的模 $3$ 不变量可把 $x^2 + x y + 4 y^2 + z^2$ 与另外两类分开，与 $15$ 互素的正整数均可由它表示。

#theorem[混合平方和的普遍性][
每个自然数 $n$ 都可写成 $x^2 + y^2 + z^2 + 7 w^2$，也可写成 $x^2 + x + y^2 + z^2$。对每个 $k <= 7$，$n$ 是三个 $a^2 + a b + k b^2$ 型之值的和；$n$ 还是 $bb(Z)[i]$ 中两个范数之和，也是两个 Eisenstein 范数之和。
]
#proof[
把 $n$ 按模若干小整数分类，再用判别式不超过 $13$ 的三元型的 Hermite 极小定理及小判别式三元型的分类，把各类化为有限情形验证；二元范数和式则结合 Cayley–Dickson 乘法性处理。
]

#theorem[Hasse–Minkowski 原理与 Meyer 定理][
设 $K$ 为数域。$K$ 上维数至少为 $3$ 的二次型在 $K$ 上各向同性，当且仅当它在每个有限位与实位处局部各向同性；在 $bb(Q)$ 上此结论对任意维数成立。若 $K$ 上二次型的秩至少为 $5$，且在每个实位处各向同性，则它在 $K$ 上各向同性。特别地，$bb(Q)$ 上维数至少为 $5$ 且同时取到正值与负值的二次型是各向同性的。
]
#proof[
三元情形归结为四元数代数的分裂性：正则对角三元型 $lr(chevron.l w_0, w_1, w_2 chevron.r)$ 各向同性当且仅当四元数代数 $bb(H)[K, -w_1/w_0, -w_2/w_0]$ 分裂。一般的 Hasse–Minkowski 原理由此逐个局部位展开，再对维数作归纳；秩至少为 $5$ 的情形先在实位处取到不定性，再应用局部–整体原则。
]

其整版本为：自由 $bb(Z)$-模上秩至少为 $5$ 的对称双线性型，若其实扩张不定，则存在非零本原各向同性向量。秩的界是精确的：$lr(chevron.l 1, -2, 3, -6 chevron.r)$ 在 $bb(Q)_3$ 上各向异性，故在 $bb(Q)$ 上各向异性，而秩 $5$ 时确有本原各向同性向量；秩至少为 $2$ 的不定整型还能取到范数任意负的本原向量。

#corollary[Legendre 三元二次定理][
设整数 $a, b, c$ 的乘积 $a b c$ 无平方因子。则方程 $a X^2 + b Y^2 + c Z^2 = 0$ 有非平凡整数解，当且仅当这三个系数满足 Legendre 的符号条件与模平方条件；等价地，有理对角型 $lr(chevron.l a, b, c chevron.r)$ 在 $bb(Q)$ 上各向同性。
]
#proof[
清分母后，非平凡整数解与有理对角型的各向同性等价。无平方因子的乘积使三个系数两两互素且各自无平方因子，于是各局部位的条件化为符号条件与模平方条件，再由三元 Hasse–Minkowski 原理合并。
]

例如 $X^2 + Y^2 - 2 Z^2 = 0$ 有解 $(1, 1, 1)$，而 $X^2 + Y^2 - 6 Z^2 = 0$ 与 $X^2 + Y^2 + Z^2 = 0$ 无非平凡解。

== 二元二次型的表示数、素数表示与均方渐近

设 $f(x, y) = a x^2 + b x y + c y^2$ 为整系数二元二次型，判别式为 $D = b^2 - 4 a c$。当 $f$ 正定时，$f(x, y) = n$ 的整数解全部落在方框 $[-B, B]^2$ 内，其中 $B = abs(a)(1 + abs(b)) n$；记解的个数为 $r_f(n)$，于是 $r_f(0) = 1$。记 $w(D)$ 为判别式 $D$ 的虚二次阶的单位数：$D = -3$ 时为 $6$，$D = -4$ 时为 $4$，其余情形为 $2$。群 $"SL"_2(bb(Z))$ 通过变量替换作用于型上，$r_f(n)$ 在此作用下不变；$f$ 的稳定子群的阶在 $f$ 本原时等于 $w(D)$，一般情形等于 $f$ 的本原部分的判别式所对应的单位数，因而不超过 $6$。

#definition[模根与素数范数型][设 $D equiv 0, 1 quad (mod 4)$，令 $b_D$ 为 $D$ 模 $4$ 的余数，$a_D = (D - b_D) / 4$，$f_D(r) = r^2 + b_D r - a_D$。对素数 $p$，称 $Z_D(p) = lr(\{ r in {0, dots, p-1} | p divides f_D(r) \})$ 为模根集；对 $r in Z_D(p)$，型 $lr((p, 2r + b_D, f_D(r) / p))$ 的判别式为 $D$，并在 $p divides.not D$ 时是本原的。以 $Z_f^("eq")(p)$ 记 $Z_D(p)$ 中使该型与 $f$ 正常等价的 $r$ 所成的子集。]

#theorem[Cox 素数表示公式][对正定型 $f$ 与素数 $p$，有 $ r_f(p) = abs("Stab"(f)) dot \#Z_f^("eq")(p) $；若 $f$ 本原，则 $ r_f(p) = w(D) dot \#Z_f^("eq")(p) $。]

#proof[把 $f(x, y) = p$ 的解按 $x$ 模 $p$ 分类，每个模根给出一个与 $f$ 正常等价的素数范数型，而稳定子群在解集上自由作用，故每个等价类贡献相同的解数。]

模根集至多含两个元素，当 $p divides D$ 时至多含一个，由此得到对一切正定型与素数成立的普适界 $r_f(p) <= 12$；非本原的正定型除 $p$ 等于其内容的情形外不表示素数，此时有 $r_f(p) <= 6$。两个界都是精确的：$x^2 + x y + y^2$ 以 $12$ 种方式表示 $7$，而 $2 x^2 + 2 x y + 2 y^2$ 以 $6$ 种方式表示 $2$。对判别式 $-n$ 的本原约化型求和，还得到类数和恒等式 $sum_Q r_Q(p) = w(-n)(1 + lr((frac(-n, p))))$，其中 $p divides.not n$。

#theorem[除数和公式][对任意整数 $n >= 1$，有
$ r_(x^2 + y^2)(n) = 4 sum_(d divides n) lr((frac(-4, d))), quad r_(x^2 + x y + y^2)(n) = 6 sum_(d divides n) lr((frac(-3, d))). $
]

#proof[在高斯整数环与 Eisenstein 整数环中作欧几里得分解，$n$ 的素因子分解给出全部范数为 $n$ 的元素，再按单位数计数。]

两个极大四元数阶是这些表示公式的乘法性来源。Hurwitz 阶由 $1, i, j, rho$ 生成，其中 $rho = (1 + i + j + k) / 2$，约化范数为 $a^2 + b^2 + c^2 + d^2 + a d + b d + c d$；Eisenstein 阶由 $1, omega, i, omega i$ 生成，满足 $omega^2 = -1 - omega$，$i^2 = -1$，$i omega = (-1 - omega) i$，约化范数为 $a^2 - a b + b^2 + c^2 - c d + d^2$。两者的约化范数都取非负整数值且可乘，元素是双边单位当且仅当其范数为 $1$；二者都是右范数欧几里得的，因而有右最大公因数与左 Bézout 等式。

#theorem[范数壳的计数][在 Hurwitz 阶中，范数为 $1$ 的元素有 $24$ 个，范数为奇素数 $p$ 的元素有 $24(p + 1)$ 个，一般地范数为 $n$ 的元素有 $24 sum_(d divides n, d "为奇数") d$ 个。在 Eisenstein 阶中，单位有 $12$ 个，范数为 $2$ 的元素有 $36$ 个，当 $p != 3$ 为素数时范数为 $p$ 的元素有 $12(p + 1)$ 个。]

#proof[若素数 $p$ 整除 $v$ 的范数而不整除 $v$，则使 $p$ 整除 $v overline(pi)$ 的范数为 $p$ 的元素 $pi$ 恰构成范数为 $1$ 的元素左作用下的一个轨道，在 Hurwitz 阶中共 $24$ 个，在 Eisenstein 阶中共 $12$ 个；一般计数由乘法性与局部范数方程的解数得到。]

全局的平方和问题由局部到整体原理控制。设 $K$ 为数域，$S$ 为其有限素点的有限集。平方类群 $K^times / (K^times)^2$ 中在 $S$ 外赋值均为偶数的类构成 $bb(F)_2$-子空间，并同构于 $2$-Selmer 群 $K(S, 2)$；在 $bb(Q)$ 上取 $S = emptyset$ 时，该空间由 $[-1]$ 张成。对有限集 $S$ 与整体单位 $c$，Leep–Wadsworth 的素数逼近给出一族具有正 Dirichlet 密度的素数 $q$，使得存在整体单位 $b$，$b / c$ 在 $S$ 中各点以及各实位的完备化中均为平方，而 $b$ 在 $q$ 处不是平方；对预先给定的局部单位族也有同样的结论。

#theorem[Siegel 四平方定理][数域 $K$ 中的非零元 $a in K^times$ 是四个平方之和，当且仅当它在 $K$ 的每个实位处为正。特别地，$K$ 的毕达哥拉斯数不超过 $4$。]

#proof[由 Hilbert 符号形式的全局二次范数原理与 Hasse–Minkowski 定理推出，二进素点处的障碍由 $(-1, -1)_v$ 控制。]

数域的水平只取值于 ${1, 2, 4, infinity}$：它为无穷当且仅当 $K$ 有实位，不超过 $2$ 当且仅当 $K$ 无实位且没有奇次数二进素点，而奇次数二进素点 $v$ 恰好满足 $s(K_v) = 4$。奇特征的全局函数域的水平为 $1$ 或 $2$，其毕达哥拉斯数不超过 $3$。

表示数的平均行为由 Epstein zeta 函数及其高次矩刻画。对正定型 $f$ 有普适估计 $r_f(n) <= 24 abs(D) tau(n)^2$，故对每个 $k >= 1$，级数 $Z_(f, k)(s) = sum_(n >= 1) r_f(n)^k n^(-s)$ 在 $op("Re") s > 1$ 上绝对收敛；$k = 1$ 时它等于去掉原点的格点二重级数。若 $p^2 divides D$ 且 $D / p^2 equiv 0, 1 quad (mod 4)$，本原正定型可下降为判别式 $D / p^2$ 的本原正定型；椭圆内带同余条件的格点计数给出 $O(sqrt(x))$ 量级的估计。

#theorem[二元均方渐近][设 $Q$ 为 $2 times 2$ 的本原偶正定对称整数矩阵，$r_Q(n)$ 为半 Gram 型 $q_Q(x) = (x^T Q x) / 2$ 的表示数，$q = abs(det Q)$。则当 $x -> infinity$ 时
$ sum_(n <= x) r_Q(n)^2 = A_q x log x + O(x), $
其中 $A_q = 12 dot A(q) / q dot product_(p divides q) (1 + 1 / p)^(-1)$，$A$ 是由素数幂处的局部因子决定的正乘法函数。]

#proof[按皮卡德类分解表示数，利用表示数与理想范数的对应及皮卡德特征的正交性，把平方和化为 Rankin–Selberg 卷积；再用双曲法求和并对导子的素因子逐个下降，得到主项与 $O(x)$ 的余项。]

特别地，$A_4 = 4$、$A_3 = 6$ 分别给出 $x^2 + y^2$ 与 $x^2 + x y + y^2$ 的均方渐近。对非本原的 $4 I_2$，实际首项为 $2 x log x$，而 $A_(16) = 3 / 2$，说明本原性不可省略。

== 对角三元二次型与三平方定理

设 $a, b, c in bb(N)$。称自然数 $n$ 可由对角三元二次型 $a x^2 + b y^2 + c z^2$ 表示，如果存在整数 $x, y, z$ 使 $a x^2 + b y^2 + c z^2 = n$；把整数换成自然数得到的是同一个概念。每个对角三元型都表示 $0$，并且表示对平方乘法封闭：若 $n$ 被表示，则对任意 $d in bb(N)$，$d^2 n$ 也被表示。

#definition[例外集与三平方例外数][
对角三元型 $a x^2 + b y^2 + c z^2$ 的例外集 $E(a, b, c)$ 是指不被它表示的自然数全体。特别地，称 $n$ 为三平方例外数，如果存在 $k, l in bb(N)$ 使 $n = 4^k (8 l + 7)$。
]

三平方例外数在除以平方因子与乘以平方因子时保持不变：$n$ 不被 $4$ 整除时，$n$ 是三平方例外数当且仅当它模 $8$ 同余于 $7$；对任意 $d > 0$，$d^2 n$ 是三平方例外数当且仅当 $n$ 是。

#proposition[二元恒等式与 Jacobi 三元恒等式][
设 $R$ 为交换环。则
$ 4 (x^2 + 3 y^2) = (x + 3 y)^2 + 3 (x - y)^2, quad 9 (alpha^2 + 2 beta^2) = (alpha - 4 beta)^2 + 2 (2 alpha + beta)^2, $
$ 12 (x^2 + y^2 + z^2) = 4 (x + y + z)^2 + 2 (x + y - 2 z)^2 + 6 (x - y)^2. $
]

这些恒等式用来在不改变所表示的数的前提下调整表示的奇偶性与模 $3$ 的性质。例如，若 $x^2 + 3 y^2$ 模 $8$ 同余于 $4$，则可把它写成 $u^2 + 3 v^2$，其中 $u, v$ 为奇数；若 $x, y$ 为奇数且 $3$ 不整除 $x$，则可取 $u, v$ 均与 $6$ 互素；关于 $s^2 + 2 t^2$ 有相应的变体。又若 $x, y, z$ 皆为奇数，则存在奇数 $u, v, w$ 使 $u^2 + 2 v^2 + 6 w^2 = 3 (x^2 + y^2 + z^2)$。

下面先给出正定整矩阵的 Hermite 约化。称三阶对称整数矩阵 $A$ 正定，如果对一切非零 $v in bb(Z)^3$ 有 $v^top A v > 0$。基本工具是 Hermite 的二元最小值不等式：若对一切非零整数对 $(x, y)$ 有 $alpha x^2 + 2 beta x y + gamma y^2 > 0$，则存在非零整数对 $(x_0, y_0)$ 使
$ 3 (alpha x_0^2 + 2 beta x_0 y_0 + gamma y_0^2)^2 <= 4 (alpha gamma - beta^2), $
其证明是对一个变量作欧几里得带余除法。

#lemma[Hermite 三元 Gram 分解][
设 $A$ 为三阶对称正定整数矩阵。若 $op("det") A = 1$，则存在 $R in "SL"_3(bb(Z))$ 使 $R^top R = A$。若 $op("det") A = 3$，则 $A$ 表示 $1$；此时若存在不逐分量被 $2$ 整除的 $u in bb(Z)^3$ 使 $4$ 整除 $u^top A u$，则存在 $R in "SL"_3(bb(Z))$ 使 $A = R^top op("diag")(1, 1, 3) R$。
]
#proof[
把本原向量扩充为 $"SL"_3(bb(Z))$ 中矩阵的第一列，再用第一行单位上三角剪切消去第一行的其余元素，然后对余下的二阶子式应用二元最小值不等式，反复进行即得所需分解。
]

#theorem[Holzer 定理][
设整数 $b, c > 0$。若 $a X^2 + b Y^2 + c Z^2 = 0$ 有非平凡整数解，则它有满足
$ X_0^2 <= b c, quad Y_0^2 <= abs(a) c, quad Z_0^2 <= abs(a) b $
的非平凡整数解 $(X_0, Y_0, Z_0)$。特别地，此时该方程有非平凡整数解，当且仅当它在上述有限盒内有非平凡整数解。
]
#proof[
取一个非平凡解，在射影直线上作割线构造；割线恒等式与相应的整除关系给出另一个解，其坐标严格变小，反复迭代即落入所述盒内。
]

由此得到有限步判定过程：对任意整数 $a, b, c$，先处理某个系数为零的平凡情形，再用符号变换把 $b, c$ 化为正，最后只需在有限盒中逐一检验。因此对角型 $lr(chevron.l a, b, c chevron.r)$ 在整数上是否各向同性是可以判定的。

#theorem[Gauss–Legendre 三平方定理][
自然数 $n$ 可表示为三个平方之和，当且仅当 $n$ 不是三平方例外数。等价地，整数 $m$ 可写成 $x^2 + y^2 + z^2$（$x, y, z in bb(Z)$），当且仅当 $m >= 0$ 且 $m$ 不形如 $4^k (8 l + 7)$。
]
#proof[
奇数的平方模 $8$ 同余于 $1$，故模 $8$ 同余于 $7$ 的数不可表示；若 $4$ 整除 $n$ 且 $n$ 是三个平方之和，则三个平方数皆为偶数，故 $n/4$ 也是三个平方之和，这就给出 $4$ 进下降。反方向先把 Hermite 分解用于带边矩阵 $mat(delim: "(", a, c, 0; c, b, 1; 0, 1, m)$，其行列式为 $m (a b - c^2) - a$；当 $a > 0$、$a b - c^2 > 0$ 且该行列式为 $1$ 时，矩阵正定，从而 $m$ 是三个整数平方之和。对模 $4$ 同余于 $1$ 的 $m$，用算术级数中的素数与 Jacobi 互反律选取所需参数；其余剩余类由 $4$ 进下降与模 $8$ 的分类归结到这种情形。
]

#theorem[Dickson 的例外集][
$ E(x^2 + y^2 + z^2) = lr(\{ 4^k (8 l + 7) | k, l in bb(N) \}), quad E(x^2 + y^2 + 2 z^2) = lr(\{ 4^k (16 l + 14) | k, l in bb(N) \}). $
]

第一个等式就是 Gauss–Legendre 定理。第二个等式来自归约：$m$ 由 $x^2 + y^2 + 2 z^2$ 表示，当且仅当 $2 m$ 是三个平方之和；而 $n$ 由 $x^2 + 2 y^2 + 3 z^2$ 表示，当且仅当 $3 n$ 由 $x^2 + y^2 + 2 z^2$ 表示，相应的例外集由此立即读出。证明中还要用到 Jacobi 恒等式的奇偶细化：例如对每个 $n$ 存在奇数 $u, v, w$ 使 $u^2 + 2 v^2 + 6 w^2 = 24 n + 9$，又存在 $w$ 为奇数的 $u, v, w$ 使 $u^2 + v^2 + 3 w^2 = 24 n + 8$；并且 $4 m$ 由 $x^2 + y^2 + 3 z^2$ 表示当且仅当 $m$ 由它表示，此时还可取 $w$ 为奇数。

最后把这些特殊型放回一般整三元二次型的框架。设
$ f(x, y, z) = a x^2 + b y^2 + c z^2 + r y z + s x z + t x y, $
其 Gram 矩阵 $M_f$ 是满足 $2 f(v) = v^top M_f v$ 的对称整数矩阵。$f$ 的判别式为 $d_f = 4 a b c + r s t - a r^2 - b s^2 - c t^2$，除数 $m_f$ 是 $M_f$ 的对角余子式与两倍非对角余子式的最大公因数，级为 $N_f = abs(4 d_f) / m_f$；六个系数的最大公因数为 $1$ 时称 $f$ 本原。正定性由 Sylvester 判别法刻画；正定型的表示数有限，自同构群也有限。两个型等价，是指其 Gram 矩阵由一个幺模整数矩阵合同；同属一个属，是指它们在实数上等价并且在每个素数的 $p$ 进整数环上等价，局部各向同性是等价与属的不变量。给定级、判别式以及在各素数处的各向异性状况，本原正定三元型的等价类只有有限多个。作为例子，三平方型的判别式为 $4$、除数为 $4$、级为 $4$，它在 $2$ 处各向异性而在奇素数处各向同性，并有 $48$ 个自同构。

== 二次序的导子、奇异素理想与类数公式

设 $K$ 为二次数域，$cal(O)_K$ 为其整数环。对正整数 $f$，记 $cal(O)_f = bb(Z) + f cal(O)_K$，这是 $K$ 中指数为 $f$ 的序。二次序的算术由其判别式刻画，而判别式本身又分解为基本部分与导子。

#definition[二次判别式的基本—导子分解][整数 $D$ 称为二次判别式，如果它模 $4$ 余 $0$ 或 $1$。每个非零二次判别式唯一地写成 $D = f^2 D_0$，其中 $D_0$ 为基本判别式而 $f >= 1$；$D_0$ 与 $f$ 分别称为 $D$ 的基本部分与导子。]

若 $D$ 非平方且 $K = bb(Q)(sqrt(D))$，则 $D_0$ 正是域判别式，而 $bb(Z)[(D + sqrt(D)) / 2]$ 与 $cal(O)_f$ 重合，它在 $cal(O)_K$ 中的指数以及它相对于 $cal(O)_K$ 的导子都等于 $f$。此外，$D$ 为平方当且仅当 $D_0 = 1$，而 $f = 1$ 当且仅当 $D$ 本身是基本判别式。

#theorem[二次序的包含格][设 $K$ 为二次数域。把 $f$ 对应到 $cal(O)_f$，得到正整数的整除偏序与按包含排序的序集之间的逆序同构；特别地，二次序按包含构成分配格，其中 $cal(O)_f inter cal(O)_g = cal(O)_(op("lcm")(f, g))$，$cal(O)_f + cal(O)_g = cal(O)_(op("gcd")(f, g))$。每个序只有有限多个上序，其个数为 $tau(f)$，这里 $f$ 是该序在 $cal(O)_K$ 中的指数。]

#proof[取 $cal(O)_f$ 的 $bb(Z)$—基 $lr(\{1, f omega\})$，其中 $1, omega$ 为 $cal(O)_K$ 的整基，则 $cal(O)_f subset.eq cal(O)_g$ 当且仅当 $g divides f$；交与和的计算归结为系数的逐项比较，上序则与 $f$ 的正因数一一对应。]

序与极大序的差别集中在导子处。

#definition[导子收缩与正则素理想][设 $cal(O)$ 为数域中的序。其导子收缩理想为 $frak(f)(cal(O)) inter cal(O) = lr(\{ x in cal(O) | forall y in cal(O)_K, x y in cal(O) \})$。非零素理想 $P$ 称为正则的，如果 $P + frak(f)(cal(O)) inter cal(O) = cal(O)$；否则称为奇异的。]

每个序都是诺特环，其非零素理想皆为极大理想，故维数至多为一；与导子收缩互素的非零理想可逆，导子收缩为整个环当且仅当 $cal(O) = cal(O)_K$。在二次情形，序是戴德金环当且仅当其判别式是基本判别式。

#theorem[奇异素理想的结构][设 $K$ 为二次数域，$p divides f$ 为素数。理想 $frak(p)_(f, p) = p cal(O)_f + f cal(O)_K$ 是 $cal(O)_f$ 中位于 $p$ 之上的唯一素理想，且商环 $cal(O)_f / frak(p)_(f, p)$ 同构于 $bb(F)_p$。进一步有 $frak(p)_(f, p)^2 = p frak(p)_(f, p)$，其乘子环为 $cal(O)_(f / p)$，因而 $frak(p)_(f, p)$ 不可逆。一般地，$cal(O)_f$ 的非零素理想可逆当且仅当它是正则的，即生成它的有理素数不整除 $f$。]

#proof[把元素写成 $p a + f y$ 的形式并模 $p$ 约化，即得剩余域的同构；任何含有 $p$ 的素理想必含 $f cal(O)_K$，由此得到唯一性。乘子环的计算可直接验证，而 $frak(p)_(f, p)^2 = p frak(p)_(f, p)$ 表明它不是可逆理想。]

沿包含 $cal(O) subset.eq cal(O)'$ 扩张理想，给出满的同态 $"Pic"(cal(O)) arrow.r.twohead "Pic"(cal(O)')$，故后者的阶整除前者的阶；单位群则随包含单调变化，其相对指数有限。实二次序中，窄皮卡群到宽皮卡群的自然同态的核至多为二阶：若序含有范数为 $-1$ 的单位，则核平凡，否则核为二阶群；虚二次情形该同态恒为同构。

#proposition[带符号的佩尔方程与单位群][设 $D$ 为二次判别式。方程 $u^2 - D v^2 = plus.minus 4$ 的整数解在 Brahmagupta 合成 $lr((u_1, v_1)) * lr((u_2, v_2)) = lr((u_1 u_2 + D v_1 v_2, u_1 v_2 + u_2 v_1))$ 下构成交换群，并与判别式为 $D$ 的二次序的单位群同构，其中 $lr((u, v))$ 对应于 $(u + v delta_D) / 2$，而 $delta_D^2 = D$。特别地，范数为 $-1$ 的单位对应于 $u^2 - D v^2 = -4$ 的解。]

#proof[由 $4 N(z) = op("Tr")(z)^2 - D v^2$ 可知范数为 $plus.minus 1$ 的元素恰为上述解，而 Brahmagupta 合成正是乘法在坐标 $lr((u, v))$ 下的表达式；奇偶同余 $2 divides u - D v$ 保证合成后的两个坐标仍为偶数。]

与实二次情形平行，范数一模椭圆曲线 $x^2 + D y^2 = 1$ 的有理点与归一化的正整数解 $a^2 + D b^2 = c^2$ 一一对应，其分母为 $c$；当 $D = 1$ 时即得到勾股三元组。若类群的每个元素阶均不超过二，则分裂的奇素数 $p$ 有唯一的典范解，并给出范数一模元 $(a + b sqrt(-D)) / p$。

#theorem[二次序的类数公式][设 $K$ 为虚二次域，$D_K$ 为其判别式，$w_K$ 为单位群的阶，$h_K$ 为类数，$chi_(D_K)$ 为克罗内克特征，则 $2 abs(D_K) h_K = - w_K sum_(j=1)^(abs(D_K)-1) j chi_(D_K)(j)$，特别地 $h_K <= w_K sqrt(abs(D_K)) (2 + log abs(D_K)) / (2 pi)$。若 $d = f^2 D_0$ 为正的非平方判别式，$epsilon_d > 1$ 为其基本正范数佩尔单位，则窄类数满足 $h^+(d) log epsilon_d = sqrt(d) L(1, chi_d) = sqrt(d) L(1, chi_(D_0)) product_(p divides f) lr((1 - chi_(D_0)(p) / p))$。]

#proof[虚二次情形把 $L(1, chi_(D_K))$ 的有限和求值与解析类数公式相比较；实二次情形把序的窄类数与基本单位的对数同域的 $L$ 值相乘，再用导子处的欧拉因子分离出 $L(1, chi_d)$。]

对正的非平方二次判别式 $Delta$，Hua 的双重特征和估计给出 $abs(L(1, chi_Delta)) < log Delta / 2 + 1$，从而 $log epsilon_Delta < sqrt(Delta) (log Delta / 2 + 1)$。若 $lr((x, y))$ 是 $x^2 - d y^2 = 1$ 的基本解，则相应地有 $x < lr((4 upright("e")^2 d))^(sqrt(d))$。

== 分歧与惯性、根式线性无关、缺数字素数与黎曼假设

设 $D arrow.r R$ 是交换环的同态，$frak(p)$ 是 $D$ 的理想，$frak(P)$ 是 $R$ 中位于 $frak(p)$ 之上的素理想。记 $cal(P)(frak(p), R)$ 为 $R$ 中位于 $frak(p)$ 之上的素理想全体。

#definition[分歧指数与惯性次数][
  对 $frak(P) in cal(P)(frak(p), R)$，分歧指数 $e(frak(P)/frak(p))$ 是 $frak(p) R$ 在 $frak(P)$ 处的局部幂指数，惯性次数 $f(frak(P)/frak(p))$ 是剩余域扩张 $kappa(frak(P))/kappa(frak(p))$ 的次数。
]

#theorem[素理想分解与分歧–惯性恒等式][
  设 $D$ 为分式域是 $K$ 的 Dedekind 整环，$F/K$ 为有限可分扩张，$R$ 为 $D$ 在 $F$ 中的整闭包。则对每个素理想 $frak(p) subset D$，集合 $cal(P)(frak(p), R)$ 有限，且
  $ frak(p) R = product_(frak(P) in cal(P)(frak(p), R)) frak(P)^(e(frak(P)/frak(p))), quad sum_(frak(P) in cal(P)(frak(p), R)) e(frak(P)/frak(p)) f(frak(P)/frak(p)) = lr([F : K]) $。
  若 $F/K$ 是 Galois 扩张，则 $e$ 与 $f$ 对所有 $frak(P)$ 取相同的值。
]

#proof[
  $R$ 仍是 Dedekind 整环，故非零素理想唯一分解为素理想之积；在商 $R/frak(p) R$ 中按局部幂计数并比较两个方向的次数即得恒等式。Galois 情形下，分解群把同一素理想之上的各个素理想互相变换，故分歧指数与惯性次数相同。
]

在环塔 $A arrow.r B arrow.r C$ 中，$C$ 中位于 $frak(p) subset A$ 之上的素理想按 $B$ 中的相应素理想分成纤维。当 $C$ 相对 $B$ 平坦且拟有限时，沿纤维求和可析出公因子 $e(frak(q)/A) f(frak(q)/A)$，于是次数恒等式可逐层相加。

实数域中，根式的 $bb(Q)$-线性无关性由 Besicovitch 定理刻画。

#theorem[Besicovitch 根式线性无关定理][
  设 $m >= 1$，$S$ 为有限素数集。则 $m^(abs(S))$ 个实数 $ product_(p in S) p^(e_p/m) quad (0 <= e_p < m) $ 在 $bb(Q)$ 上线性无关；等价地，在这些数上取零且各变量次数都小于 $m$ 的多元多项式必为零多项式。
]

#proof[
  在分圆域上逐次添加素数的 $m$ 次根，得到一个纯 Kummer 扩张塔，其中素数根之间不存在非平凡的 $m$ 次幂关系；于是 Galois 群给出全部共轭，线性关系只能由零系数组成。
]

更一般地，设 $(v_i)$ 是以素数为支撑的整指数向量族。若每个非零分量都不被 $m$ 整除，且任意两个向量之差在某素数处不被 $m$ 整除，则 $product_p p^(v_i(p)/m)$ 在 $bb(Q)$ 上线性无关。取 $m = 2$ 即得：无平方因子自然数族的平方根线性无关当且仅当该族单射；对一般自然数族，等价于各项为正且其无平方因子核两两不同。因此 $sqrt(1), dots, sqrt(N)$ 的 $bb(Q)$-线性张成空间的维数等于 $1, dots, N$ 中无平方因子整数的个数。

若 $sqrt(r) in.not F$，则 $F(sqrt(r))$ 的元素唯一地写成 $a + b sqrt(r)$。对有限素数集 $S$，子集乘积的平方根给出 $bb(Q)(sqrt(p) : p in S)$ 的一组基，基的个数为 $2^(abs(S))$。当 $d_1$ 不是平方时，$sqrt(d_2) in bb(Q)(sqrt(d_1))$ 当且仅当 $d_2$ 是平方或 $d_1 d_2$ 是平方，故 $bb(Q)(sqrt(2)) inter bb(Q)(sqrt(3)) = bb(Q)$。

这些二次域给出实二次单位：第 $m$ 个金属比 $alpha_m = (m + sqrt(m^2 + 4))/2$ 满足 $alpha_m^2 = m alpha_m + 1$，其共轭为 $(m - sqrt(m^2 + 4))/2$；$m = 1$ 是黄金比，$m = 2$ 是白银比 $1 + sqrt(2)$。超黄金比 $psi$ 是 $x^3 - x^2 - 1$ 的唯一实根，它是无理代数整数，另外两个共轭根的模为 $psi^(-1/2)$；对满足 $u_(n+3) = u_(n+2) + u_n$ 的任意实序列，存在常数 $c$ 使 $u_n / psi^n -> c$，误差为 $O(psi^(-n/2))$。

转向十进制展开。设 $b >= 2$；称自然数 $n$ 在 $b$ 进制下缺数字 $d$，如果 $d$ 不出现在 $n$ 的标准 $b$ 进制展开中。小于 $b^k$ 的整数中缺 $d$ 的恰有 $(b-1)^k$ 个（$1 <= d < b$），于是不超过 $N$ 的整数中缺 $d$ 的个数至多为 $(b-1) N^(op("log")(b-1)/op("log") b)$；十进制下指数 $1 - op("log") 9/op("log") 10$ 介于 $0.045$ 与 $0.046$ 之间。

#theorem[缺数字素数][
  对每个十进制数字 $d < 10$，存在无穷多个素数 $p$，其十进制展开中不含 $d$；对 $d >= 10$ 结论同样成立。
]

单个数字与多个数字的情形截然不同：二进制中缺 $1$ 的数只有 $0$，缺 $0$ 的数恰为 $2^k - 1$；三进制中缺 $1$ 的数都是偶数，其中只有有限多个素数；十进制中同时缺 $1, 3, 7, 9$ 的素数只有 $2$ 与 $5$。

最后是黎曼假设的各种变体。设 $chi$ 为模 $N >= 1$ 的复 Dirichlet 特征；称 $chi$ 满足黎曼假设，如果 $L(s, chi)$ 在临界带 $0 < "Re"(s) < 1$ 中的每个零点都满足 $"Re"(s) = 1/2$，对所有模数与所有特征都成立的断言称为广义黎曼假设。无条件地，函数方程把 $L(1 - s, chi)$ 的零点与 $L(s, chi^(-1))$ 的零点对应起来，故零点关于临界线对称；$L(s, chi)$ 在 $"Re"(s) > 0$ 上与其本原特征的 $L$-函数有相同的零点。准黎曼假设把临界带中零点的实部放宽为不超过给定的 $beta$：由 Hardy 定理，它对每个 $beta < 1/2$ 都不成立，而 $beta >= 1$ 时无条件成立。临界线零点纵坐标的线性无关猜想断言这些纵坐标在 $bb(Q)$ 上线性无关，其非齐次形式蕴含齐次形式。

黎曼假设推出 Lindelöf 假设：对每个 $epsilon > 0$ 与每个 $sigma >= 1/2$ 有 $zeta(sigma + i t) = O(t^epsilon)$。它还给出 Chebyshev 函数与素数计数函数的误差界
$ abs(psi(x) - x) <= C sqrt(x) (op("log") x)^2, quad abs(pi(floor(x)) - "Li"(x)) <= C sqrt(x) op("log") x quad (x >= 2) $，
以及零点密度界 $N(sigma, T) <= C T^(2(1-sigma)) op("log") T$；证明的要点是在 $"Re"(s) > 1/2$ 上取 $zeta$ 的全纯对数并用三圆定理插值，再把显式公式移过临界线估计零点贡献。

广义黎曼假设等价于所有 Dirichlet $L$-函数在 $"Re"(s) > 1/2$ 上除 $s = 1$ 外无零点，它蕴含经典黎曼假设、准黎曼假设与 Dirichlet 零点密度假设；无条件的一侧有指数为 $12/5$ 的零点密度估计。对任意数域 $K$，完备 Dedekind zeta 函数 $xi_K$ 是整函数，满足 $xi_K(1 - s) = xi_K(s)$，零点全部落在 $0 < "Re"(s) < 1$ 内，增长阶至多为 $1$；$K = bb(Q)$ 时它就是经典的 $xi$-函数。

== 黎曼 zeta 函数导数的离散矩

设 $zeta$ 为黎曼 zeta 函数，$Lambda$ 为 von Mangoldt 函数。记 $rho = beta + i gamma$ 为 $zeta$ 的非平凡零点，重数为 $m_rho$，求和均按重数计。本节讨论导数 $zeta'$ 在零点处取值的离散矩，其分析由三部分组成：显式公式、逐点界与随机模型。

#definition[归一化离散导数矩][
  对 $k > 0$ 与 $T >= 2$，令
  $ M_k(T) = frac(1, T) sum_(0 < gamma <= T) m_rho abs(zeta'(rho))^(2k) $。
]

首先估计显式公式中的算术误差。Selberg 筛给出短区间上的弱 Brun–Titchmarsh 界：存在绝对常数 $C$，使对任意 $a$ 与 $L >= 2$，区间 $(a, a + L]$ 内的素数个数不超过 $C L / log L$。与高次素数幂的间距估计合起来即得下述调和和界。

#lemma[二进素数幂调和和界][
  存在绝对常数 $C > 0$，使得对一切 $x >= 2$，
  $ sum_(x/2 < n < 2 x, abs(x - n) > 1) frac(Lambda(n), abs(x - n)) <= C log(2 x) log log(3 x) $。
]
#proof[素数部分在 $abs(x - n)$ 的二进区间上用弱 Brun–Titchmarsh 界求和；高次素数幂的贡献由其间距的初等估计给出。]

与它配套的是平方 Perron 核的有限高度公式：对 $v, c, A, B > 0$，截断积分 $frac(1, 2 pi) integral_(-A)^B v^(c + i u) / (c + i u)^2 dif u$ 以显式误差逼近 $max(0, log v)$。同一批估计还给出洛伦兹型零点和 $sum_(0 < gamma <= H) m_rho / (1 + (gamma_0 - gamma)^2) lt.eq.slant log(gamma_0 + 2)$，以及黎曼假设下 $norm((zeta' / zeta)(3/4 + i t)) lt.eq.slant log(abs(t) + 2)$。

将 $(zeta' / zeta)(s) x^s$ 沿矩形路径积分并计算留数，三条边的贡献分别处理：右边线由 Dirichlet 级数展开给出主项，上水平线用 $zeta' / zeta$ 的局部部分分式展开，左边线用函数方程与 Stirling 公式的 Cauchy 估计。

#theorem[Gonek–Landau 一致显式公式][
  设 $x > 1$，$T >= 2$，并设 $d > 0$ 满足对每个素数幂 $p^r != x$ 都有 $d <= abs(x - p^r)$。则存在绝对常数 $C$ 使得
  $ abs( sum_(0 < gamma <= T) m_rho x^rho + frac(T, 2 pi) Lambda(x) ) <= C ( x log(2 x T) log log(3 x) + log(2 T) min(T, frac(1, log x)) + log x min(T, frac(x, d)) ) $。
]
#proof[把矩形路径从右竖线移到左竖线，零点留数给出左端求和，极点 $s = 1$ 与 $x$ 处的素数幂给出主项；三条边上的积分分别用前述估计与调和和界控制。]

显式公式的进一步精细化需要 Gamma 函数的竖带估计、复 Cahen–Mellin 公式与 van der Corput 的一阶导数界。相应积分的相位为 $Phi_r(t) = t log(t / (2 pi e r)) - pi / 4$，其导数为 $log(t / (2 pi r))$，在 $(0, infinity)$ 上严格递增，故 $t_0 = 2 pi r$ 是唯一驻点。这些估计给出 Milinovich–Ng 的稳相积分界与非对角零点矩的渐近。

#theorem[黎曼假设下的逐点界][
  假设黎曼假设成立。存在绝对常数 $C_1, C_2 > 0$，使得对 $T >= 10$、$e^2 <= x <= T^2$ 以及满足 $T < gamma <= 2T$ 的零点 $rho = 1/2 + i gamma$，导数 $abs(zeta'(rho))$ 不超过 $C_1 log T abs(zeta(sigma_0 + i gamma))$ 与一个只依赖于 $C_2$ 和 $log T$ 的指数型因子之积，其中 $sigma_0 = 1/2 + 1 / log x$。去掉高次素数幂与超过 $log T$ 的素数平方后，同一界可写成 $abs(zeta'(rho))^2$ 关于长度不超过 $x$ 的光滑化 Dirichlet 多项式的二进界。
]
#proof[在 $beta = 1/2$ 与 $beta = sigma_0$ 之间对 $log abs(zeta)$ 用平均值定理，并把平方 Perron 核的积分换成 Dirichlet 级数；素数平方的尾部用三重指数的矩形路径平移控制。]

随机部分在可数 Steinhaus 环面 $bb(T)^(bb(N))$ 上进行。依赖于两两不交的有限坐标集的连续函数相互独立，故有限素数和的指数矩可精确分解；特别地，若 $0 <= a_p$，则 $bb(E) exp(u sum_p a_p "Re" chi_p) <= exp(frac(u^2, 4) sum_p a_p^2)$，从而其 $2s$ 次矩满足次高斯界。Kirila 的二进块和可同时写成时间域的二元 Dirichlet 多项式与 Steinhaus 随机变量，二元均值定理于是给出各块乘积的矩界。

#theorem[Kirila 的离散矩上界][
  假设黎曼假设成立。对每个实数 $k > 0$，存在常数 $C > 0$，使得对充分大的 $T$，
  $ M_k(T) <= C (log T)^(k (k + 2)) $。
]
#proof[在二进区间上用逐点界控制典型零点；对大值零点用 Kirila 的初始块大值计数，再结合弱多项式矩界与 Cauchy–Schwarz 说明异常零点集合的贡献可忽略。]

#corollary[Gonek 的一阶离散导数矩][
  假设黎曼假设成立。存在 $C > 0$ 与 $T_0 >= 2$，使得对 $T >= T_0$，
  $ abs( sum_(0 < gamma <= T) m_rho zeta'(rho) - frac(T, 4 pi) (log T)^2 ) <= C T log T $。
]
#proof[把显式公式与稳相积分代入非对角零点矩的渐近，误差由调和和界控制。]

== Schlesinger–Zudilin 多重 $q$-zeta 值、Selberg 类与 Romanoff 型素数平方和集

设 $cal(U) = lr(\{ u_j | j in bb(N) \})$ 为可数字母表，$cal(U)^*$ 为其上的词自由幺半群，$bb(Q) lr(chevron.l cal(U) chevron.r)$ 为以词的拼接为乘法的非交换多项式代数。词 $w$ 的长度记为 $abs(w)$，深度为其中下标非零的字母个数。Schlesinger–Zudilin 混洗乘积由首字母递归

$ (u_(j_1) f) * (u_(j_2) g) = u_(j_1) (f * u_(j_2) g) + u_(j_2) (u_(j_1) f * g) + u_(j_1 + j_2) (f * g) $

确定，并双线性地延拓到整个代数上，使之成为交换代数。不以 $u_0$ 开头的词称为容许词；每个容许词唯一地写成块形式 $u_(k_1) u_0^(z_1) ... u_(k_r) u_0^(z_r)$，其中 $k_i > 0$ 而 $z_i >= 0$。在块列上把次序颠倒，并把每块 $(k, z)$ 换成 $(z + 1, k - 1)$，即得容许词代数上的一个对合 $tau$。

#definition[Schlesinger–Zudilin 形式 $q$-级数][ 对块词 $W = u_(k_1) u_0^(z_1) ... u_(k_r) u_0^(z_r)$，令
$ zeta_q^"SZ"(W) = sum_(m_0 > m_1 > ... > m_(r-1) > 0) product_(j=0)^(r-1) binom(m_j - m_(j+1) - 1, z_j) lr(( frac(q^(m_j), 1 - q^(m_j)) ))^(k_j) , $
其中约定 $m_r = 0$；它是形式幂级数环中的元素，并可等价地写成按严格递降链的平坦求和。 ]

#theorem[Hoffman–Ihara 同态与 Zhao 对偶][ 映射 $W mapsto zeta_q^"SZ"(W)$ 线性延拓为从容许词代数到形式幂级数环的交换 $bb(Q)$-代数同态；并且对每个元素 $x$ 有 $zeta_q^"SZ"(tau(x)) = zeta_q^"SZ"(x)$。 ]

#proof[ 混洗乘积的递归与级数的顶指标递归 $Z_M (u_a v) = sum_(ell=1)^M lr(( q^ell / (1 - q^ell) ))^a Z_(ell-1)(v)$ 逐项一致，故截断和是同态，令界趋于无穷即得前半部分。对偶不变性来自 $q^N$ 的系数的有限分块公式在块变换下不变。 ]

由混洗关系与对偶关系生成的理想 $I_(ast, tau)$ 落在上述同态的核中，$u_2 - u_1 u_0$ 便是一个非零的核元素。Bachmann 猜想该理想恰为同态的核，并猜想纯正下标词的值张成同态的像。

#definition[Selberg 类][ 设 $F(s) = sum_(n >= 1) a(n) n^(-s)$ 在 $op("Re")(s) > 1$ 上绝对收敛。称 $F$ 属于 Selberg 类 $cal(S)$，若存在非负整数 $m_F$、正数 $Q_F$、参数 $lambda_j > 0$ 与 $op("Re")(mu_j) >= 0$，以及模为 $1$ 的 $omega$，使
$ Phi_F(s) = s^(m_F) (s - 1)^(m_F) Q_F^s product_(j=1)^r Gamma(lambda_j s + mu_j) F(s) $
在去掉奇点后延拓为整函数并满足函数方程 $Phi_F(s) = omega overline(Phi_F(1 - overline(s)))$，同时 $F$ 具有欧拉乘积且系数满足通常的增长条件。 ]

记 $d_F = 2 sum_(j=1)^r lambda_j$ 为次数，$q_F = (2 pi)^(d_F) Q_F^2 product_(j=1)^r lambda_j^(2 lambda_j)$ 为结构导子。常值函数 $1$ 与 Riemann zeta 函数都属于 $cal(S)$；对后者，相应的广义 Riemann 猜想就是 $xi_F$ 的零点实部全为 $1/2$。

#theorem[Gamma 因子的唯一性][ 若 $F$ 在 $bb(C) without lr(\{1\})$ 上全纯、在 $op("Re")(s) > 1$ 上某点非零，并关于两个容许 Gamma 因子都满足临界带上的函数方程，则这两个因子相差一个非零常数因子。特别地，扩张 Selberg 类中每个元素的容许 Gamma 因子唯一。 ]

#proof[ 两个因子之比在右半平面上为常数，再由解析延拓推及全平面。非零假设不可去：零函数对任意 Gamma 因子都满足函数方程。 ]

Kaczorowski–Perelli 的分类给出同一结论的不变量形式：不变量根数 $omega^* = omega product_(j=1)^r lambda_j^(-2 i op("Im")(mu_j))$、结构导子与 Bernoulli 不变量 $H_n = 2 sum_(j=1)^r B_n(mu_j) / lambda_j^(n-1)$ 相同，则两个容许 Gamma 因子相差常数倍。

在 $op("Re")(s) > 1$ 上有 $F'(s) / F(s) = - sum_(n >= 1) Lambda_F(n) n^(-s)$，其中 $Lambda_F(n) = b_F(n) log n$，且在素数处 $b_F(p) = a(p)$。对完成函数 $xi_F$ 相应地有

$ frac(xi_F'(s), xi_F(s)) = frac(m_F, s) + frac(m_F, s - 1) + log Q_F + sum_(j=1)^r lambda_j psi(lambda_j s + mu_j) - L(Lambda_F, s), $

并满足反射关系 $frac(xi_F', xi_F)(1 - overline(s)) = - overline(frac(xi_F', xi_F)(s))$。竖直方向上的估计用到整数阶 Hurwitz zeta 级数与多伽马函数的桥梁 $psi^((m))(z) = (-1)^(m+1) m! zeta(m + 1, z)$，以及临界线上的 Möbius 比 $w_a(gamma) = frac(1/2 + i gamma - a, 1/2 + i gamma + a - 1)$ 与 Chebyshev 多项式的恒等式 $op("Re")(1 - w_a(gamma)^n) = 1 - T_n(op("Re")(w_a(gamma)))$。

#theorem[零点计数与显式公式][ 对每个 $F in cal(S)$ 存在常数 $C > 0$，使 $xi_F$ 在带状区域 $[0, 1] times [T, T + 1]$ 内的零点个数（计重数）不超过 $C log(abs(T) + 2)$，虚部绝对值不超过 $T$ 的零点个数不超过 $C T log T$（$T >= 2$）。Weil–Rudnick–Sarnak 显式公式则把按重数加权的零点和表示为 $s = 0, 1$ 处的极点留数与 Gamma 因子项、素数幂项的双边 Fourier 变换之和。 ]

#proof[ 由 Gamma 因子在竖直线上的上下界、$xi_F$ 的 Phragmén–Lindelöf 型估计与辐角原理得到计数界；显式公式对双边 Fourier 变换的谱项、拱点项与素数幂项逐项积分，其中各项的收敛性由水平方向上避开零点的对数导数估计保证。 ]

最后考虑素数平方的和集。给定正整数序列 $a_k$，令 $cal(S)(a)$ 为所有 $p^2 + q^2 + a_k + a_l$ 组成的集合，其中 $p, q$ 取遍素数而 $k, l >= 1$。

#theorem[Dai–Pan 定理][ 若 $a_k$ 严格递增、$a_k divides a_(k+1)$、$op("limsup")_(k -> infinity) (log a_k) / k < infinity$ 且 $sup_(k >= 1) sum_(d divides a_k) 1/d < infinity$，则 $cal(S)(a)$ 具有正的下渐近密度。 ]

#proof[ 输入是严格递增整除序列的计数界 $A(X) <= 1 + log X / log 2$、除数倒数和的欧拉乘积分解与界 $log sum_(d divides n) 1/d <= 2 sum_(q divides n) 1/q$、素数平方的 Chebyshev 型上界，以及固定模下算术级数中的素数定理。 ]

上述条件是精确的：去掉整除条件时，$a_k = k$ 的和集包含所有不小于 $10$ 的整数；常值序列 $a_k = 1$ 与超指数序列 $a_k = 2^(k^2)$ 分别说明严格单调性与指数增长假设不可省略。取 $a_k = 2^(k-1)$ 即得 Liu–Liu–Zhan 关于 $p^2 + q^2 + 2^k + 2^l$ 的定理。

== Selberg–Delange 方法

设 $f$ 为算术函数，记 $L(f,s) = sum_(n>=1) f(n) n^(-s)$。Selberg–Delange 方法处理这样的情形：$L(f,s)$ 在 $s=1$ 附近可写成 $H(s)(s-1)^(-z)$，其中 $H$ 全纯且不为零。此时 $f$ 的部分和以 $x(log x)^(z-1)$ 为主项，系数由 $H(1)$ 与 Gamma 函数给出。

#definition[广义除数函数与余因子][
设 $R$ 为交换二项环。对 $z in R$ 及 $n = product_(p) p^(a_p) >= 1$，令
$ tau_z(n) = product_(p) binom(z + a_p - 1, a_p), quad tau_z(0) = 0. $
对 $R$ 值算术函数 $f$，阶为 $z$ 的余因子定义为 $g_z(f) = f * tau_(-z)$；它由条件 $f = g_z(f) * tau_z$ 唯一确定。
]

函数 $tau_z$ 是乘法函数，并满足卷积群律 $tau_z * tau_w = tau_(z+w)$。特别地，$tau_0$ 是卷积单位元，$tau_1$ 是恒等于 $1$ 的算术 zeta 函数，$tau_2$ 是除数个数函数，$tau_(-1)$ 是 Möbius 函数，而 $tau_k$ 是 $k$ 重 Piltz 除数函数；把 $z$ 对应到 $tau_z$ 是乘法群到 Dirichlet 单位群的同态。

#lemma[Selberg 对数恒等式][
对任意 $z in bb(C)$ 与 $n >= 1$，
$ tau_z(n) log n = z sum_(d m = n) tau_z(d) Lambda(m). $
]
#proof[将 $L(tau_z,s) = zeta(s)^z$ 的欧拉乘积取对数后求导，再比较 Dirichlet 级数的系数。]

在 $op("Re")(s) > 1$ 上，$L(tau_z,s)$ 绝对收敛，并且
$ L(tau_z, s) = product_(p) (1 - p^(-s))^(-z) = exp(z cal(L)_zeta(s)) = zeta(s)^z, $
其中
$ cal(L)_zeta(s) = sum_(n>=1) frac(Lambda(n), log n) n^(-s) = sum_(p) - log(1 - p^(-s)). $
当 $r > 0$ 时绝对收敛横坐标恰为 $1$。此外，对任意 $epsilon > 0$ 存在常数 $C$ 使 $abs(tau_z(n)) <= C n^epsilon$；实阶 $r >= 0$ 时 $tau_r(n)$ 非负且关于 $r$ 单调，并有 $abs(tau_z(n)) <= tau_(abs(z))(n)$。

余因子一侧的解析性质来自素幂可和性：若 $h(0)=0$、$h(1)=1$，$h$ 乘法且 $sum_(p) sum_(k>=1) norm(h(p^k)) < infinity$，则 $sum_(n) norm(h(n)) < infinity$。对乘法函数 $f$ 有 $g_z(f)(p) = f(p) - z$；若余因子满足上述条件，则 $L(g_z(f),s)$ 在 $op("Re")(s) >= 1$ 上绝对收敛并有欧拉乘积，而分解
$ L(f,s) = L(g_z(f),s) zeta(s)^z $
在 $op("Re")(s) > 1$ 上成立，余因子部分可越过直线 $op("Re")(s)=1$ 全纯延拓，并在各局部素幂级数不为零时处处不为零。

分析工具是 Hankel 积分
$ frac(1, Gamma(z)) = frac(1, 2 pi i) integral_(cal(H)) e^t t^(-z) dif t, $
其中 $cal(H)$ 绕负实轴一周；该积分与小圆半径无关，截断到 $t <= M$ 的余项为 $O(e^(-M/2))$，在 $abs(z) <= B$ 上一致。若 $H$ 在 $1$ 的闭圆盘邻域上全纯，则相应的移位 Hankel 积分按 $H$ 在 $1$ 处的 Taylor 系数展开，主项为 $H(1)(log x)^(z-1)/Gamma(z)$，余项为 $(log x)^(op("Re")(z)-N-1)$ 量级。另一工具是 Riesz 平均 $R_0(f;x) = sum_(n<=x) f(n)$、$R_(k+1)(f;x) = integral_0^x R_k(f;t) dif t$：对 $k >= 1$、$c > 1$、$x > 0$ 有精确公式
$ R_k(f;x) = frac(1, 2 pi) integral_(-infinity)^(infinity) frac(L(f, c + i t) x^(c+i t), (c + i t)^(k+1)) dif t. $
竖直积分可沿钥匙孔路径移位为绕 $s=1$ 的 Hankel 积分并给出显式余项；随后用单调 Tauberian 差分，把高阶平均的渐近式逐阶降回原函数。作为另一方向的补充，卷积传递定理指出：若 $L(g,sigma_0)$ 在某个 $sigma_0 < 1$ 处绝对收敛，则 $a$ 的对数型或自然型部分和渐近式以 $L(g,1)$ 为首项因子传递给 $g * a$。

#theorem[Selberg–Delange 转移定理][
设 $f$ 为有界非负实值算术函数，且在 $1 < op("Re")(s) < 5/2$ 上 $L(f,s) = H(s)(s-1)^(-beta)$，其中 $beta > 0$，$H$ 在 $1$ 的邻域内全纯。则
$ sum_(n<=x) f(n) = frac(H(1), Gamma(beta)) x (log x)^(beta-1) (1 + o(1)). $
]
#proof[取充分高阶的 Riesz 平均，应用 Riesz–Perron 公式与钥匙孔—Hankel 移位，代入 Hankel 奇点展开，再用单调差分逐阶还原。]

#corollary[除数幂的部分和][
对每个实数 $r > 0$，
$ lim_(x -> infinity) frac(sum_(n<=x) tau_r(n), x (log x)^(r-1)) = frac(1, Gamma(r)), $
且存在 $C > 0$ 使 $abs(sum_(n<=x) frac(tau_r(n), n) - frac((log x)^r, Gamma(r+1))) <= C (log x)^(r-1)$ 对一切 $x >= 2$ 成立；整数阶时另有定量余项 $O(x (log x)^(k-2))$。
]

设 $Q >= 1$，$B$ 为模 $Q$ 的既约剩余类组成的非空集合，$beta = abs(B)/phi(Q)$。记 $cal(P)(Q,B)$ 为所有素因子模 $Q$ 都落在 $B$ 中的正整数全体，$F_B(s) = sum_(n in cal(P)(Q,B)) n^(-s)$。在 $op("Re")(s)>1$ 上，$F_B(s)$ 等于遍历模 $Q$ 落入 $B$ 的素数 $p$ 的欧拉乘积 $product_(p) (1-p^(-s))^(-1)$；利用特征正交性可把 $F_B(s)$ 与 Dirichlet $L$ 函数分离，得到在 $op("Re")(s)>1/2$ 上全纯的修正因子 $A_B(s)$，从而余因子 $G_B(s) = F_B(s) zeta(s)^(-beta)$ 可越过 $op("Re")(s)=1$ 全纯延拓且不为零。

#theorem[素因子落在给定剩余类中的整数][
存在只依赖于 $Q$ 与 $B$ 的正数 $G_B(1) = lim_(sigma -> 1^+) G_B(sigma)$，使
$ \#{n <= x : n in cal(P)(Q,B)} = frac(G_B(1), Gamma(beta)) x (log x)^(beta-1) + O(x (log x)^(beta - 5/4)). $
]
#proof[将 Dirichlet $L$ 函数分解所得的全纯余因子代入转移定理。]

例如 $Q=4$、$B=\{1\}$ 时，个数为 $frac(G_(4,\{1\})(1), sqrt(pi)) x (log x)^(-1/2) + O(x (log x)^(-3/2))$。

#theorem[一致 Sathe–Selberg 渐近][
对任意 $C > 0$，当 $y -> infinity$ 时，一致地对 $1 <= k <= C log log log y$ 有
$ \#{1 <= m <= y : omega(m) = k} = (1+o(1)) frac(y, log y) frac((log log y)^(k-1), (k-1)!). $
]

其证明基于 Mertens 型估计 $sum_(p<=x) 1/p = log log x + O(1)$、$sum_(p<=N) 1/p^2 <= 2$、$sum_(p<=x) 1/(p-1) <= log log x + O(1)$ 以及 $theta(x) tilde.eq x$、$pi(x) tilde.eq x / log x$，并用归纳不等式 $j! sum_(b<=N, omega(b)=j) 1/b <= (sum_(p<=N) 1/(p-1))^j$ 控制素因子个数。对平方自由整数与一般整数，在双对数范围 $1 <= k <= A log log x$ 内有同型的一致下界 $c(A) frac(x, log x) frac((log log x)^(k-1), (k-1)!)$。同一方法还给出素因子指数权 $z^(omega(n))$、$z^(Omega(n))$（$abs(z)<2$）与实幂除数函数 $d(n)^alpha$ 的余因子欧拉乘积，并算出若干特殊值，如 $L(g_2(omega_2),1) = 6/pi^2$。

== Selberg zeta 函数、Siegel $E$-函数与椭圆曲线的局部导子

设 $Gamma <= "PSL"_2(bb(R))$ 离散、无挠，且商空间 $Gamma without bb(H)$ 紧，这样的群称为紧致无挠 Fuchs 群。亏格 $g >= 2$ 的显式双曲曲面群都是这样的群，其双曲余体积由 Gauss–Bonnet 公式给出为 $4 pi (g - 1)$。

#definition[Selberg zeta 函数][
元素 $gamma in Gamma$ 称为本原的，若 $gamma != 1$ 且它不是 $Gamma$ 中任何元素的 $m >= 2$ 次幂；本原闭测地线即由本原元素组成的共轭类，其范数定义为 $N(P) = op("exp")(l(P))$，其中 $l(P)$ 是任一代表元的双曲平移长度。Selberg zeta 函数在半平面 $"Re"(s) > 1$ 上由 Euler 乘积
$ Z_Gamma(s) = product_(P in cal(P)) product_(n >= 0) (1 - N(P)^(-s - n)) $
给出，其中 $cal(P)$ 为本原闭测地线之集；$Z_Gamma$ 定义为与该乘积在半平面上一致的唯一整函数。
]

紧致性给出正的 systole：存在 $delta > 0$，使非单位元的平移长度至少为 $delta$，故每条本原闭测地线的范数大于 $1$。

#theorem[紧曲面的解析延拓与函数方程][
对每个紧致无挠 Fuchs 群 $Gamma$，$Z_Gamma$ 是 $bb(C)$ 上的整函数，在 $"Re"(s) > 1$ 上与 Euler 乘积一致且不为零，并在 $s = 1$ 处有单零点；在临界带 $0 < "Re"(s) < 1$ 上有函数方程
$ Z_Gamma(1 - s) = Z_Gamma(s) op("exp")((4 - 4 g) Phi(s)) $
其中 $Phi$ 是 Selberg 的相位积分。素测地线 Dirichlet 级数 $sum_P N(P)^(-sigma)$ 对每个 $sigma > 1$ 收敛；比值 $Z_Gamma(s + 1) / Z_Gamma(s)$ 是 $bb(C)$ 上的亚纯函数，在 $s = 1$ 处有单极点，并在 $"Re"(s) > 1$ 上等于 $product_P (1 - N(P)^(-s))^(-1)$。
]
#proof[Selberg 迹方法给出解析延拓与相位积分形式的函数方程，Euler 乘积的伸缩恒等式给出与简单测地乘积的对应。紧致性不可省去：平凡子群与 $z arrow.r op("exp")(z)$ 生成的循环群虽离散，却都不紧致无挠。]

#definition[Siegel $E$-函数][
整函数 $f : bb(C) -> bb(C)$ 称为 Siegel $E$-函数，若存在 $bb(Q)$ 的有限次扩张 $K subset bb(C)$ 及 $a_n in K$，使 $f(z) = sum_(n >= 0) a_n z^n / n!$ 对一切 $z in bb(C)$ 收敛，并且存在常数 $C > 0$，使每个 $a_n$ 的全体共轭的绝对值及其分母都不超过 $C^n$。
]

这类函数对取负、有限和、代数常数倍以及代数伸缩复合封闭，包含代数系数多项式与 $op("exp")(alpha z)$（$alpha$ 为代数数）；但 $f(0)$ 必为代数数，故取超越值的常值函数（如 $pi$）不是 $E$-函数。Hermite–Lindemann 定理给出非零代数数 $alpha$ 处 $op("exp")(alpha)$ 的超越性，由此得到 $e$ 与 $pi$ 的超越性。

对清化的线性微分方程组 $T(z) f_i'(z) = sum_j A_(i j)(z) f_j(z) + b_i(z)$，系数均取自 $bb(C)[z]$；称函数族在 $bb(C)(z)$ 上代数无关，若以 $bb(C)[z]$ 为系数的多项式在该族上恒等消失时必为零多项式。非奇异代数点是非零且使 $T(alpha) != 0$ 的代数数 $alpha$，其存在当且仅当 $T != 0$。

#theorem[指数积分级数的 $E$-函数性质与函数独立性][
级数 $E(z) = sum_(n >= 0) z^(n + 1) / ((n + 1)(n + 1)!)$ 是整函数，也是 Siegel $E$-函数，且函数对 $(op("exp")(z), E(z))$ 满足清化方程组 $z y_0' = z y_0$、$z y_1' = y_0 - 1$，并在 $bb(C)(z)$ 上代数无关。更一般地，若实数族 $(mu_i)$ 在 $bb(Z)$ 上线性无关，则函数族 $op("exp")(mu_i z)$ 在 $bb(C)(z)$ 上代数无关。
]
#proof[逐项求导给出 $z E'(z) = op("exp")(z) - 1$，实级数与复级数在实轴上一致；$E$-函数性质依赖于最小公倍数的增长估计 $log op("lcm")(1, dots, n) <= (log 4 + 4) n$。函数独立性则由指数族的线性无关性得到。]

在含无穷远点的有限点集上，Nilsson 类函数的多项式余项满足重数上界，其常数依赖于微分方程组；反例表明该常数不能与方程组无关，余项的线性无关性也不可省去。

转到非阿基米德赋值处。由 Tate 算法得到 Kodaira 约化符号，并据此读出粗约化型：好、乘性、加性，其温和导子指数分别为 $0$、$1$、$2$，且不超过 Ogg 指数。对域 $k$ 上的线性表示 $rho : I -> "GL"_2(k)$，温和 Artin 导子指数为 $op("dim")_k (V / V^I)$；它与椭圆导子指数之差称为 Kraus 缺陷。

#theorem[温和导子指数与惯性作用][
温和 Artin 导子指数为零当且仅当惯性作用平凡；若存在 $g in I$ 使 $op("det")(rho(g)) = 1$ 且 $op("tr")(rho(g)) != 2$，则该指数等于 $2$；若 $rho$ 是由 $A in "SL"_2(k)$ 生成的循环表示，$op("tr")(A) = 2$ 且 $A != 1$，则该指数等于 $1$。对 $ell in.not lr(\{ 2, 3 \})$，Serre 的温和导子指数在每个加性 Kodaira 符号处都等于 $2$；它为零当且仅当符号为 $I_n$ 且 $ell divides n$，或 $ell = 2$、符号为 $I_n^*$ 且 $2 divides n$。若特征 $p$ 的上三角惯性表示在 $ker(psi)$ 上非分裂，则 $p divides abs(rho(I))$。
]
#proof[第一断言由不变子空间等于全空间当且仅当表示平凡得到，其余情形逐一代入计算不变子空间的维数，并按 Kodaira 符号分类。非分裂性给出 $ker(psi)$ 中的 $p$ 阶元，由此得到整除性。]

设 $B_2(R)$ 为 $op("GL")_2(R)$ 的上三角 Borel 子群。子群 $H$ 称为可约的，若存在非零向量 $v in R^2$，使每个 $g in H$ 把 $v$ 映为它的数倍。则 $B_2(R)$ 及其一切子群可约；在约化交换环上，含两个初等换位 $T_(0, 1)(1)$、$T_(1, 0)(1)$ 的子群不可约，故 $op("GL")_2(R)$ 不可约；在域 $K$ 上，$H$ 可约当且仅当存在 $C in op("GL")_2(K)$ 把 $H$ 共轭进 $B_2(K)$。

最后考虑 Ekedahl–Oort 层的组合不变量。在 Coxeter 系中，左极小陪集代表由“对 $J$ 中每个简单反射均无左降”刻画，取逆给出它与右极小陪集代表的对偶，以及它与右陪集空间 $W_J without W$ 的典范双射。亏格 $g$ 的 Oort 初等序列是满足 $phi(0) = 0$ 且相邻增量取 $0$ 或 $1$ 的映射 $phi$，它与长度为 $g$ 的 0-1 步长向量一一对应。

#theorem[Ekedahl–Oort 层的维数][
对亏格 $g$ 的 Oort 初等序列 $phi$，相应 Siegel 模簇层的维数为 $d(phi) = sum_(i = 1)^g phi(i)$，它满足加权步长公式
$ d(phi) = sum_(j = 0)^(g - 1) (g - j) (phi(j + 1) - phi(j)) $
以及锐上界 $d(phi) <= g (g + 1) / 2$。以 $f(phi)$ 记满足 $phi(i) = i$ 的指标个数，以 $a(phi) = g - phi(g)$ 记 $a$-数，则 $f(phi) + a(phi) <= g$，且 $f(phi) = g$ 当且仅当 $phi(i) = i$，$a(phi) = g$ 当且仅当 $phi = 0$。
]
#proof[对步长指标按是否严格递增作展开即得加权公式；各项权不超过 $g - j$，求和给出上界，$phi(i) = i$ 时取等。$a$-数与 $p$-秩的界由 $phi(i) <= i$ 逐项相加得到。]

== 筛法、大筛与算术级数中的素数分布

筛法的出发点是用除数和去控制互素指示函数。给定有限指标集 $I$、实权 $a_i$ 与取自然数值的筛函数 $g$，筛和只保留 $g(i) = 1$ 的项。Selberg 筛则把问题化为一个有限二次型在归一化约束下的极小化；以下记 $(m, n)$ 为最大公因数。

#definition[筛权与筛和][设 $w : bb(N) -> bb(R)$。若 $w(1) <= 1$ 且对每个 $n > 1$ 有 $sum_(d divides n) w(d) <= 0$，称 $w$ 为下筛权；若 $w(1) >= 1$ 且对每个 $n > 1$ 有 $sum_(d divides n) w(d) >= 0$，称 $w$ 为上筛权。对有限集 $I$、权 $a : I -> bb(R)$ 与 $g : I -> bb(N)$，定义筛和 $S(I, a, g) = sum_(i in I, g(i) = 1) a(i)$。]

#theorem[Selberg 最优下界][设 $D$ 为有限集，$g(d) > 0$（$d in D$），且 $sum_(d in D) y(d) = 1$。记 $Q = sum_(d in D) g(d) y(d)^2$，$V = sum_(d in D) g(d)^(-1)$。则 $ Q = V^(-1) + sum_(d in D) g(d) lr(( y(d) - (V g(d))^(-1) ))^2 $，特别地 $Q >= V^(-1)$，且等号成立当且仅当 $y(d) = (V g(d))^(-1)$。]

#proof[展开右端的平方并利用归一化条件合并交叉项即可；等号条件即每个平方项都消失。]

由这一恒等式取极值的 Selberg 权绝对值不超过 $1$，其除数和给出筛和的上界。纯组合的 Brun 权则按素因子个数截断莫比乌斯函数，由 Bonferroni 不等式给出上下界；多个互不相交的素数区间上的截断给出更灵活的纯筛。

#theorem[筛的基本引理][设 $P$ 为无平方因子模数，$g$ 在 $P$ 的除数上乘法，对 $P$ 的每个素因子有 $0 <= g(p) < 1$，并满足单侧筛维数条件：存在 $kappa > 0$ 与 $K >= 1$，使 $2 <= w <= z$ 时 $ product_(p divides P, w <= p <= z) (1 - g(p))^(-1) <= K (log z / log w)^kappa $。则存在 Rosser–Iwaniec 权 $lambda_d^(-)$、$lambda_d^(+)$，在 $d >= D$ 处消失，且对每个 $n$ 有 $ sum_(d divides (n, P)) lambda_d^(-) <= upright(1)_((n, P) = 1) <= sum_(d divides (n, P)) lambda_d^(+) $；若 $u = log D / log z$ 充分大，则局部密度和与欧拉乘积 $product_(p divides P) (1 - g(p))$ 之差为 $O_(kappa, K)(u^(-u/2))$。]

#proof[用 Buchstab 恒等式把局部密度和的误差写成停止边界对的贡献；这些边界对由权的奇偶性条件控制，剥离最小素因子后归结为筛维数条件给出的素数和估计，迭代即得超指数误差。]

解析方面的工具是各种形式的大筛。有限大筛的原始二次型 $sum_(i in I) (sum_(j in J) a(j) Phi(i, j))^2$ 与其对偶形式满足等价的界，这一对偶性是 Cauchy–Schwarz 不等式的直接推论。对连续频率，Gallagher 的连续 $L^2$ 均值定理以尖锐的傅里叶盒常数控制狄利克雷多项式的积分；四维的 Bombieri–Iwaniec 双大筛则借助 Fejér 核的重叠估计把双指数和化为带权间距和。圆方法的 Kloosterman 版本提供了另一种表示：整数上的 Kronecker 符号可写成有限组互素对 $(q, a)$ 上振荡积分之和，且这种表示对所有整数成立当且仅当截断参数不小于 $1$。

#theorem[Bombieri–Vinogradov 定理][对每个 $A > 0$，存在 $B, C > 0$，使当 $x >= 3$ 且 $Q <= sqrt(x) / (log x)^B$ 时，$ sum_(q <= Q) max_(a, (a, q) = 1) sup_(2 <= y <= x) abs(psi(y, q, a) - y / phi(q)) <= C x / (log x)^A $，其中 $psi(y, q, a)$ 为算术级数上的 Chebyshev 和。]

#proof[用 Vaughan 恒等式把 von Mangoldt 函数分解为若干卷积和；双曲区域上的双线性特征和由乘法大筛控制，短区间上的第一类特征和由 Pólya–Vinogradov 不等式控制；最后按模数的导子分解并对欧拉函数倒数求和。]

#corollary[算术级数中的素数][固定模数即得区间型 Brun–Titchmarsh 不等式：若 $y > q$，则 $pi(x + y, q, a) - pi(x, q, a) <= 9 y / (phi(q) log(y / q))$。在 Landau–Page 范围 $q <= exp(c_1 sqrt(log x))$ 内，算术级数中的素数计数有带指数节省的渐近式，至多一个例外特征贡献次要项 $-x^beta / beta$，其中 $beta$ 是该特征的唯一实零点。又存在无穷多个素数 $q$，使 $q^4$ 以下同余于 $1$ 模 $q$ 的素数个数至少为 $q^3 / (32 log q)$。]

筛法还给出移位素数的大素因子结论：对每个 $alpha <= 677 / 1000$，存在 $c > 0$，使充分大的 $x$ 满足 $c x / log x <= N(x)$，其中 $N(x)$ 是不超过 $x$ 且 $P^(+)(p - 1) >= p^alpha$ 的素数 $p$ 的个数。与之相关的组合问题是 Erdős 的一次幂猜想：每个奇数 $n > 1$ 都可写成 $n = 2^a + m$，其中 $m$ 为正无平方因子数；它蕴含素数情形，而 $n = 0, 1$ 不具有这种表示，说明条件是尖锐的。
#context metadata(counter(page).get().first()) <pages>
