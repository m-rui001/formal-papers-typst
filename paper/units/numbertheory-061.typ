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
