== 子群盒范数、素数等差数列与幂零流形等分布

#definition[子群 Gowers 盒范数][设 $G$ 为有限交换群，$d >= 1$，且 $H=(H_0, ..., H_(d-1))$ 是一族子群。对 $f:G -> bb(C)$，令

$ Lambda_H(f) = bb(E)_(x in G) bb(E)_(h in product_i H_i) product_(omega) cal(C)_(abs(omega))(f(x + sum_i omega_i h_i)), $

其中乘积对 $omega in lr(\{0,1\}^d)$ 取，$cal(C)_k$ 在 $k$ 为奇数时表示复共轭。称

$ norm(f)_H = (upright("Re") Lambda_H(f))^(frac(1, 2^d)) $

为 $d$ 阶子群 Gowers 盒范数。当所有 $H_i=G$ 时它化为全群 Gowers $U^d$ 范数；当所有 $H_i=lr(\{0\})$ 时化为 $L^(2^d)$ 矩；$d=1$ 时则是子群平均的均方。]

#theorem[子群盒范数的单调性与纤维分解][若 $K_i <= H_i$，则

$ norm(f)_H <= norm(f)_K. $

特别地，全群 Gowers $U^d$ 范数不超过子群盒范数，而子群盒范数不超过 $L^(2^d)$ 范数。若 $G=G_1 times G_2$ 且各子群为 $lr(\{0\}) times G_2$，则

$ norm(f)_H^(2^d) = bb(E)_(x_1 in G_1) norm(f_(x_1))_(U^d(G_2))^(2^d), $

其中 $f_(x_1)(y)=f(x_1,y)$；沿 $G_1 times lr(\{0\})$ 的水平纤维有对称恒等式。混合子群与纯子群在 $3$ 元循环群的平方上可以给出严格不同的盒范数。]

其证法是对子群平均逐次应用条件期望的收缩性；乘积纤维公式则把平均按坐标分解后直接展开。

经典零点自由区域与筛法共同控制素数中的等差数列。先用 $3$–$4$–$1$ 型不等式排除零点，再对二次特征使用 $1+chi$ 型不等式和 Siegel 下界补齐实零点；零-free区域上的围道移动给出如下定量分布。

#theorem[零点自由区域与 Siegel–Walfisz 定理][对模 $q$ 的非主 Dirichlet 特征 $chi$，经典 de la Vallée Poussin 零点自由区域给出：当

$ upright("Re") s >= 1 - frac(c, log(q (abs(upright("Im") s) + 3))) $

时 $L(s, chi) != 0$；二次特征的非实零点也在其中。Siegel 定理进一步对二次特征给出 $abs(L(1, chi)) >= C_epsilon q^(-epsilon)$，且它在 $[1 - C_epsilon q^(-epsilon), 1]$ 内无实零点。合并两种估计，对给定 $A>0$ 存在 $C,c>0$，使 $1 <= q <= (log x)^A$、$(a, q)=1$ 时

$ abs(sum_(n <= x, n equiv a mod q) Lambda(n) - frac(x, phi(q))) <= C x exp(-c sqrt(log x)). $

特别地 $q=1$ 时得到素数定理 $abs(psi(x)-x) <= C x exp(-c sqrt(log x))$。]

#theorem[Goldston–Yıldırım 大函数的广义线性形式条件][取截断 Möbius 和

$ S(n) = sum_(d=1, d divides n)^R mu(d) chi(frac(log d, log R)), $

以及归一化大函数 $nu(n) = gamma^(-1) frac(phi(W), W) log R S(n)^2$，并按模 $N$ 周期化。对任意固定 $D,T,L$ 和 $eta>0$，当 $W$ 含所有不超过固定阈值的素数且 $N$ 相对于 $R$ 足够大时，$nu$ 在模 $N$ 的循环群上满足广义线性形式条件：由任意有限个线性形式组成的期望与 $1$ 的误差小于 $eta$。]

固定复杂度相对计数引理与从模 $N$ 到 $bb(N)$ 的无绕回提升，把上述大函数与 Szemerédi 定理结合，得到素数中的相对 Szemerédi 定理。其定量窄步长形式如下。

#theorem[窄步长素数等差数列定理][对每个长度 $L >= 1$ 和 $delta>0$，存在 $C>0$ 和 $d_0 >= 2$，使对每个 $d >= d_0$ 及不超过 $d$ 的素数集 $A$，只要 $abs(A) > delta d / log d$，就存在 $a,s$，满足 $0<s<C (log d)^2$ 且 $a+j s in A$ 对所有 $0 <= j < L$ 成立。]

下面转向幂零流形。设 $G$ 为群，序列 $F=(F_i)_(i >= 0)$ 满足 $F_0=F_1=G$、单调且 $lr([F_i, F_j]) <= F_(i+j)$，称为群滤过。对 $g:bb(Z) -> G$，令 $D_h g(n)=g(n+h) g(n)^(-1)$；若对任意有限步长 $h_1, ..., h_k$，迭代差分都落在 $F_k$ 中，则称 $g$ 为 $F$-多项式序列。这些序列构成 Lazard–Leibniz 子群。取 $Gamma$ 为均匀格，$G / Gamma$ 为紧幂零流形，平移 $L_a$ 是幂零平移。海森堡幂零流形 $"Heis"_3(bb(R)) / "Heis"_3(bb(Z))$ 与三维环面斜积 $(u,v) -> (u+alpha, v+u)$ 是基本模型。商距离下 Lipschitz 函数由 Stone–Weierstrass 定理一致稠密，而紧概率系统的投射极限给出投射幂零系统，使有限级逼近可以传递。

#theorem[幂零流形等分布与总等分布][对每个步数 $s >= 1$ 和维数 $d >= 1$，存在仅依赖于 $(s,d)$ 的指数 $A >= 1$，使每个 $d$ 维、$s$ 步滤过 Malcev 幂零流形上的多项式轨道 $(g(n) Gamma)_(n=1)^N$ 满足定量单尺度二分：或者轨道在前 $N$ 项上 $delta$-等分布，或者存在非平凡水平特征，使相应相位在多数点上接近零。由此得到 Leibman 定性准则：轨道定性等分布当且仅当每个非平凡水平特征的相位条件成立。总等分布版本还要求对每个长度至少 $delta N$ 的等差子列，等分布分支成立。取环面即得定量 Weyl 多项式二分，并在 $d=1$ 时恢复经典 Weyl 准则。]

证明要点是先在 Malcev 坐标中把多项式序列展开为坐标多项式，用 Weyl 差分与 Vinogradov 线性递推证明单尺度二分；再经滤过群的坐标转移得到一般幂零流形上的结论，并在投射极限上取极限得到定性准则与总等分布。
