== 单位圆盘上的函数空间

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘，记 $dif A(z) = pi^(-1) dif x dif y$ 为其上的归一化面积测度。本节讨论由面积积分或径向平均定义的圆盘函数空间，并给出它们的 Hilbert 结构、再生核、算子与对偶。

#definition[圆盘函数空间][
设 $1 <= p < infinity$。Bergman 空间 $A^p(bb(D))$ 由 $bb(D)$ 上全纯且满足
$ norm(f)_(A^p)^p = integral_(bb(D)) abs(f(z))^p dif A(z) < infinity $
的函数组成；调和 Bergman 空间 $b^p(bb(D))$ 把全纯条件换成调和；Dirichlet 空间 $D^p(bb(D))$ 由全纯且 $f' in A^p$ 的函数组成，范数为 $norm(f)_(D^p) = lr(( abs(f(0))^p + norm(f')_(A^p)^p ))^(1/p)$；Hardy 空间 $H^p(bb(D))$ 由全纯且径向平均
$ M_p(f, r) = integral_(bb(T)) abs(f(r e^(i theta)))^p dif theta $
在 $0 <= r < 1$ 上一致有界的函数组成，范数取这些平均的上确界。Bloch 空间 $cal(B)(bb(D))$ 由使 $lr((1 - abs(z)^2)) abs(f'(z))$ 在 $bb(D)$ 上一致有界的全纯函数组成，范数为 $abs(f(0))$ 与该上确界之和；$"BMOA"(bb(D))$ 由全纯且
$ sup_(a in bb(D)) norm(f(phi_a (z)) - f(a))_(H^2) < infinity $
的函数组成，其中 $phi_a(z) = (a - z)/(1 - overline(a) z)$ 为圆盘的 Möbius 对合。
]

这些空间都是完备的：$A^p$、$b^p$、$D^p$、$H^p$ 与 Bloch 空间是 Banach 空间，而实值调和 Hardy 空间 $h^p$（$0 < p < infinity$）是完备的 F-空间，其收敛蕴含局部一致收敛。每个空间中的元素都在 $bb(D)$ 上由其 Taylor 级数表示，各阶 Taylor 系数泛函与内点处的点值泛函都是连续的。

#theorem[Bergman 空间的点值估计][
对任意 $f in A^p(bb(D))$ 与 $z in bb(D)$，有
$ abs(f(z)) <= (1 - abs(z)^2)^(-2/p) norm(f)_(A^p) $，
且常数 $1$ 是最佳的。径向膨胀 $f(z) mapsto f(r z)$（$0 <= r <= 1$）是 $A^p(bb(D))$ 上的压缩算子，并在 $r -> 1^-$ 时强连续，因而多项式在 $A^p(bb(D))$ 中稠密。
]
#proof[对以 $z$ 为中心的伪双曲圆盘使用全纯函数的积分平均值公式，再结合单叶全纯映射的换元不等式；取适当的核函数可知常数不可改进。圆平均的单调性给出径向膨胀的压缩性。]

#theorem[$A^2(bb(D))$ 的再生核与投影][
以面积积分定义内积，则 $lr(\{ sqrt(n + 1) z^n \})_(n >= 0)$ 是 $A^2(bb(D))$ 的标准正交 Hilbert 基，Taylor 系数 $a_n$ 满足
$ norm(f)_(A^2)^2 = sum_(n=0)^infinity abs(a_n)^2 / (n + 1) $。
Bergman 核 $K(z, w) = (1 - overline(z) w)^(-2)$ 给出再生元：$lr(chevron.l K_z, f chevron.r) = f(z)$，且 $norm(K_z) = (1 - abs(z)^2)^(-1)$。到全纯子空间上的正交投影 $P$ 是自伴的幂等算子，并有积分表示
$ (P f)(z) = integral_(bb(D)) f(w) / (1 - z overline(w))^2 dif A(w) $。
]
#proof[单项式的正交性由极坐标下的积分直接算出；再生性质先对多项式验证，再用稠密性取极限。投影由闭子空间上的正交投影给出，积分公式则由核的范数收敛展开逐项积分得到。]

#theorem[Dirichlet 空间的分解与点值估计][
映射 $f mapsto (f(0), f')$ 是 $D^p(bb(D))$ 到 $bb(C) times A^p(bb(D))$ 的等距同构；在闭子空间 $D_0^p = lr(\{ f in D^p | f(0) = 0 \})$ 上，求导是到 $A^p(bb(D))$ 的等距同构。算子 $J f(z) = (z f(z))'$ 给出 $D^p(bb(D))$ 与 $A^p(bb(D))$ 之间的有界线性同构。点值估计随 $p$ 分为三种情形：$p < 2$ 时有 $abs(f(z)) <= C (1 - abs(z)^2)^(1 - 2/p) norm(f)$；$p = 2$ 时有 $abs(f(z)) <= (1 + sqrt(log(1/(1 - abs(z)^2)))) norm(f)$；$p > 2$ 时点值泛函一致有界。幂函数 $(1 - z)^(-s)$ 属于 $D^p(bb(D))$ 当且仅当 $s = 0$ 或 $s$ 的实部小于 $2/p - 1$。
]
#proof[等距同构由 $f(z) = f(0) + integral_0^z f'(w) dif w$ 得到。三种点值估计分别来自导数的 Bergman 点值估计、Parseval 恒等式与 Cauchy–Schwarz 不等式，以及嵌入 $D^p arrow.r.hook A^p$。幂函数的判别归结为 $(1 - z)^(-s-1)$ 的面积可积性。]

#theorem[Bloch–Bergman 对偶][
配对
$ lr(chevron.l f, g chevron.r) = integral_(bb(D)) overline(W f(z)) g(z) dif A(z), quad W f(z) = (1 - abs(z)^2)(2 f(z) + z f'(z)) $
给出 Bloch 空间 $cal(B)(bb(D))$ 与 $A^1(bb(D))$ 的连续对偶之间的反线性同构，两边的范数只相差绝对常数。在单项式上，配对化为
$ lr(chevron.l f, z^n chevron.r) = overline(a_n)/(n + 1) $，
其中 $a_n$ 是 $f$ 的第 $n$ 个 Taylor 系数；点值泛函在此同构下的原像正是 Bergman 核。
]
#proof[权函数 $W f$ 一致有界，故配对连续；由单项式配对公式与 Bergman 核的点态估计可构造连续逆，并得到两侧的范数界。]

#theorem[Hardy 空间上的复合算子][
设 $phi$ 为 $bb(D)$ 的全纯自映射，则 $C_phi f(z) = f(phi(z))$ 是 $H^p(bb(D))$ 上的有界算子，且
$ (1 - abs(phi(0))^2)^(-1/p) <= norm(C_phi) <= ((1 + abs(phi(0)))/(1 - abs(phi(0))))^(1/p) $。
特别地，$phi(0) = 0$ 时 $norm(C_phi) = 1$。此外，当 $1 < p < infinity$ 时 $H^p(bb(D))$ 一致凸，因而自反。
]
#proof[上界由全纯函数的次调和平均值不等式与 $phi(0)$ 处的偏差估计得到；下界由单位范数的试验函数 $(1 - abs(a)^2)^(1/p) (1 - overline(a) z)^(-2/p)$ 给出。一致凸性来自 Clarkson 型不等式。]

在 Hardy 空间一侧，Szegő–Cauchy 核 $k_w(z) = (1 - overline(w) z)^(-1)$ 属于每个 $H^p(bb(D))$，其线性张成在 $H^p(bb(D))$ 中稠密；在 $p = 2$ 时它在单位圆周上给出再生性质。调和情形有平行的理论：$b^2(bb(D))$ 分解为 $z A^2(bb(D))$ 与反全纯部分 $overline(A^2(bb(D)))$ 的正交直和，其再生核为 $K(z, w) + K(w, z) - 1$。调和 Hardy 空间上的归一化调和共轭在各自拓扑下是连续的，这一结论既可由 Borel–Carathéodory 估计得到，也可由同心圆盘上的 Parseval 等距得到。上述结果的基础是圆盘上的次调和平均值不等式及其对导数的相应形式。

在 $A^2(bb(D))$ 上，以本性有界函数为符号的 Toeplitz 算子满足 $norm(T_phi) <= norm(phi)_infinity$，其伴随为 $T_(overline(phi))$；若符号在边界附近消失，则 $T_phi$ 是紧算子。归一化 Bergman 核沿趋近边界的网弱收敛于零，故恒等算子不是紧的。

在带权 Bergman 空间 $A_alpha^p(bb(D))$ 上，当 $1 < alpha + 2 < p$ 时，Hilbert 矩阵算子
$ (cal(H) f)(z) = integral_0^1 f(t)/(1 - t z) dif t $
是有界算子，并可表示为加权复合算子族 $T_t$ 的积分；幂函数 $(1 - z)^(-gamma)$ 在 $gamma$ 趋于 $(alpha + 2)/p$ 时范数发散，由此得到下界 $pi / sin((alpha + 2) pi/p) <= norm(cal(H))$。复合算子在 $D^2(bb(D))$ 上的有界性则由广义计数函数给出的换元公式刻画。

最后，$"BMOA"(bb(D))$ 连续嵌入 $H^2(bb(D))$，并满足导数界 $lr((1 - abs(a)^2)) abs(f'(a)) <= norm(f)$ 与内部的对数增长估计；径向膨胀在 $"BMOA"$ 上是压缩的，加权 Carleson 嵌入与 Fefferman 的 $H^1$–$"BMOA"$ 配对不等式均成立。
