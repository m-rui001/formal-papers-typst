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
