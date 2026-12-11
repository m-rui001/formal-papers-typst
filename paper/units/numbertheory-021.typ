== 多项式的模分解与切博塔廖夫密度

设 $G$ 为群，$H <= G$ 为子群，记 $N_G(H)$ 为 $H$ 的正规化子。

#definition[共轭并][
$ U_G(H) = union.big_(g in G) g H g^(-1) = lr(\{ x in G | exists g in G, g x g^(-1) in H \}) . $
]

元素 $x$ 属于 $U_G(H)$ 当且仅当它的共轭类与 $H$ 相交。共轭并对子群包含单调，在共轭作用下不变，并且 $U_G(H) = H$ 当且仅当 $H$ 正规；平凡子群与全群的共轭并分别是 $lr(\{1\})$ 与 $G$。

#lemma[Jordan 计数不等式][设 $G$ 为有限群，$H <= G$。则
$ abs(U_G(H)) <= 1 + lr([G : N_G(H)]) (abs(H) - 1) , quad abs(U_G(H)) <= abs(G) - lr([G : H]) + 1 . $
]

把 $U_G(H)$ 按共轭类分解，每个与 $H$ 相交的共轭类至多由 $lr([G : N_G(H)])$ 个共轭子群贡献，后一界则由 $H$ 的陪集分解给出。当 $abs(H)$ 为素数时，不同的共轭子群只交于单位元，故第一个界取等。Jordan 定理断言 $U_G(H) = G$ 当且仅当 $H = G$；等价地，真子群 $H$ 的共轭并的补集至少含有 $lr([G : H]) - 1$ 个元素。特别地，若 $X subset G$ 与每个共轭类相交，则 $X$ 生成 $G$。在有限群中，$abs(U_G(H)) = abs(H)$ 当且仅当 $H$ 正规。

以下设 $K$ 为数域，$cal(O)_K$ 为其整数环，$frak(p)$ 遍历 $cal(O)_K$ 的非零素理想。对 $f in bb(Z)[X]$，以 $d_f(frak(p))$ 记 $f$ 模 $N(frak(p))$ 的因子次数多重集，并以 $bb(F)_p$ 记 $p$ 元域。

#definition[模分解素数集与模根素数集][设 $f in bb(Z)[X]$，$mu$ 为正整数的多重集。定义
$ cal(F)_f(mu) = lr(\{ frak(p) | d_f(frak(p)) = mu \}) , quad cal(R)_f = lr(\{ frak(p) | exists x in bb(F)_(N(frak(p))), (f mod N(frak(p)))(x) = 0 \}) . $
]

集合 $cal(F)_f(mu)$ 随 $mu$ 两两不交。记 $cal(M)_d$ 为和为 $d$ 的正整数多重集构成的有限集；若 $f$ 首一且 $d = op("deg")(f)$，则 $mu in.not cal(M)_d$ 时 $cal(F)_f(mu) = emptyset$，并且
$ cal(R)_f = union.sq.big_(mu in cal(M)_d, thin 1 in mu) cal(F)_f(mu) . $

设 $E / K$ 为数域的有限扩张。完全分裂素数集 $"Spl"(E/K)$ 由在 $E$ 中恰有 $lr([E : K])$ 个上方素理想的 $frak(p)$ 组成；次数一素数集（亦称 Bauer 素数集）$"Spl"_1(E/K)$ 由存在惯性次数为 1 的上方素理想的 $frak(p)$ 组成。二者沿塔 $K subset E_1 subset E_2$ 反向单调，并对 $K$-代数同构不变。若 $L / K$ 为有限伽罗瓦扩张，则去掉分歧素数后 $"Spl"_1(L/K) = "Spl"(L/K)$，即恒等元的 Frobenius 纤维，故二者只差有限多个素数。

设 $M / K$ 有限伽罗瓦，$G = "Gal"(M/K)$，$E$ 为中间域，$H = "Gal"(M/E)$。则 $"Spl"_1(E/K)$ 的自然密度为 $abs(U_G(H)) / abs(G)$，从而
$ 1 / lr([E : K]) <= abs(U_G(H)) / abs(G) <= 1 - (lr([E : K]) - 1) / lr([M : K]) . $
取到下界当且仅当 $E / K$ 正规；密度为 1 当且仅当 $E = K$，此时补集有限。若 $lr([E : K]) > 1$，则补集的自然密度至少为 $(lr([E : K]) - 1) / lr([M : K])$，特别地有无穷多素数没有次数一的上方素理想。

#theorem[Frobenius 多项式密度定理][设 $f in bb(Z)[X]$ 首一且 $op("disc")(f) != 0$，并设 $M$ 为 $bb(Q)$ 的有限伽罗瓦扩张，$f$ 在 $M$ 中分裂。则对每个正整数多重集 $mu$，$cal(F)_f(mu)$ 的自然密度与 Dirichlet 密度都等于 $G = "Gal"(M / bb(Q))$ 中在 $f$ 的根上作用时循环型为 $mu$ 的元素所占的比例。]

#proof[由 Dedekind 循环型定理，对不整除 $op("disc")(f)$ 且在 $M$ 中不分歧的素数 $p$，$f mod p$ 的因子次数多重集恰为算术 Frobenius 元在根集上的循环型；再对 $G$ 按循环型分类应用切博塔廖夫密度定理。]

特别地，$f$ 模 $p$ 完全分裂的素数密度为 $1 / abs(G)$；$f$ 模 $p$ 不可约的素数密度为 $G$ 中作用为 $d$-循环的元素比例，其中 $d = op("deg")(f) >= 2$；而 $cal(R)_f$ 的密度为 $G$ 中至少固定一个根的元素比例。

#theorem[Kronecker 根密度定理][设 $f in bb(Z)[X]$ 首一、$op("disc")(f) != 0$ 且在 $bb(Q)$ 上不可约，$d = op("deg")(f)$。则 $cal(R)_f$ 的密度 $delta$ 满足 $1 / d <= delta <= 1$，并且以下条件等价：其一，$d = 1$；其二，$f$ 有整数根；其三，$cal(R)_f$ 的自然密度为 1。同一刻画对 Dirichlet 密度也成立。]

#proof[Burnside 的加权公式给出 $sum_(mu in cal(M)_d) m_1(mu) op("dens")(cal(F)_f(mu)) = 1$，其中 $m_1(mu)$ 是 $mu$ 中 1 的重数；由 $m_1(mu) <= d$ 对含 1 的 $mu$ 求和即得下界，取等的分析则归结为 $d = 1$。]

若 $d > 1$，则 $cal(R)_f$ 的补集有正密度，特别地存在无穷多素数 $p$ 使 $f mod p$ 无根。不可约性假设不可去掉：Legendre–Steinitz 多项式
$ g = (X^2 + 1)(X^2 - 2)(X^2 + 2) $
首一、6 次且无有理根，但每个素数处 $g mod p$ 都有根，故 $cal(R)_g$ 的密度为 1。

上述结论可推广到非首一情形。设 $f = sum_(i=0)^d a_i X^i in bb(Z)[X]$，$d > 0$，$c = a_d != 0$，且 $f$ 在 $bb(Q)$ 上可分。其首一化为
$ f^(*) = X^d + sum_(i < d) a_i c^(d - 1 - i) X^i = c^(d - 1) f(X / c) , $
它与 $f$ 同次数，满足 $op("disc")(f^(*)) = c^((d - 1)(d - 2)) op("disc")(f)$；二者的分裂域与伽罗瓦群自然同构，根集由 $alpha arrow.r.bar c alpha$ 对应，循环型不变。除整除 $c$ 的素数外，$f mod p$ 有根当且仅当 $f^(*) mod p$ 有根，故 $cal(R)_f$ 与 $cal(R)_(f^(*))$ 只差有限多个素数，模根密度定理对 $f$ 同样成立。例如 $2X^2 + 1$ 的首一化为 $X^2 + 2$，其模根素数集的自然密度恰为 $1 / 2$。作为工具，若素数集 $S$ 对每个 $epsilon > 0$ 都被自然密度小于 $epsilon$ 的素数集覆盖至多除去有限集，则 $S$ 的自然密度为 0。

最后考虑扩张族。设 $k$ 为数域，$Omega$ 为包含 $k$ 的域。固定次数的扩张族 $cal(F)_k^d (Omega)$ 由 $Omega / k$ 的满足 $lr([K : k]) = d$ 的有限中间域组成；给定传递子群 $G <= S_d$，伽罗瓦闭包族 $cal(F)_k^(d, G)(Omega)$ 由正规闭包的伽罗瓦群在根上的作用同构于 $G$ 的那些 $K$ 组成。对子族 $S$，二进判别式窗口为
$ S(Q) = lr(\{ K in S | Q < abs(op("disc")(K)) <= 2Q \}) . $
由 Hermite 定理，$S(Q)$ 有限，且对 $S subset cal(F)_k^d (Omega)$ 与 $Q >= 1$ 有 $abs(S(Q)) <= C Q^(D(D+1))$，其中 $D = d lr([k : bb(Q)])$；相应的对数计数指数为 $alpha_S = liminf_(Q -> infinity) ("log" abs(S(Q))) / ("log" Q)$ 与 $beta_S = limsup_(Q -> infinity) ("log" abs(S(Q))) / ("log" Q)$。

相对次数一素数集 $cal(P)_(K/k)^(1)$ 由在 $cal(O)_k$ 之上分歧指数与惯性次数都等于 1 的 $cal(O)_K$ 的非零素理想组成，并记 $pi_(K/k)^(1)(x)$ 为其中范数不超过 $x$ 的素理想个数。

#theorem[扩张族中的素数计数下界][设 $d >= 2$，$S$ 为 $cal(F)_k^(d, G)(Omega)$（$G = S_d$，或 $d$ 为素数而 $G$ 传递），或 $S = cal(F)_k^d (Omega)$ 且 $d$ 为素数。则存在显式常数与有效阈值，使得对二进判别式窗口 $S(Q)$ 中的每个 $K$，当 $x$ 充分大时 $pi_(K/k)^(1)(x)$ 有一个有效的正下界，其形式与 $x$ 有关而对窗口内的 $K$ 一致；对称群与素数次数的特例给出相应的更精确形式。]

逐点的有效切博塔廖夫界通常随判别式指数增长，而这里的界在整个二进窗口上一致。当 $k = bb(Q)$ 且 $d = 1$ 时窗口为空（$abs(op("disc")(bb(Q))) = 1$），故该情形无条件成立，也说明 $d >= 2$ 的假设是必要的。
