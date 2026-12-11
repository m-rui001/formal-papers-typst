== 遍历分解、次可加遍历定理与条件期望的格论

设 $(Omega, cal(B))$ 为标准 Borel 空间，$T : Omega -> Omega$ 保持有限测度 $mu$，记 $cal(I)_T$ 为 $T$-不变可测集生成的 $sigma$-代数。$mu$ 关于 $cal(I)_T$ 的正则条件概率给出 $mu$ 的遍历分解。

#definition[遍历分量与遍历混合测度][记 $kappa_(mu,T)(omega, B)$ 为 $mu$ 关于 $cal(I)_T$ 的正则条件概率在 $omega$ 处的纤维，并令 $pi_(mu,T)$ 为 $mu$ 沿把 $omega$ 送到该纤维的映射在概率测度空间 $cal(P)(Omega)$ 上诱导的推前测度。]

#theorem[遍历分解定理][对 $mu$-几乎处处的 $omega$，纤维 $kappa_(mu,T)(omega, B)$ 是 $T$-不变的遍历概率测度，并且
$ mu(A) = integral_Omega kappa_(mu,T)(omega, A) dif mu(omega) quad (A in cal(B)). $
若 $pi$ 是 $cal(P)(Omega)$ 上几乎处处取遍 $T$-不变遍历概率测度的概率测度，且其重心等于 $mu$，则 $pi = pi_(mu,T)$。特别地，$T$ 关于 $mu$ 遍历当且仅当 $pi_(mu,T)$ 是 Dirac 测度。]

#proof[纤维的轨道不变性来自条件期望与 $T$ 的交换，纤维的遍历性则由它在 $cal(I)_T$ 上的条件概率只能取 $0$ 或 $1$ 得出；重心的唯一性是遍历测度凸分解的唯一性。]

把动力系统编码成过程：若 $g : Omega -> alpha$ 可测，则 $X_n(omega) = g(T^n omega)$ 严格平稳，而当 $T$ 遍历时该过程也遍历。在有限测度空间上，称坐标几乎处处可测的过程 $X : bb(N) -> Omega -> alpha$ 严格平稳，若其轨道律在单侧移位下不变；若移位关于轨道律遍历，则称过程遍历。平稳性与遍历性都对可测滑动块因子编码封闭，可交换过程必严格平稳，而独立同分布序列必遍历。逐点遍历定理断言：若 $f : alpha -> bb(R)$ 可测且 $f compose X_0$ 可积，则 $frac(1, n) sum_(k < n) f(X_k (omega))$ 几乎处处收敛到条件期望，过程遍历时收敛到常数 $integral f(X_0) dif mu$，并且同时在 $L^1$ 中收敛。

双侧情形以 $bb(Z) -> alpha$ 上的可逆移位为基础：时间反转与滑动块因子保持严格平稳性与遍历性，独立同分布的双侧 Bernoulli 移位遍历，而单侧过程在标准 Borel 状态空间上可完备化为保持相应性质的双侧过程。遍历的双侧过程满足 Banach 值的 Cesàro 强律：若 $f$ 取值于实 Banach 空间且 $f(Z_0)$ 可积，则 $frac(1, n) sum_(k < n) f(Z_k (omega))$ 几乎处处收敛到 $integral f(Z_0) dif mu$。

过程的相依性有逐级增强的刻画。记 $alpha_X(r)$ 为 Rosenblatt 强混合系数，即过去 $sigma$-代数中的事件 $A$ 与滞后 $r$ 的将来 $sigma$-代数中的事件 $B$ 的 $abs(P(A inter B) - P(A) P(B))$ 的上确界；$alpha_X(m+1) = 0$ 等价于 $m$-依赖。$phi$-混合与 $psi$-混合分别用条件概率比与乘法比定义。

#proposition[弱相依与光滑化][若 $Y$ 关于过去 $sigma$-代数可测、$Z$ 关于滞后 $r$ 的将来 $sigma$-代数可测，且二者绝对值均不超过 $1$，则
$ abs(op("cov")(Y, Z)) <= 4 alpha_X(r). $
反之，Doukhan–Louhichi 意义下的 $alpha$-混合界蕴含 $alpha_X(r) <= alpha(r)$。此外，块最大值示性函数的分段线性光滑化在 $ell^1$ 距离下是 $1/u$-Lipschitz 的，其 Lipschitz 常数与块长无关，而 $L^1$ 逼近误差不超过 $s (F(v+u) - F(v))$，其中 $F$ 为边际分布函数。]

平稳 $phi$-混合过程的词柱测度呈指数衰减。平稳实过程的遍历性还由 Parzen 特征函数判别法刻画，由此得到 Maruyama–Itô 定理：自协方差趋于零的平稳中心化高斯序列遍历。空间情形中，有限维实内积空间上带标记的平稳 Poisson 随机测度，其空间移位关于 Poisson 律强混合，因而遍历并满足不变事件的 0-1 律。

#definition[次可加上循环与渐近时间常数][序列 $F : bb(N) -> Omega -> bb(R)$ 称为 $T$ 上的可积次可加上循环，如果每个 $F_n$ ($n >= 1$) 关于 $mu$ 可积，且
$ F_(m+n)(omega) <= F_m(omega) + F_n(T^m omega) $
对 $mu$-几乎处处的 $omega$ 成立。其渐近时间常数定义为 $gamma(F, mu) = inf_(n >= 1) frac(1, n) integral F_n dif mu$。]

#theorem[Kingman 次可加遍历定理][设 $T$ 保持有限测度 $mu$，$F$ 为 $T$ 上的可积次可加上循环，且归一化期望 $frac(1, n) integral F_n dif mu$ 有下界。则存在 $cal(I)_T$-可测函数 $F_*$，使得 $frac(F_n(omega), n) -> F_*(omega)$ 对 $mu$-几乎处处的 $omega$ 成立，且该收敛在 $L^1(mu)$ 中也成立；此外
$ integral F_* dif mu = gamma(F, mu), quad F_* <= frac(1, n) mu[F_n | cal(I)_T] quad (n >= 1). $
若 $T$ 遍历，则 $F_* = gamma(F, mu)$ 几乎处处。]

#proof[先减去 $F_1$ 的 Birkhoff 和，把 $F$ 化为非正的次可加上循环，再用贪婪的有限时域分块铺砌证明非正情形的几乎处处收敛与 $L^1$ 收敛；极限函数的不变可测性来自分块分解的渐近不变性。]

这一结论可延拓到取值于 $[-infinity, infinity)$ 的上循环：以斜率 $-M$ 作下截断，再取各截断极限函数的下确界即得广义极限；对可逆保测变换，时间反转上循环给出正向与反向极限的同一性。特别地，可积观测 $f$ 满足 $f(T^n omega) / n -> 0$ 几乎处处，这一现象也由 Tiozzo 的次线性跟踪引理给出。Liggett 的双指标次可加阵列去掉了不变性假设：在概率空间上，若 $X_(m,n)$ 可测、次可加且行分布平稳，则 $X_(0,n) / n$ 几乎处处收敛到扩展实数常数 $inf_n tilde(bb(E))[X_(0,n)] / n$。

#corollary[Furstenberg–Kesten 定理][设 $V$ 为非平凡赋范空间，$A : Omega -> op("Aut")(V)$ 为强可测的可逆连续线性算子族，$A^((n))(omega) = A(T^(n-1) omega) compose dots compose A(omega)$，并设 $log norm(A)$ 与 $log norm(A^(-1))$ 可积。则 $frac(1, n) log norm(A^((n))(omega))$ 几乎处处收敛到 $cal(I)_T$-可测的顶 Lyapunov 指数 $lambda_1(omega)$，并在 $L^1(mu)$ 中收敛；$T$ 遍历时 $lambda_1$ 几乎处处等于常数 $gamma$。]

#proof[对数范数序列 $F_n = log norm(A^((n)))$ 是可积次可加上循环，而由逆算子的范数估计可得归一化期望有下界，于是结论由 Kingman 定理给出。]

最后是条件期望的格论。设 $E$ 为 Dedekind 完备的实向量格，$e >= 0$ 为弱序单位，$T : E -> E$ 为严格正、序连续、幂等且保单位的线性算子，则称 $(E, e, T)$ 为条件 Riesz 三元组；其值域是序理想，并在主序理想上满足平均性质。以 $e$ 的正交单位分解作局部截面并按共同加细取商，得到 $E$ 的泛完备化 $E^u$；它是 Dedekind 完备且侧完备的交换 $f$-代数，而 $E$ 序连续地嵌入其中成为主序理想。

#theorem[Riesz 空间上的 $L^p(T)$ 理论][设 $(E, e, T)$ 为条件 Riesz 三元组，$hat(T)$ 为 $T$ 在 $L^1(T)$ 上的延拓。则 $(L^1(T), 1, hat(T))$ 仍是条件 Riesz 三元组，且关于 $hat(T)$ 是泛完备的。令
$ norm(f)_(T,p) = hat(T)_+(abs(f)^p)^(1/p), quad norm(f)_(T,infinity) = inf { u in "ran"(hat(T)) | abs(f) <= u }, $
则对 $f in L^infinity(T)$、$g in L^1(T)$ 有 $abs(hat(T)(f g)) <= norm(f)_(T,infinity) norm(g)_(T,1)$；若 $f, g in L^infinity(T)$ 对所有 $1 < q$ 满足 $norm(f)_(T,q) = norm(g)_(T,q)$，则 $norm(f)_(T,infinity) = norm(g)_(T,infinity)$。]

#proof[正部延拓由下逼近的单调极限构造，$L^1(T)$ 的完备性来自 $E^u$ 的 Dedekind 完备性与序连续性；Hölder 型估计由 $E^u$ 正锥上的实幂演算与 Young 不等式推出。]

遍历 Markov 链的理论与上述结构平行：不可约平稳链的移位遍历，其不变概率测度唯一，且满足几乎处处的强大数定律；一般地，任意初始分布下的强大数定律等价于有界处处调和函数恒为常数，这一条件还给出 Poisson 方程解的中心极限定理。
