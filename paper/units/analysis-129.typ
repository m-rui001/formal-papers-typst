== 正交级数、径向核与尖锐 Hausdorff–Young 不等式

设 $(D, mu)$ 为任意测度空间，$(psi_k)_(k in bb(N))$ 为 $L^2(D, mu)$ 中的标准正交序列，$(c_k)$ 为实或复系数，并记部分和 $S_N = sum_(k < N) c_k psi_k$。长度不超过 $2^K$ 的任一前缀 $[a, a+m)$ 在每个二进层级上至多含一个二进块，这一分解给出极大函数的控制。无限 Rademacher 符号立方体上的均匀乘积测度使各坐标符号成为标准正交系，其 $q$ 阶矩受 Khintchine 不等式控制，并且在 $L^1(Omega; L^q(nu))$ 与 $L^q(nu; ell^2)$ 之间有常数只依赖 $q$ 的平方函数等价。

#theorem[Rademacher–Menchov 极大不等式][对任意整数 $a, K$ 与 $N <= 2^K$，
$ integral_D op("sup")_(m <= N) abs(sum_(k=a)^(a+m-1) c_k psi_k (x))^2 dif mu(x) <= (K+1)^2 sum_(k=a)^(a+N-1) abs(c_k)^2 $，
其中 $K$ 可自动取为 $N$ 的二进深度。]
#proof[把每个前缀写成至多 $K+1$ 个二进块之和，对块数用 Cauchy–Schwarz 不等式，再逐块用正交性积分即得。]

#theorem[Rademacher–Menchov 几乎处处收敛定理][若 $sum_k op("log")(k+2)^2 abs(c_k)^2 < infinity$，则部分和 $S_N (x)$ 在 $mu$-几乎处处收敛，其极限与级数在 $L^2$ 中的和几乎处处相等。条件 $sum_k k abs(c_k)^2 < infinity$ 蕴含上述假设；而 $sum_k abs(c_k)^2 < infinity$ 已保证级数在 $L^2$ 中无条件收敛。]
#proof[用极大不等式估计二进尾块平方积分的可和性，由 Borel–Cantelli 引理得到几乎处处的 Cauchy 性；极限的识别由 $L^2$ 收敛子列的几乎处处收敛得到。]

下面转向径向核。半赋范加法交换群上的径向截断幂 $(1 - norm(xi))_(+)^ell$（$ell > 0$）连续、紧支且可积。奇数维 $bb(R)^(2m+1)$ 中的 Euclid 帽函数是半径 $1/2$ 的闭球示性函数的自相关，其径向切片为 $integral_(op("max")(0, r))^1 (1 - s^2)^m dif s$，归一化后在 $r = 0$ 取值 $1$、在 $r >= 1$ 处消失。Askey 的尺度混合表示把 $(1 - r)^(m+1)$ 写成上述切片经伸缩后的非负线性组合与连续积分的混合，其权是非负多项式，这正是正定性的来源。

#theorem[Askey 正定性定理][设 $d >= 1$，$ell >= d/2 + 1$ 为整数，则径向截断幂 $xi -> (1 - norm(xi))_(+)^ell$ 是 $bb(R)^d$ 上的正定函数。此时存在 $bb(R)^d$ 上连续、处处非负且属于 $L^1 inter L^2$ 的函数 $theta$，其 Fourier 变换处处等于该核。指数界是尖锐的：在 $d = 3$ 时径向帐篷函数（$ell = 1$）不是正定的，其逆 Fourier 变换在 $(5/4) e_0$ 处的实部严格为负。]
#proof[奇数维 $d = 2m+1$、$ell = m+1$ 的情形由尺度混合表示与非负权得到，一维基例是帐篷函数；一般维数与一般指数的结论由此推出，尖锐性由上述反例给出。]

Samarskii–Ionkin 谱问题考虑 $[0, 1]$ 上带非局部边界条件 $u(0) = beta u(1)$、$u'(0) = u'(1)$ 的算子 $-u''$，其中 $beta != -1$。记 $lambda_k = 2 k pi$，$p = (1 - beta)/(1 + beta)$，$q = beta/(1 + beta)$。其根函数系为 $X_0 (x) = p x + q$，$X_(2k+1)(x) = (p x + q) op("cos")(lambda_(k+1) x)$，$X_(2(k+1))(x) = op("sin")(lambda_(k+1) x)$；对偶系为 $Y_0 = 2$，$Y_(2k+1)(x) = 4 op("cos")(lambda_(k+1) x)$，$Y_(2(k+1))(x) = 4(1 - q - p x) op("sin")(lambda_(k+1) x)$。二者双正交，即 $integral_0^1 X_m Y_n dif x = delta_(m n)$，且对偶系在 $L^2(0, 1)$ 中完备：若 $v$ 的全部展开系数 $c_n (v) = integral_0^1 v Y_n dif x$ 消失，则 $v = 0$ 几乎处处。若 $v$ 具有 Sobolev 正则性，即 $v^((m-1))$ 在 $[0, 1]$ 上绝对连续且 $v^((m)) in L^2(0, 1)$，则系数满足 Bessel 型 $ell^2$ 衰减界；频率平方倒数之和可精确求出：$sum_k lambda_(k+1)^(-2) = 1/24$。

再考虑 $L^2(bb(T); K)$，其中 $K$ 为复 Hilbert 空间，$bb(T)$ 赋 Haar 测度。值域函数是取值于 $K$ 的闭子空间的映射 $J$；称其可测，若逐点正交投影的所有矩阵元 $t -> chevron.l P_(J(t)) x, y chevron.r$ 均可测。相应的 $M_J = lr(\{ f in L^2(bb(T); K) | f(t) in J(t) "a.e." \})$ 是闭子空间。算子值符号是映射 $F : bb(T) -> "End"(K)$，使 $t -> F(t) x$ 对每个 $x$ 可测且 $norm(F(t))$ 几乎处处有界，它给出有界乘法算子 $M_F f (t) = F(t) f(t)$，其范数等于 $norm(F(t))$ 的本质上界，并保持自伴性、正规性、投影性与等距性等逐点性质。

#theorem[Helson 投影公式与换位子定理][设 $K$ 可分。可测值域函数诱导的逐点投影乘法算子就是到 $M_J$ 的正交投影，即 $(P_(M_J) f)(t) = P_(J(t)) f(t)$ 几乎处处。有界算子 $W$ 与双侧移位 $U$ 交换当且仅当 $W = M_F$ 对某个算子值符号 $F$ 成立；闭子空间 $M$ 约化 $U$ 当且仅当 $M = M_J$ 对某个可测值域函数成立，且这样的 $J$ 在几乎处处相等的意义下唯一。]
#proof[对可数族 $A_i$ 的移位轨道所张成的闭包，取 $J(t)$ 为 $\{A_i (t)\}$ 的逐点闭包即得值域函数；算子情形由交换性与逐点逼近得到乘法表示，投影公式再由逐点计算给出。]

作为反例，经典 Hardy 子空间并不约化双侧移位，故不是值域函数子空间。

#theorem[Babenko–Beckner 尖锐 Hausdorff–Young 不等式][设 $1 <= p <= 2$，$p' = p/(p - 1)$，并令 $C_p = lr((p^(1/p) / (p')^(1/p')))^(1/2)$。对任意 $d$ 维实内积空间 $E$ 与 $f in L^p(E)$，
$ norm(cal(F) f)_(L^(p')(E)) <= C_p^d norm(f)_(L^p(E)) $。
常数是最佳的：$d$ 维标准 Gauss 函数 $x -> e^(- pi norm(x)^2)$ 被 Fourier 变换保持不变并取等号。]
#proof[一维情形由 Gauss 函数的超收缩性推出，高维情形由坐标分解得到，等号情形由上述极值函数给出。]

#corollary[四元数情形][对 $bb(R)^2$ 上取值于 Hamilton 四元数 $bb(H)$ 的函数，双侧四元数 Fourier 变换满足 $norm(cal(F)_(bb(H)) f)_(L^(p')) <= C_p^2 norm(f)_(L^p)$（$1 <= p <= 2$），且四元数 Gauss 函数取等号。]
