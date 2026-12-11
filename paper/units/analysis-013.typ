== 逼近论中的 Bernstein 算子、神经网络类与稀疏恢复

设 $S$ 为有限维欧氏空间中的紧集，$cal(P)_k(S)$ 为次数不超过 $k$ 的多元多项式在 $S$ 上的限制所成的子空间，并记 $E_k(f) = inf_(P in cal(P)_k(S)) norm(f - P)_(infinity)$。该子空间对线性运算与逐点乘法封闭（次数相加），常数函数总在其中，且最佳逼近元总存在。若 $T$ 的各坐标是次数不超过 $d$ 的多项式，则复合函数 $f(T(x))$ 的 $d k$ 次最佳逼近误差不超过 $f$ 的 $k$ 次最佳逼近误差。结合坐标平方映射 $u |-> (u_0^2, dots, u_m^2)$ 从单位球面到标准单纯形的满射性，$sqrt(t)$ 在 $[0,1]$ 上的 $k$ 次最佳逼近误差等于 $abs(u)$ 在 $[-1,1]$ 上的 $2k$ 次最佳逼近误差。特别地，存在绝对常数 $c_1, c_2 > 0$，使每个 $k >= 1$ 都有 $c_1 / k <= E_k(abs) <= c_2 / k$。

#definition[单纯形 Bernstein 算子][设 $Delta^m subset bb(R)^(m+1)$ 为标准概率单纯形，$Lambda_n^m = lr(\{ a in bb(N)^(m+1) | sum_i a_i = n \})$，$B_(n,a)(X) = binom(n, a) product_i X_i^(a_i)$。对 $h : bb(R)^(m+1) -> bb(R)$，令 $(B_n h)(X) = sum_(a in Lambda_n^m) h(a/n) B_(n,a)(X)$。]

$n$ 次 Bernstein 系数在 $Delta^m$ 上唯一；系数落在 $[-M, M]$ 内时函数在 $Delta^m$ 上被 $M$ 控制，因此 $B_n$ 对上确界范数是压缩的，并保持总次数。对连续函数 $h$ 有逐点收敛 $B_N h -> h$；一步差满足 $abs((B_n P)(p) - (B_(n+1) P)(p)) <= 4(m+1) (k^2/n^2) M$。

#theorem[Bernstein 反演][设 $C_m = 8(m+1)$，$n >= 1$ 且 $C_m k^2 / n <= 1 / 2$。则 $Delta^m$ 上被 $M$ 控制的任一总次数不超过 $k$ 的多项式，其 $n$ 次 Bernstein 系数均落在 $[-2M, 2M]$ 内。]

#proof[把相邻两次 Bernstein 系数之差表为离散差分的加权平均，再用一步差估计逐级累加；当 $C_m k^2/n <= 1/2$ 时所得级数收敛并给出所述系数界。]

圆周上的 $r$ 阶前向差分给出光滑模 $omega_r(f,t)$，它不超过 $2^r norm(f)$，且 $omega_r(f, m t) <= m^r omega_r(f, t)$。以 Fejér 核的 $p$ 次幂作卷积得到广义 Jackson 算子，其值是次数不超过 $p(m-1)$ 的三角多项式。

于是，对 $1 <= r$ 与 $0 < s < r$，圆周上连续函数的最佳三角逼近误差以 $k^(-s)$ 的速度衰减，当且仅当 $omega_r(f,t)$ 以 $t^s$ 的速度衰减：正向由 Jackson 算子的误差估计给出，反向则结合三角多项式的 Bernstein 差分不等式。

多元情形中，对紧集 $K subset U$ 上 $a$ 次连续可微且 $a$ 阶导数满足 $alpha$-Hölder 条件的函数，用局部化与张量化的偶广义 Jackson 算子，可得 $E_k(g) <= C k^(-(a+alpha))$ 型的估计，常数只依赖于 $K$、$U$、$a$、$alpha$ 与 $g$ 的 Hölder 模。

重标度 Softplus 激活 $"sp"_tau(z) = tau^(-1) ln(1 + e^(tau z))$（$tau > 0$）严格大于 $z$，且 $0 < "sp"_tau(z) - max(z,0) <= ln 2 / tau$，故当 $tau -> infinity$ 时它一致收敛到 ReLU；而当 $tau -> 0^+$ 时它在原点发散。导数 $e^(tau z)/(1+e^(tau z))$ 落在 $(0,1)$ 内，故 $"sp"_tau$ 是 $1$-Lipschitz 的，二阶导数被 $tau/4$ 控制。恒等式 $cos(xi z) = 1 - xi^2 integral_0^1 cos(xi t) (max(z-t,0) + max(-z-t,0)) dif t$ 把余弦模写成 ReLU 的积分；用 $"sp"_tau$ 替换 ReLU 即得 $[-1,1]$ 上的光滑近似，其一致误差不超过 $2 xi^2 ln 2 / tau$。

以 $u_p(x) = b + sum_i w_i phi(lr(chevron.l v_i, x chevron.r) - theta_i)$ 定义两层神经网络，其中各隐层方向的 $ell^1$ 范数为 $1$；容许参数还要求 $abs(b) <= B_"bias"$、$abs(theta_i) <= B_"thresh"$ 与 $sum_i abs(w_i) <= B_"weight"$。取 $phi = "sp"_tau$、$tau >= 1$，在单位立方体 $[0,1]^d$ 上有 $max(abs(u_p(x)), norm(nabla u_p(x))) <= B_"bias" + (2 + B_"thresh") B_"weight"$；参数到函数的映射是 Lipschitz 的，$abs(u_p(x) - u_(p')(x)) <= (4 + 8B) d(p,p')$，平方函数类的相应常数为 $36B(5+8B)$。由体积装填估计，$n$ 维空间中半径 $R$ 的球内子集的 $epsilon$-覆盖数不超过 $floor((2R/epsilon + 1)^n)$；再结合乘积覆盖数不等式与 Lipschitz 映射的覆盖数压缩，即得函数类覆盖数的显式上界。

#definition[连续 Tchebychev 系统][$bb(R)$ 的子集 $s$ 上的连续函数组 $phi_0, dots, phi_(M-1)$ 称为 $s$ 上的连续 Tchebychev 系统，若对任意严格递增的 $t_0 < dots < t_(M-1)$（均属于 $s$），配置矩阵 $(phi_m(t_j))$ 的行列式非零；若该行列式恒正，则称系统是正向定向的。]

非零线性组合在 $[a,b]$ 上至多有 $M-1$ 个零点；一个 $M$ 维子空间是 Haar 子空间，当且仅当它由某个连续 Tchebychev 系统张成。单项式、频率严格递增的指数函数与平移高斯函数都是正向定向的例子，完全 Chebyshev 系统亦然。若 $P$ 与 $N$ 分别是非零组合的非变号零点集与变号零点集，则 $abs(P) + 2 abs(N) <= M - 1$。

Karlin–Studden 的非负插值定理断言：若 $phi$ 为 $[a,b]$ 上 $M$ 阶连续 Tchebychev 系统，$T' subset (a,b)$ 有限且 $2 abs(T') + 1 <= M$，则存在系数 $c$，使 $q = sum_m c_m phi_m$ 在 $[a,b]$ 上非负，且 $q(t) = 0$ 当且仅当 $t in T'$；其证明对节点作归纳，用配置矩阵的非退化性逐步解出插值条件。开区间条件不可省略：在 $[0,1]$ 上取 $M=3$ 的正向定向系统 $(1, x^2(1-x^2), x^2 - 3x/4)$，相应的结论在节点取于端点时失效。对 $epsilon$-分离的有限集 $T'$（$abs(T') <= K$）与 $[a,b]$ 上有界的函数 $F'$，当 $M >= 2K+2$ 为偶数时，正向定向的 $T$-系统可与 $F'$ 组成 $T^*_(K,epsilon)$-系统，使某个线性组合在 $[a,b]$ 上控制 $F'$，且其零点集恰为 $T'$。

最后转向稀疏恢复。序列 $c$ 的 $ell^0$-基数是其支集的势，无穷支集取 $infinity$。对 $M subset iota$，$d_M$ 表示把 $M$ 之外坐标置零所得的坐标限制，则 $norm(d_M)_1 + norm(d_(M^c))_1 = norm(d)_1$。任一有界线性算子 $theta$ 作用于 $ell^1(iota)$ 时满足 $theta(a) = sum_i a_i theta(e_i)$，级数无条件收敛；反之，范数有界的族给出合成算子，逐点 $ell^1$-可和的泛函族给出分析算子。

#theorem[零空间性质刻画][称线性映射 $theta$ 具有 $k$ 阶零空间性质，若每个非零核向量 $d$ 与每个满足 $abs(M) <= k$ 的 $M$ 都满足 $norm(d_M)_1 < norm(d)_1 / 2$。则 $theta$ 具有 $k$ 阶零空间性质，当且仅当每个 $k$-稀疏的 $c$ 都是方程 $theta d = theta c$ 的唯一 $ell^1$-极小解。]

#proof[必要性：把任一其他解写成 $c$ 与一个核向量之和，用限制范数不等式比较两者；充分性则反向构造，若核向量违反不等式，即可造出范数更小的解。]

该刻画是精确的：存在具有非平凡核的满射合成算子，满足 $3$ 阶零空间性质，却在 $4$ 阶失效。
