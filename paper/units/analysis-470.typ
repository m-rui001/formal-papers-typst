== 布尔函数分析

设 $iota$ 为有限指标集，记 $Omega_iota = lr(\{ 0,1 \})^iota$，其上赋均匀概率测度。对 $S subset iota$ 令 $chi_S(x) = product_(i in S) sigma(x_i)$，其中 $sigma(0) = 1$，$sigma(1) = -1$。

#definition[Walsh–Fourier 演算][对 $f : Omega_iota -> bb(R)$ 置 $hat(f)(S) = bb(E)_x [f(x) chi_S(x)]$。特征族 $lr(\{ chi_S | S subset iota \})$ 是 $bb(R)^(Omega_iota)$ 的一组基，因而有反演公式 $f(x) = sum_(S subset iota) hat(f)(S) chi_S(x)$ 与 Plancherel 恒等式 $chevron.l f, g chevron.r = sum_S hat(f)(S) hat(g)(S)$。]

齐次第 $k$ 层投影 $f^(=k)$ 与权重 $W^k[f]$ 给出 $bb(E)[f^2] = sum_k W^k[f]$。离散导数 $D_i$ 把 $chi_S$ 乘以 $bb(1)_(i in S)$，坐标期望 $E_i$ 消去含 $i$ 的项。置 $"Inf"_i[f] = bb(E)[(D_i f)^2]$ 与 $I[f] = sum_i "Inf"_i[f]$，则 $"Var"[f] <= I[f]$，且等号成立当且仅当 $f$ 的 Fourier 次数不超过 $1$。卷积满足 $hat(f * g)(S) = hat(f)(S) hat(g)(S)$，逐点乘积的系数由对称差给出；复值情形只需把内积换成带共轭的形式。

对 $rho in bb(R)$，噪声算子 $T_rho f = sum_S rho^(abs(S)) hat(f)(S) chi_S$ 等价于乘积核 $K_rho(x,y) = product_i (1 + rho sigma(x_i) sigma(y_i))/2$ 的作用。它满足 $T_(rho_1) T_(rho_2) = T_(rho_1 rho_2)$，$T_(-1) f(x) = f(bar(x))$，与 $E_i$ 交换，与 $D_i$ 交换并带因子 $rho$；当 $abs(rho) <= 1$ 时它保正，并在每个 $L^p$ 上压缩。

#theorem[Bonami–Beckner 超压缩性][设 $1 < p <= q$。对一切 $f : Omega_iota -> bb(R)$ 有 $norm(T_rho f)_q <= norm(f)_p$ 当且仅当 $abs(rho) <= sqrt((p-1)/(q-1))$。]

#proof[先证两点情形，即 Gross 的两点不等式，再沿坐标张量化；超过阈值的反例由单坐标函数的张量幂给出。]

复参数情形类似：当 $1 <= p <= 2 <= q$ 时，$T_(i t)$ 为 $L^p -> L^q$ 压缩当且仅当 $abs(t) <= min(sqrt(p-1), 1/sqrt(q-1))$，Weissler 的二阶判据给出复参数情形的必要条件。特别地，次数不超过 $d$ 的 $f$ 满足 $norm(f)_q <= (q-1)^(d/2) norm(f)_2$（$q >= 2$）与 $norm(f)_2 <= 3^d norm(f)_1$。Figiel 的 Rademacher 投影不等式给出 $norm(f^(=l))_infinity <= k^l / l! norm(f)_infinity$（$f$ 的次数不超过 $k$），以及 $d <= k$ 时 $norm(f^(<=d))_infinity <= e k^d norm(f)_infinity$。与多线性扩张的极值原理及极化恒等式相结合，得到齐次第 $k$ 层的 Bohnenblust–Hille 不等式
$ (sum_(abs(S)=k) abs(hat(f)(S))^(2k/(k+1)))^((k+1)/(2k)) <= (sqrt(3))^(k-1) k^k norm(f^(=k))_infinity $
并由此得到与维数无关的次数 $d$ 情形的常数上界，指数 $2d/(d+1)$ 是最优的。初等对称 chaos $e_(n,d) = binom(n,d)^(-1/2) sum_(abs(S)=d) chi_S$ 满足三项递推，并随 $n -> infinity$ 在每个 $L^p$ 中收敛到 Hermite 多项式 $h_d$；由此得到最优超压缩常数的根尺度极限 $C_(2,q)(d)^(1/d) -> sqrt(q-1)$。

在有限 $bb(F)_2$-向量空间 $G$ 上，归一化自相关 $C_f(alpha) = abs(G)^(-1) sum_x sigma(f(x) + f(x+alpha))$ 与 Walsh 变换 $W_f$ 满足 Wiener–Khintchine 恒等式 $W_f(alpha)^2 = hat(C_f)(alpha)$；一阶与限制形式的 Poisson 求和公式把子空间上的谱和与对偶子空间上的自相关和联系起来。称 $f$ 为 bent 函数，若对一切 $alpha$ 有 $abs(W_f(alpha)) = 2^(-abs(iota)/2)$；这等价于 $C_f(u) = 0$ 对一切非零 $u$ 成立，而 bent 函数存在当且仅当变量个数为偶数。传播特征与弹性分别由 $C_f$ 与 $W_f$ 的消失刻画。

对单位 $L^2$ 范数的 $f$，权重 $hat(f)(S)^2$ 构成概率分布，其 Shannon 熵 $H(hat(f)^2)$ 与最小熵 $H_infinity(hat(f)^2)$ 满足 $H_infinity <= H$。Fourier 熵–影响猜想断言存在绝对常数 $C$ 使 $H(hat(f)^2) <= C I[f]$ 对一切布尔值函数成立；它推出最小熵版本，并在次数不超过 $1$ 与 junta 情形无条件成立。

在矩阵空间 $M_(n times ell)(bb(F)_2)$ 上，秩 $1$ 矩阵恰为非零外积 $u times.o v$，且分解唯一。沿秩 $1$ 特征作第 $1$ 层投影 $P_(=1) f$，总有 $bb(E)[(P_(=1) f)^2] <= bb(E)[f^2]$。

#theorem[Khot–Minzer–Safra 双线性超压缩不等式][若 $f$ 是基不变的 $(1,eta)$-伪随机布尔函数，$eta >= 0$，则 $bb(E)[(P_(=1) f)^2] <= 5 eta^(1/2) bb(E)[f]$。]

#proof[把四阶矩按平衡四元组分解，得 $bb(E)[(P_(=1) f)^4] <= 9 y^2 + 2 eta^2 y$，其中 $y = bb(E)[(P_(=1) f)^2]$；再与两步 Cauchy–Schwarz 不等式 $y^4 <= bb(E)[f]^3 bb(E)[(P_(=1) f)^4]$ 联立即可。]

Kahn–Kalai–Linial 定理断言存在绝对常数 $c > 0$，使每个非恒定的布尔值函数 $f$ 满足 $max_i "Inf"_i[f] >= c "Var"[f] log abs(iota)/abs(iota)$；其平方影响形式及由它推出的边等周不等式同样成立，证明思路是用超压缩性控制高次 Fourier 层的能量，再与总影响相平衡。

Eldan–Gross 与 Talagrand 的敏感性不等式给出 $bb(E)[sqrt("sens"_f)] >= c "Var"[f]$ 以及到单调函数距离的估计 $epsilon(f) <= c bb(E)[sqrt("sens"^-_f)]$，其中 $c$ 为绝对常数；单侧与有向的版本分别借助单侧敏感坐标集与坐标排序算子。FKN 定理断言布尔值函数 $f$ 存在常数或带符号的独裁函数 $h$ 使 $bb(E)[(f-h)^2] <= 600 bb(E)[(f-f^(<=1))^2]$；Friedgut 的 junta 逼近定理则给出由总影响控制大小的坐标集，使其上的 junta 与 $f$ 的不一致概率任意小。

#example[奇数多数函数][$"Maj"_(2k+1)$ 平衡，且每个坐标影响为 $binom(2k,k)/2^(2k)$，故 $I["Maj"_(2k+1)] = (2k+1) binom(2k,k)/2^(2k) = Theta(sqrt(2k+1))$。]
