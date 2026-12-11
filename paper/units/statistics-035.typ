== 时间序列的混合性、极限定理与统计推断

设 $(Omega, cal(F), P)$ 为概率空间，$X = (X_t)_(t in bb(Z))$ 为实值双边随机过程。若每个坐标可测，且整数平移后的过程与原过程同分布，则称 $X$ 严格平稳。记 $cal(F)_k$ 为由 $X_i$（$i <= k$）生成的过去 $sigma$-代数，$cal(F)_(-infinity)$ 为其交，称为远过去尾 $sigma$-代数。若 $V$ 严格平稳、$V_0 in L^1(P)$，且 $bb(E)[V_0 | cal(F)_(-infinity)] = mu_V$ 几乎处处成立，则平移不变性给出 $bb(E)[V_k | cal(F)_(-infinity)] = mu_V$；沿递减滤子的条件期望在 $L^2$ 中收敛到尾条件期望，由此得到按过去 $sigma$-代数分层的加权平均依 $L^1$ 收敛于 $mu_V$ 的大数定律。

称 $epsilon = (epsilon_t)_(t in bb(Z))$ 为方差 $sigma^2$ 的弱白噪声，若每个坐标属于 $L^2(P)$、均值为零、方差恒为 $sigma^2$，且不同坐标的协方差为零。弱白噪声必为弱平稳，自协方差序列绝对可和，长程方差恰为 $sigma^2$，有限个带时滞的线性组合彼此正交。过差分过程 $X_t = epsilon_t - epsilon_(t-1)$ 弱平稳而长程方差为零，移动平均过程 $X_t = epsilon_t + epsilon_(t-1)$ 则不是弱白噪声。

#definition[最大相关系数与 $rho$-混合][设 $cal(A), cal(B)$ 为 $cal(F)$ 的子 $sigma$-代数，定义
  $ rho(cal(A), cal(B)) = sup lr(\{ abs(bb(E)[f g]) / (norm(f)_(L^2) norm(g)_(L^2)) | f in L^2(cal(A)), g in L^2(cal(B)), bb(E) f = bb(E) g = 0 \}) $.
  对过程 $X$，令 $rho_X(k) = sup_(t in bb(Z)) rho(cal(F)_t, cal(F)^(t+k))$，其中 $cal(F)^(t+k)$ 为由 $X_i$（$i >= t+k$）生成的未来 $sigma$-代数；$rho_X(k) -> 0$ 时称 $X$ 为 $rho$-混合的。]

最大相关系数介于 $0$ 与 $1$ 之间，关于两个 $sigma$-代数对称，并随它们的粗化或细化单调；它为零当且仅当二者独立，且以四倍控制强混合系数。系数 $rho_X(k)$ 关于滞后单调不增，在逐坐标可测变换下不增，并有协方差不等式：若 $f in L^2(cal(A))$，$g in L^2(cal(B))$，则 $abs("Cov"_P(f, g)) <= rho(cal(A), cal(B)) sqrt("Var"_P(f)) sqrt("Var"_P(g))$。

#theorem[方差慢变性与中心极限定理][设 $X$ 严格平稳、$X_0 in L^2(P)$，记 $S_n = sum_(i=1)^n X_i$，$sigma_n^2 = "Var"_P(S_n)$。若 $X$ 为 $rho$-混合且 $sigma_n^2 -> infinity$，则 $h(x) = sigma_(floor(x))^2 / x$ 在 $+infinity$ 处慢变；若进一步 $X$ 中心化且平方族一致可积，则 $S_n / sigma_n$ 依分布收敛于标准正态分布。]

#proof[把部分和切成 $k$ 段长为 $m$、间隙为 $p$ 的块。最大相关不等式给出分离块方差的近似 $abs("Var"_P(B_(k,m,p)) - k sigma_m^2) <= k(k-1) rho_X(p+1) sigma_m^2$，特征函数相应地分解为各块特征函数之积，误差同样由 $rho_X(p+1)$ 控制。再令块数与间隙趋于无穷，并用标准差的次可加性与方差的慢变性替换块长。]

二次型的大数定律依赖矩阵的 Schur 掩码分解：带宽为 $q$ 的 Fejér 型掩码 $M_q (i, j) = max(1 - abs(i - j) / q, 0)$ 与矩阵作 Hadamard 乘积是算子范数压缩，严格下三角掩码则满足对数型算子范数界。

#theorem[二次型的大数定律][设 $X$ 严格平稳且二阶矩有限，$bb(E)[X_0 | cal(F)_(-infinity)] = 0$ 几乎处处成立，且对一切 $k$ 有 $bb(E)[X_0 X_k | cal(F)_(-infinity)] = bb(E)[X_0 X_k]$ 几乎处处成立。若实矩阵列 $A_n$ 的算子范数满足 $norm(A_n) <= 1$，则中心化二次型 $frac(1, n)(sum_(i,j < n) A_n (i, j) X_i X_j - bb(E) sum_(i,j<n) A_n (i, j) X_i X_j)$ 依 $L^1(P)$、从而依概率收敛于 $0$。]

#proof[将 $A_n$ 分解为块对角部分与严格下三角部分：前者由掩码的压缩性与平稳性化为自协方差的有限和，后者由对数型算子范数界与偏移后的条件期望正交性控制交叉项。]

$S$-混合用一族可测的逼近块过程刻画：若 $X_t$ 为 $Upsilon_t^((m))$ 的 $L^2$ 极限，逼近误差由趋于零的 $gamma_m$ 控制，且相距足够远的两块逼近向量渐近独立，误差由 $delta_m$ 控制，则称 $X$ 为 $S$-混合的。对独立同分布的中心化 $L^2$ 新息与 $abs(phi) < 1$，因果一阶自回归过程 $X_t = sum_(k >= 0) phi^k epsilon_(t-k)$ 几乎处处绝对收敛并严格平稳，截断误差为 $bb(E)[(X_t - Upsilon_t^((m)))^2] = phi^(2(m+1)) "Var"(epsilon_0) / (1 - phi^2)$，因而满足 $S$-混合且尾速率超多项式衰减。时间上恒定的非退化随机变量则严格平稳而不满足 $S$-混合。

#theorem[经验分布函数的四阶矩界与紧性][设 $X$ 严格平稳且 $S$-混合，$X_0$ 的分布函数 $F$ 满足 $theta$-Hölder 条件，混合指数 $A > 4$。记 $F_n(x) = frac(1, n) sum_(t=1)^n 1_(X_t <= x)$ 与 $D_n = sup_(x in bb(R)) abs(F_n(x) - F(x))$，则存在与 $n$ 无关的 $M$ 使 $bb(E)[(sqrt(n) D_n)^4] <= M$，从而 $sqrt(n) D_n$ 依概率有界。]

#proof[先对概率质量至少为 $(4n)^(-1)$ 的竖直带建立一致的四阶矩界，非对角项由两块的渐近独立性与 Hölder 正则性吸收；再用左射线与二进分位数的链式分解把任意区间化为可数多个竖直带。]

对因果线性过程，设 $X_t = sum_(j=0)^infinity psi_j Z_(t-j)$，新息独立同分布、均值为零、四阶矩有限，且 $sum_(j >= 0) abs(psi_j) < infinity$。记 $hat(gamma)_N(h) = frac(1, N) sum_(t=1)^(N-h) (X_t - bar(X))(X_(t+h) - bar(X))$ 与 $hat(rho)_N(h) = hat(gamma)_N(h) / hat(gamma)_N(0)$，则 $hat(gamma)_N(h)$ 均方相合且依概率相合，$hat(rho)_N(h)$ 在 $gamma(0) > 0$ 时依概率相合。

#theorem[样本自协方差与样本自相关的中心极限定理][在上述假设下，对每个固定的 $K$，$sqrt(N)(hat(gamma)_N(h) - gamma(h))_(0 <= h <= K)$ 依分布收敛于正态向量，其协方差矩阵由 Bartlett 公式给出且半正定；若 $gamma(0) > 0$，则 $sqrt(N)(hat(rho)_N(h) - rho(h))_(1 <= h <= K)$ 依分布收敛于 $J W J^top$，其中 $W$ 为自协方差的极限协方差，$J$ 为自相关变换的 Jacobi 矩阵。]

#proof[用四阶矩的有限样本方差界与对截断阶数一致的 $L^2$ 尾界，把样本自协方差化为有限阶滑动平均的滞后乘积和，再计算特征函数；自相关的结论由 Jacobi 矩阵的合同恒等式得到。]

在系统辨识方面，设 $y_t = Theta_* x_t + w_t$，$norm(w_t)_infinity <= w_max$。集员不确定集 $cal(S)_T = inter.big_(t < T) lr(\{ Theta | norm(y_t - Theta x_t)_infinity <= w_max \})$ 包含真参数，是凸集，并随观测期数单调缩小。若回归元有界并满足块鞅小球的激励条件，扰动各坐标满足线性边界访问条件，即落入距边界 $ell$ 邻域的概率至少为 $c_w ell$，则其直径以至少 $1 - delta$ 的概率不超过 $C sqrt((log T) / T)$ 型的量，$C$ 与 $T$ 无关；均匀分布与截断高斯分布的扰动都满足该条件。
