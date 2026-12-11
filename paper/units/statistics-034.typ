== 平稳序列的二阶结构、相依度量与中心极限定理

设 $(Omega, cal(F), mu)$ 为概率空间，$X = (X_t)_(t in bb(Z))$ 为实值离散时间随机过程。若每个 $X_t in L^2 (mu)$，其期望不随 $t$ 改变，且协方差只依赖时间差，则称 $X$ 弱平稳；此时称 $gamma_X (h) = "Cov"_mu (X_h, X_0)$ 为滞后 $h$ 的自协方差，而 $sum_(h in bb(Z)) gamma_X (h)$ 称为长期方差。对有限样本 $x_1, dots, x_n$，取样本自协方差 $hat(gamma)_n (h) = n^(-1) sum_(i - j = h) x_i x_j$；带宽为 $b$ 的 Bartlett 核估计量 $hat(Omega)_(n, b) = sum_(abs(h) <= b) (1 - abs(h)/(b+1)) hat(gamma)_n (h)$ 可写成重标度的窗口平方和，因而对任何样本恒非负。复化后的自协方差序列在加法群 $bb(Z)$ 上正定，由此得到谱表示。

#theorem[Herglotz 谱表示与长期方差][若 $X$ 弱平稳，则存在单位圆上的有限正测度 $nu$，使 $gamma_X (h) = integral e^(i h theta) dif nu (theta)$ 对一切 $h in bb(Z)$ 成立。若还有 $sum_(h in bb(Z)) abs(gamma_X (h)) < infinity$，则 $n^(-1) "Var"_mu (sum_(t=0)^(n-1) X_t) -> sum_(h in bb(Z)) gamma_X (h)$。]

#proof[正定性由协方差的 Gram 形式给出，Herglotz 定理随即给出谱测度；长期方差的极限由 Fejér 部分和的精确方差恒等式取 Cesàro 极限得到。]

相依结构可以用混合系数刻画。记 $cal(F)^t_(-infinity)$ 为由 $sigma(X_s)$（$s <= t$）生成的子 $sigma$-代数，$cal(F)^infinity_t$ 为由 $sigma(X_s)$（$s >= t$）生成的子 $sigma$-代数。

#definition[混合系数][对同一概率空间上的两个子 $sigma$-代数 $cal(A), cal(B)$，令 $alpha(cal(A), cal(B)) = sup_(A in cal(A), B in cal(B)) abs(mu(A inter B) - mu(A) mu(B))$，$phi(cal(A), cal(B)) = sup_(A in cal(A), B in cal(B), mu(A) > 0) abs(mu(A inter B) / mu(A) - mu(B))$，以及 $beta(cal(A), cal(B)) = frac(1, 2) d_("TV")(Delta_* mu, mu_(cal(A)) times.o mu_(cal(B)))$，其中 $Delta$ 为对角嵌入，$mu_(cal(A))$、$mu_(cal(B))$ 为限制在相应子 $sigma$-代数上的边缘测度。沿过程令 $alpha_X (k) = sup_(t in bb(Z)) alpha(cal(F)^t_(-infinity), cal(F)^infinity_(t+k))$，$phi_X (k)$ 与 $beta_X (k)$ 同理。]

在概率空间上恒有 $2 alpha <= phi <= 1$、$alpha <= 1/4$ 与 $alpha <= beta <= 1$；三个系数都关于两个变元对称，并关于子 $sigma$-代数的粗化单调。系数为零当且仅当两个子 $sigma$-代数独立。有限状态可逆惰性 Markov 链的强混合系数可用谱隙或瓶颈导通率给出几何上界。另一类相依结构是周期为 $T$ 的广义循环平稳过程：其均值与自相关在时间平移 $T$ 下不变，最小周期唯一且整除一切周期；Gladyshev 的多相提升表明，周期为 $T$ 的循环平稳过程恰好对应于 $T$ 维向量值弱平稳过程。

#theorem[Ibragimov–Davydov 协方差不等式][设 $U$ 关于 $cal(A)$ 可测，$V$ 关于 $cal(B)$ 可测。若 $abs(U) <= M_U$、$abs(V) <= M_V$ 几乎处处，则 $abs("Cov"_mu (U, V)) <= 4 alpha(cal(A), cal(B)) M_U M_V$；若 $U in L^1 (mu)$ 且 $V in L^(infinity)(mu)$，则 $abs("Cov"_mu (U, V)) <= 2 phi(cal(A), cal(B)) norm(U)_1 norm(V)_(infinity)$；若 $p > 2$ 且 $U, V in L^p (mu)$，则 $abs("Cov"_mu (U, V)) <= 10 alpha(cal(A), cal(B))^(1 - 2/p) norm(U)_p norm(V)_p$。]

#proof[对 $U$ 与 $V$ 作水平集截断，再用条件期望把截断后的协方差分解为两个混合偏差之和，最后对各段用 Hölder 不等式；对称情形取 $p = q$。]

#definition[因果线性过程与 $M_p$-混合][设 $(epsilon_t)_(t in bb(Z))$ 为零均值弱白噪声。给定单侧滤波器 $(psi_j)_(j in bb(N))$，称 $X_t = sum_(j=0)^infinity psi_j epsilon_(t-j)$ 为因果线性过程。若存在过程族 $(Psi^(m)_t)$ 与趋于零的确定性序列 $(rho_m)$，使 $norm(X_t - Psi^(m)_t)_(L^p) <= rho_m$，且相隔足够远的两组坐标相互独立，则称 $X$ 为 $M_p$-混合，速率 $rho_m$。]

当滤波器绝对可和时，$gamma_X (h) = sigma^2 sum_(k=0)^infinity psi_k psi_(k + abs(h))$；若 $sum_j j abs(psi_j) < infinity$，则 Beveridge–Nelson 分解表明 $n^(-1/2) sum_(t=1)^n X_t$ 与 $(sum_j psi_j) n^(-1/2) sum_(t=1)^n epsilon_t$ 的 $L^2$ 距离一致有界，余项均方趋于零。有理传递级数 $D(X) / C(X)$ 在 $C$ 的根全部落在单位圆外时具有指数衰减且绝对可和的脉冲响应，相应的自协方差 Toeplitz 矩阵严格正定。函数相依度量与 $L^p$-$m$-可逼近性给出类似的部分和方差界与经验协方差速率。

当二阶结构随时间变化时，可把整数轴按严格递增的断点分成若干段，要求每一段上过程局部联合平稳；均值在断点处发生跳跃的结构突变过程即为其例，而滑动窗口样本自协方差矩阵总是半正定的，在远离断点处具有无偏性。趋势平稳过程 $X = m + epsilon$ 的简单指数平滑滤波 $S_(t+1) = (1 - alpha) S_t + alpha X_t$（$0 < alpha < 1$）满足偏差恒等式与 Lipschitz 界，其噪声方差收敛到由几何衰减自协方差给出的渐近平滑方差。另一类无需混合的激励条件是块鞅小球条件：若过程关于滤子适应且每个长度为 $k$ 的块在每个方向上以概率 $p$ 超过阈值，则其经验 Gram 矩阵以高概率具有 Loewner 下界。

#theorem[相依序列的中心极限定理][设 $X$ 为中心化严格平稳实过程。若 $X_0 in L^(12)(mu)$ 且 $alpha_X (n) = O(n^(-5))$，或者 $X$ 为 $M_p$-混合（$p > 2$）且速率 $rho_m = O(m^(-A))$（$A > 1$），则只要长期方差 $nu^2 > 0$，就有 $n^(-1/2) sum_(t=1)^n X_t$ 依分布收敛于 $cal(N)(0, nu^2)$。]

#proof[两种情形都采用 Bernstein 的大块—小块分解：小块部分由混合系数控制为可忽略，大块部分借助特征函数耦合化为独立和，再分别用四阶矩界与 Lyapunov 判据完成。]

例如因果 AR(1) 过程 $X_t = sum_(k=0)^infinity phi^k epsilon_(t-k)$（$abs(phi) < 1$）是严格平稳的 $M_p$-混合过程，其自协方差为 $gamma_X (h) = phi^(abs(h)) sigma^2 / (1 - phi^2)$，因而满足上述中心极限定理。
