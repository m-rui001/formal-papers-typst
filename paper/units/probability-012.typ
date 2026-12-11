== 中心极限定理及其精化

弱收敛的论证以特征函数为枢纽。设 $E$ 为有限维实内积空间，沿任意可数生成的滤子，$E$ 上的概率测度弱收敛于 $mu$ 当且仅当其特征函数逐点收敛；当 $E = bb(R)^k$ 时，由 Cramér–Wold 装置只需检验一切线性组合的一维分布。特征函数对扰动稳定：若 $Y - X$ 可积，则 $abs(hat(mu)_Y(t) - hat(mu)_X(t)) <= norm(t) integral norm(Y - X) dif P$，$L^2$ 形式以二阶矩的平方根代替积分，故依概率收敛的误差项不影响极限。把它与双极限转移结合，许多具体情形可化归为独立和的经典定理。

#definition[Lindeberg 条件][设 $(X_(n j))_(j < k_n)$ 是概率空间 $(Omega_n, P_n)$ 上行内相互独立、均值为零的实随机变量三角阵。称它满足 Lindeberg 条件，若每个 $X_(n j)$ 平方可积，且对一切 $epsilon > 0$，
$ sum_(j < k_n) integral_(abs(X_(n j)) > epsilon) X_(n j)^2 dif P_n -> 0 quad (n -> infinity). $]

#theorem[Lindeberg–Feller 中心极限定理][若上述三角阵满足 Lindeberg 条件，且行二阶矩之和 $sum_(j < k_n) E[X_(n j)^2]$ 收敛于 $v >= 0$，则行和依分布收敛于 $cal(N)(0, v)$。]
#proof[在给定截断水平上用二阶 Taylor 余项比较 $exp(i t X_(n j))$ 与 $1 - frac(t^2, 2) X_(n j)^2$，Lindeberg 条件使尾部贡献一致地小，行和的特征函数遂趋于 $exp(-frac(t^2, 2) v)$，再由特征函数连续性定理得出结论。]

#theorem[Feller–Lévy–Lindeberg 等价][设行内相互独立、均值为零的平方可积三角阵的行二阶矩之和收敛于 $v$。则 Lindeberg 条件成立，当且仅当行和依分布收敛于 $cal(N)(0, v)$ 且行内最大方差 $max_(j < k_n) E[X_(n j)^2]$ 趋于零。]
#proof[充分性即上一定理。反向由特征函数的指数近似与确定性截断不等式得到：极限分布为高斯迫使 $sum_j integral_(abs(X_(n j)) > epsilon) X_(n j)^2$ 的平方平均部分消失，而最大方差趋于零排除单个大项。]

#theorem[鞅差阵中心极限定理][设 $(xi_(n j))_(j < k_n)$ 为平方可积的实鞅差阵。若 $max_(j < k_n) abs(xi_(n j))$ 依概率趋于零、可选二次变差 $sum_(j < k_n) xi_(n j)^2$ 依概率收敛于 $v$，且 $E[max_(j < k_n) xi_(n j)^2]$ 对 $n$ 一致有界，则行和依分布收敛于 $cal(N)(0, v)$。]
#proof[以可料停时截断后伸缩 McLeish–Brown 补偿指数过程，逐因子使用 $norm(exp(i u) - (1 + i u) exp(-frac(u^2, 2))) <= 2 abs(u)^3$，余项由最大项的渐近可忽略性与二次变差的收敛控制。]

对系数阵列 $a(n, k)$，令行生成多项式 $f_n(x) = sum_(k=0)^n a(n, k) x^k$，并记归一化系数 $p(n, k) = frac(a(n, k), f_n(1))$，其均值 $mu_n$ 与方差 $sigma_n^2$ 由 $f_n$ 在 $1$ 处的导数给出。

#theorem[Bender 局部极限定理][设 $f_n$ 最终为实根多项式、系数非负，且 $sigma_n^2 -> infinity$。则对 $k in bb(Z)$ 一致地有
$ sigma_n p(n, k) - phi(frac(k - mu_n, sigma_n)) -> 0, $
其中 $phi$ 为标准正态密度。]
#proof[实根性给出 Bernoulli 因子分解，于是 $sigma_n p(n, k)$ 由 $product_j psi_(p_j)(u \/ sigma_n) e^(-i k u)$ 在 $lr([-pi sigma_n, pi sigma_n])$ 上的 Fourier 反演表示；恒等式 $abs(psi_p(t))^2 = 1 - 2 p (1 - p) (1 - cos t)$ 提供全局 Gaussian 衰减，局部用三次累积量近似，三段估计合并即得一致界。]

取 $f_n(x) = (1 + x)^n$ 即得 de Moivre–Laplace 定理；对二项分布另有 Petrov 的非渐近局部极限定理，其误差为 $O(sigma^(-1))$，而多项分布的点质量有 $O(n^(-(r-1)/2))$ 的上界。

#theorem[一项 Edgeworth 展开][设独立同分布的实随机变量有有限三阶绝对矩，标准化和的分布函数为 $F_n$，共同分布的偏度为 $gamma_1$。若共同分布满足 Cramér 非格条件 $limsup_(t -> infinity) abs(hat(mu)(t)) < 1$，则
$ sup_z abs(F_n(z) - Phi(z) - frac(gamma_1, 6 sqrt(n)) (1 - z^2) phi(z)) = o(n^(-frac(1, 2))). $]
#proof[把 $n$ 重卷积的特征函数展开到 $n^(-frac(1, 2))$ 阶，用 Cramér 条件给出的谱隙控制远离原点部分的积分，再以 Esseen 型光滑不等式把特征函数的误差转成分布函数的一致误差。]

同一套特征函数与二次变差方法还给出：随机指标与更新过程停止的 Anscombe–Rényi 定理、完全随机化下有限总体的 Hájek 中心极限定理、平稳 $m$-相依序列的中心极限定理、联合可交换且联合离解阵列的中心极限定理、基于累积量的 Fréchet–Shohat 与 Soshnikov 定理、平稳高斯向量序列非线性泛函的中心极限定理、加权二进三角和的定量 Berry–Esseen 定理，以及带对数尾因子的对称稳定中心极限定理。
