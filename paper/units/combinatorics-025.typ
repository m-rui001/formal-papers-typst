== 布尔函数的傅里叶分析、代数次数与复杂度度量

设 $iota$ 为有限指标集，布尔超立方体 $Omega_iota = lr(\{0,1\})^iota$ 上取均匀分布。对布尔函数 $f : Omega_iota -> lr(\{0,1\})$，记其符号编码为 $sigma(f(x)) = (-1)^(f(x))$，并定义 Walsh–Fourier 系数
$ hat(f)(S) = bb(E)_x [ sigma(f(x)) (-1)^(sum_(i in S) x_i) ], quad S subset iota. $
除均匀情形外，还考虑循环群 $bb(Z)/2^n bb(Z)$ 上的归一化循环 Fourier 系数 $bb(E)_z [ f(z) e^(2 pi i j z / 2^n) ]$，以及 $p$-偏置测度 $mu_p$ 下由单坐标函数张量积得到的正交基与相应的 $p$-偏置 Fourier 系数。

#definition[傅里叶不变量][
支集 $op("supp")(f) = lr(\{ S subset iota : hat(f)(S) != 0 \})$ 的基数记作 $k(f)$；其余不变量为谱范数 $norm(hat(f))_1 = sum_S abs(hat(f)(S))$、布尔权重 $delta(f) = bb(P)_x [f(x) = 1]$、阈值谱 $cal(S)_t(f) = lr(\{ S : abs(hat(f)(S)) >= 1/t \})$、Fourier 秩 $r(f) = op("dim")_(bb(F)_2) op("span")(op("supp")(f))$，以及代数次数 $op("deg")_(bb(F)_2)(f)$，即表示 $f$ 的唯一多线性 $bb(F)_2$-多项式的次数。若所有系数的绝对值相等，则称 $f$ 为 bent 函数。
]

#theorem[稀疏函数的粒度与次数界][
若 $k(f) >= 2$，则每个非零系数满足 $abs(hat(f)(S)) >= 2^(1 - floor(op("log")_2 k(f))) >= 2/k(f)$，并且 $2^(op("deg")_(bb(F)_2)(f)) <= k(f)$。此外恒有 $norm(hat(f))_1 <= 3 sqrt(k(f) delta(f))$。
]
#proof[证明利用 Walsh 特征的正交性、Parseval 恒等式以及多线性表示的唯一性；代数次数界由 Zhegalkin 系数在支集所张成空间上的取值限制得到。]

#theorem[Chang 引理与一阶 Fourier 增长][
对任意 $t > 0$，有 $op("dim")(cal(S)_t(f)) <= 8 t^2 delta(f)^2 op("ln")(1/delta(f))$。又对任意 $bb(F)_2$-线性无关的指标族 $cal(B)$，有
$ sum_(S in cal(B)) abs(hat(f)(S)) <= 4 op("deg")_(bb(F)_2)(f), quad sum_(S in cal(B)) abs(hat(f)(S)) <= 32 delta(f) op("deg")_(bb(F)_2)(f). $
]
#proof[先对阈值谱中的线性无关指标族作归纳，再用一阶系数的 $ell^1$ 界控制各层能量；加权形式在归纳中保留权重 $delta(f)$。]

#theorem[bent 函数的构造与次数界][
对每个 $m in bb(N)$，在 $bb(F)_2^(2m)$ 上存在 bent 函数；bent 函数的 Walsh–Hadamard 对偶仍是 bent 函数，且 bent 性在扩展仿射等价下保持不变。若 $n >= 4$，则 $bb(F)_2^n$ 上的 bent 函数满足 $op("deg")_(bb(F)_2)(f) <= n/2$。
]
#proof[存在性由二次内积函数按直和递推以及四重拼接的对偶判据给出，次数界则由谱平坦性与代数次数的系数刻画推出。]

#theorem[敏感度、块敏感度与证书复杂度][
记 $s(f)$、$"bs"(f)$、$C(f)$ 分别为敏感度、块敏感度与证书复杂度，$op("deg")(f)$ 为实多项式次数，则
$ sqrt(op("deg")(f)) <= s(f) <= "bs"(f) <= C(f), quad "bs"(f) <= op("deg")(f)^2. $
]
#proof[敏感度对次数的下界经 Gotsman–Linial 变换化为超立方体诱导子图的最大度下界；块敏感度对次数的平方界由低次多项式在块翻转下的限制论证得到，证书复杂度界则由敏感块族与证书必相交这一组合事实推出。]

#theorem[$p$-偏置超收缩性与 FKN 定理][
设 $p in (0,1)$。当 $rho^2 <= p(1-p)/4$ 时噪声算子 $T_rho$ 满足 $(2,4)$-超收缩不等式。存在只依赖于 $p$ 的常数 $C(p)$，使得若集合族 $cal(F)$ 的示性函数的高阶 $p$-偏置 Fourier 尾权重 $bb(W)_p^(>=2)$ 不超过 $epsilon$，则 $cal(F)$ 与某个由至多 $C(p)$ 个坐标决定的集合族在 $mu_p$ 下的对称差被 $epsilon$ 的常数倍控制；对上闭族有相应的加强。
]
#proof[两点情形的四阶矩不等式经张量化得到超收缩性，再结合低次坐标影响界与对数测度比较不等式。]

#corollary[期望阈值与临界概率][
对非平凡上闭族 $cal(F) subset cal(P)(X)$，记 $q(cal(F))$、$q_f(cal(F))$ 为其期望阈值与分数期望阈值，$p_c(cal(F))$ 为临界概率，$ell_0(cal(F))$ 为极小元的最大基数，则
$ q(cal(F)) <= q_f(cal(F)) <= p_c(cal(F)) <= 8 q(cal(F)) op("log")_2 (2 ell_0(cal(F))). $
]
#proof[上界由极小元上覆盖代价的极小化与二阶矩论证给出；对数因子在赠券收集族上是紧的。]

在代数一侧，$Omega_k$ 上的函数可唯一展开为多线性 Lagrange 插值多项式，由此定义 $alpha$-近似次数 $op("deg")_alpha(f)$，即在 $Omega_k$ 上逐点误差不超过 $alpha$ 的多项式的最小次数。线性规划对偶表明：$d + 1 <= op("deg")_alpha(f)$ 当且仅当存在 $psi : Omega_k -> bb(R)$，$sum_z abs(psi(z)) = 1$，使 $psi$ 与每个次数不超过 $d$ 的多项式的相关不超过 $alpha$，而与 $f$ 的相关超过 $alpha$。Walsh 多项式 $product_(j in T)(1 - 2 X_j)$ 把这一概念与 Fourier 次数联系起来。

一阶 Fourier $ell^1$-范数在符号单调的 $lr(\{1,-1\})$ 值函数上等于总影响；奇数元多数函数的第三层范数的阶为 $n^(3/2)$。

在公式一侧，由约束字典生成的 CSP 类统一了 $k$-CNF 与单调 $k$-CNF：$d$ 个变量上恰含 $k$ 个文字的简单子句有 $2^k binom(d,k)$ 个，大小不超过 $k$ 的单调子句有 $sum_(i=0)^k binom(d,i)$ 个，故这两类中严格递增链的长度分别不超过 $2^k binom(d,k)$ 与 $sum_(i=0)^k binom(d,i)$。DNF 公式可删去矛盾项并把每一项填充到统一宽度。

每个布尔函数唯一地分解为定义在其本质变量集上的非退化函数。canalizing 深度不超过本质变量的个数；逐层剥去第一层 canalizing 变量使深度减少该层的大小，而层数不超过深度。

最后，在 $bb(Z)/2^n bb(Z)$ 上由二进展开诱导的奇偶符号在每个非零频率处的循环 Fourier 系数不超过 $ (2/sqrt(2+sqrt(2))) (sqrt(2+sqrt(2))/2)^n $，因而它是循环正则的；Walsh 特征到循环 Fourier 基的换基矩阵的每列 $ell^1$-范数不超过 $((1+sqrt(3))/2)^n$。
