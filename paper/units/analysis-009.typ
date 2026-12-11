== 采样宽度、Gelfand 宽度与 Christoffel 函数

设 $D$ 为集合，$mu$ 为 $D$ 上的测度，$1 <= p <= infinity$，$F subset D -> bb(C)$ 为函数类。取节点 $x_1, dots, x_n in D$ 与重构函数 $phi_1, dots, phi_n in L_p (mu)$，线性采样算子把 $f$ 映为 $sum_(i=1)^n f(x_i) phi_i$，其最坏误差是 $sup_(f in F) norm(f - sum_(i=1)^n f(x_i) phi_i)_(L_p (mu))$。对赋范空间 $H$ 及连续线性嵌入 $J : H -> L_p (mu)$，第 $n$ 个 Gelfand 宽度取遍连续线性信息算子 $N : H -> bb(C)^n$ 的核上的最坏误差，第 $n$ 个逼近宽度（逼近数）取遍秩不超过 $n$ 的连续线性算子的最坏误差。

#definition[线性采样数][第 $n$ 个线性采样数是最坏采样误差对节点与重构函数取下确界所得的量，记作 $g_n^("lin")(F, L_p (mu))$；对赋范空间 $H$ 的闭单位球及其实现 $iota : H -> D -> bb(C)$，相应地记作 $g_n^("lin")(H, L_p (mu))$。]

#theorem[宽度的层次][对任意连续线性嵌入 $J$，有 $c_n(H, L_p (mu)) <= a_n(H, L_p (mu))$。若 $J$ 与某个实现几乎处处一致，且点值泛函在 $H$ 上连续，则当 $g_n^("lin")(H, L_p (mu))$ 有限时还有 $a_n(H, L_p (mu)) <= g_n^("lin")(H, L_p (mu))$。]

#proof[Gelfand 宽度可由取核上的信息算子达到，故不超过秩不超过 $n$ 的线性逼近的最坏误差。在后一情形下，把秩不超过 $n$ 的逼近算子换成在 $n$ 个节点上采样并作线性重构，即可得到所需估计。]

信息算子给出 $n$ 个线性泛函的值，任何使用连续线性信息的恢复算法（不必线性）都给出 Gelfand 宽度的上界；因而 Gelfand 宽度不超过线性采样宽度。

#definition[Christoffel 常数][对子空间 $V subset D -> bb(C)$，定义 $Lambda(V) = sup_(f in V, norm(f)_2 != 0) norm(f)_(L_infinity (mu)) / norm(f)_(L_2 (mu))$；以 $sup_(x in D) abs(f(x))$ 代替 $L_infinity (mu)$ 范数，得到强逐点版本 $Lambda_(sup)(V)$。]

#theorem[Christoffel 不等式][对每个 $f in V$ 有 $norm(f)_(L_infinity (mu)) <= Lambda(V) norm(f)_(L_2 (mu))$。若 $b_1, dots, b_n$ 是 $L_2 (mu)$-正交规范组，则 $Lambda(op("span") lr(\{ b_1, dots, b_n \}))^2 = norm(sum_(k=1)^n abs(b_k)^2)_(L_infinity (mu))$；在有限测度空间上还有 $n <= mu(D) Lambda(op("span") lr(\{ b_1, dots, b_n \}))^2$。对 $2 <= p <= infinity$，有 $norm(f)_p <= norm(f)_2^(2/p) norm(f)_infinity^(1 - 2/p)$。]

#proof[第一条由定义直接得到。正交规范组情形把 $f$ 展开为系数平方和为 $1$ 的线性组合，再用 Cauchy–Schwarz 不等式，并注意取到 $L_infinity (mu)$ 范数的方向可使等号成立。有限测度的下界由对 $sum_k abs(b_k)^2$ 积分得到，插值不等式是 Hölder 不等式的直接应用。]

#theorem[有界核再生核空间的采样宽度][设 $H$ 为 $D$ 上的标量再生核 Hilbert 空间，其再生核截面 $k_x$ 的范数有界，$P_X (x) = op("dist")(k_x, op("span") lr(\{ k_y | y in X \}))$ 为有限节点集 $X$ 的幂函数。则求值嵌入 $H -> ell_infinity (D)$ 的第 $m$ 个线性采样宽度等于 $inf_(abs(X) <= m) norm(P_X)_infinity$，而它的第 $n$ 个 Gelfand 宽度与逼近宽度都等于核平移集 $lr(\{ k_x | x in D \})$ 在 $H$ 中的第 $n$ 个 Kolmogorov 宽度。]

#proof[节点集 $X$ 上的核插值给出采样重构，其误差由幂函数控制；反向估计则把任意线性重构换成核张成空间上的正交投影。Gelfand 宽度与逼近宽度的等式由对偶性与 Hilbert 空间上 $c_n = a_n$ 得到，后者又等于第 $n$ 个奇异值。]

#example[子集宽度与 Kolmogorov 宽度的分离][设 $tau_m (S)$ 为仅用 $S$ 中至多 $m$ 个点的线性张成空间逼近 $S$ 的最坏误差。对 $bb(R)^2$ 中由两个标准基向量组成的集合 $A$，有 $d_1 (A) <= 1/sqrt(2) < 1 = tau_1 (A)$；一般地有 $d_m (S) <= tau_m (S)$。]

同一批结果还覆盖若干具体构造：二次加权空间 $C_(x^2)[0, infinity)$ 上的正线性算子收敛性由三个测试单项式决定；半轴上的二阶光滑模与 Peetre 泛函互相控制，并给出有界二阶导数函数的显式估计；一元 Taylor 多项式具有精确的 Lagrange 余项界，Wronskian 不为零的函数组可作同时多项式逼近；ReLU 激活的弧余弦核具有非负系数的幂级数，其 Gaussian 内积核的 Gram 矩阵半正定；由三角谐波生成的扩充完全 Chebyshev 组具有处处非零的 Wronskian；置换等变映射与注意力层在重排下保持协变，并可由加性耦合块的可逆链构造；闭集上满足凹模条件的函数可作带定量常数的光滑延拓。
