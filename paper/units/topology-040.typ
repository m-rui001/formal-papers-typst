== 度量空间的双 Lipschitz 映射、倍增维数与 Gromov–Hausdorff 距离

设 $X, Y$ 为伪度量空间，距离分别记作 $d$ 与 $d'$。映射 $f : X -> Y$ 在子集 $S subset X$ 上称为 $K$-抗 Lipschitz 的，若对任意 $x, y in S$ 都有 $d(x, y) <= K d'(f(x), f(y))$。

#definition[双 Lipschitz 映射与畸变][设 $K_1, K_2 >= 0$。映射 $f : X -> Y$ 称为 $(K_1, K_2)$-双 Lipschitz 的，若它既是全局 $K_1$-抗 Lipschitz 的，又是全局 $K_2$-Lipschitz 的；限制在子集上时要求相应的不等式仅对该子集内的点成立。若存在 $c > 0$ 与 $D >= 1$，使对一切 $x, y in X$ 有 $c d(x, y) <= d'(f(x), f(y)) <= D c d(x, y)$，则称 $f$ 的双 Lipschitz 畸变不超过 $D$。]

这两类条件对复合、取逆、限制到子集以及延拓到闭包都封闭：若 $f$ 在 $S$ 上双 Lipschitz 且在 $overline(S)$ 上连续，则它以同样的常数在 $overline(S)$ 上双 Lipschitz；从度量空间出发的全局双 Lipschitz 映射必为拓扑嵌入。实直线上的情形可由中值定理读出：若 $f : bb(R) -> bb(R)$ 处处可微且 $0 < m <= f'(x) <= M$，则 $f$ 是 $(m^(-1), M)$-双 Lipschitz 的。畸变为 $1$ 的映射不必是等距映射，而平方映射在 $bb(R)$ 上没有任何有限畸变。

#theorem[Aharoni 嵌入定理][每个可分伪度量空间 $X$ 都存在到正锥 $c_0^+ = lr(\{ g in "C"_0(bb(N), bb(R)) | forall n, 0 <= g(n) \})$ 的 $(10, 1)$-双 Lipschitz 映射。特别地，每个可分度量空间可一致嵌入 $"C"_0(bb(N), bb(R))$。]

#proof[沿一个稠密序列逐尺度取 $2^(-k)$-网，构造取值非负、逐坐标 $1$-Lipschitz 的坐标函数，并按 $bb(Z) times bb(N)$ 编号。这些坐标在无穷远处消失，因而给出 $"C"_0$ 中的点；网的分离性与覆盖性分别给出距离的下界与上界。]

可分性不可去掉：不可分的伪度量空间，特别是赋予离散 $0$-$1$ 度量的不可数集，不存在到 $"C"_0(bb(N), bb(R))$ 的双 Lipschitz 映射。

#definition[倍增空间与 Assouad 维数][伪度量空间 $X$ 称为以常数 $N$ 倍增，若每个正半径闭球都可被至多 $N$ 个半半径闭球覆盖；存在这样的 $N$ 时称 $X$ 为倍增空间。子集 $A subset X$ 称为 $(C, s)$-Assouad 齐次的，若对任意 $x in A$ 与 $0 < r <= R$，集合 $A inter overline(B)(x, R)$ 的尺度 $r$ 外部覆盖数不超过 $C (R / r)^s$。Assouad 维数 $"dim"_A (A)$ 是使 $A$ 为 $(C, s)$-Assouad 齐次的那些指数 $s$ 的下确界；用内部覆盖数的幂律指数类似地定义上盒计数维数 $overline("dim")_"B" (A)$。]

#theorem[Assouad 定理][伪度量空间 $X$ 是倍增空间当且仅当 $"dim"_A (X) < infinity$。更精确地，若 $X$ 以 $N$ 倍增，令 $M = max(N, 2)$，则 $X$ 是 $(M, op("log") M / op("log") 2)$-Assouad 齐次的。]

#proof[把闭球反复二分为半半径闭球并作归纳，即得任意尺度比下覆盖数的幂律上界；反向则取 $r = R$ 的特殊情形，再用覆盖数与填充数的比较得到以某个常数倍增。]

倍增性对子空间、有限乘积以及雪球变换 $d |-> d^alpha$（$0 < alpha <= 1$）封闭；完备的倍增度量空间是适当的，即闭球皆紧。有界集满足 $overline("dim")_"B" (A) <= "dim"_A (A)$，两个维数都在双 Lipschitz 映射下不变，在取闭包下不变，并在雪球变换下按 $alpha^(-1)$ 伸缩。实直线是 $(2, 1)$-Assouad 齐次的，$"dim"_A ([0, 1]) = 1$；有界实数列空间 $"ell"^infinity(bb(N))$ 含有无穷多个两两相距 $1$ 的点，因而不是倍增空间，其 Assouad 维数为无穷。在有界倍增度量空间的 Borel 子集上存在分层的二进立方体分解：每一层由有限个分离的中心网给出，同层立方体划分该集合，不同层的立方体或不相交或层层包含。

#definition[度量对应与 Gromov–Hausdorff 距离][关系 $R subset X times Y$ 称为度量对应，若每个 $x in X$ 与某个 $y in Y$ 相关，且每个 $y in Y$ 与某个 $x in X$ 相关。其畸变为 $op("dis")(R) = sup_(p in R, q in R) abs(d(p_1, q_1) - d'(p_2, q_2))$，对应 Gromov–Hausdorff 距离为 $d_"GH"^"corr" (X, Y) = 1/2 inf_R op("dis")(R)$，其中下确界取遍一切度量对应。]

#theorem[Kalton–Ostrovskii 恒等式][对任意伪度量空间 $X, Y$，$d_"GH"^"corr" (X, Y)$ 与用映射对的畸变定义的 Kalton–Ostrovskii 距离相等；它在任意空间上对称并满足三角不等式。在非空紧度量空间上，它与由等距嵌入及像的 Hausdorff 距离定义的 Gromov–Hausdorff 距离一致。]

#proof[由映射对构造其图上的对应，再由对应选取近似逆映射对，两步都只损失可忽略的畸变。紧情形下，Hausdorff 距离接近的像给出由接近点对组成的对应，反向则把对应实现在乘积空间的一个子集上。]

由此得到闭包不变性：一个子集与其闭包的 Gromov–Hausdorff 距离为零；直径之差给出距离的下界；$[0, 1]$ 与 $[1, 2]$ 距离为零，而 $[0, 1]$ 与 $[0, 2]$ 的距离严格为正。

最后记下几类相关的结构。超凸度量空间，即任意两两相交的闭球族都有公共点的空间，其度量正规系数恒为 $1/2$，实直线与有限维 $"ell"^infinity$ 空间都是超凸的；Maluta 定理断言 Banach 正规系数小于 $1$ 的实 Banach 空间是自反的。Lebesgue 空间是每个连续实值函数都一致连续的空间，Toader 的刻画表明这等价于每个项两两不同的伪 Cauchy 序列都有聚点。有限伪度量空间的每个非空子集都是 $(k + 1)$-Lipschitz 收缩核，其中 $k$ 是补集的基数，这一界在等距于直线上 $k + 2$ 个点的空间上是精确的。Gromov $delta$-双曲性等价于四点距离和不等式，且只需在一个基点处验证；实直线是 $0$-双曲的，欧氏平面则不是。$C^*$-代数值的度量取范数后给出通常的度量，其收敛性、Cauchy 性与完备性都与诱导的实值度量一致。
