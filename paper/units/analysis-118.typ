== 振荡积分、带限函数与傅里叶对偶

设 $E$ 为有限维实内积空间，其上的酉傅里叶变换记作 $cal(F)$。相位导数的符号与大小控制振荡积分的衰减。

#theorem[Van der Corput 振荡积分估计][
设 $a <= b$，$F : [a, b] -> bb(R)$。若 $F$ 可微，$F'$ 连续、处处非零且单调，则
$ abs(integral_a^b e^(i F(t)) dif t) <= C (inf_(t in [a, b]) abs(F'(t)))^(-1) $；
若 $F$ 二阶可微且在 $[a, b]$ 上 $F'' >= mu$ 或 $F'' <= -mu$，则该积分不超过 $C mu^(-1/2)$。更一般地，若 $F$ 为 $C^k$ 且 $abs(F^((k))) >= c$，则积分有 $O(c^(-1/k))$ 型的界，高阶常数可取 $C_k = 2 dot 2^k - 2$。带非负单调权或 $C^1$ 复振幅的积分满足同型的不等式。
]

#proof[一阶情形在 $F'$ 不变号的子区间上把相位线性化并分部积分；二阶情形先截出 $abs(F') <= sqrt(mu)$ 的部分，再对余下的区间应用一阶估计。高阶情形归结为次水平集 $lr(\{ t in [a, b] | abs(F^((k))(t)) <= u \})$ 的测度估计。]

带限函数在频域上由支集刻画。

#definition[Paley–Wiener 空间][
对任意频率集 $Omega subset E$，令 $op("PW")(Omega)$ 为 $L^2(E, bb(C))$ 中 $cal(F) f$ 在 $Omega$ 外几乎处处为零的元素所成的子空间；一维对称情形记 $op("PW")_B = op("PW")([-B, B])$。
]

对任意 $Omega$，$op("PW")(Omega)$ 是闭子空间；$Omega$ 可测时，正交投影由频域乘以 $Omega$ 的示性函数给出，且 $op("PW")(Omega)$ 与 $L^2(Omega)$ 酉等价；$Omega$ 为凸集时，$L^1$ 情形的成员既可由傅里叶变换的拓扑支撑刻画，也可由逐点内部条件刻画。平移保持带宽，调制与伸缩按频率比例改变带宽，逐点乘积使带宽相加。

#theorem[Paley–Wiener 整函数刻画][
设 $sigma >= 0$。连续函数 $f : bb(R) -> bb(C)$ 为 $sigma$-带限的，当且仅当 $f in L^2(bb(R))$ 且 $f$ 可延拓为整函数 $F : bb(C) -> bb(C)$，满足 $abs(F(z)) <= C e^(sigma abs(op("Im") z))$。
]

#proof[正向把频谱截断到 $[-sigma, sigma]$ 后对复参数积分，被积函数关于 $z$ 整并给出指数型界；反向先用 Phragmén–Lindelöf 原理把实轴上的 $L^2$ 条件与指数型界传递到全平面，再由 $L^2$ 情形的论证恢复频谱支集。]

#corollary[采样重构与 Bernstein 不等式][
设 $sigma > 0$，$f$ 为连续 $sigma$-带限函数。则
$ f(x) = sum_(n in bb(Z)) f(n pi / sigma) op("sinc")(sigma x - n pi) $
对每个 $x$ 成立；若 $abs(f) <= M$，则 $abs(f^((n))(x)) <= sigma^n M$，步长为 $T$ 的前向差分满足 $abs(Delta_T^n f(x)) <= (abs(T) sigma)^n M$。
]

#proof[采样公式是 Paley–Wiener 空间中 sinc 再生核所成标准正交基的展开；导数界由 Riesz 的离散导数插值级数逐项估计得到。]

整数格上以周期序列加权的求和可化为对偶级数。记 $hat(K)(ell) = sum_(a=0)^(c-1) K(a) e^(-2 pi i a ell / c)$。

#theorem[周期 Poisson 求和公式][
设 $c >= 1$，$K : bb(Z) -> bb(C)$ 为 $c$-周期序列，$V$ 为 Schwartz 函数。则
$ sum_(n in bb(Z)) K(n) V(n) = 1/c sum_(ell in bb(Z)) hat(K)(ell) hat(V)(-ell / c) $，
其中 $hat(V)$ 为 $V$ 的傅里叶变换。若 $hat(V)$ 在 $[-B, B]$ 外恒为零，则右端截断为有限和。
]

#proof[将整数按模 $c$ 分组，对每组应用整数格上的 Poisson 求和，再用有限循环群上的 Fourier 反演把周期权换成其离散傅里叶系数。]

实解析周期函数的梯形求积误差等于非零混叠项之和，因而指数收敛。在有限乘积环面上，逐坐标的离散傅里叶变换可沿各轴依次施行，多级循环矩阵被字符对角化；长度为 $2M$ 的循环变换满足 Danielson–Lanczos 蝶形分解，由偶、奇子列的 $M$ 点变换组合而成。

#theorem[对偶群的拓扑与 Plancherel 测度][
设 $G$ 为局部紧 Hausdorff 交换群，$m$ 为其正则 Haar 测度。则对偶群 $hat(G)$ 上由 $L^1(G, m)$ 的傅里叶变换诱导的弱\*拓扑与紧开拓扑重合；$hat(G)$ 上使 Plancherel 等距成立的 Haar 测度唯一。
]

#proof[紧集上的一致收敛蕴含对每个可积函数的积分收敛，反向由紧支连续函数逼近可积函数得到；测度的唯一性来自 Plancherel 等距在紧支连续函数上已确定内积。]

有限群的情形由代数刚性控制。素数阶 Fourier 矩阵的任意方子阵非奇异，由此得到不确定性原理：非零信号 $f$ 在 $bb(Z) slash p bb(Z)$ 上满足 $abs(op("supp") f) + abs(op("supp") hat(f)) >= p + 1$，该界在合数阶时失效。乘积群 $bb(Z)_q^n$ 上有 Fourier 反演、Plancherel 恒等式与噪声算子的超收缩性：当 $1 < p <= 2$ 且 $rho^2 <= (p-1)/q$ 时，$T_rho f$ 的 $L^2$ 范数不超过 $f$ 的 $L^p$ 范数。加权一侧则有 Pitt 不等式：对 $1 < r_2 <= r_1 < infinity$ 及满足相容条件的幂权，$abs(x)^(-s_1) f$ 的 $L^(r_1)$ 范数控制 $abs(xi)^(-s_2) hat(f)$ 的 $L^(r_2')$ 范数。此外还有径向函数的 Bessel 型傅里叶公式、四元数双边傅里叶变换的 $L^2$ 等距、随机 Fourier 特征的无偏逼近、圆盘上极坐标张量基的完备性判据，以及用 Bohr–Fourier 系数判别拟周期函数非周期性的准则。
