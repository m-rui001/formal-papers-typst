== 特征函数的光滑性、矩与解析延拓

#definition[特征函数、复变换与指数可积集][
设 $mu$ 为 $bb(R)$ 上的有限 Borel 测度。定义其特征函数与复 Laplace–Fourier 变换为
$ phi_mu(t)=integral_(-infinity)^infinity e^(i t x) dif mu(x), quad M_mu(z)=integral_(-infinity)^infinity e^(i z x) dif mu(x) $，
其中 $t in bb(R)$，$z in bb(C)$。二者在实轴上重合。指数可积集
$ cal(E)(mu)=lr(\{a in bb(R) | integral_(-infinity)^infinity e^(a x) dif mu(x)<infinity\}) $
由使指数矩有限的实参数组成。
]

原点处特征函数的光滑程度控制着矩的有限性。其基本工具是逐点极限
$ (1-cos(t x))/t^2 -> x^2/2 $，对非负函数族应用 Fatou 引理即可把原点处的二阶可微性转换为二阶矩的有限性。

#theorem[原点处的光滑性与矩的存在性][
设 $mu$ 为 $bb(R)$ 上的有限测度。若 $phi_mu$ 的实部在 $0$ 处二阶连续可微，则 $mu$ 具有有限二阶矩；若 $phi_mu$ 在 $0$ 处 $2k$ 阶连续可微，则 $mu$ 具有有限 $2k$ 阶矩。特别地，若 $phi_mu$ 在 $0$ 处光滑，则每个单项式 $x^m$ 都关于 $mu$ 可积，$phi_mu$ 在整个 $bb(R)$ 上光滑，并且在 $0$ 处成立导数—矩公式
$ phi_mu^((m))(0)=i^m integral_(-infinity)^infinity x^m dif mu(x) $。
]
#proof[
二阶情形由上述非负函数的 Fatou 引理给出；高阶情形对 $1-cos(t x)$ 的 Taylor 展开作同样处理，并结合归纳。光滑情形下各项估计一致成立，于是可以逐阶积分号下求导，得到导数—矩公式；整体光滑性则由导数的显式表达推出。
]

矩的增长速度进一步决定特征函数是否唯一决定测度。

#corollary[阶乘增长界、矩决定性与退化情形][
设 $mu$ 为有限测度。若存在 $C,r>0$，使对每个 $k in bb(N)$ 都有
$ integral_(-infinity)^infinity x^(2k) dif mu(x) <= C (2k)!/r^(2k) $，
则存在 $a>0$ 使 $e^(a abs(x))$ 关于 $mu$ 可积。若 $mu$ 与 $nu$ 为有限 Borel 测度，$phi_mu$ 在 $0$ 处光滑，$0$ 属于 $cal(E)(nu)$ 的内部，且两个特征函数在 $0$ 处的各阶导数都相等，则 $mu=nu$。若概率测度 $mu$ 的特征函数在 $0$ 处二阶连续可微且二阶导数为零，则 $mu$ 是 $0$ 处的点质量；相应地，概率空间上特征函数满足同样条件的实随机变量几乎处处为零。
]
#proof[
阶乘增长界使矩级数在某个正半径内收敛，从而得到指数可积性。在 $0$ 附近由导数相等得到两个复变换在一条水平带内重合，再由解析函数的唯一性以及特征函数决定测度这一基本事实推出 $mu=nu$。退化情形中二阶矩为零，测度只能集中在原点。
]

圆值映射的相位提升为研究满足特殊对称关系的特征函数提供了表示工具。

#proposition[圆值映射的连续相位提升][
设 $u:bb(R)->bb(C)$ 连续，$norm(u(t))=1$ 且 $u(0)=1$。则存在唯一的连续函数 $rho:bb(R)->bb(R)$，使得 $rho(0)=0$ 且
$ u(t)=e^(i rho(t)) quad (t in bb(R)) $。
若 $u$ 还满足共轭对称 $u(-t)=overline(u(t))$，则 $rho$ 是奇函数。
]
#proof[
指数映射是圆周的覆盖映射，沿实轴连续提升并规范化 $rho(0)=0$ 即得存在性与唯一性。共轭对称使 $t |-> -rho(-t)$ 成为同一规范下的提升，由唯一性得奇性。
]

#example[相位表示与归一化的必要性][
对任意连续奇函数 $rho$，$phi(t)=(1+e^(i rho(t)))/2$ 满足
$ phi(t)phi(-t)=(phi(t)+phi(-t))/2 $。
反过来，满足 $phi(0)=1$ 的连续共轭对称映射 $phi$ 解此方程，当且仅当它具有上述形式，其中 $rho$ 为满足 $rho(0)=0$ 的连续奇函数。归一化条件 $phi(0)=1$ 不可省略：常零映射也满足该方程，却不能写成这种形式。取 $rho(t)=2 arctan(t/lambda)$，则当 $lambda>0$ 时
$ (1+e^(i rho(t)))/2=frac(lambda, lambda-i t) $，
这正是指数分布的特征函数。
]

特征函数在无穷维空间上同样具有有限维决定性，关键在于指数映射的 Lipschitz 界。

#theorem[连续函数空间上的唯一性与 $L^2$ 稳定性][
设 $Y$ 为局部紧且第二可数的拓扑空间。若 $C(Y,bb(R))$ 上的两个 Borel 概率测度，对所有有限个点 $y_1,dots,y_n in Y$ 与实数 $t_1,dots,t_n$ 给出的有限维评价特征函数都相等，则这两个测度相等。同一结论对 $C(X,C(Z,bb(R)))$ 成立，其中 $X$ 与 $Z$ 均为局部紧且第二可数的拓扑空间。此外，指数映射 $u -> e^(i u)$ 是 $1$-Lipschitz 的，因此对概率空间上的实可测函数 $f,g$ 有
$ norm(integral e^(i f) dif mu-integral e^(i g) dif mu)<=sqrt(integral (f-g)^2 dif mu) $。
]
#proof[
有限维评价生成的代数分离连续函数，由 Stone–Weierstrass 定理与测度扩张的唯一性得到结论。稳定性估计则由逐点界 $norm(e^(i u)-e^(i v))<=abs(u-v)$、积分的三角不等式与 Cauchy–Schwarz 不等式推出。
]

最后考虑特征函数向复平面的延拓。指数可积集在原点附近非空时，复变换自动在一条水平带内全纯。

#theorem[解析带延拓、脊不等式与 Marcinkiewicz 定理][
设 $mu$ 为 $bb(R)$ 上的概率测度。若 $phi_mu$ 可解析延拓到半径 $r>0$ 的开圆盘，则 $(-r,r) subset cal(E)(mu)$，$M_mu$ 在水平带
$ lr(\{z in bb(C) | abs(op("Im") z)<r\}) $
上全纯，并在该圆盘内与所给的解析延拓重合。反之，只要 $(-r,r) subset cal(E)(mu)$，$M_mu$ 就在这条带内全纯。进一步，若 $-op("Im") z in cal(E)(mu)$，则成立脊不等式
$ abs(M_mu(z))<=integral_(-infinity)^infinity e^(-(op("Im") z) x) dif mu(x) $。
Marcinkiewicz 定理：若存在复系数多项式 $P$，$P(0)=0$，使 $phi_mu(t)=e^(P(t))$，则 $P$ 的次数不超过 $2$。
]
#proof[
带内全纯性由被积函数的一致控制与积分号下求导得到，圆盘上的重合则由解析函数的唯一性。脊不等式来自逐点取模 $abs(e^(i z x))=e^(-(op("Im") z) x)$。Marcinkiewicz 定理则结合带内的增长估计与指数多项式的增长阶限制，迫使 $P$ 只能是至多二次的多项式。
]
