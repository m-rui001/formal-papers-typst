== 复解析集、CR 流形与 Heisenberg 几何

设 $E$ 为复赋范空间。

#definition[复解析集与纯维数][
称集合 $s subset.eq E$ 在 $x in E$ 处复解析，若存在 $x$ 的邻域 $W$ 及有限个在 $W$ 上全纯的函数 $f_1, dots, f_m$，使 $s inter W = lr(\{ y in W | f_i(y) = 0, forall i \})$。逐点成立时称全局复解析集；相对开集可同样定义。经坐标图拉回即得复流形中的复解析集。令 $"Reg"_k(s,U)$ 为存在开邻域 $W subset.eq U$ 使 $s inter W$ 为 $k$ 维全纯子流形的点 $x in s$ 之集；若 $s$ 在 $U$ 内复解析且被 $"Reg"_k(s,U)$ 稠密覆盖，则称其为纯 $k$ 维复解析集。
]

开集内满足相对闭包等于自身的 $k$ 维复解析子流形因而都是纯 $k$ 维的。称 $s subset.eq M$ 为图表 $d$-Hausdorff 零测，若每个坐标图 $psi$ 的像 $psi(s inter psi."source")$ 的 $d$ 维 Hausdorff 测度为零。

#theorem[图表 Hausdorff 零测度][
在有限维实 $C^1$ 流形上，图表 $d$-Hausdorff 零测等价于对任一图册坐标图成立上述条件。若 $F$ 为实维数小于 $d$ 的有限维实赋范空间，$Phi$ 在开集上 $C^1$，则 $Phi$ 的像为零测；若 $K subset.eq F_1$ 为 $d$ 维零测、$F_2$ 有限维，则 $K times F_2$ 为 $(d+op("dim") F_2)$ 维零测。连通开集上非零全纯函数的零点集在 $bb(C)^k$ 中为 $2k$ 维零测；连通复解析子流形与分析集的交，要么包含整个子流形，要么为较低维解析集。
]

#proof[
坐标变换局部 Lipschitz，故零测性不依赖图册；降维像与乘积分别由局部 Lipschitz 估计及乘积公式得到；全纯零点集在局部坐标中化到实维至多 $2k-2$，连通情形由解析延拓得出。
]

设 $W$ 为实向量空间，$V$ 为复化空间 $bb(C) times.o_bb(R) W$ 的复子空间。其共轭为 $bar(V)=lr(\{z | bar(z) in V\})$，底实分布为 $P=lr(\{v in W | 1 times.o v in V+bar(V)\})$。令 $B^(1,0)$ 与 $A$ 分别为 $bar(V)$、$V+bar(V)$ 的复零化子，商 $Lambda^(1,0)=B^(1,0) slash A$ 称典范 $(1,0)$-余切纤维。当 $V inter bar(V)=0$ 时，复向量 $z$ 映到 $2 upright("Re") z$ 给出由 $V$ 到 $P$ 的实线性同构，限制映射诱导 $Lambda^(1,0) tilde.eq V^*$。

#definition[CR 结构][
设 $M$ 为实 $C^k$ 流形。$M$ 上 CR 维数为 $n$ 的 CR 结构，是每点 $x$ 处复化切空间中的 $n$ 维复子空间 $V_x$，满足 $V_x inter bar(V_x)=0$，并局部由具有足够正则性的复向量场生成；其底实分布 $P_x$ 的秩为 $2n$。当 $op("dim") M=2n+1$ 且 $P$ 为接触分布时，称其为接触型或 Levi 非退化；$n=1$ 时称严格伪凸。
]

对 $f:M arrow.r bb(C)$ 与 $w in V_x$ 或 $bar(V)_x$，方向导数 $w dot f$ 由复化实微分给出。若 $h$ 为 $C^1$ 且沿 $bar(V)$ 的方向导数恒为零，则称 $h$ 为 CR 函数；若 $C^1$ 映射 $f$ 的复化微分满足 $d f_(bb(C))(V_x) subset.eq V'_(f(x))$，则称 $f$ 为 CR 映射。CR 函数对和、差、数乘、CR 拉回及全纯后复合封闭，CR 映射可复合；等秩微分同胚若正向为 CR 映射，则其复化微分把 $V$ 满射到 $V'$，反向自动为 CR 映射。若光滑一形式 $alpha$ 的核等于 $P$，则接触性等价于 $alpha and (d alpha)^n$ 处处非零；$n=1$ 时即 $alpha and d alpha$ 处处非零。

令 $H^n$ 为 $2n+1$ 维 Heisenberg 群，坐标为 $(z,t) in bb(C)^n times bb(R)$。全局坐标使其成为实解析李群，Haar 测度推为 Lebesgue 测度。记水平向量场 $X_j,Y_j$、垂直场 $T$，以及 $Z_j=frac(1,2)(X_j-i Y_j)$。当 $n=1$ 时写作 $z,t$，并令 $u=t+i abs(z)^2$；直接求导得 $Z z=1$、$Z t=i bar(z)$、$Z u=2i bar(z)$、$bar(Z)u=0$、$T u=1$。

#theorem[Heisenberg 交换关系][
对单位元邻域内 $C^2$ 函数 $f$，有 $X Y f-Y X f=-4 T f$，且 $T$ 与 $X$ 交换；复形式下
$ Z bar(Z) f - bar(Z) Z f = -2 i T f, $
且 $T$ 与 $Z$、$bar(Z)$ 交换。
]

#proof[
由 $X=partial_x+2y partial_t$、$Y=partial_y-2x partial_t$ 直接求导即得第一式；代入 $Z=frac(1,2)(X-i Y)$ 即得复交换关系。
]

曲线 $gamma=(z,t)$ 称 Legendrian，若 $gamma$ 为 $C^1$ 且 $dot(t)=-2 upright("Im")(bar(z) dot(z))$。此时其 Koranyi 度量变差等于 $integral_a^b norm(dot(z)(s)) dif s$，由此得到 Koranyi 弧长积分公式。

#theorem[Koranyi 反演与实 CR 刚性][
前连通开集上实值 $C^2$ CR 函数必为常数。除群单位元外，Koranyi 反演
$ iota(z,t) = lr((-frac(z, t+i abs(z)^2), -frac(t, t^2+abs(z)^4))) $
满足 $u(iota p)=-1/u(p)$，Koranyi 范数变为倒数，且 $iota^2(z,t)=(-z,t)$，故其阶为四；它是各阶 $C^k$ 光滑的部分微分同胚，也是解析 CR 映射。
]

#proof[
实值性使 $bar(Z)h=0$ 蕴含 $X h=Y h=0$，再由交换关系得 $T h=0$，故 $h$ 在连通集上为常数。反演的性质由代入公式及链式法则直接得到。
]

在 $H^1$ 上，一形式 $omega_H = d t+2(x d y-y d x)$ 是接触形式，配合 $Z=frac(1,2)(X-i Y)$ 给出实解析且严格伪凸的 CR 结构；平坦生成元 $frac(1,2)(partial_x-i partial_y)$ 所给结构则不严格伪凸。开集上的内蕴 CR 函数、CR 映射及 Legendrian 曲线，分别与解析 Heisenberg 对应物一致。由 CR 转移映射构成的球面 CR 图册唯一诱导出 $C^(k')$ CR 结构，且该结构严格伪凸。

最后，在复射影空间上有标准的 Kähler 几何。

#theorem[Fubini–Study 形式][
在 $bb(C) bb(P)^N$ 上，
$ omega_("FS") = frac(i, 2 pi) partial bar(partial) log norm(Z)^2 $
定义光滑二形式，并规范化使 $integral_(bb(C) bb(P)^1) omega_("FS") = 1$。它对标准复结构不变、$d$-闭，因而是 Kähler 形式；其上同调类 $H=[omega_("FS")] in H_("dR")^2(bb(C) bb(P)^N, bb(R))$ 即超平面类。
]
