== 图比较、Gromov 边界与超度量树

设 $G=(V,E)$ 为简单图，$X$ 为伪度量空间。对顶点配置 $x,y:V -> X$，若相邻顶点满足 $d(y_u,y_v) <= d(x_u,x_v)$，不相邻的相异顶点满足相反不等式，则称 $y$ 是 $x$ 的一个 $G$-比较模型。若每个顶点配置都有取值于实 Hilbert 空间的比较模型，则称 $X$ 满足 $G$-比较；对有限图，这等价于在 $bb(R)^V$ 中有比较模型。比较模型对等距、图同构与诱导子图封闭；对有限图，这等价于对 $G$ 的每个连通分支成立。实内积空间满足任意有限图的比较，伪度量空间满足完全图的比较。四圈 $C_4$ 与三脚架 $T_3=K_(1,3)$ 的比较条件分别化为四点间的 Euler--Reshetnyak 型四边形不等式与“中心—三叶”二次不等式。

#theorem[图比较与 Alexandrov 曲率][
若测地伪度量空间 $X$ 满足 $C_4$-比较，则 $X$ 是 $"CAT"(0)$ 空间；若完备长度空间 $X$ 同时满足 $C_4$-比较与 $T_3$-比较，则 $X$ 同时是 $"CAT"(0)$ 与 $"CBB"(0)$ 空间，特别地具有 2-负型。
]
#proof[四边形不等式与中点不等式分别给出 $"CAT"(0)$ 条件与反向中点不等式；完备长度空间中点的存在唯一性给出测地性，二次不等式则给出 2-负型。]


设 $(X,d)$ 为以 $o$ 为基点的 Gromov 双曲伪度量空间。序列 $(u_n)$ 称为 Gromov 收敛的，若 $(u_m mid u_n)_o -> infinity$；交叉乘积趋于无穷的两个序列视为等价，作商得序列式 Gromov 边界 $partial_infinity X$，并令 $overline(X)=X union.sq partial_infinity X$。内部空间在其中稠密，收敛性由 Gromov 乘积趋于无穷刻画。若 $X$ 适当且自 $o$ 出发具有粗糙星形测地线，则边界是紧的。

设 $X$ 为单位测地度量空间，即任意两点可由步长为 $1$、步数等于距离的离散路径连接。给定 $a in bb(R)$，单位步路径的指数 Floyd 长度定义为 $sum_(i=0)^(k-1) e^(-a op("max")(d(o,gamma_i), d(o,gamma_(i+1))))$，对连接 $x,y$ 的所有此类路径取下确界即得指数 Floyd 距离 $tilde(rho)_a(x,y)$。

#theorem[指数 Floyd 距离的估计][
对任意 $a in bb(R)$ 及相异点 $x != y$，有 $e^(-abs(a)(d(o,x)+1)) <= tilde(rho)_a(x,y)$；当 $a>0$ 时有 $tilde(rho)_a(x,y) <= frac(1+e^(-a), 1-e^(-a)) e^(-a (x mid y)_o)$，从而 $tilde(rho)_a$ 的直径不超过 $frac(2 e^(-a), 1-e^(-a))$。
]
#proof[下界来自任一路径必含离开 $x$ 的一个单位步；上界沿单位测地路径逐项比较后求和。]

对 $a>0$，边界上的预度量 $rho_(o,a)(xi,eta)=e^(-a (xi mid eta)_o)$ 满足 $K=2$ 的 Frink 型不等式。取有限链权重之和的下确界 $d_(o,a)$，则 $frac(1,4) rho_(o,a)(xi,eta) <= d_(o,a)(xi,eta)$；当 $2 a delta <= log 2$ 时它是 $partial_infinity X$ 上的度量。同参数的两个视觉度量双 Lipschitz 等价，参数为 $a_1,a_2$ 的视觉度量满足 $d_2 tilde.equiv d_1^(a_2/a_1)$；每个视觉度量都完备。

#theorem[Floyd 紧化与 Gromov 紧化][
设 $X$ 为 $delta$-双曲的单位测地度量空间，$0<a$ 且 $a delta <= log 2$。则指数 Floyd 完备化与 Gromov 紧化典范同胚，Floyd 边界与 Gromov 边界典范同胚，且拉回的度量是 $a$-视觉度量。$delta=0$ 时对一切 $a>0$ 成立。
]
#proof[Karlsson--Frink 下界表明 Gromov 收敛序列是 Floyd--Cauchy 序列，且两个逃向无穷的序列的 Floyd 极限相同当且仅当它们 Gromov 等价；与上界合起来即得结论。]

准测地射线的正向限制给出边界点 $gamma(+infinity)$，理想测地三角形是瘦的。若 $X$ 可分或适当，则 Gromov 边界是 Polish 空间，因而是标准 Borel 空间；粗糙测地双曲空间之间的拟等距在边界上诱导可测等价。

设 $F subset.eq X$ 有界，$theta>0$。若对任意 $epsilon,delta_0>0$，存在 $0<delta<=delta_0$ 及 $F$ 的有限覆盖 $U$ 使 $sum_(u in U) op("max")(op("diam")(u), epsilon)^theta <= delta^s$，则称 $F$ 具有下 $(theta,s)$-中间标度；上标度要求该不等式对所有充分小的 $delta$ 成立。

#proposition[θ-中间维数][
下、上 $theta$-中间维数 $underline(D)_theta(F)$ 与 $overline(D)_theta(F)$ 满足 $underline(D)_theta(F) <= overline(D)_theta(F)$，并对取子集单调。$theta=0$ 时下中间维数即 Hausdorff 维数，$theta=1$ 时即下盒维数，且 $underline(D)_theta([0,1])=1$ 对一切 $theta in [0,1]$ 成立。
]
#proof[各条均由覆盖定义直接比较得到；区间情形用等距分割计算。]

设 $C$ 为紧、无孤立点的正则超度量空间，即距离满足超度量不等式并诱导其拓扑。Michon 树以闭球为顶点、整个空间为根；顶点 $v$ 的子顶点是形如 $B(x,op("diam")(v))$ 的球。

#theorem[Michon 边界等距定理][
正则超度量 Cantor 空间 $C$ 的 Michon 树边界——自根出发每步进入一个子顶点的无限下降射线——与 $C$ 等距同构。
]
#proof[每点决定唯一一条包含它的射线；反之，射线中圆盘的直径趋于零，其交恰为一点，而两点间的距离等于首次分叉处的直径。]

非空、紧、全不连通、可度量且无孤立点的空间称为 Cantor 空间，Brouwer 唯一性定理断言任意两个 Cantor 空间同胚。非阿基米德局部域中正半径的闭球是 Cantor 空间；特别地 $bb(Z)_p$ 是 Cantor 空间，$bb(Q)_p$ 是局部 Cantor 空间。

在 $C$ 上取均衡 Borel 概率测度 $mu$，即每个顶点圆盘有正测度且在其子顶点间均分。给定顶点 $w$ 与频率指标 $j$，Khrennikov–Kozyrev 小波 $psi_(w,j)$ 是 $w$ 的圆盘上的局部常值函数，圆盘外为零。

#theorem[超度量小波基与接合积分算子][
在 $L^2(C,mu)$ 中，常值函数 $1$ 与全体 $psi_(w,j)$ 构成完备标准正交 Hilbert 基。对 Michon 顶点上的任意核 $J$，算子 $(T f)(x)=integral J(x and y)(f(x)-f(y)) dif mu$ 以每个 $psi_(w,j)$ 为特征函数，其特征值 $lambda_w$ 由 $mu(lr([w]))$、$J(w)$ 及核在圆盘外的取值显式算出。
]
#proof[标准正交性来自均衡测度在子顶点上的均分与特征标的正交性，完备性则由局部常值函数的稠密性；特征值公式在任一子顶点处展开即得。]
