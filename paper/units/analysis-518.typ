== 椭圆一阶算子的 Smith 表示与算子 BV 空间

设 $E$、$V$、$W$ 为有限维实内积空间，$A : E -> "Hom"(V, W)$ 为常系数一阶齐次符号，即 $A$ 线性且对 $t > 0$ 有 $A(t xi) = t A(xi)$。取 $E$ 的标准正交基 $e_1, dots, e_d$，对光滑映射 $u : E -> V$ 记
$ A(D)u(x) = sum_(i=1)^d A(e_i) partial_i u(x) . $
若 $A$ 的复化在每个非零频率处非退化，则称 $A$ 为 $bb(C)$-椭圆的；若伴随符号的核在单位球面上张成 $W$，则称 $A$ 为取消的。

#definition[算子 BV 空间][设 $U subset E$ 为开集。令 $"BV"^A (U)$ 为所有 $u in L^1(U; V)$，使 $A(D)u$ 是取值于 $W$ 的有限 Radon 测度，并赋范数
$ norm(u)_("BV"^A (U)) = norm(u)_(L^1(U)) + abs(A(D)u)(U) . $
称 $u_n$ 严格收敛于 $u$，若 $u_n -> u$ 于 $L^1(U; V)$ 且 $abs(A(D)u_n)(U) -> abs(A(D)u)(U)$。]

记 $partial^alpha u$ 为沿标准正交基的迭代方向导数。在光滑函数上它们只依赖于多重指标各分量的重数，因而与求导次序无关，并且可与连续线性映射的后复合交换、在紧支光滑测试函数上分部积分、对仿射变换满足链式法则。

取 $psi in C_c^infinity(E)$，定义 Smith 径向平均算子
$ (S_psi f)(x) = integral_0^(1/2) integral_E psi(y) f((1 - t) x + t y) dif y dif t . $
它保持光滑性与紧支集，关于 $f$ 线性，在关于 $psi$ 的支集星形的开集上只依赖 $f$ 的限制，并在 $1 <= p < infinity$ 时于 $L^p(E)$ 上有界。

#lemma[Smith 平均算子的梯度估计][设 $d > 0$，$1 < p < infinity$，$U$ 为 $bb(R)^d$ 中关于某开球星形的有界开集，$psi$ 与 $f$ 光滑。则存在只依赖于 $d$、$p$、$psi$ 与 $U$ 的常数 $C$，使
$ norm(partial_i (S_psi f))_(L^p(U)) <= C norm(f)_(L^p(U)) , quad i = 1, dots, d . $]

#proof[方向导数的 $L^2(E)$ 估计由 Fourier–Plancherel 定理给出，所得核满足标准 Calderón–Zygmund 估计，故 $L^2$ 界延拓到 $1 < p < infinity$；星形性再把积分局部化到 $U$ 上。]

对 $bb(C)$-椭圆符号，Hilbert 零化定理给出齐次的代数微分分解：存在阶数 $L >= 1$ 与连续线性映射 $C_(alpha beta) : W -> V$，使 $u$ 的每个 $L$ 阶迭代坐标导数都是 $A(D)u$ 的低阶迭代导数的线性组合；零符号的反例说明这一分解并非对任意符号成立。把它与平均 Taylor 多项式结合：取归一化的光滑磨光核 $eta$，记 $T_eta^l u$ 为 $u$ 的 $l$ 阶平均 Taylor 多项式，它由 $u$ 的不超过 $l$ 阶导数的有限和构成，因而是 $L^1$ 上的有限秩算子；逐项分部积分后，余项只含 $A(D)u$。

#theorem[Smith 表示与星形域上的 Korn 估计][设 $A$ 为 $bb(R)^d$（$d > 0$）上的 $bb(C)$-椭圆一阶算子，$U$ 为关于某开球星形的有界开集，$eta$ 为光滑紧支的归一化磨光核，且 $U$ 关于 $eta$ 的支集星形。则对光滑 $u$ 与 $x in U$，
$ u(x) = T_eta^l u(x) + integral_U K_eta (x, z) A(D)u(z) dif z , $
其中 $K_eta$ 是由奇异分部积分定义的 Smith 核。此外对 $1 < p < infinity$ 有
$ norm(nabla u)_(L^p(U)) <= C (norm(A(D)u)_(L^p(U)) + norm(u)_(L^p(U))) , $
且该估计延拓为 $W^(A,p)(U)$ 到逐坐标 $W^(1,p)(U)$ 的连续嵌入。]

#proof[核在对角线外的联合光滑性与导数的奇异界由径向截断给出；截断核 $K_(eta,delta)$ 在 $delta != 0$ 时关于 $(x, z)$ 光滑，其伴随算子由 $L^1(U; V)$ 映入有界连续函数并且是紧算子，而 $K_eta - K_(eta,delta)$ 由与 $delta$ 无关的 Riesz 势估计控制。Taylor 积分余项、多项式链式法则与 Fubini 定理给出尾部项的 $L^p$ 梯度界，奇积分项的界则由上述 Calderón–Zygmund 估计得到。]

在星形域上，把函数沿朝球心的仿射收缩拉回，再用支集落在 $U$ 内的磨光核卷积，可得 $U$ 上的光滑函数，其 $A$-变差被原函数的变差一致控制，且当收缩系数趋于 $1$ 时在 $L^1(U)$ 中收敛；同一构造也给出 $W^(A,p)(U)$ 中由光滑紧支函数的逼近。

#theorem[严格光滑稠密性与紧嵌入][设 $A$ 为 $bb(C)$-椭圆一阶算子。其一，若 $Omega subset bb(R)^d$ 为有界 Lipschitz 域，则每个 $u in "BV"^A (Omega)$ 都是一列整体定义的光滑紧支函数的严格极限。其二，若 $U subset E$ 有界且关于某开球星形，则自然嵌入 $"BV"^A (U) arrow.r.hook L^1(U; V)$ 是紧算子。]

#proof[星形域上的结论由收缩磨光与有限秩 Taylor 部分、紧的截断 Smith 算子得到。对一般 Lipschitz 域，取由关于开球星形的有界子域组成的有限开覆盖，局部紧性经单位分解粘合为整体紧性。]

锥表示不等式连接了内部表示与边界行为：以 $x$ 为顶点、$v$ 为轴、高 $h$、张角比 $alpha$ 的截断开锥由形如 $x + t(y - x)$ 的点组成，其中 $0 < t <= 1$，$y$ 落在以 $x + h v$ 为心、半径 $alpha h$ 的球内；它是开集且不含顶点，由此得到逐点的 Smith 表示估计。

#theorem[边界迹定理][设 $A$ 为 $bb(C)$-椭圆一阶算子，$Omega subset bb(R)^d$ 为有界 Lipschitz 域。则存在连续线性算子
$ op("tr") : "BV"^A (Omega) -> L^1(partial Omega; V) , $
使它对光滑函数与古典的边界值一致，并且光滑函数的迹被其 $L^1$ 范数与全变差之和控制，常数只依赖于 $A$ 与 $Omega$。]

#proof[对光滑函数，把逐点的 Smith 锥表示不等式用于边界附近并积分，得到边界邻域上的定量估计；严格光滑稠密性使该估计沿逼近列传递到整个 $"BV"^A (Omega)$。]

最后考虑取消符号。设 $d >= 2$，$A$ 为 $E$ 上实椭圆且取消的齐次一阶符号。取单位向量 $nu$ 与 $w in ker(A(nu)^*)$，把 $E$ 分解为法向与切向超平面；切向卷积的导数衰减与超平面上的 Morrey 逼近给出沿取消方向的切片对偶估计，而取消性保证伴随符号的核沿单位球面张成 $W$，从而这些切片估计可以拼成整体估计。

#theorem[取消符号的 Sobolev 不等式][设 $E$ 的维数 $d >= 2$，$A$ 为实椭圆且取消的齐次一阶符号。则存在常数 $C > 0$，使对所有光滑紧支的 $u$ 与 $psi$，
$ norm(u)_(L^(d/(d-1))(E)) <= C norm(A(D)u)_(L^1(E)) , $
$ abs(integral_E lr(chevron.l u(x), psi(x) chevron.r) dif x) <= C norm(A(D)u)_(L^1(E)) norm(psi)_(L^d(E)) . $]

#proof[由 Mihlin 乘子的一致界构造截断的 Fourier 参数，得到对偶检验场的配对估计，再与切片估计结合；令截断尺度趋于零即得极限不等式。]
