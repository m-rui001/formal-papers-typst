== 量子熵、量子通道与可分性

设 $cal(H)$ 为维数 $d$ 的有限维复量子系统。半正定自伴矩阵全体构成自对偶闭锥，其内对偶为满足 $0 <= E <= I$ 的自伴矩阵。以半正定锥为态锥、以内对偶为效应锥，得到量子态—效应空间；其归一化态正是密度矩阵 $rho$（$rho >= 0$，$op("Tr")(rho)=1$），效应则是上述区间内的测量算子。计算基投影 $P_i$ 满足 $sum_i P_i = I$，且每个 $P_i$ 与其补 $I-P_i$ 都是效应。

#theorem[量子维数][
在 $d$ 维量子系统中，操作维数与信息维数都等于 $d$。
]
#proof[
若同一效应 $E$ 以概率 $1$ 接受 $rho_1$、以概率 $0$ 接受 $rho_2$，则 $op("Tr")(E rho_1)=1$ 与 $op("Tr")(E rho_2)=0$ 迫使二者的支撑正交，即 $rho_1 rho_2=0$。因此两两乘积为零的密度矩阵族至多有 $d$ 个，给出信息维数的上界；计算基投影给出 $d$ 个可完全区分的正交态，给出下界。两维数因而同时等于 $d$。
]

对半正定矩阵 $rho$，以 $rho^0$ 表示到其支撑的投影。对 $alpha != 1$，定义量子 Rényi 熵与 Petz 相对熵
$ S_alpha(rho) = frac(1, 1-alpha) op("log") op("Tr")(rho^alpha), quad D_alpha(rho, sigma) = frac(1, alpha-1) op("log") op("Tr")(rho^alpha sigma^(1-alpha)). $
夹心相对熵、最小相对熵与根保真度分别为
$ tilde(D)_alpha(rho,sigma) = frac(1, alpha-1) op("log") op("Tr")((sigma^frac(1-alpha, 2alpha) rho sigma^frac(1-alpha, 2alpha))^alpha), $
$ D_("min")(rho,sigma) = -op("log") op("Tr")(rho^0 sigma), quad F(rho,sigma) = op("Tr")((rho^(1/2) sigma rho^(1/2))^(1/2)). $
当 $op("ker") sigma subset.eq op("ker") rho$ 失败时，带扩展实值的相对熵取 $+infinity$。由谱函数演算，$alpha -> 1$ 时 $S_alpha(rho)$ 趋于 von Neumann 熵 $S(rho)=-op("Tr")(rho op("log") rho)$，$alpha -> 0^+$ 时 $D_alpha$ 趋于 $D_("min")$；当 $rho$ 与 $sigma$ 对易时，夹心散度与 Petz 散度一致，保真度化为 $op("Tr")(rho^(1/2) sigma^(1/2))$。保真度恒非负且酉共轭不变。此外，对保迹正线性映射，夹心 Rényi 散度在 $alpha>1$ 时满足数据加工不等式。

记 Umegaki 相对熵为 $D(rho,sigma)=op("Tr")(rho(op("log") rho-op("log") sigma))$。

#theorem[相对熵的单调性与强次可加性][
设 $rho,sigma$ 为密度矩阵且 $D(rho,sigma)<infinity$。在左右偏迹以及任意正交投影夹逼 $rho mapsto P rho P+(1-P)rho(1-P)$ 下，相对熵均不增。对三体密度矩阵 $rho_("ABC")$，有 Lieb–Ruskai 强次可加性
$ S(rho_("ABC"))+S(rho_B) <= S(rho_("AB"))+S(rho_("BC")), $
并由此得到弱单调性 $S(rho_A)+S(rho_C) <= S(rho_("AB"))+S(rho_("BC"))$。纯二分态的互补边际熵相等，且任意半正定矩阵都可由纯态取偏迹得到。
]
#proof[
数据加工不等式由相对熵的联合凸性配合偏迹或投影夹逼得到；强次可加性是把相对熵在偏迹下的收缩应用于适当纯化后的边际。弱单调性由强次可加性消去纯化系统的熵而来。纯态的 Schmidt 分解直接给出互补边际的非零谱相同，因而熵相等。
]

#theorem[量子 Pinsker 不等式][
设 $rho,sigma$ 为密度矩阵且 $D(rho,sigma)<infinity$，令 $T(rho,sigma)=1/2 norm(rho-sigma)_1$。则
$ 2 T(rho,sigma)^2 <= D(rho,sigma), quad norm(rho-sigma)_1 <= sqrt(2 D(rho,sigma)). $
若进一步 $D(rho,sigma) <= delta$，则 $1-sqrt(delta/2) <= F(rho,sigma)$。
]
#proof[
把系统按两结果正交投影夹逼到经典二元分布，再与经典二元相对熵比较，得到 $2T^2 <= D$。最后的不等式由相对熵与根保真度之间的二次比较推出。
]

半正定且满足 $0 <= E <= I$ 的自伴矩阵称为 POVM 效应，满足 $sum_x E_x=I$ 的有限族称为 POVM。对半正定 $rho,sigma$ 与 $gamma in bb(R)$，曲棍球杆散度定义为 $E_gamma(rho,sigma)=op("Tr")((rho-gamma sigma)_+)$，其中 $(upright(dot))_+$ 表示谱正部。完全正且保迹的线性映射称为量子通道；若一族完全正映射之和为量子通道，则称为量子仪器，它与 POVM $\{A_x\}$ 相容是指 $op("Tr")(Phi_x(rho))=op("Tr")(rho A_x)$。

#theorem[通道收缩与仪器扩张][
任意量子通道 $Phi$ 对所有 $gamma in bb(R)$ 满足
$ E_gamma(Phi rho, Phi sigma) <= E_gamma(rho,sigma), quad E_gamma(rho,sigma) = op("max")_(0 <= P <= I) op("Tr")(P(rho-gamma sigma)), $
其中最大值取遍 POVM 效应。另一方面，与 POVM $A$ 相容的任意量子仪器，都可由辅助态 $sigma_a$、联合酉算子 $U$ 与辅助 POVM $A'$ 构成的测量模型实现；其第 $x$ 个分支的迹为 $op("Tr")(U(rho times.o sigma_a)U^dagger(I times.o A'_x))$。
]
#proof[
变分式由谱分解得到：取正特征空间上的投影达到上界，反向估计来自 $0<=P<=I$。通道收缩由通道的 Kraus 表示与变分式得到。仪器扩张则把各分支的 Kraus 算子组装成等距嵌入，再补齐辅助空间成为酉算子，辅以对应的辅助 POVM。
]

多体纯态若所有大小不超过一半的子系统的约化都是最大混合态，则称为绝对最大纠缠态。对子集 $S$，Rains 阴影
$ W_S(rho) = sum_(T subset.eq S) (-1)^(|S|-|T|)(product_(j in T) d_j) op("Tr")(rho_T^2) >= 0 $
恒非负，其中 $rho_T$ 是到 $T$ 的约化。

#theorem[Scott 界与二分可分维数][
设纯绝对最大纠缠态分布在 $n$ 个局部维数均为 $d >= 2$ 的子系统上，若 $n$ 为偶数，则
$ n <= 2(d^2-1). $
二分的可分算子构成由乘积半正定算子张成的闭凸锥，其对偶是由与所有乘积态配对非负的块正算子构成的最大张量锥，两锥均在局部酉共轭下不变。局部维数为 $m,n$ 时，可分态—效应空间的操作维数为 $m n$。若该空间中的效应以概率 $1$ 接受纯积态 $psi_1 psi_1^dagger times.o phi_1 phi_1^dagger$、以概率 $0$ 接受 $psi_2 psi_2^dagger times.o phi_2 phi_2^dagger$，则
$ abs(chevron.l psi_1 comma psi_2 chevron.r)^2 + abs(chevron.l phi_1 comma phi_2 chevron.r)^2 <= 1. $
]

#theorem[Schatten–Hölder 与 Peierls–Bogoliubov 不等式][
对共轭指数 $p,q$，矩阵的 Schatten–Hölder 不等式为
$ abs(op("Tr")(A B)) <= norm(A)_p norm(B)_q, quad 1/p+1/q=1. $
对密度矩阵 $rho$ 与自伴矩阵 $X$，Peierls–Bogoliubov 不等式断言
$ op("exp")(op("Re") op("Tr")(rho X)) <= op("Re") op("Tr")(rho op("exp") X), $
等号成立当且仅当 $rho X = c rho$，其中 $c=op("Re") op("Tr")(rho X)$。
]
#proof[
Schatten–Hölder 不等式由矩阵奇异值分解与经典 Hölder 不等式得到。Peierls–Bogoliubov 不等式由指数函数的凸性及 Klein 迹不等式推出；等号条件迫使指数型协方差为零，从而 $rho$ 的支撑落在 $X$ 的特征空间内。
]
