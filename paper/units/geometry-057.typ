== 示性形式、Hodge 理论与等变局部化

本节从欧氏空间中的有限开盒并出发，继而讨论流形上的示性密度、Chern–Gauss–Bonnet 恒等式、Hodge 理论以及等变局部化。

#theorem[有限开盒并的 Poincaré 对偶][
设 $U$ 为 $bb(R)^N$ 中有限个轴对齐开盒之并。则普通与紧支集 de Rham 上同调在各阶均有限维；当 $k+l=N$ 时，配对
$ H_("dR")^k(U) times H_c^l(U) -> bb(R) $
非退化。
]
#proof[
对开盒个数归纳，以单个开盒的欧氏模型为归纳基础。普通与紧支集 Mayer–Vietoris 长正合列把并的上同调化为两个开集及其交，连接同态满足
$ chevron.l delta_("MV") lr([phi]), lr([psi]) chevron.r = (-1)^(k+1) chevron.l lr([phi]), delta_c lr([psi]) chevron.r , $
由此归纳即得非退化性；有限维性随归纳同时成立。
]

#definition[De Rham 不变量与示性密度][
对 $C^2$ 流形 $M$ 定义
$ b_k(M)=op("dim")_bb(R) H_("dR")^k(M), quad chi_("dR")(M)=sum_k (-1)^k b_k(M), $
以及光滑映射 $f:M->M$ 的 Lefschetz 数
$ L_("dR")(f)=sum_k (-1)^k op("tr")(f^*:H_("dR")^k(M)->H_("dR")^k(M)). $
在定向黎曼流形上，将曲率 $2$-形式矩阵代入形式幂级数 $Q$ 的 Chern–Weil 构造，得到属密度 $G_Q$；取 Hirzebruch $L$ 级数、Atiyah–Singer $hat(A)$ 级数及一次 Pontryagin 项分别得到 $L$ 属、$hat(A)$ 属与 $p_1$ 密度。偶数维时另得 Chern–Gauss–Bonnet 欧拉密度 $"e"_("CGB")$。
]

这些级数满足形式恒等式 $L(X)=hat(A)(2X) op("cosh") X$ 与 Mehler Riccati 方程 $X L'(X)=L(X)-L(X)^2+X^2$。在闭黎曼流形上，好覆盖与测地凸球表明 de Rham 欧拉示性数等于奇异欧拉示性数，也等于任一 Morse 函数的带符号临界点数。

#theorem[Chern–Gauss–Bonnet 定理][
设 $M$ 是 $2r$ 维闭定向光滑黎曼流形，$s$ 为光滑单位向量场，$eta$ 为相应的 Chern 内蕴超渡 $(2r-1)$-形式。则
$ d eta = -"e"_("CGB") "vol"_g , quad integral_M "e"_("CGB") "vol"_g = chi_("dR")(M). $
]
#proof[
关键想法是沿 $s$ 的零点局部化。在孤立非退化零点附近，法坐标中的局部环域积分趋于线性化导数的符号 $op("sgn")(op("det") T)$；由割函数与无边界 Stokes 公式，整体积分成为零点贡献之和。取 $s$ 为 Morse 函数的归一化梯度，所得符号和即 $chi_("dR")(M)$，故全局恒等式成立；局部环域的尺度极限正是上述符号计算。
]

#theorem[Hodge 分解与椭圆正则性][
设 $(M,g,o)$ 为 $m$ 维闭定向无边黎曼流形，$d^*$ 为余微分，$Delta=d d^*+d^* d$。每一光滑 $k$-形式可唯一正交分解为
$ alpha=d beta+d^* gamma+eta , $
其中 $eta$ 调和；调和形式空间有限维，并同构于 $H_("dR")^k(M)$。若 $w$ 是 $Delta w=rho$ 的 $H^1$ 弱解，则 $w$ 光滑。
]
#proof[
先对欧氏坐标中的 Hodge 拉普拉斯作 Gårding 估计，并粘合有向坐标卡得到全局 $L^2$、$H^1$ 形式空间及割函数能量界；由 Rellich–Kondrachov 紧性推出闭值域、调和形式有限维与正交分解。弱解则在各坐标卡中依局部椭圆估计逐步提升正则性，割函数吸收低阶项后得到整体光滑性。
]

为陈述局部化，对线性算子 $d,iota$ 记 $cal(L)=d iota+iota d$ 与 $d_iota=d-iota$。当 $d^2=iota^2=0$ 时，$d_iota^2=-cal(L)$，故 $d_iota$ 限制在 $op("ker") cal(L)$ 上平方为零；偶形式 $eta=sum eta_(2k)$ 对向量场 $V$ 等变闭指 $d eta_(2k)=iota_V eta_(2k+2)$。外幂迹恒等式
$ sum_(k=0)^n (-1)^k op("tr")(Lambda^k T)=op("det")(op("id")_V-T) $
把固定点局部符号与全局 Lefschetz 数联系起来。

#theorem[等变局部化][
设紧豪斯多夫李群 $G$ 光滑作用于闭定向 $2m$ 维流形 $M$，$X$ 属于其李代数，基本向量场 $X_M$ 的每个零点 $p$ 均有非退化定向旋转权 $w_1(p),...,w_m(p)$。则对任意等变闭偶形式 $eta$，
$ integral_M eta = (2 pi)^m sum_(X_M(p)=0) frac(eta_0(p), product_(j=1)^m w_j(p)) , $
其中 $eta_0$ 为 $eta$ 的零次分量。
]
#proof[
在零点处用紧群 Bochner 线性化把作用化为切空间上的线性旋转；高斯模型的环域积分给出局部贡献 $frac((2 pi)^m, product_j w_j(p))$。在零点邻域外截断，无边界 Stokes 公式消去恰当项，只剩零点附近的局部积分；各零点互不相交且有限，求和即得公式。旋转矩阵的 Pfaffian 恒等式给出分母的权积表示，而不可逆或非紧情形会出现边界项，说明假设的必要性。
]

取辛形式与 Hamilton 函数生成的等变扩张，得到 Duistermaat–Heckman 局部化公式
$ integral_M h^q frac(sigma^m, m!) = q! sum_p frac((2 pi)^m h(p)^(m+q), (m+q)! product_j w_j(p)) . $
$q=0$ 给出辛体积的局部化和精确驻相公式；低阶 $N<m$ 的相应权和为零。

等变指标的次级版本由 Bismut–Goette 插值 $Phi_s(theta,theta';x)$ 描述。其双曲余切组合在避开共振格点时等于绝对收敛的 Mittag–Leffler 级数
$ sum_(k in bb(Z)) frac(s theta', lr((2 pi k+theta+s theta')) lr((i(2 pi k+theta+theta')+x))) . $
当 $s -> 0$ 时，非共振极限为零，共振极限为 $1/(i theta'+x)$，而在共振点沿 $theta' -> 0$ 可用级数取可去奇点极限并研究全纯性。
