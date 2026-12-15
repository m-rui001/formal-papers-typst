== 双曲多面体、超立方体平铺与超凯勒调和态射

#definition[视球与半理想棱柱][
设 $B$ 为洛伦兹形式。正光锥 $lr(\{ l | B(l,l)=0,\ l_0>0 \})$ 中向量 $l$ 所定的视球为
$ H_l = lr(\{ x | B(x,l)=-1 \}) $，
有向点—视球距离为 $log(-B(x,l))$；点—超平面、超平面—视球及两视球间的有向距离由反双曲正弦与对数类似给出。双曲距离型函数的标准形式为 $rho(x)=op("arsinh")(b cosh(x-a))$。半理想双曲棱柱由上下两个理想三角形及六个视球弧参数 $(l_(12),l_(23),l_(31);r_1,r_2,r_3)$ 确定，其各顶点链环为欧氏三角形，记三个上二面角为 $phi_i$，三个链环角为 $omega_i$。
]

#theorem[双曲体积与三角剖分][
令 $Lambda(theta)=-integral_0^theta log abs(2 sin t) dif t$ 为 Lobachevsky 函数。半理想棱柱的体积为
$ V(P)=1/2 lr( sum_(i=1)^3 (Lambda(phi_i)+Lambda(omega_i)) + Lambda(phi_1+phi_2+phi_3-pi) ) $。
沿视球参数 $r_k$ 变分时满足 Rivin--Leibon 广义 Schläfli 公式；对应的离散 Hilbert--Einstein 作用量 $S$ 的第一变分等于 $2pi-omega_k$，且其 Legendre 对偶的 Hessian 负定。理想四面体的体积由 Bloch--Wigner 双对数在交比处的值给出，并满足 Milnor 角和公式；对任意 $z in bb(C)$，
$ D(z)=Lambda(op("arg") z)+Lambda(op("arg")(1-z^(-1)))+Lambda(op("arg")((1-z)^(-1))) $。
该体积在 $"PGL"(2,bb(C))$ 下不变，在复共轭或单位圆反演下变号，并具有 $S_4$ 交错对称性；其绝对值的唯一最大值为 Gieseking 常数 $3Lambda(pi/3)$，在正理想四面体处取得。对于亏格 $g>1$、$n$ 个尖点的曲面，理想三角剖分满足 $3abs(F)=2abs(E)$ 与离散 Gauss--Bonnet 恒等式；可容许锥角条件为 $mu_i>0$ 且 $sum_i mu_i < 2pi(n+2g-2)$，相应变分 Hessian 在行和负时严格负定。
]

#definition[超立方体平铺][
轴平行闭超立方体为
$ Q(c,r)=product_(i=1)^n lr([c_i-r/2,c_i+r/2]) $。
称集合 $cal(T)$ 为平铺，若每个 $r>0$，这些闭超立方体覆盖 $bb(R)^n$，且任意两个不同块的闭交集体积为零。若任意两块不同平铺块不共用一个完整面，则称平铺是单侧的；若同一边长的任意两块可由符号置换矩阵诱导的仿射变换 $S x+v$ 互换，则称其为等传递的。格平铺的中心集合对每个边长都是某个非奇异矩阵 $B$ 所定格 $B bb(Z)^n$ 的平移。
]

#theorem[平铺的可数性与格结构][
任意超立方体平铺都是可数的；若其边长具有正下界，则它在每个有界集上局部有限。非奇异矩阵 $B$ 下 $lr([0,1))^n$ 的像是格 $B bb(Z)^n$ 的加法基本域；若可测集 $C$ 的格平移几乎处处覆盖全空间且其体积不超过 $abs(op("det") B)$，则 $C$ 也是基本域。每个格平铺都是等传递的。Bölcskei 猜想进一步断言：对任意 $0<q<p$，存在唯一的等传递单侧平铺，其边长仅取 $q,p$，且两种边长均出现。
]

#definition[水平弱共形与超凯勒结构][
设 $E,F$ 为欧氏向量空间。线性映射 $L:E->F$ 称为以 $lambda>=0$ 为伸缩因子的水平弱共形映射，若 $lambda=0$ 时 $L=0$，而 $lambda>0$ 时 $L$ 满射且对所有 $u,v in (op("ker") L)^perp$ 有
$ chevron.l L u, L v chevron.r = lambda^2 chevron.l u, v chevron.r $。
流形上的映射若每点可微且微分为相应的水平弱共形线性映射，则称水平弱共形；若伸缩因子处处为正，则称水平共形。连续映射若拉回目标上的局部调和函数为源上的调和函数，称为调和态射。实向量空间上的超复结构由三个满足四元数关系的几乎复结构 $I,J,K$ 构成；若它们保持度量称超埃尔米特，若三者均为 Kähler 结构（即均与 Levi-Civita 联络平行）则称超凯勒结构。非平凡目标上，水平弱共形的伸缩因子唯一；因子为 $1$ 时恰为满射部分等距。
]

#theorem[调和态射与超凯勒矩映射][
设 $phi:M->N$ 为 $C^2$ 映射。在目标局部具有调和二阶射流时，Fuglede--Ishihara 定理给出：$phi$ 是调和态射当且仅当它是调和映射且水平弱共形；此时若伸缩因子为 $lambda$，则
$ Delta_M (u compose phi)(x) = lambda(x)^2 Delta_N u(phi(x)) $。
Kähler 流形间的伪全纯映射是调和映射（Lichnerowicz 定理）；二维黎曼流形上的黎曼--埃尔米特几乎复结构自动平行。超凯勒流形上的三全纯 Killing 场 $X$ 的矩映射 $mu$ 满足如下方向梯度恒等式，其中记 $J_a=a_0 I+a_1 J+a_2 K$：
$ nabla chevron.l a, mu chevron.r_x = J_a X_x $。
其三个分量的梯度两两正交且长度均为 $norm(X_x)$，故 $mu$ 是以 $x -> norm(X_x)$ 为伸缩因子的水平弱共形调和映射；在 $X$ 处处非零时更强为水平共形调和态射。作为显式情形，四元数 Hopf 映射
$ pi_("Hopf")(q)=1/2 lr( chevron.l I(q dot i), q chevron.r, chevron.l J(q dot i), q chevron.r, chevron.l K(q dot i), q chevron.r ) $
是以 $norm(q)$ 为伸缩因子的调和态射，满足 Bessel 界 $norm(pi_("Hopf")(q)) <= 1/2 norm(q)^2$；在单个四元数上它给出 $S^3(1)$ 到 $S^2(1/2)$ 的满射。此外，Hitchin 定理断言超埃尔米特结构为超凯勒当且仅当三个基本二形式闭，且此时单位方向给出一个由 Kähler 结构组成的扭量球面。
]
