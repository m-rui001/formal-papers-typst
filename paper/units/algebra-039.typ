== 李超代数的结构、余同调与表示

设 $R$ 为交换环。超空间是带有内部直和分解 $V=V_0 plus V_1$ 的 $R$-模，齐次元 $x in V_i$ 的奇偶性记为 $abs(x)=i$。李超代数是在超空间上赋予 $R$-双线性括号，使 $[L_i,L_j] subset.eq L_(i+j)$，并满足
$ [x,y]=-(-1)^(i j)[y,x], quad (-1)^(i k)[x,[y,z]]+(-1)^(j i)[y,[z,x]]+(-1)^(k j)[z,[x,y]]=0, $
其中 $x,y,z$ 的奇偶性分别为 $i,j,k$。态射保持分次和括号；分次理想可作商，核、像、直积及生成子代数均继承相应结构。普通李代数是纯偶情形，结合分次代数取超交换子为括号，块矩阵的棋盘分次给出经典矩阵李超代数。Hom-Lie 与 Hom-Malcev 版本由偶扭曲映射给出。满足 $[Q,Q]=0$ 与 $op("ad")_Q^2=0$ 的奇元给出 BRST 微分，其闭元、恰当元及精确换位恒等式构成特征自由的同调结构。

泛包络超代数 $U(L)$ 是张量代数模去齐次生成元关系
$ iota(x)iota(y)-(-1)^(i j)iota(y)iota(x)=iota([x,y]) $
所得的商。典范映射 $iota:L -> U(L)$ 保持分次；任何保奇偶且把括号送到超交换子的线性映射，唯一延拓为分次代数同态。

#theorem[超 Poincaré–Birkhoff–Witt 定理][
设 $K$ 为特征零域，$x_1,dots,x_r$ 与 $theta_1,dots,theta_s$ 分别为 $L_0$ 与 $L_1$ 的有序基。则
$ iota(x_1)^(n_1)dots.c iota(x_r)^(n_r)iota(theta_1)dots.c iota(theta_s), quad n_a in bb(N), $
其中奇生成元各至多出现一次，构成 $U(L)$ 的 $K$-基；特别地，$iota$ 为单射。
]
#proof[
利用定义关系把任意字按齐次基的次序重排，奇元的平方则化为偶元。对重排过程中的非标准相邻对作归纳，即得标准单项式的张成性与线性无关性。
]

若 $L=N plus B$ 是互补分次李超子代数的直和，则乘法给出 $U(N) times.o_K U(B) tilde.eq U(L)$，相应的特征诱导商是自由 $U(N)$-模。若 $B$ 是不变超对称形式，$e_a,e'_a$ 为对偶齐次基，则二次 Casimir 元
$ C=sum_a iota(e'_a)iota(e_a) $
是偶的中心元。自由呈现 $pi:F arrow.r.twohead L$ 还给出
$ M(L)=([F,F] inter op("ker")pi)/[F,op("ker")pi), $
其同构类型与呈现无关；对中心分次理想有相应的五项正合列，而上中心是使商可实现的最小分次理想。

外代数上的内缩并无需选取基。零次增广与缩并的复合给出自然配对，不同外次数彼此正交；有限有序基诱导的外基与对偶外基双正交，相应伴随算子反转次数。

#theorem[外代数上的自然结构][
设 $frak(g)$ 为具有有限有序基的李 $R$-代数。则 $Lambda(frak(g)^*)$ 上存在唯一的奇分次导子 $upright("d")$，其次数为 $1$，并在一次形式上满足
$ chevron.l upright("d")alpha, x and y chevron.r=-alpha([x,y]). $
它与基的选取无关，满足 $upright("d")^2=0$，使外代数成为 Koszul 交换微分分次代数，且 $upright("d")=0$ 当且仅当 $frak(g)$ 交换。另一方面，任意李代数 $L$ 的 $Lambda(L)$ 上有 Schouten–Nijenhuis 括号，使其成为 Gerstenhaber 代数；把 $Lambda^(i+1)L$ 置于次数 $i$ 后得到整数分次李超代数，且该括号恒为零当且仅当 $L$ 交换。
]

超斜对称双线性形式 $omega$ 称为闭的，若齐次元满足
$ (-1)^(i k)omega(x,[y,z])+(-1)^(k j)omega(z,[x,y])+(-1)^(j i)omega(y,[z,x])=0. $
非退化闭超斜对称形式给出拟 Frobenius 结构；其偶、奇情形分别称为正交辛与旁辛情形。拉格朗日理想是等于其正交补的分次理想，强极化由一个拉格朗日理想及互补的拉格朗日分次子模组成。有限维齐次拟 Frobenius 李超代数带有典范的无挠平坦联络。

#theorem[拉格朗日扩张的刻画][
设 $K$ 为域。有限维强极化正交辛拟 Frobenius 李超代数同构于其拉格朗日理想之商的一个 $T^*$ 扩张，其联络为商联络，扩张数据由循环超 $2$-上闭链给出；闭性恰对应于该上闭链的循环性。旁辛情形由奇偶平移后的 $Pi T^*$ 扩张给出同一刻画。
]

特征零域上的李共形超代数是具有偶平移算子的分次 $K[X]$-模，其 $n$-乘积给出形式括号
$ [a_lambda b]=sum_(n>=0)(n!)^(-1)(a_(n)b)lambda^n. $
共形自同态代数带有一般线性 $lambda$-括号，共形导子、拟导子及各类中心化子构成相应的分次子模。

在 Cartan 空间 $bb(k)^(n|m)$ 上取标准超双线性形式
$ (Lambda,Lambda')=sum_i a_i a'_i-sum_j b_j b'_j. $
各向同性根为 $plus.minus(epsilon_i-delta_j)$，偶 Weyl 群为 $S_n times S_m$，它们与根反射组成 Weyl 群胚。参数为 $kappa$ 的 Sergeev–Veselov 作用沿根方向作平移：正根反射作用于超平面 $(Lambda,epsilon_i-delta_j)=0$，负根反射作用于 $(Lambda,epsilon_i-delta_j)=1+kappa$。

#theorem[Sergeev–Veselov 轨道有限性][
设 $bb(k)$ 为特征零域且 $kappa != 0$。该 Weyl 群胚作用的所有轨道均有限，当且仅当不存在互素整数 $p,q$ 满足
$ 1<=p<=m, quad 1<=q<=n, quad q kappa=-p. $
同一判据适用于各向同性根群胚；缩放参数作用及其变体亦然。
]
#proof[
先利用满群胚轨道关于偶 Weyl 群的分解归约到各向同性群胚。再比较标准作用与缩放作用在 $kappa=-p/q$ 时的对应，并逐根分析反射超平面，负特殊参数恰为产生无限轨道的障碍。
]

设 $K$ 为特征零域。三角分解由纯偶交换 Cartan 子代数 $H$ 及分次幂零部分 $n_-,n_+$ 组成，并带有使 $n_-$ 严格负权的正则分次元。Cartan 线性形式 $lambda$ 延拓为正 Borel 子代数的特征 $chi_lambda$，从而定义超 Verma 模
$ M(lambda,p_0)=U(L)/U(L)(op("ker")chi_lambda). $
其最大真分次子模记为 $J(lambda,p_0)$，商记为 $L(lambda,p_0)$。

#theorem[最高权不可约商][
任何含有权为 $lambda$、奇偶性为 $p_0$ 的最高权向量的不可约分次李超模，均同构于 $L(lambda,p_0)$。此外，
$ L(lambda,p_0+1) tilde.eq Pi L(lambda,p_0), $
而 $L(0,p_0)$ 是平凡模；两个最高权不可约商同构，当且仅当其权与生成元奇偶性分别相同。
]

正则分次元把最高权向量与其严格降权部分分离，故每个真作用稳定子模都落在降权张成中；取最大真子模并应用 Verma 模的泛性质即得上述分类。权空间有限维时，形式特征与超特征分别以偶、奇维数之和与差为系数，并在直和下相加。

在除幂 Grassmann 超代数 $Lambda_R(m,n)=Gamma_R(R^m) times.o_R Lambda_R(R^n)$ 中，坐标超导数生成 $W_R(m,n)$；偶维情形下，Hamiltonian 映射的像给出 $H_R(2k,2t)$，并把 Witt 括号对应到 Poisson 超括号。有限维奇中心 Heisenberg 李超代数在任意域上同构于标准模型，偶中心情形则在特征非二的二次闭域上分类。秩二仿射李代数与 $"gl"(1|1)$ 分别给出非零上同调微分和非零中心 Casimir 元的具体见证。
