== 量子矩阵、辫化结构与有理 qKZ 方程

设 $R$ 为交换环，$q in R^times$。

#definition[量子矩阵代数][在任一 $R$-代数中，称四元组 $(a,b,c,d)$ 为量子矩阵四元组，若
$ a b=q b a, quad a c=q c a, quad b d=q d b, quad c d=q d c, quad b c=c b, quad a d-d a=(q-q^(-1))b c. $
量子矩阵代数是由这些关系给出的迭代 Ore 扩张
$ M_q(2;R)=(R[b,c][a;sigma_a,0])[d;sigma_d,delta_d]. $
其量子行列式定义为 $op("det")_q=a d-q b c$。]

#theorem[量子矩阵与量子特殊线性群][该代数具有上述关系的商表示与泛性质，并具有 PBW 基
$ lr(\{b^i c^j a^m d^n | (i,j,m,n) in bb(N)^4\}). $
矩阵乘法型余乘由
$ Delta(a)=a times.o a+b times.o c, quad Delta(b)=a times.o b+b times.o d, quad Delta(c)=c times.o a+d times.o c, quad Delta(d)=c times.o b+d times.o d $
给出，余单位取单位矩阵的四个元素。它们使 $M_q(2;R)$ 成为双代数，并使量子平面成为右余模代数。量子行列式是中心群样元，满足 Laplace 余子式恒等式；商代数
$ "SL"_q(2;R)=M_q(2;R)/lr((op("det")_q-1)) $
是 Hopf 代数，并对行列式为一的四元组具有泛性质。当 $q^2!=1$ 时，其平方对极不是恒等映射。]

#proof[两次 Ore 扩张给出商表示、PBW 基及生成元上的唯一延拓。余乘、余单位和量子平面的余作用直接由矩阵乘法关系验证；量子行列式的中心性、群样性及其商代数的 Hopf 结构来自余子式恒等式。平方对极可写成对角生成元的缩放，故在 $q^2!=1$ 时非平凡。]

再设 $K$ 为交换环，$A$ 为含幺结合 $K$-代数，并假定所出现的标量均可逆。

#definition[Yang 有理 $R$ 矩阵][设 $I$ 为指标集，$rho:S_I -> A^times$ 为对称群的表示。令 $P_(a b)$ 为换位 $(a,b)$ 的像，定义
$ R_(a b)(u;eta)=(u+eta)^(-1)lr((u dot 1+eta dot P_(a b))). $
其归一化形式取 $eta=1$。]

换位元满足对合性、不相交支撑交换性及辫关系。有理 $R$ 矩阵关于两条腿对称，在谱零点退化为换位元，并满足酉性
$ R_(a b)(u;eta)R_(a b)(-u;eta)=1. $
若 $P_(a b)!=1$、$eta!=0$ 且分母非零，则
$ R_(a b)(u;eta)R_(a b)(v;eta)=1 arrow.l.r.double u+v=0. $
不相交支撑上的矩阵彼此交换，并满足加法参数、谱差及杂质形式的 Yang–Baxter 方程。

范畴化地，若幺半范畴中的自同构 $c:X times.o X -> X times.o X$ 满足
$ c_(12)c_(23)c_(12)=c_(23)c_(12)c_(23), $
则其在张量幂上的局部交叉给出辫群表示
$ B_n -> op("Aut")(X^(times.o n)). $
若 $c^2$ 为恒等映射，所得表示下降为对称群表示；辫化幺半范畴中的自身辫化以及线性 $R$ 矩阵均给出相应塔结构。

对角型辫化矩阵 $Q$ 给出多阶双特征 $chi_Q$，并在 Nichols 代数 $cal(B)(Q)$ 上诱导辫化交换子
$ [x,y]_c=x y-chi_Q(d_1,d_2)y x $
其中 $x,y$ 分别齐次于次数 $d_1,d_2$。它满足辫化 Leibniz 规则和结合缺陷公式；当 $chi_Q(d_1,d_2)chi_Q(d_2,d_1)=1$ 时还满足颜色 Jacobi 恒等式。由一次生成元经此交换子生成的最小子模称为 Nichols 辫化李代数。域上 Nichols 代数有限维时，该李代数亦有限维；在特征零且某个 $q_(i i)=1$ 并具有非平凡相互辫化时，它反而无限维。

设 $T$ 为加法交换群，$V=K^M$。二点算子可嵌入 $V^(times.o N)$ 的任意两条腿，支撑不相交的嵌入彼此交换。差型 $R$ 矩阵满足酉性 $R(d)R^((21))(-d)=1$，而差型 Yang–Baxter 方程可提升到任意三条不同的腿。固定一条腿并将其余因子按指定次序排列，得到 qKZ 传输算子 $Z_j(w;kappa)$；左右移动参数拼接后得到双手征形式。

在 Yang 有理情形，以位点 $0$ 为杂质位点，粒子位点为 $1,dots,N$。令
$ M_j(u;u_0,kappa)=product_(k>j)R_(j+1,k+1)(u_j-u_k-kappa;eta) R_(j+1,0)(u_j-u_0;eta) product_(k<j)R_(j+1,k+1)(u_j-u_k;eta), $
其中乘积按粒子指标递增排列。

#theorem[qKZ 零曲率与有理单值关系][若 $R$ 满足差型 Yang–Baxter 方程，则任意不同位点上的传输算子满足离散零曲率关系；双手征形式及其左右手部分分别满足相应移位关系。对 Yang 有理 $R$ 矩阵，在所有分母非零时有
$ M_i(u-kappa e_j)M_j(u)=M_j(u-kappa e_i)M_i(u). $
二粒子逆命题表明，在非退化配置下，交换关系反过来迫使相应的谱移恒等式成立。]

#proof[腿嵌入将三项 Yang–Baxter 恒等式搬运到任意三条腿。将有序积在指标 $i,j$ 处分拆后，列表交织关系逐次交换各 $R$ 因子，边界因子则由不相交支撑处理；二粒子情形归结为单个 $R$ 矩阵乘积的精确逆命题。]

一般六顶点矩阵由三个 Boltzmann 权确定，对腿交换不变，乘积仍为六顶点型，并具有精确的归一化 Yang–Baxter 多项式判据。双曲与三角 XXZ 矩阵是其特例；经谱规范变换和腿翻转后，它们与 $U_q(frak(s l)_2)$ 基本模上的 Baxter 化算子相接。

XXX 链中，Pauli 点积等于 $2P_(i j)-1$，总自旋生成元及全局自旋翻转均与之交换。其有理矩阵为 $(u-c)^(-1)(u dot 1-c dot P_(i j))$，多项式 Yang–Baxter 方程精确等价于 $c^2(u+w-v)=0$；相应 Cayley 自旋交换矩阵对实耦合满足酉性。Lax 矩阵的 RTT 关系、子链单值矩阵和辅助空间迹恒等式给出代数 Bethe 构造。格点可和性与一致优超级数保证离壳 Bethe qKZ 向量在非共振域内全纯；该向量满足循环移位方程和 qKZ 差分方程，而转移算子彼此交换并可分解为有序 $R$ 矩阵积。
