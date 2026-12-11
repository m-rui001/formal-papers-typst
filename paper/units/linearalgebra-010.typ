== 内自同态与外代数

先设 $R$ 为环，$M$ 为左 $R$-模；外代数部分均假定 $R$ 交换。

#definition[不变子商与有限滤过][
设 $f in op("End")_R(M)$。若 $P,Q$ 为 $f$-不变子模，则它诱导
$ f_(M/P)(x+P)=f(x)+P, quad f_(Q/P)(x+(P inter Q))=f(x)+(P inter Q). $
滤过是子模链 $0=F_0 subset.eq F_1 subset.eq dots.h subset.eq F_n=M$。若 $f(F_i) subset.eq F_i$，称 $f$ 保持该滤过；若 $f(F_(i+1)) subset.eq F_i$，称其严格降阶；若对 $x in F_(i+1)$ 有 $f(x)-x in F_i$，称其幂幺。
]

在交换情形，这些诱导映射与加法、幂、标量及多项式求值相容。典范同构 $Q/(P inter Q) arrow.l.r.double (Q+P)/P$ 将子商映射变为商映射在 $(Q+P)/P$ 上的限制。

#lemma[滤过谱分解][
沿 $n$ 步滤过，严格降阶自同态满足 $f^n=0$。若 $f$ 保持滤过，且多项式 $p_i$ 零化第 $i$ 个分次自同态 $f_i$，则 $product_(i<n) p_i$ 零化 $f$。在域上的有限维情形，$f$ 的特征多项式是各 $f_i$ 特征多项式之积，迹为各迹之和，行列式为各行列式之积。
]
#proof[对滤过逐层归纳，子商上的零化子相乘便零化整体。取与滤过相容的基后，矩阵呈分块上三角形，故谱不变量按分次相乘或相加。]

幂幺自同态可逆。核链与像链的稳定指标分别记为 $op("asc")(f)$ 与 $op("dsc")(f)$；二者同时有限当且仅当 $f$ 是 Drazin 可逆的，此时指标相同，$M$ 分解为 $op("ker")(f^d)$ 与稳定像的直和。当 $2$ 可逆时，幂等元与对合通过 $2e-1$ 及 $(1+s)/2$ 对应；Cayley 变换 $cal(C)(f)=(1+f)(1-f)^(-1)$ 及其逆给出相应定义域间的双射。在交换情形，对任意双线性型，$cal(C)(f)$ 保型当且仅当 $f$ 斜伴随。

#definition[外代数的基本运算][
设 $V$ 为 $R$-模，记其外代数为 $Lambda(V)$，以 $epsilon_v$ 表示左乘一次生成元。对 $phi in V^*$，左内收缩 $iota_phi$ 是满足 $iota_phi(epsilon_v)=phi(v)$ 的降次运算；高次收缩由 $Lambda(V^*)$ 的泛性质延拓。欧拉算子 $E$ 在 $q$ 次齐次元上乘以 $q$。双线性型 $B$ 正交分级延拓为 $B_Lambda$。若 $V$ 有限自由、$B$ 非退化且 $op("vol"):Lambda^m V arrow.l.r.double R$ 为体积同构，则 Hodge 星由 $B_Lambda(x,star_(l,m-l)y)=op("vol")(x y)$ 唯一确定，并定义
$ Delta(B,op("vol"))=B_Lambda(op("vol")^(-1)(1),op("vol")^(-1)(1)). $
给定配对基及其生成元 $theta_i,bar(theta)_i$，Berezin 积分 $op("Int")_b$ 是依序作两个坐标收缩后取常数项。
]

若 $x,y$ 的次数分别为 $p,q$，则
$ x y=(-1)^(p q)y x. $
奇次齐次元的平方为零，偶次齐次元位于中心；高次收缩按次数降低，并与反转后的行列式配对一致。欧拉算子与 Lagrange 恒等式满足
$ E(epsilon_u omega)=epsilon_u omega+epsilon_u E(omega), quad epsilon_u iota_phi(omega)+iota_phi epsilon_u(omega)=phi(u)omega. $
对有限基 $b$ 还有 $E=sum_i epsilon_(b_i)iota_(b_i^*)$。外基的换基系数是过渡矩阵的子式，交叉符号控制外基乘积；在对称非退化时，$B_Lambda$ 的伴随性给出结合的左内乘。

#theorem[Berezin 行列式与 Hodge 星][
对有限指标集 $kappa$、配对基 $b$ 及矩阵 $A$，有
$ op("Int")_b lr(( product_(i in kappa) product_(j in kappa) (1-A_(i j)bar(theta)_i theta_j) ))=op("det")(A). $
若 $V$ 有限自由，$B$ 对称非退化，且 $k+l=m$，则 $Delta(B,op("vol"))$ 是单位，并且
$ Delta(B,op("vol"))star_(l,k)(star_(k,l)x)=(-1)^(k l)x, quad Delta(B,op("vol"))B_Lambda(star_(k,l)x,star_(k,l)y)=B_Lambda(x,y). $
]
#proof[Berezin 展开中只有排列项存活，其 Grassmann 符号恰给出行列式。Hodge 恒等式则由定义配对、顶次楔积的交错性以及非退化性唯一确定。]

相应的截断指数与复指数型恒等式也给出同一行列式。各次数的星算子拼成全代数上的线性自同构；秩二的洛伦兹型与欧氏型分别给出 $Delta=-1$、$star^2=op("id")$ 及 $Delta=1$、$star^2=-op("id"))$。

取四元基 $b$。固定 $v$ 的 $alpha$-平面由 $w mapsto v w$ 的像组成，$phi$ 的 $beta$-平面是 $iota_phi$ 在二次外幂上的核。以 $x_(i j)$ 记标准坐标，令
$ Q_b(x)=x_(01)x_(23)-x_(02)x_(13)+x_(03)x_(12). $
任意交换环上均有 $x x=2Q_b(x)op("vol")_b$，故纯楔积满足 $Q_b=0$；在域上，这一条件又等价于可分解性，非零 $phi$ 的整个 $beta$-平面均由此可分解。若 $2$ 可逆，秩四 Hodge 星把二次外幂正交直和分解为两个秩三的自对偶与反自对偶部分，并满足
$ 2Q_b(x)=B_(Lambda^2)(x_(+),x_(+))-B_(Lambda^2)(x_(-),x_(-)). $
坐标展开给出上述 Plücker 关系；例如 $b_(01)+b_(23)$ 是不可分解的自对偶双向量。

此外，在平方自由代数上令 $L$ 为乘以所有一次生成元之和。若 $2d<r$，特征零时 $L$ 在 $d$ 次部分单射；特征 $p$ 时其核由低 $p-1$ 次部分经 $L^(p-1)$ 的像组成，特别在 $d+1<p$ 时仍单射。顶次积分按自同态的行列式缩放，Künneth 纤维积分满足推拉公式，而 $Lambda(V) times.o_R L$ 带有满足超 Jacobi 恒等式的分次 Lie 括号。有限自由外代数是 Frobenius 代数，域上有限维时自内射；其增广理想幂零，socle 由顶次元刻画。齐次左理想必为双边理想，非平凡环上外单项式理想与下闭集族反序对应；初始子模与一般初始子模保持 Hilbert 函数，后者在 Zariski 开集上恒定，并在无限域上唯一且可达到。
