== 双代数、Hom-双代数及其导子

设 $R$ 为交换环。双代数在同一加法群上携带两种双线性乘法，并以混合结合恒等式代替单一结合律。

#definition[双代数与 Hom-结合双代数][
设 $A$ 为加法交换群，带双加法运算 $x tack.l y$ 与 $x tack.r y$。若 $A$ 也是 $R$-模且两运算均为 $R$-双线性，则称 $A$ 为 $R$-双代数。保持两运算的线性映射称为同态，线性同构称为等价。结合双代数满足
$ (x tack.l y) tack.l z = x tack.l (y tack.l z), quad (x tack.l y) tack.l z = x tack.l (y tack.r z), quad (x tack.r y) tack.l z = x tack.r (y tack.l z), $
$ (x tack.l y) tack.r z = x tack.r (y tack.r z), quad (x tack.r y) tack.r z = x tack.r (y tack.r z). $
给定线性自同态 $alpha$，把每个等式左端最外层运算的右输入换成 $alpha(z)$，并把右端最外层运算的左输入换成 $alpha(x)$，所得五式定义 Hom-结合双代数。若 $alpha$ 还保持两种乘法，则称该结构为乘法性的。满足 $x tack.l e=x$ 与 $e tack.r x=x$ 的元素称为 bar-单位；Hom 版本要求 $x tack.l e=alpha(x)=e tack.r x$，严格版本还要求 $alpha(x)=x$。
]

子代数、理想、商、零化子、幂及幂零性分别由双边封闭条件和迭代子模定义，两种零乘法给出零双代数。左、右置换代数分别满足 $(x dot y) dot z=(y dot x) dot z$ 与 $x dot (y dot z)=x dot (z dot y)$。Hom-Zinbiel 代数由一个运算及右端含两个交换项的 Hom-结合恒等式定义；Hom-树状代数由两个运算及三条分裂的 Hom-结合关系定义。双翼代数则由一个结合乘法与另一运算之间的混合结合关系定义。

#proposition[结构桥接][
相反结构交换并翻转两种乘法，即两种新乘积分别为 $y tack.r x$ 与 $y tack.l x$，Hom 情形不改变 $alpha$。结合双代数取 $alpha=1_A$ 即成为 Hom-结合双代数。沿双代数自同态 $alpha$ 作 Yau 扭曲，就是以 $alpha$ 复合原有两种乘法；乘法性且 $alpha$ 可逆的 Hom-结合双代数可由 $alpha^(-1)$ 解扭，两种构造在相应条件下互逆。

令 $C(x,y)=x tack.l y-y tack.r x$，则结合双代数满足右 Leibniz 恒等式
$ C(C(x,y),z)=C(C(x,z),y)+C(x,C(y,z)). $
每个双结合代数都是左对称双代数；两种乘法相同时，左对称与双结合情形分别恢复左预 Lie 代数与结合代数。幂零指数不超过 $3$ 的双代数必为双结合代数。这两类结构对直积、零结构、商及线性等价封闭。

Hom-Zinbiel 代数与对称 Hom-树状代数之间有典范双射，其总乘法是 Hom-结合的。若 $P$ 为左置换代数、$A$ 为结合代数，则 Kolesnikov--Pozhidaev 张量积 $P ⊗_R A$ 是双代数，其纯张量乘法为
$ (p ⊗ a) tack.r (q ⊗ b)=(p dot q) ⊗ (a b), quad (p ⊗ a) tack.l (q ⊗ b)=(q dot p) ⊗ (a b). $
若 $P$ 还结合，则该张量积是双结合代数；若 $B$ 交换，则 $P ⊗_R B$ 还可赋予左置换乘法。
]

#definition[导子、双导子与形心][
双代数导子 $d$ 对两种乘法均满足 Leibniz 法则。双结合代数的双导子 $delta$ 满足
$ delta(x tack.r y)=delta(x tack.l y)=delta(x) tack.l y+x tack.r delta(y). $
给定 $rho,tau,sigma in R$，参数导子满足
$ rho dot d(x tack.l y)=tau dot (d(x) tack.l y)+sigma dot (x tack.l d(y)), $
右乘法的公式相同。对 Hom-结合双代数，$alpha^k$-导子还须与 $alpha$ 交换，并满足
$ D(x tack.l y)=D(x) tack.l alpha^k(y)+alpha^k(x) tack.l D(y), $
右乘法同理。结合三重 $alpha^k$-导子要求左右三重乘积的 Leibniz 缺陷均为零；Jordan 型只检验第一、第三变量相同的情形，广义型再以一个三重导子代替相应位置上的导子。

与 $alpha$ 交换的线性自同态 $psi$ 称为 $alpha$-形心，若
$ psi(x tack.l y)=psi(x) tack.l alpha(y)=alpha(x) tack.l psi(y), $
右乘法同理。二次形心以 $psi(x) tack.l alpha(y)=psi(x) tack.l psi(y)=alpha(x) tack.l psi(y)$ 代替该条件。扭中心由所有使 $alpha(x)$ 在两侧对两种乘法均零化 $A$ 的元素组成；中心导子的像落在扭中心内，并在所有乘积上为零。置换代数的左、右导子分别满足
$ D_L(x dot y)=x dot D_L(y)+y dot D_L(x), quad D_R(x dot y)=D_R(x) dot y+D_R(y) dot x. $
]

#proposition[算子闭包与内算子][
主要导子、双导子、参数导子、三重导子、形心、扭中心及中心导子空间均构成子模。参数导子在 $(rho,tau,sigma)=(1,1,1)$ 时就是普通导子，在 $(0,0,0)$ 时包含全部线性自同态；两个同参数导子的换位子是参数为 $(rho^2,tau^2,sigma^2)$ 的导子，单位倍缩放参数不改变其子模。

若 $D_1$ 与 $D_2$ 分别为 $alpha^k$-与 $alpha^s$-导子，则 $D_1D_2-D_2D_1$ 是 $alpha^(k+s)$-导子，故 $op("Der")_(alpha^0)(H)$ 是 Lie 子代数。在乘法性 Hom-结合双代数中，若 $alpha(f)=f$，则
$ op("ad")_(f,k)(g)=alpha^k(g) tack.l f-f tack.r alpha^k(g) $
是 $alpha^(k+1)$-导子。若 $phi$ 为 $alpha$-形心、$d$ 为 $alpha^k$-导子，则 $phi d$ 为 $alpha^(k+1)$-导子。左右三重乘积均构成 Hom-结合三重系统。

对双结合代数，
$ op("ad")_a(b)=b tack.l a-a tack.r b, quad op("Ad")_a(b)=b tack.r a-a tack.l b $
分别是内导子与内双导子，导子通过换位子作用在双导子子模上。在上述张量积中，$L_q ⊗ d$ 与 $R_q ⊗ d$ 分别由结合代数因子的导子提升为双代数导子与双导子；给定两侧基和左单位后，坐标抽取给出有限支撑分解。Hom-双代数同构通过共轭诱导相应导子、三重导子、形心、扭中心及中心导子子模的线性同构。
]

#theorem[结构常数簇与基变换轨道][
标准自由模 $R^n$ 上的 Hom-结合双代数由两组结构常数 $gamma,delta$ 及扭曲映射的矩阵 $a$ 决定，参数空间为
$ cal(L)_n(R)=R^(n^3) times R^(n^3) times "M"_n(R). $
Hom-结合轨迹 $cal(H)_n(R)$ 是五族齐次三次方程的零点集；乘法性轨迹 $cal(M)_n(R)$ 再加入两族乘法性方程；结合双代数轨迹 $cal(D)_n(R)$ 对应 $a=I_n$，并由五族二次方程刻画。在域上，这些轨迹均为 Zariski 闭集，参数空间是诺特空间。

群 $"GL"_n(R)$ 通过基变换作用于结构常数并保持各轨迹；在域上，每个作用都是 Zariski 同胚。一个结构常数的稳定子同构于相应双代数的自同构群，两个结构常数位于同一轨道当且仅当相应双代数同构。因此三种轨迹的轨道集分别与各自的同构类集合有典范双射；域上每个 $n$ 维 Hom-结合双代数均由某个结构常数实现。
]

#proof[将五条恒等式及乘法性条件在标准基向量上展开，即得到所述多项式方程；Hilbert 基定理给出诺特性。基变换对两种乘法作共轭，对扭曲矩阵作相似变换，因而保持全部轨迹。线性映射保持结构当且仅当它固定相应结构常数，这同时给出稳定子与自同构群的同构以及轨道和同构类之间的对应。]

#example[分离例][
设 $R$ 为非平凡交换环。$R times R$ 上的投影双代数由
$ (x_1,x_2) tack.l (y_1,y_2)=(x_1y_1,x_2y_1), quad (x_1,x_2) tack.r (y_1,y_2)=(x_1y_1,x_1y_2) $
给出。映射 $s(x_1,x_2)=(0,x_2-x_1)$ 对每个 $k$ 都是其 $alpha^k$-导子，却不是 $alpha$-形心；恒等映射不是 $alpha^k$-导子，扭中心为零。

在 $bb(Q)$ 上，多项式左置换代数的乘法为 $p dot q=p(0)q$；它非交换且不是右置换代数。它与有理系数多项式代数作张量积后，恒等映射与形式导数的张量积给出非零导子，而
$ p ⊗ f arrow.r p(0) dot (1 ⊗ f') $
是非零左导子但不是右导子。非平凡交换半环上的 $R times R$ 还带有扭曲映射非恒等的非零乘法性 Hom-Zinbiel 结构；整数乘法配恒等扭曲则不满足 Hom-Zinbiel 或 Hom-树状恒等式。
]
