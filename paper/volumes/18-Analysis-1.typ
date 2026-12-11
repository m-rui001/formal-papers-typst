#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（1/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（1/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 9698 个模块的内容，分为 555 节，涵盖 Special Functions、PDE、复数、ODE、Matrix、Fourier、Sobolev、赋范、正交多项式、Inner Product Space、Spectral、算子代数分类、Harmonic Analysis、解析 o-极小性、凸分析、非线性抛物型方程正则性，等 271 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Special Functions 649 个模块；PDE 581 个模块；复数 564 个模块；ODE 489 个模块；Matrix 434 个模块；Fourier 431 个模块；Sobolev 357 个模块；赋范 210 个模块；正交多项式 206 个模块；Inner Product Space 196 个模块；Spectral 180 个模块；算子代数分类 175 个模块；Harmonic Analysis 160 个模块；解析 o-极小性 159 个模块；凸分析 137 个模块；非线性抛物型方程正则性 135 个模块。]
#pagebreak()
== 分析中的正则性、耗散与逼近结构

设 $R$ 为环，$x,lambda in R$，$n in bb(N)$。定义退化下降阶乘
$ (x)_(n,lambda) = product_(k=0)^(n-1) (x-k lambda). $
它满足 $(x)_(0,lambda)=1$ 以及
$ (x)_(n+1,lambda)=(x)_(n,lambda)(x-n lambda)=x(x-lambda)_(n,lambda). $
在域 $F$ 中，若 $lambda != 0$，则 $(x)_(n,lambda)=lambda^n(x/lambda)_n$；而 $(x)_(n,0)=x^n$，$(x)_(n,1)$ 是经典下降阶乘。对实参数 $lambda != 0$，定义
$ e_lambda(u)=(1+lambda u)^(1/lambda). $

#theorem[退化指数与平方根正则性][
设 $lambda>0$，并令 $I_lambda=(-1/lambda,infinity)$。函数 $e_lambda$ 在 $I_lambda$ 上正值且属于 $C^infinity$；对任意 $x in bb(R)$，
$ frac(upright("d")^k,upright("d")u^k)(1+lambda u)^(x/lambda) = (x)_(k,lambda)(1+lambda u)^(x/lambda-k). $
特别地，$e_lambda^((k))(0)=(1)_(k,lambda)$。当 $abs(lambda u)<1$ 时，
$ sum_(j=0)^infinity frac((x)_(j,lambda),j!)u^j=(1+lambda u)^(x/lambda), $
且 $lim_(lambda -> 0^+)e_lambda(u)=upright("e")^u$。

另一方面，设 $K$ 在 $[a,b]$ 上非负且绝对连续，$g$ 在该区间上可积，并在 $K$ 的零集上几乎处处非负。若几乎处处有
$ K'(t)<=2sqrt(K(t))g(t), $
则 $sqrt(K)$ 也在 $[a,b]$ 上绝对连续，且几乎处处有 $(sqrt(K))'(t)<=g(t)$。若 $m>0$ 且右端换成 $sqrt(2m K(t))g(t)$，则相应结论为 $(sqrt(2K/m))'(t)<=g(t)$。
]
#proof[
在正底数区间上，实幂函数由指数与对数复合而成，故其光滑性和导数公式可由归纳得到，级数则是带余项的广义二项式展开。平方根情形中，先取 $w_n(t)=sqrt(K(t)+(n+1)^(-2))$；在 $K=0$ 处利用内部极小值原理控制导数，再以 $max(g,0)$ 控制负部并应用控制收敛定理。缩放形式由同一论证直接得到。
]

在伪度量空间 $X$ 中，称 $T:X arrow.r X$ 在 $C subset X$ 上为副压缩算子，如果对每个 $z in C inter op("Fix")(T)$，都有
$ op("dist")(z,T x)<=op("dist")(z,x) $
对所有 $x in C$ 成立，并在 $x in C without op("Fix")(T)$ 时严格小于。若有限选择映射 $phi$ 局部满足 $phi(y) subset.eq phi(x)$，则它定义并集算子
$ T(x)=lr(\{T_i(x) | i in phi(x)\}). $
相应的 Krasnoselskii–Mann 更新为 $lr(\{(1-t)x+t T_i(x) | i in phi(x)\})$；在凸集上且 $t in [0,1]$ 时，它保持该集合。

设 $s(rho,e)$ 为比熵，记其偏导数为 $s_rho$、$s_e$ 等。在 $s_e != 0$ 处定义温度和压强
$ T=(s_e)^(-1), quad p=-frac(rho^2s_rho,s_e), $
并令 $tilde(s)(tau,e)=-s(tau^(-1),e)$。置
$ A=2rho s_rho+rho^2s_(rho rho), quad B=rho s_(rho e), quad C=s_(e e). $
容许热力学状态是指 $rho>0$、$s$ 在该点二阶连续可微、$s_e>0$、$A<0$、$C<0$ 且 $A C-B^2>0$。定义
$ K_M=mat(delim: "(", -A/rho, -B; -B, -rho C), quad g=mat(delim: "(", s_rho; s_e), $
以及 $H_(a,b)=a K_M-b rho g g^upright("T")}$；定压比热满足 $c_p=rho g^upright("T")K_M^(-1)g$。

#theorem[压缩下降与热力学耗散][
设 $(T_i)_(i in iota)$ 是 $C$ 上连续的有限族副压缩算子，$K subset C$ 紧，$z_*$ 是它们的共同固定点。对每个 $epsilon>0$，存在 $delta>0$，使得只要 $x in K$ 且 $op("dist")(x,T_i(x))>=epsilon$，便有
$ op("dist")(z_*,T_i(x))<=op("dist")(z_*,x)-delta. $

在每个容许状态上，$tilde(s)$ 的 Hessian 正定；若开凸集 $U subset (0,infinity) times bb(R)$ 的每一点均为容许状态，则 $tilde(s)$ 在 $U$ 上严格凸。此外，$K_M$ 正定，$c_p>0$，并且
$ H_(a,b) "正定" <=> a>0 "且" frac(a,c_p)-b>0. $
临界误差矩阵 $E=-H_(1,c_p^(-1))$ 不正定，而 $-E$ 半正定并以 $K_M^(-1)g$ 为非零核向量。
]
#proof[
紧性把逐点严格下降转化为统一下降余量。热力学部分先由变量替换计算 $tilde(s)$ 的二阶导数，再用二阶对称矩阵的行列式判据；$H_(a,b)$ 的结论来自秩一修正公式及 $c_p$ 的双线性表示。理想气体以及满足 $b rho<1$ 的余体积气体给出容许状态的具体例子。
]

设 $H$ 为实或复 Hilbert 空间，以 $0<=S<=T$ 表示正算子的 Loewner 序。记 $norm(T)_("nuc")$ 为核范数，$op("tr")(T)$ 为算子迹。

#theorem[正迹类算子的谱展开][
若 $0<=S<=T$，则 $norm(S)_("nuc")<=norm(T)_("nuc")$；若 $T$ 为迹类算子，则 $S$ 也是迹类且紧。正迹类算子的迹是实非负数，并满足
$ op("tr")(T)=sum_i op("Re")lr(chevron.l b_i,T b_i chevron.r)=norm(T)_("nuc"), $
其中右端与 Hilbert 基的选取无关；迹为零当且仅当 $T=0$。若正算子列 $R_n$ 递减、强算子收敛于 $R_infinity$，且 $R_0$ 为迹类，则 $op("tr")(R_n) -> op("tr")(R_infinity)$。

紧正算子 $T$ 具有算子范数意义下的展开
$ T=sum_r mu_r P_(u_r), $
其中 $(u_r)$ 是值域中的正交规范族，$mu_r>0$ 且沿余有限滤子趋于零，$P_(u_r)$ 是秩一正交投影。若 $T$ 为迹类，则 $sum_r mu_r=op("tr")(T)$。此外，若有界算子 $A$ 在 $overline(op("ran")(T^(1/2)))$ 上满足
$ alpha norm(v)^2<=op("Re")lr(chevron.l v,A v chevron.r), $
则 $alpha op("tr")(T)<=op("Re")op("tr")(T^(1/2)A T^(1/2))$。
]
#proof[
核范数单调性由正算子的核分解得到，迹的基无关性则由 Hilbert–Schmidt 判据和 Parseval 恒等式推出。单调强收敛下的迹收敛是 Tannery 型控制收敛定理的应用。紧正算子的谱分解给出秩一展开，而平方根共轭估计由相应二次型不等式逐项求和得到。
]

设 $X$ 为非空紧度量 Borel 空间。连续函数 $sigma:bb(R) arrow.r bb(R)$ 称为 sigmoidal，若 $sigma(t)->0$ 当 $t->-infinity$，且 $sigma(t)->1$ 当 $t->infinity$。给定 $cal(F) subset C(X,bb(R))$，浅层网络空间 $cal(N)_sigma(cal(F))$ 由所有形如
$ g(x)=sum_(j=1)^N a_j sigma(f_j(x)+theta_j), quad N>=1, $
的函数组成。称 $cal(F)$ 分离有符号测度，如果所有推前 $f_*mu$ 均为零便推出 $mu=0$；称 $sigma$ 对 $cal(F)$ 有判别性，如果所有原子函数 $sigma(f+theta)$ 对 $mu$ 的积分均为零便推出 $mu=0$。

设 $cal(S)$ 是集合半格。一个有界复值乘法函数 $psi$ 称为半特征函数，其 Laplace 变换为
$ cal(L)_mu(psi)=integral_(cal(S)) psi dif mu. $
在开紧集半格的命中—遗漏拓扑中，半特征函数的支撑是开集，且函数本身等于其支撑指示函数。

#theorem[测度判据与拉普拉斯反演][
若 $sigma$ 连续且对非空族 $cal(F)$ 有判别性，则 $cal(N)_sigma(cal(F))$ 在 $C(X,bb(R))$ 中一致稠密。若 $sigma$ 连续且为 sigmoidal，而 $cal(F)$ 对实数倍封闭并分离有符号测度，则同一稠密性结论成立。因此，在可分 Banach 空间的任意非空紧子集上，由连续线性泛函限制生成的浅层网络对每个连续 sigmoidal 激活函数均一致稠密。

有限测度下，可测半特征函数自动可积。对有限集半格上的函数 $Phi$，变换
$ cal(L)Phi(X)=sum_(A subset.eq X)Phi(A) $
可由幂集上的交错求和反演；在开紧集半格上，有限 Borel 测度在基本命中—遗漏集上的值可由 Laplace 变换的迭代差分恢复。故有限正则 Borel 测度由其 Laplace 变换唯一确定。
]
#proof[
网络稠密性由 Hahn–Banach 定理和 Riesz 表示定理化为有符号测度的消失判据，sigmoidal 情形则通过尺度变换及两端渐近极限证明判别性。半特征函数的支撑表示给出 Borel 可测性。离散反演是幂集上的容斥原理，拓扑反演则对基本集族反复取差；正则性最终把基本集上的相等延拓为测度相等。
]

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对矩阵 $A=(a_(i j))$，其诱导算子 $A:ell_infinity^n(bb(K)) arrow.r ell_infinity^m(bb(K))$ 满足
$ norm(A)=op("max")_i sum_j abs(a_(i j)). $
记 $lambda(E)$ 为 $E$ 的绝对投影常数，即所有包含 $E$ 的等距副本上投影范数的下确界；相对投影常数则只在给定环境中取下确界。

#theorem[有限维投影常数][
有限维空间中的相对投影常数可由某个投影达到；在有限维 $ell_infinity$ 空间中，子空间的绝对投影常数等于其相对投影常数。若 $op("dim")E=m$，则
$ lambda(E)<=d_"BM"(E,ell_infinity^m(bb(K))). $
对任意有限维实赋范空间 $E$ 和 $epsilon>0$，存在 $N$ 及 $E$ 到 $ell_infinity^N(bb(R))$ 的线性嵌入，其 Banach–Mazur 距离小于 $1+epsilon$。
]
#proof[
行和公式通过逐行选取模长为一且与矩阵元同相位的坐标达到。有限维性使有界投影集合紧，从而投影常数可达。嵌入则取对偶单位球面的有限网，并由该网上的赋值映射构造。
]

小投影猜想断言：若非平凡有限维实空间 $E$ 满足 $lambda(E)<4/3$，则
$ d_"BM"(E,ell_infinity^m(bb(R)))<=frac(lambda(E),4-3lambda(E)). $
该猜想对有限 $ell_infinity$ 子空间的形式与一般形式等价，一维情形无条件成立。阈值不可放宽：$ell_infinity^3(bb(R))$ 中的零和超平面
$ V=lr(\{x in ell_infinity^3(bb(R)) | x_1+x_2+x_3=0\}) $
满足 $lambda(V)=4/3$。

== 抽象凸性、几乎周期函数与实解析函数

设 $X$ 为集合，$H$ 为扩充实值函数 $X -> overline(bb(R))$ 的一个族。函数 $f$ 称为 $H$-凸，若存在 $H$ 中逐点不超过 $f$ 的函数，且 $f$ 等于它们的逐点上确界；这些函数称为 $f$ 的 $H$-下支撑，其中逐点极大的称为极大下支撑，在点 $x$ 处取到等号的称为 $f$ 在 $x$ 处的 $H$-支撑。

#theorem[Zorn 正则性准则][若 $f$ 的 $H$-下支撑集中的每条非空链在该集合中有上界，则每个下支撑被某个极大下支撑控制。特别地，对处处不等于 $+infinity$ 的真函数 $f$，取 $H$ 为真凹函数族时该条件成立，因而 $f$ 是正则 $H$-凸的，并在有效域的每点处有极大凹支撑。]

#proof[对下支撑集应用 Zorn 引理；凹函数族的情形用逐点上确界与下支撑的封闭性验证链有上界。]

正则性不能省略：取有理斜率的线性函数族，$x |-> sqrt(2) abs(x)$ 是抽象凸的，但其极大下支撑集为空，因此不是正则抽象凸的。

凸性结构是含空集与全集、对任意交封闭、并对包含链的并封闭的集合族；由此得到的闭包算子满足域有限性，即任意集合的凸包等于其有限子集凸包的并。定义 Carathéodory 数为 Carathéodory 无关有限集基数的上确界。

#theorem[van de Vel 抽象 Carathéodory 定理][对凸性结构中的任意 $S subset X$ 与 $x in h u l l S$，存在有限集 $F subset S$，其基数不超过 Carathéodory 数，且 $x in "hull" F$。在实向量空间的标准凸性结构下，抽象凸包与通常的凸包一致；有限维时 Carathéodory 数至多为维数加一，而在 $bb(R)^d$ 上恰为 $d + 1$。]

#proof[由域有限性先取有限集，再用 Carathéodory 无关性逐点删除冗余点；$bb(R)^d$ 上的等号由标准基与重心给出。]

在抽象共轭方面，对实值基本函数类 $Phi$ 定义 $f^*(phi) = sup_x (phi(x) - f(x))$，则 Fenchel–Young 不等式成立；$(epsilon, Phi)$-次梯度由 $f(x) + f^*(phi) <= phi(x) + epsilon$ 刻画，Moreau 型的逐点定理断言 $f$ 在 $x_0$ 处 $Phi$-凸当且仅当 $f(x_0)$ 等于其 $Phi$-双共轭。

#theorem[变分与三明治定理][在完备度量空间上，下半连续且有下界的扩充实值函数满足 Ekeland 变分原理。在实拓扑向量空间上，若 $h$ 连续且全局凹，$f$ 的实上镜图凸，且 $h <= f$，则存在连续仿射函数 $a$ 使 $h <= a <= f$。在局部凸空间中，$f$ 下半连续且上镜图凸当且仅当它是连续仿射函数族意义下的抽象凸函数。]

#proof[Ekeland 原理用下确界序列的下降链构造；凹-凸三明治由 Hahn–Banach 分离上镜图与下镜图得到；抽象凸性的刻画则把仿射下支撑与对偶分离对应起来。]

几乎周期函数方面，称 $D subset bb(R)$ 相对稠密，若存在 $ell > 0$ 使每个长为 $ell$ 的闭区间与 $D$ 相交。连续函数 $u : bb(R) -> X$ 称为 Bohr 几乎周期的，若对每个 $epsilon > 0$ 其 $epsilon$-概周期集相对稠密；此类函数一致连续且值域完全有界，并允许任意大的概周期。

#theorem[紧性判据][设 $X$ 为完备度量空间。有界连续函数 $u$ 是 Bohr 几乎周期的当且仅当其平移轨道的闭包在一致范数下紧；它有正周期当且仅当其平移轨道本身紧。半直线上的有界连续函数是渐近几乎周期的，当且仅当其正向平移轨道的闭包紧。]

#proof[充分性由紧性抽出相对稠密的近似周期；必要性则把相对稠密的概周期翻译成轨道的有限网，再取完备空间中的极限。]

Bogolyubov 定理给出高维版本：相对稠密集的差集之和包含一个由有限多个频率确定的 Bohr 邻域。

实解析函数方面，非平凡赋范域上的解析芽环是局部环与整环，其极大理想由在基点消失的芽组成。设 $E$ 为有限维赋范空间，$frak(m)$ 为极大理想。

#theorem[解析芽的局部结构][在 $bb(R)$ 或 $bb(C)$ 上，$frak(m) / frak(m)^2$ 与 $E^*$ 线性同构，维数等于 $dim E$；一元解析芽环是离散赋值环，其分式域同构于去心邻域上的亚纯芽域。解析芽环是 Noether 环，Krull 维数等于 $dim E$，并且是唯一分解整环。]

#proof[余切同构由芽的 Fréchet 导数给出；离散赋值环结构来自一维 Weierstrass 分解；Noether 性与唯一分解由余切空间的有限维性与 Cohen–Macaulay 型论证得到。]

#theorem[Łojasiewicz 无穷远指数][设 $F, G$ 为非零维赋范域上互为逆的多项式映射，则 $F$ 在无穷远处的全局 Łojasiewicz 指数等于 $1 / deg G$，其中 $deg$ 为各分量总次数的上确界。二次剪切映射的指数为 $1/2$，而零映射没有任何可容许的指数。]

解析零点集在预连通集上若不恒为零则内部为空，并在 $bb(R)^n$ 上可数、对 Haar 测度为零。实指数 Dirichlet 级数在系数绝对可和且只有有限多个非正频率时在 $(0, infinity)$ 上实解析；光滑函数在紧集上的 Gevrey 正则性对加法、数乘、乘积与正下界取倒数封闭，而实解析函数的实幂在正点处仍实解析，其 Taylor 系数由 Faà di Bruno 型的分拆公式给出。

== 限制解析扩张的量词消去与 o-极小性

设 $a in bb(R)^n$，记 $cal(O)_a$ 为点 $a$ 处实解析函数芽所成的环。在 $a$ 处取值给出一个环同态 $cal(O)_a arrow.r bb(R)$。对多重指标 $alpha$，记 $abs(alpha) = sum_j alpha_j$，并记 $(y - y_0)^alpha = product_j (y_j - y_(0 j))^(alpha_j)$。

#lemma[芽环的结构][环 $cal(O)_a$ 是整环，也是局部环，其唯一极大理想由在 $a$ 处消失的芽组成；此外 $cal(O)_a$ 是诺特环。]

#proof[整环性来自实解析函数的零集不含内点；极大理想即取值同态的核。诺特性对变量个数作归纳，其关键步骤是 Weierstrass 预备定理给出的除法。]

同一除法理论给出参数形式的 Hadamard 引理：若 $f(x, y)$ 在 $(0, 0)$ 附近实解析，则
$ f(x, y) - f(x, 0) = sum_j y_j g_j(x, y) $
其中各 $g_j$ 也在 $(0, 0)$ 附近实解析。此外，对任意有限多个在原点实解析的非零函数，存在一个公共的非奇异方向，即一个连续线性自同构 $A$，使每个函数沿竖直切片 $t arrow.r.bar h(A(0, t))$ 都是非奇异的。

#theorem[解析函数的芽分解][设 $f(x, y)$ 在 $(0, 0) in bb(R)^m times bb(R)^k$ 附近实解析。则存在 $s in bb(N)$、在 $bb(R)^m$ 上实解析的 $a_l$ 以及在 $(0, 0)$ 附近实解析的 $u_l$，使
$ f(x, y) = sum_(l=1)^s a_l(x) u_l(x, y) $
在 $(0, 0)$ 附近成立，且 $a_1, dots, a_s$ 线性无关。]

#proof[对 $y$ 的维数作归纳。归纳步骤先用 Hadamard 引理与公共非奇异方向把 $f$ 化为沿一条直线的函数，再作 Weierstrass 除法；芽环的诺特性保证这一过程终止。]

设 $cal(L)$ 为一阶语言，$M$ 为其结构，$A subset M$ 为参数集。称映射 $f : M^iota arrow.r M^kappa$ 在 $D subset M^iota$ 上是 $A$-可定义的，如果 $D$ 与 $f$ 在 $D$ 上的图像都是 $A$-可定义集；指标集有限时，这等价于按坐标的逐个可定义性。可定义映射对分片粘合、限制下的像与原像、复合以及逐点取最大值封闭。一元函数在集合 $U$ 上的严格单调格局是指 $f$ 在 $U$ 上或为常值，或严格递增，或严格递减。有限个点与开区间的并在每个端点一侧的芽只有两种可能：包含该端点的某个邻域，或与之不交。

#definition[解析函数族][记 $cal(F)_(upright("an"))$ 为限制实解析函数族，即在单位闭立方体的邻域上实解析并在其外取零的函数。定义限制除法，当 $abs(x_0) <= abs(x_1)$ 且 $x_1 != 0$ 时取 $x_0 / x_1$，其余情形取 $0$；定义全化倒数，在 $x_0 = 0$ 处取 $0$；定义全化正 $k$ 次根，在 $x_0 <= 0$ 处取 $0$。令 $cal(F)_(upright("an"), D)$ 为 $cal(F)_(upright("an"))$ 添入限制除法所得的函数族，$cal(F)^*$ 为再添入全化倒数与各次正根所得的函数族。]

#theorem[量词消去][实数域在函数族 $cal(F)_(upright("an"), D)$ 与 $cal(F)^*$ 下的两个扩张都是 o-极小的，并且都消去量词。特别地，在 $cal(F)^*$ 中可定义的集合已经在 $cal(F)_(upright("an"), D)$ 中无量词可定义。]

#proof[先把存在量词限制在紧坐标盒上：紧盒邻域上的实解析函数经仿射重标度后与限制解析项函数重合，而紧盒上基本解析等式与严格不等式组的坐标投影由 Gabrielov–Denef–van den Dries 投影定理给出无量词定义；一般情形通过坐标反演与射影式解套归约到紧盒。]

#corollary[模型完备性与项函数表示][上述两个理论都是模型完备的。并且，在 $cal(F)^*$ 的 o-极小结构中可定义的每个函数，都在定义域的每一点处与有限多个 $cal(F)^*$ 项函数之一相等。]

证明中还需要两项解析输入。其一是解析立方体上的 Skolem 化：对紧立方体邻域上的有限多个实解析函数，存在有限多个项函数，在纤维非空时选出一个纤维点。其二是首一多项式实根的泛选择：对每个次数 $d$，存在有限多个项函数，使 $t^d + sum_alpha c_alpha t^alpha$ 的每个实根都等于其中之一；其证明对 $d$ 作强归纳，并以 Tschirnhaus 变换消去次高次项。

其余结论是这一结构的通常推论：可定义关系容许可定义选择函数，纤维的闭包、内部、边界与到纤维的距离均保持可定义，一元可定义函数至多在有限个点处不可微；进一步有 $C^k$ 胞腔分解、紧极限族纤维连通分支数的一致上界、临界像的零测度，以及限制解析结构的多项式有界性与可定义指数恰为有理数。对添入倒数与正根的扩张，一元项函数在正无穷处具有收敛的 Puiseux 展开，其理论由凸赋值刻画：每个模型都是 o-极小的，且每个子结构都是初等子结构。

== 实解析展开的量词消去与 o-极小性

设 $cal(O)_a$ 记点 $a in bb(R)^n$ 处实解析函数芽所成的环。在 $a$ 处取值是环同态 $cal(O)_a -> bb(R)$，其核是唯一的极大理想，因此 $cal(O)_a$ 是局部环，平移坐标 $x_i - a_i$ 的芽给出它的生成元。

先固定一类函数。设 $r <= n$，$P in bb(R)[X_1, dots, X_n, E_1, dots, E_r]$，其求值为
$ P(x) = P(x_1, dots, x_n, e^(x_1), dots, e^(x_r)). $
形式偏导相应地取为 $partial_j P = frac(partial P, partial X_j) + E_j frac(partial P, partial E_j)$（当 $j <= r$），其余坐标只保留第一项；一组指数多项式的雅可比矩阵即由这些形式偏导求值组成。

#theorem[指数多项式系统的非奇异零点界][
设 $r <= n$，$d in bb(N)$。存在只依赖于 $n, r, d$ 的常数 $K$，使得任何由次数不超过 $d$ 的指数多项式构成的 $n times n$ 方程组，其非奇异零点（即雅可比行列式不为零的零点）的个数不超过 $K$。相应的常数也一致控制单个方程、有限方程组及基本半解析指数集的连通分支个数。
]
#proof[
指数多项式光滑，其导数由形式偏导给出。$r = 0$ 的情形由柱形代数分解给出。归纳步骤取正则一维流形 $M = lr(\{ z | g(z) = epsilon \})$，在其上取整体单位速率积分曲线，把零点集分解为有限多条弧；法向距离的临界点给出每条弧上的一致界。连续像的连通分支数不超过原集合的分支数，由此得到关于连通分支的诸结论。
]

归纳步骤所需的微分拓扑工具来自 Rolle 叶。

#definition[Rolle 叶][
设 $U subset bb(R)^n$ 为开集，$omega = sum_i a_i dif x_i$ 是 $U$ 上的 $C^1$ 1-形式。称连通子集 $L subset U$ 为 $omega$ 的 Rolle 叶，若沿 $L$ 中每条逐段 $C^1$ 曲线 $gamma$ 都有 $integral.cont_gamma omega = 0$。
]

若 $g' = a$，则图像 $lr(\{ (x, y) | y = g(x) \})$ 是 $a(x) dif x - dif y$ 的 Rolle 叶；指数图像是 $y dif x - dif y$ 的 Rolle 叶，全局积分因子为 $e^(-x)$；不可积形式 $dif z + z (y dif x - x dif y)$ 以平面 $lr(\{ z = 0 \})$ 为 Rolle 叶。光滑平坦性本身并不足够：函数 $x |-> e^(-1/x^2) sin(pi slash x)$（$x != 0$）在原点处各阶导数皆为零，但其零点集不是点与开区间的有限并。

在闭单位立方体上，Hausdorff 收敛满足 Blaschke 选择定理，连通分支数的上界在 Hausdorff 收敛下上半连续。对 Pfaffian 族生成的紧 Hausdorff 极限类 $cal(H)_n(D)$，由此得到

#theorem[前沿的测度零定理][
每个 $A in cal(H)_n(D)$ 的拓扑前沿都包含于某个体积为零的紧 Hausdorff 极限 $Z in cal(H)_n(D)$。
]
#proof[
先构造一致参数化的前沿见证：可定义族的纤维与任意闭坐标盒的交，其连通分支数有一致界；再由纤维极限与非闭前沿的转移引理处理前沿不闭的情形。
]

解析一侧的消去归结为 Denef–van den Dries 的分式解套：记扩大函数族 $cal(F)_("an", D, {}^{-1}) = cal(F)_"an" union lr(\{ D, {}^{-1} \})$，其中 $D(x, y) = x slash y$ 当 $abs(x) <= abs(y)$ 且 $y != 0$，否则取 $0$。单位立方体内由有限个在邻域上实解析的函数 $f_i = 0$、$g_j > 0$ 截出的集合称为基本解析单元，其坐标投影的有限并称为有界次解析集。

#theorem[分式解套与量词消去][
在添加倒数与各次方根得到的函数族 $cal(F)_"an"^*$ 中，量词自由可定义集 $S subset bb(R)^m$ 及其补集与 $[-1, 1]^m$ 的交都是有界次解析集。若一个函数族的量词自由可定义集对单变量投影封闭，则该族的实数展开理论有量词消去。特别地，$bb(R)$ 在 $cal(F)_("an", D, {}^{-1})$ 中的理论有量词消去。
]
#proof[
把任意项在倒数坐标归一化下表示为有限个射影解析分支的析取：立方体坐标按三种模式解码为 $u$、$u^(-1)$、$-u^(-1)$，限制除法与限制解析函数在定义域之外恒为零；再用闭球的有限覆盖把局部芽分解归并为立方体投影消去。
]

#theorem[补集定理与限制解析展开的模型完备性][
在限制解析展开 $bb(R)_"an"$ 中，存在可定义集对补集封闭；其完全理论模型完备；$bb(R)_"an"$ 一阶 o-极小且多项式有界，可定义指数所成的域恰为 $bb(Q)$。
]
#proof[
把 $bb(R)_"an"$ 嵌入含限制除法与倒数的语言，由上面的量词消去定理得到模型完备性，再由投影消去推出存在可定义集的补集封闭。
]

全域正弦函数与全域指数函数在 $bb(R)_"an"$ 中不可定义；去掉限制解析函数的立方体限制后，o-极小性失效。对每个子域 $K subset bb(R)$，幂域扩张 $bb(R)_"an"^K$ 仍 o-极小且多项式有界，其可定义指数域恰为 $K$；这些结构都不是 Pfaffian 闭的。

最后考虑同时带有指数与对数的解析展开 $bb(R)_("an", exp, log)^*$。在其模型的有序域载体 $K$ 上，Archimedean 赋值环 $O_K$、极大理想 $frak(m)_K$、值群 $Gamma_K = K_(>0) slash O_K^times$ 与标准部都是可定义的，任何嵌入 $M arrow.r.hook K$ 诱导严格单调的 $bb(Q)$-线性映射 $Gamma_M -> Gamma_K$。指数把有限元送到赋值单位，把无穷小送到 $1$ 的无穷小邻域，并在正无穷元上超多项式增长。

#theorem[指数–对数解析展开的量词消去][
$bb(R)$ 在含指数与对数的解析语言中的完全理论有量词消去；从而 $bb(R)_("an", exp, log)$ 模型完备并且 o-极小。
]
#proof[
两个零饱和扩张定理给出单步扩张，Zorn 引理把它们拼成饱和模型间的整体嵌入，基本引理 1 保证子结构上的指数与对数运算被保持。另一条路线把模型完备性约化为非奇异反射，由值群不等式与指数的超多项式增长排除多余的解。
]

== 实解析 Łojasiewicz 估计与实解析幂域的 o-极小性

设 $f : bb(R) -> bb(R)$ 在 $x_0$ 处实解析，并设 $x mapsto f(x) - f(x_0)$ 在 $x_0$ 处有有限解析阶 $m >= 1$。记一维 Łojasiewicz 梯度指数为 $theta_m = 0$（$m <= 1$），$theta_m = 1 - 1/m$（$m >= 2$）。称 $f$ 在 $x_0$ 处以指数 $theta in [0, 1)$ 满足局部 Łojasiewicz 梯度不等式，如果存在 $c > 0$ 与 $delta > 0$，使 $abs(f(x) - f(x_0))^theta <= c abs(f'(x))$ 对所有满足 $abs(x - x_0) < delta$ 的 $x$ 成立。

#theorem[一维 Łojasiewicz 梯度不等式的最优指数][
  设 $f$ 在 $x_0$ 处实解析，$x mapsto f(x) - f(x_0)$ 在 $x_0$ 处的解析阶为有限的 $m >= 1$。则 $f$ 在 $x_0$ 处以指数 $theta_m$ 满足局部 Łojasiewicz 梯度不等式，而当 $theta < theta_m$ 时该不等式不成立。因此可行的指数恰为 $theta_m <= theta < 1$。
]
#proof[
  写成 $f(x) - f(x_0) = (x - x_0)^m u(x)$，其中 $u$ 实解析且 $u(x_0) != 0$。于是局部有双向 Taylor 幂夹逼 $abs(f(x) - f(x_0)) approx abs(x - x_0)^m$ 与 $abs(f'(x)) approx m abs(x - x_0)^(m-1)$，代入即得指数 $theta_m$ 可行，而更小的指数在 $x -> x_0$ 时失效。
]

同一分解还给出零点距离估计：若 $f$ 在预连通集 $U$ 上处处实解析且不恒为零，$K subset U$ 紧，则存在 $c > 0$ 与 $N in bb(N)$，使 $c op("dist")(x, Z_K)^N <= abs(f(x))$ 对 $x in K$ 成立，其中 $Z_K$ 为 $f$ 在 $K$ 中的零点集；$Z_K$ 为空时这退化为 $abs(f)$ 在 $K$ 上有严格正下界。特别地，$f$ 在 $x_0$ 处满足局部度量 Kurdyka–Łojasiewicz 性质。

#theorem[多维 Łojasiewicz 梯度不等式][
  设 $E$ 为有限维实赋范空间，$U : E -> bb(R)$ 在 $x_0 in E$ 处实解析。则存在 $theta in [1/2, 1)$、$C > 0$ 与 $delta > 0$，使 $abs(U(x) - U(x_0))^theta <= C norm(nabla U(x))$ 对所有满足 $norm(x - x_0) < delta$ 的 $x$ 成立。
]

#example[Cauchy 平坦函数][
  函数 $g(x) = exp(-1/x^2)$（$x != 0$），$g(0) = 0$，光滑但非解析。它在 $[-1, 1]$ 上对任何 $c > 0$ 与 $N in bb(N)$ 都不满足零点距离估计，在 $0$ 处对任何指数都不满足局部 Łojasiewicz 梯度不等式。
]

称 $g : bb(R) -> bb(R)$ 为 $[a, b]$ 上的限制实解析函数，如果存在在 $[a, b]$ 的邻域上实解析的 $f$，使 $g$ 在 $[a, b]$ 上等于 $f$、在其外为零；这类函数全体构成 $bb(R) -> bb(R)$ 的非含幺交换 $bb(R)$-子代数。每个限制实解析函数都是整体半解析映射，它对半解析集的原像仍半解析；$bb(R)$ 的有界半解析集是有限个点与开区间或射线之并，等价地其拓扑边界有界。结合实解析芽的局部 Noetherian 分解 $f(x, y) = sum_(l=1)^L c_l(x) h_l(x, y)$（其中 $y mapsto h_l(0, y)$ 作为芽线性无关），可得紧集上纤维数的一致有限性。

现转入 o-极小结构。设 $cal(M)$ 为稠密有序 o-极小结构。

#theorem[单调性与分片连续性定理][
  设 $a < b$，$f$ 为 $(a, b)$ 上的一元 $cal(M)$-可定义函数。则存在严格递增的分割 $a = c_0 < c_1 < ... < c_(k+1) = b$，使 $f$ 在每个 $(c_i, c_(i+1))$ 上连续，并且严格单调或为常数。
]
#proof[
  局部常值性、局部严格单调性与局部序连续性的轨迹都是一元可定义的，故 $f$ 在某个非空开子区间上或为常数，或单射；单射情形再由中值型论证在子区间上严格单调。将此结论反复用于余下的子区间，并由 o-极小性使分割有限，即得结论。
]

有界的可定义函数在区间端点处有单侧极限。特别地，若 $R$ 为具有半代数投影封闭性的实闭域，则 $R$ 在环语言与有序环语言下都是 o-极小的，这给出 $bb(R)$ 上空函数族扩张的量词消去、模型完备性与存在消去。作为对照，在 $(bb(R), <=)$ 中添入一元谓词 $lr(\{ x | sin x = 0 \}) = pi bb(Z)$ 所得的有序结构不是 o-极小的。

更一般地，设函数族 $cal(F) = (cal(F)_n)_n$，其中 $cal(F)_n$ 是 $bb(R)^n -> bb(R)$ 的函数集合。语言 $cal(L)_cal(F)$ 在实有序域的语言上添入所有实常数与 $cal(F)_n$ 中的函数符号，$bb(R)_cal(F)$ 为其标准解释，$T_cal(F)$ 为其完全理论。无量词可定义集由项函数的不等式经布尔运算生成，存在可定义集是它们的坐标投影。$cal(F)$ 满足存在可定义集消去，当且仅当存在可定义集在每一维对补运算封闭；而量词消去推出模型完备性与存在消去。

取 $cal(F)_("an")^K$ 为限制实解析函数族与 $K$-幂函数族 $x mapsto x^r$（$r in K$，$K$ 为 $bb(R)$ 的子域）之并。单首一多项式的实根可由有限多个项函数分片参数化，符号模式可同时 Skolem 化；而 $0^+$ 处的收敛 Puiseux 芽在项函数复合下封闭，且收敛 Puiseux 芽构成实闭有序域。

#theorem[实解析幂域的量词消去与 o-极小性][
  对 $bb(R)$ 的每个子域 $K$，$bb(R)_("an")^K$ 的完全理论模型完备并具有量词消去；该结构在 $bb(R)$ 上是 o-极小的且多项式有界，其可定义指数域恰为 $K$。
]
#proof[
  在任意模型中，典范有序域结构、阿基米德赋值与标准部、子结构上的割实现引理以及嵌入扩张定理给出子结构完备性，再结合存在可定义集的补封闭性即得量词消去。多项式有界性则来自 Puiseux 芽的封闭性。
]

对限制指数函数 $exp|[-1, 1]$ 的扩张 $bb(R)_("rexp")$，办法是把存在可定义集沿同胚 $v mapsto v/(1 - v^2)$ 紧化到开立方体，再以一维切片边界归纳证明补封闭性。

#theorem[限制指数域的模型完备性][
  实有序域添入限制指数函数所得结构 $bb(R)_("rexp")$ 的一阶理论是模型完备的。
]

最后，Pfaffian 链是开集 $U$ 上的解析函数组 $f_1, ..., f_q$，其中 $f_i$ 对自变量及 $f_1, ..., f_(i-1)$ 的偏导数都是多项式；Pfaffian 函数是它们的次数有界的多项式。在 Pfaffian 封闭的 o-极小结构中，链的每一级由 Rolle 叶可定义，因而每个 Pfaffian 函数可定义；$x mapsto exp(x)$ 是 Pfaffian 的，而 $x mapsto sin x$ 不是任何有限格式的 Pfaffian 函数。

== 解析 o-极小性与量词消去

设 $cal(D)$ 为实直线上的 o-极小结构。若 $cal(D)$ 的可定义集在投影与纤维取逆之下封闭，且其中的可定义函数在无穷远处具有确定的增长类型，则称 $cal(D)$ 为几何 o-极小结构。一个实闭域理论称为强 o-极小的，如果它的每个模型都是 o-极小的。

#theorem[一致有限性与强 o-极小性][设 $cal(D)$ 为 $bb(R)$ 上的几何 o-极小结构，$A subset.eq bb(R)^n times bb(R)$ 为可定义族。若 $A$ 的每个竖直纤维都是有限集，则存在 $N in bb(N)$，使所有纤维的基数均不超过 $N$。特别地，每个一阶 o-极小实扩张都是强 o-极小的。]

#proof[对参数维数作归纳，纤维的有限性经柱状分解归约到有限多个一维情形，最后由 o-极小性给出的一致有界性收尾。强 o-极小性则把模型中的可定义集经作图与投影化归到实直线上的情形。]

解析结构的处理依赖两个引擎。其一是一致 Weierstrass 除法：$bb(C)^n$ 在原点处的全纯芽的 $d$ 元组所成的模，其每个子模在原点的某个公共球上由有限多个全纯芽生成，并可作带一致上确界范数界的除法。其二是 Rolle 叶的微分几何。Rolle 叶是处处无零点的可定义 $C^1$ 向量场的积分曲线；借助一个在 $[0,1]$ 上恒等的 $C^1$ 严格递增有理映射，$[0,1]$ 上的切触性质可推广到只在开区间上 $C^1$ 的曲线。对有限多个 Rolle 叶的拉回之交，横截性给出一致的 $C^1$ 横截坐标卡，最大秩轨道上的 Lagrange 乘子讨论给出其余情形；与 Gram 行列式相结合，即得 Khovanskii–Rolle 定理：可定义族与有限多个 Rolle 叶的交的连通分支数关于参数一致有界，光滑胞腔分解并把它提升到 $C^1$ 与 $C^2$ 情形。

在模型论一侧，限制在单位立方体 $[-1,1]^k$ 上的解析函数可以逐项解释到任意模型中，Weierstrass 预备定理与实闭域的量词消去给出局部消去的起步。

#definition[纤维消去][设 $B subset.eq bb(R)^(m+k)$。称 $B$ 对基 $bb(R)^m$ 满足纤维消去，如果投影 $lr(\{ x in bb(R)^m | exists y in bb(R)^k, (x, y) in B \})$ 在限制解析函数族中无量词可定义，$B$ 具有一致的预连通纤维覆盖，并且存在有限多个项函数分段给出纤维见证。]

#theorem[次解析纤维消去][每个基本解析单位集 $B subset.eq [-1,1]^(m+k)$ 都对基 $bb(R)^m$ 满足纤维消去。]

#proof[对纤维维数作归纳。归纳步骤把多变量分解与单方程的局部 Weierstrass 消去结合起来，并在每个纤维上作一致连通覆盖；基例即上述局部消去。]

#corollary[解析扩张的量词消去][限制解析函数族 $cal(F)_("an")(dot.c^(-1))$ 与 $cal(F)_("an")^*$ 的完全理论都消去量词；$bb(R)_("an")^*$ 是强 o-极小的，其无量词可定义集具有由有限多个项函数给出的全局分段见证。对 $bb(R)_("an")^bb(Q)$ 及其变体，相应结论同样成立。]

赋值性质是另一条主线。设 $A$ 为 $bb(R)_("an")^bb(Q)$ 的某个模型 $N$ 的子结构，$b > 0$ 的 Archimede 值不属于 $v(A)$。则对系数在 $A$ 中的项函数 $t(u, dot.c)$，只要 $t(u,b) > 0$，就存在 $a_1 in A$ 与 $q in bb(Q)$，使 $t(u,b)$ 与 $a_1 b^q$ 在 Archimede 意义下等价；特别地，$A union \{b\}$ 生成的子结构的每个非零元都具有这种形式。对 $bb(R)_("an")^*$，相应结论依赖对数导数的一致上界。

对限制在 $[-1,1]$ 上的指数函数族 $cal(F)_("rexp")$，其 o-极小性与多项式有界性由解析结构推出，而存在可定义集消去与模型完备性此时互相等价；沿新的值成立的赋值性质则来自对数导数的有限性与有理性。基本指数开立方体集的处理分三步：先用切向多项式微分算子作秩分层切割，把它化为纤维 Jacobi 行列式非零的满秩投影的有限并；再沿曲线 $t |-> (x, s_0 + sigma t^N, y(t))$ 作截断 Taylor 喷流，以一致 Noether 稳定化与解析隐函数坐标卡控制各阶切向导数；最后由 Newton–Kantorovich 提升引理与边界曲线选择完成。

#theorem[Wilkie 定理][$bb(R)_("exp")$ 的完全理论是模型完备的，并且 $bb(R)_("exp")$ 是 o-极小的。]

#proof[非奇异反射定理断言：在指数多项式方程组关于部分变量的 Jacobi 行列式非零的点附近，方程组有解析解，且解可由有限多个指数多项式项函数分段给出。把它与可定义闭包上的 Steinitz 交换、赋值群不等式相结合，可得存在可定义集对补集封闭，再由上述等价性得到模型完备性。]

作为推论，$bb(R)_("an,exp,log")$ 是 o-极小的与模型完备的，其完全理论消去量词；$bb(R)_("exp")$ 不是多项式有界的，因而与每个多项式有界的 o-极小结构都不相同。

#theorem[Pfaffian 闭包定理][设 $cal(D)$ 为 $bb(R)$ 上的 o-极小结构。存在 o-极小扩张 $cal(D)' supset.eq cal(D)$，它包含 $cal(D)$ 的所有 Rolle 叶；并且 $A subset.eq bb(R)^n$ 在 $cal(D)'$ 中可定义，当且仅当 $A$ 在压缩映射下的像属于 $cal(D)$ 的投影开紧集族。反复作这种一步扩张得到 $cal(D)$ 的 Pfaffian 链。]

#proof[由 Khovanskii–Rolle 的一致连通分支有限性，投影开紧集族仍满足 o-极小性的公理，并且它对投影封闭、包含所有 Rolle 叶。]

== 限制幂函数、解析结构与幂函数域的 o-极小性

设 $K$ 为 $bb(R)$ 的子域。对 $r in K$，把幂函数 $x mapsto x^r$ 限制在 $[1/2, 2]$ 上并在区间之外取 $0$，所得的一元函数称为限制幂函数。由全体 $r in K$ 生成的函数族记作 $cal(F)_K$，由有限集 $S subset bb(R)$ 生成的有限族记作 $cal(F)_S$。另一方面，限制除法在 $(x, y)$ 处取值为
$ cases(x / y & "若" abs(x) <= abs(y) and y != 0, 0 & "否则") $
把限制实解析函数与限制除法合并，得到 Denef–van den Dries 函数族 $cal(F)_(upright("an"), D)$。

#definition[实 Puiseux 芽][
设 $g : bb(R) -> bb(R)$。若存在正整数 $p$、整数 $m$ 以及在 $0$ 处实解析的函数 $h$，使得对一切充分小的 $t > 0$ 都有
$ g(t^p) = t^m h(t) $
则称 $g$ 在 $0^+$ 处是实 Puiseux 芽，并称这样的 $p$ 为 $g$ 的一个分歧分母。
]

解析函数在一点的邻域内可以按其中一组变元分解为系数只依赖于其余变元的有限和，这是整节中反复使用的解析工具。

#lemma[解析理想的有限分解][
设 $f(x, y)$ 在 $(x_0, y_0) in bb(R)^n times bb(R)^k$ 的邻域内实解析。则存在有限多个在 $x_0$ 处实解析的函数 $a_j(x)$ 与在 $(x_0, y_0)$ 处实解析的函数 $u_j(x, y)$，使得在该邻域内
$ f(x, y) = sum_j a_j(x) u_j(x, y) $
并且关于 $y$ 的非平凡线性项都已并入系数 $a_j$。
]
#proof[
对 $f$ 关于 $y$ 的阶作归纳：每一步用实解析的 Weierstrass 预备定理把 $f$ 写成 $y$ 的首一多项式与一个单位的乘积，再用实解析除法把余下的部分除以该多项式，从而降低阶数。
]

#proposition[Puiseux 根分裂][
设 $P(t, u) = sum_(i <= d) c_i(t) u^i$ 的次数 $d >= 1$，各系数都是分歧分母为 $p$ 的实 Puiseux 芽，且首项系数 $c_d$ 在 $0^+$ 附近不恒为零。则存在有限多个实 Puiseux 芽 $u_1, dots, u_N$，使得对充分小的 $t > 0$，$P(t, u) = 0$ 的全部实根恰为这些 $u_j(t)$，且它们的分歧分母都整除一个只依赖于 $d$ 与 $p$ 的显式整数。
]
#proof[
先作代换 $t = s^p$，使各系数化为 $0$ 处的实解析函数；实解析的 Weierstrass 预备定理把 $P$ 分解为单位与多项式的乘积，再对所得多项式逐次作牛顿–Puiseux 展开即得全部实根。
]

把上述结果与紧立方体上的解析符号投影结合，可以得到解析部分的完整理论。

#theorem[$bb(R)_(upright("an"))$ 的 o-极小性][
以 $cal(F)_(upright("an"), D)$ 的无量词可定义集为可定义集，得到 $bb(R)$ 上的一个 o-极小结构 $bb(R)_(upright("an"))$。它含有 $cal(F)_(upright("an"), D)$、每个有限族 $cal(F)_S$ 以及每个子域生成的族 $cal(F)_K$。此外，$bb(R)_(upright("an"))$ 多项式有界，其可定义指数恰为有理数；每个在 $(0, a)$ 上可定义的一元函数在 $0^+$ 处都有收敛的 Puiseux 展开。
]
#proof[
把无量词公式拆成半代数条件与限制解析图像方程的有限析取，按坐标绝对值是否超过 $1$ 分三种情形并用偶次幂清去分母，于是投影问题化为紧立方体上解析符号投影的量词消去；这正是 Denef–van den Dries 的解析量词消去定理，而沿 Puiseux 曲线的见证则由根分裂给出。
]

模型论上，对任意函数族 $cal(F)$，$bb(R)$ 上的存在可定义集消去等价于实数扩张的完全理论 $T_cal(F)$ 的模型完备性；若每个一维存在可定义集又都是有限多个点与区间的并，则该扩张是 o-极小的。此外，每个可定义集只用到有限多个参数指数，因而可以定义在某个可数子域 $K_0 subset K$ 之上；借助这一点，关于可数子域的结论可以提升到任意子域。

#theorem[限制幂函数族的补集封闭][
对任意有限集 $S subset bb(R)$，$cal(F)_S$ 的每个存在可定义集的补集仍存在可定义。因此对任意子域 $K$，$cal(F)_K$ 也具有这一性质，相应的理论 $T_(cal(F)_K)$ 模型完备。
]
#proof[
先用有理紧化 $t mapsto t / (1 - t^2)$ 与 Tarski–Seidenberg 投影把问题化为 $(-1, 1)^n times (1/2, 2)^m$ 中由幂环多项式的等式与不等式给出的有界基本集；把它们分层为有限多个光滑幂流形片并取对 $y$ 非奇异的片，Hadamard 分解与 Hilbert 函数的跳跃给出边界的多项式控制，从而得到空内部的边界覆盖；最后按维数归纳，并使用纤维维数引理与有限纤维的一致基数界。
]

最后考察理论 $T_K$ 的模型。任一模型 $N$ 都自然是有序域，其中含有 $bb(R)$ 的典范嵌入，并带有阿基米德赋值 $v$ 与标准部映射。若 $B$ 是 $N$ 的初等子结构，$b > 0$ 的赋值不在 $v(B)$ 中，而 $g$ 是 $B$-可定义函数且 $g(b) > 0$，则 $g(b)$ 的赋值由 $B$ 中某个正元的赋值与 $v(b)$ 的一个有理倍数决定。把这一赋值性质沿 $bb(Z)$-线性无关的指数组反复使用，可以在 $N$ 之上构造对幂封闭的初等扩张，并证明存在公式沿这些嵌入保持。

#theorem[Miller–Bianconi 幂函数域定理][
对 $bb(R)$ 的任意子域 $K$，实闭域 $bb(R)$ 添上全部幂函数 $x mapsto x^r$（$r in K$）所得的扩张 $bb(R)^K$ 是 o-极小的；等价地，它的完全理论模型完备，且每个存在可定义集的补集仍存在可定义。
]
#proof[
沿新的赋值元素逐次作出对幂封闭的初等扩张，再由限制幂函数族的补集封闭性与前述模型论桥得到模型完备性；一维可定义集经赋值分解化为限制在 $[1/2, 2]$ 上的情形，由限制幂函数族的 o-极小性即得结论。
]

== 逼近宽度、Chebyshev 函数系与正算子

设 $E$ 为赋范空间，$S subset E$。$S$ 被子空间 $V$ 逼近的最坏误差为 $op("sup")_(x in S) op("inf")_(v in V) norm(x - v)$；对它关于有限维逼近工具取下确界，便得到刻画 $S$ 内在复杂度的各种宽度。

#definition[逼近宽度][设 $n in bb(N)$。$S$ 的 Kolmogorov $n$-宽度是
$ d_n(S) = op("inf")_(op("dim") V <= n) op("sup")_(x in S) op("inf")_(v in V) norm(x - v) $，
下确界取遍 $E$ 中维数不超过 $n$ 的子空间。把子空间换成余维数不超过 $n$ 的闭子空间 $M$ 并取 $op("sup")_(x in S inter M) norm(x)$，得到 Gelfand 宽度 $d^n(S)$；换成秩不超过 $n$ 的连续线性算子 $P$ 并取 $op("sup")_(x in S) norm(x - P x)$，得到线性宽度 $lambda_n(S)$；换成 $n$ 个连续线性泛函的公共核，纤维直径的上确界给出线性余宽度 $lambda^n(S)$。]

这些宽度关于集合的包含单调、关于数乘齐次，并在线性等距嵌入下保持不变。在实或复赋范空间中，对有界、凸且关于原点对称的 $S$ 有 $lambda^n(S) = 2 d^n(S)$，且恒有 $d_n(S) <= lambda_n(S)$。若先允许把 $S$ 等距嵌入任意赋范空间再取线性宽度，则得绝对线性宽度 $Lambda_n(S)$。

#theorem[Ismagilov 对偶][设 $S$ 为赋范空间中的有界、平衡、实凸集，则 $Lambda_n(S) = d^n(S)$。]

#proof[将泛函延拓到 $ell_infinity(B_(E^*))$，在其中作有限余维的最佳逼近，再与 Gelfand 宽度的核刻画比较。]

把线性子空间换成连续编码与解码映射的复合，得到流形宽度、稳定流形宽度与解码宽度；在有界集上，流形宽度不超过稳定流形宽度，后者又不超过 Kolmogorov 宽度。平面抛物弧 $lr(\{ (t, t^2) | t in [-1, 1] \})$ 的流形 $1$-宽度为零，而其 Kolmogorov $1$-宽度等于 $1$，可见非线性逼近确实强于线性逼近。与之相关，线性信息复杂度给出自适应线性信息算法的最小预算，它等于使第 $n$ 个逼近数不超过给定误差的最小 $n$。

凸包中的元素可以用少量元素的平均来逼近，这是神经网络逼近定理的核心。设 $H$ 为实内积空间，$G subset H$，且对所有 $g in G$ 有 $norm(g) <= b$。

#theorem[Maurey–Jones–Barron 定理][若 $f$ 属于 $G$ 的凸包，则对任意正整数 $N$，存在 $g_1, dots, g_N in G$ 使
$ norm(f - frac(1, N) sum_(i=1)^N g_i)^2 <= frac(b^2 - norm(f)^2, N) $。
若 $f$ 只属于 $G$ 的凸包的闭包，则对任意 $epsilon > 0$，右端可加上 $epsilon$。]

#proof[反复选取使当前误差下降最多的原子，并利用 $norm(g) <= b$ 控制误差平方的下降量。]

宽度为 $N$ 的浅层 ReLU 脊网络是形如 $x |-> c_0 + sum_(i=1)^N c_i op("relu")(lr(chevron.l w_i, x chevron.r) + b_i)$ 的函数。由上述定理可知，这类网络在任意紧集上一致稠密。一维情形有显式构造：把 $[a, b]$ 等分为 $N$ 段，$L$-Lipschitz 函数的分段线性 ReLU 插值误差不超过 $L (b - a) / (2 N)$，常数 $1/2$ 最优。逐坐标作用的 $1$-Lipschitz 激活不增大欧氏范数，因而多层感知机的全局 Lipschitz 常数不超过各层权重矩阵谱范数之积。

零点个数的控制是最佳逼近唯一性的来源。设 $u_1, dots, u_n$ 为区间 $(a, b)$ 上的光滑函数，其各阶顺序 Wronskian 行列式在 $(a, b)$ 上处处非零。

#theorem[Karlin–Studden 零点定理][任何非零线性组合 $sum_(i=1)^n c_i u_i$ 在 $(a, b)$ 中的零点个数（按重数计）严格小于 $n$；等价地，$u_1, dots, u_n$ 构成完全 Chebyshev 系。]

这一条件在 Pólya 的商导数约化下保持不变，并与离散 Wronskian 行列式在严格递增节点上非零等价；指数函数组 $x |-> e^(mu_j x)$（$mu_j$ 严格递增）与单项式组都是完全 Chebyshev 系。有限维 Haar 子空间恰对应最佳一致逼近的唯一性；反之，Mairhuber–Curtis 障碍表明平面三叉与圆周上不存在正偶数维的 Haar 子空间，而圆周上次数不超过 $N$ 的实三角多项式构成 $2 N + 1$ 维 Haar 子空间。

正算子给出一族具体的逼近过程。设 $B_m$ 为 $[0, 1]$ 上的 Bernstein 算子，$omega_2^sigma(f; delta)$ 为带权 $sigma(x) = sqrt(x (1 - x))$ 的 Ditzian–Totik 二阶光滑模。

#theorem[Păltănea 估计][对任意 $m >= 1$ 与 $x in [0, 1]$，有
$ abs(B_m f(x) - f(x)) <= frac(3, 2) omega_2(f; sigma(x) / sqrt(m)) $；
一致地有 $norm(B_m f - f)_(C([0, 1])) <= 2 omega_2^sigma(f; 1 / sqrt(m))$。]

更一般地，Korovkin 定理说明正线性算子列的收敛性只需在检验函数 $1$、$t$、$t^2$ 上验证，而正性不可省去；Voronovskaya 定理给出 Bernstein 算子的二阶渐近。迭代布尔和 $B_(m, ell) = I - (I - B_m)^ell$ 在 Ditzian–Totik 加权 Sobolev 空间 $W_r([0, 1])$ 上以 $m^(- r / 2)$ 的速度收敛（$1 <= r <= 2 ell$），超过 $2 ell$ 阶则出现饱和。

代数多项式逼近以 Legendre 基为自然工具，$sqrt(2 m + 1) P_m(2 x - 1)$ 构成 $L^2(0, 1)$ 的标准正交基，其 $n$ 项投影是次数小于 $n$ 的多项式中的最佳 $L^2$ 逼近。代数 Jackson 定理给出 $C^k([0, 1])$ 的 $n^(- k)$ 阶逼近，分数阶 $C^s$ 情形与 Legendre 投影的 $L^2$ 速率同样成立；在 $[-1, 1]$ 上，$L$-Lipschitz 函数可用次数不超过 $m$ 的多项式以 $16 L / m$ 的误差一致逼近。

#corollary[Müntz–Szász 定理][设 $(lambda_k)$ 为两两不同的正指数。$op("span") lr(\{ t^(lambda_k) \})$ 在 $L^2([0, 1])$ 中稠密当且仅当 $sum_k 1 / lambda_k = infinity$；在 $C([0, 1])$ 中添入常数函数 $1$ 后的一致稠密性也由同一条件刻画。]

最后，叠加表示给出另一种降维方式：对每个维数 $d$，存在 $2 d + 1$ 族连续单调内函数，使 $[0, 1]^d$ 上每个连续函数可写成 $sum_(i=1)^(2 d + 1) phi_i (sum_(q=1)^d psi_(i, q)(x_q))$，而单个外函数项在 $d >= 2$ 时不足以表示全部连续函数。

== 采样宽度、Gelfand 宽度与 Christoffel 函数

设 $D$ 为集合，$mu$ 为 $D$ 上的测度，$1 <= p <= infinity$，$F subset D -> bb(C)$ 为函数类。取节点 $x_1, dots, x_n in D$ 与重构函数 $phi_1, dots, phi_n in L_p (mu)$，线性采样算子把 $f$ 映为 $sum_(i=1)^n f(x_i) phi_i$，其最坏误差是 $sup_(f in F) norm(f - sum_(i=1)^n f(x_i) phi_i)_(L_p (mu))$。对赋范空间 $H$ 及连续线性嵌入 $J : H -> L_p (mu)$，第 $n$ 个 Gelfand 宽度取遍连续线性信息算子 $N : H -> bb(C)^n$ 的核上的最坏误差，第 $n$ 个逼近宽度（逼近数）取遍秩不超过 $n$ 的连续线性算子的最坏误差。

#definition[线性采样数][第 $n$ 个线性采样数是最坏采样误差对节点与重构函数取下确界所得的量，记作 $g_n^("lin")(F, L_p (mu))$；对赋范空间 $H$ 的闭单位球及其实现 $iota : H -> D -> bb(C)$，相应地记作 $g_n^("lin")(H, L_p (mu))$。]

#theorem[宽度的层次][对任意连续线性嵌入 $J$，有 $c_n(H, L_p (mu)) <= a_n(H, L_p (mu))$。若 $J$ 与某个实现几乎处处一致，且点值泛函在 $H$ 上连续，则当 $g_n^("lin")(H, L_p (mu))$ 有限时还有 $a_n(H, L_p (mu)) <= g_n^("lin")(H, L_p (mu))$。]

#proof[Gelfand 宽度可由取核上的信息算子达到，故不超过秩不超过 $n$ 的线性逼近的最坏误差。在后一情形下，把秩不超过 $n$ 的逼近算子换成在 $n$ 个节点上采样并作线性重构，即可得到所需估计。]

信息算子给出 $n$ 个线性泛函的值，任何使用连续线性信息的恢复算法（不必线性）都给出 Gelfand 宽度的上界；因而 Gelfand 宽度不超过线性采样宽度。

#definition[Christoffel 常数][对子空间 $V subset D -> bb(C)$，定义 $Lambda(V) = sup_(f in V, norm(f)_2 != 0) norm(f)_(L_infinity (mu)) / norm(f)_(L_2 (mu))$；以 $sup_(x in D) abs(f(x))$ 代替 $L_infinity (mu)$ 范数，得到强逐点版本 $Lambda_(sup)(V)$。]

#theorem[Christoffel 不等式][对每个 $f in V$ 有 $norm(f)_(L_infinity (mu)) <= Lambda(V) norm(f)_(L_2 (mu))$。若 $b_1, dots, b_n$ 是 $L_2 (mu)$-正交规范组，则 $Lambda(op("span") lr(\{ b_1, dots, b_n \}))^2 = norm(sum_(k=1)^n abs(b_k)^2)_(L_infinity (mu))$；在有限测度空间上还有 $n <= mu(D) Lambda(op("span") lr(\{ b_1, dots, b_n \}))^2$。对 $2 <= p <= infinity$，有 $norm(f)_p <= norm(f)_2^(2/p) norm(f)_infinity^(1 - 2/p)$。]

#proof[第一条由定义直接得到。正交规范组情形把 $f$ 展开为系数平方和为 $1$ 的线性组合，再用 Cauchy–Schwarz 不等式，并注意取到 $L_infinity (mu)$ 范数的方向可使等号成立。有限测度的下界由对 $sum_k abs(b_k)^2$ 积分得到，插值不等式是 Hölder 不等式的直接应用。]

#theorem[有界核再生核空间的采样宽度][设 $H$ 为 $D$ 上的标量再生核 Hilbert 空间，其再生核截面 $k_x$ 的范数有界，$P_X (x) = op("dist")(k_x, op("span") lr(\{ k_y | y in X \}))$ 为有限节点集 $X$ 的幂函数。则求值嵌入 $H -> ell_infinity (D)$ 的第 $m$ 个线性采样宽度等于 $inf_(abs(X) <= m) norm(P_X)_infinity$，而它的第 $n$ 个 Gelfand 宽度与逼近宽度都等于核平移集 $lr(\{ k_x | x in D \})$ 在 $H$ 中的第 $n$ 个 Kolmogorov 宽度。]

#proof[节点集 $X$ 上的核插值给出采样重构，其误差由幂函数控制；反向估计则把任意线性重构换成核张成空间上的正交投影。Gelfand 宽度与逼近宽度的等式由对偶性与 Hilbert 空间上 $c_n = a_n$ 得到，后者又等于第 $n$ 个奇异值。]

#example[子集宽度与 Kolmogorov 宽度的分离][设 $tau_m (S)$ 为仅用 $S$ 中至多 $m$ 个点的线性张成空间逼近 $S$ 的最坏误差。对 $bb(R)^2$ 中由两个标准基向量组成的集合 $A$，有 $d_1 (A) <= 1/sqrt(2) < 1 = tau_1 (A)$；一般地有 $d_m (S) <= tau_m (S)$。]

同一批结果还覆盖若干具体构造：二次加权空间 $C_(x^2)[0, infinity)$ 上的正线性算子收敛性由三个测试单项式决定；半轴上的二阶光滑模与 Peetre 泛函互相控制，并给出有界二阶导数函数的显式估计；一元 Taylor 多项式具有精确的 Lagrange 余项界，Wronskian 不为零的函数组可作同时多项式逼近；ReLU 激活的弧余弦核具有非负系数的幂级数，其 Gaussian 内积核的 Gram 矩阵半正定；由三角谐波生成的扩充完全 Chebyshev 组具有处处非零的 Wronskian；置换等变映射与注意力层在重排下保持协变，并可由加性耦合块的可逆链构造；闭集上满足凹模条件的函数可作带定量常数的光滑延拓。

== 正线性算子、Durrmeyer 型算子与卷积网络的逼近

设 $I subset.eq bb(R)$ 为区间，$n in bb(N)$。记 $b_(n,k)(x) = binom(n,k) x^k (1-x)^(n-k)$ 为 Bernstein 基，$s_(n,k)(x) = ((n x)^k)/(k!) e^(-n x)$ 为 Szász–Mirakjan 基。把 Bernstein 多项式的节点取值换成相邻小区间上的积分平均，得到 Bernstein–Kantorovich 算子
$ K_n f (x) = sum_(k=0)^n (n+1) integral_(k/(n+1))^((k+1)/(n+1)) f(t) dif t b_(n,k)(x), $
它只依赖 $f$ 在 $[0,1]$ 上的取值，次数不超过 $n$，保持常数、正性与 $L^1([0,1])$ 积分，且在 $C([0,1])$ 上是范数不超过 $1$ 的正线性算子。由 Bernstein 基与 Szász–Mirakjan 基构造积分核
$ K_n^D (x,y) = (n+1) sum_(k=0)^n b_(n,k)(x) b_(n,k)(y), quad K_n^S (x,y) = n sum_(k=0)^infinity s_(n,k)(x) s_(n,k)(y) = n e^(-n(x+y)) I_0 (2 n sqrt(x y)), $
其中 $I_0$ 为零阶修正 Bessel 函数；两核非负、连续，并对第二变量满足 Markov 归一化。相应的积分算子 $M_n f = integral_0^1 f(y) K_n^D (x,y) dif y$ 与 $S_n f = integral_0^infinity f(y) K_n^S (x,y) dif y$ 分别称为 Bernstein–Durrmeyer 算子与 Szász–Mirakjan–Durrmeyer 算子。对正线性算子 $L$，记其 $s$ 阶中心矩为 $mu_(L,s)(x) = L((t-x)^s)(x)$。

记 $cal(P)_s (I)$ 为 $I$ 上连续且满足 $abs(f(t)) <= M (1 + abs(t)^s)$ 的函数构成的代数，紧集上它与 $C(I)$ 重合；$W_alpha$ 为 $[0,infinity)$ 上局部可积且 $abs(f(t)) <= C e^(alpha t)$ 的函数空间。若 $0 < n$、$alpha < n$、$f in W_alpha$，则 $S_n f$ 连续且属于 $W_(alpha n/(n-alpha))$；其依据是核的精确 Laplace 型变换
$ integral_0^infinity e^(alpha y) K_n^S (x,y) dif y = n/(n-alpha) e^(alpha n x/(n-alpha)), $
而阈值 $alpha < n$ 不可改进。若正线性算子列 $(L_n)$ 满足指数型条件，其方差由光滑函数 $phi$ 控制，则 $s$ 阶中心矩有有限倒数幂展开 $mu_(L_n,s)(x) = sum_(j=floor((s+1)/2))^s g_(s,j)(x) n^(-j)$，系数 $g_(s,j)$ 光滑并由 $phi$ 递推决定，最高阶系数有显式表达；经典 Bernstein 算子列即为 $phi(x) = x(1-x)$ 的指数型算子列。

#lemma[单点 Peano–Taylor 定理][
设 $I subset.eq bb(R)$ 为凸集，$x in I$，$s >= 1$，且 $f$ 在 $x$ 处沿 $I$ 有 $s$ 阶经典累次导数。则
$ f(t) - sum_(k=0)^s f^((k))(x)/k! (t-x)^k = o((t-x)^s), quad t -> x, t in I. $
]

这里的高阶导数只要求在一点存在，不要求邻域上连续；在此弱假设下，累次导数对加法、数乘与乘积封闭，并满足 Leibniz 公式。函数 $f(t) = t^4 op("sin")(1/t)$ 在 $0$ 处有等于 $0$ 的二阶导数，却不属于 $C^2$，说明该条件严格弱于连续可微性。

#theorem[Bernstein–Kantorovich 算子的矩与渐近][
对 $n >= 1$ 与 $x in [0,1]$，
$ K_n (t-x)(x) = (1-2x)/(2(n+1)), quad 1/(12 (n+1)^2) <= K_n ((t-x)^2)(x) <= 1/(3(n+1)), quad (n+1) K_n ((t-x)^4)(x) <= 24 K_n ((t-x)^2)(x). $
因此 $K_n f$ 在 $[0,1]$ 上一致收敛于 $f$，并有连续模估计 $abs(K_n f(x) - f(x)) <= 2 omega(f, 1/(sqrt(3) sqrt(n+1)))$；若 $f in C^2([0,1])$，则成立二阶 Voronovskaya 型渐近，并带有由二阶导数的连续模给出的定量误差估计。
]

与经典 Bernstein 算子不同，端点处方差不消失：$K_n (t^2)(0) = 1/(3 (n+1)^2)$，且 $n K_n (t)(0) -> 1/2$。

#theorem[Derriennic 谱定理][
设 $L_k$ 为 $[0,1]$ 上按 Rodrigues 公式归一化的移位 Legendre 多项式，$lambda_(n,k) = product_(i=0)^(k-1) (n-i)/(n+k+1-i)$。则 $M_n L_k = lambda_(n,k) L_k$，核有 Mercer 展开 $K_n^D (x,y) = sum_(k=0)^n lambda_(n,k) L_k (x) L_k (y)$，且对 $f in L^1([0,1])$ 有
$ (M_n f)(x) = sum_(k=0)^n lambda_(n,k) lr(chevron.l L_k, f chevron.r) L_k (x). $
特别地，任意两个 Bernstein–Durrmeyer 算子可交换。
]

在 $L^1([0,1])$ 上 $M_n$ 是范数恰为 $1$ 的正收缩算子，并保持质量。

#theorem[Sikkema 逐点渐近展开][
设 $I$ 为凸集，$x in I$，$q$ 为偶数，正线性算子列 $(L_n)$ 的 $s <= q+2$ 阶中心矩满足 $mu_(L_n,s)(x) = O(n^(-floor((s+1)/2)))$。若 $f$ 在 $overline(I)$ 上有 $q+2$ 阶多项式增长，并在 $x$ 处有 $q+2$ 阶累次导数，则
$ L_n f (x) = sum_(k=0)^q f^((k))(x)/k! mu_(L_n,k)(x) + O(n^(-(q/2+1))). $
]

余项的小 $o$ 形式、任意多项式增长的情形以及在经典 Bernstein 算子上的具体化均由同一 Taylor 余项的两尺度控制得到。

转向非多项式型的逼近器。设滤波器 $w$ 的长度为 $s+1$，输入 $v in bb(R)^D$。零填充的扩张卷积由 $(w * v)_j = sum_ell w_(j-ell) v_ell$ 给出，越界项取零，输出长度为 $D+s$；它对 $v$ 是线性的，等于乘以一个 $(D+s) times D$ 的 Toeplitz 矩阵，并在向量与一元多项式的对应 $v mapsto sum_ell v_ell X^ell$ 下化为多项式乘法。深度为 $L$ 的扩张卷积网络逐层作用扩张卷积与 $op("max")(0,t)$，最后作线性读出，其参数总数与神经元总数分别为 $n_(L,s) = (s+1) L + (d + L s) + sum_(k=0)^(L-1) (d + (k+1) s)$ 与 $d_(L,s) = 1 + d + sum_(k=0)^(L-1) (d + (k+1) s)$。

#theorem[扩张卷积网络的万能逼近][
设 $d >= 1$，$2 <= s <= d$，$K subset.eq bb(R)^d$ 为紧集。对 $K$ 上连续的 $f$ 与 $epsilon > 0$，存在 $L_0$，使对每个 $L >= L_0$ 都有深度为 $L$、滤波器阶为 $s$ 的扩张卷积网络 $h$ 满足 $op("sup")_(x in K) abs(f(x) - h(x)) < epsilon$。
]

证明先把有限个 ReLU 脊函数之和在紧集上精确实现，再利用多项式的实因子分解。所得假设空间对深度单调并包含所有常数函数，其伪维数满足 $op("Pdim")(cal(H)_(L,s)) <= floor(40 L n_(L,s) op("ln") d_(L,s))$；$L^2$ 逼近与逐次一致收敛的变体同样成立，而 $s=0$ 时扩张卷积退化为逐坐标数乘，万能逼近失效。

#theorem[内蕴 Jackson 逼近定理][
对 $1 <= r$，存在只依赖 $r$ 的常数 $C$，使 $[-1,1]$ 上每个 $r$ 次连续可微函数 $g$ 与每个 $m >= 1$，有次数不超过 $m$ 的多项式 $p$ 满足 $norm(g-p)_infinity <= C m^(-r) norm(g^((r)))_infinity$。经张量化，对非退化闭盒 $B = product_j [a_j, b_j]$，存在只依赖 $d, a, b, r$ 的常数 $C$，使每个在 $B$ 上 $r$ 次连续可微的 $f$ 与每个 $n >= d r$，有总次数不超过 $n$ 的多元多项式 $p$ 满足
$ norm(f-p)_(infinity, B) <= C n^(-r) sum_j norm(partial_j^r f)_(infinity, B). $
]

== 多元连续函数的叠加表示与采样宽度

设 $I = [0, 1]$，$d$ 为正整数。对 $0 <= q <= 2 d$ 与 $1 <= p <= d$，取内层一元函数 $phi_(q p) : I -> bb(R)$ 及外层一元函数 $Phi_q : bb(R) -> bb(R)$。

#definition[两层叠加算子][内层坐标和指 $x mapsto sum_(p=1)^d phi_(q p)(x_p)$；外层函数与之复合后相加，得到叠加算子
$ S_(Phi, phi)(x) = sum_(q=0)^(2 d) Phi_q lr(( sum_(p=1)^d phi_(q p)(x_p) )) . $]

分离性质来自平移的有理网格：固定网格参数 $m$ 后，每个平移量给出 $I^d$ 的一族闭立方体，直径不超过 $1/m$，不同指标的立方体两两不交；鸽巢原理给出 $(d + 1)$ 重覆盖：每点至少落在 $d + 1$ 个平移量的某个网格立方体中。

#lemma[压缩级数][设内层函数组 $phi$ 满足：对任意 $delta > 0$，存在 $I^d$ 的有限紧覆盖，其网径不超过 $delta$，且每个内层坐标和在该覆盖各成员上的像两两不交。则对任意连续函数 $f : I^d -> bb(R)$ 与 $epsilon > 0$，存在连续的外层函数 $Phi_q$ 使 $S_(Phi, phi)$ 与 $f$ 的一致距离小于 $epsilon$。]
#proof[在两两不交的紧集上作统一有界的连续插值，得到一步压缩；把各步修正项叠成一个一致收敛的几何级数，即得所需的外层函数。]

#theorem[Kolmogorov–Arnold 叠加定理][对每个 $d >= 1$，存在只依赖于 $d$ 的单调连续内层函数 $phi_(q p) : I -> I$，使每个连续函数 $f : I^d -> bb(R)$ 都能精确表示为
$ f(x) = sum_(q=0)^(2 d) Phi_q lr(( sum_(p=1)^d phi_(q p)(x_p) )) , $
其中 $Phi_q$ 连续。经仿射重标度，结论对任意闭立方体 $[a, b]^d$ 成立；再由 Tietze 延拓，对任意紧集 $K subset bb(R)^d$ 上的连续函数也成立。]
#proof[取和不超过 $1$ 且在 $bb(Q)$ 上线性无关的正权。Kahane 的 Baire 范畴论证给出单调连续的内层函数，使各坐标和分离所有平移有理网格立方体，从而满足压缩级数引理的假设。]

若一元函数族 $cal(S)$ 在每个紧区间上按局部一致收敛稠密，则由两阶段一致扰动定理，外层函数可取自 $cal(S)$。外层函数全取仿射函数时，二元乘积函数不能被一致逼近到误差 $1/4$ 以内；目标函数不连续时，单点示性函数不能被连续叠加算子一致逼近到误差 $1/2$ 以内。

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$(D, mu)$ 为测度空间，$F$ 是由 $D$ 上 $bb(K)$-值函数组成的赋范空间，其点值求值连续，并带有到 $L_2(mu)$ 的连续线性嵌入；紧空间上的连续函数空间、有限维欧氏空间与 $ell_2$ 都是例子。

#definition[最坏情形宽度][对 $n in bb(N)$，线性采样宽度为
$ e_n (B_F)_(L_2(mu)) = inf_(x_1, dots, x_n; phi_1, dots, phi_n) sup_(norm(f) <= 1) norm( f - sum_(i=1)^n f(x_i) phi_i )_(L_2(mu)) , $
其中节点取自 $D$，$phi_i in L_2(mu)$。允许任意重构映射时得采样宽度 $g_n$；把重构限制为秩不超过 $n$ 的连续线性算子得线性宽度 $a_n$；由 $n$ 个连续线性泛函决定的重构给出 Gelfand 宽度 $c_n$。]

这些宽度满足 $c_n <= g_n <= e_n$，线性宽度等于嵌入算子的第 $n$ 个奇异值，算子 Gelfand 数从下方控制 $c_n$。可和性经二进缩并传递：若非增非负序列 $a_k$ 满足 $sum_j a_(m+j)^r < infinity$，$r > 0$，则
$ a_(2^(k+1) m) <= 2^(-k/r) lr(( sum_j a_(m+j)^r ))^(1/r) . $
加权最小二乘给出显式重构：经验 Gram 矩阵有正的下框架界时，单位球上残差被 $c^2$ 控制即推出 $e_k <= c$。

#theorem[Dolbeault–Krieg–Ullrich 采样定理][若线性宽度的 $r$ 次幂可和，则在 $b$ 倍过采样下，第 $b n$ 个线性采样宽度由线性宽度的 $r$-幂尾和的 $r$ 次根控制，常数只依赖于 $b$ 与 $r$。在带计数测度的 $bb(R)^d$ 上，该估计对任意 $b >= 2$、$n >= 2$、$r > 0$ 成立。]
#proof[对采样 Gram 矩阵应用 Kadison–Singer 谱分割定理，分块选取采样泛函，误差即由线性宽度的尾和给出；欧氏情形由显式计算验证。]

过采样因子不可省：三维空间中取 $n = 2$ 时，$b <= 1$ 的右端已不能控制采样宽度。在 $ell_2(bb(N))$ 上线性采样宽度恒等于 $1$，而线性宽度的 $r$ 次幂不可和，说明可和性假设同样必要。环面上有非线性版本：稀疏的 $L_2$ 泛离散化节点给出无条件恢复，零维环面上单点采样即可精确恢复，缺少过采样时常数空间在 $m = 1$ 处给出宽度为 $1$ 的反例。

最后考虑浅层网络。设激活函数 $sigma : bb(R) -> bb(R)$ 局部有界且 Borel 可测。与收缩的光滑凸核作卷积得到光滑化函数 $sigma_n$，它在每个紧区间上按 $L^1$ 收敛于 $sigma$。若 $sigma$ 不几乎处处等于多项式，则对每个阶数 $m$ 存在 $n$ 使 $sigma_n$ 的 $m$ 阶导数不恒为零；由此，光滑化的脊原子可在 $L^r(mu)$ 中被以 $sigma$ 为激活的浅层网络任意逼近。

#theorem[Leshno–Lin–Pinkus–Schocken 泛逼近定理][设激活函数 $sigma : bb(R) -> bb(R)$ 局部有界、Borel 可测，且不几乎处处等于任何多项式。若 $mu$ 是 $bb(R)^d$ 上紧支撑的有限测度且关于 Lebesgue 测度绝对连续，则对 $1 <= r < infinity$，由 $sigma$ 生成的有限宽浅层网络在 $L^r(mu)$ 中稠密。若 $sigma$ 连续且不是多项式，则对任意紧集 $K subset bb(R)^d$，此类网络在 $C(K)$ 的一致范数下稠密。]
#proof[光滑化把 $sigma$ 化为光滑函数并保持非多项式性；由各阶导数不消失可构造浅层网络逼近多项式，再由多项式在 $L^r(mu)$ 与 $C(K)$ 中的稠密性得结论。]

排除多项式激活是必要的：若 $sigma$ 几乎处处等于次数为 $m$ 的多项式，则其浅层网络不能把 $x mapsto x_1^(m+1)$ 在一致范数或 $L^r$ 范数下逼近到任意精度；ReLU 网络按 $L^2$ 逼近平方范数、单位阶跃网络按 $L^1$ 逼近第一坐标是正面例子。

== 指数和的 Hankel 秩、径向基核与浅层网络的逼近

设 $b = (b_k)_(k in bb(N))$ 是取值于交换环 $R$ 的序列。与它对应的 $m times n$ 阶 Hankel 矩阵是 $H_(m,n)(b) = (b_(i+j))_(0 <= i < m, 0 <= j < n)$；将列的次序颠倒便得到 Prony–Toeplitz 矩阵。它只依赖于序列的前 $m+n-1$ 项，转置仍是同一序列的 Hankel 矩阵，小尺寸矩阵是大尺寸矩阵的主子矩阵。在任何交换半环上，这两种矩阵的秩相同。

#definition[指数和序列][设 $alpha_1, dots, alpha_M, z_1, dots, z_M in R$。由振幅 $alpha_j$ 与节点 $z_j$ 生成的指数和序列是 $b_k = sum_(j=1)^M alpha_j z_j^k$（$k in bb(N)$）。]

#theorem[Kronecker–Prony 秩定理][设 $F$ 为域，节点 $z_1, dots, z_M in F$ 两两不同，振幅 $alpha_j != 0$。若 $M <= n$，则 $n times n$ 阶 Hankel 矩阵 $H_(n,n)(b)$ 的秩等于 $M$。]

#proof[将 $H_(r,s)(b)$ 分解为 $r times M$ 阶与 $M times s$ 阶 Vandermonde 矩阵夹一个对角阵之积，秩不超过 $M$ 立即得出；当 $r, s >= M$ 时两个 Vandermonde 矩阵均满秩，故秩达到 $M$。]

一般 $r times s$ 阶 Hankel 矩阵的秩不超过 $M$，且在 $r, s >= M$ 时恰为 $M$；$M times (M+1)$ 阶 Prony–Toeplitz 矩阵的秩也是 $M$。$M times M$ 阶 Hankel 矩阵的行列式有精确的 Vandermonde 型公式，在上述条件下非零。

径向基函数由单变量径向核生成：薄板样条核 $phi_k(r) = r^(2k) log r$（$k >= 1$ 时在 $r = 0$ 处取值 $0$，连续且为偶函数，在 $(0,1)$ 上为负，在 $r > 1$ 时为正），以及径向幂核 $psi_nu(r) = r^nu$（$nu > 0$ 时在 $[0, infinity)$ 上连续）。给定中心 $c in bb(R)^d$，平移是 $x mapsto phi(norm(x - c))$；插值矩阵 $(phi(norm(x_i - x_j)))_(i,j)$ 对称，对角元为 $phi(0)$，其主子矩阵仍是以中心前缀构成的插值矩阵，径向幂插值矩阵在中心作正伸缩时按齐次方式变化，非奇异性则保持不变。

由于 $x mapsto norm(x - c)^2$ 处处实解析，两种核的平移在每个 $y != c$ 处都实解析。反之，$k >= 1$ 时的薄板样条平移、以及 $nu > 0$ 不是偶自然数时的径向幂平移，在中心 $c$ 处都不实解析；两两不同中心的这类平移在任意开集上线性无关。一维情形里 $t mapsto phi_k abs(t - t_0)$ 不满足任何系数在 $t_0$ 处实解析的二次关系。

#definition[脊函数网络与假设空间][设 $sigma : bb(R) -> bb(R)$。方向 $w in bb(R)^d$、偏置 $b in bb(R)$ 的脊原子是 $x mapsto sigma(lr(chevron.l w, x chevron.r) + b)$；宽度为 $N$ 的浅层网络取 $f(x) = sum_(j=1)^N a_j sigma(lr(chevron.l w_j, x chevron.r) + b_j)$。假设空间 $cal(H)_sigma$ 是所有脊原子张成的实线性空间，它等于所有宽度类 $cal(H)_(sigma,N)$ 的并。]

参数 $(a, w, b)$ 可与 $bb(R)^(N d + 2N)$ 的坐标向量互相拉平，宽度类关于零填充单调嵌套。激活 $sigma in C^k$ 时脊原子与网络求值都是 $C^k$ 的，连续激活给出连续函数。以 $P_(w,b) = lr(\{ x | lr(chevron.l w, x chevron.r) + b = 0 \})$ 记划分超平面：当 $w != 0$ 时，$x$ 到它的距离是 $abs(lr(chevron.l w, x chevron.r) + b) / norm(w)$，闭球与它相交当且仅当该距离不超过半径。

对 ReLU 网络可作规范化的定向描述。定向锥 $cal(O)_+ subset bb(R)^d without {0}$ 是凸锥，且与 $-cal(O)_+$ 一起划分非零向量，字典序锥是标准的例子。非退化网络可改写为规范化形式 $x mapsto b_2 + sum_(j=1)^N Delta_j (sigma_j (lr(chevron.l frak(n)_j, x chevron.r) - o_j))_+$，其中 $frak(n)_j$ 是 $cal(O)_+$ 中的单位法向。令 $P_j$ 为折线超平面，$A_j$ 为激活域，则该响应在 $union.big_j P_j$ 之外 Fréchet 可微，微分为 $sum_j chi_(A_j)(x) sigma_j Delta_j frak(n)_j$；单个 ReLU 神经元在其折线超平面上处处不可微。

#theorem[连续激活的紧集一致逼近][设 $sigma : bb(R) -> bb(R)$ 连续。则有限脊组合 $x mapsto sum_i c_i sigma(lambda_i x + theta_i)$ 能在每个紧区间上一致逼近任意连续函数，当且仅当 $sigma$ 不与任何多项式在 $bb(R)$ 上处处相等。]

#proof[充分性先对光滑非多项式激活用差分构造出各阶幂函数，再经多元多项式合成与紧集上的 Weierstrass 逼近过渡到一般连续激活；必要性则利用多项式激活的脊组合仍落在多项式空间中，从而给出统一的误差下界。]

特别地，光滑非多项式函数、有界非常数的 $C^k$ 函数、双曲正切、sigmoid、ReLU、指数函数以及不连续的 Heaviside 阶跃都是这种激活，而多项式与常值函数不是。于是对紧集 $K subset bb(R)^d$，任意连续非多项式激活的浅层网络在 $C(K)$ 中一致稠密；对有界非常数连续激活得到 Cybenko 定理，向量值网络逼近 $bb(R)^r$ 值函数的情形同样成立；有界非常数 $C^k$ 激活还给出 $C^k(K)$ 中的稠密性。设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域、$1 <= p < infinity$，则由有界非常数 $C^k$ 激活的浅层网络张成的子空间在 $W^(k,p)(Omega)$ 中稠密，并具有宽度阈值形式。

#theorem[Mhaskar 定量速率][设 $d >= 1$。存在只依赖于 $d$ 的常数 $mu_d > 0$，使得对任意光滑非多项式激活 $sigma$、任意 $R > 0$ 与立方体 $[-R, R]^d$ 上的 $C^1$ 函数 $f$，宽度为 $M$ 的浅层网络的逼近误差以 $M^(-1/2)$ 的量级衰减。]

#proof[Corominas 定理保证存在一点使激活的各阶导数全非零，于是固定宽度 $(K+1)^d <= M$ 的网格差分可以合成任意坐标次数不超过 $K$ 的多元多项式，再与 Chebyshev–Jackson 的 $C^1$ 逼近速率结合。]

Corominas 定理本身给出：光滑函数不是多项式，当且仅当存在一点使它的各阶导数全部非零。二次激活 $t mapsto t^2$ 的网络则不能以小于 $1/4$ 的误差逼近 $x mapsto x^3$。

#theorem[分支–主干网络的算子逼近][设 $X$ 为拓扑空间，$K_1 subset X$ 非空，$K_2 subset bb(R)^d$ 紧，$V subset C(K_1, bb(R))$ 紧，$G : V -> C(K_2, bb(R))$ 连续。则对任意 $epsilon > 0$，存在有限个传感器点 $y_1, dots, y_N in K_1$、连续函数 $phi_1, dots, phi_K$ 与主干浅层网络 $psi_1, dots, psi_K : bb(R)^d -> bb(R)$，使得 $abs(G(u)(x) - sum_(k=1)^K phi_k(u) psi_k(x)) < epsilon$ 对所有 $u in V$、$x in K_2$ 成立，并且每个 $phi_k$ 可由以 $u mapsto u(y_j)$ 为输入的浅层网络实现。]

#proof[先用紧空间上的 Schauder 帐篷单位分解把 $G$ 一致逼近为有限个张量项之和，再由 Stone–Weierstrass 定理用有限传感器点上的多项式逼近各分支函数，最后用浅层网络逼近这些多项式与主干函数。]

== 逼近论中的 Bernstein 算子、神经网络类与稀疏恢复

设 $S$ 为有限维欧氏空间中的紧集，$cal(P)_k(S)$ 为次数不超过 $k$ 的多元多项式在 $S$ 上的限制所成的子空间，并记 $E_k(f) = inf_(P in cal(P)_k(S)) norm(f - P)_(infinity)$。该子空间对线性运算与逐点乘法封闭（次数相加），常数函数总在其中，且最佳逼近元总存在。若 $T$ 的各坐标是次数不超过 $d$ 的多项式，则复合函数 $f(T(x))$ 的 $d k$ 次最佳逼近误差不超过 $f$ 的 $k$ 次最佳逼近误差。结合坐标平方映射 $u |-> (u_0^2, dots, u_m^2)$ 从单位球面到标准单纯形的满射性，$sqrt(t)$ 在 $[0,1]$ 上的 $k$ 次最佳逼近误差等于 $abs(u)$ 在 $[-1,1]$ 上的 $2k$ 次最佳逼近误差。特别地，存在绝对常数 $c_1, c_2 > 0$，使每个 $k >= 1$ 都有 $c_1 / k <= E_k(abs) <= c_2 / k$。

#definition[单纯形 Bernstein 算子][设 $Delta^m subset bb(R)^(m+1)$ 为标准概率单纯形，$Lambda_n^m = lr(\{ a in bb(N)^(m+1) | sum_i a_i = n \})$，$B_(n,a)(X) = binom(n, a) product_i X_i^(a_i)$。对 $h : bb(R)^(m+1) -> bb(R)$，令 $(B_n h)(X) = sum_(a in Lambda_n^m) h(a/n) B_(n,a)(X)$。]

$n$ 次 Bernstein 系数在 $Delta^m$ 上唯一；系数落在 $[-M, M]$ 内时函数在 $Delta^m$ 上被 $M$ 控制，因此 $B_n$ 对上确界范数是压缩的，并保持总次数。对连续函数 $h$ 有逐点收敛 $B_N h -> h$；一步差满足 $abs((B_n P)(p) - (B_(n+1) P)(p)) <= 4(m+1) (k^2/n^2) M$。

#theorem[Bernstein 反演][设 $C_m = 8(m+1)$，$n >= 1$ 且 $C_m k^2 / n <= 1 / 2$。则 $Delta^m$ 上被 $M$ 控制的任一总次数不超过 $k$ 的多项式，其 $n$ 次 Bernstein 系数均落在 $[-2M, 2M]$ 内。]

#proof[把相邻两次 Bernstein 系数之差表为离散差分的加权平均，再用一步差估计逐级累加；当 $C_m k^2/n <= 1/2$ 时所得级数收敛并给出所述系数界。]

圆周上的 $r$ 阶前向差分给出光滑模 $omega_r(f,t)$，它不超过 $2^r norm(f)$，且 $omega_r(f, m t) <= m^r omega_r(f, t)$。以 Fejér 核的 $p$ 次幂作卷积得到广义 Jackson 算子，其值是次数不超过 $p(m-1)$ 的三角多项式。

于是，对 $1 <= r$ 与 $0 < s < r$，圆周上连续函数的最佳三角逼近误差以 $k^(-s)$ 的速度衰减，当且仅当 $omega_r(f,t)$ 以 $t^s$ 的速度衰减：正向由 Jackson 算子的误差估计给出，反向则结合三角多项式的 Bernstein 差分不等式。

多元情形中，对紧集 $K subset U$ 上 $a$ 次连续可微且 $a$ 阶导数满足 $alpha$-Hölder 条件的函数，用局部化与张量化的偶广义 Jackson 算子，可得 $E_k(g) <= C k^(-(a+alpha))$ 型的估计，常数只依赖于 $K$、$U$、$a$、$alpha$ 与 $g$ 的 Hölder 模。

重标度 Softplus 激活 $"sp"_tau(z) = tau^(-1) ln(1 + e^(tau z))$（$tau > 0$）严格大于 $z$，且 $0 < "sp"_tau(z) - max(z,0) <= ln 2 / tau$，故当 $tau -> infinity$ 时它一致收敛到 ReLU；而当 $tau -> 0^+$ 时它在原点发散。导数 $e^(tau z)/(1+e^(tau z))$ 落在 $(0,1)$ 内，故 $"sp"_tau$ 是 $1$-Lipschitz 的，二阶导数被 $tau/4$ 控制。恒等式 $cos(xi z) = 1 - xi^2 integral_0^1 cos(xi t) (max(z-t,0) + max(-z-t,0)) dif t$ 把余弦模写成 ReLU 的积分；用 $"sp"_tau$ 替换 ReLU 即得 $[-1,1]$ 上的光滑近似，其一致误差不超过 $2 xi^2 ln 2 / tau$。

以 $u_p(x) = b + sum_i w_i phi(lr(chevron.l v_i, x chevron.r) - theta_i)$ 定义两层神经网络，其中各隐层方向的 $ell^1$ 范数为 $1$；容许参数还要求 $abs(b) <= B_"bias"$、$abs(theta_i) <= B_"thresh"$ 与 $sum_i abs(w_i) <= B_"weight"$。取 $phi = "sp"_tau$、$tau >= 1$，在单位立方体 $[0,1]^d$ 上有 $max(abs(u_p(x)), norm(nabla u_p(x))) <= B_"bias" + (2 + B_"thresh") B_"weight"$；参数到函数的映射是 Lipschitz 的，$abs(u_p(x) - u_(p')(x)) <= (4 + 8B) d(p,p')$，平方函数类的相应常数为 $36B(5+8B)$。由体积装填估计，$n$ 维空间中半径 $R$ 的球内子集的 $epsilon$-覆盖数不超过 $floor((2R/epsilon + 1)^n)$；再结合乘积覆盖数不等式与 Lipschitz 映射的覆盖数压缩，即得函数类覆盖数的显式上界。

#definition[连续 Tchebychev 系统][$bb(R)$ 的子集 $s$ 上的连续函数组 $phi_0, dots, phi_(M-1)$ 称为 $s$ 上的连续 Tchebychev 系统，若对任意严格递增的 $t_0 < dots < t_(M-1)$（均属于 $s$），配置矩阵 $(phi_m(t_j))$ 的行列式非零；若该行列式恒正，则称系统是正向定向的。]

非零线性组合在 $[a,b]$ 上至多有 $M-1$ 个零点；一个 $M$ 维子空间是 Haar 子空间，当且仅当它由某个连续 Tchebychev 系统张成。单项式、频率严格递增的指数函数与平移高斯函数都是正向定向的例子，完全 Chebyshev 系统亦然。若 $P$ 与 $N$ 分别是非零组合的非变号零点集与变号零点集，则 $abs(P) + 2 abs(N) <= M - 1$。

Karlin–Studden 的非负插值定理断言：若 $phi$ 为 $[a,b]$ 上 $M$ 阶连续 Tchebychev 系统，$T' subset (a,b)$ 有限且 $2 abs(T') + 1 <= M$，则存在系数 $c$，使 $q = sum_m c_m phi_m$ 在 $[a,b]$ 上非负，且 $q(t) = 0$ 当且仅当 $t in T'$；其证明对节点作归纳，用配置矩阵的非退化性逐步解出插值条件。开区间条件不可省略：在 $[0,1]$ 上取 $M=3$ 的正向定向系统 $(1, x^2(1-x^2), x^2 - 3x/4)$，相应的结论在节点取于端点时失效。对 $epsilon$-分离的有限集 $T'$（$abs(T') <= K$）与 $[a,b]$ 上有界的函数 $F'$，当 $M >= 2K+2$ 为偶数时，正向定向的 $T$-系统可与 $F'$ 组成 $T^*_(K,epsilon)$-系统，使某个线性组合在 $[a,b]$ 上控制 $F'$，且其零点集恰为 $T'$。

最后转向稀疏恢复。序列 $c$ 的 $ell^0$-基数是其支集的势，无穷支集取 $infinity$。对 $M subset iota$，$d_M$ 表示把 $M$ 之外坐标置零所得的坐标限制，则 $norm(d_M)_1 + norm(d_(M^c))_1 = norm(d)_1$。任一有界线性算子 $theta$ 作用于 $ell^1(iota)$ 时满足 $theta(a) = sum_i a_i theta(e_i)$，级数无条件收敛；反之，范数有界的族给出合成算子，逐点 $ell^1$-可和的泛函族给出分析算子。

#theorem[零空间性质刻画][称线性映射 $theta$ 具有 $k$ 阶零空间性质，若每个非零核向量 $d$ 与每个满足 $abs(M) <= k$ 的 $M$ 都满足 $norm(d_M)_1 < norm(d)_1 / 2$。则 $theta$ 具有 $k$ 阶零空间性质，当且仅当每个 $k$-稀疏的 $c$ 都是方程 $theta d = theta c$ 的唯一 $ell^1$-极小解。]

#proof[必要性：把任一其他解写成 $c$ 与一个核向量之和，用限制范数不等式比较两者；充分性则反向构造，若核向量违反不等式，即可造出范数更小的解。]

该刻画是精确的：存在具有非平凡核的满射合成算子，满足 $3$ 阶零空间性质，却在 $4$ 阶失效。

== 泛采样离散化与超限直径

设 $(Omega, mu)$ 为概率空间，$I$ 为指标集，$cal(D) = (D_i)_(i in I)$ 是 $Omega$ 上的一族复值可测函数，称为字典。对有限集 $J subset.eq I$，令 $V_J(cal(D))$ 为由 $D_j$（$j in J$）张成的子空间，并记
$ Sigma_v(cal(D)) = union.big_(abs(J) <= v) V_J(cal(D)) $
为 $v$ 项稀疏逼近元的集合。泛离散化寻求一组与被逼近函数无关的采样点，使它们同时恢复整族子空间上的 $L_p$ 范数。

#definition[泛采样离散化][设 $cal(X)$ 是 $Omega$ 上子空间的一个集合，$p >= 1$，$0 < epsilon < 1$。称点 $xi_1, dots, xi_m in Omega$ 给出 $cal(X)$ 的 $epsilon$-精度 $L_p$-泛离散化，若对一切 $V in cal(X)$ 与 $f in V$ 都有
$ (1 - epsilon) norm(f)_(L_p(mu))^p <= 1/m sum_(j=1)^m abs(f(xi_j))^p <= (1 + epsilon) norm(f)_(L_p(mu))^p. $
取 $epsilon = 1/2$ 即得通常意义下的泛离散化；使上式成立的最小 $m$ 称为样本复杂度，记作 $m(cal(X), p)$。]

称字典一致有界，若 $abs(D_i(x)) <= 1$ 对一切 $i in I$ 与 $x in Omega$ 成立。若对任意有限集 $J$ 与系数 $a_j$ 有
$ sum_(j in J) abs(a_j)^2 <= K norm(sum_(j in J) a_j D_j)_(L_2(mu))^2, $
则称其为常数 $K$ 的 Bessel 系；若上式两侧都有比较，即
$ R_1 lr(( sum_(j in J) abs(a_j)^2 ))^(1/2) <= norm(sum_(j in J) a_j D_j)_(L_2(mu)) <= R_2 lr(( sum_(j in J) abs(a_j)^2 ))^(1/2), $
则称其为常数 $R_1, R_2$ 的 Riesz 系，$R_1 = R_2 = K = 1$ 时即为 $L_2(mu)$ 中的标准正交系。把规模为 $m_0$ 的 $(1/4)$-精度离散化循环重复，可得任意规模 $m >= 5 m_0$ 的 $(1/2)$-精度离散化。

#theorem[Dai–Temlyakov 随机 $L_p$-泛离散化][设 $cal(D)$ 是概率空间上有限、可测且一致有界的 Bessel 系，常数为 $K$。若 $1 <= p <= 2$ 且 $0 < epsilon < 1$，则对每个 $u >= 1$ 存在只依赖 $K, p, epsilon, u$ 而与 $abs(I)$ 无关的样本数 $m$，使得独立均匀抽取的 $m$ 个点以正概率给出 $Sigma_u(cal(D))$ 的 $epsilon$-精度 $L_p$-泛离散化；特别地，对 $1$-稀疏逼近元有显式的样本数界。]

#proof[先对 $u$ 项稀疏组合建立 $L_2$ 与 $L_p$ 的 Nikolskii 型不等式，把问题化为 $L_2$ 情形；再用 Maurey 的经验方法估计 $ell_1$ 凸包在 $ell_infinity^m$ 中的覆盖数，并对有限 Rademacher 族作多尺度链式估计与 Giné–Zinn 对称化，以控制随机采样点上的经验过程。]

#theorem[$epsilon$-精度 $L_p$-泛离散化（$p > 2$）][设 $cal(D)$ 是概率空间上有限、可测且一致有界的 Riesz 系，常数为 $R_1, R_2$。若 $2 < p < infinity$ 且 $0 < epsilon < 1$，则对每个 $u >= 1$ 存在只依赖 $R_1, R_2, p, epsilon, u$ 的样本数 $m$ 与点 $xi_1, dots, xi_m in Omega$，给出 $Sigma_u(cal(D))$ 的 $epsilon$-精度 $L_p$-泛离散化。]

#proof[把 $abs(f)^p$ 按二进尺度分层截断并作望远镜求和，在每一层上用 Rademacher 最大值不等式与对称化控制偏差。]

#theorem[Bourgain–Haviv–Regev $L_2$-泛离散化][设 $cal(D)$ 是概率空间上有限、可测且一致有界的标准正交系。则对每个 $0 < epsilon < 1$，存在只依赖 $epsilon$ 的样本数 $m$ 与点 $xi_1, dots, xi_m in Omega$，使这些点给出 $V_I(cal(D))$ 中一切函数的 $epsilon$-精度 $L_2$-泛离散化。]

#proof[给每个原子配上标号并扩充为 $plus.minus 2 D_j$ 与 $plus.minus 2 upright(i) D_j$，考察这些原子的 $k$ 字母词的经验平均。在乘积测度上用 Bernstein–Chernoff 型集中不等式控制每个词的偏差，并同时对所有词作 Maurey 逼近以处理例外集。]

样本复杂度有不可改进的下界：若 $m < u <= abs(I)$，则限制在某个 $u$ 元指标集上的取值算子有非零核，故任何 $m$ 个点都不能给出 $Sigma_u(cal(D))$ 的 $epsilon$-精度 $L_p$-泛离散化。一致有界性同样不可去掉：对任意 $p > 0$ 与 $m$，存在两点概率空间上的可测标准正交系，使任何 $m$ 个点都无法给出所需的泛离散化；Bessel 常数的阈值 $K >= 1$ 在概率空间上也是尖锐的。

#definition[Fekete 直径与超限直径][设 $K subset.eq bb(R)$ 为紧集。对 $n >= 2$，令
$ d_n(K) = sup_(x_1, dots, x_n in K) lr(( product_(1 <= i < j <= n) abs(x_i - x_j) ))^(2/(n(n-1))), $
并约定 $n < 2$ 时 $d_n(K) = 0$。当 $K$ 紧时上确界有限且 $d_n(K)$ 关于 $n$ 单调不增，故极限 $d(K) = lim_(n -> infinity) d_n(K)$ 存在，称为 $K$ 的超限直径（对数容量）。]

记 $tau_n(K)$ 为 $K$ 上首一 $n$ 次多项式的一致范数的下确界。

#theorem[Fekete–Chebyshev 定理][对任意紧集 $K subset.eq bb(R)$ 有 $tau_(m+n)(K) <= tau_m(K) tau_n(K)$，从而 $tau_n(K)^(1/n)$ 收敛，并且
$ lim_(n -> infinity) tau_n(K)^(1/n) = d(K). $
此外，向 $K$ 添加一点不增大超限直径，且 $d(lr([-1, 1])) = 1/2$，更一般地 $d(lr([a, b])) = (b - a)/4$。]

#proof[次乘性由首一多项式的乘积给出，极限的存在性是 Fekete 次乘性引理的直接应用。极限与 $d(K)$ 相等，则由 Fekete 点上的插值与 Chebyshev 多项式零点的交错比较得到。]

现转向整系数多项式的逼近。记 $B(K, bb(Z))$ 为在 $K$ 上一致范数严格小于 $1$ 的整系数多项式全体，它在乘法下封闭。定义小多项式零核 $J_0(K, bb(Z))$ 为 $K$ 中被 $B(K, bb(Z))$ 中每个多项式消去的点，它是闭集；又定义 Fekete 代数核 $J(K, bb(Z))$ 为 $K$ 中所有复共轭根仍落在 $K$ 内的代数整数。Hewitt–Zuckerman 逼近引理断言：$K$ 上每个在 $J_0(K, bb(Z))$ 上为零的连续函数都能被整系数多项式一致逼近，其基础是 $lr([0, 1])$ 上在两端点为零的连续函数的整系数 Bernstein 逼近。Fekete 的包含关系 $J(K, bb(Z)) subset.eq J_0(K, bb(Z))$ 来自共轭范数的整数性：若 $bb(Q)$ 上不可约的首一整系数多项式 $Q$ 与 $P in bb(Z)[X]$ 有公共根，则 $Q divides P$，从而 $P$ 在 $Q$ 的一切复根上为零。

#theorem[Ferguson 代数核定理][设紧集 $K subset.eq bb(R)$ 满足 $d(K) < 1$。则存在次数至少为 $1$ 的首一整系数多项式 $P_0 in B(K, bb(Z))$，并且
$ J_0(K, bb(Z)) = J(K, bb(Z)). $
特别地，代数核是有限集；$K$ 上的连续函数 $f$ 能被整系数多项式一致逼近，当且仅当 $f$ 在代数核上与某个整系数多项式取值一致。]

#proof[由 $d(K) < 1$ 与 Fekete–Chebyshev 定理可构造首一的小整系数多项式；结合共轭范数的整数性与上述可除性引理，两个核相等。有限性来自首一小多项式在代数核上取值的限制，逼近刻画则是 Hewitt–Zuckerman 引理与在有限核上作整系数插值的推论。]

例如 $J(lr([0, 1]), bb(Z)) = lr(\{ 0, 1 \})$，故 $lr([0, 1])$ 上的连续函数可由整系数多项式一致逼近，当且仅当它在 $0$ 与 $1$ 处的取值为整数；$lr([0, 1/2])$ 上条件仅为 $f(0) in bb(Z)$；$lr([1/4, 3/4])$ 的代数核为空。

== 加权切比雪夫问题与 Jacobi 权的最佳逼近

设 $K subset bb(C)$ 为紧集，$w : K -> bb(R)$ 为权函数。多项式 $P$ 的加权范数取为 $norm(P)_(w,K) = sup_(z in K) abs(w(z)) abs(P(z))$，实、复两种情形用同一公式。

#definition[加权切比雪夫常数][设 $n in bb(N)$。在所有首一的 $n$ 次多项式 $P$ 中取 $norm(P)_(w,K)$ 的下确界，所得的数称为 $K$ 上关于权 $w$ 的 $n$ 次加权切比雪夫常数，记作 $t_n(w,K)$。]

由紧性可知该下确界总能取到。若某个首一的 $n$ 次多项式在 $n+1$ 个点 $z_0, dots, z_n$ 上达到加权范数，且数值 $w(z_i) P(z_i)$ 的符号随 $i$ 交替，则它就是最优多项式并且唯一。这是 de la Vallée-Poussin 型下界的直接后果：任何 $n$ 次多项式若在这些点上取到符号交替的值 $sigma$，其加权范数便不小于 $sigma$；在共轭对称的集合与权上，最优多项式还可取为系数共轭对称的。

#theorem[交错判据][设 $K$ 为紧集，$w$ 为其上的权。若首一的 $n$ 次多项式 $P$ 在 $n+1$ 个点上达到 $norm(P)_(w,K)$ 且符号交替，则 $norm(P)_(w,K) = t_n(w,K)$，并且 $P$ 是唯一的极小化多项式。]

#proof[两个首一的 $n$ 次多项式之差次数至多 $n-1$；若二者都在交错点上达到同一范数，则该差在这些点上被迫变号 $n$ 次，与其次数矛盾。下界则由在交错点上逐点比较得到。]

单位圆上的问题带有额外的代数结构。Pólya–Szegő 组合
$ X^m product_(k=1)^n (X - a_k) + u product_(k=1)^n (1 - overline(a_k) X) $
把零点 $a_k$ 与其共轭倒数配对，是研究圆上加权极值问题的基本构件；Joukowsky 提升
$ J_n p (X) = sum_(k=0)^n c_k (X^2+1)^k (2X)^(n-k) $
则把次数不超过 $n$ 的实多项式 $p = sum c_k X^k$ 变成次数为 $2n$ 的多项式，从而把区间上的极值问题搬到圆上。实系数对称性、唯一性及其余变体由共轭对称化统一处理。

以下固定 Jacobi 权 $w^(alpha, beta)(t) = (1-t)^alpha (1+t)^beta$ 与边界因子 $phi(t) = sqrt(1-t^2)$。函数 $phi$ 在 $(-1,1)$ 上连续、严格为正且为偶函数，并满足 $phi(cos theta) = abs(sin theta)$。对 $p >= 1$，加权范数取为 $norm(f)_(L_w^p) = (integral_(-1)^1 abs(f(t) w(t))^p dif t)^(1/p)$，$p = 1$ 时即 $integral_(-1)^1 abs(f(t) w(t)) dif t$；它满足 Minkowski 不等式，并且对几乎处处相等的函数取相同的值。

#definition[加权 Sobolev 空间][设 $r >= 1$，$p >= 1$。称 $f in W_r^p(w)$，如果 $f in L_w^p$，$f$ 在 $(-1,1)$ 上 $r-1$ 次连续可微，$f^((r-1))$ 在 $(-1,1)$ 上局部绝对连续，且 $f^((r)) in L_(phi^r w)^p$。范数取为 $norm(f)_(W_r^p(w)) = norm(f)_(L_w^p) + norm(f^((r)))_(L_(phi^r w)^p)$。]

当 $alpha, beta > -1$ 时，多项式与 $[-1,1]$ 上的连续函数都属于这些空间。对 $f in L_w^p$ 记最佳逼近误差 $E_n(f)_(w,p)$ 为 $norm(f-P)_(L_w^p)$ 在次数不超过 $n$ 的多项式 $P$ 中所取的下确界；它对 $n$ 单调不增，对 $f$ 次可加、正齐次，而次数不超过 $n$ 的多项式自身的误差为零。

#theorem[最佳 $L^1$ 逼近的存在性][设权 $w$ 在 $(-1,1]$ 上几乎处处不为零且对常数函数可积。则对每个 $f in L_w^1$ 和每个 $n$，存在次数不超过 $n$ 的多项式 $P$ 使 $norm(f-P)_(L_w^1) = E_n(f)_(w,1)$。特别地，这对 $alpha, beta > -1$ 的 Jacobi 权成立。]

#proof[次数不超过 $n$ 的多项式构成有限维空间。取极小化序列；权几乎处处非零使加权 $L^1$ 范数在系数空间上与任一范数等价，故该序列有界，抽取收敛子列后由范数的连续性即得极限。]

Hardy 不等式是这些空间的基本工具：若 $h$ 在 $(-1,1)$ 上局部绝对连续、$h(0) = 0$ 且 $h' in L^p(phi w^(alpha,beta))$，其中 $1 <= p$，$-1 < p alpha$，$-1 < p beta$，则 $norm(h)_(L^p(w^(alpha,beta))) <= C norm(h')_(L^p(phi w^(alpha,beta)))$，常数只依赖于 $alpha, beta, p$。由此得到导数嵌入 $W_(r+1)^p(w^(alpha,beta)) arrow.r.hook W_r^p(phi w^(alpha,beta))$ 及其把参数平移为 $(alpha + 1/2, beta + 1/2)$ 的变体，并且每个中间导数 $f^((k))$ 属于 $L^p(phi^k w^(alpha,beta))$。把 $h$ 换成在 $[-1+delta, 1-delta]$ 上截断的函数，可得尾部估计 $norm(h - h compose c_delta)_(L^p(w^(alpha,beta))) <= C sqrt(delta) norm(h')_(L^p(phi w^(alpha,beta)))$。

在 $p = 1$ 的情形还有端点迹的结果：若 $2 alpha + 2 <= r$，则 $W_r^1(w^(alpha,beta))$ 中的函数在 $+1$ 处有有限左极限；若 $2 beta + 2 <= r$，则在 $-1$ 处有有限右极限。两者同时成立时，函数在 $(-1,1)$ 上与 $[-1,1]$ 上唯一的连续函数一致，且 $g(a)$ 在 $a$ 趋于端点时被 Sobolev 范数的常数倍控制。指标是临界的：$alpha = beta = 0$、$r = 2$ 时 $(1-t)^(3/2)$ 即为反例。

证明 Bernstein 型不等式的工具是三角坐标。代换 $t = cos theta$ 把 Jacobi 加权 $L^1$ 范数变为关于权 $abs(sin(theta/2))^(2 alpha + 1) abs(cos(theta/2))^(2 beta + 1)$ 的周期积分，并多出因子 $2^(alpha+beta)$。用 Fejér 核的 $s$ 次幂作归一化卷积可光滑化周期函数；该卷积保持常数，并在 $t = cos theta$ 坐标下由次数不超过 $s(m-1)$ 的代数多项式实现。当 $max(0, A) + 2 <= 2s$ 时有对 $abs(sin(theta/2))^A$ 的矩估计；对正则化权 $(abs(sin(u/2)) + 1/n)^A (abs(cos(u/2)) + 1/n)^B$ 作 Fejér 平均，可得次数 $s(n-1)$ 的三角多项式，它与正则化权逐点可比且对数导数有界。导数支集远离 $0$ 与 $pi$ 的函数，其 Fejér 卷积的加权 $L^p$ 范数与逼近误差均受相应控制。

#theorem[加权 $L^1$ Bernstein 不等式][设 $alpha, beta > -1$。存在只依赖于 $alpha, beta$ 的常数 $C$，使每个次数不超过 $n$ 的实多项式 $P$ 满足
$ integral_(-1)^1 abs(P'(t)) phi(t) w^(alpha,beta)(t) dif t <= C n integral_(-1)^1 abs(P(t)) w^(alpha,beta)(t) dif t $。
对 $r$ 阶导数有以 $phi^r w^(alpha,beta)$ 为权的相应形式，并由此得到多项式的 $W_r^1$ 范数的 $C(n^r + 1)$ 型估计。]

#proof[在三角坐标下问题化为带权三角多项式的 Bernstein 不等式。先对正则化权作 Fejér 平均，用其对数导数界与无权的三角 Bernstein 不等式（由 Riesz 插值公式得到）得到与次数无关的常数，再令正则化参数趋于无穷。]

#theorem[Favard 逼近定理][设 $1 <= p < infinity$，$-1 < p alpha$，$-1 < p beta$，$r >= 1$。存在只依赖于 $alpha, beta, p, r$ 的常数 $C$，使对每个 $n >= r$ 与 $f in W_r^p(w^(alpha,beta))$，最佳逼近误差 $E_n(f)_(w^(alpha,beta),p)$ 不超过 $C n^(-r)$ 乘以 $f^((r))$ 的 $L^p(phi^r w^(alpha,beta))$ 范数。$p = 1$ 时还可取次数不超过 $n$ 的多项式同时逼近 $f$ 与 $f'$，并得到以相应最佳逼近误差表示的导数误差估计。]

#proof[反复使用单步的 Favard 不等式，每一步把导数提高一阶并把权乘以 $phi$；单步情形由 Hardy 不等式与 Fejér 卷积的加权逼近误差给出，同时逼近由同一构造得到。]

例如 $alpha = beta = 0$、$p = 1$、$n = 1$ 时，$f(t) = t^2$ 满足 $E_1(f) = 1/2$ 且 $E_0(f') = 4/3$。

== 渐近记号、渐近展开与积分的渐近分析

设 $bb(K)$ 为赋范域，$E$ 为 $bb(K)$ 上的半赋范向量空间，$l$ 为集合 $alpha$ 上的滤子。沿用 $f = o_l(g)$ 与 $f = O_l(g)$ 的记号。Hardy–Littlewood 的振荡记号刻画频繁出现的下界：若存在 $c > 0$ 使 $c norm(g(x)) < f(x)$ 沿 $l$ 频繁成立，记作 $Omega_(plus)$；把 $f$ 换成 $-f$ 得到 $Omega_(minus)$，二者同时成立记作 $Omega_(plus.minus)$。正振荡排除 $f = o_l(g)$，双侧振荡则迫使符号沿 $l$ 频繁变号，例如 $sin x$ 沿 $x -> +infinity$ 相对常数 $1$ 作双侧振荡。Vinogradov 的两个下界关系分别定义为 $g = O_l(f)$ 与 $g = o_l(f)$。

#definition[渐近尺度与 Poincaré 展开][设 $phi_k : alpha -> bb(K)$。若对每个 $k$ 有 $phi_(k+1) = o_l(phi_k)$，则称 $(phi_k)$ 为沿 $l$ 的渐近尺度。称 $f : alpha -> E$ 沿 $(phi_k)$ 有 Poincaré 展开 $f approx sum_k phi_k c_k$，其中 $c_k in E$，若对每个 $N$ 都有
$ f(x) - sum_(k < N) phi_k(x) c_k = O_l(phi_N) . $
]

渐近尺度在滤子加细与沿趋于 $l$ 的映射拉回下保持不变，且由 $m < n$ 可得 $phi_n = o_l(phi_m)$。幂尺度 $x^k$（$x -> 0$）、$x^(-k)$ 与 $x^(-(alpha + k))$（$x -> +infinity$）以及分数幂 $t^(alpha + beta k)$（$beta > 0$）都是典型例子。

#theorem[Poincaré 展开的唯一性与代数运算][设 $(phi_k)$ 为渐近尺度，$l$ 非平凡，且每个 $phi_k$ 沿 $l$ 最终非零。则展开系数唯一；两个函数有相同的展开，当且仅当其差对每个 $n$ 都是 $o_l(phi_n)$。展开对有限和线性、沿幂尺度 $phi_k = psi^k$（$psi = o_l(1)$）的 Cauchy 乘法、整数次幂以及与形式幂级数的复合封闭。若 $u = sum_k c_k psi^k$ 满足 $c_0 = 0$ 且 $c_1 != 0$，则 $psi$ 本身可展为 $u$ 的幂级数，其首项为
$ psi = c_1^(-1) u - frac(c_2, c_1^3) u^2 + O(u^3) . $
]
#proof[系数唯一性由逐项提取得到：第 $N$ 个系数是 $phi_N^(-1) (f - sum_(k < N) phi_k c_k)$ 的极限。乘法、复合与反演都是把形式幂级数的相应运算搬到渐近尺度上，再由余项的阶逐项验证。]

特别地，$y mapsto (1 + y)^(-1)$ 与 $y mapsto log(1 + y)$ 在 $0$ 处分别有系数为 $(-1)^k$ 与 $(-1)^(k - 1) / k$ 的展开；$x mapsto (1 - x^(-1))^(-1)$ 沿 $x^(-k)$ 的展开就是几何级数。

#theorem[Watson 引理与 Laplace 方法][设 $E$ 为实 Banach 空间，$sigma_0 > 0$，函数 $t mapsto e^(-sigma_0 t) f(t)$ 在 $(0, infinity)$ 上可积，且 $f$ 在 $0^+$ 沿分数幂尺度 $t^(alpha + beta k)$（$beta > 0$）有展开 $f(t) approx sum_k a_k t^(alpha + beta k)$。则 Laplace 积分 $integral_0^infinity e^(-lambda t) f(t) dif t$ 在 $lambda -> +infinity$ 时有同阶的展开，其第 $k$ 项为 $a_k Gamma(alpha + beta k + 1) lambda^(-alpha - beta k - 1)$。若相位 $phi$ 在集合 $S$ 上满足 $phi >= phi_0 + eta$，$eta > 0$，则对任意 $gamma$ 有 $e^(lambda phi_0) integral_S e^(-lambda phi(x)) g(x) dif x = o(lambda^(-gamma))$。对在端点或内部取非退化极小的相位，相应积分的主项由极小点处的相位导数与振幅值给出。
]
#proof[把积分按 $t$ 的大小截断：小 $t$ 部分用 $f$ 的展开逐项积分，大 $t$ 部分由指数衰减控制；相位远离极小值的区域由尾局部化估计排除。]

缓变函数是另一条主线。Borel 可测函数 $L$ 在 $+infinity$ 处缓变，是指对每个 $lambda > 0$ 有 $L(lambda x) / L(x) -> 1$。它在每个二进块 $[2^k, 2^(k+1))$ 上与 $L(2^k)$ 之比一致趋于 $1$，由此得到块上的两侧估计以及几何级数与尾和的收敛性；指数函数则给出反例。

#theorem[Karamata 表示定理与积分定理][Borel 可测的 $L$ 在 $+infinity$ 处缓变，当且仅当存在 $x_0 > 0$、可测且最终有界的 $epsilon$、$epsilon(t) -> 0$ 以及 $c(x) -> c_0 > 0$，使
$ L(x) = c(x) exp(integral_(x_0)^x frac(epsilon(t), t) dif t) quad (x >= x_0) . $
此外，若 $alpha > -1$，则 $integral_(x_0)^x t^alpha L(t) dif t tilde.eq frac(x^(alpha + 1) L(x), alpha + 1)$；若 $alpha < -1$，则 $integral_x^infinity t^alpha L(t) dif t tilde.eq frac(x^(alpha + 1) L(x), -alpha - 1)$；若 $beta > -1$，则 $sum_(k = 1)^n k^beta L(k) tilde.eq frac(n^(beta + 1) L(n), beta + 1)$。
]
#proof[充分性由表示式直接积分得到；必要性取 $g(u) = log L(e^u)$ 并在对数坐标下作单位区间平均。积分定理把积分按 $t = x u$ 换元，再用缓变函数的一致收敛定理与 Potter 界控制两端。]

这些结论在 $0^+$ 处有对应版本，并由此推出渐近逆函数的正则变化、单调密度定理，以及 de Haan 类在 $0^+$ 处的 Laplace–Stieltjes 余项定理；Abel 方向与单边 Tauberian 方向分别给出 Laplace 变换亏损与幂级数部分和的渐近。广义 L'Hôpital 比值不等式则用 $f' / g'$ 的下极限与上极限夹住 $f / g$ 的相应极限。

#proposition[Euler–Maclaurin 求和][记 $tilde(B)_n(x) = B_n(lr(\{ x \}))$ 为周期 Bernoulli 函数。则 $tilde(B)_n$ 在 $n >= 2$ 时连续，在每个开单位区间上满足 $tilde(B)_(n+1)' = (n + 1) tilde(B)_n$，且 $integral_k^(k + 1) tilde(B)_n = 0$；此外 $abs(tilde(B)_1) <= 1 / 2$，$integral_k^(k + 1) abs(tilde(B)_1) = 1 / 4$。设 $a, b in bb(Z)$，$a <= b$，$f$ 在 $[a, b]$ 上连续、在 $(a, b)$ 上可微且 $f'$ 在 $[a, b]$ 上可积，则有一阶 Euler–Maclaurin 公式；若 $f$ 光滑到相应阶，则有带周期 Bernoulli 积分余项的任意阶公式。在一阶情形下，若 $abs(f') <= M_1$，则梯形和的误差不超过 $frac(b - a, 4) M_1$。
]
#proof[由连续积分形式的 Abel 分部求和逐阶迭代得到，余项由周期 Bernoulli 函数的逐点界控制；端点处导数可积地爆破的函数同样适用。]

#corollary[高斯型积分、格点求和与振荡积分][设 $A$ 为 $d$ 阶实对称正定矩阵，则
$ integral_(bb(R)^d) e^(-frac(1, 2) x^T A x) dif x = frac((2 pi)^(d / 2), sqrt(op("det") A)) . $
设 $S_n$ 为 $bb(Z)^d$ 中使 $k / n$ 落在以 $c$ 为中心、半径 $R_n$ 的 $ell^infinity$ 盒内的格点，若 $R_n -> 0$ 且 $sqrt(n) R_n -> infinity$，则 $n^(-d) sum_(k in S_n) e^(-frac(1, 2) (k / n)^T A (k / n))$ 收敛到上述高斯积分；被加项在盒内与高斯型函数一致时，格点和的渐近也由同一积分给出。设 $psi$ 为 $C^5$ 相位，$psi'(0) = 0$，在 $[u_-, u_+]$（$u_- < 0 < u_+$）上有 $0 < kappa_0 <= psi'' <= kappa$，$g$ 为 $C^3$ 振幅，则存在显式常数 $C$ 使 $integral_(u_-)^(u_+) e^(i Lambda psi(u)) g(u) dif u$ 与其主项之差不超过 $C Lambda^(-3 / 2)$。
]
#proof[高斯公式由正交对角化与一维高斯积分得到，格点情形是盒内的一致 Riemann 和收敛；稳相估计用 Morse 坐标把相位化为二次型，再分部积分并对余项商逐阶估计。]

最后给出几个具体求值。平衡积分 $I(k) = integral_0^infinity (1 + y^((k + 1) / k))^(-1) dif y$ 在 $k > 0$ 时有闭式 $I(k) = frac(k, k + 1) frac(pi, sin(pi k / (k + 1)))$，故 $I(1) = pi / 2$、$I'(1) = pi / 4$，且 $I(k) - pi / 2 - (pi / 4)(k - 1) = O((k - 1)^2)$；对数矩 $integral_0^infinity frac((log y)^2, 1 + y^2) dif y = pi^3 / 8$。取二进光滑截断 $chi$（在 $r <= 1$ 上为 $1$，在 $r >= 2$ 上为 $0$），若 $w(r) - A = O(r^delta)$，则
$ frac(integral_0^R (1 - chi(r / epsilon))^p w(r) r^(-1) dif r, abs(log epsilon)) -> A quad (epsilon -> 0^+) . $
指数型与双曲型奇异势则给出 $r^(-k)$（$1 <= k <= 6$）的整体一致逼近，其误差为 $O(lambda^k)$。

== 渐近分析的基本工具

在渐近估计中最常用的比较是相对误差。设 $alpha$ 为集合，$l$ 为其上的滤子，$f, g : alpha -> bb(R)$，$epsilon >= 0$。称 $f$ 沿 $l$ 与 $g$ 相对 $epsilon$-渐近接近，若 $g$ 最终非零且 $ op("limsup")_l abs(f(x)/g(x) - 1) <= epsilon $；取 $epsilon = 0$ 即得通常的渐近等价。该关系在分部求和下保持：若 $f$ 与 $g$ 相对 $epsilon$-渐近接近，则它们的加权和仍相对 $epsilon$-渐近接近，这给出 Cesàro–Stolz 型判别法的定量版本。作为直接应用，$alpha >= 0$ 时 $sum_(k=0)^(n-1) k^alpha tilde.eq n^(alpha+1)/(alpha+1)$，调和和 $sum_(k=1)^(n-1) 1/k tilde.eq log n$；若 $x(k)$ 最终夹在 $(1 - epsilon) a_"lo"(k)$ 与 $(1 + epsilon) a_"hi"(k)$ 之间，而 $a_"lo", a_"hi" tilde.eq r/k$，则 $sum_(k<n) x(k) tilde.eq r log n$，对数尺度的子列转移与连续时间更新过程的内插有相应的变体。

#definition[缓变与正则变化][
  设 $L, f : bb(R) -> bb(R)$。称 $L$ 在 $+infinity$ 处缓变，若 $L$ 最终为正且对每个 $c > 0$ 有 $L(c x)/L(x) -> 1$。称 $f$ 在 $+infinity$ 处以指数 $rho$ 正则变化，若 $f$ 最终为正且对每个 $c > 0$ 有 $f(c x)/f(x) -> c^rho$。在 $0^+$ 处把 $x -> +infinity$ 换成 $u -> 0^+$ 即得相应概念。
]

$f$ 以指数 $rho$ 正则变化当且仅当 $x^(-rho) f(x)$ 缓变，且指数由 $f$ 唯一确定。二阶情形设辅助函数 $A$ 最终非零且 $abs(A)$ 以指数 $tau != 0$ 正则变化；称 $f$ 具有一阶指数 $gamma$、二阶指数 $tau$、辅助函数 $A$ 的二阶正则变化，若 $f$ 最终为正，且对每个 $x > 0$，比值 $(f(x t)/f(t) - x^gamma)/A(t)$ 在 $t -> +infinity$ 时有有限极限。

#theorem[Karamata 一致收敛定理与 Potter 界][
  设 $L$ 为 Borel 可测的缓变函数，$0 < a <= b$，则当 $x -> +infinity$ 时 $L(c x)/L(x) -> 1$ 关于 $c in [a, b]$ 一致成立。对 Borel 可测、以指数 $rho$ 正则变化的 $f$ 及任意 $delta > 0$，存在 $A > 0$ 与 $T > 0$，使当 $x, y >= T$ 时
  $ f(y)/f(x) <= A (y/x)^rho max((y/x)^delta, (y/x)^(-delta)) $。
  特别地，$x^epsilon L(x) -> +infinity$ 对每个 $epsilon > 0$ 成立。
]

#proof[在紧区间上取有限覆盖并利用可测性排除病态情形即得一致收敛；Potter 界由单位步长与分数步长的次可加增长界拼出。指数函数不满足任何指数的 Potter 界。]

若二阶指数 $tau < 0$ 且 $A$ Borel 可测，则 $f$ 本身以指数 $gamma$ 正则变化，$A(t) -> 0$，$A(x t)/A(t) -> x^tau$，并存在 $c > 0$ 使 $(f(t)/(c t^gamma) - 1)/A(t) -> 1/tau$；反之，幂律余项展开与正则辅助函数也推出二阶正则变化。序列情形通过逐段常值延拓与连续情形互相转化：$u_n$ 以指数 $rho$ 正则变化当且仅当 $x |-> u_(floor(x))$ 是同指数的正则变化函数。Bojanic–Seneta 定理给出 $u_(n+1)/u_n -> 1$，并且 $u$ 正则变化当且仅当它渐近等价于满足 $n(1 - v_(n-1)/v_n) -> rho$ 的正序列 $v$。当 $rho > -1$ 时有离散 Karamata 定理 $sum_(k=1)^n u_k tilde.eq n u_n/(rho+1)$，部分和序列以指数 $rho+1$ 正则变化。有限滞后次指数权是指在 $[0, infinity)$ 上连续、严格为正且对每个 $theta > 0$ 满足 $gamma(t - theta)/gamma(t) -> 1$ 的函数；其对数提升 $t |-> gamma(log t)$ 缓变，滞后比在紧区间上一致收敛，且对 $alpha > 0$ 有 $integral_0^t e^(-alpha(t-s)) gamma(s) dif s tilde.eq gamma(t)/alpha$。此类权对倒数、和、逐点最大、滑动平均与尾积分封闭。

#theorem[幂和与双曲十字][
  对 $alpha > -1$ 存在 $C > 0$，使 $sum_(k=a)^b k^alpha <= C b^(alpha+1)$ 对一切 $1 <= a <= b$ 成立；对 $alpha = -1$ 有 $sum_(k=a)^b k^(-1) <= 1 + log(b/a)$；对 $alpha < -1$ 有 $sum_(k >= A) k^alpha <= C A^(alpha+1)$（$A >= 1$）。半整数平移的和式满足同样的界。二维双曲十字格点集
  $ cal(H)(r_1, r_2, n, gamma) = lr(\{ (p_1, p_2) in bb(N)^2 | r_1 <= p_1 <= n, r_2 <= p_2 <= n, p_1 p_2^gamma <= n \}) $
  在 $gamma > 1$ 时满足 $abs(cal(H)(r_1, r_2, n, gamma)) <= C n$，在 $gamma = 1$ 时满足 $abs(cal(H)(r_1, r_2, n, 1)) <= C n log n$；其平移加权双重和依外层指数的临界情形分别由 $C n^2$、$C n^2 log n$ 与 $C n^(2+c)$ 控制。有限和与无条件无穷和的离散 Hölder 不等式（含 $s = 1$ 的端点）均成立。
]

#proof[对 $k^alpha$ 作积分比较并在端点处截断；双曲十字按 $p_2$ 分层，层内用一维幂和界，临界指数处单独处理对数因子。]

#theorem[Euler–Maclaurin 展开][
  设 $phi in C^1([0, 1])$，$beta in [0, 1]$，则
  $ sum_(k=0)^(n-1) phi((k + beta)/n) = n integral_0^1 phi(x) dif x + B_1(beta)(phi(1) - phi(0)) + o(1) $；
  对仿射函数等式精确成立，$phi(x) = x^2$ 时余项恰为 $B_2(beta)/n$。对 $zeta$ 函数，任意 $r >= 1$、$s != 1$ 且 $op("Re")(s) > 1 - 2r$，有
  $ zeta(s) = sum_(n=1)^(N-1) n^(-s) + N^(1-s)/(s - 1) + frac(1, 2) N^(-s) + sum_(k=1)^r frac(B_(2k), (2k)!) (s)_(2k-1) N^(-s-2k+1) + R_r(s, N) $，
  其中 $(s)_(2k-1)$ 为上升阶乘，余项有显式界。扇形情形：若 $f$ 在 $lr(\{0\}) union Sigma_theta$ 的开邻域上全纯，且直至 $N + 1$ 阶导数满足二次衰减，则对任意实平移 $a$，$sum_(m=0)^infinity f(z(m + a))$ 在 $z -> 0$、$z in Sigma_(pi/2 - delta)$ 时有任意阶 Euler–Maclaurin 渐近展开。
]

#proof[在每个小区间上对周期 Bernoulli 函数分部求和，余项由 Bernoulli 数的界与导数的衰减控制；扇形情形先用射线旋转的 Cauchy 恒等式把积分移到正实轴。]

作为例子，$sum_(m=0)^infinity e^(-(m+1) z) = z^(-1) - 1/2 + z/12 + O(z^2)$。仅假定 $phi$ 连续时结论不成立：对每个平移都存在连续函数使其移位 Riemann 和的余项不收敛。

#theorem[扇形上的 Watson 引理与渐近展开的求导][
  设 $theta in (0, pi/2)$，$f in L^1((0, infinity), bb(C))$，且当 $x -> 0^+$ 时 $f(x) - sum_(j<n) xi(j) x^j/j! = O(x^n)$，则
  $ integral_0^infinity e^(-z x) f(x) dif x = sum_(j<n) xi(j) z^(-j-1) + O(z^(-n-1)) $
  在闭扇形 $overline(Sigma)_theta$ 上关于 $z -> infinity$ 一致成立。此外，若全纯函数在开扇形 $Sigma(theta_0, delta; R_0)$ 上有 $N$ 阶 Poincaré 展开，则其导数在每个正常闭子扇形上具有逐项求导后的展开。
]

#proof[对单项式用 $integral_0^infinity x^j e^(-z x) dif x = j!/z^(j+1)$，再把余项按 $x <= 1$ 与 $x > 1$ 拆分；闭扇形上的实部下界 $norm(z) cos theta <= op("Re")(z)$ 给出指数衰减。求导情形使用与半径成比例的 Cauchy 估计。]

扇形角不能放宽到 $pi/2$：示性函数 $bold(1)_((0, 1])$ 满足上述条件，但其 Laplace 余项在虚轴上不满足相应的界。子扇形的收缩也不可省：$z^(-1) e^(-z^2)$ 在 $Sigma_(pi/4)$ 上的导数没有一阶 Poincaré 展开。

#theorem[二维最速下降与一维驻相][
  设 $mat(delim: "(", a, b; b, c)$ 的实部正定，则
  $ integral_(bb(R)^2) e^(-(a u^2 + 2 b u v + c v^2)/2) dif u dif v = frac(2 pi, sqrt(a c - b^2)) $，
  平方根取实部为正的分支。在非退化复极大点处，相位值 $phi_0$ 与负 Hessian 矩阵给出的主项为 $frac(2 pi, lambda) (a c - b^2)^(-1/2) e^(lambda phi_0)$，整体积分与之的相对误差为 $O(lambda^(-1))$。一维情形，若 $phi'$ 在 $[a, b]$ 上不为零，则对 $integral_a^b g(x) e^(i Lambda phi(x)) dif x$ 作两次分部求和后余项为 $O(Lambda^(-2))$；若 $0$ 是非退化临界点，用 Morse 坐标把相位化为 $kappa w^2/2$ 后归结为 Fresnel 积分。
]

#proof[用 Schur 补把二次型化为平方和，并沿一维 Cauchy 轮廓平移完成积分；奇对称项在中心球上积分为零，于是二阶 Taylor 余项给出 $O(lambda^(-1))$。一维情形用积分型 Taylor 余项定义 Morse 坐标，再与 Fresnel 积分及其边界分部求和项比较。]

== Gevrey 渐近、Borel 求和与 de Bruijn 共轭

设 $E$ 为实赋范空间。形式系数列 $(c_k)_(k in bb(N))$ 称为 Gevrey 阶 $s$ 的，若存在 $C, A > 0$ 使 $norm(c_k) <= C A^k (k!)^s$。函数 $f : bb(R) -> E$ 在 $U subset.eq bb(R)$ 上具有系数 $(c_k)$ 的阶 $s$ Gevrey 渐近展开，指存在 $C, A > 0$，使对一切 $N in bb(N)$ 与 $x in U$ 都有
$ norm(f(x) - sum_(k < N) x^k c_k) <= C A^N (N!)^s abs(x)^N . $
阶 $0$ 正是带显式收敛半径的解析情形：此时级数在 $abs(x) < A^(-1)$ 上收敛到 $f(x)$。非零阶则允许展开发散；对每个 $a > 0$，函数 $e^(-a/x)$ 在 $(0, infinity)$ 上具有系数全为零的阶 $1$ 展开，却没有系数全为零的阶 $0$ 展开。阶 $s >= 0$ 时，Gevrey 系数列与 Gevrey 展开对 Cauchy 乘积封闭。

任意形式系数列都能光滑地实现。

#theorem[Borel–Ritt 光滑实现][设 $E$ 为实赋范空间。对任意形式系数列 $(c_k)$，存在 $(0, infinity)$ 上的 $C^infinity$ 函数 $f$，它在 $0^+$ 处具有以 $(c_k)$ 为系数的各阶 Poincaré 渐近展开。]

#proof[取在 $[1, infinity)$ 上为零、在 $(-infinity, 1/2]$ 上等于 $1$ 的截断函数 $theta$，令
$ f(x) = sum_k theta(mu_k x) x^k c_k , quad mu_k = 2^k (sum_(j <= k) norm(c_j) + 1) . $
在每个 $(delta, infinity)$ 上该级数局部有限，故 $f$ 光滑；对固定的 $N$，当 $x$ 充分小时所有 $k <= N$ 的截断因子都等于 $1$，而 $k > N$ 的余项被 $x^N$ 的任意高次幂控制。]

设 $norm(c_k) <= C A^k k!$（$A > 0$）。形式 Borel 变换 $cal(B)c(xi) = sum_k xi^k c_k / k!$ 在 $abs(xi) < A^(-1)$ 上绝对收敛，并满足 $norm(cal(B)c(xi)) <= C / (1 - A abs(xi))$；若 $B$ 在 $(0, infinity)$ 上强可测且 $norm(B(xi)) <= M e^(sigma xi)$，则 $e^(-xi/x) B(xi)$ 可积。

#theorem[Borel–Laplace 求和与扇形拼接][在上述假设下，若 $B$ 在 $(0, R)$ 上等于 $cal(B)c$（$0 < R <= A^(-1)$），则
$ (cal(L)B)(x) = x^(-1) integral_0^infinity e^(-xi / x) B(xi) dif xi $
在 $x -> 0^+$ 时具有以 $(c_k)$ 为系数的各阶 Poincaré 展开。复情形中，沿方向 $theta$ 的和
$ (cal(L)_theta B)(z) = frac(e^(i theta), z) integral_0^infinity e^(-t e^(i theta) / z) B(t e^(i theta)) dif t $
在 $lr(\{ z in bb(C) | sigma < "Re"(z^(-1)) \})$ 上全纯；若 $B$ 在某个闭扇形的邻域上全纯且沿扇形指数增长，则相邻方向的和在重叠区域上相等，从而拼接成该扇形上的一个全纯函数。]

#proof[逐项积分并利用 $integral_0^infinity e^(-xi / x) xi^k dif xi = k! x^(k+1)$，余项由 $B$ 的指数界估计。复情形对积分号下求导并用控制收敛定理；拼接由全纯函数在连通重叠区域上的恒等定理给出。]

由此得到经典的 Borel 可和性：每个收敛级数都 Borel 可和且和与通常和一致，对固定的 Borel 变换和唯一；绝对收敛级数绝对 Borel 可和。方向 $1$-可和性要求形式 Borel 变换有正收敛半径，且在除有限个单位方向外都能沿射线解析延拓并保持指数增长；$1$-可和必为 Gevrey-$1$。Euler 级数 $c_k = (-1)^k k!$ 的 Borel 变换为 $(1 + xi)^(-1)$，故它沿一切非负实轴方向可和，在负实轴方向因极点而不可和；$c_k = (k!)^2$ 在任何方向都不可和。零收敛半径的级数不可能是某个在穿孔圆盘上有界全纯函数的各阶 Poincaré 展开，这就是 Stokes 现象的最简单形式。

记 Borel 圆盘 $D_(theta, R) = lr(\{ z in bb(C) | z != 0 and R^(-1) < "Re"(e^(i theta) / z) \})$，射线管 $T_(theta, epsilon) = lr(\{ xi in bb(C) | exists t >= 0, norm(xi - t e^(i theta)) < epsilon \})$。

#theorem[Nevanlinna–Sokal 定理][设 $E$ 为复 Banach 空间，$R > 0$。若 $f$ 在 $D_(theta, R)$ 上全纯并具有一致阶 $1$ Gevrey 展开 $(c_n)$，则存在 $epsilon > 0$ 与 $T_(theta, epsilon)$ 上的全纯函数 $phi$，它在原点附近展开为 $sum_n c_(n+1) xi^n / n!$，满足 $norm(phi(xi)) <= K e^((2/R) norm(xi))$，并且对 $z in D_(theta, R/2)$ 有 $f(z) = c_0 + cal(L)_theta phi (z)$。反之，若 $phi$ 在某个射线管上全纯且指数型小于 $R^(-1)$，则 $cal(L)_theta phi$ 在 $D_(theta, R)$ 上全纯并具有一致阶 $1$ Gevrey 展开。展开系数为零的一致阶 $1$ Gevrey 全纯函数恒为零。]

#proof[正向在垂直直线 $"Re" u = sigma > R^(-1)$ 上用 Cauchy 型积分定义 Borel 变换的各阶导数 $B_n$：Cauchy 定理给出 $B_n(0) = c_(n+1)$，Gevrey 界给出 $B_n$ 的范数估计与 $B_n' = e^(i theta) B_(n+1)$，从而所得级数在射线管上全纯并具有所需的指数增长，Laplace 反演由逐项积分得到。反向同样是逐项积分与余项估计。唯一性：展开为零时 Borel 变换在原点附近恒为零，沿射线解析延拓后仍恒为零，再由 Laplace 反演得 $f = 0$。]

假设不能减弱：$e^(-1/z)$ 在 $D_(0, R)$ 上并不具有零的一致阶 $1$ 展开。Stokes 现象的局部几何由奇点量刻画：复函数 $chi$ 的 Dingle Stokes 线是 $chi(z)$ 取非负实数的轨迹，两个奇点量 $chi_1, chi_2$ 的高阶 Stokes 线由 $chi_1(z) != 0$ 且 $chi_2(z) = (1 + t) chi_1(z)$（$t >= 0$）刻画。

#lemma[Berry 的 Stokes 光滑化][对 $a > 0$ 与 $b in bb(R)$，
$ integral_(-infinity)^infinity e^(-a x^2) frac(sin(b x), x) dif x = pi op("erf")(frac(b, 2 sqrt(a))) . $
特别地，对 $c, delta > 0$，当 $s -> +infinity$ 时
$ integral_(-infinity)^infinity e^(-c s x^2 / 2) frac(sin(c delta s x), x) dif x -> pi , $
而在 $delta = 0$ 时该积分恒为零。]

#proof[把 $sin(b x) / x$ 写成 $integral_0^b cos(t x) dif t$，用 Fubini 定理交换积分次序，再代入高斯 Fourier 积分 $integral_(-infinity)^infinity e^(-a x^2) cos(t x) dif x = sqrt(pi / a) e^(-t^2 / (4 a))$；极限由误差函数在无穷远处趋于 $1$ 得到。]

在阶乘发散的一侧，尺度由移位阶乘函数给出。

#proposition[阶乘发散级数的形式演算][设 $alpha > 0$，$beta in bb(R)$。移位阶乘尺度 $Gamma^alpha_beta (z) = alpha^(z + beta) Gamma(z + beta)$ 满足 $Gamma^alpha_beta (z + 1) = alpha (z + beta) Gamma^alpha_beta (z)$，且 $phi_k (n) = Gamma^alpha_beta (n - k)$ 在 $n -> infinity$ 时构成渐近尺度。以它为尺度的渐近展开系数唯一，由此定义渐近导数 $cal(A)^alpha_beta$。具有这种展开的级数对加法、Cauchy 乘积、解析后复合与乘法求逆封闭，$cal(A)^alpha_beta$ 满足 Leibniz 法则、链式法则与倒数法则，并与形式求导相容：
$ cal(A)^alpha_(beta + 2)(f') = alpha^(-1) cal(A)^alpha_beta f - beta X cal(A)^alpha_beta f + X^2 (cal(A)^alpha_beta f)' . $
将 $beta$ 下移整数 $k$ 等价于要求 $cal(A)^alpha_beta f$ 的前 $k$ 个系数为零。]

几何有界的级数具有零展开，多项式与形式指数级数亦然；级数 $sum_(n >= 1) (n - 1)! x^n$ 属于此类，而 $sum_n (n!)^2 x^n$ 不属于任何此类空间。

最后考虑缓变函数的共轭。设 $L, M$ 在 $+infinity$ 处缓变。

#theorem[de Bruijn 共轭的唯一性与稳定性][若 $L(x) M(x L(x)) -> 1$ 且 $M(x) L(x M(x)) -> 1$（$x -> +infinity$），则称 $M$ 为 $L$ 的 de Bruijn 共轭。该关系对称，$x M(x)$ 是 $x L(x)$ 的渐近逆。若 $L_1 tilde.eq L_2$，则它们各自的 Borel 可测共轭渐近等价；共轭在两侧分别按渐近等价稳定，并对缩放 $(c L, c^(-1) M)$（$c > 0$）不变。Borel 可测的共轭满足 $x^epsilon M(x) -> +infinity$（$epsilon > 0$），而两个共轭极限中只需验证其中一个。]

#proof[把共轭关系与缓变性反复代入，并利用缓变函数的多项式增长界比较两边的比值；缩放稳定性与单侧判据直接由定义得到。]

常值对 $(c, c^(-1))$ 与 $(op("log") x, 1 / op("log") x)$ 都是共轭对，而指数函数没有 de Bruijn 共轭。

== 渐近分析：拉普拉斯方法、正则变化与陶伯型定理

设 $0 < A <= 1 <= B$，$c > 1$。记 $S(A,B,c)$ 为所有在 $[0,infinity)$ 上非负、并对一切 $x >= 0$ 与 $x/c <= y <= x$ 满足 $A f(x) <= f(y) <= B f(x)$ 的函数 $f : bb(R) -> bb(R)$ 所成的类。

#definition[O-正则变化][若 $f$ 在 $[x_0,infinity)$ 上非负，且存在上述 $A,B,c$ 使不等式对一切 $x > x_0$ 与 $x/c <= t <= x$ 成立，则称 $f$ 在 $[x_0,infinity)$ 上 O-正则变化；若 $f$ 最终为正且在某个 $[x_0,infinity)$ 上 O-正则变化，则称 $f$ 在 $+infinity$ 处 O-正则变化。]

窗口类对窗口比单调：$1 < c <= d$ 时 $S(A,B,d) subset S(A,B,c)$；反之，任何 $f in S(A,B,c)$ 对预先给定的 $d > 1$ 都属于某个 $S(A',B',d)$。平方及其迭代给出 $S(A,B,c) subset S(A^(2^n),B^(2^n),c^(2^n))$。O-正则变化函数在 $(x_0,infinity)$ 上要么恒正、要么恒为零；可测时，它在任意紧区间上与 $t^q$ 的乘积可积。幂函数 $x |-> x^rho$ 与 $x |-> log x$ 都是 O-正则变化的，而 $x |-> e^x$ 不是。

#theorem[O-正则变化的等价刻画][设 $f$ 最终为正。则以下条件等价：(i) $f$ 在 $+infinity$ 处 O-正则变化；(ii) 存在 $alpha < beta$ 与 $A,B,X > 0$，使 $X <= x <= y$ 时 $B (y/x)^alpha <= f(y)/f(x) <= A (y/x)^beta$；(iii) 对任意 $c_0,c_1 >= 1$ 且其中至少一个大于 $1$，存在 $0 < C_0 <= C_1$ 与 $X > 0$，使 $x > X$ 且 $x/c_0 <= y <= c_1 x$ 时 $C_0 <= f(y)/f(x) <= C_1$；(iv) 上缩放指标 $f^*(lambda) = "limsup"_(x -> infinity) f(lambda x)/f(x)$ 在某个正测度集上有限。若 $f$ 还是 Borel 可测的，则它们还等价于：对一切 $lambda >= 1$，下缩放指标为正而上缩放指标有限。]

#proof[由 Steinhaus 型的尾部有限性定理，$f^*$ 在正测度集上有限即可推出它在某条尾射线上有限；再利用比值不等式的传递性得到多项式界与全体比值的一致界，最后由窗口伸缩回到 O-正则变化。]

阿贝尔方向的情形如下：设 $L$ 为 Borel 可测的慢变化函数，$rho > -1$，$f$ 在 $[0,infinity)$ 上局部可积，且 $f(t) tilde.equiv C t^rho L(t)$。则对每个 $s > 0$ 积分 $integral_0^infinity e^(-s t) f(t) dif t$ 收敛，且当 $s -> 0^+$ 时它渐近等价于 $C Gamma(rho+1) s^(-rho-1) L(s^(-1))$。

#theorem[Hardy–Littlewood–Karamata 定理][设 $f$ 在 $[0,infinity)$ 上局部可积且非负，$t |-> e^(-s t) f(t)$ 对每个 $s > 0$ 可积；设 $L$ 为 Borel 可测的慢变化函数，$rho >= 0$，$C > 0$。则 $integral_0^infinity e^(-s t) f(t) dif t tilde.equiv C Gamma(rho+1) s^(-rho-1) L(s^(-1))$（$s -> 0^+$）当且仅当 $integral_0^t f(u) dif u tilde.equiv C/(rho+1) t^(rho+1) L(t)$（$t -> infinity$）。]

#proof[逆向用阶梯核 $bold(1)_([e^(-1),1])$ 的单侧多项式逼近，其系数和可任意逼近 $sum_j c_j (j+1)^(-rho)$；逼近多项式把积分渐近化为有限和的渐近，再取极限。]

对非负序列 $(a_n)$ 有离散版本：若幂级数在 $(0,1)$ 上收敛且在 $r -> 1^-$ 时与 $C Gamma(rho+1) (1-r)^(-rho-1) L((1-r)^(-1))$ 渐近等价，则 $sum_(n <= N) a_n tilde.equiv C/(rho+1) N^(rho+1) L(N)$。若 $w$ 在 $(0,infinity)$ 上单调或反单调、局部可积且 $beta > 0$，则由 $integral_0^t w tilde.equiv C t^beta L(t)$ 可推出 $w(t) tilde.equiv C beta t^(beta-1) L(t)$，在 $0^+$ 处有以 $L(t^(-1))$ 代替 $L(t)$ 的对偶形式；单调性假设下，拉普拉斯变换的渐近与积分的渐近互为充要条件，$s -> 0^+$ 与 $s -> +infinity$ 两种情形皆然。单调性不可省：存在非负连续函数 $w$，其拉普拉斯变换与 $s^(-1)$ 渐近等价，但 $w(t)$ 不渐近等价于 $1$。

Ingham 定理需要复平面上的信息。记 $Sigma_Delta = lr(\{ z in bb(C) | 0 < "Re" z and abs("Im" z) <= Delta "Re" z \})$。Fejér 核 $K(u) = (sin(u/2)/(u/2))^2$（$K(0)=1$）为偶函数，满足 $0 <= K(u) <= 1$ 与 $K(u) <= 4/u^2$，从而可积，且 $integral_(-infinity)^infinity K(u) dif u = 2 pi$；它有表示 $K(u) = integral_(-1)^1 (1 - abs(v)) e^(i v u) dif v$，并在有界区间上按步长趋于零的黎曼和收敛。

#theorem[Ingham 陶伯型定理][设 $R : bb(N) -> bb(R)$ 非负且单调，$sum_(n=0)^infinity R(n) e^(-n y) < infinity$ 对一切 $y > 0$ 成立。设 $rho,xi > 0$，$tau in bb(R)$，并且对每个 $Delta > 0$，当 $z -> 0$ 时在 $Sigma_Delta$ 中一致地有 $sum_(n=0)^infinity R(n) e^(-n z) tilde.equiv rho z^tau e^(xi/z)$。则 $R(N) tilde.equiv rho xi^((2tau+1)/4)/(2 sqrt(pi)) N^(-(2tau+3)/4) e^(2 sqrt(xi N))$。]

#proof[取 $y_N$ 使指数在 $N$ 附近达到峰值，对 Fejér 平滑后的级数用控制收敛；扇形上的一致渐近保证余项可忽略，而平滑核的黎曼和趋于高斯积分。]

仅在实轴上的渐近不够。序列 $R(n) = e^(2 floor(sqrt(n))) + 1 - 2^(-n)$ 非负且严格递增，其幂级数在 $abs(r) < 1$ 时收敛、在 $abs(r) >= 1$ 时发散，并且 $sum_(n=0)^infinity R(n) e^(-n y) tilde.equiv (1 - e^(-2)) sqrt(pi) y^(-3/2) e^(1/y)$（$y -> 0^+$），但它不具有定理中的渐近等价。

#theorem[Wright 圆法][设 $F(q) = sum_(n=0)^infinity c_n q^n$ 在 $abs(q) < 1$ 内收敛，且在 $z = 0$ 附近的 Stolz 扇形内有 $F(e^(-z)) = z^(-1) e^(A/z) L(z)$，其中 $A > 0$，$L$ 在该扇形内具有渐近展开 $L(z) tilde.equiv sum_j a_j z^j$。则 $c_n$ 具有按 $n^(-r/2)$ 展开的渐近级数，其主项为 $c_n = a_0/(2 sqrt(pi) A^(1/4)) n^(-1/4) e^(2 sqrt(A n)) + O(n^(-3/4) e^(2 sqrt(A n)))$。]

#proof[在主弧上，积分 $integral_(-Delta)^Delta (1 + i u)^(j-1) exp(M((1 + i u) + (1 + i u)^(-1))) dif u$ 按 $M^(-r/2)$ 展开，其系数为 $w_(j,r)(A) = (-1/(4 sqrt(A)))^r (sqrt(A))^(j - 1/2) Gamma(j + 1/2 + r)/(2 sqrt(pi) r! Gamma(j + 1/2 - r))$；$n^(-r/2)$ 的组合系数为 $sum_(j=0)^r a_j w_(j,r-j)(A)$。]

最后考虑多元拉普拉斯方法。

#theorem[非退化内部极小点处的拉普拉斯方法][设 $A subset bb(R)^d$ 可测，$t_0$ 为其内点；设 $f$ 在 $t_0$ 处二阶连续可微，在 $A$ 上于 $t_0$ 取严格极小，Hessian 算子 $H$ 正定，$g$ 在 $t_0$ 处连续，并满足相应的尾部可积条件。则当 $M -> infinity$ 时，$integral_A e^(-M f(t)) g(t) dif t tilde.equiv (2 pi/M)^(d/2) e^(-M f(t_0)) g(t_0)/sqrt(op("det") H)$。若 $A$ 紧，则只需 $f$ 在 $A$ 上连续、于内点 $t_0$ 达到严格全局极小并在 $t_0$ 处二阶连续可微且 $H$ 正定，以及 $g$ 在 $A$ 上连续。]

#proof[二阶 Peano 展开给出 $f(t_0 + h) = f(t_0) + 1/2 lr(chevron.l H h, h chevron.r) + o(norm(h)^2)$；正定对称算子可正交谱对角化且 $op("det") H > 0$，于是局部贡献化为高斯积分，紧情形下其余部分由严格极小性压成指数小量。]

两个反例说明条件不可省。取 $f(t) = 1 - e^(-t^2)$，$g = 1$，则 $f$ 在 $bb(R)$ 上于 $0$ 取严格非退化全局极小，但 $f <= 1$ 使被积函数在无穷远处不衰减。又若在单位闭球上取 $f(t) = norm(t)^2$，而 $g$ 在 $0$ 处取值 $2$、在其余点取值 $1$，则关于 $A$ 与 $f$ 的全部正则性条件成立而渐近常数改变。作为基准，$bb(R)^2$ 中单位闭球上有 $integral e^(-M norm(t)^2) dif t tilde.equiv pi/M$。

== 球覆盖性质与收缩型 Markushevich 基

设 $X$ 为半赋范交换群，记 $B(x, r)$ 为中心 $x$、半径 $r$ 的开球，$S_X = lr(\{ x in X | norm(x) = 1 \})$ 为单位球面。球覆盖性质刻画的是：能否用可数多个避开原点的球盖住 $S_X$。

#definition[球覆盖性质][
若存在可数个开球 $B(x_n, r_n)$，使 $0 in.not B(x_n, r_n)$ 且 $S_X subset union.big_n B(x_n, r_n)$，则称 $X$ 具有球覆盖性质。若还可要求半径一致有界，即存在 $R > 0$ 使 $r_n <= R$，则称 $X$ 具有强球覆盖性质；若再存在 $delta > 0$，使每个球都与 $B(0, delta)$ 不相交，则称 $X$ 具有一致球覆盖性质。
]

一致球覆盖性质推出强球覆盖性质，后者又推出球覆盖性质；这三者在线性等距同构下保持，平凡群也自然具有一致球覆盖性质。在实或复数域上的半赋范空间中，开球 $B(x, r)$（$r > 0$）与 $B(0, delta)$ 不相交当且仅当 $delta <= norm(x) - r$，所以“不含原点”正是条件 $r <= norm(x)$。

#theorem[序列刻画][
设 $X$ 为实或复数域上的非平凡赋范空间。则 $X$ 具有球覆盖性质，当且仅当存在点列 $(x_n)$ 与正数列 $(r_n)$，使 $0 < r_n <= norm(x_n)$ 且 $S_X subset union.big_n B(x_n, r_n)$。强球覆盖性质相当于在上述条件中加上 $r_n <= R$；一致球覆盖性质相当于改用闭球 $overline(B(x_n, r_n))$，并要求 $0 <= r_n <= R$ 且每个闭球与某个固定的 $B(0, delta)$ 不相交。
]

#proof[
必要性只需把可数族排成序列并利用 $r_n <= norm(x_n)$ 与“不含原点”等价；充分性由定义直接给出，三种情形之间的差别只在半径的上界以及闭球是否避开原点的邻域。
]

可分性给出充分条件，而可数族支撑集的计数给出必要条件。

#theorem[可数中心判据与序列障碍][
设 $A subset X$ 可数且范数有界，即存在 $R > 0$ 使 $norm(a) <= R$（$a in A$）。若存在 $eta > 0$，使每个单位向量 $u$ 都满足 $norm(u - a) < norm(a) - eta$（对某个 $a in A$），则 $X$ 具有一致球覆盖性质。反之，若 $S_X$ 非空，且对任意点列 $(c_n)$ 都存在单位向量 $u in S_X$ 使 $norm(c_n) <= norm(c_n - u)$ 对一切 $n$ 成立，则 $X$ 不具有球覆盖性质。
]

前一断言以 $a$ 为中心、$norm(a) - eta$ 为半径的球盖住 $S_X$，这些球半径不超过 $R$ 且都与 $B(0, eta)$ 不相交；取可数稠密集并适当放大即可应用它，故每个可分的半赋范空间都具有一致球覆盖性质，特别地 $bb(R)$ 与 $bb(C)$ 都是如此。后一断言中，若 $B(c_n, r_n)$ 不含原点，则 $r_n <= norm(c_n)$，于是所取的 $u$ 不属于任何覆盖球。例如 $ell^2(bb(R), bb(K))$（$bb(K)$ 取 $bb(R)$ 或 $bb(C)$）不具有球覆盖性质：可数族的坐标支集之并仍可数，而 $bb(R)$ 不可数，故可取单位向量 $u$ 与所有中心的支撑不交，此时 $norm(c_n - u)^2 = norm(c_n)^2 + 1 >= norm(c_n)^2$。

以下设 $E$ 为实或复数域上的赋范空间。子空间 $p subset E$ 称为 $1$-补的，若存在连续线性收缩 $P : E -> p$，它在 $p$ 上恒等且 $norm(P) <= 1$。这样的 $p$ 必为拓扑补子空间；完备 Hausdorff 一致加法群中的拓扑补子空间是完备的，故 Banach 空间中的 $1$-补子空间是闭的。

#definition[基常数][
Schauder 基 $(b_n)$ 称为单调的，若初始投影 $P_n$ 满足 $norm(P_n) <= 1$；称为双单调的，若 $norm(P_n) <= 1$ 且 $norm(I - P_n) <= 1$。对于指标集为 $beta$ 的无条件 Schauder 基，其无条件常数定义为
$ K(b) = op("sup") lr(\{ norm(sum_(i in s) a_i b_i) | s "为有限子集", norm(a_i) <= norm(c_i), norm(sum_(i in s) c_i b_i) <= 1 \}) . $
]

双单调性等价于每个区间投影 $P_n - P_m$（$m <= n$）的范数不超过 $1$；紧算子与尾投影 $I - P_n$ 的复合按算子范数趋于 $0$。无条件常数在对角重标度与单位化下不变，并满足控制不等式 $norm(sum_(i in s) a_i b_i) <= K(b) norm(sum_(i in s) c_i b_i)$（当 $norm(a_i) <= norm(c_i)$）。若 $B$ 为该基的投影常数，则 $1 <= B <= K(b) <= 4B$。以 $m in ell^infinity(beta)$ 为权的坐标乘子 $M_m$ 满足 $norm(M_m) <= K(b) norm(m)$，而在 Banach 空间中映射 $m |-> M_m$ 的算子范数恰为 $K(b)$。若 $bb(N)$-指标的无条件基满足 $K(b) <= 1$，则相应的 Schauder 基是双单调的；$ell^p(beta)$（$1 <= p < infinity$）的标准坐标基的无条件常数为 $1$。

#theorem[收缩型 Markushevich 基][
设 $(x_n, f_n)$ 为 $E$ 的可数 Markushevich 基。若 $lr(\{ f_n \})$ 的线性张成在强对偶 $E^*$ 中依范数稠密，则称该基是收缩的。此时每个有界块序列都弱收敛于 $0$；若 $x_n$ 本身有界，则它弱收敛于 $0$。每个对偶可分的无限维赋范空间都存在规范化的收缩 Markushevich 基。
]

前两个断言把弱收敛的检验限制在稠密的函数子族上，并利用块支集向无穷远处移动；最后一个断言由对偶可分性的标准归纳构造得到。此外，尾族 $lr(\{ x_j | j > N \})$ 的闭线性张成等于 $inter.big_(i <= N) op("ker") f_i$；有限维空间不含无限连续双正交系，因而不具有收缩 Markushevich 基。紧算子把有界弱零序列映为范数零序列。对偶可分推出 $E$ 可分，收缩 Markushevich 基推出对偶可分，且这一性质遗传给子空间。因此 $c_0(bb(N))$ 的标准坐标向量与取值泛函构成收缩 Markushevich 基，而 $ell^1(bb(N))$ 的对偶不可分，故它没有收缩 Markushevich 基。

== Banach 代数的指数、对数与乘积公式

设 $A$ 为完备赋范代数，数域取 $bb(R)$ 或 $bb(C)$。指数由幂级数 $exp a = sum_(n=0)^infinity a^n / n!$ 给出，它在整个 $A$ 上绝对收敛；射线 $s mapsto exp (s a)$ 在每点 $t$ 处的导数为 $exp (t a) a = a exp (t a)$，在 $s = 0$ 处的初速度为 $a$。对数则只在单位元附近有定义。

#definition[对数与 Mittag–Leffler 级数][
当 $norm(1 - f) < 1$ 时，令
$ log f = - sum_(j=0)^infinity (1 - f)^(j+1) / (j+1) $。
对 $alpha > 0$ 与 $beta in bb(R)$，Mittag–Leffler 级数定义为
$ E_(alpha, beta) (x) = sum_(n=0)^infinity x^n / Gamma(alpha n + beta) $。
]

#proposition[开单位球上的反演][
在完备赋范代数中，若 $norm(1 - f) < 1$，则 $log f$ 的级数绝对收敛，且 $exp (log f) = f$。
]
#proof[由 $norm((1 - f)^n) <= norm(1 - f)^n$ 得到绝对收敛；把 $log f$ 代入指数级数，按形式的幂级数复合逐项比较即得。]

Mittag–Leffler 级数在 $alpha > 0$ 时同样绝对收敛，且 $E_(1,1)$ 化为指数。它与连续代数同态相容，在共轭 $x mapsto u x u^(-1)$ 下等变，对可对角化的矩阵可逐特征值计算。

#theorem[指数像的谱判据][
设 $A$ 为复 Banach 代数。若 $0$ 不属于 $a$ 的谱的填充包（谱与其补集的有界分支之并），则存在 $b in A$ 使 $a = exp b$；特别地，谱有限的可逆元与可逆复方阵都是指数。
设 $R$ 为实 Banach 代数，记 $sigma_(bb(R))(x)$ 为使
$ x^2 - 2 "Re"(z) dot.c x + norm(z)^2 dot.c 1 $
不可逆的复数 $z$ 所成的实对称谱。若 $sigma_(bb(R))(x)$ 不含非正实数，则 $x$ 是指数；若 $0$ 不属于 $sigma_(bb(R))(x)$ 的填充包，则 $x^2$ 是指数。
]
#proof[在由 $a$ 生成的闭交换子代数中比较谱的连通分支，或沿谱的补集中的路径延拓单位元所在的分支；实情形先对 $x^2$ 应用同一论证，再由平方根的谱映射还原。]

在交换的情形，指数像的结构更完整：复交换完备赋范代数中指数的像是开集；实交换 Banach 代数中，可逆元群的单位元连通分支恰为指数像。实数域上的分离现象是本质的：$bb(R)$ 中 $-1$ 没有指数，而 $1 = (-1)^2$ 有。

#theorem[乘积公式][
设 $A$ 为完备实赋范代数，$a_1, dots, a_m in A$，$t in bb(R)$。则
$ lr(( exp(t a_1 / r) exp(t a_2 / r) dots.c exp(t a_m / r) )^r) -> exp (t sum_(j=1)^m a_j) quad (r -> infinity) $。
对称的分裂
$ lr(( exp(t a / (2 r)) exp(t b / r) exp(t a / (2 r)) )^r) -> exp (t (a + b)) $
是它的变体。
]
#proof[令 $f(s)$ 为上述有序乘积，则 $f(0) = 1$ 且 $f$ 在 $0$ 处的导数为 $sum_j a_j$；应用切于恒等的幂极限 $(f(t / r))^r -> exp (t f'(0))$ 即得。]

#lemma[Hadamard 引理][
记 $"ad"_a (b) = a b - b a$。则对任意 $b$ 与 $t in bb(R)$，
$ exp (t "ad"_a) b = exp (t a) b exp (- t a) $。
若 $a b - b a = mu b$，则 $exp (t "ad"_a) b = exp (t mu) b$，从而
$ exp a exp (c b) = exp (exp mu dot.c c dot.c b) exp a $。
]
#proof[两端作为 $t$ 的函数满足同一微分方程且在 $t = 0$ 处取值相同；特征值情形则由 $n$ 重交换子等于 $mu^n b$ 求和得到。]

#theorem[交换路径与中心交换子][
若连续路径 $p : bb(R) -> A$ 逐点交换，则它的 Dyson 级数坍缩为
$ exp (integral_0^t p(s) dif s) $。
若 $x y - y x$ 与 $x$、$y$ 都交换，则
$ exp x exp y = exp y exp x exp (x y - y x) $；
特别地，当 $x y - y x = c dot.c 1$ 时，
$ exp (x + y) = exp x exp y exp (- (x y - y x) / 2) $。
]
#proof[逐点交换时 Dyson 级数的第 $n$ 项就是 $(n!)^(-1) (integral_0^t p(s) dif s)^n$；中心交换子情形下 Zassenhaus 修正项的生成元化为常数 $-(x y - y x) / 2$，Suzuki 的时间有序积分形式给出同一分解。]

除逐点公式外，代数内部的乘法结构也限制指数像与可逆性。设 $M$ 为乘法幺半群，不要求交换、消去或可逆，记 $ell^1(M, bb(K))$ 为其上的卷积代数，坐标乘法为 $(a * b)(m) = sum_(u v = m) a(u) b(v)$。点质量满足 $delta_u delta_v = delta_(u v)$，范数次乘，而有限支撑元在其中稠密，因此代数幺半群代数以稠密像嵌入其中。

#theorem[Wiener 型可逆性定理][
设 $W = ell^1(bb(N), bb(C))$，$S = delta_1$ 为前移。则 $W$ 的特征标空间与闭单位圆盘同胚：特征标由 $S$ 的像决定，并以 $a mapsto sum_(k=0)^infinity a(k) z^k$ 的形式作用；$a$ 在 $W$ 中可逆当且仅当其生成函数在闭单位圆盘上处处非零。
更一般地，设 $w$ 为 $bb(Z)^d$ 上满足 GRS 条件的权，$B$ 为复 Banach 代数。对 $ell_w^1(bb(Z)^d; B)$ 中的元 $a$，可逆当且仅当每个环面点 $xi in bb(R)^d$ 处的 Fourier 取值 $sum_k exp (i chevron.l k, xi chevron.r) a(k)$ 在 $B$ 中可逆。
]
#proof[在 $W$ 中，$S$ 的任意特征值落在闭单位圆盘内，而圆盘内的求值是收缩同态，于是特征标空间由 $S$ 的像参数化；加权情形先在标量代数上用 GRS 条件把特征标分类为环面取值，再对每个取值处的可逆性作谱计算。]

指数与可逆性之外，交换 Banach 代数的边界理论由函数代数体现。设 $X$ 为紧 Hausdorff 空间，$A subset.eq C(X, bb(C))$ 为分离点的含单位元闭子代数；若其范数等于上确界范数，则称 $A$ 为均匀代数。点 $x in X$ 称为强边界点，如果对它的每个邻域 $U$ 与每个 $epsilon > 0$，存在 $f in A$ 使 $f(x) = 1$、$norm(f) = 1$ 且在 $U$ 之外有 $norm(f) <= epsilon$；而 Choquet 边界由求值泛函为对偶单位球端点的点组成。对均匀代数，这两种边界重合，Shilov 边界（所有闭边界的交）等于 Choquet 边界的闭包，无限维均匀代数的 Shilov 边界必为无限集；逐点峰值函数的存在性由乘法型的 Bishop 引理保证。

最后，完备性对幂零结构有刚性作用。特征为零的完备赋范代数若每个元素均幂零，则由 Baire 纲论证先得到一致的幂零指数，再经 Nagata–Higman 定理推出整体幂零，即存在 $N$ 使任意 $N$ 重乘积为零；严格上三角矩阵的直和说明完备性不可省去。另一方面，完备赋范环若可逆元群依范数稠密，则它直接有限；区间上连续复函数代数 $C([a, b], bb(C))$ 属于这种情形，其拓扑稳定秩为一，而 $ell^2(bb(N))$ 上有界算子代数则因单侧移位而不满足直接有限性。

== 函数代数、加权卷积代数与谱秩

设 $Omega$ 为拓扑空间，$C_b(Omega, bb(C))$ 为其上有界连续复值函数按上确界范数构成的 Banach 代数。

#definition[函数代数与强峰点][
闭的含单位元复子代数 $A subset C_b(Omega, bb(C))$ 称为函数代数，若它分离 $Omega$ 的点；当 $Omega = K$ 紧时，$A subset C(K, bb(C))$ 称为一致代数。点 $t_0 in Omega$ 称为 $A$ 的强峰点，若存在非零的 $f in A$ 使 $abs(f(t_0)) = norm(f)$，并且对 $t_0$ 的每个开邻域 $U$ 存在 $r < norm(f)$，使 $abs(f(t)) <= r$ 对一切 $t in U^c$ 成立。对子空间 $Y subset C_0(L, bb(C))$，若对每个非空开集 $V$ 与每个 $0 < epsilon < 1$ 存在 $f in Y$ 满足 $norm(f) = 1$ 且 $abs(f(x)) <= epsilon$ 在 $V$ 之外处处成立，则称 $Y$ 略微正则。
]

紧空间上连续函数与有界函数的自然等同使两种表述可以互换。若 $A$ 完备，则 Gelfand 变换保持上确界范数，是到特征空间上连续函数代数的等距线性映射，其像仍是一致代数并与 $A$ 代数同构。$[0,1]$ 上每一点都是 $C([0,1], bb(C))$ 的强峰点；闭单位圆盘上的多项式函数子代数不是函数代数，但 $1$ 仍是它的强峰点。

#theorem[峰化、Shilov 边界与直径二性质][
设 $A subset C(K, bb(C))$ 为紧 Hausdorff 空间 $K$ 上的一致代数。若开集 $U subset K$ 与 $A$ 的 Choquet 边界相交，则对任意 $0 < epsilon < 1$ 存在 $f in A$，其模在 $U$ 上达到 $1$ 而在 $U$ 之外不超过 $epsilon$。于是 $A$ 到其 Shilov 边界 $partial_S A$ 的限制是略微正则的子空间；若 $A$ 无限维，则 $A$ 具有对称强直径二性质。
]
#proof[
在强峰点处取峰值函数并作截断与凸组合，即得 Urysohn 型峰化；把它用于 Choquet 边界的点便得到边界上的略微正则性，再由非峰值函数的存在推出直径二性质。
]

设 $S$ 为乘法半群，不要求有单位元、可消去性或交换性。函数 $omega : S -> bb(R)$ 称为半群权，若 $omega(s) > 0$ 且 $omega(s t) <= omega(s) omega(t)$。

#proposition[加权卷积代数][
设 $bb(K)$ 为完备的非平凡赋范域。则 $ell^1(S, omega)$ 关于卷积成为不必含单位元的 Banach 代数，范数满足 $norm(a * b) <= norm(a) norm(b)$，点质量满足 $delta_s * delta_t = delta_(s t)$。每个元素是其点质量级数的无条件范数收敛和，有限支撑元素在其中稠密。若 $S$ 右可消去，则该代数是忠实的；若 $S$ 交换，则它交换。权之间的控制 $omega_2 <= C omega_1$ 诱导连续的代数同态。
]
#proof[
次可乘性来自权的次可乘性与离散 Fubini 估计，稠密性来自有限截断。
]

设 $A$ 为交换环。$n$-元组 $(f_1, dots, f_n)$ 称为幺模的，若存在 $g_i in A$ 使 $sum_i g_i f_i = 1$。Bass 稳定秩是使 $A$ 具有稳定范围 $n$ 的最小 $n$，拓扑稳定秩是使幺模元组之集 $U_n(A)$ 在 $A^n$ 中稠密的最小 $n$，二者取值于 $bb(N) union \{infinity\}$。例如 $"bsr"(bb(Q)) = 1$、$"bsr"(bb(Z)) = 2$，而 $C([0,1], bb(R))$ 的拓扑稳定秩为 $2$。

#theorem[稳定秩][
设 $A$ 为交换 Banach 环。则 $U_n(A)$ 在 $A^n$ 中开，且 $U_n(A)$ 稠密蕴含 $A$ 具有稳定范围 $n$，特别地 $"bsr"(A) <= "tsr"(A)$。固定 $g in A$，可约对之集在可逆对之集内既开又闭；因此若 $phi$ 是定义在连通集上的连续映射且 $(phi(t), g)$ 恒可逆，则其可约性在该连通集上为常数。又若 $(u, g)$ 可逆且 $u$ 属于可逆元之闭包，则 $(u, g)$ 可约。
]
#proof[
稠密性结合 $U_n(A)$ 的开性给出稳定范围条件；可约性的常值性由既开又闭与连通性得到。
]

#theorem[谱变化与 Jacobson 根][
设 $A$ 为复 Banach 代数。谱半径 $a |-> rho(a)$ 上半连续。Vesentini 极大原理：若 $f : bb(C) -> A$ 在有界集 $U$ 上全纯、在 $overline(U)$ 上连续，且在 $U$ 的边界上有 $rho(f(z)) <= M$，则该不等式在整个 $overline(U)$ 上成立；若 $f$ 整且 $rho(f(z))$ 全局有界，则它为常数。又 $a$ 属于 Jacobson 根当且仅当对每个 $y in A$ 元素 $y a$ 的谱半径为零，等价地，对每个谱半径为零的 $q$，$a + q$ 的谱半径为零。
]
#proof[
把谱半径写成 $inf_n norm(a^n)^(1/n)$ 即得上半连续性；极大原理与 Liouville 型结论归结为次调和函数的最大模原理。
]

极大左理想皆闭。在 $M_2(bb(C))$ 中存在幂零的 $a$ 与 $q$ 使 $a + q$ 的谱半径非零，说明最后一个条件不能只对一个 $q$ 检验。

设 $A$ 为含单位元的复代数。元素 $a$ 的谱秩定义为非零谱点数的上确界 $r(a) = sup_(x in A) \#(sigma(x a) without \{0\})$，而 $E(a) = \{x in A | \#(sigma(x a) without \{0\}) = r(a)\}$ 称为 $a$ 的极大秩集。

#theorem[谱秩与底座][
设 $A$ 为 Jacobson 半单的含单位元复 Banach 代数。则 $r(a)$ 有限当且仅当 $a$ 属于 $A$ 的底座；谱秩次可加，且 $r(a) = 0$ 当且仅当 $a = 0$。若 $r(a) = n$ 有限且 $x in E(a)$，则 $x a$ 的非零谱恰由 $n$ 个互异点组成并给出相应的 Riesz 分解；对底座中的 $a$，$E(a)$ 在 $A$ 中开且稠密。此外，谱秩可在可逆元上取上确界，并且当 $m + 1 <= \#(K without \{0\})$ 时，$r(a) = m$ 当且仅当 $sup_y \#lr(\{ t in K | y + t a "不可逆" \}) = m$，其中 $y$ 遍历可逆元。
]
#proof[
关键在于谱半径的上半连续性与连通性论证；有限谱秩元的分解由非零谱点的谱投影给出。
]

最后，设 $f : R -> S$ 为含单位元的加法映射，若它把每个可逆元 $u$ 及其逆分别送到 $S$ 中的可逆元，则称它强保持可逆性。只要 $u$ 与 $1 - u$ 都可逆，Hua 恒等式就给出 $f(u(1-u)) = f(u)(1 - f(u))$，从而 $f(u^2) = f(u)^2$，此处不需要范数、连续性或交换性。若 $A$ 是完备赋范代数，$psi : A -> B$ 是含单位元的线性强可逆性保持映射，且 $B$ 无 $2$-挠或底域特征为零，则 $psi$ 是 Jordan 同态；若 $psi$ 满射且 $B$ 是素代数，则 $psi$ 或为代数同构，或为反同构。矩阵转置给出后一种情形；而 $C([0,1], bb(C))$ 中的多项式子代数不完备，却存在不保持平方的双射线性强可逆性保持映射。

== 复 Banach 空间上的全纯映射与算子理想

设 $E$、$F$ 为复赋范空间，$U subset E$ 为开集。称映射 $f : U -> F$ 在 $U$ 上全纯，若它处处复 Fréchet 可微，并记 $D^k f(z)$ 为 $k$ 阶 Fréchet 导数，$B_E$ 为 $E$ 的开单位球。

#definition[零点阶与 Taylor 齐次多项式][设 $f$ 在 $0$ 的邻域上全纯。称 $f$ 在 $0$ 处有 $k$ 阶零点，若 $D^j f(0) = 0$ 对一切 $j < k$ 成立而 $D^k f(0) != 0$。$k$ 次 Taylor 齐次多项式为
$ P_k f(z) = (k!)^{-1} D^k f(0)(z, dots, z) $，
它与连续线性映射的前复合、后复合相容，并等于切片 $t |-> f(t z)$ 在 $t = 0$ 处的一元 $k$ 阶导数除以 $k!$。]

#theorem[全纯蕴含解析][设 $E$ 为任意复赋范空间，$F$ 为复 Banach 空间，$f$ 在开集 $U subset E$ 上全纯。则 $f$ 在 $U$ 上处处解析，并且对每个 $n$（包括 $n = omega$）都是 $C^n$ 类的。特别地，在开单位球上有全局展开
$ f(z) = sum_(k=0)^infinity P_k f(z) quad (z in B_E) $。]
#proof[沿每条复直线切片应用一元 Cauchy 积分公式，得到各阶导数的积分表示与范数估计；切片导数与 Fréchet 导数相等，由此得到 $P_k f$ 的范数界，再由 $F$ 的完备性推出级数收敛。]

称 $mu : E -> F$ 为 Banach–Schwarz 映射，若它全纯地把 $B_E$ 映入 $B_F$ 并保持原点；此类映射对复合封闭。

#theorem[Banach–Schwarz–Pick 不等式][设 $f$ 全纯地把 $B_E$ 映入 $F$ 的闭单位球，记 $a = norm(f(0))$。则对每个 $z in B_E$，
$ norm(f(z)) <= frac(a + norm(z), 1 + a norm(z)) $，
且该界是尖锐的。若 $mu : E -> F$ 是取值于复 Banach 空间的 Banach–Schwarz 映射，并在 $0$ 处有 $k$ 阶零点，则
$ norm(mu(z)) <= norm(z)^k quad (z in B_E) $。]
#proof[固定 $z$ 与范数为 $1$ 的 $x^* in F^*$，对适当正规化的切片 $zeta |-> x^*(mu(zeta z))$ 应用经典 Schwarz–Pick 引理，再对 $x^*$ 取上确界；高阶情形先由零点阶消去低阶项。对一般界 $norm(f) <= M$ 的情形与一阶切片形式，论证相同。]

高阶估计在秩一映射 $z |-> (l(z))^(k-1) z$（$l in E^*$，$norm(l) <= 1$）处取到等号：这类映射是 Banach–Schwarz 映射，在原点恰有 $k$ 阶零点。圆盘情形的 Ruscheweyh 高阶 Schwarz–Pick 不等式及其沿切片的 Banach 空间版本同样成立。

#theorem[有界全纯函数的系数估计][设 $f(z) = sum_(n >= 0) a_n z^n$ 在单位圆盘上全纯且取值于闭单位圆盘。则 Wiener 的尖锐系数不等式为
$ abs(a_n) <= 1 - abs(f(0))^2 quad (n >= 1) $，
并且对每个 $0 <= r < 1$ 强级数 $sum_(n >= 0) abs(a_n) r^n$ 收敛。]
#proof[对有限 Toeplitz 截断应用伴随的 Parseval 型估计即得系数界；强级数的收敛由该界与几何级数比较得到。]

奇数指标系数与偶数指标系数之和还满足 Ponnusamy–Vijayakumar–Wirths 的尖锐不等式；对 $N >= 1$ 与 $0 <= r < 1$，Liu–Liu–Ponnusamy 的加权尾估计给出尾级数 $sum_(n >= 0) abs(a_(n+N)) r^(n+N)$ 连同按 $t = (N-1)/2$ 区分奇偶的修正项的上界。两种估计都是尖锐的，圆盘自同构 $z |-> (b + z)/(1 + b z)$（$0 <= b < 1$）在 $N = 1$ 时取等。

#definition[算子理想][复算子理想是指对每对复 Banach 空间 $E$、$F$ 指定的子空间 $cal(I)(E, F) subset cal(L)(E, F)$，它包含全部秩一算子，并对连续线性算子的左、右复合封闭。若每个分量在算子范数拓扑下闭，则称为闭理想；若对闭值域单射 $iota$ 由 $iota T in cal(I)$ 可推出 $T in cal(I)$，则称为单射理想；若对满射 $pi$ 由 $T pi in cal(I)$ 可推出 $T in cal(I)$，则称为满射理想。再赋以满足理想性质的范数即得赋范算子理想，各分量完备时称为 Banach 算子理想。]

闭理想配以算子范数是 Banach 算子理想；对偶理想仍由伴随算子定义，并保持闭性。经典例子是有限秩、逼近、紧、可分与弱紧算子构成的理想 $cal(F)$、$overline(cal(F))$、$cal(K)$、$cal(S)$、$cal(W)$。对集合 $s$，其复平衡凸包是 $bb(C)$-平衡包的实凸包；Krein 定理断言，复 Banach 空间中相对弱紧集的闭复平衡凸包仍相对弱紧，紧性、弱紧性与可分性亦可借包围 $T(B_E)$ 的集合判别。

集合 $s$ 称为 Rosenthal 集，若它有界且其中每个序列都有弱 Cauchy 子列。Rosenthal 的 $ell_1$ 二分法说，复赋范空间中的每个有界序列或者有弱 Cauchy 子列，或者有子列 $u_(phi(i))$ 与 $delta > 0$，使
$ delta sum_i abs(c_i) <= norm(sum_i c_i dot u_(phi(i))) $
对一切有限标量族成立。算子 $T$ 称为 Rosenthal 算子，若 $T(B_E)$ 是 Rosenthal 集；相应的理想 $cal(R)$ 在算子范数下闭，既是单射理想也是满射理想，并满足 $cal(W) subset cal(R)$。恒等算子在 $bb(C)$ 上属于 $cal(R)$，在 $ell_1$ 上不属于。

类似地，$s$ 为 Asplund 集，是指它有界且对每个可数子集 $D subset s$，$F^*$ 在 $D$ 上一致收敛的拓扑下可分。由 $T(B_E)$ 为 Asplund 集定义的 Asplund 算子构成 Banach 算子理想 $cal(A)$；闭复平衡凸包保持 Asplund 性，紧集与相对弱紧集都是 Asplund 集，并且当 $s$ 的闭复平衡凸包包围 $T(B_E)$ 时，$T$ 为 Asplund 算子当且仅当 $s$ 为 Asplund 集。

对 $1 <= p < infinity$，称 $T$ 为 $p$-核算子，若它可分解为 $T = A M_lambda B$，其中 $B : E -> ell_infinity$，$M_lambda : ell_infinity -> ell_p$ 是对角乘法算子，$A : ell_p -> F$；所有分解的范数乘积之下确界给出 $p$-核范数 $nu_p$。$p$-核算子都是紧算子，并随指数单调。对 $1 <= p <= infinity$，$T$ 为 $p$-积分算子，指 $kappa_F T$ 通过某个概率测度空间上的形式恒等 $L_infinity(mu) -> L_p(mu)$ 分解，其范数记为 $iota_p$。二者满足 $cal(N)_p subset cal(I)_p$ 与 $iota_p(T) <= nu_p(T)$；当 $F$ 有限维时两类算子重合且范数相等；一般地，$T$ 为 $p$-核算子当且仅当 $T = K S$，其中 $S$ 为 $p$-积分算子而 $K$ 为紧算子。

设 $U subset E$ 为开集，$v : U -> (0, infinity)$ 为连续严格正权。$cal(H)_v(U, F)$ 是满足 $norm(f)_v = sup_(x in U) v(x) norm(f(x)) < infinity$ 的全纯映射组成的 Banach 空间。点值泛函 $delta_x$ 的闭线性包是几何预对偶 $cal(G)_v(U)$，普适映射 $Delta_v(x) = delta_x$ 全纯，且 $cal(H)_v(U, bb(C))$ 与 $cal(G)_v(U)^*$ 等距同构。

#theorem[Mujica 线性化定理][设 $U subset E$ 为开集，$F$ 为复 Banach 空间。则
$ cal(H)^infinity(U, F) tilde.eq cal(L)(cal(G)^infinity(U), F) $
等距同构，其中 $cal(G)^infinity(U)$ 是点值泛函在 $cal(H)^infinity(U, bb(C))$ 中张成的闭线性包，线性化 $T_f$ 满足 $T_f(delta_x) = f(x)$。若 $U$ 非空，则 $cal(G)^infinity(U)$ 的闭单位球包含于 $g_U(U)$ 的闭复平衡凸包。]
#proof[在点值泛函的线性张成上由 $delta_x |-> f(x)$ 定义 $T_f$，由普适映射的全纯性与范数估计得到 $norm(T_f) = norm(f)_infinity$，再连续延拓到闭包并验证满射。]

== Banach 格：局部实心性、弱紧性与算子

设 $E$ 为实向量格。线性子空间 $L subset E$ 称为向量子格，若它对二元上确界封闭，等价地对取模封闭；保持上确界的线性映射称为格同态，其值域是子格，单射时是序嵌入。子格称为正则的，若其非空子集在 $L$ 中的上确界仍是 $E$ 中的上确界；称为序稠密的，若每个严格正元都控制 $L$ 中某个严格正元。序理想与序稠密子格都是正则的。

无界序收敛要求 $abs(x_alpha - a) and u$ 对每个 $u >= 0$ 序收敛于 $0$；相对一致收敛要求存在 $e >= 0$，使 $abs(x_alpha - a) <= epsilon e$ 最终成立。序收敛蕴含无界序收敛，对序有界网二者一致；在函数空间 $X -> bb(R)$ 上，无界序收敛恰为逐点收敛。阿基米德时相对一致收敛蕴含序收敛，字典序实平面给出反例。

#definition[实心半范数与局部实心向量格][
设 $E$ 为实向量格。$E$ 上的半范数 $p$ 称为实心的，若 $abs(x) <= abs(y)$ 蕴含 $p(x) <= p(y)$。带拓扑的向量格称为局部实心的，若零点的每个邻域都包含一个实心邻域。
]

实心半范数的零点球是实心集，有限个实心半范数的上确界仍实心；由实心半范数族生成的拓扑是局部实心的，具有实心范数的赋范格以及局部实心空间的子格、直积亦然。局部实心向量格是拓扑格，Hausdorff 时正锥闭且空间自动是阿基米德的。非负下降网趋于 $0$ 时拓扑收敛称为 Lebesgue 性质，它蕴含预 Lebesgue 性质与 $(A, 0)$ 型性质。对 $1 <= p < infinity$，$ell^p(iota, bb(R))$ 按坐标序是 Dedekind 完备的 Banach 格，其范数序连续；$ell^infinity$ 的范数则不是序连续的。

#lemma[序连续范数的无交序列刻画][
实 Banach 格 $F$ 的范数序连续，当且仅当 $F$ 的正锥中每个序有界的两两无交序列依范数收敛于 $0$。
]
#proof[必要性直接由定义得到；充分性利用无交化引理把一般的下降序列分解为两两无交的差。]

集合 $A subset F$ 称为 L-弱紧集，若其固体包中的每个两两无交序列依范数收敛于 $0$。这类集合对取子集、取固体包、Minkowski 和、有限并、范数闭包与数乘封闭。把闭单位球映为 L-弱紧集的连续线性算子称为 L-弱紧算子，它把有界集映为 L-弱紧集，并对右复合稳定。$F$ 的序连续部分 $F^a$ 由使 $lr(\{x\})$ 成为 L-弱紧集的元组成，它是闭序理想，因而是范数序连续的 Banach 格。

#theorem[Meyer–Nieberg 定理][
实 Banach 格中每个范数有界的 L-弱紧集都有弱紧闭包；特别地，每个 L-弱紧算子都是弱紧算子。
]
#proof[由无交序列刻画并结合 Banach 格中弱紧性的无交序列判别即得。]

#theorem[Burkinshaw–Dodds 对偶定理][
设 $E$ 为实 Banach 格，$A subset E$ 与 $B subset E^*$ 非空有界。则 $A$ 的固体包中每个两两无交序列在 $B$ 上一致趋于 $0$，当且仅当 $B$ 的固体包中每个两两无交序列在 $A$ 上一致趋于 $0$。
]
#proof[关键是正泛函的对偶截断投影 $P_x^* f$：它保持正性，在 $x$ 处与 $f$ 取值相同，并把无交向量变为无交泛函；配合有限无交分裂引理即可在两个方向上互相逼近。]

设 $E$、$F$ 为实 Banach 格。连续线性算子 $T$ 称为正则的，若它是两个正算子之差；它称为有算子模，若 $lr(\{T, -T\})$ 在正锥上有最小上界 $|T|$。算子模至多一个，且 $abs(T x) <= abs(T) abs(x)$；若 $F$ Dedekind 完备，则正则算子恰是有算子模的算子。全体正则算子 $cal(L)_r(E, F)$ 在正则范数 $norm(T)_r = norm(abs(T))$ 下是 Dedekind 完备的 Banach 格，$cal(L)_r(E, E)$ 在复合下是含单位的 Banach 代数。

赋范空间 $X$ 的子集 $A$ 称为 limited 集，若它范数有界，且对偶空间中每个弱星零序列在 $A$ 上一致趋于 $0$；把对偶空间换成第三对偶便得到双 limited 集。Limited 集对取子集、连续线性像、范数闭包、Minkowski 和与数乘封闭，Banach 空间中的全有界集是 limited 集；自反空间中双 limited 集恰是 limited 集。若每个 limited 集都相对弱紧，则称 $X$ 具有 Bourgain–Diestel 性质。

#theorem[Gelfand–Phillips 定理][
设 $X$ 为 $bb(R)$ 或 $bb(C)$ 上的 Banach 空间。若 $X$ 可分，则 $X$ 中每个 limited 集相对范数紧；若 $X$ 自反，则 $X$ 中每个双 limited 集相对范数紧。特别地，可分或自反的 Banach 空间都具有 Bourgain–Diestel 性质。
]
#proof[可分情形把一致收敛条件化为可数多个泛函上的逐点条件，再用对角线抽取；自反情形先化归到双对偶中的相应结论。]

Phillips 引理断言，$(ell^infinity)^*$ 中的弱星零序列在 $c_0$ 的闭单位球（视为 $ell^infinity$ 的子集）上一致趋于 $0$。反之，$c_0$ 上的坐标泛函弱星趋于 $0$，却在闭单位球上不一致趋于 $0$，故该单位球在 $ell^infinity$ 中的像没有弱紧闭包。

#example[Krengel 算子][
把坐标集分成大小 $4^n$ 的二进块，在每个块上作用 Walsh–Hadamard 变换，得到 $ell^2$ 上范数恰为 $1$ 的连续线性算子 $K$。$K$ 是有限秩截断算子的范数极限，因而是紧算子；但某个序区间在 $K$ 下的像没有上界，故 $K$ 不是序有界算子，从而不是正则算子，也没有算子模。
]

== 局部理论：Rademacher 平均、几乎欧氏截面与投影常数

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$E$、$X$ 为 $bb(K)$ 上的赋范空间，$E^*$ 为连续线性对偶。对 $E$ 中的有限族 $y = (y_i)_(i in ι)$，记 $epsilon = (epsilon_i)_(i in ι)$ 为独立等概率取 $plus.minus 1$ 的随机符号，其上的平均记作 $bb(E)_epsilon$。

#definition[Rademacher 矩、型与余类型][
  对 $p > 0$，称
  $ R_p (y) = lr(( bb(E)_epsilon norm(sum_(i in ι) epsilon_i y_i)^p ))^(1/p) $
  为 $y$ 的 Rademacher $p$ 次矩。若存在常数 $C$ 使
  $ R_2 (y) <= C lr(( sum_(i in ι) norm(y_i)^p ))^(1/p) $
  对一切有限族成立，则称 $E$ 具有型 $p$；若
  $ lr(( sum_(i in ι) norm(y_i)^q ))^(1/q) <= C R_2 (y) $，
  则称 $E$ 具有余类型 $q$。型指标 $p(E)$ 是 $E$ 具有型的全体 $p in [1, 2]$ 的上确界，余类型指标 $q(E)$ 是 $E$ 具有余类型的全体 $q in [2, infinity]$ 的下确界。
]

#lemma[Khintchine–Kahane 不等式][
  设 $E$ 为实半赋范空间，$y$ 为 $E$ 中的有限族，$p >= 1$。则
  $ min(1, 1/sqrt(3)) R_2 (y) <= R_p (y) <= sqrt(2 ceil(p/2) - 1) R_2 (y) $。
  当 $p = 1$ 时下界中的常数可换成最优的 $1/sqrt(2)$；对 $0 < p <= 1$ 有相应的 Latała–Oleszkiewicz 精确形式。
]

#proof[
  由两点 Bonami–Gross 超压缩不等式先得到偶数阶矩的估计 $R_(2m) (y) <= sqrt(2m - 1) R_2 (y)$，再由矩关于 $1/p$ 的对数凸性插值到一般的 $p$。下界取自 $L^1$ 与 $L^2$ 矩的比较，常数 $1/sqrt(2)$ 由二元族 $(1, 1)$ 达到。
]

标量情形有更精细的刻画。König–Schütt–Tomczak-Jaegermann 的精确 $L^1$ Khintchine 不等式断言，对满足 $sum_i a_i^2 = 1$ 的有限实族 $a$ 有
$ abs(R_1 (a) - sqrt(2/pi)) <= (1 - sqrt(2/pi)) max_i abs(a_i) $，
且标准基向量取等号；其证明把差 $R_1 (a) - sqrt(2/pi)$ 写成 Fourier–余弦积分
$ (2/pi) integral_0^infinity (exp(-t^2/2) - product_i cos(a_i t)) / t^2 dif t $
再作小频率比较与尾部估计。Hitczenko 不等式则用偶对 $(ell_1, ell_2)$ 的 $K$-泛函
$ K(a, t) = inf_(a = a' + a'') (norm(a')_1 + t norm(a'')_2) $
给出与维数无关的双向估计 $ c K(a, sqrt(p)) <= R_p (a) <= C K(a, sqrt(p)) $。

#definition[有限表示与 Banach–Mazur 距离][
  设 $C > 1$。若对 $E$ 的每个有限维子空间 $M$ 与每个 $delta > 0$，存在 $F$ 的有限维子空间 $N$ 及线性同构 $T : M -> N$ 使 $norm(T) norm(T^(-1)) < C + delta$，则称 $E$ 可 $C$-粗有限表示于 $F$；若对每个 $C > 1$ 都成立，则称 $E$ 有限表示于 $F$。两个同构赋范空间的 Banach–Mazur 距离定义为
  $ d_"BM" (E, F) = inf norm(T) norm(T^(-1)) $，
  其中下确界取遍一切线性同构 $T : E -> F$。
]

#theorem[Dvoretzky 定理][
  设 $X$ 为无限维赋范空间，$k in bb(N)$，$epsilon > 0$。则存在线性嵌入 $T : bb(K)^k -> X$，把欧氏空间 $bb(K)^k$ 以 $1 plus.minus epsilon$ 的畸变映入 $X$。定量形式给出只依赖于 $k$ 与 $epsilon$ 的维数阈值：维数不小于该阈值的有限维赋范空间都含有这样的 $k$ 维子空间。
]

#proof[
  取单位球内的极大体积椭球，由 Dvoretzky–Rogers 接触引理得到几乎标准正交的接触向量。再对高斯随机算子应用 Lipschitz 函数的浓度不等式，得到一个 $k$ 维子空间，其上的范数与欧氏范数相差不超过 $epsilon$。无限维情形由有限维情形取极限得到，此时实与复两种情形都成立。
]

#theorem[Maurey–Pisier 定理][
  设 $X$ 为无限维赋范空间。则 $ell_(p(X))$ 与 $ell_(q(X))$ 都有限表示于 $X$；等价地，对每个 $n$ 与 $epsilon > 0$，$ell_(p(X))^n$ 与 $ell_(q(X))^n$ 都能以 $1 plus.minus epsilon$ 的畸变嵌入 $X$。
]

#proof[
  先由 Krivine 定理取出某个有限表示于 $X$ 的 $ell_p$，并取一个无条件、满足幂律 $nu(1_S) = abs(S)^(1/p)$ 的 spreading 范数，即在有限支撑序列上只依赖系数且对支撑的保序重排不变的范数。用有限乘积上的 Efron–Stein 集中不等式把它对称化，再用两块与三块的格点逼近把幂律延拓到一般系数。型与余类型条件限制了幂指数的取值范围，两个指标因此都被这样的幂律范数实现。
]

#corollary[型与余类型的二分法][
  赋范空间 $X$ 具有非平凡型（某个 $p > 1$）当且仅当 $ell_1$ 不有限表示于 $X$；具有有限余类型当且仅当 $ell_infinity$ 不有限表示于 $X$。并且 $p(X)$ 是使 $ell_p$ 有限表示于 $X$ 的 $p in [1, 2]$ 中的最小值。
]

指标的计算是精确的：当 $1 <= r <= 2$ 时 $p(ell_r) = r$，当 $2 <= r < infinity$ 时 $q(ell_r) = r$，而 $q(ell_infinity) = infinity$。型 $p$ 的空间的对偶具有余类型 $p$ 的共轭指数，内积空间则同时具有型 $2$ 与余类型 $2$。

Banach–Mazur 距离在对偶下满足 $d_"BM" (E^*, F^*) <= d_"BM" (E, F)$，而对自反空间、特别地对有限维空间等号成立。有限维 $ell_p$ 空间之间有幂律上界
$ d_"BM" (ell_p^n, ell_q^n) <= n^(abs(1/p - 1/q)) $，
并且 $d_"BM" (ell_infinity^2, ell_2^2) = sqrt(2)$。复数情形中，离散 Fourier 矩阵是 Hadamard 矩阵，由此得到 $1 <= q <= 2 <= p <= infinity$ 时的上界 $n^(max(1/2 - 1/p, 1/q - 1/2))$；该上界是否取等仍是猜想。

与投影有关的量由 Auerbach 基控制。有限维赋范空间总存在 Auerbach 基，即单位向量 $x_i$ 与单位范数泛函 $f_i$ 满足 $f_i (x_j) = delta_(i j)$；此时每个坐标的绝对值不超过 $norm(v)$，而 $norm(v)$ 不超过坐标绝对值之和，且每个有限维子空间 $M$ 上存在范数不超过 $op("dim") M$ 的线性投影。Chalmers–Lewicki 定理断言二维实赋范空间的绝对投影常数不超过 $4/3$，$ell_1^3$ 的零和超平面达到 $4/3$；一般 $r$ 维情形的最大相对投影常数不超过 $frac(r + sqrt(r + 2), 1 + sqrt(r + 2))$。

渐近凸性用局部模量描述。令
$ delta_X (t) = inf_(norm(x) = 1) sup_Y inf_(norm(y) = 1, y in Y) (norm(x + t y) - 1) $，
其中 $Y$ 取遍闭的有限余维子空间；$X$ 渐近一致凸当且仅当对每个 $t > 0$ 有 $delta_X (t) > 0$，且恒有 $delta_X (t) <= t$。对偶的弱星版本有幂型 $p$ 的变体：$ell_2$ 满足幂型 $2$，而 $ell_1$ 不满足，$ell_infinity$ 中的单位向量 $e_0^* plus.minus e_n^*$ 给出了反例。与之相关，Josefson–Nissenzweig 定理断言无限维 Banach 空间的对偶中含有弱星收敛于 $0$ 的单位范数泛函序列，而有限维空间不可能有此序列。

最后，实赋范空间中的 Hilbert 椭球是某个实 Hilbert 空间的闭球在连续线性算子下的像，它弱紧、有界且凸；$ell_1$ 中存在趋于 $0$ 的单射零序列不被任何 Hilbert 椭球包含。混合范数 Minkowski 不等式与 Blei 不等式则给出多线性 Bohnenblust–Hille 不等式：$k$-线性型的系数满足 $ell_(2k/(k+1))$ 范数不超过 $(sqrt(3))^(k-1)$ 乘以其在符号向量上的上确界。

== 投影常数、Szlenk 指数与 Rademacher 混沌

设 $bb(K)$ 为实数域或复数域，以下所论的赋范空间均指 $bb(K)$-赋范空间。对子空间 $M subset X$，$X$ 到 $M$ 的投影是指在 $M$ 上恒等的连续线性算子。

#definition[投影常数][
$M$ 在 $X$ 中的相对投影常数是所有投影的算子范数的下确界
$ lambda(M, X) = inf lr(\{ norm(P) : P : X -> M " 为投影" \}) in [0, infinity] $。
赋范空间 $E$ 的绝对投影常数是它在一切线性等距嵌入下的相对投影常数的上确界
$ lambda(E) = sup_(j : E arrow.r.hook X) lambda(j(E), X) $。
]

零空间的这两种常数均为 $0$，非平凡情形的常数至少为 $1$。绝对投影常数在线性等距同构下不变，在拓扑线性同构下满足 Banach–Mazur 型估计。$ell_1^3$ 中二维零和超平面的相对投影常数至少为 $4/3$，说明常数 $1$ 并非普遍成立。

#theorem[投影常数的界][
设 $bb(K) in lr(\{ bb(R), bb(C) \})$。若 $M$ 是 $X$ 的有限维子空间，则
$ lambda(M, X) <= sqrt(op("dim") M) $，从而有限维赋范空间 $E$ 满足 $lambda(E) <= sqrt(op("dim") E) < infinity$。
对任意非空指标集 $alpha$，$ell_infinity(alpha)$ 具有度量延拓性质：子空间上的连续线性算子到 $ell_infinity(alpha)$ 的延拓可以不增大范数。因此 $lambda(ell_infinity(alpha)) = 1$。
]

#proof[
有限维界由体积估计给出；$ell_infinity$ 的延拓性质由逐坐标延拓得到，于是投影常数恰为 $1$。
]

在紧 Hausdorff 空间 $K$ 上，连续函数空间 $C(K)$ 的有限维子空间的绝对投影常数等于其相对投影常数。设紧群 $G$ 连续作用于 $K$，$mu$ 为 $K$ 上的 Borel 概率测度，$m$ 为 $G$ 上归一化的 Haar 测度；若对每个 $y in K$ 与 $f in C(K)$ 有
$ integral f dif mu = integral_G f(g dot y) dif m(g) $，
则称 $(K, mu, G, m)$ 为 Rudin 三元组。此时 $mu$ 的拓扑支集为整个 $K$；对有限维 $G$-不变子空间 $S$，$L^2(mu)$-正交投影 $pi_S$ 与群作用交换，并由再生核 $k_S$ 表示。

#theorem[Rudin 极小投影定理][
设 $S$ 是 Rudin 三元组上的有限维 $G$-不变子空间。若 $S$ 可及，即 $pi_S$ 是 $S$ 上唯一与群作用交换的投影，则
$ lambda(S) = norm(pi_S) = integral norm(k_S(x, y)) dif mu(y) $，
且右端与基点 $x$ 的选取无关。
]

#proof[
对任意投影作 Haar 平均，得到与群作用交换且范数不增的投影；可及性保证这样的投影只能是 $pi_S$。
]

对 $X$ 的弱\*对偶中的集合 $A$ 与 $epsilon > 0$，一步弱\* Szlenk 导数由
$ A_epsilon = lr(\{ w in A : "对每个弱\*邻域" V "存在" u, v in V inter A, epsilon < norm(u - v) \}) $
给出。在极限序数处取交即得超限迭代，迭代首次成为空集的序数是局部 Szlenk 指数，而 $X$ 的 Szlenk 指数 $op("Sz")(X)$ 是弱\*闭单位球上各尺度局部指数的上确界。弱 Szlenk 指数以同样方式在弱拓扑下定义。

#theorem[Szlenk 指数与弱\*凸性][
有限维赋范空间的 Szlenk 指数至多为 $1$，同构的赋范空间 Szlenk 指数相同。若 $X$ 可分且 $op("Sz")(X) < infinity$，则 $X^*$ 依范数可分。若 $X^*$ 具有弱\*渐近一致凸性（等价地，具有弱\*一致 Kadec–Klee 性质），则 $op("Sz")(X) <= omega$；反之，实 Banach 空间满足 $op("Sz")(X) <= omega$ 当且仅当它同构于某个对偶具有弱\*渐近一致凸性的空间。
]

#proof[
导数的闭性、单调性以及迭代对序数的反单调性给出指数的基本性质；重赋范部分在对偶的 Kadec–Klee 性质与 Szlenk 导数的估计之间互相转化。
]

自反性是三空间性质：闭子空间 $S$ 与商空间 $E / S$ 均自反，当且仅当 $E$ 自反；闭性不可省去，$ell^2$ 中存在稠密非闭子空间，使空间本身与相应的商都自反。弱 Szlenk 指数有限的赋范空间具有点连续性质；自反空间是弱紧生成的，而弱紧生成性对闭子空间的商封闭。

设 $iota_1, dots, iota_k$ 为有限指标集，$a$ 为实系数张量，$epsilon_1, dots, epsilon_k$ 为相互独立的符号族。解耦的 $k$ 次 Rademacher 混沌是
$ X_a = sum_alpha a_alpha product_(m=1)^k epsilon_(m, alpha_m) $。

#theorem[Rademacher 混沌的超可压缩性][
对任意次数 $k$ 与实张量 $a$，
$ bb(E) X_a^2 = sum_alpha a_alpha^2 $，且
$ bb(E) X_a^4 <= 3^k (sum_alpha a_alpha^2)^2 $。
若 $0 < c_0$ 且 $c_0^2 <= sum_alpha a_alpha^2$，则对 $theta in [0, 1)$ 有
$ bb(P)(theta c_0 < abs(X_a)) >= (1 - theta^2)^2 / 3^k $。
]

#proof[
对次数归纳并分离一个坐标，把混沌写成低次混沌的线性组合以得到超可压缩性，再代入有限期望情形下的 Paley–Zygmund 不等式。
]

对有限权和，贪心符号选择给出绝对值不超过最大权的符号组合；在权平方和介于 $1/2$ 与 $1$ 之间且单项权充分小时，还有一致的小球下界。

对有限族 $y$ 与 $p > 0$，Steinhaus $p$-阶矩是单位圆周乘积上的积分
$ cal(S)_p(y) = ( integral_(bb(T)^iota) norm(sum_i z_i y_i)^p dif z )^(1/p) $。
它对指数单调；标量情形的二阶矩恰为 $ell^2$ 范数，一阶矩可由 Bessel 函数表示为
$ integral_0^infinity (1 - product_i "J"_0(abs(a_i) t)) / t^2 dif t $。

#theorem[Sawa 的 Steinhaus–Khintchine 不等式][
对任意有限复数族 $a$，
$ (sqrt(pi) / 2) norm(a)_2 <= cal(S)_1(a) <= norm(a)_2 $，
且常数 $sqrt(pi) / 2$ 最优：$ lim_(n -> infinity) bb(E) abs(n^(-1/2) sum_(j=1)^n z_j) = sqrt(pi) / 2 $，其中 $z_j$ 独立且均匀分布于单位圆周。
]

#proof[
下界由 Bessel 积分公式与交错级数估计得到，上界由二阶矩的 Parseval 等式与矩的单调性得到，最优性则由坐标趋于均匀时的渐近计算给出。
]

型与余型方面，$ell^r$（$1 <= r <= 2$）具有型 $r$ 且常数为 $1$，$2 <= r < infinity$ 时具有余型 $r$，而 $ell_infinity$ 没有有限余型；具有型 $p$ 的空间，其对偶具有共轭指数的余型。Maurey–Pisier 型嵌入随之成立：$1 < p < 2$ 而 $X$ 不具有型 $p$ 时，$ell_p^N$ 可有限表示于 $X$；$X$ 没有有限余型时，$ell_infinity^N$ 可有限表示于 $X$。余型 $q$ 还推出恒等算子是 $(q, 1)$-求和的，而 $ell_p$ 到 $ell_infinity$ 的有限分解给出相反的下界。

其余结果包括：球面上 Lipschitz 函数的 Milman 集中定理；Mazur 扰动引理及其在有限维分解提取中的应用；$c_0$ 与 $ell_p$（$1 <= p < infinity$）的局部极小性；以及可策略复现的无条件收缩基具有因子分解性质。

== Banach 空间的泛性与局部分岔理论

设 $Lambda$ 为参数空间，$E$ 与 $Y$ 为赋范空间，$F : Lambda times E -> Y$ 为连续映射。方程 $F(mu, x) = 0$ 的解集随参数变化是分岔理论的研究对象；为区分平凡解与非平凡解，先固定一条参考解曲线。

#definition[解分支与分岔点][设 $gamma : Lambda -> E$ 满足 $F(mu, gamma(mu)) = 0$ 对一切 $mu$ 成立，称 $gamma$ 为 $F$ 的一条解分支；当 $gamma = 0$ 时称为平凡分支。参数值 $mu_0$ 称为沿 $gamma$ 的分岔点，如果 $F(mu_0, gamma(mu_0)) = 0$，且 $(mu_0, gamma(mu_0))$ 属于集合
$ lr(\{ (mu, x) | F(mu, x) = 0 and x != gamma(mu) \}) $
的闭包。]

隐函数定理给出分岔的基本障碍：若 $F$ 在 $(mu_0, gamma(mu_0))$ 处严格 Fréchet 可微且导数为线性同构，则 $mu_0$ 不是分岔点。故导数为 Fredholm 指标零算子时，核非零是分岔的必要条件；Krasnosel'skii 条件给出紧算子情形的谱必要条件。

对标量未知量，Hadamard 差商把平凡因子分离出来。设 $f : bb(R) times bb(R) -> G$ 取值于完备赋范空间 $G$，令
$ B(mu, u) = integral_0^1 partial_y f(mu, t u) dif t. $

#lemma[Hadamard 差商分解][设 $f(mu, 0) = 0$，且 $f$ 在含线段 ${mu} times (0, u)$ 的开集上为 $C^k$。则 $B$ 为 $C^k$，并且
$ f(mu, u) = u B(mu, u), quad f(mu, u) = 0 arrow.l.r.double u = 0 or B(mu, u) = 0. $]

#proof[沿射线 $y = t u$（$0 <= t <= 1$）积分微积分基本定理即得分解；$B$ 的 $C^k$ 正则性由含参数积分的求导法则得到。]

这一分解给出标量正规形：除去平凡因子后，$B(mu, u) = 0$ 在 $partial_u B(mu_0, 0) != 0$ 时由隐函数定理给出 $C^k$ 的鞍结分支，稳定性随 $u$ 的符号交换；在 $partial_mu B(mu_0, 0) != 0$ 时给出跨临界分支；若 $f$ 关于 $u$ 为奇函数，则 $B$ 为偶函数，二次项消失，得到具有一分为三重数结构的叉式分支。

一般情形由 Lyapunov–Schmidt 约化化为核空间上的有限维问题。

#theorem[Lyapunov–Schmidt 约化][设 $F$ 在开集 $Omega$ 上为 $C^n$（$n >= 1$），$F(mu_0, x_0) = 0$，记 $L_0 = D_x F(mu_0, x_0)$，并取拓扑直和分解 $E = op("ker") L_0 plus.o E_1$ 与 $Y = Y_0 plus.o op("ran") L_0$。则存在开邻域 $U$、$V$ 以及 $C^n$ 映射 $psi : Lambda times op("ker") L_0 -> E_1$ 与 $Phi : Lambda times op("ker") L_0 -> Y_0$，使得对 $(mu, u) in U$、$w in V$ 有
$ F(mu, x_0 + u + w) = 0 arrow.l.r.double w = psi(mu, u) and Phi(mu, u) = 0. $]

#proof[把 $x = x_0 + u + w$ 代入方程并投影到 $op("ran") L_0$，所得值域方程在原点处对 $w$ 的导数是 $L_0$ 在 $E_1$ 上的限制，为线性同构，故由隐函数定理唯一解出 $w = psi(mu, u)$；代回后投影到 $Y_0$ 即得约化映射 $Phi$。]

当 $L_0$ 为 Fredholm 算子时这种分解总存在，指标为核与 $Y_0$ 的维数之差。沿平凡分支有 $D psi(mu_0, 0) = 0$，且 $F$ 与 $Phi$ 在 $(mu_0, 0)$ 处的分岔性等价。

#theorem[Crandall–Rabinowitz 简单特征值定理][设 $E$、$Y$ 为实 Banach 空间，$F in C^(k+1)(U, Y)$（$k >= 1$），$F(mu, 0) = 0$ 在 $mu_0$ 附近成立。若 $L_0 = D_x F(mu_0, 0)$ 的核为 $bb(R) v_0$（$v_0 != 0$），值域闭且余维数为 $1$，又 $L_1 v_0 = partial_mu D_x F(mu_0, 0) v_0$ 不属于 $op("ran") L_0$，则对 $bb(R) v_0$ 的任一闭补空间 $Z$，存在 $C^k$ 曲线 $mu = mu(s)$ 与 $x(s) = s v_0 + s z(s)$，其中 $z(s) in Z$，使得 $mu(0) = mu_0$、$z(0) = 0$ 且 $F(mu(s), x(s)) = 0$；$s = 0$ 附近的非平凡解均由该分支给出，特别地 $mu_0$ 是分岔点。]

#proof[由 Hahn–Banach 定理取 $ell_0 in Y^*$ 使 $op("ker") ell_0 = op("ran") L_0$ 且 $ell_0(L_1 v_0) = 1$，作秩一 Lyapunov–Schmidt 分解，得到标量约化函数 $f(mu, s) = ell_0 (F(mu, s v_0 + psi(mu, s v_0)))$。此时 $L_0$ 为指标零的 Fredholm 算子，且 $partial_mu partial_s f(mu_0, 0) = 1$；对 $f$ 作 Hadamard 差商分解并用隐函数定理即得参数曲线，再由 $psi$ 的差商恢复 $z$。]

分支的一阶与二阶射影可显式写出：
$ mu'(0) = - frac(ell_0 (D^2_(x,x) F(mu_0, 0)(v_0, v_0)), 2 ell_0 (L_1 v_0)). $
当 $D^2_(x,x) F(mu_0, 0)(v_0, v_0)$ 不属于 $op("ran") L_0$ 时有 $mu'(0) != 0$，分支可局部反转为参数的函数；当它属于值域时，存在唯一的二次修正 $w_2 in Z$ 满足 $L_0 w_2 + D^2_(x,x) F(mu_0, 0)(v_0, v_0) = 0$，此时 $x''(0) = w_2$，而 $mu''(0)$ 给出叉式分支的曲率。若 $F$ 关于 $x$ 为奇函数，则二次修正消失，$mu$ 与 $z$ 为偶函数，$x$ 为奇函数。若 $F$ 在 $(mu_0, 0)$ 处实解析，则 $psi$、$Phi$、约化函数以及上述各条曲线均为实解析的。

余维数二的情形以尖点正规形 $f_(h,r)(w) = h + r w - w^3$ 为代表，它是势 $V_(h,r)(w) = w^4/4 - r w^2/2 - h w$ 的平衡方程，平衡态由判别式 $Delta(h, r) = 4 r^3 - 27 h^2$ 分类：$Delta < 0$ 时有唯一实平衡点，且为势的严格全局极小；$Delta > 0$ 时有三个实平衡点 $w_1 < w_2 < w_3$，稳定性交替，势在 $w_1$、$w_3$ 处取局部极小；$Delta = 0$ 且 $r > 0$ 时出现一个二重平衡点与一个简单稳定平衡点；$Delta = 0$ 且 $r <= 0$ 时只有原点。一般三次方程经 Tschirnhaus 平移化为这一标准形；尖点奇点条件 $F = partial_x F = partial_x^2 F = 0$、$partial_x^3 F != 0$ 连同参数横截性保证局部折叠轨迹由一条 $C^2$ 曲线参数化。

与分岔理论相对的另一主题是 Banach 空间的泛性。

#theorem[Banach–Mazur 泛性定理][设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。每个可分 Banach 空间 $E$ 都线性等距同构于 $ell^1(bb(N), bb(K))$ 对某个闭子空间的商；等价地，存在压缩的连续线性满射 $q : ell^1(bb(N), bb(K)) -> E$。每个可分赋范空间 $E$ 线性等距地嵌入 $C(I, bb(K))$，其中 $I$ 为闭单位区间；若 $E$ 完备，则其像为闭子空间。]

#proof[取 $E$ 的稠密序列，令 $q(a) = sum_n a_n x_n$，则 $q$ 压缩且连续，满射性由开映射定理得到。第二个结论先将 $E$ 等距嵌入 Cantor 集上的连续函数空间，再用仿射插值把 Cantor 集上的连续函数线性等距地延拓到闭单位区间。]

记 $cal(D)_0^bb(K)$ 为 $c_0(bb(N), bb(K))$ 的闭子空间的对偶所成的族。称赋范空间 $E$ 对该族可补泛，如果每个 $X in cal(D)_0^bb(K)$ 都能可补地嵌入 $E$，即存在连续线性嵌入 $J$ 与连续投影 $P$ 使 $P J = op("id")_X$。

#proposition[可补泛性的障碍与尖锐性][任何自反赋范空间都不是可补泛的，特别地 $ell^2(bb(N), bb(K))$ 与 $bb(K)$ 本身都不是。反之，对所有闭子空间 $X$ 取 $X^*$ 的 $ell^1$-直和，得到一个可补泛的 Banach 空间，但它不可分。]

可补嵌入对限制标量封闭，自反性沿可补子空间遗传。在可数离散指标集上，$c_0$-直和的对偶等距同构于 $ell^1$-直和，商空间的对偶等距同构于零化子，其单位球逐坐标弱\*列紧。

作为构造性工具，显式给出的 $12 times 12$ Paley 型 Hadamard 矩阵与 $2^m times 2^m$ Walsh–Hadamard 矩阵的 Kronecker 积是阶 $12 dot 2^m$ 的 Hadamard 矩阵，其元素属于 $lr(\{ plus.minus 1 \})$ 且任意两行、两列正交；Hoeffding 的指数矩界与并合界则给出有限符号选择的确定性存在。

== 正定序列、傅里叶反演与 Bochner 空间中的紧性

#definition[正定序列与主 Toeplitz 矩阵][设 $phi : bb(Z) -> bb(C)$ 为双侧复序列。对 $N in bb(N)$，称
$ T_N (phi) = lr(( phi(j-k) ))_(j,k<N) $
为 $phi$ 的 $N$ 阶主 Toeplitz 矩阵。若对任意 $N$ 与 $v in bb(C)^N$ 都有
$ sum_(j,k<N) overline(v_j) phi(j-k) v_k >= 0 , $
则称 $phi$ 在 $bb(Z)$ 上正定；这等价于每个 $T_N(phi)$ 半正定。]

圆周 $bb(T)$ 上有限 Borel 测度 $mu$ 的 Herglotz 变换
$ H_mu (w) = integral_(bb(T)) frac(z+w, z-w) dif mu (z) $
在单位圆盘内全纯，其实部为 Poisson 核的积分
$ op("Re") H_mu (w) = integral_(bb(T)) frac(1 - abs(w)^2, abs(z-w)^2) dif mu (z) , $
其幂级数系数由 $mu$ 的整数矩给出。

#theorem[Herglotz 表示定理与 Carathéodory–Toeplitz 定理][
（1）序列 $phi$ 正定当且仅当存在 $bb(T)$ 上唯一的有限 Borel 测度 $mu$，使 $phi(n) = integral z^n dif mu(z)$ 对一切 $n in bb(Z)$ 成立；当 $phi(0) = 1$ 时 $mu$ 为概率测度。\
（2）设 $c : bb(N) -> bb(C)$，$tilde(c)$ 为其 Carathéodory Hermite 延拓，即 $tilde(c)(0) = 2 op("Re") c_0$、$tilde(c)(n) = overline(c_n)$、$tilde(c)(-n) = c_n$。则下列条件等价：$tilde(c)$ 正定；存在 $bb(T)$ 上表示 $tilde(c)$ 的有限 Borel 测度；幂级数 $sum_(n>=0) c_n w^n$ 在单位圆盘内收敛且实部非负。]

#proof[有限维矩问题给出相容的有限测度族，紧性与弱极限给出表示测度；三角多项式在圆周上稠密，故整数矩或 Herglotz 变换相同的两个有限测度必相等。将 Herglotz 变换展开为幂级数并比较系数，即得（2）中各项的等价性。]

例如 $phi(n) = r^(abs(n))$（$0 <= r < 1$）正定；而 $phi(n) = 2^(abs(n))$ 的二阶主矩阵 $mat(delim: "(", 1, 2; 2, 1)$ 不是半正定的，可见 Hermite 对称性与原点处的严格正性并不足以保证正定性。

反演理论始于特征函数 $hat(mu)(t) = integral e^(i t x) dif mu(x)$。对 $a<b$ 与 $T>0$ 置
$ psi_(a,b)(t) = integral_a^b e^(- i t u) dif u , quad I_T (mu; a,b) = frac(1, 2 pi) integral_(-T)^T psi_(a,b)(t) hat(mu)(t) dif t . $

#theorem[Lévy 傅里叶–Stieltjes 反演定理][设 $mu$ 为 $bb(R)$ 上有限 Borel 测度，$a<b$。则当 $T -> infinity$ 时
$ I_T (mu; a,b) -> mu((a,b)) + frac(1,2) mu({a}) + frac(1,2) mu({b}) . $
若 $hat(mu)$ 在 $bb(R)$ 上可积，则 $mu$ 无原子，且
$ mu((a,b]) = frac(1, 2 pi) integral_(bb(R)) psi_(a,b)(t) hat(mu)(t) dif t , $
此时右端是绝对收敛的积分。]

#proof[由 Fubini 定理，$I_T (mu;a,b) = integral K_T (x) dif mu(x)$，其中 $K_T (x) = pi^(-1) integral_(T(x-b))^(T(x-a)) "sinc" v dif v$。Dirichlet 积分的一致有界性与 $K_T$ 逐点收敛到带半权端点的区间示性函数，使控制收敛定理适用。]

令左端点趋于负无穷，即得 Gil-Pelaez 反演：概率测度 $mu$ 的分布函数为
$ F_mu (x) = frac(1,2) + frac(1, pi) integral_0^infinity op("Im")(e^(- i omega x) hat(mu)(omega)) / omega dif omega , $
在 $x$ 处的原子只计一半权重。对两个无原子概率测度之差应用同一公式，若 $norm(hat(mu)(t) - hat(nu)(t)) / t$ 在 $(0,infinity)$ 上可积，则
$ op("sup")_x abs(F_mu (x) - F_nu (x)) <= frac(1, pi) integral_0^infinity norm(hat(mu)(t) - hat(nu)(t)) / t dif t . $

把频率窗口换成对称区间并作调制平均
$ A_T (mu; x_0) = frac(1, 2T) integral_(-T)^T e^(- i t x_0) hat(mu)(t) dif t , $
则 $A_T$ 等于扩张 sinc 核的空间积分，故 $A_T (mu;x_0) -> mu({x_0})$。记 $mu^*$ 为 $mu$ 与其反射测度的卷积。

#theorem[Wiener 原子质量定理][设 $mu$ 为 $bb(R)$ 上有限 Borel 测度。则 $mu^*$ 在原点处的质量为 $sum_x mu({x})^2$，并且
$ frac(1, 2T) integral_(-T)^T norm(hat(mu)(t))^2 dif t -> sum_x mu({x})^2 quad (T -> infinity) . $
特别地，$mu$ 无原子当且仅当左端的二次平均趋于 $0$。]

#proof[对 $mu^*$ 在原点处应用点质量恢复公式，并用 $hat(mu^*) = abs(hat(mu))^2$。]

在 $L^2$ 层面，有限测度 $mu$ 的特征函数属于 $L^2(bb(R))$ 当且仅当 $mu$ 关于 Lebesgue 测度绝对连续且密度 $f$ 属于 $L^2(bb(R))$；此时
$ integral abs(f(x))^2 dif x = frac(1, 2 pi) integral abs(hat(mu)(xi))^2 dif xi . $
特别地，$norm(hat(mu)(xi)) <= C (1 + abs(xi))^(-M)$（$M > 1/2$）蕴含这一结论。

在 $d$ 维实内积空间 $E$ 上，谱密度变换与协方差变换逐元定义。

#theorem[Cramér 谱密度定理][设 $C : E -> M_n (bb(C))$ 逐元连续且逐元可积。则 $C$ 是矩阵值正定核，即对任意有限组 $s_k in E$ 与 $a_k in bb(C)^n$ 有
$ sum_(k,l) lr(chevron.l a_k, C(s_k - s_l) a_l chevron.r) >= 0 , $
当且仅当存在逐元可积、几乎处处半正定的矩阵值函数 $f$，使
$ C(h) = integral_E e^(i lr(chevron.l omega, h chevron.r)) f(omega) dif omega . $
此时 $f$ 由
$ f(omega) = frac(1, (2 pi)^d) integral_E e^(- i lr(chevron.l omega, h chevron.r)) C(h) dif h $
唯一确定。]

#proof[充分性由逐元积分得到；必要性对每个矩阵元应用标量的傅里叶反演与唯一性，再由正定核的逐元性质推出密度几乎处处半正定。]

一维情形中，三角帐篷核 $Lambda_a (t) = max(0, 1 - abs(t)/a)$ 正定。由二进帐篷函数的凸组合逼近可得 Pólya 判据：偶函数 $f$ 若在 $[0,infinity)$ 上凸、非负、有界且在 $0$ 处连续，则连续且正定，因而是某个唯一有限测度的特征函数；对称 $alpha$-稳定分布（$0 < alpha <= 1$）的特征函数即属此列。

在局部紧 Hausdorff 交换群 $G$ 上，连续特征标分离点，故有限 Borel 测度由其 Fourier–Stieltjes 变换唯一确定；该变换对卷积相乘，并可经 Jordan 分解线性延拓到有限符号测度。在实内积空间 $E$ 上，沿方向 $v$ 的边缘测度 $pi_v (mu)$ 满足 $hat(pi_v (mu))(s) = hat(mu)(s v)$，于是 Cramér–Wold 定理断言：完备可分 Borel 实内积空间上两个有限 Borel 测度相等，当且仅当沿每个方向的一维边缘测度都相等。逐射线正定却不足以推出联合正定：$bb(R)^3$ 上的 $Psi(x) = max(0, 1 - sum_i abs(x_i))$ 的每个一维切片都正定，但取七个点与权 $-2,1,1,1,1,1,1$ 所得的二次型为负。

紧性部分以规范锥为框架。设 $B$ 为实赋范空间，$X subset B$ 为对非负数乘封闭的锥，配有非负正齐次的规范 $p$。若 $lr(\{ x in X | p(x) <= 1 \})$ 的闭包紧，则称 $X$ 紧规范；此时 $norm(x) <= C p(x)$。由单射线性算子诱导的锥紧规范，当且仅当该算子为紧算子。

#theorem[Kolmogorov–Riesz–Aubin–Simon 紧性判据][设 $E$ 为有限维实赋范空间，$mu$ 为其加法 Haar 测度，$B$ 为实 Banach 空间，$1 <= p < infinity$。子集 $F subset L^p (E, mu; B)$ 全有界，当且仅当 $F$ 有界、$L^p$-等度消失（球外的 $L^p$ 质量在 $F$ 上一致趋于零）且 $L^p$-等度连续（平移在 $F$ 上一致趋于零）。]

#proof[必要性由连续映射保持全有界得到。充分性先截断到有界可测集，再以平移平均逼近，最后由 Bochner 积分值的全有界性与度量逼近引理拼出有限 $epsilon$-网。]

若 $F$ 的成员几乎处处取值于紧规范锥 $X$ 且规范范数一致有界，则全有界；结合 Rellich–Kondrachov 嵌入，这给出 $W_0^(1,2)(0,1) arrow.r.hook L^2(0,1)$ 这一无限维例子。相容嵌入的 Ehrling 型不等式给出 $norm(iota_B x) <= eta p(x) + c norm(iota_Y x)$，其中 $eta > 0$ 任意。在 $(0,T)$ 上，有界且区间 $L^p$-等度连续的族经零延拓后仍全直线等度连续，有界性不可省略；同一区间上由 $L^infinity$ 控制可得尖锐的 $L^2$ 估计，并推出逐点、$L^infinity$ 与 $L^2$ 三种形式的 Bochner 时间型 Poincaré 不等式。

== 布尔函数的 Walsh–Fourier 分析与超压缩性

设 $G$ 为有限 $bb(F)_2$-向量空间，$G^*$ 为其对偶群，$sigma : bb(F)_2 -> \{1, -1\}$ 为加法符号特征，即 $sigma(0) = 1$、$sigma(1) = -1$。对实值函数 $f : G -> bb(R)$，其 Walsh–Fourier 系数为
$ hat(f)(gamma) = frac(1, abs(G)) sum_(x in G) f(x) sigma(gamma(x)), quad gamma in G^*. $
非平凡特征在 $G$ 上之和为零，由此得到反演公式 $f(x) = sum_(gamma in G^*) hat(f)(gamma) sigma(gamma(x))$ 以及相应的 Plancherel 恒等式。谱范数（亦称 Wiener 代数范数）定义为 $norm(f)_(A) = sum_(gamma in G^*) abs(hat(f)(gamma))$；由反演公式立即得到逐点估计 $abs(f(x)) <= norm(f)_(A)$。线性子空间与加法子群在此一一对应，向子空间 $V$ 中添加一个向量 $x$ 所得到的集合是 $V union (x + V)$，而 $abs(G) = 2^(op("rank")_(bb(F)_2) G)$。

#definition[带符号的子空间分解][设 $f : G -> bb(R)$。若存在线性子空间 $V_1, dots, V_L$ 与符号 $epsilon_1, dots, epsilon_L in \{1, -1\}$，使
$ f = sum_(i = 1)^L epsilon_i 1_(V_i), $
其中 $1_(V_i)$ 是 $V_i$ 的指示函数，则称 $f$ 具有长度 $L$ 的带符号子空间分解。仿射陪集 $x + V$ 的指示函数是两个线性子空间指示函数之差。]

#theorem[Shpilka–Tal–Volk 定理][存在绝对常数 $C > 0$，使有限 $bb(F)_2$-向量空间 $G$ 上每个取值于 $\{0, 1\}$ 且满足 $norm(f)_(A) <= M$ 的函数 $f$ 都具有带符号子空间分解，其长度只依赖于 $M$ 与 $C$；分解长度亦可给出显式常数。]
#proof[反复使用添加一个向量所生成的子空间结构，并以谱范数控制所需子空间的个数；技术细节从略。]

两点 $L^p$ 泛函 $Psi_p(u, v) = lr((frac(abs(u)^p + abs(v)^p, 2)))^(1/p)$ 关于指数单调，满足 $p >= 1$ 时的三角不等式以及共轭指数下的 Hölder 不等式。布尔超立方体上仅依赖一个坐标的仿射函数 $x mapsto a + b chi_(i_0)(x)$ 的 $L^p$ 范数恰为 $Psi_p(a + b, a - b)$，故两点情形是超立方体超压缩性的基本构件。

#theorem[两点 Bonami–Beckner 不等式][设 $1 < p <= 2$ 且 $abs(rho) <= sqrt(p - 1)$。则对一切 $a, b in bb(R)$ 有
$ Psi_2(a + rho b, a - rho b) <= Psi_p(a + b, a - b). $
其 $q$ 次幂形式可直接用于乘积超立方体上的张量化。]
#proof[归结为标量不等式 $(1 + (p - 1) t^2)^(p / 2) <= ((1 + t)^p + (1 - t)^p) / 2$（$0 <= t <= 1$），后者由该区间上二阶导数的单调性得到。]

相关的参数是锐的：由展开 $Psi_s(1 + delta, 1 - delta) = 1 + frac(s - 1, 2) delta^2 + o(delta^2)$（$s > 1$，$delta -> 0$）可知，若 $1 < p <= 2 <= q$ 且 $abs(rho) > sqrt(frac(p - 1, q - 1))$，则存在 $delta > 0$ 使 $Psi_q(1 + rho delta, 1 - rho delta) > Psi_p(1 + delta, 1 - delta)$，即两点超压缩不等式在临界相关之上失效。

#theorem[次二次齐次 Walsh 混沌的矩界][设 $h$ 为布尔超立方体上次数为 $d$ 的齐次 Walsh 多项式，$0 < p <= q <= 2$。则
$ norm(h)_(q) <= op("exp")(lr((frac(1, p) - frac(1, q)) d)) norm(h)_(p). $
特别地，二次齐次时 $norm(h)_(2) <= e norm(h)_(1)$。]

实值与复值情形均成立；该估计在去掉齐次性时失效，顶点指示函数即为例证。又因 $p mapsto norm(f)_(p)$ 在 $(0, infinity)$ 上连续，上述矩界可在指数上作极限过渡。

#theorem[次指数型离散 Bohnenblust–Hille 界][存在普适常数 $kappa > 0$，使对任意有限指标集、任意 $d >= 1$ 以及超立方体上任意次数不超过 $d$ 的实值函数 $f$，其 $d$ 次齐次层的 Fourier 系数满足
$ sum_(abs(S) = d) abs(hat(f)(S)) <= op("exp")(kappa sqrt(d op("log") d)) norm(f)_(infinity). $
此处无需假设 $d$ 不超过坐标个数；$d = 1$ 时等号成立，且 $kappa$ 不能取非正数。]

对固定的层数 $ell$，同一方法给出 $sum_(abs(S) = ell) abs(hat(f)(S))$ 关于 $norm(f^(= ell))_(infinity)$ 的增长界，其常数可用一个 Chebyshev 系数表示。

#theorem[Ellis–Friedgut–Pilpel 定理][设 $alpha$ 为有限非空集。置换群 $S_alpha$ 上取值于 $\{0, 1\}$ 的坐标指示函数的线性组合必为置换独裁者。]
#proof[两个不同的点取值陪集不交，当且仅当它们共行或共列；比较线性组合在各陪集上的取值，即可确定它只依赖于一个点值或一个逆像。]

这里的坐标指示函数为 $x_(i j)(pi) = 1_(pi(i) = j)$，置换独裁者指取值于 $\{0, 1\}$ 且只依赖于某个 $pi(i)$ 或某个 $pi^(-1)(j)$ 的函数。对称群上的 Kindler–Safra 低次稳定性猜想断言：满足 $bb(E)[f] >= 1/3$ 的布尔函数若在 $L^2$ 中接近次数不超过 $d$ 的函数，则它接近一个次数不超过 $d$ 的布尔函数。零次情形已无条件成立，常数可取 $C = 3$；二次情形不能照搬线性结论，例如 $S_4$ 上 $x_(0 0)(pi) x_(1 1)(pi)$ 是二次的 $\{0, 1\}$ 值函数却不是独裁者。

最后给出超立方体上的一个经典例子。取 $n_w = w 2^w$ 个坐标，分成 $2^w$ 个互不相交的部落，每族含 $w$ 个坐标；令 $T_w$ 在存在全为 $1$ 的部落时取 $-1$，否则取 $+1$。在均匀分布下 $bb(P)[T_w = 1] = (1 - 2^(-w))^(2^w) =: p_w$，其中 $1/4 <= p_w < 1/2$ 且 $w mapsto p_w$ 严格递增；于是 $bb(E)[T_w] = 2 p_w - 1$，$op("Var")(T_w) = 4 p_w (1 - p_w) >= 3/4$。每个坐标 $(r, c)$ 的影响有精确值 $2^(-(w - 1)) (1 - 2^(-w))^(2^w - 1)$，总影响为 $2 w (1 - 2^(-w))^(2^w - 1)$；特别地每个坐标的影响都严格为正，且最大坐标影响不超过 $frac(2, op("log") 2) frac(op("log") n_w, n_w)$，这说明 KKL 定理中最大坐标影响的量级是渐近锐的。此外 $T_w$ 既不是常数也不是带符号的独裁者，其 Walsh–Fourier 次数大于 $1$，并且不依赖于任何真子集坐标。

== 有界形变函数与边界邻域的几何

设 $Omega subset.eq bb(R)^n$ 为开集。矩阵空间 $bb(R)^(N times n)$ 赋予 Frobenius 范数，矩阵值向量测度的全变差由它诱导；转置保持全变差，对称化 $mu mapsto frac(1,2)(mu + mu^T)$ 不增大全变差，密度测度的全变差被密度的范数控制。记 $cal(D)(Omega, bb(R))$ 为光滑紧支检验函数空间。开集上对所有光滑检验函数积分为零的符号 Borel 测度必为零，故测度由检验函数上的取值唯一确定。

#definition[分布导数与 BV 空间][设 $u : bb(R)^n -> bb(R)^N$ 在 $Omega$ 上可积。若矩阵值向量测度 $D u$ 满足
$ integral_Omega u_k(x) partial_j phi(x) dif x = - integral_Omega phi(x) dif (D u)_(k j)(x) $
对一切 $phi in cal(D)(Omega, bb(R))$ 及一切 $k$、$j$ 成立，则称 $D u$ 为 $u$ 的分布导数，并称 $u in "BV"(Omega; bb(R)^N)$。]

用 $C^1$ 检验函数检验与用光滑检验函数检验等价。若 $u : bb(R)^n -> bb(R)^n$，且对称矩阵值测度 $E u$ 满足
$ integral_Omega lr(chevron.l u(x), "div" Phi(x) chevron.r) dif x = - integral_Omega lr(chevron.l Phi(x), dif E u(x) chevron.r) $
对一切对称的 $Phi in cal(D)(Omega, bb(R)^(n times n))$ 成立，则称 $E u$ 为 $u$ 的对称分布导数（应变测度），并称 $u in "BD"(Omega)$，范数取为 $norm(u)_("BD"(Omega)) = norm(u)_(L^1(Omega)) + abs(E u)(Omega)$。若 $u in "BV"(Omega; bb(R)^n)$，则 $E u$ 正是 $D u$ 的对称部分，于是 $u in "BD"(Omega)$，且 $E u$ 的全变差不超过 $D u$ 的全变差。

#definition[弱对称梯度、$"LD"$ 与总对称形变][设 $G : bb(R)^n -> bb(R)^(n times n)$ 局部可积且几乎处处对称。若对一切对称的 $Phi in cal(D)(Omega, bb(R)^(n times n))$ 有
$ integral_Omega lr(chevron.l u, "div" Phi chevron.r) dif x = - integral_Omega lr(chevron.l G, Phi chevron.r) dif x, $
则称 $G$ 为 $u$ 的弱对称梯度，记作 $epsilon(u)$；这样的 $G$ 几乎处处唯一。若 $u$ 与 $epsilon(u)$ 均可积，则称 $u in "LD"(Omega)$，其范数为 $integral_Omega norm(u) dif x + integral_Omega norm(epsilon(u))_"HS" dif x$。$u$ 在 $Omega$ 上的总对称形变定义为
$ abs(E u)(Omega) = op("sup") lr(\{ integral_Omega lr(chevron.l u, "div" Phi chevron.r) dif x | Phi "对称且" norm(Phi)_"HS" <= 1 \}), $
而 $"BD"(Omega)$ 即满足 $u in L^1(Omega)$ 且 $abs(E u)(Omega) < infinity$ 的向量场。]

总对称形变关于 $L^1(Omega)$ 强收敛下半连续，其一致有界性在 $L^1$ 极限下保持。具有弱对称梯度 $G$ 的向量场满足 $abs(E u)(Omega) <= integral_Omega norm(G)_"HS" dif x$，因而 $"LD"(Omega) subset.eq "BD"(Omega)$；分量全变差之和亦控制总对称形变，故 $"BV"(Omega; bb(R)^n) subset.eq "BD"(Omega)$。若 $u$ 有弱 Fréchet 导数，则其对称部分即为弱对称梯度。例如平面单位圆盘上的刚性旋转 $x mapsto (-x_2, x_1)$ 的经典导数处处非零，而其弱对称梯度与总对称形变皆为零；恒等膨胀 $x mapsto x$ 的弱对称梯度为恒等算子，总对称形变严格为正。

#theorem[Riesz–Radon 等价与应变分解][对每个向量场 $u : bb(R)^n -> bb(R)^n$，$u$ 属于以检验张量定义的 $"BD"(Omega)$ 当且仅当它属于以对称分布导数定义的 $"BD"(Omega)$，且两种定义给出的总对称形变相同。此外 $E u$ 唯一分解为
$ E u = E^a u + E^s u, quad E^a u = cal(E)(u)(x) dif x, $
其中密度 $cal(E)(u) in L^1(Omega; "Symm"_n)$ 是 $E u$ 关于 Lebesgue 测度的 Radon–Nikodym 导数，而 $E^s u$ 与 Lebesgue 测度相互奇异。]
#proof[两种定义刻画同一个对偶配对：由向量值测度的 Riesz 表示，把 $u$ 与对称检验张量的配对化为对称矩阵值 Radon 测度，其全变差与检验张量上的上确界一致。分解则对每个矩阵元应用 Radon–Nikodym 定理后拼合。]

在 $"LD"(Omega)$ 上奇异部分恒为零，密度 $cal(E)(u)$ 几乎处处等于 $epsilon(u)$；紧支 $"LD"_0(Omega)$ 场的弱对称梯度均值为零。

#theorem[截断、零延拓与仿射变换][设 $u in "BD"(Omega)$。对光滑函数 $eta$ 有 $eta u in "BD"(Omega)$，且
$ E(eta u) = eta dif E u + (u dot.o nabla eta) dif x, $
其中 $a dot.o b = frac(1,2)(a times.o b + b times.o a)$ 满足 $norm(a dot.o b) <= norm(a) norm(b)$。若 $Omega_1 subset.eq Omega$ 为开集，则 $u$ 在 $Omega_1$ 上的零延拓仍属于 $"BD"(Omega)$。对 $x_0 in bb(R)^n$、$r > 0$ 令 $T(z) = x_0 + r z$，则复合 $u compose T$ 保持有界形变性，全变差按相应比例缩放。]
#proof[乘积法则来自检验函数方向导数的链式法则；零延拓是光滑截断在边界附近趋于零的极限；仿射情形对检验张量作变量替换，并比较两种定义下的全变差。]

转向边界。称非空有界开集 $Omega subset.eq bb(R)^N$（$N >= 1$）为 $C^2$ 区域，如果每个边界点附近都有局部 $C^2$ 边界展平微分同胚。该条件与有界 $C^(2,0)$ 区域等价，并蕴含 $C^(1,1)$ 区域；开球与有界开区间即为 $C^2$ 区域。$C^2$ 区域是正则开集，其闭包与边界都紧。记 $nu(x)$ 为 $C^1$ 区域边界上的内法向单位向量场，它连续、模长为一且与局部坐标的选取无关；开球 $B(c, R)$ 上有 $nu(x) = R^(-1)(c - x)$。到边界的距离沿趋近边界点的单位方向具有由内法向决定的爆破极限。

#theorem[边界领函数][设 $Omega subset.eq bb(R)^N$（$N >= 1$）为有界 $C^2$ 区域。存在领宽 $delta_0 > 0$、边界 $partial Omega$ 的开邻域 $W$（包含宽为 $delta_0$ 的边界带的闭包）以及 $C^2$ 函数 $d : W -> bb(R)$，它在 $Omega$ 内为负、在 $Omega$ 外为正、在 $partial Omega$ 上为零，并在边界附近刻画带符号距离。]
#proof[在每个边界点附近用 $C^2$ 展平坐标把边界写成图像，再以单位分解拼接局部函数；爆破极限给出法向与距离的一阶关系，保证所得函数的光滑性与符号条件。]

最后考虑对称矩阵空间 $"Symm"_n$ 上的泛函。对 $f : "Symm"_n -> bb(R)$ 与 $u_0 in "LD"(Omega)$，记 $cal(F)(w) = integral_Omega f(epsilon(w)(x)) dif x$，竞争类为 $u_0 + "LD"_0(Omega)$，其 Lebesgue–Serrin 松弛取 $cal(F)(w_k)$ 在 $L^1(Omega)$ 强收敛 $w_k -> u$ 时的下极限。

#theorem[松弛泛函的极小点与广义极小点][设 $u_0 in "LD"(Omega)$。向量场 $u in "BD"(Omega)$ 在 $"BD"(Omega)$ 上极小化松弛泛函，当且仅当 $u$ 是广义极小点，即存在竞争类中的序列在 $L^1(Omega)$ 中强收敛于 $u$，且其泛函值趋于松弛泛函在 $u$ 处的值。]
#proof[松弛泛函在 $L^1$ 强收敛下下半连续，故极小点可由竞争类中的逼近序列实现；反向由松弛的定义与下极限的取法得到。]

若 $Omega$ 有界且 $f$ 整体凸、线性增长，则由 Jensen 不等式，每个线性场 $x mapsto A_0 x$ 都是广义极小点，因而以其自身为边界数据时也是松弛泛函的 $"BD"$-极小点。由应变分解还可定义零过剩条件：对几乎处处的 $x$，以密度值为参数的零过剩条件成立。同一框架还给出局部 BMO 半范数与局部 Sobolev 空间。

== 一维有界变差函数的选取、分解与振荡积分

设 $(X, d)$ 为度量空间，$a <= b$ 为实数。对 $f : [a,b] -> X$，其总变差定义为
$ V(f; [a,b]) = sup sum_(i=1)^n d(f(t_i), f(t_(i-1))) $，
上确界取遍 $[a,b]$ 的一切分割 $a = t_0 <= t_1 <= dots <= t_n = b$；当 $V(f; [a,b]) < infinity$ 时，称 $f$ 在 $[a,b]$ 上有界变差。记 $cal(K)(X)$ 为 $X$ 中非空紧子集按 Hausdorff 距离 $d_H$ 构成的度量空间。

#definition[紧值集值映射的有界变差][
设 $F : [a,b] -> cal(K)(X)$。若 $F$ 作为 $cal(K)(X)$ 值映射满足
$ sup sum_(i=1)^n d_H(F(t_i), F(t_(i-1))) < infinity $，
则称 $F$ 为 $[a,b]$ 上的有界变差紧值集值映射。
]

#theorem[Belov–Chistyakov 正则选取定理][
设 $F$ 为 $[a,b]$ 上的有界变差紧值集值映射，$t_0 in [a,b]$，$x_0 in F(t_0)$。则存在 $f : [a,b] -> X$，使 $f(t) in F(t)$ 对一切 $t in [a,b]$ 成立，$f(t_0) = x_0$，且 $f$ 在 $[a,b]$ 上有界变差，其总变差由 $F$ 的总变差控制。
]

#proof[
在 $[a,b]$ 的加密分割上逐段选取：每一步在 $F$ 的纤维中取与前一取值距离不超过相应 Hausdorff 距离的元素，紧性保证这样的元素存在；所得折线选取的总变差由 $F$ 的变差控制，再取极限即得所需选取。
]

若 $F$ 是 $K$-Lipschitz 的，则可取到 $K$-Lipschitz 选取；若 $F$ 既连续又有界变差，则可取到连续的有界变差选取。单点值映射的选取唯一，且其总变差与 $F$ 的总变差相同。纤维的紧性不可省略：在 $[0,1]$ 上令 $F(0) = [0,1]$，$F(t) = (0,1]$（$t > 0$），则纤维间的 Hausdorff 距离一致有界，却不存在有界变差的选取。

#lemma[Du Bois–Reymond 振荡估计][
设 $g$ 在 $[a,b]$ 上有界变差，$h$ 在 $[a,b]$ 上区间可积，且对一切 $a <= u <= v <= b$ 有
$ abs(integral_u^v h(x) dif x) <= K $。则
$ abs(integral_a^b g(x) h(x) dif x) <= K (abs(g(a)) + V(g; [a,b])) $。
]

#proof[
取 $g$ 的 Jordan 分解并作 Abel 分部求和，把积分化为关于原函数 $H(x) = integral_a^x h$ 的积分；$H$ 在任意子区间上的增量被 $K$ 控制，逐项估计后对分割取极限即得所述界。
]

取 $h(x) = cos(omega x)$（$omega != 0$）得
$ abs(integral_a^b g(x) cos(omega x) dif x) <= (abs(g(a)) + V(g; [a,b])) (2 / abs(omega)) $；
若 $g$ 绝对连续且 $g'$ 在 $(a,b)$ 上有界变差，则分部积分给出 $O(abs(omega)^(-1)) + O(abs(omega)^(-2))$ 的界。仅有界性不足以保证衰减，因为 $integral_0^(2 pi) cos^2(n x) dif x = pi$ 对一切 $n >= 1$ 成立。

另一类变差估计来自符号分解。设 $f$ 在 $[a,b]$ 上连续且 $abs(f) <= M$，在 $(a,b)$ 上可微，$f'(t) = w(t) P(t)$，其中 $w >= 0$，$P$ 为次数不超过 $d$ 的实多项式，则
$ integral_a^b abs(f'(t)) dif t <= 2 (d + 1) M $，
从而 $V(f; [a,b]) <= 2 (d+1) M$；在 $[a, infinity)$ 与 $bb(R)$ 上的对应结论同样成立。常数是最优的：$f(t) = 4 t^3 - 3 t$ 在 $[-1,1]$ 上取到等号。

#theorem[有界 Lipschitz 区域上 BV 函数的嵌入与紧性][
设 $Omega subset.eq bb(R) times E$ 为 $n$ 维有界 Lipschitz 区域，$E$ 为有限维实内积空间。若 $1 / p + 1 / n = 1$，则包含
$ "BV"(Omega) arrow.r.hook L^p(Omega) $
为连续线性映射，而包含 $"BV"(Omega) arrow.r.hook L^1(Omega)$ 为紧算子；更一般地，对满足 $1 <= q < infinity$ 与 $1 < 1 / q + 1 / n$ 的 $q$，包含 $"BV"(Omega) arrow.r.hook L^q(Omega)$ 是紧的。
]

#proof[
先用 $"W"^(1,1)(Omega)$ 中的函数在 $L^1$ 中严格逼近 BV 函数，并使弱梯度的 $L^1$ 范数收敛到总变差；Lipschitz 区域的边界为零测集，故零延拓保持所需的可积性，随后套用 Sobolev 嵌入与 Rellich–Kondrachov 紧性。
]

在有界连通的 Lipschitz 区域上还有 Poincaré–Wirtinger 型估计：对任一正测度子集 $S subset.eq Omega$，存在 $C >= 0$ 使
$ integral_Omega abs(u(x) - frac(1, mu(S)) integral_S u(y) dif y) dif x <= C abs(D u)(Omega) $；
并且 $abs(D u)(Omega) = 0$ 当且仅当 $u$ 几乎处处为常数。BV 空间在等距坐标变换下等距同构。

#theorem[截断变差测度的余面积分解][
设 $Omega$ 为有限维实内积空间 $E$ 中的开集，$u$ 在 $Omega$ 上局部可积且变差测度局部有限。对每个 $t in bb(R)$ 与可测集 $s subset.eq Omega$，
$ abs(D max(u,t))(s) = integral_(xi > t) abs(D 1_(u > xi))(s) dif xi $，
且作为测度有 $abs(D max(u,t)) + abs(D min(u,t)) = abs(D u)$。若 $t_1 <= t_2$，则
$ abs(D max(min(u,t_2), t_1)) + abs(D max(u,t_2)) = abs(D max(u,t_1)) $。
]

#proof[
由余面积公式把变差测度写成水平集指示函数的变差测度的叠加；截断只截去相应的水平集，故上、下截断的贡献恰好互补，对能带截断再作差即得所述恒等式。
]

截断后的变差测度关于阈值 $t$ 反单调，其绝对连续部分与奇异部分满足相应的可加性，Radon–Nikodym 导数亦然。Stampacchia 定理断言：$u$ 的绝对连续导数密度在水平集 $lr(\{ u = t \})$ 上几乎处处为零。约化边界总是包含于本质边界，且密度为 $1$ 的点不属于任何与之不交集合的约化边界。

#theorem[一维 BV 函数的精细结构与三部分分解][
设 $a < b$，$u in "BV"(a,b)$。则 $u$ 有右连续的有界变差代表元，其一侧近似极限在每点存在；记 $[u](x) = u(x+) - u(x-)$。符号导数测度 $D u = sigma_u abs(D u)$ 的原子恰为跳跃，即 $(D u)(lr(\{x\})) = [u](x)$；跳跃集 $J_u$ 至多可数且 $sum_(x in J_u) abs([u](x)) < infinity$。进一步，右连续代表元可写成
$ u = u_a + u_j + u_c $，
其中 $u_a$ 绝对连续，$u_j$ 为纯跳跃函数，$u_c$ 为连续的奇异部分。
]

#proof[
一维时变差测度的原子与近似跳跃一一对应，其 Lebesgue 分解给出绝对连续部分与连续奇异部分；按跳跃集累计跳跃所得的级数因跳跃绝对值可和而收敛，由此得到纯跳跃部分。
]

例如在 $(0,1)$ 上 $u(x) = x + 1_([1/2, infinity))(x) + C(x)$（$C$ 为 Cantor 函数）同时具有非零的绝对连续部分、跳跃部分与奇异连续部分。又如 $w(x) = 1_((0,1))(x) (x+1)$ 的总变差为 $4$，其绝对连续部分质量为 $1$、奇异部分质量为 $3$；在 $t=1$ 处作下截断后绝对连续部分不变而奇异部分降为 $1$。

周期化与网格平均值亦属此类变差论证。若 $psi$ 连续且紧支，$eta > 0$，则
$ integral_(bb(R)) psi(x) dif x = integral_0^eta sum_(k in bb(Z)) psi(x + k eta) dif x $，
并且存在 $x_0 in [0, eta]$ 使 $integral_(bb(R)) psi = eta sum_(k in bb(Z)) psi(x_0 + k eta)$。Braides 的测度论上确界引理则把开区间上由单调超可加函数给出的积分控制推广到任意开集。

平面情形：若 $Omega subset.eq bb(R)^2$ 为面积与周长均有限的开连通集，则 $Omega$ 有界且 $2 "diam"(Omega) <= P(Omega)$，而其凸包内部的周长不超过 $P(Omega)$。一维时，测度有限且为正的开集周长至少为 $2$，其约化边界至少含两点。

== 有界变差函数空间：选择定理、本质变差与齐次嵌入

设 $alpha$ 为线性有序集，$s subset alpha$。函数 $f : alpha -> E$ 在 $s$ 上的变差记作 $V_s(f)$，即沿 $s$ 中有限递增点列的差值范数之和的上确界；记 $norm(f)_("sup") = "sup"_(x in alpha) norm(f(x))$。

#definition[逐点有界变差空间][设 $E$ 为实赋范空间。$"BV"(alpha, E)$ 是由在 $alpha$ 上全变差有限的函数 $f : alpha -> E$ 组成的向量空间，其范数定义为 $norm(f) = norm(f)_("sup") + V_alpha(f)$。]

由估计 $norm(f(x)) <= norm(f(x_0)) + V_alpha(f)$，变差有界的函数逐点范数有界。

#theorem[][若 $E$ 完备，则 $"BV"(alpha, E)$ 完备。逐点求值 $f |-> f(x)$ 是范数不超过 $1$ 的连续线性映射，常值嵌入 $E -> "BV"(alpha, E)$ 亦然；沿单调映射的预复合给出范数不超过 $1$ 的反向连续线性映射，后复合的范数不超过算子范数，线性等距同构诱导线性等距同构。]

#proof[由基本估计，范数柯西列逐点收敛；全变差对逐点收敛下半连续，差函数变差的一致小性保证极限变差有限且范数差趋于零。函子性由变差的单调性与次可加性得到。]



#theorem[Wiener–BV 逆元刻画][设 $A$ 为赋范环。逐点乘法使 $"BV"(alpha, A)$ 成为赋范环，并满足 $norm(f g) <= norm(f) norm(g)$。元素 $f$ 可逆当且仅当存在逐点可逆族 $u : alpha -> A^times$ 满足 $u(x) = f(x)$ 且 $norm(u(x)^(-1))$ 一致有界；若其上界为 $M$，则 $norm(f^(-1)) <= M + M^2 V_alpha(f)$。若 $A$ 完备且为实代数，则 $"BV"(alpha, A)$ 是 Banach 代数。]


#proof[关键是变差的 Leibniz 型估计 $V_s(f g) <= norm(f)_("sup") V_s(g) + norm(g)_("sup") V_s(f)$；将其用于 $f$ 与 $f^(-1)$ 并结合 $f f^(-1) = 1$ 即得所需上界。]

例如 $x |-> 1 + (1 + x^2)^(-1)$ 是 $"BV"(bb(R), bb(R))$ 中的可逆元，而 $[0, infinity)$ 上的衰减指数函数虽逐点可逆，却因逆元无一致界而不是可逆元。

#theorem[Helly 选择定理][设 $E$ 为有限维实赋范空间，$(f_n)$ 是 $bb(R) -> E$ 的函数列。若在某点 $x_0$ 处 $norm(f_n(x_0))$ 一致有界，且 $V_(bb(R))(f_n)$ 一致有界，则存在严格递增的子列指标 $phi$ 与函数 $f$，使 $f_(phi(n))(x) -> f(x)$，且 $V_(bb(R))(f) <= "liminf"_n V_(bb(R))(f_n)$。对于实值单调函数列，逐点有界即足以选出逐点收敛于单调函数的子列。]

#proof[在可数稠密集上用对角线法取逐点收敛子列；有限维性与变差一致界把收敛延拓到所有点并给出下半连续估计，单调情形再取单侧极限即可。]

#example[][在 $ell^2$ 中令 $f_n(t) = t e_n$，$0 <= t <= 1$。则 $f_n$ 一致有界且全变差恒为 $1$，但当 $t != 0$ 时 $norm(f_n(t) - f_m(t)) = sqrt(2) t$，故无收敛子列：有限维性不可去。]

#definition[近似连续与本质变差][设 $f : bb(R) -> E$，$E$ 为拓扑空间。称 $f$ 在 $x$ 处近似连续，若对 $f(x)$ 的每个邻域 $V$，集合 $lr(\{ z | f(z) in.not V \})$ 与 $[x - r, x + r]$ 之交的测度除以 $2 r$ 当 $r -> 0^+$ 时趋于零。$f$ 在 $s$ 上的本质变差定义为 $V_("ess")(f, s) = inf_g V_s(g)$，其中 $g$ 取遍与 $f$ 在 $s$ 上几乎处处相等的函数。]

近似极限在 Hausdorff 空间中唯一，且与几乎处处的代表无关；经典连续蕴含近似连续。Denjoy–Stepanov 定理表明，取值于第二可数空间的可测映射几乎处处近似连续。Dirichlet 函数在 $(0, 1)$ 上本质变差为零而逐点变差无穷。

#theorem[分布变差与本质变差的三重等价][设 $u$ 在开区间 $(a, b)$ 上局部可积。则 $u$ 的分布全变差、本质变差 $V_("ess")(u, (a, b))$ 与 $u$ 限制在近似连续点集上的逐点变差三者相等；特别地，$u$ 属于 $"BV"((a, b))$ 当且仅当 $u$ 在 $(a, b)$ 上可积且本质变差有限。对 $bb(R)$ 及半无限区间同样成立，此时分布全变差为有界区间上变差的上确界；若 $u$ 连续，则与经典全变差一致。]

#proof[Denjoy–Stepanov 定理使逐点变差只需在近似连续点集上计算，从而与代表无关。反向不等式由右连续的近似最优代表给出，整条直线上再用有界区间的穷竭与分裂公式。]

#definition[齐次有界变差空间][设 $E$ 为有限维实内积空间，$mu$ 为其上的 Haar 测度。$dot(cal(B))(E, mu)$ 是局部可积、在无穷远处依测度消失且全变差有限的函数按几乎处处相等所成的类，范数取全变差。这里 $u$ 在无穷远处消失是指对每个 $M > 0$，$lr(\{ x | norm(u(x)) > M \})$ 的测度有限。]

缩放平移作用 $g_(j, y) u(x) = 2^((d - 1) j) u(2^j (x - y))$ 保持该空间且为线性等距同构；紧支 $C^1$ 函数属于此空间，故空间非平凡。

#theorem[齐次 Sobolev–Lorentz 嵌入][设 $d = dim E >= 2$，$1^* = d / (d - 1)$。则 $dot(cal(B))(E, mu)$ 连续且单射地嵌入 $L^(1^*, 1)(E, mu)$，嵌入常数为 $((d - 1) mu(B(0, 1))^(1 / d))^(-1)$，其中 $B(0, 1)$ 为单位球。当 $d = 1$ 时它连续嵌入 $L^infinity$，嵌入常数为 $1 / 2$。此外该空间完备，$D_0^(1, 1)(E, mu)$ 线性等距地嵌入其中。]

#proof[嵌入是齐次 Sobolev 不等式，消失于无穷用于在全空间取极限；一维情形是变差与本质上确界的估计。完备性由局部 $L^1$ 收敛、变差下半连续性与消失条件的稳定性得到。]

#proposition[齐次空间中的弱收敛][在 $dot(cal(B))(E, mu)$ 中，称 $u_n$ 弱收敛于 $u$，若 $u_n -> u$ 在 $L^1_("loc")$ 中成立，且对每个方向 $v$ 与每个 $psi in C_0(E)$，$integral_E u_n D_v psi dif x -> integral_E u D_v psi dif x$。此时范数一致有界且下半连续；反之，$L^1_("loc")$ 收敛加上变差的一致界蕴含弱收敛。缩放平移保持弱收敛，光滑紧支函数的平移列弱收敛于 $0$ 而范数保持为常数。]

#remark[$Lambda$-变差与平面连续性][在环面立方体 $T^d = [0, 2 pi]^d$ 上，对多重权序列 $Lambda = (Lambda^1, ..., Lambda^d)$ 定义广义 $Lambda$-变差，并可逐坐标取部分变差。取调和权 $Lambda^n = n$ 时，$"BV"_H(T^d)$ 中的函数一致有界，其一维切片变差沿坐标方向趋于零；$d = 2$ 时，若两个坐标方向的切片变差均消失，则混合变差也趋于零。]

== Wiener 变差、折线逼近与变指数有界变差

设 $alpha$ 为线性有序集，$M$ 为伪度量空间，其距离记为 $d$。对 $p > 0$、映射 $f : alpha -> M$ 与子集 $s subset alpha$，记 $cal(U)(s)$ 为 $s$ 中单调递增的有限链 $u_0 <= u_1 <= dots <= u_n$ 的全体。

#definition[Wiener $p$-变差][
  定义
  $ V_p(f, s) = sup_(u in cal(U)(s)) sum_(i=0)^(n-1) d(f(u_(i+1)), f(u_i))^p , $
  其值取于扩充实数。若 $V_p(f, s)$ 有限，则称 $f$ 在 $s$ 上具有有限 $p$-变差，并称 $norm(f)_(p, s) = V_p(f, s)^(1/p)$ 为其 $p$-变差半范数。
]

这一量可由有限链上的上界刻画，在单调重参数化下不变，并对相邻区间超可加；逐点收敛时它关于 $f$ 下半连续。

#theorem[变差的演算][
  设 $0 < p <= q$。则
  $ V_q(f, s) <= V_p(f, s)^(q / p) ; $
  若 $f$ 在 $s$ 上的振幅不超过 $C$，则
  $ norm(f)_(q, s) <= C^(1 - p / q) norm(f)_(p, s)^(p / q) . $
  当 $p >= 1$ 时，$norm(f)_(p, s)$ 对加法满足 Minkowski 不等式。与 $K$-Lipschitz 映射复合使 $V_p$ 至多放大 $K^p$ 倍，与连续线性映射复合以及数乘的情形同理。若 $f$ 在 $[a, b]$ 上是 $(C, r)$-Hölder 的，则 $f$ 具有有限 $1/r$-变差。
]

#proof[
  对每条有限链比较同一组增量在两个指数下的幂，并利用振幅有界时 $d^(q) <= C^(q - p) d^(p)$；Minkowski 不等式由对链上逐项应用三角不等式得到。Hölder 情形将区间任意分割后逐段求和。
]

有限 $p$-变差带来相当的正则性：对任意 $eta > 0$，局部振荡至少为 $eta$ 的点只有有限多个，故不连续点至多可数；若值域为赋范加法交换群，则在测度有限且边界可数的可测集上（特别地在紧区间上）$f$ 是 Bochner 可积的，无需可分性假设。变差的尺度严格分离：对 $1 <= p < q$，存在 $[0, 1]$ 上的连续函数具有有限 $q$-变差而 $p$-变差无限。

#theorem[折线逼近与变差收缩][
  设 $P$ 为 $[a, b]$ 的有限细分，$gamma^P$ 为曲线 $gamma$ 关于 $P$ 的分段线性插值，$p >= 1$。则
  $ V_p(gamma^P, [a, b]) <= V_p(gamma, [a, b]) , $
  且由于 $gamma^P$ 在 $[a, b]$ 之外取常值，它在全直线上的变差与在 $[a, b]$ 上相同。若 $gamma$ 在 $[a, b]$ 上连续且 $P$ 的网格趋于 $0$，则 $gamma^P$ 一致收敛于 $gamma$；若还有 $1 <= p < q$ 且 $gamma$ 具有有限 $p$-变差，则 $norm(gamma^P - gamma)_(q, [a, b]) -> 0$。
]

#proof[
  折线在每个子区间内单调，其上的变差由两端点的增量给出，故任一链的增量之和不超过原曲线的变差。定量估计将一致逼近误差与 $p$-变差界作插值，再令网格趋于零。
]

连续性不可省略：在 $1/2$ 处跳跃的阶跃函数对每个 $p > 0$ 的 $p$-变差均为 $1$，但任一折线逼近的 $q$-变差误差至少为 $1/2$。另一方面，若 $0 < p < 2$，则有限 $p$-变差的连续平面曲线的像具有零二维 Lebesgue 测度，这由贪心闭球覆盖的定量测度界得到。分段 $C^1$ 曲线的迭代积分还满足 Chen 恒等式与 Ree 洗牌恒等式。

#definition[变指数 Wiener 变差][
  设 $p : bb(R) -> bb(R)$ 可测，且在 $[a, b]$ 上几乎处处 $p >= 1$。对子区间 $[c, d]$ 记其调和平均指数
  $ bar(p)(c, d) = lr(( frac(1, d - c) integral_c^d frac(dif x, p(x)) ))^(-1) , $
  并定义
  $ W_p(f, [a, b]) = sup_P sum_k abs(f(t_(k+1)) - f(t_k))^(bar(p)(t_k, t_(k+1))) , $
  其中 $P$ 遍历 $[a, b]$ 的严格递增有限分割 $a = t_0 < dots < t_n = b$。$W_p(f, [a, b])$ 有限时，称 $f$ 具有有限变指数 Wiener 变差。
]

调和平均指数在常数指数下还原该常数，并随指数的逐点次序单调。模量 $W_p$ 是凸的，对绝对值不超过 $1$ 的数乘收缩，对相邻区间超可加，关于右端点递增、关于左端点递减，且逐点下半连续。常指数 $q >= 1$ 时，$W_q$ 与 $V_q$ 在 $[a, b]$ 上一致。若改用带标记的分割并令指数取值于标记点，则得到带标记的变差，它控制 $W_p$。

#theorem[变指数 Wiener 空间][
  设 $p$ 可测且 $1 <= p <= M$ 在 $[a, b]$ 上几乎处处成立。定义 Luxemburg 规范
  $ norm(f) = inf lr(\{ r > 0 | W_p(f / r, [a, b]) <= 1 \}) . $
  则在 $a$ 处取零且 $W_p$ 有限的函数构成 Banach 空间，其中
  $ abs(f(y) - f(x)) <= norm(f) quad (a <= x <= y <= b) , $
  逐点求值是连续线性泛函，而斜坡函数 $x |-> x - a$ 的范数恰为 $b - a$。
]

#proof[
  模量的凸性与下半连续性保证单位模球在范数下封闭，并给出三角不等式与绝对齐次性；结合上述逐点增量界即得范数的定性。
]

若指数一致地远离 $1$ 与无穷，并在某个非退化子区间上对数 Hölder 连续，则以二进 Faber–Schauder 帐篷函数作加权和展开，可在该空间中找到与 $c_0$ 线性同胚的闭子空间。该空间还满足 Helly 选择定理。反之，若允许指数本性无界，则有限变差函数可能没有单侧极限，其不连续点集也可能不可数。

#theorem[约化边界的切片][
  设 $E$ 为 $n$ 维实内积空间，$e$ 为单位向量，$s subset E$ 可测且周长有限。则对几乎处处的 $x' in (bb(R) e)^perp$，切片 $s_(x') = lr(\{ t | x' + t e in s \})$ 的一维约化边界由 $s$ 的约化边界与该直线的交给出，且切片的周长由约化边界上的法向分量 $abs(lr(chevron.l e, nu_s chevron.r))$ 沿纤维的积分给出。
]

#proof[
  先在约化边界上建立可求长余面积公式，把对 $abs(lr(chevron.l e, nu_s chevron.r))$ 的积分化为切片上的计数积分；再由一维有限原子型分布导数的结构定理与可数的 $C^1$ 稠密测试函数族识别每个切片。
]

余面积公式的推论是球面 Fubini 定理：使竖直约化边界具有正 $(n-1)$ 维测度的方向在单位球面上为零测集，故好方向在任意球冠内都可选出，并可对可数族集合同时选取。开球的每个方向都是好方向，而平面半空间的切向方向不是。最后，开环带 $lr(\{ x | a < norm(x) < b \})$ 与闭球的外区域在维数至少为 $2$ 时连通，可用于全变差与周长的径向递减比较及环带穷竭。

== Waterman–Shiba 广义变差空间与开区间上的向量值分布 BV 空间

设 $E$ 为实赋范向量空间。实数列 $Lambda = (lambda_i)_(i in bb(N))$ 称为 Waterman 序列，如果每个 $lambda_i > 0$，序列单调不减，并且倒数级数 $sum_(i=0)^infinity lambda_i^(-1)$ 发散。将各项除以 $lambda_0$ 仍是 Waterman 序列，故可设 $lambda_0 = 1$；其倒数的前 $n$ 项部分和随 $n$ 趋于无穷。

#definition[广义 $p$-$Lambda$ 变差][
设 $1 <= p < infinity$，$f : bb(R) -> E$ 在 $[0,1]$ 之外为零。对 $n$ 及 $[0,1]$ 中 $n$ 个按位置先后排列、互不重叠的闭子区间 $[a_i, b_i]$，令
$ V_(Lambda,p)(f) = op("sup")_(n, (I_i)) lr(( sum_(i=0)^(n-1) frac(norm(f(b_i) - f(a_i))^p, lambda_i) )^(1/p)) . $
取遍一切这样的区间族，其值属于 $[0, infinity]$。若 $V_(Lambda,p)(f) < infinity$，则称 $f$ 具有有限的广义 $p$-$Lambda$ 变差。
]

当 $1 <= p$ 时，数乘满足 $V_(Lambda,p)(c f) = abs(c) V_(Lambda,p)(f)$，Minkowski 不等式给出次可加性 $V_(Lambda,p)(f+g) <= V_(Lambda,p)(f) + V_(Lambda,p)(g)$；此外 $f$ 在 $[0,1]$ 上逐点有界，其界由 $norm(f(0))$ 与 $V_(Lambda,p)(f)$ 控制。

#theorem[Waterman–Shiba 空间][
在 $[0,1]$ 之外为零且具有有限广义 $p$-$Lambda$ 变差的函数全体，赋予由 $norm(f(0))$ 与 $V_(Lambda,p)(f)$ 组成的范数后成为 Banach 空间，记作 $Lambda"BV"^((p))([0,1]; E)$。把 $Lambda$ 换成 $(lambda_i / lambda_0)$ 得到的空间与它连续线性同构。
]

#proof[有限变差函数列在上述范数下的一致极限仍具有有限变差，这是由于变差泛函的次可加性与齐次性；逐点界则说明该范数控制函数在 $[0,1]$ 上的一致大小。]

现在设 $a < b$，$E$ 为实内积空间。开区间 $(a,b)$ 局部紧，支集紧于 $(a,b)$ 的光滑检验函数连续地嵌入 $C_0((a,b); E)$，其像在上确界范数下稠密，这一事实使分布意义下的导数可以由对检验函数的作用唯一确定。

#definition[向量值分布导数][
设 $u in L^1((a,b); E)$，$q$ 为 $(a,b)$ 上有界变差的 Borel 向量测度。若对每个检验函数 $phi$ 有
$ integral_(a,b) lr(chevron.l u(t), frac(dif phi(t), dif t) chevron.r) dif t = - integral phi dif q , $
则称 $q$ 为 $u$ 在 $(a,b)$ 上的分布导数，记作 $"Du"$。这样的 $q$ 若存在则唯一。
]

#theorem[重构同构与 Poincaré 估计][
设 $E$ 完备。记 $m(u) = (b-a)^(-1) integral_(a,b) u(t) dif t$。对有界变差测度 $q$，其累积原函数 $F(q)(t) = q(lr(\{ s in (a,b) mid s < t \}))$ 属于 $"BV"((a,b); E)$，并且
$ u = F("Du") - m(F("Du")) + m(u) . $
因此 $u |-> ("Du", m(u))$ 是 $"BV"((a,b); E)$ 与有界变差向量测度空间和 $E$ 的直积之间的连续线性同构。相应地有几乎处处的估计 $norm(u(t)) <= norm("Du") + norm(m(u))$，以及 $norm(u) <= (b-a+1)(norm("Du")+norm(m(u)))$。
]

#proof[由检验函数在 $C_0((a,b);E)$ 中的稠密性，累积原函数的分布导数恰为 $q$；其余结论由常值函数的分布导数为零以及积分平均值的线性性得到。]

上述同构把空间的有界性化归为导数测度全变差与平均值的联合有界性，这正是下文紧性论证的出发点；常值函数在其中对应导数测度为零的一类元素。

此外，$"BV"((a,b);E)$ 连续线性地嵌入 $L^2((a,b); E)$。对 $t_0 in (a,b)$ 和 $v in E$，阶跃函数 $chi_((t_0,b)) v$ 的分布导数是 $v delta_(t_0)$；并且对 $t_1, t_2 in (a,b)$、$v_1, v_2 in E$，这两个阶跃函数在 $L^1$ 中的距离不超过 $abs(t_1-t_2) norm(v_1) + (b-a) norm(v_1-v_2)$。

最后设 $E$ 为有限维实内积空间。称 $(u_k)$ 弱 $*$ 收敛于 $u$，如果 $u_k$ 在 $L^1((a,b);E)$ 中收敛于 $u$，且 $"D" u_k$ 对 $C_0((a,b);E)$ 中的函数弱 $*$ 收敛于 $"D" u$。若还要求全变差范数收敛，则称严格收敛；严格距离是 $L^1$ 距离与两个全变差范数之差的绝对值之和。全变差与 BV 范数都对弱 $*$ 收敛下半连续；一致有界的弱 $*$ 收敛序列由 $L^1$–$L^infinity$ 插值在 $L^2((a,b);E)$ 中强收敛。反过来，$L^1$ 收敛加上导数测度全变差的一致有界已足以推出弱 $*$ 收敛。

#theorem[弱 $*$ 序列紧性][
设 $a < b$，$E$ 为有限维实内积空间。若序列 $(u_k)$ 在 $"BV"((a,b); E)$ 中一致有界，则存在严格递增的指标列 $(k_j)$ 与 $u in "BV"((a,b); E)$，使得 $u_(k_j)$ 弱 $*$ 收敛于 $u$。
]

#proof[由 $L^1$ 中的有界性与有限维性取弱收敛子列，再利用全变差的下半连续性与有界变差测度的弱 $*$ 紧性提取导数测度的子列，最后用 Poincaré 估计识别极限。]

#example[严格收敛严格强于弱 $*$ 收敛][
取 $(a,b) = (0,1)$，$E = bb(R)^2$，$v != 0$，$x_k in (0,1)$ 且 $x_k -> 0$，并令 $u_k = chi_((x_k,1)) v$。则 $u_k$ 弱 $*$ 收敛于常值函数 $v$，并在 $L^2((0,1); bb(R)^2)$ 中强收敛；但 $norm("D" u_k) = norm(v)$，而常值函数的分布导数为零，故该序列不严格收敛。
]

== 括号演算、框积分与 Brouwer 度

绝对括号 $chevron.l x chevron.r = 1 + abs(x)$ 满足 Peetre 型次乘性，并与欧氏括号相互控制：$sqrt(1 + x^2) <= chevron.l x chevron.r <= sqrt(2) sqrt(1 + x^2)$。对 $p > 1$ 与 $alpha in bb(R)$，函数 $x arrow.r chevron.l x - alpha chevron.r^(-p)$ 可积，积分恰为 $2/(p - 1)$。

#theorem[括号卷积不等式][设 $p, q > 0$，$p + q > 1$ 且 $max(p, q) != 1$。则存在只依赖于 $(p, q)$ 的常数 $c > 0$，使 $x arrow.r chevron.l x - alpha chevron.r^(-p)$ 与 $x arrow.r chevron.l x - beta chevron.r^(-q)$ 的卷积对所有 $alpha, beta in bb(R)$ 有关于 $abs(alpha - beta)$ 的一致衰减界。条件 $max(p, q) != 1$ 最优：$p = q = 1$ 时不存在这样的常数。]

#proof[按 $x$ 相对于 $alpha$ 与 $beta$ 的位置把卷积分成三段，各段用次乘性与负幂的可积性估计；临界情形由 $p = q = 1$ 的直接计算给出。]

对 $q > 1/2$ 及 $a_2 != 0$，函数 $x arrow.r chevron.l a_0 + a_1 x + a_2 x^2 chevron.r^(-q)$ 可积，其积分被只依赖于 $q$ 的常数乘以 $abs(a_2)^(-1/2)$ 控制，这一尺度最优。分数阶 Leibniz 型的括号分裂在 $0 <= s' - s <= 1$ 时常数可取 $1$，$s' - s > 1$ 时失效。

周期情形取 $bb(T)_L = bb(R) / (2 pi L bb(Z))$，频率格 $bb(Z)_L = L^(-1) bb(Z)$ 配归一化计数测度。空间 $H^s(bb(T)_L)$ 由满足 $sum_k chevron.l k / L chevron.r^(2s) abs(hat(f)(k))^2 < infinity$ 的系数序列构成，$s > 1/2$ 时权和在格上一致可和；三角多项式稠密，$t <= s$ 时有压缩包含。

取调制 $tau - alpha (k / L)^3$，Bourgain 空间 $X^(s, b)_(alpha, L)$ 以权 $chevron.l k / L chevron.r^s chevron.l tau - alpha (k / L)^3 chevron.r^b$ 定义为时空频率空间上的平方可积函数空间；$Y^s_(alpha, L)$ 是它取 $b = 1/2$ 时与 $ell^2_k L^1_tau$ 的交，$Z^s_(alpha, L)$ 及其变体取 $b = -1/2$。$Y^s_(alpha, L)$ 的元素可作时间切片，轨迹 $t arrow.r u(t) in H^s(bb(T)_L)$ 连续，且 $norm(u(t))_(H^s) <= (2 pi)^(-1) norm(u)_(Y^s_(alpha, L))$。

#theorem[周期 Airy 线性估计][存在与 $alpha, L, s$ 无关的常数 $C_1 > 0$，使对任意 $f in H^s(bb(T)_L)$ 有
$ norm(eta(t) S_(alpha, L)(t) f)_(Y^s_(alpha, L)) <= C_1 norm(f)_(H^s(bb(T)_L)) $，
其中 $S_(alpha, L)(t)$ 是由相位 $alpha (k / L)^3$ 生成的酉群，$eta$ 是支集含于 $(-2, 2)$、在 $[-1, 1]$ 上恒为 $1$ 的光滑时间截断。]

#proof[截断后的时空 Fourier 系数为 $hat(eta)(tau - alpha (k / L)^3) hat(f)(k)$，而 $hat(eta)$ 有二次衰减，代回 $Y^s_(alpha, L)$ 范数的定义即得。]

多维框积分的参数格包含 Riemann、McShane、Henstock–Kurzweil 与广义 Perron 四种积分。它们对连续线性映射具有函子性，乘积空间上的积分按分量刻画；完备空间中一致收敛且最终可积的函数族，其极限仍可积。

#theorem[McShane–Lebesgue 等价][设 $mu$ 是坐标空间 $bb(R)^iota$ 上的局部有限测度，$f$ 在闭框 $I$ 上 $mu$-几乎处处可测。则 $f$ 在 $I$ 上关于 $mu$ McShane 可积当且仅当它 Lebesgue 可积，此时两个积分相等。]

#proof[先对非负函数证明四种积分与 Lebesgue 积分一致，再作正负分解；向量值情形由范数的框可积性控制。]

几乎处处强可测且范数可积的 Banach 空间值函数 Bochner 可积，并在每种非 Riemann 积分下取同一积分值。Dirichlet 函数在 $(0, 1]$ 上 McShane 可积而 Riemann 不可积；$t^2 sin(t^(-2))$ 的导数 Henstock–Kurzweil 可积却不 McShane 可积。实值函数在紧框上 Riemann 可积当且仅当它有界且几乎处处连续。

框可加映射的框变差在有限分割上可加，Saks–Henstock 不等式控制预分割上误差的绝对和。一维定向原函数满足 Chasles 增量律，不假设绝对可积仍连续，并在被积函数的连续点可微；分部积分与乘子定理给出可积函数与 Lipschitz 函数之积的可积性。

设 $E$ 为有限维实赋范空间，$Omega subset E$ 开，$f : E arrow.r E$ 在 $Omega$ 上连续。整数 $"deg"(f, Omega, p)$ 是把 $E$ 线性同胚到欧氏空间后所得的同调局部度，它与定向的选取无关。

#theorem[度的基本性质][不满足定义条件或纤维不紧时度为零；$"deg"("id", Omega, p) = 1$ 当 $p in Omega$，否则为零；边界上避开 $p$ 的同伦不改变度；若在 $partial Omega$ 上 $norm(g(x) - f(x)) < norm(f(x) - p)$，则 $f$ 与 $g$ 的度相同；包含全部零点的小区域与原区域度相同；若解都满足 $norm(x) <= K$，则半径大于 $K$ 的球上度相同。度非零时方程 $f(x) = p$ 在 $Omega$ 中有解；若所有零点处的 Fréchet 导数可逆，则度为这些导数行列式符号之和。]

#proof[由同调局部度的切除、同伦与基本类前推性质导出；存在性结论是零度情形的逆否命题，行列式符号公式来自正则零点处局部度等于局部指数。]

#theorem[Borsuk 奇度定理][设 $Omega$ 是有限维实赋范空间中有界、开、关于原点对称且含原点的集合，$f$ 在 $overline(Omega)$ 上连续，并在 $partial Omega$ 上满足 $f(-x) = -f(x)$ 与 $f(x) != 0$。则 $"deg"(f, Omega, 0)$ 是奇数，特别地非零。]

#proof[先把边界上的奇映射延拓为整体连续的奇映射，在紧集上用光滑奇映射一致逼近，再以正则值扰动与同伦不变性把度化为对径映射的度。]

作为推论，若 $op("dim") F < op("dim") E$，则球面上的连续映射 $g : E arrow.r F$ 必在一对对径点上取值相同；对径映射的度为 $(-1)^(op("dim") E)$，而边界上的奇性不可省。

对泛函 $J : E arrow.r bb(R)$，临界群 $C_q(J, u_0; R) = H_q(J^a, J^a without {u_0}; R)$，其中 $a = J(u_0)$；任意邻域上的局部临界群由切除与全局临界群同构。严格局部极小点处零次临界群同构于系数对象而正次数临界群消失；赋范空间上的局部极小点若在去心邻域上导数不为零，则自动严格。

#theorem[Amann 梯度度定理][设 $H$ 是有限维实 Hilbert 空间，$J : H arrow.r bb(R)$ 为 $C^2$ 泛函，$Omega subset H$ 有界开，$u_0 in Omega$ 是 $J$ 的局部极小点，并且是 $overline(Omega)$ 中唯一的临界点。则 $"deg"(nabla J, Omega, 0) = 1$。]

#proof[沿负梯度流作形变，把水平集收缩到极小点，再结合切除与同伦不变性；极小点处的 Hessian 可以退化，故不能用行列式符号公式。]

同一结论经 Riesz 梯度算子搬到任意有限维实赋范空间；退化例子 $(x_0^4 + x_1^4)/4$ 的梯度在原点导数为零，单位球上的度仍为 $1$。度对乘积稳定，球面映射的齐次径向扩张的度等于该球面映射的度。

== $c_0$-直和的序结构与 $C^1_0(bb(R))$ 的对偶表示

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$(X_i)_(i in I)$ 为一族 $bb(K)$-赋范向量空间。

#definition[$c_0$-直和][
  令
  $ (plus.o.big_(i in I) X_i)_(c_0) = lr(\{ (x_i)_(i in I) | norm(x_i) -> 0 \}) $，
  并赋予范数 $norm(x) = op("sup")_(i in I) norm(x_i)$。
]

当每个 $X_i$ 完备时，该空间是 Banach 空间。坐标嵌入 $X_i arrow.r.hook (plus.o.big_(i in I) X_i)_(c_0)$ 是等距的，坐标投影是压缩的。对有限子集 $s subset I$，记 $P_s$ 为保留 $s$ 中的坐标、将其余坐标置零的投影，则 $P_s x$ 沿有限子集的有向族收敛于 $x$，因而每个元素都是其坐标向量之无条件收敛和。重编号、不交并上的分解以及乘积指标集上的逐层合并都给出线性等距同构；在离散指标集上，常纤维的 $c_0$-直和就是 $C_0(I, E)$。

可数个 $c_0$-直和的 $c_0$-直和仍与自身等距同构，这只需把 $bb(N) times bb(N)$ 重新编号。这一稳定化是下列分解定理的关键。

#theorem[Pełczyński 分解定理][
  设 $X$、$Y$ 为 Banach 空间。若 $X$ 与 $Y$ 互相可补地嵌入，且 $Y$ 线性同胚于 $(plus.o.big_(n in bb(N)) Y)_(c_0)$，则 $X$ 与 $Y$ 线性同胚。
]

#proof[
  由可补嵌入写出 $X$ 与 $Y$ 各自的直和分解，反复代入 $Y$ 的 $c_0$-分解式以吸收两侧的直和项，再用重编号把所得的两个可数直和配对。
]

#proposition[$c_0$-直和的对偶][
  配对 $ell(x) = sum_(i in I) a_i(x_i)$，其中 $a_i in X_i^*$ 且 $sum_(i in I) norm(a_i) < infinity$，给出线性等距同构
  $ (plus.o.big_(i in I) X_i^*)_(ell^1) tilde.eq lr((plus.o.big_(i in I) X_i)_(c_0))^* $。
]

取 $X_n = ell_p^(n+1)(bb(K))$，$1 <= p < infinity$，得到模型空间 $c_0(ell^p)$。每个有限维块都以 $1$-可补的方式嵌入其中，$C_0(bb(N), bb(K))$ 亦然，并且该空间与自身的可数 $c_0$-直和线性同胚。

直和上的序按坐标定义：$x <= y$ 当且仅当对一切 $i$ 有 $x_i <= y_i$。逐坐标取上确界与下确界使它成为分配格；若每个纤维的范数是实心的，则上确界范数也是实心的；若每个纤维的范数序连续，则直和的范数也序连续。直积、有限 $ell^p$-直积以及模型空间 $c_0(ell^p)$ 都继承序连续性。等距性却不能保证序有界：令 $cal(K) = (plus.o.big_(n=0)^infinity ell_2^(2^n)(bb(R)))_(c_0)$，在第 $n$ 块上作用归一化的 Walsh–Hadamard 矩阵（正交且对合），得到范数为 $1$ 的分块对角算子 $T$。取正元 $w$，其第 $n$ 块为 $(n+1)^(-1) 2^(-n/2) (1, dots, 1)$，则 $T$ 作用于区间 $[0, w]$ 所得的集合在 $cal(K)$ 中无上界，故 $T$ 不是序有界算子。

#definition[$C^1_0(bb(R))$][
  $C^1_0(bb(R))$ 是由所有连续可微函数 $f : bb(R) -> bb(R)$ 组成的空间，其中 $f(x) -> 0$ 且 $f'(x) -> 0$（$abs(x) -> infinity$），范数取
  $ norm(f) = op("sup")_(x in bb(R)) abs(f(x)) + op("sup")_(x in bb(R)) abs(f'(x)) $。
]

映射 $f mapsto (f, f')$ 是到 $C_0(bb(R)) times C_0(bb(R))$（取 $ell^1$-范数）的线性等距嵌入，故 $C^1_0(bb(R))$ 是 Banach 空间，其中的收敛等价于函数与导数同时一致收敛。紧支光滑函数自然地落入该空间。取支集在 $[-1, 1]$ 内的非负磨光核 $eta$（积分为 $1$）与在 $[-1/4, 1/4]$ 上等于 $1$ 的光滑截断函数 $chi$，则 $M_(eta, chi, T) f = (f star eta_T) chi(dot.c / T)$（$T > 0$）是 $C^1_0(bb(R))$ 上的连续线性算子，且当 $T -> infinity$ 时 $M_(eta, chi, T) f -> f$。因此试验函数在 $C^1_0(bb(R))$ 中稠密，两个取值于 Hausdorff 拓扑向量空间的连续线性映射只要在试验函数上一致便处处相同。导数在无穷远处消失的条件不可省去：$g(x) = sin(x^2) / sqrt(1 + x^2)$ 连续可微且在无穷远处消失，但 $g'$ 不趋于 $0$。

#theorem[$C^1_0(bb(R))$ 的 Riesz 表示定理][
  每个连续实线性泛函 $ell$ 都可写成
  $ ell(f) = integral f dif nu + integral f' dif mu $，
  其中 $nu$、$mu$ 是全变差正则的有限符号 Borel 测度；每个连续实线性复值泛函 $Lambda$ 都可写成
  $ Lambda(f) = integral f dif nu + i integral f' dif mu $，
  其中 $nu$、$mu$ 是复 Borel 测度。
]

#proof[
  把泛函限制到两个坐标上，分别应用 $C_0(bb(R))$ 上的 Riesz 表示定理，再借助试验函数的稠密性把所得的测度对延拓为全空间上的表示。
]

反之，每一对这样的测度都给出连续线性泛函，其算子范数不超过两个全变差的最大值；例如 $(delta_0, delta_0)$ 给出非零泛函 $f mapsto f(0) + i f'(0)$。表示并不唯一：若复测度 $w$ 支于某个紧区间且总质量为零，则测度对 $lr((i w, w((-infinity, dot.c]) dif t))$ 表示零泛函，光滑情形即 $lr((i w' dif t, w dif t))$，其中 $w$ 为紧支的 $C^1$ 函数。这是分部积分公式的直接体现。

#example[表示的不唯一性][
  测度对 $lr((i (delta_0 - delta_1), 1_([0, 1]) dif t))$ 中的两个测度都非零且全变差正则，但它所定义的泛函在 $C^1_0(bb(R))$ 上恒为零。
]

== $C^*$-代数的结构、表示与对称性

设 $A$ 为复 $C^*$-代数，$I, J$ 为其闭双边理想。则 $I union J$ 即代数和 $I + J$，而 $I inter J$ 等于乘积 $I J$ 的闭线性张成；$I inter J$ 中的正元可分解为平方且因子仍在其中。三个同构定理均以等距 $*$-同构成立，自伴元与正元可保范提升到商的原像。范闭 $*$-子代数 $B subset A$ 称为遗传的，若 $0 <= a <= b$、$b in B$ 蕴含 $a in B$；这等价于夹心条件 $b_1 a b_2 in B$（$b_1, b_2 in B$，$a in A$）。闭左理想的对称核给出它与遗传子代数之间的序同构。投影角与 $overline(c A c)$ 都是遗传的，后者是包含正元 $c$ 的最小者。

#theorem[满遗传子代数的 Morita 等价][若 $B subset A$ 是满的遗传子代数，则 $R(B) = lr(\{ x in A | x x^* in B \})$ 是 $B$--$A$ 阻抗双模；特别地，$B$ 与 $A$ 强 Morita 等价。]

#proof[遗传性使两种内积分别取值于 $B$ 与 $A$，满性保证它们是满的，余下公理由伴随关系与 $C^*$-恒等式逐条验证。]

阻抗双模是带两侧 Hilbert 内积的完备双模。含幺的阻抗双模总含有限 Parseval 标架，其 Gram 矩阵是矩阵投影，相应的 $K_0$ 类与标架的选取无关并满足迹的伸缩关系；共轭双模给出强 Morita 等价的对称性，例如 $bb(C)$ 与 $M_2(bb(C))$ 等价。

#definition[连续场][设 $T$ 为拓扑空间，$A_t$ 为一族复 $C^*$-代数。$A$ 上的连续场由满射 $*$-同态 $pi_t : A -> A_t$ 组成，使得纤维求值范连续、对 $C_0(T, bb(C))$ 的逐点乘法封闭，并且 $A$ 在 $ell^infinity(T, A_t)$ 中由局部连续截面生成。]

#theorem[Fell–Dixmier 等价][设 $T$ 为局部紧 Hausdorff 空间。则一族满射、忠实、范连续且在无穷远处消失的纤维 $*$-同态构成连续场，当且仅当 $A$ 在 $ell^infinity(T, A_t)$ 中对乘以 $C_0(T, bb(C))$ 的运算封闭。]

#proof[把截面逐点乘以消失于无穷的连续函数，再用局部连续截面逼近，即可互化两种条件。]

紧基上 $norm(a) = sup_t norm(pi_t(a))$ 且可达；平凡场 $C(T, B)$ 与 $C_0(T, B)$ 是连续场。取基 $bb(N) union \{infinity\}$：若 $beta_n : A_infinity -> A_n$ 收缩、保 $*$、渐近乘性且渐近等距，则渐近零理想与截面 $S mapsto (beta_n(S), S)$ 的值域之和配坐标求值构成连续场；渐近等距不可省。

设 $pi : A -> cal(B)(H)$ 为表示。Schur 引理：$pi$ 不可约当且仅当换位 $pi(A)'$ 退化为标量，并与向量循环性刻画等价。每个 $C^*$-代数（不必含幺）有等距、单射且非退化的泛表示 $pi_u$，其像的超弱闭包是包络 von Neumann 代数。近似单位强收敛到恒等算子，非含幺的 Kaplansky 稠密性定理成立。每个正线性泛函由单个向量实现，每个有界泛函是有限个矩阵系数之和。Sherman–Takeda 同构把 $A''$ 与二次对偶 $A^(**)$ 等距等同，超弱拓扑换成弱 $*$ 拓扑，算子乘法换成第一 Arens 乘积，故两个 Arens 乘积重合。纯态方面，Akemann–Anderson–Pedersen 定理断言纯态 $f$ 有递减的正的范一网 $e_alpha$ 使 $norm(e_alpha x e_alpha - f(x) e_alpha^2) -> 0$；纯态延拓到最小酉化后仍为纯态，其 GNS 表示限制到 $A$ 不可约，并满足单向量形式的 Kadison 传递性。

#theorem[Ringrose 指数长度][设 $A$ 为含幺 $C^*$-代数，$u$ 属于酉群的单位连通分支。则 $u$ 的指数长度等于连接 $1$ 与 $u$ 的连续酉道路的弧长下确界。]

#proof[指数分解 $u = product_j exp(i h_j)$ 给出长度不超过 $sum_j norm(h_j)$ 的道路；反向由 $exp(i t h)$ 的弧长不超过 $norm(h)$ 及弧长的可加性得到。]

指数长度次可加，对取逆与酉共轭不变，且不被含幺 $*$-同态增大。距离小于 $1$ 的两个投影由单位连通分支中的酉互相共轭并由连续道路相连；幂等元经 Kaplansky 正交化变为同值域投影。$cal(B)(H)$ 实秩零，故投影与正交投影族可沿满 $*$-同态提升，$cal(B)(H)$ 的酉群道路连通；非标量的实秩零代数含有非平凡投影，自伴元落在投影的实线性张成的闭包中。

设 $Gamma$ 为任意指标集。反对称 Fock 空间 $cal(F)(Gamma, bb(C)^n)$ 是各 $N$ 粒子扇区的 $ell^2$ 直和，以有限占据集为标准正交基。Jordan–Wigner 符号给出有界产生算子 $a^*_(x,i)$ 与湮灭算子 $a_(x,i)$，满足正则反对易关系 $lr(\{ a^*_(x,i), a_(y,j) \}) = delta_((x,i),(y,j)) 1$；规范酉共轭产生算子时乘以相位因子。它们生成的准局域 CAR 代数含区域子代数 $cal(A)_M$：局部代数在其中稠密，有限区域的代数有限维，偶子代数在不相交区域上对易。该代数有唯一的迹态，它在不相交区域上分解为乘积；对每个 $M$ 有唯一的条件期望 $bb(E)_M : cal(A) -> cal(A)_M$，由 $omega(A B) = omega(bb(E)_M(A) B)$（$B in cal(A)_M$）刻画，它收缩、保正、保 $*$，并满足 $cal(A)_M$-双模性质。

#theorem[Artin–Wedderburn 定理][每个有限维含幺复 $C^*$-代数都 $*$-同构于有限直积 $product_(i=1)^k M_(n_i)(bb(C))$；单的情形只有一个因子。]

#proof[正规幂等元自动自伴，故代数分解为中心投影的直和，再对每个单因子应用矩阵代数的结构定理。]

其余结构同样齐备：自由含幺 $*$-代数由生成元映射的泛性质刻画并带有词长范数界；标准 Hilbert 模 $ell^2(iota, A)$ 完备；素 $C^*$-代数的中心只有标量；共轭对立代数与原代数同构；Jordan 同构保持乘积的谱且等距，由此得 Kadison–Banach–Stone 定理。Combes 定理把权的下半连续性刻画为正线性泛函的上确界，KMS 态在动力学强收敛下稳定，归纳极限上的态唯一延拓，有限维 Hopf $C^*$-代数有唯一 Haar 态。

== 准局域代数、态的分解与正锥上的等距

设 $L$ 为格点集，$S$ 为非空有限集。对每个有限区域 $Lambda subset L$ 令 $cal(A)_Lambda = M_(S^Lambda)(bb(C))$，并在 $Lambda subset Lambda'$ 时以 $x mapsto x times.o 1$ 把 $cal(A)_Lambda$ 嵌入 $cal(A)_Lambda'$。

沿这些嵌入取代数直极限，再作分离的 $C^*$-完备化，所得含单位元的 $C^*$-代数称为准局域自旋代数，记作 $cal(A)(L, S)$。

每个局部代数到 $cal(A)(L, S)$ 的典范嵌入都是等距的，并保持正序；不相交有限区域上的可观测量彼此交换；全体局部代数之并在范数拓扑下稠密，因此保单位元 \*‑同态由其在各有限区域上的限制唯一确定。沿单调递增且覆盖 $L$ 的区域序列，相容的局部态族唯一延拓为整体态，有限体积 Gibbs 态经此延拓后是局部哈密顿量所生成内动力学的 $beta$-KMS 态。

这一构造是 $C^*$-代数归纳极限的特例。对一列含单位元的 $C^*$-代数与保单位元的连接同态，渐近半范数在连接映射皆为单射时与各阶段的范数一致；完备化后各阶段嵌入为等距，任一非零闭双边理想与某个阶段的像相交。由生成元、范数界与关系给出的泛 $C^*$-代数，以及伪度量空间上传播有界的算子生成的 Roe 代数，同样由相应半范数的完备化得到，并满足泛性质与谱保持性。

#theorem[态的分解][ 设 $A$ 为非平凡含单位元复 $C^*$-代数。每个连续线性泛函都可写成四个态的复线性组合
$ f = c_1 phi_1 - c_2 phi_2 + i (c_3 phi_3 - c_4 phi_4), quad c_j >= 0. $]

#proof[ 分别对 $f$ 的实部与虚部作正泛函的 Jordan 分解，再把所得正泛函归一化。]

态分离点：若所有态在 $x$ 与 $y$ 上取值相同，则 $x = y$；弱收敛等价于在每个态上逐点收敛。态 $phi$ 为纯态当且仅当其 GNS 表示不可约。

#theorem[Gelfand–Naimark 定理][ 每个复 $C^*$-代数都等距地嵌入某个 Hilbert 空间上的有界算子代数。]

#proof[ 取所有范数一的正泛函的 GNS 表示的直和，注入性由态分离点得到。]

被 $phi$ 控制的正泛函与 GNS 换位代数中的正算子之间有 Radon–Nikodym 序同构。权重理论处理非含单位元的情形：平方可积元构成左理想，其半循环 GNS 构造给出表示；若典范映射的图像是闭的，则权重在正锥上下半连续。完全正映射的 Stinespring 扩张可取为极小，且在酉等价下唯一。

设 $A$ 为含单位元复 $C^*$-代数，严格正元指正且可逆的元素。在严格正锥上定义 Thompson 部分度量 $d_T(x, y) = norm(log(x^(-1/2) y x^(-1/2)))$，点反射 $S_a(x) = a x^(-1) a$，以及算子几何平均 $x \# y = x^(1/2) (x^(-1/2) y x^(-1/2))^(1/2) x^(1/2)$。

该度量由序关系刻画：对 $r >= 0$，$d_T(x, y) <= r$ 当且仅当 $e^(-r) x <= y <= e^r x$；它在严格正锥上满足度量公理，对合同变换与取逆不变，且 Thompson 收敛等价于范数收敛。几何平均是 Thompson 度量下唯一的中点，$S_a$ 是以 $a$ 为唯一不动点的等距；满射的 Thompson 等距保持几何平均与点反射。

#theorem[Hatori–Molnár 分类][ 设 $Phi : A_+^(-1) -> B_+^(-1)$ 是含单位元复 $C^*$-代数的严格正锥之间的满射 Thompson 等距。则 $Phi$ 由 $B$ 的一个唯一确定的中心投影、一个 Jordan 同构 $J : A_"sa" -> B_"sa"$ 与一个严格正元复合而成。]

#proof[ 由点反射的保持与指数射线的切线公式 $lim_(t -> 0^+) t^(-1) d_T(exp(t h), exp(t k)) = norm(h - k)$ 得到自伴部分上的等距线性映射，再用 Mazur–Ulam 线性化把它延拓为 Jordan 同构，中心投影给出指数的正交分裂。]

#theorem[零乘积保持映射][ 设 $A$ 为含单位元复 $C^*$-代数，$B$ 为复赋范代数，$T : A -> B$ 为保持零乘积的连续复线性映射。则对任意 $x, y in A$ 有
$ T(1) T(x y) = T(x) T(y). $]

#proof[ 利用自伴元的连续函数演算与平方的极化，把乘法恒等式化为对平方的恒等式，再由连续性取极限。]

特别地，保持平方与零乘积的连续 Jordan 同态是乘法同态；两个假设在 $M_2(bb(C))$ 上都是尖锐的：数乘 $X mapsto 2 X$ 保持零乘积却不保持平方，转置保持平方却不保持零乘积。

正锥与算子代数的其余结构由下列结果刻画。连续线性算子 $T$ 是厄米算子当且仅当 $T = L_h + i D$，其中 $h$ 自伴而 $D$ 是连续 \*‑导子；保单位元的满射线性等距是 Jordan \*‑同态，在矩阵代数上只能是酉共轭或酉共轭与转置的复合。矩阵代数上的强 Birkhoff–James 正交性可由达到范数的单位向量刻画，秩一矩阵 $A$ 强正交于 $B$ 当且仅当 $A^* B = 0$。有界算子 $C$ 的约化最小模等于 $abs(C)$ 的非零谱的下确界，它为正当且仅当 $C$ 的值域闭；正元 $b$ 的 Moore–Penrose 逆由连续函数演算给出，并在与之交换的解中唯一。实秩零对 \*‑同构、满射同态像与角代数封闭，而对任何非平凡含单位元代数 $D$，$C([0, 1], D)$ 不具有实秩零。酉群的单位道路分支在满射 \*‑同态下映满；由 Whitehead 引理，稳定化同态在分量群上的值域是交换的。极端不连通的紧 Hausdorff 空间 $Z$ 上的 $C(Z, bb(R))$ 是 Dedekind 完备的，且 $C(Z, bb(C))$ 作为算子系统是单射的。

== 群胚卷积代数、Schur 乘子与逼近性质

设 $G$ 为拓扑群胚，源映射与靶映射记作 $s$ 与 $r$。若 $s$ 是局部同胚，则称 $G$ 为平展群胚；此时 $r$ 也是局部同胚，求逆与可复合对上的乘法都连续，单位空间 $G^{(0)}$ 与对象空间典范同胚。开双截面是箭头空间中 $s$ 与 $r$ 皆为单射的开集；平展群胚中它们构成箭头空间的拓扑基，并对几何乘积封闭。任一紧集与各纤维 $G_x$、$G^x$ 的交有一致的基数上界，故局部紧 Hausdorff 情形下任意有限开双截面覆盖都有从属于它的单位分解。单位群胚、离散群的单对象群胚与作用群胚以及平展群胚的乘积都是平展群胚。

子群胚称为开的，若其箭头集在箭头空间中开；平展群胚的开子群胚仍是平展群胚。对象子集 $U$ 称为不变的，若箭头的靶在 $U$ 中则其源也在 $U$ 中；限制到不变子集所得的 $G_U$ 是平展群胚，$U$ 开时它还是开子群胚。

设 $A$ 为 $C^*$-代数，$E_0$ 为右预 Hilbert $A$-模。其完备化 $E$ 自然成为完备的 Hilbert $A$-模，$A$ 的作用与内积按连续性延拓；典范嵌入 $E_0 arrow.r.hook E$ 等距且像稠密，故 $E_0$ 上的有界线性映射唯一延拓且范数不增，有界的伴随对延拓为 $E$ 上互为伴随的算子。

#definition[扭与线丛][设 $G$ 为局部紧 Hausdorff 平展群胚。$G$ 上的一个扭是局部平凡的中心圆群扩张 $bb(T) times G^{(0)} arrow.r.hook Sigma arrow.r.twohead G$。它给出 $G$ 上的 Hermitian 复线丛：箭头 $gamma$ 处的纤维为 $L_gamma = (bb(C) times Sigma_gamma) slash bb(T)$，其上 $norm([z, sigma]) = norm(z)$，$chevron.l [z_1, sigma], [z_2, sigma] chevron.r = overline(z_1) z_2$，纤维乘法与共轭线性的对合分别由扭的乘法与求逆诱导。截面的连续性借助开双截面上的局部提升定义；在无穷远处消失的连续截面构成 Banach 空间 $C_0(Sigma; G)$，紧支集者构成 $C_c(Sigma; G)$。]

#theorem[卷积代数][对紧支集截面定义
$ (f * g)(gamma) = sum_(eta in G_(s(gamma))) f(gamma eta^(-1)) g(eta) . $
由纤维上的一致有限性此和有限，结合性与对合的反乘性来自纤维乘法的相应性质。任给箭头 $gamma$ 与 $v in L_gamma$，存在 $f in C_c(Sigma; G)$ 使 $f(gamma) = v$ 且 $norm(f)_infinity = norm(v)$。]

#proof[连续性在开双截面上局部化为有限和，再用从属于有限覆盖的单位分解拼接；逐点实现则取双截面上的紧支集函数作零延拓。]

#definition[Renault $I$-范数][对 $f in C_c(Sigma; G)$，令
$ norm(f)_I = "max" \{ "sup"_(x in G^{(0)}) sum_(gamma in G_x) norm(f(gamma)), "sup"_(x in G^{(0)}) sum_(gamma in G^x) norm(f(gamma)) \} . $]

#theorem[约化群胚 $C^*$-代数][记 $ell^2(Sigma_x; G_x)$ 为沿源纤维 $G_x$ 的平方可和截面所成的 Hilbert 空间，$cal(H)_E$ 为它们按单位空间取的直和。左正则表示 $pi_x(f)$ 的直和把 $C_c(Sigma; G)$ 映为 $cal(H)_E$ 上的非单位 $*$-代数同态。其算子范数闭包 $C_r^*(Sigma; G)$ 是非单位 $C^*$-代数，各纤维表示收缩地延拓到其上。Fourier 系数映射 $j : C_r^*(Sigma; G) -> C_0(Sigma; G)$ 收缩且单射。范数之间有
$ norm(f)_infinity <= norm(f)_2 <= norm(f)_r <= norm(f)_I , $
其中 $norm(f)_2$ 是各纤维平方和的上确界开方，$norm(f)_r$ 是约化范数。]

#proof[逐点公式在开双截面上是有限和，故 $pi_x(f)$ 有界；对合的相容性给出 $*$-同态，取闭包即得 $C^*$-代数，Fourier 系数则由矩阵元读出。]

#theorem[正定函数与 Schur 乘子][函数 $k : G -> bb(C)$ 称为正定的，若对每个 $x in G^{(0)}$ 与任意有限族 $gamma_1, dots, gamma_n in G_x$，矩阵 $lr((k(gamma_i gamma_j^(-1))))_(i j)$ 半正定。连续有界的正定函数按逐点乘法诱导有界的完全正映射 $M_k : C_r^*(Sigma; G) -> C_r^*(Sigma; G)$，其 Fourier 系数截面为 $k dot j(a)$；并且
$ norm(M_k) = "sup"_(x in G^{(0)}) abs(k(x)) , $
它也等于 $abs(k)$ 在 $G$ 上的上确界。
若 $k$ 紧支集，则 $M_k(a)$ 落在 $C_c(Sigma; G)$ 的像中。若 $psi$ 是条件负定函数而 $t >= 0$，则 $gamma mapsto e^(-t psi(gamma))$ 正定。]

自由群提供了具体例子：有限生成自由群的词长球有限，约化词长度量条件负定，因而指数核正定；两个生成元的自由群上，简单随机游走的 Markov 算子范数不超过 $sqrt(3) slash 2$，Haagerup 不等式用 $ell^2$-范数控制左卷积算子；Sanov 嵌入则给出递降的正规同余子群列。

#theorem[HLS 群胚与开支集逼近的失败][设 $Gamma$ 为离散群，$(K_n)$ 为递降的正规子群列且 $inter.big_(n in bb(N)) K_n = \{1\}$。相应的 HLS 群胚以 $bb(N) union \{infinity\}$ 为单位空间，纤维为 $Gamma_n = Gamma slash K_n$ 与 $Gamma_infinity = Gamma$；它是局部紧 Hausdorff 平展群胚，而 $G_(bb(N)) = union.sq.big_(n in bb(N)) Gamma_n$ 是其开不变子群胚。取 $Gamma = bb(F)_2$ 与 $2$-进同余子群列，令 $f_0$ 为四个对称生成元的特征截面之和，$a = phi(Pi(f_0))$，$phi(t) = "max" \{0, t - 2 sqrt(3)\}$。由 Kesten 谱界有 $pi_infinity(a) = 0$，且 $a$ 的开支集落在 $G_(bb(N))$ 内；但每个有限纤维上 $norm(pi_n(a)) >= 4 - 2 sqrt(3)$，故 $a$ 不属于 $C_c(G_(bb(N)))$ 按约化范数取的闭包。]

可均性给出相反方向的结果。拓扑群胚称为拓扑可均的，若对任意紧集与 $epsilon > 0$ 存在连续紧支集实函数 $xi$，其各纤维平方和不超过 $1$，且对称卷积 $k_xi$ 在该紧集上一致逼近单位空间。紧 Hausdorff 平展群胚总是拓扑可均的，单对象群胚拓扑可均当且仅当相应的离散群可均，自由群则不可均。拓扑可均时，$C_r^*(Sigma; G)$ 的任一元素都可由支集含于任意给定开集的紧支集截面按约化范数逼近。反过来，在 $sigma$-紧的局部紧 Hausdorff 平展群胚上，Haagerup 性质等价于存在局部真负型函数，且在 $G^{(0)} != G$ 时可取非零者。

最后，给定长度函数 $L$，加权 Sobolev–Schwartz 范数 $norm(f)_(2,p,L)$ 是各纤维上 $sum norm(f(gamma))^2 (1 + L(gamma))^(2p)$ 的上确界开方；$H^{2,L,p}(Sigma; G)$ 是紧支集截面在此范数下的闭包，Schwartz 空间为 $inter.big_p H^(2,L,p)$，且 $norm(f)_(2,p,L) = norm((1 + L)^p f)_2$。若存在 $c > 0$ 与 $p >= 1$ 使 $norm(g)_r <= c norm(g)_(2,p,L)$ 对一切紧支集截面成立，则 $H^(2,L,p)$ 有界地单射嵌入 $C_r^*(Sigma; G)$。

== 实 $C^*$-代数的范数唯一性与有限维分类

实 $C^*$-代数是实数域上含单位元且完备的赋范 $*$-代数，它同时满足 $C^*$-恒等式与一条把范数同平方和联系起来的正性条件。

#definition[实 $C^*$-代数][设 $A$ 是含单位元的完备赋范实 $*$-代数。若对任意 $x in A$ 有
$ norm(x^* x) = norm(x)^2 $
且对任意 $a, b in A$ 有
$ norm(a)^2 <= norm(a^* a + b^* b) $，
则称 $A$ 为实 $C^*$-代数。]

正性条件对两个加数是对称的：交换 $a$ 与 $b$ 的角色即得 $norm(b)^2 <= norm(a^* a + b^* b)$，再结合 $C^*$-恒等式便得到平方和的范数单调性 $norm(a^* a) <= norm(a^* a + b^* b)$。特别地，$a^* a + b^* b = 0$ 当且仅当 $a = b = 0$。对自伴元 $h$ 有 $norm(h^2) = norm(h)^2$，反复平方给出
$ norm((x^* x)^(2^k)) = norm(x)^(2^(k+1)) $，
这是把范数估计传递到高次幂的基本工具。

#lemma[正单位元引理][设 $A$ 为实 $C^*$-代数。则对每个 $a in A$，元素 $1 + a^* a$ 可逆，并且
$ norm((1 + a^* a)^(-1)) <= 1 $。]

#proof[平方和范数的单调性与 $C^*$-恒等式给出 $1 + a^* a$ 的下界，可逆性由此经由谱半径推出；逆元的范数界由 $norm(1 + a^* a) >= 1$ 结合反复平方的公式得到。]

作为直接推论，$1 + (e^* - e)(e - e^*)$ 对任意 $e in A$ 都可逆，这一事实是下文构造投影的关键。

#example[实 $C^*$-代数的例子][实数域 $bb(R)$ 与取共轭为对合的复数域 $bb(C)$ 都是实 $C^*$-代数；任意含单位元的复 $C^*$-代数把标量限制到 $bb(R)$ 之后也是实 $C^*$-代数。对 $bb(K)$ 等于 $bb(R)$、$bb(C)$ 或四元数代数 $bb(H)$，矩阵代数 $M_n(bb(K))$ 配上 $ell^2$ 算子范数是实 $C^*$-代数。实 $C^*$-代数的直积，以及实 $C^*$-代数的范数闭实 $*$-子代数，仍是实 $C^*$-代数。]

有限维性使实 $C^*$-代数上的范数被代数结构唯一确定。

#theorem[范数唯一性][设 $A$ 为有限维实 $C^*$-代数，$B$ 为实 $C^*$-代数。则任一含单位元的实 $*$-代数同态 $phi : A -> B$ 都是压缩的，即 $norm(phi(x)) <= norm(x)$。若 $B$ 也是有限维的且 $phi$ 是同构，则 $phi$ 保持范数，因而是等距同构。]

#proof[同态把 $1 + a^* a$ 映为 $1 + phi(a)^* phi(a)$，正单位元引理及其逆元的范数估计经由谱半径传递到像上；有限维性使谱半径与范数一致，于是得到压缩性。对同构反向应用即得等距。]

在有限维情形，可以借自伴投影把代数切成最简单的块。

#lemma[Kaplansky 投影引理][设 $A$ 为实 $C^*$-代数，$e in A$ 为幂等元。则存在自伴投影 $p$ 满足 $p e = e$ 与 $e p = p$，从而 $p A = e A$；对称地存在自伴投影 $q$ 满足 $q e = q$ 与 $e q = e$，从而 $A q = A e$。]

#proof[把 $e$ 与其伴随之差代入正单位元引理，得到可逆元 $1 + (e^* - e)(e - e^*)$，用它对 $e$ 作修正即得自伴投影；左右两种修正分别给出 $p$ 与 $q$，所述等式以及理想的等式随后直接验证。]

自伴投影 $p$ 的角 $p A p$ 以 $p$ 为单位元，仍是实 $C^*$-代数。设 $A$ 为非平凡的有限维实 $C^*$-代数，则存在非零自伴投影 $p$ 使 $p A p$ 是除环；更进一步，$A$ 中存在有限个两两正交且和为 $1$ 的非零自伴投影，其各自的角都是除环。在除环角中，每个自伴元都是 $p$ 的实数倍，每个 $x^* x$ 都是 $p$ 的非负实数倍，并在 $x != 0$ 时严格为正；由此可见除环角作为实 $*$-代数只能同构于 $bb(R)$、$bb(C)$ 或 $bb(H)$。

#theorem[有限维单实 $C^*$-代数的分类][每个单的有限维实 $C^*$-代数，作为实 $*$-代数同构于某个矩阵代数 $M_n(bb(K))$，其中 $bb(K)$ 取遍 $bb(R)$、$bb(C)$ 与 $bb(H)$；并且该同构可以取为等距的。]

#proof[取极小投影 $p$，单性迫使 $A$ 同构于除环角 $p A p$ 上的矩阵代数，而除环角已归为三种数系。等距性则由范数唯一性定理得到，因为两端都是有限维的。]

例如 $M_2(bb(R))$ 是单的有限维实 $C^*$-代数，其实维数为 $4$。

== $C^*$-范畴与 $C^*$-代数的连续模型论

#definition[$C^*$-范畴][
复线性范畴 $cal(A)$ 称为 $C^*$-范畴，若各态射空间 $cal(A)(x, y)$ 是复 Banach 空间，带对合 $a^*$，复合双线性，满足 $norm(a^* a) = norm(a)^2$，且 $cal(A)(x, x)$ 的最小单位化中的正元皆形如 $b^* b$。每个对象都有恒等态射时称其含幺。
]

含幺 $C^*$-范畴中，$u : x -> y$ 称为等距的，若 $u^* u = "id"_x$；若还有 $u u^* = "id"_y$ 则称为酉的；自伴幂等元称为投影。

#theorem[函子的刚性][
设 $F : cal(A) -> cal(B)$ 为保持复合、对合与复线性结构的 $C^*$-函子。则 $F$ 在每个态射空间上自动压缩；若它逐空间单射，则是等距嵌入。此外，$C^*$-范数由态射空间、复合与对合唯一确定。
]
#proof[
压缩性由 $C^*$-恒等式与正元的谱刻画推出，单射函子因而保范数；范数的唯一性则来自正元的范数等于其谱半径。
]

可逆态射 $a$ 的极修正 $a (a^* a)^(-1/2)$ 是酉同构，任意态射可分解为 $u = v (u^* u)^(1/4)$ 且 $norm(v)^2 <= norm(u)$。反范畴与单对象范畴（非含幺 $C^*$-代数）保持这些性质。

#proposition[加法包络][
任意 $C^*$-范畴 $cal(A)$ 有加法包络 $cal(A)^plus$：对象为对象的有限列，$x_1, dots, x_n$ 到 $y_1, dots, y_m$ 的态射是矩阵 $(a_(i j))$，$a_(i j) in cal(A)(x_j, y_i)$。单点嵌入满、忠实且等距；$cal(A)^plus$ 含幺当且仅当 $cal(A)$ 含幺，其中每个有限列是其单点的 $*$-直和，直和在酉同构下唯一。
]

给定到含幺 $C^*$-范畴的函子及相容的直和系，该函子唯一地延拓到加法包络。投影 $p$ 若可写成 $v v^*$（$v$ 等距）则称可分裂。幂等完备化 $cal(A)^natural$ 以对 $(x, p)$ 为对象，以满足 $q a p = a$ 的态射为 $(x, p) -> (y, q)$ 的态射；典范函子保单位、满、忠实且等距，$cal(A)^natural$ 总是含幺且幂等完备，$cal(A)$ 幂等完备当且仅当它与 $cal(A)^natural$ 酉等价。

双边 $C^*$-理想是态射空间的范数闭复线性子空间族，对左右复合与对合封闭；若被其中态射左零化的态射必为零，则称本质。由它生成的相对拓扑由半范数 $norm(a b)$、$norm(c a)$ 生成，弱于范数拓扑，本质时是 Hausdorff 的。两个含幺 $C^*$-范畴酉等价当且仅当 $C^*$-等价。

群 $Gamma$ 的群 $*$-代数 $bb(C)[Gamma]$ 上所有 $C^*$-半范数的上确界给出泛半范数，其分离完备化是全群 $C^*$-代数 $C^*(Gamma)$。

#theorem[全群 $C^*$-代数的泛性质][
对任意含幺 $C^*$-代数 $A$，$Gamma$ 在 $A$ 中的酉表示与保单位 $*$-同态 $C^*(Gamma) -> A$ 一一对应；群同态诱导函子式的 $*$-同态，群同构诱导 $*$-同构。
]

左正则表示像的范数闭包是约化群 $C^*$-代数 $C_r^*(Gamma)$，典范映射 $C^*(Gamma) -> C_r^*(Gamma)$ 满射，且其中算子与右正则平移算子交换。每个可分含幺 $C^*$-代数都是可数生成自由群的全群 $C^*$-代数的满同态像。

以 $A^(**)$ 记含幺 $C^*$-代数 $A$ 的 Banach 双对偶，赋弱 $*$ 拓扑。保单位完全正映射自动压缩，矩阵 $mat(delim: "(", 1, a; a^*, 1)$ 正当且仅当 $norm(a) <= 1$。若对每个单射保单位 $*$-同态 $iota : A -> B$ 都有保单位完全正映射 $Phi : B -> A^(**)$ 使 $Phi(iota(a))$ 为 $a$ 的典范像，则称 $A$ 有弱期望性质；作为这类代数的满同态像的代数称为有 QWEP。由 Arveson 扩张定理，$M_k(bb(C))$、有限维矩阵代数的 $ell^infinity$-乘积以及任意 Hilbert 空间上的 $cal(B)(H)$ 都有弱期望性质。

有界乘积 $product_(i in I)^(ell^infinity) A_i$ 是含幺 $C^*$-代数，坐标投影是满的保单位 $*$-同态。沿超滤子 $omega$ 取坐标范数的超极限，其零空间是闭双边 $*$-理想，相应的商是超积 $product_omega A_i$，商范数正是该超极限；超幂的对角嵌入等距，且 $M_k(product_omega A_i)$ 与 $product_omega M_k(A_i)$ 自然 $*$-同构。

连续一阶逻辑的公式由 $*$-代数项的范数、连续联结词以及闭单位球上的上确界、下确界量词构成。

#theorem[Łoś 定理][
若 $phi$ 在各 $A_i$ 中按单位球内的代表元求值，则 $phi$ 在超积 $product_omega A_i$ 中的值等于这些坐标值的超极限。特别地，每个含幺 $C^*$-代数与它的任一超幂初等等价。
]
#proof[
公式求值在闭单位球上一致连续，项与联结词有一致范数界。量词情形用单位球提升引理把代表元取在单位球内，再由商范数公式得到。
]

两个代数初等等价，指每个连续句在二者中的取值相同。类 $cal(P)$ 可公理化，指存在句子集 $T$ 使 $cal(P)$ 恰由满足 $T$ 的代数组成。单射保单位 $*$-同态若保持所有存在公式则称为存在嵌入；非平凡代数若其任意单射保单位 $*$-同态都是存在嵌入，则称存在闭。同态 $iota : A -> B$ 是存在嵌入，当且仅当存在超滤子 $omega$ 与单射 $*$-同态 $phi : B -> A^omega$ 使 $phi compose iota$ 为对角嵌入。由此每个存在嵌入相对弱单射，每个存在闭代数有弱期望性质与 QWEP。初等嵌入链的有向并仍是初等嵌入，单射保单位 $*$-同态的链有 $C^*$-归纳极限。

#theorem[连续 Chang–Łoś–Suszko 定理][
含幺 $C^*$-代数的类 $cal(P)$ 是 $forall exists$-可公理化的，当且仅当它可公理化且对闭 $*$-子代数的有向并封闭。
]

给定无限基数 $theta$，令 $mu$ 为满足 $2^theta < 2^mu$ 的最小基数。在由小于 $mu$ 的分离表构成的指标集上存在小于 $mu$-一致的标签族与有界值见证函数族，该性质在标签族的交、见证族的并与滤子的下确界下保持；加入至多 $kappa$ 个见证函数至多去掉 $kappa$ 个标签。

== 消失阶、平坦函数与高阶微分估计

设 $E$ 为实赋范空间，$f : bb(R) -> E$ 为光滑映射。把 $f$ 在一点处的各阶导数看成一个形式 jet，可以区分两类奇性：有限阶的消失与无限阶的消失。

#definition[消失阶与平坦性][
设 $f : bb(R) -> E$ 在 $x_0$ 处光滑。若对所有 $k < m$ 有 $f^(k)(x_0) = 0$ 而 $f^(m)(x_0) != 0$，则称 $f$ 在 $x_0$ 处的消失阶为 $m$。若对所有 $k$ 都有 $f^(k)(x_0) = 0$，则称 $f$ 在 $x_0$ 处平坦。
]

消失阶是局部性质：它只依赖于 $f$ 在 $x_0$ 附近的取值，因而在局部相等的函数之间不变。求导把正的消失阶降低一阶；左乘在 $x_0$ 处非零的光滑标量函数不改变消失阶；对实值函数，乘积的消失阶等于两者之和，首项由
$ (f g)^(m+n)(x_0) = binom(m+n, m) f^(m)(x_0) g^(n)(x_0) $
给出。与导数在 $x_0$ 处非零的光滑映射复合同样保持消失阶。平坦性则对加法、左乘任意光滑标量函数、逐阶求导以及任意光滑拉回封闭；特别地，消失阶有限的函数不可能平坦。

#theorem[一维 Hadamard 分解与 Borel 引理][
设 $E$ 完备，$f : bb(R) -> E$ 在 $x_0$ 处光滑，且所有低于 $m$ 阶的导数在 $x_0$ 处消失。则存在 $x_0$ 的邻域以及光滑映射 $g$，使在该邻域上 $f(x) = (x - x_0)^m g(x)$。若 $f$ 在 $bb(R)$ 上整体光滑且在 $0$ 处满足同样的消失条件，则可取整体光滑的 $g$ 使 $f(x) = x^m g(x)$ 对一切 $x$ 成立。反过来，对任意实 Banach 空间 $E$、任意序列 $(a_k)_(k in bb(N))$ 与任意基点 $x_0$，都存在整体光滑的 $f : bb(R) -> E$ 使 $f^(k)(x_0) = a_k$ 对所有 $k$ 成立。
]

#proof[分解由带积分余项的一维 Taylor 公式给出：把 $f$ 写成 $(x - x_0)^m$ 与一个由积分定义的函数之积，所得因子光滑；整体情形再用截断构造。Borel 引理把一串在 $x_0$ 处具有给定 jet 的 Taylor 多项式叠加起来，每个多项式只在 $x_0$ 的一个小邻域之外被光滑截断函数抹平，并使各阶导数在 $x_0$ 处的贡献恰为 $a_k$。]

平坦性还具有定量的刻画：$f$ 在 $x_0$ 处平坦，当且仅当对每个 $k$ 都有 $f(x) = o(abs(x - x_0)^k)$；等价地，$f(x_0) = 0$ 且 $norm(f(x)) / abs(x - x_0)^k -> 0$。在欧氏空间上，这又等价于所有各阶坐标偏导数在 $x_0$ 处消失。典型例子是 $x |-> e^(-1/x^2)$（$x > 0$，其余处取零）的粘合函数，它在 $0$ 处光滑平坦；单项式在 $0$ 处都不平坦。

高阶导数的组合规律由 Faà di Bruno 公式给出。

#theorem[Faà di Bruno 公式][
设 $bb(K)$ 为非平凡赋范域，$h, g : bb(K) -> bb(K)$ 在 $x$ 处 $n$ 次连续可微，记 $u(x) = h(g(x))$。令 $cal(P)_n$ 为满足 $sum_(i=1)^n i c_i = n$ 的重数向量 $(c_1, dots, c_n)$ 的集合，并记 $abs(c) = sum_(i=1)^n c_i$。则
$ u^(n)(x) = sum_(c in cal(P)_n) frac(n!, product_(i=1)^n c_i! (i!)^(c_i)) h^(abs(c))(g(x)) product_(i=1)^n (g^(i)(x))^(c_i) $
且右端各系数均为整数。
]

对复合映射的迭代导数作多重线性展开并按重数归并即可。公式的主部可以分离出来：$n >= 1$ 时含有 $g^(n)$ 的唯一项是 $h'(g(x)) g^(n)(x)$，$n >= 2$ 时含有 $h^(n)$ 的唯一项是 $h^(n)(g(x)) (g'(x))^n$，其余各项只含低阶导数。若各阶导数满足 $norm(h^(j)(g(x))) <= M_h$ 与 $norm(g^(i)(x)) <= M_g$（$1 <= i, j <= n$），则 $norm(u^(n)(x))$ 由相应的显式 Faà di Bruno 多项式控制。取 $h = exp$ 可得指数的 Bell 多项式公式，并由此推出正函数平方根的各阶导数。

#theorem[闭球上的定量压缩根定理][
设 $E_1$ 完备，$L : E_1 -> E_2$ 为可逆连续线性算子，记 $gamma = norm(L^(-1))$。设 $g : E_1 -> E_2$ 在闭球 $overline(B)(x_0, r)$ 上 Fréchet 可微，且在球内每一点满足 $norm(D g(x) - L) <= epsilon$，其中 $epsilon gamma < 1$。若 $y in E_2$ 满足 $norm(g(x_0) - y) <= r (1 - gamma epsilon) / gamma$，则闭球内存在唯一的 $theta$ 使 $g(theta) = y$，并且 $norm(theta - x_0) <= gamma norm(g(x_0) - y)$。
]

#proof[导数与 $L$ 的偏差给出一阶线性近似估计，于是 $x |-> x - L^(-1)(g(x) - y)$ 把闭球映入自身并以 $gamma epsilon$ 为压缩系数；应用压缩映射原理即得存在唯一性，位移估计来自同一条线性近似不等式。]

取 $g$ 为 $C^1$ 映射或有限维矩阵映射，即得相应的不动点型结论。阈值是精确的：常值函数 $1$ 在 $L$ 为恒等、$epsilon = 1$ 时没有根，而仿射映射 $x |-> x + 2$ 在单位球上表明残差条件不可减弱。

隐函数一侧的结论与上述压缩论证同源。

#theorem[解析隐函数定理][
设 $bb(K)$ 为完备非平凡赋范域，$E, F$ 为其上的 Banach 空间，$G$ 为赋范空间，$f : E times F -> G$ 在 $(x_0, y_0)$ 处解析，$f(x_0, y_0) = z_0$，且偏导数 $L = D_2 f(x_0, y_0) : F -> G$ 可逆。则存在 $x_0$ 的开邻域 $U$、$y_0$ 的开邻域 $V$ 以及解析映射 $h : U -> V$，使 $h(x_0) = y_0$ 且 $f(x, h(x)) = z_0$ 对一切 $x in U$ 成立；此外 $D h(x_0) = - L^(-1) D_1 f(x_0, y_0)$。
]

解在局部是唯一的：任何在 $x_0$ 附近连续并满足同一方程的分支都与 $h$ 重合，因而自动解析。其一维标量形式只要求 $partial_y f(x_0, y_0) != 0$，平面上的 $C^1$ 隐函数定理与约束极值的 Lagrange 乘子条件都是它的特例；而当导数只满射时，Lyusternik 定理给出水平集在一点处的正切锥等于导数的核。条件不可省去：$f(x, y) = y^2 - x$ 在原点处竖直偏导数为零，此时不存在局部单值分支。

#corollary[Taylor 余项界与导数插值][
设 $f : E -> F$ 为 $C^3$ 且 $F$ 完备，记二阶余项 $R_2 f(x, h) = f(x + h) - f(x) - D f(x) h - frac(1, 2) D^2 f(x)(h, h)$。则
$ R_2 f(x, h) = frac(1, 2) integral_0^1 (1 - t)^2 D^3 f(x + t h)(h, h, h) dif t $
从而当三阶导数一致有界时 $norm(R_2 f(x, h)) <= frac(1, 6) norm(h)^3$。若 $f$ 为 $C^4$ 且四阶导数沿线段有界于 $M$，则三阶余项满足 $norm(R_3 f(x, h)) <= frac(M, 24) norm(h)^4$。
]

#proof[对 $t |-> f(x + t h)$ 反复应用微积分基本定理即得积分表示；把一致有界代入被积函数即得两个估计。常数 $1/24$ 是精确的，它在 $t |-> t^4$ 上取到等号。]

同一类估计也给出紧区间上的 Cartan–Gorny 导数插值：若 $g in C^m([a, b], F)$ 满足 $norm(g) <= G_0$ 与 $norm(g^(m)) <= G_m$，则每个中间阶 $1 <= l < m$ 的导数在区间上由 $G_0$、$G_m$ 与区间长度控制，其证明在内点匹配的子区间上作 Taylor 逼近，再经仿射变换与 Markov 型端点估计得到。

== 高阶导数、隐函数与水平集分析

设 $bb(K)$ 为非平凡赋范域，$F$ 为其上的赋范空间。对 $f : bb(K) -> F$ 与 $x in bb(K)$，可以逐点地定义任意阶的可微性。

#definition[逐点高阶可微性][称 $f$ 在 $x$ 处逐点 $n$ 阶可微，若 $n = 0$ 时无条件成立，$n = 1$ 时 $f$ 在 $x$ 处可微，而 $n = m + 2$ 时 $f$ 在 $x$ 的某邻域上处处可微，并且导函数 $f'$ 在 $x$ 处逐点 $m + 1$ 阶可微。]

这一条件关于阶数单调：$(n + 1)$ 阶逐点可微蕴含 $f$ 在 $x$ 的某邻域上逐点 $n$ 阶可微；它只依赖于 $f$ 在 $x$ 处的芽，并对逐点加法、数乘、赋范代数中的逐点乘法、非零点处的倒数以及与 $C^n$ 外层函数的复合封闭。$C^n$ 正则性蕴含逐点 $n$ 阶可微性，反之则不然：$x |-> x^2 sin(1 slash x)$（在 $0$ 处取 $0$）在 $0$ 处逐点一阶可微，其导数却在 $0$ 处不连续。在逐点 $n$ 阶可微的前提下，$k$ 阶迭代导数 $f^{(k)}$ 在 $x$ 处逐点 $n - k$ 阶可微，并满足线性律、二元 Leibniz 法则以及商的 $n$ 阶导数的 Xenophontos 递推公式。

#theorem[Peano 型 Taylor 定理][设 $E$ 为实赋范空间，$f : bb(R) -> E$，$n >= 1$，且 $f$ 在 $x_0$ 处逐点 $n$ 阶可微。则当 $x -> x_0$ 时，
$ f(x) - sum_(k=0)^n frac(f^{(k)}(x_0), k!) (x - x_0)^k = o((x - x_0)^n). $]

#proof[对 $n$ 归纳。归纳步骤中把 $f$ 与其 $(n-1)$ 阶 Taylor 多项式之差除以 $(x - x_0)^n$，利用该差在 $x_0$ 处的逐点可微性把极限化为低一阶的情形。]

对实值函数，这等价于差商 $(f(x) - T_n(x)) slash (x - x_0)^n$ 在 $x -> x_0$ 时趋于 $0$。二阶情形在一般赋范空间中有定量形式：若 $f$ 二阶连续可微且值域完备，记 $R_2(x, h) = f(x + h) - f(x) - D f(x) h - frac(1, 2) D^2 f(x)(h, h)$，则 $R_2$ 有沿线段的积分表示。由此，若线段上 $norm(D^2 f(x + t h) - D^2 f(x)) <= M$，则 $norm(R_2(x, h)) <= frac(1, 2) M norm(h)^2$；若 $D^2 f$ 为 $M_3$-Lipschitz，则 $norm(R_2(x, h)) <= frac(1, 6) M_3 norm(h)^3$，常数 $1 slash 6$ 由 $t |-> t^3 slash 6$ 取到。局部极小处的二阶比较：若 $u - psi$ 在 $x_0$ 处取极小，则沿任意方向 $d$ 有 $D^2 psi(x_0)(d, d) <= D^2 u(x_0)(d, d)$。

单调函数的一维理论给出导数的积分控制。

#theorem[Saks 导数不等式][设 $f$ 在 $[a, b]$ 上单调，则 $f$ 在 $(a, b)$ 上几乎处处可微且导数非负，并且
$ integral_a^b f'(t) dif t <= f(b) - f(a). $
若 $S$ 在 $[a, b]$ 上单调且 $S(a) > 0$，则
$ integral_a^b frac(S'(t), S(t)) dif t <= log frac(S(b), S(a)). $]

#proof[第一个不等式由单调函数的 Vitali 覆盖论证与几乎处处可微性得到；对数情形对 $log S$ 应用同一结论。]

仿射函数与指数函数分别使两式取等，阶跃函数给出严格不等式，故一般不能改为等式。中点 Riemann 和对 $(0, 1)$ 上单调可积的函数收敛到其积分，无需端点附近有界；用于分位数函数即得均值的逼近。

Lipschitz 常数与导数之间有精确对应。

#theorem[强 Rademacher 定理][设 $E, F$ 为有限维实赋范空间，$mu$ 为 $E$ 上的加性 Haar 测度。若 $f : E -> F$ 全局 Lipschitz，则 $f$ 的最小全局 Lipschitz 常数等于 $norm(D f)$ 关于 $mu$ 的本性上确界；在内积空间上，对实值函数可把右端换成梯度范数的本性上确界。]

#proof[逐点有 $norm(D f(x))$ 不超过 Lipschitz 半范数；反向不等式由几乎处处可微性与沿线段的积分公式推出。]

局部 Lipschitz 映射几乎处处 Fréchet 可微。$C^1$ 映射族在 Lipschitz 半范数收敛并逐点收敛下封闭；欧氏范数的最优常数为 $1$，而它在原点不可微，故不在此闭包中。

隐函数定理可以只对参数方向的连续性作假设。

#theorem[连续参数隐函数定理][设 $X$ 为拓扑空间，$Y$ 为 Banach 空间，$Z$ 为赋范空间，$F : U times V -> Z$ 在开集 $U times V$ 上连续，$F(x_0, y_0) = 0$，且 $y |-> F(x_0, y)$ 在 $y_0$ 处 Fréchet 可微、其导数 $D_2 F(x_0, y_0)$ 为线性同构。则存在 $x_0$ 的开邻域 $U_0$ 与连续映射 $g : U_0 -> V$，使得 $g(x_0) = y_0$ 且对一切 $x in U_0$ 有 $F(x, g(x)) = 0$。]

#proof[在以 $y_0$ 为心的闭球上构造 Newton 型压缩映射，其压缩常数由 $D_2 F(x_0, y_0)$ 的逆的范数控制；参数的连续性保证压缩条件在 $x_0$ 的邻域上一致成立，再取极限得到连续的解。]

定量版本给出球半径、解的 Lipschitz 界以及解在球上的唯一性；更弱的版本只要求基点切片 $x |-> F(x, y_0)$ 在 $x_0$ 处连续。例 $F(x, y) = y + abs(x)$ 满足上述条件，尽管它在原点不可联合可微；$F(x, y) = y^2 - x$ 说明 $D_2 F(x_0, y_0)$ 可逆不可省。同源的 Graves 定理断言：若 Banach 空间之间的映射在 $x_0$ 处的严格 Fréchet 导数是满射，则它把 $x_0$ 的每个邻域映成 $f(x_0)$ 的邻域。

最后考虑沿正则零点集的除法。设 $E$ 为实 Hilbert 空间，$G$ 为实 Banach 空间，$phi : E -> bb(R)$，$F : E -> G$。定义水平集商 $Q$：当 $phi(x) != 0$ 时令 $Q(x) = phi(x)^(-1) F(x)$，当 $phi(x) = 0$ 时令 $Q(x) = norm(gradient phi(x))^(-2) D F(x)(gradient phi(x))$。

#theorem[水平集 Hadamard 商定理][设 $U subset E$ 开，$phi$ 与 $F$ 在 $U$ 上属于 $C^{k+1}$，$phi$ 的导数在其每个零点处非零，且 $F$ 在 $phi$ 的每个零点处为零。则 $Q$ 在 $U$ 上属于 $C^k$；在 $C^2$ 情形下，$Q$ 在 $U$ 的每个紧子集上 Lipschitz。]

#proof[在零点 $x$ 附近把 $F$ 写成 $phi$ 乘以连续函数：$y |-> phi(y) g(y)$ 在 $x$ 处可微且导数为 $g(x) D phi(x)$，此处只需 $g$ 连续；再由 $D phi(x)$ 非零与局部坐标化得到光滑性与 Lipschitz 性。]

一维时，在单零点处 $Q = f' slash phi'$。两例说明假设不可省：$phi(x) = x^2$、$F(x) = x$ 与 $phi(x) = x$、$F(x) = 1$ 的商都在原点不连续。正则零点集的法向也有刚性：若两个函数的非负超水平集在 $x$ 附近重合且梯度均非零，则其梯度严格正共线。

平面上，偏导由切片的一维导数给出，$C^1$ 映射的 Fréchet 导数由两个偏导重构，$C^2$ 映射的二阶混合偏导相等；闭的 $C^n$ 1-形式在开凸矩形上具有 $C^{n+1}$ 势，而非闭形式 $y dif z$ 没有 $C^2$ 势。多重指标偏导在 $C^2$ 映射上可交换，且脊函数满足 $partial^alpha sigma(lr(chevron.l w, x chevron.r) + b) = w^alpha sigma^((abs(alpha)))(lr(chevron.l w, x chevron.r) + b)$。三维向量分析中的恒等式、一维 $C^2$ Whitney 延拓、逐次反导数的奇偶阻碍与径向势的凸性，均由 Taylor 展开与积分公式得到。

== 绝对单调函数、伴随灵敏度与曲线坐标

#definition[绝对单调函数][设 $s subset.eq bb(R)$，$f : bb(R) -> bb(R)$。若对每个 $n in bb(N)$，$f$ 在 $s$ 内有 $n$ 阶导数 $f^((n))$，且 $f^((n))(x) >= 0$ 对一切 $x in s$ 成立，则称 $f$ 在 $s$ 上绝对单调。]

反射 $u |-> f(-u)$ 把 $s$ 上的绝对单调函数对应为 $-s$ 上的完全单调函数。开集上的刻画是：$f$ 在开集 $s$ 上绝对单调当且仅当 $f$ 在 $s$ 上属于 $C^infinity$ 且各阶导数非负。绝对单调性对限制到子集与求和封闭，在唯一可微集或开集上对乘积与自然数幂封闭；绝对单调函数非负，在凸集上单调不减，各阶导数仍绝对单调。例子有非负常数、指数函数与 $[0, infinity)$ 上非负系数的多项式；$x - x^2$ 说明条件不可减弱。

对 $R > 0$ 及 $(0, R)$ 上绝对单调的 $U$，令
$ a_n = frac(inf_(0 < x < R) U^((n))(x), n!) $
并称 $sum_(n >= 0) a_n X^n$ 为 $U$ 的典范原点级数。

#theorem[Bernstein 解析性定理][若 $U$ 在 $(0, R)$ 上绝对单调，则其典范原点级数的系数非负、收敛半径至少为 $R$，且对每个 $x in (0, R)$ 有
$ U(x) = sum_(n >= 0) a_n x^n . $
该级数在 $(-R, R)$ 上实解析，给出 $U$ 的典范实解析延拓。反之，系数非负且收敛半径至少为 $R$ 的幂级数，在 $[0, R)$ 的任意子集上取值绝对单调；表示 $U$ 的幂级数唯一。]

#proof[各阶导数在 $(0, R)$ 上单调不减，故下确界是 $0$ 右侧的极限且非负。对 $0 < x < r < R$，$n$ 阶 Taylor 余项不超过 $(x / r)^n U(r)$，令 $n -> infinity$ 即得级数表示。]

实区间上的 Vivanti–Pringsheim 延拓断言：非负系数幂级数若有正的收敛半径，并在 $0$ 的右邻域上与 $(0, S)$ 上的实解析函数一致，则其收敛半径至少为 $S$。

设 $F : bb(R)^N -> E$ 取值于实赋范空间。其第 $i$ 个坐标偏导数 $partial_i F(x)$ 是把第 $i$ 个坐标换成 $t$ 所得一元函数在 $x_i$ 处的导数。对 $C^1$ 映射有 $D F(x) v = sum_i v_i partial_i F(x)$；$C^2$ 时混合偏导可交换；开凸坐标盒上坐标偏导数全为零则函数为常数；矩阵值映射的逆满足 $partial_i (B^(-1))(x) = - B(x)^(-1) (partial_i B)(x) B(x)^(-1)$。

#theorem[矩形 Poincaré 引理][设 $U = product_i I_i$ 为 $bb(R)^N$ 中的开凸坐标盒，$x_0 in U$，$F = (F_1, dots, F_N)$ 为 $U$ 上取值于 $E$ 的闭 $C^1$ 1-形式，即 $partial_i F_j = partial_j F_i$。则对任意给定的 $c_0 in E$，存在 $U$ 上的 $C^2$ 势 $G$，使 $G(x_0) = c_0$ 且 $partial_i G = F_i$。可取
$ G(x) = c_0 + sum_(k=1)^N integral_(x_(0, k))^(x_k) F_k (gamma_k (t)) dif t , $
其中 $gamma_k (t)$ 是沿坐标轴逐段折向 $x$ 的路径。]

闭标量 1-形式 $a$ 另有乘法形式：存在严格正的 $C^2$ 函数 $h$ 使 $partial_i h = a_i h$。

设状态与控制变量分别取值于 $bb(R)^n$ 与 $bb(R)^m$，$g(x, u) = 0$ 为状态方程，$c(x, u)$ 为代价，$r$ 为向量值输出，$nabla_x$ 与 $nabla_u$ 表示按坐标取的梯度或 Jacobi 矩阵。

#theorem[伴随灵敏度公式][设 $g$ 在 $(x_0, u_0)$ 的邻域上属于 $C^n$（$n >= 1$），$g(x_0, u_0) = 0$ 且 $nabla_x g(x_0, u_0)$ 可逆。则存在 $u_0$ 的开邻域及其上的 $C^n$ 状态映射 $x = x(u)$，使 $g(x(u), u) = 0$；在 $nabla_x g$ 可逆的点处，
$ S = - (nabla_x g)^(-1) nabla_u g $
是 $x(u)$ 的 Jacobi 矩阵。记 $ell(x, u, lambda) = c(x, u) + g(x, u) dot lambda$，并由 $(nabla_x g)^top lambda = - nabla_x c$ 确定伴随乘子，则
$ nabla_u (c(x(u), u)) = nabla_u c + lambda^top nabla_u g , quad nabla_u (r(x(u), u)) = nabla_u r + (nabla_x r) S . $
若 $c, g$ 为 $C^2$，记 $H$ 为 $ell$ 的各 Hessian 块，则约化 Hessian 为
$ H_(u u) + H_(u x) S + S^top H_(x u) + S^top H_(x x) S . $
二阶伴随方程 $(nabla_x g)^top psi = - (H_(x u) w + H_(x x) z)$ 唯一可解，并由此给出约化 Hessian 与向量的乘积。]

#proof[隐函数定理给出状态分支；对 $g(x(u), u) = 0$ 求导得 $S$。一阶公式由 $ell$ 的驻点条件与链式法则得到；二阶公式对驻点方程再求一次导，并把 $nabla_u x = S$ 代入。]

前向切向方程 $(nabla_x g) z + (nabla_u g) w = 0$ 在 $nabla_x g$ 可逆时唯一可解，解为 $z = S w$。对任意余向量 $v$，只需解一次伴随方程 $(nabla_x g)^top xi = - (nabla_x r)^top v$，便有 $(nabla_u r(x(u), u))^top v = nabla_u (r dot v) + (nabla_u g)^top xi$。混合 Hessian 块由 Schwarz 定理对称；前向套反向的恒等式 $H_(x u) w = nabla_x (nabla_u phi (dot, u) dot w)$ 使人无需构造二阶张量。

设 $E, F$ 为实赋范空间，$Omega subset.eq E$。$Omega$ 上的 $C^m$ 映射可零延拓为 $E$ 上的映射；对 $k <= m$ 令 $p_k (f) = sup_(x in Omega) norm(D^k_Omega f(x))$，$C^k$ 范数取 $p_0, dots, p_k$ 的最大值。紧凸且内部非空的集合等于其内部的闭包。

#theorem[紧集上的 $C^m$ 映射与微分同胚群][设 $Omega$ 紧且唯一可微，$m >= 1$。则 $p_k$ 是半范数，其族生成 $C^m(Omega, F)$ 上的 Hausdorff 局部凸实向量空间拓扑，逐点求值与各 $p_k$ 均连续；若 $Omega$ 紧凸且内部非空，则每个 $f$ 在 $Omega$ 上 Lipschitz，最佳常数为 $p_1 (f)$。若 $E$ 为实 Banach 空间，则 $Omega$ 的 $C^m$ 自微分同胚在复合下构成拓扑群，逐点固定 $partial Omega$ 的自微分同胚构成拓扑子群。]

在 $Omega$ 的边界上逐点为零的 $C^m$ 映射构成闭子空间。若同胚 $e : Omega -> Omega$ 的零延拓在 $Omega$ 上为 $C^m$ 且导数处处可逆，则其逆映射的零延拓也是 $C^m$。

设 $Phi, Psi : bb(E)^D -> bb(E)^D$ 为局部互逆的坐标变换，$J_Phi$ 为 $Phi$ 的 Jacobi 矩阵，$J = op("det") J_Phi$。左逆关系给出 $J_Psi (Phi xi) J_Phi (xi) = 1$。对 $C^2$ 的 $Phi$，Jacobi 公式给出 $partial_j J = op("tr")(op("adj")(J_Phi) partial_j J_Phi)$。

#theorem[Piola 恒等式与标架恒等式][对 $C^2$ 的局部微分同胚 $(Phi, Psi)$，有
$ sum_(i=1)^D partial_i (J(y) partial_alpha Psi^i (Phi y)) = 0 . $
其伴随形式无需可逆性：$op("adj")(J_Phi)$ 的每一列都是无散向量场。记协变基 $u_a = partial_a Phi$，度量 $g_(a b) = lr(chevron.l u_a, u_b chevron.r)$，反变基 $u^a = sum_b g^(a b) u_b$，Christoffel 符号 $Gamma^k_(i j) = lr(chevron.l u^k, partial_i u_j chevron.r)$，则 $Gamma^k_(i j)$ 关于下指标对称并满足 Koszul 公式，且
$ frac(1, sqrt(g)) partial_i sqrt(g) = sum_j Gamma^j_(i j) , quad sum_i partial_i (sqrt(g) u^i) = 0 . $]

#proof[将 Jacobi 公式与混合二阶偏导的对称性代入展开式，或在坐标变换下对紧支撑函数分部积分，即可得到这两种形式。]

反变基的第 $m$ 个分量正是逆 Jacobi 矩阵的 $(a, m)$ 元。对向量场 $f$ 与扩散张量 $a$，令 $tilde(f)^i (xi) = sum_alpha f^alpha (Phi xi) partial_alpha Psi^i (Phi xi)$，$tilde(a)(xi) = J_Psi (Phi xi) a(Phi xi) J_Psi (Phi xi)^top$，$tilde(phi) = phi compose Phi$。则散度、一阶保守型输运与散度型二阶椭圆算子分别满足
$ J(xi) op("div") f (Phi xi) = sum_j partial_j (J tilde(f)_j)(xi) , $
$ J(xi) sum_alpha partial_alpha (c_alpha phi)(Phi xi) = sum_k partial_k (J tilde(c)_k tilde(phi))(xi) , $
$ J(xi) sum_k partial_k (sum_j a_(k j) partial_j u)(Phi xi) = sum_k partial_k (sum_j J tilde(a)_(k j) partial_j tilde(u))(xi) . $
反变拉回保持扩散张量的对称性与正定性。

#example[非线性剪切坐标][取 $Phi(x_0, x_1) = (2 x_0 + x_1^2, 3 x_1)$。它是 $C^2$ 微分同胚，度量行列式恒为 $36$，体积元为 $6$，而 $Gamma^0_(1 1) = 1 != 0$。沿线性剪切拉回单位扩散张量，得到正定矩阵并出现非零的非对角元 $-3 / 50$。]

单位超立方体上有显式的光滑与实解析坐标变换：由三角密度的分布函数给出的一维变换，以及由四条边映射诱导的二维插值映射。

== 外微分代数、Gevrey 截断函数、全局反函数与模糊数

设 $E$ 为实半赋范空间。$E$ 上取值于 $bb(R)$ 的连续交错 $k$-形式全体记作 $Omega^k(E)$，其直和 $A(E) = plus.o.big_(k in bb(N)) Omega^k(E)$ 关于楔积成为 $bb(N)$-分次结合代数；偶次齐次部分构成交换子代数 $A_"ev"(E)$。元素由其各次齐次分量唯一确定，且对齐次形式有 $phi and psi = (-1)^(k l) psi and phi$，外微分满足分次 Leibniz 法则
$ upright("d")(phi and psi) = upright("d")phi and psi + (-1)^k phi and upright("d")psi. $
把各齐次分量截断到次数小于 $N$ 即得截断外微分，它在齐次形式上与外微分一致并满足同样的分次 Leibniz 法则，偶次左因子时符号为正；逐元素作用还使它与矩阵的迹及矩阵乘积相容。$bb(R)^2$ 上坐标一形式 $dif x$、$dif y$ 的反对易性说明 $A(bb(R)^2)$ 非交换。

几何实数域 $bb(R)(G) = (0, infinity)$ 以普通乘法为加法，乘法由对数共轭给出；几何复数域 $bb(C)(G)$ 是 $bb(C) without \{0\}$ 的指数覆盖。几何绝对值 $abs(x)^G = max(x, x^(-1))$ 满足三角不等式并对几何乘法可乘；几何范数等于 $1$ 当且仅当该数为零，故几何收敛等价于复坐标的通常收敛。交换群 $A$ 的序列上前向差分 $(Delta x)_k = x_k - x_(k+1)$ 的 $m$ 次迭代满足二项展开
$ (Delta^m x)_k = sum_(nu=0)^m (-1)^nu binom(m, nu) x_(k+nu), $
并有望远镜求和 $sum_(i=a)^(b-1) (Delta^(m+1) x)_i = Delta^m x_a - Delta^m x_b$；当 $d < m$ 时 $Delta^m (k |-> k^d) = 0$。

#definition[Gevrey 类][设 $s in bb(R)$。函数 $f : bb(R) -> bb(R)$ 属于一致 Gevrey 类 $s$，若 $f in C^infinity(bb(R))$ 且存在 $C > 0$，使
$ abs(f^(n)(x)) <= C^(n+1) (n!)^s $
对一切 $n$ 与 $x$ 成立。]

Gevrey 类对线性运算、平移与伸缩封闭；当 $s >= 1$ 时对逐点乘法封闭，当 $s >= 0$ 时对求导封闭。标准的指数拼接函数 $theta$ 属于 Gevrey 类 $2$，且 $abs(theta^(n)(x)) <= 9^(n+1) (n!)^2$；于是 $rho(x) = theta(x) theta(1-x)$ 是支集在 $[0,1]$ 内的 Gevrey-$2$ 截断函数，其全积分为正。将其累积积分归一化得到光滑台阶函数，两个台阶函数之差给出支集在 $[0,2]$ 内的单位分解生成元 $omega$，其整数平移满足
$ sum_(m in bb(Z)) omega(x - m) = 1, quad sum_(m in bb(Z)) omega^(k)(x - m) = 0 quad (k >= 1). $

#theorem[尺度恢复与四边缘核][设 $phi$ 是支集在 $[-1/2, 1/2]$ 内的奇 Gevrey-$2$ 三次函数，$phi'''(0) = -1$。则对一切 $t != 0$，
$ integral_0^infinity phi^(4)(t/a) / a^2 dif a = 1/t. $
由 $omega$ 与 $phi$ 构造的二元核 $W(X, S) = product_(j=0)^3 (partial_S - j partial_X) lr([ omega(X) phi(S) ])$ 光滑且紧支集于 $[0,2] times [-1/2, 1/2]$，沿四条斜线的边缘积分恒为零，整数平移和为 $sum_(m in bb(Z)) W(x - m, s) = phi^(4)(s)$，并且对一切 $x in bb(R)$、$t != 0$ 有
$ integral_0^infinity sum_(m in bb(Z)) W(x/a - m, t/a) / a^2 dif a = 1/t. $]

#proof[边缘积分的消失来自生成元导数平移和的恒等式与对 $S$ 的分部积分，整数平移和则由单位分解的望远镜求和得到；尺度恢复由变量代换 $a |-> t/a$ 推出。]

反复分部积分表明，紧支集 Gevrey-$2$ 函数的 Fourier 变换及其逆变换均次指数衰减，即存在 $C_1, c_1 > 0$ 使 $norm(hat(f)(xi)) <= C_1 exp(-c_1 sqrt(abs(xi)))$。伸缩与迭代自卷积可提高衰减指数；把归一化截断函数与频率侧平台的特征函数卷积再取逆变换，即得光滑可积的频率截断 $psi$，其 Fourier 变换在 $abs(xi) <= 1$ 上为 $1$、在 $abs(xi) > 2$ 上为 $0$，且 $norm(psi(x))$、$norm(psi'(x))$ 不超过 $C exp(-sqrt(abs(x)))$。中心偶截断函数的归一化自卷积是支集在 $[-1, 1]$ 内的非负偶函数 $eta$，其 Fourier 变换
$ hat(eta)(t) = frac(1, 2 pi) integral_(bb(R)) eta(u) cos(t u) dif u $
非负且满足同样的衰减，Fourier 反演成立。指数倾斜 $tilde(eta)(u) = exp(-u) eta(u)$ 给出筛常数 $c_"sieve" = integral_0^infinity tilde(eta)'(u)^2 dif u >= 1$ 与二元核
$ K(t, t') = frac((1 + i t)(1 + i t'), 2 + i(t + t')) hat(eta)(t) hat(eta)(t'), $
其实部处处非负，平移积分的模不超过 $c_"sieve"$。

设 $E$、$F$ 为非平凡赋范域 $bb(K)$ 上的赋范空间。映射 $f : E -> F$ 称为全局 $C^n$ 微分同胚，若它及其双侧逆都是 $C^n$ 的；此时若 $n >= 1$，则 $D f(x)$ 是连续线性同构，其逆为 $D(f^(-1))(f(x))$。

#theorem[全局反函数定理][设 $bb(K) in \{bb(R), bb(C)\}$，$E$ 完备，$n >= 1$。若 $f in C^n(E, F)$ 的 Fréchet 导数处处可逆，且其逆算子范数在 $E$ 上一致有界，则 $f$ 是全局 $C^n$ 微分同胚。]

#proof[局部反函数定理给出局部 $C^n$ 微分同胚；一致逆导数界保证像集既开又闭，并使路径可逐步提升，从而 $f$ 为双射，逆映射的正则性由局部到整体准则给出。]

若 $L$ 是连续线性同构，$g$ 是 $K$-Lipschitz 的且 $K norm(L^(-1)) < 1$，则 $x |-> L x + g(x)$ 是全局同胚；在 $E$ 完备且 $g in C^n$ 时它是全局 $C^n$ 微分同胚。特别地，若 $norm(D f(x) - L) <= c$ 且 $c norm(L^(-1)) < 1$，则 $f$ 是全局 $C^n$ 微分同胚。有限维时，$C^n$ 局部微分同胚为全局微分同胚、为紧原像映射、为有界集的原像有界，三者等价。

#definition[模糊数][实模糊数是隶属函数 $mu : bb(R) -> [0, 1]$，它归一化、模糊凸、上半连续，且零水平集为紧集。]

水平集 $[X]^alpha = lr(\{ t in bb(R) | mu(t) >= alpha \})$ 是闭集，随 $alpha$ 增大而缩小。下端点 $X^minus(alpha) = inf [X]^alpha$ 与上端点 $X^plus(alpha) = sup [X]^alpha$ 满足 $[X]^alpha = [X^minus(alpha), X^plus(alpha)]$，其中 $X^minus$ 单调递增、$X^plus$ 单调递减且左连续。隶属函数由水平集族按 $mu(t) = sup lr(\{ alpha in (0, 1] | t in [X]^alpha \})$ 恢复，故水平集族或两族端点函数唯一确定模糊数。

#theorem[Goetschel–Voxman 刻画][设 $u$ 在 $[0, 1]$ 上单调递增，$v$ 在其上单调递减，$u(1) <= v(1)$，$u$、$v$ 在 $(0, 1]$ 上左连续且 $u$ 在 $0$ 处右连续。则存在唯一的模糊数 $X$，使 $[X]^alpha = [u(alpha), v(alpha)]$ 对一切 $alpha in [0, 1]$ 成立。]

#proof[由端点函数直接定义隶属函数并验证归一化、模糊凸性与上半连续性；唯一性即水平集族的唯一性。]

加法、数乘、取负、减法与区间乘法都逐层由端点函数重建，清晰嵌入保持加法、取负与数乘。模糊数关于 Minkowski 加法构成交换幺半群但不是群，右分配律只在非负标量构成的凸锥上成立；三角模糊数在加法、取负、减法与数乘下仍为三角模糊数。

#proposition[上确界 Hausdorff 距离][在模糊数上令
$ d(X, Y) = sup_(alpha in [0, 1]) max(abs(X^minus(alpha) - Y^minus(alpha)), abs(X^plus(alpha) - Y^plus(alpha))). $
则 $d$ 是度量，且 $d(c X, c Y) = abs(c) d(X, Y)$；Minkowski 加法与减法在每个变元上都是 $1$-Lipschitz 的，清晰嵌入是等距嵌入。]

#proof[逐层距离即闭区间在 $bb(R)$ 中的 Hausdorff 距离，端点上的三角不等式与齐次性取上确界后保持；$1$-Lipschitz 性由端点的加法性得到。]

== 光滑函数代数、Hermite–Genocchi 算子与高阶单调性

设 $E$ 为实赋范向量空间。其上光滑实值函数按逐点运算构成交换 $bb(R)$-代数 $cal(A)$。逐点求值是代数同态，其核为极大理想 $frak(m)_a$，且商代数 $cal(A) / frak(m)_a$ 与 $bb(R)$ 典范同构。沿方向 $v$ 的方向导数是 $cal(A)$ 的导子。

#definition[射流消失理想][
对 $a in E$ 与 $k in bb(N)$，令 $cal(J)_a^((k))$ 为由在 $a$ 处各阶（直到 $k-1$ 阶）Fréchet 导数全为零的光滑函数组成的理想，并约定 $cal(J)_a^((0)) = cal(A)$。方向导数把 $cal(J)_a^((k))$ 映入 $cal(J)_a^((k-1))$。
]

#theorem[Hadamard 分解][
对 $p, q in bb(N)$ 有 $cal(J)_a^((p)) cal(J)_a^((q)) subset.eq cal(J)_a^((p+q))$，且 $frak(m)_a^k subset.eq cal(J)_a^((k))$。若 $E$ 有限维，则 $frak(m)_a^k = cal(J)_a^((k))$：每个在 $a$ 处直到 $k-1$ 阶导数为零的光滑函数都是 $k$ 个在 $a$ 处消失的光滑函数之积。
]
#proof[方向导数的递推给出乘法的分次性；有限维时取一组基，以相对坐标函数逐个方向积分分解并作归纳。]

二阶 Taylor 余项可写成对称连续双线性算子 $B_f(a,y) = integral_0^1 (1-t) D^2 f(a + t(y-a)) dif t$，它在 $f$ 为 $C^(k+2)$ 时是 $C^k$ 的，并给出 $f(y) = f(a) + D f(a)(y-a) + B_f(a,y)(y-a, y-a)$。

设 $Delta_m$ 为 $bb(R)^m$ 中坐标非负、坐标和不超过 $1$ 的单纯形，其体积为 $(m!)^(-1)$。对节点组 $x_0, dots, x_m in E$，重心组合 $beta_x(u) = (1 - sum_i u_i) x_0 + sum_i u_i x_(i+1)$ 把 $Delta_m$ 满射到节点凸包，且关于 $(x,u)$ 光滑。定义单纯形平均 $cal(I)_m(g;x) = integral_(Delta_m) g(beta_x(u)) dif u$；当 $E = bb(R)$ 时，$m$ 阶 Hermite–Genocchi 算子为 $cal(I)_m(f^((m)); x)$。若 $g$ 在凸包上满足 $norm(g) <= M$，则 $norm(cal(I)_m(g;x)) <= M/m!$。

#theorem[Hermite–Genocchi 恒等式][
设 $U subset bb(R)$ 为凸开集，$F$ 为实 Banach 空间，$f in C^m(U,F)$，节点 $x_0, dots, x_m in U$ 两两不同。则 $m$ 阶差商满足 $f[x_0, dots, x_m] = cal(I)_m(f^((m)); x)$。若 $f in C^(m+k)(U,F)$，则该算子作为节点的函数属于 $C^k(U^(m+1), F)$，因而可连续延拓到含重节点的情形。
]
#proof[对节点个数归纳，用单纯形上的分部积分把 $m+1$ 个节点的平均化为去掉首或末节点的两个 $m$ 节点平均之差；重节点处的光滑性由两两不同节点组的稠密性与连续延拓的唯一性得到。]

若对任意两两不同的节点组 $x_0, dots, x_n in I$ 都有 $f[x_0, dots, x_n] >= 0$，则称 $f$ 在 $I subset bb(R)$ 上 $n$ 阶递增；$n$ 阶递减由 $-f$ 定义。它分别涵盖非负、单调与凸性，并对加法、非负数乘、保向仿射复合与逐点极限封闭，只需对严格递增的节点组检验。

#theorem[高阶单调函数的 Popoviciu 刻画][
设 $I$ 为开区间。若 $f in C^n(I)$，则 $f$ 在 $I$ 上 $n$ 阶递增当且仅当 $f^((n)) >= 0$；若只假定 $f in C^(n-1)(I)$，则充要条件为 $f^((n-1))$ 单调递增。特别地，当 $n >= 2$ 时，任何 $n$ 阶递增函数自动属于 $C^(n-2)(I)$。
]
#proof[反复应用 Rolle 定理可知差商等于某个中间点处的 $n$ 阶导数除以 $n!$；反向由差商的单纯形积分表示读出。正则性的自动提升来自固定节点割线的反复约化。]

截断幂样条 $t mapsto max(t - tau, 0)^(n-1)/(n-1)!$ 是 $n$ 阶递增的，属于 $C^(n-2)$ 而不属于 $C^(n-1)$，说明正则性最优。

在有限维坐标空间上，Fréchet 导数与二阶迭代导数可写成显式矩阵：Jacobi 矩阵的 $(i,j)$ 元是导数作用于第 $j$ 个标准基向量的第 $i$ 个坐标，Hessian 矩阵由二阶导数作用于两个标准基向量给出。链式法则把复合的 Jacobi 矩阵写成两个 Jacobi 矩阵之积，局部左逆给出逆矩阵；$C^2$ 函数的 Hessian 矩阵对称并满足复合公式，积分换元以 Jacobi 行列式的绝对值为权。

设 $s, t : bb(R)^n -> bb(R)^n$ 只依赖前 $d$ 个坐标。仿射耦合层保持这些坐标不变，把其余坐标变为 $x_i e^(s(x)_i) + t(x)_i$；当 $s,t$ 连续时它是自同胚，逆映射由 $y_i mapsto e^(-s(y)_i)(y_i - t(y)_i)$ 给出。其 Jacobi 矩阵为下三角，行列式为 $product_(i=d+1)^n e^(s(x)_i) > 0$，对数行列式为 $sum_(i=d+1)^n s(x)_i$。坐标置换层、零填充嵌入与前缀投影及其连续性亦成立。

#theorem[Hadamard 全局反函数定理][
设 $E, F$ 为实 Banach 空间，$f in C^n(E,F)$，$n >= 1$，每个导数 $D f(x)$ 可逆且 $norm((D f(x))^(-1)) <= C$。则 $f$ 是 $E$ 到 $F$ 的同胚，其逆仍为 $C^n$，满足 $D(f^(-1))(y) = (D f(f^(-1)(y)))^(-1)$，并且是 $C$-Lipschitz 的。
]
#proof[满射性由把值域中的直线段提升为 $E$ 中连续道路得到，单射性由直线同伦的提升与闭区间的紧性得到；局部反函数定理给出导数公式并逐步提升正则性。]

在闭球上，若连续映射 $f$ 满足 $m norm(x-y) <= norm(f(x)-f(y))$，则 $f$ 把闭球 $overline(B)(z,r)$ 映满 $overline(B)(f(z), m r)$，且其逆在后者上为 $m^(-1)$-Lipschitz。若 $rho$ 是 Lebesgue 密度，$T$ 为自同胚且其逆处处可微，则 $T$ 推前测度的密度为 $rho(T^(-1)(x)) abs(op("det") D T^(-1)(x))$；多层交替流的确切密度公式由此逐层复合得到。

最后考虑非局部等周问题。设 $E$ 为有限维实内积空间，对可测集 $s subset E$ 定义 Coulomb 自能 $cal(C)(s) = (1/2) integral_s integral_s norm(x-y)^(-1) dif y dif x$，并以 $P(s)$ 记 De Giorgi 周长；液滴能量为 $cal(E)(s) = P(s) + cal(C)(s)$，体积为 $V$ 的基态能量 $E(V)$ 是它在体积为 $V$ 的 Borel 集上的下确界。Riesz 重排表明 $cal(C)(s)$ 不超过同体积球的自能。

在 $bb(R)^3$ 中，球内外的 Newton 势可精确求出，体积为 $m$ 的球的自能与周长分别为 $(1/5)(36 pi)^(1/3) m^(5/3)$ 与 $(36 pi)^(1/3) m^(2/3)$。一般维数有屏蔽界 $abs(B_R) abs(s) <= R (2 cal(C)(s)) + abs(B_R) R P(s)$，三维时化为 $abs(s) <= 3/(2 pi R^2) cal(C)(s) + R P(s)$，并给出 $cal(E)(s) >= (2 pi/3)^(1/3) abs(s)$。

#theorem[裂变阈值与极小子的存在性][
记 $m_("fis") = 5 thin 2^(2/3) / (2^(1/3) + 1)$。若 $V > m_("fis")$，则两个相距充分远、体积各为 $V/2$ 的球之并的能量严格小于体积为 $V$ 的单球，故球此时不是极小子。若 $0 < V <= m_("fis")$，则体积 $V$ 的液滴问题存在 Borel 极小子；当 $0 < V < m_("fis")$ 时有严格结合不等式 $E(V) < E(m) + E(V-m)$，$0 < m < V$。此外，单位体积比能的最小值可由某个体积有限且为正的集合达到。
]
#proof[球的能量公式把比能化为 $m$ 的幂函数，裂变阈值由比较单个球与两个无穷分离的半球得到；亚裂变区间的严格结合性由球二分的比较与等周下界推出，再结合集中紧性得到极小子。]

== 单调比值、非牛顿算术与定量 Sard 定理

实幂级数的部分和在收敛圆盘内逐点收敛即推出绝对可和，故幂级数之比的单调性可纯代数地处理。

#theorem[Biernacki–Krzyż 定理][
设 $A(x) = sum_(n=0)^infinity a_n x^n$ 与 $B(x) = sum_(n=0)^infinity b_n x^n$ 在 $abs(x) < T$ 上收敛，且 $b_n > 0$ 对一切 $n$ 成立。若 $n |-> a_n / b_n$ 单调，则 $x |-> A(x) / B(x)$ 在 $[0, T)$ 上单调；系数比严格递减时商函数严格递减。位移级数 $sum_k a_k x^(p k + q)$（$p >= 1$）有相应结论。
]

#proof[
把 $A(x) B(y) - A(y) B(x)$ 按部分和展开为系数比之差的 Korkine 对称化组合，其符号由系数比的单调性决定；令部分和趋于极限即得结论。条件 $b_n > 0$ 不可减弱：取 $b_0 = 4$、$b_1 = -2$、$b_(n+2) = 2^(-(n+2))$ 及 $a_n = n b_n$，则系数比严格递增，但商函数在 $(0, 3/2)$ 上不单调。
]

对可微函数之比，无需假设导数连续。

#theorem[单调 l'Hôpital 法则][
设 $f, g$ 在 $[a, b]$ 上连续、在 $(a, b)$ 上可微，且 $g'(x) != 0$ 对 $x in (a, b)$ 成立。若 $x |-> f'(x) / g'(x)$ 在 $(a, b)$ 上单调不减，则 $x |-> (f(x) - f(a)) / (g(x) - g(a))$ 单调不减；导数之比严格递增时该商严格递增。在右端点处消失的形式与迭代形式同样成立。
]

#proof[
导数具有 Darboux 性质，故处处非零的 $g'$ 恒正或恒负，$g$ 严格单调且增量非零；再由同号增量的中位恒等式把差商之比写成导数之比的凸组合。条件 $g' != 0$ 是尖锐的。
]

偶数 Bernoulli 数给出 $(0, pi)$ 上的一组收敛展开，例如
$ 1 / x - op("cot") x = sum_(k=0)^infinity 2^(2(k+1)) abs(B_(2(k+1))) / (2(k+1))! x^(2k+1) $，
而 $op("sin") x / x$、$(x / op("sin") x)^2$ 与 $(x - op("sin") x) / (x^2 op("sin") x)$ 的展开由同一方法得到。系数皆正，故归一化余割 $(x - op("sin") x) / (x^2 op("sin") x)$ 在 $(0, pi)$ 上严格递增，其倒数严格递减。又 $abs(B_(2k)) > 0$，相邻偶数 Bernoulli 数之比夹在两个显式有理式之间；作为应用，在 $(0, pi / 2)$ 上有
$ 2 / pi < 2 / pi + (1 - 2 / pi) op("cos") x < op("sin") x / x < (2 + op("cos") x) / 3 < 1 $。

非牛顿实数由单射生成元 $alpha : bb(R) arrow.r.hook bb(R)$ 给出，其加法为 $alpha(alpha^(-1)(x) + alpha^(-1)(y))$，乘法、序与绝对值同样经 $alpha^(-1)$ 搬运。由此得到严格有序、稠密、阿基米德且完备的赋范域，度量拓扑与序拓扑一致；投影 $alpha^(-1)$ 是保序环同构且为等距同构，收敛、Cauchy 性与级数可和性都与经典情形等价。恒等生成元还原经典实数，指数生成元给出几何算术，其中加法对应经典乘法，加法零元为 $1$。

设 $E, F$ 为实赋范空间。映射在点 $x$ 处 $k + 1$ 次逐点 Fréchet 可微，指它在 $x$ 的邻域内 $k$ 次逐点可微且第 $k$ 阶迭代导数在 $x$ 处可微。

#theorem[Peano 型 Taylor 定理][
设 $f : E -> F$ 在 $x$ 处逐点 $k$ 次 Fréchet 可微，$k >= 1$，记 $D^j f(x)$ 为 $j$ 阶迭代导数。则
$ f(y) - sum_(j=0)^k 1 / j! D^j f(x)(y - x, dots, y - x) = o(norm(y - x)^k) quad (y -> x) $，
且对 $j <= k$，多线性型 $D^j f(x)$ 关于其自变量对称。
]

#proof[
对 $k$ 归纳，把 $k$ 阶余项化为低一阶余项的导数型估计；对称性由二阶情形归纳得到，全程不需要 $C^k$ 连续性。
]

给定指标集上的超滤子 $p$，超实数域由实值函数沿 $p$ 的芽组成。有限元指绝对值被某个自然数控制者，正无穷指超过每个实数者，无限小指绝对值小于每个正实数者。每个有限元与其标准部相差一个无限小，标准部与加法、取负、乘法以及以非无限小为除数的除法交换。$(bb(N)^+, +)$ 上的幂等超滤子都是自由的，并具有 Bergelson 的圆周聚集性质：对任意 $gamma > 0$ 与 $epsilon > 0$，圆周上落入 $0$ 的 $epsilon$ 邻域的指标集属于该超滤子。实函数若在原点光滑且处处等于其 Maclaurin 级数之和，则称为整函数；整函数实解析且任意阶光滑，由原点处各阶导数唯一决定，并对求导、复合、加法与数乘封闭。

等距节点上的多项式外推是纯代数的：$d$ 阶外推权 $w_j = (-1)^(j-1) binom(d, j)$ 之和为 $1$，次数小于 $d$ 的多项式在 $z_0$ 处的值等于它在 $d$ 个等距节点处取值的加权和，向左、向右皆然。递归外推表与等距 Lagrange 插值多项式的取值处处一致。

#proposition[分段光滑拼接与周期延拓][
设 $f in C^n[a, b]$，$g in C^n[b, c]$，且两者在 $b$ 处直到 $n$ 阶的单侧导数相等，则拼接函数在 $[a, c]$ 上属于 $C^n$；三段拼接同理。设 $P > 0$，若 $g in C^n[a, a + P]$ 的各阶单侧导数在两端相等，则以 $P$ 为周期的延拓整体属于 $C^n$，反之亦然。特别地，若 $f in C^n[0, L]$ 的各偶数阶导数在 $0$ 与 $L$ 处均为零，则其 $2L$ 周期奇延拓整体属于 $C^n$。
]

#proof[
在拼接点逐阶比较单侧导数，并利用闭区间上的迭代导数与整体迭代导数一致；Hermite 桥段把端点条件化为周期卷绕后的局部光滑性。端点条件是尖锐的。
]

#theorem[定量 Sard–Federer 定理][
设 $E, F$ 为有限维实赋范空间，$U subset E$ 为开集，$f : U -> F$ 属于 $C^r$，$r >= 1$。若 $q < op("dim") E$，则 $f$ 在导数秩不超过 $q$ 的点集上的像的 Hausdorff 维数不超过 $q + (op("dim") E - q) / r$。当 $r = 1$ 时，维数超过 $op("dim") E$ 的 Hausdorff 测度在 $f(U)$ 上为零。
]

#proof[
秩亏层被可数多个纤维保持的参数化覆盖，在纤维方向上函数直到 $r$ 阶平坦；各向异性方盒覆盖随即给出维数估计。
]

#corollary[维数界的尖锐性][
对每个 $r >= 1$ 存在 $C^r$ 函数 $eta : bb(R) -> bb(R)$，其临界值集的 Hausdorff 维数恰为 $1 / r$；对任意 $n >= 1$ 也有 $C^r$ 映射 $bb(R)^n -> bb(R)^n$ 达到定理所给的界。特别地，存在 $C^1$ 函数，其临界值集恰为三分 Cantor 集。
]

构造取自压缩比 $rho$（$0 < rho < 1 / 2$）的二进自相似 Cantor 集 $K_rho$，其 Hausdorff 维数为 $op("log") 2 / op("log") rho^(-1)$，并承载 Ahlfors 正则的概率测度。

== 带符号数字表示、对称导数与向量分析

记数字集 $D = lr(\{ -1, 0, 1 \})$。带符号数字流是序列 $s = (s_n)_(n in bb(N))$，$s_n in D$，它表示的实数是二进级数 $"ev"(s) = sum_(n=0)^infinity s_n 2^(-(n+1))$。该级数绝对收敛，值落在 $[-1, 1]$ 内；在流前接一位数字 $d$ 满足 $"ev"(d :: s) = (d + "ev"(s)) / 2$。记前 $n$ 项的部分和为 $P_n(s)$，则 $"ev"(s) = P_n(s) + 2^(-n) "ev"(s')$，其中 $s'$ 为尾流，因而 $abs("ev"(s) - P_n(s)) <= 2^(-n)$；部分和另有精确的有理形式。流可由状态转移逐位生成。

在 $bb(R)$ 的子集上定义单调算子 $Phi(X) = lr(\{ (d + x) / 2 | d in D, x in X, abs(x) <= 1 \})$，并把它的最大不动点记为 $I$。$I$ 的元素可反复分解为 $(d + x) / 2$，故有一致有界关系上的余归纳原理。

#theorem[余归纳区间的刻画][
$I$ 恰为闭区间 $[-1, 1]$，也恰为全体带符号数字流在 $"ev"$ 下的像。换言之，$[-1, 1]$ 中每个实数都可表示为带符号数字流。
]
#proof[若 $x in I$，则由分解逐步取出数字即得表示该 $x$ 的流；反之由 $"ev"$ 的首尾递推式与 $[-1, 1]$ 对 $Phi$ 的封闭性即得。]

流的运算同样是构造性的：逐位取负、乘以单个数字、对 $[-1, 0]$ 中的值加 $1$、对 $[-1/2, 1/2]$ 中的值加倍、带进位的在线平均，以及在 $abs(x) <= y$ 且 $y >= 1/4$ 时的除法，都在 $"ev"$ 下给出精确结果。于是 $I$ 对取负、数字乘法、中点平均与上述除法封闭，而除法的两个界都是本质的。

设 $E$ 为实赋范空间。对 $f : bb(R) -> E$ 定义对称差商 $D_h f(x) = (f(x+h) - f(x-h)) / (2h)$ 与 Schwarz 二阶差商 $S_h f(x) = (f(x+h) + f(x-h) - 2 f(x)) / h^2$。

#definition[对称导数与 Schwarz 导数][
若 $h -> 0$ 且 $h != 0$ 时 $D_h f(x) -> v$，则称 $f$ 在 $x$ 处有对称导数 $v$；若 $S_h f(x) -> w$，则称 $f$ 在 $x$ 处有 Schwarz 二阶导数 $w$。对实值函数 $g$，上、下 Schwarz 导数分别定义为 $S_h g(x)$ 在 $h -> 0^+$ 时的上、下极限，取值于扩充实数。
]

经典可导蕴含对称可导且导数相同；若 $f$ 在 $x$ 附近可导且 $f'$ 在 $x$ 可导，则 $f$ 在 $x$ 处有 Schwarz 二阶导数 $f'(x)$ 的导数，$C^2$ 函数自然满足这一条件。与连续线性映射复合保持这两种导数；局部极大点处上 Schwarz 导数非正，极小点处下 Schwarz 导数非负。

#theorem[Schwarz 凸性、仿射刚性与正则性][
设 $g$ 在 $[a, b]$ 上连续，$a < b$。则 $g$ 在 $[a, b]$ 上凸当且仅当其下 Schwarz 导数在 $(a, b)$ 上处处非负；若上 Schwarz 导数在内部处处为正，则 $g$ 的最大值只能在端点取到。$g$ 在 $[a, b]$ 上等于其割线当且仅当其 Schwarz 二阶导数在内部处处为 $0$。若 $U$ 为开集，$g$ 与 $h$ 在 $U$ 上连续，且 $g$ 在每点 $x in U$ 有 Schwarz 二阶导数 $h(x)$，则 $g$ 在 $U$ 上是 $C^2$ 的。
]
#proof[用二次函数修正 $g$ 后应用内部极值原理；二次函数的 Schwarz 差商为常数，故这种修正只平移上、下 Schwarz 导数，界与凸性随之转移。]

例如 $x |x|$ 是 $C^1$ 的，在 $0$ 处 Schwarz 二阶导数为 $0$，却不是 $C^2$ 的；$abs(x)$ 与单点集的特征函数在 $0$ 处都有对称导数 $0$，却分别不可导与不连续。

设 $bb(R)[epsilon] / (epsilon^(n+1))$ 为截断多项式代数。$f$ 在 $t_0$ 处的 $n$ 阶 Taylor 射流是其中以 $f^((k))(t_0) / k!$（$k <= n$）为系数的元素，向量值曲线按分量定义。射流对加法、数乘、乘积、非零函数的倒数与商以及多项式复合封闭，并与截断相容；把它代入 $t - t_0$ 即得 $n$ 阶 Taylor 多项式，当 $f$ 为 $C^(n+1)$ 且 $abs(f^((n+1))) <= M$ 时，余项不超过 $M abs(t - t_0)^(n+1) / (n+1)!$。两条 $C^n$ 曲线在同一点射流相同，则与 $C^n$ 映射复合后射流仍相同。

#theorem[平面 Cauchy–Kovalevskaya 射流迭代的精确性][
设 $Omega subset bb(R)^2$ 为开集，$(0, x_0) in Omega$，$Y in C^(K+2)(Omega; bb(R)^m)$ 满足 $Y(0, x) = g(x)$ 以及 $partial_t Y = F(Y, Y_x, Y_(x x), t, x)$，其中 $F$ 关于各变量联合光滑。则由递推构造的 $K$ 阶时间射流在 $x_0$ 处等于 $t mapsto Y(t, x_0)$ 在 $0$ 处的 $K$ 阶 Taylor 射流，第 $i$ 阶递推给出 $partial_t^i Y(0, x_0)$（$i <= K$），并有相应的定量余项界。
]
#proof[光滑函数的混合导数可交换，故可对 $F$ 沿时间方向反复求导；每次求导只用到 $Y$ 的空间导数与 $F$ 的射流提升，所得递推恰为所定义的迭代。]

时间二阶方程可通过引入 $V = partial_t U$ 化为 $2m$ 维的一阶方程组；输运方程与热方程的例子都与该递推一致。

#theorem[参数化 Whitney 偶函数定理与一维 Morse 引理][
设 $E$ 为有限维实赋范空间，$g : bb(R) times E -> bb(R)$ 在 $(0, 0)$ 处光滑。若 $g$ 关于第一变量局部为偶函数，则存在在 $(0, 0)$ 处光滑的 $h$ 使 $g(t, y) = h(t^2, y)$；一般地，$g(t, y) = alpha(t^2, y) + t beta(t^2, y)$，其中 $alpha$、$beta$ 光滑。若 $f(0, 0) = 0$、$partial_t f(0, 0) = 0$ 且 $partial_t^2 f(0, 0) != 0$，则存在光滑的参数依赖局部变换，把 $f$ 化为非退化二次标准形。
]
#proof[偶函数情形由参数化 Borel 求和与平坦函数的平方根提升给出；Morse 情形则先以隐函数定理消去线性项，再用一维非退化二次型的标准形。]

两个结论都是精确的：$t$ 本身不能局部写成 $h(t^2, y)$，而 $t^3$ 虽有 $f(0, 0) = 0$ 与 $partial_t f(0, 0) = 0$，却无标准形。

最后考虑 $bb(R)^n$ 上的向量分析算子。第 $i$ 个坐标偏导数是 Fréchet 导数在第 $i$ 个基向量上的取值；散度是对角偏导数之和，梯度是偏导数组成的向量，Laplace 算子是纯二阶偏导数之和，它们分别等于 Fréchet 导数的迹与 Hessian 的迹，并保持紧支集。三维时叉积是连续双线性且与特殊正交变换相容的映射，逐点叉积保持光滑性；旋度为 $sum_i e_i times partial_i F$。

#theorem[三维向量分析的恒等式][
设各函数在所论点处足够光滑。则
$ op("div")(phi F) = chevron.l nabla phi, F chevron.r + phi op("div") F $，
$ nabla times (nabla f) = 0 $，
$ op("div")(nabla times F) = 0 $，
$ op("div")(F times G) = chevron.l G, nabla times F chevron.r - chevron.l F, nabla times G chevron.r $，
$ nabla times (phi F) = phi (nabla times F) + (nabla phi) times F $，
以及 $ nabla times (nabla times F) = nabla op("div") F - Delta F $。
]
#proof[逐坐标展开并对二阶混合偏导数使用 Schwarz 对称性即得；叉积的出现来自行列式的反对称性。]

此外，在 $x != 0$ 处 $nabla norm(x) = norm(x)^(-1) x$，$Delta norm(x) = (n - 1) / norm(x)$，更一般地，若 $g$ 在 $norm(x)$ 处二阶可微，则 $Delta (x mapsto g(norm(x))) = g''(norm(x)) + ((n - 1) / norm(x)) g'(norm(x))$。

== 变分法：Γ 收敛、Young 测度、形状演算与极小极大

设 $X$ 为拓扑空间，$cal(L)$ 为指标集 $I$ 上的滤子，$(F_iota)_(iota in I)$ 是一族取值于 $[-infinity, infinity]$ 的泛函。

#definition[沿滤子的 Γ 收敛][
称 $(F_iota)$ 沿 $cal(L)$ 下 Γ 收敛于 $f$，若对每个 $x in X$ 与每个沿 $cal(L)$ 趋于 $x$ 的网 $(u_iota)$，
$ f(x) <= op("liminf")_(iota -> cal(L)) F_iota (u_iota). $
上 Γ 收敛由反向不等式 $f(x) >= op("limsup")_(iota -> cal(L)) F_iota (u_iota)$ 定义；两者同时成立即称沿 $cal(L)$ Γ 收敛于 $f$。
]

沿 $bb(N)$ 的滤子 Γ 收敛与序列式 Γ 收敛一致；在真滤子下 Γ 极限唯一。

#theorem[Γ 收敛的基本变分定理][
设 $cal(L)$ 为真滤子，$(F_iota)$ 沿 $cal(L)$ Γ 收敛于 $f$。若 $u_iota -> x_0$，且 $u_iota$ 是 $F_iota$ 的渐近极小点，则 $x_0$ 是 $f$ 的全局极小点，$f(x_0) = op("inf")_(x in X) f(x)$，并且 $F_iota (u_iota) -> f(x_0)$。
]
#proof[下界由下 Γ 不等式与常值网给出，上界由取近似极小点得到；两条不等式夹出等号，能量收敛随之成立。]

点态极限与 Γ 极限可以不同：一维移动势阱在 $x = nu$ 处取 $0$、其余处取 $1$，沿 $nu -> 0^+$ 逐点收敛于 $1$，却 Γ 收敛于在 $0$ 取 $0$ 的泛函。

设 $(alpha, mu)$ 为有限 Borel 测度空间，$E$ 为局部紧、第二可数 Hausdorff 的标准 Borel 空间。称族 $(nu_x)_(x in alpha)$ 为 Young 测度，若每个 $nu_x$ 是概率测度且 $x mapsto nu_x (A)$ 对可测集 $A$ 可测。称可测映射列 $u_n$ 生成 $nu$，若对每个在无穷远处消失的连续函数 $phi$ 有
$ integral_alpha phi (u_n (x)) dif mu -> integral_alpha integral_E phi dif nu_x dif mu. $
称 $(u_n)$ 相对 $mu$ 紧，若对任意 $epsilon > 0$ 存在紧集 $K$ 使 $mu (lr(\{ x | u_n (x) in.not K \})) <= epsilon$ 对所有 $n$ 成立；非负强制函数的积分一致有界即可推出紧性。

#theorem[Young 测度基本定理][
紧的可测映射列 $(u_n)$ 有子列生成某个 Young 测度 $nu$。
]
#proof[对图测度作 vague 紧性抽取，再用可测剖分把它分解为纤维概率测度；紧性保证质量不逃逸到无穷远。]

若 $u_n$ 几乎处处取值于闭集 $A$，则极限纤维的支集含于 $A$，且非负连续被积函数的积分下半连续。Rademacher 方波列取值于 $[-1, 1]$，因而紧，并生成对称两点测度。Carathéodory 被积函数保证复合映射与配对可测，重心与 Jensen 不等式给出凸能量的松弛下界。

称 $W : bb(R)^(m times n) -> bb(R)$ 秩一凸，若对任意 $A$ 与秩不超过 $1$ 的 $X$，函数 $t mapsto W(A + t X)$ 在 $bb(R)$ 上凸。行列式沿秩一直线是仿射函数，因而秩一凸。若沿每条秩一直线 $g(s) = W(A + s (a times.o b))$，$g$ 与 $g'$ 均在 $bb(R)$ 上可微，则 $W$ 秩一凸当且仅当所有这些 $g$ 的二阶导数处处非负，这是沿直线的一维凸性判据逐方向使用的结果。
若 $f in C^2$ 且 $mu > 1$，称 $f$ 为 $mu$-椭圆的，若二阶导数满足以 $(1 + norm(B)^2)^(mu/2)$ 归一化的双侧界；此时 $f$ 严格凸。面积型被积函数 $m_p (Z) = (1 + norm(Z)^p)^(1/p)$ 具有线性增长，而 $m_2$ 是 $3$-椭圆的。

在形状演算中取 $F_tau (x) = x + tau Theta (x)$。若 $Theta$ 全局 $M$-Lipschitz 且 $abs(tau) M < 1$，则 $F_tau$ 是保域同胚，$det D F_tau >= (1 - abs(tau) M)^d > 0$，且梯度的拉回满足只依赖于导数上界与 Jacobi 行列式正下界的 $L^2$ 估计。

#proposition[平面周长的形状导数][
设 $Omega subset bb(R)^2$ 为有界开集，其边界由正则简单闭曲线给出，$nu$ 为外法向，$H$ 为标量平均曲率。则对 $V_0 in C^1 (bb(R)^2, bb(R)^2)$ 有
$ dif/(dif t)|_(t=0) cal(H)^1 (partial F_t (Omega)) = integral_(partial Omega) H chevron.l V_0, nu chevron.r dif cal(H)^1. $
]
#proof[将超曲面片边界积分的变分公式与切向散度恒等式合并，其中 $op("div")_Gamma V_0 = op("div") V_0 - chevron.l D V_0 nu, nu chevron.r$。]

区域积分的形状导数由 Hadamard–Zolésio 边界表示给出，状态方程与伴随方程给出 Céa 型微分公式；强制双线性型 $B$ 下的 Riesz 形状梯度满足 $B(nabla_B J, v) = -dif J (v)$ 与 $dif J (nabla_B J) <= -C norm(nabla_B J)^2$。

极小极大理论以 Krasnoselskii 属为基础。对称集 $A$ 的属 $gamma(A)$ 是使存在连续、奇且处处非零的映射 $A -> bb(R)^n$ 的最小 $n$；它对包含单调并在闭对称集上次可加，$gamma(emptyset) = 0$，含 $0$ 的集之属为无穷，$bb(R)^m$ 中正半径球面的属恰为 $m$。Borsuk 奇映射定理断言：$n$ 维实赋范空间中有界对称开邻域上的连续奇映射，若目标维数小于 $n$，必有零点；故对称边界的属至少为 $n$。

设 $E$ 为实 Banach 空间。容许路径空间由在闭集 $K_0 subset K$ 上与 $g_0$ 一致的连续映射 $gamma : K -> E$ 组成，极小极大值为 $c = op("inf")_gamma op("sup")_(u in K) phi (gamma (u))$，其中 $K$ 为非空紧伪度量空间。

#theorem[山路定理][
设 $phi in C^1 (E, bb(R))$，且存在 $rho, alpha > 0$ 与 $e in E$ 使 $rho < norm(e)$，$phi (0) <= 0$，$phi (e) <= 0$，并在球面 $norm(u) = rho$ 上有 $phi (u) >= alpha$。则在水平
$ c = op("inf")_gamma op("sup")_(t in [0, 1]) phi (gamma (t)) >= alpha $
处存在 Palais–Smale 序列，其中 $gamma$ 遍历连接 $0$ 与 $e$ 的连续路径；若 $phi$ 在水平 $c$ 满足 Palais–Smale 条件，则存在临界点 $u$ 使 $phi (u) = c$。
]
#proof[单位分解帐篷伪梯度给出沿路径的最速下降形变，Ekeland 原理把它变成定量近似临界点；Palais–Smale 条件再补出收敛子列。]

同一机制给出多种变体：Cerami 序列形式，Nehari 流形上的极小极大原理，有限维鞍点定理，借助 Brouwer 度的环绕定理，以及基于属的对称山路定理、喷泉定理与有限属重数定理；Ricceri 三临界点定理由不连通下水平集得到三个临界点；Szulkin 非光滑理论对 $cal(F) = phi + psi$ 以斜率 $op("inf")_(xi in partial psi (u)) norm(phi' (u) + xi)$ 刻画临界点与 Palais–Smale 序列。

#theorem[对称临界性原理][
设 $E$ 为实 Hilbert 空间，$(rho_i)_(i in I)$ 是一族线性等距同构，$E^rho = lr(\{ x | rho_i x = x " 对所有 " i \})$ 为不动点子空间，$I in C^1 (E, bb(R))$ 在每个 $rho_i$ 下不变。则对 $x in E^rho$，$I$ 在 $x$ 处的导数在 $E$ 上为零，当且仅当其限制在 $E^rho$ 上的导数在 $x$ 处为零。
]
#proof[在不动点处，导数的 Riesz 表示元是 $rho_i$-不变的，因而落在闭子空间 $E^rho$ 中；限制导数与全空间导数的算子范数相等，故二者同时为零。]

取 $W^(1,2) (bb(R)^d)$ 上全体线性等距同构的不动点子空间即得径向 Sobolev 子空间，径向不变泛函的临界点因此可在径向函数中寻找。

== 康托尔二进群、凝聚方程与紧阿贝尔群上的投影

设 $G = product_(n in bb(N)) bb(Z)/2bb(Z)$ 为二进序列构成的紧群，加法为逐坐标模 $2$。在 $G$ 上取平移不变的 Pontryagin–Fine 度量
$ d(x,y) = sum_(i=0)^infinity 2^(-i-1) abs(x_i - y_i) , $
并以 $lambda$ 记归一化 Haar 概率测度。

#definition[二进滤链与陪集][
对 $n in bb(N)$，令 $G_n = lr(\{ x in G | x_i = 0 "对所有" i < n \})$，并记 $K_n(x) = x + G_n$。则 $G_n$ 是开闭子群，$G/G_n tilde.eq (bb(Z)/2bb(Z))^n$，且 $lambda(K_n(x)) = 2^(-n)$。集合 $G_(n-1) without G_n$ 称为第 $n$ 层二进壳。
]

度量与滤链彼此相容：若 $d(x,y) < 2^(-n)$，则 $y in K_n(x)$；反之 $y in K_n(x)$ 蕴含 $d(x,y) <= 2^(-n)$，且 $K_n(x)$ 的直径恰为 $2^(-n)$。每个非零元恰属于唯一一层二进壳。由此可得 $G$ 的一维 Hausdorff 测度不超过 $1$，而其 Hausdorff 维数等于 $1$。

以 $k_i$ 记 $k$ 的第 $i$ 个二进数字，Walsh 特征 $w_k(x) = (-1)^(sum_i k_i x_i)$ 给出 $G$ 的全部连续特征，并在 $L^2(lambda)$ 中标准正交；前 $2^n$ 个特征之和在 $G_n$ 上恒为 $2^n$，在其余处为 $0$。记 Dirichlet 核 $D_n = sum_(k<n) w_k$，Fejér 核 $K_n = n^(-1) sum_(k=1)^n D_k$。

#theorem[Fejér 核的非负性与最佳 $L^1$ 界][
对每个 $m$，二进阶 Fejér 核 $K_(2^m)$ 逐点非负且 $L^1(lambda)$ 范数为 $1$。对任意 $n >= 1$ 有
$ norm(K_n)_(L^1(lambda)) <= 17/15 , quad sup_(n>=1) norm(K_n)_(L^1(lambda)) = 17/15 . $
]
#proof[用 $D_(2^n)$ 的二进分裂恒等式把 $K_(2^n)$ 展开为 Rademacher 函数的乘积，再按壳层上的符号分裂逐层估计。]

若函数列 $(F_n)$ 满足每个 $F_n$ 在第 $n$ 层陪集上为常数，且 $F_n(x)$ 等于 $F_(n+1)$ 在 $K_n(x)$ 上的平均，则称其为二进鞅。令 $F^* = sup_n abs(F_n)$，以 $norm(F)_(H_p)^p = integral abs(F^*)^p dif lambda$ 定义二进 Hardy 空间 $H_p(G)$，$0 < p <= 1$。支撑在某个陪集上、平均为零且 $norm(a)_infinity <= 2^(-M/p)$ 的函数称为二进 $p$-原子。

#theorem[二进原子分解][
每个 $F in H_p(G)$，$0 < p <= 1$，可写成 $F_n = sum_(k=0)^infinity c_k S_(2^n)(a_k)$，其中 $a_k$ 为二进 $p$-原子，$S_(2^n)$ 为第 $2^n$ 阶 Walsh 部分和，并且
$ sum_(k=0)^infinity abs(c_k)^p <= (2 dot 9^p/(1-2^(-p))) norm(F)_(H_p)^p . $
反之，$ell^p$-可和的原子级数仍给出 $H_p(G)$ 中的二进鞅。
]
#proof[在极大函数超过阈值的陪集处停止鞅，把所得停止鞅按层级合并为原子，再估计停止集的测度。]

转向 $(0,infinity)$ 上的连续 Smoluchowski 凝聚方程。称核 $K(v,w)$ 容许，若它可测、非负、对称，满足幂增长 $K(v,w) <= kappa(1+v^gamma+w^gamma)$（$gamma >= 0$）以及半区间次单调性：$w <= v/2$ 时 $K(v-w,w) <= kappa K(v,w)$。常数核、加法核 $v^gamma+w^gamma$、沉降核 $(v^beta+w^beta) abs(v^(gamma-beta)-w^(gamma-beta))$ 及其雨核特例均容许。相应的凝聚算子为
$ Q(K,f)(v) = 1/2 integral_0^v K(v-w,w) f(v-w) f(w) dif w - f(v) integral_0^infinity K(v,w) f(w) dif w . $

#theorem[尾通量恒等式与渐近质量守恒][
设 $K$ 为增长指数 $gamma$ 的容许核，$f$ 可测且 $abs(f(v)) <= A(1+v)^(-q)$，其中 $q > 2$ 且 $q > 1+gamma$。则对每个 $M > 0$，
$ integral_0^M v Q(K,f)(v) dif v = - integral_0^M integral_(M-w)^infinity w K(w,u) f(w) f(u) dif u dif w , $
且右端随 $M -> infinity$ 趋于 $0$，因而截断一阶矩在极限下守恒。
]
#proof[在增益项中令 $v = w+u$ 并交换积分次序，被截断的恰是穿过 $M$ 的凝聚通量；再用幂增长界与 $(1+v)^(-q)$ 的衰减控制包络积分。]

#theorem[Rudin 平均定理][
设紧拓扑群 $G$ 强连续地作用于 Banach 空间 $Y$，并保持闭子空间 $X$。若 $Q: Y -> X$ 是到 $X$ 的连续线性投影，则其 Haar 平均
$ P y = integral_G pi(a) Q pi(a)^(-1) y dif mu(a) $
仍为到 $X$ 的投影，且与作用交换。若作用由等距算子给出，则 $norm(P) <= norm(Q)$；此时若等变投影唯一，它在所有到 $X$ 的投影中范数最小。
]
#proof[轨道连续性给出算子范数的一致界，使被积函数可积；Haar 测度的平移不变性给出等变性，而在 $X$ 上 $pi(a)^(-1) pi(a) = 1$，故 $P$ 在 $X$ 上为恒等。]

由此，有限维子空间在 $C(K,bb(C))$ 中的相对投影常数与绝对投影常数相等。

#theorem[Lebesgue 常数与投影常数][
设 $L_m = integral_(bb(T)) abs(sum_(k=-m)^m z^k) dif mu(z)$ 为圆周上的对称 Lebesgue 常数。则对每个 $m >= 1$，
$ (4/pi^2) log(m+1) < L_m <= 3 + (4/pi^2) log(m+1) , $
故 $lim_(m->infinity) L_m / log(m+1) = 4/pi^2$。对各向异性盒 $product_j lr(\{ -m_j, dots, m_j \}) subset bb(Z)^n$，相应三角多项式子空间的投影常数等于 $product_(j=1)^n L_(m_j)$。此外
$ lambda_(bb(C))(ell_1^n(bb(C))) = integral_0^infinity (1 - J_0(t)^n)/t^2 dif t , quad lim_(n->infinity) lambda_(bb(C))(ell_1^n(bb(C)))/sqrt(n) = sqrt(pi)/2 . $
]
#proof[前两条分别由正弦商积分表示与乘积测度的 Fubini 定理得到；最后一条将投影常数写成 Bessel 函数 $J_0$ 的积分，并用 $J_0(s/sqrt(n))^n -> exp(-s^2/4)$ 求渐近。]

对欧氏格点球，当 $n >= 2$ 时相应投影常数的阶为 $m^((n-1)/2)$。同样的方法给出 Sidon 常数的估计：若有限特征集 $Lambda$ 中每个特征至多有 $N$ 种方式写成 $Lambda$ 中两个特征之积，则 $lambda_(bb(C))(C_Lambda(G)) >= sqrt(abs(Lambda)/N)$；特别地对乘法 Sidon 集有
$ sqrt(abs(Lambda)^2/(2abs(Lambda)-1)) <= lambda_(bb(C))(C_Lambda(G)) <= sqrt(abs(Lambda)) . $
圆周上的解析单项式谱 $lr(\{1,dots,d\})$ 满足 $sqrt(d)/sqrt(2) <= "Sid" <= sqrt(d)$；在多维环面上，超收缩的 Bohnenblust–Hille 型估计给出
$ 500^(-m) ((n+m)/m)^((m-1)/2) <= "Sid"(Lambda_1(m,n)) <= (32 e)^m ((n+m)/m)^((m-1)/2) . $

== 完全单调函数与 Stieltjes–Bernstein 函数类

设 $f$ 是 $(0, infinity)$ 上的函数。若对每个非负整数 $n$ 有 $(-1)^n f^((n))(t) >= 0$（$t > 0$），则称 $f$ 完全单调。Bernstein 定理给出表示 $ f(t) = integral_0^infinity e^(-t x) dif mu(x) $，其中 $mu$ 是 $[0, infinity)$ 上的正 Borel 测度；反之每个这样的 Laplace 变换完全单调。完全单调函数自动光滑，且呈现严格正性二分：在一点取零值则恒为零，否则处处严格为正。闭半直线上的情形可由加性 Hankel 核 $H_f(t, u) = f(t + u)$ 的半正定性刻画，但须附加有界性与在 $0$ 处的右连续性。

#lemma[Turán–Fink 不等式][
若 $f$ 在 $(0, infinity)$ 上完全单调且不恒为零，则 $log f$ 在 $(0, infinity)$ 上为凸函数，并且对一切 $n >= 0$ 与 $t > 0$ 有
$ (f^((n+1))(t))^2 <= f^((n))(t) f^((n+2))(t). $
]
#proof[在 Bernstein 表示下，$f^((n))(t)$ 是 $x^n e^(-t x)$ 的积分，对 $x^(n/2) e^(-t x/2)$ 与 $x^((n+2)/2) e^(-t x/2)$ 应用 Cauchy–Schwarz 不等式即可；$n = 0$ 的情形即对数凸性。]

在完全单调函数中，Stieltjes 类由下述表示刻画。

#definition[$lambda$ 阶广义 Stieltjes 函数][
设 $lambda > 0$。若存在常数 $c >= 0$ 与 $[0, infinity)$ 上的 Borel 测度 $mu$，使 $x mapsto (1 + x)^(-lambda)$ 关于 $mu$ 可积，并且
$ f(t) = c + integral_0^infinity (t + x)^(-lambda) dif mu(x) quad (t > 0), $
则称 $f$ 属于 $cal(S)_lambda$。
]

$cal(S)_1$ 正是经典的 Stieltjes 函数类，其中 $mu$ 在 $0$ 处的原子对应奇异项 $a / t$。每个 $cal(S)_lambda$ 函数完全单调，并由同一积分全纯延拓到裂平面 $bb(C) without (-infinity, 0]$。类 $cal(S)_lambda$ 对正伸缩封闭，包含非负常数与移位幂核 $t mapsto (t + x)^(-lambda)$，并满足升阶包含 $cal(S)_lambda subset.eq cal(S)_(lambda+1)$：把表示测度换成以 $s mapsto lambda mu([0, s])$ 为密度的半直线 Lebesgue 测度即可。相应地，$t mapsto -f'(t) / lambda$ 属于 $cal(S)_(lambda+1)$，完全 Bernstein 函数的导数属于 $cal(S)_2$。包含 $cal(S) subset cal(S)_2$ 是严格的：$t mapsto (t + 1)^(-2)$ 属于 $cal(S)_2$，但其裂平面延拓在上半平面的点 $-2 + i / 10$ 处虚部为正，故不是 Stieltjes 函数。反过来，裂平面上全纯、沿正半轴取非负实值、在上半平面满足 Pick 条件 $0 <= op("Im")(z F(z))$ 且端点极限消失的函数是 Stieltjes 函数，其表示测度由沿负半轴的边界虚部恢复。

Thorin–Bernstein 函数是导数为 Stieltjes 函数的 Bernstein 函数。它们恰由表示 $ a + b t + integral_0^infinity log(1 + t/x) dif mu(x) $ 刻画，其中 $mu(\{0\}) = 0$ 且 $x mapsto log(1 + 1/x)$ 关于 $mu$ 可积；该表示唯一。此类对加法与非负数乘封闭，并严格包含于完全 Bernstein 函数类：$t mapsto t/(1+t)$ 是完全 Bernstein 函数却不是 Thorin–Bernstein 函数，而 $t mapsto 1 - e^(-t)$ 是 Bernstein 函数却不是完全 Bernstein 函数。Stieltjes 函数类与完全 Bernstein 函数类对非负线性组合、正伸缩、复合及逐点极限封闭；此外，对 $c >= 0$、$gamma, theta in [0, 1]$ 与 $epsilon in (0, 1]$，函数 $t mapsto (t + c)^gamma$、加权几何平均 $f^(1-theta) g^theta$ 以及 $s mapsto h(s^epsilon)$ 仍是完全 Bernstein 函数，而指数上界是尖锐的：$s mapsto s^2$ 不是完全 Bernstein 函数。

#theorem[Hausdorff 矩定理][
实数列 $(a_n)_(n>=0)$ 满足 $(-1)^k Delta^k a_n >= 0$（$k, n >= 0$）当且仅当存在 $[0, 1]$ 上的有限 Borel 测度 $nu$，使 $ a_n = integral_0^1 t^n dif nu(t) $ 对一切 $n$ 成立；这样的测度唯一且自动正则。
]
#proof[把单项式按 Bernstein 多项式基展开，可知完全单调性等价于矩泛函在 $[0, 1]$ 上的非负多项式上取非负值，再应用 Riesz–Markov 表示定理。]

完全单调函数限制到自然数得到完全单调序列，例如 $n mapsto (n + 1)^(-1)$ 由 Lebesgue 测度表示，而等差数列不是完全单调的。在单位区间上取核 $k_s(t) = (1 - t^s)/(1 - t)$，在 $t = 1$ 处取 $s$、在 $t = 0$ 处取 $1$。对 $[0, 1]$ 上的有限测度 $nu$，变换 $s mapsto integral_0^1 k_s(t) dif nu(t)$ 是 Bernstein 函数，其复变量版本在右半平面全纯。若 $nu != 0$，则存在 $[0, 1]$ 上的有限测度 $nu^*$，使 $ integral_0^1 t^s dif nu^*(t) = (integral_0^1 k_s(t) dif nu(t))^(-1) $ 对 $s >= 0$ 成立，两个变换互为倒数。特别地，若 $(a_n)$ 完全单调，则 $n mapsto (sum_(k=0)^n a_k)^(-1)$ 也完全单调。

称正的光滑函数 $f$ 对数完全单调，若 $-f' / f$ 完全单调；称 $[0, infinity)$ 上连续非负且光滑的函数 $g$ 为 Horn–Bernstein 函数，若 $g$ 为常数或 $g'$ 对数完全单调。对数完全单调函数本身完全单调，且该类对正数倍、逐点乘积、非负实幂以及严格正的逐点极限封闭，并包含一切非零 Stieltjes 函数；Horn–Bernstein 函数都是 Bernstein 函数，且包含所有完全 Bernstein 函数。

#theorem[Steutel–Kristiansen][
若 $f in cal(S)_2$ 在 $(0, infinity)$ 上不恒为零，则 $f$ 对数完全单调。
]
#proof[有限正混合 $sum_k p_k (t + a_k)^(-2)$（$p_k > 0$，$a_k > 0$ 两两不同）对数完全单调；每个非零的 $cal(S)_2$ 函数是这类混合的逐点极限，再应用极限封闭性。]

非零条件不可去：零函数属于 $cal(S)_2$ 却不取正值。阶数也不能换成 $3$：对数完全单调函数的全纯延拓在右半平面内无零点，而 $t mapsto (t + 1)^(-3) + 64 (t + 20)^(-3)$ 属于 $cal(S)_3$，其全纯延拓却有零点。

#theorem[Schoenberg 定理][
设 $V$ 为实内积空间。对称核 $K$ 条件负定当且仅当对每个 $t > 0$ 核 $e^(-t K)$ 半正定。特别地，$e^(-t norm(x - y)^beta)$ 对 $0 < beta <= 2$ 与 $t >= 0$ 半正定；而 $phi(norm(x - y)^2)$ 在所有维数上半正定当且仅当 $phi$ 完全单调。
]
#proof[把完全单调的 $phi$ 写成指数核的积分，并利用条件负定核在零和系数下的二次型非正。]

维数限制不可去：$t mapsto cos sqrt(t)$ 在一维上给出半正定核，却不是完全单调的。

设 $(S_t)_(t>=0)$ 是实 Banach 空间 $X$ 上的强连续压缩半群，$f$ 为 Bernstein 函数。由 $s mapsto e^(-t f(s))$ 的 Bernstein 测度 $eta_t$ 定义从属半群 $S_t^f x = integral_0^infinity S_u x dif eta_t(u)$。它仍为强连续压缩半群，且 $S^("id") = S$、$(S^f)^g = S^(g compose f)$。若 $f(s) = a + b s + integral_0^infinity (1 - e^(-s x)) dif nu(x)$，则生成元 $A$ 的定义域包含于 $A^f$ 的定义域，且
$ A^f x = - a x + b A x + integral_0^infinity (S_u x - x) dif nu(u). $

Laplace 变换的边界行为也由表示测度决定：$t -> infinity$ 时 $f(t) -> mu(\{0\})$，$t -> 0^+$ 时 $f(t) -> mu([0, infinity))$，且 $f$ 有界当且仅当 $mu$ 有限。$f$ 在闭半直线上光滑且完全单调，当且仅当表示测度的各阶矩有限，此时 $ integral_0^infinity x^n dif mu(x) = (-1)^n f^((n))(0) $。Widder–Feller 反演以
$ W_n(f, x) = sum_(k=0)^n (-1)^k / k! (n / x)^k f^((k))(n / x) $
逼近分布函数：在 $mu$ 的每个连续点 $x > 0$ 处，$W_n(f, x) -> mu([0, x])$。又如 $t mapsto e^(-sqrt(t))$ 完全单调且在 $[0, infinity)$ 上连续，但在 $0$ 处不可微。

最后，称 $f$ 双曲完全单调，若 $f >= 0$，且对每个 $u > 0$，$w mapsto f(u v(w)) f(u / v(w))$ 在 $w >= 2$ 上连续完全单调，其中 $v(w) = (w + sqrt(w^2 - 4))/2$。非负常数属于此类，而 $t mapsto 1 + (log t)^2$ 不属于此类。双曲 Bessel 核 $t^(-1) exp(-((a^2 + b^2)/(a b) t + a b/t))$（$a, b > 0$）给出有限测度，其 Laplace 变换在闭半直线上光滑且完全单调。

== 单位圆盘上的函数论：Blaschke 乘积、圆盘代数与共形几何

记 $bb(D)$ 为开单位圆盘，$bb(T)$ 为单位圆周。设 $A$ 是 $bb(D)$ 内的有限多重集，$u$ 是模等于 $1$ 的复数。

#definition[有限 Blaschke 乘积][
  有限 Blaschke 乘积是 $B_(u,A)(z) = u product_(a in A) frac(z - a, 1 - overline(a) z)$，它在 $bb(D)$ 上全纯，并在 $bb(T)$ 上取模为 $1$ 的值。
]

它可以写成两个互素多项式之商 $P_(u,A) / Q_A$，其中 $P_(u,A)(X) = u product_(a in A) (X - a)$，$Q_A(X) = product_(a in A) (1 - overline(a) X)$。于是方程 $B_(u,A)(z) = w$ 等价于 $P_(u,A) - w Q_A$ 在 $z$ 处为零，后者的次数恰为 $A$ 的基数。由对数导数公式 $B'_(u,A) = B_(u,A) Lambda_A$ 可知临界点集有限，其基数不超过 $2 abs(A) - 2$，并且关于圆反演 $b mapsto 1 / overline(b)$ 对称；在无极点的圆盘内，当 $norm(z)$ 大于每个零点的模时，$op("Re")(z B'_(u,A)(z) / B_(u,A)(z)) > 0$。在边界上，平均相位函数
$ beta_(u,A)(t) = frac(op("arg") u + sum_(a in A) beta_a (t), abs(A)), quad beta_a (t) = t - 2 op("arg")(1 - overline(a) e^(i t)) $
是 $bb(R)$ 上的严格递增满射，因而把每个纤维 $lr(\{ z in bb(T) | B_(u,A)(z) = e^(i t) \})$ 参数化为 $abs(A)$ 个光滑逆分支。反过来，在半径大于 $1$ 的圆盘上全纯的非零函数，都可分解为有限 Blaschke 乘积与一个无零点因子之积。

在闭圆盘 $overline(bb(D))$ 上连续、在 $bb(D)$ 内全纯的函数，按上确界范数构成圆盘代数 $A(bb(D))$。它是 $C(overline(bb(D)), bb(C))$ 的闭子代数，因而是交换 Banach 代数；多项式在其中按范数稠密，而限制到 $bb(D)$ 给出到有界全纯函数代数的等距嵌入。每个 Gelfand 特征都是闭圆盘上某点处的求值；一个元素可逆当且仅当它在闭圆盘上无零点，可逆对则对应于没有公共零点。

#theorem[Fisher 闭凸包定理][
  圆盘代数 $A(bb(D))$ 的闭单位球等于非常值首一有限 Blaschke 乘积的凸包的闭包。
]
#proof[先用单个 Blaschke 因子的有限等权平均逼近任意模为 $1$ 的常数，再对闭单位球中的函数作同样的凸组合逼近；范数严格大于 $1$ 的元素显然不属于该闭凸包。]

#theorem[线性等距的边界表示][
  设 $S : A(bb(D)) -> A(bb(D))$ 是 $bb(C)$-线性等距，不假定满射。则存在闭集 $K subset.eq bb(T)$ 以及连续映射 $rho, phi : K -> bb(T)$，使 $S$ 由函数在 $K$ 上的边界取值经 $rho$ 与 $phi$ 表示出来。
]
#proof[单位圆周上每点处的求值泛函是对偶闭单位球的实极点，上述表示即由此得到；算子范数为 $1$ 但非等距的算子不具有这种表示。]

设 $D subset.eq bb(C)$，$z in D$。若存在全纯双射 $f : bb(D) -> D$ 且 $f(0) = z$，则定义共形半径 $r_D (z) = norm(f'(0))$；这样的 $f$ 在复合单位圆盘旋转的意义下唯一，故定义与选取无关。当 $D$ 开、单连通且 $D != bb(C)$ 时这样的 $f$ 存在，此时 $r_D (z) > 0$；圆盘 $B(z, r)$ 在其中心处的共形半径为 $r$，单位圆盘在 $z$ 处为 $1 - norm(z)^2$。共形半径对区域单调，并对全纯双射满足 $r_(g(D)) (g z) = norm(g'(z)) r_D (z)$。

#theorem[Koebe 四分之一定理][
  对任意 $z in bb(C)$ 与 $D subset.eq bb(C)$，有 $frac(1, 4) r_D (z) <= op("dist")(z, D^c)$，从而 $B(z, r_D (z) / 4) subset.eq D$；若存在以 $z$ 为中心的共形映射，则反向地有 $op("dist")(z, D^c) <= r_D (z)$。
]
#proof[把 $D$ 拉回单位圆盘，再对单叶函数应用 Schwarz 引理与 Koebe 覆盖定理；Koebe 函数说明常数 $1/4$ 不能再改进。]

单连通真区域 $Omega$ 上的共形 Green 函数由
$ g_Omega (z, w) = - op("log") frac(norm(phi(z) - phi(w)), norm(1 - overline(phi(w)) phi(z))) $
给出，其中 $phi : Omega -> bb(D)$ 是任意全纯双射。它与 $phi$ 的选取无关，关于两个变量对称且非负，并满足共形不变性与区域单调性；$g_(bb(D)) (0, z) = op("log")(1 / norm(z))$。对对称角域 $lr(\{ w != 0 | - pi / (2 alpha) < op("arg") w < pi / (2 alpha) \})$（$alpha >= 1/2$）有显式公式
$ g_S (z_1, z_2) = op("log") frac(norm(z_1^alpha + overline(z_2^alpha)), norm(z_1^alpha - z_2^alpha)) $。

#theorem[Borel–Carathéodory 不等式][
  设 $R > 0$，$f$ 在 $B(0, R)$ 上全纯，且在其上 $op("Re") f <= M$，其中 $M$ 为任意实数。则对 $norm(z) < R$ 有
  $ norm(f(z) - f(0)) <= frac(2 (M - op("Re") f(0)) norm(z), R - norm(z)) $，
  从而 $norm(f(z)) <= frac(2 M norm(z), R - norm(z)) + frac(R + norm(z), R - norm(z)) norm(f(0))$。
]
#proof[把 $f - f(0)$ 乘以适当的相位后在圆盘上对实部应用最大值原理；常数函数说明 $M <= 0$ 时等号可以成立。]

#theorem[多项式增长的 Carlson 定理][
  设 $f$ 在闭右半平面上连续、在开右半平面上全纯，并满足 $norm(f(z)) <= C (1 + norm(z))^M$。若 $f$ 在所有正整数处为零，则 $f$ 恒为零。
]
#proof[取有限右半平面 Blaschke 乘积 $product_(k=1)^N frac(z - k, z + k)$，它在虚轴上模为 $1$，在右半平面内模不超过 $1$；在右半圆盘上对二者之积应用最大模原理，再令 $N -> infinity$。指数型函数 $op("sin")(pi z)$ 说明多项式增长条件不能换成指数型增长。]

#theorem[Casorati–Weierstrass 定理][
  若 $f$ 是超越整函数，则对任意 $R in bb(R)$，集合 $f lr(\{ z in bb(C) | norm(z) > R \})$ 在 $bb(C)$ 中稠密。
]
#proof[若像不稠密，则存在 $a$ 与 $epsilon > 0$，使 $f$ 在某圆盘外部避开 $B(a, epsilon)$；于是 $1 / (f - a)$ 在无穷远附近有界并可延拓到无穷远点，从而 $f$ 为有理函数，与超越性矛盾。]

同一批结果还给出若干经典结论。Boutroux–Cartan 引理断言：给定 $n$ 个复数与 $H > 0$，存在至多 $n$ 个半径之和不超过 $2 e H$ 的闭圆盘覆盖这些点，在其外部有 $H^n < product_i norm(w - z_i)$；对分解为 $P(w) = c product_i (w - z_i)$ 的多项式即 $abs(c) H^n < norm(P(w))$。Walsh–Sewell–Tamrazov 定理说明：若 $sigma$ 在闭单位圆盘上连续、在其内部全纯，并在边界点附近的单位圆弧上具有连续的方向导数，则 $sigma$ 在该边界点处具有实心导数。处处非零的连续曲线在紧区间上存在连续的辐角提升，闭曲线的绕数等于提升的增量除以 $2 pi$，由此得到圆盘上的辐角原理与零点存在性。此外，实参数多项式族的根可以连续地选取，而在多维系数空间上存在单值性障碍。

== 复分析中的展开、分解与逼近

设 $f$ 为整函数，$M_f(r) = max_(abs(z) = r) abs(f(z))$。增长阶定义为
$ rho(f) = limsup_(r -> infinity) frac(log log M_f(r), log r) $。
多项式的阶为 $0$，$exp(z^n)$ 的阶为 $n$。有限阶整函数的零点收敛指数不超过增长阶；当该指数小于 $2$ 时，亏格一的标准乘积给出阶不超过 $2$ 的整函数，并在例外圆盘之外具有最小模下界。

#theorem[Hadamard 因子分解][
设 $f$ 为非零整函数，增长阶不超过 $A$ 且只有有限多个零点，则存在多项式 $P != 0$ 与次数不超过 $floor(A)$ 的 $Q$，使
$ f(z) = P(z) exp(Q(z)) $。
特别地，无零点的有限阶整函数是某个多项式的指数。
]
#proof[若 $exp(H)$ 的阶不超过 $A$，则 $H$ 是次数不超过 $floor(A)$ 的多项式；把有限多个零点并入 $P$ 即得所述分解。]

同一论证给出商的形式：若 $F$、$G$ 是增长阶不超过 $A$ 的非零整函数且处处零点重数相同，则 $F = G exp(P)$，$P$ 为多项式。有限阶假设不可去掉。

在单位圆盘上，若 $f$ 在闭圆盘上连续、内部全纯，则 $f(w) = sum_(n >= 0) a_n w^n$，系数由边界 Fourier 积分给出。若边界函数的导数满足 $lambda$ 阶奇性界，则 $abs(a_n) = O(n^(-1-lambda))$，系数绝对可和；逆命题对边界倒数成立。

#theorem[单位圆盘上的 Dirichlet 原理][
设 $f$ 为单位圆周上的连续实函数。Poisson 积分
$ P[f](r e^(i theta)) = frac(1, 2 pi) integral_(-pi)^pi f(tau) frac(1 - r^2, 1 - 2 r cos(theta - tau) + r^2) dif tau $
在开圆盘上调和、在闭圆盘上连续且在边界等于 $f$，这样的延拓唯一；在闭圆盘上连续、内部一阶连续可微且边值相同的函数中，它使能量
$ E(u) = frac(1, 2 pi) integral.double_(bb(D)) (u_x^2 + u_y^2) dif x dif y $
取最小值。
]
#proof[核的余弦展开给出调和 Fourier 级数与能量的极坐标 Parseval 分解；与边值为零的函数作正交分解即得极小性。]

设 $X$ 为带基点的拓扑空间，连续函数 $psi$ 满足 $psi(0) = 0$ 与 $exp(psi(x)) = f(x)$，称 $psi$ 为 $f$ 的规范对数。它在预连通空间上唯一，在拓扑实向量空间上总存在，其实部为 $log abs(f(x))$，虚部为连续辐角，并对逐点乘法可加。若 $abs(f(y) - 1) <= r < 1$，则
$ abs(psi(x) - (f(x) - 1)) <= frac(r^2, 2(1 - r)) $。

#theorem[对数共轭定理][
设 $Omega subset bb(C)$ 为开集，$u$ 在 $Omega$ 上调和，$a_1, dots, a_N in.not Omega$ 在每个有界余连通分支中各取一点，则存在 $Omega$ 上的全纯函数 $g$ 与实数 $c_1, dots, c_N$，使
$ u(z) = op("Re") g(z) + sum_(j = 1)^N c_j log abs(z - a_j) $。
若 $Omega$ 的余集没有有界连通分支，则 $u$ 是某个全纯函数的实部。
]
#proof[复偏导 $partial_x u - i partial_y u$ 在 $Omega$ 上全纯，其沿闭曲线的积分实部为零；取实权 $c_j$ 抵消全部周期后，剩余部分有全纯原函数。]

平移后的 Schwarz 反射把闭上半平面上连续、内部全纯且把边界直线映入另一水平直线的函数延拓为全纯函数。配合线性增长的 Liouville 定理（线性增长的整函数必为仿射），可得半平面上有界且远离零、边界上模为 $1$ 的全纯函数必为常数；Blaschke 因子表明有界性不能代替远离零的条件。

平面连续统 $K$ 的外部共形映射把单位圆盘外部双射到 $K$ 的余集，并在无穷远处满足 $psi(w) / (gamma w) -> 1$。Jordan 域的外部共形映射在归一化下存在且唯一。Faber 系数满足 $abs(a_j) <= M r^(-j)$，圆盘情形下与 Taylor 系数只差一个幂次因子。若基多项式在 $K$ 上一致有界且系数绝对可和，则部分和的误差由系数尾部控制。

#theorem[Mergelyan 逼近定理][
设紧集 $K subset bb(C)$ 没有有界余连通分支。若 $f$ 在 $K$ 上连续、内部全纯，则对任意 $epsilon > 0$ 存在多项式 $p$ 使
$ sup_(z in K) abs(f(z) - p(z)) < epsilon $。
若 $f$ 在 $K$ 上处处不为零且模有正下界，则可取 $p = exp(q)$，其中 $q$ 为多项式。
]
#proof[先用径向磨光核把 $f$ 延拓为某邻域上的一阶连续可微函数，再用外部共形核沿余集分支中的折线弧修正其共轭 Wirtinger 导数。]

两个条件都不可缺：闭圆盘上的共轭函数与单位圆上的倒数函数都不能被多项式一致逼近。

多项式 Lagrange 外推权是幂矩方程组的唯一解，误差由 Hermite 围道积分给出；对整函数，一致有界的互异节点组的外推多项式在紧集上一致收敛到 $f$。

#theorem[Iyer–Pfluger 唯一性定理][
设整函数 $h$ 满足 $abs(h(z)) <= C exp(sigma abs(z)^2)$，其中 $sigma < pi / 2$，且在 Gauss 整数格上有界，则 $h$ 为常数。
]
#proof[在方格上作 Lagrange 插值并用增长界估计余项，极限下插值式退化为 $h$ 的取值；临界指数处由方格 sigma 函数给出反例。]

指数型空间 $A_(1, B)$ 由满足 $norm(f)_B = sup_w abs(f(w)) e^(-B abs(w)) < infinity$ 的整函数组成；$f in A_1$ 当且仅当其 Taylor 系数满足 $abs(f^((j))(0) / j!) <= C b^j / j!$。以整函数 $g$ 为符号的无穷阶微分算子 $g(-i cal(D))$ 是 $A_1$ 上的连续线性算子，以平面波 $e^(i a w)$ 为特征函数；超振荡序列 $(cos(w / n) + i a sin(w / n))^n$ 在 $A_1$ 中收敛到 $e^(i a w)$。

单位圆盘的自映射 $g$ 若满足 $g(0) = 0$，则 $abs(g'(0)) <= 1$，且
$ abs(g(z)) <= abs(z) frac(abs(g'(0)) + abs(z), 1 + abs(g'(0)) abs(z)) $。
固定原点的内函数保持圆周上的规范 Haar 测度，与内函数复合后仍为内函数。

其余结构各司其职：全纯函数芽的 Poincaré–Volterra 空间以芽截面为图册成为复流形；可求长 Jordan 曲线上的规范弧长平方范数给出正交多项式展开与根积的上下界；类 $cal(M)$ 的亚纯映射在奇异集上具有全平面的聚值集；可逆矩阵上的 Laurent 泛函演算保持相似不变性；超复数域 $bb(C)^*$ 的有限部分模去无穷小理想后与 $bb(C)$ 同构。

== 复平面上的对数势、Pick 函数与多项式根的分布

设 $bb(R)_(>= 0 infinity)$ 为扩展非负实数轴。在其上定义负、正对数部分：$L_-(0) = infinity$，$L_-(x) = -log x$（$0 < x <= 1$），$L_-(x) = 0$（$x >= 1$）；$L_+(infinity) = infinity$，$L_+(x) = log x$（$1 <= x < infinity$），其余情形取 $0$。二者都是连续函数，并满足层蛋糕表示
$ L_-(x / r) = integral_0^r 1_(x <= t) t^(-1) dif t $
（$r > 0$）。对 Möbius 变换 $psi(z) = (a z + b) / (c z + d)$，令其模在无穷远点取 $norm(a) / norm(c)$；只要 $a d - b c != 0$，$z |-> abs(psi(z))$ 在黎曼球面上连续，并且其单位圆原像上的有理 Jensen 不等式成立。

#theorem[Möbius 对数势的唯一性][设 $m_1, m_2$ 为黎曼球面上的 Borel 概率测度。若对几乎处处的系数四元组 $(a, b, c, d)$ 都有
$ integral L_-(abs(psi(z))) dif m_1(z) <= integral L_-(abs(psi(z))) dif m_2(z) $，
则 $m_1 = m_2$。]
#proof[将假设沿系数空间积分，并利用层蛋糕表示把两侧化为对一族足够丰富的检验函数的积分比较，再由测度的唯一性得出相等。]

上半平面上全纯且虚部非负的函数称为 Pick 函数。记 Berg 规范化的核
$ K(t, z) = (t - z)^(-1) - t / (1 + t^2) $。

#theorem[Berg–Pick 表示][每个 Pick 函数 $f$ 唯一地表示为
$ f(z) = alpha + beta z + integral K(t, z) dif mu(t) $，
其中 $beta >= 0$，$mu$ 是使 $(1 + t^2)^(-1)$ 可积的 Borel 测度。]
#proof[由调和边界极小原理取到表示测度，再用 Stieltjes–Perron 反演证明唯一性。]

在边界上，若 $"Im" f(x + i y) / pi$ 随 $y -> 0^+$ 在开集 $U subset bb(R)$ 的紧子集上一致收敛于 $phi$，则 $mu$ 在 $U$ 上以 $phi$ 为密度；$mu({a}) = m$ 当且仅当 $y "Im" f(a + i y) -> m$。若 Nevanlinna 积分在开集 $E$ 的每点附近可全纯延拓，则 $mu(E) = 0$；反之，在 $mu$-零测的开集上，积分可在实轴上逐项求导。原子处的例子 $z |-> -z^(-1)$ 不连续，说明这些条件不能减弱。

上半平面的 Poisson 核为 $P_w(t) = pi^(-1) "Im" w / (("Re" w - t)^2 + ("Im" w)^2)$，它在边界集合上的积分给出调和测度；以区间为底的 Carleson 帐篷由 $a <= "Re" z <= b$ 与 $0 < "Im" z <= b - a$ 界定，帐篷测度不超过底边长的常数倍的测度称为 Carleson 测度。Poisson 卷积在 $L^2(bb(R), bb(C))$ 中收敛到 $f$，共轭 Poisson 卷积收敛到一维 Hilbert 变换，因而直线上的 Cauchy 积分的边界极限为 $-H f + i f$；闭半平面上连续有界且在上半平面调和的函数等于其边界迹的 Poisson 积分。

#theorem[Carathéodory 类与 Herglotz 表示][设 $F$ 在单位圆盘上全纯且实部非负。则存在单位圆周上的有限 Borel 测度 $mu$，使
$ F(w) = integral (zeta + w) / (zeta - w) dif mu(zeta) + i "Im" F(0) $，
于是对 $n >= 1$ 有 $norm(F^((n))(0) / n!) <= 2 "Re" F(0)$，且由 Taylor 系数组成的各阶 Carathéodory–Toeplitz 矩阵半正定。]
#proof[把 $F$ 化为右半平面上的正实部函数并应用 Poisson 表示；系数界与 Toeplitz 正性由矩展开直接得到。]

此外还有 Harnack 型估计 $ (1 - norm(z)) / (1 + norm(z)) "Re" F(0) <= "Re" F(z) $ 以及导数界 $norm(F'(z)) <= 2 "Re" F(z) / (1 - norm(z)^2)$。

把首一 $n$ 次多项式写成 $X^n + sum_(i < n) a_i X^i$，并以低次系数 $a$ 为参数。有限元组的非降重排对置换不变，且若两个元组在某个置换下逐项相差小于 $epsilon$，则它们的第 $k$ 小元素也相差小于 $epsilon$；因此第 $k$ 小的根模长连续依赖于 $a$。奇数次实系数多项式的有序根实部中至少有一个是原多项式的实根。另一方面，存在按字典序可测的根选择，由此得到经验根测度 $mu_p$，并且对紧支 $C^2$ 函数 $phi$ 有
$ (2 pi)^(-1) integral log norm(p(z)) Delta phi(z) dif z = integral phi dif mu_p $。
若权 $w_k >= 0$ 不全为零，则 $sum_k w_k product_(j != k) (X - Z_j)$ 的根都落在 $lr(\{ Z_j \})$ 的凸包内，模长不超过 $max_k norm(Z_k)$。

#theorem[连续根选择的单值性障碍][对每个 $n >= 2$，不存在连续映射 $s : bb(C)^n -> bb(C)$，使 $s(a)$ 是首一多项式 $X^n + sum_(i < n) a_i X^i$ 的一个根。]
#proof[根的置换给出系数空间上的非平凡覆叠，全局连续选择将给出它的连续截面，与单值性矛盾。]

#theorem[Runge 逼近与 Mittag-Leffler 定理][设 $K subset bb(C)$ 紧，$P$ 与 $K^c$ 的每个有界连通分支相交，则 $K$ 的邻域上的全纯函数可由极点在 $P$ 中的有理函数在 $K$ 上一致逼近；特别地，若 $K$ 没有有界补分支，则可由多项式逼近。又若 $Omega subset bb(C)$ 开，$S subset Omega$ 在 $Omega$ 中闭且离散，并在每点 $s in S$ 给定多项式 $Q_s$，则存在 $Omega$ 上的亚纯函数，其在 $s$ 处的主部为 $Q_s((z - s)^(-1))$。]
#proof[先用 Cauchy 积分的有限离散化得到以任意点为极点的逼近，再沿补分支把极点推移到 $P$ 或无穷远；主部情形沿紧 exhaustion 逐级修正。]

与之相关的还有 Cauchy–Fujiwara 根界，以及判据：亚纯函数 $f$ 为有理函数，当且仅当 $w |-> f(w^(-1))$ 在 $0$ 处亚纯。

本节其余结果涉及：复二次与实四次多项式的 Schur–Cohn 稳定性判据及其对二步线性递推渐近行为的分类；有界开集上的 Poincaré–Bohl 零点存在定理与多变量 Rouché 定理；恰当全纯映射的按重数计的纤维数为常数；两值 Montel 正规性判据与无穷远处的 Picard 定理；亚纯函数对数导数的 Nevanlinna 引理；黎曼曲面上 $1$-形式的闭路积分；以及实圆盘代数的径向膨胀与稳定性秩。

== 解析曲线上的反射、增长原理与零点分布

#definition[正则解析曲线][设 $Gamma subset.eq bb(C)$。若对每个 $z_0 in Gamma$ 存在 $r > 0$、开集 $V$ 以及从开圆盘 $lr(\{ w in bb(C) | abs(w) < r \})$ 到 $V$ 的双全纯映射 $phi$，使得 $phi(0) = z_0$、$phi'(0) != 0$，并且 $V inter Gamma$ 恰是 $phi$ 把实轴上某个开区间映成的像，则称 $Gamma$ 为正则解析曲线。]

开实区间或单位圆的开弧在导数处处非零的单射全纯映射下的像仍是正则解析曲线。设开集 $Omega subset.eq bb(C)$ 被正则解析曲线 $Gamma$ 分成两个不交的开部分 $Omega_+$ 与 $Omega_-$，并配有在 $Omega$ 上全纯、在 $Gamma$ 上满足 $S(z) = bar(z)$ 的函数 $S$（称为 Schwarz 函数），则称这一资料为反射域。对 $Omega_+$ 上的函数 $f$，定义其反射延拓

$ tilde(f)(z) = cases(f(z) & "若" z in Omega_+ union Gamma, overline(f(overline(S(z)))) & "若" z in Omega_-). $

#theorem[解析曲线上的 Schwarz 反射原理][设 $(Omega, Omega_+, Omega_-, Gamma, S)$ 为反射域。若 $f$ 在 $Omega_+$ 上全纯、在 $Omega_+ union Gamma$ 上连续且在 $Gamma$ 上取实值，则 $tilde(f)$ 在 $Omega$ 上全纯。]

#proof[映射 $z mapsto overline(S(z))$ 是 $Omega_+$ 与 $Omega_-$ 之间的反全纯对合，故延拓在 $Omega_-$ 上全纯；实值性与连续性保证两侧在 $Gamma$ 上有相同的边界值，局部化到曲线坐标后即归结为实轴上的经典反射原理。]

若 $Omega$ 连通且 $Omega_+$ 非空，则由恒等定理延拓唯一。基准例子是实轴（$S$ 为恒等映射）与单位圆（$S(z) = z^(-1)$，反射域可取对称圆环 $r < norm(z) < r^(-1)$）。

对导数处处非零的全纯函数 $f$，记 $"Sch"_f = frac(f''', f') - frac(3, 2) lr((frac(f'', f')))^2$。在非空开连通集 $U$ 上，$"Sch"_f$ 恒为零当且仅当 $f$ 与某个非退化 Möbius 变换 $z mapsto frac(a z + b, c z + d)$ 一致，其中 $a d - b c != 0$ 且分母在 $U$ 上无零点。充分性由直接计算得到；必要性令 $g = f''/f'$，条件化为 $g' = g^2/2$，积分后即得分式线性函数。例如 $op("exp")$ 的 Schwarz 导数恒为 $-1/2$，故它不与任何 Möbius 变换一致。

对 $a < b$，记开扇形 $Sigma_(a,b) = lr(\{ r e^(i theta) | r > 0, a < theta < b \})$，闭扇形则把 $r > 0$ 与 $a < theta < b$ 分别换成 $r >= 0$ 与 $a <= theta <= b$。

#theorem[扇形上的 Phragmén–Lindelöf 原理][设 $b - a < 2 pi$，$f$ 在 $Sigma_(a,b)$ 上全纯、在闭扇形上连续，并在两条边界射线上满足 $norm(f(z)) <= M$。若存在 $B > 0$ 与 $c < pi/(b - a)$ 使 $norm(f(z)) <= op("exp")(B norm(z)^c)$，则在整个闭扇形上 $norm(f(z)) <= M$。]

#proof[用指数映射把扇形拉回竖直带，对带上的函数乘以适当的衰减因子后应用带状域的 Phragmén–Lindelöf 定理；有限阶与多项式增长的各种变体由同一方法得到。]

临界指数不可放宽：$op("exp")$ 的阶为 $1$，在扇形 $(-pi/2, pi/2)$ 的两条边界射线上有界，却在该扇形内无界。有限阶整函数若在一个扇形之外有界、在该扇形内只有多项式增长，则在适当限制下必为常数。

#theorem[Hadamard 三圆定理][设 $0 < r_1 < r < r_2$，$f$ 在闭圆环 $r_1 <= norm(z - c) <= r_2$ 上连续、在开圆环上全纯。记 $M(s) = op("sup")_(norm(z - c) = s) norm(f(z))$。若 $M(r_1) <= A_1$ 且 $M(r_2) <= A_2$，则

$ M(r) <= A_1^(1 - theta) A_2^theta, quad theta = frac(op("log")(r/r_1), op("log")(r_2/r_1)). $]

证明是沿覆盖 $w mapsto c + e^w$ 把同心圆周拉回为竖直线，再应用三线不等式。于是 $t mapsto op("log") M(e^t)$ 是凸函数；Laurent 单项式 $a (z - c)^k$ 在整个区间上取等号，而 $z + z^(-1)$ 在圆环 $1 <= norm(z) <= 2$ 上给出严格不等式。

设 $f in bb(C)[X]$，记 $Z(f)$ 为其根集、$Z(f')$ 为其临界点集，并令

$ rho(f) = op("sup")_(z in Z(f)) op("inf")_(w in Z(f')) norm(w - z). $

Sendov 猜想断言：次数至少为 $2$、根全在闭单位圆盘内的首一复多项式满足 $rho(f) <= 1$。由 Gauss–Lucas 定理，$f'$ 的根落在 $f$ 的根的凸包内，因而无条件的界为 $rho(f) <= 2$；二次情形可直接算得 $rho(f) <= 1$。猜想中的界是精确的：$X^n - 1$ 的 Sendov 半径恰为 $1$，而 $X^n$ 的半径为 $0$。

对次数不超过 $n$ 的复多项式，Schur–Szegő 乘积定义为 $(f *_n g)(X) = sum_(k = 0)^n frac(f_k g_k, binom(n, k)) X^k$。若 $f$ 在 $norm(z) <= r_1$ 上无零点、$g$ 在 $norm(z) <= r_2$ 上无零点，则 $f *_n g$ 在 $norm(w) <= r_1 r_2$ 上无零点，且该半径不能放大。实系数首一二次多项式 $X^2 + a_1 X + a_0$ 的根全在开单位圆盘内，当且仅当 $0 < 1 + a_1 + a_0$、$0 < 1 - a_1 + a_0$ 且 $abs(a_0) < 1$。证明经 Cayley–Möbius 变换 $z mapsto (z + 1)/(z - 1)$ 把左半平面映到开单位圆盘；三次多项式以及 $2 times 2$、$3 times 3$ 实矩阵有相应的 Jury–Schur–Cohn 判别式，此时 Schur 稳定矩阵满足 $norm(A^k) <= C eta^k$ 且 $sum_k A^k = (1 - A)^(-1)$。

在几何方面，逐次挖去中间三分正方形得到的平面 Sierpiński 地毯是紧致且道路连通的连续统，并且在每一点附近都含有边界完全落在地毯内的小矩形。三角比度量 $s_D(x, y) = d(x, y) / op("inf")_(z in partial D) (d(x, z) + d(z, y))$ 在上半平面上等于 $op("tanh")(d_H(x, y)/2)$，并对平移、相似变换与区域单调性封闭。若多项式族在紧区间上系数连续、次数固定且每条纤维可分，则可在整个区间上连续选取全部根；对矩阵族即得连续特征值分支，在谱逐点不交时这些分支单射且两两不交。圆周上的族 $X^2 - z$ 没有连续根分支。

在分析方面，双边 $Z$ 变换 $X(z) = sum_(n in bb(Z)) x_n z^(-n)$ 在其收敛圆环内是以 $x_(-k)$ 为系数的 Laurent 级数，并可由 Cauchy 围道积分反演；单边变换是因果延拓的双边变换，满足左移公式与卷积定理。绝对可和系数幂级数构成的解析 Wiener 代数对线性因子与有限 Blaschke 乘积可除。Wirtinger 导数满足 Leibniz 法则、链式法则与积分型中值定理；单复变量时，$bar(partial)$-闭的函数在单连通域上有 $C^2$ 原函数，在 $bb(C) without {0}$ 上则有拓扑障碍。紧超椭圆曲面 $w^m = product_i (zeta - a_i)$ 上 Cauchy 型形式 $w^k upright("d") zeta/(zeta - c)$ 的留数可精确计算。单位圆盘自映射的迭代遵循 Denjoy–Wolff 二分法，Wolff 引理给出无内不动点时切圆盘的不变性，内不动点情形的收敛对左复合迭代函数系稳定。正则化 Cauchy 核 $(omega - i epsilon)^(-1)$ 的边界极限给出 Sokhotski–Plemelj 公式，矩形留数定理则把实轴上的反常积分沿水平带移动。

== 实代数曲线的 Schwarz 函数与解析 Besov 空间

把实平面与 $bb(C)$ 等同。设 $P(x,y) in bb(R)[x,y]$，其零点集 $Z_P$ 是一条平面实代数曲线。作 Wirtinger 替换

$ x = (z+w)/2 ，quad y = (z-w)/(2i) $，

得到复化 $Q(z,w) in bb(C)[z,w]$。它沿反对角线 $(z, overline(z))$ 的取值恰为 $P$ 在相应实点处的值，因而 $Q$ 在“共轭系数并交换 $z,w$”这一对合下不变；复化映射是单射，并把非零多项式映为非零多项式。把 $Q$ 看成关于 $w$ 的多项式，其系数是 $z$ 的多项式。

#definition[正则点][若 $z_0 in Z_P$，且偏导数 $P_x$、$P_y$ 中至少有一个在 $z_0$ 处不为零，则称 $z_0$ 为 $P$ 的正则点。]

由 Wirtinger 导数恒等式

$ frac(partial Q, partial w)(z, overline(z)) = (1/2)(P_x + i P_y) $

可知，$z_0 in Z_P$ 为正则点当且仅当 $Q$ 关于 $w$ 的偏导数在 $(z_0, overline(z_0))$ 处非零。不可约曲线的奇点只有有限多个。

#theorem[局部 Schwarz 函数与 Davis–Pollak 反射律][设 $z_0$ 是 $P(x,y)=0$ 的正则点。则存在 $z_0$ 的圆盘邻域 $U$ 与 $U$ 上的全纯函数 $S$，使得 $S(z_0)=overline(z_0)$，在 $U$ 上 $Q(z,S(z))=0$，并在 $Z_P inter U$ 上 $S(z)=overline(z)$；这样的 $S$ 唯一。又设 $f$ 是 $bb(C)$ 上的非常值亚纯函数，若它把某条实代数曲线上的一个非退化连续统（紧、连通且至少含两点）映入另一条实代数曲线，则 $f$ 与 $overline(f)$ 满足由这两条曲线的复化所给出的代数关系。]

#proof[在正则点处对 $Q(z,w)=0$ 应用关于 $w$ 的全纯隐函数定理，并以 $overline(z)$ 作为已知解；唯一性由恒等定理得到，因为非退化连续统的每一点都是聚点。反射律沿连通分支由延拓原理传播。]

直线与圆周给出最简单的例子：实轴的 Schwarz 函数是 $z$，单位圆的 Schwarz 函数是 $1/z$（$z != 0$），而过 $z_1 != z_2$ 的直线的 Schwarz 函数是整函数

$ overline(z_1) + frac(overline(z_2 - z_1), z_2 - z_1) (z - z_1) $，

相应的反射都是对合。整体延拓则需绕过分支点：称连续、单射且模趋于无穷的映射 $gamma : [0,infinity) -> bb(C)$ 为一条割线，其像是闭集；对任意有限集 $F$ 与基点 $z_0 in.not F$，可取一条割线使其像包含 $F$、避开 $z_0$，且补集开、连通并单连通。

#theorem[整体代数延拓与无穷远处的 Puiseux 一致化][设 $Q in bb(C)[z,w]$ 不可约且关于 $w$ 的次数为正。在割线补集上取定 $Q(z,w)=0$ 的一个解析分支，则它在该补集上单值延拓，并在无穷远处由 $z^(-1/d)$ 的幂级数（$d$ 为关于 $w$ 的次数）一致表示。若 $Q$ 是某个实不可约多项式的复化，且该多项式的实零点集无限，则 $Q$ 不可约；一般地，不可约 $Q$ 的光滑仿射曲线是连通的。]

#proof[在光滑基点集上利用覆叠的提升性质作单值延拓；不可约时该基点集开、连通且其补集有限。在无穷远处把 $w$ 视为 $z$ 的代数函数，结论由 Puiseux 定理给出。]

下面转向单位圆盘 $bb(D)$ 上的函数空间。

#definition[零光滑度解析 Besov 空间][设 $1 <= p,q <= infinity$，$f$ 在 $bb(D)$ 上全纯。记 $M_p(r)$ 为 $f'$ 在半径 $r$ 的圆周上关于归一化测度的 $L^p$ 范数。若 $q = infinity$，令

$ norm(f)_(p,q) = sup_(0<r<1) (1-r) M_p(r) $；

若 $q < infinity$，则令 $norm(f)_(p,q)$ 为 $r$ 的函数 $(1-r) M_p(r)$ 关于测度 $dif r / (1-r)$ 在 $(0,1)$ 上的 $L^q$ 范数。半范数有限的 $f$ 构成空间 $cal(B)^0_(p,q)(bb(D))$，并约定在圆盘外取零。]

#theorem[内点估计与完备性][对任意 $1 <= p,q <= infinity$ 及 $z in bb(D)$，

$ (1-abs(z))^2 abs(f'(z)) <= 12 norm(f)_(p,q) ，quad abs(f(z)-f(0)) <= frac(12 abs(z), 1-abs(z)) norm(f)_(p,q) $；

当 $p=infinity$ 时可改进为 $(1-abs(z)) abs(f'(z)) <= 3 norm(f)_(p,q)$ 与 $abs(f(z)-f(0)) <= 3 log frac(1, 1-abs(z)) norm(f)_(p,q)$。点值、导数值与各阶 Taylor 系数都是连续线性泛函，径向伸缩是压缩算子，半范数关于局部一致收敛具有 Fatou 性质，而该空间是完备的。]

#proof[在过 $z$ 的圆周上对 $f'$ 用 Cauchy 公式，再以 Hölder 不等式与 $M_p(r)$ 关于 $r$ 的单调性估计；指数单调性给出相应嵌入，Fatou 性质与完备性由半范数的下半连续性得到。]

#theorem[Besov–Bloch 等价与 Cauchy–Bergman 对偶][空间 $cal(B)^0_(infinity,infinity)(bb(D))$ 与圆盘 Bloch 空间相互连续线性嵌入。对共轭指数对 $(p,p')$、$(q,q')$ 及在某个更大圆盘上全纯的 $f$、$g$，归一化 Cauchy 配对满足

$ abs(lr(chevron.l f, g chevron.r)) <= abs(f(0)) abs(g(0)) + C norm(f)_(p,q) norm(g)_(p',q') $，

其中 $C$ 只依赖指数；此外有嵌入 $cal(B)^0_(p_2,q) subset.eq cal(B)^0_(p_1,q)$（$p_1 <= p_2$）与 $cal(B)^0_(p,q_1) subset.eq cal(B)^0_(p,q_2)$（$q_1 <= q_2$）。]

#proof[Green 公式把圆周配对化为导数与后向移位 $S^*$ 的 Bergman 配对加上常数项，再用 Hölder 不等式以及 Forelli–Rudin 圆周估计：当 $p>1$ 时 $integral_0^(2 pi) abs(1 - r e^(i theta))^(-p) dif theta <= C (1-r)^(1-p)$。]

零点与插值方面，按重数消失的函数可被有限 Blaschke 乘积整除，在 $H^1$ 中对 Blaschke 序列同样成立；由此得到零点容量（满足 $f(0)=1$ 且在给定零点集上消失的 Besov 函数的 $abs(f(0)) + norm(f)_(p,q)$ 的下确界）的 Blaschke 上界，且有限前缀的容量单调收敛到序列容量。Parseval 恒等式给出定量嵌入 $norm(f)_(2,2) <= norm(f)_(H^2)$。对任意 $epsilon > 0$，存在无限 Blaschke 序列，其归一化 Blaschke 乘积的 Bloch 半范数小于 $epsilon$。

最后，四进 Kahane 权生成 $bb(D)$ 上的 Herglotz–Riesz 函数 $H_delta$，其满足 $op("Re") H_delta > 0$，并沿正实轴在 $r_n = 1-4^(-n)$ 处爆破。对 $0 < t <= 1/32$ 有尖锐估计

$ (1-abs(z)^2) abs(H'_(t^4)(z)) <= 2^21 t^2 op("Re") H_(t^4)(z) $，

且对 $0<delta<1$，

$ integral_0^1 sqrt(op("Re") H_delta((1-4^(-(m+1))) e^(2 pi i phi))) dif phi -> 0 quad (m -> infinity) $。

== 解析零点极限集、正则解析边界延拓与环域畸变

设 $D subset bb(C)$，$(f_m)_(m in bb(N))$ 为 $D$ 上的一列函数。点 $z in D$ 属于下零点极限集，如果 $z$ 的每个邻域对一切充分大的 $m$ 都含有 $f_m$ 的零点；属于上零点极限集，如果每个这样的邻域对无穷多个 $m$ 含有零点。下零点极限集含于上零点极限集，二者都含于 $D$，且前者关于 $D$ 相对闭；对指标作有限平移或改动有限多个 $f_m$ 都不改变它们。序列刻画是：$z$ 属于下零点极限集当且仅当存在 $w_m -> z$，$w_m in D$，且 $f_m (w_m) = 0$ 对充分大的 $m$ 成立；上零点极限集只需把指标换成严格递增的子列。

#theorem[解析零点极限定理][
设 $D subset bb(C)$ 为开预连通集，$n >= 2$，$alpha_i$、$beta_i$ 在 $D$ 上全纯且均不恒为零，并设它们不构成退化的主导情形。令
$ f_m (z) = sum_(i=1)^n alpha_i (z) beta_i (z)^m . $
则 $f_m$ 的下零点极限集与上零点极限集相等，其共同集合由比较各 $beta_i (z)$ 的模并考察相应系数 $alpha_i (z)$ 是否消失来刻画。
]
#proof[在点 $z$ 处按模最大的若干项分组，消去公因子后化为有限项指数和的零点问题；并列最大时由辐角原理得到零点的存在与聚集，唯一主导项的系数消失时由其局部展开给出零点，其余情形由最大模原理排除。]

在 $bb(C)$ 上，$1 + z^m$ 的两个零点极限集都等于单位圆。条件 $n >= 2$ 与主导非退化的假设都不可去。

紧正则解析曲线的每个连通分支都是 Jordan 曲线，因而以正则解析曲线为边界的有界单连通域是 Jordan 域。

#theorem[边界局部坐标与保角延拓][
设 $U subset bb(C)$ 为有界单连通域，其边界为正则解析曲线。则 $U$ 的每个边界点都有一个双全纯的局部坐标，把 $partial U$ 拉直为实轴并把 $U$ 送到上半平面。进一步，$U$ 的任一 Riemann 映射 $phi$ 可全纯、单射且导数不为零地延拓到某个半径大于 $1$ 的开圆盘上，其延拓的像包含 $overline(U)$。
]
#proof[在边界点处用局部坐标把边界化为实轴，Schwarz 反射给出越过边界的延拓；局部延拓沿紧边界拼接，再由单射性与紧性得到整体延拓。]

单位圆盘的边界是正则解析曲线；$z + z^2/4$ 的像是非圆的有界单连通域，其边界仍正则解析，该映射可延拓到闭圆盘之外。开单位正方形与尖点域 $(1 - w)^2$ 的像给出反例：前者的边界在角点处不能被正则解析坐标穿过，后者不能保角延拓越过边界。

#definition[保角圆盘、保角环域与环模][
称 $U subset bb(C)$ 为保角圆盘，如果它与单位圆盘双全纯等价；称 $A$ 为保角环域，如果存在 $0 < r_1 < r_2$ 使 $A$ 与同心圆环 $lr(\{ z in bb(C) | r_1 < norm(z) < r_2 \})$ 双全纯等价，并定义其环模为 $op("Mod")(A) = (2 pi)^(-1) log (r_2 / r_1)$。保角圆盘恰为非空、开、单连通且不等于 $bb(C)$ 的集合。
]

环模是保角不变量，两个同心圆环双全纯等价当且仅当内外半径之比相等。保角环域的有界内余集是紧的；$A$ 是 $B$ 的本质子环域可内蕴地刻画为 $A subset B$ 且 $A$ 的有界内余集含于 $B$ 的有界内余集。

#theorem[环模的超可加性][
设 $B$ 为保角环域，$(A_i)_(i in I)$ 为 $B$ 的两两不交的本质子环域的有限族，则
$ sum_(i in I) op("Mod")(A_i) <= op("Mod")(B) . $
特别地，环模在本质子环域上单调，同心圆环的径向分割使等号成立。
]
#proof[把 $B$ 共形化为同心圆环，对曲线族应用平面 $2$-模的并联不等式；等号情形由显式计算给出。]

对 $m > 0$，记 $rho^*(m)$ 为单位圆盘内环模不小于 $m$、内洞含原点的保角环域中内洞点模长的上确界。

#theorem[环域控制的 Koebe 畸变][
设 $D$ 为保角圆盘，$A subset D$ 为环模不小于 $m > 0$ 的保角环域，$F$ 在 $D$ 上全纯单射，$r = rho^*(m)$。则对 $A$ 的有界内余集中的任意 $z_1, z_2$，
$ ((1 - r)/(1 + r))^2 norm(F'(z_1)) norm(z_2 - z_1) <= norm(F(z_2) - F(z_1)) , $
且导数在该内余集上有同类型的双边控制。并有 $exp(-2 pi m) <= r < 1$；当 $m <= 0$ 时 $rho^*(m) = 1$。
]
#proof[由 Montel 紧性得到内洞半径的一致界 $r < 1$，把 $F$ 归一化后在内洞上应用 Koebe 畸变定理；嵌套圆盘的情形由 $V without overline(U)$ 的有界内余集恰为 $overline(U)$ 归结为同一论证。]

若 $D$ 有界而 $E$ 含于 $A$ 的有界内余集，则 $E$ 的直径不超过 $r$ 乘以 $D$ 的直径。

设 $0 < r < 1$，$A_r = lr(\{ z in bb(C) | r < norm(z) < r^(-1) \})$。环域 Hardy 空间 $H^2(A_r)$ 由在 $A_r$ 上全纯、且同心圆周上的平方均值之和在 $rho in (r, 1]$ 上一致有界的函数组成。

#proposition[环域 Hardy 空间的 Laurent 刻画][
取第 $k$ 个 Laurent 系数 $c_k (f)$，则
$ H^2(A_r) arrow.l.r.double ell^2(bb(Z), bb(C)) $
是线性等距同构，其中右端的权为 $r^(2k) + r^(-2k)$。于是 $lr(\{ z^k / sqrt(r^(2k) + r^(-2k)) \})_(k in bb(Z))$ 是一组标准正交基。
]
#proof[圆周上的 Parseval 恒等式把平方均值展开为 Laurent 系数的加权和，一致有界与加权和可和等价，由此得到等距同构；反向构造由加权平方可和系数生成的级数给出。]

点值泛函由再生核实现，因而连续。余环域上的对偶空间是 Laurent 多项式在权 $r^(abs(k))$ 下的完备化，同样等距同构于 $ell^2(bb(Z), bb(C))$，并含有来自 $L^2(bb(T))$ 与圆周上连续函数的嵌入。环域上的 $C^(kappa, alpha)$ 空间可用 Wirtinger 导数或极坐标导数定义。

== 单位球上的加权 Bergman 理论、Békollé–Bonami 权类与双单叶函数

设 $X$ 为复赋范空间，$Y$ 为复 Banach 空间。称开集 $U subset X$ 上的映射 $F : U -> Y$ 为复解析的，若它在每一点复 Fréchet 可微。记 $P_s(F)(z) = frac(1, s!) D^s F(0)(z, dots, z)$ 为 $F$ 在原点的 $s$ 次齐次 Taylor 项，它对复数乘法的 $s$ 次齐次性是直接的。

#theorem[无限维解析性][设 $X$ 为复赋范空间，$Y$ 为复 Banach 空间，$U subset X$ 为开集。则 $U$ 到 $Y$ 的映射复解析当且仅当它处处复 Fréchet 可微，此时它各阶连续可微。若 $F$ 在半径 $R > 0$ 的开球上复 Fréchet 可微且 $norm(F) <= M$，则对球内每一点 $z$ 有
$ F(z) = sum_(s >= 0) P_s(F)(z), quad norm(P_s(F)(z)) <= M lr((frac(norm(z), R)))^s, $
且该级数在同心子球上一致收敛，余项由几何级数控制。]

#proof[在有限维切片上用多圆盘上的混合导数 Cauchy 估计与 Osgood 光滑性，再以范数逼近回到一般情形；齐次项的范数估计给出绝对收敛与同心子球上的一致收敛。]

特别地，若整映射 $F$ 全局有界，则对一切 $s >= 1$ 有 $P_s(F) = 0$，即 $F$ 为常值，这是 Liouville 定理的 Banach 空间形式。当 $dim X > 1$ 时，任一正次数的多重线性型都在单位球面上某点处沿对角线取零，因此正次数齐次项不可能处处非零。

记 $bb(B)^n$ 为 $bb(C)^n$ 中的开单位球，$tau(bb(B)^n) = lr(\{ r in bb(R)^n | r_j >= 0, norm(r) < 1 \})$ 为其 Reinhardt 基，$Delta_n = lr(\{ rho in (0, infinity)^n | sum_(j=1)^n rho_j < 1 \})$ 为标准开单纯形。

#proposition[单纯形上的 Dirichlet 积分与平方根换元][设 $beta_0 > 0$，$beta_j > 0$。则
$ integral_(Delta_n) (1 - sum_(j=1)^n rho_j)^(beta_0 - 1) product_(j=1)^n rho_j^(beta_j - 1) dif rho = frac(Gamma(beta_0) product_(j=1)^n Gamma(beta_j), Gamma(beta_0 + sum_(j=1)^n beta_j)), $
且 $rho |-> (sqrt(rho_1), dots, sqrt(rho_n))$ 给出 $Delta_n$ 与 $tau(bb(B)^n)$ 之间的换元。特别地，当 $nu > -1$ 时，$Delta_n$ 上任何有界可测函数都对权 $(1 - sum_j rho_j)^nu product_j rho_j^(p_j)$ 可积。]

#proof[对各坐标逐次作 Beta 积分并用 Fubini 定理即得积分公式；平方根换元由逐坐标变换的 Jacobi 行列式给出。]

对 $nu > -1$，令 $dif v_nu (z) = c_(n, nu) (1 - norm(z)^2)^nu dif cal(V)(z)$，其中 $c_(n, nu) = frac(Gamma(n + nu + 1), pi^n Gamma(nu + 1))$；这是 $bb(B)^n$ 上的概率测度，并在酉群作用下不变。坐标平方模映射 $z |-> (abs(z_1)^2, dots, abs(z_n)^2)$ 把球上的 Lebesgue 测度推为 $pi^n$ 倍的 $Delta_n$ 上的 Lebesgue 测度，于是径向积分化为单纯形上的积分。记 $cal(A)_(nu)^2(bb(B)^n)$ 为 $L^2(bb(B)^n, dif v_nu)$ 中具有全纯代表元的闭子空间，$bb(P)_nu$ 为到该子空间的正交投影；点值泛函在紧子集上一致有界，故该空间可分。

#theorem[单项式正交基与 Bergman–Toeplitz 算子][设 $nu > -1$。则
$ integral_(bb(B)^n) abs(z^alpha)^2 dif v_nu (z) = frac(alpha! Gamma(n + nu + 1), Gamma(n + abs(alpha) + nu + 1)), $
且规格化单项式 $e_alpha = omega_(nu, alpha) z^alpha$ 构成 $cal(A)_(nu)^2(bb(B)^n)$ 的完备标准正交基，并有 $chevron.l e_beta, u chevron.r = omega_(nu, beta)^(-1) frac(partial^beta u(0), beta!)$。对 $a in L^infinity(dif v_nu)$，压缩算子 $T_a = bb(P)_nu M_a$ 满足 $norm(T_a) <= norm(a)_(infinity)$ 与 $T_a^* = T_(bar(a))$，并在酉变换下协变；多环面不变的符号被同一组基对角化。]

#proof[由极坐标与单纯形换元，不同单项式正交且范数可精确计算；完备性来自全纯函数 Taylor 展开在同心球上的一致收敛；Toeplitz 算子的范数估计、伴随与协变性由正交投影和逐点乘法的有界性直接推出。]

转到单位圆盘 $bb(D)$。对单位圆周上规格化长度为 $ell$ 的弧 $I$，Carleson 方块 $S(I)$ 由 $1 - norm(z) <= ell$ 界定，其 $rho$-上半部 $T_rho(I)$ 再要求 $(1 - rho) ell < 1 - norm(z)$。给定旋转参数 $alpha$，$cal(D)(alpha)$ 的第 $n$ 代弧长为 $2^(-n)$、起点为 $alpha + k 2^(-n)$；相应的上半部唯一地铺满 $bb(D)$，并给出树状的双曲伪度量 $beta_(cal(D)(alpha))(z, zeta)$。通常的双曲距离被 $6 (1 + beta_(cal(D)(alpha)))$ 控制，反向的常数不存在：跨根射线的点对可使二进距离任意大而双曲距离保持有界。

#definition[Békollé–Bonami 权类][设 $Omega subset bb(D)$ 可测，$p > 1$，$w$ 在 $Omega$ 上几乎处处正且有限，并且 $integral_Omega w dif A < infinity$。称 $w in B_(p, Omega)$，若
$ op("sup")_(I) lr((frac(1, abs(S(I))) integral_(S(I) inter Omega) w dif A)) lr((frac(1, abs(S(I))) integral_(S(I) inter Omega) w^(-1/(p-1)) dif A))^(p-1) < infinity, $
上确界取遍所有 Carleson 方块；当 $p = 1$ 时，改要求受限极大算子 $M_Omega w$ 几乎处处被某个常数倍的 $w$ 控制。把 $I$ 限制为 $cal(D)(alpha)$ 中的方块，即得二进类 $B_(p, cal(D)(alpha), Omega)$。]

#theorem[极大算子刻画与 Bergman 投影的加权有界性][设 $1 < p$，$Omega subset bb(D)$ 可测，$w$ 可测且 $0 < integral_Omega w dif A < infinity$。则 $w in B_(p, cal(D)(alpha), Omega)$ 当且仅当二进受限极大算子 $M_(cal(D)(alpha), Omega)$ 在 $(Omega, w dif A)$ 上是弱型 $(p, p)$ 的；在整个圆盘上，这一条件又等价于 $L^p(w dif A)$ 上的强型有界性。又若 $w in B_2(bb(D))$，则解析 Bergman 投影与调和 Bergman 投影在 $L^2(bb(D), w dif A)$ 上有界。]

#proof[正向由方块上的测度比较与二进极大算子的弱型估计得到，反向由特征的定义直接读出；圆盘上的强型刻画使用两个加权二进极大算子的逐点控制。正 Bergman 核被三个平移网格 $alpha in {0, 1/3, 2/3}$ 上的 Carleson 平均算子之和控制，再作对偶即得投影的加权估计。]

常值权属于上述所有类；而临界径向权 $w(z) = 1 - norm(z)^2$ 不属于 $B_2(bb(D))$，此时解析 Bergman 投影在 $L^2(w dif A)$ 上无界。

最后考虑单位圆盘上的单叶函数。记 $cal(S)$ 为满足 $f(0) = 0$、$f'(0) = 1$ 的单叶全纯函数类，$Sigma$ 为其逆函数仍在 $bb(D)$ 上单叶的子类。对 $m >= 1$，$cal(A)^((m))$ 由 Taylor 系数仅在次数模 $m$ 余 1 处可能非零的规格化全纯函数组成，这等价于旋转等变性 $f(omega z) = omega f(z)$，其中 $omega = e^(2 pi i / m)$；令 $Sigma_m = cal(A)^((m)) inter Sigma$。

#proposition[m 重对称双单叶函数][设 $m >= 1$。若 $F in cal(S)$，则规格化的 $m$ 次根拉回 $h(z) = (F(z^m))^(1/m)$ 属于 $cal(A)^((m)) inter cal(S)$，且 $F in Sigma$ 当且仅当 $h in Sigma_m$；此时逆函数的系数满足 $b_(m+1) = -a_(m+1)$ 与 $b_(2m+1) = (m + 1) a_(m+1)^2 - a_(2m+1)$。对 $abs(c) <= 1$，$f_(m,c)(z) = z (1 - c z^m)^(-1/m)$ 与 $f_(m,-c)$ 互为双单叶逆对，故 $f_(m,c) in Sigma_m$；而 $m$ 重 Koebe 函数 $k_m(z) = z (1 - z^m)^(-2/m)$ 属于 $cal(A)^((m)) inter cal(S)$ 却不属于 $Sigma_m$。]

#proof[旋转等变性在根拉回下保持，而局部反演的旋转等变性给出逆函数仍具 $m$ 重对称性；系数关系由比较函数与其反演的幂级数得到；Koebe 函数的例外性由其显式表达式直接验证。]

$Sigma$ 中的典型例子有 $frac(z, 1 - c z)$（$abs(c) <= 1$）、$-log(1 - z)$ 与 $frac(1, 2) log frac(1 + z, 1 - z)$，它们的逆分别由 $frac(w, 1 + c w)$、$frac(e^w - 1, e^w)$ 与 $frac(e^(2w) - 1, e^(2w) + 1)$ 给出。对一般双单叶逆对有 $b_3 = 2 a_2^2 - a_3$，并且在 Koebe 圆盘 $abs(w) < 1/4$ 上恒有 $f(g(w)) = w$。

== 双调和代数、Bilharz 稳定性与 Bloch–Carleson 插值

Sobrero 的双调和代数是交换复二次代数
$ B = bb(C)[e_2]/(e_2^2 - 2 i e_2 - 1) $，
其基为 $e_1 = 1$ 与 $e_2$。赋以坐标的 $ell^2$ 范数后，$B$ 与 $bb(C)^2$ 等距同构；但乘法只满足 $norm(a b) <= 3 norm(a) norm(b)$，而 $norm(e_2^2) = sqrt(5) > 1$，故 $B$ 不是赋范环。元素 $rho = e_1^2 + e_2^2$ 满足 $rho^2 = 0$ 与 $e_2 rho = i rho$。把 $e_2$ 用 $e_1, rho$ 表出，得到 $B$ 与对偶数代数 $bb(C)[epsilon]/(epsilon^2)$ 的同构；记 $a$ 在此同构下的两个坐标为 $sigma(a)$ 与 $tau(a)$。于是 $a$ 可逆当且仅当 $sigma(a) != 0$，而非零元 $a$ 是零因子当且仅当 $sigma(a) = 0$，即 $a in bb(C) rho without {0}$。

记 $iota : bb(C) -> B$ 为等距嵌入，它把 $x + i y$ 送到 $x e_1 + y e_2$，其像称为双调和平面。

#definition[单演函数][函数 $Phi : B -> B$ 在 $zeta$ 处有双调和导数 $Phi'$，如果差商 $(Phi(zeta + iota(w)) - Phi(zeta)) iota(w)^(-1)$ 当 $w -> 0$ 时趋于 $Phi'$。在集合上处处有双调和导数的函数称为该集合上的单演函数。]

设 $D subset bb(C)$ 为开集。$iota(D)$ 上的函数 $Phi$ 单演，当且仅当它的标量坐标 $phi_1(z) = sigma(Phi(iota(z)))$ 与修正的幂零坐标 $phi_2(z)$ 都是 $D$ 上的全纯函数；把差商按 $e_1, rho$ 展开即可看出，此时双调和导数由 $phi_1'$ 与 $phi_2'$ 显式给出。单演函数满足双调和的 Cauchy–Riemann 方程 $partial_y (Phi compose iota) = partial_x (Phi compose iota) e_2$，其导数仍单演，并且在连通开集上导数恒为零的单演函数必为常数。Cauchy 核 $zeta |-> (iota(w) - zeta)^(-1)$ 在 $iota(w)$ 之外单演，由此得到 Cauchy 型积分的单演性、单演原函数的存在性与 Cauchy 积分定理。记 $Delta$ 为平面 Laplace 算子。

#theorem[Sobrero 表示定理][设 $D$ 是开圆盘或单位圆盘的双全纯像，$u : D -> bb(R)$ 四阶连续可微且 $Delta^2 u = 0$。则存在 $iota(D)$ 上的单演函数 $Phi$，使 $u$ 是 $Phi compose iota$ 的任一预先指定的实分量；等价地，
$ u(z) = op("Re")(overline(z) g_1(z) + g_2(z)) $，
其中 $g_1, g_2$ 在 $D$ 上全纯。]

#proof[由 $Delta (Phi compose iota) = Phi'' rho$ 得 $Delta^2 (Phi compose iota) = 0$。反向先在 $D$ 上解出全纯对 $(g_1, g_2)$，再由单演函数的刻画拼出 $Phi$。]

复多项式 $p$ 称为左半平面稳定的，如果它非零且所有根满足 $op("Re") z < 0$；类似地，$f$ 称为单位圆盘稳定的，如果所有根满足 $norm(z) < 1$。若 $f(w) = sum_(k=0)^n a_k w^k$，令
$ T_n f (w) = sum_(k=0)^n a_k (w + 1)^k (w - 1)^(n - k) $。
则 $f$ 单位圆盘稳定当且仅当 $f(1) != 0$ 且 $T_n f$ 左半平面稳定。把 $(-i)^n p(i omega)$ 拆成实部与虚部，得到实多项式 $B, C$，使 $p(i omega) = i^n (B(omega) - i C(omega))$。由次数为 $n$ 的 $B$ 与次数不超过 $n-1$ 的 $C$ 的系数排出 $2n times 2n$ 矩阵：偶数行依次填入 $B$ 的系数，奇数行填入 $C$ 的系数；记其 $2k$ 阶顺序主子式为 $Delta_k$。

#theorem[Bilharz–Hurwitz 判据][设 $p$ 为 $n$ 次复多项式，首项系数为正实数。则 $p$ 左半平面稳定当且仅当 $Delta_k > 0$ 对 $1 <= k <= n$ 成立。结合上述 Cayley 变换，这给出单位圆盘稳定的行列式判据。]

证明的思路是：由虚轴上的恒等式，稳定性等价于 $B$ 关于 $C$ 的 Cauchy 指数等于 $n$；欧几里得约化把 $Delta_m (B, C)$ 写成 $b_n c_(n-1)$ 与低一阶的 $Delta_(m-1) (C, R)$ 之积，其中 $R$ 是 $B$ 除以 $C$ 的余式，逐步约化即把主子式的正性等同于 Cauchy 指数条件。

设 $bb(D)$ 为开单位圆盘，$rho(w, z) = abs((w - z)/(1 - overline(z) w))$ 为伪双曲距离。序列 $(z_n) subset bb(D)$ 称为 Carleson 序列，如果存在 $M$ 使对每个 $w in bb(D)$ 有 $sum_n (1 - rho(w, z_n)^2) <= M$。以 $mu = sum_n (1 - norm(z_n)^2) delta_(z_n)$ 记其加权计数测度，则这一条件等价于每个 Carleson 方块 $Q$ 满足 $mu(Q) <= C abs(Q)$，并推出 Poisson 积分的定量 $L^2$ 迹嵌入。序列称为弱分离的，如果 $inf_(m != n) rho(z_m, z_n) > 0$；称为一致 Blaschke 分离的，如果存在 $delta > 0$ 使 $product_(k != n) rho(z_k, z_n) >= delta$ 对所有 $n$ 成立。

#theorem[Carleson 插值定理][序列 $(z_n)$ 是 $H^infinity$ 插值序列，即每个有界序列都能被 $bb(D)$ 上的有界全纯函数在 $(z_n)$ 上插值，当且仅当它一致 Blaschke 分离，当且仅当它弱分离且为 Carleson 序列。]

#proof[必要性由限制算子与开映射定理给出；充分性由 Jones 的显式指数阻尼公式构造插值函数；弱分离与 Carleson 条件合成一致分离，则依赖 Carleson 方块的定量估计。]

若 $(1 - norm(z_(k+1)))/(1 - norm(z_k)) <= c < 1$，则 $(z_n)$ 一致分离；对严格递增的径向序列，反之亦然。调和径向序列 $r_k = 1 - 1/(k + 2)$ 不弱分离，说明这一条件不可减弱。一致分离性对单射重排、取子列、余有限尾、添入新点以及取幂都封闭。与之平行，加权取值算子把 $H^2(bb(D))$ 映入 $ell^2$ 并满射，当且仅当序列一致 Blaschke 分离，此时归一化 Szegő 核构成 Riesz 序列；对角算子轨道的框架刻画亦由同一判据给出。最后，Bloch 空间在半圆盘自同构下保半范数，并满足双曲 Lipschitz 估计 $norm(b(z) - b(w)) <= rho_"hyp"(z, w) norm(b)_"B"$；二进随机游走在 $1/2$ 处有任意大的跳跃，而 Kahane 的四进鞅相邻增量一致有界且具有有限的停止时增长，其二进 Herglotz 逼近的取值与导数在紧集上一致衰减。

== 圆盘上的边界极限、边界 Schwarz 不等式与解析函数空间

记 $bb(D)$ 为开单位圆盘，$partial bb(D)$ 为单位圆周，$hat(bb(C))$ 为扩充复平面。对曲线 $gamma : [0,1) -> hat(bb(C))$，$t -> 1^(-)$ 时 $gamma(t)$ 的聚点集称为它的着陆集。

#definition[着陆集与可达边界点][曲线 $gamma$ 的着陆集为 $L(gamma) = lr(\{ v in hat(bb(C)) | exists t_n arrow.r 1^(-), gamma(t_n) -> v \})$；若 $L(gamma) = lr(\{v\})$，则称 $gamma$ 着陆于 $v$。集合 $U$ 的边界点 $v$ 称为可达的，若存在连续曲线 $gamma : [0,1) -> U$ 着陆于 $v$。]

着陆集总是闭且非空；当 $gamma$ 在 $[0,1)$ 上连续时它还连通。对 $xi in partial bb(D)$、$0 < alpha < pi/2$、$rho > 0$，Stolz 角是 $S(alpha,rho,xi) = lr(\{ z in bb(D) | abs(op("arg")(1 - z/xi)) < alpha and 1 - rho < norm(z) \})$，与内切圆盘相交不改变它所确定的趋近滤子；上半平面的对应物由条件 $0 < op("Im") w < rho$ 与 $abs(op("Re") w - x) < tan(alpha) op("Im") w$ 给出。以闭圆盘中的点 $p$ 为基点，用 Möbius 对合 $phi_p (z) = (p - z)/(1 - bar(p) z)$（当 $norm(p) < 1$）或把 $p$ 送到无穷远的 Cayley 变换（当 $norm(p) = 1$）取原像，即得广义径向线段与广义 Stolz 角。它们是道路连通的，并且有相交引理：存在 $xi_0$ 的边界邻域，使其中每个边界点 $xi != p$ 的广义径向线段都与 $xi_0$ 处的广义 Stolz 角相交。

设 $h : bb(D) -> hat(bb(C))$。若 $r -> 1^(-)$ 时 $h(r xi) -> v$，称 $h$ 在 $xi$ 有径向极限 $v$；若 $h$ 沿任一 Stolz 角趋于 $v$，称 $h$ 在 $xi$ 有角极限 $v$。角极限蕴含径向极限，且以任意基点定义的广义 Stolz 角给出同一个概念；极限函数与极限存在点集都是 Borel 可测的。

#theorem[Lindelöf 边界定理][设 $f$ 在 $bb(D)$ 上全纯且有界，$gamma : [0,1) -> bb(D)$ 为连续曲线并着陆于 $xi in partial bb(D)$。若 $f$ 沿 $gamma$ 收敛于 $v$，则 $f$ 在 $xi$ 有角极限 $v$，特别地有径向极限 $v$。]

#proof[相交引理把曲线的末端段与 $xi$ 处的径向线段同时置于一个广义 Stolz 角内，再由有界全纯函数的增长控制推出沿该角的收敛。]

设 $f$ 为 $bb(D)$ 的全纯自映射且 $f(0) = 0$。经典 Schwarz 引理给出 $norm(f'(0)) <= 1$，等号当且仅当 $f$ 是旋转 $z arrow.r.bar e^{i alpha} z$。若 $g$ 把 $bb(D)$ 全纯地映入闭圆盘，则 $norm(g(z)) <= (norm(z) + norm(g(0)))/(1 + norm(g(0)) norm(z))$，并有相应的下界；对保持原点的 $f$，Osserman 的锐化形式为 $norm(f(z)) <= norm(z) (norm(z) + norm(f'(0)))/(1 + norm(f'(0)) norm(z))$。线性分式自映射 $G_a (z) = (z + a)/(1 + a z)$ 把同心圆盘 $B(0,r)$ 映成圆心为 $a(1 - r^2)/(1 - a^2 r^2)$、半径为 $r(1 - a^2)/(1 - a^2 r^2)$ 的 Apollonius 圆盘。

#theorem[Osserman 边界 Schwarz 引理][设 $f$ 为保持原点的全纯自映射，$b in partial bb(D)$，$norm(f(b)) = 1$，且 $f$ 在 $b$ 处沿圆盘有复导数。则 $norm(f'(b)) >= 2/(1 + norm(f'(0)))$；若 $f$ 不是旋转，则 $norm(f'(b)) > 1$，而 $norm(f'(b)) = 1$ 当且仅当 $f$ 是旋转。]

#proof[对差商 $f(z)/z$ 在 $b$ 处应用 Schwarz–Pick 型估计，并结合角导数的实性恒等式 $b h'(b)/h(b) = norm(h'(b))$。]

不等式是锐的：极值映射 $f_a (z) = z (z + a)/(1 + a z)$ 在正实轴上取等，指定边界点与目标点的变体亦然。若 $f$ 的 Taylor 系数 $a_0, dots, a_(k-1)$ 全为零，则 $f(z) = z^k g_k (z)$，$norm(a_k) <= 1$，且 $norm(a_k) = 1$ 当且仅当 $f(z) = e^{i alpha} z^k$，否则 $norm(f(z)) < norm(z)^k$；锐化的内部不等式为 $norm(f(z)) <= norm(z)^k (norm(z) + norm(a_k))/(1 + norm(a_k) norm(z))$，边界点处有相应的高阶锐化下界，等号 $norm(f'(b)) = k$ 只在单项式情形出现；特别地 $f'(0) = 0$ 时 $norm(f'(b)) >= 2$。

若全纯自映射 $f$ 连续延拓到半角为 $alpha$ 的圆弧 $A_alpha$，并把它映入半角为 $beta$ 的圆弧 $A_beta$，其中 $0 < alpha, beta < pi$，则 $norm(f'(1)) <= tan(alpha/2)/tan(beta/2)$；恒等映射在 $alpha = beta$ 时取等。若保持原点的 $f$ 在 $1$ 处的角导数为 $c$ 且 $f(1) = 1$，则 $norm(f'(0) - c^(-1)) <= 1 - norm(c)^(-1)$，极值族 $g_a (z) = z (1 - bar(a))/(1 - a) (z - a)/(1 - bar(a) z)$ 取等。Mercer 的二阶估计为 $norm(f''(0)/2) <= 1 - norm(f'(0))^2$，Dubinin–Mercer 的二阶边界不等式则用原点处的导数给出边界导数的下界。

设 $S subset bb(C)$。系数取自 $S$、常数项非零的幂级数在 $bb(D)$ 内的零点集记作 $Sigma_S$，常数项为 $1$ 时记作 $Sigma_S^1$，只取有限多项式时记作 $Sigma_S^(op("fin"))$。当 $S$ 有界时，这类级数在 $bb(D)$ 内绝对收敛并定义全纯函数，且若 $norm(p_j) <= M$、$norm(z) <= R < 1$，则余项的模不超过 $M R^(n+1)/(1 - R)$。零点集 $Sigma_S$ 在非零数乘下不变；若 $-S = S$ 则它关于取负不变，若 $S$ 中元素全为实数则它关于共轭不变。当 $S$ 紧且不含 $0$ 时，$Sigma_S$ 与每个闭子圆盘的交是紧集；对有限字母表，Hurwitz 定理给出 $Sigma_S = bb(D) inter op("cl")(Sigma_S^(op("fin")))$。

#theorem[Bousch 外环定理][对每个满足 $1/sqrt(2) <= norm(z) < 1$ 的 $z$，存在系数取自 $lr(\{-1, 0, 1\})$、常数项为 $1$ 的幂级数，它在 $z$ 处收敛并取零值。]

设 $S$ 有限且 $1 in S$。在顶点集 $S$ 上定义 Nakajima 图：相异的两点 $a, b$ 相邻，当且仅当对所有 $s in S$ 有 $(a - b) s in Delta S$。沿图中的边可构造逐块递归的系数序列，使两个幂级数之差分解出公因子；结合前缀柱集上的单色性原理，得到下面的判别。

#theorem[Nakajima 连通性判别][若 $S$ 有限、$1 in S$ 且 Nakajima 图连通，则 $Sigma_S^1$ 局部连通；若此外 $Sigma_S^1$ 含有某个外环 $lr(\{ z | L < norm(z) < 1 \})$，则 $Sigma_S^1$ 连通。]

#proof[由 Hurwitz 定理，多项式零点可逼近幂级数零点；沿图的边作系数替换可在保持零点的前提下把一个前缀柱集变到相邻柱集，于是既开又闭的集合只能是空集或整个柱集。]

设 $mu$ 为 $bb(R)$ 上的有限 Borel 测度，$mu_n = integral_(t in [0,1)) t^n dif mu(t)$。矩序列非负、递减且不超过 $mu([0,1))$；对 Lebesgue 测度有 $mu_n = 1/(n+1)$。

#proposition[广义 Cesàro 型算子的展开][对有限测度 $mu$ 与全纯函数 $f(z) = sum_(k >= 0) a_k z^k$，算子 $(C_mu f)(z) = integral_(t in [0,1)) f(t z)/(1 - t z) dif mu(t)$ 在 $bb(D)$ 上全纯且线性，并满足 $(C_mu f)(z) = sum_(n >= 0) mu_n (sum_(k=0)^n a_k) z^n$。]

#proof[在积分号下求导，或把被积函数展开为几何级数后逐项积分。]

最后，设 $X$ 是由 $bb(D)$ 上全纯函数组成的复 Banach 空间，且逐点求值 $f arrow.r.bar f(z)$ 连续；Bloch、Dirichlet、加权 Bergman 与解析 Besov 空间都是这样的圆盘解析 Banach 空间。若 $Z$ 为复 Banach 空间，$L : Z -> X$ 为线性映射，其图在逐点收敛意义下闭，则 $L$ 自动连续；两个这样的空间若包含同一批函数，则拓扑同构。有界族在紧子集上一致有界，有界序列可抽取局部一致收敛的子列。由此得到紧性判别：若 $T : Y -> X$ 为有界线性算子，把范数有界且逐点收敛于零的序列映为范数零列，则 $T$ 是紧算子；局部一致收敛的版本亦然。
#context metadata(counter(page).get().first()) <pages>
