#import "/paper/lib/preamble.typ": *
#let unit-label = "动力系统"
#set document(title: "动力系统（1/2）——Dynamical Systems", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[动力系统（1/2）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Dynamical Systems]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 1359 个模块的内容，分为 81 节，涵盖 Symbolic Dynamics、Ergodic、Flow、Hamiltonian、Nilfactor Gowers、复数、Topological、Iterated Function System、圆、Homogeneous Teichmuller Rigidity、Interval Map、Linear Dynamics、Fixed Points、非自治二分性、Teichmuller、Interval，等 73 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Symbolic Dynamics 185 个模块；Ergodic 109 个模块；Flow 86 个模块；Hamiltonian 52 个模块；Nilfactor Gowers 51 个模块；复数 50 个模块；Topological 47 个模块；Iterated Function System 43 个模块；圆 42 个模块；Homogeneous Teichmuller Rigidity 36 个模块；Interval Map 35 个模块；Linear Dynamics 33 个模块；Fixed Points 28 个模块；非自治二分性 27 个模块；Teichmuller 27 个模块；Interval 21 个模块。]
#pagebreak()
== 平均性、Banach 密度与平均拓扑维数

#definition[Følner 不变性与 Banach 密度][
设 $G$ 为离散群，$Y$ 为带 $G$ 作用的集合。有限集 $S subset.eq G$ 称为 $(F, epsilon)$-不变，若 $S != emptyset$，且当有限集 $F subset.eq G$ 非空时
$ abs(inter.big_(g in F) g dot S) > (1 - epsilon) abs(S). $
对非空有限集 $F subset.eq G$ 与 $y in Y$，令轨道密度为
$ d_F(A,y) = frac(abs(\{g in F | g dot y in A\}), abs(F)). $
相应地，$A subset.eq Y$ 的上、下 Banach 密度为
$ beta^+(A) = op("sup")_F op("inf")_(y in Y) d_F(A,y), quad beta^-(A) = op("inf")_F op("sup")_(y in Y) d_F(A,y). $
有限非空集 $Phi_n subset.eq G$ 构成 Følner 序列，若对每个 $g in G$，对称差 $(g Phi_n) without Phi_n union Phi_n without (g Phi_n)$ 的基数与 $abs(Phi_n)$ 之比趋于 $0$；沿该序列取相应上密度。
]

#theorem[可平均性、稳定性与 Bohr 差集][
离散群 $G$ 可平均当且仅当对每个有限 $F subset.eq G$ 与 $epsilon>0$，存在 $(F,epsilon)$-不变的有限集。Kerr–Szabó 稳定性断言，小比例子集仍保持这种不变性；大基数强制则表明，扩大测试集后不变集可以任意大。对可数离散可平均群，所有 Følner 序列的序列上密度上确界等于 $beta^+$，并在每个子集上由某条 Følner 序列达到。对可数阿贝尔群，若 $A$ 有正上密度，Bogoliuboff–Følner 差集定理给出 $0$ 的 Bohr 邻域 $B$ 与零上密度集 $Z$，使 $B without Z subset.eq (A-A)$；因此 $(A-A)-(A-A)$ 是 $0$ 的 Bohr 邻域。分片 Bohr 集必为分片 syndetic 集，故有正上密度；偶数集是分片 Bohr 集，而 $lr(\{0\})$ 不是。
]

#theorem[变分描述、紧性间隙与 Ornstein–Weiss 覆盖][
设紧可度量空间 $X$ 上有可数离散群 $G$ 的连续作用。对闭集 $A subset.eq X$，$beta^+(A)$ 等于所有 $G$-不变 Borel 概率测度 $mu$ 的 $mu(A)$ 之上确界，并在某个测度处达到；对开集 $U$，$beta^-(U)$ 等于相应下确界，也达到。若闭集 $A$ 与开集 $B$ 满足对每个不变概率测度都有 $mu(A)<mu(B)$，则 Kerr 紧性间隙引理给出正间隙与统一的 Følner 轨道计数估计。可测情形中，本质自由的保概率作用容许任意小余测度的 Ornstein–Weiss 可测 Følner 城堡覆盖，因而具有 $(c,epsilon)$-性质。
]

#definition[平均拓扑维数与 Gromov 宽度维数][
有限开覆盖 $cal(U)$ 的交叠阶为
$ op("ord")(cal(U)) = op("sup")_(x in X) abs(\{U in cal(U) | x in U\}), $
其覆盖维数是所有细分开覆盖的阶之下确界。对有限集 $S subset.eq G$，群连接由
$ cal(U)_S = lr(\{ inter.big_(g in S) g^(-1) U_g | U_g in cal(U) \}). $
平均拓扑维数 $op("mdim")(G arrow.r X)$ 是使充分 Følner 窗口上 $op("ord")$ 与覆盖维数增长率可任意小的最小非负数，无界时取 $infinity$。等价地，Gromov 宽度维数 $op("widim")_epsilon(X,rho)$ 是紧可度量目标空间覆盖维数的最小值，使得存在连续映射且每条纤维的 $rho$-直径小于 $epsilon$；它关于 $epsilon$ 单调，满足
$ op("sup")_(epsilon>0) op("widim")_epsilon(X,rho) = op("dim")(X), $
并随 $epsilon -> 0^+$ 收敛到覆盖维数。以动力度量取 Fekete 极限所得度量平均维数与 $op("mdim")$ 一致。
]

#theorem[满移位与 Sturmian 子移位的平均维数][
群连接的覆盖维数在紧 Hausdorff 空间上满足次可加性。结合立方覆盖阶下界与 Brouwer 不动点定理，可得 $[0,1]^M$ 的覆盖维数至多 $M$。由此，对具有计数测度 Følner 集的无限可数可平均群 $G$，
$ op("mdim")(G arrow.r ([0,1]^d)^G) = d, quad op("mdim")(G arrow.r ([0,1]^bb(N))^G) = infinity. $
对路径连通紧可度量字母表 $K$，二侧满移位 $(K^bb(Z), sigma)$ 具有完全正平均维数与完全无限拓扑熵，且这些性质传给所有非平凡紧可度量因子。另一方面，Beatty–Sturmian 支撑构造在 $([0,1]^d)^bb(Z)$ 中给出闭移位不变子移位，使每个 $rho in [0,d]$ 恰为某个子移位的平均维数。
]

#proposition[Laurent 多项式的 Mahler 测度][
令 $R_d = bb(Z)[u_1, u_1^(-1), dots, u_d, u_d^(-1)]$。它是整环、Noether 环与唯一分解环，其单位恰为带符号单项式。对 $c in (bb(C)^times)^d$ 取值，并令
$ M(f) = op("exp")( integral_([0,1]^d) op("log") abs(f(e^(2 pi i theta))) dif theta ), quad M(0)=0. $
对每个非零 $f in R_d$，被积函数可积，且
$ 1 <= M(f) <= sum_m abs(f_m). $
因此 $abs(op("log") M(f)) = op("log") M(f)$。
]

== 吸引子与 Takens 型重构的泛型理论

#definition[非自治过程与拉回吸引子][
设 $S subset.eq X$。映射 $phi(t,t_0,x)$ 若满足 $phi(t_0,t_0,x)=x$、$phi(t_2,t_0,x)=phi(t_2,t_1,phi(t_1,t_0,x))$（$t_0<=t_1<=t_2$），把 $S$ 映入自身且关于初值连续，则称为 $S$ 上的非自治过程。一族集合 $A(t) subset.eq S$ 称为过程不变的，若 $phi(t,t_0)(A(t_0))=A(t)$（$t_0<=t$）；称为拉回吸引的，若有界集 $B subset.eq S$ 的像在 $t_0 -> -infinity$ 时对充分大的 $t$ 一致进入 $A(t)$ 的任意邻域。非空紧致、过程不变且拉回吸引的族称为拉回吸引子。集合 $K subset.eq S$ 一致吸收有界集，若存在统一的延迟，使 $S$ 中每个有界集在此延迟之后进入 $K$。满足 $xi(t)=phi(t,t_0,xi(t_0))$ 的轨道称为整个解。
]

#theorem[拉回吸引子的存在性][
若 $K subset.eq S$ 非空紧致、正不变且在 $S$ 上一致吸收有界集，则
$ A(t) = inter.big_(s <= t) phi(t,s)(K) $
非空紧致、过程不变，并且是拉回吸引子。若 $phi$ 在 $K$ 上指数收缩，即存在 $C,alpha>0$ 使任意 $x,y in K$ 满足
$ op("dist")(phi(t,t_0,x),phi(t,t_0,y))^2 <= C e^(-alpha(t-t_0)) op("dist")(x,y)^2, $
则每个 $A(t)$ 为单点，并给出唯一的整个解；一致严格收缩情形也有相同结论及定量估计。
]

例如，$phi(t,t_0,x)=e^(-(t-t_0))(x-2-sin t_0)+2+sin t$ 在 $[0,infinity)$ 上以 $t |-> \{2+sin t\}$ 为拉回吸引子；恒等过程则表明没有收缩时光滑吸引子的纤维未必是单点。

#definition[离散度量吸引子][
设 $f:X -> X$，$A subset.eq X$。若存在 $x in A$，使 $\{f^n(x) | n in bb(N)\}$ 的闭包包含 $A$，则称 $A$ 具有稠密前向轨道。设 $D subset.eq X$，若 $A subset.eq D$ 紧致、$f(A)=A$ 且具有稠密前向轨道，并存在 $r>0$，使 $D$ 中每个落入 $A$ 的 $r$-厚化的点 $x$ 都满足 $f^n(x)$ 到 $A$ 的距离趋于 $0$，则称 $A$ 为 $f$ 在 $D$ 上的定义域限制离散度量吸引子；$D=X$ 时即普通离散度量吸引子。
]

有限的定义域限制吸引子必为一条周期轨道；若其吸引域在 $D$ 中稠密，则吸引子唯一。下面考虑参数连续性。对逐点连续的参数族 $f_mu$ 及连续的非空紧致捕获区域族 $N(mu)$，每个固定迭代步的像 $f_mu^n(N(mu))$ 连续。反链的非空紧集序列按 Hausdorff 度量收敛到其交；若这些像一致收敛到某个 $A(mu)$，则 $A(mu)$ 连续。特别地，在完备度量参数空间上，定义域限制吸引子族
$ A(mu) = inter.big_n f_mu^n(N(mu)) $
的连续点构成稠密剩余集。

对 logistic 族 $L_r(x)=r x(1-x)$，落在 $[0,1]$ 中的吸引子给出更具体的图景：每个 $r in [0,3]$ 都有一个由不动点构成的定义域限制吸引子，双曲参数在 $[0,3]$ 中稠密；在 $(3,1+sqrt(6))$ 上存在双曲的二周期吸引子。双曲参数均属于周期参数集，其连通分支即倍周期级联，且不同分支互不相交。作为尖锐性的对照，任意斜率参数 $s>1$ 的分段线性帐篷族都不存在有限的定义域限制吸引子。

#definition[微分与延迟重构映射][
设 $X$ 为光滑向量场，$h$ 为光滑标量观测。令 $L_X^0h=h$，$L_X^(k+1)h=L_X(L_X^k h)$。微分重构映射定义为
$ Phi_(X,h,m)(x)=lr((L_X^k h(x))_(k=0)^(m-1)) in bb(R)^m. $
沿 $X$ 的完备流，有 $dif/(dif s) L_X^k h=L_X^(k+1)h$，故其坐标正是流观测的时间导数。对光滑自微分同胚 $phi$，离散延迟重构映射定义为
$ Psi_(phi,h,m)(x)=lr((h(phi^k(x)))_(k=0)^(m-1)) in bb(R)^m. $
两者都是光滑映射。
]

在弱 Whitney $C^infinity$ 拓扑下，这两类重构映射关于参数联合连续，因而其光滑嵌入参数集合是开集。非退化平衡点集合是开集，具有循环线性化的向量场稠密；周期不超过给定界的非退化且循环微分同胚也构成开稠密集。结合相应的观测密度结论，得到 Takens 型嵌入定理：在紧致无边 $d$ 维光滑流形上，对一般位置的向量场与观测，微分重构嵌入 $bb(R)^(2d+1)$；对一般位置的微分同胚与观测，离散延迟重构同样嵌入 $bb(R)^(2d+1)$。零维时这些嵌入条件对为开稠密集；而圆周到一维欧氏空间不存在单射连续映射，但三维延迟重构有显式嵌入。非平凡偶对称或常值观测会使任意维数的重构失去单射性，说明泛型条件与维数界均具有尖锐性。

== 平均追踪、平面台球与 Hamilton–Jacobi 理论

设 $(X,d)$ 为紧度量空间，$T:X->X$ 连续。对 $A subset bb(N)$，其上渐近密度为 $overline(d)(A)=limsup_(n->infinity) (abs(A inter lr(\{0, dots, n-1\}))) / n$；对序列 $x,y$，Besicovitch 伪度量为 $rho_B(x,y)=limsup_(n->infinity) n^(-1) sum_(j<n) d(x_j,y_j)$。若存在 $N$ 使得任意长度 $n>=N$ 的窗口平均一步误差小于 $delta$，则称该序列为 $delta$-平均伪轨道。平均追踪要求每条这样的伪轨道都可由一条轨道以任意小的 Cesàro 平均误差追踪；渐近平均追踪把固定 $delta$ 改为渐近平均误差趋于零，同时要求追踪误差的 Cesàro 平均趋于零。几乎指定性质由次线性错误数函数和足够长区块的连接条件刻画。每个 $delta$-伪轨道都是阈值 $N=1$ 的平均伪轨道；分段 Cesàro 逼近引理表明，在紧度量空间上渐近平均伪轨道可按越来越长的区块拼接，并由真轨道分段追踪。

#theorem[连接距离][
对 $T$-不变概率测度 $mu,nu$，令 $overline(rho)_T(mu,nu)$ 为所有连接 $rho$ 的期望距离 $integral d(z_1,z_2) dif rho$ 的下确界。在紧度量空间且 $T$ 连续时，该下确界在连接集合的极点处达到；若 $mu,nu$ 遍历，则极点连接关于乘积映射遍历。$overline(rho)_T$ 分离不变概率测度，在不变测度上满足三角不等式，并使遍历测度封闭。若 $x,y$ 分别为 $mu,nu$ 的生成点，则 $overline(rho)_T(mu,nu)<=rho_B((T^[j]x)_j,(T^[j]y)_j)$；对沿序列的拟生成点和子列上密度，相应不等式及实现定理仍成立。
]

平面 Birkhoff 台球以有向直线坐标 $(alpha,p)$ 描述。设凸曲线的支撑函数为 $h$，取 $psi=(phi+phi')/2$、$delta=(phi'-phi)/2$。

#definition[Birkhoff 台球生成函数][
定义生成函数 $S(phi,phi')=2h(psi) sin delta$。其相空间为 $lr(\{(p,phi) | -h(phi+pi)<p<h(phi)\})$，角坐标条带为 $0<delta<pi$。第一个偏导为 $partial_phi S=-p$，混合偏导为 $S_(12)=frac(1,2)(h+h'') sin delta$，故当 $h+h''>0$ 且 $0<delta<pi$ 时产生正扭性，从而给出有向直线坐标下的台球扭转映射。
]

对椭圆 $(x/a)^2+(y/b)^2=1$，置 $lambda_(a,b)(alpha,p)=a^2 sin^2 alpha+b^2 cos^2 alpha-p^2$，相空间为 $cal(L)_(a,b)=lr(\{lambda_(a,b)>0\})$。

#theorem[椭圆台球映射][
由前向撞击点和镜面反射定义的映射 $T_(a,b)$ 保持 $cal(L)_(a,b)$ 与 $lambda_(a,b)$，是全局实解析、双射的辛映射，且其导数行列式为 $1$。当 $a=b$ 时 $T_(a,a)(alpha,p)=(alpha+2 op("arccos")(p/a),p)$；当 $0<b<=a$ 时，过焦点的射线反射后过另一焦点。该映射与轴交换、中心对称及关于坐标轴的反射相容，并满足时间反演关系。
]

共焦二次曲线族的铅笔矩阵经对角化给出两个特征值，用以区分椭圆与双曲焦散。有向直线曲线 $(alpha(s),p(s))$ 的拐点由 $W=p'' alpha'-p' alpha''+p(alpha')^3$ 刻画；平面曲线在一点为普通仿射尖点可由 $Gamma'=0$ 且 $det(Gamma'',Gamma''') != 0$ 等条件判定。多边形台球的展开曲面是 $P times R\/tilde$，其边反射群有限时称为有理；锐角三角形的垂足三角形满足等角反射律，构成周期 $3$ 的 Fagnano 轨道。

在有限维实内积空间 $E$ 上，$C^2$ 函数称为局部一致凸，若其 Hessian 在每个球上一致正定；称为超线性，若对每个 $M$ 存在 $R$ 使 $norm(p)>=R$ 时 $f(p)>=M norm(p)$。

#definition[Fenchel 共轭与参数拉格朗日量][
对 $f:E->bb(R)$，其 Fenchel 共轭为 $f^*(v)=sup_(p in E)(lr(chevron.l p,v chevron.r)-f(p))$。对 Hamilton 量 $H:E times E->bb(R)$，定义参数拉格朗日量 $L(x,v)=sup_(p in E)(lr(chevron.l p,v chevron.r)-H(x,p))$，并以方程 $v=nabla_p H(x,p)$ 的唯一解定义 Legendre 动量 $p=P(x,v)$。
]

#theorem[Legendre–Fenchel 对偶][
若 $f$ 为 $C^2$、局部一致凸且超线性，则 $nabla f$ 为微分同胚，$f^*$ 也为 $C^2$、局部一致凸且超线性，$nabla f^*=(nabla f)^(-1)$ 且 $f^(**)=f$。Young–Fenchel 不等式 $lr(chevron.l p,v chevron.r)<=f(p)+f^*(v)$ 取等当且仅当 $v=nabla f(p)$。对参数 $H$，若每个纤维 $p -> H(x,p)$ 满足上述条件，则 Legendre 动量 $C^1$，$L$ 为 $C^2$，并满足包络公式 $dif L= -partial_x H(x,P) dif x+lr(chevron.l P,dif v chevron.r)$；将动量平移 $P_0$ 会使 $L$ 减去 $lr(chevron.l P_0,v chevron.r)$。
]

#proof[局部一致凸性给出 Hessian 可逆与 $nabla f$ 的单射性，超线性给出满射性；反函数定理给出 $f^*$ 的正则性和导数公式，再次微分即得局部一致凸性。参数情形逐纤维应用即可，临界点处的导数给出包络公式。]

折扣 Crandall–Lions 粘性方程 $delta u+H(x,nabla u)=f$ 的周期子解一致 Lipschitz；比较原理给出周期折扣粘性解的唯一性，令 $delta -> 0$ 可得周期粘性胞元 $H(x,nabla u)=c$。台球方面，沿轨道令 $b_n=S_(12)(z_n)$、$a_n=S_(22)(z_(n-1))+S_(11)(z_n)$，得到离散 Jacobi 方程。正 Jacobi 场由离散 Picone 恒等式推出所有非零有限段变分的二阶变分严格负；局部极大轨道由二阶变分判据刻画，而 Hopf 斜率满足 Riccati 方程，并在连通无共轭点集合上给出局部极大性的判定。

== 遍历平均、中心分解与元胞自动机

设 $(Omega, cal(F), mu)$ 为有限测度空间，$T$ 为保测自映射，$V$ 为实 Banach 空间。对 $f in L^1(mu; V)$，置
$ "S"_n^T f(x) = sum_(k=0)^(n-1) f(T^k(x)), quad "A"_n^T f(x) = frac(1, n) "S"_n^T f(x). $
若 $phi.alt$ 为联合可测的保测半流，则相应连续时间轨道积分与平均为
$ "I"_T^(phi.alt) f(x) = integral_0^T f(phi.alt_t(x)) dif t, quad "A"_T^(phi.alt) f(x) = frac(1, T) "I"_T^(phi.alt) f(x). $
记 $cal(I)_T$ 为 $T$ 不变集合所成的 $sigma$-代数，$cal(I)_(phi.alt) = inter.big_(t >= 0) cal(I)_(phi.alt_t)$；若其中每个集合的测度为 $0$ 或满测度，则称 $T$ 或 $phi.alt$ 遍历。

#definition[伯克霍夫水平集与不规则集][设 $T:X -> X$，$phi:X -> E$ 取值于拓扑实模。对 $alpha in E$，置
$ L_T(phi, alpha) = lr(\{ x in X | lim_(n -> infinity) "A"_n^T phi(x) = alpha \}), quad "Ir"_T(phi) = X without union.big_(alpha in E) L_T(phi, alpha). $
对观测族取各水平集之交，得到同时水平集。于是所有水平集与不规则集构成相空间的分割。]

在 Hausdorff 模中不同层的水平集互不相交，且沿半共轭取原像；它们在有界上边缘、平移及非零伸缩下按相应规律变化。周期点属于由周期平均决定的水平集；不规则集与周期点不交，包含满足两子列平均趋于不同极限的点，并对半共轭和有界上边缘稳定。

#theorem[Bochner–Birkhoff 遍历定理][设 $T$ 保测，$f in L^1(mu; V)$。则 $"A"_n^T f$ 几乎处处并向 $L^1$ 收敛到条件期望 $bb(E)(f | cal(I)_T)$；若 $T$ 遍历，极限为 $integral_Omega f dif mu$。对联合可测保测半流 $phi.alt$，$"A"_T^(phi.alt) f$ 有相同结论，且对几乎每个 $x$，$t |-> f(phi.alt_t(x))$ 局部可积；对每个 $T >= 0$，$x |-> "I"_T^(phi.alt) f(x)$ 属于 $L^1$。]

#proof[关键想法是用范数控制把向量值平均归约到标量极大函数：$norm("S"_n^T f(x)) <= "S"_n^T norm(f)(x)$，再由弱 $(1,1)$ 界与稠密性得到几乎处处收敛，保测算子的压缩性给出 $L^1$ 及 $L^p$ 收敛。连续时间情形先按单位块离散化，分数余项由局部可积性和 Fubini 定理控制趋零，最后在不变集上积分以识别条件期望。]

对自映射 $f:X -> X$ 及 $S subset X$，记 $cal(N)(x)$ 为 $x$ 的邻域族，并置
$ Omega(f|_S) = \{ x in S | forall U in cal(N)(x), exists n >= 1, (U inter S) inter f^(-n)(U inter S) != emptyset \}. $
令 $Omega_0(f)=X$，后继取限制非游荡集，极限序数取交，并置 $Omega_infinity(f)=inter.big_(alpha) Omega_alpha(f)$。记 $op("Rec")(f)$ 为正向轨道反复返回自身的点集，伯克霍夫中心为 $C(f)=op("cl")(op("Rec")(f))$。

#theorem[伯克霍夫中心定理][设 $X$ 为第二可数正则空间且每个闭子空间均为 Baire 空间；Polish 空间及第二可数紧 Hausdorff 空间均属此类。若 $f:X -> X$ 连续，则
$ Omega_infinity(f) = C(f). $
此外，在任意第二可数空间中，该超限层次在某个可数序数处稳定。]

证明的关键是 Baire 纲论与可数基：外点产生逐级传递的开集，逆向包含由各层的闭性和前向不变性给出。

取 $w(t)=e^(-frac(1, t(1-t)))$ 于 $(0,1)$，其余处为 $0$，并令
$ W_N = sum_(j=0)^N w(j/N), quad omega_(N,n)=frac(w(n/N), W_N), quad cal(B)_N^T F(x)=sum_(n=0)^(N-1) omega_(N,n) F(T^n(x)). $

#theorem[Diophantine 旋转的超多项式收敛][设 $T=R_rho$ 为圆周上满足 Diophantine 条件的旋转，$F$ 为 $1$-周期光滑观测。则 $cal(B)_N^T F(x)$ 收敛到 $integral_0^1 F(t) dif t$，且对每个 $M$ 有误差 $O_M(N^(-M))$。更一般地，若 $(Delta_T^M g)(y)=F(y)-c$ 且 $norm(g(y)) <= B$，则同一阶的统一误差界 $O_M(B N^(-M))$ 在任意实赋范空间成立。]

有理旋转 $rho=frac(1,2)$ 时，$cos(4 pi theta)$ 在 $0$ 处的加权平均恒为 $1$，而空间平均为 $0$，说明 Diophantine 条件不可去掉；光滑共轭的圆周映射经输运得到相应结论。单位速度圆周平移流虽时间 $1$ 映射非遍历，却作为连续时间流遍历。

设 $G,H$ 为群，$phi.alt:H -> G$ 为群同态，字母表为 $A$。左移位作用为 $(g dot x)(g')=x(g^(-1) g')$。若存在有限集 $S subset G$ 与局部规则 $mu:A^S -> A$，使
$ tau(x)(h) = mu lr( (phi.alt(h)^(-1) dot x)|_S ) quad (h in H), $
则称 $tau$ 为 $phi.alt$-元胞自动机；若 $tau(phi.alt(h) dot x)=h dot tau(x)$，称其 $phi.alt$-等变。

#theorem[广义 Curtis–Hedlund 定理][设 $A$ 为非空离散一致字母表。映射 $tau:A^G -> A^H$ 为 $phi.alt$-元胞自动机当且仅当它 $phi.alt$-等变且关于配置空间的积一致结构一致连续。当 $A$ 为离散一致向量空间且 $tau$ 线性时，这等价于存在线性局部规则。]

由局部规则可见复合封闭，并可经 $H / "ker"(phi.alt)$ 分解。一维有限字母表情形下，Kurka 判据使非敏感、存在阻塞词与几乎等度连续等价；左置换半径 $1$ 规则沿光锥传播差异并满足三角唯一性。二维外侧总数规则由 $3 times 3$ 的 Moore 窗统一描述，Conway 的 $B_3/S_23$ 生命游戏即其特例；有限振子、静物、飞船以及位压缩模拟都服从同一局部规则，并在支撑充分分离时迭代解耦。

== 中心流形约化

设 $E_c,E_h$ 为实 Banach 空间，考察耦合系统
$ u' = A_c u + f_c(u,v), quad v' = A_h v + f_h(u,v), $
其中 $A_c,A_h$ 有界，$f_c,f_h$ 局部 Lipschitz。若图 $v=h(u)$ 不变，其上的限制给出约化场 $u'=A_c u+f_c(u,h(u))$；刻画 $h$ 的关键量是不变缺陷
$ cal(D)(h)(x)=D h(x)(A_c x+f_c(x,h(x)))-A_h h(x)-f_h(x,h(x)). $

#definition[指数三分性][
实 Banach 空间 $E$ 上的算子 $A$ 具有指数三分性，若存在幂等投影 $P_c,P_s,P_u$，两两乘积为零且 $P_c+P_s+P_u=I$，$A$ 保持各值域，并有常数 $K_c,K_h>0$、$0<=gamma<alpha$ 使
$ norm(e^(t A)P_c)<=K_c e^(gamma abs(t)), quad norm(e^(t A)P_s)<=K_h e^(-alpha t) thin (t>=0), quad norm(e^(t A)P_u)<=K_h e^(alpha t) thin (t<=0). $
中心投影对应虚轴上的谱，稳定与不稳定投影分别对应左、右半平面。]
对非零实多项式 $p$，可按根的实部将它分解为两两互素因子 $p=p_c p_s p_u$，并存在贝祖余因子使
$ e_c p_s p_u+e_s p_c p_u+e_u p_c p_s=1. $
虚轴谱上的指数流仅次指数增长：对每个 $gamma>0$ 均有 $K_c$ 使 $norm(e^(t A_c))<=K_c e^(gamma abs(t))$。有限维空间上每个算子都具有指数三分性；以 $-A$ 代替 $A$ 会交换稳定与不稳定投影。

取 $eta in bb(R)$，记 $C_eta(bb(R),X)$ 为满足
$ norm(gamma)_eta=sup_(t in bb(R)) e^(-eta abs(t)) norm(gamma(t))<infinity $
的连续曲线所成 Banach 空间。它关于乘积分解与取值连续，且 $eta_1<=eta_2$ 时有连续包含；在非负权下平移也保持该空间。

#lemma[加权解算子][
设 $A_c$ 满足虚轴次指数增长且 $gamma<eta$。中心杜哈梅算子
$ (cal(K)_c g)(t)=integral_0^t e^((t-s)A_c)g(s) dif s $
在 $C_eta$ 上连续线性，范数不超过 $K_c/(eta-gamma)$，且 $u=cal(K)_c g$ 解 $u'=A_c u+g$。又设 $eta>=0$、$eta<alpha$，$P_s$ 与 $A_h$ 交换，则双曲格林算子
$ (cal(K)_h g)(t)=integral_(-infinity)^t e^((t-s)A_h)P_s g(s) dif s - integral_t^infinity e^((t-s)A_h)(I-P_s)g(s) dif s $
的范数不超过 $2K_h/(alpha-eta)$，并给出 $v'=A_h v+g$ 在 $C_eta$ 中的唯一解。]

#theorem[中心流形的存在性与不变性][
设 $f_c,f_h$ 分别全局 $L_c$、$L_h$-Lipschitz，选取 $0<=gamma<eta<alpha$ 使
$ theta="max"(K_c L_c/(eta-gamma), 2K_h L_h/(alpha-eta))<1. $
对 $xi in E_c$，在 $C_eta(bb(R),E_c times E_h)$ 上定义
$ (cal(T)_xi(u,v))(t)=lr((e^(t A_c)xi+(cal(K)_c(f_c compose z))(t), (cal(K)_h(f_h compose z))(t))), $
其中 $z=(u,v)$。压缩映射原理给出唯一不动点 $z_xi^*$；令 $h(xi)=(z_xi^*(0))_2$。则每个 $z_xi^*$ 是耦合系统在全直线上的解，其轨道始终位于图 $v=h(u)$ 中；中心坐标满足约化方程，时间平移与不动点族相容。图映射满足 Lipschitz 估计
$ norm(h(xi)-h(xi'))<=frac(2K_h L_h, alpha-eta) frac(K_c,1-theta) norm(xi-xi'). $
若 $f_c(0)=f_h(0)=0$，则 $h(0)=0$；若再设 $f_h$ 在原点可微且导数为零，则 $h$ 在原点也可微且导数为零。此外，任一 $C_eta$ 中的完整解都由其初始中心坐标唯一确定。]

#proof[
关键是把系统改写为两条积分方程并作压缩映射。完整有界轨道必须满足
$u=e^(t A_c)xi+cal(K)_c(f_c compose z)$ 与 $v=cal(K)_h(f_h compose z)$，这正是不动点方程。由加权估计，两分量对应的 Lipschitz 常数分别为 $K_c L_c/(eta-gamma)$ 与 $2K_h L_h/(alpha-eta)$，故 $theta<1$ 时为压缩。固定点自动满足原微分方程，其图在流下不变；唯一性同时给出完整轨迹的刻画。]

为进一步得到正则性，令 $0<=gamma<eta<eta'<alpha$ 且两个权下的压缩常数均小于 $1$，并设 $f_c,f_h$ 为 $C^1$ 且导数一致有界。对截断非线性作径向化，使用三次 Hermite 截断
$ chi(s)=cases(1 & s<=1, ((4-s)^2(2s+1))/27 & 1<s and s<4, 0 & s>=4), $
它属于 $C^1(bb(R))$，满足 $0<=chi<=1$ 与 $abs(chi'(s))<=1/2$，从而可把局部问题化为全局 Lipschitz 问题而不改变原点附近的动力学。

#theorem[正则性、不变方程与射流逼近][
在上述严格权分离下，$xi |-> z_xi^*$ 是从 $E_c$ 到 $C_(eta')$ 的 $C^1$ 映射，且与权包含相容；因此 $h$ 全局 $C^1$，并处处满足不变方程
$ D h(x)(A_c x+f_c(x,h(x)))-A_h h(x)-f_h(x,h(x))=0. $
当 $f_c(0)=f_h(0)=0$、$A_h$ 与 $P_s$ 交换，且固定轨道中心坐标满足 $norm((z_xi^*t)_1)<=2K_c norm(xi)e^(nu abs(t))$ 时，卡尔逼近定理表明：候选图的加权不变缺陷不超过 $epsilon$ 时，它与真实中心流形之差受常数倍的 $epsilon$ 控制；选取 $q>=1$ 及 $q nu<eta_q<alpha$ 可得到相应的 $q$ 阶射流误差估计。最后，在实 Hilbert 空间上以径截断处理局部数据后，对每个满足 $q gamma<alpha$ 的 $q$，原点邻域内存在局部 $C^1$ 中心流形，且具有任意指定阶的射流逼近；对任意局部 $C^1$ 候选图，只要候选图在原点取零而不必假设其导数为零，小不变缺陷同样给出相应的局部误差界。]

#proof[
径向截断把球外非线性改为全局 Lipschitz，而在原点邻域内保持原向量场不变。两尺度 Neumann 展开证明不动点族对 $xi$ 可微；对不动点方程求导并令 $t=0$，即得不变方程。卡尔估计把候选图的缺陷与真实中心流形之差相比较，加权积分算子的范数给出误差常数；截断只改变球外动力学，故局部结论回到原系统。]

== 圆周动力系统中的向量场、平移数与转移算子

#definition[圆向量场与双曲零点][
设 $bb(S)^1$ 为单位圆周。一个 $C^1$ 圆向量场是 $1$-周期连续可微函数 $f:bb(R)->bb(R)$，赋以范数 $norm(f)_1 = op("sup")_(x in [0,1]) abs(f(x)) + op("sup")_(x in [0,1]) abs(f'(x))$。记其下降到圆周上的函数为 $bar(f)$，导数为 $bar(f')$。点 $p in bb(S)^1$ 称为 $f$ 的双曲零点，若 $bar(f)(p)=0$ 且 $bar(f')(p)!=0$；相应零点集为 $\{p | bar(f)(p)=0\}$。此外，$1$-周期函数在 $bb(R)$ 上属于 $C^k$ 当且仅当它在 $[0,1]$ 上属于 $C^k$ 且各阶单侧导数在两端匹配；$k=1$ 时即得圆向量场的端点拼接判据。
]

#definition[圆周微分同胚提升与 Virasoro 作用][
设 $T>0$。一个 $T$-周期光滑微分同胚提升是 $C^infinity$ 映射 $f:bb(R)->bb(R)$，满足 $f(x+T)=f(x)+T$ 且 $f'(x)>0$；它们在复合下构成群。$T$-周期光滑向量场 $v$ 满足 $v(x+T)=v(x)$，其 Witt 括号为 $[v,w](x)=v(x)w'(x)-v'(x)w(x)$。对势 $L$ 与常数 $c$，定义 Virasoro 余伴随作用 $ f star_c L = (f')^2 L(f) + c S(f) $，其中 $S(f)$ 为 Schwarz 导数；无穷小算子为 $ delta_c(v)L = 2 v' L + v L' + c v''' $。
]
上述作用满足余循环律，且无穷小算子满足与 Witt 括号相容的交换子恒等式；当 $c=0$ 时，它直接给出二次微分上的李代数表示。

#theorem[平移数作为齐性拟同态][
设 $G$ 为保向圆周同胚的双射、单调、一次提升所成之群。第 $n$ 次迭代记为 $f^n$，并定义波加莱平移数 $tau(f)=lim_(n->infinity) f^n(x)/n$；此极限与 $x in bb(R)$ 无关。则 $tau$ 是 $G$ 上的齐性拟同态，且其精确缺陷为 $1$：$abs(tau(f g)-tau(f)-tau(g))<=1$。又 $tau(f) in bb(Z)$ 当且仅当存在 $x$ 使 $f(x)=x+tau(f)$。整数平移给出中心嵌入 $bb(Z)->G$，与下降到保向圆周同胚的映射一起构成正合列 $0 -> bb(Z) -> G -> "Homeo"^+(bb(S)^1) -> 1$。
]

#theorem[三距离定理][
设 $alpha$ 为无理数，$P_n$ 为 $j alpha$ 的小数部分（$0<=j<=n$）所成的集合，将其点按圆周顺序排列所得的间隙长度称为轨道间隙。记 $D_k(alpha)$ 为第 $k$ 个连分数收敛分母 $q_k(alpha)$ 所对应的逼近误差。则 $P_n$ 的轨道间隙至多取三种长度；在一个 Ostrowski 表示 $(k,mu,r)$ 下，这三种长度可显式写成 $D_k(alpha)$、$D_(k-1)(alpha)-mu D_k(alpha)$ 及由表示确定的一种，其前两种的出现次数分别为 $n+1-q_k(alpha)$ 和 $r+1$。例如 $alpha=sqrt(2)$、$n=1$ 时，间隙恰为 $sqrt(2)-1$ 与 $2-sqrt(2)$，各出现一次。证明的核心是一般有限圆划分的后继置换原则：按同一置换推进且步长总和为 $1$ 的点族，其排序共轭把该置换化为循环后继，从而识别相邻间隙。
]

#theorem[扭曲转移算子的谱分解][
设 $f$ 为次数 $K>=2$ 的 $C^2$ 扩张圆周映射，$eta$ 为 $C^1$ 实观测函数，$L_f$ 为相应的 Ruelle 转移算子。对 $t in bb(R)$ 定义复函数空间上的扭曲算子 $hat(cal(L))_(t,eta)(phi)=K^(-1) L_f(e^(i t eta) phi)$。则存在 $delta(f,eta)>0$，使当 $abs(t)<=delta(f,eta)$ 时，存在简单主特征值 $kappa(t)$、特征函数 $v_t$、满足 $ell_t(v_t)!=0$ 的对偶特征泛函 $ell_t$，以及秩一投影 $hat(Pi)_t(phi)=frac(ell_t(phi),ell_t(v_t)) v_t$。余项 $hat(Q)_t=hat(cal(L))_(t,eta)-kappa(t)hat(Pi)_t$ 满足 $hat(cal(L))_(t,eta)^n phi = kappa(t)^n hat(Pi)_t phi + hat(Q)_t^n phi$，且存在 $xi in (0,1)$ 与常数 $C_t$ 使 $norm(hat(Q)_t^n phi)_1 <= C_t xi^n norm(phi)_1$。当 $integral eta dif mu_f = 0$ 时，$kappa(t)$ 有 Green–Kubo 二次渐近展开；特别地，对倍增映射与观测 $sin(2 pi x)$，$kappa(t)=1 - t^2/4 + O(t^3)$。
]

#proof[先利用 $t=0$ 时的未扰动谱分解，再以小扰动半径控制投影、对偶泛函与余项算子；扩张性与显式衰减步长给出余项幂的一致几何衰减，积分条件消去一次项并留下 Green–Kubo 二次项。]

== 复平面上的全纯动力系统

#definition[正规性与法图—茹利亚集][
设 $cal(A)$ 是定义在开集 $U subset bb(C)$ 上的一族全纯函数。若 $cal(A)$ 中每个序列都有在 $U$ 上局部一致收敛于全纯函数的子列，则称 $cal(A)$ 在 $U$ 上正规；若允许子列局部一致发散到 $infinity$，则称其扩展正规。若迭代族 $lr(\{f^[n] | n in bb(N)\})$ 在一点 $z_0$ 的某个连通开邻域上扩展正规，则称 $z_0$ 为扩展正规点。由此定义
$ cal(F)(f) = \{ z_0 in bb(C) | z_0 "为扩展正规点" \}, quad cal(J)(f) = bb(C) without cal(F)(f), $
分别称为 $f$ 的法图集与茹利亚集。
]

#theorem[法图—茹利亚基本性质][
在开集 $U$ 上，全纯函数族正规当且仅当它在 $U$ 上局部有界。对整函数 $f$，法图集为开集，茹利亚集为闭集；若迭代族在开集 $U$ 上局部有界或局部一致发散到无穷，则 $U subset.eq cal(F)(f)$。排斥周期点属于 $cal(J)(f)$。对非常数整函数有 $f^(-1)(cal(F)(f)) = cal(F)(f)$；若 $f$ 在无穷远处为真，则对任意 $m >= 1$，
$ cal(F)(f^[m]) = cal(F)(f), quad cal(J)(f^[m]) = cal(J)(f). $
]

#proof[
蒙泰尔判据由阿尔泽拉—阿斯科利定理配合柯西估计得到：局部有界性给出紧集上的等度连续性及收敛子列，反之正规性蕴含局部有界。于是各点附近的扩展正规圆盘之并就是法图集，故它开而补集闭。迭代族在紧集上一致有界或一致趋于无穷时局部扩展正规，因而相应开集含于法图集。排斥周期点附近各次迭代的导数无界，不可能存在一致收敛或一致发散的迭代子列，故该点落在茹利亚集内。最后，复合的局部性与无穷远处的真性分别给出所列的不变性等式。
]

在不动点 $z_0$ 附近，若乘子 $lambda = f'(z_0)$ 满足 $0 < abs(lambda) < 1$ 或 $abs(lambda) > 1$，则存在标准化柯尼希坐标 $phi$，使
$ phi(z_0)=0, quad phi'(z_0)=1, quad phi(f(z))=lambda phi(z); $
当 $lambda = 0$ 且 $f$ 非局部常值时，这样的线性化不存在。将平面换为黎曼球面时，局部有界性由球面距离下的等度连续性替代。对复射影空间的多项式端同态，后临界集为射影超曲面时称为后临界代数；其周期特征值猜想断言非零周期特征值的模大于 $1$。

称 $cal(F)(f)$ 的连通分支为平面法图分支；若各次正向像两两不交，则称为游荡域。每个分支的拓扑边界含于 $cal(J)(f)$，而连通、含于 $cal(F)(f)$ 且边界含于 $cal(J)(f)$ 的开集恰为这种分支。非恒定整函数的法图分支在迭代下落入法图分支，在真映射情形正向像恰为相应分支。若一个法图分支与既非有界又非趋于无穷的弹跳集相交，则整个分支包含于该弹跳集，并成为振荡游荡域。

对次数 $d >= 2$ 的多项式 $P$，令 $K(P)$ 为前向轨道有界点组成的填充茹利亚集，$I(P)$ 为其补，并令
$ G_P(z) = lim_(n -> infinity) d^(-n) log max(1, norm(P^[n](z))) $
为动力格林函数，$nu_P = (2 pi)^(-1) Delta G_P$ 为平衡测度。

#theorem[多项式填充茹利亚集的二分][
设 $P in bb(C)[X]$ 的次数 $d >= 2$。则 $cal(J)(P) = partial K(P)$，$cal(F)(P) = op("int")(K(P)) union I(P)$；$G_P$ 连续，满足 $G_P(P(z)) = d G_P(z)$，且 $G_P(z)=0$ 当且仅当 $z in K(P)$。此外，$K(P)$ 是紧的且多项式凸，并且
$ K(P) "连通" <=> op("Crit")(P) subset.eq K(P). $
若 $op("Crit")(P) inter K(P) = emptyset$，则 $K(P)=cal(J)(P)$ 且 $K(P)$ 为康托集，特别地茹利亚集全不连通。对独临界多项式 $P(z)=a z^d+b$（$a != 0$），这等价于 $0 in K(P)$。
]

对二次族 $q_c(z)=z^2+c$，记 $Q_c(X)=X^2+c$，并定义曼德博集
$ cal(M) = \{ c in bb(C) | 0 in K(Q_c) \}. $
在逃逸区域上存在全局博特彻坐标 $phi_c$，满足 $phi_c(q_c(z))=phi_c(z)^2$ 及 $norm(phi_c(z)) = exp(G_{Q_c}(z))$；杜阿迪—哈伯德映射 $Phi(c)=phi_c(c)$ 给出 $bb(C) without cal(M)$ 到单位圆盘外部的共形参数化。

#theorem[二次族的整体结构][
曼德博集 $cal(M)$ 紧且多项式凸，包含于闭圆盘 $overline(B)(0,2)$，其实切片为 $[-2,1/4]$。对每个 $c in bb(C)$，
$ c in cal(M) <=> G_{Q_c}(0)=0 <=> K(Q_c) "连通"; $
当 $c in.not cal(M)$ 时，$K(Q_c)$ 为康托集。由杜阿迪—哈伯德映射的共形参数化可知 $cal(M)$ 连通。
]

#theorem[布罗林等分布定理][
对 $c,w in bb(C)$ 及 $n >= 0$，令
$ mu_(c,w,n) = 2^(-n) sum_(q_c^[n](z)=w) delta_z $
为按重数计的第 $n$ 次前像测度。若 $(c,w) != (0,0)$，则当 $n -> infinity$ 时，$mu_(c,w,n)$ 弱收敛于支撑在 $cal(J)(q_c)$ 上的平衡测度 $nu_c$，且 $cal(J)(q_c)$ 包含于后向轨道 $union.big_(j >= 0) q_c^(-j)(w)$ 的闭包。条件 $(c,w) != (0,0)$ 不可去掉：当 $c=w=0$ 时，所有前像测度都等于 $delta_0$。
]

== 乘子、吸引盆与上半平面迭代

设 $f$ 是非平凡赋范域上的自映射，$f^(n)$ 为第 $n$ 次迭代。

#definition[乘子与周期类型][
若 $f$ 在 $z$ 可微，称 $mu(f,z)=f'(z)$ 为 $z$ 处乘子；当 $f^(n)(z)=z$ 时，称 $(f^(n))'(z)$ 为 $n$-周期乘子，并在最小正周期时称其为首要乘子。固定点按 $|mu|$ 小于、等于、大于 $1$ 分别称为吸引、无差别、排斥；$|mu|=0$ 时称超吸引，若 $mu^m=1$ 对某 $m>=1$ 成立则称抛物。对 $n>0$，把 $f^(n)$ 的相应类型固定点称为 $f$ 的相应 $n$-周期点。
]

#theorem[轨道链式法则与共轭不变性][
若 $f$ 在 $f^(k)(z)$（$0<= k<n$）处均可微，则
$ (f^(n))'(z)=product_(k=0)^(n-1) f'(f^(k)(z)). $
故周期乘子在轨道循环移位、局部双全纯共轭及仿射线性共轭下不变。超吸引固定点必为吸引点，抛物固定点必为无差别点；每个可微固定点或周期点必属于吸引、无差别、排斥三类之一。
]
#proof[
乘积公式由链式法则沿轨道归纳得到；共轭不变性由公式两边约去非零导数，仿射情形为特例。最后比较乘子模长与 $1$，即得包含关系与三分法。
]

记 $cal(A)(f,z_0)=\{z:f^(n)(z)->z_0\}$，并令周期盆为
$ cal(A)_n(f,z_0)=union.big_(j=0)^(n-1) cal(A)(f^(n),f^(j)(z_0)). $

#theorem[吸引盆的不变性与开性][
吸引盆满足 $f^(-1)(cal(A))=cal(A)$，连续映射的周期盆在循环移位下不变。豪斯多夫空间中，若两个周期点的周期盆相交，则二者处于同一周期轨道。在赋范域上，连续自映射的吸引固定点之吸引盆为开集，排斥固定点孤立；若 $\|f'(z_0)\|<rho<1$，则在某邻域按速率 $rho$ 收缩，排斥点附近有任意 $1<sigma<\|f'(z_0)\|$ 的局部扩张。
]
#proof[
完全不变性由极限只依赖尾部得到；相交情形的两个聚点重合，由豪斯多夫性迫使周期点处于同一轨道。局部收缩来自导数估计，结合不变性得到开性；排斥情形反向使用同一估计并排除邻近固定点。
]

特别地，牛顿映射 $N_P(z)=z-P(z)/P'(z)$ 的每个单根都是超吸引固定点，局部误差平方收敛，且某开球包含于其吸引盆。

在单位圆 $bb(T)$ 上，倍角映射 $E_2(theta)=2 theta$ 关于参数 $alpha$ 给出开三符号编码 $I_alpha^O$ 与单侧二符号编码 $I_alpha^plus.minus$，符号取 $A,B,O$。对长度小于 $1$ 的尾迹区间 $(a,b)$，令 $Pi_1(a,b)=[a,b]$、$Pi_0(a,b)=E_2^(-1)(Pi_1(a,b))$，并以 $star$ 标记游程离开 $A,B$ 的步。

#theorem[不连续轨迹的刻画][
设 $a<b$ 且 $b-a<1$。则
$ "Disc"(a,b)=union.big_(m>=1) E_2^(-m)(Pi_1(a,b)) $
恰为 $I_a^O$ 与 $I_b^O$ 的分歧轨迹；该条件等价于尾迹编码含 $star$，也等价于 $I_a^+$ 与 $I_b^-$ 不同。又 $E_2$ 在每个尾迹分支闭包上同胚映到 $[b,a+1]$，逆分支分别为 $(x+1)/2$ 与 $x/2$。
]
#proof[
两种编码只在迭代落入分界点区间时发生分歧，逐次取原像即得并集公式。单侧跳跃与符号 $star$ 正标记同一次撞击，故三种判别等价。单调性与端点对应给出同胚。
]

对 $|tau|=1$，Cayley 变换 $S_tau(w)=i(tau+w)/(tau-w)$ 将单位圆盘双全纯映到上半平面 $cal(H)=\{z:"Im"z>0\}$，并把 $tau$ 送到 $infinity$。上半平面的伪双曲距离与双曲距离
$ d_("ph")(z,w)=abs((z-w)/(z-overline(w))), quad rho(z,w)=op("artanh") d_("ph")(z,w) $
在 Cayley 变换下与圆盘距离等距，且满足
$ cosh(2rho)=1+abs(z-w)^2/(2"Im"z"Im"w). $
全纯自映射依 Schwarz–Pick 原理不增大这些距离，并有 $"Im"w<= "Im"z exp(2rho(z,w))$。无内不动点的全纯自映射称为非椭圆；Denjoy–Wolff 定理断言它有唯一边界点 $tau in bb(R) union \{infinity\}$，迭代于紧集上球面一致趋于该点。例如非零平移趋于 $infinity$，$z/2$ 趋于 $0$，而 $-1/z$ 固定 $i$。在 $infinity$ 的非切极限取于各锥 $|"Re"z|<delta"Im"z$，并与圆盘边界的角极限对应。

#theorem[边界乘子与 Herglotz 表示][
设 $f:cal(H)->cal(H)$ 全纯、非椭圆且 Denjoy–Wolff 点为 $infinity$。则存在 $lambda>=1$，使在 $infinity$ 的非切意义下
$ lim f(z)/z=lambda, quad lim f'(z)=lambda, quad abs(f(z))->+infinity, $
并有 $lambda"Im"z<="Im"f(z)$。这里 $lambda=1$ 当且仅当 $f$ 在 $infinity$ 抛物；此时虚部沿迭代单调不减，且有唯一的 Herglotz–Nevanlinna 表示
$ f(z)=z+beta+integral K(z,t) dif mu(t), $
其中 $K$ 为 Nevanlinna 核，$beta in bb(R)$，$mu$ 为 $bb(R)$ 上有限正 Borel 测度，$(beta,mu)!=(0,0)$。反之，任何具有此形式的全纯自映射均在 $infinity$ 抛物。
]
#proof[
共轭到圆盘后，$lambda$ 是边界角导数的倒数；Schwarz–Pick 估计给出 $lambda>=1$ 与水平曲线不等式。角导数为 $1$ 等价于抛物性，并使虚部单调。Herglotz 公式由圆盘上的积分表示拉回，核积分的边界行为保证唯一性；反向比较边界行为即可。
]

对 $infinity$ 处的抛物映射，若某轨道虚部有上界则称有限移位，否则称无限移位；虚部沿所有轨道的敛散性与基点无关。相邻迭代的伪双曲距离趋于 $0$ 称零双曲步，否则称正双曲步，这一性质也与基点无关。Pommerenke 步为
$ b=lim_(n->infinity) (("Re"f^(n+1)(z_0)-"Re"f^(n)(z_0)))/("Im"f^(n)(z_0)), $
极限伪双曲步等于 $abs(b)/sqrt(b^2+4)$，故 $b=0$ 等价于零双曲步；另有线性化函数 $sigma$ 满足 $sigma(f(z))=sigma(z)+b$。圆盘边界的角正则类 $C_A^p(tau)$ 记录到 $p$ 阶的边界 Taylor 展开。

#theorem[有限移位的角正则判据][
抛物映射有有限移位或无限移位，也有零双曲步或正双曲步。有限移位必推出正双曲步，反之不然：取主支时，$z|-> z+sqrt(z)$ 在 $infinity$ 抛物，具有无限移位与正双曲步。若圆盘抛物映射有正双曲步且属于 $C_A^2(tau)$，则它有有限移位；等价地，若上半平面映射在 $infinity$ 抛物、有正双曲步且其 Cayley 共轭属于 $C_A^2(tau)$，则它有限移位。若 Herglotz 测度满足 $integral abs(t) dif mu(t)<infinity$ 且有正双曲步，结论同样成立。平移 $z|-> z+beta$（$beta!=0$）有有限移位，而 $z|-> z+i$ 有无限移位与零双曲步。
]
#proof[
有限移位时，轨道虚部单调收敛到有限正数，排除步长趋零；$z+sqrt(z)$ 的虚部无界而步长远离零，给出反例。$C_A^2$ 条件使 Pommerenke 线性化具有所需可积性，从而推出虚部有界；一阶矩情形直接验证该角正则性。末尾两个特例由显式轨道读出。
]

== 差分方程稳定性与共形迭代函数系统

#definition[离散稳定性与时滞方程][
设 $X$ 为拓扑空间，$f:X -> X$，$s subset.eq X$。称 $x^*$ 关于 $s$ 是离散 Lyapunov 稳定的，若对 $x^*$ 的每个邻域 $U$，存在邻域 $V$，使得 $x in s inter V$ 时对所有 $n >= 0$ 有 $f^n (x) in U$。若另有邻域 $W$，使 $s inter W$ 中的点在 $f$ 迭代下收敛到 $x^*$，则称 $x^*$ 关于 $s$ 局部渐近稳定。对 $m >= 1$，时滞方程
$ y_(n+m) = F(y_n, ..., y_(n+m-1)) $
由状态向量 $(y_n, ..., y_(n+m-1))$ 的移位迭代描述。方阵 $A$ 称为 Schur 稳定的，若 $A^k -> 0$。
]

#theorem[Jury–Schur 与 Clark 判据][
首一实三次多项式 $p(z)=z^3+a_2 z^2+a_1 z+a_0$ 的全部复根位于开单位圆盘内，当且仅当
$ 1+a_2+a_1+a_0>0, quad -1+a_2-a_1+a_0<0, quad abs(a_0)<1, quad abs(a_0 a_2-a_1)<1-a_0^2. $
此外，若 $p(-1)>0$，则 $p$ 有小于 $-1$ 的实根。设 $x^*$ 是 $f$ 的不动点，$f$ 在 $x^*$ 处的弗雷歇导数由矩阵 $J$ 表示。若 $J$ 为 Schur 稳定，则 $x^*$ 局部渐近稳定；若 $J$ 有模大于 $1$ 的复特征值，则 $x^*$ 不是 Lyapunov 稳定的。对特征多项式为 $chi(lambda)=lambda^m-sum_(j=0)^(m-1)c_j lambda^j$ 的时滞方程，Clark 判据断言 $sum_j abs(c_j)<1$ 蕴含相应伴随矩阵 Schur 稳定，从而给出时滞方程的局部渐近稳定性。
]

#theorem[单调时滞方程的全局收敛][
设 $I subset.eq bb(R)$ 为序连通区间，$F$ 在 $I^m$ 上连续且单调不减，$F(x^*,...,x^*)=x^*$，并且对 $u in I without \{x^*\}$ 有
$ (u-x^*)(F(u,...,u)-u)<0. $
则 $x^*$ 是 $I$ 上唯一的对角平衡点，$I^m$ 在 $F$ 下前向不变；任何初值落在 $I$ 中的时滞解均收敛到 $x^*$。当单调性缺失时，周期解可出现，故该条件不可省略。
]

#theorem[非自治系统的稳定与渐近增长率][
考虑 $x_(k+1)=f_k(x_k)$。若存在 $c_1>0$、$c_2>1$，使得对所有初时 $k_0$ 与初值 $x_0$，
$ norm(x_k) <= c_1 norm(x_0) e^(-k/c_2), $
则系统一致全局指数稳定。二次 Lyapunov 函数若满足
$ alpha norm(x)^2 <= V_k(x) <= beta norm(x)^2, quad V_(k+1)(f_k x)-V_k(x) <= -gamma norm(x)^2 $
（$alpha,beta,gamma>0$），则同样得到一致全局指数稳定。对渐近自治扰动方程 $V_(n+1)=(A+B_n)V_n$，若 $norm(B_n)->0$，则非最终为零的解，其范数的 $n$ 次根或相邻范数比趋于 $A$ 的某特征值的模；当极限特征多项式的根模互异且常数项非零时，由 Poincaré 比值定理，相邻比值 $V_(n+1)/V_n$ 的标量形式收敛到相应特征根。
]

#definition[共形迭代函数系统][
设 $E$ 为有限维实内积空间，$X subset.eq E$ 紧且连通，$V$ 为包含 $X$ 的有界连通开集。可数族共形映射 $S_i:V -> E$ 若满足一致压缩、单射性、开集条件（不同符号的像的内部互不相交）以及在 $X$ 的紧子集上一致有界的畸变估计，则称为共形迭代函数系统。其符号编码映射由圆柱集之交给出，像集称为极限集。
]

#theorem[压力与 Hausdorff 维数][
设 $D S_w$ 为有限词映射的导数，令 $P(s)$ 为层和
$ sum_(abs(w)=n) norm(D S_w)^s $
取 $n^{-1}log$ 后的下极限。对共形迭代函数系统，Mauldin–Urbański 维数公式给出
$ dim_H F = inf \{ s >= 0 | P(s) <= 0 \}. $
对相似系统，若各压缩比为 $c_i$，则维数是方程 $sum_i c_i^s=1$ 的解。对时间依赖的非自治共形系统，当各层字母表有限且数目增长次指数时，Bowen 公式把极限集的 Hausdorff 维数等同于使下拓扑压力非正的临界指数。中三分 Cantor 系统的维数为 $log 2/log 3$。
]

== 分布式时滞与离散稳定性

设 $E$ 为实巴拿赫空间。一个 Borel 可测函数 $K: bb(R) -> bb(R)$ 若在 $(-infinity,0)$ 上恒为零、在 $[0,infinity)$ 上非负且可积，则称为时滞核。对过去有定义的轨线 $x$，定义分布式记忆
$ (cal(M)_K x)(t) = integral_0^infinity K(tau) x(t - tau) dif tau . $
给定 $N,m >= 1$ 与 $T > 0$，阶为 $m$ 的 Erlang 核为
$ K_m^((N,T))(tau) = cases(frac(N^m, (m - 1)! T^m) tau^(m - 1) e^(-N tau / T) & "若" tau >= 0, 0 & "若" tau < 0) . $
#definition[时滞核与 Erlang 核][上述 $cal(M)_K$ 与 $K_m^((N,T))$ 分别给出分布式记忆和 Erlang 分布式时滞核。Erlang 核的均值、方差和相对宽度依次为 $m T / N$、$m T^2 / N^2$ 与 $1 / sqrt(m)$。]

#theorem[Erlang 渐近与线性链技巧][每个 $K_m^((N,T))$ 是形状 $m$、速率 $N/T$ 的 Gamma 密度；若 $m_N / N -> r$，则相应核弱收敛于 $r$ 处的狄拉克质量。终阶 $m = N$ 时，对过去有界的 $C^2$ 轨线 $x$ 有
$ (cal(M)_(K_N^((N,T))) x)(t) -> x(t - T), quad N ( (cal(M)_(K_N^((N,T))) x)(t) - x(t - T) ) -> frac(T^2, 2) x''(t - T). $
另一方面，若 $y_0$ 连续且各 $y_j$ 过去有界，则 $y_j = cal(M)_(K_j^((N,T))) y_0$（$1 <= j <= N$）当且仅当它们满足链式方程
$ y_(j+1)' = frac(N, T) (y_j - y_(j+1)), quad 0 <= j < N. $
这就是线性链技巧。]

#theorem[测度分布式线性时滞方程][考虑
$ u'(t) = alpha integral u(t - tau) dif mu(tau), quad t >= 0, quad u(t) = phi(t) quad (t <= 0). $
当 $mu$ 支撑于 $[0,infinity)$ 且 $phi$ 在 $(-infinity,0]$ 上连续有界时，或当 $mu$ 支撑于某个 $[0,R]$ 且 $phi$ 连续时，方程存在唯一全局解。若 $mu$ 为概率测度且 $norm(phi(s)) <= C$，则解满足延迟一致的指数增长界 $norm(u(t)) <= C e^(abs(alpha) t)$。常值初值 $c$ 下，对 $s > abs(alpha)$，函数 $t |-> e^(-s t) u_mu(t)$ 在 $(0,infinity)$ 上可积，其半线拉普拉斯变换由延迟矩生成积分 $m_s(mu) = integral e^(-s tau) dif mu(tau)$ 的预解式显式给出；常时滞与测度分布两种情形的一致性可由狄拉克测度刻画。]

现在转向离散动力系统。设 $V$ 为有限维实向量空间，$L$ 为其上的线性自映射，考察复化谱 $sigma_bb(C)(L_bb(C))$。若谱全在开单位圆盘内，称 $L$ 为离散吸引；若谱不交单位圆，称为双曲；若同时含模小于 $1$ 和大于 $1$ 的谱值，称为鞍；若含模等于 $1$ 的谱值，称为非双曲。非平凡空间上的线性自映射由这四类穷尽；矩阵情形下复化谱即特征多项式之根，并具有相似不变性、共轭对称性及分块上三角可加性。雅可比矩阵给出固定点的相应分类。

#theorem[离散 LaSalle 不变原理][设 $K$ 紧，$f(K) subset K$，$x_0 in K$，而 $f$ 与连续函数 $V$ 在 $K$ 上满足 $V(f(x)) <= V(x)$。则离散 $omega$ 极限集 $omega_f(x_0)$ 非空、紧且完全不变，$V$ 在 $omega_f(x_0)$ 上为常数，并且
$ omega_f(x_0) subset \{ y in K | forall k in bb(N), V(f^k(y)) = V(y) \} . $
在伪度量空间中，轨道到上述最大前向不变零耗散集的距离趋于零；若该集含于单点 $x^*$，则 $f^k(x_0) -> x^*$。]

#theorem[离散局部稳定性与收敛][对 $2 times 2$ 实矩阵 $A$，线性映射为离散吸引当且仅当
$ 0 < 1 + op("tr") A + op("det") A, quad 0 < 1 - op("tr") A + op("det") A, quad op("det") A < 1. $
这是二次 Jury 判据的矩阵形式：复根全在单位圆内当且仅当 $1 + B + C > 0$、$1 - B + C > 0$ 且 $C < 1$。更一般地，$C^1$ 固定点若其导子为离散吸引，则局部指数稳定；当导子算子范数小于 $1$ 时可直接取收缩球，而一般吸引导子经 Stein 重范数化后同样得到局部指数稳定。若导子的复化谱在单位圆内，则迭代局部 $R$-线性收敛：任意 $r$ 大于谱半径时可有 $O(r^k)$ 估计；$C^2$ 且雅可比可对角化时达到精确谱半径率，非对角 Jordan 块则一般只保证任意较慢的几何率。连续时间线性化的 Hurwitz 谱在显式欧拉离散化下给出一致步长上界：对特征值 $mu$ 要求 $h < abs(Re mu)^(-1) dot frac(2, 1 + (Im mu / Re mu)^2)$。]

#theorem[三次 Schur 稳定三角][多项式 $P(z) = z^3 - t z^2 + s z - d$ 的所有复根严格位于开单位圆盘内，当且仅当 $abs(d) < 1$ 且 $(t,s)$ 位于由
$ s = t + d - 1, quad s = -t - d - 1, quad s = d (t - d) + 1 $
围成的开三角内；三条边界依次对应鞍结、倍周期与 Neimark--Sacker 分岔。对 $3 times 3$ 实矩阵 $M$，取 $t = op("tr") M$、$s$ 为其二阶主余子式之和、$d = op("det") M$，即得矩阵及其离散线性化的吸引判据。在开三角之外，乘子按五个区域分类，四个鞍区中的线性映射均为离散鞍。]

最后，离散扰动系统 $x_(k+1) = f(x_k,w_k)$ 的区域输入—状态稳定由比较函数刻画：存在 $beta in cal(K)cal(L)$ 与 $gamma in cal(K)$，使轨道满足
$ norm(x_k) <= beta(norm(x_0), k) + gamma( sup_(i < k) norm(w_i) ) . $
严格类 $cal(K)cal(L)$ 由 Sontag 复合给出，并支配任意普通类 $cal(K)cal(L)$ 函数；Khalil 径向包络把正定连续函数夹在类 $cal(K)$ 函数之间。若存在满足夹逼条件与单步耗散不等式的输入—状态稳定李雅普诺夫函数，则系统为离散输入—状态稳定；这一判据在区域与全局两种形式下均成立，且对线性收缩与不稳定标量系统分别给出非空性与锐性例证。

== 遍历理论：伯努利移位、因子与回复

#definition[遍历、弱混合与精确][设 $(X, mu)$ 为概率空间，$T: X -> X$ 可测且保测。若每个在 $T$ 下几乎不变的可测集都只有零测或余零测，则称 $T$ 遍历；若 $T × T$ 关于 $mu × mu$ 遍历，则称弱混合。若所有正整数次迭代均遍历，则称全遍历。尾部 $sigma$-代数 $inter.big_(n >= 0) T^(-n) cal(B)$ 平凡时，称 $T$ 精确。]

两个系统 $(X,mu,T)$ 与 $(Y,nu,S)$ 的 joining 是 $X × Y$ 上概率测度 $rho$，其两个边缘分别为 $mu,nu$，且被 $T × S$ 保持；若乘积测度 $mu × nu$ 是唯一 joining，则称二者 Furstenberg 脱节。因子映射的图像测度给出 joining，故非平凡因子是脱节的障碍。

#theorem[双边伯努利移位的全遍历性][设 $(alpha,rho)$ 为概率空间，$mu_rho$ 为 $bb(Z) -> alpha$ 上的双边独立乘积测度，$sigma(omega)(k)=omega(k+1)$。则 $sigma$ 全遍历；并且负坐标生成的过去 $sigma$-代数与全体非负坐标生成的未来 $sigma$-代数独立。]

#proof[关键是有限圆柱逼近。对 $m>0$，将几乎不变集投影到间隔为 $m$ 的坐标块；这些块在乘积测度下仍独立，而 $sigma^m$ 在 $bb(Z)$ 上传递地移动它们，故零一律迫使不变集平凡。独立性先对有限个负坐标事件与有限个非负坐标事件验证乘积公式，再取单调类。]

非可逆保测映射的双边自然扩张由双向轨道的集合 $B(T)$ 及左移 $sigma$ 构成；在标准 Borel 概率空间上，存在唯一概率测度 $mu^B$ 使每个坐标投影均为 $mu$，且 $T$ 遍历当且仅当 $sigma$ 遍历。独立坐标的单边移位是精确的，而双边伯努利移位强混合却不精确。

设 $U_T f=f(T x)$ 为 Koopman 算子。弱混合系统的 Koopman 点谱仅为 $1$，且特征函数几乎处处为常数；因此在存在非平凡可测事件时，离散谱与弱混合不相容。圆周旋转的傅里叶角色给出其全部 Koopman 特征函数，点谱由旋转参数决定。

#theorem[Halmos--von Neumann Kronecker 因子][设可数交换群 $Gamma$ 以保测可测作用作用于概率空间 $(Y,mu)$，且 $L^2(mu)$ 可分。则存在紧度量交换群 $K$ 上的平移作用及等变因子映射 $pi:Y -> K$，使每个 Koopman 特征函数均经由 $L^2(K)$ 分解；当作用遍历时，这是最大离散谱因子。]

#proof[由全体模为 $1$ 的特征函数张成闭子空间，取可数稠密集，将其联合取值映入可数环面并取像的闭包得到 $K$。特征函数在环面平移下成为坐标角色，于是得到所需因子；闭包构造的万有性给出最大性。]

在 $sigma$-有限测度空间上，非奇异映射 $T$ 的耗散部分由可数个可测游荡集覆盖到零测集，其补为 Hopf 保守部分。

#theorem[Hopf 保守—耗散分解][对 $sigma$-有限测度 $mu$ 与可测非奇异 $T:X->X$，存在可测划分 $X=C union D$，$C$ 与 $D$ 不交，使 $T$ 在 $C$ 上保守、$D$ 被可数个可测游荡集覆盖到零测集；此划分除零测集外唯一。若 $T$ 保测，则 $C$ 几乎不变且 $mu$ 在 $C$ 上的限制被 $T$ 保持。]

#proof[将全体可测游荡集收集起来，$sigma$-有限性保证可逐层取可数并，得到最大耗散集 $D$。若另有分解，则两个耗散部分之差落在保守部分中，而保守系统中的游荡集必为零测，故唯一。保测情形下 $D$ 几乎前向不变，因而 $C$ 几乎不变。]

可数可均群具有左右 Følner 序列。沿 Følner 序列，Hilbert 空间中的保距作用满足平均遍历定理，平均收敛到固定子空间投影；与固定空间正交的向量，其 Koopman 相关沿 Følner 序列趋于零。

三元组 $(x_0,x_1,x_2)$ 称为三项 Erdős 进展，若任意给定 $x_1,x_2$ 的邻域以及有限集 $F$，总存在 $b in.not F$，使 $b$ 的平移分别把 $x_0$ 和 $x_1$ 送入这两个邻域。

#theorem[Furstenberg 对应与 Erdős 进展][设 $Gamma$ 为可数交换群，$A subset.eq Gamma$ 有正上 Banach 密度。则存在紧度量 $Gamma$-系统 $(X,mu)$、遍历不变概率测度与开闭集 $E$，使 $A$ 沿某 Følner 序列的相对密度等于 $mu(E)$。若 $[Gamma:2Gamma] < infinity$，则对任意遍历紧度量 $Gamma$-系统及正测度开闭集 $E_0$，存在三点 Erdős 进展。]

#proof[用上 Banach 密度沿一组 Følner 序列取极限测度，弱极限得到不变概率测度，再取遍历分量。Kronecker 因子上的二倍子群具有正 Haar 测度，故相对乘积的支撑落在可访问的平移对中；经连续因子映射回到原系统，得到所需三项进展。]

此外，精确性的覆盖判据与双边移位反例、Abramov 时间缩放、Pugh--Shub 遍历时刻、Bousch 的 Lipschitz 与 Hölder coboundary 引理、essential values 的闭子群结构、Halmos 度量下的完备性与 Rokhlin 塔，以及对称 Fock 空间上的弱混合判据，均由同一因子—谱—回复原理组织。

== 遍历动力系统的扩张、混合与回复结构

设 $(X,mu,T)$ 与 $(Y,nu,S)$ 为概率动力系统。若 $T$ 是 $X$ 上的可测双射，$S$ 可测，且存在可测满射 $pi:X-> Y$ 使 $pi(T(x))=S(pi(x))$，则称 $(X,T,pi)$ 为 $(Y,S)$ 的可测自然扩张；当 $T$ 保持 $mu$、$S$ 保持 $nu$ 且 $pi$ 将 $mu$ 推前为 $nu$ 时，称为保测自然扩张。对自映射 $S$，其逆极限由满足 $S(y_{n+1})=y_n$ 的序列 $(y_n)_{n>= 0}$ 组成，并配以坐标投影生成的 $sigma$-代数。

#theorem[逆极限自然扩张][若 $S$ 可测且满射，则逆极限连同左移双射构成自然扩张，且任意可测可逆覆盖都唯一地通过可测映射分解到该逆极限。进一步，若扩张测度有限，则扩张遍历当且仅当因子遍历；测度不有限时提升方向可能失效。]
#proof[逆向拉回 $sigma$-代数生成全空间；遍历性等价由不变集提升与有限测度的条件期望得到。]

称保测变换 $T$ 强混合，若对任意可测集 $A,B$，有 $mu(T^(-n)(A) inter B) -> mu(A) mu(B)$。

#theorem[强混合的 Koopman 判据][在有限测度空间上，保测变换 $T$ 强混合当且仅当对中心化函数 $u,v$，Koopman 算子满足 $lr(chevron.l U_T^n u, v chevron.r) -> 0$。该条件只需在 $L^2$ 的某个稠密子空间上成立；若某集合的线性张成稠密，则只需对其中元素验证。]
#proof[中心化函数正交于常数函数，稠密性与 Koopman 算子的等距性给出延拓。]

若保测变换的笛卡尔平方遍历，则称其为弱混合。

#theorem[乘积遍历性][若 $T$ 弱混合且 $S$ 遍历，则乘积变换 $T times S$ 遍历；反之，在有限测度下 $T$ 弱混合当且仅当 $T times T$ 遍历。由此，$T$ 的任意有限笛卡尔幂遍历都等价于其平方遍历。]
#proof[由乘积不变函数的条件期望及二阶相关判据得到。]

若连续变换有唯一不变概率测度，则称其唯一遍历。

#theorem[平均收敛判据][紧致度量空间上的连续变换唯一遍历，当且仅当每个连续函数的 Birkhoff 平均一致收敛到唯一不变测度的积分。对局部紧群在有限测度空间上的保测作用，沿缓增紧左 Følner 序列的 Følner 平均对每个可积函数几乎处处收敛到条件期望；作用遍历时极限为函数积分。]
#proof[前者由不变测度的紧致性；后者由弱型极大不等式和稠密函数类延拓。]

另一基本构造是斜乘积。设 $G$ 为可测交换群，$phi:X-> G$ 可测，令 $phi_n(x)=sum_(k=0)^(n-1) phi(T^k x)$，斜乘积为 $(x,g) |-> (T(x),g+phi(x))$。

#definition[本质值][元素 $a in G$ 称为 $phi$ 的本质值，若对每个正测度可测集 $A$ 及 $a$ 的每个邻域 $V$，存在 $n >= 1$ 使 $mu(A inter T^(-n)(A) inter lr(\{x in X | phi_n(x) in V\})) > 0$。]
#theorem[本质值判据与斜乘积回复][设 $T$ 是遍历保测自同构，$G$ 是第二可数局部紧交换群并配 Haar 测度。斜乘积遍历当且仅当 $phi$ 的本质值集等于 $G$。特别地，当 $G=bb(R)$ 且 $phi$ 可积时，该斜乘积关于乘积 Lebesgue 测度保守当且仅当 $integral_X phi dif mu = 0$；此时任意正测度集上均出现正时回复。]
#proof[本质值的平移不变性与遍历分解给出遍历性；保守性由零均值余循环的回复定理得到。]

在光滑系统方面，物理测度由其遍历吸引域具有正黎曼体积来刻画；二维可逆线性余循环在正、负 Lyapunov 指数分离时产生可测的稳定与不稳定方向分裂，且不变体积下的指数和等于对数行列式的积分。偏刚性序列则为稀疏时刻的渐近相关和余循环本质值提供判据。

== 遍历熵的尺度刻画与确定性局部极限定理

设 $(X,mu,T)$ 为保测概率系统。有限可测划分 $P$ 的前 $n$ 步动力学加细记作 $P_T^((n))$。
#definition[熵与尺度][置 $P_T^((n))$ 为 $P,T^(-1)P,dots,T^(-(n-1))P$ 的公共加细，并定义
$ H_mu(P)=sum_(A in P)-mu(A) ln mu(A), quad h_mu(T,P)=inf_(n>=1) 1/n H_mu(P_T^((n))), quad h_mu(T)=sup_P h_mu(T,P). $
这里 $h_mu(T) in [0,infinity]$ 即 Kolmogorov–Sinai 熵，条件熵为 $H_mu(P|Q)=H_mu(P,Q)-H_mu(Q)$。对可数可测划分，以有限截断的熵与动力学熵的上确界定义相应量；划分信息函数为 $I_mu(P)(x)=-ln mu(P(x))$。另一方面，令 $B_n(x,epsilon)$ 为满足 $d(T^j x,T^j y)<epsilon$（$0<=j<n$）的 Bowen 球，分别在 $epsilon -> 0$ 时对 $-ln mu(B_n(x,epsilon))\/n$ 取下极限、上极限再取上确界、下确界，得局部下熵与上熵。以半径 $epsilon$ 的 Bowen 球覆盖测度大于 $1-delta$ 的集合所需的最少中心数记作 $N_mu^delta(n,epsilon)$，其指数增长上极限给出 Katok 上尺度熵；开覆盖版本以动力学覆盖的有限子覆盖定义。]

#theorem[Shannon–McMillan–Breiman定理][若 $T$ 遍历，$P$ 为有限可测划分，则
$ lim_(n->infinity) 1/n I_mu(P_T^((n)))(x)=h_mu(T,P) $
对几乎处处 $x$ 成立，并在 $L^1(mu)$ 中成立。结论对有限 Shannon 熵的可数划分、有限权重的加权加细以及非遍历系统的条件信息极限同样成立；非遍历情形的极限等于关于不变 $sigma$ 代数的条件期望。]

特别地，Kolmogorov–Sinai 熵对可测共轭不变，满足 Abramov 幂律 $h_mu(T^k)=k h_mu(T)$；单边可测生成元的动力学熵等于系统熵，而单边伯努利移位的熵等于一个坐标的 Shannon 熵。熵在不变测度凸组合下为仿射，狄拉克测度的熵为零；可数划分的有限熵版本需用信息函数的最大函数估计控制尾部。

#theorem[局部熵与覆盖熵公式][在紧致度量 Borel 空间上，对连续遍历系统，Brin–Katok 局部下熵与上熵在 $mu$ 几乎处处相等并等于 $h_mu(T)$；非遍历时两者的积分分别给出熵的下界与上界，且点态几乎处处相等。Katok 尺度覆盖熵在 $epsilon -> 0^+$ 时趋于 $h_mu(T)$。对遍历可逆系统，Shapira 公式把开覆盖的指数下增长率识别为 Kolmogorov–Sinai 熵；非可逆情形由 Romagnoli 上覆盖熵及自然扩张上的同值公式处理。紧阿贝尔超度量群上的连续满同态则使测度熵、Bowen–Dinaburg 拓扑熵和 Bowen 球 Haar 测度衰减率三者一致。]

同一尺度语言还给出上度量平均维数的变分原理：对同胚成立 Gutman–Śpiewak 型公式，对任意连续映射成立 Shi–Katok 型下界与无条件上界；小直径划分熵的上确界控制尺度熵，而一般连续映射的反向上界仍为公开问题。

为陈述确定性极限定理，取
$ d_k=2^(k^2), quad p_k=cases(2^k & k "为偶数", 2^(k-1)+1 & k "为奇数"), quad alpha_k^2=1/(4k (ln(k+1))\/ln 2 p_k^2). $
#definition[Kosloff–Volný块序列][取值于 $\{-1,0,1\}$ 的可测序列 $(phi_k)_(k>=1)$ 称为块序列，若对每个 $k$，$phi_k$ 与相隔 $d_k$、$d_k+p_k$ 的平移块满足对称的三点边际分布律。其第 $k$ 项余边界及总观测量定义为
$ f_k(x)=sum_(j=0)^(p_k-1)(phi_k(T^j x)-phi_k(T^(j+d_k)x)), quad f(x)=sum_(k>=1) f_k(x). $
这些级数在 $L^2$ 中收敛，均值为零，且每个 $f_k$ 的支撑测度按 $p_k alpha_k^2$ 衰减。]

#theorem[确定性格点局部中心极限定理][设 $X$ 为可数可分概率空间，$T$ 为止周期可逆保测变换。则存在块序列使上述 $f$ 为平方可积、零均值的整值可观测函数，且其 Birkhoff 和 $S_n=sum_(i=0)^(n-1) f compose T^i$ 满足格点局部中心极限定理：
$ sup_(m in bb(Z)) abs(sqrt(n) mu(S_n=m) - 1/(sqrt(2 pi) sigma) e^(-m^2/(2 sigma^2 n))) -> 0, quad sigma^2=(ln 2)^2/2. $
等价地，重标度特征函数收敛到相应高斯特征函数，并在高频区一致可积。]

#proof[关键是把 Birkhoff 和按尺度窗口分解。不同尺度块的平方正交性与独立尺度上的特征函数因式分解给出主窗口的高斯极限及高频紧性；Alpern 多层塔的三段边界—内部复制实现所需块边际律；最后在整数格点上作 Fourier 反演，得到局部概率的统一渐近。]

每个遍历、可逆且无原子的概率变换自动满足止周期性，标准 Borel 空间也自动可数可分，故定理适用于这些常用情形。另一方面，Dieudonné 余可数概率空间上的平移表明可数可分性假设不能去掉。

== 度量回归、Rokhlin–Alpern 塔与斜积扩张

#definition[基因调控网络][
设 $iota$ 为指标集。一个基因调控网络由严格正的合成率 $kappa_i$、降解率 $gamma_i$、陡度 $lambda$、阈值 $theta_(i j)$ 以及有符号权重 $w_(i j)$ 组成；活动边满足 $|w_(i j)|=1$。称
$ cal(A)_i = lr(\{ j | w_(i j) > 0 \}), quad cal(R)_i = lr(\{ j | w_(i j) < 0 \}) $
为基因 $i$ 的激活集与抑制集。二者不交，并为全体调节子，故入度 $m_i = |cal(A)_i| + |cal(R)_i|$。配置 $x$ 称为基因 $i$ 的临界点，若 $x_j = theta_(i j)$ 对所有调节子 $j$ 成立；特别地，向量 $(theta_(i j))_j$ 是临界点。
]

激活与抑制的 logistic 调控函数定义为
$ f^+(x, theta, lambda) = frac(1, 1 + "exp"(-lambda (x - theta))), quad f^-(x, theta, lambda) = 1 - f^+(x, theta, lambda). $
它们严格介于 $0$ 与 $1$ 之间，在 $x=theta$ 处取 $1/2$，且
$ frac(dif f^+, dif x) = lambda f^+(1 - f^+), quad abs(frac(dif f^+, dif x)) <= frac(lambda, 4). $
阈值处斜率恰为 $lambda/4$；取 $lambda=r/theta$ 时，与 Hill 函数的半最大斜率相符。由激活与抑制集的乘积得到 $f_i^("prod")$，由 $S_i(x)=sum_j w_(i j)(x_j-theta_(i j))$ 得到加权函数 $f_i^("wgt")(x)=1/(1+"exp"(-lambda S_i(x)))$，二者分别给出调控向量场 $F_i=kappa_i f_i-gamma_i x_i$。递归布尔调控表达式按激活函数解释正文字，按补、乘积及德摩根形式解释其余联结；当状态位于各阈值的正确一侧时，连续评估与布尔赋值相符并严格落在 $(0,1)$。显式二基因网络表明这些条件可以同时满足。

设 $R subset bb(N)$。若对每个概率空间 $(X,mu)$、保测变换 $T$ 及正测可测集 $A$，存在 $n in R$，$n>0$，使 $mu(A inter T^(-n)A)>0$，则称 $R$ 为回归集。若对每个 $epsilon.alt.alt>0$ 都可使
$ mu(A inter T^(-n) A) > mu(A)^2 - epsilon.alt, $
则称 $R$ 为良好回归集。

#theorem[Khintchine 回归定理][
自然数集是良好回归集；若 $R subset bb(N)$ 具有正上自然密度，则其正差集 $R-R$ 中含有良好回归集。
]
#proof[
对固定 $A$ 作时间平均，遍历平均定理给出 $frac(1,N) sum_(n=0)^(N-1) mu(A inter T^(-n)A) -> mu(A)^2$，故偏差任意小的回归时刻必存在。对正上密度集，把这一平均用于密度控制下的平移差，即得差集中的良好回归时刻。
]

下面转向塔分解。设 $(X,mu)$ 为可数分离概率空间，$T$ 为保测自同构。若 $T$ 的周期点集为 $mu$-零集，则称 $T$ 非周期。高度 $h$ 的 $T$-塔以可测集 $B$ 为底，要求 $B,T B,dots,T^(h-1)B$ 两两不交；若一列塔的塔层两两不交且并覆盖几乎处处，便得到模零塔分解。可测模零划分指各块可测、互不交模零且并为全空间模零。

#lemma[Halmos 反碰撞引理][
设 $T$ 为可数分离测度空间上的可测变换，且相对于 $mu$ 非周期。对 $K >= 0$ 及正测可测集 $A$，存在正测可测 $S subset.eq A$，使 $S,T^(-1)S,dots,T^(-K)S$ 两两不交。
]
#proof[
按首次碰撞时间分层考察 $A$ 中的轨道段。非周期性排除某一碰撞层占据全部正测部分的情形；逐层删去与前面迭代相交的点，即得到所需 $S$。
]

#theorem[Rokhlin 塔引理][
设 $T$ 为可数分离概率空间上的非周期保测自同构。对每个 $N>=1$ 及 $epsilon.alt.alt>0$，存在可测底 $B$，使 $B,T B,dots,T^(N-1)B$ 两两不交且
$ mu(lr( union.big_(j=0)^(N-1) T^j B )) > 1 - epsilon.alt. $
]
#proof[
用反碰撞引理反复切出长度 $N$ 的轨道段，并以包含关系作 Zorn 穷竭取极大族。若余下部分有正测度，便可再切一段，矛盾。每次切下的测度按阶段控制，故余项小于给定误差。
]

对 $bb R$-流，非周期性指不同时刻发生轨道碰撞的点集为零测集。可数分离空间上的非周期有限保测 $bb R$-流自动无原子；每个正测不变集含可测截面 $S$ 及流管 $\{t dot.op x: 0<=t<delta, x in S\}subset.eq A$。连续版 Rokhlin 塔定理进一步断言：对任意高度 $L>0$ 与误差 $epsilon.alt.alt>0$，存在截面使 $[0,L)$ 的流段几乎填满空间，遗漏不超过 $epsilon.alt.alt$。

#theorem[Alpern 多重塔定理][
设 $(X,mu)$ 为可数分离有限测度空间，$T$ 为非周期保测可测自同构。则 $X$ 可模零分解为可数多个 $T$-塔。有限形式中，任取非空有限个正整数高度且其最大公因数为 $1$，并可预先指定各塔底集的测度比例，均存在相应的有限多重塔模零划分。
]
#proof[
有限情形先用 Frobenius 币定理把充分大的长度表为给定高度的非负整数组合，再用单纯形凸组合微调底集比例。可数情形逐阶段增加新塔，以等质量 Kakutani 柱切片分细有限阶段，并使旧底集的对称差误差按阶段可和；极限即给出模零划分。
]

最后讨论斜积。设 $(Omega,mu)$ 为标准概率空间，$M$ 为生成它的测度代数，$"Aut"(mu)$ 为自同构群。乘积嵌入为 $i_1([A])=[A times Omega]$、$i_2([B])=[Omega times B]$，且 $i_1([A])$ 与 $i_2([B])$ 的交对应矩形 $[A times B]$。给定 $S in "Aut"(mu)$，称 $R in "Aut"(mu times mu)$ 为 $S$ 的斜积扩张，若 $R i_1(a)=i_1(S a)$ 对所有 $a in M$。这些 $R$ 的全体记为 $"Ext"(S)$。固定第一坐标的垂直自同构构成子群；$"Ext"(S)$ 在该子群共轭下不变，并在弱拓扑中闭，标准情形下是 Polish 空间。

#theorem[纤维分解与余循环][
每个 $R in "Ext"(S)$ 几乎处处唯一地由底自同构 $S$ 和一个 Borel 可测的纤维映射 $tau:Omega->"Aut"(mu)$ 的斜积给出；若两个纤维映射给出同一 $R$，则它们几乎处处相等。令 $c_0(x)=1$、$c_(n+1)(x)=tau(s^n x)c_n(x)$，其中 $s$ 实现 $S$，则
$ c_(m+n)(x)=c_n(s^m x)c_m(x), $
且 $R^n$ 由 $c_n$ 给出。常值纤维映射给出直积扩张。
]
#proof[
在矩形类 $[A times B]$ 上考察 $R$，其第一坐标作用与 $S$ 一致，再由纤维测度代数的截面分解得到 $tau(x)$。矩形交的测度值决定测度代数元素，因而 $tau$ 几乎处处唯一。按定义迭代即得余循环关系。
]

二维单位环面上速度向量带无理斜率的线性流保持体积且非周期；圆周上的平移流则不是非周期。这正反两例说明非周期性假设不可省略。

== 群作用的遍历平均、次可加优化与 Pesin 理论

#definition[保测作用与点态平均][
设 $G$ 是可测加法幺半群，$(Omega,cal(F),P)$ 是概率空间，$gamma:G -> Omega -> Omega$ 是联合可测的保测加法作用。对测度 $nu$ 与 $f:Omega-> bb(R)$，记作用平均 $A_nu^gamma f(omega)=integral_G f(gamma_g omega)dif nu(g)$。若概率测度序列 $(nu_n)$ 使每个 $L^1$ 可观测函数沿轨道的平均几乎处处收敛，称其为点态平均序列；将点态收敛改为 $L^2$ 范数收敛，即得 $L^2$ 平均序列。对可测集序列以归一化限制测度作同样定义。
]

#theorem[Tempelman 点态遍历定理][
设 $G$ 交换，$(S_n)$ 是有限正测度的单测可测集序列，并满足差分加倍 $mu(S_n-S_n)<= C mu(S_n)$。若 $S_n$ 构成加法 Følner 序列，则相应平均序列对任意保测联合可测作用都是点态平均序列；进一步，被 $S_n$ 上常数倍 $M mu(S_n)^{-1}$ 控制的概率密度序列也点态平均。空间上，单调增长且包含半径趋于无穷的球的凸体、其整数格点限制、位似扩张，以及支于此类凸体上的凹概率密度，均满足上述条件。
]
#proof[
核心是弱型极大不等式。对截断平均作有限贪心 Vitali 覆盖，由差分加倍把覆盖测度控制为 $C$ 倍；再利用反演不变性与 Calderón 转移，把群上的估计搬到任意保测作用，得到常数为 $C^2$ 的弱型 $(1,1)$ 估计。最后用 Banach 原理把 $L^1$ 稠密集上的点态收敛提升到全体 $L^1$ 函数；支配条件使加权密度可直接由该极大估计与 $L^1$ 逼近处理。欧氏与格点情形所需的加倍常数由凸体的差集体积界给出，子图提升则给出凹密度的平移连续模。
]

下面考察单个保测变换。给定权 $w:bb(R)-> bb(R)$，令 $W_N(w)=sum_(n=0)^(N-1) w(n/N)$，并定义 $N$ 阶加权 Birkhoff 平均为 $W_N(w)^(-1)sum_(n=0)^(N-1)w(n/N)g(T^n x)$。若 $w$ 在 $[0,1]$ 上 $C^infinity$、非负、积分为 $1$，且端点处各阶导数均为 $0$，则称 $w$ 为平滑凸起权。

#theorem[加权 Birkhoff 遍历定理][
设 $T$ 是概率空间 $(Omega,cal(F),mu)$ 上的遍历保测变换，$g:Omega-> E$ 是取值于 Banach 空间的可积可观测函数。若 $w$ 在 $[0,1]$ 上 $C^1$ 且 $w(0)=w(1)=0$，则加权 Birkhoff 平均几乎处处收敛到 $integral_Omega g dif mu$。特别地，所有平滑凸起权均满足；例如归一化指数凸起 $x|-> exp(-(x(1-x))^(-1))$。
]
证明由确定性 Abel–Cesàro 转移给出：先对无权 Birkhoff 平均作分部求和，端点消失消去边界项，再应用遍历定理。

另一主题是次可加遍历优化。设 $(X,T)$ 是紧度量 Borel 空间，序列 $f_n:X-> bb(R)union lr(\{-infinity\})$ 称为次可加的，若 $f_(m+n)(x)<= f_m(T^n x)+f_n(x)$ 对所有 $m,n>=1$ 与 $x$ 成立。对 $T$-不变概率测度 $mu$，定义次可加极限 $L(mu)=op("inf")_(n>=1)n^(-1)integral f_n dif mu$ 与最大遍历平均 $beta(Lambda)=op("sup")_(mu in Lambda)L(mu)$。

#theorem[极小极大与极端点原理][
若 $f_n$ 上半连续且次可加，则 $mu|-> L(mu)$ 弱星上半连续，并在不变测度的凸组合上仿射。对任意非空紧集 $Lambda$，有
$ beta(Lambda)=op("inf")_(n>=1)n^(-1)op("sup")_(mu in Lambda)integral f_n dif mu . $
此外，最大化测度集非空、紧、凸；其弱星像的极端点恰为遍历最大化测度。因此当 $X$ 非空紧时，连续 $T$ 与次可加上半连续序列总存在遍历最大化概率测度。
]
证明由 Fekete 收敛、上半连续积分的弱星上半连续性及 Choquet 极端点论证得到；逼近极值的单步最大化测度之聚点即为次可加最大化测度。

最后考虑紧无边 Riemann 流形 $M$。对连续线性映射 $L$，记 $m(L)=op("inf")_(norm(v)=1)norm(L v)$。对光滑自映射 $f$，定义
$ chi_1(x)=op("limsup")_(n-> infinity)n^(-1)log norm(D f^n(x)),quad chi_2(x)=op("liminf")_(n-> infinity)n^(-1)log m(D f^n(x)). $
二维曲面上，以 $D f^n(x)$ 的奇异值增长定义正 Lyapunov 指数和。若 $f$ 为 $C^(1+epsilon)$ 且局部图卡一致双 Lipschitz，则归一化 Riemann 体积具有局部一致加倍性；平坦环面的 Haar 体积即这种归一化体积。

#theorem[曲面 Lyapunov 指数与 Pesin 公式][
二维紧无边 Riemann 曲面上，上 Lyapunov 指数由 $chi_1$ 给出，下指数由 $chi_2$ 给出，正指数和恒非负；恒等映射的正指数和为零。非一致双曲性要求几乎处处存在非零切向量，使正、负向指数分离。单位平坦二维环面上，恒等映射满足 Pesin 熵公式；但存在满足光滑性、局部微分同胚性与保体积性的光滑平移却不满足相应非一致双曲假设，表明假设不可省略。圆周的任意旋转都不是 Bernoulli 系统；无理旋转全遍历，却既不弱混合也不 Bernoulli。
]

== 不动点的拓扑指标与全局动力学

不动点的研究有两条相互支撑的主线：一条是由边界行为决定的拓扑指标，另一条是迭代轨道的渐近分析。以下先在实赋范空间上给出度的公理化描述，再把指标延拓到非紧情形，并讨论线性化与单调系统中的应用。

#definition[可容许三元组与 Brouwer 度][设 $E$ 为实赋范空间，$U subset E$ 为有界开集，$f:E -> E$ 在 $U$ 的闭包上连续，且 $p$ 不在 $f$ 于 $U$ 边界上的像中。称 $(f,U,p)$ 可容许。一个取整数值的函数 $d$ 称为 Brouwer 度，若它在可容许三元组上满足归一化、切除、有限可加、边界确定与同伦不变；当 $p=0$ 时，$i(f,U)=d("id"-f,U,0)$ 称为不动点指数。]

#theorem[存在性与稳定性][若 $(f,U,p)$ 可容许且 $d(f,U,p) != 0$，则方程 $f(x)=p$ 在 $U$ 内有解。度由边界值确定，并在切除、有限可加与同伦下不变；在边界扰动下，若 $norm(g(x)-f(x)) < norm(f(x)-p)$ 对边界上所有 $x$ 成立，则 $d(g,U,p)=d(f,U,p)$。不动点指数满足相应的局部化、有限可加和同伦不变性。]

#definition[Kuratowski 非紧测度与凝聚映射][在伪度量空间中，有界集 $S$ 的非紧测度 $alpha(S)$ 是使 $S$ 可被有限个直径不超过 $d$ 的集合覆盖的 $d >= 0$ 的下确界。映射 $T$ 称为凝聚映射，若它把有界集映为有界集，且当 $alpha(S)>0$ 时 $alpha(T(S)) < alpha(S)$。]

#theorem[非紧延拓][在 Banach 空间中，闭有界凸集上的连续凝聚自映射必有不动点；这是 Mönch 定理推出 Sadovskii 定理的形式。更一般地，Leray–Schauder 指数对紧可容许同伦不变，紧可容许映射的指数非零时存在不动点。]

#theorem[Ostrowski 局部线性收敛][设 $F$ 在不动点 $a$ 处 Fréchet 可导，导数为 $L$。若存在 $N >= 1$ 和 $0 <= r_1 < 1$ 使 $norm(L^N) <= r_1^N$，则对任意 $r > r_1$，存在 $a$ 的邻域和常数 $C >= 1$，使迭代满足 $norm(F^j(x)-a) <= C r^j norm(x-a)$。在复 Banach 空间中，条件可改为谱半径 $rho(L)<1$；在实欧氏空间中按复化谱半径表述。谱半径等于 $1$ 时，线性化不能保证吸引。]

#theorem[单调盒收敛与 Dancer–Hess 二分][设 $T$ 在紧坐标盒上连续、保坐标序并把盒映入自身；若盒内不动点至多一个，则每条轨道收敛到该不动点。进一步，在由坐标符号决定的广义象限序所给出的序区间上，若连续保序映射固定两端且区间内无其他不动点，则相应的吸引域二分成立；平面合作与竞争系统、以及用矩形坐标写出的情形均是其特例。]

#example[二次 Jury 判据与两类反例][平面映射在不动点处的线性化由特征多项式 $F(lambda)=lambda^2+B lambda+C$ 决定。当 $F(1)>0$ 时，两特征根均在单位圆内当且仅当 $F(-1)>0$ 且 $C<1$；$F(1)<0$ 时一根在圆内、一根在圆外；$F(1)=0$ 给出根 $1$ 与 $C$，而 $C=1$ 可给出单位圆上的共轭根。另一方面，单位正方形上的 $W(x,y)=(x^2,y^2)$ 连续合作且有两个不动点，说明唯一性假设不可去；$W(x,y)=(1-x,1-y)$ 非合作而只有一个不动点，说明单调性假设不可去。]

此外，乘积分解与块置换、等变 Burnside 环值度、多值 Schirmer 指数和 Nielsen 数、Dold 同余以及有限布尔网络的更新日程，分别把上述存在性与指标原则推广到乘积空间、对称空间、多值映射和组合有限系统。

== 连续流的链传递、输运与局部化

设 $X$ 为度量空间，$phi: bb(R) times X -> X$ 为连续流；半流仅要求时间属于 $[0, infinity)$。

#definition[链传递性][设 $K subset X$。若有限点列 $x_0, dots, x_n in K$ 与时间 $t_i >= T$ 满足 $d(phi_(t_i)(x_i), x_(i+1)) < epsilon$，称其为 $K$ 中的 $(epsilon, T)$-伪轨道。若对任意 $epsilon, T > 0$，$x, y in K$ 之间均存在从 $x$ 到 $y$ 的此类伪轨道，称 $y$ 由 $x$ 链可达；若 $K$ 中任意两点均互相链可达，称 $K$ 关于 $phi$ 链传递。]

链可达具有传递性，并对 $K$ 的扩大保持单调；伪轨道的拼接与周期重复亦保持链可达性。这些性质是后续判别准则的直接工具。

#theorem[Conley 极限集定理][设 $C$ 紧且包含点 $x$ 的正轨道，$phi$ 在 $[0, infinity) times C$ 上连续。则 $omega$-极限集 $omega_phi (x)$ 非空、前向不变并且链传递。对连续流，该极限集还是严格不变的。]

#proof[对任意给定的误差，把逼近时间长度的跳跃点移至充分大的时刻，再沿紧性抽取收敛子列；联合连续性与流的半群性质保证所得极限点可按任意慢时间相互追逐。]

进一步，紧链传递集的乘积仍链传递；若链传递集与捕集区域相交，则它必包含于该区域，因而不能横跨吸引子的吸引域。这一判别把链传递性与吸引子、稳定集和排斥集联系起来。

定性理论中，平衡点、周期点与临界元素分别由静止、正回归时间及两者之并刻画；$alpha$-极限集、$omega$-极限集均包含于非游荡集，而流等价在严格递增的时间重参数化下保持周期点、临界元素、极限集与稳定集。

#theorem[Birkhoff 极小集存在定理][任一紧致、非空且不变的子集，必包含一个关于流的极小集；这里极小集指闭、非空、不变且不含真闭非空不变子集的集合。在 Hausdorff 空间中，极小集两两不交，周期轨道也是极小集。]

相反地，全局回波状态性质要求任意两条轨道在 $t -> infinity$ 时距离趋于 $0$；在非空紧度量空间上，具有此性质的连续流必有唯一平衡点。吸引集若其吸引域闭包不含平衡点，称为隐藏吸引子，否则称为自激吸引子；二者构成吸引集的二分。

在紧无边黎曼流形上，$dim M = d$ 的覆盖数至多为 $C r^(-d)$，$C^1$ 流的微分与轨道距离均受 $exp(L abs(t))$ 控制，速度函数全局 Lipschitz。流映射的黎曼雅可比 $J(t,x)$ 满足 $partial_t J = J op("div") v$。

#theorem[Liouville–Reynolds 输运定理][设 $v$ 为无边黎曼流形上的 $C^1$ 向量场，$phi_t$ 为其流，$D$ 可测且闭包紧，$h$ 为 $C^1$ 函数。只要输运有定义，
$ frac(d, dif t) integral_(phi_t (D)) h dif upright("vol") = integral_(phi_t (D)) (cal(L)_v h + h op("div") v) dif upright("vol") . $
若 $cal(L)_v h + h op("div") v = 0$，则积分沿流守恒。]

对正则点，向量场与其正交超平面配合指数映射给出重标度流盒。

#theorem[一致重标度流盒定理][设 $M$ 为紧无边光滑黎曼流形，$X$ 为 $C^1$ 向量场。则存在统一半径 $r_0 > 0$，使得在每个满足 $X(x) != 0$ 的点 $x$，重标度流盒映射把由法向超平面与沿 $X(x)$ 的线段组成的半径 $r_0$ 邻域 $C^1$ 微分同胚地映入 $x$ 的一个邻域，且在两侧保持轨道的方向。]

超平面 Poincaré 截面闭且凸；横截穿越具有严格符号变化。对紧集中的 Lipschitz 轨道沿趋于无穷的平移序列抽取极限，可得保留自治方程、导数与 LaSalle 零耗散恒常性的极限轨道。$C^k$ 子流形的切空间由局部曲线速度张成，其维数为 $d$；图 $Gamma(h)$ 在向量场 $(v_1, v_2)$ 下不变当且仅当 $v_2 (x, h(x)) = dif h_x (v_1 (x, h(x)))$。紧连通一维 $C^1$ 子流形均微分同胚于圆周。

离散平均理论考察 $x_(k+1) = x_k + epsilon f(k, x_k, epsilon)$ 及其平均方程。在一致 Lipschitz、移动平均收敛条件下，有限时间轨道偏差为 $O(epsilon)$；若平均流局部指数稳定，则偏差在无限时间上一致成立，周期零均值情形给出线性 $O(epsilon)$。但若部分和增长而无界，例如 $f(k,x) = (k+1)^(-1\/2)$，则线性收敛可失效。

慢流形理论以分裂 $Q = op("id") - iota compose Pi$ 和快速谱隙为基础。切触残差 $cal(R)_F (Phi, g) = F(Phi(u,p), p) - partial_u Phi(u,p) g(u,p)$；同调方程 $iota g' - L_u Phi' = r$ 在谱隙下具有唯一的快速修正。由此得到参数化不变慢流形的横向指数吸引性、反向时间误差估计及其对慢约化场的控制。

双曲谱方面，复化特征多项式的根给出谱；右、左半平面根数之和在无虚轴谱时等于维数，且双曲奇点在小扰动下保持双曲性与谱计数。若线性化具有正实部特征值，则局部稳定图与全局吸引域关于 Haar 测度为零，平衡点 Lyapunov 不稳定。鞍结幽灵由动能迟缓量 $Q_rho (x) = frac(1,2) norm(f(x,rho))^2$ 的严格极小点刻画；临界参数处幽灵消失，这解释了穿越临界值的滞留现象。

最后，Lorenz–96 系统 $V_F (x)_i = (x_(i+1) - x_(i-2)) x_(i-1) - x_i + F$ 的对流项与 $x$ 正交，故动能满足 $frac(d, dif t) E = -2E + F sum_i x_i$，在球面 $sum_i x_i^2 = n F^2$ 外动能严格下降；其雅可比矩阵仅含四点模板，四阶 Runge–Kutta 单步的依赖域恰为四步模板邻域。

== 连续流的鲍文压、自治可积性与完备李雅普诺夫函数

设 $phi^t$ 为度量空间 $X$ 上的连续流，$Phi:X->bb(R)$ 为观测量。定义 Birkhoff 积分 $Phi^T(v)=integral_0^T Phi(phi^t v) dif t$、鲍文伪度量
$ d_T(v,w)=op("sup")_(0<=t<=max(T,0)) d(phi^t v,phi^t w) $
与球 $B_T(v,epsilon)=lr(\{w | d_T(v,w)<epsilon\})$。连续流下这些球均为开集；若 $2epsilon<=d_T(v_1,v_2)$，则对应球不交。称 $E$ 为 $(T,delta)$-分离，若不同点的 $d_T$ 距离不小于 $delta$；称 $F$ 张成 $Lambda$，若 $Lambda subset.eq union.big_(w in F) B_T(w,epsilon)$。紧集上对任意 $T$ 与 $epsilon>0$，可同时取到有限的分离集与张成集。

#definition[鲍文压][对有限 $(T,delta)$-分离集 $E$ 令 $Z_T(Phi,E)=sum_(v in E) e^(Phi^T(v))$，并令 $N(Phi,Lambda,T,delta)$ 为含于 $Lambda$ 的有限分离集上 $Z_T$ 的上确界。尺度 $delta$ 的压与总压为
$ P_("top")(phi,Lambda,Phi,delta)=op("inf")_(T_0>0) op("sup")_(T>=T_0) frac(1,T) log N(Phi,Lambda,T,delta), $
$ P_("top")(phi,Lambda,Phi)=op("sup")_(delta>0) P_("top")(phi,Lambda,Phi,delta). $]

若 $Lambda$ 前向不变且具有尺度 $epsilon$、指数 $lambda>0$ 的双侧双曲轨道夹逼，即 $d_T(v,w)<epsilon$ 时轨道偏差按 $e^(-lambda t)$ 与 $e^(-lambda(T-t))$ 两端控制，则任一沿轨道连续且具正指数赫尔德性的观测量都是鲍文势：存在 $epsilon_0,K>0$，使 $d_T(v,w)<epsilon_0$ 蕴含 $abs(Phi^T(v)-Phi^T(w))<=K$。

#theorem[双曲夹逼准则][设 $Lambda$ 前向不变且具有双侧双曲轨道夹逼，则沿轨道连续的赫尔德观测量均为连续时间鲍文势。该性质对有界流上同调 $psi^T(v)-Phi^T(v)=eta(phi^T v)-eta(v)$、数乘、取负与在轨道连续条件下的加法封闭，其中 $eta$ 在 $Lambda$ 上有界。]

转向自治常微分方程。设 $E$ 为有限维实赋范空间，$F:E->E$。称 $H$ 为开集 $Omega$ 上的 $C^k$ 第一积分，若 $H$ 局部非常值且 $D H(x)(F(x))=0$；有限族 $H_j$ 功能独立，若其导数在某个全测度开集上线性无关。若存在 $d-1$（$d=op("dim") E$）个功能独立的 $C^k$ 第一积分，则称 $F$ 为 $C^k$ 完全可积。若 $Phi$ 把每个非空开集的像映入内部非空的集合，则称其保持维数。

#theorem[整流与拉回][在有限维实赋范空间中，若 $1<=n$（包括有限阶、光滑与实解析阶），且 $C^n$ 向量场 $w$ 在 $a$ 附近非零，则存在把 $w$ 局部化为常向量场的开部分同胚；由此得到 $d-1$ 个功能独立的局部 $C^n$ 第一积分。进一步，对
$ F(x)=R(x) op("adj")(D Phi(x)) G(Phi(x)), $
链式法则与伴随矩阵恒等式给出 $I(Phi(x))$ 为 $F$ 的第一积分；当 $Phi$ 保持维数且实解析，或 $D Phi$ 在某全测度开集上非退化时，功能独立性与完全可积性沿拉回保持。]

在开集 $U$ 上，以连续正规范 $epsilon$ 连接的局部链要求各顶点在 $U$ 内、沿局部流等待至少 $T$ 后跳距小于 $epsilon$。若对任意 $T>0$ 与连续 $epsilon>0$ 均存在闭链，则称该点为链回归点，记其集合为 $cal(R)_X$；链等价生成链传递分支。完备 $C^l$ 李雅普诺夫函数 $tau$ 满足轨道导数不大于零、梯度非零处严格小于零、在 $U without cal(R)_X$ 上沿正流严格下降，且 $tau(cal(R)_X)$ 无处稠密；同一链传递分支恰由 $tau$ 在其上的同值水平集刻画。

#theorem[光滑完备李雅普诺夫函数][设 $E$ 为有限维实内积空间，$X$ 是开集 $U subset.eq E$ 上完备的 $C^1$ 向量场。则存在 $U$ 上的光滑完备李雅普诺夫函数；该存在性在线性等距共轭下不变。任意可能不完备的 $C^1$ 场经有界正因子重新参数化后仍保持链回归、链等价与完备李雅普诺夫函数；利用光滑恰当穷竭还可找到光滑完备正缩放。作为刚性对照，平面偶极场 $(y^2-x^2,-2x y)$ 在 $(-1,0)$ 于时刻 $1$ 爆破，因而不存在完备 $C^1$ 李雅普诺夫函数。]

最后考察长时间平均。令 $Phi$ 连续，定义轨道平均 $op("limsup")_(T->infinity) frac(1,T) integral_0^T Phi(x(t)) dif t$，并记 $L_f V=D V(f)$。

#theorem[强极小极大对偶][设 $B$ 是有限维实赋范空间中的非空紧前向不变集。轨迹上的最大长时间平均满足
$ op("sup")_(x in B) op("limsup")_(T->infinity) frac(1,T) integral_0^T Phi(phi^t x) dif t = op("inf")_(V in C^1) op("sup")_(x in B) lr((Phi(x)+L_f V(x))) = op("sup")_(mu in cal(M)_"inv"(B)) integral_B Phi dif mu, $
其中最后一个上确界取遍 $B$ 上的不变概率测度。对 $C^1$ 函数 $V$，加 $L_f V$ 不改变长期平均；概率测度为不变测度当且仅当一切 $C^1$ 函数的 $L_f V$ 对其积分为零。]

对多项式向量场 $p$ 与多项式 $V$，形式李导数 $cal(L)_p V=sum_i p_i partial_i V$ 的赋值恰沿向量场方向的导数。平方和证书以
$ U-Phi-cal(L)_p V+S h $
为平方和来证明 $h=0$ 上的上界；一般半代数约束则加入相应乘子多项式，并限制各多项式次数。

#theorem[平方和证书][平方和 $cal(S)$-程序证书推出逐点上界，并进而推出有限时间积分界与渐近长期平均界。在坐标盒约束下，普蒂纳尔阿基米德性质给出证书的有限次数完备性；固定次数下可行界对构成凸集，最优界随次数单调改善。圆周上取 $Phi=X_0^2$ 时，零次辅助多项式所得界至少为 $1$，而二次证书可取到 $1/2$，显示次数层级的严格间隙。]

== 动力系统中的共识、同步、Darboux 可积性与耗散性

#definition[构型直径与时空直径][设 $z_i(t) in E$，其中 $i$ 遍历有限非空智能体集 $I$。构型直径为
$ D_z(t) = op("max")_(i,j in I) norm(z_i(t) - z_j(t)). $
若 $D_z(t) -> 0$，则称轨迹趋于共识。对延迟 $tau >= 0$，在第 $n$ 个窗口 $[n tau - tau, n tau]$ 上定义时空直径
$ D_z^((n)) = op("max")_(i,j in I) op("sup")_(s,t in [n tau - tau, n tau]) norm(z_i(s) - z_j(t)). $
方向 $v$ 的窗口投影上下界分别记为 $M_v(T)$ 和 $m_v(T)$。]

#theorem[方向束缚与窗口单调性][沿延迟凸平均轨迹（每个状态是其允许时滞窗口内状态的凸组合），若 $T >= T_0$、$tau >= 0$，则对任意方向 $v$ 和 $t >= T - tau$，
$ m_v(T) <= chevron.l z_i(t), v chevron.r <= M_v(T). $
特别地，对起始于 $T_0 = 0$ 的轨迹，窗口直径 $D_z^((n))$ 关于 $n$ 非增，且对所有 $t >= n tau - tau$ 有 $D_z(t) <= D_z^((n))$。]

#proof[关键在于每一时刻的状态都是前一窗口内状态的凸组合，故沿固定方向的投影最大值不增、最小值不减；逐窗迭代即得方向束缚。对所有单位方向取上确界，投影散布便控制任意两点的距离，从而得到构型直径与时空直径的比较，并推出窗口直径的单调性。]

图上的相配置若所有顶点相位相同则称同步。称一个圆相位配置集中于开半圆，若其相位可提升到长度小于半周的实区间；在 $bb(Z)_kappa$ 中则要求落在长度 $2d < kappa$ 的弧内。这种集中性在一步更新下保持，是离散与连续相位系统的共同同步机制。

#proposition[萤火虫自动机的有限时间同步][设 $G$ 为有限连通图，颜色数 $kappa >= 3$。若某时刻 $t_0$ 的配置位于长 $2d < kappa$ 的离散开半圆内，则从 $t_0 + kappa (|V| - 1)d$ 起所有配置同步；若轨迹最终进入这样的半圆，则最终同步。]

#proof[取整数相位提升，使初始提升的跨度至多 $d$。跨度不超过闪烁阈值时，最小值每步至少前进一步，而最大值每步至多增加一；以总提升高度为势函数，每 $kappa$ 步跨度至少下降一，故上述步数内达到零跨度。零跨度即所有顶点同色，此后同步性显然保持。]

圆周图上长度被 $kappa + 1$ 整除的行波永不同步，说明进入半圆的条件不可删去。连续型 Kuramoto 网络在旋转坐标下具有同样的半圆同步机制；对全连接时滞振子，同步态满足锁频方程 $Omega = omega + K f(-Omega tau)$，其谱稳定性由除整体相位模态外的特征根均位于左半平面来判定。

在交换环上考虑多项式向量场 $chi = (chi_i)$，令 $D_chi = sum_i chi_i partial_i$。若 $D_chi f = K f$，称 $f$ 为 Darboux 多项式、$K$ 为余因子；非零非常数者定义不变代数超曲面。对多项式 $m$ 元组 $v$，其 extactic 多项式为
$ E_chi(v) = op("det") (D_chi^(i-1) v_j)_(i,j=1)^m. $

#theorem[Extactic 整除性][设 $K$ 为域，$b$ 是有限维子空间 $W subset K[sigma]$ 的一组基。若 $0 != f in W$ 具有余因子，则 $f$ 整除 $E_chi(b)$。]

#proof[将 $f$ 写成 $b$ 的线性组合并逐次求导。由于 $f divides D_chi f$，归纳可得 $f divides D_chi^i f$；对组合系数应用行列式消元，即知 $f$ 整除由各阶导数组成的行列式。]

若 $f,g$ 的余因子分别为 $p K,q K$，且 $f^q / g^p$ 在 $g != 0$ 上非恒定，则它是 Darboux 有理首次积分；由 Schwarz 交换子恒等式，共同首次积分也沿 Lie 括号保持。进一步，若 $C^1$ 向量场 $v$ 与 $C^1$ 函数 $F$ 满足 $d F_x(v(x)) = K(x) F(x)$ 且零集紧，则从零集出发的轨线不离开零集，从而在零集上诱导唯一全局流，并给出其周期轨道与稳定性。

设 $B$ 为状态--外部行为，$w |-> s(w)$ 为供给率。若函数 $S$ 沿每条轨迹满足
$ S(x(t_2)) - S(x(t_1)) <= integral_(t_1)^(t_2) s(w(t)) dif t, $
则称为存储函数；存在非负存储函数时称行为对 $s$ 耗散。

#definition[可用存储][设 $B$ 与 $s$ 如上。在状态 $x$ 处的可用存储为
$ S_a(x) = op("sup") lr(\{ -integral_0^T s(w(t)) dif t : (xi, w) in B, xi(0) = x, T >= 0 \}), $
取值于扩展非负实数；有限时取其通常实值。]

#theorem[可用存储的最小性][对具有平移与拼接性质的平稳状态行为 $B$，若供给率局部可积且 $S_a(x)$ 对每个状态 $x$ 有限，则 $S_a$ 是存储函数，且 $B$ 耗散当且仅当 $S_a$ 处处有限。此外任何非负存储函数 $S$ 都满足 $S_a(x) <= S(x)$。]

#proof[从 $x$ 到 $y = x(T)$ 的一段轨迹与任一从 $y$ 出发的轨迹可拼接，提取能量具有可加性；对后者取上确界得 $S_a(x) >= -integral_0^T s(w(t)) dif t + S_a(y)$，移项即为存储不等式。任何非负存储函数在 $y$ 处至少为零，故同一拼接论证给出 $S_a <= S$；驻留与拼接性质保证仅在 $S_a$ 处处有限时可由它构造全局非负存储函数。]

当端口输入输出取值实内积空间时，取 $s(u,y) = chevron.l y, u chevron.r$ 即得无源、无损及循环无源。并联互连共享输入并相加输出，其存储函数为两者之和，故保持无源性与无损无源性。平面鞍点行为循环无损却不存在非负存储函数，表明循环耗散弱于耗散。

== 法向双曲平衡流形与 Fenichel 持久性

本节讨论有限维实空间中的法向双曲平衡子流形及其在 $C^1$ 小扰动下的持久性。基本现象是：这类子流形在扰动后未必继续由平衡点组成，却仍产生与其 $C^1$ 接近的慢流形，其内部动力学沿扰动方向演化。

#definition[法向双曲平衡子流形][
设 $E$ 为有限维实赋范空间，$U subset.eq E$ 为开集，$F$ 为 $U$ 到 $E$ 的 $C^1$ 映射。若 $M subset.eq U$ 是 $d$ 维 $C^1$ 子流形，在 $M$ 上 $F=0$，且对每点 $x in M$ 存在 $op("D")F(x)$-不变补空间 $N_x$，使 $E$ 为 $T_x M$ 与 $N_x$ 的直和，并且 $op("D")F(x)$ 在 $N_x$ 上的复化谱避开虚轴，则称 $M$ 为法向双曲平衡子流形。若过每点 $x in M$ 存在对所有时间有定义且轨迹留在 $M$ 中的积分曲线，则称 $M$ 流不变。
]

这里 $F'$ 在紧集 $Lambda$ 上 $C^1$ 接近 $F$，是指二者在 $Lambda$ 上的函数值之差与一阶导数之差均一致地小。

#theorem[Fenichel 局部持久性定理][
设 $Omega subset.eq E$ 为开集，$F$ 为 $Omega$ 上的 $C^r$ 向量场，$r >= 1$，$Lambda subset.eq Omega$ 为紧集。设 $M_0 subset.eq op("int")(Lambda)$ 是紧致 $d$ 维 $C^r$ 法向双曲平衡子流形，允许带边界。对每个在 $Lambda$ 上与 $F$ 充分 $C^1$ 接近的 $C^r$ 扰动 $F'$，存在同样允许带边界的紧致 $C^r$ 子流形 $M' subset.eq Omega$，它在 $F'$ 下局部流不变，与 $M_0$ 在 $C^1$ 意义下接近，并由一个在 $C^1$ 中接近恒等的子流形微分同胚与 $M_0$ 相联系；沿 $F'$ 的正向轨道可在给定邻域内保持接近 $M'$。扰动足够小的阈值只依赖于 $F$、$M_0$ 与所取邻域。
]

#proof[
先沿 $M_0$ 构造中心、稳定与不稳定谱分解，并在管状邻域中截断向量场；截断流在紧致管状区域上全局 Lipschitz。以中心-稳定投影和垂直线性模型为基准定义图变换，其压缩性来自一阶变分的一致估计；固定点经逐阶微分递推得到 $C^r$ 正则性，成为中心-稳定图。对时间反向向量场重复此构造得到中心-不稳定图，两图横截相交即为局部流不变的 $M'$。带边界情形由把构造限制在相应的带边管状区域并沿边界延拓轨道得到。
]

#corollary[特例与稳定性][
当 $Omega=E$ 时得到全局形式。对线性扰动 $F_0+epsilon G$，只要 $abs(epsilon)$ 充分小，就存在相应的 $C^r$ 持久流形；对在 $C^1(Lambda)$ 中一致收敛的一参数族 $F_epsilon -> F_0$，同样得到相应的局部流不变流形与正向轨道约束。特别地，当 $d=0$ 时，结论化为双曲平衡点的局部唯一持久性。
]

#example[锐性与平面例][
法向双曲性不能省略：对一维系统 $F(x)=x^2$，原点虽是平衡点，却无所需法向分裂；任意小的 $C^1$ 扰动即可改变原点附近平衡点的个数。仅有 $C^0$ 接近也不够：对 $F(x)=-x$，在紧区间上任意小的 $C^infinity$ 扰动即可产生额外平衡点。邻域条件中的内部包含关系同样不可随意减弱，否则 $C^1$ 接近不能控制 $M_0$ 附近的向量场。正例由快慢场 $F(s,p)=(-(c+p+s)s,0)$（其中 $c in bb(R)$）给出，它沿 $M=lr(\{0\} times (-c,infinity))$ 法向双曲；而 $F(x,y)=(x^2,0)$ 沿纵轴的雅可比处处为零，故不满足法向双曲性。
]

== 等时平均、Kuramoto 同步与平面极限环

设 $E$ 为实 Banach 空间，$T>0$，$x_0$ 是方程 $x'=F_0(t,x)$ 的 $T$-周期参考解，$A(t)=D_x F_0(t,x_0(t))$。沿 $x_0$ 的变分传播子 $cal(M)(t)$ 满足 $cal(M)'=A(t)cal(M)$ 与 $cal(M)(0)=I$。

#definition[等时变分传播子与 Malkin 映射][
记 $cal(D)=I-cal(M)(T)^(-1)$ 为单值缺陷。受扰场取双侧 $C^2$ 形式
$ F(t,x,epsilon)=F_0(t,x)+epsilon F_1(t,x)+epsilon^2 F_2(t,x,abs(epsilon)), $
其中二次余项经对称延拓。全维 Malkin 映射定义为
$ cal(F)(z)=integral_0^T cal(M)_z(t)^(-1) F_1(t,x_0(z,t)) dif t. $
当 $E=E_1 times E_2$ 时，记 $Delta:E_2 -> E_2$ 为 $cal(D)$ 的右下块，并相应取 $cal(F)$ 的第一分量。
]

#theorem[Malkin 等时平均分岔][
设未扰动方程有以 $T$ 为公共周期的等时解族 $x_0(z,t)$，且扰动在 $epsilon=0$ 两侧为 $C^2$。若单值缺陷的上右块消失而右下块 $Delta$ 可逆，则 $cal(F)$ 的零点给出受扰系统 $T$-周期轨道的分岔；非退化零点附近存在唯一的周期解族。自治情形中，时间平移使切向变分退化，而等时性把这种退化化为速度方向的一阶零化。
]

#proof[
把闭轨条件写成返回映射的不动点方程 $P(z,epsilon)=z$。单位区间上的 Volterra–Picard 算子 $I-K_A$ 由变常数公式可逆，对 $C^2$ 残差应用隐函数定理得到 $P$ 与局部参数流。再对沿 $epsilon=0$ 消失的余项使用 Hadamard 除斜率积分
$ G(p,epsilon)=integral_0^1 partial_epsilon R(p,tau epsilon) dif tau, $
即可把零点方程降为一阶；其投影正是 $cal(F)=0$。
]

离散返回映射一侧，严格 Lyapunov 增量 $V(y)<V(P(y))$ 排除非平凡周期迭代；正定的双线性 Lyapunov 增量使该估计在双曲不动点附近成立，从而给出局部周期点孤立。

连续 Kuramoto 平均场模型中，设自然频率密度 $g$ 连续，耦合 $K>0$，锁相幅 $r>=0$。锁相条件 $omega=K r sin theta$ 在 $abs(omega)<=K r$ 时于 $[-pi/2,pi/2]$ 有唯一稳定支，代入序参量得
$ r=Psi(g,K,r)=K r integral_(-pi/2)^(pi/2) cos^2 theta g(K r sin theta) dif theta. $
令 $Phi=Psi/r$。

#theorem[连续 Kuramoto 临界耦合][
设 $g$ 连续且 $g(0)!=0$，则 $Phi(g,K,0)=pi/2 K g(0)$，临界耦合为 $K_c(g)=2/(pi g(0))$：$Phi>1$ 时零序参量失稳，$Phi<1$ 时稳定，而 $Phi=1$ 当且仅当 $K=K_c$；若非零锁相解趋于零，其极限必满足 $Phi=1$。对 $[-w_(max),w_(max)]$ 上的均匀密度，$K_c=4w_(max)/pi$，且在部分锁相区 $0<=K r<=w_(max)$ 有 $Phi(g,K,r)=pi K/(4w_(max))$。截断高斯密度在中心取值更高，故临界耦合严格低于均匀密度。
]

#proof[
对自洽积分作换元 $omega=K r sin theta$ 得 $Psi$ 的表达式；在 $r=0$ 处用 $integral_(-pi/2)^(pi/2) cos^2 theta dif theta=pi/2$，临界方程化为 $Phi=1$。均匀情形中乘积 $K r sin theta$ 不越出支撑，密度为常数，积分给出线性公式；中心密度比较由同一临界公式得到。
]

#proposition[网络共转平衡与星形同步阈值][
设 $G$ 为有限简单图，节点自然频率为 $omega_i$，耦合权重为 $sigma_(i j)$，网络方程为
$ theta_i'=omega_i-sum_(j in V)sigma_(i j)A_(i j)sin(theta_i-theta_j). $
均匀平移不改变方程；对称耦合时总频率守恒，任一集体频率为 $Omega$ 的共转平衡必有 $Omega=abs(V)^(-1)sum_(i in V)omega_i$。对星形图均匀耦合 $K$，共转平衡存在当且仅当每个叶频与平均频率之差不超过 $K$；取二次度归一化 $sigma_(i j)=s/(d_i d_j)$ 时阈值改为 $s/(abs(V)-1)$。
]

平面 $lambda$–$omega$ 场
$ p'=(lambda(r)p_1-omega(r)p_2,\ quad omega(r)p_1+lambda(r)p_2),quad r=sqrt(p_1^2+p_2^2) $
在极坐标下解耦为 $r'=lambda(r)r$、$theta'=omega(r)$；若 $lambda(r_0)=0$ 且 $r_0>=0$，便得到圆轨道。

#theorem[Stuart–Landau 极限环][
对 $lambda(r)=gamma-r^2$、$omega=1$ 的超临界场，当 $gamma>0$ 时 $r=sqrt(gamma)$ 是唯一正径向平衡，给出圆极限环。自 $r_0>0$ 出发的显式径向解
$ r(t)=sqrt(frac(gamma,1+frac(gamma-r_0^2,r_0^2)exp(-2 gamma t))) $
满足 $r'=(gamma-r^2)r$，并在 $t->+infinity$ 时收敛到 $sqrt(gamma)$，故极限环具有前向吸引性。相位平均还给出各非零谐波的 $sin(k theta)$ 均值为零、$cos^2(k theta)$ 均值为 $1/2$。
]

在带稳定标量块的三维平面系统中，二次图 $z=h(p)$ 的不变性由低阶缺陷喷流控制。令二次图系数为 $(a_0,a_1,a_2)$，其线性化系统的行列式为
$ (lambda+op("tr")A)(lambda^2+2op("tr")A lambda+4op("det")A). $
行列式非零时任意二次强迫有唯一二次不变图；在迹共振 $lambda+op("tr")A=0$ 处出现相容性障碍。对 Liénard 伴随矩阵 $A_k=mat(delim: "[", 0, 1; -1, k)$，该行列式为 $(lambda+k)(lambda^2+2k lambda+4)$，在 $k>=0$ 与 $lambda>0$ 时为正。

#theorem[Lénard 原点二分与 Van der Pol 极限环][
广义 Liénard 方程 $x''+F(x,x')x'+G(x)=0$ 等价于以 $(y,-F(x,y)y-G(x))$ 为右端的平面系统。取 $G=x$ 与阻尼 $F-k$，原点线性化矩阵为 $mat(delim: "[", 0, 1; -1, k)$，其迹为 $k$、行列式为 $1$。$k=0$ 且 $F=0$ 时为保守中心，轨道半径保持；$k<0$ 且 $F(0,0)=0$ 时原点局部渐近稳定，在相同正则性假设下 $k>0$ 时不稳定。Van der Pol 系统 $F(x,y)=mu(x^2-1)$ 满足 Burton–Graef 六条极限环判据当且仅当 $mu>0$；此时原点不稳定并出现极限环，$mu<0$ 时原点渐近稳定，$mu=0$ 退化为中心。
]

== 自治流中的周期轨道、形式流与异宿分岔

设 $Omega subset.eq E$ 为开集，$v : Omega -> E$ 为 $C^1$ 自治向量场，轨道 $gamma$ 满足 $gamma'(t)=v(gamma(t))$。若两条轨道相交，则必相差时间平移；非定常轨道处处满足 $v(gamma(t)) != 0$，周期轨道有极小正周期，并在一个周期区间上单射。

#theorem[Bendixson–Dulac 判据与一阶积分][
设 $Omega subset.eq bb(C)$ 或 $bb(R)^2$ 为凸开集，$rho : Omega -> bb(R)$ 为 $C^1$ 正乘子。若 $op("div")(rho v)$ 定号且不恒为零，则 $Omega$ 内没有非平凡周期轨道。更一般地，当 $v(Omega)$ 落在二维不变子空间 $S$ 时，以线性化限制在 $S$ 上的迹代替散度，判据仍成立。若 $H$ 为 $C^1$ 一阶积分，则 $H$ 沿轨道为常数；紧致的正则等值集上每条轨道均为周期轨道，而位于 $d H != 0$ 的正则等值集上的非平凡周期轨道必由附近不同等值集上的周期轨道逼近，故不孤立。若 $H$ 以 $x_0$ 为严格全局极小值、$x_0$ 为唯一平衡点且所有正则等值集紧致，则 $x_0$ 是全局中心。
]

例如线性螺旋汇 $(x',y')=(-x+y,-x-y)$ 的散度恒为 $-2$，无周期解；调和振子 $(x',y')=(-y,x)$ 以 $x^2+y^2$ 为强制一阶积分，原点为全局中心。

对权 $p in bb(N)^m$，记 $tau_p(t,x)_i=t^(p_i)x_i$。向量场 $F$ 称为 $p$-拟齐次一次，若 $F_i(tau_p(t,x))=t^(p_i+1)F_i(x)$；其指标点满足 $xi != 0$ 且 $-p_i xi_i=F_i(xi)$。在指标点 $xi$ 定义 Kovalevskaya 矩阵
$ K(p,F,xi)_(i j)=partial_j F_i(xi)+p_i delta_(i j). $

#theorem[普遍 $-1$ 指数][
若 $F$ 为 $p$-拟齐次一次且 $xi$ 为指标点，令 $v_i=p_i xi_i$，则 $K(p,F,xi)v=-v$。因此在特征零整环中，当所有 $p_i>=1$ 时，$-1$ 必为 Kovalevskaya 矩阵的特征值，且 $X+1$ 整除其特征多项式。对 Painlevé I 主部 $F(x_0,x_1)=(x_1,6x_0^2)$，权为 $(2,3)$，指标点为 $(1,-2)$，此时
$ K=mat(delim: "(", 2, 1; 12, 3), quad chi_K(X)=(X+1)(X-6). $
]

#proof[
由加权 Euler 恒等式 $sum_j p_j xi_j partial_j F_i=(p_i+1)F_i$ 与指标条件，立即得到 $K v$ 的各分量为 $-p_i xi_i$；其余结论由特征多项式的基本性质得到。
]

非自治扩张 $(x_1,6x_0^2+z)$ 在权重 $((2,3),4,5)$ 下满足单面 Newton 超平面条件，因而属于相应拟齐次类。

形式向量场 $u=sum_i u_i(X)partial_i$ 的 Lie 括号分量为 $lr([u, v])_i=sum_j(u_j partial_j v_i-v_j partial_j u_i)$，它们与多元形式幂级数的形式导子同构。消失阶滤过满足
$ lr([F^p, F^q]) subset.eq F^(p+q-1). $
对形式坐标自同构 $phi$，拉回 $phi^* u$ 保持括号与滤过。若 $b in F^2$ 且底环含有 $bb(Q)$，则其形式指数流存在，并满足 Lie 级数
$ (op("exp")(b))^* f=sum_(k>=0) frac(1, k!) op("ad")(b)^k f. $

设 $T$ 为概率空间 $(X,mu)$ 上的可测保测变换，屋顶 $f : X -> (0, infinity)$ 可测，$Omega_f=lr(\{ (x,s) | 0 <= s < f(x) \})$。归一化悬挂测度为
$ mu^f=frac(1, integral_X f dif mu)(mu times lambda)|_(Omega_f). $

#theorem[Suspension 遍历性与 Kac–Abramov 公式][
若 $T$ 遍历且 $f$ 有正下界，则特殊半流关于 $mu^f$ 遍历，并且对每个 $t>=0$ 保测；这一保测性不需要底测度 $sigma$-有限的额外假设。对可测等价 $T$ 及可测集 $A$ 且 $0<mu(A)<infinity$，Kakutani 诱导变换 $T_A$ 关于条件测度 $mu_A$ 仍遍历，首次回归时间 $tau_A$ 满足
$ integral_X tau_A dif mu_A=frac(1, mu(A)), $
且 Abramov 熵公式为
$ h_(mu_A)(T_A)=frac(h_mu(T), mu(A)). $
当 $f$ 取任意可积的可测正整数屋高时，Kakutani 摩天楼的相应概率性、保测性与熵公式仍成立。
]

三循环移位在均匀测度下遍历；对 $A=lr(\{0,1\})$，首次回归时间取 $1,2$，条件均值为 $frac(3,2)$，且原变换与诱导变换熵均为零。

设 $gamma$ 为从 $x_-$ 到 $x_+$ 的异宿连接，两端不同且为平衡点。沿 $gamma$ 的切向量解齐次线性变分方程，伴随方程的解 $psi$ 与齐次解 $z$ 的配对 $lr(chevron.l psi, z chevron.r)$ 为常数；非齐次解则给出全实数轴上的微积分基本定理 Melnikov 恒等式。对快慢系统
$ cal(V)(q,s,u)=(s, Phi(q,s,u,p), epsilon Psi(q,u,p)), $
令 $E_F(q)(xi)=op("exp")(-integral_0^xi partial_s F(q(tau), q'(tau)) dif tau)$，则 Abel 快伴随为
$ psi_F^0(xi)=E_F(q)(xi)(q''(xi),-q'(xi)), $
快 Melnikov 积分为 $cal(I)_F(q,G)=-integral_(bb(R)) E_F(q)(xi) q'(xi) G(xi) dif xi$。

#theorem[Sandstede 多脉冲定理][
考虑满足扭转异宿环假设的三维两参数系统：异宿轨道横截穿过 Poincaré 截面，Melnikov–Evans 积分非零，稳定质量算子符号 $M_f != 0$、$M_b != 0$，且主特征值满足相应的序关系。则对每个 $N>=1$，参数空间中存在一条 $C^1$ 的 $N$-前沿分支，由交替穿过前后截面的 $N$ 个脉冲组成，具有局部唯一性；相邻飞行时间按 Sandstede 回归指数呈指数渐近，奇数与偶数飞行时间之比趋于由主特征值决定的正极限。若 $M_f<0$、$M_b<0$，则存在与 $N$ 无关的 $delta_*>0$，使所有 $N$-前沿的谱除零特征值外位于稳定半平面且具有一致谱隙，从而谱稳定。交换前后脉冲即得 $N$-后沿的相同结论。
]

广义 Lotka–Volterra 方程为
$ x_i'=x_i(r_i+sum_(j in I) C_(i j)x_j), $
其线性化矩阵为 $J(x)=op("diag")(x)C+op("diag")(r+C x)$。

#theorem[MacArthur 稳定性判据][
在任一面平衡点处，Lotka–Volterra 的线性化具有按存活物种与灭绝物种分块的谱结构；MacArthur 实谱定理保证相关特征值全为实数。若加权 Lyapunov–Hurwitz 判据成立，则该面平衡点 Hurwitz 稳定，从而局部指数稳定、渐近稳定，并在某邻域内向前全局存在且指数吸引。反之，若线性化有正实特征值，或某个已灭绝物种的净增长为正，则平衡点不稳定；当 $-C$ 非半正定时同样出现正实特征值而导致失稳。
]

== 作用角坐标、小分母同调与约束约化

以作用角坐标 $(theta, I)$ 描述具有 $n$ 个自由度的哈密顿系统，其中角变量与作用量均取自 $bb(R)^n$。关于 $2 pi bb(Z)^n$ 平移不变的性质称为角周期性。

#definition[作用角模型][
设 $h:bb(R)^n -> bb(R)$。可积作用角哈密顿量定义为
$ H_0(theta, I)=h(I), $
受扰模型为
$ H_epsilon(theta, I)=h(I)+epsilon f(theta, I), $
其中 $f$ 关于角变量周期；若周期性只要求在作用域 $D$ 上成立，则称 $f$ 在 $D$ 上角周期。
]

#theorem[可积流与不变环面][
对 $H_0$，标准辛形式下的哈密顿向量场为 $(nabla h(I), 0)$，其通过 $(theta_0, I_0)$ 的积分曲线是
$ s mapsto (theta_0 + s nabla h(I_0), I_0). $
故作用量沿轨道守恒，且当频率映射 $nabla h$ 在 $I_0$ 处局部可逆时轨道唯一。$h$ 在 $I_0$ 满足 Kolmogorov 非退化，是指它在该点邻域可微且 $nabla h$ 在 $I_0$ 处局部微分同胚。若 $h$ 在 $D$ 上以 $mu>0$ 一致强凸，即
$ mu norm(J-I)^2 <= chevron.l nabla h(J)-nabla h(I) , J-I chevron.r , $
则它在梯度有正下界的集合上是 Nekhoroshev 陡的，常数 $C=mu$、指数 $alpha=1$。又若变形环面
$ Phi(phi)=(phi+u(phi), I_0+v(phi)) $
为 $delta$-接近的准周期拉格朗日不变环面且 $delta <= 1$，则其角度映射与嵌入均全局单射；$u=v=0$ 时即为频率 $nabla h(I_0)$ 的平环面。
]

#proof[
向量场由 $H_0$ 不含角度直接求导得到，常速度积分给出线性轨道与作用量守恒。频率映射局部可逆时，轨道由初值唯一确定。变形环面的单射性来自小扰动下角度映射的全局反函数估计，拉格朗日条件保证作用量沿轨道不变。
]

小分母来自角变量的 Fourier 展开。称 $omega in bb(R)^n$ 为 $(gamma, tau)$-丢番图频率，若 $gamma>0$、$tau>=0$，且对一切非零 $k in bb(Z)^n$ 有
$ abs(sum_i k_i omega_i) >= gamma abs(k)_1^(-tau). $
各坐标因而在 $bb(Z)$ 上线性无关；例如 $(1, sqrt(2))$ 是参数 $(1/2,1)$ 的丢番图频率，而 $(1,1)$ 不是任何丢番图频率。

#theorem[小分母同调方程][
设 $omega$ 满足上述丢番图条件，$g$ 是在条带 $abs(op("Im") z_i)<s$ 上全纯、$2 pi$-周期且有界 $M$ 的函数。对 Fourier 系数 $hat(g)_k$，线性同调方程 $(i sum_i k_i omega_i)hat(u)_k=hat(g)_k$ 的零均值解为 $hat(u)_0=0$，且当 $k != 0$ 时
$ hat(u)_k = frac(hat(g)_k, i sum_i k_i omega_i). $
该解在所有缩窄条带 $abs(op("Im") z_i)<s-sigma$ 上全纯，其加权 $ell^1$ 范数不超过
$ gamma^(-1) M (frac(2 tau, e sigma))^tau (1+frac(4, sigma))^n, $
并在零均值周期全纯函数中唯一。对 $lambda>0$，拉普拉斯预解
$ w(theta)=integral_0^infinity exp(-lambda t) g(theta-t omega) dif t $
满足 $(partial_omega+lambda)w=g$，且 $norm(w)_infinity<=lambda^(-1) norm(g)_infinity$，并保持周期。
]

#example[Andoyer 共振模型][
在作用角变量 $gamma,Gamma$ 上，$k$ 阶 Andoyer 哈密顿量为
$ cal(H)_(k delta) = -(1+2 delta)Gamma+2 Gamma^2+Gamma^(k/2) cos(k gamma). $
当 $k=2$ 时，经坐标变换 $(u,p_u)=(sqrt(2 Gamma)sin gamma, sqrt(2 Gamma)cos gamma)$，其笛卡尔形式为
$ H_delta = -(1+delta)u^2-delta p_u^2+frac(1,2)(u^2+p_u^2)^2. $
临界点由 $(u^2+p_u^2-(1+delta))u=0$ 与 $(u^2+p_u^2-delta)p_u=0$ 刻画；原点非退化当且仅当 $delta != -1$ 且 $delta != 0$，而 $u^2=1+delta$ 的赤道点 $(u,0)$ 均非退化。能级 $H_delta = -frac(delta^2, 2)$ 是两圆之并，其圆心为 $(plus.minus 1/sqrt(2), 0)$，半径为 $sqrt(delta+1/2)$；它给出 $delta<-1$、$-1<delta<0$ 与 $delta>0$ 三类相图的分界。当 $delta>=0$ 时两圆仅在 $(0, plus.minus sqrt(delta))$ 相交。归一化 Chirikov–Taylor 标准映射则是二维环面的同胚并保持 Haar 测度；$K=0$ 时每个水平圆严格不变，故映射不遍历。
]

其余结果围绕坐标变换、约束与解析估计展开。辛映射的行列式为 $1$ 并保持 Haar 测度，Poincaré 辛性说明 Hamilton 流的时间片为辛映射；两族流复合的生成哈密顿量为 $H_2+H_1$ 经 $phi_2^(-1)$ 拉回，并在相差时间相关空间常数下唯一。高阶拉格朗日量的欧拉–拉格朗日算子为
$ cal(E)_n(L)(phi)=sum_(k=0)^n (-1)^k frac(d^k, d t^k) D_k L(j^n phi(t)). $
当最高 Legendre 映射 $P_m=D_(m+1)L$ 可逆时，Ostrogradsky 哈密顿量中的逆映射导数在总微分里消去，Hamilton 方程与 $(m+1)$ 阶欧拉–拉格朗日方程等价且能量守恒；若 $m>=1$ 且 $Q_1 != 0$，则出现局部不稳定。退化拉格朗日量以动能 Hessian $K$ 写成 $K q''=M$，其零向量与残差正交，奇异 $2 times 2$ 情形由 Schur 补的常值性处理。

在约束力学中，Dirac 总哈密顿量 $H_T=H+sum_s mu_s psi_s$ 的一致性条件为
$ \{ psi_r , H_T \} = \{ psi_r , H \} + sum_s D_(r s) mu_s, $
其中 $D_(r s)=\{ psi_r , psi_s \}$。$D$ 可逆时乘子唯一，其左零向量产生次级约束。Udwadia–Kalaba 理论在正定质量矩阵 $M$ 与约束 $A a=b$ 下，以加权最小范数修正给出约束力 $F$，使 $M a=Q+F$、$A a=b$，并唯一最小化高斯强迫；全行满秩时
$ F=A^T (A M^(-1) A^T)^(-1)(b-A M^(-1) Q). $

解析带上的 Cauchy 估计与实切片恒等定理保证周期解析函数的复化；Landau–Kolmogorov 插值与 Moser 乘积、复合估计给出驯服 $C^k$ 界。超可积系统在 $2n$ 维辛流形上至多有 $2n-1$ 个独立第一积分；Sundman 共形乘子给出泊松括号恒等式。最后，任意 $N>=2$ 个正质量的牛顿中心构型均存在且重心在原点，共线情形由 Moulton 解给出。

== 格点差分形式、弱 KAM 理论与奇异性辛约化

在 $bb(Z)^d$ 上，记沿第 $i$ 轴的平移为 $T_i$，并令 $Delta_i=T_i-1$，$nabla_i=1-T_i^{-1}$。离散 $1$-形式 $alpha=(alpha_i)$ 与斜对称离散 $2$-形式 $omega=(omega_(i j))$ 的外微分由
$ (d f)_i=Delta_i f,wide (d alpha)_(i j)=Delta_i alpha_j-Delta_j alpha_i $
给出；对 $2$-形式在单位 $3$-胞腔上的外微分取
$ (d omega)_(i j k)=Delta_i omega_(j k)+Delta_j omega_(k i)+Delta_k omega_(i j). $
若 $L:bb(R)^4-> bb(R)$，四角作用量写作 $L(u_(p q),u_(p+1,q),u_(p,q+1),u_(p+1,q+1))$，矩形格点作用量是其和。类似地，由三个平面四边形拉格朗日量构造可定向的单位立方体多形式作用量。

#definition[离散形式与格点作用量][
离散 $1$、$2$-形式分别赋予每一坐标方向及每一有序坐标方向对的格点函数，并满足 $omega_(j i)=-omega_(i j)$。矩形作用量为
$ S_(M,N)[u]=sum_(p=0)^(M-1)sum_(q=0)^(N-1)L(u_(p q),u_(p+1,q),u_(p,q+1),u_(p+1,q+1)); $
三维多形式作用量由三重平面拉格朗日量在相应六个面上的前向、后向差之和给出。
]

#theorem[离散 Stokes 公式与格点 Euler–Lagrange 方程][
对任意场 $f$ 及 $1$-形式 $alpha$，有 $d(d f)=0$ 与 $d(d alpha)=0$。在单位 $3$-胞腔上，$(d omega)_(i j k)$ 等于三对相对面的有向通量差；在长方体上求和时内部面两两抵消，只剩边界通量。扰动四边形作用量的一个顶点所得导数正是由四个相邻四边形处偏导组成的离散 Euler–Lagrange 表达式；扰动矩形格点的内点得到同一表达式。加上离散全散度不改变该表达式，而三维立方体闭合条件保证 $2$-形式的作用量在跨立方体形变下不变。
]

#proof[
前两式由差分的交换性与望远镜求和得到；面和抵消亦来自内部面方向相反而系数相同。作用量的变分只涉及与该顶点相邻的四边形，故导数逐项相加即得 Euler–Lagrange 方程；全散度的内部贡献相消。
]

设 $E$ 为实赋范空间，$L(q,v)$ 连续、下有界且在速度纤维上一致凸。其 Tonelli 对偶哈密顿量为
$ H(q,p)=op("sup")_(v in E)(p(v)-L(q,v)). $

#definition[后向 Lax–Oleinik 算子与黏性解][
对 $t>0$，Fathi 后向 Lax–Oleinik 算子定义为
$ (T_t^(-)u)(x)=op("inf")_(gamma)(u(gamma(0))+integral_0^t L(gamma(s),gamma'(s))dif s), $
其中下确界取遍满足 $gamma(t)=x$ 的分段 $C^1$ 曲线；$t<=0$ 时取 $T_t^(-)u=u$。称下有界的 $u$ 为临界值 $c$ 的后向弱 KAM 解，若 $T_t^(-)u+c t=u$ 对所有 $t>=0$ 成立。称 $u$ 为 $H(x,d u)=c$ 的黏性子解，若 $u-phi$ 在 $x_0$ 取局部极大时 $H(x_0,d phi(x_0))<=c$；在局部极小时反向不等式定义黏性超解；两者皆成立则为黏性解。
]

#theorem[半群性质、周期压缩与临界值唯一性][
$T_(t+s)^(-)=T_t^(-)circle T_s^(-)$，且 $T_t^(-)$ 保持逐点序、在一致范数下非扩张，并把函数平移常数 $k$ 变为平移 $k$。若 $L$ 关于位置具有整数周期性，则 $T_t^(-)$ 保持该周期性，且存在只依赖于 $L$ 的常数控制单位时间振荡。对 $0<theta<1$，算子 $w↦T_delta^(-)(theta w)$ 在有界函数空间上是 $theta$-压缩，因而存在唯一有界周期不动点。后向弱 KAM 解是上述方程的黏性子解；校准曲线给出对应的超解不等式；若两个弱 KAM 解的差有界，则其临界值相等。对动能拉格朗日量 $L(q,v)=frac(1,2)norm(v)^2$，线性势 $x↦chevron.l v_0,x chevron.r$ 是以 $frac(1,2)norm(v_0)^2$ 为临界值的全局黏性解，而范数函数不是该程函方程的全局黏性解。
]

#proof[
把分段曲线在中间时刻切开可得半群律。临界值比较直接来自非扩张性：将两解之差限制在固定时间内，常数项只能为零。黏性子解与超解不等式分别由弱 KAM 变分原理中的局部极值与校准曲线得到。
]

对 $N$ 体问题，取质量 $m_a$ 与质量内积 $chevron.l q,w chevron.r_M=sum_a m_a chevron.l q_a,w_a chevron.r$，势能为 $U(q)=sum_(a<b) m_a m_b slash norm(q_a-q_b)$，机械能为 $H(q,v)=frac(1,2)norm(v)_M^2-U(q)$。正规中心构型满足 $q$ 无碰撞、$norm(q)_M=1$ 及 $nabla_M U(q)+U(q)q=0$。McGehee 坐标取
$ r=norm(q)_M,quad s=r^(-1)q,quad v=r^(1/2)chevron.l s,p chevron.r_M,quad u=r^(1/2)p-v s. $
全碰撞流形 $Lambda$ 是 $r=0$、$norm(s)_M=1$、$chevron.l s,u chevron.r_M=0$ 且 $v^2+norm(u)_M^2=2U(s)$ 的集合。

#theorem[McGehee 爆破与全碰撞流形][
在非碰撞区域经时间重参数化后，牛顿轨道满足 McGehee 爆破微分方程；$Lambda$ 沿其流不变。在 $Lambda$ 上，
$ v'(tau)=frac(1,2)norm(u(tau))_M^2>=0, $
故径向速度单调不减；非负质量情形下，流形上的平衡点恰为 $r=0$、$u=0$ 且 $s$ 为中心构型的点。正质量时每个中心构型给出两个平衡速度 $v=+-sqrt(2U(s))$，并在任意非平凡内积空间中有两体例子。此外沿无碰撞轨道机械能守恒，且
$ frac(d,dif t)chevron.l q(t),v(t) chevron.r_M=norm(v(t))_M^2-U(q(t))=2H(q(t),v(t))+U(q(t)). $
]

在 $xi in bb(R)^n$ 上，一阶 Faddeev–Jackiw 拉格朗日量取 $cal(L)_(a,V)(xi,dot xi)=a(xi)dot dot xi-V(xi)$，辛矩阵为
$ f_a(xi)_(i j)=partial_i a_j(xi)-partial_j a_i(xi), $
其逆给出广义括号矩阵 $J_a=f_a^(-1)$。$f_a$ 的零模提取代数约束；若零模 $v$ 还满足 $v(xi)dot nabla V(xi)=0$，则称其为 Montani–Wotzasek 规范零模。加入约束 $Omega$ 后，扩展辛矩阵具有分块形式
$ f_a^(1)=mat(delim: "(", f_a, (partial Omega)^T; -partial Omega, 0). $

#theorem[辛矩阵、约束约化与规范对称性][
若 $f_a$ 处处非奇异，则 Faddeev–Jackiw 方程 $f_a(xi)dot xi=nabla V(xi)$ 等价于哈密顿方程 $dot xi=J_a nabla V(xi)$，且 $f_a$ 斜对称。若 $f_a$ 连续可微、斜对称且满足外闭恒等式，则 $J_a$ 满足 Jacobi 恒等式；反之，四维非闭斜对称矩阵场的逆可使 Jacobi 恒等式失效。奇异情形下，左右零模均提取约束，Liao–Huang 堆叠矩阵给出约束相容方程；Barcelos-Neto–Wotzasek 扩展使约束列与提升势的梯度一致，非奇异时约束沿扩展流守恒并与物理量括号交换。规范零模对逐点加法与函数倍乘封闭，其变分只差一个恰当时间导数；在平移不变情形下生成有限规范对称性。三维例子 $a(xi)=(xi_2,xi_2,0)$ 的辛矩阵处处奇异，零模 $-1,1,0$ 提取约束 $xi_0-xi_1$，加入该约束后扩展矩阵行列式恒为 $4$。
]

== 非典范泊松结构、非完整约束与平面 N 体几何

在 $bb(R)^n$ 上以 $nabla$ 记坐标梯度。设 $J(x)$ 为随点变化的矩阵场，置

$ X_H(x)=J(x)nabla H(x), quad \{f,g\}_J(x)=(nabla f(x))^T J(x)nabla g(x). $

#definition[非典范泊松场][若 $J(x)^T=-J(x)$ 且上述括号在任意二阶连续可微函数上满足雅可比恒等式，则称 $J$ 为泊松算子场。若对所有 $H$ 有 $\{C,H\}_J=0$，则称 $C$ 为卡西米尔不变量。若 $op("div")(I v)=0$，则称 $I$ 为向量场 $v$ 的不变测度密度；乘积法则把它化为 $(nabla I)^T v+I op("div")v=0$。]

#theorem[三维叉积型泊松场][设 $w$ 可微，令 $J_w(x)u=w(x) times u$。对二阶连续可微的 $f,g,h$，$J_w$ 的雅可比化子等于螺旋度 $w^T op("curl")w$ 与 $nabla f,nabla g,nabla h$ 的标量三重积之负积。因此 $J_w$ 满足雅可比恒等式当且仅当

$ w(x)^T op("curl") w(x)=0 $

处处成立；此时 $J_w$ 为泊松算子场，哈密顿向量场为 $w times nabla H$。径向场 $w(x)=x$ 给出刚体欧拉拓扑，卡西米尔不变量为 $1/2 norm(x)^2$；场 $w(x)=(-x_1,x_0,1)$ 的螺旋度恒为 $2$，故不满足雅可比恒等式。]
#proof[关键是把括号展开为混合二阶偏导。由克莱罗–施瓦茨对称性，各项消去后只剩螺旋度与梯度三重积的乘积，故其消失正等价于雅可比恒等式。叉积的反对称性同时给出能量守恒。]

坐标泊松映射由可微映射 $phi$ 保持括号来定义，等价于同余条件

$ D phi(x) J_1(x) D phi(x)^T=J_2(phi(x)). $

该条件对复合与可逆映射稳定；满射时泊松性与卡西米尔不变量均可下降，沿哈密顿流积分曲线则得到卡西米尔不变量与能量的守恒。

#definition[非完整约束与换位变分][设约束 $g_nu(q,v,t)=0$ 的个数为 $kappa$，记

$ B_(nu i)=frac(partial g_nu, partial v_i), quad D_i F=frac(d, d t)frac(partial F, partial v_i)-frac(partial F, partial q_i). $

若 $op("rank")B=kappa$ 则称约束正则。切塔耶夫虚位移由 $sum_i B_(nu i) delta q_i=0$ 刻画；基本换位恒等式把总变分、切塔耶夫变分、换位缺陷 $delta dot(q)_i-frac(d, d t)delta q_i$ 与 $D_i$ 联系起来。线性约束满足 $D_j g=sum_k(partial_(q_k)a_j-partial_(q_j)a_k)dot(q)_k$，恰当约束 $dot(f)$ 满足 $D_i dot(f)=0$；若 $phi g=dot(f)$，则 $phi$ 为积分因子。]

#theorem[非完整变分原理][沿运动 $q$，达朗贝尔–拉格朗日原理要求对一切切塔耶夫虚位移有 $sum_i D_i L\,delta q_i=0$，它等价于存在乘子使

$ D_i L=sum_nu mu_nu frac(partial g_nu, partial v_i). $

正则时乘子唯一。以哈密顿–苏斯洛夫被积函数替代通常作用量变分，可得同一乘子方程；修正的瓦科诺米克方程再引入换位矩阵 $W$，当 $W=0$ 时退化为标准哈密顿–苏斯洛夫方程。]

#theorem[N 体几何与守恒律][设总质量 $M != 0$，质心 $c=M^(-1)sum_k m_k q_k$。则拉格朗日成对惯性矩恒等式为

$ M sum_k m_k norm(q_k-c)^2=sum_(i<j)m_i m_j norm(q_i-q_j)^2. $

质心化位置张成的维数若为 $N-2$，无碰撞构型称为 Dziobek 构型；平面四体时，Dziobek 构型恰为无碰撞非共线构型，而 Dziobek 中心构型恰为非共线中心构型。严格凸等价于凸独立，平面四体严格凸当且仅当可重标为顺序凸四边形。Chenciner 共圆猜想在 $N=3$ 时无条件成立；正多边形给出等质量共圆构型。沿牛顿 $N$ 体解，总动量、机械能及任意交错双线性角动量守恒，并有维里恒等式。在平面中，面积形式 $omega(z,w)=op("Re")z op("Im")w-op("Im")z op("Re")w$ 给出共线判据与复角动量守恒。]

若四体中某一顶点位于其余三点所张三角形的内部，则称为凹四体构型；这一情形用于讨论相应的对称性定理。

== 扭转映射、辛 Hénon 层与神经辛逼近

设 $F(x,y)=(X(x,y),Y(x,y))$ 为柱面万有覆盖 $bb(R)^2$ 上的映射，$S$ 为势函数，$beta_0>0$。

#definition[精确单调扭转映射与标准映射][
若 $F,S$ 均为 $C^1$，$F$ 满足周期提升条件
$ X(x+2pi,y)=X(x,y)+2pi, quad Y(x+2pi,y)=Y(x,y), $
且纤维映射 $y |-> X(x,y)$ 严格单调并满足 $partial_y X >= beta_0$，同时有精确性关系
$ upright(d)S = Y upright(d)X - y upright(d)x, $
则称 $(F,S)$ 为以 $beta_0$ 为扭转常数的精确单调扭转映射。固定 $x$ 后由 $X(x,tau)=x'$ 解出 $y=tau(x,x')$，而 $h(x,x')=S(x,tau(x,x'))$ 称为其扭转生成函数。标准映射
$ F_k(x,y)=(x+y+k sin x, y+k sin x) $
及其势 $S_k(x,y)=1/2 (y+k sin x)^2-k cos x$ 给出一个显式例子。
]

#theorem[生成函数对偶][
设 $(F,S)$ 为 $C^2$ 的精确单调扭转映射。则 $tau$ 联合 $C^1$， $h$ 满足生成关系 $partial_x h(x,x')=-tau(x,x')$，并且在 $x'=X(x,y)$ 处
$ partial_(x') partial_x h(x,X(x,y)) = -(partial_y X(x,y))^(-1). $
此外，$F$ 的雅可比行列式恒为 $1$：
$ op("det") D F(x,y)=partial_x X partial_y Y-partial_y X partial_x Y=1. $
]
#proof[
对 $X(x,tau(x,x'))=x'$ 关于 $x'$ 求导，得到 $(partial_y X) partial_(x')tau=1$。把 $h=S(x,tau)$ 关于 $x$ 求导，并利用精确性关系中 $d Y$ 项的抵消，便得 $partial_x h=-tau$。再由 $S$ 的二阶混合偏导可交换，有 $X_x Y_y-X_y Y_x=1$。
]

在 $bb(R)^(2 n)$ 上把位置与动量合写为 $z=(q,p)$，装备标准辛形式 $omega_0$，其矩阵为 $Omega$。映射 $Phi$ 称为辛映射，若其雅可比矩阵满足
$ (D Phi)^T Omega D Phi=Omega. $
对光滑势 $V$ 与平移 $eta$，定义可逆 Hénon 步
$ H_(V,eta)(x,y)=(y+eta, quad x+nabla V(y)). $
其逆为 $(X,Y)|->(Y-nabla V(X-eta),X-eta)$，四重复合 $H_(V,eta)^[4]$ 称为四重 Hénon 层。

#theorem[四重 Hénon 层的辛性与有界球实现][
设 $V$ 为 $C^2$ 势。单步满足 $(D H)^T Omega D H=-Omega$，故为反辛；当 $n>=1$ 时单步不可能是辛映射。相反，四重层 $H_(V,eta)^[4]$ 是全局辛映射，任意有限个四重层的复合亦然。进一步，对任意 $R>=0$，每个光滑上势剪切 $(q,p)|->(q+nabla W(p),p)$、成对势剪切以及每个常相空间平移 $z|->z+c$，都可在闭球 $||z||<=R$ 上由某个紧支撑光滑势的四重层精确实现；有限复合对该球上的势与平移的小扰动保持稳定。
]

在穿孔平面 $bb(R)^2 without \{0\}$ 上考虑径向嵌入
$ Phi(z)=sqrt((||z||^2+3)/||z||^2) z. $
它在单位圆上等于 $2z$，且 $||Phi(z)||=sqrt(||z||^2+3)$。由绕数给出的圆盘满射性可得下面的面积障碍。

#theorem[穿孔平面的面积障碍][
若 $sigma:bb(R)^2 -> bb(R)^2$ 为 $C^2$ 映射且在单位圆上满足 $||sigma(z)-2z||<1/2$，则闭圆盘 $||w||<=7/5$ 包含于 $sigma$ 在单位闭圆盘上的像。因此不存在在单位圆上以 $1/2$ 误差一致逼近上述径向嵌入的全局 $C^2$ 辛映射；即使要求 $sigma$ 是全局单射辛嵌入，结论仍成立。
]

与此互补的是紧集上的延拓现象。对光滑辛映射 $Phi$ 定义径向 Alexander 重标度
$ Phi_0(t,z)=integral_0^1 D Phi((s t) z) z dif s. $
它的每个固定时间切片仍为辛映射，且保持单射性；当 $t=1$ 时等于 $Phi(z)-Phi(0)$。进一步，由径向 Poincaré 原函数
$ g(t,z)=integral_0^1 omega_0(partial_t Phi_0(t,tau z),D_z Phi_0(t,tau z) z) dif tau $
可使同痕速度为恰当形式，从而任意单射光滑辛嵌入在紧集上可由紧支撑哈密顿流与适当线性映射的复合延拓。这说明前面的障碍本质上来自全局拓扑。

在 $E=bb(R)^(2 n)$ 上定义脊哈密顿量 $h(z)=alpha <xi,z>_bb(R)^d$，其时间 $t$ 流为
$ z |-> z + lr(t alpha d <xi,z>_bb(R)^(d-1)) J_(2 n) xi. $
配对 $<xi,dot.op>_bb(R)$ 沿轨道不变，流为全局辛置换。借助 $"Sp"(2 n,bb(R))$ 的五剪切分解，该流可全局辛共轭为至多 $11$ 个坐标势剪切的复合，并在任意有界球上由至多 $11$ 个紧支撑光滑四重层实现。一般的紧支撑时变哈密顿流则通过时间冻结、Lie–Trotter 分解及多元 $C^1$ 多项式逼近，由有限个四重层一致逼近。

#theorem[神经 Hénon 网的普适性][
把标量前馈网络的输出作为势并附加平移，再取四重 Hénon 层，得到神经 Hénon 层；有限有序复合称为 Hénon 网。其正向映射具有解析逆，逆映射由反序并逐层取逆给出，且在任意激活下逆恒等式都成立。若激活函数为 $C^2$，则网及其逆均为全局辛映射；若激活为 $C^(k+1)$，则复合映射为 $C^k$。当激活函数光滑且非多项式时，任意紧支撑哈密顿流以及任意光滑辛嵌入，均可在任意紧集上由线性辛映射与 Hénon 网的复合一致逼近；等维且起点雅可比为单位阵时，线性层可以省略。反之，恒等激活使任意深度的网退化为相空间平移；在正维情形，三次脊哈密顿流不能在单位闭球上以误差 $1/2$ 被这类网逼近。
]

== 齐性空间上的不变测度、遍历性与 Siegel 矩

设 $d >= 2$，$G = "SL"(d, bb(R))$，记 $cal(I)_d subset bb(R)^d times bb(R)^d$ 为线性无关对集合。

#theorem[不变测度的唯一性][
$G$ 在 $bb(R)^d$ 上的线性作用保持 Lebesgue 测度，对角作用保持乘积 Lebesgue 测度。在 $bb(R)^d without lr(\{0\})$ 上在 $G$ 下不变、在闭球上有限且在原点处为零的 Borel 测度，彼此只差非负常数倍。若 $d >= 3$，则 $cal(I)_d$ 为开集且其补集是乘积零测集；支撑在 $cal(I)_d$ 上并满足同样有限性与不变性的 Borel 测度也彼此只差非负常数倍。
]

#proof[
把测度沿一个基的轨道限制并展开，在两个线性无关向量的开轨道上应用左 Haar 测度只差常数的唯一性；开性与余集零测性将第二个断言化归到前者。
]

设 $G$ 为局部紧群，$Γ$ 为可数子群，$μ$ 为左 Haar 测度，$cal(F)$ 为右作用基本域。

#definition[商测度][
把 $μ$ 先限制到 $cal(F)$，再沿商映射推前到 $G / Γ$ 的商 $σ$-代数，所得测度记为 $μ_(Γ,cal(F))$。当 $0 < μ(cal(F)) < infinity$ 时，令 $ν_(Γ,cal(F)) = μ(cal(F))^(-1) μ_(Γ,cal(F))$，否则约定为零。
]

该测度与 $cal(F)$ 的选取无关，总质量为余体积，并在商 $σ$-代数上左 $G$-不变；当 $μ$ 双不变时，归一化测度也左不变，且相应商系统遍历。对非负可测 $f$ 有展开恒等式
$ integral_(G / Γ) sum_(γ in Γ) f(g γ) dif μ_(Γ,cal(F))(g Γ) = integral_G f(g) dif μ(g) , $
对 Bochner 可积函数亦成立，并伴随 $L^1$ 范数收缩；归一化情形只需再乘 $μ(cal(F))^(-1)$。在 $L^2$ 上，$(κ(g)φ)(x)=φ(g^(-1) x)$ 定义强连续酉表示，即 Koopman 表示；子群遍历等价于其不变向量几乎处处为常数，也等价于均零子空间的不变向量为零。

#theorem[Mautner 传播与 Moore 判据][
设 $π$ 为强连续酉表示，并令 $U^+(a)=\{u: a^n u a^(-n) -> 1\}$，$U^-(a)$ 类似，$M(a)$ 为两者的拓扑闭包。若 $π(a)v=c v$ 且 $abs(c)=1$，则 $π$ 在 $M(a)$ 上固定 $v$；在 $"SL"(2,bb(R))$ 中，非零质点测地流的单位模特征向量以及任意上单边抛物不变向量都是全群固定的。反之，若 Koopman 均零表示的矩阵系数沿余紧集趋于零，则每个不落在任何紧集内的子群都遍历，且在概率空间上给出强混合。
]

#proof[
矩阵系数的连续性与酉性把 $a^n u a^(-n) -> 1$ 转成相应系数不变，从而得到沿 $U^+(a)$ 的固定性；对平面情形再用上、下抛物子群生成 $"SL"(2,bb(R))$ 即得全群固定。Moore 判据则由均零表示的矩阵系数在非相对紧轨道上衰减推出。
]

乘法实数群不具 Howe–Moore 性质。实海森堡群模整数格点给出紧幂零流形，其中心圆周作用是到二维环面的主圆周丛；左平移的遍历性由平移参数在模整数意义下非共振刻画，并可由五种等价条件描述。平面格形空间 $"SL"(2,bb(R)) / "SL"(2,bb(Z))$ 连续满射到模曲线，其格形只依赖右乘与正数伸缩。

#theorem[香蕉技巧][
记 $u(s)=mat(delim: "(", 1, s; 0, 1)$。若闭集 $Ω subset "SL"(2,bb(R)) / "SL"(2,bb(Z))$ 在前向对角伸缩下不变，且包含单位上单边抛物线段 $\{u(s)"SL"(2,bb(Z)): 0 <= s <= 1\}$，则 $Ω$ 为全空间。因此，任何子集若其闭包满足上述条件便在格形空间中稠密；删去对角不变性或删去该抛物线段，结论均不再成立。
]

对 $d >= 2$，$"SL"(d,bb(R))$ 是完满群，故其左 Haar 测度右不变且反演不变。取块下三角抛物群 $P_(m,n)$ 与 $u(θ)=mat(delim: "(", I_m, θ; 0, I_n)$。在上左 $m times m$ 块可逆的大 Bruhat 开胞腔上，$(h,θ) mapsto h u(θ)$ 给出 $P_(m,n) times bb(R)^(m times n)$ 的同胚参数化；推前左 Haar 与 Lebesgue 乘积所得测度是 $"SL"$ 上 Haar 限制的正数倍，因而 Fubini 型几乎处处拉回成立。

记 $w_k(g)$ 为 $g$ 的列的 Gram–Schmidt 正交化向量。标准闭 Siegel 集由这些向量的 size-reduction 条件与相邻长度比较条件定义。

#theorem[Siegel 约化与矩律][
对每个 $d >= 1$ 及任意实矩阵 $A$，有 $abs(op("det") A)=product_(k=1)^d norm(w_k(A))$；特别地，当 $g in "SL"(d,bb(R))$ 时乘积为 $1$。每个 $g$ 可右乘某个 $"SL"(d,bb(Z))$ 元素进入标准 Siegel 集，该集合包含一个 Borel 严格右基本域且具有有限 Haar 测度。令 Siegel 包络 $E(g)=product_(k=1)^d (2 sqrt(d)/norm(w_k(g))+1)$。半径为 $R >= 1$ 的球中、任意移位 $u$ 的非零格点数至多 $R^d E(g)$；对 $1 <= p < d$，$E^p$ 在标准 Siegel 集上可积。固定 $g,u$，当 $R -> infinity$ 时，非零移位格点的球内计数除以球体积趋于 $1$。
]

对 $N != 0$、$v in bb(Z)^d$，令 $Gamma_(N,v)$ 为满足 $gamma v equiv v$（模 $N$）的 $gamma in "SL"(d,bb(Z))$ 所成子群，它是有限指数子群。商空间 $X_(N,v)="SL"(d,bb(R)) / Γ_(N,v)$ 上的不变概率测度记为 $μ_(N,v)$。对 $x=g Γ_(N,v)$ 定义仿射格点测度 $Λ_x=sum_(z in bb(Z)^d) δ_(g(z+v/N))$（略去零向量处的一项），并定义 Siegel 变换 $hat(f)(x)=integral f dif Λ_x$。当 $1 <= p < d$ 时，$Λ_x$ 的球计数之 $p$ 阶矩有限且归一化后趋于 $1$。

#theorem[仿射 Siegel 矩][
当 $d >= 2$ 时，对每个 Lebesgue 可积 $f$ 有第一矩公式
$ integral_(X_(N,v)) hat(f) dif μ_(N,v) = integral_(bb(R)^d) f(w) dif w . $
当 $d >= 3$ 时，存在仅依赖 $d,N$ 的常数 $C$，使得对每个有界 Borel 集 $A$，
$ integral_(X_(N,v)) lr( Λ_x(A)-op("vol")(A) )^2 dif μ_(N,v)(x) <= C op("vol")(A) . $
]

#proof[
第一矩由展开恒等式在有限覆盖商上的平均得到；二阶估计即线性方差界。
]

== 齐性泰希米勒刚性与 $"SL"_2(bb(R))$ 动力学

设 $(S_0,p_0,kappa)$ 是带 $m$ 个标号零点的紧连通黎曼面，其非零全纯 $1$-形式在 $p_0$ 处的阶数为 $kappa$，且 $g>=1$、$m>=1$、$sum_i kappa_i=2g-2$。对应的阿贝尔微分层记作 $cal H(kappa)$，复周期维数为 $d=2g+m-1$。周期坐标把单位面积轨迹 $cal H_1(kappa)$ 实现为 $bb(R)^(2d)$ 中的开集，而 $"SL"_2(bb(R))$ 通过实二维周期向量上的标准线性作用给出动力学。

#definition[仿射不变子流形与不变测度][
称单位面积轨迹中的子集 $M$ 为仿射不变子流形，若它非空、闭、$"SL"_2(bb(R))$-不变，并局部由周期坐标中的线性子空间截出。若 Borel 概率测度 $nu$ 在 $"SL"_2(bb(R))$ 下不变且支集为这样的子流形，则称 $nu$ 为仿射不变测度。
]

#theorem[Eskin–Mirzakhani–Mohammadi 刚性][
在任一非空阿贝尔微分层 $cal H(kappa)$ 上，每个关于上抛物子群 $P$ 遍历的 Borel 概率测度都是仿射不变测度；任一点 $x$ 的 $"SL"_2(bb(R))$-轨道闭包都是仿射不变子流形，且其上的不变测度由局部周期结构确定。特别地，在环面层 $cal H_1(0)$ 上，抛物轨道与全轨道均稠密，Masur–Veech 概率测度同时为 $"SL"_2(bb(R))$ 与 $P$ 不变。
]
#proof[先按 $P$ 的遍历分解把测度化到单个遍历分量，再在周期坐标中取支撑的极小线性包络；$"SL"_2(bb(R))$ 的膨胀流把不同周期方向混合，迫使支撑充满该包络所定义的仿射子流形。轨道闭包部分由支集的极小性得到；环面情形可直接以 $(1,0)$、$(0,1)$ 的周期格计算。]

区间交换由不可约置换 $sigma$ 和正长度向量 $ell$ 给出。组合 Rauzy–Veech 步骤在置换对上执行，其矩阵是在获胜列与落败行加 $1$ 的幺模初等矩阵。Rauzy 图强连通：任意路径都能补成回到起点的闭路；而且存在非空无边框闭路 $gamma_0$，其路径矩阵所有元素至少为 $1$。这一余循环语言同样用于解析准周期薛定谔算子，其转移矩阵、积分态密度与局域化判据反映了频率的丢番图性质。

#proposition[诱导 Rauzy–Veech 映射][
在上述 $gamma_0$ 的柱集 $Delta_0$ 上，几乎每一点都落在唯一的第一返回分支中。诱导映射 $F:Delta_0-> Delta_0$ 保持一个绝对连续概率测度且遍历；$F$ 几乎处处回复到每个柱集，返回时间有指数尾，Teichmüller 屋顶函数可积。其投影 Jacobian 精确为 $|B_omega y|^{-d}$，柱和给出有界畸变常数。
]
#proof[把可能的返回分成有限个前缀自由停时，用柱和有界控制矩阵增长；投影 Jacobian 公式说明各分支权重恰为密度的转移算子，故归一化极限给出不变概率测度。遍历性来自第一返回映射的满分支结构，回复与尾估计来自超鞅平衡和有界畸变。]

齐性轨道方面，设 $L,Gamma<=G$，并令
$ "Stab"_L(g Gamma)=\{l in L | g^{-1} l g in Gamma\} $。
商映射 $L/"Stab"_L(g Gamma)-> G/Gamma$ 是到轨道 $L dot.op g Gamma$ 的等变同胚；当 $L$ 为 $sigma$-紧且 $G/Gamma$ Hausdorff 时，轨道紧当且仅当该齐性商紧，离散 $Gamma$ 时又等价于稳定子余紧。若 $G$ 含有限余体积格，则 $G$ 幺模；Borel–Harish-Chandra 定理断言 $"SL"_n(bb(Z))$ 是 $"SL"_n(bb(R))$ 的格。射影空间可模型化为迹为一的对称幂等矩阵，Furstenberg 投影测度引理排除极限测度落入真射影子空间，从而给出 Zariski 稠密性。

几何一侧，上半个空间模型经 Cayley 变换等距同构双曲面模型，等距群为 $O^+(n,1)$；其在边界球面上的作用与内点稳定子给出紧–抛物结构，平移长度为零且无不动点的等距恰为抛物元。完备流形上的局部等距为整体等距，指数映射给出全局微分同胚；Margulis 引理控制薄区，Bieberbach 虚交换性描述尖点。最后，缩放 $(x,t)$ 到 $(c x,c t)$ 使任意点的双曲位移至少为 $log c$，沿竖直轴取等号；不同 $c_1!=c_2$ 生成的循环子群彼此不共轭，这给出任意维数 $n>=2$ 时无限体积下 Mostow–Prasad 刚性的反例。

== 混合系统与 Preisach 迟滞模型

#definition[混合时间域与事件调度][
$E subset.eq bb(R) times bb(N)$ 称为混合时间域，若连续时间坐标非负、随跳跃指标不减，且每个有限截断由非降跳跃时刻拼接；若 $E$ 在连续时间或跳跃次数上无界，则称完备。事件调度是满足 $tau_0=0$ 的非降序列 $tau$，它诱导时间域 $union.big_(j in bb(N)) [tau_j,tau_(j+1)] times \{j\}$。若 $\{tau_j\}$ 有上界，则称 Zeno，并记累积时间 $tau_infinity=op("sup")_j tau_j$。若 $tau_(j+1)-tau_j>=tau_d>0$，称为一致驻留时间 $tau_d$；若 $(j-i)<=N_0+(tau_j-tau_i)/tau_a$（$i<=j$），称为平均驻留时间 $(tau_a,N_0)$。Zeno 二分法表明调度为 Zeno 当且仅当 $tau_j$ 不趋于 $+infinity$；平均驻留时间下区间 $[s,t]$ 的跳跃数不超过 $(N_0+1)+(t-s)/tau_a$。
]

#definition[混合包含与混合解][
设 $X$ 为拓扑空间。定义域为混合时间域且各层限制 $t |-> phi(t,j)$ 连续的映射称为混合弧。混合包含 $cal H=(C,F,D,G)$ 由流集 $C$、跳集 $D$ 及非空集合值流映射 $F$、跳映射 $G$ 组成。若混合弧在流层内部满足 $phi(t,j) in C$、$phi'(t,j) in F(phi(t,j))$，并在跳跃处满足 $phi(t,j) in D$、$phi(t,j+1) in G(phi(t,j))$，则称其为混合解；定义域完备时称完备解。子集 $K$ 前向不变，指从 $K$ 内初值出发的每个解始终留在 $K$ 内。
]

#definition[混合基本条件][
若 $x_n -> x$、$y_n in M(x_n)$、$y_n -> y$ 蕴含 $y in M(x)$，称集合值映射 $M$ 在 $x$ 处外半连续；若某邻域上取值之并有界，称局部有界。若 $C,D$ 闭，$F$ 在 $C$ 上、$G$ 在 $D$ 上外半连续且局部有界，并满足相应非空性，则混合包含满足混合基本条件。该条件对直积与连续线性同构保持；将流集、跳集按距离 $rho$ 加厚并对映射值取相应凸包闭包所得的 $rho$-放大，仍包含原系统的全部混合解。
]

例如，在重力加速度 $gamma$、恢复系数 $0<e<1$ 的非弹性弹球系统中，碰撞时刻组成累积时间为 $2v_0/(gamma(1-e))$ 的 Zeno 调度，闭式轨迹是完备混合解，碰撞后速度 $v_0e^j$ 趋于 $0$。

#theorem[混合 Lyapunov 比较界][
设 $E$ 为混合时间域，$(E,phi)$ 为混合解，$(0,0) in E$，$V$ 沿解非负。若 $V$ 在每个流层上连续可微且沿流满足
$ V'(phi(t,j)) <= -r_c V(phi(t,j)) $,
在每个跳跃处满足
$ V(phi(t,j+1)) <= mu V(phi(t,j)) $,
其中 $r_c in bb(R)$、$mu>=0$，则对所有 $(t,j) in E$ 有
$ V(phi(t,j)) <= mu^j e^{-r_c t} V(phi(0,0)) $.
]

#proof[
关键是把流上的指数衰减与跳跃处的乘性因子分开。固定 $j$，对 $e^{r_c t}V(phi(t,j))$ 求导，由微分不等式知它在同一流层上不增，故 $V(phi(b,j))<=e^{-r_c(b-a)}V(phi(a,j))$。再按混合时间域的拼接顺序对跳跃次数归纳，每跳一次至多乘入因子 $mu$；流段总长度就是端点的连续时间 $t$，即得所证界。
]

若调度具有平均驻留时间 $(tau_a,N_0)$，且 $mu>=1$、$ln mu<r_c tau_a$，则比较界与跳跃数估计给出
$ V(phi(t,j)) <= mu^{N_0} e^{-(r_c - ln mu / tau_a)t} V(phi(0,0)) $,
净衰减率 $r_c-ln mu/tau_a$ 为正。若还有 $c_1 norm{x}^p <= V(x) <= c_2 norm{x}^p$，便得到状态范数的指数衰减；结合类 $cal{"KL"}$ 刻画与窗口 Lyapunov 判据，可得一致全局预渐近稳定性。有限模态多重 Lyapunov 函数也给出相应的统一指数界。

Preisach 阈值三角形 $cal T=lr(\{ (alpha,beta) in bb(R)^2 | 0<=beta<=alpha<=1 \})$ 的面积为 $1/2$。分辨率 $L$ 的均匀网格 $G_L=\{i/L | 0<=i<=L\}$ 有 $L+1$ 个点，三角形内共有 $L(L+1)/2$ 个网格单元。阈值对 $(alpha,beta)$ 的延迟继电器在输入 $u>alpha$ 时取 $1$，在 $u<beta$ 时取 $0$，在 $beta<=u<=alpha$ 时保持原状态。非空输入词 $w$ 从初态 $0$ 依次驱动继电器，得到激活指示 $chi_w$；连续 Preisach 算子为
$ cal P_mu(w)=integral.double_(cal(T)) chi_w(alpha,beta) mu(alpha,beta) thin dif alpha thin dif beta $.
对 $mu in L^2(cal(T))$，它关于 $mu$ 线性，并在权几乎处处非负时取非负值，且满足 $abs(cal P_mu(w))<=1/sqrt(2) norm(mu)_(L^2(cal(T)))$；重复最后输入不改变其值。

#definition[交错极值栈][
设 $alpha$ 为线性序。非空对序列 $Pi=[(M_1,m_1),...,(M_k,m_k)]$ 称为交错极值栈，若 $M_1>dots.c>M_k>=m_k>dots.c>m_1$（$k=1$ 时为 $M_1>=m_1$）。记深度 $|Pi|=k$，当前水平为 $m_k$。输入 $x$ 时，更新 $delta(Pi,x)$ 删除被新极值覆盖的层并更新栈顶，使新当前水平等于 $x$，操作数为 $1+$ 删除层数；若 $x$ 等于原当前水平，则栈不变且代价为 $1$，重复同一输入也不再改变栈。沿非空词迭代得到终栈 $Pi(w)$，其当前水平等于末输入。势能估计 $|delta(Pi,x)|+c(Pi,x)<=|Pi|+2$ 给出总操作数 $<=2|w|-1$；交错链含 $2k-1$ 个不同元素，故有限阈值集上深度还受基数及网格分辨率限制。
]

对栈 $Pi$，令阶梯激活区域 $A(Pi)subset cal T$ 由满足某个 $i$ 有 $m_(i-1)<beta<=m_i$（$m_0=-infinity$）且 $alpha<M_i$ 的点组成，并记 $F_mu(Pi)=integral_(A(Pi)) mu$。

#theorem[Mayergoyz 擦除定理][
对任意非空输入词 $w$ 和任意 $(alpha,beta)in cal T$，继电器在输入 $w$ 后处于激活状态当且仅当 $(alpha,beta)in A(Pi(w))$。因此
$ cal P_mu(w)=integral_(A(Pi(w))) mu(alpha,beta) thin dif alpha thin dif beta =F_mu(Pi(w)) $.
同一逐点一致与因子分解也适用于有限时域输入轨迹和网格词。
]

#proof[
对输入词长度归纳。加入新样本 $x$ 时，继电器只在 $x$ 越过阈值 $alpha$ 或 $beta$ 时翻转，而栈恰在越过栈顶阈值时弹出被覆盖的层；弹出后暴露的下一对阈值正是剩余激活条带的边界。因此两个激活阈值集按相同规则增删，归纳假设给出逐点一致。对三角形积分即得算子分解；轨迹与网格情形是同一论证的特例。
]

由擦除定理，连续 Preisach 算子完全通过极值栈分解。进一步，两个取值于 $[0,1]$ 的栈若诱导相同阶梯区域则相等；栈由其成对成员集合唯一决定，且每个栈都有规范交错词 $w(Pi)$ 使 $Pi(w(Pi))=Pi$，故终栈映射满射。

== 双曲动力系统中的锥场、分裂与线性化

设 $E_s,E_u$ 为实 Banach 空间。对 $gamma>0$，定义 $gamma$-不稳定锥及不稳定 Lipschitz 图
$ cal(C)_gamma^u = lr(\{ (v_s,v_u) in E_s times E_u | norm(v_s) <= gamma norm(v_u) \}), quad Gamma^u(sigma) = lr(\{ (x,y) | x = sigma(y) \}). $
稳定图类似。若两图的 Lipschitz 常数乘积小于 $1$，则其横截相交于唯一点。称映射 $F$ 为 $(gamma,mu)$-锥扩张，若它把锥内点对的差仍送入该锥，并把 $E_u$ 分量之差至少放大 $mu$ 倍。

考察分块扰动
$ F(x,y) = lr(A_s x + N_1(x,y), A_u y + N_2(x,y)). $

#theorem[全局 Hadamard–Perron 图变换][
  设 $0 < gamma <= 1$，$N$ 为 $epsilon.alt$-Lipschitz，$norm(A_s) <= alpha$，且对一切 $y_1,y_2$ 有 $norm(A_u y_1 - A_u y_2) >= beta norm(y_1-y_2)$。若 $beta - epsilon > 1$ 且 $theta = alpha + epsilon (1+gamma) < 1$，则 $F$ 具有均匀不稳定锥扩张；图变换在有界 $gamma$-Lipschitz 函数空间上以 $theta$ 压缩，其唯一不动点 $sigma_0$ 给出 $F$ 不变的唯一不稳定图 $Gamma^u(sigma_0)$。
]
#proof[
  关键是把一个图送到其 $F$-像所确定的图。锥条件保证像仍横截，$beta-epsilon$ 的下界控制新斜率的 Lipschitz 常数，而 $A_s$ 与扰动估计给出压缩率 $theta$；不动点方程正是图的不变性。
]

在双曲不动点附近，径向截断把 $C^1$ 余项化为全局有界 Lipschitz 扰动，故得到与线性稳定、不稳定子空间相切的局部流形。若中心方向不必收缩，只需 $norm(A_(c s)) <= alpha < beta$、$norm(A_u^(-1)) <= beta^(-1)$ 且 $beta > 1$；此时图不变性仍成立，且一切 $E_u$ 分量有界的正轨道都落在所得中心稳定图上。

称自同构 $T$ 与幂等投影 $P$ 具有离散指数二分，若 $T P = P T$，且存在 $C >= 1$、$0 < lambda < 1$ 使
$ norm(T^n(P v)) <= C lambda^n norm(v), quad norm((T^(-1))^n (v-P v)) <= C lambda^n norm(v) $
对所有 $n in bb(N)$、$v in E$ 成立。

#theorem[指数二分、适应范数与 Green 算子][
  此时 $op("range") P$ 恰为前向轨道有界的向量集合，$op("ker") P$ 恰为后向轨道有界者，而双边有界轨道只有零轨道。Mather 适应范数在 $lambda <= rho$ 时与原有范数等价，并使一步收缩不超过 $rho$。对有界双边序列上的差分算子 $Delta_T eta(n) = eta(n) - T eta(n-1)$，由前向、后向两个收敛级数拼成的 Green 算子是它的连续线性逆。
]

对双无限线性自同构余循环 $T(i)$ 及参考分裂 $Phi : E_s times E_u -> V$，若存在 $(alpha,beta,mu)$-不变锥场，其中 $0<alpha<1$、$0<beta<1$、$mu>1$，则有如下分裂。

#theorem[Alekseev 锥场分裂][
  存在 $delta>0$ 及双无限 $T$-不变直和分裂 $V = E_u(i) + E_s(i)$。不稳定空间由 $alpha$-有界极限斜率 $L : E_u -> E_s$ 生成，维数保持，并在反向以 $mu$ 收缩；稳定空间由时间反演得到。时间反演交换 $alpha,beta$ 而保持 $mu$，两类子空间具有统一角分离 $delta$。
]

#theorem[Moser 同伦与 Hartman–Grobman 线性化][
  设 $T$ 具有离散指数二分，$phi$ 为有界 $L$-Lipschitz 扰动。若 $L norm(T^(-1)) < 1$ 且 $kappa = C frac(1+lambda, 1-lambda) L < 1$，则存在唯一有界连续位移 $w$，使 $H = "id" + w$ 把 $T$ 与 $x -> T x + phi(x)$ 拓扑共轭。相应伪轨道有唯一有界双无限轨道，其偏差不超过 $C frac(1+lambda, (1-lambda)(1-kappa)) delta$。
]
#proof[
  同伦方程通过余边界算子 $w -> w circle.small g - T circle.small w$ 化为不动点问题；二分给出的级数逆使其连续，而 $kappa<1$ 使其成为压缩。沿同伦参数延拓即得所要求的共轭。
]

连续时间版本以连续指数二分和 Duhamel 变分公式替代上述离散工具，时间 $1$ 采样把连续二分化为离散二分。$C^1$ 向量场在双曲平衡点附近经光滑截断化为全局 Lipschitz 扰动，因此局部流与该线性流拓扑共轭；非双曲情形如 $f(u)=-u^3$ 则不然。

紧致 $C^1$ 黎曼流形上的 Anosov 微分同胚具有连续且 $D f$-不变的稳定、不稳定子丛，并满足
$ norm(D f^n v_s) <= C lambda^n norm(v_s), quad norm(D f^(-n) v_u) <= C lambda^n norm(v_u). $
若只要求中心稳定方向相对于不稳定方向受支配，即对 $v in op("ker") P$、$v_u in op("range") P$ 有
$ norm(D f^n v) norm(v_u) <= C lambda^n norm(D f^n v_u) norm(v), $
则称 $f$ 部分双曲。

#theorem[Anosov 与部分双曲性][
  Anosov 性在取逆下保持，补充投影为 $"id" - P$；Anosov 性与部分双曲性均在受控直积下封闭。紧致流形上每个 $C^1$ 自映射及每个 Anosov 微分同胚都全局 Lipschitz。阿诺德猫映射给出非恒等 Anosov 例子，其与恒等映射的直积是部分双曲而非 Anosov 的例子；恒等映射在任何非平凡流形上均不满足这两类双曲性。
]

有限维空间还可按特征根位于闭单位圆内外作谱分裂，并借助适应范数把稳定与不稳定尺度分离到 $1<rho<beta$；极小多项式有单位圆外根时不稳定部非平凡。此分裂给出局部中心稳定图。特征根全在开单位圆盘内时为 Schur 稳定，相应不动点局部吸引，这是离散间接 Lyapunov 定理。

#theorem[鞍点避免][
  设 $F$ 是有限维实赋范 Borel 空间上的 $C^1$ 映射，导数处处可逆，且某不动点的线性化在单位圆外有复特征根。则关于任意加法 Haar 测度，该不动点的收敛吸引域为零测集；对绝对连续测度亦然。连续流中把条件换为正实部特征根，乘积球面上的相应均匀测度也满足同样结论。
]

例如线性鞍点 $(x,y) -> (x/2, 2y)$ 的吸引域确实零测；恒等映射说明严格不稳定假设不可省。逆跟踪则研究伪轨与真轨的相互逼近：$delta$-方法为每个起点指定一条从它出发的 $delta$-伪轨，方法类完备性保证此类非空；$cal(T)$-逆跟踪要求任一方法逼近每条真轨，兼有通常跟踪即双跟踪。连续步方法类总完备，尺度离散化与 Baire 判据把性质化为可数交的剩余集；区间上常零映射双跟踪，而恒等映射既无通常跟踪也无连续步逆跟踪。

== 区间重排动力学与无限维吸引子

#definition[区间重排系综][
设 $cal(A)$ 为有限字母表，$cal(A) times \{ "b", "e" \}$ 上的置换 $sigma$ 称为区间重排方案。端点向量 $x$ 若满足
$ x_(sigma(alpha, "b")) - x_(alpha, "b") = x_(alpha, "e") - x_(sigma(alpha, "e")) $
对所有 $alpha$ 成立，则称其被 $sigma$ 允许；当长度
$ v_alpha = x_(sigma(alpha, "b")) - x_(alpha, "b") $
全为正时，称 $(sigma, x)$ 为正区间重排系综。若 $sigma$ 的每个循环只有一个从 $"b"$ 到 $"e"$ 的转移，则称方案为双弧型；正的双弧型称为区间交换型。对偶方案由
$ sigma^*(alpha, "b") = sigma(alpha, "e") $
定义；若 $sigma$ 与其对偶均为区间交换型，则称 $sigma$ 为旋转型。
]

#theorem[循环平衡判据][
有限字母表上的方案 $sigma$ 为正，当且仅当存在严格正的长度向量 $v : cal(A) -> bb(R)$，使得沿 $sigma$ 的每个循环，按起点取正、终点取负所得的有符号和为零。
]

#proof[必要性由沿循环求和消去中间端点得到；充分性则沿各循环以这些长度递推端点，循环平衡保证回到起点，最后作整体平移即可。]

对偶是对合并保持旋转型；双弧循环的两条有序弧给出相空间上的分段线性位移，在正情形下为双射。四种基本的 Rauzy--Veech 型诱导步把正向作用与逆向作用联系起来，对偶将一步诱导变为逆步。

若 $[c, d] subset.eq f([a, b])$ 且 $c <= d$，称 $[a, b]$ 经 $f$ 覆盖 $[c, d]$。

#theorem[覆盖拉回与符号强迫][
连续映射的区间覆盖可精确拉回子区间。沿有限覆盖链反复拉回可得到指定符号的轨道；链闭合得到周期点，链无限得到给定行程。若两两不交的区间族中每个区间都覆盖每个区间，则编码半共轭于单边移位；有限非平凡指标时实现所有符号序列与所有最小周期，且拓扑熵至少为 $op("log") abs(iota)$。
]

#proof[精确拉回由介值定理实现：在源区间中截取目标端点原像之间的子区间。对覆盖链逐级拉回并在紧区间取嵌套交，得到指定行程；闭链的极限点为周期点。马蹄的编码集是柱集之交，与单边移位半共轭；长度 $n$ 的符号词全部可实现，故给出全部周期与熵下界。]

分段单调映射的最小单调段数称为圈数；圈数在复合下可乘，迭代对数由 Fekete 引理收敛到指数增长率，且总变差不超过 $2M$ 乘以圈数。函数 $x sin(1/x)$ 说明连续并不保证分段单调。

#theorem[三周期强迫][
连续区间自映射若具有最小周期 $3$ 的点，则具有每个最小周期 $n >= 1$ 的周期点，并存在不可数 Li--Yorke 混沌集；其拓扑熵满足
$ h_("top") >= op("log") phi, quad phi = frac(1 + sqrt(5), 2). $
非退化区间上的连续自映射为 Devaney 混沌，当且仅当它拓扑传递。
]

#proof[三周期轨道产生相互覆盖的区间链，从而得到两符号马蹄；上一结论给出全部周期与不可数混沌集。相应覆盖矩阵的 Perron 特征值为黄金分割率，故给出熵下界。]

光滑理论由 Schwarzian 导数控制：在正则点令
$ S(f) = frac(f''', f') - frac(3, 2) (frac(f'', f'))^2, $
临界点处延拓为零。它在复合与迭代下满足链式法则，Möbius 变换使其为零，负 Schwarzian 在复合下封闭；非正 Schwarzian 映射扩张四点交比并满足 Koebe 有界失真。

#theorem[负 Schwarzian 的全局结构][
设 $f : bb(R) -> bb(R)$ 连续、具有界位移 $abs(f(x) - x) <= M$，且在 $bb(R)$ 上具有负 Schwarzian。则非后临界周期点均为双曲点，吸引域在 $bb(R)$ 中稠密，其补集与不含临界点的紧不变排斥集均为 Lebesgue 零测集；在无临界点的区间上，$abs(f')$ 不在内点取得局部极小值。
]

该结论由 Singer 导数极小值原理、链式法则以及可数临界集的零测集拉回组合得到。特别地，帐篷映射 $T(x) = 1 - abs(2x - 1)$ 在 $[0, 1]$ 上拓扑精确、混合且 Li--Yorke 混沌，拓扑熵为 $op("log") 2$；Ulam--von Neumann 映射将其共轭到 $L_4(x) = 4x(1 - x)$，故 $L_4$ 具有相同熵，保持反正弦测度且对该测度遍历。Farey 映射的正周期点均为无理数，其反分支迭代收敛到黄金分割倒数。

无限维情形以两参数演化过程 $U(t, s)$ 取代半群，满足 $U(t, t)$ 为恒等映射以及 $U(t, tau) U(tau, s) = U(t, s)$（$s <= tau <= t$）。对过去有界族 $D$，其拉回 $omega$-极限由 $U(t, t - tau)$ 在 $tau -> infinity$ 时的聚点组成。

#theorem[拉回吸引子存在唯一性][
设 $H$ 为度量空间，$U$ 为演化过程。若存在过去有界且拉回吸收所有过去有界族的 $B$，以及紧族 $K$ 拉回吸引 $B$，则存在唯一紧的有界宇宙拉回吸引子 $A$；每个 $A(t)$ 恰为所有过去有界完备轨道在时刻 $t$ 的取值集合。限制到闭不变子集时结论保持，开不变子集则可能失去紧吸引子。
]

#proof[取 $A(t) = omega_("pb")(B, t)$。吸收性与 $K$ 的紧吸引保证该集合非空紧致且严格不变；任一过去有界族最终进入 $B$，故被 $A$ 拉回吸引。若两个紧吸引子并存，互相拉回吸引迫使二者相等；完备轨道刻画由向后逐时刻取紧纤维中的极限得到。]

在赋范空间，Kuratowski 非紧测度的零值等价于全有界，Darbo 定理断言凸包不改变它，Riesz 下界说明无限维闭球测度为正；$alpha$-压缩半群因而渐近光滑并有唯一紧全局吸引子。随机情形由可测流、余循环与缓增随机集表述，Crauel 唯一性及 Bates--Lisei--Lu、Han--Shen--Zhou 存在定理给出全局随机吸引子；决定观测与 Foias--Prodi 估计则保证有限模态观测下的同步。

== 区间映射：覆盖、β-展开与热力学形式

#definition[区间覆盖与马蹄][
对 $f: bb(R) -> bb(R)$，若 $J subset.eq f(I)$，称区间 $I$ 被覆盖到 $J$；逐项满足此关系的有限序列称为覆盖链，首尾相同者称为周期覆盖环。两紧区间的四个相互覆盖关系均成立时称为半马蹄；若二者不交，则称为拓扑马蹄。
]

由介值定理，连续映射在值域跨越 $[c,d]$ 时便产生覆盖；自覆盖区间含不动点，迭代自覆盖给出周期点，沿有限覆盖链拉回则可实现任意终点和周期行程。

#theorem[周期强迫与符号编码][
将正整数写成 $n=2^(v_2(n))m$，其中 $m$ 为奇数。Sharkovskii 序以 $3$ 为最小元。若连续映射 $f$ 有极小周期 $3$ 的点，则每个正整数都是 $f$ 的某个周期点的极小周期。更一般地，闭合覆盖链实现周期行程；拓扑马蹄的二进制编码是到单边移位的满射，因而所有正周期均出现。
]
#proof[
把三点周期轨道按大小排列，覆盖关系的二择一迫使两个子区间形成周期三覆盖型，沿覆盖链拉回即得各周期的闭合轨道。马蹄情形对任意周期字拉回相应分支，因两区间不交，所得轨道的极小周期得以保留。
]

满帐篷映射 $T_2(x)=min(2x,2-2x)$ 与满 Logistic 映射 $L_4(x)=4x(1-x)$ 各具所有正极小周期；$h(x)=sin(pi x/2)^2$ 是 $T_2$ 到 $L_4$ 的全局半共轭，并在 $[0,1]$ 上双射地传递各极小周期的点。

对 $beta>1$，令 $T_beta(x)=beta x-floor(beta x)$，其分支为 $[k/beta,min((k+1)/beta,1))$。若 $beta_k>1$ 且前缀乘积趋于无穷，称 $(beta_k)$ 为 Cantor 实基；$x$ 的表示指
$ x = sum_(k=0)^infinity a_k / product_(i=0)^k beta_i. $
贪婪算法取 $d_k=floor(beta_k r_k)$、$r_(k+1)=beta_k r_k-d_k$。在发散条件下，贪婪展开存在、字典序极大且唯一确定 $x$；准贪婪展开则刻画可行数字序列。

#theorem[Parry 测度与唯一不变密度][
置 $T_beta^*(y)=beta y-max(ceil(beta y)-1,0)$、$b_n=(T_beta^*)^(n)(1)$，并令
$ rho_beta(x)=sum_(n=0)^infinity beta^(-n) bold(1)_((-infinity,b_n))(x). $
归一化密度定义概率测度 $mu_beta$。则 $mu_beta$ 不变且遍历，并且是唯一的绝对连续不变概率测度；它等于 $[0,1)$ 上的勒贝格测度当且仅当 $beta$ 为整数 $m>=2$。两个非整数基的 Parry 测度相等，当且仅当较大者比较小者大 $1$ 且较小者满足相应二次整数关系；黄金比与 $(3+sqrt(5))/2$ 即为例子。Pisot 数均为 Parry 数，其有理域中的轨道最终周期。
]
#proof[
按上轨道 $b_n$ 分割 $[0,1)$ 并逐分支作变量替换，可得密度的不变方程；拓扑精确性与有界变差空间上的压缩迫使不变密度唯一并给出遍历性。测度相等的判断化为两个右连续密度逐点相等，再比较其跳跃点即可。
]

对 $1<beta<=2$，记 $U_beta$ 为恰有一个二进 $beta$-展开的点集。它不交于转换区间，且在 $1<beta<2$ 时无处稠密、零测度。Thue–Morse 移位序列定义 Komornik–Loreti 常数 $beta_*$：相应级数在 $beta_*$ 处等于 $1$，且 $(1+sqrt(5))/2<beta_*<2$；当 $beta_*<beta<2$ 时，$U_beta$ 在尾部区间中不可数。作为符号编码的几何对应，实直线任意子集的 Hausdorff 维数不超过 $1$，具有正外勒贝格测度时等于 $1$；质量分布原理与齐次压缩 Cantor 树给出中三分 Cantor 型构造的维数下界。

若断点组 $b$ 从 $0$ 严格递增到 $1$，且 $T$ 在每段开分支上连续严格单调并保持 $[0,1)$，称其分段严格单调；分支逆记为 $tau_i$。秩 $n$ 开柱集由前 $n$ 次迭代依次落入指定开分支的点组成，柱变差是同一柱内函数值差的上确界。

#theorem[生成分割与柱变差][
若 $T$ 在 $[0,1)$ 上拓扑精确，则开柱集的最大直径趋于零，断点与开分支组成的族生成与 Borel $sigma$-代数一致的单边动力 $sigma$-代数，故对每个 Borel 测度都是生成分割。若 $T$ 以速率 $gamma>1$ 一致膨胀，则秩 $n$ 柱集直径不超过 $gamma^(-n)$；于是任意 Hölder 观测函数对每个 $p>0$ 都有 $p$ 次可和柱变差，特别地柱变差可和。
]
#proof[
拓扑精确性保证任意非空开集经若干次迭代覆盖全空间，故充分高阶的柱集必落入给定邻域，最大直径因此趋于零；有限分支数使这些柱集生成整个 Borel $sigma$-代数。膨胀条件下逆分支每步至多压缩 $1\/gamma$，故直径几何衰减；Hölder 条件把同一柱内的振幅控制为直径的 $alpha$ 次方，从而得到可和性。
]

对势函数 $phi$，Ruelle 转移和定义为
$ (cal(L)_(T,phi) w)(x)=sum_(y in [0,1), T(y)=x) exp(phi(y)) w(y), $
并在 $[0,1)$ 的有界变差空间上取范数
$ norm(w)=op("Var")(w)+integral_0^1 |w(x)| dif x. $

#theorem[Ruelle–Perron–Frobenius 谱隙][
设 $T$ 拓扑精确且分段严格单调，$phi$ 连续有界变差，并满足势上增长率严格小于体积增长率的压力间隙。则存在唯一的 $phi$-平衡态：存在非原子共形特征测度 $nu$、严格正的有界变差特征函数 $h$ 及 $lambda>0$，使 $cal(L)_(T,phi)h=lambda h$，且归一的 $h nu$ 为唯一平衡态。转移算子在余特征方向上具谱隙，从而有界变差观测与 $L^1$ 观测的相关按几何速率衰减。
]
#proof[
转移算子保持有界变差，其变差部分受各分支上的 Lasota–Yorke 估计控制，积分部分由平均增长控制；压力间隙使修正算子把正锥压入有限射影直径。Birkhoff 锥压缩于是给出几何衰减与孤立单特征值，Patterson–Sullivan 构造给出非原子特征测度；对零均值部分求和即得相关衰减。
]

同一生成分割使柯尔莫哥洛夫–西奈熵满足 Rokhlin 公式，并可写成各分支条件概率与转移权重的相对熵；由此得到自由能恒等式、变分非正性、等号刻画及单步 Pinsker 估计。对倍乘映射与零势，压力为 $log 2$，受限勒贝格测度为唯一平衡态。

== 区间映射：斜积、高斯映射与 Lasota–Yorke 理论

#definition[压缩纤维斜积][
设 $X,Y$ 为度量空间，$f:X arrow.r X$，$g:X times Y arrow.r Y$。三角斜积自映射为
$ F(x,y)=(f(x),g(x,y)) $。
若 $S subset X$ 为 $f$-正向不变，$K subset Y$ 非空闭，每个纤维映射 $g(x,dot.op)$（$x in S$）均将 $K$ 映入 $K$ 且为 Lipschitz 常数 $q<1$ 的压缩，则称该斜积为压缩纤维斜积。
]

#theorem[周期提升与吸引域提升][
在压缩纤维条件下，对 $f$ 的任意正周期基点 $x_0 in S$，存在唯一 $y_0 in K$ 使 $(x_0,y_0)$ 成为该斜积的同一周期提升。进一步，若轨道基点趋于这一周期基点轨道，则相应纤维轨道趋于提升周期轨道；特别地，从同一基点出发的两条纤维轨道渐近同步，其距离按 $q^m$ 衰减。
]

#proof[
关键是 $n$ 步纤维映射仍为 $K$ 到自身的压缩，其 Lipschitz 常数为 $q^n$，故压缩映射原理给出唯一不动点 $y_0$。沿周期基点轨道循环该不动点即得周期提升，压缩性同时给出唯一性。对于吸引域中的轨道，基点进入周期邻域后，每一步的纤维偏差均由 $q$ 乘以前一步偏差控制，迭代并令步数趋于无穷便得到同步与收敛。
]

对无理数 $x in I=(0,1) without bb(Q)$，令 $T(x)=lr(\{1/x\})$ 为高斯映射，$a_n(x)$ 为其连分数部分商，$I_n(a_1,dots,a_n)$ 为相应柱集。设 $q_n$ 为连分数收敛分母，则莫比乌斯参数化给出
$ |(T^n)'(x)|=(q_n+q_(n-1)T^n(x))^2. $
于是
$ q_n^2 <= |(T^n)'(x)| <= (q_n+q_(n-1))^2 <= 4q_n^2, $
故同一 $n$ 级柱集内任意两点的导数比不超过 $4$，对数畸变不超过 $log 4$，且柱集直径与 $q_n^(-2)$ 同阶。类似地，相差至少两级的闭柱集含于较浅的开柱集，而前缀不同的柱集彼此分离；此外 $log|(T^n)'|$ 是 $log|T'|$ 的 Birkhoff 和。

#theorem[Hirst 维数上界][
设 $B subset bb(N)$，$E(B)$ 为所有满足 $a_n(x) in B$ 且 $a_n(x) arrow.r infinity$ 的 $x in I$。定义收敛指数
$ tau(B)=inf \{ s >= 0 | sum_(k in B) k^(-s) < infinity \}. $
则对任意 $s>tau(B)/2$，有 $cal(H)^s(E(B))=0$，从而
$ op("dim")_H E(B) <= tau(B)/2. $
特别地，取 $B=bb(N)_+$、$B={k^b}$ 与 $B={2^k}$，分别得到上界 $1/2$、$1/(2b)$ 与 $0$。
]

由此进入高斯测度的 Lyapunov 理论。对 $bb(R)$ 上的 Borel 测度 $mu$，定义
$ chi(mu)=integral_I (-2 log x) dif mu(x). $
由导数公式，它等于 $integral_I log|T'(x)| dif mu(x)$。当 $mu$ 支撑在有限个一级柱集的并上时，$chi(mu)$ 有限，并可由各柱集上的对数积分给出上下界。

若 $B_0 subset bb(N)$ 有限，$p$ 为 $B_0$ 上的概率测度，则连分数编码映射 $pi:B_0^bb(N) arrow.r I$ 的像紧且与 $T$ 半共轭。推前测度 $mu=pi_*(p^bb(N))$ 是 $T$-不变且遍历的 Bernoulli 测度；柱集质量等于逐位概率之积，其 Kolmogorov–Sinai 熵为 $sum_(k in B_0)-p(k)log p(k)$，典型柱集的频率由该熵决定。

下面转向绝对连续不变测度。对 $L^1(mu)$ 上的 Markov 算子 $P$，Lasota–Mackey 下界渐近稳定性断言：在正下界条件下，概率密度的迭代在 $L^1$ 中收敛到唯一的归一化不变密度 $f_*$。若 $P$ 与可测映射 $T$ 满足 Perron–Frobenius 对偶，则此收敛推出 $T$ 的 Rokhlin 精确性，并保证绝对连续不变概率测度唯一且等于 $f_* mu$。

#theorem[分段凸扩张映射的 Lasota–Yorke 定理][
设 $T:[0,1) arrow.r [0,1)$ 关于分区 $0=a_0<a_1<dots<a_K=1$ 分段凸，在每个 $[a_k,a_(k+1))$ 上严格递增且左端点的右导数大于 $1$。则 $T$ 存在唯一绝对连续不变概率测度，其密度 $f_*$ 可测、非负、有界并在 $[0,1)$ 上单调不增；并且对每个概率密度 $f$，Perron–Frobenius 迭代 $P^n f$ 在 $L^1(0,1)$ 中收敛到 $f_*$。
]

#proof[
关键是选取 $s in (0,1)$，使各逆分支满足 $t^s w_k(t) <= gamma psi_k(t)^s$ 且 $gamma<1$，其中 $psi_k$ 为逆分支，$w_k$ 为其右导数。于是 $s$ 加权正变差在 $P$ 下按因子 $gamma$ 收缩，结合拉回公式得到一致最终上界与正下界。对迭代平均应用 Helly 选择定理，取极限即得单调不增的不变密度；下界稳定性再给出唯一性与 $L^1$ 收敛。
]

倍增映射 $x arrow.r 2x$（模 $1$）关于分区 $0,1/2,1$ 给出满足条件的基本例子；恒等映射因其左端点右导数为 $1$，不满足扩张条件。

== 迭代函数系统及其吸引子

设 $iota$ 为有限字母表，$m >= 1$。深度 $r$ 的树码层 $Omega_(r+1)(iota,m)$ 是路径集 $("Fin" r -> "Fin" m)$ 到 $iota$ 的函数，记前缀空间
$ P_k(iota,m) = product_(r < k) Omega_(r+1)(iota,m), $
无限树码空间
$ Omega(iota,m) = product_(r in bb(N)) Omega_(r+1)(iota,m). $
当 $m=1$ 时，它们分别等价于 $iota$、$iota^k$ 与 $iota^(bb(N))$。递归乘积 $X_0=X$、$X_(k+1)=("Fin" m -> X_k)$ 在一致伪度量下等距于 $(("Fin" k -> "Fin" m) -> X)$。

#definition[广义迭代函数系统][
设 $f : iota -> ("Fin" m -> X) -> X$。按树码前缀 $alpha in P_k(iota,m)$ 递归定义复合映射 $f_alpha : (("Fin" k -> "Fin" m) -> X) -> X$，其值为逐层代入 $f$。若每个分支 $f_a$ 都是 $r$-Lipschitz（$r<1$），则称 $f$ 为双曲 $m$ 元广义迭代函数系统；更一般地，若每个分支满足 Matkowski 比较函数收缩，则称其为一致 $phi$-系统。对角集合算子定义为
$ cal(U)_f(S) = union.big_(a in iota) f_a(S^m). $
]

#theorem[柱集逼近][
设 $f$ 为有限非空双曲或一致 Matkowski 广义系统，$A in cal(K)(X)$ 满足 $cal(U)_f(A)=A$。对任意深度 $k$，令 $A_alpha=f_alpha(A^k)$（$alpha in P_k(iota,m)$），则
$ A = union.big_(alpha in P_k(iota,m)) A_alpha, quad "diam"(A_alpha) -> 0. $
若 $D subset.eq X$ 非空有界，则柱集图像 $D_alpha=f_alpha(D^k)$ 满足
$ "diam"(D_alpha) -> 0, quad d_H(A, union.big_(alpha in P_k(iota,m)) D_alpha) -> 0. $
当 $m=1$ 时，所得吸引子与经典 Hutchinson 吸引子一致。
]
#proof[
关键是把树的递归分解与不动点方程反复迭代。每个分支的比较收缩经 $k$ 层复合后给出 $f_alpha$ 的 $k$ 次迭代收缩，从 $cal(U)_f(A)=A$ 逐层展开即得柱集分解。又因柱集直径趋于零且 $A$ 紧，任意点可由相应柱集逼近，从而得到 Hausdorff 收敛。将 $m=1$ 的树路径唯一性代入，即化为经典迭代函数系统。
]

#definition[双曲迭代函数系统与开集条件][
设 $X$ 为伪度量空间，$w : iota -> X -> X$。若存在 $r<1$ 使每个 $w_i$ 为 $r$-Lipschitz，则称 $w$ 为双曲迭代函数系统，并记 $cal(H)_w(B)=union.big_(i in iota) w_i(B)$。若存在非空有界开集 $U$ 使 $w_i(U) subset.eq U$ 且各 $w_i(U)$ 两两不交，则称其满足开集条件。对概率权 $p_i >= 0$、$sum_(i in iota) p_i = 1$，编码映射 $pi : (bb(N) -> iota) -> A$ 的 Bernoulli 推前给出不变测度。
]

#theorem[Hutchinson–Barnsley 吸引子与不变测度][
设 $X$ 非空完备，$iota$ 有限非空，$w$ 双曲。则在非空紧子集空间 $cal(K)(X)$ 上，$cal(H)_w$ 是以 $r$ 为压缩因子的严格压缩，因而存在唯一 $A in cal(K)(X)$ 满足
$ A = union.big_(i in iota) w_i(A), $
且任意初始紧集 $B_0$ 的迭代 $cal(H)_w^n(B_0)$ 按 Hausdorff 距离收敛到 $A$，并有几何误差界。每个分支不动点属于 $A$；更一般地，Williams 定理断言 $A$ 是所有非空有限字复合不动点集的闭包。若 $p_i >= 0$、$sum_(i in iota) p_i = 1$，则不变概率测度 $mu$ 唯一，满足
$ mu = sum_(i in iota) p_i (w_i)_* mu, $
其支集包含于 $A$，且当所有 $p_i > 0$ 时支集等于 $A$。
]
#proof[
在 Hausdorff 度量下，每支 $w_i$ 的 $r$-Lipschitz 性给出 $cal(H)_w$ 的 $r$-Lipschitz 估计；紧集空间完备，故 Banach 不动点定理给出唯一性、迭代收敛及误差界。循环展开不动点方程得 $A=union.big_(abs(u)=k) w_u(A)$，再结合柱集直径趋零，可得有限字不动点的稠密性。测度的存在由编码映射推前得到，迭代平移不变性给出自相似方程；由柱集逼近可验证满足该方程的概率测度唯一，而正权使每个柱集具有正测度，故支集充满 $A$。
]

上述论证可沿三条方向扩展。其一为随机迭代：若随机参数 $theta$ 依概率 $p$ 取值且平均压缩因子 $r<1$，则在 Wasserstein–1 空间中存在唯一平稳 Hutchinson 测度；Monge–Kantorovich 对偶把该距离写成 Lipschitz 函数积分之差的上确界。若随机收缩仅以柱集直径趋零表述，则仍可得到连续符号编码、紧吸引子及其像测度。其二为图导向系统：有限有向多重图上，每个顶点至少有一条出边、每条边为压缩映射时，紧集族空间上的图导向 Hutchinson 算子有唯一不动点族 $(D_i)$，并满足
$ D_i = union.big_(w in Gamma_k(i)) Phi_w(D_(T_i(w))); $
关联矩阵的右特征向量给出柱集权与参考测度的一致性。其三为无穷系统：对闭有界子集空间上的有界双曲族，闭包型 Hutchinson 算子有唯一闭有界吸引子，迭代按 Hausdorff 距离收敛；有限情形与紧吸引子一致，混合轨道系统则对每个种子给出点态吸引子，连续符号投影的像在吸引子中稠密并满足前缀压缩估计。

在 Vietoris 拓扑下，有限连续系统的 Hutchinson 算子连续；若某紧集存在开邻域，使所有包含于该邻域的紧集初值均收敛到它，则得严格吸引子，其吸引域为最大吸引开邻域，且双曲情形的紧吸引子具有全吸引域。Hata 判据指出：有限非空双曲系统的一胞腔交叠图连通当且仅当吸引子连通；两支系统若分支在吸引子上单射，则吸引子或连通，或当两胞腔不交时全不连通，中三分 Cantor 集是后者的例子。把“对每个相容度量均拓扑收缩”的有限连续覆盖称为拓扑分形，则 Peano 连续统是否为拓扑分形即 Hata 猜想。

最后，在 $bb(R)^d$ 中，对满足开集条件的有限相似收缩系统，Moran 公式给出吸引子的 Hausdorff 维数与上盒维数均等于由 $sum_i c_i^s = 1$ 确定的 $s$；无开集条件时可用 Hochman 指数分离条件排除精确重叠，并以二元 $L^q$ 维数、Fourier 多项式衰减刻画自相似测度。特别地，Shmerkin–Solomyak 卷积定理表明：若 $mu$ 的 Hausdorff 维数为 $1$，而 $nu$ 具有多项式 Fourier 衰减，则 $mu * nu$ 绝对连续。

== 迭代函数系统的维数界与分形插值

设 $X$ 为完备度量空间，$Phi=(phi_i)_(i in iota)$ 为有限收缩相似族，相似比为 $r_i in (0,1)$。记词映射为 $phi_w=phi_(i_1) compose ... compose phi_(i_n)$，极限集 $K$ 满足
$ K = union.big_(i in iota) phi_i(K). $
均匀情形 $r_i=r$ 时，相似维数为
$ s = frac(op("log") abs(iota), op("log")(1/r)), $
符号编码 $pi: iota^bb(N) -> K$ 给出逐前缀收敛。若把分支换成有限状态自动机的允许游走并限制状态，便得到图导向极限集。

#theorem[图导向系统的莫尔丁–威廉姆斯维数][设 $B$ 为有限状态有限字母的满接受 Büchi 自动机，$A$ 为邻接矩阵，收缩相似比为 $r$。若 $B$ 不可约且系统满足有界游走命中重数，则状态极限集的豪斯多夫维数为
$ op("dim")_H(K) = frac(op("log") rho(A), op("log")(1/r)). $
在一般可约情形，该维数仍是代数整数；复高斯整数和整数进位制下的加权和单射性给出有界重数的可用判据。]

在概率加权情形，伯努利推前测度的维数不超过 $h(p)/chi(p,r)$，其中 $h$ 为香农熵、$chi$ 为李雅普诺夫指数；对双曲系统，不变测度存在唯一并支撑在吸引子上。

#definition[非自治共形迭代函数系统][设 $Omega subset bb(C)$ 是有界非空凸开集，$I_n$ 为有限非空字母集，$Phi_(n,i):Omega -> bb(C)$ 全纯单叶并连续延拓到闭包，满足各代柱集两两不交且分支像的闭包包含于 $Omega$。令 $F_w$ 为词 $w$ 的前缀复合，极限集为
$ J = inter.big_(n>=0) union.big_(w in I_(n+1)) F_w(Omega). $
对 $t in bb(R)$，置
$ Z_n(t)=sum_(w in I_n) norm(F'_w)_infinity^t, quad P(t)= "liminf"_(n->infinity) frac(1,n) op("log") Z_n(t), $
并定义鲍文维数 $s_B=inf lr(\{ t >= 0 | P(t)<0 \})$。]

#theorem[非自治鲍文公式][若 $op("log") abs(I_n)/(n+1) -> 0$，则
$ op("dim")_H(J) = s_B, $
且平面中 $0 <= s_B <= 2$。]
#proof[关键是压力的单调性与面积填充。由 $Z_n(2)<=C^2$ 得 $P(2)<=0$，从而 $t>2$ 时 $P(t)<0$；柱集覆盖给出维数上界，而一致有界的凸锥重数配合弗罗斯特曼型质量分布给出下界。]

#definition[分形插值函数][设 $p_0<...<p_M$，$q_k in E$，其中 $E$ 为实巴拿赫空间。对 $i=0,...,M-1$ 令
$ a_i=frac(p_(i+1)-p_i, p_M-p_0), quad S_i(t)=a_i t+b_i, $
使 $S_i$ 将 $[p_0,p_M]$ 映到 $[p_i,p_(i+1)]$。设垂直压缩 $abs(alpha_i)<1$，且 $V_i:[p_0,p_M]->E$ 满足端点连接
$ alpha_i q_0+V_i(p_0)=q_i, quad alpha_i q_M+V_i(p_M)=q_(i+1). $
则存在唯一连续函数 $psi$ 满足
$ psi(S_i(t))=alpha_i psi(t)+V_i(t), quad psi(p_k)=q_k. $
其图是斜乘积迭代函数系统的吸引子；将平面映射 $L_n$ 与高度方向组合成 $w_n(x,y,z)=(L_n(x,y),alpha_n z+Q_n(x,y))$，即得空间分形插值图。]

#theorem[巴恩斯利–哈林顿光滑性][设 $p$ 严格递增，$V_i$ 在 $[p_0,p_M]$ 上 $C^n$，各阶导数在节点满足连接条件，且 $abs(alpha_i)<a_i^n$。则 $psi$ 为 $C^n$，且对 $m<=n$，其 $m$ 阶导数满足由 $V_i^((m))$ 和 $alpha_i/a_i^m$ 给出的微分迭代函数系统。]

实值情形下，$1-sum_i a_i alpha_i>0$ 给出积分的闭式；在有限维实赋范空间中，几乎不交仿射分拆下也有相应的哈尔积分公式。

另一方面，对非齐次收缩族，若 $K subset union.big_i w_i(K)$ 有界，各 $w_i$ 为 $r_i$-利普希茨且 $sum_i r_i^s <= 1$，则由停时词覆盖与直径估计得上盒维数和填充维数均不超过 $s$，豪斯多夫维数亦然。强分离条件蕴含强开集条件；在有限维实内积空间中，开集条件下的收缩相似系统满足 $cal(H)^s(K)>0$，且
$ op("dim")_H K = op("dim")_P K = overline(op("dim"))_B K = s, $
其中 $s$ 为相似维数。此即席夫定理及哈钦森–莫兰精确维数重合；强分离条件下的同一结论对任意度量空间成立。可数无限分支时，双曲性由分支利普希茨半范数的一致上确界小于一判定；离散自然数度量空间中的递减闭有界集列表明豪斯多夫距离收敛到交需要紧性。

#example[中间三分之一集][取 $Omega=lr(\{ z in bb(C) | abs(z-1/2)<1 \})$，$I_n=lr(\{0,1\})$，分支为 $frac(z,3)$ 与 $frac(z,3)+frac(2,3)$。此时
$ P(t)=op("log") 2-t op("log") 3, quad s_B=frac(op("log") 2, op("log") 3), $
鲍文公式给出极限集的豪斯多夫维数也是该值。若去掉开集条件，取两个分支都为 $frac(z,3)$，则极限集退化为单点，维数为 $0$，而形式压力维数仍为 $frac(op("log") 2, op("log") 3)$，说明开集条件不可省略。]

== 开普勒轨道运动与 Koopman 算子

设 $E$ 为实内积空间，$mu$ 为引力参数，记内积为 $r · v$；开普勒解指满足 $r'' = g_mu(r)$ 且 $r != 0$ 的可微曲线。

#definition[开普勒状态量与开普勒方程][
开普勒加速度、比机械能、角动量平方与 Laplace--Runge--Lenz 偏心率矢量分别定义为
$ g_mu(r) = - frac(mu, norm(r)^3) r, quad cal(E)_mu(r, v) = frac(norm(v)^2, 2) - frac(mu, norm(r)), $
$ H^2(r, v) = norm(r)^2 norm(v)^2 - (r · v)^2, quad e_mu(r, v) = lr(frac(norm(v)^2, mu) - frac(1, norm(r))) r - frac(r · v, mu) v. $
开普勒方程为 $M_e(E) = E - e sin E$。
]

#theorem[圆锥积分与椭圆轨道][
沿任意开普勒解，$H^2$、$e_mu$ 与 $cal(E)_mu$ 均恒定；三维情形下 $r times v$ 亦恒定。恒有
$ norm(r) + r · e_mu = frac(H^2, mu), quad norm(e_mu)^2 = 1 + frac(2 cal(E)_mu H^2, mu^2). $
若 $mu != 0$ 且 $r, v$ 线性无关，则 $cal(E)_mu < 0$ 当且仅当 $norm(e_mu) < 1$。此时半长轴 $a = -mu / (2 cal(E)_mu)$ 为正，周期 $T = 2 pi sqrt(a^3 / mu)$。每个 $mu > 0$、线性无关且 $cal(E)_mu < 0$ 的初值都有全局光滑周期解，其近焦点形式为
$ r(t) = a (cos E(t) - e) p + a sqrt(1 - e^2) sin E(t) q, quad E(t) = E_e(n t + M_0), $
其中 $n = sqrt(mu / a^3)$。
]
#proof[
对 $H^2$ 与 $e_mu$ 直接求导，并用 $r'' = -(mu / norm(r)^3) r$ 消去加速度项，即得守恒性；圆锥关系来自 $r · e_mu$ 的展开，能量—偏心率恒等式来自 $norm(e_mu)^2$ 的展开。负能量保证有界性，配合非共线条件得到椭圆周期解。
]

共轴圆轨道脉冲转移由活力公式给出 Hohmann 费用、外双椭圆费用与双抛物极限。Hohmann 与双抛物极限的临界半径比 $sigma_1$ 唯一，且 $11.938 < sigma_1 < 11.939$；双椭圆临界比 $sigma_2$ 是方程 $sigma^3 - 15 sigma^2 - 9 sigma - 1 = 0$ 在 $(1, infinity)$ 中的唯一根，且 $15.581 < sigma_2 < 15.582$。半径比小于 $sigma_1$ 时 Hohmann 更省，大于 $sigma_1$ 时充分大远地点的双椭圆更省；过渡区间存在等费用远地点。对称改平面中，$sin(i / 2) > sqrt(2) - 1$ 时大远地点方案优于单次改平面；等半径双抛物比较在 $i = pi / 3$ 处反向。

受扰时角动量、偏心率矢量与真近点角满足高斯变分方程；圆轨道上偏心率恒零迫使扰动恒零，无径向扰动时拱点孤立。轨道平均及逆幂平均 $I_k(e) = (2 pi)^(-1) integral_0^(2 pi) (1 - e cos u)^(-k) dif u$ 满足三项递推，且 $I_1(e) = (1 - e^2)^(-1/2)$。

#definition[Koopman 算子与生成元][
设 $(X, mu)$ 为概率空间。对保测变换 $T$，其 $L^2$ Koopman 算子由 $U_T phi(x) = phi(T x)$ 给出；若 $T$ 几乎处处可逆，则 $U_T$ 为酉算子。对连续流 $Phi_t$，令 $U^t psi(x) = psi(Phi_t x)$，则 $U^(s+t) = U^s U^t$。特征函数与阶 $k$ 广义特征函数分别满足
$ psi(Phi_t x) = e^(lambda t) psi(x), quad lr(frac(dif, dif t) - lambda)^k psi(Phi_t x) = 0. $
向量场 $v$ 的无穷小生成元为 $cal(L)_v phi(x) = D phi(x) v(x)$。随机情形由 $P_K phi(x) = integral_Omega phi(f_omega(x)) dif P(omega)$ 给出，它在有界连续函数空间上压缩并保持常数。
]

在线性系统中，复矩阵的广义特征向量给出广义 Koopman 特征函数基；若实矩阵的特征多项式在实数域上分裂，则存在实基。

#theorem[Koopman 谱与谱测度][
对正规有界算子，近似点谱等于谱；复 Banach 空间上非满射线性等距的谱为闭单位圆盘。遍历保概率变换的 $L^2$ Koopman 谱呈三分法：非满射时为闭单位圆盘；满射且有原子时为有限单位根群；满射且无原子时为单位圆周。谱含 $1$ 且对乘法封闭，满射时对取逆也封闭。单边 Bernoulli 移位实现圆盘，二点翻转实现 $\\{1, -1\\}$，圆周无理旋转实现单位圆周。酉 Koopman 算子在单位圆上有投影值谱测度，标量矩为
$ integral z^n dif mu_xi(z) = xi · U^n xi. $
经辐角得到角测度 $nu_phi$，其傅里叶系数满足
$ a_n = (2 pi)^(-1) integral e^(-i n theta) dif nu_phi(theta) = (2 pi)^(-1) (U^n phi · phi). $
偶滤波所得谱密度为实值，且积分为 $"filt"(0) norm(phi)^2$。
]
#proof[
谱结论由等距算子的谱包含单位圆盘及遍历性对不变函数空间的作用得到；非满射时由 Weyl 判据与近似点谱分离得到全圆盘。谱测度由酉算子的连续泛函演算构造，矩公式来自积分 $z^n$；辐角拉回把圆上测度化为角测度，相关积分即傅里叶系数。
]

#theorem[多项式 Galerkin 逼近][
在 $[-1, 1]^m$ 上取张量 Legendre 标准正交基 $Psi_alpha$。每个总次数不超过 $D$ 的多项式均可由这些基展开；对线性向量场 $f(x) = A x$，Koopman 李导数保持多项式总次数不增。若标准正交字典 $Phi$ 张成 $cal(L)_f$ 不变子空间，则矩阵
$ K_(i j) = integral_Omega (cal(L)_f Phi_i)(x) Phi_j(x) dif x $
精确表示生成元，且轨迹满足 $Phi(x(t)) = upright("exp")((t - t_0) K) Phi(x(t_0))$。对线性系统与 $D >= 1$，Legendre–Galerkin 截断精确；$D = 0$ 时一般失败。平面谐振子在次数不超过 $1$ 的基下生成元矩阵为
$ mat(delim: "(", 0, 0, 0; 0, 0, 1; 0, -1, 0). $
]
#proof[
正交性使展开系数等于相应积分，故 $K$ 是不变子空间上生成元的矩阵；线性向量场的李导数保持总次数，从而截断子空间不变，矩阵指数给出精确传播。谐振子矩阵由基函数的李导数逐项求得。
]

== 格点密度的上 Banach 密度与 Furstenberg 对应

设 $N >= 1$，并令 $F_n=[-n,n]^N subset.eq bb(Z)^N$ 为边长 $2n+1$ 的对称整数方体，于是 $|F_n|=(2n+1)^N$。对 $E subset.eq bb(Z)^N$，记 $E$ 在中心为 $a$ 的平移方体 $F_n+a$ 中的密度为
$ delta_E(n,a)=frac(|E inter (F_n+a)|, |F_n|). $

#definition[多重上 Banach 密度][
对序列 $a:bb(N)->bb(Z)^N$，定义沿该中心序列的上密度
$ overline(delta)_E(a)=limsup_(n->infinity) delta_E(n,a_n), $
并称
$ d^*(E)=sup_(a:bb(N)->bb(Z)^N) overline(delta)_E(a) $
为 $E$ 在 $bb(Z)^N$ 中的上 Banach 密度。
]

#theorem[基本性质与笛卡尔幂下界][
上 Banach 密度满足 $0 <= d^*(E) <= 1$，并对集合包含单调。空集与全集分别给出 $0$ 与 $1$，且
$ d^*(b+E)=d^*(E-b)=d^*(E), quad d^*(-E)=d^*(E) $
对一切 $b in bb(Z)^N$ 成立；当 $N>=1$ 时，有限集的上 Banach 密度为零，中心取 $a_n=0$ 时的上密度也不超过 $d^*(E)$。此外，若 $E_0 subset.eq bb(Z)$，记其 $N$ 重笛卡尔幂为 $E_0^N$，则
$ d^*(E_0)^N <= d^*(E_0^N). $
]

下面用半开区间重述一维情形。对 $S subset.eq bb(N)$，记 $[k,k+n)=\{k,dots,k+n-1\}$，并令
$ M_S(n)=max_(k in bb(N)) abs(S inter [k,k+n)), quad
 M_S^bb(Z)(n)=max_(k in bb(Z)) abs(S inter [k,k+n)). $

#definition[区间上 Banach 密度][
分别定义 $S subset.eq bb(N)$ 与 $S subset.eq bb(Z)$ 的区间上 Banach 密度为
$ d_bb(N)^*(S)=inf_(n>=1) frac(M_S(n), n), quad
 d_bb(Z)^*(S)=inf_(n>=1) frac(M_S^bb(Z)(n), n). $
]

#theorem[一维 Fekete 收敛与相容性][
对任意 $S subset.eq bb(N)$，有次可加性
$ M_S(m+n) <= M_S(m)+M_S(n), $
从而 Fekete 收敛成立：
$ lim_(n->infinity) frac(M_S(n), n)=d_bb(N)^*(S). $
若只允许起点 $k>=1$，极限仍相同；对 $S subset.eq bb(Z)$，$M_S^bb(Z)(n)/n$ 也有同一极限 $d_bb(Z)^*(S)$，且该密度在平移与反射下不变。自然嵌入 $bb(N) -> bb(Z)$ 保持上 Banach 密度，而一维对称方体窗口给出的密度恰与双侧区间密度一致。若
$ overline(d)(S)=limsup_(n->infinity) frac(|S inter [0,n)|, n) $
为上自然密度，则 $overline(d)(S) <= d_bb(N)^*(S)$。
]

#proof[
关键是把长度为 $m+n$ 的区间拆成长度 $m$ 与 $n$ 的两段，任一窗口中的元素数不超过相应两个最大计数之和，从而得到次可加性；非负次可加序列由 Fekete 引理知其比值极限等于下确界。正起点与任意起点的最大计数至多相差 $1$，故极限不变；$bb(Z)$ 情形同理。嵌入 $bb(N) subset bb(Z)$ 时，起点为负的窗口只能截取 $[0,n)$ 的一部分，因此不增大最大计数；一维对称方体与双侧区间的等价性由方体窗口的对称性直接得到。上自然密度只沿固定序列 $[0,n)$ 取值，自然不超过所有窗口的上确界。
]

#example[稀疏集与多项式值集][
偶数集 $2bb(N)$ 的上 Banach 密度为 $1/2$，平方数集与任意次数至少为 $2$ 的非负整系数多项式值集的上 Banach 密度均为零；更一般地，这类多项式的任意子集像仍有零上 Banach 密度。另一方面，稀疏块集
$ union.big_(m in bb(N)) [4^m, 4^m+m) $
的上自然密度为零，而上 Banach 密度为一，故上自然密度与上 Banach 密度可以严格分离。
]

最后说明动力系统对应。设紧空间 $X$ 带 $bb(Z)^N$ 作用 $(a,x)->T_a x$，并对 $U subset.eq X$、$x in X$ 定义命中集
$ U_x=lr(\{a in bb(Z)^N | T_a x in U\}). $
对称方体 $F_n$ 具有 Følner 性质：对每个固定 $a in bb(Z)^N$，平移后与 $F_n$ 的对称差同 $|F_n|$ 之比趋于零。

#theorem[Furstenberg 对应原理][
对任意 $E subset.eq bb(Z)^N$，令 $X$ 为二值移位空间 $\{0,1\}^(bb(Z)^N)$ 中 $1_E$ 的轨道闭包，$x_0=1_E$，并令
$ V=lr(\{omega in X | omega(0)=1\}). $
则 $X$ 是紧第二可数 Hausdorff 空间，$x_0$ 的轨道稠密，$V$ 为闭开集，且 $(V)_(x_0)=E$。存在 $bb(Z)^N$ 不变的遍历 Borel 概率测度 $mu$ 使
$ mu(V)=d^*(E). $
]

#proof[
沿使方体密度逼近 $d^*(E)$ 的中心取轨道经验测度；对称方体的 Følner 性质保证任一弱极限都是不变概率测度，而 $V$ 的闭开性使其质量恰在极限中保留。密轨道条件给出任一不变测度在 $V$ 上的质量不超过 $V_(x_0)=E$ 的上 Banach 密度，故得到等号。最后对不变测度作遍历分解，并选取使 $V$ 的质量不减的遍历分量，即得遍历性。
]

== 线性动力系统中的超循环、影子与频繁回复

设 $X$ 为拓扑向量空间，$bb(K)$ 为非平凡赋范域，$T in cal(L)(X)$ 为连续线性算子。

#definition[循环与混沌的基本概念][
对映射 $f:X -> X$，若某个点的正半轨稠密，称其为传递点；若任意两个非空开集 $U,V$ 都有某个整数使像集相交，称拓扑传递。对连续线性算子，分别称为超循环向量与超循环算子。若实多项式系数非负且在一处取值为一，称凸多项式；全体凸多项式作用于 $x$ 所得向量称凸轨道，其稠密时称凸循环；若每对非空开集都可由某个凸多项式作用后相交，称凸传递。正向轨道的线性张成稠密时称循环；射影轨道稠密时称射影循环。若存在零的邻域使 $T^n x-T^n y$ 无穷多次进入每个零的邻域、又无穷多次离开它，称 $(x,y)$ 为 Li–Yorke 对；存在不可数个两两这样的点对时称 Li–Yorke 混沌。
]

#theorem[凸循环的基本刻画][
对任意连续线性算子与向量，其凸轨道等于正半轨道的实凸包；因此超循环向量必为凸循环向量。
]
#proof[
关键是把凸多项式看作正半轨的有限凸组合。若
$ P(X)=sum_i c_i X^i, quad c_i >= 0, quad sum_i c_i=1, $
则 $P(T)x=sum_i c_i T^i x$ 属于实凸包；反之，任意有限凸组合的系数也可扩充成这种多项式。于是两者相等。又每个单项式都是凸多项式，故正半轨包含于凸轨道；正半轨稠密时，包含它的凸轨道也稠密。
]

在第二可数 Baire 空间中，凸传递性蕴含凸循环性；在非平凡赋范空间上，压缩算子不可能凸循环。空间维数足够大时，恒等算子的非零倍数、对合以及满足 $T^2=a T+b I$ 的算子都不可能是循环的。显然超循环蕴含射影循环，射影循环蕴含循环；非零伸缩保持射影循环性。

#theorem[Hilden–Wallen 障碍][
设 $H$ 为复 Hilbert 空间。若有界正规算子存在射影循环向量，则 $H$ 至多一维；等价地，只要 $H$ 含两个线性无关向量，该算子便不可能射影循环。此条件是精确的：一维空间上的恒等算子射影循环，而二维空间上的 $op("diag")(1,2)$ 是循环但非射影循环的正规算子。
]

下面讨论线性影子性质。设 $T$ 为连续线性自同构，$U,V$ 为零的邻域。若双边序列 $(x_n)_(n in bb(Z))$ 满足 $x_(n+1)-T x_n in U$，称其为 $U$-伪轨道；若存在 $x_0$ 使 $x_n-T^n x_0 in V$ 对所有 $n$ 成立，称 $x_0$ 以精度 $V$ 影子住该序列。若对每个 $V$ 都存在 $U$，使每个 $U$-伪轨道都被某点以精度 $V$ 影子住，则称 $T$ 具有线性影子性质。

#theorem[影子性质的判别][
当拓扑由半范数族诱导时，线性影子性质可由相应半范数球上的控制条件刻画；若该族向上有向，则可归约为单个半范数。在完备 Hausdorff 多范数空间上，正向迭代的半范数可和衰减足以保证影子性质，Fréchet 空间是其主要情形。复 Hilbert 空间上，若可逆有界算子的右谱与单位圆周不交，则它具有双边线性影子性质；一维伸缩 $z -> c z$（$c!=0$ 且 $abs(c)!=1$）亦然。实数轴上的二分之一伸缩具有影子性质，而恒等映射没有。
]

在复 Banach 空间上，谱与单位圆不交称为双曲；此时谱分为圆内、圆外两部分，幂迭代呈指数衰减。谱判据猜想断言双边拓扑影子性质等价于谱全在开单位圆盘内或全在闭单位圆盘外；Hilbert 空间的右谱判据给出了不要求正规性的充分条件。

若对每个非空开集 $U$，集合 $\{n | T^n x in U\}$ 具有正下自然密度，即
$ liminf_(N -> infinity) frac(abs(\{0 <= n <= N | T^n x in U\}), N+1) > 0, $
则称 $x$ 频繁超循环；存在这种向量的算子称频繁超循环算子。

#theorem[频繁超循环与 Devaney 混沌][
在第二可数 Baire 的 $T_1$ 拓扑向量空间中，$T$ 为 Devaney 混沌当且仅当它超循环且有稠密周期点；若特征值为单位根的特征向量张成稠密子空间，则超循环性提升为 Devaney 混沌。频繁超循环必推出超循环。Godefroy–Shapiro 判据指出，模小于 $1$ 与模大于 $1$ 的特征向量都张成稠密子空间时，$T$ 拓扑混合；在第二可数 Baire 情形下相应的稠密性推出超循环。若 $T$ 关于满支集 Borel 概率测度遍历，则几乎每个向量都频繁超循环。
]

频繁超循环的充分判据还可用保持稠密集的逆映射及相应对迭代的可和估计表述。平方可和序列空间上的二倍后移算子既是频繁超循环又是 Devaney 混沌的，而实数轴上的二倍恒等算子两者皆非。

== 频繁超循环、高斯遍历性与算子刚性

#definition[自然密度][对 $A subset.eq bb(N)$，定义其上下自然密度为
$ overline(d)(A) = op("limsup")_(N -> infinity) frac(abs(A inter lr(\{1, dots, N\})), N), quad underline(d)(A) = op("liminf")_(N -> infinity) frac(abs(A inter lr(\{1, dots, N\})), N). $
若以前缀 $\{0,dots,n-1\}$ 计数，所得极限不变，因为两种计数至多相差 $1$。]

上下自然密度在平移及有限修改下不变，且 $underline(d)(A^c)=1-overline(d)(A)$。上密度为 $1$ 的集合在任意有限多个平移下取交仍保持上密度 $1$；若 $A$ 包含区间 $a_k < n <= b_k$，其中 $b_k -> infinity$ 且 $a_k/b_k -> 0$，则 $overline(d)(A)=1$。下密度满足
$ underline(d)(A)+underline(d)(B)-1 <= underline(d)(A inter B), $
而在 $A,B$ 不交时有 $underline(d)(A)+underline(d)(B) <= underline(d)(A union B)$；并且存在下密度为 $0$、上密度为 $1$ 的集合。对角线提取也成立：若 $u_n>=0$ 且对每个 $tau>0$ 都有 $overline(d)(lr(\{n | u_n<tau\}))=1$，则可取上密度为 $1$ 的 $A$，使 $u_n ->0$ 沿 $A$ 成立；把条件换作对每个 $M$ 有 $overline(d)(lr(\{n | u_n>=M\}))=1$，则可得沿某上密度 $1$ 集合趋于 $+infinity$。

#definition[回复与刚性][设 $T$ 是拓扑向量空间上的连续线性算子。若每个非空开集 $U$ 都满足 $T^n(U) inter U != emptyset$ 对某个 $n>=1$ 成立，称 $T$ 回复。若存在严格递增序列 $(n_k)$ 及标量 $c_k$，使 $c_k T^(n_k)x -> x$，称向量 $x$ 超回复。若存在严格递增 $(n_k)$，使 $T^(n_k)x -> x$ 对所有 $x$ 成立，称 $T$ 刚性；若更强地有 $norm(T^(n_k)-I) ->0$，称 $T$ 一致刚性。]

若某向量的正向轨道稠密，称其为超循环向量；存在这种向量时称算子超循环。一致刚性推出刚性，刚性推出回复，回复推出超回复（取 $c_k=1$）；在 $T_1$ 拓扑向量空间上，超循环算子也必回复。回复向量集或超回复向量集稠密时，分别可推出算子的相应性质。拓扑线性共轭保持这些性质，非零标量数乘保持超回复，实算子的复化保持刚性。对幂而言，$T^p$ 一致刚性当且仅当 $T$ 一致刚性；$T^p$ 刚性总能推出 $T$ 刚性，而在 Banach 空间上二者等价。

#proposition[对角算子的同时回复][设 $iota$ 可数非空且 $1<=p<infinity$，$D_d$ 是 $ell^p(iota,bb(C))$ 上以 $(d_i)$ 为乘子的对角算子。若 $abs(d_i)=1$ 对所有 $i$ 成立，则存在严格递增 $(n_k)$，使 $d_i^(n_k) ->1$ 对每个 $i$ 成立，故 $D_d$ 刚性且回复。若 $abs(d_i)=R>0$，则 $D_d$ 回复当且仅当 $R=1$；并且 $D_d$ 一致刚性当且仅当可取 $(n_k)$ 使 $op("sup")_i abs(d_i^(n_k)-1) ->0$。]

上述同时回复来自可数环面上的统一回归。取 $u_k=e^(i pi / 2^k)$，相应的单位模对角算子刚性却非一致刚性。实二维旋转伸缩块
$ mat(delim: "(", a, b; -b, a) $
表示乘以 $a+b i$，其幂与复幂一致；$pi/2$ 旋转给出一致刚性的有限维例子。

称复内积空间上的 Borel 概率测度为复高斯测度，若每个连续线性泛函都是复对称高斯随机变量。若存在无原子的圆周概率测度 $sigma$，使得对每个 $sigma$-满测集 $S$，特征值落在 $S$ 中的单位模特征向量张成稠密子空间，则称 $A$ 的单位模特征向量完全张成。

#theorem[Bayart–Grivaux 高斯遍历性定理][设 $H$ 为可分复 Hilbert 空间，$A$ 为连续线性算子，且 $A$ 具有完全张成的单位模特征向量集。则存在满支撑的中心复高斯不变遍历 Borel 概率测度，并且 $A$ 频繁超循环；关于该测度几乎处处点都是频繁超循环点。]

完全张成性及满支撑性在连续线性同构的共轭下保持不变；特征向量场的可测选取是证明中的关键。$ell^2(bb(N),bb(C))$ 上的二倍后移算子给出真正的无穷维正例，而 $bb{C}$ 上的恒等算子不存在满支撑的遍历概率测度。

完备半赋范加法群中的级数无条件收敛，当且仅当每个置换下的重排部分和收敛，也等价于有限子集上的 Cauchy 条件；这使下述准则具有置换形式。

#theorem[频繁超循环准则][设 $T$ 是完备赋范模上的连续线性算子。若存在稠密集 $X_0$ 与映射 $B:X_0 -> X_0$，使每个 $x in X_0$ 都满足
$ sum_(n=0)^infinity T^n x, quad sum_(n=0)^infinity T^n(B x) $
无条件收敛且 $T^n(B x) ->0$，则 $T$ 满足频繁超循环准则。当空间可分时，$T$ 频繁超循环、拓扑混合、具有稠密周期点、为 Devaney 混沌，从而也超循环。该准则在拓扑线性共轭下不变，并有等价的置换收敛表述。]

映射 $B$ 也可换成保持 $X_0$ 的环境映射。若存在闭无限维子空间 $M$，使每个非零向量都是超循环向量，则称 $M$ 为超循环子空间；其存在推出算子超循环，且此性质在共轭下保持。

在零序列空间 $C_0(bb(N),bb(K))$ 上，以 $B$ 记单边后移。若 $bb(K)$ 完备且 $abs(c)>1$，则 Rolewicz 算子 $c B$ 满足频繁超循环准则；当 $bb(K)$ 可分时，它是频繁超循环、拓扑混合且 Devaney 混沌的。另一方面，非平凡空间上满足 $norm(T)<=1$ 的压缩算子既不能满足该准则，也不能频繁超循环。$C_0(bb(N),bb(R))$ 上的 $2 B$ 与这一压缩障碍分别给出正反例。

== 离散 Lyapunov 谱、局部全纯正规形与非周期 Melnikov 理论

#definition[Lyapunov 序列与转移矩阵][
设 $s>=1$，$A:bb(N)^+ -> M_s(bb(R))$。若每个 $A(n)$ 可逆且 $op("sup")_n norm(A(n))$ 与 $op("sup")_n norm(A(n)^(-1))$ 均有限，称 $A$ 为 Lyapunov 序列，记
$ M(A)=max(op("sup")_n norm(A(n)), op("sup")_n norm(A(n)^(-1))). $
对 $m<=n$ 令 $Phi(n,m)=A(n-1)dots.c A(m)$，对 $m>n$ 令 $Phi(n,m)=Phi(m,n)^(-1)$。
]

这些矩阵满足 $Phi(n,n)=I$、$Phi(n+1,m)=A(n)Phi(n,m)$、$Phi(n,k)Phi(k,m)=Phi(n,m)$，且当 $A$ 为 Lyapunov 序列时 $norm(Phi(n,m)) <= M(A)^{|n-m|}$。解由初值经 $Phi$ 唯一传播；称 $s$ 个线性无关解构成基本解系，当且仅当它们在任一时刻取值线性无关。对非零解定义上 Lyapunov 指数
$ chi(x)=op("limsup")_(n->infinity) frac(log norm(x(n)), n). $
称基本解系正规，若对任意水平 $alpha$，指数不超过 $alpha$ 的成员数等于水平 $alpha$ 解子空间的维数；称不可压缩，若任意非平凡线性组合的指数等于参与项指数的最大值。

#theorem[Lyapunov 谱与扰动稳定性][
设 $A$ 为 $s>0$ 维 Lyapunov 序列。则每个非零解满足
$ -log M(A)<=chi(x)<=log M(A), $
且指数在非零倍数缩放后不变，并满足 $chi(x+y)<=max(chi(x),chi(y))$，严格不等时取等号。存在正规基本解系；基本解系正规当且仅当不可压缩，其指数排序后与基本解系无关，称为 Lyapunov 谱。对加性与乘性小扰动，谱稳定性分别有两种等价表述；谱开放性、局部可赋性也彼此等价。任一满足 $L$ 与 $L^(-1)$ 一致有界的坐标变换 $tilde(A)(n)=L(n+1)A(n)L(n)^(-1)$ 保持所有指数与 Lyapunov 谱。
]

#proof[
关键是按水平解子空间的维数逐层选取线性独立解，得到正规基本解系；指数的最大值公式说明正规性等价于不可压缩性。谱的良定性来自这些子空间维数的跳变。扰动情形由可容许扰动球之间的常数倍包含关系及一致压缩映射迭代得到，由此推出稳定性、开放性与局部可赋性的等价。坐标变换只改变解范数的有界因子，故指数定义中的极限上界不变。
]

下面转向复解析局部动力学。若 $f$ 在不动点 $z_0$ 附近解析且 $f(z)-z$ 在 $z_0$ 不恒为零，定义全纯不动点指标
$ iota(f,z_0)=op("Res")_(z=z_0) frac(1, z-f(z)). $
若 $f'(z_0)=1$ 且 $op("ord")_(z_0)(f(z)-z)=nu+1$（$nu>=1$），称 $z_0$ 为花瓣数为 $nu$ 的抛物点；满足 $phi(f(z))=phi(z)+1$ 的单叶解析函数 $phi$ 称为 Abel–Fatou 坐标。若 $f'(z_0)=0$ 且 $op("ord")_(z_0)(f(z)-z_0)=d>=2$，称局部次数为 $d$；满足 $phi(z_0)=0$、$phi'(z_0)!=0$ 与 $phi(f(z))=phi(z)^d$ 的解析函数 $phi$ 称为 Böttcher 坐标。满足 $phi(z_0)=0$、$phi'(z_0)=1$ 且 $phi(f(z))=f'(z_0)phi(z)$ 的函数称为归一 Koenigs 线性化。

#theorem[局部全纯正规形与指标][
抛物芽在相应半平面拥有 Abel–Fatou 坐标，其花瓣数在正迭代、局部双全纯共轭与取逆下不变；对非常数整函数，抛物周期点属于 Julia 集当且仅当没有正迭代在局部为恒等，特别地，次数至少 $2$ 的多项式的抛物周期点都在 Julia 集中。每个局部次数 $d>=2$ 的超吸引芽都有 Böttcher 坐标，它在 $(d-1)$ 次单位根相乘下唯一，且局部逆单叶；两个 Böttcher 坐标定义同一芽当且仅当在固定点的导数相等。实解析情形有符号 $sigma in lr(\{1,-1\})$ 的实 Böttcher 坐标，以及双曲不动点（$f'(x_0)!=0$、$|f'(x_0)|!=1$）的 Koenigs 线性化。实抛物三次不变量
$ I_3(g)=frac(g'''(0), 6)-lr(frac(g''(0), 2))^2 $
在 $C^3$ 共轭下协变，故其非零值排除了与实分式线性映射的局部共轭。指标 $iota$ 在局部双全纯共轭下不变；单不动点时为 $(1-f'(z_0))^(-1)$，超吸引时为 $1$，且当 $f'(z_0)!=1$ 时该点吸引当且仅当 $op("Re") iota > 1/2$。次数至少 $2$ 的多项式全部不动点的指标之和为 $0$，而球面有理函数的全部不动点指标之和为 $1$；球面上次数至少 $2$ 的有理函数必有排斥不动点或乘子为 $1$ 的不动点。
]

最后考虑平面非自治哈密顿摄动。设 $H$ 为 $C^3$ 平面哈密顿函数，$X_H=(H_y,-H_x)$，$p_0$ 为双曲鞍点，其线性化共轭于 $op("diag")(lambda_1,lambda_2)$（$lambda_1<0<lambda_2$），$u_h$ 为趋于 $p_0$ 的非退化同宿轨道。扰动系统写作
$ dot(x)=X_H(x)+epsilon g(t,x), $
其中 $g$ 对 $t$ 有界且联合 $C^2$。非周期 Melnikov 积分定义为
$ M(t_0)=integral_(-infinity)^infinity lr(u_(h,1)'(t)g_2(t+t_0,u_h(t))-u_(h,2)'(t)g_1(t+t_0,u_h(t))) dif t. $
对哈密顿向量场，它还等于沿 $u_h$ 对 $d H(u_h(t))(g(t+t_0,u_h(t)))$ 的积分。

#theorem[非周期平面 Melnikov 分裂][
在上述假设下，对充分小的 $epsilon>0$，扰动系统具有唯一的 $O(epsilon)$ 有界双曲鞍轨道 $gamma_epsilon$。其主稳定片与主不稳定片在基截面上的有向偏移之差满足
$ Delta(epsilon,t_0)=epsilon M(t_0)+O(epsilon^2), $
且余项关于 $t_0$ 一致。若 $M$ 在 $t_0$ 连续可导且有单零点，则小扰动系统出现横截同宿交点；若 $M(t_0)<=-c<0$ 一致成立，则两主流形分离。当 $g=0$ 时 $M$ 恒为零；二次退化零点与临界情形表明，非退化与一致负性假设不能随意减弱。
]

#proof[
先利用双曲鞍点的谱分解在整条实轴上作 Green 压缩，得到 $gamma_epsilon$ 及其二阶能量估计。再在有限时间区间上用加权压缩构造射击族，在无穷远处用 Lyapunov–Perron 方法构造稳定尾并拼接成主稳定片；对时间反演重复该构造得到主不稳定片。将正向与反向的半 Melnikov 能量恒等式相加，二次余项相消，便得到一阶项 $epsilon M(t_0)$ 与一致 $O(epsilon^2)$ 余项。于是单零点由隐函数定理给出横截交点，一致负界由符号保持给出流形分离；退化例子说明条件的最优性。
]

== 极小作用与亚纯函数的逃逸集

设幺半群 $M$ 作用于紧 Hausdorff 空间 $X$，记相映射 $tau_m(x)=m dot x$。在紧 Hausdorff 均匀空间上，两点 $x,y$ 称为近端，如果对每个均匀邻域 $V$，存在 $m in M$ 使 $(m dot x,m dot y) in V$；若近端推出相等，则称作用为远端。$X$ 的极小集是非空闭 $M$-不变子集，且不含真非空闭 $M$-不变子集；点 $x$ 为几乎周期点，如果它沿 $M$ 回到任意邻域的返回时间集相对稠密。

#definition[Ellis 包络半群][
设 $X$ 为紧 Hausdorff 空间。作用的 Ellis 包络半群为
$ E(M,X)=overline(lr(\{ tau_m | m in M \})) subset.eq X^X, $
赋逐点拓扑。它对映射复合构成紧 Hausdorff 右拓扑幺半群。对包络半群的乘法，左理想指满足 $E(M,X) dot.op L subset.eq L$ 的非空子集，极小左理想是其下的极小者。
]

#theorem[极小左理想与轨道闭包][
每个极小左理想 $L subset.eq E(M,X)$ 含有幂等元 $u=u dot.op u$，且 $p u=p$ 对所有 $p in L$ 成立。对任意 $x in X$，有
$ overline(cal(O)_M(x))=lr(\{ p(x) | p in E(M,X) \}). $
并且 $L(x)=lr(\{ p(x) | p in L \})$ 是极小集；反之，每个极小集都可这样得到。
]

#theorem[Auslander–Ellis 与远端刚性][
设 $M$ 逐点连续作用于紧 Hausdorff 均匀空间 $X$。两点 $x,y$ 近端当且仅当存在 $p in E(M,X)$ 使 $p(x)=p(y)$。每个 $x in X$ 都近端于其轨道闭包中的一个几乎周期点。若作用为远端，则 $E(M,X)$ 的唯一幂等元是恒等映射，所有轨道闭包都是极小集，且极小集构成 $X$ 的划分。
]

若作用一致等度连续，则包络半群中的映射也一致等度连续，复合与求值联合连续。当 $M$ 为群时，$E(M,X)$ 是紧 Hausdorff 拓扑群，每个元素都是 $X$ 的自同胚；极小一致等度连续群作用是合并的，每个连续等变自映射自动为自同胚。若群交换，则求值映射 $p mapsto p(x_0)$ 给出 $E(G,X)$ 与 $X$ 的同胚，且连续等变自映射由唯一包络元给出。更一般地，每个拓扑群都有唯一的普遍极小流，正则超滤子空间给出了普遍 ambit 的显式模型；普遍 ambit 间的态射由基点像唯一决定，从紧空间到 Hausdorff ambit 的态射自动满射。极小性沿因子与几乎一一扩张传递；一致等度连续作用的 Hausdorff 因子是开映射并具有唯一不变概率测度。对极小群作用，连续上闭链是连续上边界当且仅当它在一个点沿群的取值有界；离散情形即极小同胚的 Birkhoff 和判据。

转到亚纯函数。设 $f:bb(C)->bb(C)$ 在 $bb(C)$ 上亚纯，记 $m_f(a)$ 为 $a$ 处的极点重数。

#definition[类 $cal(B)$、逃逸集与极点级数][
由有限临界值与有限渐近值组成的奇异值集若有界，则称 $f$ 属于 Eremenko–Lyubich 类 $cal(B)$。若点 $z$ 的前向轨道始终不为极点且 $abs(f^n(z))->infinity$，则称 $z$ 为逃逸点；所有逃逸点组成逃逸集 $cal(I)(f)$。对极点 $a$，记 $c_f(a)$ 为主部系数，置
$ sigma_f(a)=abs(c_f(a))^(1/m_f(a)). $
给定极点集 $S$ 与 $mu>=1$，称
$ sum_(a in S without \{0\}) lr(frac(sigma_f(a), abs(a)^(1+1/mu)))^t $
收敛的下确界为极点级数临界指数 $delta(f,S,mu)$。
]

对类 $cal(B)$ 的极点，外原像的连通分支构成极点轨道；适当提高阈值后，每个极点轨道双全纯等价于左半平面，包含唯一极点，互不相交且闭包紧。若 $infinity$ 不是亚纯渐近值，则这些轨道耗尽外原像。由 Koebe 四分之一估计与逆分支延拓，所有 $f in cal(B)$ 的极点级数在 $t=2$ 时收敛，故对无限 $S$ 与 $mu>=1$ 有 $0<=delta(f,S,mu)<=2$。若 $f$ 有有限 Nevanlinna 级 $rho$，则上界改进为 $delta(f,S,mu)<=2 mu rho/(2+mu rho)$。

#theorem[Barański–Schubert 全维数定理][
设 $f$ 是类 $cal(B)$ 的超越亚纯函数，具有有限 Nevanlinna 级，且 $infinity$ 是 $f$ 的亚纯渐近值。则
$ op("dimH") cal(I)(f)=2. $
对任意实数 $R$，集合 $lr(\{ z in cal(I)(f) | op("liminf")_(n->infinity) abs(f^n(z))>=R \})$ 也具有 Hausdorff 维数 $2$。
]

#corollary[维数不足的后果][
若类 $cal(B)$ 的有限级超越亚纯函数满足 $op("dimH") cal(I)(f)<2$，则 $infinity$ 不是 $f$ 的亚纯渐近值，且 $f$ 有无穷多个极点。反之，具有有限多个极点的此类函数，其逃逸集和每个阈值大集都有维数 $2$。
]

这些条件不可去掉：线性压缩 $f(z)=z/2$ 属于类 $cal(B)$ 且以 $infinity$ 为渐近值，但非超越，逃逸集为空；函数 $g(z)=(e^z-1)^(-1)$ 是有限级超越类 $cal(B)$ 函数，却不以 $infinity$ 为渐近值，其逃逸集维数严格小于 $2$。另一方面，$f(z)=2z$ 的逃逸集为 $bb(C) without \{0\}$，而指数函数的逃逸集具有全维数 $2$。

== 制动轨道、中心构型与正则化 $N$ 体问题

#definition[制动与抛掷轨道][
设 $X$ 为实赋范空间，$F:X-> X$。称曲线 $q:bb(R)-> X$ 在 $I$ 上解方程 $q''=F(q)$，若对一切 $t in I$，$q$ 可微且 $q'$ 的导数等于 $F(q(t))$。若 $q'(t_0)=0$，称 $t_0$ 为制动时刻；具有制动时刻的全局解为制动轨道，而在 $t_0=0$ 制动者为自由落体轨道。
]

#theorem[制动对称性][
设 $F$ 在开集 $Omega subset X$ 上连续可微，$q$ 在 $(t_0-R,t_0+R)$ 上取值于 $Omega$ 并在 $t_0$ 制动。则
$ q(t_0+h)=q(t_0-h),quad q'(t_0+h)=-q'(t_0-h)quad (abs(h)<R). $
故全局自由落体轨道为偶函数，速度为奇函数；若其周期为 $T$，则在 $T/2$ 再次制动并关于 $T/2$ 对称。解在开区间上满足初值唯一性，时间平移与反射保持解集。
]
#proof[
令 $tilde(q)(t)=q(2t_0-t)$。链式法则表明 $tilde(q)$ 仍解同一方程，且 $tilde(q)(t_0)=q(t_0)$、$tilde(q)'(t_0)=q'(t_0)=0$。由二阶方程的柯西–利普希茨唯一性得 $tilde(q)=q$，求导即得速度反对称；周期情形同理推出半周期制动。
]

#definition[中心构型][
设 $N>=2$，$m_k>0$，$q$ 无碰撞。记总质量与重心为 $M$ 与 $c(m,q)$，并令
$ U_m(q)=sum_(a < b) frac(m_a m_b, norm(q_a - q_b)),wide (nabla_M U_m(q))_a=sum_(b != a) frac(m_b, norm(q_a - q_b)^3)(q_b - q_a). $
若存在 $lambda in bb(R)$ 使
$ (nabla_M U_m(q))_k+lambda(q_k-c(m,q))=0 $
对所有 $k$ 成立，则称 $q$ 为中心构型，$lambda$ 为乘子。将 $q_k-c$ 换成正定矩阵 $S$ 作用后的 $S(q_k-c)$，得到 $S$-平衡构型；指数 $alpha$ 的幂律势同理定义 $alpha$-幂律中心构型。
]

#theorem[中心构型的归一化与分类][
中心构型的乘子唯一，且
$ lambda=frac(U_m(q), norm(q-c(m,q))_M^2)>0. $
重心化并按摩范数归一后，中心构型成为唯一归一化中心构型；乘子唯一性与正性仍成立。对共线构型，固定 $lambda>0$ 与质量的严格递增重心化构型唯一，故按次序共有 $N!$ 个归一化共线中心构型。任意正质量的等边三角形都是中心构型，而三体共线情形由欧拉五次方程唯一确定。上述性质对 $S$-平衡构型及幂律情形有相应版本，并满足平移、非零伸缩、质量伸缩、置换与等距不变性。
]
#proof[
质量加权内积中平移项消失，齐次性给出显式乘子公式与正性；归一化只作数乘，保留方程。共线时二阶变分正定，使相应能量在严格递增锥上严格凸，从而唯一；任意置换给出全部 $N!$ 个解。
]

若 $phi>0$ 在开区间上满足 $phi''=-lambda/phi^2$，则 $q_k(t)=c+phi(t)(q_k^0-c)$ 给出牛顿解；正齐次解亦生成中心构型。自由落体解取 $r_lambda(0)=1$、$r_lambda'(0)=0$，它在 $T_lambda=pi/(2 sqrt(2 lambda))$ 前为正，并于该时刻全碰撞于重心。同一轨道若对另一正质量向量也解方程，则称为 perverse；若还保持总质量与重心，则为 really perverse。二体正乘子齐次解不可能是 perverse。

在平面 $bb(R)^2$ 上，Levi-Civita 平方映射 $L(w_0,w_1)=(w_0^2-w_1^2,2w_0w_1)$ 满足 $norm(L(w))=norm(w)^2$，其微分为共形映射，伸缩因子为 $2 norm(w)$。对旋转坐标中的平面圆型限制三体问题，令 $P_1(mu)=(mu,0)$、$P_2(mu)=(mu-1,0)$，有效势为
$ Omega_mu(q)=frac(1,2)norm(q)^2+frac(1-mu, norm(q-P_1(mu)))+frac(mu, norm(q-P_2(mu)))+frac(1,2)mu(1-mu), $
Jacobi 常数为 $C=2 Omega_mu(q)-norm(v)^2$。取 Sundman 时间 $dif t=4 norm(w(s))^2 dif s$，碰撞项即被正则化。

#theorem[Levi-Civita 正则化与碰撞轨道对应][
上述变换在 $P_1(mu)$ 附近给出限制三体问题的光滑正则化方程；Hill 问题在原点附近则由 $L$ 给出整体多项式正则化。正则化碰撞到碰撞轨道与旋转坐标中的碰撞到碰撞轨道一一对应，且反射、时间反向及符号翻转的轨道对称相容。限制三体问题对 $mu in (0,1)$ 恰有五个 Lagrange 平衡点，Hill 问题恰有两个；此外
$ lim_(mu -> 1^-) (1-mu)^(-2/3) lr((Omega_mu(mu+(1-mu)^(1/3)q_0,(1-mu)^(1/3)q_1)-frac(3,2))) = frac(3,2)q_0^2+frac(1,norm(q)). $
]
#proof[
$L$ 的微分在 $w != 0$ 处满秩，并在 $w=0$ 以二次项消去奇性；Sundman 重参数化吸收 $norm(w)^(-1)$ 型项。正向由链式法则推出，反向先取连续平方根提升，再由时间变量单调性还原。
]

此外，牛顿方程保持线动量、重心匀速、机械能与平面角动量，并在重心子空间及正交补子空间上封闭；二元 Jacobi 树把质量内积、动能和惯量正交分解，序列坐标是其显式特例。线性弹簧系统的刚度算子在重心子空间上自伴正定，给出驻波正规模态。Wintner–Conley 矩阵满足秩不等式
$ op("rank") Z + op("dim") "aff"(q) <= N-1, $
共线构型达到等号；平面形状空间由定向合同商去，三体 Jacobi–Hopf 映射只在总碰撞处失去淹没性。

== 高阶傅里叶分析、超图移除与素数中的等差数列

#definition[Gowers 箱范数][设 $G$ 为有限交换群，$d >= 1$。对 $f : G -> bb(C)$，定义乘性差分
$ (Delta_h f)(x) = f(x+h) overline(f(x)), $
并迭代得到 $Delta_h^(d) f$。令 $abs(omega)_1 = sum_(i=1)^d omega_i$，且 $cal(C)^k$ 在 $k$ 为偶数时取恒等、奇数时取共轭，定义
$ norm(f)_(U^d(G)) = lr( bb(E)_(x in G, h in G^d) product_(omega in lr(\{0,1\})^d) cal(C)^(abs(omega)_1) f(x + sum_(i=1)^d omega_i h_i) )^(1 / 2^d). $]

#theorem[有限群上的 $U^d$ 理论][乘性微分的超立方展开与箱内积的递归切片给出 Gowers–Cauchy–Schwarz 不等式。因此对 $d >= 1$，$norm(f)_(U^d(G))$ 为半范数，满足三角不等式与单调性
$ norm(f)_(U^d(G)) <= norm(f)_(U^(d+1)(G)), $
并在 $d >= 2$ 时具有忠实性。对于 $U^2$，特征正交性给出精确恒等式
$ norm(f)_(U^2(G))^4 = sum_(chi in hat(G)) abs(hat(f)(chi))^4. $
故当 $norm(f)_(U^2(G)) >= delta$ 时，存在特征 $chi$ 使 $abs(hat(f)(chi)) >= delta^2$。]

#proof[关键是对箱内积逐坐标递归切片，并在每个切片上应用 Cauchy–Schwarz；迭代即得箱内积不等式与半范数律。单调性来自相邻两层的配对与再次应用 Cauchy–Schwarz，$U^2$ 恒等式由特征正交性得到，而忠实性则由该恒等式及 $U^2$ 与更高阶范数的单调关系推出。]

动力情形以乘性差分 $f(T^h x) overline(f(x))$ 和 $L^2$ 中的正交投影递归定义 Host–Kra 幂，再取 $2^d$ 次根。一次幂化为 $abs(integral f dif mu)$，二次幂对应乘积空间上的对角平方 $U^2$ 半范数，并有
$ norm(f)_(U^1) <= norm(f)_(U^2) <= norm(f)_(L^2) <= norm(f)_(L^4); $
在循环群的单位平移下，它与有限群 Gowers 范数一致。特征函数张成的闭包给出 Kronecker 子空间，它是遍历概率空间上二次半范数的特征子空间，从而得到无条件的动力 $U^2$ 逆定理。区间范数 $U^k [N]$ 由长度 $2^(k+1) N$ 的循环零延拓定义：线性相位的范数为 $1$，单点尖峰可使范数无界；一阶圆周幂零流形进一步给出 $U^2[N]$ 的循环 Fourier 逆定理与一步幂零序列逆定理。

#theorem[坐标幂零流形的等分布二分][设 $(G / Gamma, F)$ 为 $s$ 步过滤幂零流形。适配 Malcev 基把坐标乘法、逆与 Baker–Campbell–Hausdorff 运算化为多项式映射，并给出格的坐标描述；水平特征由整数频率向量表示，其消失等价于相应模数为零。对固定步数 $s$、维数 $d$ 与单调次数型，存在只依赖 $(s,d)$ 的指数 $C$，使定量等分布二分成立：多项式轨道或者等分布，或者存在非零水平特征的显著偏差。通过中心商、Van der Corput joining、有理基变换与坐标分解逐次降阶，最终得到均匀的二分指数。]

#theorem[超图移除与稠密模型][在有限集序列的非主超滤超积上，Loeb 概率测度的坐标子 $sigma$-代数满足条件独立性，内部集合具有可数饱和性。按复杂度归纳可得分级移除引理：交的测度为零的有限个坐标依赖集合，可以各自缩小至多 $epsilon$，保持坐标依赖并使交为空；紧性给出有限网格上的超图移除引理。结合循环编码与 Varnavides 平均，可得稠密循环 Szemerédi 计数下界。另一方面，固定复杂度 $(2d, 2^d, 1)$ 的线性形式条件推出稠密模型定理：每个满足 $0 <= h <= nu$ 的函数都可由 $[0,1]$ 值函数沿单位缩放线性和的拉回一致逼近。]

素数控制函数来自 Goldston–Yıldırım 截断
$ chi_m(t) = max(1-t, 0)^m, quad phi_m(xi) = frac(m! e^(1 + 2 pi i xi), (1 + 2 pi i xi)^(m+1)). $
局部同余密度是模素数 $p$ 的仿射线性同余系统解集所占比例；在平方自由模数上经中国剩余定理相乘，得到多元筛 Dirichlet 级数 $G_q(z,z')$。该级数具有有限平方自由 Euler 乘积展开，在右半平面绝对收敛，且乘以 $(phi(W)/W)^t$ 后可由多元 zeta 比值一致逼近，从而满足上述线性形式条件。

记素数集为 $bb(P)$，定义相对上密度
$ delta_bb(P)(A) = limsup_(N -> infinity) frac(abs(A inter bb(P) inter [1,N]), pi(N)). $

#theorem[Green–Tao 定理][若 $A subset bb(N)$ 满足 $delta_bb(P)(A) > 0$，则对每个有限长度 $k$，$A$ 含有 $k$ 项素数等差数列。取 $A = bb(P)$ 即知素数含有任意有限长度的等差数列；还可要求首项超过任意给定阈值，且每个长度有无穷多个首项。正相对密度假设是尖锐的：由倍增稀疏素数序列生成的集合具有相对上密度 $0$，且不含三项等差数列，因而不含任意长度大于等于 $3$ 的正公差等差数列。]

== 非自治与非阿基米德动力系统

研究局部映射向对角线性部分的逐次形式共轭时，核心障碍来自非线性单项式与目标特征值之间产生的多指标共振。

#definition[多指标共振][
设 $I$ 为有限指标集，$R$ 为交换环，$lambda:I-> R$，$m:I-> bb(N)$ 为多指标。记
$ abs(m)=sum_(i in I) m_i $，
$ lambda^m=product_(i in I) lambda_i^(m_i) $，
并令 $Delta_(m,j)(lambda)=lambda^m-lambda_j$。若 $abs(m)>=2$ 且 $Delta_(m,j)(lambda)=0$，则称 $(m,j)$ 为共振；若不存在这样的多指标与目标坐标，则称 $lambda$ 非共振。若所有 $Delta_(m,j)(lambda)$ 在 $R$ 中可逆，则称其具有单位分母性。
]

相应的齐次方程 $lambda^m c=lambda_j c+b$ 在 $u=Delta_(m,j)(lambda)$ 为可逆元时有唯一解 $c=u^(-1)b$。因此域上非共振恰好等价于所有分母非零，而在交换环上非共振与分母可逆并不相同：例如常数元组 $(2,dots.h,2)$ 在 $bb(Z)$ 上非共振，但 $2^(abs(m))-2$ 不总是单位；任何素数常数元组也非共振。

设 $G$ 为交换群，称 $lambda:I-> G$ 乘法独立，若由 $lambda^a=1$（$a in bb(Z)^I$）可推出 $a=0$。不同的素数在 $bb(Q)^times$ 中给出乘法独立组。

#theorem[线性轨道的 Zariski 稠密性][
设 $I$ 有限，$R$ 为整环，$lambda:I-> R^times$ 乘法独立，且 $y:I-> R$ 的各分量均非零。对对角线性迭代 $Phi_lambda^k(y)_i=lambda_i^k y_i$，任一多项式 $P$ 若在前向轨道的所有点上为零，则 $P=0$。特别地，当 $R=K$ 为域时，该前向轨道在 $K^I$ 中 Zariski 稠密。
]

#proof[
把 $P$ 写成有限和 $sum_m c_m X^m$，代入轨道得到 $sum_m c_m y^m lambda^(k m)$。乘法独立性保证不同的 $m$ 给出互异的 Laurent 单项式，故这些几何序列线性无关；Vandermonde 消元表明每个系数 $c_m y^m$ 均为零，再由 $y_i!=0$ 得到 $c_m=0$。
]

沿 $r$ 维固定子流形时，只需对横向次数 $abs(m)_perp>=2$ 要求横向分母非零；例如 $(1,1,-2,-2)$ 对 $r=2$ 横向非共振，因而若多项式在前向迭代上为零，就沿整条直线 $(y_0,y_1,t y_2,t y_3)$ 恒为零。

非自治标量仿射递推 $x_(t+1)=c x_t+b$ 在 $c!=1$ 时有闭式解
$ x_t=c^t x_0+b frac(1-c^t,1-c) $，
而 $c=1$ 时为 $x_0+t b$。当 $0<=c$ 且初值受控时，一步不等式给出离散比较原理；当 $0<lambda<=1$ 时，耗散递推 $x_(t+1)<=(1-lambda)x_t+b$ 满足统一上界 $x_t<=max(x_0,b/lambda)$，并最终进入 $b/lambda$ 的任意小邻域。$lambda=0$ 且 $b>0$ 时轨道无界，而 $lambda>1$ 可破坏正性，说明这些条件不可随意放宽。

在容量抑制中，Beverton--Holt 响应 $r/(1+alpha x/K)$ 与线性截断 $r max(1-x/K,0)$ 均给出非负且不超过基率 $r$ 的速率，并分别使补充通量 $x r/(1+alpha x/K)$ 不超过 $r K/alpha$、使 $x r max(1-x/K,0)$ 不超过 $r K/4$。对需求 $c_j$ 与总容量 $V$，实现总流为 $min(V,sum_j c_j)$，第 $i$ 个流量按 $c_i/sum_j c_j$ 比例分配；各分量之和恢复总流，超载时恰饱和于 $V$，且每个分量不超过自身需求。

对离散系统 $x_(k+1)=A x_k+B w_k$、$y_k=C x_k+D w_k$，未知输入观测器的线性矩阵不等式解 $(P,Z,mu)$ 要求 $P>0$、$mu>0$，并使相应的耗散块矩阵与性能块矩阵半负定。

#theorem[未知输入观测器与输入重构][
设 $0<alpha<1$，且 $(P,Z,mu)$ 为观测器线性矩阵不等式解。令 $L=P^(-1)Z$、$Q=A-L C$，以 $e_k=hat(x)_k-x_k$ 记误差，则沿 $e_(k+1)=Q e_k+(L D-B)w_k$ 有二次耗散不等式，并成立输出估计 $norm(H e)^2<=mu chevron.l e,P e chevron.r$。因此零初值时 $norm(H e_k)<=sqrt(mu) norm(w)_(infinity)$，一般初值时其前向上极限也不超过该量。以 $J$ 记把 $B,D$ 上下堆叠所得矩阵的 Moore--Penrose 左逆，则估计量 $hat(w)_k=J((hat(x)_(k+1)-A hat(x)_k),(y_k-C hat(x)_k))$ 具有精确误差表示，且当 $k->infinity$ 时误差上极限不超过 $norm(J)(1+norm(A)+norm(C))sqrt(mu)norm(w)_(infinity)$。此外，若 $C$ 有左逆 $K$，则取 $p_0=alpha/(norm(A K D-B)^2+1)$、$P=p_0 I$、$Z=p_0 A K$ 可显式构造解，其增益水平随性能矩阵统一缩放。
]

对预定时间稳定性，令 $V_p(x)=1-upright("e")^(-abs(x)^p)$，其非零点的导数系数为
$ D_p(x)=p upright("e")^(-abs(x)^p) abs(x)^(p-1) op("sgn") x $，
并取反馈 $phi.alt_p(x)=upright("e")^(abs(x)^p)/p abs(x)^(1-p)op("sgn") x$，则恒有精确抵消 $D_p(x)phi.alt_p(x)=1$。当 $p=1$ 时退化为不连续滑模反馈 $upright("e")^(abs(x))op("sgn") x$。

#theorem[预定时间消去与稳定化][
设 $p>0$、$T_c>0$。若连续轨道在 $x(t)!=0$ 处满足 $D_p(x(t))x'(t)<=-1/T_c$，则 $V_p(x(t))$ 在时间 $T_c$ 内降至零，原点随后保持不变，因而相应系统全局固定时间稳定且收敛时间界为 $T_c$；把轨道限制在区域 $D$ 内即得区域相对版本。对 vanishing 扰动 $abs(Delta)<=beta abs(x)$，若 $(p/upright("e"))beta<=k$，则控制器 $-(1/T_c+k)phi.alt_p(x)$ 保持上述消去不等式；对一致有界扰动 $abs(Delta)<=delta<=k$，控制器 $-(1/T_c)phi.alt_p(x)-k op("sgn") x$ 同样有效，$p=1$ 时可用单不连续项实现。
]

最后，对具有强指数二分的非自治线性余循环，谱带条件排除了非双曲的共振交互作用，使非线性移位可与线性部分共轭。

#theorem[谱带线性化][
设实 Banach 空间 $X$ 上的线性等价列关于一列范数具有强指数二分。若线性化的模谱满足谱带、中心谱隙与窄带条件，则充分小的非自治扰动存在全局保纤维 $C^1$ 共轭，将非线性移位化为线性余循环；若只要求在原点可微且局部 Hölder 连续，则在相应谱隙与模条件下仍存在共轭，并在原点处以指定阶相切于恒等映射。零扰动时恒等同胚即为共轭；Hölder 指数上界 $alpha_1<=1$ 以及双曲性条件均不能去掉。
]

== 非自治线性系统的二分、谱与光滑线性化

设 $I subset bb(R)$，$X$ 为巴拿赫空间。半直线增长率是连续双射 $mu:[0,infinity)->[1,infinity)$，满足 $mu(0)=1$；全直线增长率是连续严格递增的 $mu:bb(R)->(0,infinity)$，满足 $mu(0)=1$、$mu(-infinity)=0$ 与 $mu(infinity)=infinity$。其逆记作 $mu^{-1}$，指数时间变换为 $phi(z)=mu^{-1}(e^z)$。$I$ 上的线性演化族 $T$ 满足
$ T(t,t)="Id", quad T(t,s) T(s,r)=T(t,r) quad (r<=s<=t) $
且 $t mapsto T(t,s)v$ 连续；沿投影核限制的逆给出反向演化 $T_("back")$。

#definition[连续非一致二分][称 $T$ 在 $I$ 上具有非一致 $mu$-二分，若存在投影族 $P(t)$、$nu>0$、$epsilon>=0$ 与 $N>=1$，使 $P(t) T(t,s)=T(t,s) P(s)$，且对 $s<=t$，$T(t,s)$ 在像 $P(s)$ 上按 $mu(t)^(-nu)mu(s)^epsilon$ 衰减，而 $T_("back")(t,s)$ 在核 $("Id"-P(s))$ 上沿反向按 $mu(s)^(-nu)mu(t)^epsilon$ 增长。取 $epsilon=0$ 即得一致二分。]

令 $T^{(mu,eta)}(t,s)=T(mu^{-1}(eta(t)),mu^{-1}(eta(s)))$，其中 $eta$ 是另一增长率。

#theorem[时间重标定与谱不变性][$T$ 的非一致 $mu$-二分等价于 $T^{(mu,eta)}$ 的非一致 $eta$-二分；相应地，非一致 Sacker–Sell $mu$-二分谱在 $mu$ 与 $eta$ 的广义时间重标定下不变。]
#proof[重标定是保序双射，保持区间次序以及投影的像与核，并把 $mu$ 的幂估计逐点换成 $eta$ 的幂估计。谱只由“某个加权移位是否具有二分”决定，故等价性直接给出谱不变。]

离散增长率是序列 $nu:bb(N)->(0,infinity)$，满足 $nu(0)=1$、严格递增且趋于无穷。其分段线性插值 $tilde nu$ 是 $[0,infinity)->[1,infinity)$ 的连续双射，逆也连续；由此定义离散时间重标定的指标。系统 $x_(k+1)=A_k x_k$ 的演化算子为 $Phi_A(m,k)$。双向情形则以 $mu:bb(Z)->(0,infinity)$ 的非减增长率、双向非一致二分与慢二分替代，相应的双向谱具有同样的协变规则。

#theorem[离散 Maizel–Perron 准则][设 $S=(S_n)_(n in bb(Z))$ 是与范数等价的范数序列，$Y_infinity(S)$ 为满足 $sup_n S_n(x_n)<infinity$ 的双向序列空间，移位定义为 $(B^*x)_n=B_(n-1)x_(n-1)$。则 $1-B^*$ 在 $Y_infinity(S)$ 上可逆当且仅当系统 $x_(n+1)=B_n x_n$ 关于 $S$ 具有双向强指数二分；此时复化移位的模谱
$ lr(\{ abs(z) | z in sigma_(bb(C))(B^*_(bb(C))) \}) $
恰等于该系统的指数二分谱。]
#proof[可逆性使每个有界强迫方程有唯一有界解；对截断强迫取极限得到 Green 函数及其指数界，从而构造不变投影。反向则由二分投影把有界解写成前后两个绝对收敛积分。谱等式来自移位与复标量的交换关系：复参数 $z$ 在谱中，当且仅当模长 $abs(z)$ 的实缩放失去二分。]

若 $E=E_("cs") plus E_u$，适配范数取 $\|w\|_("max")=max(\|P_("cs")w\|,\|P_u w\|)$；正交分解下
$ \|w\|_("max")<=\|w\|<=sqrt(2)\|w\|_("max") $
且两侧界均锐。称时变映射 $h_k$ 的原点为非一致伪双曲不稳定不动点，若每步固定原点，并存在适应于轨道的互补分解，使线性部分在不稳定方向扩张、在中心稳定方向收缩，而非线性余项满足给定的 Lipschitz 容差；允许常数随时间的非一致因子。该性质在时间平移及修改有限个初始步后保持。例如 $h_k(x,y)=(x,(1+1/(k+1))y)$ 的原点由调和级数发散而是非一致伪双曲不稳定的，而收缩 $(x,y) mapsto (x/2,y/2)$ 不是。

#theorem[中心稳定避让][设 $E$ 为有限维实赋范空间并配加法 Haar 测度，$h_k:E->E$ 为非自治系统，每步为 $C^1$ 且导数双射。若 $S$ 为其非一致伪双曲不稳定不动点集，则轨道趋近于 $S$ 的初值集合测度为零；对任意起始时刻及时间平移后的系统结论相同。]
#proof[每个非一致伪双曲不稳定点附近都有一个余维至少为一的光滑中心稳定图；沿轨道作可数次局部化，吸引集包含于可数个低维光滑子流形的饱和之中。光滑子流形在 Haar 测度下为零测集，可数并仍为零测。零维情形不存在此类不动点，结论平凡成立。]

#theorem[Sacker–Sell 谱分解][设 $E$ 为非平凡有限维实赋范空间，$T$ 为满足 $\|T(t,s)\|<=K e^(a abs(t-s))$ 的全直线可逆演化族。令 $T_lambda(t,s)=e^(-lambda(t-s))T(t,s)$，前向有界子空间
$ S_lambda(t)=lr(\{ v in E | exists C>0, forall tau>=t, \|T_lambda(tau,t)v\|<=C \}) . $
则 $dim S_lambda(t)$ 关于 $lambda$ 单调不降且与 $t$ 无关；若 $lambda_1<lambda_2$ 均不在谱中而维数相等，则 $[lambda_1,lambda_2]$ 不含谱。因而谱分解为至多 $dim E$ 个互不相交的闭区间，每个谱段对应的谱子丛具有尖锐的指数块增长估计。]
#proof[稳定子空间随 $lambda$ 增大而单调扩大；维数不变时包含关系成为同构，相应投影在区间内恒定，故区间无谱。每跨过一个谱段维数严格增加，最多增加 $dim E$ 次。谱子丛投影由稳定子空间及其补空间给出，块增长界由定义与补空间估计得到。双向离散情形有完全平行的结论。]

非一致二分的 Lyapunov–Perron 理论以自适应范数
$ \|x\|_t=sup_{tau>=t}e^{nu(tau-t)}\|T(tau,t)P(t)x\|+sup_{tau<=t}e^{nu(t-tau)}\|T_("back")(tau,t)("Id"-P(t))x\| $
为核心。它满足 $\|x\|<=\|x\|_t<=2N e^{epsilon|t|}\|x\|$、投影的精确分裂以及前后向收缩估计。由此前后 Lyapunov–Perron 积分算子在相应连续有界函数空间上为压缩，Neumann 级数给出唯一固定点族；小扰动保持非一致二分的量化条件亦由此得到，而扰动过大时结论失效。对于 $C^k$ 的 Carathéodory 非线性，时间重标定
$ f_mu(z,x)=frac(e^z,mu'(mu^(-1)(e^z))) f(mu^(-1)(e^z),x) $
把 $mu$-增长类化为指数增长类；全局 Lipschitz 条件保证温和流的存在唯一，径向截断与局部 $C^ell$ 等价则用于消去低阶项。

#theorem[非共振块的同调方程][设 $T$ 具有 Sacker–Sell 指数块界，$Q_i(t)$ 为谱子丛投影，$R(t)$ 为有界连续多重线性核，其拉回核 $K_(i,alpha)(tau)$ 由 $T(0,tau)Q_i(tau)$、$R(tau)$ 与 $Q_(alpha_r)(tau)T(tau,0)$ 复合而成。若 $b_i<sum_r a_(alpha_r)$，则 $J_(i,alpha)(t)=-integral_(-infinity)^t K_(i,alpha)(tau) dif tau$ 绝对收敛；若 $sum_r b_(alpha_r)<a_i$，则 $J_(i,alpha)(t)=integral_t^infinity K_(i,alpha)(tau) dif tau$ 绝对收敛。相应的 $H_(i,alpha)$ 有界并解块同调方程。]
#proof[指数块界使所选单侧积分在无穷远按指数衰减，非共振条件正是保证该侧可积的条件。把积分代入并利用演化族的复合律，边界项相互抵消，即得所求同调方程。]

== 轨道等价、几乎有限性与周期点

本节讨论可数 Borel 等价关系、连续群作用的几乎有限性、离散系统的周期结构及遍历熵。

#definition[可数 Borel 等价关系与轨道等价][
设 $X$ 为可测空间，$E$ 为 $X$ 上的等价关系。若 $E$ 的图像在 $X times X$ 中可测且每个 $E$-类可数，则称 $E$ 为可数 Borel 等价关系；若 $E$ 可由一列可测自映射生成，则称其可数可测生成。由 $E$-类内的可测部分双射构成全伪群；对测度 $mu$，若全伪群中每个部分双射都保持其定义域内可测集的测度，则称 $E$ 保 $mu$。若每个可测 $E$-不变集为零测或余零测，则称 $E$ 为 $mu$-遍历。全体满足 $x E g(x)$ 的可测自同构构成 Borel 全群。可测同构 $phi : X -> Y$ 若把 $E$-类双射到 $F$-类，称为轨道等价。若 $E$ 与标准 Borel 空间上的自由可数 Borel 等价关系 Borel 双可约，则称 $E$ 本质自由。
]

#theorem[几乎有限性与本质自由性][
设 $G$ 连续作用于紧致 Hausdorff 零维空间 $X$。Kakutani–Rokhlin 城堡定理断言：无限紧致零维空间上的极小 $bb(Z)$-作用可分解为有限个区间塔组成的闭开城堡，且塔高可任意大；由此该作用满足精确闭开几乎有限性。一般地，满足精确闭开几乎有限性的连续作用必有 $G$-不变 Borel 概率测度；若闭开集 $A,B$ 对所有此类测度满足 $mu(A) < mu(B)$，则 $A$ 动力学子等价于 $B$。极小射有限作用由有限不变传递分拆细化闭开集，故至多有一个不变概率测度，并自动满足动力学比较；精确闭开几乎有限性还蕴含对任意不变有限测度的本质自由性。另一方面，标准 Borel 空间上的可数 Borel 等价关系本质自由，当且仅当它 Borel 归约到自由可数 Borel 等价关系；该性质对 Borel 双可约、可数不交并及有限指数扩张封闭。
]

#proof[
城堡定理由返回时间截断及闭开集上的迭代细分得到；Følner 形状条件控制截断塔的比例，从而给出几乎有限性。比较定理用全群元素拼接塔层，由 $mu(A) < mu(B)$ 的比例逼近得到所需部分双射；极小射有限作用中有限传递分拆分离闭开集，故不变测度唯一。本质自由性判据则由轨道关系的 Borel 归约及有限指数扩张构造推出。
]

#definition[悬浮流、流等价与拓扑全群][
设 $T : X -> X$ 为同胚。在 $X times bb(R)$ 上令 $(x,t) tilde (T^(-k)x, t+k)$，商空间 $Sigma_T$ 连同单位速度平移 $Phi_s^T(x,t)=(x,t+s)$ 称为 $T$ 的悬浮流。若存在同胚 $H : Sigma_T -> Sigma_S$，它在每条流线上由严格递增且保向的时间变换给出，则称 $T,S$ 流等价。由满足 $h T = S h$ 的同胚 $h$ 可诱导悬浮空间同胚；沿局部常值屋顶函数 $tau >= 1$ 构造的离散 Kakutani 塔展开与 $(X,T)$ 流等价。对群 $G$ 在 $X$ 上的作用，若同胚 $phi$ 满足 $phi(x)=c(x) x$，其中 $c$ 为局部常值 $G$-值映射，则 $phi$ 属于拓扑全群；其元素在紧空间上保持任意 $G$-不变测度，且连续轨道等价诱导拓扑全群同构。
]

#theorem[周期结构、相对周期与最大值型差分方程][
对自映射 $f$，若某个正向迭代重合则称轨道尾等价；对单射，功能图的连通分支必为有限循环、单向 $bb(N)$-链或双向 $bb(Z)$-链之一。在范数有界集均有限的范数空间中，每点或位于孤立循环、或预周期进入吸引循环、或发散。预周期集 $"Prep"(f)=lr(\{ x | exists m<n, f^m(x)=f^n(x) \})$ 等于正向轨道有限的点集，满足 $f^(-1)("Prep"(f))="Prep"(f)$ 且 $"Prep"(f^a)="Prep"(f)$；若两个预周期集有限且某两个迭代可交换，则二者相等。对 $Gamma$-等变映射，相对周期 $T_H(x)$ 是使 $f^k(x) in H x$ 的最小正整数，它整除最小周期并对子群包含单调；全群时等于商映射的最小周期。最大值型差分方程 $x_(n+k)=op("max")(x_(n+k-1),dots,x_(n+1),0)-x_n$ 的解由初值唯一确定，最终周期即纯周期，且所有解有界；Golomb 证明非负非增初值下以 $3k-1$ 为周期，二阶方程的最小周期集为 $\{1,5\}$，且每个 $k>=2$ 都有 $3k-1$ 作为可能最小周期。
]

#theorem[可数群作用的熵与 Bernoulli 移位][
设可数群 $G$ 作用于概率空间 $(X,mu)$。对有限可测分拆 $P$ 及非空有限集 $F subset G$，令 $P^F = and.big_(g in F) g^(-1)P$，定义顺从分拆熵 $h_mu(G,P) = inf_(F != emptyset) H_mu(P^F)/|F|$，记其对 $P$ 的上确界为顺从 Kolmogorov–Sinai 熵。该熵在模零可测因子下单调不增，在模零可测共轭下不变，并满足 Rokhlin–Sinai 不等式 $h_mu(G,Q) <= h_mu(G,P)+H_mu(Q | P)$。对广义 Bernoulli 移位 $K^G$ 配乘积测度与坐标左移，当 $G$ 有 Følner 集且 $K$ 有限时，熵等于 $sum_(a in K) -nu(lr(\{a\})) op("log") nu(lr(\{a\}))$；若 $K$ 是无原子标准 Borel 空间，则熵为无穷大。该移位混合、无原子，并在 $G$ 无限可数且基空间非平凡时本质自由。
]

== 相位约化与分段线性动力系统

#definition[渐近相位与等时集][
设 $X$ 为赋范空间，$Phi: bb(R) times X -> X$ 为演化，记 $Phi_t(x)=Phi(t,x)$。若
$ lim_(t -> infinity) norm(Phi_t x_1 - Phi_t x_2) = 0, $
则称 $x_1,x_2$ 渐近同相。对参考轨道 $chi: bb(R) -> X$ 及相位 $psi in bb(R)$，定义等时集
$ I_psi = lr(\{ x in X | lim_(t -> infinity) norm(Phi_t x - Phi_t chi(psi)) = 0 \}). $
]

渐近同相是等价关系，故等时集仅依赖参考点的渐近相位：两个等时集相同当且仅当相应参考点渐近同相；由 $A x+b$ 给出的仿射坐标变换通过共轭保持此关系。沿未扰轨道，若相位函数 $phi$ 在 $x(t)$ 处满足 $D phi(x(t))F(x(t))=omega$，则 $t -> phi(x(t))$ 在 $t$ 处的导数为 $omega$；相应的 Malkin 伴随方程给出双线性守恒，且 $L^2$ 伴随算子与线性变分算子满足分部积分对偶。

记 $[0,T]$ 上的周期平均与相位平均分别为 $T^(-1) integral_0^T g(t) dif t$ 和 $(2 pi)^(-1) integral_0^(2 pi) g(theta) dif theta$；正角频率对应的时间重标度使二者一致。有限振子群的库拉莫托复平均场 $n^(-1) sum_(j=0)^(n-1) e^(i phi_j)$ 的模不超过 $1$，全体同相时取 $1$。对极限环坐标 $chi$、相位灵敏度 $Z$ 与耦合 $G$，一阶平均相互作用函数为
$ Gamma(psi) = frac(1, 2 pi) integral_0^(2 pi) chevron.l Z(theta), G(chi(theta), chi(theta + psi)) chevron.r dif theta. $
受周期强迫时，慢相位差 $delta phi=phi-Omega t$ 满足平均方程 $(delta phi)'=Delta+Gamma(delta phi)$，其中 $Delta=omega-Omega$；其平衡即锁相态。

#theorem[锁相平衡与阿德勒舌][
设 $Gamma$ 在 $[0,2 pi]$ 上连续。平均方程存在锁相平衡 $delta phi^* in [0,2 pi]$ 当且仅当 $-Delta$ 位于 $Gamma$ 在该区间上的最小值与最大值之间。对阿德勒方程 $(delta phi)'=Delta-K sin delta phi$（$K>0$），存在锁相平衡当且仅当 $abs(Delta) <= K$；当 $abs(Delta)<K$ 时，稳定平衡为 $op("arcsin")(Delta/K)$，另一个平衡不稳定。
]

中间值定理给出存在性，端点对应鞍结分岔，导数符号判定稳定性。对时滞偶合振子，特征拟多项式为
$ Delta_(a,b)(z; eta)=z^2+eta(a+b)z+eta^2 a b lr((1-e^(-2 z))). $
非零指数解存在当且仅当 $Delta_(a,b)(z;eta)=0$；当 $eta !=0$ 时，$U_j(s)=u_j(eta s)$ 把原系统与缩放系统精确对应。虚轴上除 $z=0$ 外没有根；零根的一次项系数为 $eta(a+b+2eta a b)$，二阶导数为 $2(1-2eta^2 a b)$。

#theorem[时滞偶合对的谱三分][
设 $eta>0$。系统谱稳定当且仅当
$ a+b>0, quad a+b+2eta a b>0. $
存在严格正实根当且仅当
$ a+b<0 quad "或" quad a+b+2eta a b<0. $
其余情形为零根临界情形；当 $a b !=0$ 时唯一临界比值为 $eta_c=frac(-(a+b), 2 a b)$，此时零根为二重根。
]

#proof[
关键是把虚轴根的排除与零点展开结合。将 $z=i y$ 代入虚实部分可见 $y !=0$ 时无根，故稳定性只能由根穿越 $z=0$ 改变；一次项系数 $a+b+2eta a b$ 的符号给出穿越方向，二阶导数在临界比值处非零则保证零点恰为二重。正实根判据由实轴上 $x>0$ 的符号分析得到。
]

当时滞很小时，缩放特征多项式一致趋于 $mu(mu+a+b)$；若 $a+b>0$，则 $a b>=0$ 时任意时滞保持谱稳定，$a b<0$ 时只需 $eta<eta_c$。若 $abs(H'(x))<=M$ 且 $abs(epsilon eta)M<1$，同相锁相频率唯一。

平面连续两区 Liénard 系统为
$ x' = f_(t_L,t_R)(x) - y, quad y' = x - z_0, $
其中 $f_(t_L,t_R)(x)=cases(t_L x & x <= 0, t_R x & x > 0)$。考虑相反稳定性的焦点—焦点区制 $-2<t_L<0<t_R<2$，记 $xi(s)=sqrt(4-s^2)/2$ 与 $w(s)=s/sqrt(4-s^2)$（$abs(s)<2$）。

#theorem[平面两区焦点回归][
在 $-2<t_L<0<t_R<2$ 且 $z_0=0$ 时，截面 $lr(\{0\}) times (0, infinity)$ 上的左右半回归分别历时 $pi/xi(t_L)$ 与 $pi/xi(t_R)$，完整庞加莱回归映射为
$ y -> e^(pi(w(t_L)+w(t_R))) y. $
因此 $t_L+t_R=0$ 时每个非平衡点均为周期点，周期为 $pi/xi(t_L)+pi/xi(t_R)$；$t_L+t_R<0$ 时闭轨不存在，且正半轴上的回归迭代趋于 $0$。
]

对跨切换面 $h=0$ 的分段系统，记重置雅可比为 $R$、切换前后向量场为 $f^-$ 与 $f^+$。盐跃矩阵在切向扰动 $w$ 上的作用为
$ S w = R w + frac(nabla h^T w, nabla h^T f^-) (f^+ - R f^-). $
当横截条件 $nabla h^T f^- != 0$ 成立时，$S f^-=f^+$，切向扰动只受 $R$ 作用；若 $R$ 可逆，则
$ op("det") S = op("det") R frac(nabla h^T R^(-1) f^+, nabla h^T f^-). $
由各段的指数传播子 $e^(T_i A_i)$ 与盐跃矩阵 $S_i$ 依次相乘得到 $M$ 段单值矩阵 $Psi$，其行列式为
$ op("det") Psi = lr((product_(i=0)^(M-1) op("det") S_i)) e^(sum_(i=0)^(M-1) T_i op("tr") A_i). $
伴随单值矩阵等于 $(Psi^T)^(-1)$。在耦合网络中，加权外拉普拉斯对角化把变分算子分解为独立模态 $A-beta B$，单值矩阵也按模态块对角化，故其行列式是各模态行列式之积。

#theorem[分段线性 Hopf 型边界分岔][
在 $-2<t_L<0<t_R<2$ 中，若 $t_L+t_R<0$，则 $z_0=1$ 处存在穿过 $lr(\{0\}) times (0, infinity)$ 的周期轨道 $p_1$；把 $p_1$ 的轨道点按任意 $c>0$ 缩放，得到 $z_0=c$ 的周期轨道，故对一切 $z_0>0$ 有超临界 Hopf 型分岔且振幅随 $z_0$ 线性缩放。若 $t_L+t_R>0$，则对一切 $z_0<0$ 存在穿越同一半轴的周期轨道，给出亚临界分岔；反射与时间反演把两种情形互换。
]

半回归参数曲线在端点处分别趋于零与无穷，其单调性给出周期轨道的唯一性及相反侧的不存在性；稳定焦点情形下相应极限环渐近吸引，而平衡点不稳定。

== 平面中心与多项式动力系统

设 $Omega subset.eq bb(R)^2$ 为开集，$X:Omega -> bb(R)^2$ 为向量场。若 $X(p)=0$，称 $p$ 为奇点；若再有 $op("det") D X(p) != 0$，则称其非退化。过 $q in Omega$ 的积分曲线是满足 $gamma(0)=q$、$gamma(bb(R)) subset.eq Omega$ 且 $gamma'(t)=X(gamma(t))$ 的曲线。若有正周期且 $p$ 位于其轨迹的填充凸包内部而不在轨迹上，则称该轨道围绕 $p$。

#definition[平面中心与周期环带][
若 $p in Omega$ 是 $X$ 的奇点，且存在包含 $p$ 的开集 $V subset.eq Omega$，使得每个 $r in V without \{p\}$ 都是一条围绕 $p$ 的周期轨道上的点，则称 $p$ 为 $X$ 在 $Omega$ 中的平面中心。所有这样的点连同 $p$ 构成最大开的周期环带；环带上轨道的最小正周期构成周期函数。
]

非退化中心处必有 $op("det") D X(p)>0$ 且 $op("tr") D X(p)=0$，并且 $D X(p)$ 线性共轭于斜对称旋转生成元 $(u,v) arrow.r (omega v, -omega u)$。反之，仅有这两个线性条件不足：$(x,y) arrow.r (y-x(x^2+y^2), -x-y(x^2+y^2))$ 在原点的迹为零、行列式为 $1$，却不是中心。若 $X$ 关于线性对合 $R$ 可逆，即 $R(X(q))=-X(R(q))$，且 $op("det") D X(0)>0$，则 Teixeira–Yang 定理保证原点为中心；局部可逆版本同样成立。

#theorem[中心的正规形][
设 $X$ 在包含 $p$ 的开集上实解析，且 $p$ 为非退化平面中心。则存在一元实解析函数 $f$，满足 $f(0)=sqrt(op("det") D X(p))$，以及 $p$ 邻域内的实解析坐标变换，将 $X$ 化为旋转正规形
$ X_f(xi, eta) = lr(f(xi^2 + eta^2) eta, -f(xi^2 + eta^2) xi). $
]

对旋转正规形，记 $F(z)=1/2 integral_0^z f(s) dif s$ 与 $H(q)=F(norm(q)^2)$。则 $H$ 沿积分曲线守恒，轨道是圆周；当 $f(r^2)>0$ 时，其最小正周期为 $2pi/f(r^2)$。若 $f$ 在原点解析且 $f(0)>0$，则原点是非退化中心。令 $F^(-1)$ 为 $F$ 在 $0$ 附近的解析逆，则能量周期关系为 $T(E)=pi (F^(-1))'(E)$。例如 $f equiv 1$ 给出周期 $2pi$ 的调和振子，而 $f(z)=1+z$ 在 $norm(q)^2 > -1$ 的区域内给出周期 $2pi/(1+norm(q)^2)$。证明中使用的圆周平均、全纯分离变量与隐函数定理，正对应上述正规形与返回时间的存在性。

平面多项式向量场的自然伴侣是 Hamiltonian 场 $nabla H^perp=(-H_y,H_x)$。在 Poincaré 紧化的图 $U_1$ 中，取坐标 $(w,z)=(y/x,1/x)$，次数 $d$ 的紧化为
$ lr(tilde(Q)-w tilde(P), -z tilde(P)) $，
无穷远直线 $z=0$ 不变，其切向分量由最高次齐次部分决定。对由 $H$ 生成的 Hamiltonian 场，若 $H$ 的最高次为 $m+1$，则无穷远奇点方程由 $(m+1)H_(m+1)(1,w)$ 给出；对次数为 $n,m$ 的径向场的拉回，在总次数 $n+m-1$ 下由 $(n-m)f_n(1,w)$ 给出。

若实多项式 $H=(f_1^2+f_2^2)/2$，其中 $f=(f_1,f_2)$ 在原点为零且 $op("det") D f=1$，则其 Hamiltonian 场经 $f$ 拉直为匀速旋转，故原点为周期 $2pi$ 的等时中心；此类系统的次数必为奇数，因而偶数次多项式 Hamiltonian 系统不可能给出这样的平凡等时中心。

#definition[射影直线上的迭代][
对域 $K$，记 $bb(P)^1(K)=K union \{infinity\}$。次数为 $d$ 的齐次多项式对 $(P,Q)$ 若无公共射影零点，则诱导 $bb(P)^1(K)$ 的自映射，其 $n$ 次迭代由齐次迭代对 $(P_n,Q_n)$ 给出，次数为 $d^n$。互素的去齐次对 $(p,q)$ 在 $max(deg p,deg q)=d$ 时同样定义射影映射。第 $n$ 层原像多项式在有限点 $a$ 处为 $p_n-a q_n$，在无穷远点处为 $q_n$；若其不可约因子数（按重数计）随 $n$ 一致有界，则称映射在该点最终稳定。
]

Jones–Levy 猜想断言：数域上每个次数至少为 $2$ 的有理函数，在每个非周期点处最终稳定。若多项式 $f$ 的每个复合迭代 $f^(n)$ 均不可约，则称 $f$ 动态稳定。

#theorem[Odoni 稳定性][
设 $R$ 为整环，$f in R[X]$ 是次数至少为 $2$ 的首一多项式，且在素理想处为 Eisenstein 多项式。则所有正次复合迭代在 $R[X]$ 中不可约；当 $R$ 整闭时，它们在分式域上仍不可约，因而 $f$ 动态稳定。
]

由临界点集合可生成后临界集；其有限时称 $f$ 后临界有限。代数闭域上，纤维中各点的局部次数之和等于 $f$ 的次数，并有亏格零情形的 Riemann–Hurwitz 计数关系。对复系数、次数至少为 $2$ 的后临界有限多项式，每个周期点或为超吸引或为排斥：其首次返回导数若不为零，则模长大于 $1$；因此不存在中性或抛物周期，任何吸引周期必为超吸引。例如 $X^2-2$ 是后临界有限的，而 $(1/2)X+X^2$ 在 $0$ 处有吸引非零乘子 $1/2$，故不是后临界有限。

#theorem[非阿基米德球面度量][
在非阿基米德赋范域 $K$ 上，射影直线的球面距离
$ rho(lr([x_1:y_1]), lr([x_2:y_2])) = frac(norm(x_1 y_2 - x_2 y_1), max(norm(x_1),norm(y_1)) max(norm(x_2),norm(y_2))) $
是超度量。坐标反演 $z arrow.r 1/z$ 是等距，有限点的嵌入是 $1$-Lipschitz 开嵌入。无公共射影零点的齐次多项式对及有理映射均诱导连续自映射；当 $K$ 的闭单位球紧时，带此度量的射影直线也紧。
]

== 二次随机算子与随机吸引子

#definition[三次随机遗传张量与二次随机算子][
设 $iota$ 为有限状态集，$R$ 为线性序交换环。三次张量 $P=(P_(i j k))_(i,j,k in iota)$ 若满足
$ P_(i j k) >= 0, quad sum_(k in iota) P_(i j k) = 1 quad (i,j in iota) $
则称为三次随机的。若 $P_(i j k)=P_(j i k)$，称其在双亲指标下对称；若 $k != i$ 且 $k != j$ 时 $P_(i j k)=0$，则称其满足 Volterra 条件。张量诱导齐次二次映射
$ Q_P(x)_k = sum_(i,j in iota) P_(i j k) x_i x_j $
及标准概率单纯形 $Delta(iota)=lr(\{x in R^iota | x_i >= 0, sum_i x_i = 1\})$ 上的二次随机算子 $V_P=Q_P|_(Delta(iota))$。在特征零域上，对称化 $tilde(P)_(i j k)=frac(P_(i j k)+P_(j i k), 2)$ 保持二次映射、随机性及 Volterra 条件。
]

#theorem[基本性质][
在线性序域上，三次随机张量构成凸集，且任一二次随机算子都可由对称三次随机张量表示。有限标准单纯形上的二次随机算子连续；其不动点集闭，并且任何收敛轨道的极限都是不动点。Volterra 算子保持每个顶点不动。在坐标空间 $R^iota$ 上写成分量形式时，二次随机算子可微，其雅可比矩阵为
$ J_(k l)(x) = 2 sum_(i in iota) P_(i l k) x_i . $
]

#definition[双曲不动点][
设 $F: R^iota -> R^iota$ 在 $p$ 可微，记 $J_F(p)$ 为其弗莱歇导数在标准基下的矩阵。不动点 $p$ 称为双曲的，如果 $J_F(p)$ 复化后的所有特征值 $mu$ 都满足 $abs(mu) != 1$。若这些特征值均满足 $abs(mu)<1$，称为谱吸引不动点；若均满足 $abs(mu)>1$，称为谱排斥不动点；其余双曲不动点称为鞍点。
]

#theorem[谱分类与局部吸引][
当 $iota$ 非空有限时，双曲不动点恰分为谱吸引、谱排斥与鞍点三类，且吸引与排斥互斥。点 $p$ 为谱吸引不动点当且仅当 $J_F(p)$ 的幂收敛到零；此时存在 $delta>0$、$C>0$ 及 $gamma in (0,1)$，使
$ norm(F^n(x)-p) <= C gamma^n norm(x-p) $
对所有 $norm(x-p)<delta$ 与 $n>=0$ 成立。因而谱吸引不动点在离散时间下局部渐近稳定，并存在含 $p$ 的开邻域，其中每条轨道的迭代都收敛到 $p$。
]

#definition[随机动力系统与拉回吸引子][
设 $(Omega,cal(F),P)$ 为概率空间，$theta_t: Omega -> Omega$ $(t in bb(R))$ 为保测可测流，满足 $theta_(s+t)=theta_s theta_t$。连续随机动力系统是映射 $phi: [0,infinity) times Omega times E -> E$，满足余循环律 $phi_(t+s)(omega,x)=phi_t(theta_s omega, phi_s(omega,x))$、初值条件及联合连续性。对由非空逐点有界集合族构成且关于逐点包含封闭的宇宙 $cal(D)$，$K in cal(D)$ 称为 $cal(D)$-拉回吸收集，如果对任意 $B in cal(D)$、$omega in Omega$，存在 $T>0$，当 $t>=T$ 时 $phi_t(theta_(-t)omega)(B) subset.eq K(omega)$；若各纤维闭且非空、$omega -> K(omega)$ 可测，并在拉回意义下吸引每个 $B in cal(D)$ 且满足相应不变性，则称为 $cal(D)$-拉回吸引子。
]

在完备可分度量空间中，闭非空随机集由距离函数的可测性刻画，并具有 Castaing 可测选择；紧值随机集具有紧性集中与可测修正，其本质下确界仍是闭随机集。

#theorem[吸引子存在唯一性与判据][
在完备可分度量空间中，若连续随机动力系统存在 $cal(D)$-拉回吸收集且拉回渐近紧，则存在唯一 $cal(D)$-拉回吸引子，其纤维由拉回 $omega$-极限集
$ A(omega) = inter.big_(T>=0) overline(union.big_(t>=T) phi_t(theta_(-t)omega)(K(theta_(-t)omega))) $
给出。对强吸引子，波兰空间上存在可测强吸引子当且仅当存在紧的强吸引随机集；存在性、紧尾吸收与最终有界等五条条件等价。在 $l^2(bb(Z),bb(R))$ 的缓增宇宙中，若余循环的尾部平方能量一致趋于零，则拉回渐近紧性成立，从而上述吸引子存在唯一，其 Kolmogorov $epsilon$-熵可由有限盒覆盖估计控制。
]

上述假设的尖锐性可由换位矩阵与剪切矩阵分别说明谱间隙和单特征根的必要性，由仅具余正性的二次映射说明单纯形不变性不足以保证二次随机性，并由径向单位球收缩余循环说明渐近趋零条件不能省略。

== 刚体动力学与耗散动力半群

#definition[惯性张量与刚体运动][
设有限质点系的质量为 $m_i$，位置为 $q_i in bb(R)^3$。令 $C(u)$ 为向量 $u$ 的叉乘矩阵，则系统的惯性张量为
$ I(m,q) = sum_i m_i lr( norm(q_i)^2 I_3 - q_i q_i^t ) = sum_i m_i C(q_i)^t C(q_i). $
对密度为 $rho$ 的区域 $S$ 与基点 $c$，连续惯性张量由
$ I_(a b)(rho,S,c) = rho integral_S lr( delta_(a b) norm(x-c)^2 - (x_a-c_a)(x_b-c_b) ) dif x $
给出。两者皆对称，且相应二次型可写成 $sum_i m_i norm(Omega times q_i)^2$ 或 $rho integral_S norm(Omega times (x-c))^2 dif x$；故在非负质量或密度下均为半正定。关于质心的平移服从 Steiner 平行轴公式。特别地，半径为 $r$、质量为 $M$ 的均匀实心球关于球心各向同性，其张量为 $frac(2,5) M r^2 I_3$。刚体运动由 $q_i(t)=R(t)Q_i$（$R(t) in upright("SO")(3)$，$Q_i$ 为常体向量）刻画，等价于所有 Gram 内积 $q_i(t) dot q_j(t)$ 不随时间变化。
]

#theorem[主轴表示与欧拉方程][
对称惯性张量可经正向正交标架对角化：
$ R^t I(m,q) R = "diag"(I_0,I_1,I_2), quad 0 <= I_0 <= I_1 <= I_2. $
在主轴上，体角速度 $Omega$ 与空间角速度 $omega$ 满足 $C(Omega)=R^t R'$ 和 $omega=R Omega$。欧拉方程取形式
$ (I Omega)' + Omega times (I Omega) = 0; $
当 $I="diag"(I_0,I_1,I_2)$ 时，其分量为
$ dot(Omega) = lr( frac(I_1-I_2,I_0) Omega_1 Omega_2, frac(I_2-I_0,I_1) Omega_2 Omega_0, frac(I_0-I_1,I_2) Omega_0 Omega_1 ). $
解保持转动动能 $2K=sum_i I_i Omega_i^2$ 与角动量平方 $|C|^2=sum_i I_i^2 Omega_i^2$ 不变；常轴转动由矩阵指数 $exp(t C(omega))$ 给出，而 Z–X–Z 欧拉角全局覆盖 $upright("SO")(3)$ 并给出相应的角速度运动学公式。
]

#definition[连续动力半群与吸引子][
设 $H$ 为伪度量空间。族 $S_t:H-> H$（$t>=0$）称为连续动力半群，若 $S_0$ 为恒等映射、$S_(t+s)=S_t compose S_s$，且每个 $S_t$ 连续。对 $A,B subset H$，定义有向 Hausdorff 半距离
$ rho_H(A,B) = sup_(x in A) inf_(y in B) d(x,y) in [0, infinity]. $
称 $K$ 一致吸引 $D$，若 $rho_H(S_t(D),K) -> 0$ $(t->infinity)$。有界吸收集 $B_0$ 满足：每个有界集 $B$ 经有限时间后被映入 $B_0$；存在这样的 $B_0$ 时称系统最终耗散。闭、有界、严格不变且一致吸引所有有界集的集合称为全局吸引子。指数吸引子则是紧致非空、具有限上盒维数、前向不变，并以某统一正速率指数吸引所有有界集的集合。还记
$ omega(B) = inter.big_(t>=0) overline(union.big_(tau>=t) S_tau(B)). $
]

#theorem[全局吸引子的刻画][
设 $(S_t,H)$ 是度量空间上的连续动力半群，具有有界吸收集 $B_0$。则以下三条等价：存在紧致全局吸引子；存在紧致吸引集；系统渐近光滑，即每个有界前向不变集均被某个位于其闭包中的紧集一致吸引。此时紧致全局吸引子唯一，并由
$ A = omega(B_0) = inter.big_(t>=0) overline(union.big_(tau>=t) S_tau(B_0)) $
给出。
]

#proof[
关键是渐近光滑所提供的一致序列紧性：对 $t_n->infinity$ 及 $x_n in S_(t_n)(B_0)$，总可抽取收敛子列，因而 $omega(B_0)$ 紧。若它不一致吸引 $B_0$，则可取 $t_n->infinity$ 与点到 $omega(B_0)$ 的距离始终大于某正数的点列；其收敛子列的极限应属于 $omega(B_0)$，矛盾。半群律与尾轨道刻画给出严格不变性。最后，任意两个全局吸引子互相一致吸引，结合闭性即得彼此包含，故唯一。
]

对全有界集 $K$，以 $N_r(K)$ 表示直径不超过 $r$ 的有限覆盖的最小基数，并定义上盒维数
$ overline("dim")_B K = limsup_(r -> 0^+) frac(log N_r(K), -log r). $
若在充分大的时刻，系统在某个有限维映射方向上压缩，则可由覆盖数的迭代得到幂律增长，从而控制吸引子的维数。

#theorem[挤压与指数吸引子][
设连续半群在完备度量空间中有界闭的最终自吸收集 $X$ 上作用，且对某 $T>0$ 存在 $theta in [0,1)$、$L>=0$ 及映入有限维实赋范空间 $F$ 的映射 $Psi$，使
$ d(S_T z_1,S_T z_2) <= theta d(z_1,z_2) + L norm(Psi(z_1)-Psi(z_2)). $
则 $omega(X)$ 是紧致全局吸引子并具有有限上盒维数；记 $d=dim F$，有显式界
$ overline("dim")_B omega(X) <= d frac(log lr( 1 + frac(8L,1-theta) ), -log lr( frac(1+theta,2) )). $
同样的压缩估计给出 $X$ 中吸引子的有限维数界。若离散时刻的吸引集可由 Banach 平滑–压缩分解构造，并关于时间具有 Hölder 正则性，则可提升为连续指数吸引子，其维数同受此界控制。
]

此外，渐近光滑还可由两类判据得到：一是 Khanmamedov–Chueshov–Lasiecka 型 $Psi$ 判据，二是“压缩加序列预紧”判据。严格 Lyapunov 函数沿轨道单调不增，LaSalle 不变性原理断言其极限集中只含常点。Koopman 算子 $K_t g=g compose S_t$ 把半群作用转置为函数空间上的作用；生成元特征函数按 $e^(lambda t)$ 演化，而 $L^2(mu)$ 拉回有界当且仅当推前测度满足 $mu compose T^(-1) <= C^2 mu$。持久性理论用正集 $X_+=\{x in X: rho(x)>0\}$ 与“偏移–恢复”估计，在紧性条件下把弱持久提升为一致持久。可逆性则迫使可逆概率测度集中于常点集：平移半群没有可逆概率测度，平面旋转的圆周均匀测度虽不变却不可逆。线性指数收缩流 $S_t(x)=e^(-gamma t)x$（$gamma>0$）以 $\{0\}$ 为全局及指数吸引子；平稳流在非平凡空间中则没有紧致吸引集。

== 区间交换、组合曲面与索菲克均值维数

#definition[区间交换变换][
设 $d >= 1$，$lambda = (lambda_0, ..., lambda_(d-1))$ 为正长度向量，$pi in S_d$。记
$ abs(lambda) = sum_(i=0)^(d-1) lambda_i, quad beta_i = sum_(j < i) lambda_j, quad I = [0, abs(lambda)) $，
并令 $I_i = [beta_i, beta_(i+1))$。在 $I_i$ 上定义
$ T(x) = x + w_i, quad w_i = sum_(pi(j) < pi(i)) lambda_j - beta_i. $
称 $T$ 为区间交换变换。
]

$T$ 是 $I$ 上的双射并保持一维 Borel--Lebesgue 测度；其逆由长度向量按 $pi^(-1)$ 重排、置换取 $pi^(-1)$ 得到。内不连续点集为 $D_T = lr(\{ beta_1, ..., beta_(d-1) \})$。

对非空半开子区间 $J = [a,b) subset.eq I$，令
$ r_J(y) = op("min") lr(\{ n in bb(N) | n >= 1 and T^n(y) in J \}), quad T_J(y) = T^(r_J(y))(y). $

#theorem[首返诱导][
任意非空半开子区间 $J = [a,b) subset.eq I$ 中每一点都在 $T$ 的正迭代下返回 $J$。进而 $J$ 可分解为 $1 <= M$ 且 $M <= d+2$ 个半开区间 $[gamma_ell, gamma_(ell+1))$，使 $r_J$ 在每块上为常数，且 $T_J$ 在每块上为平移。特别地，$T_J$ 是 $J$ 上的双射。
]

称 $pi$ 不可约，若它不保持任何真非空前缀 $\{0, ..., k-1\}$（$1 <= k$ 且 $k < d$）。记前向轨道为 $cal(O)_+(x) = \{ T^n(x) | n in bb(N) \}$。若 $d >= 2$，每个内不连续点的前向轨道无限，且不同内不连续点的前向轨道互不相交，则称 $T$ 满足 Keane 的无限不同轨道条件。

#theorem[Keane 极小性][
若区间交换变换 $T$ 满足无限不同轨道条件，则 $I$ 中没有周期点，且每条前向轨道都访问每个非空半开子区间 $[a,b) subset.eq I$，因而是稠密的。
]

#proof[
反设某条轨道避开区间 $J$。利用首返分拆沿轨道追踪不连续点的像：若两次穿过的分块重复或相交，就会得到两个不同内不连续点的前向轨道相交，违背无限不同轨道条件。否则每次返回 $J$ 都诱导出更细的首返分块，迭代无穷与 $J$ 的有限长度矛盾。
]

例如二区间交换 $R_alpha$ 表示模 $1$ 旋转；无理 $alpha$ 时它满足无限不同轨道条件并极小，而 $alpha = 1/2$ 时置换仍不可约，却不满足该条件，所有点均为二周期点。

曲面部分有两类相容模型。奇异叶状结构将空间分成路径连通叶，并在有限奇点集上记录叉数 $P_F(s)$；横截弧的分拆、叶同痕及同胚推出均保持叶结构。对适配的叶状矩形复形 $C$，有欧拉--庞加莱恒等式
$ 2 chi(C) = sum_(s in "Sing"(F)) (2 - P_F(s)) = I(F). $
折纸则由方集 $"Sq"$ 上的两个置换 $sigma_a, sigma_b$ 给出，角置换为 $sigma_c = sigma_a^(-1) sigma_b^(-1) sigma_a sigma_b$，顶点集是它的轨道商。若顶点 $v$ 的轨道长为 $e(v)$，令 $k(v) = e(v)-1$，则
$ sum_(v in V(O)) e(v) = abs("Sq"|), quad sum_(v in V(O)) k(v) + 2 = 2 g(O), $
其中 $g(O) = (abs("Sq") - abs(V(O)))/2 + 1$ 是拓扑亏格；覆盖由交织两个置换的映射给出，并满足纤维分歧和与组合 Riemann--Hurwitz 公式。作为代数旁支，二阶自由群的特自同构由 Crisp--Paoluzzi 三个生成元生成，其阿贝尔化核是内自同构群，且每个保向自同构把角交换子送到共轭。

设 $G$ 为离散群。取 $d_i > 0$ 与 $sigma_i : G -> "Sym"(d_i)$，若对任意 $s,t$ 满足乘法的坐标比例趋于 $1$，而 $s != t$ 时使 $sigma_i(s)$ 与 $sigma_i(t)$ 相等的坐标比例趋于 $0$，则称其为序列索菲克逼近。无限群的逼近次数自动趋于无穷；可数群索菲克当且仅当存在这样的逼近，可数顺应群均有逼近。给坐标配置赋予归一化二次乘积度量，并令 $Y_i(F,delta)$ 为在有限集 $F$ 上满足 $sigma_i$ 近似等变的点集；索菲克均值维数由
$ "mdim"_Sigma(X,G) = op("sup")_(epsilon > 0) op("inf")_(F, delta > 0) op("limsup")_i frac("Widim"_epsilon(Y_i(F,delta)), d_i) $
定义。由分离集的尺度熵可定义上下索菲克度量均值维数，而多尺度贪婪拟铺砌、前向块编码、后向坏坐标估计及稀疏锥的覆盖维数界把有限置换模型与覆盖阶联系起来。

#theorem[索菲克均值维数基本定理][
设群 $G$ 连续作用于紧空间 $X$，$Sigma = ((d_i),(sigma_i))$ 为序列索菲克逼近且 $d_i > 0$。则 $"mdim"_Sigma(X,G)$ 与紧致逼近度量无关，并与开覆盖定义一致；它与上下索菲克度量均值维数满足比较不等式。若 $G$ 可数离散且顺应、$X$ 非空紧致可度量化，则
$ "mdim"_Sigma(X,G) <= "mdim"(X,G). $
]

#proof[
关键是将轨道集用近似置换和 Følner 型覆盖控制。先由勒贝格数把宽度维数转成有限开覆盖的约化阶；多尺度拟铺砌把近似等变配置编码为块配置，边界误差由坏坐标估计吸收。对可数顺应群取右平移 Følner 形状，覆盖阶在平移下仅增加受控边界项，除以 $d_i$ 后取极限便得到上界；比较不等式同理由分离集对数计数与覆盖阶的互相估计得到。
]

== 符号动力学：度量、熵与有限型构造

设 $iota$ 为指标集。一个穷竭是一列有限子集 $E_n subset.eq iota$，满足 $E_0 = emptyset$、$E_n subset.eq E_(n+1)$，且 $union.big_(n in bb(N)) E_n = iota$。任意可数指标集均有穷竭。对 $x,y: iota -> A$，令
$ ell_E(x,y) = op("sup") lr(\{ n in bb(N) | x|_(E_n) = y|_(E_n) \}), $
并定义广义Cantor距离
$ d_E(x,y) = cases(
  0 & "若" x = y,
  2^(-ell_E(x,y)) & "否则"
) . $
当 $A$ 离散时，该距离诱导乘积拓扑。保持窗口的坐标自映射给出 $1$-Lipschitz前复合，保持窗口的置换给出等距，单射字母映射给出等距嵌入。

#definition[滑动块码][由有限窗口局部规则诱导的移位交换连续映射称为滑动块码。有限离散字母表上，连续单射且与移位交换的自映射必为满射。此语言也用于刻画拓扑共轭、右闭因子与有限前瞻重编码。]

设 $A$ 有限，以 $a x$ 表示在单边序列 $x in A^(bb(N))$ 前添加符号 $a$。连续函数 $g: A^(bb(N)) -> bb(R)$ 若非负且对所有 $x$ 有
$ sum_(a in A) g(a x) = 1, $
则称为 Doeblin 函数。其转移算子为
$ L_g f(x) = sum_(a in A) g(a x) f(a x). $
概率测度 $mu$ 若满足 $L_g^* mu = mu$，称为 $g$-测度或 Doeblin 测度。有限字母表上每个连续 Doeblin 函数都存在 $g$-测度，且条件于移位不变正测集仍得到 $g$-测度。

#theorem[Doeblin测度的非唯一性][对每个 $epsilon > 0$，存在四符号字母表上的合法 Berger–Hoffman–Sidoravicius 规则，其诱导的正则 Doeblin 函数具有 $ell^(2+epsilon)$ 变差可和性，并存在两个不同的共轭遍历 $g$-测度。]
#proof[关键是用掩码符号的选择器与偏差逐层指定嵌套标记和祖先块；参数 $P$ 取足够大，使各层标记缺口、二项尾和 Hoeffding 误差的失败概率可和，同时偏差满足 $ell^(2+epsilon)$ 可和性。正则性保证转移核为 Feller 核，存在性给出至少一个 $g$-测度；坐标翻转对合把正尾签名测度变为负尾签名测度，从而得到两个不同的遍历测度。]

#theorem[Markov移位与sofic表示][设 $M$ 为有限字母表上的零一转移矩阵且每行有非零元。相应单边 Markov 移位拓扑传递当且仅当 $M$ 不可约，拓扑混合当且仅当 $M$ 本原；其周期 $p$ 点数等于长度 $p$ 的闭游走数，也等于 $op("tr")(M^p)$。二边子移位是 sofic 的当且仅当它由本质有限标号有向多重图表示；其最小右分辨表示即 Fischer 图在同构意义下唯一，右闭因子可由有限前瞻图重编码。]
#proof[周期点与闭游走逐一对应，故取矩阵迹；不可约性给出任意状态间的正长道路，本原则使长道路均匀存在。图表示的“仅当”方向由有限秩语言与 Fischer 构造得到。]

#theorem[词复杂度、Følner熵与因子单调性][设 $X$ 是有限字母表上的单边子移位。长度为 $n$ 的前缀块数称为词复杂度 $p_X(n)$，它满足次可乘性
$ p_X(m+n) <= p_X(m) p_X(n). $
若 $X$ 非空且移位不变，则 $op("log") p_X(n) / n$ 收敛到其下确界，并等于覆盖拓扑熵。对一般群上的子移位，沿右 Følner 序列 $F_n$，$op("log") abs(L_(F_n)(X)) / abs(F_n)$ 收敛到拓扑熵；因子映射不增拓扑熵，共轭保持熵。对移位不变概率测度，有限窗 Shannon 熵沿 Følner 序列收敛到测度熵，且测度熵不超过拓扑熵；达到等号者为最大熵测度。]
#proof[次可乘性来自长块分解为短前缀与后缀，Fekete 引理给出极限。Shearer 不等式比较不同窗口的块数，推出沿 Følner 序列的收敛及因子不增熵；测度情形对有限窗 Shannon 熵作同样的窗口比较，再取下确界。]

#theorem[Chacón子移位][由递归 $C_0 = (0)$、$C_(n+1) = C_n C_n 1 C_n$ 生成的两边 Chacón 子移位非空、极小且无周期点，并具有线性因子复杂度上界。其拓扑熵为 $0$，且存在唯一移位不变 Borel 概率测度；该测度在单位移位下弱混合，因而子移位拓扑弱混合，但它不是 Toeplitz 子移位。作为紧致无孤立点的极小系统，它与三分 Cantor 集同胚，共轭给出三分 Cantor 集上一个极小且拓扑弱混合的自同胚。]
#proof[字长递推与禁止两个连续的 $1$ 给出极小性和线性复杂度；非周期性与紧致性推出唯一遍历。Koopman 点谱判据把点谱化为 $\{1\}$，于是唯一不变测度弱混合。无限紧致系统上的全局极小同胚无孤立点，故同胚于 Cantor 集。]

== 符号动力系统中的子移位、熵与极小性

#definition[子移位与有限型][
设字母表 $A$ 带拓扑，$G$ 为幺半群；双向情形取 $G = bb(Z)$ 或 $bb(Z)^2$。在 $A^G$ 上以平移为作用，闭且平移不变的子集 $X$ 称为子移位，其允许的有限模式构成语言 $L(X)$。若存在有限禁集 $F$，使 $X$ 恰为避开 $F$ 一切平移的配置集合，则称 $X$ 为有限型。对 $bb(Z)^2$ 上的 Wang 瓦片集 $T$，若配置中每块瓦片属于 $T$ 且相邻南北、东西颜色相符，则称其为 $T$-铺砌，其全体构成子移位。含非零周期配置者称为周期；非空且每个配置均无非零周期者称为非周期。
]

#theorem[拓扑 Markov 表示与高阶块][
设 $A$ 为有限离散字母表。任一单边有限型子移位都与某个 $lr(\{0,1\})$-矩阵 $M$ 的一步拓扑 Markov 移位拓扑共轭。其 $N$ 块编码 $beta_N(x)(n) = (x_n, dots, x_(n+N-1))$ 给出 $X$ 与 $N$ 块表示的同胚，逆为首坐标投影；若禁集支集含于 $lr(\{0, dots, N\})$，则 $N$ 块表示恰为一步 Markov 移位，双边情形同理。树移位中生成元平移不变即推出全部词平移不变；在有限字母表上，有限型等价于存在有限前缀闭禁集，也等价于存在 $n>0$ 使成员资格由所有高度 $n$ 的根块是否属于某固定有限集决定。Wang 子移位由三点 $L$ 形窗口定义；有限非空瓦片集给出有限型子移位，且若其容许周期铺砌，就容许具有两个线性无关周期的铺砌。无限垂直计数器瓦片集有周期铺砌却无独立周期铺砌，故有限性不可去。
]

#proof[
关键是重叠块编码。令状态为长度 $N$ 的块，相邻状态当且仅当前一块的后 $N-1$ 位等于后一块的前 $N-1$ 位，且二者合并出的长度 $N+1$ 块不触犯禁集；编码遂把原平移化为一步 Markov 平移。一般有限型可取足够大窗口纳入全部禁集，逆由首坐标投影给出，故得拓扑共轭；双边情形按相同方式处理坐标延拓。
]

#theorem[熵与加权维数][
对 $bb(Z)^d$ 上的子移位 $X$，记边长 $n$ 盒内允许模式数为 $L_n(X)$。盒 Fekete 极限定理给出
$ h(X) = lim_(n -> infinity) frac(1, n^d) log L_n(X) = inf_(n >= 1) frac(1, n^d) log L_n(X) $.
任一真非空子移位的拓扑熵严格小于 $log abs(A)$。测度熵以盒柱分拆的条件熵下确界定义，对不变概率测度仿射；满移位上达到最大熵 $log abs(A)$ 的不变测度唯一，即均匀 Bernoulli 乘积测度。加权情形中，给定收缩权 $0 < r_a < 1$，由加权前缀和定义压力 $P_X(s)$，则 Hausdorff 维数为临界指数 $inf lr(\{s >= 0 | P_X(s) <= 0\})$，双 Lipschitz 编码保持该维数。
]

#theorem[语言分类、强不可约性与自同构][
对单边子移位 $X$，后继集构造把 $X$ 表为一步状态 Markov 移位的块码像。$X$ 为 sofic 当且仅当存在有限 $lr(\{0,1\})$-标记 Markov 表示，也当且仅当其词后继集族有限。二元字母表上的 sofic 移位对二元并封闭，且严格层级“有限型—sofic—全部子移位”在布尔字母表上成立。称 $X$ 强不可约，若存在有限集 $K$ 使任何满足 $b^(-1)a in.not K$ 的两局部块都能同时实现；等价地，$F_1$ 与 $F_2 K$ 不相交。满移位、空移位、至多一个配置的移位及有限群上的子移位均强不可约；群同构搬运保持有限型与强不可约性。拓扑自共轭构成自同构群，满移位的右平移给出 $G$ 到该群的单射；无限群上的两点常值有限型移位却不强不可约。
]

#theorem[极小性、唯一遍历性与低复杂度类][
设 $X$ 为有限离散字母表上的双边子移位。阶乘且含任意长词的语言可由某配置实现，双向可延拓语言的全体有限因子恰为原语言。极小性等价于 $X$ 非空且每点一致回复并与 $X$ 有相同因子语言，也等价于存在 $R$ 使每个允许词都是每个长度 $R$ 允许词的中缀。Oxtoby 判据指出，$X$ 唯一遍历当且仅当每个有限词的窗口频率一致收敛；再加入极小性即得严格遍历。Morse–Hedlund 定理断言 $p_X(k) <= k$ 时 $X$ 有限。具有右弱规范性质的移位以经验词频率定义准正则点与测度泛型点，并可用规范循环逼近不变测度；非空允许柱集可分离不同概率测度。

Toeplitz 点是每个坐标均落在一条双向单色等差数列上的双向序列，其闭平移壳是极小 Toeplitz 子移位；Gottschalk–Hedlund 判据将其刻画为每个中心有限块都沿双向等差数列重复出现。对无理斜率 $alpha in (0,1)$，机械 Sturmian 序列编码单位圆上长度 $alpha$ 的半开弧；其子移位极小、非周期、唯一遍历、熵为零且因子复杂度 $p_X(n) = n+1$。相位映射到圆周无理旋转是连续满射，除 $alpha$ 的整数轨道外纤维为单点，在原点上方恰含两点。任何到无限紧致度量空间双向膨胀系统的连续满因子映射必为拓扑共轭。
]

== 闭链比较与原生铺砌的纯离散谱

设 $sigma$ 为字母表至少含两个字母的 Pisot 原始替换，$beta$ 为其 Perron 特征值，$ell$ 为满足 Perron 长度关系的正屋顶函数。替换在有限支撑的边链上线性诱导映射 $S$；边界为零的边链称为闭链，其范数取系数绝对值之和。

#definition[闭链比较][
称 $sigma$ 满足闭链比较性质，若对任意非零闭链 $C$ 与任意闭链 $D$，均存在常数 $K>0$，使得对一切 $n >= 0$，
$ norm(S^n D)_1 <= K norm(S^n C)_1 . $
]

形式指数沿单射加性高度将 Laurent 群代数专门化为幂级数，使系数和与首项运算相容，并把清除后的 Laurent 关系化为可逐层估计的表达式。相应的算术事实是：删去一个共轭后，Pisot 代数整数的其余共轭之任一非空乘积均不能为有理数，且指标允许重复。

#definition[原生悬浮与瓦片起点][
在双边合法子移位 $X_sigma$ 上，屋顶步长 $T_ell$ 将一对 $(x,t)$ 变为 $(x', t-ell(x_0))$，其中 $x'$ 为左移一行。整数作用由 $T_ell$ 生成；其轨道空间称为原生悬浮，记为 $Y_sigma$。由于屋顶严格为正，$Y_sigma$ 是紧可度量化流空间。若某代表元的第一坐标为 $i$ 且负的第二坐标等于 $s$，则称在物理位置 $s$ 处有标号 $i$ 的原生瓦片。两个悬浮点在一个窗口上一致，是指该窗口内所有位置的标号瓦片完全相同。底移位的非空性来自无界原始超词与嵌套闭中心柱；其非周期性则由周期块重复时的精确群体恒等式推出。
]

对有限多个悬浮行作实际叠加，并记录每个物理起点的标号重数，便得到有限瓦片包。不同起点在实轴上组成双无限严格递增序列，任一有界半开区间中的带标号起点数有限且可以精确计数。

#proposition[有限包的密度与补丁堆积][
每个非空有限瓦片包都具有确定的物理字母频率且不周期；在等长物理窗口中，各标号的计数与相应频率之差一致有界。对任一固定粗相位和固定物理窗口，其中出现的不同精确补丁至多有一致界，尽管该相位的纤维可以是无限的。
]

当 $sigma$ 非空且 $ell$ 满足 Perron 长度关系时，替换提升为原生悬浮上的连续映射：在代表元上替换整条双边合法行，并把物理偏移乘以 $beta$。每个父字的像长为原长的 $beta$ 倍，故屋顶接缝的两个像重合。首个后代的切口逐层复合；有限父块在其两个边界之间恰好拼出迭代字，各层物理端点均按 $beta$ 缩放。

#proposition[后代、补丁增长与正则包][
完全定位的瓦片起点决定一个悬浮点。足够大的中心窗口上精确一致，会使任一连贯度量观测一致接近；若两个逆历史共享一个零级瓦片，则沿正向膨胀，它们在整条历史的拓扑中渐近。单个内部含原点的公共瓦片亦给出半径按膨胀增长的精确一致窗口。正则相位上的互不相交行包可由紧性延拓至全体相位，在固定基数纤维上穷尽整个纤维，并在其闭包中保持不存在公共定位瓦片；同粗相位的这一条件也是闭的。
]

#theorem[Pisot 猜想的闭链比较约化][
若闭链比较性质成立，则原替换的合法子移位及其正屋顶悬浮流具有纯离散谱，且二者各自的不变测度唯一。尚待验证的代数输入只是实际替换闭链的系数范数具有统一界。
]

#proof[
关键是将窗口密度与补丁堆积转化为正则包上的不相交性，再由闭链比较把任一闭链的增长受控于一条非零基链。有限包频率与补丁增长先给出增长窗口上的稳定性，逆补丁的一致连续性与紧性再把正则相位上的不相交包延拓至全空间。闭链比较沿边替换迭代控制系数，使归一化极限与基链选择无关；最后由大窗口分离和父块增长推出不同相位对应不同原子，从而得到谱的离散性及测度唯一性，历史碰撞则排除逆极限中的重叠情形。
]

== 不可约 Pisot 替换的纯离散谱

#definition[原生悬架][
设 $sigma$ 是有限字母表上的非擦除本原替换，$beta$ 为其 Perron 数，$ell$ 为相应的 Perron 长度函数，$X_sigma$ 为双边替换子移位，$T$ 为左移。原生悬架 $S_sigma$ 是 $X_sigma times bb(R)$ 对关系
$ (x,t) tilde (T x, t - ell(x_0)) $
生成的等价关系的商。第二坐标的平移下降为 $S_sigma$ 上的连续实流 $phi_t$。屋顶长度的正下界保证商投影开且 $S_sigma$ 可度量。砖块左端点给出定位的起始；在有界窗口内取有限计数所得的可加贡献不依赖代表元，并在跨越屋顶边界时把整数求和重编号一步，因而在接缝处仍然连续。
]

#definition[祖先历史与相位群][
祖先历史是由原生膨胀连接起来的序列 $(x_n)_(n>=0)$，即 $x_n$ 是 $x_(n+1)$ 的膨胀像，取乘积拓扑的子空间。膨胀更新序列的头部，删除首项给出其逆。第 $n$ 层的物理时间按 $beta^(-n)$ 缩放。对各层周长取模后，时间方向嵌入可数乘积环面，其拓扑闭包 $G_sigma$ 是紧交换群。平移给出 $G_sigma$ 上的稠密群旋转，并具有唯一的 Haar 概率 $m_G$。关联矩阵在相位差上诱导线性映射，其逆为丢弃首坐标的左移。
]

#proposition[纤维的单点化][
设 $pi$ 是从祖先历史空间到 $G_sigma$ 的连续等变相位映射。在本原性假设下，相对于相位概率，几乎每个纤维的基数有限且等于某个固定正整数。若正则纤维的闭包中两个不同的有标号砖块起始发生重合，则有限窗内两个完整包的带符号计数测度之差可由一个三角检验检测，且检测事件是闭集。覆盖紧窗口的有限多个中心以及正则行之间的分离排除了这种重合。因此相对于 $m_G$，纤维几乎处处是单点。
]

#proof[
关键是把纤维基数与碰撞检测分开处理。纤维计数函数是 Borel 的，并因等变性在流下不变；稠密群旋转的唯一遍历性使其几乎处处等于固定正整数 $c$。若 $c>1$，对正则纤维作全枚举并观察其闭包：在孤立未匹配起始处的三角检验至少保留其一半高度，而有限覆盖给出一个闭的错配事件。同相位对上的任意不变概率都投影到 $m_G$，完整包的无序相等关系迫使所检验的计数差几乎处处为零；极小性又排除了非空闭错配事件，故 $c=1$。
]

#theorem[不可约 Pisot 替换的纯离散谱][
设 $sigma$ 是有限正基数字母表上的不可约 Pisot 替换，$beta > 1$ 为其 Perron 数，$ell$ 为相应的 Perron 长度函数。则替换子移位上的平移、原生悬架上的实流以及由 $ell$ 定义的原生铺砌流都具有纯离散谱；等价地，相应的平方可积空间由流的特征函数完全张成。字母表大小可以是任意正整数，单字母端点另行处理；关联矩阵的行列式也不必是单位。
]

#proof[
证明分代数、几何与谱三步。代数部分把有限父块登记在共同计数网格上，用循环张成和分母清除比较迭代系数质量，并以任意阶的遗漏共轭障碍排除退化，由此得到各层相位纤维的一致有限性。几何部分由上述命题给出几乎处处单点的等变相位映射。设该映射为 $pi:H -> G_sigma$，则拉回 $pi^*$ 是 $L^2(G_sigma,m_G)$ 到 $L^2(H,mu)$ 的等距线性同构。紧交换群旋转具有完全的特征函数系，有限坐标特征及其共轭给出一组直接可控的特征；把它们拉回便得到 $H$ 上流的特征函数。最后取时间平均屋顶的截面并与符号移位比较，纯点谱即传递到原生悬架、替换子移位与铺砌流。
]

== 本原 Pisot 替换的纯离散谱

#definition[本原 Pisot 替换与平均屋顶][
设字母表 $cal(A)$ 有限，$sigma$ 是其上的本原替换，关联矩阵 $M$ 在 $bb(Q)$ 上不可约。假设 $M$ 为 Pisot 型：它有唯一模最大的正实 Perron 根 $lambda > 1$，而其余特征根的模均小于 $1$。取归一化正 Perron 频率向量 $f$，并记
$ c = sum_(i in cal(A)) ell(i) f_i , quad psi(i) = ell(i) - c . $
这里 $ell : cal(A) -> bb(R)$ 为字母长度，$c$ 为平均屋顶，$psi$ 为中心化长度观测。
]

记 $X_sigma$ 为相应的合法双边移位，$S$ 为移位映射。下述估计同时给出稳定方向和中心化观测的一致控制。

#theorem[稳定方向的指数收缩与一致偏差][
存在 $rho in (1/2, 1)$ 及常数 $C > 0$，使得对每个消去 Perron 方向的行向量 $w$ 都有
$ sum_u abs((w M^n)_u) <= C rho^n . $
因此这些行向量的幂按逐项 $ell^1$ 范数绝对可和。进一步，对每个合法双边块，中心化字母计数与平均屋顶之间的偏差在全部端点上一致有界。
]

#proof[
关键是按 Perron 分解把行向量分成 Perron 分量与其余特征空间分量。$M$ 在 $bb(Q)$ 上不可约，故其特征多项式可分，非 Perron 部分半单；取 $rho$ 为 $1/2$ 与非 Perron 特征根模的最大值，即得所需的几何估计。对中心化观测，将所有一级真前缀的贡献相加，其绝对值级数有共同的优级数，从而每个合法块由两个端点展开所得的偏差受同一常数控制。
]

#theorem[屋顶上同调与常数屋顶共轭][
合法双边移位非空且极小。存在连续函数 $g : X_sigma -> bb(R)$ 满足
$ g(S x) - g(x) = psi(x_0) . $
于是把悬挂坐标的偏移改为 $t + g(x)$，并以 $t - g(x)$ 为逆，给出同胚
$ "Susp"(sigma, ell) ≃ "Susp"(sigma, c) . $
]

#proof[
关联矩阵的正次幂使每个字母在统一层级出现于每个超词中，从而每个合法词以可控层级出现，极小性随之成立。前一定理给出中心化观测前向和的一致有界性，由 Gottschalk–Hedlund 定理得到连续转移函数 $g$。将 $g$ 加到悬挂偏移上就把变屋顶化为常数屋顶，逆向只需减去同一转移函数。
]

#theorem[唯一不变概率与纯离散谱][
$X_sigma$ 上存在唯一移位不变概率 $mu$。取 $mu$ 与长度 $c$ 的基本区间上的 Lebesgue 测度之积并作归一化，再商去屋顶等价关系，所得概率 $nu$ 是常数屋顶悬挂流的唯一不变概率；相应 Koopman 算子在 $L^2(nu)$ 上具有纯离散谱。
]

#proof[
唯一性来自圆柱频率决定全部有限坐标边缘分布：每个模式的频率在一共同观测窗口上有一致估计，故任意两个移位不变概率在全部柱集上相等。乘积测度在常屋顶商流下不变；若另有不变概率，其符号底空间边缘仍是移位不变概率，因而必为 $mu$，于是悬挂概率也相同。最后，屋顶上同调把常屋顶流的谱分解拉回到符号系统，而同一配置上的窗口判别把有限替换的纯离散谱结论传递到当前系统。
]

#corollary[标记观测的刚性与包分离][
对有限间隙的带标记位移观测，误差充分小的近似平移必能由精确保持位置与标记的周期实现。当各标记对应的字母密度极限确定时，同一相位的真实端点观测互不相同。若标记记录完整的整数重数向量，则半径为 $r$ 与 $2r$ 的两个线性探针读数之差可恢复每个邻近格点的重数。由此，完整的正则历史包在投影后几乎处处一致，投影膨胀保持分离，并覆盖实际平铺。
]

== 张量坐标、圆周平移与单点悬挂

本节汇集纯离散谱论证中反复使用的几个代数与拓扑工具：有限坐标上的张量幂、有序极大子式、圆周平移、稳定列算子以及群代数的增广同态。它们在单点子移位的情形归结为一个显式的圆周模型。

#definition[张量幂与有序极大子式][
设 $R$ 为交换环，$I,K,T$ 为有限集，$A$ 是行集为 $I$、列集为 $K$ 的矩阵。其 $T$ 次张量幂的坐标由所有有序映射给出，即对 $i:T -> I$ 与 $j:T -> K$，令

$ (A^(⊗ T))_(i,j) = product_(t in T) A_(i(t), j(t)). $

若 $B$ 是行集为 $I$、列集为 $T$ 的矩阵，则对每个映射 $i:T -> I$ 可定义有序极大子式

$ m_i(B) = op("det")(B_(i(s), t))_(s,t in T). $

这里允许有序坐标重复；一旦 $i$ 有重复值，相应矩阵便有两行相同，故 $m_i(B)=0$。这一约定使得所有坐标族可以统一处理。
]

#definition[圆周平移][
设 $c>0$，记周长为 $c$ 的圆周为 $X_c = bb(R) / (c bb(Z))$。对实数 $t$，平移作用定义为 $tau_t(x)=t+x$。于是 $tau_(t+s)=tau_t compose tau_s$，且 $tau_c$ 为恒等映射；因此时间参数自然给出圆周上的加法 $bb(R)$-作用。
]

#definition[稳定列算子][
设 $R$ 为交换环，$alpha:R -> R$ 为环同态，$J$ 是有限集 $M$ 上的方阵，而 $B=(B_s)_(s in M)$ 为列向量。定义

$ cal(S)_alpha(J,B)_r = sum_(s in M) J_(r s) alpha(B_s), quad r in M. $

这个算子先逐坐标施加 $alpha$，再乘以矩阵 $J$；在对偶或特征向量坐标中，它描述了共轭向量的被动更新。
]

#definition[群代数的增广同态][
设 $G$ 为加法幺半群，$bb(Q)[G]$ 为其有理群代数。存在唯一的幺环同态 $epsilon:bb(Q)[G] -> bb(Q)$，使每个群单项式都映到 $1$，即

$ epsilon( sum_(g in G) q_g [g]) = sum_(g in G) q_g. $

换言之，$epsilon$ 就是忘却群坐标后对系数求和。
]

上述工具在单点子移位上给出一个特别简单的几何模型。下面的陈述表明，此时悬挂系统的拓扑只由屋顶长度决定。

#theorem[单点悬挂的圆周模型][
设 $(X,sigma)$ 为字母表上仅含一个元素的子移位，记其唯一元素为 $o$。给定屋顶函数 $rho$，记 $r=rho(o)$。则相应的悬挂系统自然同胚于周长为 $r$ 的圆周

$ bb(R) / (r bb(Z)). $
]

#proof[
因为 $X=\\{o\\}$，悬挂空间是区间 $[0,r]$ 上端点的两个副本，按 $(o,r)$ 与 $(sigma o,0)$ 相识别；而 $sigma o=o$，所以恰好把区间两端粘合。所得商空间是紧致的，且到周长为 $r$ 的圆周有显然的连续双射。圆周为 Hausdorff 空间，故该双射即为同胚。
]

因此，在单点情形，悬挂方向上的时间演化由圆周平移 $tau_t$ 给出，而屋顶函数的作用完全体现为圆周的周长 $r$。这使后续关于谱与回归性质的讨论可以化归为圆周上的经典傅里叶分析。

== 区间交换、Rauzy–Veech 归纳与平直曲面测度

#definition[区间交换与 Rauzy–Veech 归纳][
设 $cal(A)$ 为有限字母表，$pi=(pi_t,pi_b)$ 是顶、底两个排序，$lambda=(lambda_alpha)$ 为严格正长度向量。记
$
I_alpha^t = [sum_(pi_t(beta)<pi_t(alpha)) lambda_beta,\ sum_(pi_t(beta)<=pi_t(alpha)) lambda_beta),quad
I_alpha^b = [sum_(pi_b(beta)<pi_b(alpha)) lambda_beta,\ sum_(pi_b(beta)<=pi_b(alpha)) lambda_beta).
$
若顶、底排序无共同前缀，则称 $pi$ 不可约。令 $Omega^pi_(alpha,beta)$ 在 $pi_t(alpha)<pi_t(beta)$ 且 $pi_b(alpha)>pi_b(beta)$ 时为 $1$，在反向时为 $-1$，其余为 $0$，并置 $w(pi,lambda)=Omega^pi lambda$。变换 $T_(pi,lambda)$ 在每个 $I_alpha^t$ 上平移 $w(pi,lambda)_alpha$。记 α_t=π_t^{-1}(m−1), α_b=π_b^{-1}(m−1)。一步 Rauzy–Veech 归纳比较 $lambda_(alpha_b)$ 与 $lambda_(alpha_t)$，按较短者循环更新排序并剪切长度（另一情形由顶底交换共轭得到），同时配以初等整数矩阵 $B(pi,lambda)$。
]

#theorem[区间交换与 Rauzy–Veech 动力学][
顶子区间互不相交且并为 $J(lambda)=[0,abs(lambda))$，故 $T_(pi,lambda)$ 是 $J(lambda)$ 上的双射，Borel 可测且保持 Lebesgue 测度。一步归纳保持不可约性与长度正性，满足 $B(pi,lambda)lambda'=lambda$、$op("det") B(pi,lambda)=1$ 及总长收缩公式，并给出辛同余 $B^T Omega^pi B=Omega^(pi')$。迭代矩阵构成乘性余循环；对不可约 $pi$，除可数多个真线性子空间外，几乎所有正长度向量都可无限归纳。若互不相交的余循环块上反复出现各项至少为 $1$ 的正整数矩阵，则迭代总长趋于 $0$，变换无周期点且唯一遍历，唯一不变概率为归一化 Lebesgue 测度。归一化归纳在 Rauzy 类与单纯形之积上具有无限遍历不变测度，它与计数测度乘单纯形测度的乘积相互绝对连续，并推出几乎处处轨道稠密。
]

#definition[周期坐标与正锥][
闭曲面的三角剖分满足 $|F|=2(2g-2+|V|)$ 与离散 Gauss–Bonnet 恒等式 $sum_v kappa_v=2g-2$；相对同调商去边界后，其秩为 $2g+|V|-1$。对有向边类 $e_(f,0),e_(f,1),e_(f,2)$，在 $xi in op("Hom")(H,bb(C))$ 上定义三角面积
$
A_f(xi)=1/2 op("Im")(overline(xi(e_(f,0))) xi(e_(f,1))),
$
并令正周期锥为所有 $A_f(xi)>0$ 的 $xi$ 所成集合。取同调群的整数基即得周期坐标。
]

上述锥在周期映射空间中开且在正伸缩下不变；面积按 $r^2$ 缩放，而每个非零边周期在面关系和为零时仍不为零。相应的 Riemann 双线性面积 $sum_j op("Im")(overline(A_j) B_j)$ 被 $"SL"_2(bb(R))$ 保持，并在 $bb(R)$ 矩阵作用时按行列式缩放。特别地，周期空间 $bb(C)^d$ 上的标记变换 $ "GL"_d(bb(Z))$ 保持 Lebesgue 测度，而 $g in "GL"_2^+(bb(R))$ 将其缩放 $(op("det") g)^d$ 倍。

设连续正面积函数 $A$ 满足 $A(r dot x)=r^2 A(x)$，记单位截面为 $Sigma={A=1}$，截断锥为 $C_R(B)=\{r dot y | 0<r<=R,\ y in B\}$。以径向权 $sigma_m(dif r)=2m r^(2m-1) dif r$ 与 $Sigma$ 上的测度 $nu$ 作乘积像，得到 $2m$-齐次锥测度 $Upsilon_(m,nu)$。

#theorem[锥测度、归一化与环面层体积][
齐次锥测度满足 $Upsilon_(m,nu)(C_R(B))=R^(2m) nu(B)$，其支撑是径向映射下整个正半轴与 $nu$ 的支撑之乘积。反过来，任一在正伸缩下 $2m$-齐次且单位截断锥测度有限的非零 Borel 测度，都等于该测度单位截面质量乘以某个 $Upsilon_(m,nu)$。当 $m>=1$ 且 $ "SL"_2(bb(R))$ 作用与径向伸缩交换并保持 $A$ 时，截面概率测度 $nu$ 不变当且仅当 $Upsilon_(m,nu)$ 不变。对于单位面积环面层，$m=2$，其单位锥体积为 $pi^2/12$，相应曲面体积为 $pi^2/3$。
]

称 $y|-> cal(S)(y)subset.eq bb(R)^2 without \{0\}$ 为 $ "SL"_2(bb(R))$-等变和乐配置，若它可数且随群作用协变。记 $hat f_cal(S)(y)=sum_(v in cal(S)(y)) f(v)$，并记球内点数为 $N_cal(S)(y,R)$。

#theorem[Siegel–Veech 公式与格点计数][
若群作用保持概率测度 $nu$，则存在唯一常数 $c_cal(S)(nu)>=0$，使所有非负 Borel 函数 $f$ 满足
$
integral_Y hat f_cal(S) dif nu
= c_cal(S)(nu) integral_(bb(R)^2) f dif lambda,
$
且公式对 $f in L^1(bb(R)^2)$ 成立。由此球计数平均为 $pi c_cal(S)(nu) R^2$；若配置对跖对称，则短向量尾集测度至多为 $pi c_cal(S)(nu) epsilon^2/2$。在单位面积环面层上，全体非零和乐配置与本源和乐配置的 Siegel–Veech 常数分别为 $1$ 与 $6/pi^2$，逐点计数比值 $N_cal(S)(x,R)/(pi R^2)$ 分别趋于 $1$ 与 $6/pi^2$。其归一化 Masur–Veech 概率下，短和乐尾集精确为 $nu_0\{l_min<=epsilon\}=3 epsilon^2/pi$（$0<epsilon<1$）。一般地，余体积为 $1$ 的平面格满足 $N_(norm)(R)/(pi R^2) arrow.r 1$，原始格点计数经 Möbius 反演满足 $N_(p r im)(R)/(pi R^2) arrow.r 6/pi^2$。
]

令 $P$ 为连通上三角抛物子群，记 $g_t=upright("diag")(e^t,e^(-t))$、$u_s$ 为上平移单参数群，并定义抛物 Følner 平均
$
I_(mu_0,S_0,T)(phi)
= T^(-1) integral_0^T (2S_0)^(-1) integral_(-S_0)^(S_0) integral_Y
phi(g_t u_s dot y) dif mu_0(y) dif s dif t .
$

#theorem[抛物平均与等分布][
对任意 Borel 概率测度 $mu_0$，抛物 Følner 平均的弱星极限是 $P$-不变概率测度；当 $mu_0$ 为单位质量 $delta_x$ 时，极限的支撑包含于闭轨道 $overline(P dot x)$。在阿贝尔微分分层上，单位面积概率测度沿 $T arrow.r +infinity$ 的抛物 Cesàro 平均对连续观测量收敛到该概率测度上的积分，且这一等分布具有一致的收敛性。
]

== 热力学压力、变分原理与零温极限

设 $X$ 为紧致非空度量空间，$T:X->X$ 为连续映射，$phi:X->bb(R)$ 为连续势。有限可测划分及其公共加细是度量熵与压力的共同起点。

#definition[可测划分熵][
给定 $T$-不变 Borel 概率测度 $mu$ 与有限可测划分 $cal(P),cal(Q)$，令
$ H_mu(cal(P)) = -sum_(A in cal(P)) mu(A) log mu(A), $
$ H_mu(cal(P) | cal(Q)) = sum_(B in cal(Q)) mu(B) sum_(A in cal(P)) - frac(mu(A inter B), mu(B)) log frac(mu(A inter B), mu(B)). $
约定 $0 log 0=0$。令 $cal(P)_T^n$ 为 $cal(P), T^(-1)cal(P),..., T^(-(n-1))cal(P)$ 的公共加细，则
$ h_mu(T,cal(P)) = op("inf")_(n>=1) frac(1,n) H_mu(cal(P)_T^n), quad h_mu(T) = op("sup")_(cal(P)) h_mu(T,cal(P)). $
]
这些量满足链式法则、条件熵对加细的反单调性与强次可加性，故 $h_mu(T^k)=k h_mu(T)$，且在可测共轭下不变；公平伯努利移位的划分熵率为 $log 2$。

在 $T$-不变集合 $F$ 上，取一致结构中的尺度 $U$，以 $(U,n)$-分离集和覆叠集分别定义配分和，取 $frac(1,n) log$ 的上下极限，得到下、上 Bowen–Walters 压力。当 $phi$ 在 $F$ 上一致连续且有下界时二者相等，记为 $P(T,phi,F)$；零势时还原为拓扑熵。该压力关于集合与势单调，加常数 $c$ 后增加 $c$，对余边界 $u(T(x))-u(x)$ 不变，满足迭代幂公式，并在一致半共轭下不增。

#theorem[Walters 变分原理][
设 $cal(M)_T(X)$ 为 $X$ 上 $T$-不变 Borel 概率测度全体。对连续映射 $T$ 与连续势 $phi$，有
$ P(T,phi,X) = op("sup")_(mu in cal(M)_T(X)) (h_mu(T) + integral_X phi dif mu), $
右端在扩展实数中理解。达到上确界的测度称为平衡态；势加常数或有界余边界不改变平衡态。零势时此式即拓扑熵的变分原理。
]

有限状态情形可显式表示。对非负不可约矩阵 $M=(M_(i j))$ 与双变量势 $phi$，令 $L_(i j)=M_(i j) exp(phi(i,j))$，则 $L$ 不可约，且 $M$ 本原时 $L$ 亦本原。其正 Perron 根 $lambda$ 给出谱压力
$ P_("spec")(M,phi) = log lambda = lim_(n -> infinity) frac(1,n) log sum_(i,j) (L^n)_(i j). $
取正右、左特征向量 $r,v$，则 Doob 归一化
$ Q_(i j)=frac(L_(i j) r_j, lambda r_i), quad pi_i=v_i r_i $
为行随机矩阵与平稳 Parry–Gibbs 分布。

设 $F,I$ 为概率测度空间上的实值函数，记约束压力 $R(a)=op("sup") lr(\{ F(mu) | I(mu)=a \})$。

#theorem[局部勒让德对偶][
设压力函数 $p$ 在 $0$ 处为 $C^2$，且 $sigma_2:=p''(0)>0$。若局部变分不等式在 $0$ 附近给出 $F(mu)+t I(mu)<=p(t)$，且等号由 $m_t$ 达到，则 $R$ 在 $a_0=p'(0)$ 附近为 $C^2$（$p$ 实解析时亦为实解析），并满足
$ R(a_0)=p(0), quad R''(a_0)=-frac(1,sigma_2)<0. $
此外，对任意 $epsilon>0$，当 $p(0)-F(mu)$ 充分小时，
$ abs(I(mu)-a_0) <= (1+epsilon) sqrt(2 sigma_2 (p(0)-F(mu))). $
]

#proof[
等号条件给出 $I(m_t)=p'(t)$，从而 $R(p'(t))=F(m_t)=p(t)-t p'(t)$。对 $t$ 求导得 $R'(p'(t))=-t$ 与 $R''(a_0)=-frac(1,sigma_2)$。再将 $t=(I(mu)-a_0)/sigma_2+o(I(mu)-a_0)$ 代入变分不等式，便得平方根界；Bernoulli 参数族上的 Shannon 熵给出尖锐常数。
]

在 $bb(Z)^d$ 符号系统中，移位不变概率测度集弱星紧且凸，熵弱星上半连续；因此任意非空子移位均有最大熵测度，且 $h_("top")(X_0)=op("sup")_mu h_mu$。对满移位上的连续势 $phi$，变分压力 $op("sup")_mu (h_mu+integral phi dif mu)$ 的平衡态存在，压力函数 $P(beta phi)$ 关于 $beta$ 凸且 Lipschitz，并产生非空的零温平衡态积累点。

#theorem[连续时间遍历优化][
设 $g$ 为 $X$ 上的连续时间动力系统，$K$ 紧致非空且向前不变；记 $cal(M)_g(K)$ 为支撑在 $K$ 上的 $g$-不变概率测度全体。对连续势 $phi$，遍历最大值
$ beta(phi)=op("sup")_(mu in cal(M)_g(K)) integral_X phi dif mu $
由某不变测度达到。记 $M_T(phi)=op("sup")_(x in K) integral_0^T phi(g(t,x)) dif t$，则
$ lim_(T -> infinity) frac(M_T(phi),T)=beta(phi), quad op("inf")_(T>0) frac(M_T(phi),T)=beta(phi). $
时间余边界不改变不变积分；对圆周旋转流与余弦观测，遍历最大值严格小于观测的空间上确界。
]

最后考虑单边有限型移位的零温极限。设 $sigma$ 为单边移位。对本原有限型移位与 $rho$-Hölder 势 $phi$，Mañé–Conze–Guivarc'h 校准子作用定理给出 $rho$-Hölder 函数 $u$，使校准势
$ tilde phi(x)=phi(x)+u(x)-u(sigma(x))-beta(phi) $
成为非正函数。记其基态子移位为
$ Z_0 = lr(\{ x | forall k>=0, tilde phi(sigma^k(x))=0 \}), quad h_0=h_("top")(Z_0). $
对非正 $rho$-Hölder 势 $psi$ 且 $Z_0(psi)$ 非空时，$P(t psi) -> h_("top")(Z_0(psi))$ 随 $t -> infinity$。

#theorem[零温压力二分][
对本原单边有限型移位，当上述校准势对应的 $Z_0$ 为真子集时，压力间隙 $P(t phi)-t beta(phi)-h_0$ 至少为 $c exp(-alpha t)$；一般地，$P(t phi)$ 要么最终恒等于 $t beta(phi)+h_0$，要么最终超过该线性项至少 $c exp(-alpha t)$。对不可约有限型移位，Frobenius 循环类分解将其化为本原块，故同一二分仍成立。
]

== 拓扑动力系统的扩张性、回复结构与混沌

设 $(X,d)$ 为伪度量空间，$f:X→X$ 为连续自映射；自同胚与连续群作用在相应情形下讨论。扩张性刻画两条轨道能否始终保持接近。

#definition[扩张性][
给定 $c>0$，若对任意 $x,y in X$，由 $"dist"(f^n x, f^n y) <= c$ 对所有 $n in bb(N)$ 成立必推出 $x=y$，则称 $f$ 以 $c$ 正向扩张。对自同胚把 $n$ 的范围改为 $bb(Z)$，得到双边扩张。均匀空间中以环绕 $V$ 代替距离阈值：若两点的全部相应迭代对都属于 $V$ 必相等，则称该环绕扩张。
]

#theorem[扩张性的不变量与限制][
在伪度量空间上度量扩张与均匀扩张等价，且在一致共轭及非零正迭代下不变；紧空间上拓扑共轭也保持扩张性。紧伪度量空间上，正向扩张的连续映射对每个固定正周期仅有有限个周期点，双边扩张自同胚亦然。更强地，紧度量空间上的正向扩张自同胚必定义在有限空间上，此即 Utz--Schwartzman 有限性定理。紧全不连通空间上，双边扩张自同胚共轭于有限字母表上的双边子移位。满符号移位是基本模型：双边移位以 $1/2$ 为扩张常数，却不是正向扩张。有限生成群作用的扩张系统可配备相容的扩张度量；二维环面上的阿诺德猫映射以 $1/5$ 为扩张常数。
]

#definition[回复性与极小集][
称 $x$ 为回复点，若 $x$ 属于其轨道闭包的 $omega$-极限集；称其一致回复，若对每个邻域 $U$，返回时刻集 $\{n in bb(N) mid f^n x in U\}$ 任意足够长的连续整数区间都与其相交。若每个邻域 $U$ 都存在 $n>=1$ 使 $U inter f^(-n)(U) != emptyset$，则称 $x$ 为非游荡点。非空闭前不变集 $M$ 称为极小的，若它不含任何更小的非空闭前不变子集。
]

#theorem[回复层级与极小集定理][
周期点、一致回复点、回复点、非游荡点依次包含：
$ "Per"(f) subset "UR"(f) subset "Rec"(f) subset Omega(f). $
非游荡集恒闭；连续映射下回复集与非游荡集前不变。两个极小集或相等或不相交。紧前不变集必含极小集；在紧正则空间中，$x$ 一致回复当且仅当其前向轨道闭包极小，这是 Gottschalk--Hedlund 等价。若允许每一步有任意小误差并沿有限链返回，所得链回复集包含非游荡集；当迭代像皆闭时，它又落入极限集。连续时间流中，拓扑混合蕴含拓扑传递；在第二可数的 Baire 空间上，拓扑传递流的稠密前向轨道点构成稠密 $G_delta$ 集，此即 Eberlein 特征。
]

#definition[伪轨与投错性质][
序列 $(x_n)$ 称为 $f$ 的 $delta$-伪轨，若 $"dist"(f x_n,x_(n+1))<delta$ 对所有下标成立；若存在 $y$ 使 $"dist"(f^n y,x_n)<epsilon$，称其被 $y$ 投错。拓扑版本允许 $delta,epsilon$ 随点连续变化。若伪轨误差趋于零，称其渐近；同时要求所有伪轨可投错且渐近伪轨的投错误差也趋于零，称 S-极限投错。规范性质要求对每个 $epsilon>0$，存在间隙函数 $L$，使任意有限条间隔不小于相应 $L$ 值的轨道段可由同一条轨道分段投错；$L$ 单调且 $L(n)\/n→0$ 时称缓变，对应几乎弱规范性质。把有限或无限轨道段按有界间隙拼接并保持整段投错，则称粘合轨道性质。
]

#theorem[投错与规范性的推论][
S-极限投错蕴含经典投错；在紧度量空间上，它进一步蕴含极限投错。规范性质推出几乎弱规范性质，并在紧伪度量空间上推出粘合轨道性质。反之，紧度量空间上具有双边投错性质的拓扑传递自同胚也满足粘合轨道性质。粘合轨道性质强制拓扑传递；若底空间不完美，系统退化为单个周期轨道。上述性质在一致共轭下不变，并在乘积中保持。
]

#theorem[敏感性与混沌二分][
在非空伪度量空间上，距离不增映射与等距映射不可能敏感；有限度量空间上的自映射也都不敏感。连续映射若拓扑传递且有稠密周期点，则在无限度量空间上自动敏感，这正是 Devaney 混沌的等价形式；满帐篷映射与满逻辑斯蒂映射 $4x(1-x)$ 给出例子。更一般地，极小映射满足 Auslander--Yorke 二分：迭代族等度连续或敏感。若连续映射具有粘合轨道性质，则在紧度量空间上零拓扑熵、极小性、迭代族等度连续与一致刚性四者等价，其中一致刚性指存在趋于无穷的迭代一致逼近恒等；其余情形具有正熵且敏感。
]
#context metadata(counter(page).get().first()) <pages>
