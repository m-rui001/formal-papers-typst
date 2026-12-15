#import "/paper/lib/preamble.typ": *
#let unit-label = "几何学"
#set document(title: "几何学（1/3）——Geometry", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[几何学（1/3）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Geometry]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 2321 个模块的内容，分为 132 节，涵盖 凸分析、Riemannian 几何、Euclidean、复几何分析、Manifold、Metric、Lie、伪黎曼、复数、Lorentzian、Geometric Flows Min Max、Hyperbolic、Finsler、Hyperplane Arrangement、微分几何、接触几何，等 91 个方向。各节先给出定义，再给出主要结果。

#remark[规模][凸分析 284 个模块；Riemannian 几何 247 个模块；Euclidean 166 个模块；复几何分析 140 个模块；Manifold 122 个模块；Metric 85 个模块；Lie 82 个模块；伪黎曼 72 个模块；复数 60 个模块；Lorentzian 55 个模块；Geometric Flows Min Max 53 个模块；Hyperbolic 49 个模块；Finsler 47 个模块；Hyperplane Arrangement 47 个模块；微分几何 45 个模块；接触几何 44 个模块。]
#pagebreak()
== 有向仿射几何、凸锥与仿射微分几何

#definition[有向直线系统与尖开凸锥][设 $L$ 为载体，$U(l,m)$ 表示两条有向直线方向不等，$rho$ 为反向映射，定义
$ C(l,m) <=> U(l,m) and U(l,rho(m)), quad I(l,m) <=> U(l,rho(m)), quad D(l,m) <=> not U(l,m), quad O(l,m) <=> not U(l,rho(m)), $
它们分别表示会合、反相对、同向与反向。满足
$ forall x, not U(x,x); quad U(x,y) => forall z, U(x,z) or U(y,z); $
$ C(x,y) => forall z, C(x,z) or C(y,z); quad forall x y, U(x,y) or U(x,rho(y)) $
时称 $(L,U,rho)$ 为有向直线系统。

在实赋范空间 $V$ 中，非空开凸集 $C$ 称为尖开凸锥，若 $0 in.not C$、$C$ 对正数倍封闭，且其闭包不含非零反向对；满锥为 $C union (-C)$。若任意两个不共线的非零边界向量的开线段均落在 $C$ 中，则称 $C$ 严格凸。其射影化为
$ cal(P)(C)=lr(\{[v] | v in C\}) subset bb(P)(V). $
在非零边界点 $v$ 处，连续线性泛函 $phi$ 称为正支撑泛函，若 $phi(v)=0$ 且 $phi$ 在 $C$ 的闭包上非负。开对偶锥为
$ C^*=lr(\{phi in V^* | phi(v)>0 "对所有" v in op("cl")(C) without lr(\{0\}) \}), $
仿射截面为 $C_phi=C inter lr(\{v | phi(v)=1\})$。]

#theorem[对偶锥与射影拓扑][连续线性等价保持并反射尖开凸锥及严格凸性；生成同一满锥的两个尖开凸锥相等或互为相反数。每个非零边界点均有正支撑泛函，它在 $C$ 内严格为正；严格凸时支撑泛函至多沿一条正边界射线消失。有限维时，$C^*$ 仍为尖开凸锥，且
$ phi in op("cl")(C^*) <=> phi>=0 "于" op("cl")(C), quad v in op("cl")(C) <=> phi(v)>=0 "对所有" phi in C^*, quad v in C <=> phi(v)>0 "对所有非零" phi in op("cl")(C^*). $
射影域 $cal(P)(C)$ 是开集，其闭包是紧的，射影边界等于 $partial C$ 的射影化；$C_phi$ 的闭包有界且紧。若 $dim V=n+1$，则 $cal(P)(C)$ 同胚于 $bb(R)^n$ 及开单位球，其闭包同胚于闭单位球。]

#definition[仿射微分结构与势][设 $M$ 为光滑流形，$g$ 为光滑对称非退化度量，$nabla$ 为切丛联络。由
$ g_x(y,A_x(z)v)=(nabla_v g)_x(y,z) $
唯一确定共轭差形式，并定义共轭联络 $nabla^{*,g}=nabla+A$、立方形式 $C_x^{g,nabla}(u,v,w)=(nabla_u g)_x(v,w)$；后者关于前两个变量对称时称 $(g,nabla)$ 为 Codazzi 对，无挠的 Codazzi 联络称为统计联络。Amari 联络族为
$ nabla^{(alpha)}=frac(1+alpha,2)nabla+frac(1-alpha,2)nabla^{*,g}, $
差张量为 $K=-A/2$；立方范数平方为 $cal(N)_g=sum_(i,j,k)C(e_i,e_j,e_k)^2$，Pick 不变量为其归一化。

对平面曲线 $gamma$ 与交错二形式 $omega$，仿射 Wronskian 为 $W_omega(gamma)=omega(gamma',gamma'')$，$sigma_omega=abs(W_omega)^(1/3)$，等仿射弧长为 $integral_a^b sigma_omega(gamma)(t) dif t$，等仿射曲率为 $kappa_omega=omega(gamma'',gamma''')$。

对余维数一的浸入 $i:V->E$ 及横截向量场 $xi$，分解 $E=op("im")(D i(x)) plus.o bb(R)xi(x)$ 给出切向投影 $tau$ 与余法形式 $nu$，并定义
$ Gamma(v,w)=tau(D^2i(v,w)), quad h(v,w)=nu(D^2i(v,w)), quad S(v)=-tau(D xi(v)), quad theta(v)=nu(D xi(v)). $
横截且 $theta=0$ 时称浸入为等仿射的；等仿射且 $S=0$ 时为非正常仿射球，而 $xi=-lambda(i-c_0)$、$lambda!=0$ 时为正常仿射球。

设 $Omega subset bb(R)^n$ 有界开，$u$ 在闭包上连续、在 $Omega$ 内光滑、严格为负且在边界为零，并满足
$ (-u)^(n+2)op("det")(D^2u)=1, quad D^2u>0, $
称 $u$ 为 Cheng–Yau 势，其 Blaschke 度量为 $g=(-u)^(-1)D^2u$。对严格凸函数 $u$，Calabi 不变量为
$ S_u=sum_(i,j,k,p,q,r)u^(i p)u^(j q)u^(k r)u_(i j k)u_(p q r). $
双曲仿射球由浸入 $f$、余法向 $nu$ 及参数 $lambda$ 组成，其仿射法向为 $lambda f$；Blaschke 规范化要求对每点标准正交切基 $(e_i)$ 及环境顶阶形式 $omega$ 有
$ abs(omega(D f(e_1),dots,D f(e_n),lambda f))=1. $]

#theorem[统计对偶、等仿射方程与双曲仿射球][逐点仿射组合保持联络无挠。若 $nabla$ 无挠，则 $nabla^{*,g}$ 无挠当且仅当 $(g,nabla)$ 为 Codazzi 对；统计联络的共轭仍为统计联络。联络族满足
$ nabla^{(1)}=nabla, quad nabla^{(-1)}=nabla^{*,g}, quad C^{g,nabla^{(alpha)}}=alpha C^{g,nabla}, quad (nabla^{(alpha)})^{*,g}=nabla^{(-alpha)}. $
共轭联络的曲率满足
$ g(R^nabla(X,Y)Z,W)+g(Z,R^{nabla^{*,g}}(X,Y)W)=0, $
故一个联络平坦当且仅当其共轭联络平坦。统计联络的中点联络是 Levi-Civita 联络，差张量正是其与中点联络之差。

对开凸域上的凸势 $psi$，令 $eta=nabla psi$、$Phi(x)=chevron.l x,eta(x) chevron.r-psi(x)$、$rho_psi(x,y)=psi(y)+Phi(x)-chevron.l y,eta(x) chevron.r$，则
$ rho_psi(x,z)=rho_psi(x,y)+rho_psi(y,z)+chevron.l z-y,eta(y)-eta(x) chevron.r, $
从而得到广义勾股定理；原投影与对偶投影由相应仿射切片方向的正交性刻画，严格凸时唯一。单调 $C^2$ 重参数化保持等仿射弧长，幺模变换保持等仿射弧长参数；Frenet 方程为 $gamma'''+kappa_omega gamma'=0$，在非退化曲线上，曲率为零、正常数、负常数分别刻画抛物线、椭圆和双曲线。Gauss–Weingarten 公式为
$ D^2i(v,w)=D i(Gamma(v,w))+h(v,w)xi, quad D xi(v)=-D i(S v)+theta(v)xi. $
曲率与 Ricci 方程为
$ R(u,v)w=h(v,w)S u-h(u,w)S v, quad h(u,S v)-h(v,S u)=dif theta(u,v), $
而 $(nabla_u h)(v,w)+theta(u)h(v,w)$ 与 $(nabla_u S)(v)-theta(u)S v$ 关于 $(u,v)$ 对称；所有这些量在一般仿射变换下不变。正常仿射球满足 $S=lambda I_V$、平均曲率 $H=lambda$；非正常仿射球在非空开凸集上恰以法向量场常值来刻画。

若 $u_1,u_2$ 在有界开域的闭包上连续、在域内为负且 $C^2$，$D^2u_1>0$，边界上有 $u_1<=u_2$，并且
$ (-u_2)^(n+2)op("det")(D^2u_2)<=(-u_1)^(n+2)op("det")(D^2u_1), $
则 $u_1<=u_2$；球与标准开单纯形上的精确障碍由显式公式给出，任意有界开凸域的每个边界点还具有一个由支撑单纯形给出的光滑严格凸障碍。对一般方程 $(-u)^(n+2)op("det")(D^2u)=op("exp")(g)$，Pogorelov 估计给出
$ (-u-c_0)^2 chevron.l D^2u(w),w chevron.r<=C norm(w)^2, $
Calabi 截断估计控制 $(-u-c_0)^2S_u$ 与 $(-u-c_0)norm(D^3u)$；结合行列式给出的特征值控制及线性 Schauder 提升，可由 $C^0,C^1$ 界得到更深子水平集上一致的 $C^2,C^3$ 界。

给定 Cheng–Yau 势，径向图
$ f(x)=(-u(x))^(-1)(x,1), quad nu(x)(w,c)=(chevron.l x,nabla u(x) chevron.r-u(x))c-chevron.l nabla u(x),w chevron.r $
连同 Blaschke 度量构成参数为 $1$ 的双曲仿射球。将度量改为 $(lambda/mu)g$ 可把参数改为任意 $mu>0$，并保持完备性、锥渐近性及唯一正射线交性。若 $f$ 渐近于尖开凸锥 $C$ 且每条正射线恰被命中一次，则径向射影 $x|->[f(x)]$ 是到 $cal(P)(C)$ 的同胚。]

#proof[共轭公式和基本方程由定义逐项求导得到，曲线规律来自链式法则及交错形式的展开，Frenet 方程积分给出圆锥曲线分类。比较原理是椭圆最大值原理，球与单纯形障碍由直接计算 Hessian 和行列式得到，支撑单纯形由凸分离构造；对 $S_u$ 使用截断函数并在内部最大值点应用 Calabi 恒等式，再结合差商 Schauder 估计即可完成内部正则性；径向图结论则由显式 Gauss–Weingarten 公式直接验证。]

== 有界对称域：Jordan 三元系、Bergman 核与矩阵模型

设 $E$ 为复内积空间。$E$ 上的正 Hermitian Jordan 三元系由满足共轭对称性的三重积 $\{u,v,w\}$ 给出，它对第一、第三变量复线性，对第二变量共轭线性。

#definition[基本算子][
记 $D(u,v)w=\{u,v,w\}$，$Q(u)v=frac(1,2)\{u,v,u\}$，$B(u,v)=I-D(u,v)+Q(u)Q(v)$。若 $norm(e)=1$ 且 $\{e,e,e\}=2e$，称 $e$ 为单位三幂等元；若 $\{u,u,v\}=0$，称 $u,v$ 箱正交。
]

正性给出
$ abs(lr(chevron.l y, \{u,u,x\} chevron.r))^2 <= op("Re") lr(chevron.l x, \{u,u,x\} chevron.r) op("Re") lr(chevron.l y, \{u,u,y\} chevron.r). $
取 $x=v$ 时，$lr(chevron.l v,\{u,u,v\}) chevron.r=0$ 当且仅当 $\{u,u,v\}=0$。

#theorem[正交框的坐标化][
设 $(e_i)$ 两两箱正交且都是单位三幂等元。则 $(e_i)$ 为 Hilbert 正交规范族；当 $i,j,k$ 不全相等时 $\{e_i,e_j,e_k\}=0$。因而
$ \{sum_i c_i e_i, sum_i d_i e_i, sum_i f_i e_i\} = sum_i 2 c_i overline(d_i) f_i e_i . $
]

为描述相应的 Bergman 核，引入归一化半多项式核。

#definition[归一化半多项式核][
设 $H:E times E -> bb C$ 关于第一变量全纯、第二变量反全纯，由有限多个全纯多项式模的实幂构成，并满足 $H(z,0)=H(0,xi)=1$ 及 $H(xi,z)=overline(H(z,xi))$。则称 $H$ 为归一化半多项式核。
]

核的实对角 $z |-> op("Re") H(z,z)$ 实解析，且核类对逐点乘积与连续复线性拉回封闭。在复 Hilbert 空间上 $1-lr(chevron.l xi,z chevron.r)$ 是此类核；$2 times 2$ 矩阵域的标准分母为 $1-lr(chevron.l W,Z chevron.r)+op("det")Z overline(op("det")W)$。在平衡域上，Levi 型的相等导致负对数核的实幂乘积恒等；圆盘情形进一步迫使相关指数为整数。

对开集 $U$ 及 Haar 测度 $mu$，$U$ 上全纯平方可积函数构成 Bergman 空间，其再生核记为 $K_U$。势 $Phi_U(z)=log op("Re") K_U(z,z)$ 的 Levi 型给出 Bergman Kähler 度量。由此可定义 Wirtinger 导数、Christoffel 算子与全纯第二基本形式；第二基本形式对称，全测地全纯映射在复合与坐标切片下保持。

#theorem[Bergman 核][
$K_U$ 满足共轭对称及再生公式
$ integral_U K_U(z,w) f(w) dif mu(w)=f(z) quad (z in U) . $
复现 $w$ 处赋值的全纯平方可积函数必等于 $K_U(dot.op,w)$。若有界平衡域 $U$ 含 $0$，则 $K_U(z,0)=(mu(U))^(-1)$；在双全纯变换 $phi$ 下
$ K_U(z,w)=K_U(phi(z),phi(w)) op("det") d phi_z overline(op("det") d phi_w) . $
乘积域的核为各因子核之积；对角值恒正。
]

有限维情形中，Harish–Chandra 有界对称域由正 Hermitian Jordan 三元系、其有界域、秩 $r$、一般范数 $N$、Peirce 维数 $p$ 与传递对称群组成，亏格为 $p+2$。标准势与度量由
$ Phi_D(z)=-log op("Re") N(z,z), quad g_D=partial overline(partial) Phi_D $
给出。一次情形即复 Hilbert 单位球，其势为 $-log(1-norm(z)^2)$，Rudin 变换是其双全纯自同构并保持 Bergman 度量。

#theorem[曲率夹逼][
设 $D$ 的秩为 $r$，$R_D$ 为全纯双截面曲率。则 $R_D(z;u,v)<=0$，且对任意 $v$
$ -2 lr(op("Re") g_D(z;v,v))^2 <= R_D(z;v,v) <= -frac(2,r) lr(op("Re") g_D(z;v,v))^2 . $
]

沿最大正交单位三幂等元框的标准多圆盘嵌入全测地，沿任一单位三幂等元的单位圆盘嵌入也全测地；加权 $L^2$ 乘积的 Christoffel 算子与曲率按分量解耦。

#example[经典矩阵球][
令 $D^I_(p,q)$ 为使 $1-ZZ^*$ 正定的所有 $Z in M_(p times q)(bb C)$ 组成的域，其上 Jordan 三重积为
$ \{A,B,C\}=A B^* C+C B^* A, $
一般范数 $N(Z,W)=op("det")(1-Z W^*)$。其 Bergman 势为 $-log op("Re") N(Z,Z)$，原点 Levi 型是 Frobenius 内积；两两箱正交的单位三幂等元族至多有 $op("min")(p,q)$ 个。Potapov–Hua Möbius 变换给出双全纯自同构并保持 Bergman 度量。特别地，在 $D^I_(2,2)$ 中，Mok 嵌入
$ z |-> mat(delim: "(", frac(z, sqrt(2)), frac(z^2, 2); 0, frac(z, sqrt(2))) ) $
把单位圆盘等距映入，且 $N(F(z),F(z))=1-norm(z)^2$，但 $F''(0)!=0$。
]

对 $r<=s$，$D^I_(r,s)$ 的闭包为使 $1-ZZ^*$ 半正定的紧集；其 Shilov 边界为行等距矩阵集 $\{Z | Z Z^*=1\}$，非空当且仅当 $r<=s$，且右酉群将其传递到标准基点。Potapov–Hua 变换保持该边界；域上全纯并在闭包连续的向量值函数在 Shilov 边界达到最大模。

== 格建筑、圆堆积与球面熵

设 $cal(O)$ 为交换环，$K$ 为交换 $cal(O)$-代数，$n >= 1$。把各坐标均落在 $cal(O)$ 的像中的向量组成标准自由子模 $cal(O)^n subset.eq K^n$；其可逆线性变换像称为满秩自由格。

#definition[格建筑的顶点与邻接][
满秩自由格是形如 $g(cal(O)^n)$ 的 $cal(O)$-子模，其中 $g in "GL"_n(K)$。两格相差一个 $K^times$ 标量倍时称为同伦，其同伦类为格建筑顶点。给定 $pi in cal(O)$，两个顶点 $v_1 != v_2$ 称为 $pi$-相邻，若存在代表 $L_1,L_2$ 满足
$ pi L_1 subset.eq L_2 subset.eq L_1 . $
]

当 $pi$ 在 $K$ 中可逆时，这给出对称无环图。$"GL"_n(K)$ 在顶点集上传递；标准格的稳定子由矩阵元均属于 $cal(O)$ 像的可逆矩阵组成，若 $cal(O) -> K$ 单射，则它正是 $"GL"_n(cal(O))$ 的像。若 $cal(O)$ 为离散赋值环、$pi$ 为素元且 $n=2$，便得到 $pi$-邻接的格建筑图。

#theorem[二维格建筑是 Serre 树][
设 $cal(O)$ 为离散赋值环，分式域为 $K$，$pi$ 为素元。则 $n=2$ 时的格建筑图是一棵树，顶点间距离等于唯一的 Smith 不变因子距离；当剩余域有 $q$ 个元素时，每个顶点恰有 $q+1$ 个邻点。
]
#proof[
关键是二维自由格可经基变换化为 Smith 标准形，一对顶点的相对位置由唯一不变因子差决定。取极大子格给出唯一父顶点，其余邻点由剩余域上的射影直线参数化，故图无圈且距离等于该不变因子差。
]

引入保持 $cal(O)$ 的环自同构 $sigma$ 与可逆 Gram 矩阵 $H$，每个格有埃尔米特对偶 $L^sharp$。当 $sigma$ 对合且 $H$ 为 $sigma$-埃尔米特矩阵时，对偶运算为对合，并与酉群作用交换、与同伦协变。顶点分为可自对偶的 $1$ 型与满足 $pi L subset.neq L^sharp subset.neq L$ 的 $2$ 型，二者互斥；在 $(bb(Z),bb(Q))$、$n=3$、$pi=3$ 时，$H=1$ 与 $H=op("diag")(1,1/3,1/3)$ 分别给出两类实例。

在 Coxeter 系统上，按左、右下降判别可定义单反射的 $0$-Hecke 步；左右单步可交换次序，所得二元乘法结合且有单位，简单反射的左乘幂等。更一般地，若室集 $C$ 上的 $W$ 值函数 $delta$ 满足恒等分离与秩一右步二择律，并符合右面板公理，则称 $(C,delta)$ 为 Weyl 距离建筑。薄建筑由 $c -> delta(c_0,c)$ 等距于 $W$。每个抛物剩余仍是相应限制型的建筑，并有唯一门及 $1$-Lipschitz 门投影；公寓与正半公寓均测地凸，一对球面相对室唯一确定公寓。任一局部 Weyl 等距可延拓为全局等距，故任意两室同处一个公寓。有限秩时，带一致格的建筑局部有限；若 Coxeter 群有正则测地且对图自同构不变的双自动语言，则每个一致格双自动，即 Świątkowski 定理。

Kleiner–Leeb 欧氏建筑由欧氏空间的有限反射群和公寓图册描述，极小测地线与测地芽均落在公寓中。方向空间到球面模型室有规范各向异性映射，并在每个公寓微分像上为 $1$-Lipschitz。锥形欧氏建筑等距于其方向空间上的度量锥，径向伸缩在公寓上就是数乘；平坦欧氏空间与三分支树给出两类正例。

#definition[广义圆盘][
黎曼球面上的定向广义圆盘由 $alpha,gamma in bb(R)$、$beta in bb(C)$ 编码，满足
$ alpha gamma - abs(beta)^2 = -1 . $
对应矩阵 $mat(delim: "(", alpha, beta; overline(beta), gamma)$ 的行列式为 $-1$。令
$ q(z)=alpha abs(z)^2+2 op("Re")(overline(beta) z)+gamma . $
开内部由 $q(z)<0$ 给出，并在 $alpha<0$ 时包含无穷远点；闭圆盘由 $q(z)<=0$ 给出。取 $(-alpha,-beta,-gamma)$ 得到反向补圆盘。
]

$"PSL"_2(bb(C))$ 经 Möbius 变换作用于广义圆盘并简单传递地作用于有序相切三元组；每个广义圆盘都可送到上半平面。开内部唯一决定圆盘，同一圆周只对应互为补集的两个圆盘。两圆盘外切时内部不交而边界相切，切点唯一。定义反演内积
$ chevron.l D_1,D_2 chevron.r = frac(alpha_1 gamma_2 + alpha_2 gamma_1, 2) - op("Re")(overline(beta_1) beta_2) . $
外切条件等价于该内积等于 $1$。

#theorem[Descartes 圆定理][
若四个广义圆盘两两外切，则其参数满足
$ (alpha_0+alpha_1+alpha_2+alpha_3)^2 = 2 (alpha_0^2+alpha_1^2+alpha_2^2+alpha_3^2) . $
取欧氏圆盘时即得到经典的曲率关系；三个圆同与上半平面外切时得到相应的极限恒等式。
]
#proof[
把圆盘对应到行列式 $-1$ 的埃尔米特矩阵，外切条件化为反演内积为 $1$。对这些内积关系作消元并利用归一化条件即得恒等式；欧氏情形与半平面极限情形是它的特化。
]

有限简单图在复平面中的圆堆积由圆心 $c$ 与正半径 $r$ 给出：相邻圆盘外切，不相邻圆盘内部不交。单位圆盘内的堆积还要求边界圆内切于单位圆、根圆以原点为心；若每个间隙分支仅由三圆围成，则为三角剖分堆积，与组合平面图的逆时针定向相符时称为定向堆积。四顶点四面体图存在精确的定向根三角剖分堆积，而两顶点例子说明三角剖分条件不可省。

最后考虑高斯 $F$-泛函：以中心和尺度为参数对测度或变分元作高斯加权积分，并对所有参数取上确界，得到 Colding–Minicozzi 熵。熵在平移、线性等距和抛物伸缩下不变，与欧氏体积取积时稳定，且 $k$ 维平面变分元的熵等于 $1$。Stone 的 $j$ 维球面熵为
$ Lambda_0=2,wide Lambda_j = frac(2 sqrt(pi), Gamma((j+1)/2)) lr((j/(2e)))^(j/2) quad (j>=1) . $
有 $Lambda_1=sqrt(2 pi / e)$、$Lambda_2=4/e$，且 $Lambda_j$ 在 $j>=1$ 上严格递增并满足 $Lambda_j > sqrt(2)$。标准自收缩柱面 $sum_(i=1)^j x_i^2 = 2j$（$1<=j<=n$）在 $bb(R)^(n+1)$ 中的线性等距像构成泛型自收缩类；该类对线性等距封闭，其元素均闭且不经过原点。

== 投影相干界、格点 Poisson 求和与径向 Laguerre–Gaussian 函数

设 $E$ 为 $d$ 维实内积空间，$(u_i)_(i in I)$ 为有限单位向量族，记 $m = |I|$。称
$ c = op("max")_(i != j) abs(lr(chevron.l u_i, u_j chevron.r)) $
为该族的相干度，对角项不参与。下面的估计只依赖维数与相干度，而不依赖向量的具体分布。

#theorem[投影 Welch 界][
设 $E$ 为 $d$ 维实内积空间，$(u_i)_(i in I)$ 为有限单位向量族，$m=|I|$。则
$ m^2 <= d sum_(i,j) lr(chevron.l u_i, u_j chevron.r)^2. $
若对 $i != j$ 有 $abs(lr(chevron.l u_i, u_j chevron.r)) <= c$，其中 $c >= 0$ 且 $d c^2 < 1$，则
$ m <= frac(d(1-c^2), 1-d c^2), $
特别地，$m$ 不超过右端的整数下取整。
]

#proof[
考察 Gram 矩阵 $G = (lr(chevron.l u_i, u_j chevron.r))_(i,j)$。它是半正定的，迹为 $m$，秩不超过 $d$，而 Frobenius 范数的平方正是右端的双重和。对 $G$ 的非零特征值应用柯西—施瓦茨不等式，即得第一式。将非对角项的平方和按相干度估计并化简，便得到第二式；最后利用 $m$ 为整数取下取整。
]

等号可由标准正交基（$c=0$）以及平面上两两内积绝对值为 $1/2$ 的三个单位向量实现。当 $d c^2 = 1$ 时分母趋于零，界发散；而在 $c=1$ 时，重复同一单位向量即可得到任意大的有限族，说明条件 $d c^2<1$ 不可省略。

为处理相对于固定方向的相干性，设 $u$ 为单位向量，对满足 $abs(lr(chevron.l v,u chevron.r))<1$ 的 $v$，定义其到 $u^perp$ 的归一化正交投影
$ Q_u v = frac(v - lr(chevron.l v,u chevron.r)u, sqrt(1-lr(chevron.l v,u chevron.r)^2)). $
当 $v$ 为单位向量时，$Q_u v$ 仍在 $u^perp$ 中且具有单位长度。

#theorem[相对投影相干界][
设 $dim E = d >= 2$，$u$ 为单位向量，$(v_i)_(i in I)$ 为有限单位向量族，记 $m=|I|$。若对 $i != j$ 有 $abs(lr(chevron.l v_i,v_j chevron.r)) <= c$，且 $abs(lr(chevron.l v_i,u chevron.r)) <= c_0 < 1$，令
$ c_1 = frac(c+c_0^2, 1-c_0^2). $
当 $(d-1)c_1^2 < 1$ 时，
$ m <= frac((d-1)(1-c_1^2), 1-(d-1)c_1^2), $
并且 $m$ 不超过右端的整数下取整。
]

#proof[
写 $a_i = lr(chevron.l v_i,u chevron.r)$。直接展开内积可得
$ lr(chevron.l Q_u v_1, Q_u v_2 chevron.r) = frac(lr(chevron.l v_1,v_2 chevron.r)-a_1 a_2, sqrt(1-a_1^2) sqrt(1-a_2^2)). $
由分子与分母的假设估计，立即得到两个投影的内积绝对值不超过 $c_1$。这些投影位于 $d-1$ 维空间 $u^perp$ 中且均为单位向量，应用投影 Welch 界即可。三维空间中北极向量与构成正四面体另外三个顶点的向量在 $c=c_0=1/3$ 时给出等号例。
]

下面转向格点上的线性规划界。设 $L$ 是 $E$ 中的满秩格，$op("covol")(L)$ 为其余体积，$L^*$ 为对偶格；对实值 Schwartz 函数 $h$，记 $cal(F) h$ 为其 Fourier 变换。

#theorem[格点 Poisson 求和][
对任意实值 Schwartz 函数 $h$，级数绝对收敛，且
$ sum_(ell in L) h(ell) = frac(1, op("covol")(L)) sum_(gamma in L^*) upright("Re") cal(F) h(gamma). $
]

#proof[
先把实值 Schwartz 函数视为复值 Schwartz 函数并应用通常的格点 Poisson 求和公式。由于函数在格与对偶格上均可绝对求和，取实部即可得到所写公式。
]

#corollary[Cohn–Elkies 格界与堆积密度][
设满秩格 $L$ 的每个非零向量长度至少为 $r$，实值 Schwartz 函数 $h$ 满足 $h(0)>0$、$0 <= upright("Re") cal(F) h(y)$ 对所有 $y$ 成立、$upright("Re") cal(F) h(0)>0$，且当 $norm(x)>=r$ 时 $h(x)<=0$。则
$ op("covol")(L)^(-1) <= frac(h(0), upright("Re") cal(F) h(0)). $
在 $n$ 维欧氏空间取 $r=1$ 时，若 $V_n = π^(n/2)/Gamma(n/2+1)$ 是单位球体积，则格堆积密度不超过
$ frac(V_n, 2^n) frac(h(0), upright("Re") cal(F) h(0)). $
事实上，$n$ 维格堆积密度等于 $V_n/2^n$ 乘以所有满秩格 $L$ 的 $op("covol")(L)^(-1)$ 的上确界。
]

#proof[
应用格点 Poisson 求和，利用 Fourier 变换实部非负可舍去所有非零对偶向量，得到 $op("covol")(L)^(-1) upright("Re") cal(F) h(0) <= sum_(ell in L) h(ell)$。而零项为 $h(0)$，非零格向量处的函数值均非正，故格子和不超过 $h(0)$，移项即得余体积之逆的界。最小非零长度为 $1$ 时，半径为 $1/2$ 的球两两不交，结合密度的余体积表达式便给出堆积密度上界。
]

这一界并非空泛：在任意维数 $n>=1$ 中，函数
$ h_n(x) = e^n e^(-2n norm(x)^2)-e^(-n norm(x)^2) $
满足上述全部假设，从而给出显式的有限上界。

最后讨论达到 Fourier 特征函数情形的径向 Laguerre–Gaussian 函数。固定 $n>=1$，令 $alpha = n/2-1$，并记 $L_k^alpha$ 为广义 Laguerre 多项式。

#definition[径向 Laguerre–Gaussian 函数][
设 $M>=0$，$c_k in bb(R)$，定义多项式
$ p(X) = sum_(k=0)^M c_k L_k^alpha(X). $
相应的径向多项式—高斯函数为
$ Phi_(n,p)(x) = p(2π norm(x)^2) e^(-π norm(x)^2), quad x in bb(R)^n. $
每个 $Phi_(n,p)$ 都是径向 Schwartz 函数。
]

#theorem[Fourier 特征函数][
对每个 $n>=1$ 与 $k>=0$，
$ cal(F) f_(n,k) = (-1)^k f_(n,k), quad f_(n,k)(x) = L_k^alpha(2π norm(x)^2)e^(-π norm(x)^2). $
因此若 $p(X)=sum c_k L_k^alpha(X)$，则 $cal(F) Phi_(n,p) = Phi_(n,p^*)$，其中 $p^*(X)=sum (-1)^k c_k L_k^alpha(X)$。
]

#proof[
将各阶 $f_(n,k)$ 乘以 $t^k$ 求和。广义 Laguerre 多项式的生成函数把这个级数化为一个径向高斯函数，其二次型系数随 $t$ 作分式线性变化。对高斯函数使用 Fourier 变换公式后，所得级数恰好是原生成函数将 $t$ 换为 $-t$ 的结果；比较 $t^k$ 的系数即得 $(-1)^k$ 特征值。线性组合情形由系数取符号立即得到。作为特例，$k=0$ 的高斯函数 $e^(-π norm(x)^2)$ 被 Fourier 变换固定，而 $k=1$ 时 $(n/2-2π norm(x)^2)e^(-π norm(x)^2)$ 的特征值为 $-1$。
]

== 复流形上的度量、曲率与双曲性

设 $M$ 为复流形，$J$ 为其复结构。Hermitian 向量丛上的 Chern 联络至多唯一，其曲率为斜 Hermitian 的纯 $(1,1)$-型；Bott–Chern 非负的曲率矩阵蕴含 Griffiths 半正性。

#definition[Kähler 形式与势函数][
设 $sigma$ 为光滑实 $2$-形式。若 $sigma(J u,J v)=sigma(u,v)$ 且 $g_sigma(u,v)=sigma(u,J v)$ 正定，则称 $sigma$ 为 Hermitian 形式；若还满足 $upright("d") sigma=0$，则称 Kähler 形式。对光滑实函数 $phi.alt$，置 $sigma_phi.alt=sigma+D phi.alt$，其中 $D$ 是实 $upright("d") upright("d")^c$ 算子；使 $sigma_phi.alt$ 驯服 $J$ 的 $phi.alt$ 全体构成 $sigma$ 的 Kähler 势空间。
]

#theorem[Kähler 几何与 Monge–Ampère 体积][
实 $(1,1)$-形式恰为复化后呈 $(1,1)$ 型的形式。Kähler 与 Hermitian 条件对正倍数、凸组合及双全纯拉回封闭，$D phi.alt$ 保持闭性与 $J$-不变性。若 $sigma$ 为 Kähler 形式，则 $sigma_phi.alt$ 为 Kähler 当且仅当 $phi.alt$ 属于其势空间，且势空间凸。紧致复流形上，对复维数 $n >= 1$ 有
$ integral_M sigma_phi^n = integral_M sigma^n , $
故 Kähler 形式的 Monge–Ampère 总体积为正，并可用唯一常数平移使势函数零均值。
]

半正 $(1,1)$-形式给出逐点序；紧致时任一 Hermitian 形式都在正倍数意义下支配任一实 $(1,1)$-形式。Gauduchon 形式由 $upright("d") upright("d")^c sigma^(n-1)=0$ 刻画，Kähler 形式必为 Gauduchon，复曲线上的 Hermitian 形式亦然。全纯自同构中，实微分同胚为全纯自同构当且仅当它与 $J$ 伪全纯；恒等分支是闭正规子群，连通拓扑群的连续同态唯一穿过它。二维流形上，定向与黎曼度量通过逐点旋转 $pi/2$ 确定殆复结构，任意两个相容度量均光滑共形等价，故全纯性等于保定向的共形性。

#definition[Norden 度量与特殊类][
设 $J$ 为实向量空间 $V$ 上的殆复结构。对称非退化双线性型 $g$ 若满足 $g(J u,J v)=-g(u,v)$，称为 Norden 度量；其伴随度量为 $tilde(g)(u,v)=g(u,J v)$。置 $F(x,y,z)=g((nabla_x J)y,z)$，并以 Lee 形式与 $F$ 刻画 Ganchev–Borisov 类 $cal(W)_0,cal(W)_1,cal(W)_2,cal(W)_3$ 及共形 Kähler 类 $cal(W)_1^0$。
]

在 Norden 空间中，$g$ 与 $tilde(g)$ 线性无关且均为中性签名；$cal(W)_1$ 的 Nijenhuis 张量为零，$cal(W)_2$ 由 Nijenhuis 张量与 Lee 形式同时为零刻画；共形变换 $bar(g)=e^(2u)g$ 保持 $cal(W)_1$，当 $u$ 多调和时保持 $cal(W)_1^0$。Kulkarni–Nomizu 块构造 Weyl 与 Bochner 张量；四维实李代数上非退化 Nijenhuis 挠率给出二维挠率子模与到符号唯一的区分向量。

#definition[Kobayashi–Carathéodory 度量][
记 $bb(D)$ 为单位圆盘。以 $bb(D)$ 到 $M$ 的全纯圆盘链连接 $z,w$，将各段 Poincaré 距离相加并取下确界，得 Kobayashi 伪距离 $k_M$；只取单个圆盘得 Lempert 函数 $l_M$。以 $M$ 到 $bb(D)$ 的全纯映射的 Poincaré 距离取上确界，得 Carathéodory 伪距离 $c_M$。以圆盘在一点的速度定义 Kobayashi–Royden 伪度量 $kappa_M$ 与 Carathéodory–Reiffen 伪度量 $gamma_M$，并置指标域
$ I_M(p)=lr(\{ X in T_p M | kappa_M(p; X)<1 \}) . $
]

#theorem[双曲性与 Lempert 流形][
Kobayashi、Lempert 与 Carathéodory 距离在全纯映射下不增，在双全纯映射下不变，且 $gamma_M <= kappa_M$。若 $k_M$ 分离不同点，称 $M$ 为 Kobayashi 双曲，此时不存在非平凡整曲线；该性质双全纯不变。若全纯圆盘序列要么紧致发散、要么有紧致收敛子列，则称 $M$ 为 taut 流形；在 taut 流形上极值全纯圆盘达到 $kappa_M$。若 taut 流形满足 $l_M=k_M=c_M$ 且 $kappa_M=gamma_M$，则称其为 Lempert 流形；此时指标域为开的平衡有界集，其 Minkowski 规范等于 $kappa_M$，闭包与边界分别由 $kappa_M <= 1$ 与 $kappa_M=1$ 给出。单位圆盘与双圆盘均为 Lempert 流形，圆盘上各距离等于 Poincaré 距离，双圆盘上由坐标 Poincaré 距离的上确界给出；圆盘上任意 Kobayashi 距离等距必为全纯或反全纯自同构，验证了 Gaussier–Seshadri 猜想的对象版本。
]

#theorem[复射影空间][
在 $bb(C)P^d$ 上，Fubini–Study 形式 $omega_("FS")$ 是 Kähler 形式，归一化使常全纯截曲率 $H=2$；酉群 $"U"(d+1)$ 在其上传递且保持度量，Ricci 张量满足 $"Ric"=(d+1)g$，标量曲率为 $2d(d+1)$。令 $g_1=2g_("FS")$，取单位向量 $u,v$ 并记 $h=chevron.l u, v chevron.r$，则
$ "dist"([u], [v]) = 2 op("arccos") abs(h) . $
闭测地线 $gamma(t)=[op("cos")(t/2)u+op("sin")(t/2)v]$ 的周期为 $2 pi$，直径为 $pi$。切空间的 Hermitian 内积、实角、全纯角与相位角满足 Shirokov 余弦律 $op("cos") alpha=op("cos") theta op("cos") psi$；割迹上的平行移动受该内积控制，实射影平面中闭测地线的和乐为 $-1$。全纯映射像的射影线性张成在连通开集上不变；当张成维数充分大时，满足维数下界的超平面截面方向构成稠密开集。
]

特别地，Hermitian Rayleigh 商 $f_A$ 满足 $Delta f_A=-2(d+1)f_A+2 op("tr")(A)$；迹为零时给出零均值特征函数。

== 复几何中的亚纯映射、叶状结构与射影度量

#definition[弱亚纯映射][
设 $X$ 为无边 Hausdorff 复流形，$Y$ 为拓扑空间，$A subset X$，$phi:X -> Y$。对 $p_0 in A$ 与满足 $C inter A = overline(C) inter A = lr(\{p_0\})$ 的一维复解析子流形 $C subset X$，记 $cal(A)_phi(p_0,C)$ 为沿 $C without A$ 趋于 $p_0$ 的序列的像聚点集。若此集恒至多单点，则称 $phi$ 跨 $A$ 弱亚纯。在无边 Hausdorff 情形，闭包条件可省。
]

Stoll 的范围限制表明，连续单射 $g:Y -> Z$ 若使复合映射弱亚纯，则 $phi$ 本身弱亚纯；拓扑嵌入、子空间核化以及闭包条件的化简都是其变体。曲线图判据把弱亚纯性化为一维子流形上闭包图纤维的单点性；Osgood 空间判据则要求各坐标沿只与 $A$ 交于一点的局部全纯曲线的拉回为亚纯函数。

亚纯图由闭无处稠密极点集 $P$ 与 $X without P$ 上的连续复值函数给出，其闭图位于 $X times bb(P)^1(bb(C))$，正则集的补即极小极点集。群作用保持闭图时极小极点集也保持，且不变图可在轨道商上下沉。反例 $z mapsto op("exp")(1/z)$ 在 $0$ 附近有多个聚点，故不弱亚纯；$z mapsto z^{-1}$ 是跨 $lr(\{0\})$ 的正例。

环面 Kähler 表面在作用–角坐标中由实矩阵 $G$ 控制：辛块
$ omega_4 = mat(delim: "(", 0, -1; 1, 0), quad g_4 = mat(delim: "(", G, 0; 0, G^{-1}), quad J_4 = mat(delim: "(", 0, -G^{-1}; G, 0). $
当 $G$ 正定时，$g_4$ 正定且 $J_4$ 关于 $g_4$ 正交；对可逆 $G$，有 $J_4^2=-1$、$op("det") g_4=1$ 及 Kähler 相容关系 $g_4 J_4=omega_4$。体积等温坐标中共形因子 $frac(op("det") A, x)$ 与纤维 Gram 矩阵 $frac(x, op("det") A) A A^T$ 的行列式为 $x^2$，逆 Gram 拉回等式和体积密度恒等式成立。

#definition[半平面矩算子][
对 $U subset bb(R)^2$ 与 $phi:bb(R)^2 -> bb(R)$，令
$ L phi(x,y) = x(phi_(x x)+phi_(y y))-phi_x . $
若 $phi$ 在 $U$ 上 $C^2$ 且 $L phi=0$，称 $phi$ 为半平面矩方程的解。
]

解空间对仿射组合封闭；$1$、$y$、$x^2$ 处处为解，平移径向势 $sqrt(x^2+(y-y_0)^2)$ 在 $x>0$ 为解。变换 $phi=x^2 psi$ 满足
$ L(x^2 psi)=x^3(psi_(x x)+psi_(y y)+frac(3,x)psi_x) quad (x>0), $
故半平面矩方程等价于五维轴对称调和方程。四维曲率代数中，对称 $J_0$-不变无迹双线性形式 $R$ 给出反自对偶的 $rho(u,v)=R(J_0 u,v)$，并有 $rho and rho = -frac(1,2) norm(R)_("HS")^2 upright("vol")$。

半正 $(1,1)$-形式满足
$ (sigma_x(u,v))^2 <= sigma_x(u,J_M u) sigma_x(v,J_M v), $
其核由 $sigma_x(u,J_M u)=0$ 刻画且 $J_M$-不变；全纯拉回保持该刻画。闭常秩形式的核分布生成特征零叶状。

#theorem[零叶状与紧复曲线][
设 $M$ 为 Hausdorff 复流形，$sigma$ 是其上的恰当闭常秩半正 $(1,1)$-形式。若零叶状的每一叶都允许从有限维复向量空间的开集到 $M$ 的单射全纯积分浸入，则 $M$ 不存在紧的一维复解析子流形。
]

#proof[
恰当且半正使来自紧连通 Riemann 面的全纯映射水平，于是其像落在一条叶中。沿叶的积分浸入把它化为有限维复空间上的全纯映射，而紧连通 Riemann 面上的这种映射为常值；若存在紧复曲线，取恒等嵌入即得矛盾。
]

例如 $bb C^2$ 上 $sigma=i partial overline(partial) norm(z_1)^2=2 dif x_1 and dif y_1$ 的零叶状叶为竖直线 $w mapsto (y_1,w)$，与上述结论一致。

复环面 $E/L$ 的平移 $x mapsto x+a$ 为全纯微分同胚；同源指满射且有限核的群同态。对子格 $L' subset.eq L$，商满射 $E/L' -> E/L$ 为同源当且仅当 $L'$ 在 $L$ 中有限指数；乘以 $n$ 的核有 $n^(op("dim") E)$ 个元素，故为同源。挠 Chern 类的提升在 $H^2$ 无挠及相关正合时存在，零 Chern 情形的非唯一性由 $op("ker") q inter op("ker") c'$ 控制；去掉相应假设则提升可缺失。

#definition[常余循环环面丛][
设 $\{U_i\}_{i in I}$ 为 $Y$ 的覆盖，$a_(i j) in A$ 是常转移族，满足 $a_(i i)=0$，且当 $U_i inter U_j inter U_k != emptyset$ 时 $a_(i j)+a_(j k)=a_(i k)$。在无交并的各 $U_i times A$ 上令 $(i,y,t)$ 与 $(j,y,t+a_(i j))$ 等价，所得商 $(Y times A)^eta$ 称为常余循环环面丛。它投影到 $Y$，局部平凡化的转移规律为 $t mapsto t+a_(i j)$。
]

零余循环给出平凡积丛，拉回、前推、局部切片黏合与满射映射的纤维—核对应均与构造相容。还存在对角线为零却非余循环的反例，说明余循环条件不能省略。

在 $bb(P)^d(bb(C))$ 上取单位曲率 Fubini–Study 度量 $g_1=2g_("FS")$；酉群 $U(d+1)$ 等距且传递地作用，诱导典范近复结构 $J$。仿射坐标中的 Christoffel 符号使沿曲线协变导数可显式计算。

#theorem[Fubini–Study 曲率][
对任意非零切向量 $u,v$，截面曲率为
$ K(u,v)=frac(1,4)+frac(3,4) frac(lr(chevron.l J u, v chevron.r)^2, norm(u)^2 norm(v)^2-lr(chevron.l u, v chevron.r)^2). $
因此 $frac(1,4)<=K(u,v)<=1$，且 $K(u,J u)=1$；当 $lr(chevron.l J u, v chevron.r)=0$ 时 $K(u,v)=frac(1,4)$。
]

#proof[
由酉传递性可把 $u,v$ 化为标准正交对，直接计算曲率张量内积
$ chevron.l R(u,v)v, u chevron.r = frac(1,4)(norm(u)^2 norm(v)^2-chevron.l u,v chevron.r^2)+frac(3,4)chevron.l J u,v chevron.r^2. $
将其除以面积项即得公式，其余界与等号情形随即得到。
]

令
$ S(n;a,b)=sum_(j=0)^a binom(n-j+1,n-j)+b . $
当 $a<n$ 时，对偶下 Macaulay 算子固定 $S(n;a,b)$；当 $a+b+1<=n$ 时，显式级联元组给出它的第 $n$ 个 Macaulay 阶梯，并且当 $a+b+2<=n$ 时下降一步将 $S(n;a,b)$ 变为 $S(n-1;a,b)$。设 $P_m(g)$ 为 $g in "GL"(n+1,bb(C))$ 的前 $m+1$ 列所张成子空间的射影化，则 $P_m(g)$ 为 $m$ 维射影子空间，对 $m$ 单调并与 $"GL"$ 作用相容。

#theorem[迭代超平面限制][
设 $U subset bb(P)^n(bb(C))$ 连通开，$f:U -> bb(P)^M(bb(C))$ 全纯，且像张成的射影维数至少 $S(n;a,b)$，其中 $a+b+1<=n$。则可沿一般位置的射影超平面作迭代限制，所得到各维数射影子空间上的全纯映射，其像的射影维数满足下降 Macaulay 阶梯给出的下界。
]

#proof[
射影子空间由 $"GL"$ 框架参数化，框架空间的开性保证可选一般位置子空间。每下降一维，像维数下界按对偶下 Macaulay 步递减，归纳即得全部限制。
]

二次 Veronese 型映射
$ [v_0:v_1:v_2:v_3] mapsto [v_0^2:v_1^2:v_2^2:v_3^2:v_0 v_1:v_2 v_3] $
的像张成 $bb(P)^5$，且 $S(3;0,1)=5$，表明条件非空。

== 复解析集、CR 流形与 Heisenberg 几何

设 $E$ 为复赋范空间。

#definition[复解析集与纯维数][
称集合 $s subset.eq E$ 在 $x in E$ 处复解析，若存在 $x$ 的邻域 $W$ 及有限个在 $W$ 上全纯的函数 $f_1, dots, f_m$，使 $s inter W = lr(\{ y in W | f_i(y) = 0, forall i \})$。逐点成立时称全局复解析集；相对开集可同样定义。经坐标图拉回即得复流形中的复解析集。令 $"Reg"_k(s,U)$ 为存在开邻域 $W subset.eq U$ 使 $s inter W$ 为 $k$ 维全纯子流形的点 $x in s$ 之集；若 $s$ 在 $U$ 内复解析且被 $"Reg"_k(s,U)$ 稠密覆盖，则称其为纯 $k$ 维复解析集。
]

开集内满足相对闭包等于自身的 $k$ 维复解析子流形因而都是纯 $k$ 维的。称 $s subset.eq M$ 为图表 $d$-Hausdorff 零测，若每个坐标图 $psi$ 的像 $psi(s inter psi."source")$ 的 $d$ 维 Hausdorff 测度为零。

#theorem[图表 Hausdorff 零测度][
在有限维实 $C^1$ 流形上，图表 $d$-Hausdorff 零测等价于对任一图册坐标图成立上述条件。若 $F$ 为实维数小于 $d$ 的有限维实赋范空间，$Phi$ 在开集上 $C^1$，则 $Phi$ 的像为零测；若 $K subset.eq F_1$ 为 $d$ 维零测、$F_2$ 有限维，则 $K times F_2$ 为 $(d+op("dim") F_2)$ 维零测。连通开集上非零全纯函数的零点集在 $bb(C)^k$ 中为 $2k$ 维零测；连通复解析子流形与分析集的交，要么包含整个子流形，要么为较低维解析集。
]

#proof[
坐标变换局部 Lipschitz，故零测性不依赖图册；降维像与乘积分别由局部 Lipschitz 估计及乘积公式得到；全纯零点集在局部坐标中化到实维至多 $2k-2$，连通情形由解析延拓得出。
]

设 $W$ 为实向量空间，$V$ 为复化空间 $bb(C) times.o_bb(R) W$ 的复子空间。其共轭为 $bar(V)=lr(\{z | bar(z) in V\})$，底实分布为 $P=lr(\{v in W | 1 times.o v in V+bar(V)\})$。令 $B^(1,0)$ 与 $A$ 分别为 $bar(V)$、$V+bar(V)$ 的复零化子，商 $Lambda^(1,0)=B^(1,0) slash A$ 称典范 $(1,0)$-余切纤维。当 $V inter bar(V)=0$ 时，复向量 $z$ 映到 $2 upright("Re") z$ 给出由 $V$ 到 $P$ 的实线性同构，限制映射诱导 $Lambda^(1,0) tilde.eq V^*$。

#definition[CR 结构][
设 $M$ 为实 $C^k$ 流形。$M$ 上 CR 维数为 $n$ 的 CR 结构，是每点 $x$ 处复化切空间中的 $n$ 维复子空间 $V_x$，满足 $V_x inter bar(V_x)=0$，并局部由具有足够正则性的复向量场生成；其底实分布 $P_x$ 的秩为 $2n$。当 $op("dim") M=2n+1$ 且 $P$ 为接触分布时，称其为接触型或 Levi 非退化；$n=1$ 时称严格伪凸。
]

对 $f:M arrow.r bb(C)$ 与 $w in V_x$ 或 $bar(V)_x$，方向导数 $w dot f$ 由复化实微分给出。若 $h$ 为 $C^1$ 且沿 $bar(V)$ 的方向导数恒为零，则称 $h$ 为 CR 函数；若 $C^1$ 映射 $f$ 的复化微分满足 $d f_(bb(C))(V_x) subset.eq V'_(f(x))$，则称 $f$ 为 CR 映射。CR 函数对和、差、数乘、CR 拉回及全纯后复合封闭，CR 映射可复合；等秩微分同胚若正向为 CR 映射，则其复化微分把 $V$ 满射到 $V'$，反向自动为 CR 映射。若光滑一形式 $alpha$ 的核等于 $P$，则接触性等价于 $alpha and (d alpha)^n$ 处处非零；$n=1$ 时即 $alpha and d alpha$ 处处非零。

令 $H^n$ 为 $2n+1$ 维 Heisenberg 群，坐标为 $(z,t) in bb(C)^n times bb(R)$。全局坐标使其成为实解析李群，Haar 测度推为 Lebesgue 测度。记水平向量场 $X_j,Y_j$、垂直场 $T$，以及 $Z_j=frac(1,2)(X_j-i Y_j)$。当 $n=1$ 时写作 $z,t$，并令 $u=t+i abs(z)^2$；直接求导得 $Z z=1$、$Z t=i bar(z)$、$Z u=2i bar(z)$、$bar(Z)u=0$、$T u=1$。

#theorem[Heisenberg 交换关系][
对单位元邻域内 $C^2$ 函数 $f$，有 $X Y f-Y X f=-4 T f$，且 $T$ 与 $X$ 交换；复形式下
$ Z bar(Z) f - bar(Z) Z f = -2 i T f, $
且 $T$ 与 $Z$、$bar(Z)$ 交换。
]

#proof[
由 $X=partial_x+2y partial_t$、$Y=partial_y-2x partial_t$ 直接求导即得第一式；代入 $Z=frac(1,2)(X-i Y)$ 即得复交换关系。
]

曲线 $gamma=(z,t)$ 称 Legendrian，若 $gamma$ 为 $C^1$ 且 $dot(t)=-2 upright("Im")(bar(z) dot(z))$。此时其 Koranyi 度量变差等于 $integral_a^b norm(dot(z)(s)) dif s$，由此得到 Koranyi 弧长积分公式。

#theorem[Koranyi 反演与实 CR 刚性][
前连通开集上实值 $C^2$ CR 函数必为常数。除群单位元外，Koranyi 反演
$ iota(z,t) = lr((-frac(z, t+i abs(z)^2), -frac(t, t^2+abs(z)^4))) $
满足 $u(iota p)=-1/u(p)$，Koranyi 范数变为倒数，且 $iota^2(z,t)=(-z,t)$，故其阶为四；它是各阶 $C^k$ 光滑的部分微分同胚，也是解析 CR 映射。
]

#proof[
实值性使 $bar(Z)h=0$ 蕴含 $X h=Y h=0$，再由交换关系得 $T h=0$，故 $h$ 在连通集上为常数。反演的性质由代入公式及链式法则直接得到。
]

在 $H^1$ 上，一形式 $omega_H = d t+2(x d y-y d x)$ 是接触形式，配合 $Z=frac(1,2)(X-i Y)$ 给出实解析且严格伪凸的 CR 结构；平坦生成元 $frac(1,2)(partial_x-i partial_y)$ 所给结构则不严格伪凸。开集上的内蕴 CR 函数、CR 映射及 Legendrian 曲线，分别与解析 Heisenberg 对应物一致。由 CR 转移映射构成的球面 CR 图册唯一诱导出 $C^(k')$ CR 结构，且该结构严格伪凸。

最后，在复射影空间上有标准的 Kähler 几何。

#theorem[Fubini–Study 形式][
在 $bb(C) bb(P)^N$ 上，
$ omega_("FS") = frac(i, 2 pi) partial bar(partial) log norm(Z)^2 $
定义光滑二形式，并规范化使 $integral_(bb(C) bb(P)^1) omega_("FS") = 1$。它对标准复结构不变、$d$-闭，因而是 Kähler 形式；其上同调类 $H=[omega_("FS")] in H_("dR")^2(bb(C) bb(P)^N, bb(R))$ 即超平面类。
]

== 广义圆、广义复结构与诺登几何

复平面中的广义圆统一了直线与圆。对实数 $a,c$ 与复数 $b$，置
$ Phi_(a,b,c)(z)=a abs(z)^2-2 "Re"(overline(b) z)+c. $
#definition[广义圆][
当 $a c<abs(b)^2$ 时，称零点集 $M(a,b,c)=lr(\{z in bb(C) | Phi_(a,b,c)(z)=0\})$ 为广义圆，称 $M^-(a,b,c)=lr(\{z in bb(C) | Phi_(a,b,c)(z)<0\})$ 为负半区域。
]
#theorem[广义圆的分类与运算][
当 $a=0$ 时，$M(0,b,c)$ 是直线 $"Re"(overline(b)z)=c/2$，方向由 $i b$ 给出；当 $a!=0$ 时，它是圆心 $b/a$、半径 $frac(sqrt(abs(b)^2-a c), abs(a))$ 的欧氏圆。两个有效参数组定义同一广义圆当且仅当它们相差一个非零实倍数。反演 $z |-> 1/z$ 将 $M(a,b,c)$ 化为 $M(c,overline(b),a)$，完整集合等式当且仅当 $a!=0$。每个广义圆闭而非空、无内点且二维测度为零；两条不同广义圆至多交于有限点。广义圆两侧的局部半邻域非空且道路连通；有限条广义圆覆盖有界开集边界时，其补集在该开集中的连通分支有限。
]
#proof[
关键是用配方把二次式化为圆或直线。$a!=0$ 时
$ Phi_(a,b,c)(z)=a abs(z-b/a)^2+c-frac(abs(b)^2,a), $
由此读出圆心与半径；$a=0$ 时方程退化为一次实方程。反演律由将 $Phi_{a,b,c}(1/w)|w|^2$ 整理为 $Phi_{c,overline b,a}(w)$ 得到，而参数唯一性来自两个非退化二次式的零点集相同必使系数成比例。
]

广义复结构把切空间与余切空间并置。设 $V$ 为实向量空间，在 $V times V^*$ 上置中性配对
$ chevron.l (X,alpha),(Y,beta) chevron.r = alpha(Y)+beta(X). $
#definition[广义复结构][
若实线性自同态 $cal(J)$ 满足 $cal(J)^2=-1$ 及
$ chevron.l cal(J) u,v chevron.r + chevron.l u,cal(J) v chevron.r =0, $
则称其为线性广义复结构。其锚余切映射为 $pi_{cal(J)}:V^*-> V$，$alpha|-> "pr"_V(cal(J)(0,alpha))$，类型为
$ frac(1,2) "dim"_(bb(R)) ker pi_(cal(J)). $
流形上若每点的这类结构随点光滑变化，便得到光滑几乎广义复结构。
]

#theorem[类型与基本构造][
辛形式诱导的结构类型为 $0$，几乎复结构诱导的类型为 $frac(1,2) "dim" V$。$B$-场变换 $(X,alpha)|->(X,alpha+B(X,dot.op))$ 不改变类型，直和的类型相加；复化后 $+i$ 特征空间与 $V^*$ 的交的复维数等于类型。流形上的点态类型在四维时不超过 $2$；类型变化轨迹为空当且仅当类型常值。$S^2 times T^2$ 上存在点态类型在 $0$ 与 $2$ 间跳跃的结构，而几乎复结构与辛结构之积给出常值类型 $1$。
]
#proof[
关键是在复化空间上分解为 $+i$ 与 $-i$ 特征空间。锚映射的核与 $+i$ 特征空间和 $V^*$ 的交对应，故两者维数相差一倍。辛结构给出横截分解，几乎复结构给出全纯分解；反对称 $B$-场只沿图作平移，不改变锚映射，直和则按分量相加。
]

下面转向诺登（Norden）几何。设 $(M,J,g)$ 为带几乎复结构的流形；若 $g$ 对称、非退化且 $g(J u,J v)=-g(u,v)$，称 $g$ 为诺登度量。孪生形式为 $tilde(g)(u,v)=g(u,J v)$。记 $nabla$ 为 Levi-Civita 联络，基本张量与 Lee 形式为
$ F(u,v,w)=g((nabla_u J)v,w), quad theta(z)="tr"_g((u,v)|->F(u,v,z)). $
由
$ Sigma(u,v,w)=F(u,v,J w)+F(v,w,J u)+F(w,u,J v) $
可定义四类：$cal(W)_0$ 为 $F=0$ 的 Kähler--Norden 类，$cal(W)_1$ 为共形 Kähler 类，$cal(W)_2$ 由 $Sigma=0$ 与 $theta=0$ 刻画，$cal(W)_3$ 由 $F(u,v,w)+F(v,w,u)+F(w,u,v)=0$ 刻画。记 $cal(L)$ 为十二项曲率算子，$pi_1,pi_2$ 为由 $g$ 与孪生形式给出的常曲率张量，$tau,tau^{**}$ 为相应标量曲率。李群上由单位元处的代数数据生成的左不变结构，使 Nijenhuis 张量、$F$ 与 $nabla J$ 由李括号和代数联络决定，且 $theta$ 与 $\|nabla J\|^2$ 沿左不变向量场为常数。

#theorem[诺登度量的曲率特征][
每个诺登度量具有中性符号 $(n,n)$，孪生形式亦然。Nijenhuis 张量记为 $N$；$cal(W)_2$ 当且仅当 $N=0$ 且 $theta=0$，而 $cal(W)_3$ 必有 $theta=0$。点态全纯截面曲率为常数 $H_0$ 当且仅当
$ cal(L)(R)(u,v,w,z)=8H_0(pi_1(u,v,w,z)+pi_2(u,v,w,z)); $
此时 $4n^2H_0=tau+tau^{**}$。在 $cal(W)_3$ 上有 Bochner 型恒等式 $\|nabla J\|^2=-2(tau+tau^{**})$。
]
#proof[
将所述等式限制到由 $u,J u$ 张成的非退化全纯平面，可直接读出全纯截面曲率；反之由极化与基变换将其推广到任意四向量。对全部指标取度量迹即得 $4n^2H_0=tau+tau^{**}$。Bochner 恒等式则由 $nabla^2J$ 的 Ricci 恒等式对 $nabla J$ 的平方取迹得到。
]

最后考虑 Kähler--Ricci 曲率。对 Kähler 形式 $sigma$，记其 Ricci 形式为 $rho_sigma$；若 $rho_sigma=lambda sigma$，称 $lambda$ 为 Kähler--Einstein 常数，$lambda=0$ 时称为 Ricci 平坦。正数缩放将常数变为 $c^(-1)lambda$，并保持、反映 Ricci 平坦性；数量曲率为 $lambda "dim"_(bb(R)) M$，双全纯映射的拉回保持常数不变。其 Ricci 上同调类为 $lambda[sigma]$，Ricci 平坦则第一陈类为零。紧致复曲线上所有 Kähler--Einstein 常数同号。

#example[典范模型][
平坦高斯环面 $bb(C)/(bb(Z)+bb(Z)i)$ 的平坦 Kähler 形式 Ricci 平坦、第一陈类为零，且不存在具有非零 Einstein 常数的 Kähler--Einstein 形式。复射影直线 $bb(P)^1(bb(C))$ 上的 Fubini--Study 形式是常数为 $4 pi$ 的 Kähler--Einstein 形式，缩放 $4 pi omega_("FS")$ 后常数为 $1$；其上不存在非正常数或 Ricci 平坦的 Kähler--Einstein 形式，且 Ricci 类与第一陈类非零。平直中性 $bb(R)^4$ 则是 $cal(W)_0$ 模型，其曲率、Ricci 曲率、Weyl 张量与全纯截面曲率均消失。
]

== 复几何中的蒙日–安培方程与 $k$-Hessian 理论

设 $M$ 为复 $n$ 维流形。在局部复基 $(e_alpha)$ 下，Wirtinger 导数为
$ partial_alpha f = frac(1,2)(D_(e_alpha) f - i D_(i e_alpha) f), quad partial_(overline(beta)) f = frac(1,2)(D_(e_beta) f + i D_(i e_beta) f). $
它们满足乘积法则与混合偏导交换性。对实二形式 $eta$，定义其埃尔米特矩阵
$ H_(alpha beta)(eta) = eta(e_alpha, i e_beta) - i eta(e_alpha, e_beta). $
当 $eta$ 为 $J$-不变且驯服复结构时，$H(eta)$ 正定；在基变换下它按 $P^T H(eta) overline(P)$ 变换。这一表示把外幂的积分与逐点比值化为行列式和迹的计算。

#definition[复 Hessian 与 $k$-正性][
设 $(M,sigma)$ 为复 $n$ 维凯勒流形。对实值光滑函数 $phi$，令 $sigma_phi = sigma + i partial overline(partial) phi$；若 $H(sigma_phi)$ 正定，则称 $phi$ 为凯勒势，并定义体积比
$ R_sigma(tau) = frac(tau^n, sigma^n). $
在局部坐标中，$H(i partial overline(partial) phi)_(alpha beta) = 2 partial_alpha partial_(overline(beta)) phi$。对 $J$-不变实二形式 $alpha$ 及 $1 <= k <= n$，令
$ F_k(alpha) = frac(alpha^k and sigma^(n-k), sigma^n). $
在同时对角化下，若 $alpha$ 的特征值为 $lambda$，则 $F_k(alpha) = e_k(lambda) \/ binom(n, k)$，其中 $e_j$ 是 $j$ 次初等对称多项式。称 $alpha$ 为 $k$-正，若 $F_j(alpha)>0$ 对所有 $1 <= j <= k$ 成立；这等价于 $lambda$ 逐点属于 Gårding 锥
$ Gamma_k = lr(\{ lambda in bb(R)^n | e_j(lambda)>0, thin 1 <= j <= k \}). $
]

#lemma[楔积比的基本性质][
记 $F_k(beta, alpha) = (beta and alpha^(k-1) and sigma^(n-k)) \/ sigma^n$。若 $alpha,beta$ 为 $k$-正，则 $alpha + t beta$ 在 $t=0$ 处仍为 $k$-正，且 $F_k(alpha + t beta)$ 在该处的导数为 $k F_k(beta, alpha)$。进一步，
$ F_k(alpha)^((k-1)/k) F_k(beta)^(1/k) <= F_k(beta, alpha), $
并且对 $r in [0,1]$，
$ (1-r) F_k(alpha)^(1/k) + r F_k(beta)^(1/k) <= F_k((1-r)alpha + r beta)^(1/k). $
若 $beta$ 为 $J$-不变非负形式，则 $k$-正性与 $F_k$ 均关于 $alpha$ 单调不减。
]

#theorem[Aubin–Yau 先验估计与负一阶陈类情形][
设 $(M,sigma)$ 为紧致连通凯勒流形。考虑连续路径上的复蒙日–安培方程
$ log R_sigma(sigma_phi) = phi + t f, quad t in [0,1]. $
对所有光滑解，存在与 $t$ 及解无关的常数，使 $abs(phi) <= C$、$C^2$ 拉普拉斯估计及 $C^(2,alpha)$ 估计成立；任一 $C^(2,alpha)$ 解必自动光滑。若 Ricci 形式满足 $[rho_sigma] = lambda [sigma]$ 且 $lambda < 0$，则存在唯一凯勒势（相差常数）使所得凯勒形式具有常负 Ricci 因子 $lambda$。
]

#proof[
关键是先建立与路径参数无关的估计，再用连续性方法处理解集。最大原理给出 $C^0$ 界；Aubin–Yau 逐点拉普拉斯不等式控制复 Hessian，结合 Krylov–Safonov 与 Evans–Krylov 振荡估计得到 $C^(2,alpha)$ 界，而 Schauder 估计与差商迭代把正则性提升到任意阶。令 $S$ 为存在光滑解的 $t$ 之集合：$0 in S$；线性化算子的可逆性给出开性；一致先验估计与紧性经 Arzelà–Ascoli 给出闭性。由于 $[0,1]$ 连通，$S=[0,1]$，解的唯一性由蒙日–安培方程的最大原理得到。
]

#theorem[Calabi 猜想与 Ricci 平坦唯一性][
设 $(M,sigma)$ 为紧致连通凯勒流形，$rho$ 为与 $rho_sigma$ 同调的光滑闭实 $(1,1)$ 形式。则在同一凯勒类中存在唯一凯勒形式 $tau$，其 Ricci 形式为 $rho$。特别地，若 $c_1(M)=0$，则存在唯一 Ricci 平坦凯勒形式；它保持归一化总体积，且数量曲率恒为零。若 $rho_sigma = lambda sigma$ 且 $lambda < 0$，则得到唯一的负常数凯勒–爱因斯坦形式。
]

#corollary[$k$-Hessian 方程的解与比较][
对 $1 <= k <= n$，$k$-Hessian 方程具有质量不变性：闭 $J$-不变形式的 $i partial overline(partial)$-扰动不改变相应楔积比的积分。其线性化算子自伴且零均值；若方程存在光滑解，则解在相差全局常数的意义下唯一，并满足子水平集比较原理。其中 $k=1$ 与 $k=n$ 情形无条件可解，而 $k=n$ 正是蒙日–安培方程。
]

== 紧 Kähler 流形上的复 Monge–Ampère 方程

设 $(M,sigma)$ 为紧连通复 $n$ 维流形，$n >= 1$，其中 $sigma$ 是 Kähler 形式；在局部全纯坐标中记 $H_sigma$ 为其 Hermite 矩阵。

#definition[Kähler 势与 Monge–Ampère 比][
对光滑实函数 $phi : M -> RR$，若
$ sigma_phi = sigma + i partial bar(partial) phi $
仍为 Kähler 形式，则称 $phi$ 为 Kähler 势，并按 $op("sup")_M phi = 0$ 归一化。其 Monge–Ampère 比是局部坐标中两体积形式之比
$ op("MA")_sigma(phi) = frac(op("det")(H_sigma + H_(i partial bar(partial) phi)), op("det")(H_sigma)) . $
]

以下恒在光滑势函数类中讨论。局部坐标公式把复结构与实 Laplace 算子联系起来。

#proposition[坐标公式与全局 $i partial bar(partial)$ 引理][
在任意全纯坐标中，光滑函数 $f$ 的 Laplace–Beltrami 算子为
$ Delta_(g_sigma) f = 4 sum_(alpha,beta) op("Re") lr( (H_sigma^(-1))_(beta alpha) partial_alpha partial_(bar(beta)) f ) . $
当 $k+1=n$ 时，还有点态楔积恒等式
$ sigma^k and i partial bar(partial) f = frac(1, 2(k+1)) Delta_(g_sigma) f thin sigma^(k+1). $
对两个 Kähler 形式 $sigma,tau$，其 Ricci 形式满足
$ rho_tau - rho_sigma = -i partial bar(partial) log(frac(tau^n, sigma^n)). $
此外，紧连通 Kähler 流形上每个外恰当且 $J$-不变的实二形式 $eta$ 都可全局写成 $i partial bar(partial) F$。
]
#proof[前两式由 Wirtinger 链式法则和体积形式展开直接得到，Ricci 差公式来自 Christoffel 符号与行列式对数求导。最后一个断言先在局部解出原函数，再利用紧致 Kähler 流形上零均值泊松方程的光滑可解性与局部转换的相容性拼接为全局原函数。]

复 Monge–Ampère 方程的先验估计可分为零阶、二阶与 Hölder 三类。

#theorem[可积性与零阶估计][
设 $Q >= 1$。对归一化光滑 Kähler 势 $phi$，存在只依赖于 $(M,sigma,Q)$ 的常数 $C$，使
$ integral_M exp(-Q phi) thin sigma^n <= C . $
若进一步 $op("MA")_sigma(phi) <= B$，则存在只依赖于 $(M,sigma,B)$ 的 $C_0$，使
$ norm(phi)_infinity <= C_0 . $
]
#proof[第一估计沿复直线切片，归结为二维复圆盘上非正次调和函数的 $L^Q$ 界；局部二次 Kähler 障碍与有限覆盖把切片估计合成为整体估计。第二估计把 Błocki 的 Alexandrov–Bakelman–Pucci 接触集测度控制用于 Monge–Ampère 体积测度，极值点处的接触集比较给出零阶上界。]

#theorem[复 Monge–Ampère 方程的 Hölder 估计][
设 $0 < alpha < 1$。若光滑 Kähler 势 $phi$ 在方程 $sigma_phi^n = exp(F) sigma^n$ 的局部图卡上满足一致度量等价，并有给定 $C^0$ 界，则其图卡 $C^(2,alpha)$ 范数受只依赖于背景几何、$alpha$ 与这些界的常数控制；仅有 $C^0$ 界时，方程本身与 $C^0$ 数据仍给出相应的 $C^(2,alpha)$ 估计。进一步，$C^(2,alpha)$ 解可由椭圆 Schauder 正则性逐次提升为光滑解。
]
#proof[取局部 $i partial bar(partial)$ 原函数后，方程成为 Euclid 空间中的复 Monge–Ampère 方程；一致椭圆性使复 Evans–Krylov 内部估计适用，从而给出图卡上的局部界。有限全纯图册上的 Schauder 估计把这些局部界拼接起来，随后逐阶求导以提升正则性。]

#theorem[Yau 的二阶估计][
设 $F$ 光滑，并给定 $op("osc") phi$、$norm(F)_infinity$ 以及背景 Laplace 算子的界。则方程 $sigma_phi^n = exp(F) sigma^n$ 的任一光滑解满足
$ c H_sigma <= H_(sigma_phi) <= C H_sigma $
其中 $c,C>0$ 只依赖于这些数据与背景几何。沿连续性参数路径，同样的界可以一致选取。
]
#proof[在同时二次 Kähler 法坐标下，对 $log op("tr")(H_sigma^(-1) H_(sigma_phi))$ 计算 Laplace 算子。Yau 的 Cauchy–Schwarz 下界消去可能产生负贡献的项，极值原理控制该迹函数；结合已得零阶估计即可恢复常数 $c,C$。]

#theorem[连续性方法与 Yau 存在定理][
令 $F$ 为光滑函数，并满足体积归一化条件
$ integral_M exp(F) thin sigma^n = integral_M sigma^n . $
则方程 $sigma_phi^n = exp(F) sigma^n$ 存在满足 $op("sup")_M phi = 0$ 的光滑 Kähler 势解。更一般地，对参数 $t in [0,1]$，方程 $sigma_phi^n = exp(t F+c) sigma^n$ 关于 $(phi,c)$ 的连续集非空、开且闭。
]
#proof[线性化算子 $u |-> frac(1,2) Delta_(g_tau) u - u$ 是 $C^(2,alpha)(M)$ 到 $C^(0,alpha)(M)$ 的连续线性同构，Banach 逆函数定理给出连续集的开性。Yau 二阶估计、Evans–Krylov–Schauder 估计与紧性给出闭性；$t=0$ 时取常势函数即可解，故连续集覆盖整个区间，取 $t=1$ 便得到所需存在性。]

== 紧凯勒流形上的复蒙日--安培方程

设 $M$ 是复 $n$ 维紧连通复流形，$σ$ 为其上的光滑凯勒形式。复蒙日--安培方程研究扰动形式
$ σ_φ = σ + i partial bar(partial) φ $
的体积幂 $(σ_φ)^n$ 与给定正密度之间的平衡，其中 $φ$ 属于凯勒势类 $cal(P)(σ)$。

#definition[列维矩阵与实化][
在局部全纯坐标 $z=(z_1, dots, z_n)$ 中，实值函数 $φ$ 的列维矩阵定义为
$ (L_φ)_(j k) = frac(partial^2 φ, partial z_j partial bar(z_k)). $
在任意全纯基下，$i partial bar(partial) φ$ 对应的埃尔米特矩阵恰为 $2 L_φ$。若 $A=(a_(j k))$ 为 $n times n$ 复矩阵，其块实化定义为
$ tilde(A) = mat(delim: "(", op("Re") A, -op("Im") A; op("Im") A, op("Re") A). $
埃尔米特矩阵的实化为实对称矩阵；若 $λ I <= A <= Λ I$，则 $tilde(A)$ 以同一对常数一致椭圆。记 $ι_n$ 为 $bb(C)^n$ 到 $bb(R)^(2n)$ 的实坐标同构，则对 $u in C^2$ 有二阶迹恒等式
$ sum_(k,l) tilde(A)_(k l) partial_k partial_l (u ∘ ι_n^(-1)) = 4 op("Re") op("tr")(A L_u). $
]

选取有限全纯坐标图册后，可在 $M$ 上定义通常的二阶 Hölder 空间 $C^(k,alpha)(M)$。记 $Δ_g$ 为黎曼度量 $g$ 的拉普拉斯--贝尔特拉米算子；局部坐标中的散度型表示与有限单位分解使线性 Schauder 理论可以整体拼接。

#theorem[全局 Schauder 估计与泊松可解性][
设 $0 < α < 1$。存在仅依赖于流形、度量与图册的常数 $C$，使每个 $u in C^(2,α)(M)$ 满足
$ norm(u)_(C^(2,α)) <= C ( norm(Δ_g u)_(C^(0,α)) + norm(u)_(C^0) ). $
若 $u$ 的积分为零，则可去掉 $norm(u)_(C^0)$ 项。进一步，每个积分为零的 $f in C^(0,α)(M)$ 都存在积分为零的解 $u in C^(2,α)(M)$，且该解唯一；因此 $Δ_g$ 在零均值空间上给出连续线性同构。
]

#proof[
关键是把局部坐标中的算子写成散度型，并在图册交叠处用有限单位分解拼接。局部内 Schauder 估计先给出坐标球上的二阶 Hölder 界，紧性使其在整个流形上统一。零均值条件消去常数核，从而得到不含零阶项的估计。泊松方程的可解性由拉普拉斯算子的核仅为常数以及上述闭估计得到，解在减去常数后唯一。
]

线性椭圆理论给出先验估计，而非线性复蒙日--安培方程还需要二阶导数的 Hölder 控制。

#theorem[非线性复蒙日--安培方程的正则性][
设 $φ$ 在坐标球内解方程 $(σ + i partial bar(partial) φ)^n = G σ^n$，其中 $G > 0$ 光滑。若 $norm(φ)_(C^0) <= M_0$，列维矩阵满足一致椭圆界 $λ_0 I <= M_(σ_φ) <= Λ_0 I$，且 $log G$ 的一阶与二阶导数在所考察区域内有界，则存在 $α in (0,1)$ 与常数 $C$，使较小的同心球上
$ norm(φ)_(C^(2,α)) <= C. $
当 $G$ 光滑时，反复应用线性正则性即可得到 $φ$ 光滑。
]

#proof[
在一点选取全纯法坐标并将列维矩阵酉对角化，把方程化为对角形式。点态最大值原理给出梯度与拉普拉斯控制；有限正秩一锥分解将一致椭圆矩阵表示为有限个秩一矩阵的正组合，从而把方程纳入振荡衰减框架。球形式的 $L^ε$ 分布估计反复迭代，得到二阶导数的 Hölder 连续性；最后用线性 Schauder 估计与 Arzelà--Ascoli 紧性逐阶提升光滑密度情形的正则性。
]

有了上述估计，可以用连续性方法讨论两个基本方程。先考虑处方体积问题。

#theorem[处方体积的复蒙日--安培定理][
设 $F$ 为光滑实函数，且
$ integral_M e^F σ^n = integral_M σ^n. $
则存在 $φ in cal(P)(σ)$ 满足
$ (σ + i partial bar(partial) φ)^n = e^F σ^n, $
且在相差实常数意义下唯一。积分等式也是存在解的必要条件；固定 $integral_M φ σ^n = 0$ 后解唯一，而当 $F=0$ 时解只能是常数。
]

#proof[
对参数 $t in [0,1]$ 让右端密度沿归一化路径连续变化；$t=0$ 时零势给出解。开性来自线性化算子的可逆性：该算子等价于紧流形上的黎曼薛定谔方程，可由零均值泊松理论得到唯一光滑解。闭性由 $C^0$ 估计、二阶估计、前述 $C^(2,α)$ 正则性以及 Arzelà--Ascoli 紧性保证。因此参数可延拓至 $1$，最后用均值归一化固定加性常数。
]

#theorem[正系数复蒙日--安培定理][
设 $λ > 0$，$F$ 为光滑实函数。则存在唯一的光滑凯勒势 $φ in cal(P)(σ)$，满足
$ (σ + i partial bar(partial) φ)^n = e^(λ φ + F) σ^n. $
若 $abs(F) <= M_F$，则解满足尖锐的 $C^0$ 估计
$ abs(φ) <= frac(M_F, λ). $
特别地，当 $F=c$ 为常数时，唯一解为常数函数 $-c slash λ$。
]

#proof[
比较两个解可得正系数线性化算子，最大值原理同时给出唯一性与 $C^0$ 界。存在性仍用连续性方法：开性来自在线性化算子上加入正位势后的可解性，闭性则由一致的低阶估计、二阶估计与 $C^(2,α)$ 正则性得到。正系数项无需额外归一化即可控制加性常数。
]

#corollary[几何刚性][
当第一陈类为零时，处方体积定理给出零均值 Ricci 平坦凯勒势的存在唯一性。当 $[ρ_σ] = -[σ]$ 时，正系数定理给出负凯勒--爱因斯坦度量的存在唯一性；任意这样的度量彼此只差常数倍，且其双全纯自同构都保持相应的黎曼内积。
]

== 上同调、轨形 BMY 不等式与复 Monge–Ampère 方程

#definition[三项复形与分次 Čech 复形][
设 $0 -> C^0 -> C^1 -> C^2 -> 0$ 为复向量空间的三项上链复形，微分记作 $d^0,d^1$，且 $d^1 d^0=0$。定义
$ H^0 = op("ker") d^0, quad H^1 = op("ker") d^1 \/ op("im") d^0, quad H^2 = C^2 \/ op("im") d^1. $
若三者均有限维，令
$ chi(C^bullet) = op("dim") H^0 - op("dim") H^1 + op("dim") H^2. $
对 $S=bb(C)[X_0,X_1,X_2]$ 的 $bb(Z)$-分次模 $M$，在标准覆盖 $D_+(X_0),D_+(X_1),D_+(X_2)$ 上取一、二、三重交的零次局部化，得到三项 Čech 复形 $C^bullet(M)_0$；分次模同态诱导其态射。
]

#theorem[短正合列的上同调性][
设 $0 -> A -> B -> C -> 0$ 为三项复形的短正合列，则有长正合列
$ 0 -> H^0(A) -> H^0(B) -> H^0(C) -> H^1(A) -> dots.h -> H^2(C) -> 0. $
若 $A$ 与 $C$ 的各阶上同调有限维，则 $B$ 的上同调也有限维，且
$ chi(B)=chi(A)+chi(C). $
]
将长正合列按核、像与商切成三段短正合列，取交错维数并令内部项抵消，即得上述传播与可加性。若一个分次正合列在非负次数正合，且乘以各坐标变量的充分高次幂后逐项满射，则相应 Čech 复形序列短正合。扭曲模 $S(k)$ 满足 $2 chi(S(k))=(k+2)(k+1)$。

设 $K$ 为域，$cal(A)$ 是 $bb(P)^2_K$ 中的有限条射影直线之族。对点 $p$，记 $m_cal(A)(p)$ 为过 $p$ 的直线数，$op("Sing")(cal(A))$ 为奇点集。权 $alpha in bb(Q)$ 称为容许的，若
$ 0 <= alpha <= 1, quad 3 <= alpha abs(cal(A)), quad forall p, quad 1 <= alpha(abs(cal(A)) - m_cal(A)(p)). $
记 $c_1^2(Y, Delta_alpha)=(K_Y+Delta_alpha)^2$，并以 $e_"orb"(Y, Delta_alpha)$ 表示相应的全局对数轨形欧拉数。

#theorem[Langer 轨形 BMY 不等式][
在 $bb(P)^2(bb(C))$ 上，对任意射影直线配置 $cal(A)$ 与容许权 $alpha$，有
$ c_1^2(Y, Delta_alpha) <= 3 e_"orb"(Y, Delta_alpha). $
若域 $K$ 到 $bb(C)$ 存在域同态，则 $bb(P)^2_K$ 也满足此不等式；实射影平面亦然。证明的核心是重数平衡界
$ 4 abs(cal(A))^2 <= 3 sum_(p in op("Sing")(cal(A))) m_cal(A)(p)^2, $
它在 $3 m_cal(A)(p) <= 2 abs(cal(A))$ 时成立，而原不等式可由该界经纯组合约化得到。特征 $2$ 的七线 Fano 配置给出反例，故特征零假设不可去。
]

#proof[
先作 $op("GL")_3$ 坐标变换，使所有不同交点落入坐标环面。将沿各直线的消失阶滤子 $L_0^(e_a) divides g_(a,b,c)$ 在每个交点处相交，构造 $H_n subset E_0(n)$，其中 $E_0(n) = (op("Sym")^(2n) Omega^1_(bb(P)^2))(6 n)$。Čech 欧拉数的渐近下界给出
$ (4 abs(cal(A))^2 - 3 sum_p m_cal(A)(p)^2)n^3 - C n^2 <= abs(cal(A))^2 chi(H_n). $
若平衡界失败，取 $n=m d$ 充分大即有 $chi(H_n)>0$。若 $-1$ 次截面不存在，则 $H^0$ 的上界与 Serre 对偶给出的 $H^2$ 上界均只有 $O(n^2)$，与三次正下界矛盾，故存在非零负次数截面。对相应对称多项式作唯一分解并取不可约因子，再用二元 Sylvester 结式与框架权估值排除全部可能的纤维次数，得到矛盾。于是平衡界成立，组合约化遂给出 BMY 不等式；域同态拉回完成降域。
]

转向紧 Kähler 流形上的复 Monge–Ampère 方程，设 $(M,sigma)$ 为紧连通 Kähler 流形，考虑
$ (sigma + i partial overline(partial) phi)^n = e^(G+c) sigma^n, $
其中 $G$ 为给定光滑实函数，$c$ 为实常数。

#theorem[Yau 的 $C^2$ 估计与 Calabi 猜想][
若 $phi$ 为上述方程的光滑严格 Kähler 势，则存在仅依赖背景几何、$G$ 的界与维数 $n$ 的常数，使 $sigma + i partial overline(partial) phi$ 的特征值有统一两侧界，从而 $phi$ 满足 $C^2$ 先验估计。进一步，任意 $C^(2, alpha)$ 解都可提升为光滑解；满足体积条件时连续性路径既开又闭，故方程存在光滑解，即 Yau 对 Calabi 猜想的解。
]

#proof[
关键想法是统一先验估计与连续性方法。由迹上界和行列式下界估计相对矩阵的特征值，得到相对于 $sigma$ 的一致椭圆性与 $C^2$ 界，并借助有限全纯图册拼成整体估计。方程取对数后成为非线性一致椭圆方程；线性化算子的全局 Schauder 估计与最大值原理给出 $C^(2, alpha) -> C^(3, alpha)$ 及更高阶提升。隐函数定理给出路径的开性，紧流形上的先验界给出闭性；在积分式中控制常数 $c$，极限处体积归一化仍成立，故解存在。
]

分析工具方面，Demailly 正则化极大函数 $"regMax"_epsilon$ 光滑凸，满足 $max(t,0) <= "regMax"_epsilon(t) <= max(t,0)+epsilon$，且与 $i partial overline(partial)$ 复合保持正性；对数二次隆起 $epsilon log(1+epsilon^(-1)(a norm(z_1)^2+b norm(z_2)^2))$ 给出全纯势，并在原点外有 $O(epsilon slash r^2)$ 的二阶估计。势论还包括全纯调和函数的 Levi 判据与强极值原理，以及 Kawamata 对数终端权 $norm(z)^(-2a)$ 的 $L^p$ 可积阈值 $p a<1$。度量方面，缩放空间满足 $d_"GH"(X_s,Y_s)=s d_"GH"(X,Y)$；实赋范空间沿任意正半径缩放都以自身为切锥，同一缩放序列的适当切锥唯一，Gromov–Hausdorff 极限的唯一性进一步给出轨道特化闭性与粗模空间下降。

== 凯勒几何中的比较估计与连续性方法

#definition[圆盘上的拉普拉斯算子与圆平均][
设 $h: bb(C) -> bb(R)$ 二阶连续可微，定义二维拉普拉斯算子
$ Delta h(z) = D^2 h(z)(1,1) + D^2 h(z)(i,i), $
并记半径为 $r$ 的圆周平均为
$ A_h(r) = frac(1, 2 pi) integral_(-pi)^pi h(r e^(i theta)) dif theta. $
若 $T$ 为全纯函数，则其拉普拉斯满足
$ Delta(h(T(w))) = abs(T'(w))^2 (Delta h)(T(w)). $
]

在闭圆盘上，对满足 $h <= 0$ 且 $h(0) >= -M$ 的次调和函数，圆盘均值公式给出一致指数可积性。利用把 $0$ 送到 $zeta$ 的圆盘自同构，以及复伸缩的实雅可比 $abs(c)^(2d)$，这一估计可提升为任意有限维复范数空间中的球估计。

对实参数 $K$，引入模型函数
$ s_K(r) = cases(sin(sqrt(K) r)/sqrt(K) & K > 0, sinh(sqrt(-K) r)/sqrt(-K) & K < 0, r & K = 0), $
$ c_K(r) = cases(cos(sqrt(K) r) & K > 0, cosh(sqrt(-K) r) & K < 0, 1 & K = 0). $
令 $V_K(r) = omega_(n-1) integral_0^r s_K(t)^(n-1) dif t$，其中 $omega_(n-1)$ 为单位球面体积。

#theorem[Bishop–Gromov 体积比较][
设 $(M,g)$ 为 $n >= 2$ 维完备无边黎曼流形，且 $ "Ric" >= (n-1) K g $。则对任意 $p in M$，体积比
$ R mapsto frac("Vol"(B(p,R)), V_K(R)) $
单调不增。
]

#proof[
沿从 $p$ 出发的径向测地线取平行标准正交标架，径向 Jacobi 矩阵 $A$ 满足 $A'' + R A = 0$，初值为 $A(0)=0$、$A'(0)=I$。Ricci 下界给出迹比较，从而 $det A / r^(n-1)$ 与径向面积密度之比单调不增。在割迹之外积分，再利用零测集的连续性延拓，即得所述体积比单调性。
]

现设 $(M,sigma)$ 为紧致无边凯勒流形，并记第一特征空间
$ Lambda_1(sigma) = lr(\{ u in C^infinity(M, bb(R)) | Delta_sigma u + 2 u = 0 \}). $

#theorem[凯勒 Lichnerowicz–Matsushima 恒等式][
对任意光滑实函数 $f$，令 $K_f = J(nabla f)$。逐点散度恒等式积分后给出
$ integral_M (Delta f)^2 dif V = frac(1,2) integral_M abs(H^-(f))^2 dif V + 2 integral_M "Ric"(nabla f, nabla f) dif V. $
特别地，当 $"Ric" > t g$ 时，相应算子的核平凡；当 $"Ric"=g$ 时，$Lambda_1(sigma)$ 中函数的梯度为实全纯向量场。
]

#proof[
关键是对 $K_f$ 的散度直接展开，并利用凯勒联络无挠以及平行复结构，将二阶项整理为反全纯 Hessian $H^-(f)$。逐点恒等式积分即得主公式。若 $"Ric">t g$，右端除 $abs(H^-(f))^2$ 外由 Ricci 项严格控制，考察相应算子的特征函数即得核平凡；在凯勒–爱因斯坦情形下，公式还刻画了第一特征函数与全纯梯度的对应。
]

记 $sigma_phi$ 为凯勒势 $phi$ 确定的凯勒形式。

#theorem[体积比与垂直半正性][
体积比对 $s$ 光滑且满足乘积公式，其一阶变分为
$ lr[frac(d, d s) log frac(sigma_(phi+s v)^n, sigma_phi^n) r]_(s=0) = frac(1,2) Delta_(sigma_phi) v. $
此外，由 $f_v(u) = chevron.l d v(u), -d v(J u) chevron.r$ 给出的秩一 $(1,1)$-形式半正定，其与其余非负 $(1,1)$-形式的楔积逐点非负。
]

#proof[
在酉标架下同时对角化两个凯勒形式，体积比成为特征值乘积，故光滑且具乘性。对 $s$ 求导即得体积比的一阶变分。秩一部分可由相应表达式的平方结构直接看出半正性，再作外积便得到楔积的非负性。
]

相对于凯勒体积形式的光滑顶形式之比同样逐点光滑；楔积的黎曼范数估计结合紧性，给出紧凯勒流形上光滑二形式的一致逐点范数界。

#theorem[Tian 指数可积性与上确界估计][
设 $(M,sigma)$ 为紧连通复流形，$phi$ 为光滑凯勒势。则成立由 Tian $alpha$ 不变量刻画的一致指数可积性，并得到 $phi$ 的上确界与平均值之差的一致估计。
]

#proof[
沿全纯圆盘应用一维均值不等式与复 Hessian 求值公式，再对坐标卡上的测试函数积分；所得估计与所选坐标卡无关，故在整个紧流形上一致成立。
]

#corollary[由第一特征函数生成的全纯流][
设 $(M,sigma)$ 为紧连通凯勒–爱因斯坦流形，且 $"Ric"(sigma)=sigma$。对 $v in Lambda_1(sigma)$，由 $frac(1,2) nabla_sigma v$ 生成的流 $Phi_s$ 是全局全纯流。双全纯拉回保持体积比与凯勒拉普拉斯，相应的 Aubin 泛函在势函数的常数平移下不变。
]

#proof[
由 $nabla_sigma v$ 的实全纯性，积分曲线保持复结构；紧致性排除有限时刻的逃逸，故流全局存在。拉回的自然性来自链式法则以及体积形式的自然性，而常数平移不改变相应的能量。
]

== 接触流形上的近接触度量与广义接触结构

设 $V$ 为有限维实向量空间。接触几何首先在点式线性代数层面展开，随后推广到光滑流形。

#definition[近接触结构][
$V$ 上的近接触结构是一个三元组 $(phi, xi, eta)$，其中 $phi: V -> V$ 是实线性自同态，$xi in V$，$eta in V^*$，满足
$eta(xi)=1$，$phi^2=-I+eta times.o xi$，并且 $eta(phi(v))=0$ 对一切 $v$ 成立，$phi(xi)=0$。
]

此时 $phi$ 保持超平面 $op("ker") eta$ 并将其平方为 $-I$，故在 $op("ker") eta$ 上诱导近复结构；固定 $xi,eta$ 后，近接触结构与 $op("ker") eta$ 上的近复结构之间有典范双射。对交替双线性形式 $B$，若 $B$ 以 $xi$ 为左根、保持 $phi$ 且在每个 $op("ker") eta$ 中的非零向量 $u$ 上满足 $B(u,phi u)>0$，则称 $(phi,xi,eta)$ 与 $B$ 兼容；此时
$g(u,v)=B(u,phi v)+eta(u)eta(v)$
是正定内积。在圆柱辛化 $bb(R) times V$ 上引入近复结构 $J(t,v)=(-eta(v),phi v+t xi)$，兼容性恰好等价于相应的辛化形式与度量适配，且辛化度量分解为径向部分与 $g$ 的正交直和。

#theorem[兼容度量的辛化刻画与存在性][
在有限维实向量空间上，给定交替形式 $B$ 与接触余向量，总存在与之兼容的近接触结构；并且一个近接触结构与 $B$ 兼容，当且仅当它在圆柱辛化 $bb(R) times V$ 上所诱导的近复结构与相应的辛化形式相容。
]

标准模型 $V times V times bb(R)$ 上，取 $phi(q,p,z)=(-p,q,0)$、$xi=(0,0,1)$、$eta(q,p,z)=z$，则它恰好与拉回的标准交替形式 $B((q_1,p_1,z_1),(q_2,p_2,z_2))=lr(chevron.l q_1,p_2 chevron.r)-lr(chevron.l p_1,q_2 chevron.r)$ 兼容；这是辛几何模型的基本例子。

在光滑范畴，复近接触度量结构由 $(J,G,U)$ 及相应垂直对象 $(V,u,v,H,sigma)$ 组成，维数必为 $4m+2$，每点有适应正交标架 $(e_i,G e_i,H e_i,J e_i,U,V)$。若外微分 $d u,d v$ 满足标准的复接触方程，则称为复接触度量结构；其法性由两个张力 $S,T$ 刻画，Ishihara--Konishi 法性蕴含 Korkmaz 法性。平坦复欧氏空间 $bb(R)^6$ 上的标准结构既非复接触度量，也非 Korkmaz 正规，提供了反例。复 Heisenberg 群上存在左不变的正规复接触度量，其 Ricci 张量在水平标架上的特征值为 $-4$、在垂直方向上的特征值为 $+4$，标量曲率为 $-8$；由高斯整数格作商，度量与复接触结构一并下降到 Iwasawa 流形。

#definition[B-度量][
设 $(V,phi,xi,eta)$ 为近接触空间。对称非退化双线性形式 $g$ 若满足
$g(phi u,phi v)=-g(u,v)+eta(u)eta(v)$，
则称为与近接触结构相容的 B-度量（Norden 度量）。其关联度量
$tilde(g)(u,v)=g(u,phi v)+eta(u)eta(v)$
仍为 B-度量。
]

在 $2n+1$ 维实空间上，近接触结构的 $phi$ 无迹，即 $op("tr")(phi)=0$，且 $op("tr")_g tilde(g)=1$；当 $n>=1$ 时，$g$、$tilde(g)$、$eta times.o eta$ 线性无关。任一 B-度量具有签名 $(n+1,n)$，正惯性指数为 $n+1$。复化或左不变情形下，这些线性代数结论直接给出流形上的相应符号与分解。

对 B-度量流形，三阶基本张量 $F(u,v,w)=g((nabla_u phi)v,w)$ 对后两个变量对称，并满足基本恒等式
$F(u,v,w)=F(u,phi v,phi w)+eta(v)F(u,xi,w)+eta(w)F(u,v,xi)$。
Lee 形式 $omega(z)=F(xi,xi,z)$、水平 Lee 形式与全迹 Lee 形式均由 $F$ 的迹给出，且全迹等于水平迹加 $omega$；关联 Lee 形式满足无条件恒等式 $theta^*(phi z)=-theta(phi^2 z)$。

#theorem[Ganchev--Mihova--Gribachev 分解][
$F$ 可典范地分解为十一个对后两个变量对称的分量 $F_1,dots,F_(11)$，且
$F=sum_(k=1)^(11) F_k$
在任意近接触 B-度量流形上无条件成立；这十一个分量给出基本类 $cal(F)_1,dots,cal(F)_(11)$，而 $cal(F)_0$ 恰由 $F=0$（余辛情形）刻画。类 $cal(F)_(11)$ 的消失等价于 Lee 形式 $omega$ 的消失；Sasaki 型结构属于 $cal(F)_4$。具有扭转形成特征向量场的结构被限制在若干指定类中，在非退化齐次情形只有 $cal(F)_5$ 能容纳非平行者。
]

光滑近接触度量结构 $(phi.alt,xi,eta,g)$ 的法性张量为
$N^((1))=[phi,phi]+2d eta times.o xi$。
称其为 trans-Sasakian 型 $(alpha,beta)$，若 $nabla_u xi=-alpha phi.alt u+beta(u-eta(u)xi)$ 并满足相应的 $nabla eta$ 恒等式；这类结构必为正规，其中 $(0,0)$ 为余辛型、$(alpha,0)$ 为 $alpha$-Sasakian 型。若 $d eta=0$ 且 $d Phi=2 eta and Phi$，则称几乎 Kenmotsu；再加法性条件即 Kenmotsu 流形，其等价刻画由 Blair 的 Koszul 恒等式与 $1$-Kenmotsu 条件给出。记 $h=(1/2)cal(L)_xi phi.alt$，则 Dileo--Pastore 公式为
$nabla_u xi=u-eta(u)xi-phi.alt(h u)$，
并推出 $op("Ric")(xi,xi)=-(n-1)-op("tr")(h^2)$，其中 $n=dim M$。维数大于 $1$ 时，contact metric 流形不可能同时为几乎 Kenmotsu；而近乎 Kenmotsu 且 trans-Sasakian 的结构必为 Kenmotsu。对 $(kappa,mu)$-几乎 Kenmotsu 流形，刚性定理给出 $h=0$、$kappa=-1$，且由 $xi$ 与任一非零水平向量张成的平面截面曲率为 $-1$。

#theorem[Sasakian 结构的锥刻画][
设 $M$ 为光滑黎曼流形，其黎曼锥为 $(0,infinity)times_r M$，度量为 $d r^2+r^2 g_M$。对 $M$ 上的近接触度量结构，锥上近复结构是 Kähler 的（即其协变导数为零）当且仅当原结构为 Sasakian。奇维球面 $S^(2n+1)$ 的典范结构给出正例，而平坦余辛流形 $bb(R)^3$ 给出反例。
]

抽象 CR 结构由复子丛 $H subset bb(C) times.o T M$ 给出；可积时 $H$ 对复化 Lie 括号封闭。其实部 $D$ 带有典范近复结构 $J$，伪 Hermitian $1$-形式 $eta$ 以 $D$ 为核，Levi 形式为
$L_eta(u,v)=1/2 d eta(J u,v)$。
严格伪凸性使 $eta$ 成为接触形式，并诱导 Tanaka--Webster 黎曼度量及近接触度量结构，后者正是一个接触度量结构。三维 Heisenberg 空间上由 $Z=partial_x-i(partial_y+x partial_z)$ 所张成的 CR 结构，配上 $eta=d z-x d y$，是严格伪凸的标准见证。

在 $T M$ 与 $T^*M$ 的直和上，近广义接触结构 $(Phi,E_+,E_-)$ 配有中性配对；$L^+$、$L^-$ 的 Courant 封闭性分别定义广义接触、强广义接触与正规广义接触结构。由接触形式诱导的 Poon--Wade 结构总是 $L^-$ 封闭的，在维数至少 $3$ 时既非强也非正规；由近接触结构诱导时，$L^-$ 封闭等价于 $D^((1,0))$ 的对合性，$L^+$ 封闭等价于 $phi.alt N^((1))=0$，而广义正规性等价于经典正规性。闭 $B$-场变换保持 Courant 可积性及广义 Kähler 性。

#definition[余辛结构][
设 $M$ 为 $2n+1$ 维光滑流形。若光滑 $2$-形式 $Omega$ 与光滑 $1$-形式 $eta$ 均闭，且 $Omega^n and eta$ 处处非零，则称 $(Omega,eta)$ 为余辛结构。
]

对余辛结构，映射 $flat_x(v)=iota_v Omega_x+eta_x(v)eta_x$ 在每点可逆，其逆记为 $sharp_x$；特征向量场 $R=sharp(eta)$ 由 $iota_R Omega=0$、$eta(R)=1$ 唯一确定，并有直和分解 $T_x M=op("ker") eta_x plus.o bb(R)R$。对光滑函数 $H$，定义余辛梯度 $op("grad") H=sharp(d H)$、Hamilton 向量场 $X_H=op("grad") H-R(H)R$ 及演化向量场 $E_H=X_H+R$。在 Darboux 坐标 $(q,p,z)$ 中，$E_H$ 的积分曲线满足
$d q^i/dif t=partial H/partial p_i$，$d p_i/dif t=-partial H/partial q^i$，$d z/dif t=1$。
在 $2n+2$ 维流形上，若一对 $1$-形式 $(tau,eta)$ 满足 $tau and (d eta)^n and eta$ 处处非零，则称近余接触；再要求 $d tau=0$ 与 $(d eta)^(n+1)=0$，便得到余接触结构。

最后，$s$-框架度量 $phi.alt$-结构统一了 $s=1$ 的近接触度量结构与 $s=0$ 的近 Hermitian 结构；相应的 $S$-流形与 Kenmotsu $S$-流形由协变导数恒等式刻画，欧氏乘积稳定化保持广义 $f.p k$ 空间形式。

== 接触流形上的殆切触结构、辛化与曲率

#definition[殆拟切触度量与基本形式][
设 $V$ 为实向量空间。殆切触结构由线性自同态 $phi$、向量 $xi$ 与线性函数 $eta$ 组成，满足
$
eta(xi)=1, quad phi^2(v)=v-eta(v)xi, quad phi(xi)=0, quad eta(phi(v))=0.
$
于是 $"ker" eta=V^(+1)+V^(-1)$，其中 $V^(+1)$、$V^(-1)$ 为 $phi$ 的 $+1$、$-1$ 特征子空间。若非退化对称双线性型 $g$ 满足
$
g(phi u,phi v)=-g(u,v)+eta(u)eta(v),
$
则 $(phi,xi,eta,g)$ 称为殆拟切触度量结构，其基本 $2$-形式为 $Phi(u,v)=g(u,phi v)$。若 $g$ 正定且满足
$
g(phi u,phi v)=g(u,v)-eta(u)eta(v),
$
则称相应的结构为殆拟切触 Riemann 结构。
]

有限维非退化情形下，$V^(+1)$ 与 $V^(-1)$ 由 $g$ 对偶而等维，故 $op("dim") V=2n+1$。取基使 $g(E_i^+,E_j^-)=delta_(i j)$，并与 $xi$ 共同张成 $V$，即得 Artin 标架；此时
$
(eta and Phi^n)(xi,E_0^+,E_0^-,dots,E_(n-1)^+,E_(n-1)^- )=(-1)^n n!,
$
故顶形式 $eta and Phi^n$ 不为零。Riemann 情形下，置 $F(u,v,w)=g((nabla_u phi)v,w)$，则 $F$ 对后两变量对称，并恒有 11 个分量的分解 $F=sum_(k=1)^(11)F^k$；三维时仅七个分量可能出现，平坦模型属于全零类。双曲 Heisenberg 群 $bb(R)^n times bb(R)^n times bb(R)$ 上的标准左不变接触形式在每点切空间给出典范殆切触结构，其 Reeb 向量为 $(0,0,-1)$，并与外微分相容；相应左不变度量的符号为 $(n,n+1)$。

#definition[辛化与 SFT 型殆复结构][
设 $M$ 为光滑流形，$alpha$ 为其上光滑 $1$-形式。在辛化 $bb(R) times M$ 上，令 $partial_r$ 为径向平移生成元，$R_alpha$ 为 Reeb 向量场，并置
$
omega_alpha = upright("d")(e^r alpha).
$
若殆复结构 $J$ 与 $r$ 平移无关、$J partial_r=R_alpha$、保持由 $"ker" alpha$ 给出的水平子分布，且在 $"ker" alpha$ 上与 $upright("d")alpha$ 相容，则称 $J$ 为 $alpha$ 的 SFT 型殆复结构；它诱导双线性型 $g_J(u,v)=omega_alpha(u,J v)$。
]

#theorem[辛化判定与相容性][
$omega_alpha$ 为辛形式当且仅当 $alpha$ 是接触形式。若 $alpha$ 为接触形式，则任一 SFT 型殆复结构 $J$ 都与 $omega_alpha$ 相容，且 $g_J$ 为正定 Riemann 度量。$S^3$ 上标准接触形式诱导的 $J$ 即为例；取 $-J$ 会破坏 $J partial_r=R_alpha$ 与水平相容性。
]

#proof[
外微分给出
$
upright("d")omega_alpha=e^r upright("d")r and alpha+e^r upright("d")alpha,
$
故最高外幂非零等价于接触条件。将 $J$ 按径向与水平部分分解代入 $omega_alpha(v,J v)$，即得相容性；取 $-J$ 时两部分的符号同时反转，故失败。
]

对光滑 $1$-形式 $alpha$，定义
$
Upsilon_(alpha,n)=alpha and (upright("d")alpha)^n, quad Omega_(alpha,n)=1/(n!) Upsilon_(alpha,n).
$

#theorem[接触体积形式与刘维尔散度][
在 $2n+1$ 维流形上，$alpha$ 为接触形式当且仅当 $Omega_(alpha,n)$ 处处非零。若 $beta=f alpha$，则 $Upsilon_(beta,n)=f^(n+1)Upsilon_(alpha,n)$，$Omega_(beta,n)$ 同式变换。若 $X_f$ 为 $f$ 的接触 Hamilton 向量场，则
$
cal(L)_(X_f) Omega_(alpha,n)=(n+1)(R_alpha f)Omega_(alpha,n).
$
因此 Reeb 流保持 $Omega_(alpha,n)$；在无边流形上，$cal(L)_(X_f)Omega_(alpha,n)=0$ 当且仅当 $R_alpha f=0$。在 $(bb(R)^3,upright("d")z-x upright("d")y)$ 上，$f=z$ 给出 $cal(L)_(X_f)Omega=2Omega$，而 $f=x$ 给出零。
]

#proof[
用 Cartan 公式展开 $cal(L)_(X_f)$ 在 $alpha$ 与 $(upright("d")alpha)^n$ 乘积上的作用，水平交叉项相消，Reeb 方向留下 $(R_alpha f)alpha$，楔积的 $n+1$ 个位置给出系数 $n+1$。Reeb 场的收缩为零，故其流保持体积。
]

另以 $psi$ 记几乎接触结构的自同态，要求 $psi^2(v)=-v+eta(v)xi$ 且 $g(psi u,psi v)=g(u,v)-eta(u)eta(v)$；基本形式仍记 $Phi(u,v)=g(u,psi v)$。若 $upright("d")eta=Phi$，称接触度量；若关联锥殆复结构的 Nijenhuis 张量为零，称正规。

#theorem[Sasakian 刻画与曲率恒等式][
有限维 Hausdorff 流形上的殆切触度量结构为 Sasakian（接触度量且正规）当且仅当对任意光滑向量场 $X,Y$ 有
$
(nabla_X psi)Y = chevron.l X,Y chevron.r xi - eta(Y)X,
$
也等价于 $1$-Sasakian。此时 $nabla_u xi=-psi u$，$xi$ 为 Killing 场，且任意维有
$
R(u,v)xi=eta(v)u-eta(u)v, quad "Ric"(u,xi)=(op("dim") M-1)eta(u),
$
$
"Ric"(psi u,psi v)="Ric"(u,v)-(op("dim") M-1)eta(u)eta(v).
$
奇数维圆球面 $S^(2n+1)$ 上由环境空间正交复结构诱导的典范结构即为 Sasakian。
]

三维 trans-Sasakian 流形以结构函数 $(alpha,beta)$ 表示；相容条件为 $xi(alpha)+2alpha beta=0$，常类型 $(a,b)$ 时 Ricci 与曲率张量具有标准形式，Nil 几何的标量曲率为 $-1/2$。对于 Sasaki-like 几乎接触 B-度量，相伴度量的标量曲率满足 $tilde(tau)=-tau^*+2n$，接触位似变换
$
g_(p,q)(u,v)=p g(u,v)+q tilde(g)(u,v)+(1-p-q)eta(u)eta(v), quad p^2+q^2!=0,
$
保持 Sasaki-like 性且不改变 Ricci 张量。

最后，广义接触结构的正规性可表述为相应极大各向同性子丛在 Courant 括号下封闭。

#theorem[乘积广义接触结构的可积性][
设 $cal(P)_1,cal(P)_2$ 为 $M_1,M_2$ 上的正规广义接触结构，则其在 $M_1 times M_2$ 上诱导的乘积广义殆复结构是 Courant 可积的；其 $+i$ 特征子丛由两因子的 $+i$ 子丛的外直和提升给出，并在 Courant 括号下封闭。
]

== 凸几何中的选择、逼近与体积不等式

#definition[有限凸包与 Carathéodory 数][
设 $E$ 为实向量空间，$P subset.eq E$。对整数 $k >= 1$，$P$ 的 $k$ 项凸包定义为
$ op("conv")_k(P) = lr(\{ sum_(i=1)^m lambda_i x_i | 1 <= m <= k,\ x_i in P,\ lambda_i >= 0,\ sum_i lambda_i = 1 \}) . $
这些集合随 $k$ 的并集就是通常的凸包。对 $S subset.eq E$，其 Carathéodory 数 $c(S)$ 是使每个 $x in op("conv")(S)$ 都能写成 $S$ 中至多 $n$ 个点的凸组合的最小 $n$，允许取无穷。
]

有限维空间给出一个统一上界，而连通性还能把它降低一维。

#theorem[Carathéodory 与 Fenchel–Bunt 定理][
设 $E$ 为 $d$ 维实赋范空间。对任意 $S subset.eq E$，有 $c(S) <= d + 1$。若 $d >= 1$ 且 $S$ 预连通，则 $c(S) <= d$；更一般地，若 $S$ 至多有 $d$ 个连通分支，结论仍成立。
]

#proof[
先把最小表示化为仿射无关。若一个表示含有超过 $d+1$ 个点，则这些点仿射相关，存在非零系数满足 $sum_i mu_i = 0$ 与 $sum_i mu_i x_i = 0$；沿这些系数扰动权重，直到某项降到零，便得到更短的表示，重复即得 $d+1$ 界。对预连通情形，若某点只能由 $d+1$ 个仿射无关点表示，则按重心坐标的符号可将 $S$ 分成两个不相交非空开集，矛盾；分支数版本对每个分支重复同一论证。标准单纯形的顶点集给出 $d+1$ 的尖锐性，而坐标蜘蛛在 $bb(R)^d$ 中路径连通且有 Carathéodory 数 $d$。
]

精确表示之外，固定点数而允许平均误差，便得到无维数限制的近似版本。

#theorem[Maurey 近似 Carathéodory 定理][
设 $E$ 为实内积空间，$P subset.eq E$ 有界，$a in op("conv")(P)$，$k >= 1$。则存在 $x_1, dots, x_k in P$ 使得
$ norm(a - 1/k sum_(i=1)^k x_i) <= op("diam")(P)/sqrt(k) . $
等价地，对任意 $epsilon > 0$，可取点数 $k$ 的量级不超过 $op("diam")(P)^2 / epsilon^2$，使上述平均与 $a$ 的距离小于 $epsilon$。
]

#proof[
取 $a$ 的有限凸表示 $a = sum_i p_i z_i$。按概率 $p_i$ 独立抽取 $k$ 个样本，其平均的期望为 $a$。两两直径的期望恒等式给出平均平方误差至多
$ 1/k sum_i p_i norm(z_i - a)^2 - 1/k^2 sum_(i j) p_i p_j norm(z_i - z_j)^2 <= op("diam")(P)^2/k . $
因此至少有一个样本平均达到不超过右端的误差；把表示取细或取极限即得所述存在性。
]

在度量极限方面，紧凸集对 Hausdorff 度量是封闭的。

#theorem[Blaschke 选择定理][
设 $V$ 为有限维实赋范空间，$cal(K)(V)$ 为非空紧凸集全体并赋 Hausdorff 度量。若一列 $K_n in cal(K)(V)$ 一致有界，则它有子列在 Hausdorff 度量下收敛到某个 $K in cal(K)(V)$。等价地，对任意紧集 $C subset.eq V$，包含于 $C$ 的凸体集合是紧的。
]

#proof[
一致有界性把序列放入一个紧包络。由紧性可取子列在 Hausdorff 度量下收敛到非空紧集 $K$；每个 $K_n$ 凸，而凸集是闭的，故极限 $K$ 仍凸。包含在固定紧包络中的凸体族是闭的且全有界，因而紧。进一步，凸体体积在 Hausdorff 度量下连续，且满维凸体与其边界的 Hausdorff 距离等于两者本身的 Hausdorff 距离，由此可用对称差控制体积误差。
]

体积不仅连续，还受差体大小的控制。

#theorem[Rogers–Shephard 差体不等式][
设 $E$ 为 $n$ 维实内积空间，$K subset.eq E$ 为紧凸集。则
$ 2^n op("vol")(K) <= op("vol")(K-K) <= binom(2n, n) op("vol")(K) . $
左端由 Brunn–Minkowski 不等式得到，当 $K$ 中心对称时取等号；右端是 Rogers–Shephard 不等式。更一般地，对 $lambda >= 0$，
$ op("vol")(K - lambda K) <= (1 + lambda)^n / 2^n op("vol")(K-K) . $
]

#proof[
在 $E times bb(R)$ 中考虑凸包 $op("conv")_((K times \{0\}) union (-K times \{1\}))$，其在高度 $nu$ 的截面恰为 $(1-nu)K - nu K$。由 Brunn–Minkowski 的凹性，截面体积在 $nu = 1/2$ 处最大，最大值为 $op("vol")(K-K)/2^n$；对截面体积积分并用 Beta 积分估计，化简后得到组合数上界。下界只需对 $K$ 与 $-K$ 应用 Brunn–Minkowski：$2^n op("vol")(K) <= op("vol")(K+(-K)) = op("vol")(K-K)$。中心对称时 $K-K = 2K$，故取等号。
]

重心则把体积分成不能过分偏斜的两部分。

#theorem[Grünbaum 重心半空间定理][
设 $E$ 为 $d$ 维实内积空间，$d >= 1$，$K subset.eq E$ 为正体积紧凸体，$b$ 为其重心，$v != 0$。则过 $b$ 且法向为 $v$ 的任一闭半空间截得的体积至少为
$ (d/(d+1))^d op("vol")(K) > e^(-1) op("vol")(K) . $
对远离重心的半空间，有由方向宽度控制的定量衰减；在 Minkowski 球邻域中也有相应的体积收缩界。
]

#proof[
沿 $v$ 方向作超平面截面，记截面体积函数为 $f(t)$。$d=1$ 时由重心定义直接得到结论；对 $d>=2$，Brunn–Minkowski 定理说明 $f$ 的 $1/(d-1)$ 次幂为凹函数。重心条件给出一阶矩位置，于是问题化为一维凹密度估计：较小子区间在重心一侧的质量比例至少为 $(d/(d+1))^d$，最坏情形由单纯形达到。远离重心的衰减则由截面凹性与方向宽度共同控制。
]

同一套度量语言还给出闭有界凸集超空间的完备性、凸包映射的非扩张性，以及 Rådström 支撑函数对非空有界集的等距描述。双描述对用有限射线族与有限不等式族表示尖多面锥，极射线由紧核的维数判定，增量割平面保持双描述性质；Fourier–Motzkin 消元在坐标投影下保持多面体与多面体并，约束 zonotope 的广义交有显式生成元公式。Chebyshev 中心在正定半范数下存在，并在本质严格凸时唯一；椭球恰由所有过内点的二维仿射截面为椭圆来刻画。Blaschke 滚动定理将紧凸体的局部 $lambda$-凸与全局 $lambda$-凸等同；Goodman–Pollack–Wenger 定理把高维超平面横截化为一致分离条件，并推出 Hadwiger 的平面线横截判据。离散方面，高斯夹逼对数凹密度的网格化、退火与量化 Metropolis 游走共同给出 Lovász–Vempala 型随机积分保证；Steiner 多项式与曲率路径的 John 位置全变差界则提供曲率路径的有限方向离散。

== 凸几何：照明、椭球与对偶

以下设 $E$ 为实赋范空间，并称具有非空内部的紧凸集为凸体。对 $x in partial K$ 与 $p in E$，若存在 $t>0$ 使
$ x + t(x - p) in op("int") K, $
则称 $p$ 从点光源照明 $x$。若 $P subset E without K$，且 $K$ 的每个边界点都被 $P$ 中某点照明，则称 $P$ 外照明 $K$；其最小基数记为点照明数 $N(K)$。另记 $C(K)$ 为用有限个内平移 $x_i + op("int") K$ 覆盖 $K$ 所需的最小个数。

#theorem[照明数与平移覆盖数][
设 $E$ 为非零实赋范空间，$K subset E$ 为凸体，$m in bb(N)$。则
$ N(K) <= m <=> C(K) <= m. $
因而 $N(K)$ 有限，且 $N(K) = C(K)$。
]

#proof[
关键是直线交会判据：$p in.not K$ 照明 $x in partial K$，当且仅当直线 $p x$ 在闭线段之外与 $op("int") K$ 相交。若 $K$ 被 $x_i + (1 - epsilon) K$ 覆盖，则由分离性可知，当 $R > 1 / epsilon$ 时，$R x_i in.not K$，且相应的 $R x_i$ 照明对应边界点；删去落入 $K$ 的点便得到外照明集，这给出覆盖数到照明数的定量桥梁。反向则由有限照明集沿边界作支撑方向的小扰动，并利用紧致性取得统一半径，从而化为内平移覆盖。
]

凸性也可由局部性质判定：若每点 $x in K$ 都有 $epsilon > 0$，使开球与 $K$ 的交为凸集，则称 $K$ 局部凸。

#theorem[Tietze 局部—整体凸性定理][
实赋范空间中每个闭、连通且局部凸的子集都是全局凸的。
]

#proof[
任取 $a,b in K$。由连通性可取由足够小的局部凸片段连成的有限链连接 $a$ 与 $b$。若凸集包含两线段 $[a,b]$ 与 $[b,c]$，则两段在 $b$ 附近的可缩性蕴含它也包含 $[a,c]$；逐次消去链的中间顶点，便得到 $[a,b] subset K$。故 $K$ 凸。
]

闭性或连通性均不可省略：实直线上的 $[0,1] union [2,3]$ 闭而局部凸，却不连通亦不凸；挖去原点的平面连通且局部凸，却既不闭也不凸。另一基本运算是闵可夫斯基减法
$ K minus.o L = \{ x | x + L subset K \}. $
它满足伽罗瓦伴随 $M subset K minus.o L <=> M + L subset K$；对非空紧凸 $K$ 与 $t in [0,1]$，有 $K minus.o t K = (1-t)K$。

#theorem[弦截积分][
设 $K$ 为有限维实内积空间中的非空紧凸集，$v != 0$，令 $u = norm(v)^(-1) v$。对 $z in op("span")(v)^perp$，记平行于 $u$ 的弦长为一维体积 $ell_z$。则
$ op("vol")(K minus.o s[-v,v]) = integral_(op("span")(v)^perp) max(ell_z - 2 s norm(v), 0) dif z. $
故 $s mapsto op("vol")(K minus.o s[-v,v])$ 在 $[0,infinity)$ 上非增且凸。
]

#proof[
用富比尼定理将 $K$ 分解为垂直于 $v$ 的平行弦。减去线段 $s[-v,v]$ 会把每条长为 $ell_z$ 的弦两端各截去 $s norm(v)$，长度不足者截为空集，于是被积函数为 $max(ell_z - 2s norm(v),0)$。该函数逐点关于 $s$ 非增且凸，积分保持这两个性质。
]

在完备实内积空间中，集合 $S$ 的单侧极定义为
$ S^circle.small = \{ y | forall x in S, thin lr(chevron.l x, y chevron.r) <= 1 \}. $

#theorem[单侧凸双极定理][
对 $E$ 中任意 $S$，
$ (S^circle.small)^circle.small = overline(op("conv")(lr(\{0\} union S))). $
因此，包含 $0$ 的闭凸集等于其双极。若 $K$ 为含 $0$ 于内部的凸体，则 $K^circle.small$ 仍是这样的凸体，极性反序且 $(K^circle.small)^circle.small = K$，并满足规范—支撑函数恒等式
$ gamma_(K^circle.small)(x) = H_K(x). $
对可正交投影的子空间 $H$，中心截面与正交投影互为极：$(K inter H)^circle.small_H = P_H(K^circle.small)$。
]

#proof[
双极包含由定义直接得到；反向包含由哈恩—巴拿赫分离定理推出。规范与支撑函数的等式来自极集定义中的逐点不等式。截面与投影的对偶则通过对 $H$ 中的线性泛函作正交延拓得到。
]

称单位球的仿射像为椭球。由最大体积原理可得 John 与 Löwner 椭球的唯一性。

#theorem[John 与 Löwner 椭球][
设 $E$ 为 $d$ 维实内积空间，$K subset E$ 为凸体。则 $K$ 有唯一的包含于 $K$ 的最大体积内接椭球 $J$，以及唯一的包含 $K$ 的最小体积外接椭球 $L$。存在仿射等价将 $J$ 化为闭单位球，并使
$ overline(B)(0,1) subset e(K) subset overline(B)(0,d), quad -(1/d) e(K) subset e(K). $
对偶地，将 $L$ 化为闭单位球后，有
$ overline(B)(0,d^(-1)) subset e(K) subset overline(B)(0,1). $
]

#proof[
经仿射规范化使单位球为最大内接椭球。最大性的一阶条件给出有限个接触点 $u_i$ 及正权 $lambda_i$，使 $sum_i lambda_i u_i = 0$ 且 $sum_i lambda_i u_i times.o u_i = "id"$。两边取迹即得外接半径不超过 $d$；对接触点作相应线性组合又给出 $-(1/d)K subset K$。取极体即得 Löwner 表述。
]

#corollary[Jung 外接球定理][
设 $A$ 为 $d$ 维实内积空间中的非空有界集，$R$ 为其外接半径，$D$ 为直径。则
$ 2(d+1) R^2 <= d D^2. $
等号成立当且仅当 $A$ 含有 $d+1$ 个两两距离为 $D$ 的点，它们构成正单纯形。
]

#proof[
唯一外接中心属于最远点接触集的凸包。由卡拉泰奥多里定理可化为至多 $d+1$ 个接触点，再对这些点比较外接半径与直径；等号迫使接触点两两达到直径并形成正单纯形。
]

例如，$n$ 维单位立方体的点照明数恰为 $2^n$。有限维组合几何中相应的计数结果由 Cover 定理给出：$bb{R}^n$ 中维数至多为 $d$ 的线性子空间最多交到
$ C(n,d) = 2 sum_(i=0)^(d-1) binom(n-1,i) quad (1 <= d <= n) $
个严格开象限。

== 凸几何中的星体、支撑函数与组合定理

设 $E$ 为实赋范空间。径向函数描述集合沿射线的延展，是研究星形体的基本工具。

#definition[星体][
设 $E$ 为实赋范空间。非空紧集 $L subset.eq E$ 称为星体，若它关于原点星形、$0 in op("int") L$，且径向函数
$ rho_L(u)=sup lr(\{ c >= 0 | c u in L \}) $
在单位球面 $S_E$ 上连续。
]

星体的单位球面径向函数唯一决定它；由 $u$ 到 $rho_L(u)u$ 的径向映射给出边界参数化，并把闭单位球径向同胚到 $L$。星体对交与线性等距像封闭，闭球是基本例子。

对非空紧凸体 $K$，定义支撑函数 $h_K(f)=sup_(x in K) f(x)$、支撑面 $F(K,f)=lr(\{ x in K | f(x)=h_K(f) \})$ 与方向宽度 $w_K(f)=h_K(f)+h_K(-f)$。支撑函数在 Minkowski 和下可加，支撑面是暴露面；在 Hausdorff 局部凸空间中，$K subset.eq L$ 当且仅当对所有 $f$ 有 $h_K(f)<=h_L(f)$。

#theorem[Rådström 等距嵌入][
设 $V$ 为实赋范空间，闭有界凸集族配 Hausdorff 距离。将 $A$ 送到 $h_A$ 在对偶闭单位球 $B_(V^*)$ 上的限制，得到到有界连续函数空间的等距嵌入，且
$ op("dist")(A,B)=sup_(norm(f)<=1) abs(h_A(f)-h_B(f)). $
若 $V$ 非平凡，也可限制到对偶单位球面。
]

#proof[
关键是用分离定理把 Hausdorff 距离转化为支撑函数差。若 $op("dist")(A,B)>lambda$，可取 $a in A$ 远离 $B$，并找到单位泛函 $f$ 使 $f(a)-h_B(f)>lambda$，于是支撑函数差超过 $lambda$；反向不等式由定义直接得到。包含关系的刻画由同一分离论证给出，从而 Minkowski 消去成立。
]

投影面积是支撑函数与体积之间的桥梁。对有限维实内积空间 $E$ 中内点非空的凸体 $K$，令
$ op("proj")_K(u)=norm(u) op("vol")_(d-1)(P_(u^perp)K), $
其中 $P_(u^perp)$ 是到 $u^perp$ 的正交投影。

#theorem[投影面积与 Cauchy 公式][
设 $K$ 为 $d$ 维实内积空间中内点非空的凸体。则 $op("proj")_K$ 连续、次可加，水平集 $lr(\{ u in E | op("proj")_K(u)<=1 \})$ 是凸体；并且
$ lim_(t -> 0^+) frac(op("vol")(K inter (t u + K)) - op("vol") K, t) = - op("proj")_K(u). $
该水平集称为 $K$ 的极投影体。
]

#proof[
由 Fubini 公式，沿 $u$ 平移时自重叠体积减少的速率等于边界在 $u^perp$ 上投影的面积；作一阶展开并除以 $t$，取右极限即得公式。正齐次性由定义得到，次可加性与水平集凸性由正交投影下的体积估计推出。
]

组合凸性给出另一类主定理。彩色 Carathéodory 定理与 colorful Helly 定理是归纳工具；中心点定理保证任一有限点族存在一点，使每个过该点的闭半空间至少包含总数的 $1/(d+1)$。

#theorem[Tverberg 划分定理][
设 $E$ 为 $d$ 维实向量空间，$r>=1$。任意不少于 $(r-1)(d+1)+1$ 个点可按 $r$ 个非空部分划分，使各部分的凸包有公共交点。
]

#proof[
先取极小反例并删去线性相关点。用彩色 Carathéodory 定理从公共交点提取极小彩虹单形，沿其面移动可分离出一个保持交非空的 $r-1$ 划分；再对维数与点数归纳，把分离出的部分与余下部分合并即得结论。
]

带状多面体由向量组 $z_1,dots.h,z_m$ 生成：
$ cal(Z)=lr(\{ sum_(j=1)^m c_j z_j | 0<=c_j<=1 \}). $

#theorem[带状多面体体积公式][
在 $bb(R)^n$ 中，
$ op("vol")_n(cal(Z))=sum_e abs(det(z_(e(1)),...,z_(e(n)))), $
其中 $e$ 取遍从 $\{1,dots.h,n\}$ 到 $\{1,dots.h,m\}$ 的保序单射。特别地，$m<n$ 时体积为零，$m=n$ 时化为平行多面体体积。
]

该公式由逐次加入线段时体积增量为各 $n$ 阶子式绝对值之和归纳得到。多面体的极面格反同构还给出正则多面体的极性对偶。

最后，Steiner 点给出凸体族的自然选择。对凸体 $K$，令 $sigma_K(y)=sup_(x in K) chevron.l y, x chevron.r$，并定义
$ op("St")(K)=frac(1,op("vol")(B(0,1))) integral_(B(0,1)) ∇ sigma_K(y) dif y. $

#theorem[Steiner 点的 Lipschitz 选择][
设 $E$ 为 $d$ 维实内积空间。对凸体 $K$，有 $op("St")(K) in K$，且 $K$ 到 $op("St")(K)$ 在 Hausdorff 距离下是 $d$-Lipschitz。因此若 $F$ 是从某空间到凸体族的 $L$-Lipschitz 映射，则 $x$ 到 $op("St")(F(x))$ 是 $d L$-Lipschitz 选择，并落在 $F(x)$ 中。
]

Steiner 点还满足 Minkowski 可加性、平移等变性、非负缩放等变性，并在中心对称时消失。记 $A^*$ 为含原点凸体 $A$ 的极体，$b(A^*)$ 为其重心，则对 $F_A(v)=abs((v+A)^*)$，Santaló 第一变分公式为
$ D F_A(0)(w)=-(d+1)abs(A^*) chevron.l b(A^*), w chevron.r, $
它直接来自射影极变换的雅可比 $(1+chevron.l v,z chevron.r)^(-(d+1))$。此外，体积与直径的定量 Helly 定理、弱 $epsilon$-网、单纯形覆盖数估计、Tsintsifas 扇区比不等式，以及有理多面体的 Kuhn 三角剖分与三角棱柱的四面体剖分，把上述凸性工具推进到具有显式界或有限剖分的定量形式。

== 覆盖数、Busemann 截面与锥内在体积

设 $A subset bb(R)^n$ 为有界集且 $op("diam") A > 0$。若 $A$ 被 $k$ 个有界子集覆盖，且每个子集的直径严格小于 $op("diam") A$，则称 $A$ 有大小为 $k$ 的 Borsuk 覆盖；若这些子集还两两不交且并集为 $A$，则称为 Borsuk 划分。对有界集，两种存在性等价。全体使每个正直径有界集都有大小为 $k$ 的 Borsuk 划分的 $k$ 之下确界记为 $b_n$。类似地，若 $A$ 可由闭球 $B(c_i,r_i)$ 覆盖，其中 $0 <= r_i$ 且 $2r_i < 1$，则称 $A$ 有严格单位球覆盖；对直径 $1$ 的有界集取相应最小覆盖数的上确界，得到 Grünbaum 数 $g_n$。这两个数都可通过紧集与球覆盖作约化，并可由相应容许集的下确界、上确界刻画。

#theorem[Borsuk 数与 Grünbaum 数][
对每个 $n$，$b_n <= g_n$。若 $n >= 1$，则 $n+1 <= b_n$；而 $b_0 = g_0 = 0$。
]
#proof[
严格单位球覆盖中的每个球直径小于 $1$，故给出直径更小的覆盖，从而 $b_n <= g_n$。正则 $n$-单形的顶点两两等距，任何直径更小的部分至多含一个顶点，故至少需要 $n+1$ 部分。
]

在 $n$ 维实内积空间 $E$ 中，中心超平面截面体积定义为
$ V_K(x) = op("vol")(K inter (bb(R) x)^perp). $
它只依赖直线 $bb(R)x$，在正交变换与取负下不变；当 $K$ 为中心对称凸体时，$V_K(x)$ 在所有非零方向上具有一致的有限正上下界。中心截面在平行截面中体积最大。

#theorem[中心截面最大性][
设 $K$ 为中心对称凸体，$x != 0$，则对任意 $t in bb(R)$，
$ cal(H)^(n-1) lr(\{ z in K | chevron.l x, z chevron.r = t \}) <= V_K(x). $
]
#proof[
对由 $x$ 所截的平行截面应用 Brunn--Minkowski 截面不等式，并在对称点 $t=0$ 处取等号，即得结论。
]

对闭凸尖锥 $K$，记其严格对偶锥为 $op("int") K^*$。在有限维中，$b in op("int") K^*$ 当且仅当对每个非零 $x in K$ 有 $chevron.l b, x chevron.r > 0$。令
$ K_b = lr(\{ x in K | chevron.l b, x chevron.r = 1 \}), quad K_(<=)(b) = lr(\{ x in K | chevron.l b, x chevron.r <= 1 \}), $
并定义截面体积 $V_K(b)=cal(H)^(n-1)(K_b)$。若 $b$ 属于严格对偶锥，则 $K_b$ 与截锥 $K_(<=)(b)$ 均紧。记 $c_K(b)$ 为 $K_b$ 关于该测度的质心。

#theorem[锥体积与 Wetterling 公式][
设 $K$ 为 $E$ 中带内点的闭凸尖锥，$n=op("dim")E$，$b in op("int") K^*$。则
$ op("vol") lr(K_(<=)(b)) = frac(1, n norm(b)) V_K(b), $
且 $V_K$ 在 $b_0 in op("int") K^*$ 处的导数为
$ D V_K(b_0)(h) = V_K(b_0) chevron.l norm(b_0)^(-2) b_0 - n c_K(b_0), h chevron.r. $
此外，截锥体积在 $op("int") K^*$ 上严格凸；对每个半径 $r>0$，在球面 $r S^(n-1) inter op("int") K^*$ 上存在唯一的最小体积截面。
]
#proof[
由固定基点的参数积分公式对 $b$ 求导，再用锥体积公式换回截面体积，即得导数公式。严格凸性与球面上的极小点由该一阶条件及质心条件推出。
]

对中心对称凸体 $K$，定义
$ norm(x)_(I K) = frac(norm(x), V_K(x)) quad (x != 0), $
并在原点处令其为 $0$。Busemann 相交体定理断言该函数满足三角不等式，且集合 $I K = \{x in E | \|x\|_{I K} <= 1\}$ 仍为中心对称凸体。

#theorem[Busemann 相交体定理][
设 $K$ 为中心对称凸体。则上述函数满足三角不等式，且
$ I K = lr(\{ x in E | norm(x)_(I K) <= 1 \}) $
仍为中心对称凸体。
]
#proof[
对由 $x,y$ 张成的二维平面应用 Brunn--Minkowski 截面不等式，可得 $norm(x+y)_(I K) <= norm(x)_(I K)+norm(y)_(I K)$；单位球的凸性遂给出相交体的凸性。
]

在二维与三维，单位圆盘和单位球的中心截面分别为长度 $2$ 与面积 $pi$，故相应相交体为半径 $2$ 与 $pi$ 的球。凸性条件不能省略：由两条轴对齐长条组成的中心对称星体在标准基向量处有 $1 > 1/4+1/4$，严格违反三角不等式。

更一般地，对中心对称凸体 $B$ 与子空间 $V$，可定义 Busemann 函数 $sigma_B(V)$ 为 $V$ 中单位球体积与 $B inter V$ 的 $V$-体积之比；其方向形式为 $sigma_B(v)=gamma_B(v)/\|v\|$，其中 $gamma_B$ 是 Minkowski 泛函。最高维密度在可逆线性变换下按行列式因子缩放，并给出 Busemann--Hausdorff 体积密度。平面上的 Busemann 正弦函数对称、在可逆线性变换下不变，并满足正弦定理；面积归一化的等周体保持中心对称凸性，单位圆盘为不动点。中心对称的 John/Löwner 椭球定理则保证最大内接与最小外接椭球的存在。

若凸体的内支撑函数光滑且严格凸、原点在其内部，则极体也具有同样性质；边界由支撑函数梯度参数化，极 Gauss 方向互逆，高斯曲率在对应法向满足极对偶恒等式。另一方面，有限生成尖锥的各面相对内部两两不交，并给出全空间关于面及其法锥的 Moreau 正交分解。锥的 Hausdorff 距离由与单位球之交的 Hausdorff 距离定义；在该度量下极运算连续、有限生成锥稠密，且任一有界序列都有收敛子列。

#theorem[锥内在体积与 Master Steiner 公式][
设 $C$ 是 $E$ 中的闭凸尖锥，$n=op("dim")E$，其极锥记为 $C^*$，$Pi_C$ 为度量投影，并以 $bb(E)$ 记期望。存在唯一的非负数组 $v_0(C)$ 到 $v_n(C)$，使得对每个有界可测函数 $f$ 有
$ bb(E) f(norm(Pi_C g)^2, norm(Pi_(C^*) g)^2) = sum_(k=0)^n v_k(C) bb(E) f(X_k, X'_(n-k)), $
其中 $g$ 为标准高斯向量，$X_k$ 与 $X'_(n-k)$ 独立并分别服从自由度为 $k$ 与 $n-k$ 的卡方分布。称 $v_k(C)$ 为锥内在体积。它们非负、和为 $1$、在正交变换下不变、随锥 Hausdorff 距离连续，并满足极对偶 $v_k(C^*)=v_(n-k)(C)$ 与直积下的卷积规则；在有限生成锥上它吻合多面的定义。特别地，非负象限满足 $v_k(bb(R)_+^n)=binom(n,k) 2^(-n)$。
]
#proof[
将高斯向量按 $C$ 与 $C^*$ 的正交投影分解，比较所得二元测度的拉普拉斯变换；卡方混合的拉普拉斯变换唯一性确定权重。极对偶与乘积规则由投影互换及卷积直接得到。
]

== 凸体的常宽、对偶曲率与平面离散极值

#definition[内切半径与局部 Hausdorff 收敛][
设 $Omega subset.eq E$。其内切半径 $r(Omega)$ 是满足 $B(x,r) subset.eq Omega$ 的 $x in Omega$、$r>0$ 的半径上确界，外接半径 $R(Omega)$ 是包含 $Omega$ 的闭球半径下确界，离心率 $e=R/r$。称 $K_n$ 局部 Hausdorff 收敛到 $H$，若对每个与 $H$ 相交的开球 $B(x,r)$，有
$ op("dist")_H(K_n inter B(x,r), H inter B(x,r)) -> 0. $
]

在有限维非平凡空间中，非空有界开集的内切球可达；直径与离心率受控时可作伸缩平移夹逼。局部 Hausdorff 收敛对取闭包稳定，并对算子范数收敛于恒等的线性等距稳定；有界振荡凸函数在缩小球上具受控 Lipschitz 常数。凸集的线空间由互为相反的退缩方向组成；若 $L$ 为线空间，$S_K=K inter L^perp$，则 $K$ 与相对内部都按 $S_K$ 和 $L$ 作正交分解。非空无界闭凸集有非零退缩方向；Soltan 引理给出尖闭凸锥与其对偶锥内部的共同方向。

称凸体 $K$ 常宽 $w$，若各方向宽度均为 $w$。此时 $x in K$ 当且仅当 $op("dist")(x,y)<=w$ 对所有 $y in K$ 成立，故 $K=inter.big_(y in K) overline(B)(y,w)$；若 $K subset.eq overline(B)(c,R)$，则 $overline(B)(c,w-R) subset.eq K$，且 $R<w$ 时 $c in op("int")(K)$。

#theorem[常宽补全与平衡接触][
设 $K$ 是 $n$ 维非平凡实内积空间中直径为 $w$ 的凸体。则 $K$ 含于常宽 $w$ 的凸体中；常宽凸体的最优外接半径可遍取
$ [w/2, sqrt(frac(n,2(n+1))) w]. $
其最优外接球接触可取为至多 $n+1$ 个点的仿射无关平衡配置；当 $n(1-2R^2/w^2)<1$ 时必须取满 $n+1$ 点。
]

#definition[Heilbronn 极值面积][
对平面有限点集 $P$，令 $Delta_k(P)$ 为其 $k$ 元子集凸包面积的最小值（$k=0$ 或 $k>|P|$ 时为 $0$）。对凸集 $C$，令
$ Delta_k(C,n)=sup_(Q subset.eq C, abs(Q)=n) Delta_k(Q). $
以 $Delta_k$、$Delta_k'$、$Delta_k''$ 分别表示 $C$ 取单位正方形、单位面积矩形、任意单位面积凸集时的值。
]

这些极值关于 $n$ 不增，按面积因子伸缩，且 $Delta_k<=Delta_k'<=Delta_k''$。非共线格点集 $S subset.eq bb(Z)^2$ 的凸包面积至少为 $(|S|-2)/2$，共线集面积为零；$alpha$ 列格点中若 $k<=alpha$ 可得 $k$ 个共线点。平面中有界可测集可被过任一点的直线等分面积，单位面积凸集也可被平行凸带等分为任意多份。有限点集处于凸位置，指每点均不在其余点凸包内；删除至多 $epsilon|P|$ 点可达到时称 $epsilon$-接近，等价于最大凸位置子集至少有 $(1-epsilon)|P|$ 点。

#theorem[网格下界与条件上界][
在 $[0,d] times [0,d^{-1}]$ 中取 $alpha$ 列、$k-1$ 行点阵。若 $2<=alpha<=k-1$，则任一 $k$ 元子集的凸包面积至少 $1/(2(alpha-1))$，从而
$ Delta_k'(alpha(k-1)) >= frac(1,2(alpha-1)), $
对 $Delta_k''$ 亦成立。若 $k<=alpha$，同一网格含 $k$ 个共线点。九点型上界假设给出 $Delta_4'(n)=O(1/n)$；若网格最优性对所有 $k$ 成立，则 $Delta_k'(n)=k/(2n)+O(n^(-2))$。
]

边式 $n$-细分由色方案 $chi:\{1,...,d\}->\{1,...,n\}$ 参数化，共得 $n^d$ 个闭子单纯形；它们覆盖原单纯形、内部两两不交，且体积均为原体积的 $n^{-d}$，顶点总数为 $binom(n+d,d)$。

#definition[对偶混合体积与 Wulff 形][
设 $E$ 为 $n$ 维实内积空间，$S_E$ 为单位球面，$rho_K$ 为径向函数。对 $q in bb(R)$，令
$ tilde(V)_q(K,Q)=frac(1,n) integral_(S_E) rho_K(u)^q rho_Q(u)^(n-q) dif sigma(u). $
对 $f:S_E->bb(R)$，其 Wulff 形为
$ [f]=inter.big_(u in S_E) lr(\{ x in E | lr(chevron.l x,u chevron.r)<=f(u) \}). $
当 $0 in op("int")(K)$ 时，径向 Gauss 映射 $alpha_K(u)$ 给出 $rho_K(u)u$ 处的外单位法向；对偶曲率测度 $tilde(C)_q(K,Q;dot)$ 是球面测度沿 $alpha_K$ 的推前并加权 $rho_K^q rho_Q^(n-q)/n$，$L_p$ 对偶曲率测度再乘 $h_K^(-p)$。
]

对偶混合体积非负、正交不变，沿第一变量按 $c^q$ 伸缩，满足 $tilde(V)_q(K,K)=op("vol")(K)$、$tilde(V)_0(K,Q)=op("vol")(Q)$，对星体严格正。Wulff 形对 $f$ 单调，连续正函数生成含原点的凸体，且 $[h_K]=K$ 恢复非空紧凸集。对偶混合熵满足对数平移公式，左伸缩 $c K$ 时增加 $log c dot op("vol")(Q)$。

#theorem[对偶曲率测度的变分与弱连续性][
设 $K$ 含原点于内部，$Q$ 为星体，$f$ 连续，$K_t=[h_K+t f]$。则
$ lim_(t->0) frac(tilde(V)_q(K_t,Q)-tilde(V)_q(K,Q),t)
= q integral_(S_E) frac(f(v),h_K(v)) dif tilde(C)_q(K,Q;v), $
对偶混合熵亦有相应公式。若 $K_m -> K$ 按 Hausdorff 度量收敛，则 $tilde(C)_q(K_m,Q;dot)$ 与 $tilde(C)_(p,q)(K_m,Q;dot)$ 分别弱收敛到极限测度。此外 $L_p$ 表面积、积分曲率与对偶曲率测度分别按 $c^(n-p)$、$c^p$、$c^q$ 伸缩。
]

== 格点变换、离散均值不等式与 $L_p$ 凸几何

#definition[半开单纯锥][设 $v_1, dots, v_k in bb(Z)^d$ 线性无关，$a in bb(R)^d$，并给定 $epsilon_j in \{0,1\}$。集合
$ C = lr(\{ a + sum_(j=1)^k lambda_j v_j | forall j, epsilon_j = 1 => lambda_j > 0 and epsilon_j = 0 => lambda_j >= 0 \}) $
称为以 $a$ 为顶点、$v_j$ 为射线生成元的半开单纯锥。将 $lambda_j$ 分别限制在 $(0,1]$ 或 $[0,1)$ 中，所得集合称为基本平行体 $Pi(C)$。记 $C_Z=C inter bb(Z)^d$，$Pi(C)_Z=Pi(C) inter bb(Z)^d$。当 $k=d$ 且生成矩阵行列式绝对值为 $1$ 时，称 $C$ 为单模锥。]

#theorem[基本镶嵌与有理生成函数][设 $C$ 为半开单纯锥。映射 $p + sum_j n_j v_j$ 给出双射
$ C_Z ≃ Pi(C)_Z times bb(N)^k, $
且 $Pi(C)_Z$ 有限；对任意 $P subset Pi(C)_Z$，由 $P$ 平移所得的格点集也与之同理双射。由此，若 $Phi(S)=sum_(m in S) w(m) z^(deg(m))$ 是带分次 $deg:bb(Z)^d -> bb(N)^r$ 和权 $w$ 的整数点级数，且各射线步长次数 $e_j=deg(v_j)$ 非零，则乘以 $product_j (1-w_j z^(e_j))$ 后，$Phi(C_Z)$ 化为 $Pi(C)_Z$ 上的有限和；限制于子集 $P$ 时右端取 $P$。若各 $v_j$ 的第 $i$ 坐标为偶数，则只保留第 $i$ 坐标为偶数的格点作同样筛选。]

#proof[由线性无关性，$C$ 中每点有唯一实坐标 $lambda_j$。按开闭条件选取整数部分 $n_j in bb(N)$ 与小数部分，使剩余部分落在基本平行体中，即得镶嵌双射。基本平行体有界，故其中格点有限；沿各射线平移求和得到几何级数，约去分母便得有理恒等式。]

在 $bb(R)^n$ 中记 $G_n(A)=abs(A inter bb(Z)^n)$，并称 $C_n=(-1,1)^n$ 为开对称单位立方体。若 $f$ 定义在 $K subset bb(R)^n$ 上，以 $tilde(f)$ 表示其向 $K$ 外取零的延拓，定义菱形包络
$ f^diamond(x) = op("sup")_(u in C_n) tilde(f)(x+u). $
其非零区域包含于 $K+C_n$。

#theorem[离散 Brunn–Minkowski 与 Berwald 不等式][设 $n >= 1$，$K,L subset bb(R)^n$ 非空有界，$0 < lambda < 1$。则
$ (1-lambda) G_n(K)^(1/n) + lambda G_n(L)^(1/n) <= G_n((1-lambda)K+lambda L+C_n)^(1/n). $
同一不等式对端点和有限族凸组合成立。进一步，若 $K$ 为含原点的凸有界集，$f$ 为 $K$ 上非负凹函数，则 $f$ 的离散矩受菱形包络的格点矩控制，此即离散 Berwald 不等式。]

#proof[将 $K$ 与 $L$ 的格点各自分解为整数部分和 $C_n$ 中的小数部分，把两份小数部分的加权组合与 $C_n$ 中的平移配对，得到右侧格点集的注入；有限族情形迭代应用即可。Berwald 不等式对凹函数的超水平集应用前式，并用菱形包络把连续切片上界换成相邻格点的上确界。]

转向实内积空间 $E$ 中的凸体。内支撑函数为 $h_K(u)=op("sup")_(x in K) chevron.l x, u chevron.r$。对 $1 <= p <= infinity$，令 $h_p(u)=op("max")(h_K(u),h_L(u))$（$p=infinity$）或 $(h_K(u)^p+h_L(u)^p)^(1/p)$（有限 $p$），并定义
$ K +_p L = \{ x in E | forall u in E, chevron.l x, u chevron.r <= h_p(u) \}. $
当 $p=1$ 时这就是通常的 Minkowski 和，$p=infinity$ 时为凸包；$1<p<infinity$ 时可用共轭指数作切片刻画。对含原点于内部的凸体 $K$，其 $L_p$ 投影体 $Pi_p K$ 由边界法向积分所定义的支撑函数确定，相应的 $L_p$ 表面积测度满足 $S_p(K,u)=h_K(u)^(1-p) S_1(K,u)$。

#theorem[$L_p$ 投影体与表面积测度][设 $K,L$ 为含原点的凸体，$1<=p<=infinity$。则 $K+_p L$ 的支撑函数为 $h_p$，且 $L_p$ 投影体满足 $h_{Pi_p K}(u)$ 等于边界法向的 $L_p$ 积分；$p=1$ 时该值化为超平面投影面积。体积变分给出上述 $S_p$ 与 $S_1$ 的关系及
$ frac(1, op("dim") E) integral_(S_E) h_K(u)^p dif S_p(K,u) = op("vol")(K). $
对多面体，投影支撑函数是各面贡献之和；特别在 $B_infinity^n=[-1,1]^n$ 上有 $h_{Pi_p B_infinity^n}^p(a)=2^(n-1) sum_(i=1)^n abs(a_i)^p$，而 $B_1^n$ 与中心正则单形则给出相应的对称和公式。]

#proof[切片刻画由共轭指数的极值性质得到，$p=1$ 与 $p=infinity$ 为极限情形。对边界法向求和得 $S_p$ 的 Radon–Nikodym 密度，代入支撑函数即得体积恒等式；多面体情形只需将边界积分分解为各面之和。]

对正定矩阵 $A$ 及中心 $c$，令 $norm_A(z)^2=z^T A z$，并定义闭 Mahalanobis 球 $B_A(c,r)=\{x | norm_A(x-c)<=r\}$。

#theorem[Mahalanobis 椭球][设 $A$ 正定，$r>=0$。则 $B_A(c,r)$ 为闭凸集；$r>0$ 时它是仿射椭球，且
$ op("vol") B_A(c,r) = frac(r^m, sqrt(op("det") A)) op("vol") B_2^m. $
若 $A=H H^T$，则 $norm_A(z)=norm(H^T z)_2$，且 $\{ (r,x) | r>=0, x in B_A(c,r) \}$ 为凸锥。]

#proof[由分解 $A=H H^T$ 作线性白化，$B_A(c,r)$ 变为以 $c$ 为中心、半径 $r$ 的欧氏球；线性变换的体积缩放因子为 $abs(op("det") H)^(-1)=sqrt(op("det") A)^(-1)$。凸性由 Mahalanobis 范数的三角不等式得到，截锥的凸性则由该范数的正齐次性直接推出。]

最后，在波兰概率空间上可定义测度网络：强同构由保测双射给出，弱同构由共同概率空间上的保测映射给出，Monge $p$-距离则是所有保测映射所诱导图测度的 $L^p$ 距离之下确界。

== 混合体积与亚历山德罗夫–芬切尔理论

设 $W$ 为 $m$ 维实向量空间，$T_1,dots.h,T_m$ 为其自同态。混合判别式由极化公式定义。

#definition[混合判别式][
对 $W$ 上的自同态 $T_1,dots.h,T_m$，定义
$ D(T_1,dots.h,T_m)=frac(1,m!) sum_(I subset.eq lr(\{1,dots.h,m\})) (-1)^(m-abs(I)) det(lr(sum_(i in I) T_i)). $
]

该式关于各变量对称且多重线性，并在相似变换下不变；当各 $T_i$ 为半正定自伴算子时 $D>=0$，当它们严格正定时 $D>0$。由 $D$ 可定义初等对称函数 $sigma_k(T)$ 及牛顿张量 $S_0(T)=0$、$S_(k+1)(T)=sigma_k(T)I-T S_k(T)$；它们满足凯莱–哈密顿消失、余子式恒等式和正定锥性，在特征基下由特征值的初等对称和给出。对实对称矩阵，固定半正定 $P$ 所得二次型 $D(X,Y,P)$ 为亚历山德罗夫–芬切尔双曲型；$P$ 严格正定时其正惯性指数为 $1$，并给出反向柯西–施瓦茨不等式。

凸体的闵可夫斯基混合体积是上述极化的几何对应物。

#definition[混合体积][
对 $bb(R)^n$ 中的凸体 $K_1,dots.h,K_n$，定义
$ V(K_1,dots.h,K_n)=frac(1,n!) sum_(I subset.eq lr(\{1,dots.h,n\})) (-1)^(n-abs(I)) op("vol")_n(lr(sum_(i in I) K_i)). $
]

它关于各槽对称、独立平移不变、逐槽多重线性且非负；$V(K,dots.h,K)=abs(K)$。混合面积测度 $S(C_1,dots.h,C_(n-1))$ 由
$ V(K,C_1,dots.h,C_(n-1))=frac(1,n) integral_(S^(n-1)) h_K dif S $
唯一确定，其重心为零，且随各 $C_i$ 的豪斯多夫收敛而弱收敛。

#theorem[闵可夫斯基多项式定理][
设 $K_r$ 为 $bb(R)^n$ 中的凸体，$t_r >= 0$。则
$ op("vol")_n(lr(sum_(r=1)^m t_r K_r)) = sum_(j_1 + dots + j_m = n) frac(n!, j_1! dots j_m!) t_1^(j_1) dots t_m^(j_m) V(K_1[j_1],dots.h,K_m[j_m]), $
其中 $K[j]$ 表示该槽重复 $j$ 次。
]

特别地，二体展开给出 $sum_(k=0)^n binom(n,k) a^k b^(n-k) V(K[k],L[n-k])$。

#theorem[亚历山德罗夫–芬切尔不等式][
设 $n >= 2$，$K,L$ 为 $bb(R)^n$ 中的凸体，$A_1,dots.h,A_(n-2)$ 亦为凸体。则
$ V(K,K,A_1,dots.h,A_(n-2)) V(L,L,A_1,dots.h,A_(n-2)) <= V(K,L,A_1,dots.h,A_(n-2))^2. $
]

#proof[
关键想法是用同一组合型的简单多面体同时逼近各凸体。固定其余槽后，多面体混合体积在实现锥上给出对称双线性型；该型为亚历山德罗夫–芬切尔双曲型且正惯性指数为 $1$，故满足反向柯西–施瓦茨不等式。再由混合体积的豪斯多夫连续性取极限即得一般凸体情形。
]

令 $B$ 为单位球，定义拟测度积分 $W_k(K)=V(K[n-k],B[k])$，混合拟测度积分 $W_k(K,L)=V(K[n-k-1],L,B[k])$，并令本征体积
$ V_i(K)=frac(binom(n,i), kappa_(n-i)) W_(n-i)(K), $
其中 $kappa_r$ 为 $r$ 维单位球体积。

#corollary[广义闵可夫斯基不等式与布伦–闵可夫斯基不等式][
对 $2 <= i <= n$ 及凸体 $K,L$，
$ W_(n-i)(K)^(i-1) W_(n-i)(L) <= W_(n-i)(K,L)^i. $
若 $K,L$ 有非空内部，等号成立当且仅当二者正位似。又对 $0<t<1$，
$ W_(n-i)(t K + (1-t) L) >= W_(n-i)(K)^t W_(n-i)(L)^(1-t), $
相应不等式对本征体积 $V_i$ 也成立。
]

超平面的柯西投影公式及球面余弦变换的单射性进一步把投影面积与面积测度联系起来。

#example[平面混合面积][
在平面中，$A(K,L)=frac(1,2)(abs(K+L)-abs(K)-abs(L))$ 是混合面积，且 $A(K,K)=abs(K)$。若 $D_r$ 为半径 $r$ 的圆盘，$P(K)$ 为周长，则 $A(D_r,K)=frac(r,2)P(K)$，并且施泰纳平行体公式为
$ abs(K+t B)=abs(K)+t P(K)+pi t^2, quad t >= 0. $
对 $D_r$ 有 $A(D_r,D_r)=pi r^2$、$P(D_r)=2pi r$。
]

== 光滑凸体的混合体积与球面曲率不等式

设 $E$ 为有限维实内积空间。对非空紧凸体 $K subset E$，其内支撑函数为
$ h_K(v) = max_(y in K) chevron.l y, v chevron.r . $
它正一次齐次且次可加，并由
$ K = lr(\{ y in E | forall v, chevron.l y, v chevron.r <= h_K(v) \}) $
恢复。若 $h_K$ 在 $E without \{0\}$ 上为 $C^2$，且其切向 Hessian $H_K(u)$ 在 $u^perp$ 上正定，则称 $K$ 为 $C^2_+$ 凸体。切向 Hessian 是普通 Hessian 在 $u^perp$ 上的限制；欧拉恒等式 $chevron.l nabla h_K(u), u chevron.r = h_K(u)$ 表明 Hessian 消去径向。此类凸体在欧氏空间的 Hausdorff 度量下稠密。

#definition[支撑函数与 $C^2_+$ 凸体][
对紧凸体 $K$，上述 $h_K$ 称为内支撑函数；正一次齐次、次可加且在去原点处 $C^2$、切向 Hessian 正定的凸体称为 $C^2_+$ 凸体。支撑函数及其切向 Hessian 决定了凸体的局部曲率结构。
]

对 $bb(R)^n$ 中的紧凸体 $K_1,dots,K_n$，混合体积 $V(K_1,dots,K_n)$ 是 $n$ 维体积在 Minkowski 和下的极化：
$ V(K_1,dots,K_n) = 1/(n!) sum_(I subset.eq \{1,dots,n\}) (-1)^(n-|I|) op("vol")(sum_(i in I) K_i), $
其中空和取 $\{0\}$。它关于各变量多线性、对称，并在各变量独立平移下不变。

#theorem[球面混合判别式公式][
设 $1 <= n$，$K_1,dots,K_n subset bb(R)^n$ 为 $C^2_+$ 凸体。记 $D(H_(K_2)(u),dots,H_(K_n)(u))$ 为 $(n-1)$ 个切向 Hessian 的混合判别式，$sigma$ 为单位球面测度，则
$ V(K_1,dots,K_n) = 1/n integral_(S^(n-1)) h_(K_1)(u) D(H_(K_2)(u),dots,H_(K_n)(u)) dif sigma(u). $
若除第一个因子外其余为 $C^2_+$ 凸体，则第一个因子可为任意凸体而公式仍成立；由对称性，非光滑槽位可置于任一位置。
]

#proof[
关键想法是把体积的极化展开与支撑函数的二次微分恒等式结合，再在球面上分部积分。对全为 $C^2_+$ 的情形，逐项积分即得所述混合判别式；对含非光滑因子的情形，先用 $C^2_+$ 凸体的 Hausdorff 稠密性和混合体积的联合连续性取极限，再固定非光滑槽位的支撑函数。球面调和函数的正一次齐次延拓给出该公式的一个特征值特例：混合判别式的迹化为相应的特征值乘以函数值。
]

#definition[混合表面积测度][
对 $bb(R)^(n+1)$ 中的 $n$ 元组 $K_0,dots,K_(n-1)$，存在唯一有限 Borel 测度 $S(K_0,dots,K_(n-1); u)$ 于单位球面 $S^n$，使得对每个凸体 $L$，
$ V(L,K_0,dots,K_(n-1)) = 1/(n+1) integral_(S^n) h_L(u) dif S(K_0,dots,K_(n-1); u). $
此测度关于 $n$ 个变量对称、在独立平移下不变、与正交变换等变，并对每个槽位正齐次且可加。其唯一性由支撑函数差在球面连续函数空间中的一致稠密性推出。
]

#theorem[多面体的原子表示][
若 $M_0,dots,M_(n-1)$ 为多面体，则 $S(M_0,dots,M_(n-1))$ 是有限原子测度。事实上存在有限单位向量集 $U$，使
$ S(M_0,dots,M_(n-1)) = sum_(u in U) V_n(F_u(M_0),dots,F_u(M_(n-1))) delta_u, $
其中 $F_u(M_i)$ 是 $M_i$ 在方向 $u$ 的支撑面，$V_n$ 为 $n$ 维混合体积。其拓扑支撑恰为这些支撑面混合体积严格为正的单位方向。
]

#proof[
多面体的支撑函数是有限个线性函数的最大值，球面被相应的法锥区域分割。逐块积分即得原子表示；单点质量正好等于该方向各支撑面的 $n$ 维混合体积，故拓扑支撑由混合体积的正性刻画。
]

最后给出加权曲率 Poincaré 不等式。设 $1 <= d$、$1 <= k <= d$，$K subset bb(R)^(d+1)$ 为含原点于内部的 $C^2_+$ 凸体。记 $sigma_k$ 为第 $k$ 个曲率测度密度，记 $S_k(A[h_K])$ 为曲率矩阵 $A[h_K] = nabla^2_(S^d) h_K + h_K I$ 的 Newton 张量。

#theorem[加权曲率 Poincaré 不等式][
对任意 $C^2$ 函数 $f:S^d-> bb(R)$，测度 $h_K sigma_k dif sigma$ 下的加权方差由 $S_k(A[h_K])$ 加权的梯度能量控制；当 $f$ 的加权均值为零时得到尖锐的零均值形式。等号成立当且仅当存在 $v in bb(R)^(d+1)$，使
$ f(u) = (chevron.l u, v chevron.r)/(h_K(u)) $
对所有 $u in S^d$ 成立。特别取 $K$ 为单位球、$k=d$，得到球面 Poincaré 不等式
$ d integral_(S^d) f^2 dif sigma <= integral_(S^d) norm(nabla_(S^d) f)^2 dif sigma $
（零球面均值情形），其等号当且仅当 $f(u)=chevron.l u, v chevron.r$；对一般函数则在右端加入常数平移。
]

#proof[
关键是在球面上对 $f^2 h_K$ 作两次分部积分，并用平方支撑的 Newton 张量恒等式消去三阶导数。所得二次型由 $C^2_+$ 条件正定，从而给出不等式；其核由切向梯度恰好等于某个线性函数与 $h_K$ 的商刻画，因而得到所述等号条件。将 $K$ 取为单位球并令 $k=d$，即退化为球面情形。
]

== 平行多面体与 Venkov–McMullen 刻画

设 $E$ 为有限维实内积空间。若紧凸集 $P subset E$ 具有非空内点，且存在可数集 $T subset E$ 使
$ union.big_(t in T) (t + P) = E, quad op("int")(t + P) inter op("int")(s + P) = emptyset quad (t != s), $
则称 $(P,T)$ 为平移平铺。

#definition[带与平行多面体][
满维多面体中余维为 $2$ 的非空面 $G$ 称为子面；记 $V_G$ 为 $G-G$ 张成的方向子空间。当各面中心对称时，过 $G$ 的带由一切满足 $V_G subset V_F$ 的面 $F$ 组成，它也可由沿中心对称面反复反射相对子面而生成。若中心对称多面体 $P$ 的每个面均中心对称，且每个子面的带恰含 $4$ 或 $6$ 个面，则称 $P$ 为平行多面体。
]

#lemma[平移平铺的必要条件][
若 $(P,T)$ 是上述平移平铺，则 $P$ 必为多面体、中心对称，且每个面均中心对称；其每个子面的带均恰含 $4$ 或 $6$ 个面。
]

#theorem[Venkov–McMullen 刻画][
设 $P subset E$ 为具有非空内点的紧凸集。以下条件等价：

(1) $P$ 可由某个可数平移族铺满 $E$；

(2) $P$ 是平行多面体；

(3) $P$ 可沿某个离散满秩的 $bb(Z)$-格面对面地平铺 $E$。

更具体地，若 $P$ 的中心对称中心为原点，则可取该格为由各面中心 $c(F)$ 所对应的向量 $2 c(F)$ 生成的格；一般情形只需平移 $P$ 并相应平移此格。
]

#proof[
必要性的关键是把局部几何控制与体积估计结合。内部不交的紧体平移族局部有限，球内平铺数的渐近比值控制边界增长，从而 $P$ 必为多面体；相对面匹配及 $(d-1)$ 维测度给出 $P$ 的中心对称，而多项式增长比与相对平移体的覆盖比较再给出每个面的中心对称。沿子面的正交投影把其带中的子面与二维多面体的顶点对应，法锥覆盖及 $(d-2)$ 维体积估计排除了 $4$、$6$ 以外的带长。

反过来，设 $P$ 中心对称。令 $L$ 为由向量 $2 c(F)$ 生成的格，将 $L$ 标号的 $P$ 副本沿相对面粘合，并把每一片映到平移后的空间中，得到展开映射。余维 $0,1,2$ 处直接检验局部同胚，更高余维利用子空间上的球面链与归纳假设；复形的 Hausdorff 性和道路连通性，结合球面链的紧性，给出一致局部同胚尺度。由于 $E$ 道路单连通，路径提升的唯一性推出展开映射为全局双射，于是这些副本给出沿 $L$ 的面对面平铺。将一般 $P$ 的中心平移至原点即得全部情形。
]

#example[边界条件的尖锐性][
在 $bb(R)^2$ 中，令
$ cal(O) = lr(\{ x in bb(R)^2 | abs(x_1) <= 2, abs(x_2) <= 2, abs(x_1 + x_2) <= 3, abs(x_1 - x_2) <= 3 \}) . $
该中心对称凸多边形的各面均中心对称，但其唯一带含 $8$ 个面，故不满足带长条件，从而不是平行多面体。另一方面，$bb(R)$ 中的不连通紧集 $[0,1/2] union [1,3/2]$ 具有非空内点且可由平移铺满直线，却不凸，因而也非平行多面体；这说明凸性假设不可省略。
]

== 平板、穿刺与剥离

设 $cal(F)$ 是集合 $X$ 上的有限集族。

#definition[匹配数与穿刺数][
若 $cal(F)$ 的任意 $p$ 个成员中有 $q$ 个具有非空公共交，则称 $cal(F)$ 具有 $(p,q)$ 性质。记 $nu(cal(F))$ 为 $cal(F)$ 中两两不交子族的最大基数，称为匹配数；记 $tau(cal(F))$ 为与 $cal(F)$ 的每个成员都相交的点集的最小基数，称为穿刺数。把点换为仿射直线即得线穿刺数 $tau_("line")(cal(F))$。若 $cal(F)$ 的每个至多 $r$ 元的子族都能被一条直线穿刺，则称其具有性质 $T(r)$。
]

由定义，$(p+1,2)$ 性质等价于 $nu(cal(F)) <= p$；这一等价把穿刺问题化为匹配数估计。

#theorem[区间横截定理][
实轴上非空紧区间的有限族满足 Gallai 等式 $tau(cal(F)) = nu(cal(F))$。对 $d >= 2$，若 $\{1,dots,d\} times bb(R)$ 中非空分离 $d$-区间的有限族满足 $(p+1,2)$ 性质，则 $tau(cal(F)) <= (d^2 - d)p$；此界在 $d=2$、$p=1$ 时可达。进一步，设紧凸集族无孤立集且满足 $(p+1,2)$ 性质；若其两两交集可由 $d$ 条仿射直线穿刺，则当 $d>=2$ 时 $tau(cal(F)) <= (d^2-d)p$，当 $d=1$ 时 $tau(cal(F)) <= p$。
]

#proof[
Gallai 等式可由取最左区间的右端点并归纳删除所有与之相交的成员得到。分离 $d$-区间经纤维统一仿射重标度后，应用横截定理即得 Tardos–Kaiser 界。最后把各成员沿 $d$ 条直线的并拉回：所得族仍满足 $(p+1,2)$ 性质，且穿刺数不小于原族，故归结为前一种情形。
]

以下转向欧氏平板及其覆盖问题。在实内积空间 $E$ 中取非零向量 $v$ 与实数 $t$，记 $w=norm(v)$、$u=w^(-1) v$。

#definition[平板][
称 $w$ 为平板宽度，$u$ 为其单位法向；闭平板为
$ P(v,t) = \{ x in E | |chevron.l x, u chevron.r - t| <= w / 2 \}. $
把不等号改为严格不等号即得开平板。平移与线性等距保持平板性质；有限平板族的总宽度为其宽度之和。对凸体 $C$，其最小宽度 $w(C)$ 是所有单位方向上宽度之下确界；平板 $P$ 关于 $C$ 的相对宽度为 $w(P)$ 除以 $C$ 在 $u$ 方向的宽度。
]

#theorem[平板覆盖与立方体截面极值][
有限个闭平板若覆盖凸体 $C$，其总宽度不小于 $w(C)$，特别地覆盖半径为 $r$ 的闭球至少需要总宽度 $2r$。若 $C$ 中心对称，则覆盖它的平板相对宽度之和至少为 $1$。在复内积空间中，给定单位向量 $v_i$ 及 $t_i >= 0$、$sum_i t_i^2 <= 1$，存在单位向量 $z$ 使 $|chevron.l v_i, z chevron.r| >= t_i$；可数 Hilbert 空间情形只保证 $norm(z) <= 1$。类似地，实 Banach 空间中给定单位泛函 $phi_i$、移位 $m_i$ 与非负权重 $w_i$，若 $sum_i w_i <= 1$，则存在 $norm(x) <= 1$ 使 $abs(phi_i(x) - m_i) >= w_i$，严格和情形不等号亦严格。最后，在有限维实内积空间中，若 $u_i$ 是 Parseval 标架，即 $sum_j chevron.l x, u_j chevron.r u_j = x$，而 $Q$ 对称半正定，则存在 $w$ 满足
$ |chevron.l w, u_j chevron.r| <= 1, quad op("tr") Q <= chevron.l Q w, w chevron.r . $
]

#proof[
核心是 Bang 的符号选择引理：对单位向量及权重选取符号，可使所需各坐标不等式同时成立；反复平移与同伦收缩即得 Tarski 定理及对称凸体情形。Parseval 情形将二次型在立方体截面上的极大点置于活跃面上，再由迹与投影恒等式完成估计；复数与 Banach 情形分别由多项式极值与矩阵缩放得到。
]

若存在平移使若干闭平板覆盖 $S$，称它们允许 $S$ 的平移覆盖；若还可依某次序排列，使逐次删去已用平板后余集保持连通，则称非分解覆盖。

#theorem[非分解覆盖与立方环带][
记 $f_d(epsilon.alt)$ 为用宽度 $epsilon.alt$ 的闭平板非分解覆盖 $d$ 维闭单位球所需的最少片数。对 $d>=1$ 有
$ 2 / epsilon.alt <= f_d(epsilon.alt) <= C_d epsilon.alt^(-(d+1) / 2), quad 0 < epsilon.alt <= 1, $
其中 $C_d$ 只依赖于 $d$。令 $Q=lr([0, 1])^d$，$delta_p Q$ 是以 $p$ 为中心、比例 $delta$ 的位似像，则环带 $Q$ 去掉 $delta_p Q$ 的内部可由总宽度小于 $d(1-delta)+epsilon.alt$ 的闭平板覆盖；当 $delta > 1 - 1/d$ 时总宽度甚至可小于 $1$。反之，当 $delta <= 1 - 1/sqrt(d)$ 时，任意有限开平板覆盖的总宽度至少为 $1$。闭平板在 $delta <= 1 - 1/d$ 时的相应下界即 Bezdek 立方环带猜想，它与开平板表述等价；平移覆盖的逆问题则是 Makai–Pach 猜想，一维已有最优常数，高维仍为猜想。
]

最后考虑有限点集的凸包剥离。对有限点集 $P$，若每次选取其凸包的一个极点并删去，直至得到空集，则这些点所得排列称为剥离序列；其总数记为 $pi(P)$，称为剥离数。

#theorem[剥离数与分拆界][
剥离数满足递推
$ pi(P) = sum_(x in op("Ext") P) pi(P without \{x\}); $
空集与单点的剥离数均为 $1$，仿射无关的 $n$ 点集剥离数为 $n!$。一般位置 $n$ 点构形的剥离数最小值记作 $g_d(n)$，则 $n <= d+1$ 时 $g_d(n)=n!$，且 $d>0$ 时 $g_d(n)>0$。若 $P$ 分拆为两两不交的集合 $B_1,dots,B_s$，则
$ pi(P) <= frac(abs(P)!, product_(i=1)^s abs(B_i)!) product_(i=1)^s pi(B_i) <= s^(abs(P)) product_(i=1)^s pi(B_i). $
]

#proof[
任一剥离序列限制到每个 $B_i$ 上仍给出该部分的剥离序列，而整体序列由各部分序列的交错排列得到；交错方案数由多项式系数控制，并可用 $s^(abs(P))$ 粗略估计。
]

例如平面四点 $(0,0),(3,0),(0,3),(1,1)$ 处于一般位置且含一个内点，其剥离数为 $18$，从而 $g_2(4) <= 18$。

== 点集三角剖分、多面体锥与扇

设 $E$ 为实向量空间。有限仿射无关点集的凸包称为嵌入单形；其极值点恰为生成点，且各面的相对内部两两不交并覆盖该单形。面数有限、顶点集为 $V$、底空间为 $op("conv")(V)$ 的几何单纯复形称为 $V$ 的点集三角剖分；在实赋范空间中其底空间闭。

#theorem[支撑超平面限制][若 $K$ 是 $V$ 的点集三角剖分且 $V$ 位于由仿射超平面 $H$ 界定的闭半空间中，则将 $K$ 限制到 $V inter H$ 所得复形仍是 $V inter H$ 的点集三角剖分。]

非竖直直线写作 $y=m x+b$。平面带由横坐标上下界及两组非竖直直线给出的纵向界定义，分为闭带与开带。有限直线集 $S$ 的极大闭带覆盖全平面，每个极大带的内部避开 $S$，其数目不超过 $2|S|^2+|S|+1$；两带之交可在上下直线交点处精化为至多三个带。

#theorem[加权平面切割][设 $S$ 为有限条非竖直直线，$w$ 为非负权，$s >= 1$。则存在至多 $C s^2$ 个内部非空的闭平面带覆盖全平面，并满足 $(1/s)$-加权切割条件，其中 $C$ 为通用常数。]

在坐标空间 $m -> K$（$K$ 为线性序域）中，$S$ 的自由可弃凸包为
$ "vrs"(S) = lr(\{ z | exists y in op("conv")_K(S), z <= y \}) = op("conv")_K(S) + lr(\{ v | v <= 0 \}) $.
实数域上有限生成时它是闭集，非空时其渐近锥为非正象限。

#theorem[极值点框架][对有限集 $S$，$x$ 是 $"vrs"(S)$ 的极值点当且仅当 $x in S$ 且 $x in.not "vrs"(S without lr(\{x\}))$。因此 $"vrs"(S)$ 与其全部极值点生成的自由可弃凸包相同，而任何生成同一凸包的集合都包含这些极值点。]

对线性序域上的有限半空间组 $B x <= c$，Fourier–Motzkin 消元把正、负系数行组合以消去变量，并保留零系数行。

#theorem[投影与线性像][逐步消元后所得有限半空间组精确刻画原系统在剩余坐标上的投影。因此有限行多面体在线性映射下的像仍是有限行多面体；在有限维 Hausdorff 实拓扑向量空间中，凸多面体的线性像仍是凸多面体。]

#proof[单步消元时，将正、负系数不等式作正组合以消去待消变量，零系数行不变。反之，对组合系统，所有负系数行给出下界，正系数行给出上界；二者相容时可取到所需变量。逐步迭代即得投影的有限表示。]

在线性序域上，尖的有限生成点锥由有限多条极射线生成，不同极射线的三个生成元线性无关，其每个极大真面的线性包在锥的线性包中余维为一。对由有限连续仿射函数给出的多面体，面正是使其零化的约束活跃轨迹；面格有限，每个真面是包含它的极大真面的交，并可沿维数逐级上升。

#theorem[Ewald 引理与面分离][设 $C$ 为尖的有限生成点锥，$R_0$ 为其一条极射线。则 $C$ 的线性包由 $R_0$ 与所有相邻极射线生成；任意两条不同极射线可由一个极大真面分离。]

最后，实多面体扇是有限个有限生成尖点锥，关于面封闭且两锥之交为共同面。完备单纯扇的承载锥给出唯一的相对内部归属；满维多面体的法扇完备，其承载锥是相应支撑面的法锥。若 $v_i$ 是完备单纯扇的射线生成元，则每个向量有唯一的非负锥坐标 $u = sum_i c_i v_i$，其支集由承载锥决定，且这些坐标连续并在每个锥上与线性映射一致。记 $c^Delta$ 为单位球面上坐标的最大值，则对该扇上支撑函数线性化的凸体 $P,Q$，
$ "dist"(P,Q) <= sqrt(upright("dim") E) c^Delta sqrt(sum_i (h_P(v_i)-h_Q(v_i))^2) $.
墙上穿越判据正是利用锥坐标与线性不等式闭多面体结构判定完备单纯扇的多面体性。

== 凸几何中的星体对偶测度、球面层析与多面体链

#definition[射线规范与星体][
设 $E$ 为实赋范空间，$S_E$ 为其单位球面。对 $K subset E$、$x in E$，令
$ norm(x)_K = op("inf") lr(\{ r >= 0 | r > 0 and x in r K \}), quad rho_K(x) = norm(x)_K^(-1). $
二者取值于 $[0, infinity]$。若 $K$ 关于原点星形、$0$ 在 $K$ 的内部且 $rho_K$ 在 $S_E$ 上连续并取有限正值，就称 $K$ 为可能无界星体；若 $K$ 有界，则称为有界星体。包含关系使规范反单调、径向函数单调，正伸缩给出相应齐次性。
]

当 $E$ 为 $n$ 维时，有界星体的极坐标体积公式为
$ op("vol")(K) = 1/n integral_(S_E) rho_K(u)^n dif u. $
对任意实数 $q$，Lutwak 对偶混合体积定义为
$ tilde(V)_q(K,L) = 1/n integral_(S_E) norm(u)_K^(-n+q) norm(u)_L^(-q) dif u; $
对有界星体，它也有以 $rho_K^(n-q) rho_L^q$ 表示的球面积分形式。

#theorem[对偶混合体积不等式][
设 $K,L$ 为 $n$ 维实赋范空间中的有界星体。若 $0 < q < n$，则
$ tilde(V)_q(K,L) <= op("vol")(K)^((n-q)/n) op("vol")(L)^(q/n); $
若 $q < 0$ 或 $q > n$，则不等号反向；在 $q < 0$ 时，取等当且仅当 $rho_L = c rho_K$（$c > 0$）。当 $p -> infinity$ 且 $s > 0$ 时，
$ tilde(V)_(-s p)(K,L)^(1/p) -> delta_s(K,L), $
其中 $delta_s(K,L) = op("sup")_(u in S_E) norm(u)_K^(-s) norm(u)_L^s$；特别地，$delta_1(K,L)$ 等于包含意义下的最优位似常数 $op("inf") lr(\{ lambda > 0 | K subset lambda L \})$。端点值、正伸缩、中心反射与线性等距不变性均由定义直接得到。
]

在实内积空间中，对连续 $f : S_E -> bb(R)$，定义 Funk 变换与半球变换
$ (F f)(xi) = integral_(S_E inter xi^perp) f(u) dif u, quad (H f)(xi,v) = integral_(lr(\{ u in S_E inter xi^perp | chevron.l u, v chevron.r >= 0 \})) f(u) dif u, $
带权版本则乘以权 $chevron.l u, v chevron.r$。

#theorem[球面层析与 Groemer 单射性][
设 $n >= 2$。对 $v perp xi$ 有
$ (H f)(xi,v) + (H f)(xi,-v) = (F f)(xi). $
若连续 $f$ 在所有正交半球上的积分消失，则 $f equiv 0$；带权版本亦然，故连续函数由其半球积分唯一确定。Funk 变换在偶函数类上单射；其赤道积分比较在超平面旋转下给出星体体积的单调性与刚性，等积分条件迫使相应正交赤道上的函数相等并决定其偶部与二次矩。
]

用支撑函数 $h_K$ 定义方向宽度 $W_K(u)=h_K(u)+h_K(-u)$，其在 $S_E$ 上为常数 $w$ 时称 $K$ 有常宽 $w$。含原点的凸体的 Minkowski 规范几乎处处可微，梯度规范化后给出光滑单位外法向；配合金字塔方向，Soltan 位似交定理表明两个单形正向位似当且仅当它们的位似平移交满足由唯一极小点表述的条件。对光滑严格凸体，支撑函数的二阶导数还给出径向体积与平行壳公式。

#theorem[Cauchy–Blaschke 常宽公式][
在 $bb(R)^3$ 中，常宽为 $w$ 的凸体 $K$ 满足
$ 2 op("vol")(K) = w P(K) - (2 pi)/3 w^3, $
其中 $P(K)$ 是分布周长。证明以 Cauchy 表面积公式将 $P(K)$ 化为投影面积的球面平均，再用常宽条件配对方向。正宽度体包含半径 $w/6$ 的闭球，并可由 $C^2$ 严格凸常宽体逼近；半径 $r$ 的球满足 $w=2r$，恰核验上述公式。
]

#definition[球面多面体与球面复形][
设 $E$ 为有限维实内积空间。$P = S_E inter C$ 称为球面 $j$-多面体，若 $C$ 为尖的有限生成锥且 $op("dim")(op("span") C)=j+1$。其面由 $C$ 的非零面截得，余维一的面称为面片；相对内部为去掉所有真面后的部分。有限族球面 $j$-多面体若并为 $P$、相对内部两两不交且非空交为公共面，则构成 $P$ 的面对面细分。对非空面封闭且非空交由公共面给出的有限族称为球面复形；同时细分各成员者称为共细分。任一有限族都有反足不变的公共细分；通过最小范数分离超平面，球面多面体可作仿射模型，且面与细分同构对应。
]

以球面 $j$-多面体为生成元的 $bb(F)_2$ 向量空间，模去所有细分关系 $[P] + sum_(Q in s) [Q]$，所得商空间记作 $C_j^("poly")(S_E; bb(F)_2)$。

#theorem[球面链复形的细分不变性][
在商空间中，若一个球面复形同时细分两条自由链的支撑，则两链类相等当且仅当各顶维胞腔的模 $2$ 重合系数相等。将 $[P]$ 映到其所有余维一面片之和所定义的边界满足 $partial^2 = 0$，零维增广在边界像上为零。每个球面 $j$-多面体给出非零类，而当 $j >= op("dim") E$ 时链空间为零。反足映射诱导的链算子 $alpha_j$ 与边界、增广相容，且 $nu_j = op("id") + alpha_j$ 在每个次数满足 $op("ker") nu_j = op("im") nu_j$。
]

== 凸横截、热带凸性与带形几何

设 $E$ 为实向量空间，$cal(F)=(F_i)_(i in I)$ 为一族集合。非空仿射子空间 $L$ 称为 $cal(F)$ 的仿射 $k$-横截，若其方向空间为 $k$ 维且 $L inter F_i != emptyset$ 对一切 $i$ 成立；$k=1$ 时称为直线横截，余维为 $1$ 时称为超平面横截。若非空凸集 $C$ 与一维仿射子空间 $L$ 满足 $A=C+L$，则称 $A$ 为凸柱体。在实赋范空间中，若存在 $a$ 及 $0<r<R<D r$，使以 $a$ 为心、半径 $r$ 的开球包含于 $A$，而 $A$ 包含于同心的半径 $R$ 闭球，则称 $A$ 为 $D$-良圆集。

#theorem[Helly 型超平面横截定理][
设 $E$ 为非平凡实赋范空间，$(F_1, dots, F_m)$ 是有限个两两相交的非空凸集。则存在非零连续线性泛函 $f$ 与实数 $t$，使超平面 $lr(\{ x in E | f(x)=t \})$ 与每个 $F_i$ 相交。
]

#proof[
取任一非零连续线性泛函 $f$。每个 $f(F_i)$ 是实轴上的区间，而两两相交性使这些区间两两相交。有限个两两相交的区间有公共点 $t$，于是 $f^(-1)(t)$ 与所有 $F_i$ 相交。
]

凸柱体对仿射等价、平移、非零伸缩以及沿自身方向的 Minkowski 加法封闭；它包含仿射直线，故在赋范空间中不可能有界，而任一 $D$-良圆集均满足 $D>1$ 且有界非空。三维两两相交凸集族的直线横截猜想断言存在普适常数 $alpha>0$，使任意有限族有一直线击中至少 $alpha n$ 个成员；平面 $C_k$-自由族的刺穿数猜想断言 $k>=4$ 时可用 $ceil(k/2)$ 条直线刺穿。成员数不超过三时直线横截总存在，不超过二时相应猜想的基例成立。

#definition[热带射影环面与热带凸性][
设 $iota$ 为指标集。热带射影环面是函数空间 $bb(R)^iota$ 模去常值线 $bb(R) bold(1)$ 所得的商，记作 $bb(T)_iota$。每点有唯一规范坐标代表 $c(u) in bb(R)^iota$，满足 $c_i(u)>=0$ 且至少一个坐标为 $0$。若 $K subset bb(R)^iota$ 对 $x,y in K$ 及 $a,b in bb(R)$ 满足
$ min(x+a bold(1), y+b bold(1)) in K, $
则称 $K$ 为极小热带锥；$A subset bb(T)_iota$ 称为极小热带凸，若它是某个极小热带锥在商映射下的像。取负对偶得到极大情形。
]

规范坐标给出单纯形规范 $g_w(u)=sum_i w_i c_i(u)$、非对称距离 $d_Delta (a, b)=g_1(b-a)$ 以及热带 $L^p$ 规范。当 $p>=1$ 时后者为凸规范并随指数单调；当 $1<p<infinity$ 时其单位球严格凸。盒多面体、坐标热带超平面与有向测地线段均为极小热带凸集。

#theorem[热带投影与最近点][
设 $A subset bb(T)_iota$ 非空、闭且极大热带凸。存在投影 $pi_A : bb(T)_iota -> bb(T)_iota$，满足 $pi_A(u) in A$，且 $pi_A(u)=u$ 当且仅当 $u in A$；它幂等，并关于热带 $L^infinity$ 距离为 $1$-Lipschitz。对每个 $a in A$，逐坐标有
$ c(u-pi_A(u)) <= c(u-a). $
故对任一在非负象限上单调的 $gamma$，$pi_A(u)$ 使 $gamma(c(u-a))$ 在 $A$ 上达到最小；若 $gamma$ 严格单调，则最近点唯一。
]

#proof[
在提升空间中，投影由各坐标的上确界给出。闭性与极大热带凸性保证这些上确界属于原像，且最小坐标差为零；商去常值线后即得 $pi_A$。逐坐标极大性直接给出上述占优不等式，再对 $gamma$ 作用便得到最小性；严格单调性把逐坐标差别的消失转化为唯一性。
]

在实赋范空间中，将原点对称线段 $[-v, v]$ 的有限 Minkowski 和称为中心对称带形多面体，其 Hausdorff 极限称为带形体。带形体的支撑函数满足 Hlawka 不等式
$ h_Z(u_1+u_2)+h_Z(u_2+u_3)+h_Z(u_3+u_1) <= h_Z(u_1)+h_Z(u_2)+h_Z(u_3)+h_Z(u_1+u_2+u_3). $
单位球面上的有限偶 Borel 测度经球面余弦变换 $T_mu (u)=integral |chevron.l v, u chevron.r| dif mu(v)$ 与带形体一一对应，因而 Euclid 球均为带形体；随机向量给出随机带形体，其满维性由不存在非零向量几乎处处与其正交刻画。一般带形多面体是有限线段的 Minkowski 和，其 Hausdorff 闭包称为仿射带形体，在有限维中必中心对称。混合体积由线段公式与 Cauchy–Shephard 多线性展开计算；Shephard–McMullen 公式把带形多面体的 $n$ 维体积写成生成元所有 $n$ 元子集行列式绝对值之和。

Lutwak 交体由中心超平面截面的 $(n-1)$ 维体积定义，Gardner–Zhang 交体是其径向极限；Koldobsky 定理断言 $n>=2$ 时满维带形体的极体是交体。中心椭球可由线性自同构作用于单位球得到；几何 Banach–Mazur 距离等于椭球夹逼因子的下确界，并与泛函 Banach–Mazur 距离一致，且极体不改变该距离。John 界给出到单位球的距离至多 $sqrt(n)$，而平面正方形到圆盘的距离等于 $sqrt(2)$。

若子集 $K subset bb(R)^n$ 对所有坐标符号反射不变，则称其为无条件集。凸无条件集具有实心性：若 $x in K$ 且 $abs(y_i)<=abs(x_i)$ 对每个坐标成立，则 $y in K$。这类集合关于原点中心对称，并存在唯一正对角伸缩将其送入等向位置且保持等向常数。

#theorem[无条件凸体的矩估计与正态逼近][
对称一维对数凹概率测度满足
$ bb(E)[X^4] <= 6 (bb(E)[X^2])^2, $
常数 $6$ 由双侧 Laplace 测度达到；对称坐标边际亦有同样估计。若概率测度在坐标符号反射下不变，各坐标方差同为 $sigma^2>0$，四阶矩不超过 $6 sigma^4$，且不同坐标平方的协方差非正，则 Meckes–Meckes 定量中心极限定理给出向标准正态分布的显式误差界，并推出半径方差估计与薄壳集中；对等向无条件凸体的均匀测度，相应结论给出累积分布函数与密度积分的逼近。
]

== 凸边界周长、微分空间与拉格朗日平均曲率流

设 $E$ 为 $d$ 维实内积空间。对集合 $Omega$，其分布全变差在开集上的质量称为周长。开凸集边界局部为 Lipschitz 图；沿竖直投影，闭包纤维的下、上确界给出下半图与上半图函数，它们具有有限性二分，并在适当支撑超平面下刻画开凸集。

#theorem[开凸集的周长][
设 $Omega subset.eq E$ 为开凸集，$U subset.eq E$ 为开集。则
$ P(Omega;U)=cal(H)^(d-1)("frontier" Omega inter U). $
全局情形取 $U=E$。若 $A$ 为开凸集、$B$ 为有界凸集且 $A subset.eq B$，则边界测度单调；对任意 $c in E$ 与 $r>0$，记 $B(c,r)$ 为球，有
$ cal(H)^(d-1)("frontier" Omega inter B(c,r)) <= d r^(d-1) op("vol")(B(0,1)). $
]

#proof[关键在比较分布周长与边界的 Hausdorff 测度。凸边界的局部 Lipschitz 图性排除奇异部分，余面积公式把分布全变差化为边界上的 $(d-1)$ 维测度；局部化并比较法向变化，即得包含单调性与球截上界。]

微分空间由一个集合及覆盖它的欧氏开域参数化族组成；光滑映射即与所有参数化复合后仍为参数化的映射。乘积参数化逐坐标判定，余积参数化落在单一分量；使所有参数化连续的最细拓扑称为 $D$-拓扑。函数微分使光滑映射空间满足指数律
$ C^infinity(X times Y,Z) tilde.eq C^infinity(X,C^infinity(Y,Z)), $
故微分空间范畴完备、余完备且笛卡尔闭；$D$-拓扑函子左伴随于连续微分空间函子。由一维光滑曲线生成的线微分在 $n>=2$ 时严格细于标准微分。乘法、加法与取逆光滑给出微分群、环与模；对实数加法群的可数子群，商既非离散亦非粗，斜率 $alpha$ 的环面（由 $bb(R)$ 模 $bb(Z)+alpha bb(Z)$ 得到）的 $D$-拓扑不可分当且仅当 $alpha$ 无理。

#definition[微分形式与 de Rham 上同调][
设 $X$ 为微分空间，$V$ 为实巴拿赫空间。一个取值于 $V$ 的 $k$ 次微分形式对每个参数化指定一个欧氏空间上的光滑 $V$ 值 $k$ 形式，并要求重参数化时与拉回相容。值在 $bb(R)$ 的形式记为 $Omega^k(X)$。外微分给出 $d:Omega^k(X) -> Omega^(k+1)(X)$，其核与像分别给出闭形式与恰当形式；闭形式模恰当形式记为 $H^k_("dR")(X)$。
]

外积满足分次交换律与 Leibniz 法则，并诱导上同调杯积；光滑映射的拉回保持这些结构。沿满射的拉回是单射，其像由所有参数化上一致的形式刻画。

#theorem[微分形式的 Poincaré 引理][
设 $U subset.eq bb(R)^n$ 为星凸开集，$V$ 为实巴拿赫空间。则 $U$ 上每个闭的 $V$ 值 $(k+1)$ 次微分形式都是恰当的；等价地，$H^(k+1)_("dR")(U;V)$ 平凡。特别地，$bb(R)^n$ 的所有正次数 de Rham 上同调平凡。
]

#proof[沿星心构造径向收缩同伦算子，再用外微分的 Leibniz 法则计算其导子。所得恒等式显式给出原像，故闭即恰当。]

实向量空间上有使其成为微分向量空间的最细微分，称为细微分；它使所有到微分向量空间的线性映射光滑，有限维时与范数微分一致，且对子空间、商与有限乘积封闭。由参数化族生成的微分向量空间微分满足泛性质。

#theorem[有限维光滑分裂][
每个有限维微分实向量空间 $V$ 均可作光滑直和分解，其中一个直和项 $W$ 为细微分空间，另一个直和项等于所有光滑线性泛函核的交，即最大各向同性子空间。若该子空间及其商维数均为正，则 $V$ 有非平凡光滑直和分解。
]

光滑直和等价于加法映射 $V_1 times V_2 -> V$ 为光滑线性等价，开域参数化范畴的等化子给出同一判据；细微分空间中代数直和分解均光滑。

转向拉格朗日平均曲率流。对实方阵 $M$，置对称部分 $S=frac(1,2)(M+M^T)$，并定义图形拉格朗日度量与 Hessian 角
$ g(M)=I+M^T M, quad Theta(M)=sum_i op("arctan") lambda_i(S). $

#theorem[拉格朗日 Hessian 角的正则性与椭圆性][
函数 $Theta$ 在整个实方阵空间上光滑，且
$ Theta(M)=integral_0^1 op("tr")((I+s^2 S^2)^(-1) S) dif s. $
对称矩阵的矩阵偏导为 $g(S)^(-1)$，它正定；故 $Theta-Theta_0$ 退化椭圆。$Theta$ 在 Loewner 序下单调，并在正半定锥上凹。若 $S$ 对称且谱范数不超过 $Lambda$，则 $g(S)^(-1)$ 的特征值介于 $(1+Lambda^2)^(-1)$ 与 $1$ 之间，给出一致抛物性。该函数在整个对称矩阵空间上不全局凹。
]

#proof[预解式核在特征值重数处有界，故可对参数求导得全局光滑性。正交对角化后逐特征值求导得偏导矩阵及其正定性；结合一阶凹性不等式与 Loewner 单调性，得正半定锥上的凹性和退化椭圆性。]

设 $Theta_0,T_0 in bb(R)$。称定义在 $t <= T_0$、$x in bb(R)^n$ 上的光滑函数 $u$ 为古代解，若
$ u_t=Theta(D_x^2 u)-Theta_0. $
对称二次平移位势总是古代解：对对称矩阵 $A$、向量 $b$ 与常数 $c$，
$ u(t,x)=c+chevron.l b,x chevron.r + frac(1,2) chevron.l A x,x chevron.r +(Theta(A)-Theta_0)t $
满足该方程。

#theorem[有界凸位势的古代 Liouville 刚性][
设 $u$ 是上述方程的经典光滑古代解，关于空间变量凸，且 Hessian 的算子范数一致有界。则存在唯一对称矩阵 $A$、向量 $b$ 与常数 $c$，使 $u$ 为上述二次平移位势。结论对所有 $n in bb(N)$ 成立；两个对称二次平移位势若在共同古代区域一致，则其 $A,b,c$ 相同。
]

#proof[将 $u$ 与二次平移解比较，考察差。由 Hessian 上界把空间差商与时间导数化为齐次线性化抛物超解；尺度不变的 Evans–Krylov 振荡收缩使差的振荡任意小，故差为常数。比较一、二阶空间导数与时间导数，即确定 $A,b,c$ 并得唯一性。]

== 微分同胚群：粘合、定向与映射类

设 $M,N$ 为可带边或角的 $C^n$ 光滑流形，分别以角模型 $I,J$ 为局部模型。记 $"Diff"^n(M,N)$ 为相应的 $C^n$ 微分同胚全体，$"Diff"^n(M)="Diff"^n(M,M)$ 为其自同胚群。

#definition[正则性降低与内点限制][
当 $m <= n$ 时，将 $C^n$ 微分同胚视为 $C^m$ 微分同胚，得到群同态 $rho_(m,n):"Diff"^n(M) -> "Diff"^m(M)$；它与复合相容，并在 $m=n$ 时为恒等。若 $f in "Diff"^n(M,N)$ 把开集 $U subset.eq M$ 满射到开集 $V subset.eq N$，则限制后仍为 $U -> V$ 的 $C^n$ 微分同胚。又当 $n != 0$ 时，内点 $"int"_I M$ 是 $M$ 的稠密开子流形，且 $f$ 限制为 $"int"_I M -> "int"_J N$ 的微分同胚；若 $N$ Hausdorff 且 $"int"_I M$ 稠密，则该限制映射为单射。
]

#theorem[开覆盖粘合与 Koopman 表示][
设 $(U_i)$ 与 $(V_i)$ 分别为 $M,N$ 的开覆盖，并给出一族 $C^n$ 微分同胚 $e_i:U_i -> V_i$。若对任意 $i,j$ 及 $x in U_i inter U_j$ 有 $e_i(x)=e_j(x)$，则存在唯一 $f in "Diff"^n(M,N)$ 在每块 $U_i$ 上与 $e_i$ 一致。另一方面，沿 $f$ 的后拉与后推给出 $A$ 值 $C^n$ 函数代数的同构，分别由 $phi compose f$ 与 $phi compose f^(-1)$ 给出，并满足反变、协变的函子性。当 $M$ 为 Hausdorff 光滑有限维实流形时，光滑截断函数分离不同点，故 Koopman 表示 $"Diff"^infinity(M) -> op("Aut")("C"^infinity(M, bb(R)))$ 为单射。
]

#definition[定向保持与定向符号][
对定向流形 $(M,o)$ 与 $(N,o')$，若微分同胚 $f:M -> N$ 在每一点保持局部定向，则称其全局保持定向。每点的定向符号 $"sgn"_(o,o')(f,x)$ 在 $M$ 上局部常值；因而当 $M$ 连通时，$f$ 要么处处保持定向，要么处处反转定向。此时按保持或反转定向分别取值 $1$ 或 $-1$，得到群同态 $epsilon_o:"Diff"^n(M) -> bb(Z)^times$，其核记为 $"Diff"_+^n(M,o)$。沿定向保持的微分同胚作共轭，给出相应定向保持子群的同构。
]

#theorem[定向符号的道路不变性][
在紧致连通定向的 $C^n$ 流形上，$"Diff"_+^n(M,o)$ 是弱 Whitney 拓扑的开闭子群；因此由同一连续道路连接的两个自微分同胚具有相同的定向符号。在圆周 $bb(R)/T bb(Z)$ 上，右平移和反射给出两种定向类，且定向保持子群的指数为 $2$。
]

#definition[光滑同痕与映射类群][
两自微分同胚 $f,g$ 称为光滑同痕的，若存在从恒等出发的 $C^n$ 光滑同痕 $Phi$ 使 $Phi_1 compose f = g$。同痕关系是等价关系，并与共轭相容；与恒等同痕的元素组成正规子群 $"Diff"_0^n(M)$。商群
$ "MCG"^n(M) = "Diff"^n(M) / "Diff"_0^n(M) $
称为光滑映射类群。定向符号下降为映射类特征 $bar(epsilon)_o:"MCG"^n(M) -> bb(Z)^times$。在圆周上该特征为群同构 $"MCG"^n(bb(R)/T bb(Z)) equiv bb(Z)^times$，故映射类群的阶为 $2$；并且 $"Diff"_0^n$ 与弱 Whitney 拓扑中的恒等道路分支子群一致。另一方面，与恒等光滑同痕的微分同胚在各阶 de Rham 上同调上作用为恒等，于是得到表示 $"MCG"^infinity(M) -> op("Aut")_bb(R)(H_("dR")^k(M))$。
]

#theorem[欧氏空间中的线性化、重排与保体积交换][
在开集上，单射且导数处处可逆的 $C^k$ 映射是其像上的微分同胚；任意定向保持线性自同构可借助径向伸缩在给定球内连接到恒等，这给出线性化与逆线性化粘合。设 $n >= 2$，$E=bb(R)^n$。连通开集去掉有限个点仍道路连通；借此可用紧支集 $C^infinity$ 微分同胚在任意连通开集内重排有限点集。其构造先把问题化为单位球中的一点平移，再利用径向伸缩与 Dacorogna–Moser 行列式修正，得到支集于给定区域且保持 Lebesgue 体积的微分同胚，从而可在单位立方体或任意闭长方体内交换两个对称内箱。若 $n=1$，交换 $-e_0$ 与 $e_0$ 不可能由紧支集 $C^infinity$ 微分同胚实现，说明该限制是尖锐的。
]

== 曲线、曲面与曲率孤子

在实内积空间中，正则曲线的外在不变量首先由切向量与法向加速度给出；进入定向欧氏三维空间后，叉积又给出双法向与挠率，从而得到沿曲线移动的 Frenet 标架。

#definition[Frenet 标架][
设 $E$ 为实内积空间，$gamma$ 为 $C^3$ 正则曲线，$v=norm(gamma')$。令 $T=frac(gamma', v)$，法向加速度为
$ (gamma'')^perp = gamma'' - v^(-2) chevron.l gamma'', gamma' chevron.r gamma' , $
曲率 $kappa=v^(-2)norm((gamma'')^perp)$，主法向 $N=(gamma'')^perp/norm((gamma'')^perp)$。在定向欧氏三维空间中再令 $B=T times N$，挠率 $tau=-v^(-1)chevron.l B',N chevron.r$；当 $kappa>0$ 时，$(T,N,B)$ 是右手标准正交标架。
]

该标架满足任意速度的 Frenet–Serret 方程
$ T' = v kappa N, quad N' = v(-kappa T + tau B), quad B' = -v tau N , $
也等价于 $T',N',B'$ 均等于 $v(Omega times dot.op)$，其中 Darboux 向量为 $Omega=tau T+kappa B$。

#theorem[空间曲线基本定理][
设 $kappa,tau$ 是区间上的光滑函数且 $kappa>0$。给定初始点和右手标准正交标架，存在唯一单位速度 $C^3$ 空间曲线具有给定曲率与挠率；两条这样的曲线相差一个保向刚体运动。反之，两条单位速度曲线若曲率与挠率相同，则在相同区间上保向合同。
]

#proof[
关键想法是把 Frenet–Serret 方程视为标架的线性初值问题。系数矩阵斜对称，故解保持标准正交与正手性；由线性方程初值唯一性，对应标架重合，再积分切向量即得曲线。反向结论由同一比较论证得到。
]

这一框架下，Lancret 定理把广义螺旋刻画为挠率与曲率之比为常数；球面曲线由 Wong 的半径平方恒等式及相应微分方程刻画；矫正曲线满足位置向量与主法向正交，并具有切向坐标的线性特征。沿正则曲线还可用斜对称线性方程构造旋转极小的 Bishop 标架，其存在性与相差常正交变换的分类构成 Bishop 定理。

共形 Killing 场是上述等距对称的无穷小推广。设 $(M,g)$ 为黎曼流形，光滑向量场 $X$ 称为共形 Killing 场，若存在函数 $sigma$ 使 $cal(L)_X g=2 sigma g$，等价地
$ chevron.l nabla_u X,v chevron.r + chevron.l u,nabla_v X chevron.r = 2 sigma chevron.l u,v chevron.r . $
若 $sigma$ 为常数，称 $X$ 为齐性场；$sigma=0$ 即 Killing 场。正维流形上共形因子自动光滑且唯一，并由 $op("div") X=n sigma$ 给出；共形场对 Lie 括号封闭，两个齐性场的括号是 Killing 场。Yano 的共形 Lie–Ricci 公式、共形因子拉普拉斯恒等式与 Rellich–Pohozaev 恒等式给出相应的曲率恒等式，并在 Einstein 流形上导出 Obata 的 Hessian 方程。

#theorem[Bochner 消失定理][
设 $(M,g)$ 为紧致无边界黎曼流形。若 Killing 场 $X$ 满足 $op("Ric")(X,X)<=0$，则 $nabla X=0$；若 Ricci 曲率严格负，则 $X=0$。闭流形上的齐性场必为 Killing 场。
]

#proof[
对 Bochner 恒等式
$ frac(1,2) Delta norm(X)^2 = norm(nabla X)^2 - op("Ric")(X,X) $
积分。左端为散度积分，故为零；当 $op("Ric")(X,X)<=0$ 时右端两项均非负，只能同时为零，于是 $nabla X=0$。严格负时非零 $X$ 立即给出矛盾。齐性场则由 $op("div") X=n c$ 的积分得 $c=0$。
]

漂移拉普拉斯把上述计算推广到带势测度的情形。设 $f$ 为光滑势函数，定义
$ op("div")_f X = op("div") X - chevron.l nabla f,X chevron.r, quad Delta_f u = Delta u - chevron.l nabla f,nabla u chevron.r . $

#definition[漂移拉普拉斯与 Bakry–Émery 张量][
设 $f$ 为光滑势函数。相应的无穷维与 $m$ 维 Bakry–Émery Ricci 张量为
$ op("Ric")_f = op("Ric") + op("Hess") f, quad op("Ric")_f^m = op("Ric")_f - m^(-1) d f times d f . $
]

指数密度公式 $op("div")(e^{-f}X)=e^{-f}op("div")_f X$ 与加权散度定理给出加权 Green 恒等式，使 $Delta_f$ 在加权 $L^2$ 空间上对称；闭流形上 $Delta_f u=0$ 当且仅当 $u$ 为常数。Bakry–Émery 的 Bochner 公式把 $frac(1, 2)Delta_f norm(nabla u)^2$ 与 Hess 平方及 $op("Ric")_f(nabla u,nabla u)$ 联系起来，$m$ 情形出现由 $d f$ 产生的平方余项，从而给出曲率–维数迹不等式。

称满足 $op("Ric")_f=lambda g$ 的 $(M,g,f)$ 为梯度 Ricci 孤子；求迹得 $op("Scal")+Delta f=n lambda$，Hamilton 守恒律说明 $op("Scal")+norm(nabla f)^2-2 lambda f$ 为常数。

#theorem[紧致梯度 Ricci 孤子刚性][
设 $(M,g)$ 为紧致无边界黎曼流形，$(g,f)$ 为参数 $lambda<=0$ 的梯度 Ricci 孤子。则 $nabla f=0$，$f$ 为常数，且 $g$ 是 Einstein 度量。
]

证明要点是把 Hamilton 守恒律与势加权 Bochner 恒等式结合，对 $norm(nabla f)^2$ 的散度积分；$lambda<=0$ 迫使 $nabla f=0$，代回即得 $op("Hess") f=0$ 与 $op("Ric")=lambda g$。欧氏空间上的高斯势给出非紧致孤子，显示紧致性条件不可去。若引入闭三形式 $H$，稳态梯度广义 Ricci 孤子满足 $op("Scal")+Delta f=frac(3, 2)norm(H)^2$，其规范二形式 $d^*H+iota_{nabla f}H$ 恒闭；紧致无边界时该形式为零，于是 dilaton 函数 $-Delta f+norm(nabla f)^2-norm(H)^2$ 为常数，$H=0$ 时退回经典情形。

对光滑浸入 $f:M-> F$，第二基本形式 $II_x$ 与平均曲率向量 $H_x=sum_k II_x(b_k,b_k)$ 刻画外在曲率：$II=0$、$H=0$ 与脐点条件分别对应全测地、极小与脐点，而全测地等价于同时为脐点与极小；全纯映射的形状算子迹为零，故全纯浸入极小。Gauss 方程给出
$ op("Ric")(u,v) = chevron.l H,II(u,v) chevron.r - sum_k chevron.l II(u,b_k),II(v,b_k) chevron.r , $
$ R = norm(H)^2 - sum_(j,k) norm(II(b_j,b_k))^2 . $
因此极小点的 Ricci 二次型与标量曲率均非正，标量曲率为零当且仅当第二基本形式消失。若 $X,Y$ 为共形 Cauchy–Riemann 共轭对，则伴随族 $X_theta=cos theta X+sin theta Y$ 与 $X$ 等距，并有相同的定向法向与高斯曲率；共形调和曲面极小，故每个伴随成员也极小，而沿直线的边界条件对应正交平面自由边界。

最后，$(alpha,beta)$-Ricci–Yamabe 张量把 Ricci 与标量曲率线性组合，其孤子方程为
$ cal(L)_V g + 2 alpha op("Ric") = (2 lambda - beta op("Scal")) g , $
梯度情形以 $2 op("Hess") f$ 代换 $cal(L)_V g$。求迹给出散度恒等式，Yano 的交换公式把孤子化为曲率恒等式；Yamabe 与准 Yamabe 孤子是标量曲率版本，允许标量权重时零势场迫使标量曲率为常数。欧氏径向场与二次势分别给出非梯度与梯度的标准例子。

== 双形式、活动标架与参数曲面

设 $R$ 为交换环，$V,W$ 为 $R$-模。对非负整数 $r,s$，称 $(Lambda^r V) times.o (Lambda^s W)$ 的元素为 $V$ 与 $W$ 之间的 $(r,s)$-双形式；当 $W=V$ 时，称为 $V$ 上的 $(r,s)$-双形式。两个双形式的第一、第二外幂因子分别作外积，得到双分次外积；交换两个因子给出转置。满足 $T=T^T$ 的 $(r,r)$-双形式称为曲率结构，它们对外积封闭。

#definition[双形式与转置][上述双分次外积、转置及曲率结构的概念构成双形式代数的基础；次数搬运、对偶配对与曲率结构的对称化均在此框架内进行。]

在有限维实内积空间上，外幂的标准内积使双形式可在有序向量组上取值，并可自然识别为取值于交替形式空间的交替形式；帕塞瓦尔恒等式及高阶外积的评价由此得到。取定 $V,W$ 的定向，记全 Hodge 星号为 $J$。

#theorem[Hodge 星号][若 $r_1+r_2=op("dim") V$、$s_1+s_2=op("dim") W$，则左、右及全 Hodge 星号给出双形式间的线性等距。左、右星号可交换，且
$ J^2 T = (-1)^(r_1 r_2 + s_1 s_2) T. $
它们由
$ chevron.l J T_1, T_2 chevron.r = op("vol")(T_1 and T_2), quad op("vol")(T_1 and J T_2) = chevron.l T_1, T_2 chevron.r $
刻画。偶中间次数时星号为对合，给出自对偶与反自对偶的正交分裂；在双形式上所得星号不依赖定向，并与转置相容，因而保持曲率结构。]

设 $I subset bb(R)$ 为非平凡区间。若光滑映射 $gamma,nu_1,nu_2:I -> bb(R)^3$ 满足 $nu_1,nu_2$ 单位正交且 $gamma'$ 与之均正交，令 $mu=nu_1 times nu_2$，则称 $(gamma,nu_1,nu_2)$ 为活动标架曲线。定义
$ ell = chevron.l nu_1', nu_2 chevron.r, quad m = chevron.l nu_1', mu chevron.r, quad n = chevron.l nu_2', mu chevron.r, quad alpha = chevron.l gamma', mu chevron.r. $
其标架方程恰为
$ nu_1' = ell nu_2 + m mu, quad nu_2' = -ell nu_1 + n mu, quad mu' = -m nu_1 - n nu_2, quad gamma' = alpha mu. $

#theorem[标架曲线的存在与合同唯一性][在非平凡区间上，给定光滑函数 $ell,m,n,alpha$ 及初始点、初始位置与初始正定向标准正交标架，存在唯一的活动标架曲线具有这些曲率与初值。两条活动标架曲线相差保持定向的欧氏刚体运动，当且仅当其四个曲率处处相等。球面勒让德曲线的相应结论以两个球面曲率及纯旋转形式成立。]

对非退化空间曲线，取主法向量与副法向量即得活动标架曲线，其四个曲率为
$ (norm(gamma') tau, -norm(gamma') kappa, 0, norm(gamma')). $
单位速度情形的经典 Frenet–Serret 基本定理是其特例。

#definition[参数曲面的基本形式][设 $sigma:bb(R)^2 -> bb(R)^3$ 在 $p$ 处二次可微，记 $partial_i sigma$ 为坐标切向量，$N$ 为单位法向量。定义
$ I_(i j) = chevron.l partial_i sigma, partial_j sigma chevron.r, quad II_(i j) = chevron.l partial_i partial_j sigma, N chevron.r, $
并令 $W = -I^(-1) II$、$K = op("det") W$、$H = -frac(1, 2) op("tr") W$。称 $I$、$II$ 为第一、第二基本形式矩阵，$W$ 为魏因加滕矩阵，$K,H$ 分别为高斯曲率与平均曲率。]

在正则点有 $K = frac(op("det") II, op("det") I)$，且 $H^2=K$ 恰刻画脐点；非脐点附近存在保持定向的光滑主方向坐标，两主曲率由 $H$ 与 $sqrt(H^2-K)$ 给出。第一基本形式确定 Christoffel 符号与曲面散度，魏因加滕公式和 Mainardi–Codazzi 方程给出第二基本形式的相容条件，Beltrami 微分参数及第二基本形式拉普拉斯均由此定义。面积元
$ norm(partial_0 sigma times partial_1 sigma) = sqrt(op("det") I) $
等于二维雅可比，故在可测参数集上，豪斯多夫测度、Bochner 积分与标量曲面积分均可拉回到参数域，且刚体运动保持面积元。

在开集 $U subset bb(R)^2$ 上，若实 $1$-形式对 $(omega_1,omega_2)$ 处处满足 $omega_1 and omega_2 != 0$，则称为余标架。另取连接形式 $omega_(12),omega_(13),omega_(23)$，它们描述适配正交活动标架的无穷小移动，并须满足曲面的六个 Cartan 结构方程（其中包含 Gauss 方程）。

#theorem[Bonnet 局部曲面定理][设 $U subset bb(R)^2$ 为开集，$omega_1,omega_2,omega_(12),omega_(13),omega_(23)$ 为 $C^1$ 的 $1$-形式。则每点存在一个邻域，使这五个形式由某 $C^2$ 浸入曲面及适配的正定向标准正交活动标架实现，当且仅当 $(omega_1,omega_2)$ 为余标架且五者满足 Cartan 结构方程。在连通开集上，这样的实现除相差保持定向的欧氏刚体运动外唯一。]

#proof[必要性来自对适配标架求导并按正交基比较系数；充分性将结构方程写成一阶 Pfaff 方程组，其相容性正是 Frobenius 可积条件，积分后得到局部正交标架与位置映射。唯一性归结为正交矩阵值初值问题的唯一性：两解的差积分后给出常刚体运动。]

例如平坦平面、抛物柱面与竖直圆柱给出显式模型；贝尔特拉米上半平面的五个余标架形式满足结构方程，因而局部实现为 $K=-1$ 的伪球面，而改动连接形式以破坏 Gauss 方程时则不存在局部实现。

== 空间曲面的无穷小弯曲、二次型对与斜螺线

设 $M$ 为有限维光滑无边流形，$x:M-> V$ 是到实内积空间的光滑浸入。

#definition[多项式变形与高阶弯曲][
设 $n>=1$，$xi=(xi_0,dots.h,xi_(n-1))$ 是沿 $M$ 的向量场组，定义多项式变形
$ x_t(p)=x(p)+sum_(k=0)^(n-1) 2 t^(k+1) xi_k(p). $
记 $L(x,gamma;a,b)$ 为沿曲线 $gamma$ 的像长。若每个 $xi_k$ 光滑，且对任意区间 $[a,b]$ 及 $M$ 中光滑曲线 $gamma$，有
$ L(x_t,gamma;a,b)=L(x,gamma;a,b)+o(t^n) quad (t->0), $
则称 $xi$ 为 $x$ 的 $n$ 阶几何无穷小弯曲。$n=1,2$ 分别给出一阶与二阶弯曲。
]

#theorem[二次微分方程刻画][
定义 $m$ 次二次型
$ cal(Q)_(m,p)(v)=lr(chevron.l "d"x_p(v), "d"(xi_m)_p(v) chevron.r)+sum_(j=0)^(m-1) lr(chevron.l "d"(xi_j)_p(v), "d"(xi_(m-1-j))_p(v) chevron.r). $
则 $xi$ 是 $n$ 阶几何弯曲当且仅当每个 $xi_k$ 光滑，且
$ cal(Q)_(m,p)(v)=0 quad (m=0,dots.h,n-1; p in M; v in T_p M). $
等价地，变形的一阶基本形式变化为 $o(t^n)$，而检验弧长只需沿光滑曲线进行。一阶条件可极化为
$ lr(chevron.l "d"x_p(v), "d"(xi_0)_p(w) chevron.r)+lr(chevron.l "d"x_p(w), "d"(xi_0)_p(v) chevron.r)=0, $
二阶还需 $cal(Q)_(1,p)(v)=0$。任取高阶弯曲的前 $m$ 个分量，仍得到 $m$ 阶弯曲。
]
#proof[
关键是将变形后的一阶基本形式按 $t$ 展开：一次项正是上述二次型的线性部分，而高次项逐次由 $cal(Q)_m$ 给出。弧长条件等价于这些系数全为零；浸入性保证度量非退化，使逐点检验与沿曲线检验一致。截断结论则由只保留前 $m$ 个方程直接得到。
]

对光滑单参数族 $X:bb(R)-> M-> V$，记 $Y(p)=partial_r X(r_0,p)$。若 $X$ 在开集 $U times M$ 上联合光滑，则各参数切片及 $Y$ 均光滑，并且对 $v in T_p M$ 有
$ frac("d","d"r) "d"(X_r)_p v = "d"Y_p v quad (r=r_0). $
内积沿此族求导满足通常的 Leibniz 法则。

#theorem[刚性、延拓与平面障碍][
若一阶弯曲由光滑欧氏等距族在 $t=0$ 的速度生成，则称为平凡弯曲；所有一阶弯曲皆平凡时称 $x$ 一阶刚性。平凡弯曲满足弦变分恒等式
$ lr(chevron.l xi_0(p)-xi_0(q), x(p)-x(q) chevron.r)=0, $
且在有限维情形可写为 $xi_0(p)=A x(p)+c$，其中 $A$ 斜对称；在 $bb(R)^3$ 中即 $xi_0(p)=a times x(p)+c$。每个平凡一阶弯曲都可延拓为任意 $n$ 阶弯曲。对平面 $(u,v,0)$ 的法向速度 $(0,0,h)$，若它延拓为二阶弯曲，则必有
$ h_(u u)h_(v v)-h_(u v)^2=0. $
抛物面型 $h_p=(u^2+v^2)/2$ 是一阶弯曲却不延拓；柱面型 $h_c=u^2/2$ 连同切向分量 $(-u^3/3,0,0)$ 可以延拓。因此平面一阶非刚性，而上述障碍并不排除所有非平凡延拓。
]
#proof[
等距生成给出一阶弦变分，故弦变分为零是必要条件；浸入性把该条件约化到各切空间，斜对称部分给出刚性运动表示。将高阶速度逐次代入前一一定理即可延拓平凡弯曲。平面情形中二阶方程恰化为 $h$ 的 Hessian 行列式方程，直接代入两个二次函数便得所述例子。
]

在四维空间中，曲面的第二基本形式给出一对二元二次型。

#definition[二次型对][
设 $Q=(a,b,c;l,m,n)$，对应
$ Q_1(x,y)=a x^2+2b x y+c y^2, quad Q_2(x,y)=l x^2+2m x y+n y^2. $
定义判别式及其渐近型
$ delta(Q)=(a n-c l)^2-4(a m-b l)(b n-c m), $
$ J_Q(x,y)=(a m-b l)x^2+(a n-c l)x y+(b n-c m)y^2. $
当 $a m-b l$、$a n-c l$、$b n-c m$ 不全为零时称线性无关；线性无关且 $delta>0,=0,<0$ 时分别称为双曲、抛物、椭圆，线性相关时称为拐点。
]

#theorem[相对不变量与渐近方向][
对源坐标作合同变换 $A$、对法平面作线性变换 $B$，判别式满足
$ delta(Q_(A,B))=(op("det") A)^4(op("det") B)^2 delta(Q), $
故双曲、椭圆、拐点等类型保持不变。非零向量 $v=(x,y)$ 属于某个非平凡线性组合 $u Q_1+w Q_2$ 的核，当且仅当 $J_Q(x,y)=0$。因此椭圆点没有实渐近方向，抛物点有唯一射影渐近方向，双曲点有两个线性无关的渐近方向；四类点互斥且穷尽。
]
#proof[
将合同矩阵与法平面线性组合代入系数，直接得到判别式的齐次变换。两个对称矩阵之线性组合的行列式正是 $-J_Q(x,y)$ 的多项式表达；判别式符号决定该二次型的实零点个数，遂得到三类渐近方向。
]

最后考虑曲线。到单位轴法平面的正交投影
$ pi_u(gamma)(t)=gamma(t)-lr(chevron.l gamma(t),u chevron.r)u $
保持光滑性，且在曲率非零处其挠率为零。设曲线 $gamma$ 在区间 $I$ 上曲率 $kappa_gamma>0$；若存在单位向量 $u$ 与常数 $c$，使主法向量 $n_gamma$ 满足
$ lr(chevron.l n_gamma(t),u chevron.r)=c quad (t in I), $
则称 $gamma$ 为斜螺线；$c!=0$ 时称为真斜螺线。定义法测地曲率
$ sigma_gamma=frac(kappa_gamma^2 frac("d","d"t)(tau_gamma/kappa_gamma), norm(gamma') (kappa_gamma^2+tau_gamma^2)^(3/2)). $

#theorem[斜螺线的刻画与限制][
在区间 $I$ 上，$gamma$ 是斜螺线当且仅当 $sigma_gamma$ 为常数；等价地，可由切向、主法向与副法向组成的带参数螺旋向量的常值性刻画。真斜螺线不能是平面曲线；常正曲率球面曲线的挠率为零，故曲率恒为 $1$ 的球面曲线不是真斜螺线；挠率恒为 $1$ 的斜螺线也不能落在球面上。曲率恒为 $1$ 的斜螺线称常曲率型，挠率恒为 $1$ 者称常挠率型。单位圆周是常曲率型斜螺线而非真斜螺线；在 $(0,pi/6)$ 上存在单位速度的真斜螺线，其曲率与挠率均非零。
]
#proof[
对主法向量与固定方向的内积求导，斜螺线条件恰等价于所得 Frenet 表达式的导数为零，即 $sigma_gamma$ 为常数；组合螺旋向量的分量正是该导数的系数。平面与球面结论分别来自 $tau_gamma=0$ 以及球面常曲率曲线的挠率公式。单位圆直接满足斜螺线条件而 $c=0$；显式单位速度曲线在给定区间上曲率严格正、挠率非零且 $sigma_gamma$ 为常数。
]

== 格的超立方体铺砌与离散共形几何

#definition[格立方铺砌][
设 $Q=[0,1)^n$。若加法子群 $L subset.eq bb(R)^n$ 使每个 $x in bb(R)^n$ 有唯一分解 $x=v+u$，其中 $v in L$、$u in Q$，则称 $L$ 以 $Q$ 的平移铺砌 $bb(R)^n$。若 $L$ 不含标准基向量，则称铺砌无面孪生。经坐标合理化，这可化为 $bb(Z)^n$ 的离散盒铺砌；后者又等价于有限阿贝尔群分解为 $n$ 个不含子群因子的循环子集之直积。
]

#definition[三角形离散共形度量][
三角形顶点按模 $3$ 编号，设顶点权 $epsilon_i in lr(\{0,1\})$、边权 $eta_k$ 及对数共形因子 $u_i$。欧氏情形令
$ l_k^2 = epsilon_{k+1}e^{2u_{k+1}}+epsilon_{k+2}e^{2u_{k+2}}+2 eta_k e^{u_{k+1}+u_{k+2}}. $
结构条件为 $0<epsilon_{k+1}epsilon_{k+2}+eta_k$ 及 $0<=epsilon_k eta_k+eta_{k+1}eta_{k+2}$；若所有 $l_k>0$ 且满足严格三角不等式，则 $u$ 称为可容许的。双曲情形以统一顶点坐标 $C(epsilon,t)$ 表示，令 $cosh l_k=C_i C_j+eta_k S_i S_j$，并要求 $cosh l_k>1$ 与严格双曲三角不等式；当 $epsilon_i=1$ 时须 $u_i<0$。Thurston 圆堆积权取 $epsilon equiv 1$ 且 $eta_k in (-1,1]$。
]

#theorem[单三角形的角与能量][
在结构条件下，两种可容许域均为开集、非空且单连通。角映射光滑，欧氏角和恒为 $pi$，双曲面积 $pi-sum_i theta_i$ 恒正。矩阵
$ M_(i j) = -frac(partial theta_i, partial u_j) $
对称；欧氏情形半正定，核为常向量方向，在零和子空间上严格正且秩为 $2$；双曲情形严格正定，非对角元非正。沿退化边界，角连续延拓并使相关角趋于 $pi$ 或 $0$，相邻边权趋于无穷。由角向量沿线段积分所得 Ricci 能量为 $C^1$，其微分为角向量；严格单调性给出双曲三角形的全局刚性。双曲 Thurston 圆堆积还给出边长余弦的一致上下界及角随半径的指数衰减。
]
#proof[
关键是把 $l_k^2$ 或 $cosh l_k$ 对 $u$ 求导，并用余弦定理、Heron 式及双曲余弦定理表达角。正定性由边权非负时的二次型分解得到，零空间则由三角形不等式确定。边界行为是相应边权分母趋零的直接结果。
]

#definition[闭三角曲面与多面体度量][
有限连通闭组合三角曲面 $(M,cal(T))$ 由顶点集 $V$、边集 $E$ 与三角形面集 $F$ 组成，要求每边恰属两面且各顶点的链环为单圈；其欧拉示性数为 $chi(M)=|V|-|E|+|F|$，且 $2|E|=3|F|$。顶点权 $epsilon:V-> lr(\{0,1\})$ 与边权 $eta$ 满足逐面的三角形结构条件；以面内角 $theta_v^f$ 定义曲率 $K_i=2 pi-sum_(f in.rev i)theta_i^f$。带标记多面体度量由锥角和平坦图卡给出，顶点缩放通过 $l'_(i j)=e^{(u_i+u_j)/2}l_(i j)$ 定义离散共形变形；若每条边两侧对角和不超过 $pi$，则三角剖分称为 Delaunay。四面体、Császár 七顶点环面与十二顶点属二曲面分别给出 $chi=2,0,-2$ 的例子。
]

#theorem[曲面变分与传播][
离散 Gauss--Bonnet 公式为
$ sum_(i in V) K_i = 2 pi chi(M) + sum_(f in F) lr(pi - sum_(v in f) theta_v^f). $
故欧氏面相角和为 $pi$ 时右端为 $2 pi chi(M)$，而双曲结构下严格大于 $2 pi chi(M)$。曲率映射光滑，欧氏与双曲的全局雅可比分别为 $L^E,L^H$：$L^E$ 半正定、核为常向量且在零和子空间严格正，$L^H$ 在 Thurston 权下正定且非对角元非正。由此双曲曲率映射单射，欧氏曲率映射在相差常数向量意义下单射，相应 Calabi 势严格凸。顶点缩放取 $epsilon equiv 0,eta_k=l_k^2/2$ 时，Luo 能量的梯度为负角向量，并满足平移律与单环极值原理。

对带标记多面体度量的测地 Delaunay 三角剖分，Luo 曲面能量为单面能量之和加 $2 pi sum_v u_v$，其二阶微分矩阵具有精确余切公式，半正定且核为常向量。可容许序列若各顶点坐标或收敛或趋于 $+infinity$ 且至少一点收敛，则 Kouřimská 传播性质说明没有边的两端同时发散；Delaunay 条件进一步保证角收敛及面能量收敛。平面测地嵌入在内部顶点处离散曲率为零，且在角度一致非退化时链环邻居数至多为 $2 pi/epsilon$。
]
#proof[
Gauss--Bonnet 由逐面角和相加并注意每条边被两面计数得到。全局雅可比是各三角形雅可比按面相加，正定性由局部分块正定与曲面连通性推出。传播结论则比较相邻顶点的可容许性与 Delaunay 角不等式，从而排除发散沿边传播。
]

#theorem[多项式分割][
对 $bb(R)^d$ 中一有限族次数至多 $e$、维数至多 $k$ 的实代数簇 $Gamma$，任意整数 $D>=1$ 都存在非零实多项式 $P$，次数至多 $D$，使 $lr(\{P != 0\})$ 的每个连通分支至多与
$ C_1 abs(Gamma) D^{k-d} $
个成员相交，其中 $C_1$ 仅依赖于 $d,k,e$。再与 Milnor--Thom 的分支数估计 $O(D^d)$ 合并，可同时控制每个分支的关联数。$k=d$ 时取 $P=1$ 即得平凡情形；次数下界 $D>=1$ 与维数假设均不可放宽。
]
#proof[
随机选取次数不超过 $D$ 的多项式，用横截性估计零点集与各簇相交的概率并作删失，再用 Milnor--Thom 估计补集的分支数。边界例子说明次数为零或维数超界时结论失效。
]

== 欧氏空间中的锐角点集、距离球与边界几何

以下均在有限维实内积空间 $bb(R)^n$ 中讨论，内积记作 $chevron.l dot, dot chevron.r$，距离记作 $d$。

#definition[锐角点集][
设 $u, v, w in bb(R)^n$。若 $chevron.l u - v, u - w chevron.r > 0$，称角 $angle v u w$ 在顶点 $u$ 处为锐角；若三个顶点处的角均为锐角，称 $(u, v, w)$ 构成锐角三角形。集合 $S subset.eq bb(R)^n$ 称为锐角点集，若其中任意三个两两不同的点都构成锐角三角形。
]

极化恒等式

$ norm(u - v)^2 + norm(u - w)^2 - norm(v - w)^2 = 2 chevron.l u - v, u - w chevron.r $

把锐角性化为边长不等式，也说明平移与线性等距保持此性质，且锐角点集的任意子集仍为锐角点集。

#theorem[Danzer–Grünbaum 定理][
若 $S subset.eq bb(R)^n$ 为锐角点集，则 $S$ 有限且 $|S| <= 2^n$。
]
#proof[
极化恒等式把锐角条件写成边长不等式。对有限点集所在最小仿射子空间的维数归纳：用超平面把点集分到两侧，并在该超平面上比较各点的正交投影；严格不等式保证同一投影位置在每一侧至多出现一次，故上界逐步加倍。归纳基给出 $1$，于是得到 $2^n$。若 $S$ 无限，则任取其中 $2^n + 1$ 个点，所得有限子集仍为锐角点集，与上述界矛盾。
]

#definition[仿射 $k$-平坦与超平面][
实向量空间 $E$ 的非空仿射子空间 $H$ 称为 $k$-平坦，若其方向子空间维数为 $k$；余维为 $1$ 时称为仿射超平面。在有限维内积空间中，$H$ 为仿射超平面当且仅当存在非零 $u$ 与 $c in bb(R)$ 使 $H = lr(\{ x | chevron.l u, x chevron.r = c \})$；一般地，$k$-平坦可表示成 $n - k$ 个正交单位法向所定义的线性方程组的公共零点集。
]

若连通集 $B$ 与超平面 $H$ 不交，则 $B$ 严格落在由 $chevron.l u, x chevron.r < c$ 与 $chevron.l u, x chevron.r > c$ 给出的两个开半空间之一。进一步，$H$ 与连通集 $B$ 相交当且仅当它与 $op("conv") B$ 相交；这把一般的分离问题化为一维连续函数取值问题。

#definition[阿波罗尼奥斯球][
设 $z, t in E$，$alpha >= 0$，$alpha != 1$。轨迹 $lr(\{ x | d(x, z) = alpha d(x, t) \})$ 是以
$ c = z + frac(alpha^2, 1 - alpha^2) (z - t) $
为心、$ r = frac(alpha d(z, t), abs(1 - alpha^2)) $
为半径的球面，称为阿波罗尼奥斯球。当 $alpha = 1$ 时，等距轨迹退化为 $z t$ 的垂直平分超平面。
]

#theorem[阿波罗尼奥斯球的刻画][
当 $alpha >= 0$ 且 $alpha != 1$ 时，$x$ 位于上述球面当且仅当 $d(x, z) = alpha d(x, t)$，且 $z, t$ 的内、外调和分点构成该球的一条直径。若 $0 < alpha < 1$，则沿单位方向 $v$ 从 $t$ 出发的射线 $s |-> t + s v$（$s >= 0$）进入闭阿波罗尼奥斯球，当且仅当
$ sqrt(1 - alpha^2) d(z, t) <= chevron.l z - t, v chevron.r . $
等号对应相切，严格不等号对应非空弦段。
]
#proof[
将 $d(x, z)^2 - alpha^2 d(x, t)^2$ 配方即得球心与半径；两个调和分点在直线 $z t$ 上按 $alpha$ 内分与外分，其距离为 $2 r$。对射线 $x = t + s v$ 代入配方后得到关于 $s$ 的二次式，其存在非负根等价于给出的内积不等式。
]

距离和最小化给出另一基本结构：对非共线的有限点族 $p_i$，函数 $x |-> sum_i d(x, p_i)$ 有唯一极小点；若极小点不在点族中，则从它指向各 $p_i$ 的单位向量之和为零。三点情形的内点极小点由此满足三条射线两两夹角 $2 pi / 3$。

#theorem[圆盘并的欧拉–庞加莱界][
设 $omega subset bb(R)^2$ 为有限点集，$r >= 0$，$U = union.big_(x in omega) overline(B(x, r))$。记 $N_("cc")$ 为连通分支数，$N_("h")$ 为有界补分支数，$chi_("top")(U) = N_("cc") - N_("h")$。则
$ abs(chi_("top")(U)) <= 2 abs(omega) . $
此外，由严格空圆确定的平面 Delaunay 边数至多 $3 abs(omega)$。
]
#proof[
关键是空圆与角打包。每个洞中取极大空圆，其接触点属于 $omega$；不同接触点所张三角形的内部互不相交，而绕任一点的角度总和至多 $2 pi$，故洞数至多 $2 abs(omega)$。连通分支数不超过点数，便得到欧拉示性数的两界。对 Delaunay 边，在每个空圆内连接接触点，同一角度打包给出平面图估计 $3 abs(omega)$。
]

边界的定量控制可由一致锥性质得到：若开集 $Omega$ 的每个边界点附近都存在统一长度 $epsilon$ 与半角 $theta$ 的截锥落在 $Omega$ 内，则 $Omega$ 等于其闭包的内部；两个满足同一组参数的一致锥性质的开集，其 Hausdorff 距离小于由 $theta, epsilon$ 决定的阈值时，边界也在相应尺度下相互靠近。平面尖点
$ lr(\{ (x, y) in bb(R)^2 | 0 < x < 1 and abs(y) < x^2 \}) $
在原点不满足任何正角、正半径的一致锥性质，说明该条件不能省略。

== 欧几里得空间中的投影、曲线与离散构形

#definition[最近点投影与中轴][
设 $X$ 为度量空间，$S subset.eq X$。对 $x in X$，称
$ Pi_S(x) = lr(\{ p in S | forall q in S,\ d(x,p) <= d(x,q) \}) $
为 $x$ 到 $S$ 的最近点集。若 $Pi_S(x)$ 为单点集，则称 $x$ 属于 $S$ 的唯一最近点域 $U(S)$；至少有两个最近点的点集记为 $Sigma_0(S)$，其闭包称为中轴。$S$ 到 $Sigma_0(S)$ 的扩充距离下确界称为中轴到达半径。
]

#theorem[正规性与最近点投影][
设 $V$ 为完备实内积空间，则非空闭凸集 $C$ 满足 $U(C)=V$。进一步设 $V$ 为真实内积空间、$S$ 为非空闭集：若开 $r$-管状邻域含于 $U(S)$，则最近点投影在其中连续；若 $B(x_0,R) subset.eq U(S)$，则邻近 $S$ 的正规向量满足二次投影估计，且投影在任意给定精度下满足 $lr((1+epsilon))$ 型二次不等式。若中轴到达半径至少为 $R$，则 $S$ 与半径小于 $R$ 的开球的非空交可缩。
]

#definition[平面曲线的曲率与渐屈线][
设 $gamma$ 为定向欧氏平面中的正则 $C^2$ 曲线，$T=norm(gamma')^(-1) gamma'$ 为单位切向量，$N$ 为其逆时针旋转四分之一圈所得单位法向量。称
$ kappa(t) = frac(op("det")(gamma'(t), gamma''(t)), norm(gamma'(t))^3) $
为有向曲率；在 $kappa(t) != 0$ 处，称 $gamma(t)+kappa(t)^(-1) N(t)$ 为渐屈线。对简单闭分段 $C^2$ 正则曲线，称光滑弧上的曲率积分与各角点外转角之和为全转数。
]

#theorem[Frenet--Serret 公式与全转数][
在正则 $C^2$ 点，单位切向量的导数为 $norm(gamma'(t)) kappa(t) N(t)$；有向曲率在保向等距变换与保向 $C^2$ 重参数化下不变。沿正则 $C^2$ 弧，由三点构成的面积—弦长比所得曲率极限等于 $abs(kappa(t_0))$。任一简单闭分段 $C^2$ 正则平面曲线的总光滑曲率与总外转角之和的绝对值等于 $2 pi$。若总光滑曲率为零，则曲线至少有两个非零转角角点；若不含尖点，则至少有三个这样的角点。
]

#theorem[平面 Lipschitz 原理][
设 $R subset.eq bb(R)^2$ 为有界可测集，其拓扑边界由 $[a,b]$ 上连续且欧氏变差不超过 $L$ 的曲线覆盖。则 $R$ 中整格点数与其面积之差仅依赖于 $L$，并满足统一的显式上界；在包含 $R$ 全部整格点的任意有限格点集中筛选后，所得计数与面积之差同样受此上界控制。更精确地，上述曲线至多经过 $4 lr((floor(L)+1))$ 个半开单位格。若边界由 $K$-Lipschitz 曲线参数化，则误差界与曲线长度同阶。
]

#proof[
关键想法是让单位格网把面积与格点计数联系起来。变差有界的曲线在每个格中的穿越次数受总变差控制，故与边界相交的格数有上述统一上界；不触及边界的格，其格点数与面积完全一致，误差只来自边界格，逐格相加即得结论。有限格点集的筛选只删去不含 $R$ 中格点的项，不改变差值。对 $K$-Lipschitz 曲线，变差由上界 $K(b-a)$ 控制，因而误差界与弧长同阶。
]

作为直接推论，对 $a<=b$、$c<=d$ 与 $epsilon>=0$，闭矩形 $[a,b] times [c,d]$ 的闭 $epsilon$-增厚面积为
$ (b-a)(d-c) + 2 epsilon lr((b-a)+(d-c)) + pi epsilon^2. $
特别地，$[1,4] times [-2,0]$ 经 $epsilon=2$ 增厚后的面积为 $26+4 pi$。

对有限向量组 $a=(a_1,dots.h,a_m)$，最小高是各向量到其余向量张成子空间距离的最小值，并与由 Gram 行列式平方根给出的平行多面体体积共同控制线性组合的系数界与底乘高关系。由此得到等距逼近定理：在 $n$ 维实内积空间中，直径不超过 $M$ 的有界集上的 $delta$-粗糙等距映射在 $delta<=M$ 时可由仿射等距以显式维数常数乘 $sqrt(delta M)$ 的误差一致逼近；该指数最优，且尺度条件 $delta<=M$ 不可省略。

平面构形方面，非奇异对称圆锥曲线满足 $p^T M p=0$，其对偶切线条件为 $l^T op("adj")(M) l=0$，在特征不为 $2$ 的域上给出 Pascal 与 Brianchon 定理；顶点与对边顺时针三等分点连线的交点构成面积为原三角形 $1 / 7$ 的内三角形。有限平面一般位置点集的凸 $n$ 边形 Ramsey 数 $r_n$ 满足 $2^(n-2)<=r_n$ 且 $r_4=4$。类似地，紧集族的有限维横截紧性原理、幂图的 Lloyd 交替极小化之二次下降，以及三维欧氏空间的任意二染色必含给定边长的单色等边三角形等结果，共同展示了距离与凸性在连续和离散几何中的相互作用。

== 欧氏空间中的旋转、体积与离散几何

#definition[三维旋转与角向量][
对单位向量 $n in bb(R)^3$ 与 $theta in bb(R)$，令
$ R(n, theta) = I_3 + sin theta * cal(J)(n) + (1 - cos theta) * cal(J)(n)^2, $
其中 $cal(J)(n)$ 是由 $x mapsto n times x$ 给出的反对称矩阵；此即绕轴 $n$ 转角 $theta$ 的罗德里格矩阵。对 $v in bb(R)^3$，角向量映射定义为
$ v mapsto cases(I_3 & v = 0, R(v / norm(v), norm(v)) & v != 0). $
]

#theorem[旋转的谱与球面参数化][
设 $norm(n)=1$。则 $R(n,theta) in "SO"(3)$，且
$ op("tr") R(n,theta) = 1 + 2 cos theta. $
当 $cos theta=1$ 时它是恒等矩阵；否则其固定子空间恰由 $n$ 张成。旋转矩阵满足共轭等变性 $Q R(n,theta) Q^T = R(Q n,theta)$（$Q in "SO"(3)$）。每个 $R in "SO"(3)$ 都是某个反对称矩阵的指数，并可取旋转角 $theta in [0,pi]$；角向量映射在开球 $norm(v)<pi$ 上单射，在闭球 $norm(v)<=pi$ 上满射到 $"SO"(3)$，且把边界球面上的点 $pi n$ 与 $-pi n$ 映为同一旋转。单位四元数经半角公式给出同一覆盖。
]

对平面区域 $D subset [0,infinity) times bb(R)$，以 $(r,z)$ 表示径向与轴向坐标，定义绕 $e_2$ 轴的旋转体
$ Omega(D) = lr(\{ x in bb(R)^3 | (sqrt(x_0^2+x_1^2), x_2) in D \}); $
若其平面投影面积有限且为正，则径向质心为
$ overline(r)(D) = frac(integral_D r dif cal(L)^2, cal(L)^2(D)). $

#theorem[帕普斯体积定理][
若 $D subset [0,infinity) times bb(R)$ 为紧区域，则
$ cal(L)^3(Omega(D)) = 2 pi integral_D r dif cal(L)^2(r,z) = 2 pi overline(r)(D) cal(L)^2(D). $
对柱壳 $D=lr(\{ (r,z) | r(z) <= r <= s(z), z in [a,b] \})$，此式化为
$ cal(L)^3(Omega(D)) = pi integral_a^b (s(z)^2 - r(z)^2) dif z. $
绕同一轴旋转角扇区所得体积按转角在 $2pi$ 中的比例缩放；零转角时体积为零。
]

#proof[
关键是在柱坐标下分层积分。固定轴向坐标 $z$ 后，角向积分只贡献一个常数因子 $2pi$，而面积元为 $r dif r dif z$；对 $r$ 从内径到外径积分便得到平方差公式。将一阶矩除以面积，即由质心的定义得到 $2pi overline(r)(D) cal(L)^2(D)$ 的形式。
]

线段图的边长与端点控制给出基本距离估计：同一边上两参数点距离为参数差与边长的乘积，两条线段上点间距离不超过四端点两两距离的最大值；但端点最小距离不构成线段距离下界，交叉对角线即反例。共线点的有向整比与分比由内积投影定义，且 $kappa_(A B)(P)+kappa_(B A)(P)=1$；由此得到泰勒斯截线定理及其逆、相似三角形判别。华莱士–西姆松定理断言，三角形的三边垂足共线当且仅当该点位于外接圆上。

在光滑几何中，紧 $C^2$ 嵌入子流形具有严格正的 Federer 可达半径，最近点投影在相应管道内可微，并在子流形基点上的导数等于切空间正交投影；球面与仿射子空间给出标准例子。接触域的外法向、平均曲率及内接、外接半径满足比较关系，平面椭圆展示 $R_1<R_2$ 时域不必为球。三维中，绕任意两条异面直线的旋转生成整个保向等距群；由超平面反射生成的球面反射群，其模型室中的闭台球路径周期量化为 $2 pi j/k$，其中 $k$ 整除群阶。

对实内积仿射空间中的任意 $n+1$ 点组 $p=(p_0,dots.h,p_n)$，若各点仿射无关，记 $op("vol")_n(p)$ 为通常的 $n$ 维体积，否则令其为零。

#theorem[单纯形体积与凯莱–门格尔公式][
$op("vol")_n(p)$ 在重新编号、平移与仿射等距下不变；它非负，且严格为正当且仅当各点仿射无关。对任意点组恒有
$ ((n!) op("vol")_n(p))^2 = op("det")(chevron.l p_i - p_0, p_j - p_0 chevron.r)_(i,j), $
以及 Cayley–Menger 行列式恒等式；$n=2$ 时化为海伦公式，$n=3$ 时给出四面体体积公式。平方体积是点坐标的光滑函数，其顶点梯度由底单纯形体积与正交投影距离确定。
]

#theorem[无穷小刚性与 Asimow–Roth 判据][
设 $V$ 是有限维实内积空间，且 $u:V -> V$ 不预设线性或连续。若对所有 $x,y$ 有
$ chevron.l u(x)-u(y), x-y chevron.r = 0, $
则存在唯一的斜对称线性算子 $A$ 与向量 $b$，使 $u(x)=A x+b$。因此 $d$ 维情形的无穷小刚体运动空间维数为 $binom(d+1,2)$。对杆关节框架 $(G,p)$，Asimow–Roth 刚度算子定义为
$ R_(G, p) u(e) = chevron.l p_i-p_j, u(i)-u(j) chevron.r, $
其核是无穷小挠动空间；框架无穷小刚性当且仅当每个挠动都由环境无穷小刚体运动限制而来。顶点仿射张成空间时，完全框架总是无穷小刚性的，而平凡挠动空间维数为 $d(d+1)/2$。
]

平面离散几何的两个经典界是：任一有限非共线点集至少确定 $2 floor(abs(Q)/2)$ 个斜率方向；其非平凡平行覆盖的极大基数至少 $(abs(Q)+1)/2$。此外，$bb(R)^3$ 的任意二染色都含任一给定非共线三角形的单色等距副本，而平面条带染色可避开单位等边三角形；$2r$ 分离平面点集的远场 Riesz 和由 $zeta(s-1)$ 统一控制，匀速平面运动的避障条件可线性化为两个半平面的析取，任意非空开真子集有二进制立方体的 Whitney 分解。

== 欧氏空间中的全偶点集、共圆与仿射格拉斯曼流形

#definition[全偶点集与高度刚性][
设 $S subset bb(R)^d$ 为有限非空点集。对每个射影方向 $ell$，记 $N_ell(S)$ 为与 $S$ 相交且垂直于 $ell$ 的仿射超平面数，$L_ell(S)$ 为与 $S$ 相交且平行于 $ell$ 的仿射直线数。若所有 $N_ell(S)$ 为偶数，称 $S$ 全偶；若 $S$ 仿射张成 $bb(R)^d$ 且所有 $L_ell(S)$ 为偶数，称其线全偶。若方向 $ell$ 恰由 $S$ 中唯一无序点对确定，称其单定。平面有限集 $A$ 上的高度 $z$ 称为容许，若 $q-p=c(s-r)$ 且 $c != 0$ 推出 $z(q)-z(p)=c(z(s)-z(r))$；若每个容许高度皆来自仿射函数，称 $A$ 高度刚性。将 $a in A$ 映为 $(a,z(a))$，得到 $bb(R)^3$ 中的提升点集。
]

单定方向给出奇偶障碍，平面与三维情形分别有四线与四平面下界。全偶性对仿射同构、等距嵌入与容许提升封闭，并受中心对称与共面条件限制。三维中两个公开猜想分别排除有限全偶点集与仿射张成空间的线全偶点集，其蕴涵关系已经建立。单位正方形在对角方向有三个投影值，故非全偶。

设 $n$-单形 $s$ 的顶点为 $a_0, dots, a_n$，内点 $M$ 的重心坐标为 $lambda_i$。令
$ C_i = sum_(j != i) frac(lambda_j, 1-lambda_i) a_j . $
则 $C_i$ 位于第 $i$ 个对面，且 $a_i,M,C_i$ 共线，并有
$ frac(op("dist")(M,C_i), op("dist")(M,a_i)) = frac(lambda_i, 1-lambda_i) . $
以 $M$ 及所有 $C_j$（$j != i$）为顶点所得子单形记为 $T_i$，以全体 $C_i$ 为顶点者称为切瓦单形。

#theorem[切瓦子单形的体积公式][
设 $n >= 1$，$M$ 为 $n$-单形 $s$ 的内点，$lambda_i$ 为其重心坐标。则
$ op("Vol")(T_i) = op("Vol")(s) (1-lambda_i) product_(j=0)^n frac(lambda_j, 1-lambda_j) . $
当 $n >= 2$ 时，切瓦单形的体积为
$ op("Vol")(s) n product_(j=0)^n frac(lambda_j, 1-lambda_j) , $
且各 $T_i$ 的体积之和等于该值。
]

体积公式由顶点替换与径向缩放的体积律得到：替换第 $i$ 个顶点使有向体积乘以相应重心坐标，而从同一顶点缩放的体积比等于各缩放因子之积。标准正交四面体的质心所对应的切瓦单形体积为 $frac(1,162)$。

同一球面上的点集称共球，二维情形称共圆。任一非空共圆集有球心位于其仿射包内的外接球；三个非共线点共圆；共圆性在仿射等距下不变，且两圆至多交于两点。四共圆点中，若两点位于一条对角线的严格两侧，则另一组对角之和为 $pi$，且同弦同侧的圆周角相等。球面反演把不过中心的直线化为过中心的圆；当反演中心同时位于点集的仿射包与外接球上时，其余点被映为共线集；对不经过中心的共面共圆集，反演保持共圆性。

#theorem[Miquel 共点定理][
平面上，设 $A,B,C$ 不共线，分别在三条边上取异于顶点的 $P_(a b),P_(a c),P_(b c)$，则过 $A,P_(a b),P_(a c)$、$B,P_(a b),P_(b c)$、$C,P_(a c),P_(b c)$ 的三个圆共点。三维中，若七个处于一般位置的点 $r,r_a,r_b,r_c,r_(a b),r_(a c),r_(b c)$ 使
$ lr(\{ r,r_a,r_b,r_(a b) \}), quad lr(\{ r,r_a,r_c,r_(a c) \}), quad lr(\{ r,r_b,r_c,r_(b c) \}) $
分别共圆，则过 $r_a,r_(a b),r_(a c)$、$r_b,r_(a b),r_(b c)$、$r_c,r_(a c),r_(b c)$ 的三个圆共点；当这三圆互异时公共点唯一。
]

平面情形可将圆反演为直线，三维情形则把相应平面圆化归为直线交会关系。

称平面有限点集泛型，若其无三点共线且不同点的横坐标互异。按横坐标递增排列后，相邻弦斜率递增的序列称杯，递减者称帽；杯、帽均对取子集遗传，且二者交至多两点。每个三元泛型集或为三杯，或为三帽；同一杯或帽中所有弦的斜率随包含关系严格单调。

#theorem[第二 Erdős--Szekeres 定理][
设 $op("ram")_c(k,l)$ 为不含 $k$-杯且不含 $l$-帽的泛型有限点集的最大基数。对任意整数 $k,l >= 2$，
$ op("ram")_c(k,l) = binom(k+l-4, k-2) . $
]

上界由共端点延拓二分与分离并集粘合归纳得到，下界由相应的杯帽自由集给出；平移可保证分离条件。共端点的杯与帽之并处于凸位置，并可拼成凸 $(k+l+2)$-边形；分离及端点延拓情形同理。

#definition[仿射格拉斯曼流形][
记 $op("Aff")_k(bb(R)^d)$ 为 $bb(R)^d$ 中所有非空 $k$ 维仿射子空间所成空间。每个 $L$ 由方向子空间 $V$ 与唯一正交基点 $a in L inter V^perp$ 表出。赋予度量
$ op("dist")(L_1,L_2) = norm(P_(V_1)-P_(V_2)) + norm(a_1-a_2) , $
其中 $P_V$ 为正交投影，第一项取算子范数。
]

此空间完备且闭球紧；欧氏等距在其上等距作用，平移为双 Lipschitz。标准形式给出到方向 Grassmann 空间与基点积度量的等距嵌入。对仿射直线，以方向 $op("span")(e_0+v)$ 与截距 $w$ 参数化，其中 $v,w in bb(R)^(d-1)$，得到局部坐标图；它在有界球上与逆均 Lipschitz，并覆盖小闭球。结合欧氏球的盒计数，方向空间与仿射直线空间的盒维数分别为 $d-1$ 与 $2(d-1)$。

欧氏等距 $g$ 唯一分解为 $g(x)=R(g)x+t(g)$，其中 $R(g)$ 为正交变换；纯平移构成闭正规子群。若子群 $G <= op("Isom")(bb(R)^k)$ 的作用真不连续且余紧，称 $G$ 为晶体群；真不连续等价于 $G$ 在紧开拓扑下离散。

#theorem[欧氏晶体群的平移格][
晶体群的有限指数子群仍为晶体群。若晶体群全由平移构成，则其平移向量构成 $bb(R)^k$ 中的满秩 $bb(Z)$-格，且该群同构于 $bb(Z)^k$。交换的余紧子群必定全由平移构成；特别地，交换晶体群全为平移，其平移向量形成满秩格。
]

证明要点是平移核给出唯一的正交线性部分；交换性与余紧性迫使线性部分平凡，而离散且余紧的平移集必生成满秩格。

== 欧氏距离几何中的等边集、费马点与圆定理

设 $X$ 为度量空间，距离记为 $d$。对子集 $A subset.eq X$，记
$ Delta(A) = \{ d(x,y) | x,y in A, x != y \} $
为距离集，$Delta_2(A)$ 为平方距离集。若 $A$ 有限且 $abs(Delta_2(A)) = s$，称 $A$ 为有限 $s$-距离集；此性质对相似与全等变换不变。对有限点集 $P$，令 $m_P(r)$ 为满足 $x != y$ 且 $d(x,y)=r$ 的有序对 $(x,y) in P times P$ 的个数，并定义 $k$ 阶距离能量
$ E_k(P) = sum_(r in Delta(P)) m_P(r)^k . $
由 Hölder 不等式，
$ abs(Delta(P)) >= frac((abs(P)^2 - abs(P))^(k / (k - 1)), E_k(P)^(1 / (k - 1))) . $
取 $k=2$ 即得 Cauchy–Schwarz 型下界；Erdős 的不同距离数猜想及其高阶矩版本可由此化为能量界问题。Lenz 的正交圆构造说明朴素的二阶能量界在四维及以上失效。

在 $R[X_1, ..., X_d]$ 中令 $xi_0 = sum_(i=1)^d X_i^2$，并记 $P_s(R,d)$ 为所有 $xi_0^(lambda_0) X^mu$ 的 $R$-线性张成，其中 $lambda_0 + abs(mu) <= s$。

#theorem[距离多项式的绝对界][
设 $d>0$、$s>0$。则 $P_s(R,d)$ 的秩等于
$ binom(d+s, s) + binom(d+s-1, s-1) . $
若 $X subset.eq bb(R)^d$ 的平方距离集有 $s$ 个元素，则 $X$ 有限且
$ abs(X) <= binom(d+s, s) + binom(d+s-1, s-1) . $
]

#proof[
每个 $m$ 重距离因子乘积都属于 $P_m$。在点集上的赋值矩阵若行数超过多项式空间的秩便线性相关，而核中多项式在诸点处的消失条件给出矛盾；秩—零化度定理遂给出上述上界。
]

若距离空间中任意两个不同点距离恒为 $r>0$ 的集合称为等边集，空间 $X$ 的等边维数 $e(X)$ 是等边子集基数的上确界。对实数 $2 <= p <= 4$ 与非负整数 $n$，以 $L_p^n$ 表示实 $ell_p$ 空间，则
$ e(L_p^n) = n + 1 . $
$p=2$ 时，以一点为原点并单位化其余 $k$ 个向量，所得 Gram 矩阵为 $frac(1,2)(I_k + J_k)$，其秩为 $k$，故 $k<=n$；当 $2<p<4$ 时，Lévy–Schoenberg 积分表示给出的核为负定核，从而限制了点集的基数，$p=4$ 由极限得到，下界则由正则单纯形给出。$p=1$ 时交叉多面体的 $2n$ 个顶点给出 Kusner 猜想的相应下界；一般 $p>=1$ 时正则单纯形给出 $n+1$ 个点。有限维实赋范空间中的等边集至多有 $3^d$ 个点（$d$ 为维数），而可分无限维希尔伯特空间含有无限等边集。

设 $X$ 为实赋范空间，对有限族 $p_i in X$ 定义
$ F_p(x) = sum_i norm(x - p_i), quad cal(L)(p) = \{ x in X | F_p(x) <= F_p(y) "对所有" y \} . $
在实内积仿射空间中，若点 $P_0$ 到 $A,B,C$ 的三条射线两两成 $2 pi / 3$ 角，则称 $P_0$ 为严格费马点。

#theorem[费马—托里拆利判据][
设 $x_0$ 不等于任何 $p_i$。则 $x_0 in cal(L)(p)$ 当且仅当对每个 $i$ 存在连续线性泛函 $phi_i$，满足 $norm(phi_i)=1$、$phi_i(p_i-x_0)=norm(p_i-x_0)$ 且 $sum_i phi_i=0$。存在这样的平衡族时，
$ cal(L)(p) = inter.big_(i) \{ y in X | phi_i(p_i-y)=norm(p_i-y) \} . $
在内积仿射空间中，严格费马点若存在则唯一极小；若某顶角不小于 $2 pi / 3$，则相应顶点是唯一极小点。
]

#proof[
对凸函数 $F_p$ 在 $x_0$ 处取方向导数；范数的次微分由满足等式条件的连续线性泛函给出，而总和为零恰好等价于所有方向导数非负。每个集合 $\{ y | phi_i(p_i-y)=norm(p_i-y) \}$ 都是凸锥的平移，其交即全体极小点。内积情形由余弦定理直接验证角度条件。
]

在复平面中取 $zeta_6 = exp(i pi / 3)$，令 $u = zeta_6(B-A) + overline(zeta_6)(C-A)$，并令 $P_0 = A + s u$，其中 $s$ 为第一重心坐标。当三内角均不超过 $2 pi / 3$ 时，$P_0$ 是极小点且最小总长度为 $norm(u)$；三内角均严格小于 $2 pi / 3$ 时，$P_0$ 为严格费马点。在边界三角形 $(0, 1, e^(2 pi i / 3))$ 上，该点坍缩到 $2 pi / 3$ 所在顶点，说明严格条件不能放宽。

对 $C^1$ 曲线 $c$，平方根速度变换为
$ q(t) = norm(c'(t))^(-1/2) c'(t) $
（零速度处取 $0$），其逆为 $w |-> norm(w) w$。相同的 $q$ 只差一个平移地决定曲线。记 $D_T h = norm(c')^(-1) h'$，并以 $(D_T h)_t$、$(D_T h)_n$ 表示其沿单位切向与法向的分量。

#theorem[平方根速度的拉回等距][
沿正则曲线 $c$ 取变分 $h,k$，令 $delta_h q$ 为 $q$ 沿 $h$ 的方向导数。则
$ integral chevron.l delta_h q(t), delta_k q(t) chevron.r dif t = integral lr(frac(1,4) chevron.l (D_T h)_t, (D_T k)_t chevron.r + chevron.l (D_T h)_n, (D_T k)_n chevron.r) dif t . $
]

#proof[
将 $q(t)=norm(c'(t))^(-1/2)c'(t)$ 关于参数变分求导，并把 $h'$ 分解为切向与法向分量。代入向量平方根变换的微分公式后，切向与法向项的系数分别为 $1/4$ 与 $1$。该等式在刚性运动和保向重参数化下保持不变。
]

对 $n>=1$，令 $Q_n = I_(n+2) - frac(1,n) J_(n+2)$，其二次型为
$ Q_n(b) = sum_(j=0)^(n+1) b_j^2 - frac(1,n) lr(sum_(j=0)^(n+1) b_j)^2 . $

#theorem[笛卡尔圆定理与花形曲率][
若 $bb(R)^n$ 中 $n+2$ 个超球两两相切，其曲率向量 $b$ 满足 $Q_n(b)=0$，即
$ lr(sum_(j=0)^(n+1) b_j)^2 = n sum_(j=0)^(n+1) b_j^2 . $
$n=2$ 时即经典笛卡尔圆定理；两圆 $c_1,c_2$ 的切线旋量是满足 $u^2 = (z_2-z_1)/(r_1 r_2)$ 的复数。对中心圆外 $n>=3$ 个依次相切花瓣圆组成的花形，设步角为 $theta_i$、花瓣曲率为 $kappa_i$、中心曲率为 $kappa_infinity$，则
$ upright("cot") (theta_i / 2) = sqrt(lr((kappa_i/kappa_infinity + 1)(kappa_(i+1)/kappa_infinity + 1) - 1)) . $
奇数与偶数 $n$ 的曲率分别满足 Mathews–Zymaris 方程；$n=3$ 时即为笛卡尔关系。
]

#proof[
将相邻两圆圆心与中心圆心构成的三角形投影到中心连线，利用两圆相切条件得到半角余切公式。对全部步角求和，利用其总和为 $2 pi$，并按 $n$ 的奇偶消去正负项，即得相应曲率方程；$n=3$ 时正是经典二次恒等式。
]

== 欧氏空间中的垂心单形、可见性与格点几何

设 $E$ 为欧氏仿射空间，$s$ 为 $n$ 维单形。若其 $n+1$ 条高共点于仿射包内，则称 $s$ 为垂心单形。该性质在顶点重编号、仿射等距及限制到包含它的仿射子空间下不变；任意三角形均为垂心单形。对 $(m+2)$-单形还考虑其 Monge 点。垂心性等价于每条边与对边 $(n-2)$-面的每条边正交（$n=1,2$ 时自动成立）。

#theorem[垂心单形的 Monge 几何][
对 $(m+2)$-单形，$s$ 为垂心单形当且仅当 Monge 点位于每条高线；此时它是高线的唯一公共点。垂心单形的所有面均垂心；进一步，垂心 $(m+3)$-单形中，任一顶点在对面仿射包上的正交投影等于该面的 Monge 点。另一方面，任意欧氏 $n$-单形闭内部的 $n$ 维 Hausdorff 测度质心等于其顶点质心。
]

设 $P$ 为实向量空间中的有限点集。若线段 $p q$ 的内部不含 $P$ 中其他点，则称 $p,q$ 在 $P$ 中可见。若 $S subset.eq P$ 内任意两点在 $P$ 中可见，称 $S$ 成对可见；若 $op("conv")(S) inter P = S$，称 $S$ 为 $P$ 的岛；势为 $k$ 且处于凸位置的岛称为 $k$-孔。共线三点至多两点能属于成对可见子集；而最近阻挡点定理表明，任给 $p,q in P$，线段 $p q$ 上存在距 $p$ 最近的可见点。

#theorem[平面点集的岛与孔][
每个有限平面点集 $P$ 都含有每个势 $m <= |P|$ 的岛；若 $P$ 不共线，则含有 $3$-孔，且任意 $k$-孔在 $P$ 中成对可见。
]

大线大团猜想与邻域岛猜想刻画了相应的极值权衡，仍是公开问题。

若度量空间中集合的两两距离均为整数（相应地，有理数），则称其为整距集（有理距集）。有限有理距集可统一乘以正整数化为整距集；等距保持整距性与有理性。

#theorem[整距集的 Anning–Erdős 定理][
平面中的无限整距集必共线。更一般地，对平面中非共线三点 $A,B,C$，到三点距离均为整数的点集有限，其大小至多为 $4(floor(op("dist")(A,B))+1)(floor(op("dist")(A,C))+1)$。
]

四锚点平面定位中，平方伪距方程消去钟差后化为 $3 times 3$ 线性方程组；系数矩阵非奇异时位置与钟差唯一恢复，而矩形锚点可给出奇异矩阵及两个不同解。

实 $k$ 元组 $a=(a_i)$ 满足弱多边形不等式，若 $a_i >= 0$ 且 $2 a_i <= sum_j a_j$；将不等号改为严格且要求 $a_i > 0$，得严格多边形不等式。

#theorem[平面多边形链的实现][
对 $k >= 3$，$a$ 是平面 $k$-边形的边长组当且仅当它满足弱多边形不等式；严格情形下，可实现为非退化边且顶点不共线的 $k$-边形，当且仅当它满足严格不等式。给定 $n$ 根候选棍，能选出 $k$ 根组成平面 $k$-边形当且仅当某个 $k$ 元子集满足弱不等式；按升序排列后，这又等价于某连续 $k$ 个序统计量满足该不等式。
]

令 $H_d = lr(\{ x in bb(R)^(d+1) | sum_i x_i = 0 \})$，根格 $A_d = bb(Z)^(d+1) inter H_d$，其对偶格 $A_d^*$ 由 $H_d$ 中所有满足 $x_i-x_j in bb(Z)$（对一切 $i,j$）的 $x$ 组成。令 $v^{(i)}$ 的第 $i$ 个坐标为 $1-1/(d+1)$，其余坐标为 $-1/(d+1)$，则 $v^{(i)} in A_d^*$ 且平方范数为 $d/(d+1)$。

#theorem[$A_d^*$ 的 Voronoi 几何][
根格 $A_d$ 在 $H_d$ 中的余体积为 $sqrt(d+1)$，对偶格 $A_d^*$ 的闭 Voronoi 胞腔体积为 $1/sqrt(d+1)$。$A_d^*$ 中任意非零向量的平方范数至少为 $d/(d+1)$，等号仅在 $v^{(i)}$ 或 $-v^{(i)}$ 处取得；其覆盖半径为 $sqrt(d(d+2)/(12(d+1)))$，达到此距离的深洞恰为模 $1$ 均匀分布的点，即经整数平移与坐标置换后，各坐标同余于 $c + j/(d+1)$（$j=0$ 到 $d$ 取遍）。
]

最后，设 $U subset.eq bb(R)^n$。在边界点 $y$ 与尺度 $r>0$ 处，若存在 $V in op("SO")(n)$，使以 $y$ 为中心、以 $V$ 的列为标架的坐标圆柱 $Q_r^V(y)$ 内的边界被距中面 $delta r$ 的薄层夹住，且薄层上方完全属于 $U$，则称 $V$ 为平坦标架；若每个边界点与每个 $r in (0,R]$ 均有这样的标架，其中 $0<delta<1$，则称 $U$ 为 $(delta,R)$-Reifenberg 平坦域。

#theorem[Reifenberg 平坦域的边界与分离][
取 $delta_1 = 10^(-8)$。对 $n >= 2$，平坦域的外部补集仍平坦；半空间是平坦域，而正交象限楔在 $delta <= 1/4$ 时不是平坦域。当 $delta <= delta_1$ 时，两个互不相交的 $(delta,5R)$-平坦域在边界近点处的尺度为 $r$ 时，其外法向几乎相反；三个两两不相交的 $(delta,10R)$-平坦域不可能在同一尺度下同时与一个球相截。
]

== 欧氏空间中的管状几何、直纹曲面与极值构形

#definition[程函函数与管状回缩][
设 $V$ 为有限维实内积空间，$phi: V -> bb(R)$。对 $h in bb(R)$ 与 $R>0$，记水平集与开管
$ Gamma_h = lr(\{ x in V | phi(x)=h \}), quad U_R = lr(\{ x in V | abs(phi(x))<R \}). $
若 $phi$ 在开集上可微且处处满足 $norm(nabla phi(x))=1$，则称它为程函函数。此时定义最近点回缩、水平收缩与平移：
$ P_phi(x)=x-phi(x) nabla phi(x), quad R_(phi,h)(x)=x-h nabla phi(x), quad S_(phi,h)(y)=y+h nabla phi(y). $
]

#theorem[法射线恒常性与平行水平集][
设 $phi$ 在开集 $U$ 上二次连续可微且为程函函数。则任意完全位于 $U$ 内的法射线 $gamma(t)=y+t nabla phi(y)$ 上，$nabla phi$ 恒定，且 $phi(y+t nabla phi(y))=phi(y)+t$。若 $phi$ 在 $U_R$ 上连续并保持上述正则性，则对 $abs(h)<R$，$R_(phi,h)$ 与 $S_(phi,h)$ 互逆，故 $Gamma_h$ 同胚于 $Gamma_0$。又若 $abs(phi(x)) <= norm(x-y)$ 对所有 $y in Gamma_0$ 成立，则 $P_phi(x)$ 是 $Gamma_0$ 的最近点；当最近点唯一或管的半径不超过触及半径时，它就是最近点投影。
]
#proof[
对 $norm(nabla phi)^2=1$ 求导，得 $D(nabla phi)(x)(nabla phi(x))=0$，这迫使梯度沿法射线恒定，第二式随即由积分得到。两水平集映射的复合为恒等映射；最近点性质则比较 $x$ 到任意 $y in Gamma_0$ 的距离与到 $P_phi(x)$ 的距离即可。
]

当 $phi$ 为程函函数时，$P_phi=I-nabla phi times.o nabla phi$ 对称、幂等且迹为 $d-1$；由此可定义切向梯度、切向散度与曲面拉普拉斯算子。在二次连续可微的程函管中，最近点延拓在零水平集上保持切向导数，其欧氏散度与拉普拉斯分别等于原函数的切向散度与 Laplace–Beltrami 算子。球面的内蕴测地距离为
$ d_(S_r)(x,y)=r op("arccos")(frac(lr(chevron.l x, y chevron.r), norm(x) norm(y))), $
关于尺度齐次；在半径为 $r$ 的圆周上，它只依赖于夹角差，并在夹角差不超过 $pi$ 时等于弧长 $r abs(theta_1-theta_2)$。

#proposition[环面与平面曲线的管状模型][
设 $R>0$、$0<r<R$，令 $rho=sqrt(x_0^2+x_1^2)$，$s_R=sqrt((rho-R)^2+x_2^2)$，$phi_(R,r)=s_R-r$。在子焦域 $lr(\{ rho>0, s_R>0 \})$ 上，$phi_(R,r)$ 实解析，$nabla phi_(R,r)$ 是单位外法向，环向与极向单位切向量同它组成正交标架；主曲率为 $kappa_eta=1/s_R$ 与 $kappa_theta=(rho-R)/(rho s_R)$，相应的管雅可比分解为 $(1-phi_(R,r) kappa_theta)(1-phi_(R,r) kappa_eta)$。在环面 $phi_(R,r)=0$ 上，$kappa_eta=1/r$ 且 $kappa_theta<kappa_eta$。对平面正则闭曲线，在 $R abs(kappa)<1$ 的开管内有符号距离 $phi$，其梯度为外法向，且 Hessian 满足
$ H_phi T=frac(kappa, 1+h kappa)T, quad H_phi N=0. $
于是沿弧长定义的输运波 $u(x,t)=g(s(theta(x))-t)$ 在法向上恒定，并满足相应的平流方程。
]

三维特殊欧氏群 $"SE"(3,bb(R))$ 是 $"SO"(3,bb(R))$ 与 $bb(R)^3$ 的半直积，借助 $4 times 4$ 齐次矩阵得到忠实表示；六维螺旋向量 $(omega,v)$ 的伴随作用与余伴随作用保持虚功配对，并使 Klein 互易积保持不变。

平面中，中心方形在二面体群 $D_4$ 下不变，圆盘与方形的交面积有精确内点值 $pi r^2$ 及角点、边界附近的上下界。尺规构造以过两不同点的直线和圆心半径定圆为基本曲线：$k$ 步后所绘曲线数不超过 $k$，非退化直线至多交于一点，两圆至多交于两点；等边三角形的第三顶点可在两步内作出。

#theorem[直纹曲面的非正高斯曲率][
设 $c,d: bb(R)->bb(R)^3$ 为 $C^2$ 曲线，直纹面为
$ X(t,v)=(1-v)c(t)+v d(t). $
若法向量 $nu=X_t times X_v$ 非零，则高斯曲率满足
$ K(t,v)=-frac([c'(t),d'(t),d(t)-c(t)]^2, norm(nu(t,v))^4) <= 0. $
因此直纹曲面没有椭圆点；第二基本形式沿直母线方向的系数为零，其行列式非正。
]
#proof[
固定 $t$ 时 $X(t,v)$ 对 $v$ 是一次函数，故纯母线方向二阶导数为零；将 $X_t=(1-v)c'+v d'$ 与 $X_v=d-c$ 代入混合项，再用高斯方程，即得上述负平方公式。
]

设 $P$ 是实内积空间 $E$ 的有限点集。斯坦纳树是顶点集包含 $P$ 的有限树，其长为各边欧氏长度之和；使长度最小且无二度斯坦纳点的树称为最优树。若每个斯坦纳点度数为 $3$，且任一共顶点的两条边夹角至少 $2pi/3$，则称为候选最优树；斯坦纳点数为 $abs(P)-2$ 时称为满树。

#theorem[最优斯坦纳树的结构][
设 $abs(P)>=2$。任一最优斯坦纳树的全部顶点位于 $P$ 的凸包中，同一顶点处任意两条不同边夹角至少 $2pi/3$，故顶点度数至多为 $3$，每个斯坦纳点度数恰为 $3$；最优树至多有 $abs(P)-2$ 个斯坦纳点。满候选最优树的每个斯坦纳点都是全部终端的严格正凸组合，并落在凸包的本征内部。在非退化且每个斯坦纳点度数为 $3$ 的固定拓扑下，极小实现唯一；终端仿射无关时，这一实现存在且唯一。
]
#proof[
将树正交投影到凸包不会增加边长；对单个顶点的局部变分给出任意两条邻边的夹角至少为 $2pi/3$；其余上界由树的度数和得到。
]

#theorem[Huisken–Minkowski 不等式][
设 $Omega subset bb(R)^3$ 是紧致光滑边界且外极小化的区域，记 $P(Omega)$ 为其周长（即边界面积），$H$ 为边界平均曲率。则
$ sqrt(16 pi P(Omega)) <= integral_(partial Omega) H dif sigma. $
区域非空时等号成立当且仅当 $Omega$ 为闭球。对 $bb(R)^n$（$n>=3$）中的凸紧致光滑区域也有经典 Minkowski 不等式，等号仅由正半径闭球达到。
]

去掉外极小化条件后，同心球壳可使上述不等式失效；两个分离的单位球则给出严格不等式。

== 欧几里得外微分与等边锥面

设 $V$ 为定向有限维实内积空间，$n = op("dim") V$。Hodge 星将 $k$-形式同构到 $(n-k)$-形式。对区域 $U$ 上的微分形式，定义 $L^2$ 内积
$ chevron.l omega, mu chevron.r_(L^2) = integral_U chevron.l omega, mu chevron.r dif x . $

#definition[多项式微分形式][
设 $cal(P)_r (V)$ 为 $V$ 上总次数至多 $r$ 的多项式函数空间，$cal(P)_r Lambda^ell (V)$ 为系数属于 $cal(P)_r (V)$ 的 $ell$-形式空间。它与多项式中心的选取无关；$p$ 次齐次多项式满足 $D f(x)(x - x_0) = p f(x)$。次数至多 $r$ 的多项式在 $t > r$ 时 $t$ 阶导数消失，并在非空开集上恒零（甚至几乎处处恒零）时恒等于零。外微分 $upright("d")$ 将 $cal(P)_(r+1) Lambda^ell$ 映入 $cal(P)_r Lambda^(ell+1)$，满足 $upright("d")^2 = 0$，Hodge 星保持多项式次数。
]

若微分 $l$-形式的有限维子空间 $X$ 两两在 $U$ 上可积，且 $L^2$ 内积在 $X$ 上正定，则称 $X$ 为 $L^2$-容许的；此时 Gram 映射给出 $X tilde.eq X^*$，并存在正交投影 $P_X$。

#theorem[Riesz 楔积对偶][
当 $k + l = n$ 时，每个线性泛函 $L : X -> bb(R)$ 唯一表示为
$ L(mu) = integral_U omega and mu , $
其中 $omega$ 是某个 $k$-形式。结合 Hodge 星与 $P_X$，该表示同时满足 Hodge 转置与射影删除：在楔积积分中可用 $op("Hodge")_k^(-1)(P_X(op("Hodge")_k omega))$ 替代 $omega$。
]

#definition[欧几里得锥面][
黎曼面 $M$ 上的欧几里得锥面由有限锥点集 $Sigma$、正锥角 $omega_p$（$p in Sigma$）及 $M without Sigma$ 上的平坦 $( "SE"(2), bb(C) )$-结构组成，局部坐标变换为保向平面欧氏运动。锥点 $p$ 处的离散高斯曲率为 $K_p = 2 pi - omega_p$，总曲率为 $sum_(p in Sigma) K_p$。平坦结构的发展映射取值于 $bb(C)$，并给出基本群到 $ "SE"(2) $ 的仿射和乐；其旋转部分为到 $S^1$ 的旋转和乐。
]

#theorem[旋转和乐与局部曲率][
旋转和乐群与平滑轨迹上的基点无关。若平滑轨迹道路连通，则绕锥点 $p$ 的小正定向闭路给出旋转和乐 $exp(i K_p)$，其逆给出 $exp(-i K_p)$。
]

取有限连通带状图 $M$，各面度数至少 $3$，顶点数、边数、面数分别为 $V,E,F$。其重心三角剖分的商是闭可定向曲面 $S_M$。

#theorem[等边曲面的拓扑实现][
$S_M$ 的欧拉示性数为
$ chi(M) = V - E + F , $
且同胚于 $S^2$、$T^2$ 或亏格 $g >= 2$ 的闭双曲曲面；平面图给出球面，环面图给出二维环面。
]

四类开坐标图（面心圆盘、边菱形、辐条菱形与顶点锥盘）覆盖 $S_M$，其重叠过渡由平面保向欧氏运动给出。顶点 $v$ 的等边锥角为
$ omega_v = sum_(d in D_v) frac((k_(f(d)) - 2) pi, k_(f(d))) , $
其中 $D_v$ 为与 $v$ 关联的半边集合。这些图构成 $S_M$ 的黎曼面图册；删去 $omega_v != 2 pi$ 的顶点后，过渡映射属于 $ "SE"(2) $，从而得到标准欧几里得锥面。

#theorem[标准锥度量与离散高斯--博内][
标准等边曲面结构的锥点恰为 $omega_v != 2 pi$ 的顶点；在顶点 $v$ 处，锥角为 $omega_v$，离散高斯曲率为 $K_v = 2 pi - omega_v$。总曲率满足
$ sum_v K_v = 2 pi chi(M) . $
]

平坦标记复环面给出空锥集、零曲率和平凡旋转和乐的例子；非单连通紧黎曼面在基本群交换时单值化为标记复环面，以及双周期亚纯函数的留数约束，是该构造的解析支撑。

== 芬斯勒几何：闵可夫斯基范数、曲率与针分解

#definition[闵可夫斯基范数与基本张量][设 $E$ 为有限维实内积空间。函数 $F:E->bb(R)$ 称为闵可夫斯基范数，若它非负、在 $0$ 处取零、在非零向量上严格为正、在 $E without lr(\{0\})$ 上正 $1$-齐次且光滑，并且平方能量的 Hessian
$ g_y(u,v)=frac(1,2) D_y^2 lr((F^2))(y)(u,v) $
正定；$g_y$ 称为 $F$ 的基本张量。族 $F(x,y)$ 逐点为闵可夫斯基范数且在 $U times (E without lr(\{0\}))$ 上光滑时，称为开集 $U$ 上的光滑 Finsler 度量。]

基本张量在平方能量二阶可微处对称，并在线性映射的预复合下按双线性方式拉回；沿浸入拉回闵可夫斯基范数与光滑 Finsler 度量，仍得到相应对象。内积空间上的范数是闵可夫斯基范数，常值度量光滑当且仅当其纤维是闵可夫斯基范数。两个闵可夫斯基范数线性等价，当且仅当某个线性等价把一个的示性集 $lr(\{y | F(y)=1\})$ 映到另一个的示性集。

#theorem[剖面正则性与强凸性][设 $A$ 为正定对称矩阵，$b$ 为余向量，记 $alpha(y)=sqrt(lr((chevron.l y,A y chevron.r)))$，$q=chevron.l b,A^(-1)b chevron.r$。若剖面函数 $phi$ 在 $lr([-sqrt(q),sqrt(q)])$ 上光滑，且
$ phi>0, quad phi-s phi'>0, quad phi-s phi'+(q-s^2)phi''>0, $
则 $F(y)=alpha(y)phi(lr((chevron.l b,y chevron.r))/alpha(y))$ 是闵可夫斯基范数。取 $phi(s)=(1-s)^(-1)$ 得 Matsumoto 斜率度量 $alpha^2/(alpha-beta)$；维数 $n>=2$ 时它是闵可夫斯基范数当且仅当 $q<1/4$，此界精确。Randers 剖面 $phi(s)=1+s$ 对 $q<1$ 正则，并具有闭式的对偶剖面。]

强凸性判据由基本张量的显式公式与剖面函数的正则性直接得到；Matsumoto 度量在 $b=0$ 时退化为黎曼范数，在 $b=1/4$ 的三维模型上不可逆且 Cartan 张量非零，故与欧氏范数不等价。

#theorem[喷射、联络、曲率与 S-曲率][设 $F$ 为开集 $U subset bb(R)^n$ 上的光滑 Finsler 度量。由 Euler–Lagrange 方程确定测地喷射 $G(x,y)$，并令 $N=D_y G$、$Gamma=D_y N$、$B=D_y Gamma$ 依次为非线性联络、Berwald 联络与 Berwald 曲率。Riemann 曲率自同态 $R_xi$ 关于速度正 $2$-齐次，满足 $R_xi(xi)=0$ 与 $g_xi(R_xi u,xi)=0$；旗曲率
$ K(x,xi,u)=frac(g_xi(R_xi u,u), g_xi(xi,xi)g_xi(u,u)-g_xi(xi,u)^2) $
的分母在 $xi$ 与 $u$ 不共线时为正。标量旗曲率为 $K$ 时
$ op("Ric")(x,xi)=(n-1)K(x,xi)F(x,xi)^2, $
二维时恒有 $K=op("Ric")/F^2$。相对体积密度 $sigma$ 的畸变
$ tau_sigma(x,y)=op("log") frac(sqrt(op("det")g(x,y)),sigma(x)) $
的竖直微分是 Cartan $1$-形式，而 $S$-曲率满足 Chern–Shen 恒等式
$ S_sigma(x,y)=op("div")_y G(x,y)-d(op("log") sigma)_x(y). $
各向同性 $S$-曲率推出各向同性平均 Berwald 曲率；在光滑黎曼度量下二者连同畸变一并恒为零。]

#proof[曲率的齐次性与径向零化来自 Euler 恒等式对速度求导，旗曲率分母的正性即角张量的正定性。Chern–Shen 恒等式把 $S$-曲率展开为喷射的竖直散度与体积密度的对数导数之差，再对速度求二阶导数即得平均 Berwald 曲率的相应刻画。]

对偶一侧，$F^*(xi)=op("sup")_(y!=0)lr((chevron.l xi,y chevron.r))/F(y)$ 非负、次可加、正齐次并与欧氏范数等价，满足 $chevron.l xi,y chevron.r<=F^*(xi)F(y)$。当 $F^2$ 严格凸时，Legendre 映射 $cal(L)_F(y)=F(y)nabla F(y)$ 在非零向量上单射，满足 $F^*(cal(L)_F(y))=F(y)$，其逆连续且
$ D lr((frac(1,2)(F^*)^2))(xi)(v)=chevron.l cal(L)_F^(-1)(xi),v chevron.r, $
特别地 $F(nabla F^*(x))=1$。可逆常数 $lambda_F=op("sup")_(y!=0)F(-y)/F(y)$ 等于 $1$ 当且仅当 $F$ 可逆，而函数 $f$ 的 Finsler 梯度 $nabla_F f(x)=cal(L)_(F_x)^(-1)(nabla f(x))$ 满足 $chevron.l nabla f(x),v chevron.r<=F_x(nabla_F f(x))F_x(v)$。与规范 $N$ 相伴的极对偶体 $cal(B)_N=lr(\{y | abs(lr((chevron.l x,y chevron.r)))<=N(x) "对所有" x\})$ 是紧凸体，原点为其内点；在其上积分得到的二阶矩内积对称正定，并为保 $N$ 的线性自同构所保持。

对 Randers 度量 $F=alpha+beta$，刚性结果尤为简洁：它是 Berwald 度量当且仅当 $beta$ 平行，是 Douglas 度量当且仅当 $beta$ 闭，维数 $n>=2$ 时是 Landsberg 度量当且仅当它是 Berwald 度量；闭 $beta$ 情形下 Riemann 曲率与 Ricci 曲率具有射影变换形式的显式分解。

#theorem[针分解与 Bakry–Ledoux 不等式][设 $(M,F,frak(m))$ 为 $n>=1$ 维前向完备的光滑 Finsler 测度空间，$op("Ric")_infinity>=K>0$。若每个有界可测、紧支、零均值函数都容许 Klartag–Ohta 平衡针分解，则对任意可测集 $E$ 有
$ frak(m)^+(E)>=sqrt(K) I lr((frac(frak(m)(E),frak(m)(M)))), $
其中 $I$ 为高斯等周剖面；对反向度量有相应版本。单根针的参数密度 $h(t)=op("exp")(-tau(t))J(t)$ 满足
$ op("log")h(t)-op("log")h(t_0)<=m(t_0)(t-t_0)-frac(K,2)(t-t_0)^2, $
从而得到 Caffarelli 型分位数收缩；在畸变有界时，沿针的体积密度与双曲比较函数之幂的比单调。]

#proof[一维针上的对数凹性由 $op("Ric")_infinity$ 的下界经 Riccati 型比较导出，再与高斯分布的等周剖面及分位数函数的凹性结合即得收缩不等式；流形层面的结论由平衡针分解逐针积分得到。]

== 复 Finsler 几何与最小二乘拉格朗日–哈密顿系统

#definition[正锥与齐次性][
设 $E,F$ 为实赋范空间。若 $v in C$ 且 $t>0$ 蕴含 $t v in C$，则 $C subset E$ 为正锥。映射 $f:E->F$ 在 $C$ 上正 $p$ 齐次，是指对一切 $v in C$ 和 $t>0$ 有 $f(t v)=t^p f(v)$。对标量泛函 $L:E->RR$，称 $g(v):=D^2 L(v)$ 为其 $v$ 处的基本张量；平移不变时它就是相应拉格朗日量的纤维 Hessian。
]

#theorem[Euler 齐次定理与基本张量恒等式][
若 $f$ 在正锥 $C$ 上正 $p$ 齐次、$v in C$ 且在 $v$ 处可微，则 $D f(v)v=p f(v)$。当 $C$ 为开正锥且 $f$ 可微时，此式对所有 $v in C$ 成立当且仅当 $f$ 正 $p$ 齐次；微分把齐次次数降为 $p-1$。对二次可微且正 $2$ 齐次的 $L$，有
$ g(v)(v,w)=D L(v)w=g(v)(w,v), quad g(v)(v,v)=2L(v). $
若 $L$ 三次可微，则基本张量沿径向的导数为零，即 $D g(v)v=0$，这是 Cartan 挠率径向收缩的消失。正 $1$ 齐次函数的基本张量在非零向量处退化。
]

复坐标下，Wirtinger 偏导数 $partial_(z^i)$、$partial_(overline(z)^i)$、$partial_(w^i)$、$partial_(overline(w)^i)$ 彼此可交换，并满足乘积、链式与共轭对称规则。

#definition[复 Minkowski 范数与复 Finsler 度量][
设 $E$ 为复赋范空间。函数 $F_0:E->RR$ 若非负连续、在 $E without \{0\}$ 上无穷次可微且严格正，满足 $F_0(c w)=abs(c)F_0(w)$，并在每个非零向量处严格多复可次调和，则称为复 Minkowski 范数。在复流形 $M$ 去掉零截面的全纯切丛上，非负连续、在零截面外无穷次可微且严格正、每条纤维限制为复 Minkowski 范数的 $F$，称为复 Finsler 度量。置 $G(z,w)=F^2$，则
$ G_(i overline(j))(z,w)=frac(partial^2 G, partial w^i partial overline(w)^j) $
是 Hermite 正定的基本度量张量，其逆记为 $G^(overline(i) j)$，分量在零截面外光滑。
]

例如，在复维数至少 $2$ 的赋范空间上取基，以单个四次齐次有理项的二十分之一倍扰动坐标 Hermite 平方范数，再取平方根并在原点补零，所得函数是光滑强伪凸复 Minkowski 范数；它违反平行四边形恒等式，故不能由任何实或复内积诱导。其平移不变延拓给出非 Hermitian 复 Finsler 度量。

#theorem[Chern–Finsler 联络与曲率][
在任一全纯坐标和基下，置
$ N^i_k = sum_j G^(overline(j) i) frac(partial^2 G, partial overline(w)^j partial z^k), quad Gamma^i_(j;k)=frac(partial N^i_k, partial w^j), $
及其适配水平导数 $delta_k=partial_(z^k)-sum_r N^r_k partial_(w^r)$ 与 $delta_(overline(l))=partial_(overline(z)^l)-sum_s overline(N^s_l) partial_(overline(w)^s)$。它们分别给出非线性联络、线性联络与水平导数。$G$ 满足
$ sum_i w^i partial_(w^i)G=G=sum_j overline(w)^j partial_(overline(w)^j)G, $
并由此得到基本张量、Cartan 挠率及高阶导数的收缩恒等式。曲率张量 $R_(i overline(j) k overline(l))$ Hermite 对称；与 $w^i overline(w)^j$ 收缩时，非线性联络项和 Cartan 项抵消。全纯截面曲率为
$ K_F(z,w)="Re"(frac(2,G(z,w)^2) sum_(i j k l) w^i overline(w)^j w^k overline(w)^l R_(i overline(j) k overline(l))), $
且坐标、基无关。线性联络系数不依赖非零纤维变量时为复 Berwald；若 $Gamma^i_(j;k)=Gamma^i_(k;j)$ 则为强 Kähler，缩并条件依次给出 Kähler 与弱 Kähler。强 Kähler 蕴含 Kähler，Kähler 蕴含弱 Kähler；复维数 $1$ 时皆为强 Kähler。
]

双全纯坐标与基变换下，各基本张量、联络系数及曲率按张量规律变换，全纯截面曲率不变，故复 Berwald 性与强 Kähler 性可逐点用单一坐标和基检验。一般非线性联络的适配水平李括号由 Cartan $d$-挠率控制；联络分量一次可微时，水平分布 Frobenius 可积当且仅当该挠率恒为零。余切侧也有相应括号恒等式，且哈密顿 $d$-挠率矩阵反对称。

以下取 $E=bb(R)^n$，设 $X:E->E$ 为向量场，$J=D X$。令
$ L_X(x,y)=norm(y-X(x))^2, quad H_X(x,p)=frac(1,4)norm(p)^2 + chevron.l X(x),p chevron.r. $
$L_X$ 的 Legendre 变换给出 $p=2(y-X(x))$，即 $y=frac(1,2)p+X(x)$，且基本度量矩阵为单位阵；相应拉格朗日非线性联络为 $N_L=-frac(1,2)(J-J^T)$，哈密顿非线性联络为 $N_H=J+J^T$，故 $J=frac(1,2)N_H-N_L$。Legendre–Fenchel 最大值刻画成立，等号当且仅当上述动量关系成立。此情形下 Cartan $d$-挠率刻画 Yang–Mills 能量，该能量为零当且仅当 $J$ 对称；哈密顿侧挠率由 $partial_k(J-J^T)$ 给出，故梯度场情形恒为零。

#theorem[最小二乘系统的变分等价与 Jacobi 不稳定性][
设 $X$ 连续。对 $a<=b$ 及 $[a,b]$ 上的 $C^1$ 曲线 $q$，作用量 $integral_a^b L_X(q,q') dif t$ 非负，且为零当且仅当 $q'=X(q)$。若 $X$ 为 $C^1$，则每条积分曲线都是自由端点一阶变分的驻点，且与 Euler–Lagrange 方程及半喷射方程
$ frac(dif^2 q^k, dif t^2)+2G^k(q,q')=0, quad G^k=-frac(1,2) sum_j ((partial_j X^k - partial_k X^j) q'^j + (partial_k X^j) X^j) $
等价。Hamilton 方程为
$ x'=frac(1,2)p+X(x), quad p'_k=-sum_j partial_k X^j p_j; $
其解保持 $H_X$ 并满足 $p=2(q'-X(q))$，零动量嵌入对应 $q'=X(q)$。

对半喷射系统及其非线性联络 $N=frac(partial G, partial y)$，第一不变量为 $cal(E)=2G-N y$，协变导数为 $frac(D xi, dif t)=xi'+N(q,y)xi$，第二不变量 $P$ 给出 Jacobi 方程 $frac(D^2 xi, dif t^2)=P xi$。若 $X$ 在平衡点 $X(x)=0$ 二次可微，则在正维数 $n>=1$ 下
$ P(x,0)=J^T J + frac(1,4)(J-J^T)(J-J^T)^T $
的迹非负；而 Jacobi 稳定矩阵必有负迹，故最小二乘系统的平衡静止状态永非 Jacobi 稳定。相反，调和振子 $G(x,y)=(omega_0^2/2)x$ 的偏差矩阵为 $-omega_0^2 1$，当 $omega_0!=0$ 时全局 Jacobi 稳定；阻尼振子 $G(x,y)=gamma y+(omega_0^2/2)x$ 的偏差矩阵为 $(gamma^2-omega_0^2)1$，在 $gamma>=0$、$omega_0>0$ 时全局稳定当且仅当 $gamma<omega_0$。
]

#proof[
第一断言由配方 $L_X=norm(y-X(x))^2$ 直接得到。由 $p=2(q'-X(q))$ 消去动量即得半喷射方程，而 Euler–Lagrange 导数给出同一式。平衡处 $X(x)=0$，展开得 $op("tr") P=sum_(i j) J_(i j)^2+frac(1,4)sum_(i j)(J_(i j)-J_(j i))^2>=0$，与稳定矩阵必须有负迹矛盾。振子结论由常数偏差矩阵的特征值读出。
]

== 非局部周长、叶状几何、广义多边形与几何流

设 $E$ 为 $n$ 维实内积空间，$s in (0,1)$。定义两个集合间的非局部相互作用
$ L_s(A,B) = integral_(y in B) integral_(x in A) abs(x-y)^(-(n+s)) dif x dif y . $
对 $Ω subset.eq E$ 与 $E_0 subset.eq E$，其局部化分数 $s$-周长定义为
$ "Per"_s(E_0,Ω) = L_s(E_0 inter Ω,E_0^(c)) + L_s(E_0 without Ω,E_0^(c) inter Ω). $

#definition[分数周长与几乎极小集][
若 $0 <= Λ$，且对任意与 $E_0$ 在 $Ω$ 外一致的可测集 $F$，均有
$ "Per"_s(E_0,Ω) <= "Per"_s(F,Ω) + Λ "Vol"(E_0 Δ F), $
则称 $E_0$ 为 $Ω$ 中关于 $ "Per"_s$ 的 $Λ$-几乎极小集；$Λ=0$ 时称为极小集。将 $Ω$ 换为任一有界开子集 $K subset.eq Ω$，便得到局部版本。$E_0$ 为 $Λ$-几乎极小集当且仅当它在 $E_0$ 的内外两侧分别满足 $Λ$-上解与 $Λ$-下解性质：对任意 $A subset.eq E_0^(c) inter Ω$ 有
$ L_s(A,E_0) <= L_s(A,E_0^(c) without A) + Λ "Vol"(A), $
及其关于 $E_0 inter Ω$ 的对偶不等式。
]

在整体空间上，$W^(s,1)$ Gagliardo 能量由全变差控制，常数为 $C_(n,s)=n ω_n(1/(1-s)+2/s)$；相应地，分数周长由经典周长控制，并在一致经典周长界下关于 $L^1$ 收敛连续。以 $Ω$ 外为 $+1$、内为 $-1$ 的截断核积分之 $ε arrow.r 0^+$ 极限记为 $H_s^Ω$，即分数平均曲率。

#theorem[分数周长的一阶变分][
设 $n >= 2$、$0 < s < 1$，$Ω subset.eq RR^n$ 为紧致光滑域。对任意 $C^1$ 向量场 $X$，分数周长 $t |-> "Per"_s((I+t X)(Ω))$ 在 $t=0$ 的导数由 $∂Ω$ 上 $H_s^Ω$ 与 $X$ 的法向分量之积分给出。取 $X(x)=x$ 得到伸缩恒等式
$ integral_(∂Ω) H_s^Ω chevron.l x,ν chevron.r dif σ = (n-s) "Per"_s(Ω). $
因此 $Ω$ 为分数周长驻定域当且仅当 $H_s^Ω$ 在 $∂Ω$ 上恒为零。球面上 $H_s^Ω>0$，故球非驻定，而空集驻定。
]

现设 $D$ 为黎曼流形上的光滑可积分布，$P_x$ 为到 $D_x$ 的正交投影。定义叶向梯度 $"grad"_D f=P "grad" f$、叶向散度及叶向张力
$ κ(x) = -sum_β P_x((nabla_(n_β)P)(n_β)). $
若 $f:M -> RR^N$ 为浸入，令 $X_i=P_x(((d f)_x)^* e_i)$。

#proposition[叶向算子与张力的对偶][
对切于 $D$ 的向量场 $X$ 及函数 $g$，有对偶恒等式
$ chevron.l κ(x),X(x) chevron.r = div_D X(x) - div X(x), $
并且叶向拉普拉斯满足平方和表示
$ Δ_D g(x) = sum_i X_i(X_i g)(x). $
]

接着考虑关联构型 $(P,L)$。若 $n>=3$，其 Levi 关联图连通、围长为 $2n$、直径为 $n$，且每个点与每条线均至少关联三个元素，则称其为厚广义 $n$ 边形；$n=3,4$ 分别恰为射影平面与广义四边形。其阶 $(s,t)$ 表示每条线有 $s+1$ 个点、每个点位于 $t+1$ 条线上。

#theorem[广义偶数边形的计数与 Feit–Higman 条件][
设厚广义 $2m$ 边形具有阶 $(s,t)$，基点为 $p_0$。奇、偶及对径距离球的点数依次为 $(t+1)(s t)^j$、$s(t+1)(s t)^(j-1)$ 与 $s^m t^(m-1)$，从而总点数满足
$ abs(P) = (s+1) sum_(i=0)^(m-1) (s t)^i . $
此外，六边形必有 $s t$ 为完全平方；若八边形的阶为 $(q,q^2)$ 且 $q$ 为素数幂，则 $q$ 必为 $2$ 的奇数次幂。
]

最后考虑图平均曲率流。设 $w(t,x)$ 为 $RR^n$ 上的光滑图，$v=(1+norm("grad" w)^2)^(1\/2)$，$A$ 为图的第二基本形式，并记
$ L_w = ∂_t - sum_(i j) g^(i j)("grad" w) ∂_i ∂_j . $
则 $L_w w=0$，且 $v$ 满足
$ L_w v = -v abs(A)^2 - 2 v^(-1) norm("grad" v)_(g^(-1)("grad" w))^2 . $

#theorem[图平均曲率流的内部估计][
对任意维数的光滑图平均曲率流，在空间紧球与时间闭区间构成的抛物柱上，$v$ 满足 Evans–Spruck 内梯度估计，且 $abs(A)$ 满足 Ecker–Huisken 内曲率估计；上界只依赖初始数据的相应上界与圆柱的几何尺度。其关键在于 Simons 型抛物不等式
$ 2 abs(A)^2 L_w(abs(A)^2) + |...| = |...| $ 的散度与曲率控制。
]

#proof[
先在 $"grad"(w(t_0))=0$ 的时空点计算 $abs(A)^2$ 的演化并得到 Simons 抛物不等式。对一般点，旋转切平面使其法向竖直，再在局部时空中应用逆函数定理把图重写为平梯度情形。将所得不等式与 $v$ 的演化式代入抛物最大值原理，即得上述两项内部估计。
]

在二维情形，Huisken 单调性给出高斯加权的散度恒等式，并推出整个二次增长的竖直图平移孤子的单调性；具有对数偏离的径向碗孤子之 Colding–Minicozzi 熵恰为 $sqrt(2π \/ e)$。完整的内禀完备光滑竖直图平移孤子只有三类：刚性径向碗、倾斜死神圆柱和 $Δ$-翼；径向二维碗孤子由原点归一化与径向对称性唯一确定。

== 几何流、拟局部质量与三维流形几何化

设 $(M,g)$ 为紧致无边黎曼流形。沿测地线的平行移动与二阶变分给出 Ricci 曲率下界对测地线长度的控制，从而得到 Bonnet–Myers 直径界；相应的协变张量微积分与连接拉普拉斯则为曲率估计提供基础。

#definition[霍金质量与旋转质量][
设曲面或区域的面积为 $A$，平均曲率平方积分为 $I$，定义霍金质量
$ m_H(A,I) = sqrt(frac(A, 16 pi)) lr((1 - frac(I, 16 pi))) . $
对映射 $f:M -> F$，其 Willmore 能量与流形霍金质量分别为
$ cal(W)(f) = 1/4 integral_M norm(arrow(H)_f)^2 dif mu_g, quad cal(M)_H(f) = m_H(lr(A_g(M), integral_M norm(arrow(H)_f)^2 dif mu_g)) . $
对球对称度量，记径向系数为 $u$，则旋转霍金质量与旋转标量曲率为
$ m_"rot"(u,r) = r/2 (1 - u(r)), quad R_"rot"(u,r) = frac(2, r^2)(1 - u(r) - r u'(r)) ; $
外施瓦西系数为 $u_m(r) = 1 - 2m/r$。
]

#theorem[逆平均曲率流单调性与球对称 Penrose 不等式][
若 $A(t)>0$ 满足 $A'(t)=A(t)$，且 $I$ 可微并满足 Geroch 不等式
$ I'(t) <= 8 pi - frac(1, 2) I(t), $
则 $t |-> m_H(A(t), I(t))$ 单调不减，等号恒成立当且仅当 $A$ 按指数增长且 $I$ 使质量恒定。又有微分恒等式
$ frac(upright("d"), upright("d") r) m_"rot"(u,r) = frac(1,4) r^2 R_"rot"(u,r) . $
因此，当 $R_"rot" >= 0$ 时旋转质量随 $r$ 单调不减。若 $r_0>0$，$u(r_0)=0$ 且 $u$ 在 $[r_0,infinity)$ 上满足 $R_"rot" >= 0$，则其极限质量满足
$ lim_(r -> infinity) m_"rot"(u,r) >= sqrt(frac(A_0, 16 pi)), quad A_0 = 4 pi r_0^2, $
且等号成立当且仅当 $u(r)=1-2m/r$，即为外施瓦西度量。
]
#proof[
对 $m_H$ 求导并代入 Geroch 不等式，立即得到非负的导数；第二式直接由 $R_"rot"$ 的定义求导得到。将旋转质量恒等式从视界积分到无穷远即可得到球对称 Penrose 不等式，而取等迫使 $R_"rot"$ 恒为零，解一阶方程 $(r(1-u))'=0$ 即得施瓦西形式。取 $u(r)=1-r_0^2/r^2$，其旋转标量曲率严格为负且极限质量小于 $r_0/2$，说明非负曲率条件不可去。
]

#definition[度量流][
称光滑度量族 $g(t)$ 满足里奇流方程，是指
$ partial_t g(t) = -2 "Ric"_(g(t)) . $
若 $M$ 紧致，记平均标量曲率 $r_g = frac(integral_M R_g dif V_g, "Vol"(M,g))$，则归一化里奇流与 Yamabe 流分别满足
$ partial_t g = -2 "Ric"_g + frac(2,n) r_g g, quad partial_t g = -R_g g . $
更一般地，光滑度量流写成 $partial_t g=-2h(t)$。归一化里奇流保持总体积；闭可定向曲面上的平均标量曲率由 Gauss–Bonnet 公式 $r_g = 4 pi chi(M) / "Vol"(M,g)$ 给出。归一化流与未归一化流之间可通过度量缩放及时间重参数化互相转换。
]

#theorem[曲率演化与里奇流的短时存在性][
沿度量参数变分，Ricci 张量与标量曲率的一阶变分满足 Palatini 恒等式；沿里奇流，里奇张量满足 Lichnerowicz 型抛物演化方程，标量曲率满足反应扩散方程，因而在紧致无边流形上给出曲率及其导数的短时爆破估计。对背景度量 $g_0$，令
$ W^k = sum_(p,q) g^(p q) lr(Gamma(g)^k_(p q) - Gamma(g_0)^k_(p q)), $
沿 $W$ 的微分同胚拉回将里奇流化为严格抛物型的里奇–德图尔克流；在有限光滑图册与相应赫尔德空间上，线性化算子具有一致右逆，非线性余项在充分小时刻为压缩映射，故存在唯一的短时光滑解。
]
#proof[
关键是用 DeTurck 向量场消去由微分同胚不变性产生的非椭圆退化。主部在有限图册上一致椭圆，抛物估计给出线性算子的统一右逆；将非线性项分解为有界部分与 Lipschitz 余项，取足够小的时间区间应用压缩映射，即得解的存在与唯一性。拉回后便得到原度量流方程的解。
]

#theorem[Hamilton 正 Ricci 曲率三维流收敛][
设 $M$ 为闭连通无边三维流形，且初始度量具有严格正的 Ricci 曲率。则未归一化里奇流在有限时间消失，归一化里奇流在所有时刻存在并光滑收敛到常正曲率度量。证明中用到收缩 Bianchi 恒等式给出的梯度下界
$ frac(1,108) norm("grad" R)^2 <= norm("grad" "Ric")^2, $
以及迹自由 Ricci 张量的极值原理；后者给出曲率夹逼，并进一步得到 I 型爆破与渐近常曲率行为。
]
#proof[
梯度估计控制标量曲率梯度，曲率演化方程与极值原理则控制迹自由部分的相对大小，使 Ricci 张量逐渐夹逼到标量曲率倍数。夹逼改进曲率导数估计并排除塌缩，归一化流因而可延拓至无穷时刻；极限由紧性取得，且必为爱因斯坦度量。三维中正标量曲率的爱因斯坦度量具有常截面曲率。
]

#theorem[Perelman–Thurston 几何化与庞加莱定理][
每个闭连通可定向光滑三维流形都允许 Thurston 几何分解。由此，闭光滑三维流形单连通当且仅当它微分同胚于圆球 $S^3$；闭连通流形具有有限基本群当且仅当它是球面空间形式。进一步，每个闭连通可定向、不可约、环面不可压缩且非 Seifert 纤维化的三维流形都带有完备的双曲几何结构及光滑双曲度量；不可约、环面不可压缩且允许几何分解的三维流形必带有 Thurston 八种模型几何之一。
]
#proof[
对里奇流作奇点分析：有限基本群情形最终收缩为常正曲率球面空间形式，得到椭圆化定理；一般情形沿不可压缩环面分解切割为素流形，非 Seifert 的双曲部分由塌缩分析获得完备双曲结构。球面空间形式分类给出庞加莱定理，而双曲化正是不可约、环面不可压缩且非 Seifert 情形的结论。
]

透镜空间提供了球面几何的典型例子；$S^2 times S^1$ 说明有限基本群假设不能省略，而 $bb(R)^3$ 虽单连通、可定向且环面不可压缩，却因非紧致而不属于上述闭流形结论。

== 几何流中的极小极大原理与紧性

设 $X$ 为赋范空间，$phi:X -> bb(R)$ 连续。对连续道路 $gamma:[0,1] -> X$，记
$ "Tau"(phi,gamma) = sup_(t in [0,1]) phi(gamma(t)) . $
若 $cal(P)$ 是一族连续道路，则定义极小极大宽度
$ "Width"(phi,cal(P)) = inf_(gamma in cal(P)) "Tau"(phi,gamma) . $
连接 $x_0,x_1$ 的道路族记为 $cal(P)_(x_0,x_1)$，相应的下确界称为山口值 $ "MP"(phi,x_0,x_1) $。

#definition[扫出宽度与山口值][
以上 $ "Tau" $、$ "Width" $ 与 $ "MP" $ 分别称为扫出上确界、极小极大宽度与山口值。
]

#theorem[极小极大与山口定理][
设 $cal(P)$ 非空。若每条 $gamma in cal(P)$ 都与 $S subset X$ 相交，$phi circle.small gamma$ 有上界，且 $S$ 上 $phi >= alpha$，则 $alpha <= "Width"(phi,cal(P))$。若 $0 <= r <= norm(x_1-x_0)$，且当 $norm(x-x_0)=r$ 时 $phi(x)>=alpha$，则 $alpha <= "MP"(phi,x_0,x_1)$。进一步，当 $X$ 为完备实内积空间、$phi$ 为 $C^1$、$0<r<norm(x_1-x_0)$、$max(phi(x_0),phi(x_1))<alpha$、球面障碍成立且 $phi$ 在相应水平满足 Palais–Smale 条件时，该水平存在临界点。
]
#proof[
交集条件使每条道路的扫出上确界至少为 $alpha$，取下确界即得连接下界；球面障碍由连接球内点与球外点的道路必穿过球面得到。完备内积空间上的存在性由定量严格极小极大 $epsilon$-临界原理与 Palais–Smale 序列推出。
]

#theorem[抛物极值与演化公式][
设 $M$ 为紧致无边连通光滑流形。沿光滑 Ricci 流，标量曲率满足
$ partial_t R = Delta R + 2 norm("Ric")^2 - 2 r R / n , $
且对光滑函数 $F$ 有
$ dif/(dif t) integral F dif V = integral (partial_t F - F R) dif V , quad dif/(dif t) "Vol"(M,g(t)) = - integral R dif V . $
沿 Yamabe 流则有 $ partial_t R = (n-1) Delta R + R^2 $。非负扩散系数下的弱抛物比较原理成立。强极小值原理断言：若 $R(a)>=m>=0$，且某点 $x_0$ 满足 $R(a,x_0)>m$，则一切 $t>a$ 与 $x in M$ 都有 $R(t,x)>m$；Yamabe 流在 $n>=2$ 时同样成立。三维中，张量极大值原理保持 $ "Ric">=0 $，并在初始满足 $ "Ric"(a)<=gamma R(a)g(a) $、$gamma>=1/3$ 时保持该上界。
]
#proof[
最大值原理作用于演化方程：在极值点 $Delta u$ 的正性控制扩散项，时间导数给出单调性，低阶项按假设控制符号。三维张量情形在每点取对称二张量的最小 Rayleigh 商，把标量比较提升到张量比较，故非负性与上界在流下保持。
]

#theorem[短时存在与 Shi 估计][
任一紧致无边光滑黎曼流形上，Ricci 流存在短时光滑解。先求 Ricci–DeTurck 严格抛物方程的解，再沿 DeTurck 向量场生成的时间依赖微分同胚拉回即可。三维情形下，对每个 $m>=0$，沿光滑 Ricci 流在紧含于时间区间内的任意点，第 $m$ 阶协变导数曲率满足仅依赖初始 Ricci 上界、时间跨度与 $m$ 的普适 Bernstein–Shi 内估计；权重
$ A_(m j) = (m!)/(j! 2^(m-j)) $
用于构造加权检验函数。
]
#proof[
DeTurck 项通过李导数消去 Ricci 流的退化性，使方程成为严格抛物系统；其解经拉回得到 Ricci 流。Shi 估计对 $norm(nabla^j "Ric")^2$ 的演化方程作加权组合，用抛物极值原理控制低阶项并归纳得到统一常数。
]

称三维黎曼流形具有正 Ricci 曲率，若对每个 $x$ 与 $v != 0$ 有 $ "Ric"_x(v,v)>0 $；称其逐点严格四分之一夹逼，若每个切二维平面的截面曲率 $K>0$，且同点任意两个二维平面满足 $K_1<4K_2$。常曲率 $1$ 的球面被有限群自由作用所得的商称为光滑球面空间形式。

#theorem[Hamilton 球面定理][
设 $M$ 为紧致连通无边光滑三维流形。若 $M$ 具有正 Ricci 曲率，或逐点严格四分之一夹逼，则 $M$ 是光滑球面空间形式；因而具有 Thurston 球面几何、有限基本群与正标量曲率度规，单连通时微分同胚于 $S^3$。其基础是正曲率 Killing–Hopf 定理：常曲率 $1$ 的紧致连通流形是球面的黎曼覆盖商；三维正 Einstein 度规经尺度变换也归入常曲率情形。
]
#proof[
DeTurck 定理给出短时 Ricci 流；三维张量极大值原理依次保持正 Ricci 曲率与改进的四分之一夹逼，Shi 估计给出曲率及其导数的一致控制，使流可延伸至归一化极限。极限为常曲率正度规，由 Killing–Hopf 定理识别为球面的有限自由商。
]

设 $V$ 是欧氏空间 $E$ 中的 $k$ 维变分流形，$x_0 in E$。对径向截断 $eta$，定义平滑质量比
$ Theta_eta(V,k,x_0,r) = r^(-k) integral eta(norm(p-x_0)^2/r^2) dif V(p) , $
并令高斯 $k$ 面积泛函为
$ F^k_(x_0,sigma)(V) = (4 pi sigma)^(-k/2) integral exp(-norm(p-x_0)^2/(4 sigma)) dif V(p) . $

#theorem[Allard 单调性与高斯面积][
设 $V$ 在区域 $Omega$ 内驻定，$1<=k$。当 $eta$ 非增时，$r -> Theta_eta(V,k,x_0,r)$ 在 $0<r<"dist"(x_0,partial Omega)$ 上单调不增；故 $r -> 0^+$ 的 $k$ 维密度极限存在，下密度有限且在 $Omega$ 上上半连续。欧氏空间中不存在非平凡紧支驻定 $k$ 维变分流形。对 $k$ 维平面 $W$ 及 $sigma>0$，有
$ F^k_(x_0,sigma)(W)=1 quad <=> quad x_0 in W . $
自收缩子由高斯加权一阶变分方程刻画。
]
#proof[
对径向场 $X=eta(norm(x-x_0)^2/r^2)(x-x_0)$ 应用驻定性的一阶变分；切向散度公式将导数化为含 $eta'$ 的非正积分，从而得到单调性。单调有界量必有极限，上半连续性来自密度的定义。平面高斯泛函的等式由高斯积分直接计算，自收缩子刻画来自加权一阶变分。
]

== 几何结构、无圆柱双曲作用与符号复形

拓扑空间 $X$ 上的伪群是局部同胚的集合，对恒等、限制、复合、逆与局部并封闭。若每个定义在非空连通开集上的元素均可延拓为整体变换，称其具有整体延拓性；若两元素在连通源的非空开子集上一致便处处一致，称其具有拟解析性。光滑局部微分同胚、双全纯映射、保体积与辛局部同胚伪群均不具有整体延拓性；光滑局部微分同胚也不拟解析，而平移伪群同时具有这两种性质。圆 $S^1$ 上的仿射结构由光滑开发映射 $x: bb(R) -> bb(R)$ 描述，其沿万有覆盖的改变由仿射自同构给出；若 $S^1$ 的每个左平移都有仿射提升，则称该结构不变。

#theorem[圆上的不变仿射结构][
圆 $S^1$ 上的 $S^1$-不变仿射开发映射在复合一个仿射自同构后，恰为 $theta |-> theta$ 或 $theta |-> "exp"(c theta)$，其中 $c != 0$。因此这两类给出全部不变仿射结构；而 $theta |-> 2 theta + op("sin") theta$ 给出一个非不变的仿射结构。
]

在射影几何中，实非退化对称双线性型 $B$ 按 $B(w,w)$ 的符号将射影空间分成负、零、正三个投影二次超曲面的两两不交并。复射影空间单连通，且一维复射影空间同胚于二维球面。

#proposition[二阶与三阶符号复形][
设 $K$ 为域，$V,W$ 为有限维 $K$-向量空间。二阶 Spencer 映射将双线性型 $B$ 映为 $u |-> B(u_0,u_1)-B(u_1,u_0)$，其核为对称双线性型；当 $op("char") K = 0$ 时该映射满射。三阶复形
$ S_3 V^* times.o W -> V^* times.o S_2 V^* times.o W -> Lambda^2 V^* times.o V^* times.o W -> Lambda^3 V^* times.o W $
的最后映射的核由 Bianchi 恒等式刻画，即代数曲率张量空间；在 $dim V = 2$ 时，Ricci 迹收缩给出 $Lambda^2 V^* times.o V^* times.o W$ 与 $V^* times.o V$ 的线性等价。
]

#proof[
二阶映射的核条件正是交换两个变量后取值不变；特征为零时，任一交错型 $B$ 都可由反对称化写成该映射的像，故满射。三阶情形由对称、交错多重线性型的维数计数与第一 Bianchi 恒等式得到；二维时 Ricci 收缩消去多余迹，因而成为等价。
]

现在设群 $G$ 等距作用于伪度量空间 $(X,d)$。稳定平移长度为
$ tau(g) = inf_(n >= 1) frac(d(x,g^n x), n). $
次可加性保证其极限存在且与基点无关；$tau(g)>0$ 时称 $g$ 为 loxodromic。有限阶元素的稳定平移长度均为 $0$。若对每个 $epsilon.alt >= 0$ 存在 $R,N$，使 $d(x,y) >= R$ 时同时位移至多 $epsilon.alt$ 的元素至多 $N$ 个，则称作用为无圆柱的。无圆柱作用中，loxodromic 元素满足弱真不连续，其中心化子中位移有界的元素形成有限集。由生成集得到的 Cayley 图连通当且仅当该生成集生成 $G$；有限生成时闭字球有限，且不同有限生成族诱导的字度量彼此拟等距。

#theorem[无圆柱作用的分类][
无圆柱等距作用恰属于三类之一：轨道有界；轨道无界且群虚拟循环，此时存在 loxodromic 元素；或非初等，此时群含无穷多个两两独立的 loxodromic 元素。非初等等价于轨道无界且群非虚拟循环，也等价于存在两个边界不动点集不交的 loxodromic 元素。
]

在 Gromov 边界上，等距作用诱导自同胚作用。loxodromic 元素有互异的吸引端点与排斥端点，其边界不动点集恰为这两点；任意包含两端的开邻域，在充分高次幂下将排斥端的补集映入吸引端邻域。若存在上述非初等作用，称 $G$ 为无圆柱双曲群；此类群不虚拟循环、不交换，秩至少为二的自由群是其典型例子。非初等作用的极限集是完美集，且任意两个与极限集相交的开集都包含某个 loxodromic 元素的两端。

#theorem[极限集与最大有限正规子群][
非初等无圆柱作用的极限集无孤立点；逐点固定极限集的子群有限，并且是所有有限正规子群中唯一的最大者。每个有限正规子群都在极限集上平凡作用，固定三个互异边界点的子群亦有限。
]

#theorem[字双曲群的中心化子与生成][
设 $G$ 为字双曲群。其有限子群的阶有统一上界；无限阶元素 $g$ 的中心化子 $C_G(g)$ 虚拟循环。若存在同态 $phi: G -> bb(Z)$ 使 $phi(g)=1$，则
$ C_G(g) = lr(chevron.l g chevron.r) times T, $
其中 $T = C_G(g) inter op("ker") phi$ 有限。若 $G$ 非初等，则它可由有限多个无限阶元素生成；这也等价于其在任一有限对称生成集的单位边 Cayley 图上的作用非初等。
]

上述同态条件是必要的：在 $bb(Z) times bb(Z)_2$ 中取 $(2,1)$ 可见未加条件时结论失效；有限群与无限二面体群则表明非初等假设不可省略。

== 调和形式、闭测地线与远函数紧化

设 $(M,g,o)$ 为定向 $m$ 维光滑黎曼流形。对 $k+l=m$，光滑霍奇星号是 $bb(R)$-线性同构 $star_o: Omega^k(M) -> Omega^l(M)$，其平方为 $(-1)^(k l)$。记调和 $k$-形式空间为 $cal(H)^k(M)$，闭、恰当与余恰当形式空间分别为 $Z^k(M)$、$B^k(M)$、$B_l^*$，并记 $rho_o in Omega^m(M)$ 为黎曼体积形式。

#theorem[霍奇对偶与紧流形配分][
星号与霍奇拉普拉斯交换，故给出同构 $cal(H)^k(M) tilde.eq cal(H)^l(M)$，并在互补次数间互换闭与余闭、恰当与余恰当子空间。紧致无边定向黎曼流形上，上同调配分等于积分
$ integral_M alpha and star_o beta , $
即相应调和代表的 $L^2$ 内积；故自配对非负，且正维非空流形上为零当且仅当相应形式为零。又 $rho_o$ 调和，其 de Rham 类非零；$cal(H)^0(M)=Z^0(M)$，紧连通时 $cal(H)^0$ 与 $cal(H)^m$ 均一维。
]

#proof[
星号与拉普拉斯交换来自外微分与余微分的共轭关系，平方符号给出逆；$d star = star d^*$ 及其伴随给出闭、余闭和恰当、余恰当的对应。紧流形上分部积分得到配分公式，再由自配对非负及体积形式处处非零得到正定性。
]

圆周 $S^1$ 上常数 $1$ 与体积形式调和，而 $d(upright("Re")|_(S^1))$ 非调和。中维 $m=2k$ 且 $k$ 偶时，$cal(H)^k$ 按自对偶与反自对偶分解；闭自对偶中维形式自动调和，两类杯积正交，自对偶部分满足 $ integral alpha and alpha = integral abs(alpha)^2 rho_o $，其 de Rham 像交平凡。

曲线在开集上称为闭测地线，若它是测地线且在两不同时刻以非零相同速度回到同一点；若两速度仅成比例 $mu != 1$，则称弱闭。全时闭测地线是正周期的周期测地线。伪黎曼 Killing 场是满足
$ X g(Y,Z)=g([X,Y],Z)+g(Y,[X,Z]) $
的光滑向量场，即等距流的无穷小生成元。

#theorem[等距作用与闭测地线][
开序连通集上的闭测地线延拓为正周期全时测地线并保持速度平方。弱闭测地线必为类光，且其伪测地线区间不完备，故存在弱闭测地线的流形类光测地不完备。赋紧开拓扑的等距群 $"Isom"(M,g)$ 及其单位分支 $"Isom"_0$ 为齐性提供作用；Killing 场的协变导数为 $g$-斜伴随。若周期等距流的生成场在某点类空，则极大化 $g(X,X)$ 得类空闭测地线；若生成场处处类光，则得类光闭测地线。紧流形上非平凡周期等距流必产生闭测地线；环面作用经有理逼近及预紧单参数子群，给出类空、类时或一般闭测地线。
]

对伪度量空间 $X$ 及基点 $b$，远函数定义为 $h_b^y(x)=d(x,y)-d(b,y)$。其像在 $C(X,bb(R))$ 的紧收敛闭包称为远函数紧化，余集为远边界；它与 $bb(R)^X$ 中的点值闭包同胚。Rieffel 几乎测地线总在紧化中收敛，其极限点称为 Busemann 点。在固有直空间中，自 $b$ 出发的单位测地射线空间在时刻 $1$ 与单位球同胚，视觉紧化以这些射线为边界，并沿射线收敛到边界。

#theorem[远函数紧化、视觉紧化与 Busemann 点][
在固有长度空间中，远函数嵌入是拓扑嵌入，紧化与基点无关，远边界闭。实赋范空间单位向量 $u$ 的 Busemann 函数为
$ b_u(x)=sup_(f in partial norm(u))(-f(x))=lim_(t->infinity)(norm(x-t u)-t), $
其中 $partial norm(u)$ 是范数在 $u$ 处的次微分；对偶单位球的每个实极点均落在点值紧化中（Walsh 定理）。
]

对光滑 $S^1$-流形 $M$，取周期为 $1$ 的 Lie 代数生成元，Cartan 上链复形 $Omega^k_(S^1)(M)$ 由基本向量场的缩并与外微分构成，其微分平方为零，给出等变 de Rham 上同调 $H^k_(S^1)(M)$。其上定义次数加 $2$ 的 Euler 乘法、到普通 de Rham 上同调的限制，以及等变映射的拉回。

平面域上共形度量 $rho^2 abs(dif z)^2$ 的高斯曲率为 $-frac(Delta upright("log") rho, rho^2)$，其截面曲率等于该高斯曲率。$rho$-调和映射由相应 Wirtinger 方程定义，其 Hopf 微分由 $rho(f)^2$ 与全纯、反全纯 Wirtinger 导数的共轭乘积构成。

#theorem[Hopf 微分与 Reich–Strebel 能量][
若 $f$ 为 $rho$-调和且 $rho$ 适当光滑，则 Hopf 微分全纯；当 Jacobian 处处非零时逆命题成立，否则有退化反例。Hopf 微分对定义域的全纯预复合不变。Reich–Strebel 恒等式把能量差写成线性项与二次项之和，且关于能量密度单调。Wolf–Hitchin 恒等式为
$ e = 2 abs(phi) upright("cosh")(upright("log") norm(mu)^(-1)) , $
沿 Wolf 射线该比值严格单调趋于 $2 abs(phi)$。二维光滑对数截断的 Dirichlet 能量为常数除以 $upright("log")(delta^(-1))$，故随 $delta -> 0^+$ 趋于零。
]

== 双曲空间的模型、等距作用与凸性

本节固定实内积空间 $E$，记 $B_E$ 为单位球，$L$ 为洛伦兹形式。

#definition[双曲空间的三个模型][
设 $E$ 为实内积空间，$B_E=\{x in E | norm(x)<1\}$。在 $B_E$ 上定义 Beltrami–Klein 度量
$ g_K(x)(u,v) = frac(u dot v, 1-norm(x)^2) + frac((x dot u)(x dot v), (1-norm(x)^2)^2) . $
在 $E times (0,infinity)$ 上定义上半空间度量
$ g_H = frac(norm(dif x)^2 + (dif t)^2, t^2) . $
双曲面模型为
$ bb(H)_E = \{ (t,x) in bb(R) times E | t>0,\ t^2 - norm(x)^2 = 1 \} , $
其切空间上的度量由 $L((t,x),(s,y))=-t s + x dot y$ 的限制给出。
]

#theorem[基本度量与球面字典][
设 $op("dim") E=n$。对 $x in B_E$，$g_K(x)$ 是正定对称双线性形式，且
$ op("det") g_K(x) = (1-norm(x)^2)^(-(n+1)) . $
在上半空间模型中，对 $p=(x,t)$、$q=(y,s)$，
$ cosh d(p,q) = 1 + frac(norm(x-y)^2+(t-s)^2, 2 t s) . $
若 $d=op("dim") E>=1$，坐标盒 $\{ (x,t) | x in S,\ a<=t<=b \}$ 的双曲体积为
$ op("vol")_H = frac(op("vol")_E(S), d) (a^(-d)-b^(-d)) . $
以 $(c,k)$ 为欧氏中心、$r$ 为欧氏半径且 $0<=r<k$ 的球面，恰为双曲中心 $(c,sqrt(k^2-r^2))$、半径 $frac(1,2) log frac(k+r,k-r)$ 的双曲球面；反之亦然。双曲面模型上的指数映射沿单位测地线展开，对数映射为其逆。
]

#proof[
把 $g_K(x)$ 写成 $(1-norm(x)^2)^(-1) I + (1-norm(x)^2)^(-2) x x^(T)$，由秩一行列式引理得行列式，由径向与正交分解得正定性。上半空间距离由测地线方程得到，坐标盒体积由体积元 $t^(-(d+1)) dif x dif t$ 积分得到。球面字典是把欧氏球方程代入距离公式并解出中心与半径。指数与对数的互逆性来自沿同一单位测地线取相反参数。
]

记 $rho(h,g)=op("det") h / op("det") g$，称对称 $2$-张量 $k$ 为关于 $g$ 的 Killing 张量，若沿每条相应测地直线其平方长度或归一化平方长度为常数。记 $K_2(B_E,g)$ 为关于 $g$ 的 Killing 张量全体，则射影等价给出
$ k in K_2(B_E,g_K) <=> rho(g_K,delta)^(-2/(n+1)) k in K_2(B_E,delta) , $
其中 $delta$ 为欧氏度量。更一般地，任意正定对称 $2$-张量 $h$ 满足 Hangan–Killing 桥
$ rho(h,g_K)^(-2/(n+1)) h in K_2(B_E,g_K) <=> rho(h,delta)^(-2/(n+1)) h in K_2(B_E,delta) . $
当 $n=3$ 时指数为 $-1/2$。张量 $(1+norm(x)^2) delta$ 与 $(1+norm(x)^2) g_K(x)$ 分别给出非 Killing 的锐性见证。

#theorem[等距群与边界刚性][
射影线性群 $"PGL"(2,bb(R))$ 通过分式线性变换作用于上半平面及其理想边界。定向特征 $"PGL"(2,bb(R)) -> lr(\{1,-1\})$ 的核为 $"PSL"(2,bb(R))$，后者指数为 $2$。$"PGL"(2,bb(R))$ 中的等距变换分为恒等、椭圆、抛物、双曲平移、镜面反射与滑移反射六类；$"PSL"(2,bb(R))$ 中的元素则满足恒等、椭圆、抛物、双曲四分法。Friedrich 障碍断言：若 $r$ 为椭圆元，则对任意 $t$，交换子 $t r t^(-1) r^(-1)$ 在 $"PSL"(2,bb(R))$ 中绝不椭圆；在 $"SL"(2,bb(R))$ 中其迹至少为 $2$。进一步，若两个双曲元具有互不相交的四个理想端点，则含它们的子群在 $"PGL"(2,bb(R))$ 中的中心化子平凡；边界上的四点因此具有刚性。
]

对单位向量 $u in E$ 与 $p=(t,x) in bb(H)_E$，定义 Busemann 函数
$ b_u(p) = log(t - x dot u) . $
闭极限球为 $H_(u,c)=\{p in bb(H)_E | b_u(p)<=c\}$。若集合 $Omega$ 是若干闭极限球之交，则称其为极限球凸集；等价地，每个外部点都被某个闭极限球严格分离。紧且内点非空的极限球凸集称为极限球凸体，其对数支撑函数定义为 $u_Omega(u)=sup_(p in Omega) b_u(p)$。

#theorem[极限球凸集的几何][
闭极限球、闭测地球及其任意交均为极限球凸集；非空紧极限球凸集的闭 $epsilon$-增厚仍为极限球凸集，且极限球凸紧集在 Hausdorff 距离下封闭。若 $a in A$ 是外部点 $x$ 的最近点，则存在单位向量 $u$ 使
$ A subset.eq H_(u,c), quad c=b_u(a), quad b_u(x)=b_u(a)+d(x,a) . $
因此支撑极限球可由最近点构造。若紧极限球凸体 $A$ 含半径 $rho>0$ 的最大内切球，球心为 $o$，则对所有 $p in A$，
$ d(o,p) <= op("arcosh")(exp rho) < rho + log 2 ; $
其外接半径不超过 $2(rho+sqrt(rho))$。具有一致正内切半径的紧极限球凸集满足 Blaschke 选择性质。
]

#theorem[全测地子空间与三角学][
称线性子空间 $W subset.eq bb(R) times E$ 类时，若存在 $w in W$ 使 $L(w,w)<0$。$bb(H)_E$ 的 $k$ 维全测地子流形与 $(k+1)$ 维类时线性子空间一一对应。对单位类空向量 $u,v$，相应测地超平面相交、相切、超平行分别当且仅当 $abs(L(u,v))<1$、$abs(L(u,v))=1$、$abs(L(u,v))>1$；超平行时公共垂线距离为 $op("arcosh") abs(L(u,v))$。在三维中，允许理想与超理想顶点的广义双曲三角形在正时洛伦兹群下合同，当且仅当外法向量的洛伦兹 Gram 矩阵相同；普通双曲三角形亦由内角唯一决定。直角双曲三角形满足十组 Napier–Ratcliffe 恒等式，Lambert 四边形满足六条正弦–双曲函数关系。
]

在极坐标下，双曲梯度与 Laplace–Beltrami 算子分解为径向项与球面项；$S^m$ 上的球谐函数给出正交分解、特征值 $k(k+m-1)$ 及 Parseval 恒等式。对平面内光滑一致极限球凸域，Heintze–Karcher 不等式及其等号情形由周期 Wirtinger 不等式推出。闭双曲流形由 $O^(+)(m+1,1)$ 中的离散无挠余紧格表示；其等距类、有限覆盖与可公度性通过格的共轭和有限指数包含关系刻画，圆周与亏格 $2$ 曲面分别给出维数 $1$ 与 $2$ 的具体见证。

== 双曲几何中的测度、四元数空间与等周不等式

设 $kappa>0$。在上半平面 $bb H=\{z in bb C divides upright("Im") z>0\}$ 与单位圆盘 $bb D=\{abs(z)<1\}$ 上，分别令曲率 $-κ$ 的 Poincaré 面积元为
$ dif μ_κ = frac(1, κ y^2) dif x dif y quad (y>0), $
$ dif ν_κ = frac(4, κ (1 - abs(z)^2)^2) dif x dif y quad (abs(z)<1), $
并在模型之外取零。相应的曲线长度元分别为
$ frac(abs(dif z), sqrt(κ) y), quad frac(2 abs(dif z), sqrt(κ) (1 - abs(z)^2)). $

#definition[负常曲率面积与长度][
上述面积测度与长度元给出曲率 $-κ$ 的 Poincaré 面积和曲线长度。面积与长度关于 $κ$ 分别按 $κ^(-1)$ 与 $κ^(-1/2)$ 缩放，且圆盘情形满足有限性不依赖于 $κ$。中心圆盘 $abs(z)<r$ 的面积为 $frac(4π r^2, κ(1-r^2))$，闭圆盘具有同一面积。
]

上半平面与圆盘由 Cayley 变换 $C(w)=frac(i(1+w),1-w)$ 互换。该变换保持曲率 $-κ$ 的 Poincaré 面积、曲线长度以及 Jordan 内部；紧集经变换后仍与实轴保持正距离。

#theorem[等周不等式][
设 $gamma$ 是上述任一模型中的简单闭绝对连续曲线，围成面积为 $A$ 的 Jordan 区域，周长为 $L$。则
$ 4π A + κ A^2 <= L^2. $
若区域由有限多个简单闭曲线围成，且其面积被各 Jordan 内部面积之和控制，或该区域被这些内部之并覆盖，则相应的多分支等周不等式同样成立。
]

转向四元数双曲几何。在 $bb H^(n+1)$ 上取符号 $(n,1)$ 的 Hermite 型 $chevron.l z, w chevron.r=w^* J z$，其中 $J$ 为 Siegel 矩阵。负锥、零锥及其并分别由 $Q(z)=upright("Re") chevron.l z, z chevron.r$ 的符号刻画，右乘非零四元数保持这些锥。

#definition[四元数双曲空间][
将负锥、零锥与非正锥在右四元数射影空间 $bb P(bb H^(n+1))$ 中射影化，得到四元数双曲空间 $bold(H)_(bb(H))^n$、理想边界 $partial bold(H)_(bb(H))^n$ 及其闭包。保持 $J$ 的矩阵组成 $upright("Sp")(n,1)$，其模去中心 $\{ I, -I \}$ 的射影商为 $upright("PSp")(n,1)$。若 $z,w$ 是 $p,q$ 的非零齐次提升，则 Bergman 距离满足
$ cosh^2 frac(ρ(p,q), 2) = frac(abs((chevron.l z, w chevron.r))^2, Q(z) Q(w)). $
]

#theorem[四元数双曲空间的对称性][
$rho$ 是 $bold(H)_(bb(H))^n$ 上的度量，$upright("Sp")(n,1)$ 的各元素均为等距。该群在空间上传递、在理想边界上双传递，并在内点上两点齐性：距离相等的两对点属于同一轨道。任意两个不同内点唯一确定一条有向单位速测地线的有序端点；到四元数直线及测地线的正交投影满足双曲勾股恒等式，并具有唯一最近点性质。理想边界中的实圆恰为全实符号 $(2,1)$ 三维子空间与零锥相交的射影化，且为 $upright("Sp")(n,1)$ 所保持。
]

#proposition[复双曲平面与 Heisenberg 边界][
在 $bb C^(2,1)$ 上，二次型 $Q(z)=2 upright("Re")(z_0 overline(z_2))+abs(z_1)^2$ 的负线与零线分别给出复双曲平面及其理想边界，并与 Siegel 域 $2 upright("Re") z_1+abs(z_2)^2<0$ 等价。除尖点外的边界由三维 Heisenberg 群参数化；其 Cygan 度量左不变并满足三角不等式。不定酉群 $U(2,1)$ 及其射影商 $upright("PU")(2,1)$ 忠实作用，固定尖点的元素唯一分解为伸缩与 Heisenberg 等距之积。等距球面与脊球面在 Heisenberg 坐标中正是相应 Cygan 球面，半径为 $sqrt(2 / norm(M_(2 0)))$。由虚二次序 $cal(O)_d$ 定义的 Picard 模群 $Gamma_d$ 具有由平移和旋转生成的尖点稳定子，其投影核为 $2 sqrt(d)$ 的整数倍竖直平移；最大等距球面的半径为 $sqrt(2)$，并存在范数下降的生成判别。
]

#theorem[Poincaré 球紧化与临界指数][
实双曲 $m$ 维空间的内点与视觉边界连续嵌入单位闭球，Poisson 核及 Lorentz 群作用可连续延拓至该闭球。若集合中的不同点具有统一的距离下界，则半径 $R$ 的球内至多有 $C e^(m R)$ 个点；因此临界指数 $D$ 满足 $D<=m$，且当 $s>m$ 时相应的 Poincaré 级数收敛。极限集由 Poincaré 球像的闭包与边界球的交给出，并且整个视觉边界都属于该极限集。
]

== Siegel 空间、双曲三角学与单形

#definition[Siegel 域与 Heisenberg 群][
设 $E$ 为复内积空间。在 $bb(C) times E times bb(C)$ 上，对 $Z=(z,w,t)$、$Z'=(z',w',t')$ 定义
$ Phi(Z,Z') = - (overline(z) t' + overline(t) z') + chevron.l w, w' chevron.r . $
在 $bb(C) times E$ 上写 $p=(z,w)$，置
$ h(p)=2 op("Re") z - norm(w)^2 . $
开 Siegel 域与有限理想边界分别为 $cal(S)(E)=lr(\{p | h(p)>0\})$ 与 $h(p)=0$。齐次提升为 $iota(z,w)=(z,w,1)$。Cayley 坐标
$ u_0(p)=frac(z-1/2,z+1/2), quad u_h(p)=(z+1/2)^(-1) w $
满足
$ 1 - abs(u_0(p))^2 - norm(u_h(p))^2 = frac(h(p), abs(z+1/2)^2). $
Siegel Heisenberg 群 $frak(N)(E)=E times bb(R)$ 的中心是垂直子群 $\{0\} times bb(R)$，其伸缩自同构与平移均保持 $h$；它在每个高度等值面上单传递，并且由 $(w,t)$ 对应到边界点 $(frac(1,2) norm(w)^2 + i t, w)$ 给出与有限理想边界的等变双射。
]

#theorem[Siegel 双曲度量][
对开 Siegel 域中的 $p,q$，反转 Hermite Cauchy–Schwarz 不等式
$ h(p) h(q) <= abs(Phi(iota(p),iota(q)))^2 $
成立，等号当且仅当 $p=q$。因此
$ cosh d(p,q) = frac(abs(Phi(iota(p),iota(q))), sqrt(h(p) h(q))) $
给出内在复双曲度量，基点为 $o=(1/2,0)$，而 $frak(N)(E)$ 的作用由复双曲等距组成。
]

#proof[
关键是把 $iota(p)$ 与 $iota(q)$ 张成的二维子空间上的 Gram 行列式写开，其非负性正由 $h(p),h(q)>0$ 给出。等号迫使两向量线性相关，比较提升的第三坐标即得 $p=q$。同一恒等式整理为双曲余弦公式，并满足三角不等式，从而得到所述内在度量。
]

在实内积空间 $E$ 的上半单位双曲面 $cal(H)_E$ 上取内蕴距离 $d$，并记 Lorentz 配对为 $B$。对 $q,r != p$，记 $T_p(q)$ 为 $q$ 在 $p$ 处切空间上的正交投影，定义顶点角
$ theta_p(q,r) = arccos frac(B(T_p(q),T_p(r)), sinh d(p,q) sinh d(p,r)) in lr([0,pi]). $
三点 $p,q,r$ 称为非共线，若三条严格三角不等式均成立。其振幅与角亏分别为
$ cal(A)(p,q,r) = 1 - cosh^2 d(q,r) - cosh^2 d(p,r) - cosh^2 d(p,q) + 2 cosh d(q,r) cosh d(p,r) cosh d(p,q), $
$ delta(p,q,r) = pi - lr(theta_p(q,r) + theta_q(r,p) + theta_r(p,q)). $

#theorem[双曲三角基本定理][
对 $q,r != p$，第一余弦定律为
$ cosh d(q,r) = cosh d(p,q) cosh d(p,r) - sinh d(p,q) sinh d(p,r) cos theta_p(q,r). $
由此，$theta_p(q,r)=pi/2$ 等价于 $cosh d(q,r)=cosh d(p,q)cosh d(p,r)$，此时斜边严格长于两条直角边；而 $theta_p(q,r)=pi$ 与 $0$ 分别刻画度量介于和同射线关系。正弦定律为
$ sinh d(p,r) sin theta_p(q,r) = sinh d(q,r) sin theta_q(p,r), $
对非共线三点还有第二余弦定律
$ cosh d(q,r) = frac(cos theta_q(r,p) cos theta_r(p,q) + cos theta_p(q,r), sin theta_q(r,p) sin theta_r(p,q)). $
非共线时任意两角之和及三角之和均小于 $pi$；对互异三点，角亏非负，且其严格为正当且仅当三点非共线。此外，即使位于不同实内积空间，非共线双曲三角形的对应角相等也必推出对应边相等，即具有 AAA 刚性。
]

#theorem[平行角与渐近直角三角形][
定义 Lobachevsky 平行角
$ Pi(d)=2 arctan(exp(-d)). $
它取值于 $lr((0,pi))$，满足 $sin Pi(d)=1\/cosh d$、$cos Pi(d)=tanh d$、$Pi(d)=arccos(tanh d)$，在 $bb(R)$ 上严格递减，且 $lim_(d -> +infinity) Pi(d)=0$；当 $d>0$ 时 $tan Pi(d)=1\/sinh d$。在 $cal(H)_E$ 中，从 $p$ 沿单位切向量 $v$ 出发的单位速度测地射线为
$ r(t)=cosh t thin p + sinh t thin v. $
若 $q != p$，则当 $t>0$ 时 $theta_q(p,r(t))<Pi(d(p,q))$，并且当 $t -> +infinity$ 时该内角趋于 $Pi(d(p,q))$。
]

在 $cal(H)_(bb(R)^n)$ 中，由顶点 $v_0,dots.h,v_n$ 给出一个 $n$-单形；齐次坐标线性无关时称其非退化。设 $V$ 为顶点齐次坐标组成的矩阵，令边矩阵的元素为 $E_(i j)=cosh d(v_i,v_j)$，取 $J=op("diag")(1,-1,dots.h,-1)$，并以 $J V^(-1)$ 的列定义对偶向量 $v^i$。将其归一化得到唯一的外向单位类空面法向量 $n_i$，并定义面 Gram 矩阵 $G_(i j)=B(n_i,n_j)$ 与二面角 $theta_(i j)=arccos(-G_(i j))$。

#theorem[双曲单形的对偶与刚性][
非退化单形的边矩阵满足 $E=V J V^T$，故 $det E=(-1)^n (det V)^2$。对偶向量的 Lorentz 配对等于 $-E^(-1)$；对 $n>=1$，每个对偶向量严格类空，其归一化给出唯一的外向单位类空面法向量。对 $n>=2$ 及 $i != j$，有 $theta_(i j) in lr((0,pi))$。当 $n=3$ 时，$G$ 的行列式为负而所有余子式为正；若 $C_(i j)$ 为 $G$ 的余子式，则极对偶公式
$ E_(i j)=frac(C_(i j),sqrt(C_(i i) C_(j j))) $
恢复边矩阵。最后，在保持时间方向的 Lorentz 等距群 $O^+(1,n)$ 下，非退化单形由其边矩阵唯一决定；两个单形中只要有一个非退化，它们全等当且仅当边矩阵相同。对四面体，Lorentz 全等、边矩阵相等与面 Gram 矩阵相等三者等价。
]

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

== 超平面配置：交格、自由性与面计数

设 $K$ 为域，$V$ 为有限维 $K$-向量空间。中心超平面配置 $cal(A)$ 是有限个过原点的超平面的集合；其中心为所有超平面的交，秩为中心余维数。类似地，仿射配置由有限个仿射超平面组成；多重配置 $(cal(A),k)$ 则给每个超平面 $H$ 赋予重数 $k_H$，其定义多项式为 $product_(H in cal(A)) ell_H^(k_H)$。

#definition[交格与特征多项式][
中心配置的所有子空间交按反包含排序，构成交格 $L(cal(A))$，其最小元为全空间。定义 Möbius 函数 $mu(X,Y)$ 与特征多项式
$ chi(cal(A), t) = sum_(X in L(cal(A))) mu(bot, X) t^(op("dim") X) . $
仿射配置以非空交集构成类似偏序，并按交集维数定义特征多项式。若交格序同构，则称两个配置组合等价。
]

中心配置的自由性可用对数导子刻画。令 $S=K[x_1, ..., x_n]$，$Q=product_(H in cal(A)) ell_H$ 为定义多项式。导子 $theta$ 称为对数的，若 $theta(ell_H)$ 属于由 $ell_H$ 生成的主理想；这些导子构成 $S$-模 $D(cal(A))$。配置自由，即 $D(cal(A))$ 是自由 $S$-模。

#theorem[Saito 判别法][
设 $theta_j$ 是齐次对数导子，次数为 $d_j$。则 $theta_j$ 构成 $D(cal(A))$ 的一组基，当且仅当 Saito 行列式 $op("det")(theta_j(x_i))$ 与定义多项式 $Q$ 相差一个非零常数因子；此时必有 $sum_j d_j = |cal(A)|$。次数多重集称为该自由配置的指数。
]
#proof[
关键是比较整除性与次数。对数条件给出 Saito 行列式被 $Q$ 整除；当两者次数相等时，商为常数，所得导子组生成整个对数导子模。反向由基的秩与行列式次数比较得到。
]

Terao 的加法–删除定理把自由性递归化。对 $H in cal(A)$，记限制 $cal(A)^H$ 为其余超平面与 $H$ 的交所成的配置。

#theorem[Terao 加法–删除与因子分解][
若删除 $cal(A) without {H}$ 与限制 $cal(A)^H$ 分别自由，指数多重集为 $E$ 与 $d$ 的多重集并、 $E$，则 $cal(A)$ 自由，指数多重集为 $E$ 与 $d+1$ 的多重集并；反向删除定理也成立。进一步，若 $cal(A)$ 是无限域上的自由中心配置，则
$ chi(cal(A), t) = product_(d in E) (t - d) , $
其中 $E$ 为指数多重集。
]
#proof[
加法–删除由对数导子的限制映射及指数次数相加得到。因子分解则借助 Solomon–Terao 分级复形，将导子模的 Hilbert 级数与交格 Möbius 函数比较，得到特征多项式的整除关系，再由首项与次数确定等式。
]

实仿射配置的每个符号向量层是凸面；一般位置即简单配置。任意 $n$ 个超平面在 $d$ 维空间中所围区域数不超过 $sum_(k=0)^d binom(n,k)$，总面数不超过 $sum_(k=0)^d 2^k binom(n,k)$，简单配置达到总面上界。三维中心情形还有下述经典约束。

#theorem[Melchior 不等式][
设 $cal(A)$ 是三维实向量空间中的有限简单本质中心配置，$t_k$ 为恰有 $k$ 个超平面经过的交线数。则
$ sum_(k=2)^(|cal(A)|) (3-k) t_k >= 3 , $
等价地 $t_2 >= 3 + sum_(k >= 4) (k-3) t_k$。该不等式对射影平面线配置及点配置有对应形式，并给出非共线平面点集至少确定三条普通线的结论。
]
#proof[
把配置限制到单位球面或射影平面，对顶点、边、面使用 Euler 公式；再按交线的重数双计数腔壁，消去一维面数即可得到该不等式。等号情形对应单纯线配置。
]

二维中心多重配置具有完整的自由性理论。称 $(cal(A),k)$ 平衡，若对每个 $H in cal(A)$ 有 $2k_H < sum_(J in cal(A)) k_J$。

#theorem[二维多重配置][
设 $V$ 为二维 $K$-向量空间。Ziegler 定理断言：任意中心多重配置 $(cal(A),k)$ 都自由。若 $K$ 特征为零且 $(cal(A),k)$ 平衡，指数为 $d_1 <= d_2$，则 Abe 给出
$ |d_1 - d_2| <= |cal(A)| - 2 . $
此界在正特征下可以失效。
]
#proof[
Ziegler 定理通过把一条直线化为坐标轴并直接构造两个齐次对数导子得到。Abe 界由二维交格的 Möbius 关系和导子次数估计推出；正特征反例来自重数多项式在模 $3$ 下的重根退化。
]

最后，自由性有组合不变性。配置称为加性自由，若存在从空配置到它的滤过，每一步增加一个超平面且所到配置保持自由。

#theorem[Abe 组合不变性][
若中心配置 $cal(A)$ 与 $cal(B)$ 的交格序同构，则 $cal(A)$ 加性自由当且仅当 $cal(B)$ 加性自由。进一步，若 $cal(A)$ 加性自由且 $L(cal(A))$ 与 $L(cal(B))$ 序同构，则 $cal(B)$ 自由。
]
#proof[
交格序同构把原子对应到超平面，并把限制与删除对应起来。沿此对应逐项运输 $cal(A)$ 的自由滤过，每一步的 Saito 行列式条件保持不变，故加性自由在两边同时成立。自由性沿滤过传递，于是第二结论成立。
]

此外，Athanasiadis 的有限域点计数法表明：有理仿射配置的模 $p$ 补集计数在充分大的素数处决定其特征多项式；仅以域的大小作阈值并不足够，二维反例已说明这一点。匹配配置的模约化补集则恰好对应图的正常边权函数，因而其特征多项式只依赖于图同构与边标号。

== 超平面配置的层数、超可解性与区域计数

设 $E$ 为有限维实赋范空间。对线性子空间 $W subset.eq E$ 与子集 $X subset.eq E$，若存在 $r>0$ 使每点 $x in X$ 到 $W$ 的距离不超过 $r$，则称 $W$ 以正管状界包围 $X$。

#definition[子集层数][
$ ell(X) = min lr(\{ op("dim") W | W subset.eq E, exists r > 0, forall x in X, op("dist")(x,W) <= r \}). $
]

此量在包含关系下单调，且在平移、闭包与单射仿射映射下不变，一般仿射映射不增加它；$ell(X)=0$ 当且仅当 $X$ 度量有界。二维中，有界开三角形、开带与正象限的层数分别为 $0,1,2$。

对线性泛函 $g_i$ 与实数 $d_i$，令开多面体 $P=\{x | d_i<g_i(x)\}$，其衰退锥为 $C=\{v | 0<=g_i(v)\}$。

#theorem[开多面体层数公式][
若 $P$ 非空且由有限多个开半空间之交给出，则
$ ell(P) = op("dim") op("span") C. $
]

#proof[
任一点 $v in C$ 给出 $P$ 中的一条射线，故包围 $P$ 的子空间必含 $v$，从而给出下界。反之，将约束投影到沿 $op("span") C$ 的商空间后，可行方向消失而所得有界，于是 $P$ 到 $op("span") C$ 有一致正距离。
]

下面转向域 $K$ 上的有限中心超平面配置 $cal(A)$。其所有平坦构成交格，秩记为 $op("rank")$。对平坦 $X,Y$，若
$ op("rank")(X or Y) + op("rank")(X and Y) = op("rank") X + op("rank") Y, $
称 $(X,Y)$ 为模对；若 $X$ 与一切平坦构成模对，则称 $X$ 为模平坦。

#definition[超可解配置][
有限中心超平面配置 $cal(A)$ 称为超可解的，若其交格中存在从最小元到最大元、由模平坦组成的极大链。
]

等价地，也可用长度等于秩且每层为闭子配置的滤过来刻画。

#theorem[超可解性的递归刻画][
当 $op("rank") cal(A)>0$ 时，$cal(A)$ 超可解当且仅当其交格有模余原子 $X$，且由包含 $X$ 的超平面所得的局部化超可解。于是秩不超过 $2$ 的配置均超可解，直积保持超可解性；辫配置对任意域均超可解，而三维一般位置的四中心超平面配置在任意域上都不超可解。
]

对有限线性子空间配置 $cal(S)$，以其交格上的 Möbius 函数 $mu$ 定义特征多项式
$ chi_(cal(S))(t) = sum_(X in L(cal(S))) mu(bot,X) t^(op("dim") X). $

#proposition[Rota 符号与有限域计数][
对有限中心超平面配置 $cal(A)$ 及任一平坦 $Y$，有
$ (-1)^(op("rank") Y) mu(bot,Y) > 0. $
若 $cal(S)$ 是有限域 $bb(F)_q$ 上由真子空间组成的配置，则 $chi_(cal(S))(q)$ 等于其补集的点数。
]

当子空间由整系数矩阵的核定义时，充分大素数处的补集点数唯一决定相应的有理特征多项式。

现设 $cal(A)$ 为有限维实向量空间 $V$ 中的有限仿射超平面配置，称补集的连通分支为区域，记其总数为 $r(cal(A))$。

#theorem[区域计数与 Zuev 下界][
若维数为 $n$，则
$ r(cal(A)) = (-1)^n chi_(cal(A))(-1). $
此外，在通常的非退化条件下，配置的仿射平坦总数不超过 $r(cal(A))$。
]

#proof[
沿属于配置的超平面删除并限制，区域数与特征多项式满足同一递推，自空配置出发归纳即得第一式；平坦与区域之间的关联给出第二式。
]

有限维时，区域恰为非空开符号室，故为开集。赋予区域子集层数后可分层计数，各层总数之和等于区域总数；中心配置的区域全处于最高层，而平行地添加超平面保持最高层区域数，并给出其余层计数的递推。

最后，对中心超平面配置赋予自然数重数即得多重配置。二维情形的对数导子模总有齐次基，其度数 $d_0,d_1$ 之和等于总重数；记 $Delta=|d_0-d_1|$。

#theorem[二维多重配置的指数][
设 $(cal(A), k)$ 是二维 $K$-向量空间中的有限中心多重配置，总重数 $|k|=sum_(H in cal(A)) k_H$。其对数导子模有齐次基，且 $d_0+d_1=|k|$。将任一 $H in cal(A)$ 的重数增加 $1$ 会使 $Delta$ 恰改变 $1$。若 $|k|<=2k_H$，则
$ lr(\{d_0,d_1\}) = lr(\{k_H, |k|-k_H\}). $
当 $|k|=2e+2$ 时，$Delta=0$ 当且仅当不存在次数为 $e$ 的非零齐次对数导子。
]

小重数情形另有闭公式。

三维实空间中的有限简单本质中心配置满足每个二维面恰邻接两个室，每个室至少邻接三面墙。每室恰邻接三面墙等价于 $3|"室"|=2|"墙"|$，也正是 Melchior 不等式的等号情形；对极射线作双计数可在非近铅笔情形得到进一步下界。

== 超曲面刚性与关联几何

以下设 $n >= 1$。在 $bb(R)^(n+1)$ 中，记 $cal(H)^n$ 为 $n$ 维 Hausdorff 测度，$abs(Omega)$ 为体积。

#definition[正则区域与周长][
若 $Omega$ 是非空有界开集，且边界每点邻域内可写为 $C^2$ 函数 $phi$ 的零集，满足 $Omega inter U = lr(\{ y in U | phi(y) < 0 \})$ 与 $nabla phi != 0$，则称 $Omega$ 为 $C^2$ 有界区域。其周长与体积为
$ P(Omega) = cal(H)^n(partial Omega), quad abs(Omega). $
单位球满足 $P(bb(B)_1) = (n+1) abs(bb(B)_1)$。对开球，固定方向移动超平面的临界参数等于球心在该方向的坐标；边界切触球条件关于半径单调。
]

对 $C^2$ 区域，$partial Omega$ 的单位外法向与平均曲率 $H$（法向场的切向散度）存在且唯一，$H$ 连续；$H/n$ 为归一化平均曲率。若从内点 $c$ 到边界的最大距离为 $R$，则对应边界点 $x$ 满足 $nu(x) = (x-c)/R$ 且 $H(x) >= n/R > 0$。

#theorem[平均曲率刚性][
设 $Omega$ 为有界连通 $C^2$ 区域。则 $partial Omega$ 上 $H$ 为常数当且仅当 $Omega$ 为开球。若 $H>0$，Heintze--Karcher 不等式
$ (n+1) abs(Omega) <= integral_(partial Omega) n/H dif cal(H)^n $
成立，等号当且仅当 $Omega$ 为球；等号也等价于存在满足相应二阶导数与边界梯度条件的扭转势。若归一化平均曲率不超过 $1$，Almgren 原理给出 $P(bb(B)_1) <= P(Omega)$，等号仍仅对球取得。
]

#definition[各向异性表面张力与 Wulff 形][
非负、仅原点为零、正齐次且次可加的函数 $F$ 称为表面张力。其对偶范数为
$ F^*(x) = op("sup")_(F(v) <= 1) "inner"(x,v). $
令 $W_F(x_0,t) = lr(\{ x | F^*(x-x_0) <= t \})$。各向异性周长为 $P_F(Omega) = integral_(partial Omega) F(nu(x)) dif cal(H)^n$；各向异性平均曲率由 $nabla F(nu)$ 的切向散度给出。若 $F^2/2$ 在远离原点处 $C^2$ 且二阶导数一致正定，则称 $F$ 一致凸。
]

#theorem[各向异性 Minkowski 恒等式][
对 $C^2$ 有界区域，
$ (n+1) abs(Omega) = integral_(partial Omega) "inner"(x,nu(x)) dif cal(H)^n. $
对一致凸的 $F$，还有
$ n P_F(Omega) = integral_(partial Omega) H_F(x) "inner"(x,nu(x)) dif cal(H)^n. $
此时某边界点满足 $H_F>0$；任意内切 Wulff 形满足 $s H_F <= n$ 及行列式不等式，等号时为脐点。若 $H_F$ 为正常数 $c$，则每个内点 $z$ 可表为 $z = x - s nabla F(nu(x))$，其中 $x in partial Omega$。
]

转向关联几何。除环上的仿射空间中，不同两点唯一决定直线；若点集包含任两点连线则称线封闭。基域为 $bb(F)_3$ 时，线封闭集必为仿射子空间；基本仿射几何定理说明，维数至少 $2$、域基数大于 $2$ 时，保持共线性的双射唯一分解为 $v mapsto L v + t$，其中 $L$ 半线性；保持弱介于关系时在半序域上同样成立。圆几何由点、圆及 $rho <= 2$ 个平行关系组成；在点 $p$ 的剩余为仿射平面。有限阶 $q$ 时，按 $rho = 0,1,2$，点数依次为 $q^2+1$、$q(q+1)$、$(q+1)^2$。

偏线性点线结构若每线至少三点、任意两点恰在一线且存在非共线三点，并对任一不在线上的点，其与该线共线点恰一个或为全部，称为极空间；共线点恒唯一的厚情形即广义四边形。全由两两共线点组成的子空间称奇异子空间，其包含链长度减一为射影秩。

#theorem[有限极空间计数][
设有限极空间秩为 $n >= 2$、参数为 $(s, dots, s, t)$ 且 $s >= 2$。令 $binom(n,r)_s$ 为高斯二项式系数，则秩 $r$ 奇异子空间数为
$ N_r = binom(n,r)_s product_(u=0)^(r-1) (s^(n-1-u) t + 1), quad 0 <= r <= n. $
特别地 $N_1 = abs(P) = (s^(n-1)t+1)(s^n-1)/(s-1)$。当 $r+2 <= n$ 时，在秩 $r$ 奇异子空间处的剩余仍为秩 $n-r$ 的有限极空间；辛空间与双曲二次曲面给出 $W(2n-1,F)$ 与 $Q^+(2n-1,F)$ 两类实现。
]

#theorem[平面点线关联界][
设 $P$ 为有限点集，$L$ 为有限仿射直线族，$I(P,L)$ 为关联数。在任意二维实向量空间中，
$ I(P,L) <= 4 lr((abs(P)^(2/3) abs(L)^(2/3) + abs(P) + abs(L))). $
在素域平面中，Stevens--de Zeeuw 定理给出绝对常数控制的关联上界，并在 $abs(P) <= p^(8/5)$ 时推出 $k >= 2$ 的富线估计与 $L^2$ 矩截断；$k=1$ 时结论不成立，因过单点的直线可无限多。
]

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

== 积分几何、凸体赋值与各向同性对数凹分析

以下 $E$ 表示有限维实内积空间，$bb(S)(E)$ 为其单位球面。

#definition[方向投影与有向直线测度][
对 $theta in bb(R)$，令 $u_theta = (cos theta, sin theta)$，并记
$ pi_theta(z) = lr(chevron.l z, u_theta chevron.r). $
对 $E subset.eq bb(C)$，定义其 Favard 长度为
$ "Fav"_infinity(E) = frac(1, pi) integral_0^pi lambda_1(pi_theta(E)) dif theta. $
有向直线空间取 $cal(L)(E) = bb(S)(E) times E$，其中 $(u,z)$ 表示过 $z$、方向为 $u$ 的直线。在基本域
$ cal(F)_E = lr(\{ (u,z) | lr(chevron.l u,z chevron.r) in [0,1) \}) $
上，以单位球面测度与体积之积的限制定义运动不变测度 $mu_"kin"$。
]

#theorem[Buffon–Crofton 恒等式与射线投影][
设 $cal(H)(E)$ 为与 $E$ 相交的有向直线之集。对 $sigma$-紧 $E subset.eq bb(C)$，
$ mu_"kin"(cal(H)(E)) = 2 pi "Fav"_infinity(E). $
若以命中闭圆盘 $D(c,r)$ 为条件，则对 $E subset.eq D(c,r)$ 有
$ bb(P)_(c,r)(cal(H)(E)) = frac("Fav"(E), 2 r). $
平面凸环上的 Crofton 周长由截线 Euler 特征积分给出，并满足 $P(C) = pi "Fav"(C)$（$C$ 为紧凸集）。另一方面，平行射线投影满足超平面 Fourier 切片定理：其频率变换等于原函数在同一频率处的值；维数至少为 $2$ 时，若沿几乎所有方向的射线投影几乎处处为零，则原 $L^1$ 函数几乎处处为零。
]

#theorem[Hadwiger Euler 特征][
紧凸集的有限并构成凸环 $cal(R)(E)$。Hadwiger Euler 特征由纵向切片的一维 Euler 特征及其左跳跃和递归定义，因而在 $cal(R)(bb(R))$、$cal(R)(bb(R)^2)$、$cal(R)(bb(R)^3)$ 上是平移不变、刚性运动不变的赋值。在一维它等于连通分支数，在任意非空紧凸集上等于 $1$。三维情形还给出与表面积及平均曲率对应的 Crofton 赋值；例如闭球的 Crofton 表面积为 $4 pi r^2$。
]

#definition[$alpha$-凹函数与 Ball 体][
设 $alpha > 0$，$f >= 0$。若函数 $f(x)^alpha$ 在 $s inter op("supp") f$ 上为凹函数，则称 $f$ 在 $s$ 上为 $alpha$-凹。若 $0 < beta <= alpha$，则 $alpha$-凹蕴含 $beta$-凹，且任意正指数 $alpha$-凹函数均为对数凹；锥幂模型
$ x -> c max(0, 1 - op("gauge")_L x)^(1/alpha) $
给出典型例子。对 $p > 0$ 及 $g : E -> bb(R)$，令
$ I_p(g,x) = integral_0^infinity p t^(p-1) g(t x) dif t, quad K_p(g) = lr(\{ x in E | g(0) <= I_p(g,x) \}), $
其中积分按非负 Lebesgue 积分理解。
]

#theorem[Ball 体的凸性与单调性][
若 $x -> max(0, g(x))$ 对数凹，则 $I_p(g,x)$ 关于 $x$ 拟凹，从而 $K_p(g)$ 为凸集；当 $0 < p <= q$ 且 $g(0) > 0$ 时，射线积分的标准化包含关系给出 $K_p(g)$ 到 $K_q(g)$ 的单调包含。该结论由一维调和平均积分不等式推出。若 $g$ 连续、上方有界、紧支撑且 $g(0) > 0$，则 $K_p(g)$ 为星体；$g$ 偶对称时它为中心对称凸体。其径向函数由
$ lr(frac(I_p(g,u), g(0)))^(1/p) $
给出，并满足相应的体积与极矩恒等式。
]

凸体的协变差函数 $g_K(x) = op("vol")(K inter (x + K))$ 满足 $integral_E g_K(x) dif x = abs(K)^2$，且 $g_K(x)^(1/op("dim") E)$ 在差集 $K-K$ 上为凹函数；其超水平集还可刻画单纯形。设 $mu$ 为对数凹概率测度，$Sigma_mu$ 为其协方差算子。Grünbaum 不等式说明中心对数凹密度的任意含均值半空间具有至少 $e^(-1)$ 的质量；势函数的逆 Hessian 则给出 Brascamp–Lieb 方差界。

#theorem[各向同性与薄壳估计][
对凸体 $K$，其各向同性常数定义为
$ L_K = frac(lr(op("det") op("Cov") K)^(1/(2 d)), abs(K)^(1/d)), quad d = op("dim") E. $
任意有界且内部非空的凸体均可经线性变换置于各向同性位置，该位置在正交变换下唯一；中心单位体积单纯形各向同性当且仅当它是正单纯形。总有 $L_K >= (4 sqrt(pi e))^(-1)$，而 Bourgain 切片猜想断言 $L_K$ 具有与维数无关的一致上界。进一步，由对数凹 $H^{-1}$ 界与 Stein 核矩界可推出薄壳估计
$ op("Var")_mu(norm(X)^2) <= 8 norm(Sigma_mu)_"HS"^2, $
其常数 $8$ 不可改进，由乘积中心指数测度达到。
]

== 李群、李代数与整体结构

#definition[齐次 BCH 多项式与收敛][
对实李代数 $L$，齐次 Baker--Campbell--Hausdorff 李多项式 $H_n(u,v)$ 由形式 BCH 级数给出，其低次项为
$ H_2(u,v)=frac(1,2)[u,v], quad H_3(u,v)=frac(1,12)([u,[u,v]]+[v,[v,u]]). $
它们满足齐次性 $H_n(t u,t v)=t^n H_n(u,v)$，并在每个实李代数同态下保持不变。若 $sum_(n >= 1) H_n(u,v)$ 在 $L$ 中收敛，则记其和为 $"bch"(u,v)$，并称 $(u,v)$ 满足 BCH 收敛条件。
]

在完备赋范实代数中，BCH 级数在原点附近收敛，且 $"bch"(x,y)="log"("exp" x dot.op "exp" y)$；经 Ado 定理，有限维实李代数上也在原点附近收敛。幂零李代数中的级数截断为有限和，故处处收敛并给出光滑结合运算。若 $J$ 是李代数中的理想，则其指数像生成的连通子群为闭的，并与相应左不变分布的积分叶一致；更一般地，右 Maurer--Cartan 微分取值于李子代数的映射局部落入单个右陪集。

#theorem[整体 BCH 指数乘积律][
设 $G$ 为有限维光滑实李群，李代数为 $g$。若 $u,v in g$ 满足 BCH 收敛条件，则
$ "exp"_G(u) dot.op "exp"_G(v) = "exp"_G("bch"(u,v)). $
在原点附近，局部对数与 BCH 级数具有相同的芽；特别地，对连通单连通幂零李群，$"exp"_G$ 是整体微分同胚，上述公式给出全局坐标。
]

#proof[
关键是将沿径向曲线的 Darboux 积分方程与 $"exp"$ 的乘法微分进行比较。该方程唯一确定 $"bch"$ 的径向曲线，而右对数导数满足同一初值问题；有限维情形经 Ado 定理化归为矩阵代数后完成收敛性论证。最后沿李群的积分曲线延拓，初值相同保证两个表达式一致。
]

#theorem[双不变度量与 Killing 曲率][
设 $G$ 为连通有限维光滑实李群，左不变黎曼度量由 $g$ 上对称正定双线性型 $b$ 给出。该度量双不变，当且仅当 $b$ 为 $"Ad"(G)$-不变，等价地，对一切 $x,y,z in g$ 有 $b([x,y],z)+b(y,[x,z])=0$。此时
$ nabla_(X^L) Y^L = frac(1,2)[X,Y]^L, quad R(X^L,Y^L)Z^L = -frac(1,4)[[X,Y],Z]^L. $
故曲率平行、流形局部对称，且 Ricci 曲率满足
$ "Ric"_g(X_a^L,X_b^L) = -frac(1,4) kappa(a,b), $
其中 $kappa$ 为 Killing 型；于是 Ricci 曲率非负，且在单位元处数量曲率为零当且仅当 $g$ 阿贝尔，此时曲率张量恒为零。此类度量存在当且仅当 $g$ 上存在对称正定 $"ad"$-不变型；单连通情形可分解为紧致群与向量群之积，一般情形为其离散中心商。
]

#proof[
由不变性，沿右平移生成的流保持度量，从而左不变向量场诱导的变换为 Killing 场；代入 Koszul 公式即得所列联络公式。再由联络形式直接计算曲率得到第二个恒等式，取迹得到 Ricci 曲率。$"Killing"$ 型在不变内积下半负定，故 $-frac(1,4)kappa$ 半正定；其迹为零迫使每个伴随算子为零。
]

紧致李群的李代数都是紧李代数；反之，每个紧实李代数都来自一个紧致连通李群，且紧致光滑李群只有有限个连通分支。进一步，连通李群具有双不变度量的问题可化归为紧致群与向量群的积及其离散中心商，这构成 Milnor 分类的几何内容。

#definition[一致格与 Malcev 完备化][
设 $G$ 为连通、单连通、幂零且满足第二可数性的有限维光滑实李群。离散余紧子群 $N <= G$ 称为一致格，而其左陪集空间称为幂零流形；当 $N$ 离散时，自然投影 $G -> N backslash G$ 是以 $N$ 为甲板群的覆盖映射。一个有限生成无挠幂零群的 Malcev 完备化，是包含该群为一致格的连通单连通幂零李群；Hall 多项式乘法使其存在且在同构意义下唯一。
]

#theorem[幂零指数坐标与 Malcev 刚性][
对上述幂零李群 $G$，指数映射 $"exp" colon g -> G$ 是整体微分同胚，且下中心列满足 $gamma_i(G)="exp"(gamma_i(g))$；由 $"log"$ 诱导的映射 $gamma_i(G) -> gamma_i(g) slash gamma_(i+1)(g)$ 是连续、开、满的群同态。任一一致格 $N$ 都有限生成且无挠，并具有适应于下中心滤过的 Malcev 基，其结构常数为有理数；并且 $N$ 在 $G$ 中余紧当且仅当 $"log"(N)$ 的实线性张成为 $g$。此外，从一致格 $N_1$ 到另一幂零李群 $G_2$ 的同态可唯一延拓为光滑李群同态 $G_1 -> G_2$，格之间的同构延拓为唯一李群同构，满射性在延拓后仍保持。
]

#proof[
沿下中心列归纳。指数映射在逐次中心扩张中由截断的有限 BCH 多项式给出逆映射，因而每层的商同态均为开映射。一致格的 Malcev 基由 Hall 多项式消去分母并在各滤过层上插值得到，张成条件控制离散性与余紧性。两个一致格之间的同态先由张成延拓为李代数同态，再经指数坐标得到李群同态，唯一性来自格在群中稠密的指数坐标。
]

实李代数的复结构与复化子代数的互补分解自然对应：$J^2=-1$ 且 Nijenhuis 挠率为零当且仅当复化后 $J$ 的 $i$-特征子空间是复李代数，并与共轭子空间直和成整个复化空间；双不变复结构还满足 $J[x,y]=[J x,y]$。平面旋转与三维叉积矩阵分别给出 $S^1$、$S^2$ 测地指数映射的显式 Rodrigues 公式；而 Michal--Bastiani 光滑 Fréchet 群则在无限维序列空间上出现，表明上述有限维结论具有明确的边界。

== 李群的典范坐标、对称分解与特殊正交群

以下均在有限维光滑实李群 $G$ 上讨论，其李代数记为 $frak(g)$。取 $frak(g)$ 的一组基 $X_1, dots, X_k$，定义有序乘积
$ Phi_X(t_1, dots, t_k) = "exp"(t_1 X_1) dots "exp"(t_k X_k). $
其原点微分满足 $d Phi_X(0)(v)=sum_(i=1)^k v_i X_i$，故 $Phi_X$ 在原点附近为局部微分同胚，其局部逆称为第二类典范坐标。对可微曲线 $g(t)$，定义右对数导数
$ delta^R g(t) = d R_(g(t)^(-1))_(g(t))(g'(t)) in frak(g). $

#theorem[第二类典范坐标与右对数导数][
映射 $Phi_X$ 光滑，且在 $X_1,dots,X_k$ 为基时于原点局部可逆。对可微曲线 $g,h$，有
$ delta^R(g h)_t = delta^R g_t + "Ad"_(g(t)) delta^R h_t, $
及其取逆、差与李群同态变体；对光滑左作用，轨道 $s |-> g(s) dot x$ 在 $t$ 的速度等于 $delta^R g_t$ 生成的无穷小作用在 $g(t) dot x$ 处的值。若两条曲线的右对数导数处处相同且在某一时刻相等，则二者恒等。
]
#proof[
原点微分公式来自指数映射在零点的恒等微分。右平凡化下的乘积微分给出乘积法则，其余公式由链式法则得到；作用曲线的速度则由作用映射的微分得到。最后，两曲线满足同一非自治右不变方程，局部唯一性使重合点集既开又闭且非空，故等于整个 $bb(R)$。
]

设 $K$ 为李子代数、$P$ 为子空间。若 $frak(g)=K+P$、$K inter P=0$ 且 $[K,P] subset P$，称 $(K,P)$ 为可约分解；若另有 $[P,P] subset K$，称为对称分解。对合自同构 $sigma$ 的固定子空间与反固定子空间分别记为 $frak(g)_+$ 与 $frak(g)_-$。

#theorem[对称分解与对合自同构][
对称分解给出在 $K$、$P$ 上分别为 $1$、$-1$ 的对合；当 $2$ 在基环中可逆时，对合李代数自同构与对称分解一一对应。此时 $P$ 上的三重李括号 $(x,y,z) |-> [[x,y],z]$ 给出李三重系，而 $[P,P]$ 是 $K$ 的理想并生成 Cartan 平移理想。经典例子为 $frak("so")_n$ 与对称矩阵在 $frak("gl")_n$ 中的分解；李群上的对合光滑自同构同样在其李代数上诱导对称分解。
]

#theorem[子代数积分与李氏定理][
任一李子代数可积分为连通浸入李子群；若 $G$ 连通单连通，则任意李代数同态 $frak(g) -> frak(h)$ 唯一提升为光滑李群同态 $G -> H$。此外，每个有限维实李代数都是某个单连通光滑实李群 $G$ 的左不变李代数，此即李氏第三定理。
]
#proof[
子代数情形由相应左不变分布的积分叶得到。同态先在指数坐标中局部定义，再由单连通性延拓至整体；一般实李代数的整体化则先积分其导子作用，再取单连通覆盖。
]

矩阵的缩放 Cayley 变换
$ tau(xi)=(1-frac(1,2) xi)^(-1)(1+frac(1,2) xi) $
是切空间到相应二次李群的收缩；其右平凡化微分与 Fréchet 导数满足链式分解、逆公式和离散变分恒等式，并在二次李子代数上封闭。正交情形由左平移 Cayley 图给出，成为特殊正交群的标准图册。

#theorem[特殊正交群、球面覆盖与 Stiefel 模型][
对任意有限指标集 $n$，$"SO"_n(bb(R))$ 经左平移 Cayley 图成为光滑李群，模型维数为 $binom(abs(n),2)$；矩阵包含是光滑浸入，其切空间为 $P frak("so")_n$，且 $frak("so")_n$ 等同于反对称矩阵李代数，指数映射与矩阵指数一致。当 $abs(n) >= 3$ 时 Killing 形式负定，李代数半单且中心为零；$abs(n)=2$ 时 Killing 形式恒为零，说明下界不能放宽。类似构造也使 $"SU"(n)$ 成为紧实李群。
当 $n=3$ 时，单位四元数群 $bb(S)^3$ 通过 $q |-> (v |-> q v overline(q))$ 二重覆盖 $"SO"(3)$，核为 $\{1,-1\}$；此覆盖光滑且诱导解析微分同胚 $"RP"^3 tilde.eq "SO"(3)$。球面 $bb(S)^2$ 的单位切丛（正交二标架模型）也与 $"SO"(3)$ 解析微分同胚。
]

对 $alpha in frak(g)^*$，令 $omega_alpha(x,y)=-alpha([x,y])$。若非退化的 $omega$ 为某个 $omega_alpha$，则称 $omega$ 为 Frobenius 李形式；它给出辛李代数结构，并产生相容的左对称（Chu）积。

#theorem[辛李代数与左对称代数][
每个 Frobenius 李形式给出辛李代数；非平凡交换李代数不允许这种形式，特征零下非平凡 Killing 李代数甚至不允许辛结构。特征零的有限维辛李代数若非平凡，必含非零交换理想；沿理想 $I$ 的正交约化 $I^(perp) / (I inter I^(perp))$ 仍为辛李代数且维数严格下降。若相应 Chu 积的右乘 $R_x$ 均幂零，则该李代数可解；对辛李代数，幺模性等价于所有 $R_x$ 幂零。
左对称代数满足 Helmstetter 幂迹恒等式
$ op("tr")(R_x^(m+1)) = (-1)^m op("tr")(R_((-R_x)^m x)). $
在有限维特征零空间中，迹完备（$op("tr")(R_x)=0$ 对所有 $x$）等价于所有 $R_x$ 幂零，并推出可解性；任何允许相容左对称积的非平凡有限维李代数都满足 $[frak(g),frak(g)] != frak(g)$。
]

#corollary[李群的幺模性][
有限维光滑实李群 $G$ 的 Haar 模特征等于其伴随作用在切空间上行列式的绝对值。若 $G$ 含有离散余紧子群，或含有离散子群 $Gamma$ 使 $Gamma$ 的左陪集空间紧，则 $G$ 幺模；于是其切李代数与左不变导子李代数均代数幺模。紧李群及圆周群都是例子。
]

Heisenberg 代数给出可约而非对称的见证；二维仿射李代数则展示 Frobenius 但非幺模的辛结构。
#context metadata(counter(page).get().first()) <pages>
