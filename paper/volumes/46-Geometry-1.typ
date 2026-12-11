#import "/paper/lib/preamble.typ": *
#let unit-label = "几何学"
#set document(title: "几何学——Geometry", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[几何学]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Geometry]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[2 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 57 个模块的内容，分为 2 节，涵盖 Finsler、Affine Differential Geometry、Affine，共 3 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Finsler 30 个模块；Affine Differential Geometry 24 个模块；Affine 3 个模块。]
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
$ Gamma(v,w)=tau(D^2i(v,w)), quad h(v,w)=nu(D^2i(v,w)), quad S(v)=-tau(D x i(v)), quad theta(v)=nu(D x i(v)). $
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
$ D^2i(v,w)=D i(Gamma(v,w))+h(v,w)xi, quad D x i(v)=-D i(S v)+theta(v)xi. $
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
#context metadata(counter(page).get().first()) <pages>
