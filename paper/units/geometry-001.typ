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
