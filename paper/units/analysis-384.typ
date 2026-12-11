== Bessel 势、圆周重排与 Sobolev 嵌入的紧性

设 $E$ 为 $d$ 维实内积空间。阶 $s>0$ 的 Bessel 势核 $G_s$ 是偶的、非负的 $L^1(E)$ 核，质量为 $1$，Fourier 变换为 $(1+norm(xi)^2)^(-s/2)$。它在原点之外严格为正，在无穷远处指数衰减；当 $0<s<d$ 时被 $norm(x)^(s-d)$ 上下控制，故 $G_s in L^r(E)$ 当且仅当 $r<d/(d-s)$，在临界指数处只属于弱 $L^(d/(d-s))$ 空间。四维时阶 $2$ 的移位核满足 $G_2^((lambda))(x) <= (4 pi^2 norm(x)^2)^(-1)$，其递减重排由 $s^(-1/2)$ 控制。

#theorem[Bessel 势的反演][设 $s>0$，$1<=q<infinity$，$g in L^q(E)$。则负阶 Bessel 势 $J^(-s)g$ 作为缓增分布等于卷积 $G_s star g$，且卷积算子是 $J^s$ 的右逆。特别地，当 $1<q<infinity$、$k>=1$ 时，$W^(k,q)(E)$ 中每个函数均可表为 $G_k star g$，$g in L^q(E)$。]

圆周上的对称递减重排 $f^*$ 先在基本域 $[-pi,pi]$ 上定义，再偶地、$2pi$-周期地延拓到 $bb(R)$。它是偶的、$2pi$-周期的，在 $[0,pi]$ 上单调不增，并保持连续性与 $L^2$ 范数。

#theorem[Baernstein–Taylor 不等式与分数阶 Pólya–Szegő 不等式][设 $f$ 为连续的 $2pi$-周期函数，$K$ 为连续、$2pi$-周期、偶且在 $[0,pi]$ 上单调不增的核。则
$ integral_(-pi)^pi integral_(-pi)^pi f(x)K(x-y)f(y) dif y dif x <= integral_(-pi)^pi integral_(-pi)^pi f^*(x)K(x-y)f^*(y) dif y dif x $。
此外，对 $0<alpha<=2$，重排不增大分数阶 Dirichlet 半范数 $sum_(n in bb(Z)) abs(n)^alpha abs(hat(f)_n)^2$。]

在圆周的周期 Sobolev 空间 $H^s(bb(T))$（$s>1/2$）中，实值、偶、奇函数分别由 Fourier 系数满足 $a_(-n)=overline(a_n)$、$a_(-n)=a_n$、$a_(-n)=-a_n$ 刻画；三者对求导、卷积与逐点乘法封闭，实值函数唯一分解为偶部与奇部，实偶函数对应余弦级数。对几乎处处取值于单位圆周且属于 VMO 的映射，可借小尺度球平均的径向投影定义绕数：它只依赖几乎处处等价类，对逐点乘法可加，并与连续映射的拓扑度一致。

#theorem[次临界 Rellich–Kondrachov 紧性][设 $Omega subset E$ 为有界开集，无需边界正则性，$1<=p<infinity$，$1<=q<infinity$，$p^(-1)<q^(-1)+d^(-1)$。则嵌入 $W_0^(1,p)(Omega) arrow.r.hook L^q(Omega)$ 是紧算子；而在临界指数 $p^(-1)=q^(-1)+d^(-1)$ 处，对任何非空开集该嵌入都不紧。]

分数阶情形中，设 $1<=p$，$0<s$，$s p<d$，$p_s^*=d p/(d-s p)$，则 $W^(s,p)(E) arrow.r.hook L^(p_s^*)(E)$ 连续，嵌入常数在 $p$ 的紧区间上一致，缩放论证表明这是唯一可用的指数。Ehrling–Lions 插值断言：对任意实赋范空间 $Z$ 与单射连续线性算子 $T:W_0^(1,p)(Omega) -> Z$，有 $norm(u)_(L^q)<=epsilon norm(u)_(W^(1,p))+C_epsilon norm(T u)_Z$。当 $d<l p$ 时，$C^l$ 函数在有界凸开集、紧凸体与闭立方体上满足逐点估计 $abs(u(x))^p<=C sum_(k=0)^l integral norm(D^k u)^p$；$l=0$ 或 $l p<d$ 时此类估计不成立。在截断柱体 $Omega times (-M,M)$ 上，$r>n+1$ 时 $W^(1,r)$ 到连续函数空间的嵌入是紧的，故弱收敛蕴含连续代表元的一致收敛，并可沿可数多个柱体作对角线抽取。

设 $V$ 为实 Banach 空间，$H$ 为完备实内积空间，$iota:V -> H$ 连续线性。Gelfand 演化空间由 $u in L^2((a,b);V)$ 且弱导数 $u' in L^2((a,b);V^*)$ 的轨道组成，枢轴映射把 $u$ 送到 $t |-> iota(u(t))$。对等分区间取分片常数的 Steklov 平均 $P_N$；当 $iota$ 紧时每个 $P_N$ 紧，且 $P_N$ 在算子范数下收敛到枢轴映射。

#theorem[Aubin–Lions–Simon 抛物紧性][若 $iota:V -> H$ 紧（不要求单射或稠密值域），则枢轴映射从 Gelfand 演化空间到 $L^2((a,b);H)$ 是紧算子。反之，取 $V=H=L^2(bb(R))$、$iota$ 为恒等映射时枢轴映射不紧，故紧性假设不可去。]

更一般地，设 $X_0 arrow.r.hook X_1 arrow.r.hook X_2$ 为实 Banach 空间的三重嵌入，$1<=p<infinity$，$1<q<=infinity$，且第一嵌入紧。若 $u_n$ 在 $L^p((a,b);X_0)$ 中有界、$u_n'$ 在 $L^q((a,b);X_2)$ 中有界，则 $u_n$ 在 $L^p((a,b);X_1)$ 中相对紧。典型例子是三维球上的 $H^1(B_R) arrow.r.hook L^2(B_R) arrow.r.hook (W_0^(1,r)(B_R))^*$，其中 $6/5<=r<infinity$。

因果指数卷积 $(K f)(s)=integral_(-infinity)^s e^(u-s)f(u) dif u$ 给出阻尼方程 $rho'+rho=f$ 的解。对连续有界的 $f$，它是唯一在 $(-infinity,0]$ 上有界的解；$K$ 在上确界范数下是压缩，并保持单调性与 $C^n$ 正则性。在 $L^2(bb(R))$ 上 $K$ 仍是压缩，且与 $H^1(bb(R))$ 中的算子 $(dif/(dif x)+1)^(-1)$ 一致；对 $g in L^1(bb(R))$ 有 $norm(K g)_(L^2)<=(1/sqrt(2)) integral abs(g)$。

一维 Sobolev 演算中，$W^(1,p)(a,b)$ 与 $W^(2,p)(a,b)$ 对逐点乘法封闭并满足弱 Leibniz 法则。复值情形有连续代表元、端点迹、Poincaré 与 Poincaré–Wirtinger 不等式、Rellich 紧性，以及由变分恒等式到 $H^2$ 正则性的提升。

#theorem[悬臂梁不等式][设 $u in H^2(a,b)$ 满足 $u(a)=u'(a)=0$。则 $u(x)=integral_a^x (x-s)u''(s) dif s$，且
$ integral_a^b (u')^2 dif x <= ((b-a)^2/2) integral_a^b (u'')^2 dif x , quad (u'(b))^2 <= (b-a) integral_a^b (u'')^2 dif x $，
两个常数均由二次函数取等。]

二阶导算子给出左端固定空间 $H^2_"cl"(a,b)$ 与 $L^2(a,b)$ 之间的拓扑同构，其逆为二重 Volterra 积分。四阶悬臂空间 $H^4_"cant"(a,b)=lr(\{u in H^4(a,b) | u(a)=u'(a)=u''(b)=u'''(b)=0\})$ 满足 $integral (D^4 u)v = integral (D^2 u)(D^2 v)$，其中 $v in H^2_"cl"(a,b)$，且在 $H^2_"cl"(a,b)$ 中稠密。设 $\si g m a$ 为 $(0,1)$ 上的退化权，加权空间 $H^2_"sigma"(0,1)$ 由 $u in H^1(0,1)$ 且 $sqrt(sigma)u'' in L^2(0,1)$ 的函数组成；在 $u(0)=0$ 的子空间上有 $norm(u)_(L^2)^2<=(1/2)norm(u')_(L^2)^2$。若弯矩 $M=sigma u''$ 属于 $H^1(0,1)$，则在强退化端点处 $M(0)=0$，并有相应的 Rellich 乘子恒等式。

#definition[Bessel 对][设 $R in [0,infinity]$。系数对 $(V,W)$ 称为 $(0,R)$ 上的 Bessel 对，如果 Sturm–Liouville 方程 $(V y')'+W y=0$ 在 $(0,R)$ 上有严格正的 $C^1$ 解 $f$。]

若 $(V,W)$ 为 Bessel 对，$g$ 为 $(0,R)$ 内紧支的 $C^1$ 函数，则
$ integral_0^R (V (g')^2-W g^2) dif r = integral_0^R V f^2 ((g/f)')^2 dif r $。
经典对 $(r^2,1/4)$ 以 $r^(-1/2)$ 为正解，而 $(1,1)$ 在 $(0,infinity)$ 上不是 Bessel 对。权的双曲转移 $r^m |-> sinh^m r$ 给出双曲空间径向的 Hardy–Rellich 恒等式，以及非径向角模态余项的非负判据。

边界带 $S_h(Omega)=lr(\{x in Omega | delta_Omega(x)<h\})$ 是开集，正则化边界距离 $tilde(delta)_(Omega,h)=h+delta_Omega$ 是 $1$-Lipschitz；$h<=D'-D$ 时 $S_(D+h)(Omega) subset S_(D')(Omega)$，$h<D'-D$ 时其闭包与 $Omega$ 的交亦包含于 $S_(D')(Omega)$。若 $abs(w)<=M$ 几乎处处，则 $abs(integral w f g)<=M norm(f)_(L^2)norm(g)_(L^2)$；以 $tilde(delta)^(-(1/2-epsilon))$ 为权，可将支集在边界带内的 $L^2$ 函数实现为对偶泛函，其范数被 $C_w M norm(v)_(L^2)$ 控制。在有界 Lipschitz 域上，$norm(u)_(L^2)<=C(norm(gamma u)_(L^2(partial Omega))+norm(nabla u)_(L^2))$，去掉迹项即失效；Lipschitz 域具有连续边界图卡。零迹复值空间 $H^2(Omega;bb(C)) inter H_0^1(Omega;bb(C))$ 上有 Green 恒等式 $integral overline(Phi) Delta Phi = - integral abs(nabla Phi)^2$。

三维球上有尺度不变的 $W^(1,1)(B_r) arrow.r.hook L^(3/2)(B_r)$ 与 $H^1(B_r) arrow.r.hook L^6(B_r)$，并有 $2<=q<=6$ 的 Gagliardo–Nirenberg 插值。在 $d$ 维非退化方体上，$W^(m,infinity)$ 球的元素满足 $abs(g(x))<=C norm(g)_(L^2)^(2m/(2m+d))$，指数是最优的。
