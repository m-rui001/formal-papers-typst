== 球面上的 Sobolev 空间与共形 GJMS 算子

设 $(M,g)$ 为完备无边光滑黎曼流形。截断函数是局部化估计的基本工具，而且这里不需要任何曲率假设。

#theorem[测地球上的光滑截断][
设 $z in M$，$0<r<R$。存在紧支集 $C^infinity$ 函数 $phi$，使 $phi=1$ 于 $B(z,r)$，支集含于 $B(z,R)$，并且
$ norm("grad" phi) <= 5/(R-r). $
]
#proof[
关键是把距离截断与光滑化分开处理。先利用距离函数的 $1$-Lipschitz 性构造在过渡区 $r$ 与 $R$ 之间变化的截断，再对距离平方作标准光滑化；支集仍留在测地球内，而一阶导数由过渡区宽度控制，得到所需常数。此过程只使用测地距离的局部性质与完备性。
]

以下固定 $(n+1)$ 维实内积空间 $E$ 中的单位球面 $S^n$。圆度量给出的体积测度 $V$ 等于欧氏空间限制到球面的球面测度，总质量记为 $|S^n|$；它是有限测度，且线性等距保持该测度。以 $z in S^n$ 为极点的赤道球极投影给出坐标 $y in bb(R)^n$，其共形因子为
$ Omega_z(x)=1-chevron.l x,z chevron.r = 2/(1+norm(y)^2), quad x in S^n, $
体积元推前为 $(2/(1+norm(y)^2))^n dif y$。球面距离是
$ d(x,z)=op("arccos") chevron.l x,z chevron.r, $
它与环境弦长满足
$ (2/pi)d(x,z) <= norm(x-z) <= d(x,z). $

#theorem[球面极坐标积分][
设 $n>=1$，$z in S^n$，$h:[0,pi] -> [0,infinity]$ 可测。则
$ integral_(S^n) h(d(x,z)) dif V(x)
  = |S^(n-1)| integral_0^pi h(r) (sin r)^(n-1) dif r. $
特别地，任一闭半球的体积为 $|S^n|/2$。
]
#proof[
沿从 $z$ 出发的测地射线分层即可。半径为 $r$ 的测地球面等距于 $S^(n-1)$，其面积元给出因子 $(sin r)^(n-1)$，应用余面积公式便得第一式。再取阶梯函数并利用 $(sin r)^(n-1)$ 关于 $pi/2$ 的对称性，即得半球体积。相应的可积判据以及 Bochner 积分和高度函数积分版本由同一径向化得到。
]

对紧无边 $N$ 维黎曼流形 $M$ 及 $1<p<infinity$，称 $u in L^p(M)$ 具有弱梯度 $g in L^p(T M)$，若
$ integral_M u div X dif V = - integral_M chevron.l g, X chevron.r dif V $
对所有紧支集光滑向量场 $X$ 成立；记所有这样的函数为 $W^(1,p)(M)$。弱梯度几乎处处唯一，并在几乎处处相等、线性组合与 $C^1$ 乘子下保持封闭；其图是闭的。Stampacchia 零点引理以及正部、绝对值截断也都在此空间中成立。

#theorem[Rellich–Kondrachov 紧性与 Sobolev 嵌入][
设 $M$ 为 $N$ 维紧无边黎曼流形，$1<p<N$，并令 $p^*=N p/(N-p)$。则 $W^(1,p)(M)$ 连续嵌入 $L^q(M)$，其中 $1<=q<=p^*$；当 $q<p^*$ 时该嵌入紧。$W^(1,p)(M)$ 中有界序列经抽子列后在相应的 $L^q$ 中收敛，并且 $p$-Dirichlet 能量是弱下半连续的。嵌入常数只依赖于 $M,g,p,q$。
]
#proof[
局部结论是欧氏空间中的 Rellich–Kondrachov 定理。用有限图表覆盖 $M$，乘以单位分解中的截断函数，便把紧性归结为有限多个欧氏紧嵌入；临界指数处的连续性则由局部 Sobolev 不等式与有限覆盖得到。能量下半连续性是凸泛函在 $L^p$ 中弱下半连续的直接推论。
]

为处理高阶情形，取 $S^n$ 上纯次数 $d$ 球谐空间的标准正交基 $Y_(d,j)$，写 $f$ 的 Fourier–Laplace 系数为 $hat f_(d,j)$。整数阶谱 Sobolev 空间 $H^s(S^n)$ 由
$ norm(f)_(H^s)^2
  = sum_(d,j) (1+d(d+n-1))^s abs(hat f_(d,j))^2 < infinity $
刻画。次数 $d$ 的球谐函数是 Laplace–Beltrami 算子的特征函数，特征值为 $d(d+n-1)$。

#theorem[球面 GJMS 算子的谱与正则性][
定义 $2m$ 阶球面 GJMS 算子
$ P_(2m)=product_(i=0)^(m-1) lr((-Delta_(S^n) - (i+n/2)(i-n/2+1))). $
它在 $C^(2m)$ 函数上形式自伴，与 $O(n+1)$ 等距作用交换，并把 $C^(k+2m)$ 映入 $C^k$、保持 $C^infinity$。在次数 $d$ 的球谐函数上，其乘子为
$ lambda_(m,n)(d)
  = product_(i=0)^(m-1) lr(d(d+n-1) - (i+n/2)(i-n/2+1)). $
存在 $c_1>0$ 与 $c_2>=0$，使 $lambda_(m,n)(d)>=c_1(1+d(d+n-1))^m-c_2$。当 $n$ 为奇数时，该乘子处处非零，且其倒数满足一致的椭圆上界。若 $2<=n<2m$，则 $H^m(S^n)$ 连续且弱序列紧地嵌入 $C(S^n)$。
]
#proof[
逐项作用于球谐基即可。由于各因子都是 $Delta_(S^n)$ 的多项式，它们彼此交换，乘子正是各因子在次数 $d$ 上的乘积；形式自伴性和等距交换性随之得到。乘子按 $d$ 的多项式增长给出 Gårding 型下界，从而得到谱椭圆正则性。超临界情形中，用该下界控制高次系数并作 Cauchy–Schwarz 求和，即得连续性与弱序列紧性。
]

该算子的常数 $Q_(2m)$-曲率由
$ Q_(2m)=2/(n-2m) dot Gamma(n/2+m)/Gamma(n/2-m) $
给出；在赤道球极坐标下，$P_(2m)$ 按共形权 $Omega_z^((n plus.minus 2m)/2)$ 与欧氏空间的 $(-Delta)^m$ 相互交织。

最后说明共形球极拉回如何把球面上的 $W^(1,p)$ 理论化到欧氏空间。令 $1<p<n$，$p^*=n p/(n-p)$，并定义
$ T_z f(y)=Omega(y)^((n-p)/p) f(Phi_z^(-1)(y)), quad Omega(y)=2/(1+norm(y)^2). $
相应极点漂移场为
$ W_z(x)=-((n-p)/p)(1-chevron.l x,z chevron.r)^(-1)
  (z-chevron.l x,z chevron.r x). $
对 $0<a<n$，$norm(W_z(x))^a$ 关于球面体积可积，且 $W_z$ 关于极点变量积分为零；这保证绝大多数极点没有不可积的边界奇性。

#theorem[共形球极拉回][
对任意极点 $z$，有精确的临界积分恒等式
$ integral_(S^n) abs(f)^(p*) dif V
  = integral_(bb(R)^n) abs(T_z f)^(p*) dif y, $
以及次临界加权恒等式
$ integral_(S^n) abs(f)^p dif V
  = integral_(bb(R)^n) Omega(y)^p abs(T_z f(y))^p dif y. $
若 $(f,g) in W^(1,p)(S^n)$ 且 $f W_z in L^p(S^n)$，则 $T_z f$ 属于 $D_0^(1,p)(bb(R)^n)$，并具有精确的 $L^(p*)$ 范数与梯度 $L^p$ 范数。该条件对几乎处处的极点成立；若 $f$ 在极点附近的一个测地球中几乎处处为零，则 $T_z f$ 具有紧支集并可直接提升到 $D_0^(1,p)(bb(R)^n)$。
]
#proof[
第一式来自球极投影的体积推前：$dif V=Omega(y)^n dif y$，而 $p^*$ 的定义恰使 $abs(T_z f)^(p*) Omega(y)^(-n)=abs(f)^(p*)$。第二式直接把 $abs(T_z f)^p=Omega(y)^(n-p)abs(f)^p$ 代入即可。弱梯度方面，对 $C^1$ 函数链式法则给出 $"grad"(T_z f)$ 与球面弱梯度的精确关系；对一般 $W^(1,p)$ 函数用逼近延拓。漂移项的可积性确保无穷远处的边界项消失，因而所得函数落在 $D_0^(1,p)$ 中。球帽上的球极坐标与环境弦长双 Lipschitz 等价，使上述图表比较与球面测地比较一致。
]
