== 有限域方向与代数函数域

#definition[图的方向与直线交数][
设 $F$ 为 $q=p^h$ 元有限域，$f:F->F$。令
$ cal(D)_f = lr(\{ (f(x)-f(y))/(x-y) | x,y in F, x != y \}) $
并令
$ n_f(d,c)=op("card")lr(\{x in F | f(x)-d x=c\}) $。
若对每个 $d in cal(D)_f$ 与 $c in F$ 均有 $s divides n_f(d,c)$，称 $f$ 具有 $s$ 重直线交数；以 $e_f$ 表示使 $p^e$ 整除所有这些交数的最大指数。
]

若 $f$ 可加且对子域 $K subset F$ 中每个 $c$ 满足 $f(c x)=c f(x)$，称 $f$ 的图像为 $K$-线性的。

#lemma[Rédei 多项式判别][
定义
$ H_f(X,Y)=product_(a in F)(X-(f(a)-a Y)) $。
则 $H_f(X,d)=product_(a in F)(X-(f(a)-d a))$，且
$ d in.not cal(D)_f arrow.l.r.double H_f(X,d)=X^q-X $。
此外，$f$ 具有 $s$ 重直线交数，当且仅当对每个 $d in cal(D)_f$，$H_f(X,d)$ 是 $F[X]$ 中的 $s$ 次幂。
]
#proof[在 $Y=d$ 处，各因子的根是 $f(a)-d a$，而根 $c$ 的重数恰为 $n_f(d,c)$；又 $X^q-X$ 是所有域元素的一次因子之积，故结论由唯一分解得到。]

#theorem[有限域方向定理][
最大指数 $e_f$ 唯一存在。记 $N=op("card")cal(D)_f$。若 $f$ 具有 $s$ 重直线交数且 $s>=1$，则
$ (s-1)N<=q-1 $。
若 $e_f=0$，则 $q+3<=2N$。若 $1<=e_f$ 且 $p^(e_f)<q$，则
$ q/p^(e_f)+1<=N $，
每个固定方向上的非空直线具有相同的交点数，并且存在一个方向，其非空直线均恰有 $p^(e_f)$ 个交点。若 $2<p^(e_f)<q$，将 $f$ 平移至 $f(0)=0$ 后，存在子域 $K subset F$，使 $abs(K)=p^(e_f)$ 且 $f$ 的图像为 $K$-线性的。
]
#proof[Rédei 分解把重数条件化为多项式的 $p$ 次幂条件；Hasse 导数与次数比较给出上、下界及交点数的均匀性。在较大重数情形，选取一条含 $p^(e_f)$ 点的直线作投影，所得线性化多项式的系数落在大小为 $p^(e_f)$ 的子域中，从而得到 $K$-线性。]

#corollary[低方向数与幂方向][
若 $2N<=q+1$，则 $f(x)=L(x)+b$，其中 $L$ 为加法映射；等价地，$L$ 由次数不超过 $q/p$ 的 $p$-线性化多项式给出。若 $d>1$、$d divides q-1$ 且 $cal(D)_f$ 包含于非零 $d$ 次幂集合，则存在 $a,b in F$ 与 $k in bb(N)$，使 $f(x)=a+b x^(p^k)$。
]

以下设 $E/k$ 为单变量代数函数域，且 $k$ 在 $E$ 中整闭。记 $g$ 为亏格，$L(D)$ 为除子 $D$ 的 Riemann–Roch 空间，$Omega_E(D)$ 为极点受 $D$ 控制的微分空间，并以 $i(D)$ 表示特殊性指数。

#theorem[微分除子公式][
若 $k$ 完美，则 Kähler 微分空间与 Weil 微分空间有典范的 $E$-线性同构。对非零微分 $omega$，
$ op("deg")op("div")(omega)=2g-2 $。
若 $E'/E$ 有限可分，则
$ op("div")(op("map")(omega))=op("Con")_(E'/E)(op("div")(omega))+op("Diff")(E'/E) $，
并且 $op("dim")_k Omega_E(D)=i(-D)$。
]
#proof[取分离元建立比较，其结果与分离元的选择无关；余迹给出拉回公式，而 Riemann–Roch 定理给出最后一个等式。]

例如，设 $k$ 的特征为素数 $p$，$A in k[x]$ 的次数为 $d$ 且 $p divides.not d$。Artin–Schreier 函数域 $E=k(x,y)$，$y^p-y=A(x)$，满足
$ g=(p-1)(d-1)/2 $，且 $op("div")(dif x)=(2g-2)P_infinity$。其全纯微分具有基
$ lr(\{x^i y^j dif x | 0<=i<d, 0<=j<p-1, p i+d j+2<=(p-1)(d-1)\}) $。
若 $k$ 有限，则有理位置数为
$ 1+p op("card")lr(\{a in k | op("Tr")_(k\/bb(F)_p) A(a)=0\}) $。

在完美正特征中，整体正则微分上的 Cartier 算子 $C$ 是半线性的，$a(E)=op("dim")_k op("ker")C$。若 $abs(k)=p^(2n)$，且 $E/k$ 达到 Hasse–Weil 上界或下界，则 $C^n=0$；特别地，$n=1$ 时 $a(E)=g$。Serre 界为
$ N_1(E/k)<=q+1+g floor(2sqrt(q)) $。
正亏格极大函数域要求 $q$ 为平方；有限扩张中 $L$-多项式与类数均满足相应整除关系，极大性对子域及有限自同构商域封闭。Garcia–Stichtenoth 塔由
$ x_(n+1)^r+x_(n+1)=x_n^r/(x_n^(r-1)+1) $
递归定义；在 $abs(K)=r^2$ 时每层次数为 $r$，完全分裂的取值元组共有 $r^(n+1)(r-1)$ 个，并可下降到子常数域。

对单位 $u$ 令 $h(u)=op("deg")((u)_infinity)$。在完美常数域上，若 $u+v=1$ 且 $dif u!=0$，则
$ h(u)<=2g-2+op("deg")op("rad")(u)+op("deg")op("rad")(v) $。
特征零时，若 $z_0,dots,z_m$ 为 $S$-单位，满足 $z_0+sum_(j=1)^m z_j=0$，且 $z_1,dots,z_m$ 在 $k$ 上线性无关，则
$ h(z_i/z_0)<=binom(m,2)lr((sum_(P in S)op("deg")P+max(0,2g-2))) $。
全局 Weil 互反律则给出 $u(op("div")v)=v(op("div")u)$。

令 $gamma_r(E/k)$ 为使 $op("dim")_k L(D)>=r+1$ 的有效除子 $D$ 的最小次数，则 $gamma_1=gamma$，且
$ min(2r,r+g)<=gamma_r<=r+g $
其中上界要求存在有理位置；有限常数域上有理位置数不超过 $(q+1)gamma$。位置 $P$ 的 Weierstrass 半群 $H(P)$ 由极点阶组成，其导数不超过 $2g$，并在有理位置处满足 $op("dim")_k L(m P)=op("card")(H(P) inter [0,m])$。若 $sigma$ 是非平凡对合，则其固定域 $E^sigma$ 满足 $[E:E^sigma]=2$，分歧指数仅为 $1$ 或 $2$，且
$ 2g-2=2(2g_(E^sigma)-2)+op("card")op("Ram")(sigma) $。

给定互异有理位置 $P_i$ 及在这些位置处系数为零的除子 $G$，令 $D_P=sum_i P_i$。以 $L(G)$ 的取值定义 $C_L(P,G)$，以 $Omega_E(G-D_P)$ 的留数定义 $C_Omega(P,G)$。

#theorem[Goppa 码的参数与对偶][
记 $n$ 为位置数。若 $C_L(P,G)$ 非零，则
$ op("dim")_k C_L(P,G)=op("dim")_k L(G)-op("dim")_k L(G-D_P) $，
且其最小距离至少为 $n-op("deg")G$。此外
$ C_Omega(P,G)=C_L(P,G)^perp $，
$ op("dim")_k C_Omega(P,G)=i(G-D_P)-i(G) $，
其最小距离至少为 $op("deg")G-(2g-2)$。
]
#proof[取值映射的核为 $L(G-D_P)$，留数映射的核为 $Omega_E(G)$；维数公式由 Riemann–Roch 定理得到，对偶性则来自局部留数配对。]

当 $n>2g+2$ 时，同时稳定 $D_P$ 与 $G$ 的函数域自同构群嵌入码的坐标置换群；在单点加权单项式基情形，Wesemeyer 定理将此嵌入提升为同构。Mumford 正规生成定理在 $2g<=op("deg")A$、$2g+1<=op("deg")B$ 时给出 $L(A)L(B)=L(A+B)$，并相应得到 Goppa 码的逐坐标乘积等式。椭圆函数域上的非平凡 MDS Goppa 码若长度大于 $abs(k)+1$，则必有 $abs(k)=4$、$n=6$、维数为 $3$，且恰有 $9$ 个有理位置。
