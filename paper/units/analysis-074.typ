== 单位圆盘上的单叶函数、势论与 T 对偶

记 $bb(D)=lr(\{z in bb(C) | abs(z)<1\})$。若 $f$ 在 $bb(D)$ 上全纯且单射，并满足 $f(0)=0$、$f'(0)=1$，则称 $f$ 属于规范单叶函数类 $cal(S)$。Koebe 函数及其旋转
$ k_theta(z)=frac(z,(1-upright("e")^(i theta)z)^2) $
属于 $cal(S)$，其 Taylor 展开为 $sum_(n>=0)(n+1)upright("e")^(i n theta)z^(n+1)$，并遗漏射线 $lr(\{-(1/4)upright("e")^(-i theta)t | t>=1\})$。若 $g$ 在外域 $lr(\{abs(zeta)>1\})$ 上全纯单射且
$ g(zeta)=zeta+b_0+sum_(n=1)^infinity b_n zeta^(-n), $
则称其为外域单叶展开；对 $f in cal(S)$，$g(zeta)=1/f(1/zeta)$ 即是这样的展开，且 $b_0=-f''(0)/2$。对 $z_0 in bb(D)$，圆盘 Möbius 重整化
$ F_(z_0)(w)=frac(f((w+z_0)/(1+overline(z_0)w))-f(z_0),(1-abs(z_0)^2)f'(z_0)) $
仍属于 $cal(S)$，其二次 Taylor 系数为 $frac(1,2)(1-abs(z_0)^2)frac(f''(z_0),f'(z_0))-overline(z_0)$。

#theorem[Gronwall 面积定理与 Koebe 畸变][
设 $g$ 为外域单叶展开，则
$ sum_(n=1)^infinity n abs(b_n)^2 <= 1. $
等号成立当且仅当 $abs(b_1)=1$ 且 $b_n=0$（$n>=2$），此时 $g$ 是 Joukowski 映射 $zeta+b_0+b_1 zeta^(-1)$。

设 $f in cal(S)$，$z in bb(D)$。则 $abs(f''(0)/2)<=2$，等号成立当且仅当 $f=k_theta$；并且
$ frac(1-abs(z),(1+abs(z))^3)<=abs(f'(z))<=frac(1+abs(z),(1-abs(z))^3), quad frac(1-abs(z),1+abs(z))<=abs(frac(z f'(z),f(z)))<=frac(1+abs(z),1-abs(z)). $
特别地，$lr(\{abs(w)<1/4\}) subset f(bb(D))$，即 $f$ 遗漏的每个值 $w$ 都满足 $abs(w)>=1/4$。
]
#proof[
面积不等式由 Laurent 展开与 Green 公式比较像域面积得到，等号迫使高阶系数消失。系数界来自把面积定理应用于 $f$ 的奇平方根提升 $h$（$h(z)^2=f(z^2)$）；畸变估计则是在 $z$ 处作 Möbius 重整化后重复同一论证。
]

此外，若 $f$ 在闭圆盘上全纯且边界绕数处处不超过 $1$，则 $f$ 在 $bb(D)$ 上单射，并把 $bb(D)$ 同胚地映到其绕数内部；圆盘的单叶内半径恰为 $2$。

Grunsky 核 $F_f(z,w)$ 是 $bb(D) times bb(D)$ 上对称的二元全纯函数，由差商核的全纯对数分支给出，在 Koebe 情形化为 $log(1-z w)$；其 Taylor 系数 $gamma_(n,k)(f)$ 构成对称矩阵，并与 $g$ 的 Faber 多项式系数相对应。

#theorem[de Branges 系数定理][
对任意 $f in cal(S)$ 与整数 $n>=1$，
$ abs(frac(f^((n))(0),n!))<=n. $
对每个 $n$ 与 $theta$，$k_theta$ 达到等号；去掉单射性或缩小定义域时结论均不再成立。
]
#proof[
Grunsky 不等式给出系数平方和的加权控制。把它与 Lebedev–Milin 指数不等式以及由 Jacobi 多项式部分和定义的 de Branges 权函数结合；权函数的单调性与非负性来自 Askey–Gasper 正性。由此得到 Herglotz 型速度正性，再对规范单叶从属链作离散步逼近即得 Milin 对数系数不等式，最后经 Milin–Robertson 约化推出系数界。
]

此外，$cal(S)$ 中每个函数都属于 $H^p(bb(D))$（$0<p<1/2$），而 Koebe 函数不属于 $H^(1/2)(bb(D))$，说明指数是精确的。

设 $u$ 在开集 $U subset bb(C)$ 上次调和，即其值可取 $-infinity$ 并逐点满足圆平均值不等式。若非负函数 $phi$ 满足 $log phi$ 在 $U$ 上次调和，则称 $phi$ 在 $U$ 上对数次调和。

#theorem[比较原理与可去奇点][
设 $u$ 在开集 $U$ 上次调和。若闭圆盘 $overline(B)(c,R) subset U$，$g$ 在其边界圆周上连续且 $u<=g$，则 $u$ 在该圆盘内不超过 $g$ 的 Poisson 积分；若 $U$ 有界且 $u$ 在每个边界点处的上极限不超过 $0$，则 $u<=0$。

若 $u$ 在 $U without \{z_0\}$ 上次调和，并在某个去心圆盘上有上界，则 $u$ 可延拓为 $U$ 上的次调和函数；对数次调和函数有同样的可去奇点定理。
]
#proof[
比较原理是圆周上的最大值原理与圆平均值不等式的推论。可去奇点情形中，Ransford 的边界亏损积分有限性保证 $u$ 在几乎所有小圆周上可积，再由圆平均值不等式控制圆心处的值。
]

调和函数是次调和的，减去调和函数保持次调性。对数次调和性对逐点乘积、非负数乘、非负幂与逐点最大封闭，全纯函数的模是对数次调和的；例如 $abs(z)^2$ 在 $bb(C)$ 上对数次调和，而 $1-abs(z)^2$ 在 $bb(D)$ 上不是。

圆盘自同构是形如 $z mapsto u (z-a)/(1-overline(a)z)$ 的全纯双射。

#theorem[圆盘自同构的分类与边界动力学][
每个圆盘自同构 $phi$ 诱导单位圆周上的同胚，并满足 Herglotz–Poisson 恒等式
$ op("Re") frac(phi(w)+phi(z),phi(w)-phi(z))=abs(phi'(w))^(-1) op("Re") frac(w+z,w-z). $
若 $phi != id$，则它恰为下列三类之一：椭圆型（有圆盘内不动点）、双曲型（圆周上两个不动点）、抛物型（圆周上唯一不动点）。后两类分别共轭于标准形 $z mapsto ((1+d)z+(1-d))/((1+d)+(1-d)z)$（$0<d<1$）与 Cayley 平移，且其边界轨道在非不动点处单射。
]
#proof[
分类由不动点在圆盘内外的分布给出。把双曲型与抛物型共轭到标准形后，迭代公式由显式共轭算出，轨道单射性随之成立。
]

#theorem[Blaschke 商与模一水平曲线][
若复有理函数 $r$ 在单位圆周上无穷多个点满足 $abs(r(z))=1$，则 $r$ 是两个有限 Blaschke 乘积之商；反之，这种商在圆周上无极点且处处取模一。设 $p_1,p_2$ 为复有理函数，则或者 $lr(\{abs(p_1)=1\}) inter lr(\{abs(p_2)=1\})$ 至多含 $(op("deg") p_1+op("deg") p_2)^2$ 个点，或者存在有理函数 $q$ 与 Blaschke 商 $b_1,b_2$，使 $p_1$ 与 $p_2$ 分别等于 $b_1$ 与 $b_2$ 同 $q$ 的复合。
]
#proof[
圆周上取模一的条件迫使 $r$ 与其反射共轭满足恒等式，由零点分布即可写成 Blaschke 商。二分法先对公共右因子 $q$ 作分解，剩余部分的交点由次数界控制。
]

在紧致玻色子方面，半径为 $R$ 的圆紧化给出手征动量对 $(n/R+w R, n/R-w R)$，对角位移轨形把半径变为 $(W/N)R$。

#proposition[Tambara–Yamagami 融合环与环面 T 对偶][
在整融合环 $bb(Z)[bb(Z)_k] plus.o bb(Z)cal(D)$ 中，
$ eta_a eta_b=eta_(a+b), quad eta_a cal(D)=cal(D), quad cal(D)^2=sum_(a in bb(Z)_k) eta_a, $
且当 $k>=2$ 时 $cal(D)$ 不可逆。
设 $Lambda in "GL"_2(bb(R))$，$B$ 为二阶实反对称矩阵，令 $G=Lambda^upright("T")Lambda$。由 $G$ 与 $Lambda^upright("T")B Lambda$ 构造的广义 Narain 度量 $cal(G)$ 对称、正定，并满足 $cal(G)eta cal(G)=eta$，其中 $eta$ 是 $(2,2)$ 型配对。任意模参数对 $(tau,rho)$ 都可由这样的 $(Lambda,B)$ 实现；位移轨形、镜像、时空反演与 $"SL"(2,bb(Z))^2$ 的作用均使 $cal(G)$ 按相应的矩阵合同变换。
]
#proof[
融合规则由 $eta_a$ 与 $cal(D)$ 在基上的乘法验证，$cal(D)$ 不可逆是因为其平方的系数和大于 $1$。度量性质由分块矩阵的显式表达与 $G$ 的正定性得到；协变性则逐一核对各变换在电荷格上的整表示。
]
