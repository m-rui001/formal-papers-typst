== 截断泛包络代数与光滑边界域

先考察李代数的低阶展开。设 $R$ 为交换环，$L$ 为 $R$ 上李代数，$I_L=ker epsilon$ 为增广理想，其中 $epsilon:U_R(L)-> R$ 是增广映射。

#definition[截断泛包络代数][
对 $N>= 1$，记
$ A_N(L)=U_R(L)/I_L^N, quad pi_N:U_R(L)-> A_N(L), $
并记 $iota:L-> U_R(L)$ 为典范映射。当 $R$ 含 $bb(Q)$ 且 $L$ 幂零时，$L$ 上的 BCH 乘积由
$ x*y=op("log")(op("exp") x\,op("exp") y) $
定义，级数取足够高的截断使其终止。
]

#theorem[截断忠实性与 BCH 闭合][
设 $R$ 为含 $bb(Q)$ 的交换代数。若 $N>=1$ 且 $gamma_{N-1}(L)=0$，则 $pi_N circle.small iota:L-> A_N(L)$ 为单射。此外，
$ op("log")(op("exp")(pi_N(iota(x)))op("exp")(pi_N(iota(y)))) $
属于 $A_N(L)$ 中的典范李像，并且对 $z in L$，
$ z=x*y <=> pi_N(iota(z))=op("log")(op("exp")(pi_N(iota(x)))op("exp")(pi_N(iota(y)))). $
当所有三重括号消失时，有 $x*y=x+y+frac(1, 2)[x,y]$ 及 $op("exp")x op("exp")y op("exp")(-x)op("exp")(-y)=op("exp")([x,y])$。
]

#proof[
按中心列过滤展开 BCH 对数。Dynkin 算子把生成元乘积化为左嵌套括号，故每个次数低于 $N$ 的分量都在由 $L$ 生成的李像中；幂零性保证级数在 $I_L^N$ 中消失，于是核为零，BCH 值由截断李像唯一确定。
]

以下转向欧氏空间中的光滑边界。总设 $n>=2$。

#definition[紧光滑边界域与弦长][
集合 $Omega subset.eq bb(R)^n$ 称为紧光滑边界域，若其内部是光滑有界开域且 $overline{op("int") Omega}=Omega$。边界上的内、外单位法向记为 $nu_Omega$ 与 $nu_"out"=-nu_Omega$；半径为 $r$、中心为 $c$ 的球面外法向为 $(x-c)/r$。对 $x in partial Omega$ 与 $sigma in S^{n-1}$，定义前向弦长
$ ell_Omega(x,sigma)=sup\{t>=0 | forall s in(0,t),\ x+s sigma in Omega\}. $
记 $P(Omega)$ 为德乔治周长，$cal(H)^(n-1)$ 为边界 Hausdorff 测度。
]

#theorem[边界散度定理与 Santaló 运动公式][
设 $Omega$ 为紧光滑边界域。对 $C^1$ 向量场 $F$，
$ integral_Omega op("div") F dif x = integral_{partial Omega} chevron.l F,nu_"out" chevron.r dif cal(H)^(n-1) x, $
且 $P(Omega)=cal(H)^(n-1)(partial Omega)$。令
$ U^+=\{(x,sigma)in partial Omega times S^{n-1} | chevron.l sigma,nu_Omega(x) chevron.r>0\}, $
并赋权测度 $d mu_Omega=chevron.l sigma,nu_Omega(x) chevron.r dif sigma dif cal(H)^(n-1)x$。对可测 $g$，
$ integral_Omega integral_{S^{n-1}} g(z,sigma)dif sigma dif z
= integral_{U^+}integral_0^{ell_Omega(x,sigma)} g(x+t sigma,sigma)dif t dif mu_Omega(x,sigma). $
取 $g=ell_Omega$ 得 Crofton--Santaló 恒等式
$ integral_{U^+}ell_Omega dif mu_Omega=abs(S^{n-1})op("vol")(Omega). $
更一般地，对 $alpha>-1$ 有相应的 $(alpha+1)$ 次幂弦长矩公式；闭弦长与开弦长在相应测度下几乎处处一致。
]

#proof[
余弦投影恒等式把方向球上的积分化为边界加权积分，再沿射线用弧长参数重排，弦长正好截出区间 $[0,ell_Omega]$。幂矩由对 $t^alpha$ 积分得到；闭弦与开弦只在切线方向不同的零测集上有差异。
]

外形状算子的迹给出标量平均曲率 $H_Omega$，在半径为 $r$ 的球面上 $H_Omega=(n-1)/r$。若两域相切，则形状算子的二次型与平均曲率满足反向单调性。

#theorem[平均曲率比较与外极小性][
设 $Omega_1 subset.eq Omega_2$ 为紧光滑边界域，且在 $x_0 in partial Omega_1 inter partial Omega_2$ 相切。则两域在 $x_0$ 有相同的内单位法向，且对所有 $v$，
$ chevron.l S_{Omega_2}(x_0)v,v chevron.r <= chevron.l S_{Omega_1}(x_0)v,v chevron.r, $
从而 $H_{Omega_2}(x_0)<= H_{Omega_1}(x_0)$；特别地，若 $Omega$ 内切于半径 $R$ 的球面，则 $(n-1)/R<= H_Omega$。称 $Omega$ 外极小，若对每个可测 $F supset.eq Omega$（且 $F without Omega$ 有限测度）有 $P(Omega)<= P(F)$。每个外极小的紧光滑边界域都是平均凸的，即 $H_Omega>=0$，且其补集连通；反之，平均凸光滑域的补集也连通，若域自身连通则边界连通。有限体积凸集外极小；维数至少为二时开球和闭球严格外极小，而球壳因填满内腔减少周长而非外极小。
]

#proof[
把 $Omega_1$ 置于 $Omega_2$ 一侧，沿公共法向考察边界图函数，其二阶导数给出形状算子二次型的反向不等式。外极小性对切向变分的一阶变分为零，故平均曲率非负；结合平均曲率比较可得补集连通。球的严格性来自等周不等式等号情形，球壳则填入内腔即可严格降周长。
]

最后考察一阶变分。对 $C^infinity$ 向量场 $X$，令 $Phi_t(x)=x+t X(x)$。若 $t|-> P(Phi_t(Omega))$ 在 $t=0$ 的导数对所有 $X$ 为零，称 $Omega$ 为面积驻定；若把变分限制在保持体积的方向，称为体积约束周长驻定。

#theorem[驻定域的欧拉--拉格朗日刻画][
在 $n>=2$ 时，紧光滑边界域 $Omega$ 为面积驻定当且仅当 $H_Omega=0$ 在 $partial Omega$ 上处处成立；因此欧氏空间中不存在非空的紧面积驻定光滑域。若把变分限制在体积一阶变分为零的方向，则 $Omega$ 体积约束周长驻定当且仅当其边界平均曲率为常数。于是半径为 $r$ 的闭球满足 $H=(n-1)/r$，是体积约束驻定域；两个不等半径的分离闭球之并以及同心球壳都不是。
]

#proof[
周长的一阶变分由边界散度定理化为边界上 $H_Omega$ 与法向变分的积分。对任意变分消失时，基本变分引理给出 $H_Omega=0$；保持体积时，拉格朗日乘子使 $H_Omega$ 与常数成比例，即边界为常平均曲率。球面曲率给出正例，而球壳与不等半径双球的曲率非常数，故非驻定。
]
