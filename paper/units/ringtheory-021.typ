== 特征自由的 $q$-模拟、Habiro 多项式与 Hahn 级数

设 $A$ 为交换半环，$q in A$。为使 $q$-模拟在单位根及正特征下仍有意义，不能除以 $1-q$ 或 $q$-阶乘，而应采用无分母的递推定义。
#definition[特征自由的 $q$-模拟][
规定
$ [n]_q = sum_(i=0)^(n-1) q^i, quad [n]_q! = product_(i=1)^n [i]_q. $
并以 $binom(n,0)_q=1$、$binom(0,k+1)_q=0$ 为初值，递推定义
$ binom(n+1,k+1)_q = q^(k+1) binom(n,k+1)_q + binom(n,k)_q. $
有限 $q$-Pochhammer 符号为
$ (a;q)_n = product_(k=0)^(n-1)(1-a q^k). $
将 $q$ 换成 $X$ 即得到相应的普适多项式，其中 Habiro 多项式为
$ (X;X)_n = product_(k=0)^(n-1)(1-X^(k+1)). $
在环中且 $q$ 可逆时，负指标 $q$-整数由 $q^(-1)$ 的相应公式延拓；整数指标 $q$-二项式在 $0<=v<=u$ 之外补零。
]
高斯 $q$-多项式系数由上述二项式递推，满足清除分母的阶乘恒等式；在 $q=1$ 时回到普通多项式系数，其普适多项式首一，并在非平凡半环上具有精确次数。

再置
$ (x-y)_(q,d) = product_(i=0)^(d-1)(x-q^i y), $
令 $sigma_q(X)=q X$，并以 $partial_(q,X)(a X^n)=a[n]_q X^(n-1)$ 定义 Jackson 导数，其中 $n>=1$，常数映为零。
#lemma[Jackson 差分恒等式][
在交换环中，
$ (1-q)X partial_(q,X)(f) = f-sigma_q(f), quad partial_(q,X)(f g) = partial_(q,X)(f)g+sigma_q(f)partial_(q,X)(g). $
且
$ partial_(q,X)((X-y)_(q,d+1)) = [d+1]_q (X-y)_(q,d). $
]
#proof[逐项比较单项式系数即可；下降阶乘公式由乘积递推得到。]

多变量 Jackson 偏导数两两交换，故交错 $q$-微分的平方为零，从而得到坐标 $q$-de Rham 复形；相应的 $q$-Hodge 滤过在微分下稳定，并在 $q=1$ 时化为经典滤过。下降阶乘还满足 $q$-Newton 展开与扭曲 $q$-Vandermonde 公式，整数指标版本则给出 $q$-Chu–Vandermonde 恒等式及 Burge 二次求和。

#theorem[循环分解与共尾整除][
对任意交换环 $R$ 及 $m>=1$，
$ [m]_X = product_(d divides m, d != 1) Phi_d(X), $
而
$ (X;X)_n = (-1)^n product_(d=1)^n Phi_d(X)^floor(n/d). $
若 $0<m$ 且 $k m<=n$，则
$ (X^m-1)^k divides (X;X)_n, $
从而 $Phi_m(X)^k divides (X;X)_n$；反之，
$ (X;X)_n divides (X^(n!)-1)^n. $
因此由 Habiro 多项式与 $X^m-1$ 的幂生成的两族主理想在整除关系下共尾。
]
#proof[将 $X^m-1$ 的循环分解与各因子在 $(X;X)_n$ 中出现的重数相比较即可；两个整除方向分别由 $k m<=n$ 的计数和 $n!$ 的倍数性质给出。]

此外，特征自由的 $q$-Lucas 定理给出：当 $n>=1$、$a,c in bb(N)$ 且 $0<=b,d<n$ 时，
$ Phi_n(X) divides binom(a n+b,c n+d)_X-binom(a,c)binom(b,d)_X. $
在有序交换半环上，普适 $q$-二项式及 Berkovich–Warnaar 变换核具有非负系数，相应线性变换在给定展开下保持正性。Bressoud 广义 Borwein 正性猜想仍是一个开放命题，$K=2$ 的边界例表明其中的严格不等式不能放宽。

现设 $Gamma$ 为线性有序且可消去的交换加法幺半群，$R$ 为交换环。
#definition[Hahn 级数与非负阶数子环][
记 $cal(H)_Gamma(R)$ 为支集良序的 Hahn 级数环。对非零级数 $x$，令 $op("ord")(x)$ 为其最小支集指数，并令 $op("ord")(0)=infinity$。定义
$ V_(Gamma,R) = lr(\{ x in cal(H)_Gamma(R) | op("ord")(x)>=0 \}), $
$ frak(m)_(Gamma,R) = lr(\{ x in cal(H)_Gamma(R) | op("ord")(x)>0 \}). $
二者分别为子环与理想，常数项映射 $V_(Gamma,R) arrow.r R$ 是环同态。
]
若 $op("ord")(x)>0$，形式幂级数可以代入 $x$；内层常数项为零时，复合满足结合律。若 $D$ 为保持可和族的强可加导数，则
$ D(f(x))=f'(x)D(x). $
在交换 $bb(Q)$-代数上，形式指数与对数给出正阶数加法群和主单位群 $1+frak(m)_(Gamma,R)$ 之间的典范群同构。字典序乘积上的 Hahn 级数环典范同构于两层 Hahn 级数环，扭曲导数及兼容的各层导数也可提升到有向塔的余极限。

#theorem[Hahn 赋值环的结构][
常数项映射的核为 $frak(m)_(Gamma,R)$，并以常数级数为截面，故相应商环典范同构于 $R$。元素在 $V_(Gamma,R)$ 中可逆，当且仅当其常数项在 $R$ 中可逆；$V_(Gamma,R)$ 为局部环当且仅当 $R$ 为局部环，此时二者剩余域典范同构。

若 $P in V_(Gamma,R)[X]$、$P(a_0) in frak(m)_(Gamma,R)$，且 $P'(a_0)$ 的常数项可逆，则 $P$ 在 $a_0+frak(m)_(Gamma,R)$ 中有唯一根。因此 $(V_(Gamma,R),frak(m)_(Gamma,R))$ 为 Henselian 对，且 $V_(Gamma,R)$ 为 Henselian 局部环当且仅当 $R$ 为 Henselian 局部环。若系数为域 $K$，则 $V_(Gamma,K)$ 是赋值环，而 $cal(H)_Gamma(K)$ 球形完备。
]
#proof[导数的可逆性在正阶数扰动下保持不变，沿任意线性序索引的割反复作 Newton 单项式修正即可得到根的存在唯一性；球形完备性则由递降陪集链的交非空得到。]

取 $Gamma=bb(R)$、系数域为 $k$，并令 $V=V_(bb(R),k)$。由球形完备性可得形式幂级数环 $V[[X]]$ 是 coherent 环，有限表示模的投射维数至多为 $2$，自由模之间线性映射的核是平坦的，而无挠 $V$-模的投射维数至多为 $1$；当 $k=bb(Q)$ 时，$V$ 不是 Noether 环。

#theorem[Hahn 级数域的闭性][
设 $Gamma$ 为线性有序交换群。若 $K$ 是特征零的域，则
$ cal(H)_Gamma(K) upright("为代数闭域") <=> K upright("为代数闭域且") Gamma upright("可被所有正整数整除"). $
对任意域 $F$，
$ cal(H)_Gamma(F) upright("为实闭域") <=> F upright("为实闭域且") Gamma upright("可被所有正整数整除"). $
]
#proof[精确的 $n$ 次幂判据把幂的存在性归结为阶与首项系数；结合 Hensel 性、Newton 斜率正规化及二次标量扩张即可得到代数闭情形。实闭情形再使用 Artin–Schreier 判据。]

进一步，有限扩张具有赋值正交基且无亏格，其次数等于剩余次数与分歧指数之积；若 $K$ 为 $p$-闭域且 $Gamma$ 可被所有与 $p$ 互素的正整数整除，则 $cal(H)_Gamma(K)$ 仍为 $p$-闭域。有限维除代数 $D/K$ 的 Hahn 级数环仍为除环，而 Tignol 的对角 Hermite 型在指数位于模 $2Gamma$ 的两两不同陪集时各向异性。例如 $cal(H)_(bb(Q))(bb(C))$ 代数闭，$cal(H)_(bb(Q))(bb(R))$ 实闭，前者是后者的二次代数闭包，并严格包含相应的 Puiseux 级数域。
