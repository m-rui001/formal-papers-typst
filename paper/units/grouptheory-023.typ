== 有限阿贝尔群：结构、计数与零和常数

设 $G$ 为有限加法阿贝尔群。对自然数 $n$ 记 $n G=lr(\{n x | x in G\})$、$G[n]=lr(\{x in G | n x=0\})$，对素数 $p$ 记 $G_((p))$ 为 $p$-准素分支。子群 $n G$ 与 $G[n]$ 在同构与直积下逐坐标对应，且恒有 $abs(n G) dot abs(G[n])=abs(G)$。

#definition[不变因子、初等因子与 Ulm–Kaplansky 不变量][
自然数链 $d=[d_1,dots,d_r]$ 称为 $G$ 的不变因子链，若 $1<d_1 divides dots divides d_r$ 且
$ G tilde.eq product_(i=1)^r bb(Z)/d_i bb(Z). $
对素数 $p$ 与 $k in bb(N)$，令 $S_p(k,G)=(p^k G) inter G[p]$，$U_p(k,G)=S_p(k,G)/S_p(k+1,G)$。数 $u_p(k,G)=v_p(abs(U_p(k,G)))$ 称为第 $k$ 个 Ulm–Kaplansky 不变量，$r_p(G)=v_p(abs(G[p]))$ 称为 $p$-秩。记 $op("exp")(G)$ 为 $G$ 的指数，$op("rk")(G)$ 为最小生成元个数。
]

#definition[零和自由序列与 Davenport 常数][
设 $M$ 为加法交换幺半群。有限序列 $g=(g_1,dots,g_n)$ 称为零和自由的，若对每个非空下标集 $I$ 有 $sum_(i in I) g_i != 0$；若它非空、和为零且没有非空真子序列和为零，则称为极小零和序列。对有限阿贝尔群 $G$，Davenport 常数 $D(G)$ 是使长度为 $d$ 的每个序列都不是零和自由的最小的正整数 $d$；若 $d=[d_1,dots,d_r]$ 为 $G$ 的不变因子链，记
$ D^*(G)=1+sum_(i=1)^r (d_i-1). $
序列 $S$ 的交叉数定义为 $op("k")(S)=sum_(g in S) 1/op("ord")(g)$，小交叉数 $op("k")(G)$ 是零和自由序列交叉数的上确界。
]

#theorem[结构定理与 Ulm–Kaplansky 同构判别][
每个有限阿贝尔群有唯一的不变因子链；两个有限阿贝尔群同构，当且仅当它们的不变因子链相同，也当且仅当对一切素数 $p$ 与 $k in bb(N)$ 有 $u_p(k,G)=u_p(k,H)$。不变因子之积等于 $abs(G)$，最末一项等于 $op("exp")(G)$，链长等于 $op("rk")(G)$，故 $G$ 循环当且仅当链长不超过 $1$。又有准素分解
$ G tilde.eq product.co_(p divides abs(G)) G_((p)), $
且素数幂循环因子 $bb(Z)/p^(e_i)bb(Z)$ 的重数由 $G$ 唯一确定。若 $N>=v_p(abs(G))$，则
$ sum_(j=0)^(N-1) u_p(j,G)=r_p(G), $
而 $k>=v_p(abs(G))$ 时 $u_p(k,G)=0$。
]
#proof[准素分解使各 $p$-分支相互独立，故只需处理有限阿贝尔 $p$-群。在循环群 $bb(Z)/n bb(Z)$ 上直接计算得 $abs(S_p(k,bb(Z)/n bb(Z)))=p$（当 $k<v_p(n)$），否则为 $1$，从而 $u_p(k)=1$ 恰在 $v_p(n)=k+1$ 时成立。一般情形把 $p$-分支写成循环 $p$-幂因子之积，Ulm 商对直积可加，于是不变量与初等因子互相确定。]

#theorem[循环子群与自同构的计数][
对正整数 $N_1,N_2$，$bb(Z)/N_1 bb(Z) times bb(Z)/N_2 bb(Z)$ 的循环子群个数为
$ sum_(a divides N_1) sum_(b divides N_2) phi(op("gcd")(a,b)); $
当 $N_1,N_2$ 互素时它等于两者因子个数之积，而对素数 $p$ 与 $alpha in bb(N)$，
$ abs(lr(\{H <= bb(Z)/p^alpha bb(Z) times bb(Z)/p^alpha bb(Z) | H "为循环群"\})) = frac(p^(alpha+1)+p^alpha-2, p-1). $
设 $p$ 为素数且 $1<=e_0<=dots<=e_(r-1)$，则 $product_(i=0)^(r-1) bb(Z)/p^(e_i) bb(Z)$ 的自同构群阶由各指数块的位置显式给出；特别地
$ abs(op("Aut")((bb(Z)/p^a bb(Z))^r)) = product_(k=0)^(r-1)(p^r-p^k) dot p^((a-1)r^2). $
自同构群阶在阶两两互素的直积上相乘，故 $abs(op("Aut")(G))=product_(p divides abs(G)) abs(op("Aut")(G_((p))))$。对任意有限阿贝尔群有 $phi(abs(G))<=abs(op("Aut")(G))$，且循环群取等。
]
#proof[元素 $(k,l)$ 的阶是两个坐标阶的最小公倍数；固定各坐标的阶后，生成元的选取数由相应循环子群的生成元个数给出，而 $bb(Z)/N bb(Z)$ 的子群格与 $N$ 的因子按整除排序同构，逐格求和即得循环子群的计数。$p$-群的自同构计数由 Ulm 滤过的逐层约化给出块乘积公式，互素直积的分裂则把不同素数的分支分开。一般下界由到上三角自同构的单射参数化得到。]

#theorem[Davenport 常数与零和界][
对有限阿贝尔群 $G$ 有 $D^*(G)<=D(G)<=abs(G)$，并且 $D(G)=abs(G)$ 当且仅当 $G$ 循环，$D(G)=1$ 当且仅当 $G$ 平凡。若 $p$ 为素数而 $G$ 是有限阿贝尔 $p$-群，或 $op("rk")(G)<=2$，则 $D(G)=D^*(G)$。特别地，对正整数 $a,b$，
$ D(bb(Z)/a bb(Z) times bb(Z)/b bb(Z)) = op("gcd")(a,b)+op("lcm")(a,b)-1. $
对子群 $K<=G$ 有 $D(K)+D(G/K)-1<=D(G)<=D(K) dot D(G/K)$，对有限直积有
$ 1+sum_i (D(G_i)-1) <= D(product_i G_i) <= product_i D(G_i). $
若 $G$ 不循环，则 $4 D(G)<=3 abs(G)$，并且
$ D(G) < op("exp")(G) lr((1+op("log")(abs(G)/op("exp")(G)))). $
此外，零和自由序列的交叉数满足 $op("k")(G)<=D(G)-1$，极小零和序列的长度不超过 $D(G)$。
]
#proof[下界由在各循环因子上重复取生成元得到；上界由前缀和的抽屉原理给出，而 $bb(Z)/n bb(Z)$ 中 $n-1$ 个 $1$ 是零和自由的。Olson 的交替零和同余给出 $p$-群的等式，秩不超过 $2$ 的情形归结为 $bb(Z)/n_1 bb(Z) times bb(Z)/n_2 bb(Z)$（$n_1 divides n_2$）并用同一同余。子群与直积的界来自把零和自由序列限制到子群并投影到商；对数界则由零和子序列的计数不等式推出。]

#proposition[特征标对偶、Frattini 子群与可表群][
设 $G$ 为有限阿贝尔群，$M$ 为含充分多单位根的交换幺半群。特征标群 $"Hom"(G,M^times)$ 上的对偶函子反转箭头，并在 $G -> K -> L$ 上保持正合。子群格与自身的反序格同构；对每个子群 $H<=G$ 存在 $K<=G$ 使 $K tilde.eq G/H$ 且 $G/K tilde.eq H$。于是 $abs(G)$ 的每个因子都是某个子群的阶，且 $op("rk")(H)<=op("rk")(G)$。Frattini 子群等于所有素数次幂子群之交，对阿贝尔 $p$-群即 $p G$。有限阿贝尔群可表（即为某个群的中心商群）当且仅当它平凡，或秩至少为 $2$ 且最末两个不变因子相等。
]
#proof[对偶正合性由零化子与核、像的对应得到，子群—商对偶把 $H$ 送到适当的 $K$，从而给出子群格的反序自同构。Frattini 描述由极大子群与素数幂子群的对应给出；可表性的充分性由等末项的循环直积构造中心扩张，必要性则取中心扩张的不变因子。]

其余结构量同样由不变因子读出：只允许加法生成时，$G$ 的生成直径等于 $sum_(i=1)^r (d_i-1)$；$bb(Z)^n$ 的子格在 $"GL"_n(bb(Z))$ 作用下的轨道由 Smith 标准形的整除链分类，有限指数 $m$ 的子格对应乘积为 $m$ 的链。平凡作用的对称二阶上同调满足 $"Hom"$ 型的计数：其阶为 $abs("Hom"(G,A))$，而在 $bb(Z)/n bb(Z)$ 上则同构于 $A/n A$。
