== 向量量化与 Vajda–Pinsker 不等式

设 $E$ 为有限维实赋范空间，$d$ 为 $E$ 上取值于 $[0,infinity]$ 的度量，$P$ 为有限 Borel 测度，$r>0$。

#definition[量化失真与最优码本][
对有限非空码本 $Gamma subset E$，定义其 $r$ 阶量化失真与 $L^r$ 量化误差为
$ D_r(P,Gamma) = integral min_(a in Gamma) d(xi,a)^r dif P(xi), quad e_r(P,Gamma) = D_r(P,Gamma)^(1/r), $
并约定空码本的失真为 $infinity$。对 $S subset E$，最优 $n$ 点误差定义为
$ e_(r,n)(P,S) = op("inf")_(Gamma subset S, 1 <= |Gamma| <= n) e_r(P,Gamma). $
]

对于半范数 $N$，取 $d_N(xi,a)=N(xi-a)$；有限时直接使用相应实数值。有限维空间上正定半范数与给定范数等价，因而相应矩条件等价。有限测度下，将码本限制于 $S$ 或闭包 $overline S$ 给相同最优失真；支撑于闭凸集的测度也可只取集内码本。

记 $U_d$ 为 $[0,1]^d$ 上均匀概率测度，并令
$ Q_r([0,1]^d,N) = op("inf")_(n>=1) n^(r/d) e_(r,n)(U_d,N)^r . $

#theorem[超立方体常数与一维精确值][
当 $d>=1$、$N$ 为正定半范数时，$0<Q_r([0,1]^d,N)<infinity$，且
$ n^(r/d) e_(r,n)(U_d,N)^r -> Q_r([0,1]^d,N) quad (n->infinity). $
当 $d=1$、$N(x)=abs(x)$ 时，
$ Q_r([0,1],abs(dot)) = frac(1, 2^r (r+1)), quad e_(r,n)(U_1,abs(dot))^r = frac(1, (2n)^r (r+1)), $
并且达到最优的唯一码本为等距中点集
$ Gamma_n = lr(\{ frac(2k+1, 2n) | 0 <= k < n \}). $
]

在闭超立方体上取均匀 $m^d$ 点中点网格，任一邻边的覆盖半径不超过 $L/(2m)$，在任意正定半范数下至多相差常数倍。此即 Pierce 确定性上界；若 $P$ 有有限的 $(r+delta)$ 阶矩且 $delta>0$，它给出 $e_(r,n)(P,N) <= C n^(-1/d)$，其中 $C$ 仅依赖 $d,N,r,delta$ 与该阶矩。

#theorem[正则 Zador 定理][
设 $1<=d$，$N$ 为正定半范数，$r>0$，$delta>0$，且 $P$ 为 $bb(R)^d$ 上有限 Borel 测度，满足
$ integral norm(xi)^(r+delta) dif P(xi) < infinity . $
记 $P^a$ 为 $P$ 关于 Lebesgue 测度 $lambda_d$ 的绝对连续部分，$f=frac(dif P^a,dif lambda_d)$。则
$ lim_(n -> infinity) n^(r/d) e_(r,n)(P,N)^r = Q_r([0,1]^d,N) lr( integral f(x)^(d/(d+r)) dif x )^((d+r)/d). $
取 $1/r$ 次幂即得相应的 $L^r$ 误差极限。
]

#proof[
关键是把绝对连续部分与奇异部分分开。对 $P^a$ 使用立方体阶梯逼近，局部阶梯函数下界与立方体平均数收敛给出下极限不少于右端，而 Pierce 上界给出上极限不多于右端。另一方面，奇异测度的 $n^{r/d}$ 阶失真趋于 $0$，故不影响极限。最后取 $1/r$ 次幂即得误差形式，正定半范数下各阶矩的等价性保证假设可互换。
]

特别地，若 $nu$ 关于 Lebesgue 测度奇异且具有有限 $(r+delta)$ 阶矩，则 $n^{r/d} e_(r,n)(nu,N)^r -> 0$。又若 $P$ 支撑于非空闭凸集 $C$，最优失真与仅取 $C$ 内码本相同。对对称半正定矩阵 $S in bb(R)^(d times d)$，马氏半范数定义为 $abs(x)_S=sqrt(x^T S x)$；当 $S$ 正定时它为正定半范数，$S=1$ 时还原为欧氏范数。其超立方体常数为
$ Q_r([0,1]^d,abs(x)_S) = Q_r([0,1]^d,norm(x)_2) op("det")(S)^(r/(2d)) . $
在均匀测度 $U([A,B]^d)$ 上，令 $Q_r$ 指相应超立方体常数，则
$ n^(1/d) e_(r,n)(U([A,B]^d),abs(x)_S) -> (B-A) Q_r^(1/r) op("det")(S)^(1/(2d)). $

对概率测度 $P,Q$，记
$ Delta(P,Q) = op("sup")_(B) abs(P(B)-Q(B)) $
为归一化总变差距离，并令 $v(delta)$ 为所有满足 $Delta(P,Q)=delta$ 的概率对的相对熵下确界。由 Hahn 集达到与二元压缩，$v(delta)$ 等于参数差为 $delta$ 的 Bernoulli 对之相对熵下确界。故 $v$ 在 $[0,1)$ 上有限、单调且凸，并满足 Pinsker 下界
$ v(delta) >= 2 delta^2 . $
区间外取 $infinity$。

设 $0<m<=1<M$，Binette 常数为
$ B(m,M)=frac(M log M, M-1)+frac(m log m, 1-m), $
在边界处按连续延拓理解。记 $R(delta,m,M)$ 为所有满足 $m<=frac(dif P,dif Q)<=M$ 几乎处处的概率对在 $Delta(P,Q)=delta$ 时相对熵的上确界；无可行对时规定为 $0$。

#theorem[Vajda–Pinsker–Binette 双向界][
设 $0<m<1<M$，概率测度 $P$ 关于 $Q$ 绝对连续且 $m<=frac(dif P,dif Q)<=M$ 几乎处处。则
$ Delta(P,Q) <= frac((1-m)(M-1),M-m), quad v(Delta(P,Q)) <= op("KL")(P,Q) <= Delta(P,Q) B(m,M). $
更一般地，$v(delta)<=op("KL")(P,Q)<=R(delta,m,M)$。当参数可行时 $R(delta,m,M)=delta B(m,M)$；等号由 $lr(\{0,1,2\})$ 上的三点测度达到，其权重恰为 $delta/(1-m)$、$delta/(M-1)$ 与剩余质量。
]

#proof[
Vajda 部分由 Hahn 事件化为二元 Bernoulli 对，并利用相对熵的凸性；Pinsker 界随即由二元估计得到。Binette 部分令 $h=frac(dif P,dif Q)$，在 $[m,M]$ 上对凸函数 $t log t$ 用割线估计；尖锐性由三点权 $delta/(1-m)$、$delta/(M-1)$ 直接计算。
]
