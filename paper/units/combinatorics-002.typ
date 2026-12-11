== 加法组合基础：密度、加法基、特征和与 Sidon 构造

#definition[受限和集、Følner 序列与上 Banach 密度][
设 $G$ 为交换群。对 $B,C subset G$，受限和集是只取相异元素之和所得的集合
$ B plus.o C = \{b+c | b in B, c in C, b != c\}. $
若 $F subset G$ 有限，则 $A$ 在 $F$ 中的相对密度为 $d_F(A)=abs(A inter F)/abs(F)$。设 $(Phi_N)_(N in bb(N))$ 是 $G$ 中非空有限子集的序列；若对每个 $g in G$ 都有
$ abs(Phi_N inter (g+Phi_N))/abs(Phi_N) -> 1, $
则称它为 Følner 序列。集合 $A$ 沿该序列的上密度为
$ overline(d)_Phi(A)=limsup_(N->infinity) d_(Phi_N)(A), $
而 $A$ 的上 Banach 密度是它对所有 Følner 序列取上确界所得的数 $d^*(A)$。
]

受限和集对两个变元单调，包含于通常的和集 $B+C$，并且对称；把 $B$ 平移 $s$ 会把 $B plus.o B$ 平移 $2s$。相对密度介于 $0$ 与 $1$ 之间并对并集次可加，上 Banach 密度继承这些性质且对平移不变。Følner 序列的严格递增子序列仍是 Følner 序列，逐项平移也不破坏这一性质；在无限群中其各项的基数趋于无穷。

#theorem[Følner 序列的存在性与陪集密度][
每个可数交换群都有 Følner 序列。若 $H$ 是 $G$ 的有限指数子群，则沿任意 Følner 序列，陪集 $r+H$ 的相对密度收敛于 $1/[G:H]$；特别地，在可数群中 $d^*(r+H)=1/[G:H]$，而 $d^*(G)=1$。
]

#proof[
取 $G$ 的有限生成子群的递增穷竭，在每个子群中取足够大的有限集即可。对陪集代表元 $r_1,dots,r_m$ 使用 Følner 条件，可知 $Phi_N$ 与各陪集的交的大小彼此渐近相等，而它们之和为 $abs(Phi_N)$，故每个交占 $1/m$。
]

设 $p$ 为素数，$d>=1$。把 $bb(F)_p^d$ 的任意 $m$ 个线性基作为多重集并起来，若每个向量都能写成某个子多重集之和，则称 $m$ 具有加法基性质；使该性质成立的最小正整数记为 $f(p,d)$。

#theorem[Alon–Linial–Meshulam 定理][
对每个素数 $p$ 与每个维数 $d>=1$，有
$ p-1 <= f(p,d) <= floor((p-1) log d)+(p-1). $
此外 $f(2,d)=1$，$f(3,1)=2$，且 $f(p,d)$ 关于 $d$ 单调。
]

#proof[
把多项式模理想 $(X_i^p-X_i)$ 约化，并沿一个线性基作多元前向差分。关键引理断言：若多项式在一组平移的子集和格点上恒为零而不恒为零，则差分使总次数下降 $ceil(k/(p-1))$。迭代即得对数上界；下界由维数单调性给出。
]

称有限集 $S$ 加法无关，如果系数取自 $\{-1,0,1\}$ 的线性组合为零时只能是平凡组合。$S$ 的加法维数 $dim(S)$ 是其加法无关子集的最大基数，子集和跨度 $Sigma(S)$ 是 $S$ 的所有子集之和构成的集合。

#theorem[子集和跨度不等式][
设 $Z$ 是阿贝尔群中基数为 $n$、加法维数为 $m$ 的有限多重集，则
$ abs(Sigma(Z)) <= binom(n, m) binom(n+m, m) <= (4n/m)^(2m) quad (m>0). $
另一方面，对任意有限集 $S$ 都有 $2^(dim(S)) <= abs(Sigma(S))$。把每个标准基向量重复 $k$ 次所得的 $k d$ 元多重集满足 $dim(Z)=d$ 且 $abs(Sigma(Z))=(k+1)^d$，说明指数形式中的维数不可改进。
]

#proof[
支撑压缩引理把每个子集和写成加法无关部分上的非负整数组合，其系数之和不超过 $n$；于是子集和由所选支撑与有界系数确定，按二项式系数计数即可。下界则由加法无关性保证子集和两两不同。
]

设 $G$ 为有限阿贝尔群。对有限集 $A$，记特征和为 $sum_(a in A) psi(a)$，$eta$-大谱为满足 $abs(sum_(a in A) psi(a))>=eta abs(A)$ 的特征全体；给定频率集 $Gamma$ 与半径 $rho$，Bohr 集为
$ B(Gamma,rho)=\{x in G | forall psi in Gamma, abs(psi(x)-1)<=rho\}. $

#theorem[Bogolyubov 引理][
设 $A$ 是有限阿贝尔群 $G$ 的非空子集，密度为 $alpha=abs(A)/abs(G)$。特征和满足 Parseval 恒等式
$ sum_psi abs(sum_(a in A) psi(a))^2 = abs(G) abs(A), $
从而对任意 $eta>=0$ 有 $eta^2 abs(A) abs(Gamma_eta) <= abs(G)$。取 $eta=sqrt(alpha/2)$ 并删去平凡特征，记所得频率集为 $Gamma$，则
$ abs(Gamma)+1 <= 2/alpha^2, quad B(Gamma,sqrt(2)) subset (A+A)-(A+A), quad abs(G) <= 4^(abs(Gamma)) abs(B(Gamma,sqrt(2))). $
]

#proof[
大谱的界由 Parseval 恒等式得到。包含关系可由 Fourier 反演把 Bohr 集的示性函数展开后逐项估计得到；最后的鸽巢界把 $G$ 按各特征取值的象限分块。
]

称有限集为加法 Sidon 集，如果相异元素的无序对的和两两不同；$f_2(N)$ 是 $\{1,dots,N\}$ 中 Sidon 集的最大基数。更一般地，加法 $B_k[1]$ 集是指任意 $k$ 个元素之和唯一确定各元素重数的集合。

#theorem[Sidon 集的极值构造与渐近][
对每个素数 $p$，存在 $p$ 元子集 $S subset \{1,dots,p^2-1\}$，其元素的两两之和模 $p^2-1$ 互不相同。由此
$ f_2(N)/sqrt(N) -> 1 quad (N->infinity). $
对素数 $p$ 与 $k>=2$，存在含于 $\{1,dots,p^k-1\}$ 的 $p$ 元加法 $B_k[1]$ 集；因而对任意 $n$ 与 $k>=1$，存在含于 $\{1,dots,(2n)^k\}$ 的 $n$ 元加法 $B_k[1]$ 集。
]

#proof[
Bose 的构造取 $bb(F)_(p^2)$ 中一条仿射直线上的点的离散对数，Bose–Chowla 的构造则取 $bb(F)_(p^k)$ 的乘法生成元 $theta$ 的平移 $c+theta$ 的离散对数。渐近式结合这一构造、Erdős–Turán 上界与短区间中素数的存在性。
]

同一工具箱中还有 Tao 的切片秩引理：对角非零而离对角为零的三阶张量，其切片秩不小于指标集的基数。把它与 $bb(F)_3^d$ 上总次数不超过 $2d/3$ 的单项式计数结合，即得 Ellenberg–Gijswijt 的 cap 集界；对 $bb(F)_3^M$ 中的有限集 $X$，零和三元组至少有 $abs(X)^(14)/3^(12M)$ 个。

在能量一侧，Balog–Szemerédi–Gowers 定理说明：当和集小而加法能量大时，可以取出密度为常数比例的子集，使其差集与和集被只依赖于参数的常数控制。Borenstein–Croot 把这一结论推广到支撑在 $k$ 元组上的高均匀情形，但要求元数 $k$ 足够大。Gowers 盒范数则给出广义 von Neumann 不等式：若各权重函数有界且不依赖于第 $i$ 个坐标，则乘积和的平均值被盒范数控制。

其余结果涉及正整数上的抽象密度公理、整数集的 boxing 维数与良分离区间分解、加法补集的最终唯一性归约、圆周上的 Raikov–Kemperman 不等式以及 Bohr 集的正则膨胀引理。
