== 球面距离图与紧 Lovász theta 数

设 $(V,mu)$ 为紧拓扑空间，$mu$ 为有限的开集可测测度。连续函数 $K : V times V -> bb(R)$ 称为正半定核，若它对称且对任意有限点列 $(x_i)$ 及实数 $(c_i)$ 有
$ sum_i sum_j c_i c_j K(x_i,x_j) >= 0 . $
这类核的对角元非负，满足配对的 Cauchy--Schwarz 不等式，并在连续拉回、逐点乘积下保持封闭；其双重积分也具有非负性，这是下述极值问题的分析基础。

#definition[紧 Lovász theta 数][
设 $G$ 为顶点集 $V$ 上的简单图。记 $cal(K)_mu(G)$ 为所有满足下列条件的 $K in C(V times V, bb(R))$ 所成集合：$K$ 是正半定核，$integral_V K(x,x) dif mu(x)=1$，且当 $(x,y) in E(G)$ 时 $K(x,y)=0$。定义
$ theta.alt_mu(G) = op("sup")_(K in cal(K)_mu(G)) integral_V integral_V K(x,y) dif mu(x) dif mu(y) . $
]

该量恒非负且不超过 $mu(V)$，无边的图上等于 $mu(V)$；若 $G subset.eq H$，则 $theta.alt_mu(H) <= theta.alt_mu(G)$。它对测度的正实数倍线性缩放，并在保测同胚下不变。对有限离散空间取计数测度时，它与经典有限图的 Lovász theta 数一致。

在实内积空间 $E$ 的单位球面
$ S(E) = lr(\{ x in E | norm(x)=1 \}) $
上，给定 $t in bb(R)$，定义球面距离图 $G(S(E),t)$：不同点 $x,y$ 相邻当且仅当 $lr(chevron.l x,y chevron.r)=t$。任一正交变换 $E -> F$ 诱导同构 $G(S(E),t) tilde.eq G(S(F),t)$，从而保持对应的紧 theta 数。若 $|t|>1$ 或 $t=1$，图无边；$t=-1$ 时仅在对径点之间连边；而 $t<1$ 时边集是闭的。

以下固定 $d>=3$ 并取 $S^(d-1) subset bb(R)^d$，记均匀球面测度为 $sigma$。令 $P_l^(d)$ 为归一化超球多项式，$Z_l(eta,xi)=op("dim") cal(H)_l(bb(R)^d) P_l^(d)(lr(chevron.l eta,xi chevron.r))$ 为 $l$ 次带状调和核，其中 $cal(H)_l(bb(R)^d)$ 是 $l$ 次球面调和空间。每个 $Z_l$ 都是连续正半定核，并且对 $xi$ 积分后仅在 $l=0$ 时为 $1$。用将北极送到 $x$ 的正交反射可将切片 $\{y in S^(d-1) | lr(chevron.l x,y chevron.r)=t\}$ 参数化为 $S^(d-2)$；记此参数化为 $y(x,t,u)$。切片 Funk--Hecke 公式断言
$ integral_(S^(d-2)) H(y(x,t,u)) dif sigma_(d-2)(u) = P_l^(d)(t) H(x) , $
其中 $H in cal(H)_l(bb(R)^d)$、$x in S^(d-1)$、$t in [-1,1]$；带状核亦满足同一公式。

由 $P_0^(d)=1$ 且当 $t in [-1,1)$ 时 $m_d(t)<0$，下面的分母恒正。

#theorem[球面距离图的调和公式][
设 $d>=3$、$t in [-1,1)$，并令
$ m_d(t) = inf_(k>=1) P_k^(d)(t) . $
则在均匀球面测度 $sigma$ 下有
$ theta.alt_sigma(G(S^(d-1),t)) = frac(-m_d(t), 1 - m_d(t)) . $
若 $mu=c sigma$（$c>0$），右端乘以 $mu(S^(d-1))$。当 $t=-1,0,-1/d$ 时，在均匀测度下分别得到 $1/2,1/d,1/(d+1)$；特别在 $t=0$ 时，任何正交自由 Borel 集 $I$ 都满足 $sigma(I)<=1/d$。
]

#proof[
把带状可行核按谱展开写成 $K=sum_l a_l Z_l$，正半定性等价于 $a_l>=0$。令 $b_l=a_l op("dim") cal(H)_l$，则归一化给出 $sum_l b_l=1$，边条件给出 $sum_l b_l P_l^(d)(t)=0$，而目标双重积分恰为 $b_0$。由 $P_l^(d)(t)>=m_d(t)$（$l>=1$）及 $m_d(t)<0$，有
$ -b_0 = sum_(l >= 1) b_l P_l^(d)(t) >= m_d(t)(1-b_0), $
故 $b_0 <= -m_d(t)/(1-m_d(t))$。反之，取 $P_l^(d)(t)$ 趋近 $m_d(t)$ 的序列，以 $l=0$ 与该项作两点凸组合即可逼近等号。测度的正倍乘只线性改变归一化尺度，故一般情形随之成立。
]

在 $d=3$ 时，$P_k^(3)$ 就是经典 Legendre 多项式；下面对小距离极限的控制来自 Laplace 积分表示与 Mehler--Heine 渐近。

#theorem[$S^2$ 上的小距离极限][
记 $J_0$ 为零阶 Bessel 函数，$j_* = inf_(z>=0) J_0(z)$。则 $j_*<-1/3$，且
$ lim_(t arrow.t 1) m_3(t) = j_* , quad lim_(t arrow.t 1) theta.alt_sigma(G(S^2,t)) = frac(-j_*, 1 - j_*) . $
因此
$ theta.alt_sigma(G(S^2,-1/3)) = 1/4 < lim_(t arrow.t 1) theta.alt_sigma(G(S^2,t)) . $
对任一正测度倍，上述极限与严格跳跃均按全测度相应缩放。
]

#proof[
关键是 Mehler--Heine 定理：对 $1<=k$ 与实数 $w$ 有
$ abs(P_k^(3)(cos(w/k)) - J_0(w)) <= 2 w^2 / k, $
故 $w |-> P_k^(3)(cos(w/k))$ 在任意紧区间上一致收敛到 $J_0$。结合 Bernstein 的小角估计，可将 $t arrow.t 1$ 时对 $k>=1$ 的下确界与对 $w>=0$ 的下确界互换，得到 $m_3(t) -> j_*$。再由函数 $-x/(1-x)$ 在相应区间上的连续性即得 theta 数的极限。最后，由 $J_0(4)<-1/3$（可由交替级数截断验证）知 $j_*<-1/3$，故极限严格大于 $1/4$；而 $m_3(-1/3)=-1/3$，所以 $t=-1/3$ 时恰为 $1/4$，严格跳跃成立。
]
