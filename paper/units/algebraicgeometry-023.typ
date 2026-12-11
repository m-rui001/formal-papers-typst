== 有限域上 zeta 函数的有理性与 Deligne 纯性

设 $k$ 为有限域，$q = |k|$，$X$ 为 $k$ 上分离、拟紧、局部有限型的概形。闭点 $x in X$ 的留数次数为 $[kappa(x) : k]$，它沿 $k$-态射满足乘性塔律，并且局部有限型概形的闭点留数次数至少为 $1$。记 $N_m$ 为 $X$ 在 $q^m$ 次扩张上的有理点数。

#definition[Hasse–Weil zeta 级数][
$ Z(X/k, T) = op("exp")(sum_(m >= 1) N_m T^m / m) $
]

有理性由 Dwork 的 $p$-进方法证明。设 $p$ 为素数，$bb(C)_p$ 为 $p$-进复数域，其整数环的留数域特征为 $p$ 且代数闭。多项式 $X^(p^r) - X$ 的根组成子域 $bb(F)_(p^r)$，其中每个元素 $y$ 有唯一的 Teichmüller 提升 $tau(y)$：它被 $p^r$ 次幂固定，约化为 $y$，并与乘法及 Frobenius 幂相容。取 $pi in bb(C)_p$ 使 $pi^(p-1) = -p$，则 $norm(pi) = p^(-1/(p-1)) < 1$。Artin–Hasse 指数级数 $E_p(X) = op("exp")(sum_(j >= 0) X^(p^j) / p^j)$ 的系数全为 $p$-进整数。分裂函数 $theta(X) = op("exp")(pi (X - X^p))$ 及其层级乘积 $theta_a(X) = product_(i < a) theta(X^(p^i))$ 在半径 $p^((p-1)/(p p^a)) > 1$ 的圆盘上超收敛，因而在闭单位圆盘上可以求值；$zeta_p = theta(1)$ 是本原 $p$ 次单位根，并且对 $y in bb(F)_(p^(a m))$，$q = p^a$，有 $product_(j < m) theta_a(tau(y)^(q^j)) = zeta_p^(op("Tr")(y))$。由此得到有限域上的非平凡加性特征，它在 $bb(F)_(p^r)$ 上与求和正交。

Dwork 算子矩阵由 $A_(u v) = F(q u - v)$（当 $v <= q u$）给出。若 $A$ 满足双侧超度量衰减 $norm(A_(i j)) <= sigma^(w_i - w'_j)$，其中 $0 < sigma < 1$ 且 $w_i - w'_i -> infinity$，则闭途径迹 $t_k = op("Tr")(A^(k+1))$ 无条件收敛，Fredholm 行列式 $op("det")(1 - T A) = op("exp")(- sum_(k >= 1) t_k T^k / k)$ 是常数项为 $1$ 的整幂级数。

#lemma[Borel–Dwork 判别法][
设 $f = sum_(n >= 0) a_n X^n$ 为整系数形式幂级数，$a_0 = 1$。若存在 $B >= 1$ 使 $abs(a_n) <= B^n$，且在 $bb(C)_p$ 上存在整幂级数 $g, h$，$g(0) = 1$，使 $g f = h$，则存在 $P, Q in bb(Z)[X]$，$P(0) = Q(0) = 1$，使 $Q f = P$。
]

其算术核心是 Kronecker 的 Hankel 行列式判别法：若一个幂级数的 Hankel 行列式最终全为零，则它是有理的；以及 Fatou 引理，它把有理关系 $q_0 f = p_0$（$p_0, q_0 in bb(Q)[X]$）提升为常数项归一化的整系数表示。整有理性对乘法、有限乘积及除法封闭。

#theorem[Dwork–Grothendieck 有理性][
对有限域 $k$ 上任意分离、拟紧、局部有限型的概形 $X$，存在 $P, Q in bb(Z)[T]$，$P(0) = Q(0) = 1$，使 $Q(T) Z(X/k, T) = P(T)$。
]

#proof[把一般概形依次归约到环面超曲面的情形。环面情形由 Dwork 的迹公式把点计数写成核算子的迹，Fredholm 行列式给出 zeta 函数为两个整幂级数之商，再由 Borel–Dwork 判别法得到有理性与整系数性。]

另一条道路是 $ell$-进上同调。记 $X_(overline(k))$ 为几何基变换，$H^n (X_(overline(k)), overline(bb(Q))_ell)$ 为代数闭系数上同调，$"Frob"_q$ 为其上的几何 Frobenius 自同态。上同调带有典范的 $bb(Z)_ell$-模结构，零次上同调等同于取值于 $bb(Z)_ell$ 的连续函数，沿概形态射的拉回是反变的并与复合相容；系数扩张到 $bb(Q)_ell$ 与 $overline(bb(Q))_ell$ 后这些性质仍然成立。

#definition[逐点纯性][
设 $E$ 为域，$iota : E -> bb(C)$ 为嵌入，$F$ 为 $E$-线性自同态。称 $F$ 在参数 $(q, d)$ 处逐点纯于权 $w$，若它的每个特征值 $alpha in E$ 满足 $abs(iota(alpha)) = q^(d w / 2)$；把等号换成 $abs(iota(alpha)) <= q^(d w / 2)$，即得“权不超过 $w$”。
]

逐点纯性在 $q > 1$、$d >= 1$ 时权是唯一的；Tate 扭转使权移动 $2 r$，取幂与取对偶分别保持与反转权，短正合列中两端与中间项的纯性互相等价，而权严格不同的两个对象之间与 Frobenius 相容的线性映射必为零。

#theorem[Deligne 的 Weil 猜想][
设 $X$ 为有限域 $k$ 上光滑、正常的 $d$ 维概形。则 $Z(X/k, T) = product_(i = 0)^(2 d) P_i(T)^((-1)^(i+1))$，其中 $P_i in bb(Z)[T]$，$P_i(0) = 1$，且在 $bb(C)$ 上 $P_i(T) = product_(z in alpha_i) (1 - z T)$，$abs(z) = q^(i / 2)$；Betti 数满足对称性 $b_i = b_(2 d - i)$，迹公式为 $N_m = sum_(i = 0)^(2 d) (-1)^i op("Tr")("Frob"_q^m | H^i)$。
]

#proof[紧支上同调的 Weil II 权界定理给出：正常概形的 $H_c^n$ 权不超过 $n$，光滑概形的权不低于 $n$；光滑正常时两者合一，故 $H^n$ 纯于权 $n$。再由 Frobenius 等变的 Poincaré 对偶与 Grothendieck–Lefschetz 迹公式得到上述分解与对称性。]

#corollary[假设的必要性][
去掉正常性或光滑性，结论都会失效：穿孔仿射直线 $bb(G)_(m,k)$ 与仿射直线 $bb(A)^1_k$ 光滑但非正常，结节三次曲线 $V_+(X_1^2 X_2 + X_0 X_1 X_2 - X_0^3) subset bb(P)^2_k$ 正常但奇异，三者在 $d = 1$ 时均不满足上述结论。
]

作为对照，空概形、$"Spec" k$ 与射影空间 $bb(P)^n_k$ 满足全部结论；例如 $(product_(i = 0)^n (1 - q^i T)) Z(bb(P)^n_k / k, T) = 1$。一般地，光滑正常概形的点计数满足 $N_m <= sum_i b_i q^(m i / 2)$。
