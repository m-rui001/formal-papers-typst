== 整数格点上的离散 Hardy 空间与离散调和分析

设 $m in bb(Z)^n$、$N in bb(N)$，对称离散立方体是
$ S_(m,N) = lr(\{ k in bb(Z)^n | forall i, abs(k_i - m_i) <= N \}) $，
$n=1$ 时它就是对称整数区间。给定严格正的序列 $omega : bb(Z)^n -> bb(R)$，以 $mu_omega$ 记以 $omega$ 为密度的计数测度，并定义
$ norm(x)_(ell^p_omega) = lr(( sum_(k in bb(Z)^n) abs(x(k))^p omega(k) )^(1/p)) $。
有限集上的加权 Hölder 不等式与 $mu_omega$ 上的分层积分公式是这一框架的基本工具。对 $p,q>0$，离散 Morrey 范数定义为
$ norm(x)_(l^p_q) = op("sup")_(m, N) abs(S_(m,N))^(1/q - 1/p) lr(( sum_(k in S_(m,N)) abs(x(k))^p )^(1/p)) $；
它关于 $q$ 递减、关于 $p$ 递增，$p=q$ 时退化为 $ell^p$ 范数，而 $p>=1$ 时所得空间是完备的。中心极大算子由
$ M x(m) = op("sup")_(N in bb(N)) frac(sum_(k in S_(m,N)) abs(x(k)), abs(S_(m,N))) $
给出。

#theorem[离散极大算子的有界性][
对任意 $t>0$，
$ t dot abs(lr(\{ m in bb(Z)^d | M x(m) > t \})) <= 3^d norm(x)_(ell^1) $；
若 $1<p$，则 $M$ 在 $ell^p(bb(Z)^d)$ 上有界；若 $1<p<=q$，则 $M$ 在 $l^p_q(bb(Z)^d)$ 上有界。
]
#proof[有限族对称立方体可抽出两两不交的子族，使其膨胀仍覆盖全部中心，由此得到水平集的弱型估计；强型结论由离散 Marcinkiewicz 插值推出，Morrey 情形则逐个立方体作局部估计后取上确界。]

在 $bb(Z)$ 上，权 $omega$ 属于离散 Muckenhoupt 类 $A_p$（$1<p$），若存在常数 $C$ 使每个整数区间 $J$ 都满足
$ lr((frac(1, abs(J)) sum_(k in J) omega(k))) lr((frac(1, abs(J)) sum_(k in J) omega(k)^(-1/(p-1))))^(p-1) <= C $；
$p=1$ 时条件化为平均值被 $omega(k)$ 逐点控制，$A_infinity$ 是各 $A_p$ 的并。这些类关于 $p$ 单调，并与共轭权 $omega^(-1/(p-1))$ 的类互相对偶。

#theorem[离散 Gehring 自改进][
若 $omega in A_infinity(bb(Z))$，则存在 $r>1$ 与常数 $C$，使每个整数区间 $J$ 都满足
$ abs(J)^(1-1/r) lr(( sum_(k in J) omega(k)^r )^(1/r)) <= C sum_(k in J) omega(k) $；
若 $1<p$ 且 $omega in A_p(bb(Z))$，则存在 $epsilon>0$ 使 $omega in A_(p-epsilon)(bb(Z))$。
]
#proof[对 $A_infinity$ 权作离散的反向 Hölder 自改进论证，再由反向 Hölder 类与 $A_p$ 类的关系推出指标的开性。]

对 $0<alpha<n$，离散 Riesz 位势由
$ I_alpha b(j) = sum_(i != j) abs(i - j)^(alpha - n) b(i) $
给出；分数次极大算子 $M_alpha$ 是把上述平均中的分母换成 $abs(S_(m,N))^(1-alpha/n)$ 所得的算子，$alpha=0$ 时它就是 $M$。

#theorem[离散 Riesz 位势的有界性][
设 $n>=1$，$0<alpha<n$，$1<p<n/alpha$，$1/q = 1/p - alpha/n$。则存在常数 $C$，使
$ norm(I_alpha b)_(ell^q(bb(Z)^n)) <= C norm(b)_(ell^p(bb(Z)^n)) $
对所有 $b in ell^p(bb(Z)^n)$ 成立；端点 $p=1$ 不成立。
]
#proof[用一维核的坐标乘积控制 $n$ 维核，并以分数次极大算子与 $ell^p$ 范数的几何平均逐点控制 $I_alpha$，再对分数次极大算子使用强型 $(p,q)$ 估计。]

在 $bb(Z)$ 上，若权属于双权分数次 Muckenhoupt 类 $cal(A)(p,q)$，即区间上 $omega^q$ 的平均与 $omega^(-p/(p-1))$ 的平均的乘积一致有界，则同一强型不等式对加权范数成立，其基础是 Riesz 位势与分数次极大算子之间的离散 good-$lambda$ 不等式。相应地也有加权弱型估计，其中自然的空间是弱 $ell^p_omega$ 空间，其拟范数由水平集 $mu_omega(lr(\{ k | abs(x(k)) > lambda \}))$ 的 $lambda$ 倍取上确界给出。与之相关的另一类空间是离散 BMO 空间，它由序列与其在对称区间上的平均值之差的平均绝对值的一致上确界定义。

#definition[离散 Hardy 空间][
设 $P_t$ 为 $bb(Z)^n$ 上的离散 Poisson 核，即对 $t>0$ 一致地属于 $ell^1$ 的非负核。对序列 $b$ 令
$ b^*(j) = op("sup")_(t>0) abs((P_t * b)(j)) $。
当 $0<p<=1$ 时，离散 Hardy 空间 $H^p(bb(Z)^n)$ 由满足
$ norm(b)_(H^p) = norm(b)_(ell^p) + norm(b^*)_(ell^p) < infinity $
的序列组成。
]

设 $0<p<=1$ 并令 $d_p = floor(n (p^(-1) - 1))$。支撑在立方体 $Q = S_(k_0, m)$ 内的序列 $a$ 称为 $(p, infinity, d_p)$-原子，若 $norm(a)_(ell^infinity) <= abs(Q)^(-1/p)$，且 $a$ 与所有次数不超过 $d_p$ 的格点多项式正交。特别地，每个原子的总和为零，且 $norm(a)_(ell^1) <= 1$。

#theorem[离散 Hardy 空间的原子分解][
设 $n>=1$，$0<p<=1$。存在只依赖于 $n$ 与 $p$ 的常数 $C$，使每个 $b in H^p(bb(Z)^n)$ 可写成
$ b = sum_(k in bb(N)) lambda_k a_k $，
其中 $a_k$ 为 $(p, infinity, d_p)$-原子，系数满足 $sum_k abs(lambda_k) <= C^(1/p) norm(b)_(H^p)$；该级数的部分和在 $ell^r(bb(Z)^n)$（$r>=p$）与 $ell^infinity(bb(Z)^n)$ 中收敛，并在每个格点处逐点收敛。
]
#proof[对径向极大函数的水平集作离散 Calderón–Zygmund 分解，在每个停止立方体上减去低次多项式矩以得到原子，再按停止时间归纳并估计系数。]

反过来，点质量 $delta_0$ 在 $n>=1$ 时不属于 $H^p(bb(Z)^n)$：此时 $P_t * delta_0 = P_t$，其极大函数在无穷远处按 $abs(j)^(-n)$ 衰减，而该序列不在 $ell^p$ 中。另一方面，格点偶极 $delta_0 - delta_(e_0)$ 属于 $H^1(bb(Z)^n)$，故 $H^1(bb(Z)^n)$ 非平凡。维数 $n=0$ 是退化情形：此时 $P_t$ 恒为零，$delta_0 in H^p(bb(Z)^0)$ 却不能写成原子的级数。
