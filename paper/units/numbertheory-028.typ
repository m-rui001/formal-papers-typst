== Hecke L 函数的解析工具：theta 级数、零点计数与大筛

设 $K$ 为数域，$n = [K : bb(Q)]$，$r_1$、$r_2$ 分别为其实位与复位对的个数。记 $cal(M)_K$ 为由各无穷位坐标构成的实向量空间，每个实位贡献一个坐标，每个复位贡献两个实坐标，其上有标准内积 $chevron.l x, y chevron.r$。对正参数族 $y = (y_w)_w$，以 $g_y$ 记 $cal(M)_K$ 上的高斯函数。对实位的有限集 $S$，令
$ P_S (x) = product_(w in S) x_w, quad W_S (y) = product_(w in S) sqrt(y_w), quad g_(S, y) (x) = P_S (x) g_y (x), $
分别称为奇字称多项式、奇字称权与奇字称高斯函数。

#definition[带平移、扭曲与奇字称的 theta 级数][
设 $L subset.eq cal(M)_K$ 为格，$a, b in cal(M)_K$。定义
$ theta_S (L, a, b; y) = sum_(v in L) exp(2 pi i chevron.l b, v chevron.r) g_(S, y) (v + a). $
其常数项在 $S = emptyset$ 且 $a in L$ 时等于 $exp(-2 pi i chevron.l a, b chevron.r)$，否则等于 $0$。
]

#theorem[带平移与扭曲的 Poisson 求和][
记 $L^("dual")$ 为 $L$ 的对偶格，$N(y)$ 为 $y$ 的范数。则
$ theta_S (L, a, b; y) = "covol"(L)^(-1) (-i)^(|S|) (product_(w in S) y_w^(-1)) N(y)^(-1/2) exp(-2 pi i chevron.l a, b chevron.r) theta_S (L^("dual"), -b, a; y^(-1)). $
]

#proof[参数为 $1$ 的奇字称高斯函数是 Fourier 变换的特征函数，特征值为 $(-i)^(|S|)$；对平移后的格应用 Poisson 求和公式，并跟踪加性扭曲在对偶侧产生的相位以及参数由 $y$ 到 $y^(-1)$ 的缩放，即得所述等式。]

将该等式先乘以权 $W_S (y)$，因子 $product_(w in S) y_w^(-1)$ 便被吸收进对偶侧的 $W_S (y^(-1))$，只剩 $N(y)^(-1/2)$；把 $(a, b)$ 换成 $(-b, a)$ 的反射形式只把 $(-i)^(|S|)$ 换成 $i^(|S|)$。级数关于正参数连续，且它与常数项之差在范数为一的曲面的有界子集上一致地呈伸长指数衰减，因而对每个实数 $r$ 有 $O(u^r)$ 的界。单位的伸缩把参数 $y$ 换成伸缩后的参数，并给级数乘上符号因子 $product_(w in S) op("sgn")(w(u))$ 与相应的对偶相位。

#proposition[奇字称高斯函数的 Mellin–Gamma 积分][
设 $norm(x) != 0$ 且 $"Re" s > 0$。则
$ integral W_S (y) g_(S, y) (x) N(y)^(s/2) dif y / y $
等于符号因子 $product_(w in S) op("sgn")(x_w)$ 乘以一个显式的 Gamma 乘积；实位按是否属于 $S$ 分别贡献 $"Gamma"_(bb(R))(s)$ 与 $"Gamma"_(bb(R))(s+1)$，复位贡献 Deligne 的 $"Gamma"_(bb(C))(s)$，二者由 $"Gamma"_(bb(R))(2 s) = 2^(s-1) "Gamma"_(bb(C))(s)$ 互换。
]

以下转向 $L$ 函数。设 $frak(m)$ 为 $K$ 的模，$psi$ 为模 $frak(m)$ 的原始射线类特征，$Q$ 为其导子的范数。记 $L(s, psi)$ 为相应的 Hecke $L$ 函数，$Lambda(s, psi)$ 为其完备化。下面的结论都建立在 Hecke–Tate 解析延拓假设之上：$L(s, psi)$ 可解析延拓到全平面，在 $s = 0, 1$ 之外无极点，并满足函数方程。

#theorem[局部零点计数与高阶对数导数][
在上述假设下，$Lambda(s, psi)$ 在 $"Re" s >= 1$ 上不为零；在 $"Re" rho > 0$ 的正则点处，它与 $L(s, psi)$ 的零点阶相同。设 $M = Q T^n >= 2$，则 $n log(abs(t) + 4) <= 4 op("log") M$，且存在绝对常数 $C$，使 $abs(t) <= T$ 内零点的局部计数以及圆盘上 $abs(rho - s)^(-2)$ 之和均被 $C op("log") M$ 控制。又若 $w$ 为酉理想权，$"Re" s_0 > 1$，则对每个 $k in bb(N)$，$frac((-1)^k, k!) (- L' / L)^((k)) (s_0)$ 等于一个绝对收敛的素数幂级数。
]

借助 Cauchy 积分，上述局部估计把 $s_0 = 1 + eta + i gamma$（$0 < eta <= 1/100$，$abs(gamma) <= T$，并避开 $psi = 1$ 且 $abs(gamma) <= 32 eta$ 的情形）处的归一化高阶导数表为有限多个零点贡献之和，其误差由局部零点计数控制。删去不属于 $chi_0$ 导子的素理想所得的欧拉修正因子，其对数导数在 $"Re" s > 1$ 上的范数不超过 $log N(frak(m)_f)$。

#theorem[带状零点计数与 Weiss 零点自由区域][
在上述假设下，Lagarias–Odlyzko 意义下的带状零点计数成立；$L(s, psi)$ 在 $lr([-1/2, 0])$ 上不为零；在 $"Re" s = -1/2$ 上其对数导数有界；在 $s = 0$ 处的阶数有界；Hadamard 乘积可保留全部零点。此外存在常数 $c > 0$，使 $L(s, psi)$ 在曲线 $"Re" s > 1 - c / (log Q + log(abs(t) + 2))$ 的右侧没有零点。
]

最后是筛法一侧。梯形权在 $lr([u_1, u_4])$ 上分段线性、在 $lr([u_2, u_3])$ 上等于 $1$，其 Mellin 积分核
$ H(x) = integral_(u_1)^(u_4) psi(u) exp(-x exp(-u)) exp(-u) dif u $
在 $lr([exp(u_2), exp(u_3)/2])$ 上满足 $H(x) >= (10 x)^(-1)$，而该权的 Fourier 变换有 $O((R w tau^2)^(-1))$ 的衰减。非零理想 $frak(a)$ 满足 $N(frak(a)) <= z$ 的个数不超过 $C Q_0^6 z$，Selberg 比值满足 $rho_K / G(M^(A_0)) <= (log M)^(-1)$。

#theorem[素理想大筛][
设 $(chi_r, gamma_r)$ 为一族 $2 delta$-良分布的射线类特征与纵坐标，$abs(gamma_r) <= T$；设 $a$ 为支集在 $M^(A_1) < N(frak(p)) <= M^(A_2)$ 上的素理想系数。则存在一致的常数，使
$ sum_r abs(sum_(frak(p)) a(frak(p)) chi_r (frak(p)) N(frak(p))^(-1/2 - i gamma_r))^2 $
被一个只依赖于 $delta$、$M$、$T$ 与 $sum_(frak(p)) abs(a(frak(p)))^2$ 的量控制。
]

#proof[以 Fejér 单侧幂和引理与 Turán 第二主定理构造理想 Selberg 筛权，用梯形 Mellin 核估计筛权之和与比值，再把对数导数的逐项正性与带状零点计数结合起来。]

#corollary[无对数因子的零密度估计][
存在绝对常数 $0 < delta_1 < 1/2$、$C_1 > 0$ 与 $c_1 >= 1$，使对任意数域 $K$、任意模 $frak(m)$、任意射线类特征以及 $sigma >= 1 - delta_1$、$T >= 1$，$L(s, chi)$ 在 $"Re" s >= sigma$、$abs(t) <= T$ 内的零点个数被形如 $C_1 (Q T^n)^(c_1 (1 - sigma))$ 的量控制，界中不含对数因子。
]

作为应用，对二次数域的 Dedekind zeta 函数，Stark 的有效下界给出其实零点 $beta_1 in (0, 1)$ 离 $1$ 的距离的显式下界；对不是纯虚范数幂的酉 Hecke 特征，可得素理想上的消去估计。
