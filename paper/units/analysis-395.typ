== 区域与半直线上的 Hardy 型不等式

设 $E$ 为 $n$ 维实内积空间，$Omega subset E$ 为开集，$x_0 in E$。以 $x_0$ 为极点的奇异径向向量场为 $norm(x - x_0)^(-beta) (x - x_0)$，其光滑正则化取为 $(norm(x - x_0)^2 + epsilon^2)^(-frac(beta, 2)) (x - x_0)$，$epsilon > 0$。

#definition[径向权与加权空间][
对 $epsilon > 0$，称 $w_(epsilon, beta)(x) = (norm(x - x_0)^2 + epsilon^2)^(-frac(beta, 2))$ 为正则化径向权。在开半直线 $(0, infinity)$ 上，对 $beta in bb(R)$ 记
$ norm(f)_(L_beta^2)^2 = integral_0^infinity norm(f(r))^2 r^beta dif r $，
并以 $chevron.l u, v chevron.r_(L_beta^2) = integral_0^infinity overline(u(r)) v(r) r^beta dif r$ 为相应内积。
]

正则化向量场的导数可显式算出，其散度等于
$ (n - beta) w_(epsilon, beta)(x) + beta epsilon^2 (norm(x - x_0)^2 + epsilon^2)^(-frac(beta, 2) - 1) $；
奇异向量场在 $x != x_0$ 处的散度为 $(n - beta) norm(x - x_0)^(-beta)$。结合紧支 $C^1$ 向量场的散度积分为零这一事实，即得下述不等式。

#theorem[多维 Hardy 不等式][
设 $1 <= p < infinity$，$p < n$。对任意 $u in C_c^1(E)$ 成立
$ norm(frac(u(x), norm(x - x_0)))_(L^p) <= frac(p, n - p) norm(D u)_(L^p) $。
同一不等式对 $u in W_0^(1,p)(Omega)$ 成立，对 $u in D_0^(1,p)(Omega)$ 在 Sobolev 共轭指数有限的次临界情形下亦成立；相应的除法映射是有界线性算子，算子范数不超过 $p slash (n - p)$。当 $p = 2$ 且 $n >= 3$ 时有精确的余项恒等式
$ integral_Omega norm(nabla u)^2 - frac((n - 2)^2, 4) integral_Omega frac(u^2, norm(x - x_0)^2) = integral_Omega norm(nabla u + frac(n - 2, 2) frac(u, norm(x - x_0)^2) (x - x_0))^2 $。
]

#proof[对正则化向量场应用散度定理，再令 $epsilon -> 0$ 得到奇异情形；光滑紧支函数的稠密性与范数的下半连续性给出向 Sobolev 空间的延拓。]

半直线上的论证使用一阶与二阶余项算子
$ f^*(r) = f'(r) + frac(beta - 3, 2 r) f(r) $，$ f^"♯"(r) = f''(r) + frac(beta - 2, r) f'(r) + frac((beta - 3)^2, 4 r^2) f(r) $。

#theorem[半直线上的加权 Hardy 与 Rellich 不等式][
设 $alpha, beta in bb(R)$。对 $f in C_c^1(0, infinity)$ 成立以 $f^*$ 为余项的一阶加权 Hardy 等式，并由此得到加权 Hardy 不等式；对 $f in C_c^2(0, infinity)$ 成立两个加权二阶分部积分恒等式，其中第二个要求 $beta - alpha - 2 != 0$。由它们得到常数为
$ bold(C)_(alpha, beta) = frac((beta - 3)(2 alpha - beta + 1), 4) $
的加权 Rellich 不等式。
]

这些恒等式都归结为 Hermite 极化恒等式及其等价形式：$norm(u)^2 = -c op("Re") chevron.l u, v chevron.r + a$ 当且仅当 $norm(u + frac(c, 2) v)^2 = a + frac(c^2, 4) norm(v)^2$。取 $alpha = beta = 0$ 回到经典的一维 Rellich 等式与不等式，取 $alpha = beta = Q - 1$ 得到径向约化形式。在有界区间 $(0, R)$ 上可进一步取迭代对数倒数权 $w_k(eta, r) = (product_(j = 1)^k log^((j))(eta / r))^(-1)$；当 $eta >= exp^((N))(0) R$ 时，其部分和 $S_N$ 满足 Riccati 型恒等式 $S_N' = (S_N^2 + Q_N) / (2 r)$，其中 $Q_N$ 为平方和，由此得到带一阶分解算子的加权对数 Hardy 余项等式。更一般地，在区间 $(a, b)$ 上，对 $1 < p <= q$ 与正权 $v, w$，存在常数 $C$ 使 $norm(phi)_(L^q(w)) <= C norm(phi')_(L^p(v))$ 对所有在 $a$ 处右迹为零的局部绝对连续函数 $phi$ 成立，当且仅当相应的 Muckenhoupt–Bradley–Opic–Kufner 上确界泛函有限。

回到区域情形。$H^1(Omega) = W^(1,2)(Omega)$ 是 Hilbert 空间，其范数平方为 $integral_Omega (u^2 + norm(nabla u)^2)$，$H_0^1(Omega)$ 是 $C_c^infinity(Omega)$ 的闭包。若 $F$ 为 $K$-Lipschitz 且 $F(0) = 0$，则 $F(u)$ 仍属于 $H^1(Omega)$，几乎处处有 $nabla F(u) = F'(u) nabla u$ 且 $norm(nabla F(u))_(L^2) <= K norm(nabla u)_(L^2)$；正部、绝对值与截断均保持 $H_0^1(Omega)$。当 $Omega$ 有界时，存在 $C > 0$ 使 $norm(u)_(L^2) <= C norm(nabla u)_(L^2)$ 对所有 $u in H_0^1(Omega)$ 成立。

#theorem[一维 Sobolev 空间的连续代表与尖锐 Poincaré 不等式][
设 $a < b$。每个 $u in H^1(a, b)$ 有唯一的连续代表 $tilde(u)$，满足 $tilde(u)(y) - tilde(u)(x) = integral_x^y u'(t) dif t$ 与 $abs(tilde(u)(y) - tilde(u)(x)) <= sqrt(abs(y - x)) norm(u')_(L^2)$；且 $u in H_0^1(a, b)$ 当且仅当 $tilde(u)$ 在两端点处为零。对 $u in H_0^1(a, b)$ 成立
$ integral_a^b u^2 dif t <= frac((b - a)^2, pi^2) integral_a^b (u')^2 dif t $，
该常数不可改进，等号由正弦模态 $t mapsto sin(frac(pi (t - a), b - a))$ 达到。
]

#proof[连续代表及其估计来自弱导数的积分表示与柯西–施瓦茨不等式；Poincaré 不等式及其尖锐性由正弦模态给出。]

二阶情形在半直线上同样有良好结构。设 $F$ 为实 Banach 空间，$W_("loc")^(2,1)((0, infinity); F)$ 由在每个 $(0, T)$ 上具有可积二阶弱导数的函数组成。其元素在 $[0, infinity)$ 上有 $C^1$ 代表与右迹 $u(0)$、$u'(0)$，并满足 $u(t) = u(0) + t u'(0) + integral_0^t (t - s) u''(s) dif s$。若 $u''$ 在 $(0, T)$ 上本性有界，则 $u in W^(2, infinity)((0, T); F)$；而 $t mapsto t^(frac(3, 2))$ 属于 $W_("loc")^(2,1)$ 却不属于 $W^(2, infinity)$，阶跃函数则因缺乏连续代表而被排除在外。

#definition[$H(div)$ 空间与法向迹][
设 $Omega subset bb(R)^d$ 为开集。$H(div; Omega)$ 是乘积空间 $L^2(Omega; bb(R)^d) times L^2(Omega)$ 中由恒等式 $chevron.l nabla phi, v chevron.r_(L^2) + chevron.l phi, g chevron.r_(L^2) = 0$（对一切 $phi in C_c^infinity(Omega)$）截出的闭子空间，其元素写作 $(v, op("div") v)$，范数为图范数 $norm(v)^2 = norm(v)_(L^2)^2 + norm(op("div") v)_(L^2)^2$。对 $z in H(div; Omega)$，法向迹泛函定义为 $w mapsto chevron.l v, nabla w chevron.r_(L^2) + chevron.l op("div") v, w chevron.r_(L^2)$，$w in W^(1,2)(Omega)$；其核是闭子空间 $H_0(div; Omega)$。
]

法向迹泛函的算子范数不超过 $1$，且在 $W_0^(1,2)(Omega)$ 上恒为零；在有界且具有局部有限周长的集合上，它与约化边界上的法向分量积分一致。$H_0^1(Omega; bb(R)^d)$ 中的向量场嵌入 $H_0(div; Omega)$，而球上的常向量场不属于 $H_0(div)$，这说明两种零边值条件并不相同。

#theorem[混合 Darcy 问题的适定性][
设 $Z_h subset H(div; Omega)$ 与 $Q_h subset L^2(Omega)$ 为闭子空间，满足 $op("div")(Z_h) subset Q_h$ 与 LBB inf–sup 条件，渗透率张量场 $K$ 一致对称正定，$0 < k_"min" <= k_"max"$。则由双线性型 $(z, tilde(z)) mapsto chevron.l K^(-1) z, tilde(z) chevron.r_(L^2)$ 与散度耦合 $(z, q) mapsto chevron.l op("div") z, q chevron.r_(L^2)$ 构成的混合变分问题有唯一解。若 $Z_h$ 有限维而 $Q_h$ 任意，则 inf–sup 条件可由值投影的单射性与单位球面的紧性推出。
]

#proof[对对称正定形式与散度耦合作 inf–sup 论证；有限维情形下由强制性及相应的 Schur 补论证得到唯一性。]
