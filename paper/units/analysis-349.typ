== 柱状薄片上的原始方程、乘积方差分解与伪抛物方程

把 $bb(R)^3$ 分解为水平与竖直两部分 $bb(R)^2 times bb(R)$，这一分解是线性同胚，并保持拓扑与 Lebesgue 测度。因此柱状薄片上的集合积分可按 Fubini 定理分解，体积满足乘积公式。周期问题取基本周期盒，并要求场沿三个方向分别以 $L_1$、$L_2$、$2h$ 为周期；竖直反射保持测度，故竖直奇函数在周期盒上的积分为零。时间导数按弱意义理解：对每个检验函数 $phi in L^2(Omega)$，映射 $s mapsto integral_Omega partial_t u(s) phi$ 可积并给出 $t mapsto integral_Omega u(t) phi$ 的原函数，这一框架下的解唯一。

#definition[柱状薄片与周期盒][
设 $Gamma subset bb(R)^2$ 且 $a<b$。柱状薄片指 $Gamma times (a,b)$，其上边界为 $Gamma times lr(\{b\})$，侧壁为 $partial Gamma times [a,b]$；基本周期盒为 $Q = (0, L_1) times (0, L_2) times (-h, h)$，场在 $Q$ 上按上述三个周期延拓。
]

设 $E$ 为实赋范空间。剖面 $f$ 在 $[a,b]$ 上的正压平均为 $overline(f) = frac(1, b-a) integral_a^b f(z) dif z$，斜压涨落为 $tilde(f)(z) = f(z) - overline(f)$；平均为零者称为纯斜压，逐点等于平均者称为纯正压。对水平–竖直场，这两个投影逐纤维地定义，记作 $cal(P)_"bt" u$ 与 $cal(P)_"bc" u$。

#lemma[竖直分解与 Poincaré–Wirtinger 强制性][
设 $a<b$，$E$ 为实 Banach 空间，$f in C^1([a,b]; E)$。则
$ integral_a^b norm(f(z))^2 dif z = (b-a) norm(overline(f))^2 + integral_a^b norm(tilde(f)(z))^2 dif z, $
并且
$ integral_a^b norm(tilde(f)(z))^2 dif z <= (b-a)^2 integral_a^b norm(f'(z))^2 dif z. $
]

#proof[由 $integral_a^b tilde(f)(z) dif z = 0$ 展开平方即得正交分解；逐点估计 $norm(f(z)-f(zeta))^2 <= (b-a) integral_a^b norm(f'(r))^2 dif r$ 后再对 $z$ 积分。]

竖直分解对连续双线性型有相应的 Reynolds 应力恒等式，并给出第一个斜压余弦模态 $psi_1(z) = cos(pi (z-a)/(b-a)) e_0$。流体的运动学由诊断关系确定：水平平流为 $(u dot nabla_h) phi(x) = D phi(x)(u(x))$，诊断竖直速度自下而上积分，静力压强自上而下积分。

#proposition[诊断竖直速度与静力压强][
设 $v$ 为水平速度场，$p_s$ 为表面压强，$rho$ 为浮力。定义
$ W_a[v](x,z) = -integral_a^z op("div")_h (v(dot.c, zeta))(x) dif zeta, quad P_b[p_s, rho](x,z) = p_s(x) + integral_z^b rho(x, zeta) dif zeta. $
若相应被积函数连续，则 $partial_z W_a[v] = -op("div")_h v$，$partial_z P_b[p_s, rho] = -rho$，且 $W_a[v](x,a)=0$、$P_b[p_s, rho](x,b)=p_s(x)$。若 $a<b$ 且 $v$ 在薄片上为 $C^1$，则
$ op("div")_h (cal(P)_"bt" v)(x) = -frac(W_a[v](x,b), b-a), $
故刚盖条件 $W_a[v](x,b)=0$ 等价于正压部分水平无散，此时 $W_a[v] = W_a[cal(P)_"bc" v]$。
]

#proof[两个竖直导数由微积分基本定理给出。在 $[a,b]$ 上对 $partial_z W_a[v] = -op("div")_h v$ 积分并交换散度与竖直平均，即得末两式。]

旋转效应通过 Coriolis 算子 $cal(C)_(f_"cor", J)(v)(x,z) = f_"cor"(x) J(v(x,z))$ 进入。若 $J$ 反对称，则 $lr(chevron.l cal(C)(v)(x,z), v(x,z) chevron.r) = 0$，Coriolis 项逐点不做功，对正压平均与斜压涨落亦然。设 $J$ 为复结构且 $f_0 != 0$，地转平衡 $f_0 J(v(x,z)) + nabla_h p(x,z) = 0$ 可解出 $v = f_0^(-1) J(nabla_h p)$。在 $f$-平面上，$q in C^2(bb(R)^2)$ 生成的地转速度场 $f_0^(-1) J(nabla_h q)$ 水平无散，其诊断竖直速度恒为零。

#theorem[Sverdrup 关系与热成风][
在 $beta$-平面 $f_beta(x_0, x_1) = f_0 + beta x_1$ 上，令 $u_beta = f_beta^(-1) J(nabla_h q)$，其中 $q in C^2(bb(R)^2)$。则在 $f_beta(x) != 0$ 处
$ f_beta(x) op("div")_h u_beta(x) + beta (u_beta(x))_1 = 0. $
特别地，当 $f_0 != 0$ 时，对 $q(x_0, x_1) = x_0$ 有 $op("div")_h u_beta(0) = -beta / f_0^2$。此外，若 $p_s$ 与 $rho$ 为 $C^1$ 且 $v$ 关于竖直变量为 $C^1$，则 $(v, P_b[p_s, rho])$ 处于地转平衡当且仅当 $(v, rho)$ 满足热成风关系。
]

#proof[直接对 $f_beta^(-1) J(nabla_h q)$ 求散度并使用 $J$ 的反对称性；后一断言由地转平衡关于竖直变量求导并代入静力关系得到。]

在概率空间 $[0,1]$ 上，$1$ 与 $sqrt(2) cos(k pi x)$ 构成 $L^2$ 的标准正交基，其线性张成在连续函数中按一致范数稠密，Chebyshev 权 $1/(pi sqrt(x-x^2))$ 给出另一组标准正交基。设 $(alpha, mu)$ 为有限测度空间，$(phi_k)$ 为 $L^2(mu)$ 的一组 Hilbert 基。基 Wiener 空间由系数绝对可和的元组成；当基函数连续且一致有界时，其元素有连续代表，其一致范数由 Wiener 范数控制，而基函数的连续性不可省去。再设各坐标空间取定 Hilbert 基，乘积空间取乘积基。

#theorem[乘积空间上的 ANOVA 分解][
对有限子集 $u subset.eq iota$，令 $H_u$ 为由支集恰为 $u$ 的乘积基向量张成的闭子空间，$P_u$ 为到 $H_u$ 的正交投影。则每个 $f in L^2(product_i mu_i)$ 有正交分解 $f = sum_(u subset.eq iota) P_u f$，且 $norm(f)^2 = sum_u norm(P_u f)^2$；分解唯一，$P_u f$ 只依赖于 $u$ 中的坐标，截断误差满足 $norm(f - sum_(u in U) P_u f)^2 = norm(f)^2 - sum_(u in U) norm(P_u f)^2$。若各坐标的零阶基函数几乎处处等于 $1$ 且 $f$ 属于乘积 Wiener 空间，则各 $P_u f$ 仍属于该空间，其 Wiener 范数之和等于 $f$ 的 Wiener 范数，并且 $P_u f$ 有只依赖于 $u$ 的连续代表。
]

#proof[乘积基的坐标公式给出 $P_u$ 在基上的作用，正交性、唯一性与平方和公式随即成立；Wiener 范数的可加性来自绝对可和系数按支集分组。]

一维整轴 Sobolev 空间 $W^{k,2}(bb(R))$ 的范数平方等于各阶弱导数的 $L^2$ 范数平方之和；当 $k >= 1$ 时元素有在无穷远处消失的连续代表，并满足 $abs(u(x))^2 <= norm(u)_(L^2) norm(u')_(L^2)$，更高阶的 Gagliardo–Nirenberg 插值不等式及其变体随之成立。分部积分在 $W^{k,2}$ 上成立，由此得到 $integral u partial_x^3 u = 0$ 等消去恒等式。凸通量 $f in C^2$ 的相对通量势 $Phi(f,u,v) = integral_0^v (f'(u+eta)-f'(u)) dif eta$ 非负并给出精确的非线性恒等式；非负可积且变差受控的能量泛函必在无穷远处趋于零。Nemytskii 算子 $phi mapsto f(phi+U)-f(U)$ 在 $f in C^2$ 且背景 $U$ 及其导数有界时映 $W^{1,2}$ 到自身，并在有界集上局部 Lipschitz，$W^{2,2}$ 的情形类似。

#theorem[伪抛物半群与乘子能量恒等式][
考虑方程 $(1 - alpha partial_x^2) partial_t phi - beta partial_x^2 phi + delta partial_x^3 phi + gamma partial_x^4 phi = G$，其中 $alpha>0$，$beta, gamma >= 0$，$delta in bb(R)$，并记
$ mu(xi) = frac(beta (2 pi xi)^2 + gamma (2 pi xi)^4 - i delta (2 pi xi)^3, 1 + alpha (2 pi xi)^2). $
则 Helmholtz 预解式 $R_alpha = (1 - alpha partial_x^2)^(-1)$ 映 $W^{k,2}$ 到 $W^{k+2,2}$，$R_alpha partial_x$ 映 $W^{k,2}$ 到 $W^{k+1,2}$；以 $e^(-t mu(xi))$ 为符号的 $S(t)$ 构成 $W^{k,2}$ 上的压缩半群。当 $gamma = delta = 0$ 时有 $S(t) u = e^(-(beta/alpha) t) u + K(t) u$，其中 $K(t) u in W^{k+2,2}$；当 $gamma>0$ 时，$S(t)$ 可任意提高 $m$ 阶正则性。用 $phi$ 作乘子得
$ frac(1,2)(norm(phi(t))^2 + alpha norm(partial_x phi(t))^2) + integral_a^t (beta norm(partial_x phi)^2 + gamma norm(partial_x^2 phi)^2) dif s = frac(1,2)(norm(phi(a))^2 + alpha norm(partial_x phi(a))^2) + integral_a^t integral_bb(R) phi G dif x dif s, $
用 $partial_t phi - partial_x^2 phi$ 作乘子则得到含 $norm(partial_t phi)^2$ 与高阶导数耗散的另一恒等式；二者与积分型 Gronwall 不等式结合给出能量–耗散估计。
]

#proof[预解式与半群由 Fourier 乘子构造，符号实部非负保证压缩性。以相应乘子作内积并分部积分，奇数阶导数项成对消去；临界项用对称频率截断 $P_R$ 逼近。]
