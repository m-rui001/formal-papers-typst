== 黎曼淹没、翘曲积与刚性定理

设 $f:(M,g_M) -> (N,g_N)$ 为黎曼淹没。对 $x in M$，记垂直分布为 $cal(V)_x = op("ker") d f_x$，水平分布为 $cal(H)_x = cal(V)_x^perp$。底空间切向量 $u$ 在 $x$ 处有唯一的水平提升 $bar u in cal(H)_x$，并可局部延拓为基本水平提升。

#definition[水平提升与 O'Neill 张量][
基本水平提升保持底空间的度量，且其 Levi-Civita 导数由水平、垂直分量共同决定。记 $A_x$ 为 O'Neill 水平可积张量，它度量水平分布的非可积性；记 $T_x$ 为 O'Neill 垂直张量，它度量纤维偏离全测地的程度。两者在基本水平提升的括号分解与曲率分解中出现。
]

#theorem[Gray–O'Neill 曲率公式][
若 $u,v in T_{f(x)}N$ 正交归一，$bar u, bar v$ 为其水平提升，则
$ K^N_{f(x)}(u,v) = K^M_x(bar u, bar v) + 3 norm(A_x(bar u, bar v))^2. $
对线性无关的一般 $u,v$ 有相应的分母形式。特别地，
$ K^M_x(bar u, bar v) = K^N_{f(x)}(u,v) $
当且仅当 $A_x(bar u, bar v)=0$；在底空间所有线性无关切向量上水平截面曲率与底曲率一致，当且仅当 $A_x$ 恒为零。
]
#proof[
利用基本水平提升的 Levi-Civita 导数公式与水平括号分解，环境曲率中除了底曲率外只剩 $A_x$ 的平方项。正交归一情形即化为所述恒等式，等号判据由非负的平方项立即得到。
]

乘积投影的水平与垂直张量均为零；海森堡流形到欧氏平面的投影则纤维全测地而 $A_x != 0$，其水平截面曲率为 $-3/4$，严格小于底空间的零曲率。

翘曲积 $M times N$ 配以度量 $g_M + f^2 g_N$（$f>0$），是把上述分解写成显式公式的基本模型。记 $pi_M$ 为投影，$m$ 为纤维维数。

#theorem[翘曲积的水平拉普拉斯][
对 $phi in C^2(M)$，在 $f != 0$ 处有
$ Delta(phi ∘ pi_M) = Delta_M phi + frac(m, f) lr(chevron.l nabla f, nabla phi chevron.r)_M. $
若 $u = f^(-1) ∘ pi_M$，则
$ Delta u = -frac(Delta_M f, f^2) - (m - 2) frac(norm(nabla f)^2, f^3). $
]
在一维底空间的区间球 $[a,b] times_f S^m$ 上，对应切片 $[c,d]$ 的体积为 $op("Vol")(S^m) integral_c^d f(t)^m dif t$；其边界第二基本形式处处非负当且仅当 $f'(a) <= 0$ 且 $f'(b) >= 0$。类似计算还给出径向势的 Hessian 比较与球面直径的上下界。

向量场的共形变形可用相同的一阶条件描述。

#definition[扭形、共圆与反扭转向量场][
设 $V$ 为光滑向量场。若存在函数 $alpha$ 与 $1$-形式 $omega$，使
$ nabla_u V = alpha(x) u + omega_x(u) V(x), $
则称 $V$ 为扭形向量场；当 $omega = 0$ 时称为共圆向量场。若 $V$ 处处非零、为扭形且 $omega_x(V(x))=0$，称其为扭转向量场。若 $V$ 处处非零且
$ nabla_u V = alpha(x) lr((u - lr(chevron.l u, V(x) chevron.r) V(x))), $
则称 $V$ 为反扭转向量场，$alpha$ 为其共形标量。
]

#theorem[反扭转场的测地性与维数障碍][
反扭转向量场的单位化仍为反扭转向量场，其共形标量为 $alpha \/ norm(V)$，且单位化后必为测地向量场。若 $V in C^2$ 为反扭转向量场，$u perp V(x)$，则
$ (1 - norm(V(x))^2) d alpha_x(u) = 0. $
在维数至少为 $2$ 的流形上，若某点 $alpha(x) != 0$，则 $V$ 不可能是共圆向量场。
]
例如在 $bb(R)^d without \{0\}$ 上，$V(x)=norm(x)^(-1) x$ 是单位反扭转场，共形标量为 $norm(x)^(-1)$；当 $d >= 2$ 时不共圆，而当 $d=1$ 时退化为局部常向量场，因而是共圆的。这同时说明维数条件不可去掉。

第二基本形式也控制 Hessian 的拉回。若 $phi:M -> N$ 为等距浸入，$f in C^2(N)$，则
$ op("Hess")^M(f ∘ phi)_x(u,v) = op("Hess")^N f(d phi_x u, d phi_x v) + lr(chevron.l nabla^N f(phi(x)), "II"_phi(x)(u,v) chevron.r). $
在余维一时法向空间由一个单位法向量张成，第二基本形式因而与该法向量共线。

#theorem[Tashiro 欧氏刚性][
设 $(M,g)$ 为完备、连通、无边黎曼流形。若存在光滑函数 $h$ 使 $op("Hess") h = g$，则 $h$ 有临界点 $p_0$，且沿任意 $v in T_{p_0}M$ 有
$ h("exp"_(p_0) v) = h(p_0) + frac(1,2) norm(v)^2. $
指数映射的微分处处保持内积，从而 $M$ 等距于欧氏空间。更一般地，若 $op("Hess") u = k g$ 且 $k != 0$，则流形同样刚性；若 $u>0$ 且非常值，则必有 $k>0$。
]
#proof[
沿径向测地线 $gamma(t)="exp"_(p_0)(t v)$，Hessian 方程给出 $nabla h(gamma(t)) = t dot gamma(t)$，积分即得二次公式。该公式又说明指数映射的微分保内积，且指数映射满射，故为全局等距。
]

最后转向度量测度空间上的上梯度。$p$-弱上梯度是控制几乎所有曲线上的 Sobolev 不等式的非负函数；牛顿–Sobolev 空间 $N^{1,p}$ 由属于 $L^p$ 且具有 $L^p$ 可积 $p$-弱上梯度的函数组成。

#theorem[牛顿–Sobolev 与弱 Sobolev 空间的等价][
设 $(M,g)$ 为紧致无边 $C^1$ 黎曼流形，$1 <= p < infinity$。则 $u in N^{1,p}(M)$ 当且仅当 $u$ 在黎曼体积意义下几乎处处等于某个具有弱 $W^{1,p}$ 梯度的函数。更精确地，若 $g$ 是后者的弱梯度，则 $norm(g)$ 是 $u$ 的最小 $p$-弱上梯度。若 $u$ 连续，则无需修改代表，$norm(g)$ 直接就是 $u$ 的最小 $p$-弱上梯度。
]
#proof[
Fuglede 的转移原理把弱 $W^{1,p}$ 梯度变为几乎处处意义下的 $p$-弱上梯度；反过来，利用局部图坐标中的平行线绝对连续性，可从弱上梯度提取弱方向导数并由单位分解拼接。最小性由两侧范数的几乎处处相等及上梯度的比较性质得到。
]
