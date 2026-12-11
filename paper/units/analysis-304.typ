== 非局部算子、抛物正则性与周期分析

设 $(X, mu)$ 为测度空间。对称非负的跳跃核给出逐点非局部算子与相应的 Dirichlet 型；分数阶 Laplace 算子的 Fourier 符号 $sigma_s(xi) = (2 pi norm(xi))^(2 s)$ 与正则化核 $(norm(x - y)^2 + epsilon^2)^(-s)$ 是其典型例子。

#definition[非局部算子与能量][
设 $K : X times X -> bb(R)$ 满足 $K(x, y) = K(y, x)$ 且 $K(x, y) >= 0$。置
$ (L_(mu, K) u)(x) = integral_X (u(x) - u(y)) K(x, y) dif mu(y) $，
$ cal(E)(u, v) = 1/2 integral_(X times X) (u(x) - u(y))(v(x) - v(y)) K(x, y) dif (mu times mu)(x, y) $。
]

#theorem[非局部 Green 公式与极大值原理][
设 $mu$ 为 sigma-有限测度，且有关被积函数可积。则
$ integral_X (L_(mu, K) u)(x) v(x) dif mu(x) = cal(E)(u, v) $，
且 $cal(E)(u, v)^2 <= cal(E)(u, u) cal(E)(v, v)$。若 $T : bb(R) -> bb(R)$ 为 $1$-Lipschitz 映射，则 $cal(E)(T compose u, T compose u) <= cal(E)(u, u)$。若 $u(y) <= u(x_0)$ 几乎处处成立，则 $(L_(mu, K) u)(x_0) >= 0$；若此外 $(L_(mu, K) u)(x_0) <= 0$ 且 $K(x_0, y) > 0$ 几乎处处成立，则 $u = u(x_0)$ 几乎处处。
]

#proof[交换积分变量并利用 $K$ 的对称性即得 Green 公式；Cauchy–Schwarz 不等式与压缩性分别来自平方可积性与逐对比较；极大值处的符号条件与强极大值原理只需在 $x_0$ 处考察差值 $u(x_0) - u(y)$ 的符号。]

在取值为实内积空间的反对称两点核 $alpha(x, y) = -alpha(y, x)$ 的框架下，非局部散度 $cal(D)_mu f$ 与非局部梯度 $cal(D)^*_alpha u$ 互为伴随，并成立全局与限制在子区域上的散度定理、Green 恒等式以及与 Dirichlet 型的桥接恒等式；可积的两点密度满足平衡律，当且仅当它同时具有反对称性、无自相互作用与作用—反作用性质。

一维 Maxwell–Boltzmann 势密度为 $U(r) = (r - 1) e^r + 1$，它任意阶光滑且在 $(-infinity, 0]$ 上严格递减。令 $V_+(z) = integral_0^z sqrt(2 U(r)) dif r$，$V_-$ 为负半轴上相应的分支，$V$ 为二者拼接的整体势。

#theorem[Bogomol'nyi 不等式与指数密度界][
设 $phi : bb(R) -> bb(R)$ 为 $C^1$ 势，在 $plus.minus infinity$ 处趋于零，且 $(phi')^2$ 与 $U(phi)$ 可积。则对每个 $x in bb(R)$ 有 $V(phi(x)) <= cal(E)(phi)$，其中
$ cal(E)(phi) = 1/2 integral_bb(R) (phi'(x))^2 dif x + integral_bb(R) U(phi(x)) dif x $，
其加强形式把右端的系数改进为 $2$。若 $cal(E)(phi) <= H_0$，则 $exp(V_-^(-1)(H_0)) <= e^(phi(x)) <= exp(V_+^(-1)(H_0))$；并且当 $h -> 0^+$ 时 $exp(V_+^(-1)(h)) / exp(V_-^(-1)(h)) = 1 + 2 sqrt(2 h) + O(h)$。
]

Krylov 抛物 Hölder 空间按抛物伸缩 $(x, t) -> (r x, r^2 t)$ 标度，实数阶 $alpha > 0$ 对应空间 Hölder 指数 $2 alpha$，局部版本要求每点附近存在向后的抛物柱。

#theorem[抛物 Hölder 空间的基本性质][
抛物 Hölder 正则性蕴含函数在相应柱体上关于 $(x, t)$ 联合连续；开集上的 $C^infinity$ 函数局部地属于任意正阶的抛物 Hölder 空间，在有限维空间的有界柱体上，各阶导数有界的整体光滑函数亦然。该性质在空间—时间平移、空间线性等距与抛物伸缩下不变，并在空间开集上对加法封闭。阶的尖锐性由 $(x, t) |-> abs(t)^(1/2)$ 说明：它在单位抛物柱上属于 $1/2$ 阶而不属于 $1$ 阶。
]

在周期环面 $bb(T)^d = (bb(R) / 2 pi bb(Z))^d$ 上，光滑函数提升为 $bb(R)^d$ 上的周期函数，$C^m$ 与 $C^(m, alpha)$ 范数由各阶导数的上确界范数与 Hölder 半范数给出，并配有双线性 Leibniz 估计与稳定相积分估计。

#theorem[周期反散度算子的 Schauder 估计与稳定相估计][
设 $cal(G) b = nabla Delta^(-1) b$ 为标量反散度算子，$cal(R)$ 为三维环面上的对称无迹矩阵反散度算子。则 $op("div") cal(G) b = b - overline(b)$，$cal(R) v$ 的逐行散度恢复 $v - overline(v)$，且二者满足 $C^(0, alpha)$ 型的全局周期 Schauder 估计，周期 Poisson 逆算子满足 $C^(m + 2, alpha)$ 型估计。对振幅 $c$ 与非零频率 $k$ 的振荡项 $c(x) e^(i lambda chevron.l k, x chevron.r)$，反散度算子作用后的 $C^(0, alpha)$ 范数满足关于 $lambda$ 与 $norm(k)$ 尖锐的稳定相估计，其常数与 $k$ 和 $lambda$ 无关。
]

其余几类方程各有相应的工具。Monge–Ampère 方程 $det D^2 u = f$ 的粘性次解对逐点取上确界封闭、上解对逐点取下确界封闭，解集在仿射扰动、平移、线性等距、正伸缩与空间膨胀下不变，二次抛物面与径向碗给出显式模型与球上 Dirichlet 问题的唯一性。一维等温移位 Maxwell 分布的各阶矩有显式表达，其在质量与动量碰撞不变量子空间上的正交投影保持质量与动量且幂等；对满足 Carathéodory 条件与次临界增长的非线性，Nemytskii 势在由紧嵌入诱导时是 $C^1$ 的，并在 Ambrosetti–Rabinowitz 条件下满足山路定理；Nehari 流形上的极小化子给出半线性椭圆方程的非负非零弱解。散度型椭圆方程在可测对称一致椭圆系数下具有 Meyers 型 $L^p$ 梯度正则性；零迹 Sobolev 函数在任意有界开集上满足分部积分与 Poincaré 不等式，由此得到扩散、对流与反应项的强制性估计及严格耗散情形下稳态问题的唯一性。对带常系数正扩散与有界时变漂移的线性抛物不等式，开且预连通的区域上非负上解满足强正性原理，扩散消失时结论失效；平面常漂移椭圆方程的解在内部圆盘与半圆盘上有一致梯度界，在斜导数条件间断的角点处有 $O(r^(-3))$ 界与由斜率决定的角点展开。Newton 核 $norm(x)^(2-d)$ 的全纯延拓给出 Cauchy 导数估计与多变量 Taylor 展开的绝对收敛；分数阶热算子可表示为向后热半群的 Marchaud 尾算子并与之精确交换，其有界解具有一致的时间 Hölder 模与联合一致连续性。周期 $k$-广义 Korteweg–de Vries 方程在 $s >= 1/2 - 1/k$ 时有无条件局部适定性；无粘 Burgers 方程的预破裂经典解由特征线给出，梯度在破裂时刻发散，盒型初值的稀疏波—激波解满足精确的 Rankine–Hugoniot 关系、Lax 熵条件与质量守恒；周期盒上的散度定理、Green 恒等式与涡量—拟涡能恒等式则给出相应的能量恒等式与对流项的斜对称性。
