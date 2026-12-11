== 伪微分算子的 Sobolev 演算与双曲系统能量估计

设 $V$、$W$ 为复 Hilbert 空间，$n$ 为空间维数。记 $H^s(bb(R)^n, V)$ 为 $V$ 值 Bessel 位势空间，当 $s >= t$ 时以 $I_(s,t): H^s -> H^t$ 表示典范嵌入。符号称为具有紧空间支集，若其空间变量的支集紧。对这样的 $m$ 阶符号 $a$，Sobolev 量子化给出有界算子 $op("Op")_s(a): H^s -> H^(s-m)$。阶数由 $m$ 提高到 $m' >= m$ 时，量子化与嵌入 $I_(s-m, s-m')$ 交换；对源空间嵌入 $s_0 <= s_1$ 亦有相应的自然性。Schwartz 函数 $chi$ 的乘法算子对应于零阶符号 $(x, xi) |-> chi(x) op("id")_V$。

#theorem[量子化的复合与伴随][设 $a$、$b$ 分别为 $m'$ 阶与 $m$ 阶紧空间支集符号且 $V = W$，则 $op("Op")_(s-m)(a) dot.o op("Op")_s(b) = op("Op")_s(a \# b)$，其中 $a \# b$ 为 Kohn–Nirenberg 复合符号。在 $H^0$ 上，$op("Op")_0(a)$ 的 Hilbert 伴随等于形式伴随符号 $a^*$ 的 Calderón–Vaillancourt 量子化；若 $a^*$ 亦有紧空间支集，则该伴随即 $op("Op")_0(a^*)$。]

#proof[复合公式由象征演算的渐近展开与嵌入的函子性得到。伴随恒等式先在 Schwartz 函数上对 $L^2$ 内积分部，再用 $H^0$ 上 Calderón–Vaillancourt 延拓的唯一性推广到整个空间。]

光滑化符号的量子化具有紧性：若 $r$ 为具有紧空间支集的光滑化符号且 $W$ 有限维，则 $I_(s-m,t) dot.o op("Op")_s(r): H^s -> H^t$ 为紧算子。另一方面，当 $n > 0$ 且 $V$ 非平凡时，不存在同时全局椭圆且具有全局紧空间支集的经典符号，因为紧支集之外椭圆性不可能成立。

椭圆经典符号可以局部化。设 $chi$ 为紧支集 Schwartz 函数，$a_("loc")$ 为具有紧空间支集的 $m$ 阶经典符号，并在 $chi$ 的支集邻域上与椭圆符号 $a$ 一致。

#theorem[局部化椭圆估计][对任意 $t <= s$，存在常数 $C >= 0$，使对一切 $u in H^s$ 有 $norm(chi u)_(H^s) <= C lr(( norm(op("Op")_s(a_("loc")) u)_(H^(s-m)) + norm(I_(s,t) u)_(H^s) ))$。特别地，若 $s_0 <= s_1$，$f in H^(s_1-m)$ 且 $op("Op")_(s_0)(a_("loc")) u = I_(s_1-m, s_0-m) f$，则 $chi u in H^(s_1)$。]

#proof[在 $chi$ 的支集附近构造 $a_("loc")$ 的局部左参数模，它与 $op("Op")(a_("loc"))$ 的复合为光滑化余项；将余项的 $H^t$ 范数并入低阶项即得估计，正则性提升为其直接推论。]

Littlewood–Paley 分解给出温和乘积估计：在 Schwartz 函数类上（$r > 0$），以及在 $dim E < 2 r$ 时的 $H^r$ 上，乘积的 $H^r$ 范数由一个因子的 $H^r$ 范数与另一个因子的 $L^infinity$ 范数之积控制。对一致 Hörmander 符号，局部化形式伴随的振荡积分可写成平移截断切片 $theta |-> hat(phi(z) a(z+c, xi - s theta))(theta)$ 的 Fourier 变换在 $c-x$ 处的值；该切片关于 $theta$ 光滑，其各阶坐标导数关于 $theta$ 一致快速衰减。

#theorem[一致符号的定量估计][设 $a$ 为 $m$ 阶一致符号。则其形式伴随符号与伴随余项的各阶一致半范数由 $a$ 的有限多个一致半范数控制，常数与所需导数阶仅依赖于 $n$、$m$ 与余项阶数。特别地，对零阶一致符号，存在仅依赖于 $n$ 与 $V$ 的常数 $C$ 和导数阶 $K$，使 $op("Op")(a)$ 在 $H^0$ 上的算子范数由 $a$ 的至多 $K$ 阶一致半范数控制。对实值标量一阶一致符号，相应的 $L^2$ 斜自伴能量估计成立。]

#proof[把切片的一致快速衰减估计代入振荡积分，逐项估计一致半范数；算子范数界由 Calderón–Vaillancourt 论证给出，实值情形则对 $L^2$ 内积分部。]

Friedrichs 磨光算子 $J_epsilon$ 的象征 $(epsilon^2 norm((2 pi)^(-1) xi)^2 + 1)^(-1)$ 是空间常数的零阶一致符号，其一致半范数在 $epsilon in [0,1]$ 上一致有界，且与 Bessel 位移可交换。对一阶一致标量符号 $a$，换位子 $lr([ J_epsilon, op("Op")(a) ])$ 是零阶一致符号的量子化，因而在 $H^0$ 上一致有界；若 $a$ 构成连续族且其量子化按算子范数连续，则当 $epsilon -> 0$ 时换位子强收敛于零。更一般地，Bessel 位势共轭 $Lambda^(r_1) op("Op")(a) Lambda^(-r_2)$ 由阶数 $r_1 + m - r_2$ 的一致复合符号表示，由此得到 $H^s -> H^(s-m)$ 的定量算子范数界以及时间依赖符号族的算子范数连续性。

#theorem[Weyl 量子化的精确恒等式][记 $W_(1/2)(u,v)$ 为 Weyl–Wigner 分布，$D_j = (2 pi upright(i))^(-1) partial_(x_j)$。则 $W_(1/2)(D_j u, v)(z) = zeta_j W_(1/2)(u,v)(z) + (4 pi upright(i))^(-1) partial_(x_j) W_(1/2)(u,v)(z)$。若 $M_phi$ 为 Schwartz Fourier 乘子，则 $W_(1/2)(M_phi u, M_phi v)(x, zeta) = integral W_phi(w, zeta) W_(1/2)(u,v)(x-w, zeta) dif w$，其中 $W_phi$ 是与 $phi$ 相关的空间 Wigner 核；相应地，以符号 $a$ 定义的 Weyl 二次型满足 $Q_a(M_phi u, M_phi v) = Q_(a *_phi)(u,v)$，其中 $a *_phi$ 是 $a$ 与 $W_phi$ 的空间卷积。]

#proof[第一条恒等式由 Wigner 分布中关于 $t_j$ 的分部积分得到。卷积公式在频率侧把 $M_phi u$ 的 Fourier 变换代入 Wigner 分布的频率表示并作变量替换；对 $W_phi$ 的积分恒等式给出二次型公式。]

最后考虑 $[0,T] times bb(R)^n$ 上的一阶对角实伪微分双曲组
$ - upright(i) partial_t U_j = op("Op")(a_j(t)) U_j + sum_k op("Op")(b_(j k)(t)) U_k + G_j(t) $，初值 $U(0) = U_0$，其中 $a_j$ 为取值于实值一阶一致符号类的连续族，$b_(j k)$ 为零阶一致符号的连续族。

#theorem[对角双曲组的适定性][在上述假设下，对任意 $U_0 in H^0$ 与连续源项 $G$，初值问题在 $H^0$ 中有唯一解，且解对初值与源项连续依赖。]

#proof[先用 Friedrichs 磨光把系统化为 $H^2$ 中的常微分方程组，由一致能量估计得到解的先验界；再由磨光换位子的一致有界性与强收敛取极限。唯一性由同一能量估计应用于两个解之差得到。]
