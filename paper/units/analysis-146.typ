== 函数空间

#definition[几乎自守与几乎周期函数][设 $E$ 为复 Banach 空间。连续函数 $f : bb(R) -> E$ 称为几乎自守的，若对每个实数列 $(s_n)$ 存在严格递增的子列 $(s_(phi(n)))$ 与函数 $tilde(f)$，使 $f(t + s_(phi(n))) -> tilde(f)(t)$ 且 $tilde(f)(t - s_(phi(n))) -> f(t)$ 对每个 $t in bb(R)$ 成立。若这两个极限在每个紧集上一致，则称 $f$ 为紧几乎自守的；若在整个 $bb(R)$ 上一致，则称 $f$ 为 Bochner 几乎周期的。整数序列的逐点版本与一致版本分别给出离散几乎自守序列与离散几乎周期序列。]

#theorem[几乎自守函数的性质][几乎自守函数的值域有界且相对紧；紧几乎自守函数恰为一致连续的几乎自守函数。几乎自守函数、Bochner 几乎周期函数及其离散版本对逐点加法、取负、数乘封闭，值域在赋范环中时还对逐点乘法封闭；这些类在有界连续函数空间中构成闭子空间，故当 $E$ 完备时为 Banach 空间。]

#proof[有界性由逐点极限与范数的下半连续性得到，相对紧性则由两向极限推出；紧几乎自守的刻画在于把逐点收敛加强为紧集上的一致收敛。]

设 $E$ 为有限维实内积空间并赋 Lebesgue 测度，$F$ 为复 Banach 空间。固定原点的光滑径向截断函数及其非齐次 Littlewood–Paley 分解，非齐次 Besov 空间 $B_(p,q)^s (E; F)$ 由加权二进块序列的 $ell^q(L^p)$ 范数定义。在区域对 $(D, D_1)$ 上，以差商 $norm(xi)^(-alpha) norm(Delta_xi g)_(L^q(D))$ 对容许平移步长取上确界，得到物理空间的差商 Besov 空间 $B_q^(alpha, infinity)(D; D_1; F)$，它同样是完备的。

#theorem[Besov 空间的基本性质][遗忘映射 $B_(p,q)^s(E; F) -> cal(S)'(E, F)$ 是单射连续线性映射；低通截断 $S_N u = sum_(k < N) Delta_k u$ 的范数关于 $N$ 一致有界，且当 $q < infinity$ 时 $S_N u -> u$，从而当 $p < infinity$ 且 $q < infinity$ 时 Schwartz 函数在 $B_(p,q)^s(E; F)$ 中稠密。Bessel 位势 $J^t$ 使光滑度平移：$J^t u in B_(p,q)^(s-t)$ 当且仅当 $u in B_(p,q)^s$；方向导数是 $B_(p,q)^s -> B_(p,q)^(s-1)$ 的连续线性算子，Laplacian 降低两阶。进一步，$u in B_(p,q)^(s+1)$ 当且仅当 $u in B_(p,q)^s$ 且对每个方向 $m in E$ 有 $partial_m u in B_(p,q)^s$，只需沿一组标准正交基验证，并有双向范数等价。若 $F$ 为复 Hilbert 空间，则 $B_(2,2)^s(E; F)$ 与 Bessel 位势空间 $H^s(E, F)$ 等距同构；临界嵌入 $B_(p,1)^(n(1/p - 1/r)) arrow.r.hook L^r$ 对 $1 <= p <= r <= infinity$ 成立且为单射。]

#proof[一致有界性与稠密性来自二进环上的 Bernstein 型估计，导数刻画则由 Bernstein 与逆 Bernstein 不等式得到；$p = q = 2$ 的情形是 Plancherel 定理的直接推论。]

设 $F$ 为实赋范空间。$C^k([a,b], F)$ 是闭区间上 $k$ 次连续可微函数的空间，范数取各阶区间导数一致范数之和。jet 映射 $u |-> (D^j u)_(0 <= j <= k)$ 是到乘积 $product_(j=0)^k C([a,b], F)$ 的线性等距嵌入，且像为闭集，故 $F$ 完备时该空间完备；限制到子区间是范数不增的连续线性映射。实值情形下该空间带逐点序成为序 Banach 空间，常数 $1$ 是序单位，而当 $k >= 1$ 时正锥不正规。周期 $C^1$ 空间 $C_T^1(bb(R), E)$ 赋范数 $norm(u) + norm(u')$，有类似的紧性判据：若 $E$ 完备且闭有界集紧，则有界且导数族等度连续的集合相对紧。

对实赋范空间 $E, F$ 上的映射 $f$，对称二阶差分 $Delta_h^2 f(x) = f(x+h) + f(x-h) - 2 f(x)$ 给出 Zygmund 类的定义：连续且满足 $norm(Delta_h^2 f(x)) <= M norm(h)$ 的映射构成齐次 Zygmund 类，再要求有界则得 Zygmund 类 $Lambda_*$。实直线上，小 Zygmund 类与强小 Zygmund 类重合，有界 Zygmund 函数满足 $abs(f(x+h) - f(x)) <= 4 abs(h) (1 + op("log")(1/abs(h))) (B + M)$，并属于每个指数 $alpha < 1$ 的 Hölder 类；任何 Lipschitz 映射属于齐次 Zygmund 类，欧氏空间上该类由球上的仿射逼近刻画。例如绝对值函数属于 $Lambda_*$ 而不属于小 Zygmund 类，恒等函数与正弦函数属于小 Zygmund 类，二次函数不属于 $Lambda_*$。

设 $E$ 为 $n$ 维实赋范空间并赋平移不变 Haar 测度 $mu$。对 $1 <= r < n$ 记临界指数 $r^* = n r / (n - r)$。

#theorem[全空间 Gagliardo–Nirenberg 插值不等式][设 $u : E -> F$ 为 $C^1$ 映射，$u in L^q(mu)$ 且 $D u in L^r(mu)$，其中 $0 < q <= p <= r^*$。则 $norm(u)_(L^p) <= C norm(D u)_(L^r)^theta norm(u)_(L^q)^(1 - theta)$，其中 $theta$ 由 $1/p = (1 - theta)/q + theta / r^*$ 确定。$r = 2$ 时该结论对一切维数 $n >= 1$ 成立。]

#proof[在 $r < n$ 的情形，用光滑径向截断把紧支情形的不等式推广到全空间，截断带来的误差由 $u in L^q$ 吸收；$n = 1$ 的情形由微积分基本定理与 Cauchy–Schwarz 不等式得到，$n = 2$ 的情形由 $L^1$ 型 Sobolev 嵌入作用于 $norm(u)$ 的幂并自举得到。]

齐次 $L^2$ Sobolev 空间 $dot(H)^s(E, F)$ 以频率权 $(2 pi norm(xi))^s$ 定义，它满足插值不等式 $norm(f)^2 <= norm(f)_(dot(H)^(-s)) norm(f)_(dot(H)^s)$，并在 $s >= 0$ 时与 $L^2$ 交 $H^s$ 等价。单位环面上，混合光滑度 Sobolev 空间 $H_"mix"^s(bb(T)^d)$ 以权 $product_i (1 + k_i^2)^s$ 定义，它与周期混合 Besov 空间 $S_(2,2)^s B$ 范数等价；当 $s > 1/2$ 时它连续嵌入 $C(bb(T)^d)$。其上的二阶差商有 $L^2$ 衰减估计，二进双曲块的 $L_q$ 范数由 $L_p$ 范数控制（$1 < p < q < infinity$），而嵌入算子的 Gelfand 数具有已知的渐近阶。
