== 一维有界变差函数的选取、分解与振荡积分

设 $(X, d)$ 为度量空间，$a <= b$ 为实数。对 $f : [a,b] -> X$，其总变差定义为
$ V(f; [a,b]) = sup sum_(i=1)^n d(f(t_i), f(t_(i-1))) $，
上确界取遍 $[a,b]$ 的一切分割 $a = t_0 <= t_1 <= dots <= t_n = b$；当 $V(f; [a,b]) < infinity$ 时，称 $f$ 在 $[a,b]$ 上有界变差。记 $cal(K)(X)$ 为 $X$ 中非空紧子集按 Hausdorff 距离 $d_H$ 构成的度量空间。

#definition[紧值集值映射的有界变差][
设 $F : [a,b] -> cal(K)(X)$。若 $F$ 作为 $cal(K)(X)$ 值映射满足
$ sup sum_(i=1)^n d_H(F(t_i), F(t_(i-1))) < infinity $，
则称 $F$ 为 $[a,b]$ 上的有界变差紧值集值映射。
]

#theorem[Belov–Chistyakov 正则选取定理][
设 $F$ 为 $[a,b]$ 上的有界变差紧值集值映射，$t_0 in [a,b]$，$x_0 in F(t_0)$。则存在 $f : [a,b] -> X$，使 $f(t) in F(t)$ 对一切 $t in [a,b]$ 成立，$f(t_0) = x_0$，且 $f$ 在 $[a,b]$ 上有界变差，其总变差由 $F$ 的总变差控制。
]

#proof[
在 $[a,b]$ 的加密分割上逐段选取：每一步在 $F$ 的纤维中取与前一取值距离不超过相应 Hausdorff 距离的元素，紧性保证这样的元素存在；所得折线选取的总变差由 $F$ 的变差控制，再取极限即得所需选取。
]

若 $F$ 是 $K$-Lipschitz 的，则可取到 $K$-Lipschitz 选取；若 $F$ 既连续又有界变差，则可取到连续的有界变差选取。单点值映射的选取唯一，且其总变差与 $F$ 的总变差相同。纤维的紧性不可省略：在 $[0,1]$ 上令 $F(0) = [0,1]$，$F(t) = (0,1]$（$t > 0$），则纤维间的 Hausdorff 距离一致有界，却不存在有界变差的选取。

#lemma[Du Bois–Reymond 振荡估计][
设 $g$ 在 $[a,b]$ 上有界变差，$h$ 在 $[a,b]$ 上区间可积，且对一切 $a <= u <= v <= b$ 有
$ abs(integral_u^v h(x) dif x) <= K $。则
$ abs(integral_a^b g(x) h(x) dif x) <= K (abs(g(a)) + V(g; [a,b])) $。
]

#proof[
取 $g$ 的 Jordan 分解并作 Abel 分部求和，把积分化为关于原函数 $H(x) = integral_a^x h$ 的积分；$H$ 在任意子区间上的增量被 $K$ 控制，逐项估计后对分割取极限即得所述界。
]

取 $h(x) = cos(omega x)$（$omega != 0$）得
$ abs(integral_a^b g(x) cos(omega x) dif x) <= (abs(g(a)) + V(g; [a,b])) (2 / abs(omega)) $；
若 $g$ 绝对连续且 $g'$ 在 $(a,b)$ 上有界变差，则分部积分给出 $O(abs(omega)^(-1)) + O(abs(omega)^(-2))$ 的界。仅有界性不足以保证衰减，因为 $integral_0^(2 pi) cos^2(n x) dif x = pi$ 对一切 $n >= 1$ 成立。

另一类变差估计来自符号分解。设 $f$ 在 $[a,b]$ 上连续且 $abs(f) <= M$，在 $(a,b)$ 上可微，$f'(t) = w(t) P(t)$，其中 $w >= 0$，$P$ 为次数不超过 $d$ 的实多项式，则
$ integral_a^b abs(f'(t)) dif t <= 2 (d + 1) M $，
从而 $V(f; [a,b]) <= 2 (d+1) M$；在 $[a, infinity)$ 与 $bb(R)$ 上的对应结论同样成立。常数是最优的：$f(t) = 4 t^3 - 3 t$ 在 $[-1,1]$ 上取到等号。

#theorem[有界 Lipschitz 区域上 BV 函数的嵌入与紧性][
设 $Omega subset.eq bb(R) times E$ 为 $n$ 维有界 Lipschitz 区域，$E$ 为有限维实内积空间。若 $1 / p + 1 / n = 1$，则包含
$ "BV"(Omega) arrow.r.hook L^p(Omega) $
为连续线性映射，而包含 $"BV"(Omega) arrow.r.hook L^1(Omega)$ 为紧算子；更一般地，对满足 $1 <= q < infinity$ 与 $1 < 1 / q + 1 / n$ 的 $q$，包含 $"BV"(Omega) arrow.r.hook L^q(Omega)$ 是紧的。
]

#proof[
先用 $"W"^(1,1)(Omega)$ 中的函数在 $L^1$ 中严格逼近 BV 函数，并使弱梯度的 $L^1$ 范数收敛到总变差；Lipschitz 区域的边界为零测集，故零延拓保持所需的可积性，随后套用 Sobolev 嵌入与 Rellich–Kondrachov 紧性。
]

在有界连通的 Lipschitz 区域上还有 Poincaré–Wirtinger 型估计：对任一正测度子集 $S subset.eq Omega$，存在 $C >= 0$ 使
$ integral_Omega abs(u(x) - frac(1, mu(S)) integral_S u(y) dif y) dif x <= C abs(D u)(Omega) $；
并且 $abs(D u)(Omega) = 0$ 当且仅当 $u$ 几乎处处为常数。BV 空间在等距坐标变换下等距同构。

#theorem[截断变差测度的余面积分解][
设 $Omega$ 为有限维实内积空间 $E$ 中的开集，$u$ 在 $Omega$ 上局部可积且变差测度局部有限。对每个 $t in bb(R)$ 与可测集 $s subset.eq Omega$，
$ abs(D max(u,t))(s) = integral_(xi > t) abs(D 1_(u > xi))(s) dif xi $，
且作为测度有 $abs(D max(u,t)) + abs(D min(u,t)) = abs(D u)$。若 $t_1 <= t_2$，则
$ abs(D max(min(u,t_2), t_1)) + abs(D max(u,t_2)) = abs(D max(u,t_1)) $。
]

#proof[
由余面积公式把变差测度写成水平集指示函数的变差测度的叠加；截断只截去相应的水平集，故上、下截断的贡献恰好互补，对能带截断再作差即得所述恒等式。
]

截断后的变差测度关于阈值 $t$ 反单调，其绝对连续部分与奇异部分满足相应的可加性，Radon–Nikodym 导数亦然。Stampacchia 定理断言：$u$ 的绝对连续导数密度在水平集 $lr(\{ u = t \})$ 上几乎处处为零。约化边界总是包含于本质边界，且密度为 $1$ 的点不属于任何与之不交集合的约化边界。

#theorem[一维 BV 函数的精细结构与三部分分解][
设 $a < b$，$u in "BV"(a,b)$。则 $u$ 有右连续的有界变差代表元，其一侧近似极限在每点存在；记 $[u](x) = u(x+) - u(x-)$。符号导数测度 $D u = sigma_u abs(D u)$ 的原子恰为跳跃，即 $(D u)(lr(\{x\})) = [u](x)$；跳跃集 $J_u$ 至多可数且 $sum_(x in J_u) abs([u](x)) < infinity$。进一步，右连续代表元可写成
$ u = u_a + u_j + u_c $，
其中 $u_a$ 绝对连续，$u_j$ 为纯跳跃函数，$u_c$ 为连续的奇异部分。
]

#proof[
一维时变差测度的原子与近似跳跃一一对应，其 Lebesgue 分解给出绝对连续部分与连续奇异部分；按跳跃集累计跳跃所得的级数因跳跃绝对值可和而收敛，由此得到纯跳跃部分。
]

例如在 $(0,1)$ 上 $u(x) = x + 1_([1/2, infinity))(x) + C(x)$（$C$ 为 Cantor 函数）同时具有非零的绝对连续部分、跳跃部分与奇异连续部分。又如 $w(x) = 1_((0,1))(x) (x+1)$ 的总变差为 $4$，其绝对连续部分质量为 $1$、奇异部分质量为 $3$；在 $t=1$ 处作下截断后绝对连续部分不变而奇异部分降为 $1$。

周期化与网格平均值亦属此类变差论证。若 $psi$ 连续且紧支，$eta > 0$，则
$ integral_(bb(R)) psi(x) dif x = integral_0^eta sum_(k in bb(Z)) psi(x + k eta) dif x $，
并且存在 $x_0 in [0, eta]$ 使 $integral_(bb(R)) psi = eta sum_(k in bb(Z)) psi(x_0 + k eta)$。Braides 的测度论上确界引理则把开区间上由单调超可加函数给出的积分控制推广到任意开集。

平面情形：若 $Omega subset.eq bb(R)^2$ 为面积与周长均有限的开连通集，则 $Omega$ 有界且 $2 "diam"(Omega) <= P(Omega)$，而其凸包内部的周长不超过 $P(Omega)$。一维时，测度有限且为正的开集周长至少为 $2$，其约化边界至少含两点。
