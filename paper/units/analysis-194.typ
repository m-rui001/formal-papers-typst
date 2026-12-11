== Lipschitz 自由空间与三维 Maxwell 方程的正则性

设 $(M, o)$ 为赋点伪度量空间，$X$ 为实赋范空间。记 $op("Lip")_0(M, X)$ 为在基点处取零值的 Lipschitz 映射 $f : M -> X$ 所成的空间，范数取最优 Lipschitz 常数。求值 $f mapsto f(x)$ 是连续线性的，其算子范数等于 $d(x, o)$；当 $X$ 完备时该空间也完备。

#definition[Lipschitz 自由空间][对 $x in M$，令 $delta(x)$ 为 $op("Lip")_0(M, bb(R))$ 上的求值泛函。$cal(F)(M)$ 是 $lr(\{ delta(x) | x in M \})$ 的线性张成在强对偶空间中的范数闭包。]

映射 $x mapsto delta(x)$ 是等距的，且 $delta(o) = 0$。对 $p != q$ 令 $m(p, q) = (delta(p) - delta(q)) / d(p, q)$，称为基本分子；在度量空间中 $norm(m(p, q)) = 1$，而 $cal(F)(M)$ 的闭单位球等于基本分子与零元之集的凸包的范数闭包。更换基点只给出一个线性等距同构，含基点的子集诱导线性等距嵌入 $cal(F)(s) arrow.r.hook cal(F)(M)$。等距群作用在 $cal(F)(M)$ 与 $op("Lip")_0(M, X)$ 上诱导满射线性等距，二者由对偶对应相互缠绕，并把 $delta$-几乎不变性翻译成 $norm(g dot f - f) <= delta$。

#theorem[泛线性化][设 $X$ 为实 Banach 空间。每个 $f in op("Lip")_0(M, X)$ 唯一地延拓为连续线性算子 $T_f : cal(F)(M) -> X$，满足 $T_f(delta(x)) = f(x)$ 且 $norm(T_f) = norm(f)$。因此 $f mapsto T_f$ 给出线性等距同构 $op("Lip")_0(M, X) tilde.eq cal(L)(cal(F)(M), X)$，特别地 $cal(F)(M)^*$ 线性等距同构于 $op("Lip")_0(M, bb(R))$。]

#proof[先在 Dirac 泛函的有限线性组合上定义 $T_f$，由 $norm(f(x) - f(y)) <= norm(f) d(x, y)$ 得到范数不超过 $norm(f)$ 的算子，再用稠密性延拓；反向不等式由在 Dirac 泛函上取值得到。]

称 $f : M -> X$ 为 Lipschitz 紧的，如果差商集合 $lr(\{ (f(x) - f(y)) / d(x, y) | x != y \})$ 的闭包在 $X$ 中紧。该性质对平移、限制到子集、与连续线性算子复合及逐点加法封闭。

#theorem[Lipschitz 紧映射的线性化][设 $X$ 为实 Banach 空间。$f in op("Lip")_0(M, X)$ 是 Lipschitz 紧的，当且仅当 $T_f : cal(F)(M) -> X$ 是紧算子。]

#proof[差商集合正是 $T_f$ 在基本分子上的像，而闭单位球是这些分子的凸包的闭包，故像集的相对紧性在两边相互传递。]

例如离散度量空间 $bb(N)$ 上把 $n + 1$ 送到 $e_(n+1)$ 的映射是 $1$-Lipschitz 的，却不是 Lipschitz 紧的，因为其差商含有 $1$-分离序列。

#theorem[长度空间与 Daugavet 性质][若 $M$ 为度量长度空间，则对任意基点，$cal(F)(M)$ 具有 Daugavet 性质。]

#proof[长度空间中任意两点都可用折线以任意小的误差逼近，据此可在单位球的任一切片中把范数推到二。]

与之相关，性质 $(Z)$ 要求对相异的 $x, y$ 与 $epsilon > 0$ 存在异于二者的 $z$ 使 $d(x, z) + d(z, y) <= d(x, y) + epsilon min(d(x, z), d(z, y))$。长度空间满足 $(Z)$，完备度量空间满足 $(Z)$ 则为长度空间；若 $cal(F)(M)$ 具有局部直径二性质，则 $M$ 满足 $(Z)$。反之，非平凡可分度量空间的自由空间既无可达的局部直径二性质，也无完美 Daugavet 性质。

在三维 Maxwell 方程一侧，$bb(R)^3$ 复化为 $bb(C)^3$，其上按经典方式定义叉积、梯度、散度与旋度，并满足 $nabla times (nabla psi) = 0$ 与 $op("div")(nabla times Phi) = 0$。多重指标弱导数由对 $C_c^infinity(Omega)$ 检验函数的分部积分定义，几乎处处唯一且与经典导数一致；由此得到弱旋度 $nabla times u = w$、带权弱散度 $op("div")(epsilon u) = g$ 以及 $H^m(Omega)$ 的 Sobolev 喷流范数。相应的旋度图与散度图在 $L^2$ 乘积空间中闭，因而是 Hilbert 空间。

区域边界由局部图卡描述：一致 $C^(k, gamma)$ 边界必为一致 Lipschitz 边界，开球是有界 Lipschitz 区域，其边界曲面测度是限制在 $partial Omega$ 上的二维 Hausdorff 测度。Gauss–Green 定理在球上由极坐标得到，在有界 $C^2$ 区域上由外法向的整体 $C^1$ 延拓得到，且此时曲面测度与外法向由区域唯一确定。分布意义下的切向迹 $u times nu$ 与带权法向迹由对光滑检验场的 Gauss–Green 公式定义；$upright("H")_0(op("curl"), Omega)$ 中的场具有零切向迹，其弱旋度具有零散度与零法向迹。边界 Slobodeckij 空间 $H^s(partial Omega)$ 由差商半范数定义，$upright("H")^(3/2)(partial Omega)$ 由到区域内的连续 $H^2$ 提升的商范数定义。

#theorem[旋度–带权散度图空间上的紧性][设 $Omega subset bb(R)^3$ 有界，$epsilon in L^infinity(Omega)$ 为实值函数。则由满足 $nabla times u = w$、$op("div")(epsilon u) = g$ 且具有齐次切向边界条件的 $(u, w, g)$ 构成的闭 Hilbert 图空间 $upright("X")_N(Omega, epsilon)$，其场投影 $(u, w, g) mapsto u$ 是紧算子。]

当 $epsilon$ 恒为零或区域无界（如上半空间）时，该投影不再紧。界面腔体、分片常数材料参数与局部界面分割给出分片 $C^(0,1)$ 的矩阵场；Lipschitz 函数的 Rademacher 弱导数给出乘子 Leibniz 法则与 $upright("H")^1$ 上的矩阵乘子界。

#theorem[有界凸区域上的全局 $H^2$ 提升][设 $Omega subset bb(R)^3$ 为有界开凸集，$kappa > 0$。则存在只依赖于 $Omega$ 与 $kappa$ 的常数 $C$，使得 $-op("div")(kappa nabla u) = f$ 的每个弱解 $u in H_0^1(Omega)$ 属于 $H^2(Omega)$，且其 $H^2$ 范数被 $norm(f)_(L^2(Omega)) + norm(u)_(L^2(Omega))$ 的 $C$ 倍控制。]

#proof[先对光滑严格凸的子水平集建立 Bochner–Reilly 型不等式，再用 Minkowski 规范的光滑化构造有界开凸区域的单调内竭，取极限并控制常数。]

对一致 $C^(1,1)$ 区域，同样的结论由图卡拉回系数与半空间上的定量估计得到；边界消失的 $W^(2,2)$ 函数可由 $C^3$ 且属于 $H_0^1$ 的函数按 $W^(2,2)$ 范数逼近。
