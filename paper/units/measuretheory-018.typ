== 树状极大算子、弱收敛与 Vitali 型定理

#definition[树状族与树极大算子][设 $(X, mu)$ 为测度空间。树状族 $cal(T)$ 是一列可数可测分割 $cal(T)_m$（$m in bb(N)$）：每层由测度为正的可测集构成，其并为 $X$，且第 $m+1$ 层的每个集合包含于第 $m$ 层的某个集合。记 $I_m(x)$ 为第 $m$ 层中唯一含 $x$ 的集合。对非负可测函数 $f$ 令
$ cal(M)_(cal(T)) f(x) = sup_(m in bb(N)) frac(1, mu(I_m(x))) integral_(I_m(x)) f dif mu $,
对实值函数 $phi$ 令 $cal(M)_(cal(T)) phi(x) = cal(M)_(cal(T)) abs(phi)(x)$。]

树极大算子是可测的，并等于所有含 $x$ 的树立方体上平均值的上确界。

#theorem[Melas 的 Bellman 不等式][设 $(X, mu)$ 为概率空间，$1 < p < infinity$，$beta > 0$。对一切非负可测函数 $f$，树极大算子满足尖锐的 $(p, beta)$ 型 Bellman 不等式：$cal(M)_(cal(T)) f$ 的 $p$ 次幂的积分被 $f^p$ 与 $cal(M)_(cal(T)) f$ 的 $beta$ 次幂之积的积分控制，常数最佳；该不等式还可局部化到任意超水平集 $lr(\{ x | t < cal(M)_(cal(T)) f(x) \})$ 上。]

#proof[给定高度 $t$，Calderón–Zygmund 停止立方体两两不交，其并恰为超水平集。在每个停止立方体上把 $f$ 换成它在祖先立方体上的平均值，问题化为对树结构的归纳，再由停止条件得到所需的积分估计；同一分解还给出局部化的弱 $(1,1)$ 型不等式。]

取 $beta = 1/(p-1)$ 即得 Doob–Hardy 型的 $L^p$ 极大不等式，从而 $cal(M)_(cal(T))$ 是强 $(p,p)$ 型算子：$phi in L^p(mu)$ 蕴含 $cal(M)_(cal(T)) phi in L^p(mu)$。在 $(0,1]$ 的标准二进区间树上，于 $(0,1/2]$ 取 $2$、于 $(1/2,1]$ 取 $1$ 的阶梯函数 $phi$ 满足 $integral phi^2 dif x = 5/2 < 25/8 = integral (cal(M)_(cal(T)) phi)^2 dif x$，而且该算子不存在强 $(1,1)$ 型界。另一方向，对取值于 Banach 空间 $E$ 的连续函数，等距网格的黎曼和 $frac(b-a, n) sum_(k=0)^(n-1) f(a + k(b-a)/n)$ 收敛到 Bochner 积分 $integral_a^b f(x) dif x$，左端点与右端点取样是它的特例。

在紧区间 $[a,b]$ 上，称 $u_k$ 弱收敛于 $f$，若二者都可积且对一切 $g in L^infinity([a,b])$ 有 $integral_a^b u_k g dif x -> integral_a^b f g dif x$；借助等距对偶 $L^infinity tilde.eq (L^1)^*$，这与 $L^1([a,b])$ 作为 Banach 空间的弱收敛一致。对 $s subset bb(R)$，局部弱收敛要求在每个含于 $s$ 的紧区间上成立。一致可积性可由连续模 $omega(s,t) = sqrt(sup_k integral_s^t abs(u_k) dif x)$ 刻画，它随 $abs(t-s) -> 0$ 一致趋于零。

#theorem[序列 Dunford–Pettis 紧性][$[a,b]$ 上的一致可积序列必有子列在 $L^1([a,b])$ 中弱收敛；若序列在每个 $[0,T]$（$T > 0$）上一致可积，则有对角子列在 $L^1_"loc"([0, infinity))$ 中弱收敛。]

#proof[一致可积性给出弱拓扑下的相对紧性，对可数个紧区间取对角线即得。]

若非负权 $w_k$ 在 $L^1([a,b])$ 中弱收敛于 $w^*$，则对非负可测的 $f_k$ 有 $integral_a^b w^* liminf_k f_k dif x <= liminf_k integral_a^b w_k f_k dif x$。二次型版本断言，若 $a_k > 0$ 几乎处处，$a_k^(-1) arrow.r.squiggly (a^*)^(-1)$ 且 $v_k arrow.r.squiggly A$，则 $integral_a^b a^* A^2 dif x$ 不超过 $integral_a^b a_k v_k^2 dif x$ 的下极限。常值序列总是弱收敛于自身，而 $u_k = k$ 不弱收敛于任何函数。

#definition[Gelfand 空间 $L^q_(w^*)$][设 $X$ 为赋范空间，$1 <= q <= infinity$。对 $f : (a,b) -> X^*$，若非负函数 $g in L^q(a,b)$ 满足对几乎处处的 $t$ 与一切 $x in X$ 有 $abs(f(t)(x)) <= g(t) norm(x)$，则称 $g$ 为 $f$ 的标量 $L^q$ 优函数。令
$ norm(f)_(q, w^*) = inf_(g in cal(G)) norm(g)_q $,
其中 $cal(G)$ 为 $f$ 的标量 $L^q$ 优函数全体，无优函数时取 $infinity$；$L^q_(w^*)(a,b;X^*)$ 由弱星意义下逐点可积且具有标量 $L^q$ 优函数的 $f$ 组成。]

弱星几乎处处相等是指对每个 $x in X$，两个标量配对函数几乎处处相等；它是等价关系，在可分空间 $X$ 上与真正的几乎处处相等一致，并可沿强可测曲线取值。相应的集合 Gelfand 积分在弱星几乎处处相等下不变，满足对偶范数估计与相邻开区间上的可加性，并在 Bochner 可积时与 Bochner 积分相同。Bochner 空间 $L^q(a,b;X^*)$ 等距嵌入 $L^q_(w^*)(a,b;X^*)$。对 $X = bb(R)$，$t |-> t dot upright("id")$ 属于每个 $L^q_(w^*)(0,1)$，而 $t |-> t^(-1/2) dot upright("id")$ 属于 $L^1_(w^*)(0,1)$ 但不属于 $L^infinity_(w^*)(0,1)$。

#theorem[期望泛函的弱上半连续性][设 $X$ 为紧伪度量空间，其开集均可测，$u : X -> bb(R)$ 上半连续且有下界。则映射 $mu |-> integral_X u dif mu$ 在概率测度空间的弱拓扑上上半连续。]

#proof[有下界的上半连续函数对任意 Borel 概率测度都可积；把 $u$ 写成连续函数递减列的极限，再用弱收敛对连续函数成立以及单调收敛定理。]

对偶地，有上界的下连续函数的期望泛函下半连续，故连续函数的期望泛函弱连续。$[0,1]$ 上的示性函数 $upright(1)_(lr(\{0\}))$ 说明不能改成连续：$delta_(1/(n+2))$ 弱收敛于 $delta_0$ 时，其期望由 $0$ 跳到 $1$。Dirac 映射 $x |-> delta_x$ 在可分度量空间中，更一般地在遗传 Lindelöf 的完全正则 $T_2$ 型 Borel 空间中，是闭拓扑嵌入；度量空间紧当且仅当其概率测度空间在弱拓扑下紧。对闭集 $H$，支撑在 $H$ 上的概率测度构成弱拓扑中的闭集，并与 $H$ 上的概率测度空间可测同构，且保持积分。

#theorem[滤子广义 Vitali 收敛][设 $(X,mu)$ 为有限测度空间，$1 <= p < infinity$，$cal(F)$ 为可数生成的滤子。若 $f_i$ 最终几乎处处强可测并沿 $cal(F)$ 依测度收敛于 $g in L^p(mu)$，且族 $lr(\{f_i\})$ 沿 $cal(F)$ 最终一致可积，则 $norm(f_i - g)_(L^p(mu)) -> 0$；反之亦然。]

#proof[在可数生成的滤子上，几乎处处收敛蕴含依测度收敛；于是只需把经典 Vitali 定理的截断与积分估计逐项搬到沿滤子最终成立的版本。]

$p = 1$ 时这给出 Bochner 积分的收敛 $integral_X f_i dif mu -> integral_X g dif mu$。在无原子有限测度空间上，单一尺度的小集合一致界已经足够：若存在 $delta > 0$ 与 $M$ 使对一切 $i$ 及测度不超过 $delta$ 的可测集 $s$ 有 $norm(f_i)_(L^p(s)) <= M$，则该族一致可积，并自动升级为概率论意义下的一致可积，每个 $f_i$ 可积且 $integral_X norm(f_i) dif mu$ 有一致界。无原子性不可省：Dirac 测度上的常值函数 $h_n = n$ 一致可积，但积分无界。$(0,1]$ 上取值为 $t^(-1)$、支集为 $(0,t)$ 的滑动尖峰函数则说明逐点收敛与一致可积缺一不可。
