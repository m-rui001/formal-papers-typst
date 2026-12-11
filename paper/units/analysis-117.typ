== 傅里叶分析中的唯一性、衰减与指数基

设 $E$ 为巴拿赫空间。单侧拉普拉斯变换与有限测度的特征函数是本节反复使用的两类积分变换。

#definition[单侧拉普拉斯变换与特征函数][对 $f : bb(R) -> E$ 与 $w in bb(R)$，令
$ cal(L) f (w) = integral_0^infinity e^(- w x) f(x) dif x. $
对 $bb(R)$ 上的有限博雷尔测度 $mu$，令 $hat(mu)(t) = integral_(bb(R)) e^(i t x) dif mu$。]

变换对 $f$ 线性并齐次，正伸缩 $c > 0$ 满足 $cal(L)(f(c dot))(w) = c^(-1) cal(L) f (w/c)$，在右半线上可对 $w$ 求导，导数的变换为 $cal(L)(f')(w) = w cal(L) f(w) - f(0)$；对可积的因果卷积，变换等于两个变换之积。指数函数与 Gamma 密度的变换可显式算出，在虚轴上取特殊值即回到指数衰减的傅里叶变换。

#lemma[Lerch 唯一性][设 $f$ 在 $[0, infinity)$ 上连续，$x |-> e^(- w_0 x) f(x)$ 在 $(0, infinity)$ 上可积。若对每个 $n in bb(N)$ 都有 $cal(L) f (w_0 + 1 + n) = 0$，则 $f$ 在 $[0, infinity)$ 上恒为零。]

#proof[令 $h(x) = e^(-(w_0 + 1) x) f(x)$，则 $integral_0^infinity x^n h(x) dif x = 0$ 对一切 $n$ 成立。由多项式在相应带权可积空间中的稠密性，$h$ 与自身的内积为零，故 $h = 0$。]

特别地，两个连续函数若尾部指数可积且拉普拉斯变换在 $(w_0, infinity)$ 上相等，则它们处处相等。

#theorem[特征函数衰减与反演正则性][设 $mu$ 为 $bb(R)$ 上的有限博雷尔测度，$k in bb(N)$。若存在 $C, T > 0$ 与 $beta > k + 1$，使 $norm(hat(mu)(t)) <= C abs(t)^(- beta)$ 对 $abs(t) >= T$ 成立，则反演密度
$ rho_mu (x) = (2 pi)^(-1) integral_(bb(R)) e^(- i t x) hat(mu)(t) dif t $
属于 $C^k(bb(R))$，且 $mu$ 以 $rho_mu$ 为勒贝格密度。若此条件对每个 $k$ 成立，则 $rho_mu$ 光滑。]

#proof[衰减假设使 $abs(t)^j norm(hat(mu)(t))$ 对 $j <= k$ 可积，故反演积分可在积分号下求导 $j$ 次。]

衰减速度同时限制了支集的几何：非零紧支集有限测度的特征函数不可能满足 $norm(hat(mu)(t)) <= C e^(- c abs(t))$，而 $hat(mu)(t) -> 0$ 已足以推出 $mu$ 无原子。高斯测度满足任意阶多项式衰减却不紧支集，说明这两方面的假设都不可省去。

#theorem[开球上的傅里叶唯一性][设 $Omega subset bb(R)^d$ 可测且有界，$q in L^1(Omega; bb(C))$。若对某个开球 $B(xi_0, rho)$ 中每个 $xi$ 都有 $integral_Omega q(y) e^(- i lr(chevron.l xi, y chevron.r)) dif y = 0$，则 $q = 0$ 几乎处处。]

#proof[固定方向 $eta$，则 $z |-> integral_Omega q(y) e^(- i (lr(chevron.l xi_0, y chevron.r) + z lr(chevron.l eta, y chevron.r))) dif y$ 是整函数，并在实轴的一段区间上为零，故恒为零。当 $d >= 2$ 时，$kappa(u - v)$（$u, v$ 遍历单位球面）充满闭球 $overline(B(0, 2 kappa))$，于是傅里叶积分在一个开球上消失，再作一次解析延拓即得结论。]

#theorem[指数和的 L¹ 下界][设 $m_0 < m_1 < dots < m_(S-1)$ 为严格递增的整数，$c_j in bb(C)$。则存在绝对常数 $c > 0$，使
$ integral_0^(2 pi) abs(sum_(j=0)^(S-1) c_j e^(i m_j theta)) dif theta >= c sum_(j=1)^(S-1) abs(c_j) / j. $]

#proof[把相位分成 $S$ 个小区间并对每个频率作局部化，逐层提取第 $j$ 个系数，得到以 $1/j$ 加权的下界；$L^2$ 侧的对照由 Parseval 恒等式给出。]

#theorem[Kadec 四分之一定理][设 $t : bb(Z) -> bb(R)$ 满足 $abs(t_j - j) <= delta < 1/4$。则指数族 $lr(\{ x |-> e^(i t_j x) : j in bb(Z) \})$ 是 $L^2([- pi, pi]; bb(C))$ 的里斯基。]

#proof[将 $1 - cos(mu x)$ 与 $sin(mu x)$ 在 $[- pi, pi]$ 上分别展成余弦级数与半整数正弦级数，其系数绝对值之和为 $1 - cos(pi mu) + sin(pi abs(mu))$，在 $delta < 1/4$ 时严格小于 $1$，故扰动算子可逆。]

其余主题给出同一图景的不同侧面。圆周上，低频消失的平方可积函数满足高阶谱隙不等式 $N^2 integral norm(f)^2 <= sum_(n in bb(Z)) n^2 norm(hat(f)(n))^2$，等号仅在频率集中于 $plus.minus N$ 时成立；Hadamard 稀疏谱的函数属于 $L^4$，在正测度集上消失即恒为零，实绝对收敛稀疏三角级数的每个水平集测度为零。多项式衰减的连续函数满足多维泊松求和公式，矩阵值维纳代数中逐点可逆的符号其逆仍在代数内。上 majorant 性质对偶数指数成立而在 $p = 3$ 失败，$L^1$ 与 $L^2$ 的下 majorant 常数均为 $1$。非平稳相位分部积分给出任意阶衰减，Cotlar–Stein 引理处理几乎正交算子族，局部平均采样在 $T_"max" sigma < pi$ 时给出几何收敛的迭代重建。Matérn 核的谱密度给出分数阶 Sobolev 空间的等价范数，半整数正弦基给出修正希尔伯特变换，Landau 的稀疏指数系在多区间域上完备，对数势能与 Nazarov–Jaming 不确定性原理则从能量与测度两端约束谱的稀疏程度。
