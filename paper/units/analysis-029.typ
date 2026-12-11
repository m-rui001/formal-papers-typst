== 布尔函数的 Walsh–Fourier 分析与超压缩性

设 $G$ 为有限 $bb(F)_2$-向量空间，$G^*$ 为其对偶群，$sigma : bb(F)_2 -> \{1, -1\}$ 为加法符号特征，即 $sigma(0) = 1$、$sigma(1) = -1$。对实值函数 $f : G -> bb(R)$，其 Walsh–Fourier 系数为
$ hat(f)(gamma) = frac(1, abs(G)) sum_(x in G) f(x) sigma(gamma(x)), quad gamma in G^*. $
非平凡特征在 $G$ 上之和为零，由此得到反演公式 $f(x) = sum_(gamma in G^*) hat(f)(gamma) sigma(gamma(x))$ 以及相应的 Plancherel 恒等式。谱范数（亦称 Wiener 代数范数）定义为 $norm(f)_(A) = sum_(gamma in G^*) abs(hat(f)(gamma))$；由反演公式立即得到逐点估计 $abs(f(x)) <= norm(f)_(A)$。线性子空间与加法子群在此一一对应，向子空间 $V$ 中添加一个向量 $x$ 所得到的集合是 $V union (x + V)$，而 $abs(G) = 2^(op("rank")_(bb(F)_2) G)$。

#definition[带符号的子空间分解][设 $f : G -> bb(R)$。若存在线性子空间 $V_1, dots, V_L$ 与符号 $epsilon_1, dots, epsilon_L in \{1, -1\}$，使
$ f = sum_(i = 1)^L epsilon_i 1_(V_i), $
其中 $1_(V_i)$ 是 $V_i$ 的指示函数，则称 $f$ 具有长度 $L$ 的带符号子空间分解。仿射陪集 $x + V$ 的指示函数是两个线性子空间指示函数之差。]

#theorem[Shpilka–Tal–Volk 定理][存在绝对常数 $C > 0$，使有限 $bb(F)_2$-向量空间 $G$ 上每个取值于 $\{0, 1\}$ 且满足 $norm(f)_(A) <= M$ 的函数 $f$ 都具有带符号子空间分解，其长度只依赖于 $M$ 与 $C$；分解长度亦可给出显式常数。]
#proof[反复使用添加一个向量所生成的子空间结构，并以谱范数控制所需子空间的个数；技术细节从略。]

两点 $L^p$ 泛函 $Psi_p(u, v) = lr((frac(abs(u)^p + abs(v)^p, 2)))^(1/p)$ 关于指数单调，满足 $p >= 1$ 时的三角不等式以及共轭指数下的 Hölder 不等式。布尔超立方体上仅依赖一个坐标的仿射函数 $x mapsto a + b chi_(i_0)(x)$ 的 $L^p$ 范数恰为 $Psi_p(a + b, a - b)$，故两点情形是超立方体超压缩性的基本构件。

#theorem[两点 Bonami–Beckner 不等式][设 $1 < p <= 2$ 且 $abs(rho) <= sqrt(p - 1)$。则对一切 $a, b in bb(R)$ 有
$ Psi_2(a + rho b, a - rho b) <= Psi_p(a + b, a - b). $
其 $q$ 次幂形式可直接用于乘积超立方体上的张量化。]
#proof[归结为标量不等式 $(1 + (p - 1) t^2)^(p / 2) <= ((1 + t)^p + (1 - t)^p) / 2$（$0 <= t <= 1$），后者由该区间上二阶导数的单调性得到。]

相关的参数是锐的：由展开 $Psi_s(1 + delta, 1 - delta) = 1 + frac(s - 1, 2) delta^2 + o(delta^2)$（$s > 1$，$delta -> 0$）可知，若 $1 < p <= 2 <= q$ 且 $abs(rho) > sqrt(frac(p - 1, q - 1))$，则存在 $delta > 0$ 使 $Psi_q(1 + rho delta, 1 - rho delta) > Psi_p(1 + delta, 1 - delta)$，即两点超压缩不等式在临界相关之上失效。

#theorem[次二次齐次 Walsh 混沌的矩界][设 $h$ 为布尔超立方体上次数为 $d$ 的齐次 Walsh 多项式，$0 < p <= q <= 2$。则
$ norm(h)_(q) <= op("exp")(lr((frac(1, p) - frac(1, q)) d)) norm(h)_(p). $
特别地，二次齐次时 $norm(h)_(2) <= e norm(h)_(1)$。]

实值与复值情形均成立；该估计在去掉齐次性时失效，顶点指示函数即为例证。又因 $p mapsto norm(f)_(p)$ 在 $(0, infinity)$ 上连续，上述矩界可在指数上作极限过渡。

#theorem[次指数型离散 Bohnenblust–Hille 界][存在普适常数 $kappa > 0$，使对任意有限指标集、任意 $d >= 1$ 以及超立方体上任意次数不超过 $d$ 的实值函数 $f$，其 $d$ 次齐次层的 Fourier 系数满足
$ sum_(abs(S) = d) abs(hat(f)(S)) <= op("exp")(kappa sqrt(d op("log") d)) norm(f)_(infinity). $
此处无需假设 $d$ 不超过坐标个数；$d = 1$ 时等号成立，且 $kappa$ 不能取非正数。]

对固定的层数 $ell$，同一方法给出 $sum_(abs(S) = ell) abs(hat(f)(S))$ 关于 $norm(f^(= ell))_(infinity)$ 的增长界，其常数可用一个 Chebyshev 系数表示。

#theorem[Ellis–Friedgut–Pilpel 定理][设 $alpha$ 为有限非空集。置换群 $S_alpha$ 上取值于 $\{0, 1\}$ 的坐标指示函数的线性组合必为置换独裁者。]
#proof[两个不同的点取值陪集不交，当且仅当它们共行或共列；比较线性组合在各陪集上的取值，即可确定它只依赖于一个点值或一个逆像。]

这里的坐标指示函数为 $x_(i j)(pi) = 1_(pi(i) = j)$，置换独裁者指取值于 $\{0, 1\}$ 且只依赖于某个 $pi(i)$ 或某个 $pi^(-1)(j)$ 的函数。对称群上的 Kindler–Safra 低次稳定性猜想断言：满足 $bb(E)[f] >= 1/3$ 的布尔函数若在 $L^2$ 中接近次数不超过 $d$ 的函数，则它接近一个次数不超过 $d$ 的布尔函数。零次情形已无条件成立，常数可取 $C = 3$；二次情形不能照搬线性结论，例如 $S_4$ 上 $x_(0 0)(pi) x_(1 1)(pi)$ 是二次的 $\{0, 1\}$ 值函数却不是独裁者。

最后给出超立方体上的一个经典例子。取 $n_w = w 2^w$ 个坐标，分成 $2^w$ 个互不相交的部落，每族含 $w$ 个坐标；令 $T_w$ 在存在全为 $1$ 的部落时取 $-1$，否则取 $+1$。在均匀分布下 $bb(P)[T_w = 1] = (1 - 2^(-w))^(2^w) =: p_w$，其中 $1/4 <= p_w < 1/2$ 且 $w mapsto p_w$ 严格递增；于是 $bb(E)[T_w] = 2 p_w - 1$，$op("Var")(T_w) = 4 p_w (1 - p_w) >= 3/4$。每个坐标 $(r, c)$ 的影响有精确值 $2^(-(w - 1)) (1 - 2^(-w))^(2^w - 1)$，总影响为 $2 w (1 - 2^(-w))^(2^w - 1)$；特别地每个坐标的影响都严格为正，且最大坐标影响不超过 $frac(2, op("log") 2) frac(op("log") n_w, n_w)$，这说明 KKL 定理中最大坐标影响的量级是渐近锐的。此外 $T_w$ 既不是常数也不是带符号的独裁者，其 Walsh–Fourier 次数大于 $1$，并且不依赖于任何真子集坐标。
