== 赋范空间的几何：正交性、凸性与光滑性

设 $Y$ 为 $bb(R)$ 或 $bb(C)$ 上的向量空间，函数 $rho : Y -> bb(R)$ 称为 Nakano 模，若它非负、忠实（$rho u = 0 <=> u = 0$）、在模为 $1$ 的数乘下不变，且对 $a, b >= 0$、$a + b = 1$ 满足 $rho (a u + b v) <= rho u + rho v$。凸性给出径向单调性与次齐次性，并由此得到有限凸组合的 Jensen 型不等式；集合 $Y_rho = lr(\{ u in Y | rho (t u) -> 0, t -> 0 \})$ 是 $Y$ 的子空间。若存在 $tau > 0$ 使 $rho (s u) <= tau rho u$ 对一切 $u in Y_rho$ 成立，则称 $rho$ 满足 $Delta_s$ 条件；此时迭代可得 $rho (s^k u) <= tau^k rho u$，在非平凡的凸模空间上必有 $s <= tau$。赋范空间的范数是凸模，其 $Delta_s$ 条件可取常数 $tau = s$，模意义下的完备性则等价于通常的完备性。

正交性是研究几何的主要手段。

#definition[Birkhoff–James 正交与等腰正交][设 $E$ 为半赋范空间。称 $x$ 与 $y$ Birkhoff–James 正交，若对一切标量 $c$ 有 $norm(x) <= norm(x + c y)$；称二者等腰正交，若 $norm(x + y) = norm(x - y)$。]

Roberts 正交（对一切 $c$ 有 $norm(x + c y) = norm(x - c y)$）蕴含等腰正交，在实空间中也蕴含 Birkhoff–James 正交；线性等距保持并反射这些关系。

#theorem[James 对偶集刻画][在赋范空间 $E$ 中，$x$ 与 $y$ Birkhoff–James 正交，当且仅当存在连续线性泛函 $f$，使 $norm(f) = 1$、$f x = norm(x)$ 且 $f y = 0$。]

由此可得：非零泛函 $f$ 在非零向量 $x$ 处达到算子范数，当且仅当 $x$ 与 $op("ker") f$ 中每个向量 Birkhoff–James 正交。在内积空间中，Birkhoff–James 正交（实情形下等腰正交亦然）化为内积为零；但一般不对称，例如上确界范数下 $bb(R)^2$ 中的 $(1,1)$ 与 $(1,0)$。

#theorem[$L^p$ 中的正交与勾股型不等式][设 $1 < p < infinity$，$f, g in L^p (mu; bb(C))$。则 $f$ 与 $g$ Birkhoff–James 正交，当且仅当 $integral |f|^(p-2) overline(f) g dif mu = 0$。此时 $norm(f + g)^2 <= norm(f)^2 + (p-1) norm(g)^2$（$2 <= p$），而 $1 < p <= 2$ 时不等号反向。]

$p$ 次幂的对应不等式及其变体同样成立。

凸性与光滑性互为对偶。实赋范空间 $E$ 称为超自反，若它线性同胚于某个一致凸空间；一致凸空间必超自反，完备的超自反空间由 Milman–Pettis 定理自反。若一族空间的凸性模量在 $(0, 2]$ 上有共同的严格正下界，则其 $ell^2$ 直和与 $L^2(mu; E)$ 一致凸，并由此得到有界轨道不动点与唯一 Chebyshev 中心的存在性。

光滑性由范数的方向导数刻画。记 $tau_+(x, y) = op("inf")_(t > 0) (norm(x + t y) - norm(x)) / t$，$tau_-$ 类似地取上确界。

#theorem[Ascoli–Mazur 表示定理][对每个 $gamma in [tau_-(x, y), tau_+(x, y)]$，存在 $f$ 满足 $norm(f) <= 1$、$f x = norm(x)$、$f y = gamma$；并且 $tau_+(x, y)$ 是所有此类 $f$ 的 $f y$ 的最大值。]

称 $E$ 的范数光滑，若每个 $x$ 的赋范泛函至多一个。James 定理断言：范数光滑当且仅当 Birkhoff–James 正交对右加法封闭。对偶空间严格凸蕴含原空间光滑，反之在自反空间中二者等价；更精确地，若 $1/p + 1/q = 1$，则 $E$ 的模 $p$ 凸性等价于其对偶的 $q$ 光滑性。$L^p$ 空间在 $1 < p < infinity$ 时是 $op("max")(p, 2)$ 凸、$op("min")(p, 2)$ 光滑的。

非阿基米德情形另行处理。设 $K$ 为超度量赋范域，$X$ 为其上的赋范空间；称双线性配对 $B$ 为 $p$ 进内积，若它非退化且满足 $norm(B x y) <= norm(x) norm(y)$。若 $B x x = B y y = 1$，则 $B (x - y) (x - y) = 2 - 2 B x y$，从而 $norm(2 - 2 B x y) <= norm(x - y)^2$。当 $K$ 与 $X$ 皆完备时称 $X$ 为 $p$ 进 Hilbert 空间；上确界范数下的有限乘积 $K^d$ 与离散指标集上消失于无穷的族空间 $c_0 (I, K)$ 都是这样的例子。

其余方向上的结果可以概括如下。Rainwater 定理指出：赋范空间中的有界序列弱收敛，当且仅当它在强对偶单位球的每个极端点上逐点收敛；这一结论由 Simons 不等式导出。Opial 性质、一致 Kadec–Klee 性质与近一致凸性彼此相关：实 Banach 空间近一致凸，当且仅当它自反且具有一致 Kadec–Klee 性质。Kadets 定理断言每个可分实 Banach 空间都容许 $(1 + epsilon)$ 等价的局部一致凸范数。此外，在拟赋范空间上，Aoki–Rolewicz 重赋范把模 $K$ 的拟范数换成等价的 $p$ 范数，其中 $p = op("log") 2 / op("log") (2 K)$。
