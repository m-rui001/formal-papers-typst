== 指数—线性 Dirichlet 级数、单边 Paley–Wiener 理论与象限拉普拉斯变换

设 $E$ 是 $bb(C)$ 上的拓扑模，$(mu_k)$ 是实指数序列，$c_k, d_k in E$。第 $k$ 个指数—线性模态是 $e^(-mu_k z) (c_k + z d_k)$，限制在实轴上即得实变量模态；相应的级数是这些模态之和。

#definition[半平面正规可和性][称系数序列 $(c_k), (d_k)$ 关于指数 $(mu_k)$ 是半平面正规可和的，如果对每个 $delta > 0$ 都有
$ sum_(k in bb(N)) (norm(c_k) + norm(d_k)) e^(-delta mu_k) < infinity. $]

关键估计与指数的符号无关：对任意实数 $m$ 与 $r_1 <= x <= r_2$，有 $e^(-x m) <= e^(-r_1 m) + e^(-r_2 m)$。用在有界竖直带上便得到可和的 Weierstrass 控制级数，级数及其逐项导数因此局部一致收敛。

#theorem[右半平面上的全纯性与恒等原理][在上述可和性条件下，复化级数在开右半平面上全纯，实变量级数在完备实 Banach 空间中于 $(0, infinity)$ 上连续。若 $E$ 是完备复 Banach 空间，且级数在某个非退化子区间 $(a, b) subset (0, infinity)$ 上逐点为零或几乎处处为零，则它在整个右半平面上恒为零。]
#proof[控制级数给出局部一致的收敛与求导；恒等原理是解析函数唯一性定理的应用，几乎处处的情形先用连续性扩充零点集。]

系数的唯一性依赖指数的渐近分离。令 $tau -> infinity$ 并乘以 $e^(mu_0 tau)$ 归一化，尾项因指数差为正而趋于零；由 $C + tau D + R(tau) = 0$（$R(tau) -> 0$）依次读出 $D = 0$ 与 $C = 0$，再逐个模态归纳。

#proposition[系数的唯一性][设 $E$ 为完备实 Banach 空间，指数严格递增，且级数在 $(a, b) subset (0, infinity)$ 上逐点为零，则 $c_k = d_k = 0$。若指数序列趋于正无穷，则每个谱纤维 $lr(\{ j | lambda_j = mu_0 \})$ 是有限集，且纤维上的系数之和为零；纯指数情形与几乎处处为零的假设给出相应的变体。]

正半轴上的测试函数空间 $cal(D)(bb(R)_(+), bb(C))$ 由支撑含于某个 $[a_0, a] subset (0, infinity)$ 的光滑函数组成。$n$ 阶导数的一致上确界给出平移不变的半范数族，序列收敛即共同紧支撑区间上的各阶半范数收敛；序列连续的线性泛函构成分布空间，它是全体线性泛函的真子空间。

单边拉普拉斯变换 $cal(L) f (z) = integral_0^infinity e^(-z t) f(t) dif t$ 把求导变为乘以 $z$，并把逐点共轭变为 Schwarz 反射 $w^\#(z) = overline(w(overline(z)))$。固定区间的 Paley–Wiener 类 $cal(Y)_(a_0, a)$ 由这样的整函数组成：对每个 $N$ 存在常数 $C$，使 $(1 + norm(z))^N e^(a op("Re") z) norm(w(z)) <= C$ 在 $op("Re") z <= 0$ 上成立，右半平面上则把 $a$ 换成 $a_0$；$cal(Y)$ 是这些类之并，Schwarz 反射保持它们。若 $f$ 光滑且支撑于 $[a_0, a]$，则 $cal(L) f in cal(Y)_(a_0, a)$。反方向由竖直直线上的 Bromwich 积分给出：
$ cal(B)_sigma w (t) = frac(1, 2 pi) integral_(bb(R)) e^((sigma + i xi) t) w(sigma + i xi) dif xi, $
其值与 $sigma$ 的选取无关。

#theorem[单边 Paley–Wiener 同构][单边拉普拉斯变换给出线性同构 $cal(L): cal(D)(bb(R)_(+), bb(C)) tilde.eq cal(Y)$，其逆为 Bromwich 反演；该同构关于两个空间各自的序列收敛是同胚，并诱导对偶空间之间的转置同构 $cal(Y)' tilde.eq cal(D)(bb(R)_(+), bb(C))'$。]
#proof[正向命题由分部积分与半平面上的定量估计得到，反演公式的右逆、左逆以及与竖直直线的无关性给出双射性；序列收敛的对应由半范数的相互控制得到，对偶同构由取转置得到。]

双边的情形把支撑区间取为 $[-R, R]$：积分 $integral_(-R)^R f(x) e^(-2 pi i zeta x) dif x$ 是整函数，并满足 $norm(F(zeta)) <= C e^(2 pi R abs(op("Im") zeta))$。若每个多项式倍 $zeta^k F(zeta)$ 都属于这个类，则 $F$ 在实轴上的限制是 Schwartz 函数，其逆 Fourier 变换支撑于 $[-R, R]$，再作区间上的变换即恢复 $F$。酉 Fourier 变换下的 Gel'fand–Shilov 空间 $cal(Z)(bb(R))$ 是满足 $norm(z)^k norm(F(z)) <= C e^(B abs(op("Im") z))$ 的整函数的实轴限制之并，它对逐点乘法与实平移封闭并单射地嵌入 Schwartz 空间。

因果卷积 $(f * g)(t) = integral_0^infinity f(s) g(t - s) dif s$ 的支撑区间相加，并满足 $cal(L)(f * g)(z) = (cal(L) f)(z) (cal(L) g)(z)$；共轭版本给出 $cal(L)(f star tilde(g))(z) = (cal(L) f)(z) overline((cal(L) g)(overline(z)))$，特别地 $cal(L)(f star tilde(f))(r) = norm((cal(L) f)(r))^2 >= 0$。Hankel 配对的双重积分恒等式由 Fubini 定理给出。

最后考虑第一象限 $Q = (0, infinity)^2$ 上的二元拉普拉斯变换 $cal(L)_Q f (x, y) = integral.double_Q e^(-x u - y v) f(u, v) dif u dif v$，其中 $f$ 取值于实赋范空间；Fubini 定理把它化为累次积分。由一维的 Lerch 唯一性定理，若 $f, g$ 在 $(x_0, y_0)$ 处象限可积，且在所有整数平移点 $(x_0 + m, y_0 + n)$ 上，或在开锥 $x > x_0$、$y > y_0$ 上变换值相等，则 $f = g$ 几乎处处成立；连续时逐点相等。

#theorem[单项式与调和多项式的象限变换][对 $alpha, beta > -1$ 与 $x, y > 0$，
$ cal(L)_Q (u^alpha v^beta)(x, y) = frac(Gamma(alpha + 1) Gamma(beta + 1), x^(alpha + 1) y^(beta + 1)). $
参数求导可在积分号下进行：$partial_x^a partial_y^b cal(L)_Q f = (-1)^(a + b) cal(L)_Q (u^a v^b f)$，特别地 $(partial_x^2 + partial_y^2) cal(L)_Q f = cal(L)_Q ((u^2 + v^2) f)$。齐次调和多项式 $H_j = op("Im")((u + i v)^(2 j)) = r^(2 j) sin(2 j phi)$ 的变换是有理函数
$ cal(L)_Q H_j (x, y) = (2 j)! frac(x^(-2 j) - (-1)^j y^(-2 j), x^2 + y^2), $
双调和多项式的情形由频率 Laplace 恒等式给出。]
#proof[求导公式由控制收敛定理得到，单项式公式由一维的 Gamma 积分经 Fubini 定理相乘得到，调和多项式的公式则逐项代入单项式公式后求和。]

平面上的常系数各向异性椭圆算子 $cal(G)_Sigma = frac(1, 2) sigma_11 partial_1^2 + sigma_12 partial_1 partial_2 + frac(1, 2) sigma_22 partial_2^2$ 的符号是 $gamma_Sigma (x, y) = frac(1, 2) (sigma_11 x^2 + 2 sigma_12 x y + sigma_22 y^2)$。当 $sigma_22 > 0$ 且 $D_Sigma = sigma_11 sigma_22 - sigma_12^2 > 0$ 时，协方差剪切 $Phi_Sigma (u, v) = ((sigma_22 u - sigma_12 v) / sqrt(sigma_22 D_Sigma), v / sqrt(sigma_22))$ 是平面上的线性同胚。

#theorem[象限 Laplace–Green 恒等式][设 $E$ 为实 Banach 空间，$f$ 在 $[0, infinity)^2 without lr(\{(0, 0)\})$ 上为 $C^2$，在两条正坐标轴上为零，且其二阶偏导数在 $(x, y)$ 处象限可积。则 $cal(L)_Q (cal(G)_Sigma f) (x, y)$ 可表示为两条边界法向导数变换与符号 $gamma_Sigma (x, y)$ 的线性组合；对非齐次方程 $cal(G)_Sigma f = h$ 由此得到 $cal(L)_Q f$ 所满足的函数方程。]
#proof[一维的广义 Laplace 分部积分无需无穷远处额外的衰减假设即可成立，并给出边界法向迹的自动可积性。把象限积分化为累次积分后逐项应用该公式，混合偏导项因边界值为零而不产生角点贡献。]
