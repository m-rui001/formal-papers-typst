== 梅林变换与亚纯函数

设 $E$ 为复赋范空间。对 $(0, infinity)$ 上取值于 $E$ 的函数 $f$，梅林变换定义为
$ cal(M) f (s) = integral_0^infinity t^(s-1) f(t) dif t, $
其中幂取主值。权测度 $dif t / t$ 在伸缩 $t arrow.r a t$、取逆 $t arrow.r t^(-1)$ 与反射 $t arrow.r x / t$ 下不变，经代换 $t = e^(-u)$ 化为 $bb(R)$ 上的勒贝格测度。记
$ norm(f)_(sigma) = integral_0^infinity t^(sigma-1) norm(f(t)) dif t. $

#theorem[收敛带与唯一性][
  若 $norm(f)_(sigma_1)$ 与 $norm(f)_(sigma_2)$ 有限，则对 $sigma = (1-theta) sigma_1 + theta sigma_2$（$0 <= theta <= 1$）有
  $ norm(f)_(sigma) <= norm(f)_(sigma_1)^(1-theta) norm(f)_(sigma_2)^theta, $
  因而收敛域是一条竖直带。沿每条收敛竖线，$y arrow.r cal(M) f (sigma + i y)$ 连续，且当 $abs(y) -> infinity$ 时趋于 $0$。若两个函数在同一条竖线上的梅林变换处处相等，则它们在 $(0, infinity)$ 上几乎处处相等；两者均连续时逐点相等。
]
#proof[
  对数坐标下 $norm(f)_(sigma)$ 是拉回函数的勒贝格 $L^1$ 范数，赫尔德不等式给出对数凸性；其余结论由傅里叶变换的黎曼--勒贝格引理及其反演得到。
]

乘法卷积由连续双线性映射 $B$ 定义：
$ (f star_M g)(x) = integral_0^infinity B(f(x/t), g(t)) dif t / t. $
它对两个因子分别满足伸缩等变性，并在对数坐标下变为加法卷积。带权互相关
$ integral_0^infinity t^(w-1) B(f(x t), g(t)) dif t $
可归结为对核 $u arrow.r u^(-w) g(u^(-1))$ 的卷积。

#theorem[梅林卷积定理][
  若 $f$ 与 $g$ 在 $s$ 处梅林收敛，则 $f star_M g$ 亦然，且
  $ cal(M)(f star_M g)(s) = B(cal(M) f(s), cal(M) g(s)). $
  带权互相关在 $s$ 处的梅林变换为 $B(cal(M) f(s), cal(M) g(w - s))$，相应的加权 $L^1$ 范数满足杨氏不等式。
]
#proof[
  对数拉回把卷积化为 $bb(R)$ 上的加法卷积，再由 Fubini 定理与傅里叶变换的卷积公式得到。
]

尺度不变的欧拉算子 $theta = t dif/(dif t)$ 把幂函数 $t^a$ 变为 $a t^a$，并满足
$ cal(M)(theta f)(s) = -s cal(M) f(s), $
迭代 $n$ 次得到因子 $(-s)^n$。由此可得竖直方向的 $n$ 阶多项式衰减；当 $f$、$theta f$ 与 $theta^2 f$ 均在实横坐标 $sigma$ 处收敛时，$cal(M) f$ 沿该竖线可积，逐点反演成立。反演积分记作
$ cal(M)^(-1) phi (x) = frac(1, 2 pi) integral_(-infinity)^infinity x^(-sigma - i y) phi(sigma + i y) dif y. $

#theorem[竖带内的轮廓平移与反演][
  设 $phi$ 在竖带 $lr(\{ s in bb(C) | a < op("Re") s < b \})$ 上全纯，沿其中每条竖线可积，并在水平线段上一致趋于 $0$。则 $cal(M)^(-1) phi$ 与 $sigma in (a, b)$ 的选取无关，且
  $ cal(M)(cal(M)^(-1) phi)(s) = phi(s). $
  若 $norm(phi(sigma + i y)) <= M e^(-theta_0 abs(y))$，则复平面上的反演积分在主值扇形 $abs(arg z) < theta_0$ 上全纯。
]
#proof[
  由柯西定理平移积分路径，水平线段上的一致衰减使端项消失；扇形上的解析性由竖直指数衰减给出的局部一致收敛得到。
]

调和和 $F(t) = sum_i lambda_i g(mu_i t)$ 在 $sum_i norm(lambda_i) mu_i^(-sigma) < infinity$ 时满足
$ cal(M) F(s) = (sum_i lambda_i mu_i^(-s)) cal(M) g(s). $
若 $f$ 在 $0^+$ 处有展开 $f(t) = sum_j t^(alpha_j) (log t)^(m_j) c_j + r(t)$，则梅林变换可向左延拓为亚纯函数，极点为 $-alpha_j$，主部为
$ frac((-1)^(m_j) m_j!, (s + alpha_j)^(m_j + 1)) c_j. $
在 $+infinity$ 处的展开 $f(t) = sum_j t^(-beta_j) (log t)^(m_j) d_j + r(t)$ 同样给出向右的延拓，极点为 $beta_j$。典型核的变换为
$ cal(M)(1+t)^(-w)(s) = frac(Gamma(s) Gamma(w-s), Gamma(w)), quad cal(M)(e^t - 1)^(-1)(s) = Gamma(s) op("zeta")(s), quad cal(M)(1+t)^(-1)(s) = frac(pi, sin(pi s)). $

#proposition[实奇点定理][
  设 $w >= 0$ 可测，且对每个 $sigma > sigma_1$，函数 $v arrow.r w(v) e^(-sigma v)$ 在 $(0, infinity)$ 上可积。若其拉普拉斯积分在半平面 $op("Re") z > sigma_1$ 上与亚纯函数 $F$ 一致，而 $F$ 在实轴上处处解析，则 $F$ 在 $op("Re") z > sigma_*$ 上没有极点。上尾梅林积分有相应的结论。
]
#proof[
  在右半平面内用非负性与关于实横坐标的单调性控制积分，再以解析函数的唯一性把延拓与原积分连接起来。非负性不可去：核 $sin v$ 的拉普拉斯积分延拓为 $(z^2+1)^(-1)$，它在实轴上解析。
]

#definition[正则化哈尔积分][
  设 $f(u) = u^(-1) c_(-1) + c_0 + O(u^(delta_0))$ 当 $u -> 0^+$，且 $f(u) = c_top + O(u^(-delta_top))$ 当 $u -> infinity$。从 $f$ 中减去这两段渐近主部后分别积分，所得
  $ integral_0^1 frac(f(u) - u^(-1) c_(-1) - c_0, u) dif u + integral_1^infinity frac(f(u) - c_top, u) dif u - c_(-1) + gamma_E (c_0 - c_top) $
  称为 $f$ 的 zeta 正则化乘法哈尔积分，其中 $gamma_E$ 为欧拉常数。
]

常数函数与纯奇异项 $u^(-1) c$ 的正则化积分皆为零。若 $f(u) = u g'(u)$，而 $g$ 在 $0^+$ 与 $+infinity$ 处各有极限，则正则化积分等于这两个极限之差。把上述积分写成含参数 $s$ 的 Gamma 归一化函数，可得一个在竖带 $-delta_0 < op("Re") s < delta_top$ 上除 $s = 1$ 外解析的函数，它在 $s = 0$ 处的值与导数分别给出 $c_0 - c_top$ 与正则化积分；在伸缩 $u arrow.r a u$ 下，该函数乘以 $a^(-s)$。

#theorem[魏尔斯特拉斯分解][
  对任意局部有限的有效除子 $D : bb(C) -> bb(N)$，存在整函数 $g$ 使其零点重数恰为 $D$；两个具有相同除子的整函数只相差一个无零点的整函数因子。任意整数值除子可实现为两个整函数之商，因而 $bb(C)$ 上每个亚纯函数都等于两个整函数之商。
]
#proof[
  取初级因子 $E_p(z) = (1-z) exp(sum_(j=1)^p z^j / j)$，并利用 $abs(z) <= 1/2$ 时 $abs(E_p(z) - 1) <= 4 abs(z)^(p+1)$ 控制无穷乘积的收敛。
]

在一点 $a$ 处，亚纯函数芽按阶 $op("ord")_a$ 构成离散赋值环，其极大理想由局部坐标生成，剩余域等同于底域。形式洛朗展开保持阶，并把求导对应于 $dif/(dif X)$；特征为零时，阶为 $n$ 的芽的导数阶为 $n-1$。对数导数的留数等于阶，这是辐角原理的局部形式。特征为零的完备赋范域上，芽族的朗斯基行列式非零当且仅当它们线性无关；连通开集上的亚纯函数代数按余离散等价构成域，其导子的核恰为常数。

多元情形在正象限 $(0, infinity)^p$ 上平行成立：可分离乘积的梅林变换分解为各坐标变换之积，反演积分可逐坐标平移轮廓，竖直指数衰减保证多扇形上的解析性。例如 $product_i e^(-x_i)$ 的多元梅林变换为 $product_i Gamma(u_i)$。
