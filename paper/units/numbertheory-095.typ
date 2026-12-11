== 带标号偏序集积分、多重调和和与多重 zeta 值的正则化

设 $X$ 为有限偏序集。其开序多面体为 $Delta_X = lr(\{ t : X -> bb(R) | t_x in (0, 1), thin y < x => t_x < t_y \})$。

#definition[带标号偏序集积分][
设 $L$ 为标号集，$delta : X -> L$，$Omega : L -> bb(R) -> bb(C)$。令
$ J(X, delta) = integral_(Delta_X) product_(x in X) Omega(delta(x))(t_x) dif t . $
]

该积分对序同构不变，在不交并上分解为两个积分之积，在空偏序集上取值 $1$，在单点集上退化为一维积分，并对每个顶点处的密度逐点线性。若各顶点的密度在 $(0, 1)$ 上连续，且在非极大元处为 $O(u^(-1))$、在非极小元处为 $O((1-u)^(-1))$，则积分收敛；特别地，对多重对数的标准密度，当 $norm(delta(x)) <= 1$、极小元处 $delta(x) != 1$、极大元处 $delta(x) != 0$ 时可积。

#theorem[偏序集积分的洗牌分裂与顶点剥离][
设 $a, b in X$ 不可比较且被积函数在 $Delta_X$ 上可积。则零测的超平面 $t_a = t_b$ 把 $Delta_X$ 分成两块，$J(X, delta)$ 等于分别在添加关系 $a < b$ 与 $b < a$ 所得偏序集上的积分之和。给 $X$ 添加一个新的极小元后，先对新顶点的坐标积分，即可把积分化为原偏序集上的积分，密度换成在相应区间上的积分；添加极大元的情形类似。
]

#proof[
零测超平面不影响积分，两侧的区域分别等同于两个扩张偏序集的序多面体；顶点剥离则是对新增坐标应用 Fubini 定理。
]

有限多重调和和是上述积分的离散对应物。设 $R$ 为交换半环，$f_1, dots, f_r : bb(N) -> R$，递归地令
$ Z_n(f_1, f_2, dots, f_r) = sum_(m=1)^n f_1(m) Z_(m-1)(f_2, dots, f_r) , $
空列时取 $1$，并以 $Z_n^star$ 记允许指标相等的星和。二者满足上端点的步进递推，等同于严格递减指标组上的求和，并由 Sakugawa–Seki 反演恒等式相互联系。取全部 $f_i = 1$ 得到重复单位多重调和数 $H_n^{[r]}$，它满足 $H_(n+1)^[r+1] = H_n^[r+1] + H_n^[r]/(n+1)$，非负，且当 $k >= 2$ 时 $sum_n H_n^{[r]}/(n+1)^k$ 收敛。

#definition[多重 q-调和和与分圆特化][
设 $K$ 为域，$q in K$。对指标 $bold(s) = (s_1, dots, s_r)$ 与 $bold(t) = (t_1, dots, t_r)$，令
$ H_n(bold(s); bold(t); q) = sum_(1 <= k_1 < dots < k_r <= n) product_(i=1)^r frac(q^(k_i t_i), [k_i]_q^(s_i)) , quad [k]_q = frac(1 - q^k, 1 - q) . $
若 $zeta$ 为 $n$ 次本原单位根，则分圆多重 q-调和和为 $z_n(bold(s); zeta) = H_(n-1)(bold(s); bold(s) - bold(1); zeta)$。
]

在 $n$ 次本原单位根处，$[k]_zeta$ 对 $1 <= k < n$ 不为零，并有反射关系 $[n-k]_zeta = -zeta^(-k)[k]_zeta$ 与乘积恒等式 $product_(k=1)^(n-1)(1 - zeta^k) = n$。同权情形有闭式 $z_n(\{1\}^r; zeta) = frac(1, n) binom(n, r+1)(1 - zeta)^r$；多重 q-二项式对偶恒等式把这类和表示为带 q-二项式权的反向和，并在本原单位根处给出 $z_n$ 的显式表示。

#theorem[分圆多重 q-调和和的极限][
设 $zeta_n = e^(2 pi i / n)$。对任意 $a, b in bb(N)$，极限 $xi(\{1\}^a, 2, \{1\}^b) = lim_(n -> infinity) z_n(\{1\}^a, 2, \{1\}^b; zeta_n)$ 存在，且
$ xi(\{1\}^r) = frac((-2 pi i)^r, (r+1)!), quad xi(\{3\}^r) = frac(1 + (-1)^r, (r+1)(3r+2)!) (-2 pi i)^(3r), quad xi(2) = pi^2 / 3 . $
]

#proof[
把外层求和按携带权 $2$ 的指标分组，并利用弦长下界 $abs([k]_(zeta_n)) >= frac(2, pi) min(k, n-k)$ 与 $n(1 - zeta_n) -> -2 pi i$，即可得到各项的一致可和估计。
]

复多重对数 $op("Li")_(s_1, dots, s_r)(z)$ 在深度 $1$ 时与经典多对数一致。Nielsen 多对数 $S_(n,p)(z) = op("Li")_(n+1, \{1\}^(p-1))(z)$ 在单位圆盘内满足 $op("Li")_(k+1, \{1\}^r)'(z) = op("Li")_(k, \{1\}^r)(z)/z$ 与 $op("Li")_(\{1\}^r)(z) = (-log(1-z))^r/r!$，沿圆周与径向的导数和积分公式给出它与 zeta 值的联系。实多对数满足同一微分递推、倍角恒等式 $op("Li")_k(z) + op("Li")_k(-z) = 2^(1-k) op("Li")_k(z^2)$、Landen 的双对数与三对数函数方程及负半轴反演公式；特别地 $op("Li")_2(1)^2 = frac(5,2) op("Li")_4(1)$，且 $integral_0^1 log(1+x)^2 / x dif x = frac(1,4) zeta(3)$。

Hoffman 的多重 t 值只取奇数分母，可写成偏移为 $-1/2$ 的升序多重 Hurwitz zeta 值乘以 $2^(-k_1-dots-k_r)$；它们在可容许指标上绝对收敛，被对应的多重 zeta 值控制，并满足 $t(k) = (1 - 2^(-k)) zeta(k)$、$t(1,2) = -frac(1,2) t(3) + t(2) log 2$ 与 $t(\{2\}^n) = pi^(2n)/(2^(2n)(2n)!)$。在 $0 < q < 1$ 时，Bradley–Zhao 与 Schlesinger–Zudilin 的两种 q-多重 zeta 值分别由 $product_i q^((m_i+1)(k_i-1))/(1-q^(m_i+1))^(k_i)$ 与 $product_i q^((m_i+1)k_i)/(1-q^(m_i+1))^(k_i)$ 在严格递减指标组上求和得到，二者绝对收敛，且 $lim_(q -> 1) (1-q)^("wt"(bold(k))) zeta_q^("BZ")(bold(k)) = zeta(bold(k))$；相应的两种指标对偶均为对合。

交错块欧拉和由指标列 $(1, overline(2))$ 重复 $ell$ 次给出。记 $T_ell(k)$ 为其第 $k$ 个部分和，生成多项式 $S_k(t) = sum_(ell=0)^k (8t)^ell T_ell(k)$ 满足
$ (k+1)(k+2)^2 S_(k+2)(t) = (k+1)(2k+3) S_(k+1)(t) + ((k+1)^3 + (-1)^k 8t) S_k(t) . $
在非负实轴上相邻两项之比被夹在 $1 + 2t/m^2$ 与 $3 + 2t/m^2$ 之间，由此得到乘积型上界；而在每个负立方 $t = -m^3$ 处，$S_k(t)$ 随 $k -> infinity$ 趋于 $0$。

#theorem[交错块欧拉和的求值][
生成函数 $G(t) = sum_(ell=0)^infinity (8t)^ell zeta(\{1, overline(2)\}_ell)$ 对每个 $t in bb(C)$ 绝对收敛，在每个负立方 $-m^3$ 处为零，且当 $8 norm(t) <= M^3$ 时有 $norm(G(t)) <= exp(5M)$。特别地，对每个 $ell in bb(N)$ 有 $8^ell zeta(\{1, overline(2)\}_ell) = zeta(\{3\}_ell)$。
]

#proof[
由二阶递推与正半轴上的乘积型上界可知 $S_k(t)$ 收敛到 $G(t)$；负立方处的消失来自构造次数不超过 $2(m-1)$ 的多项式解并作秩–零化度论证。再把 $G$ 与三重块 zeta 值的生成函数比较并逐项比较系数。
]

多重 zeta 值在收敛区域之外需要正则化。设 $frak(H)$ 为由字母 $x, y$ 生成的无交换代数，$frak(H)^0$ 为由不以 $x$ 开头的字生成的子代数，$cal(Z)$ 为多重 zeta 值生成的 $bb(Q)$-代数。调和正则化 $zeta^*(thin; T) : frak(H)^1 -> cal(Z)[T]$ 是满足 $zeta^*(f * g; T) = zeta^*(f; T) zeta^*(g; T)$ 的线性映射，其常数项 $zeta^*$ 是 $frak(H)$ 上的乘法同态；代数洗牌正则化 $zeta^("sh")$ 由两侧洗牌投影复合而成。二者各自由 $zeta^*(y; T) = T$、$zeta^("sh")(x) = zeta^("sh")(y) = 0$ 及相应的乘法性唯一确定，并由比较恒等式 $zeta^*(u y^m; T) = sum_(a=0)^m zeta^("sh")(u y^a) zeta^*(y^(m-a); T)$ 相联系；其解析依据是有限多重调和和与 $zeta^*(f; H_(N-1))$ 之差在 $N -> infinity$ 时趋于 $0$。收敛指标上的洗牌乘积公式是这一构造的起点。

#theorem[重复单位指标的正则化值][
对 $n in bb(N)$ 有
$ (n+1) zeta^*(\{1\}^(n+1)) = sum_(k=2)^(n+1) (-1)^(k-1) zeta^*(k) zeta^*(\{1\}^(n+1-k)) , $
从而在形式幂级数环中 $sum_(n>=0) zeta^*(\{1\}^n) X^n = exp(sum_(k>=2) (-1)^(k-1) zeta^*(k) X^k / k)$，并在 $norm(z) < 1$ 时收敛到 $1/(e^(gamma z) Gamma(1+z))$。深度二的线性约化给出 $2 zeta(1, n-1) + zeta(n) = n zeta(n) - sum_(j=2)^(n-2) zeta(j) zeta(n-j)$，其中 $n >= 3$。
]

将 $cal(Z)$ 模去主理想 $pi^2 cal(Z)$，得到 Kaneko–Zagier 的对称多重 zeta 值代数。其上的对称和 $zeta_(cal(S))$ 保持乘法关系，深度一的对称值恒为零，$Z_(cal(S))(2k) = 0$，且 $zeta_(cal(S))(1, n-1) = n Z_(cal(S))(n)$。
