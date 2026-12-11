== 椭圆伽马函数、雅可比 theta 乘积与 theta 空间

设 $q, t in bb(C)$ 且 $norm(q) < 1$、$norm(t) < 1$。单变量无限乘积
$ (x; t)_infinity = product_(n=0)^infinity (1 - x t^n) $
在整个复平面上收敛；再按第二个参数作一次无穷乘积，便得到多重 $q$-Pochhammer 乘积。

#definition[多重 $q$-Pochhammer 乘积][
  令
  $ (x; q, t)_infinity = product_(m, n >= 0) (1 - x q^m t^n), quad
    (x; p, q, t)_infinity = product_(l, m, n >= 0) (1 - x p^l q^m t^n). $
  前者要求 $norm(q) < 1$ 与 $norm(t) < 1$，后者再加上 $norm(p) < 1$。乘积按非条件可和意义理解，因而与分组方式无关。
]

#theorem[双乘积的解析性质][
  在上述收敛范围内，$x arrow.r (x; q, t)_infinity$ 是 $bb(C)$ 上的整函数，并且
  $ (x; q, t)_infinity = (x; t)_infinity (q x; q, t)_infinity = (x; t, q)_infinity. $
  此外 $(x; q, t)_infinity = 0$ 当且仅当存在 $m, n in bb(N)$ 使 $x q^m t^n = 1$。
]
#proof[按 $q$ 的幂次把双重乘积分组即得移位律，交换两个指标给出参数对称性；零点与整函数性来自绝对收敛乘积的标准理论。]

#definition[乘法雅可比 theta 乘积][
  对 $0 < norm(p) < 1$ 与 $z != 0$，令
  $ Theta_p(z) = (z; p)_infinity (p z^(-1); p)_infinity (p; p)_infinity. $
]

#theorem[theta 乘积的函数方程][
  对 $0 < norm(p) < 1$ 与 $z != 0$，有
  $ Theta_p(p z) = -z^(-1) Theta_p(z), quad Theta_p(z^(-1)) = -z^(-1) Theta_p(z), quad
    Theta_p(p z^(-1)) = Theta_p(z). $
  零点集恰为 $lr(\{ p^k : k in bb(Z) \})$，且 $z = 1$ 是单零点。
]
#proof[前两式由单变量乘积的指标平移直接得到，第三式是它们的组合；零点集与单重性由绝对收敛性给出。]

#definition[Ruijsenaars 椭圆伽马函数][
  在 $norm(q) < 1$、$norm(t) < 1$ 下令
  $ Gamma(x; q, t) = frac((q t x^(-1); q, t)_infinity, (x; q, t)_infinity), $
  在 $norm(p) < 1$ 时再令
  $ Gamma(x; p, q, t) = (x; p, q, t)_infinity (p q t x^(-1); p, q, t)_infinity. $
]

#theorem[椭圆伽马函数的差分方程][
  设 $p, q, t, x != 0$ 且所出现的分母不为零，则
  $ Gamma(q x; q, t) = Theta_t(x) Gamma(x; q, t), quad
    Gamma(p x; p, q, t) = Gamma(x; q, t) Gamma(x; p, q, t), $
  并且 $Gamma(p q t x^(-1); p, q, t) = Gamma(x; p, q, t)$；参数 $q$ 与 $t$ 可以互换。
]
#proof[把定义中的乘积按相应参数平移并约去公因子即可；反射对称性是同一计算的另一种写法。]

再转向周期参数。设 $omega_1, omega_2 in bb(C)$ 且 $"Im"(omega_1 / omega_2) > 0$。Ruijsenaars 的二次 Bernoulli 多项式
$ B_(2,2)(z | omega_1, omega_2) = frac(z^2 - z(omega_1 + omega_2), omega_1 omega_2) + frac((omega_1 + omega_2)^2 + omega_1 omega_2, 6 omega_1 omega_2) $
满足反射不变性 $B_(2,2)(omega_1 + omega_2 - z) = B_(2,2)(z)$，并在交换两个周期时不变。由它与一个无穷乘积商可定义双曲伽马函数 $G(z | omega_1, omega_2)$ 及其对称乘积 $G(z) G(-z)$；当 $omega_1 / omega_2$ 的虚部为负时交换两个周期，便得到在两个半平面上对称的定义。

#theorem[双曲伽马函数的亚纯延拓][
  $G$ 可延拓为去掉极点格 $lr(\{ -(m omega_1 + n omega_2) : m, n in bb(N) \})$ 后的全纯函数。延拓满足反射律与第一周期移位方程，在 $z = 0$ 处有一阶极点，且当实部 $omega_1, omega_2 > 0$ 时
  $ lim_(z -> 0) z G(z | omega_1, omega_2) = frac(sqrt(omega_1 omega_2), 2 pi). $
  竖直带上的渐近行为由反射律从一侧推出。
]
#proof[在原定义与反射像之间作解析拼接即可越过乘积的零点；极点阶数与留数由留数计算给出。]

最后取规范周期格 $Lambda_tau = bb(Z) + bb(Z) tau$，其中 $"Im" tau > 0$。对 $n >= 1$ 与乘法特征 $chi$，theta 空间由满足相应拟周期条件的整函数组成。

#theorem[theta 空间的维数与插值][
  若 $chi(1) = (-1)^n$ 且 $chi(tau) = (-1)^n e^(2 pi i alpha)$，则 $dim_bb(C) Theta_n(chi) = n$；两个在 $n$ 个两两 $Lambda_tau$-不等价的点上取相同值的元素必处处相等。
]
#proof[维数公式由拟周期条件下的计数论证得到，唯一性则是同一计数与整函数零点个数定理的推论。]

作为应用，由延拓后的 $G$ 构成的单变量双曲 beta 积分沿虚轴可积并关于参数全纯，且满足关于 $omega_1$ 的周期差分方程。把两侧在 $epsilon -> 0^+$ 的夹逼极限与闭式乘积作比较，可得比例常数必为 $1$。
