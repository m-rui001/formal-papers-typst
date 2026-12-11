== 单叶函数论的基本函数类与系数估计

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘，$overline(bb(D))$ 为其闭包。记 $f(z) = sum_(n >= 0) a_n z^n$ 为函数在原点的 Taylor 展开。

#definition[基本函数类][
若 $f$ 在 $bb(D)$ 上全纯、$f(0) = 0$ 且 $f'(0) = 1$，则称 $f$ 为规范化解析函数，其类记作 $cal(A)$；$cal(A)$ 中在 $bb(D)$ 上单射的函数称为单叶函数，其类记作 $cal(S)$。若 $omega$ 在 $bb(D)$ 上全纯、$omega(0) = 0$ 且 $abs(omega(z)) <= 1$，则称 $omega$ 为 Schwarz 映射，其类记作 $Omega$。若 $p$ 在 $bb(D)$ 上全纯、$p(0) = 1$ 且 $op("Re") p(z) > 0$，则称 $p$ 为规范化 Carathéodory 函数，其类记作 $cal(P)$。
]

若存在 $omega in Omega$ 使 $f(z) = g(omega(z))$，则称 $f$ 从属于 $g$。从属关系是本节多数积分均值估计的来源，其起点是下述高阶 Schwarz 引理。

#lemma[高阶 Schwarz 引理][
设 $omega in Omega$ 且 $omega^((k))(0) = 0$ 对一切 $k < n$ 成立，则对所有 $z in bb(D)$ 有 $abs(omega(z)) <= abs(z)^n$。
]
#proof[对 $omega(z)/z^k$ 反复应用极大模原理并在 $k < n$ 上归纳；精确消失阶的版本给出同一结论，并说明消失阶是唯一的。]

边界上的导数估计由 Jack 引理及其高阶形式给出：若 $omega$ 在圆盘 $abs(z) < R$ 上全纯、在原点消失到 $m$ 阶，且 $abs(omega)$ 在闭圆盘 $abs(z) <= r$ 上的最大值于边界点 $z_0$ 取得，则 $z_0 omega'(z_0)/omega(z_0)$ 为实数且不小于 $m$。把它与 $op("Re") p > 0$ 的条件结合，即得 Nunokawa 引理，它控制 $p(z_0) != 0$ 时 $z_0 p'(z_0)/p(z_0)$ 的取值。

#theorem[Grunsky 不等式][
设 $f in cal(S)$，$omega_(p q)$ 为 $f$ 的 Grunsky 系数。则对任意 $M >= 1$ 与 $x_p in bb(C)$（$1 <= p <= M$），
$ sum_(q=1)^infinity q abs( sum_(p=1)^M omega_(p q) x_p )^2 <= sum_(p=1)^M abs(x_p)^2 / p $
并且当 $sum_(p >= 1) abs(x_p)^2 / p < infinity$ 时，相应的无穷二次型收敛并满足同一不等式。特别地，$sum_(q >= 1) q abs(omega_(p q))^2 <= 1/p$。
]
#proof[把 Grunsky 核与有限 Faber 多项式测试函数作内积，用带绕数权的有向面积公式与 Parseval 恒等式把二次型写成非负面积；再令 $M -> infinity$ 得到无穷形式。]

对 $f in cal(S)$ 可取奇平方根提升 $h in cal(S)$，使 $h(z)^2 = f(z^2)$。奇函数的偶数阶 Taylor 系数以及 $p + q$ 为奇数的 Grunsky 系数都消失，于是上述不等式化为只含奇数指标的形式，其低阶截断给出 $abs(omega_(1 1))^2 + 3 abs(omega_(1 3))^2 + 5 abs(omega_(1 5))^2 + 7 abs(omega_(1 7))^2 <= 1$。Lebedev 的关系式把 $f$ 的系数与 $h$ 的 Grunsky 系数联系起来，例如 $a_2(f) = 2 omega_(1 1)(h)$，$a_4(f) = 2 omega_(3 3)(h) + 8 omega_(1 1)(h) omega_(1 3)(h) + 10/3 omega_(1 1)(h)^3$，高阶关系式具有同样的多项式形式。

#theorem[从属原理的积分均值不等式][
设 $f$ 从属于 $g$。则对 $0 < r < 1$ 有圆周均方不等式
$ 1/(2 pi) integral_0^(2 pi) abs(f(r e^(i theta)))^2 dif theta <= 1/(2 pi) integral_0^(2 pi) abs(g(r e^(i theta)))^2 dif theta $
若 $g$ 在闭圆盘上无零点，则对任意 $r > 0$ 有相应的 $L^r$ 积分均值不等式。对 Taylor 系数还有 $sum_(k=0)^n abs(a_k(f))^2 <= sum_(k=0)^n abs(a_k(g))^2$。
]
#proof[先对闭圆盘上连续、圆盘内全纯的函数建立 Poisson–Herglotz 平方模优超，再用径向极限过渡到一般情形；系数不等式由圆周均方恒等式逐次截断得到。]

优超关系是更一般的乘法形式：若 $f = psi g$，其中 $psi$ 全纯且模不超过 $1$，则 $abs(f(z)) <= abs(g(z))$；MacGregor 定理断言，当 $g(0) = 0$ 且 $r <= sqrt(2) - 1$ 时有 $sup_(abs(z) <= r) abs(f'(z)) <= sup_(abs(z) <= r) abs(g'(z))$，而半径 $sqrt(2) - 1$ 是精确的。线性微分从属方面，Hallenbeck–Ruscheweyh 变换 $q(z) = sum_(n >= 0) mu/(mu + n) a_n z^n$（$op("Re") mu >= 0$，$mu != 0$）满足 $q + mu^(-1) z q' = h$；当 $h$ 凸且单叶时 $q$ 仍凸且单叶，并且它是所有满足 $phi + mu^(-1) z phi'$ 从属于 $h$ 的全纯解的最佳控制。

#theorem[单叶函数的系数估计][
对 $f in cal(S)$ 有 $abs(a_n) <= n$（$n >= 1$），而旋转 Koebe 函数 $k_theta(z) = z/(1 - e^(i theta) z)^2$ 满足 $a_(n+1)(k_theta) = (n+1) e^(i n theta)$，故界是精确的。此外有 $abs(a_2 a_4 - a_3^2) <= 15/11$ 与 $abs(a_3 a_5 - a_4^2) <= 3$；当 $a_2 = 0$ 时后一界改进为 $2$，并有 $abs(a_5) <= 3/4 + 1/sqrt(7)$。
]
#proof[第一部分是 de Branges 定理的系数形式。其余各界由 Gronwall 面积定理作用于外部反演 $g(zeta) = 1/f(1/zeta)$ 及其奇平方根提升所得到的有限项面积不等式，再配合平方和估计推出。]

对数系数 $gamma_n$ 定义为 $(1/2) log (f(z)/z)$ 的第 $n$ 个 Taylor 系数，其低阶显式公式为 $gamma_1 = a_2/2$、$gamma_3 = (a_4 - a_2 a_3 + a_2^3/3)/2$，Koebe 函数则满足 $gamma_n = 1/n$。相应的对数 Hankel 行列式为 $H_(2,1)(F_f/2) = (a_2^4 - 12 a_3^2 + 12 a_2 a_4)/48$，并在旋转 $f_theta(z) = e^(-i theta) f(e^(i theta) z)$ 下按 $e^(4 i theta)$ 变换。局部逆函数的系数为 $A_2 = -a_2$、$A_4 = 5 a_2 a_3 - 5 a_2^3 - a_4$，其三阶 Hankel 行列式有显式公式，Koebe 函数的相应值为 $1$。

#theorem[二次圆盘泛函的精确值][
对实数 $a, b, c$ 令 $Y(a, b, c) = max_(abs(z) <= 1) (abs(a + b z + c z^2) + 1 - abs(z)^2)$。则最大值在闭单位圆盘上取到，且当 $0 <= a c$ 时
$ Y(a, b, c) = cases(abs(a) + abs(b) + abs(c) & "若" 2(1 - abs(c)) <= abs(b), 1 + abs(a) + b^2/(4(1 - abs(c))) & "若" abs(b) < 2(1 - abs(c))) $
当 $a c < 0$ 时，$Y(a, b, c)$ 由另一分段公式给出，其中用到按 $abs(c)(abs(b) + 4 abs(a)) <= abs(a b)$、$abs(a b) <= abs(c)(abs(b) - 4 abs(a))$ 与其余情形分别取 $abs(a) + abs(b) - abs(c)$、$-abs(a) + abs(b) + abs(c)$ 与 $(abs(a) + abs(c)) sqrt(1 - b^2/(4 a c))$ 的辅助量。
]
#proof[把极值点分为边界与内部两类：边界上由三角不等式给出系数绝对值之和，内部临界点给出二次型的极值；两类的分界恰为 $abs(b) = 2(1 - abs(c))$，而符号条件 $0 <= a c$ 保证候选值的大小关系一致。]

该泛函在同时取负与把 $b$ 换成 $-b$ 时不变，并且 $1 + abs(a) <= Y(a, b, c)$；开圆盘上的上确界与闭圆盘上的相同。符号条件不可去：$(a, b, c) = (1, 2, -1)$ 满足边界型条件，但 $Y(1, 2, -1) < abs(1) + abs(2) + abs(-1)$。具体算例为 $Y(1/2, 1, 1/4) = 11/6$（在 $z = 2/3$ 取到）、$Y(1, 1, 1) = 3$ 与 $Y(-2, 3, 1/4) = 19/4$。

凸性与星形性方面，解析凸类由 $f' != 0$ 与 $op("Re")(1 + z f''(z)/f'(z)) > 0$ 定义，其中函数均单叶且像为凸集；Marx–Strohhäcker 定理给出凸类含于阶为 $1/2$ 的星形类。Ma–Minda 类用从属条件 $1 + z f''/f'$ 从属于给定函数 $Phi$ 来定义，并由 $Phi$ 与 Carathéodory 函数复合所得的一阶微分方程实现；Alexander 积分变换 $I[f](z) = integral_0^z f(t)/t dif t$ 在两类之间起转换作用，其 Taylor 系数为 $a_n/n$。旋转有界转向函数类满足精确的系数界 $abs(a_n) <= 2(1 - beta)/n$（$n >= 2$），极值由对数函数给出。Carathéodory 类则由 Leverenz 的 Hermite 二次型条件刻画；阶为 $rho$ 的类通过仿射变换归约到 $cal(P)$，Pinchuk–Padmanabhan 类恰由两个 Carathéodory 函数的线性组合刻画。Schwarz 类的二阶系数界为 $abs(c_2) <= 1 - abs(c_1)^2$，三阶系数由 Prokhorov–Szynal 在相应参数区域内的不等式控制。Maclaurin 部分和的实部下界由 Silverman 定理给出，其条件为高阶系数绝对值之和受 $1/K$ 控制。
