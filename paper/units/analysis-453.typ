== 单位圆盘上的单叶函数理论

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘。记 $cal(A)$ 为 $bb(D)$ 上全纯并满足 $f(0) = 0$、$f'(0) = 1$ 的函数类，$cal(S)$ 为其中的单叶函数类；对 $f in cal(A)$，以 $a_n = f^((n))(0) / n!$ 表示它在原点的 Taylor 系数。

#definition[基本函数类][
$cal(P)$ 为 $bb(D)$ 上满足 $p(0) = 1$ 且 $op("Re") p(z) > 0$ 的全纯函数类，$Omega$ 为满足 $omega(0) = 0$ 且 $abs(omega(z)) <= abs(z)$ 的全纯函数类。若存在 $omega in Omega$ 使 $F(z) = G(omega(z))$ 在 $bb(D)$ 上成立，则称 $F$ 从属于 $G$，记作 $F prec G$。凸函数类由 $op("Re")(1 + z f''(z) / f'(z)) > 0$ 刻画；把右端分别换成 $alpha$ 与 $mu$，便得到 $alpha$ 阶星形函数类与 $mu$ 阶凸函数类，其中星形情形的条件为 $op("Re")(z f'(z) / f(z)) > alpha$。近凸函数是指存在凸函数 $g$ 使 $op("Re")(f'(z) / g'(z)) > 0$ 的函数。
]

#lemma[Jack 引理与 Dieudonné 不等式][
设 $q$ 在包含闭圆盘 $lr([ abs(z) <= r ])$ 的开集上全纯，$q(0) = 0$，且 $abs(q)$ 在圆周 $abs(z) = r$ 上某点 $z_0$ 处取非零最大值。则存在实数 $k$ 使
$ z_0 q'(z_0) = k q(z_0) , $
特别地 $abs(q(z_0)) <= r abs(q'(z_0))$。对任意 $omega in Omega$ 与 $z in bb(D)$，还有
$ abs(z omega'(z) - omega(z)) <= frac(abs(z)^2 - abs(omega(z))^2, 1 - abs(z)^2) , $
且等号在 $omega(z) = z^2$ 的径向上成立。
]
#proof[在最大值点处对 $q$ 作边界分析，可得 $z_0 q'(z_0)$ 与 $q(z_0)$ 同向；第二个不等式由 Schwarz–Pick 引理作用于 $omega$ 后整理而得。]

#theorem[微分从属原理][
设 $h$ 为 $bb(D)$ 上的凸单叶函数，$h(0) = 1$，$eta != 0$，且 $op("Re")(eta h(z) + mu) > 0$。设 $p$ 在 $bb(D)$ 上全纯，$p(0) = 1$，并且
$ p(z) + frac(z p'(z), eta p(z) + mu) prec h(z) . $
则 $p prec q$，其中 $q$ 是 Briot–Bouquet 方程
$ q(z) + frac(z q'(z), eta q(z) + mu) = h(z) $
在 $bb(D)$ 上的全纯解。该解存在且唯一，并可写成指数核的积分表示。对含二阶导数的微分算子 $psi(p(z), z p'(z), z^2 p''(z), z)$，在相应的边界容许条件下结论同样成立。
]
#proof[在 $p$ 首次越出 $q(bb(D))$ 的接触点处应用 Jack 引理，此时微分表达式落入 $h(bb(D))$ 的补集，与边界容许条件矛盾。解的存在唯一性由积分表示与系数递推给出。]

#theorem[Study 凸性判别][
设 $F$ 在 $bb(D)$ 上全纯且 $F'(z) != 0$。则 $F(bb(D))$ 为凸集，当且仅当 $F$ 在 $bb(D)$ 上单射并且
$ op("Re")(1 + frac(z F''(z), F'(z))) > 0 , quad z in bb(D) . $
单射性本身不足以保证像为凸集：$z mapsto (1 + z)^2$ 在 $bb(D)$ 上单射，但像不是凸集。
]
#proof[正向由各同心子圆盘像的凸性及支撑半平面不等式取极限得到；反向把凸像的支撑条件局部化到每个子圆盘，再令半径趋于 $1$。]

#theorem[Grunsky 系数与 Faber–Grunsky 恒等式][
设 $f in cal(S)$，令
$ L_f(t, z) = log frac(f(t) - f(z), t - z) , quad L_f(0, 0) = 0 . $
则 $L_f$ 在 $bb(D) times bb(D)$ 上联合全纯，关于 $(t, z)$ 对称，并且
$ L_f(t, z) = sum_(p, q >= 0) omega_(p, q)(f) t^p z^q , quad omega_(p, q)(f) = omega_(q, p)(f) . $
若
$ frac(1, f(z)) = frac(1, z) + sum_(k >= 0) c_k z^k , $
则 $c_0 = -a_2$、$c_1 = a_2^2 - a_3$，且 $c_k = -omega_(1, k)$ 对一切 $k$ 成立；更一般地，以 $1/f$ 代入 Faber–Grunsky 生成函数所得展开的系数恰为 $-m omega_(m, q)$。
]
#proof[差商在双圆盘上无零点，其对数可由沿径向的差商导数积分显式构造，由此得到联合全纯性与对称性；把 $1/f$ 的 Laurent 展开代入生成函数并比较系数即得两个恒等式。]

#corollary[系数估计][
对 $f in cal(S)$ 有 $abs(a_3 - a_2^2) <= 1$，等号在 Koebe 函数处取得。对 $p in cal(P)$ 有
$ abs(frac(p''(0), 2) - frac(p'(0)^2, 2)) <= 2 - frac(abs(p'(0))^2, 2) , $
而 $cal(P)$ 的前四阶系数可由闭单位圆盘中的参数逐阶表示，相应的一阶、二阶与三阶极值函数由这些参数唯一确定。对 $alpha$ 阶星形函数，
$ abs(a_n) <= product_(k=2)^n frac(k - 2 alpha, k - 1) , $
且存在一个函数在所有阶上同时取等号。
]
#proof[第一个不等式由 Grunsky 列平方和估计与 $omega_(1,1) = a_3 - a_2^2$ 得到；星形函数的界则由圆周上的 Parseval 恒等式与从属乘积的系数不等式推出。]

这些类之间由积分算子与组合算子相互连接。Mocanu 的 $alpha$-凸组合算子
$ (1 - alpha) frac(z f'(z), f(z)) + alpha (1 + frac(z f''(z), f'(z))) $
保持全纯性，其第二、三阶系数分别为 $(1 + alpha) a_2$ 与 $2 (1 + 2 alpha) a_3 - (1 + 3 alpha) a_2^2$。广义 Bernardi 积分算子
$ (sigma + 1) integral_0^1 u^(sigma - 1) f(u z) dif u $
在 $sigma > -1$ 时保持 $cal(A)$，并满足一阶微分递推。Bazilevič 类由星形函数 $g$、Carathéodory 函数 $p$ 与径向积分核生成，该核满足一阶 Euler 微分方程；星形函数类与凸函数类都是 Bazilevič 类的特例，而 Bazilevič 类中的函数都是单叶函数，近凸函数亦然。圆盘星形条件 $abs(z f'(z) / f(z) - 1) < lambda$ 在 $lambda <= 1$ 时保证单叶性，并给出 $abs(a_2) <= lambda$；其凸性对应物给出 $abs(a_2) <= lambda / 2$。在圆盘内具有单极点 $p in (0, 1)$ 的凹单叶函数，其系数具有精确的上界；极点在原点、像的补集为凸集的亚纯单叶函数则满足 $op("Re")(-(1 + z F''(z) / F'(z))) >= 0$。
