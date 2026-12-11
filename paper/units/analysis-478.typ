== 算子值域、de Branges–Rovnyak 空间与柱函数渐近

设 $E$、$F$ 为复 Hilbert 空间，$A : E -> F$ 为有界线性算子。代数像 $A(E)$ 一般不是闭子空间，但可以赋予 Hilbert 结构。

#definition[算子值域][
  $A$ 的算子值域 $cal(M)(A)$ 是 $F$ 中属于 $A(E)$ 的向量全体，其范数定义为原像范数的最小值。典范映射 $op("ker")(A)^perp -> cal(M)(A)$ 是线性等距同构，而包含映射 $cal(M)(A) -> F$ 的算子范数不超过 $norm(A)$。
]

因此当 $norm(A) <= 1$ 时该包含是压缩的。若 $T$ 是 $F$ 上的有界算子，并在算子序下满足 $T A A^* T^* <= c^2 A A^*$，则 $T$ 可提升为 $cal(M)(A)$ 上范数不超过 $c$ 的自同态，且与包含映射交织。

对压缩算子 $T : E -> F$，记 $D_T = (I - T T^*)^(1/2)$ 与 $D_(T^*) = (I - T^* T)^(1/2)$。二者满足 $T^* D_T = D_(T^*) T^*$ 及 $D_T T = T D_(T^*)$。

#theorem[缺陷恒等式][
  设 $norm(T) <= 1$，$v in F$，$x in E$，则
  $ norm(D_T v + T x)^2 + norm(T^* v - D_(T^*) x)^2 = norm(v)^2 + norm(x)^2 $。
  特别地，$ norm(D_T v + T x)^2 - norm(x)^2 <= norm(v)^2 $。
]
#proof[将两边展开为内积，利用 $D_T^2 = I - T T^*$、$D_(T^*)^2 = I - T^* T$ 以及上述交织关系，交叉项相消。]

设 $b$ 为单位圆盘 $bb(D)$ 上的 Schur 函数，$T_b$ 为 Hardy 空间 $H^2(bb(T))$ 上符号为 $b$ 的解析 Toeplitz 算子。de Branges–Rovnyak 空间定义为 $cal(H)(b) = cal(M)((I - T_b T_b^*)^(1/2))$，其包含映射 $iota_b$ 是压缩，再生核为 $k_w^b = iota_b^* k_w$。$S^*$ 在 $cal(H)(b)$ 上的限制给出压缩的后向移位 $X_b$；对 $w in bb(D)$，差商算子 $Q_w = (I - w X_b)^(-1) X_b$ 满足 $(z - w)(Q_w f)(z) = f(z) - f(w)$。当 $b$ 为内函数时，$cal(H)(b)$ 等距同构于模型空间 $(b H^2)^perp$。

#theorem[极端点与毕达哥拉斯对][
  设 $b$ 属于 $H^infinity(bb(D))$ 的闭单位球，$b^*$ 为其径向边值。则 $b$ 是该球的极端点，当且仅当
  $ integral_(bb(T)) -op("log")(1 - norm(b^*)^2) dif t = infinity $。
  非极端的 $b$ 恰有唯一的外函数 $a$ 与之构成毕达哥拉斯对，即 $a(0) > 0$ 且 $norm(a^*)^2 + norm(b^*)^2 = 1$ 几乎处处成立。
]
#proof[极端性等价于不存在非零的 $h in H^infinity$ 使 $b plus.minus h$ 仍为 Schur 函数，这由 $1 - norm(b^*)^2$ 的对数积分是否发散判别；外函数分解的唯一性给出伴侣 $a$ 的唯一性。]

对毕达哥拉斯对 $(a, b)$，Sarason 对空间 $cal(G)_(a, b) = lr(\{ (f, f^+) in H^2 plus.o H^2 | T_b^* f + T_a^* f^+ = 0 \})$ 是闭子空间，第一坐标投影为单射，并且 $cal(G)_(a, b)$ 与 $cal(H)(b)$ 线性等距同构。非极端时 $cal(H)(b)$ 上存在有界前向移位 $S_b$，满足 $X_b S_b = I$ 与
$ X_b^* = S_b - b times.o (S^* b) $；
$op("ker")(X_b - overline(w) I) = bb(C) dot.c k_w$，而 $S_b - w I$ 是 Fredholm 算子且指标为 $-1$。$X_b$ 与 $S_b^*$ 均属于 Cowen–Douglas 类 $B_1(bb(D))$，其曲率由 $b$ 与其外伴侣显式给出，由此得到酉等价分类。多项式在非极端的 $cal(H)(b)$ 中稠密，且
$ norm(z^n)_(cal(H)(b))^2 = 1 + sum_(k=0)^n abs(hat(phi)(k))^2 $，其中 $phi = b/a$。

在边界一侧，若 $b$ 在单位圆周上的点 $zeta$ 处有角导数，其非切向极限为 $w$、角导数为 $L$，则径向 Carathéodory 差商的极限为 $zeta L overline(w)$，且其实部严格为正；特别地，非极端的 Schur 函数的角导数点处该极限严格为正而 $L != 0$。对有理 Schur 函数，角导数的存在可由分子分母在 $zeta$ 处的取值直接判别。另一方面，若存在内点 $omega$ 与常数 $K >= 0$ 使 $norm(u(omega))^2 <= K (norm(u)^2 - norm(T_b u)^2)$ 对所有 $u in H^2$ 成立，则 $b$ 在 $H^infinity$ 闭单位球中不是极端点，这是 Szegő 密度定理的判别形式。

Smirnov 类 $N^+(bb(D))$ 由形如 $phi = psi / chi$（$chi$ 为外函数）的商组成，它与毕达哥拉斯对一一对应，对应关系为 $phi = b/a$；对 $0 < p <= infinity$，$phi in H^p$ 当且仅当 $(1 - norm(b^*)^2)^(-p/2) in L^1(bb(T))$，而边值本质有界时 $phi in H^infinity$ 且范数不超过该界。有理情形由 Fejér–Riesz 定理给出：互素多项式 $p$、$q$（$q$ 在 $bb(D)$ 上无零点）可实现为有理毕达哥拉斯对 $(q/r, p/r)$，其中 $r$ 为外多项式；此时 $cal(H)(b)$ 的成员由 $q$ 在单位圆周上的零点刻画。

#remark[算子值域与原空间的差别][
  算子值域一般不是闭的，其范数严格强于环境空间的范数。例如对角算子 $x |-> (x_n / (n+1))_n$ 在 $ell^2(bb(N))$ 中的值域稠密而不闭，其中存在非零向量 $z$ 使 $0 < norm(z)_(cal(M)(A)) < norm(z)$。这正是 de Branges–Rovnyak 空间在 $H^2$ 中不闭的典型来源。
]

最后考虑柱函数。Weber–Bessel 函数 $Y_nu$ 与 Hankel 函数 $H_nu^(1) = J_nu + i Y_nu$、$H_nu^(2) = J_nu - i Y_nu$ 满足三项递推 $2 nu Y_nu(z) = z Y_(nu-1)(z) + z Y_(nu+1)(z)$ 及 Lommel 恒等式 $J_nu(z) Y_(nu+1)(z) - J_(nu+1)(z) Y_nu(z) = -2/(pi z)$。阶变量的解析性来自对定义级数逐项求导，大自变量渐近来自对积分表示的渐近估计。

#theorem[柱函数的阶与大自变量渐近][
  对固定 $z != 0$，$nu |-> J_nu(z)$ 是整函数；对 $x > 0$，$kappa |-> J_kappa(x)$ 实解析。对 $L > 0$，
  $ J_k(2L) / (L^k / k!) - 1 = O(1/k) $，$quad$ $((partial / partial kappa) J_kappa(2L))_(kappa = k) / (-(op("log") k) L^k / k!) - 1 = O(1/op("log") k)$，
  其中 $k -> infinity$。在右半平面内，$H_nu^(2)(z)$ 与 $J_nu(z)$ 分别具有指数型与余弦型的大自变量渐近，并在整个右半平面上满足形如 $norm(H_nu^(2)(z)) <= C norm(z)^(-1/2) e^(op("Im") z)$ 的整体界。
]
