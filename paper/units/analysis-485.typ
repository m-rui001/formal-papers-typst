== 频率包络：Sobolev 空间上的乘子、微分与 Hardy 代数

设 $E$ 为有限维实向量空间，赋以勒贝格测度，$F$ 为复 Hilbert 空间。对 $s in bb(R)$，记 $H^s(E, F)$ 为 $L^2(E, F)$ 中满足
$ (1 + norm(xi)^2)^(s/2) cal(F) u(xi) in L^2(E, F) $
的函数所成的空间，其范数即该加权函数的 $L^2$ 范数；这里 $cal(F) u$ 表示 $u$ 的 $L^2$ 傅里叶变换。当 $r >= s$ 时有自然包含 $H^r(E, F) arrow.r.hook H^s(E, F)$，它在傅里叶侧的作用是乘以 $(1 + norm(xi)^2)^((r - s)/2)$。权函数 $1 + norm(xi)^2$ 的幂次刻画了频率的大小：指数越大，对高频成分的惩罚越重。

#definition[傅里叶乘子与相位传播算子][
设 $m in L^infinity(E)$。符号为 $m$ 的傅里叶乘子是 $H^s(E, F)$ 上的有界线性算子 $T_m$，由等式
$ cal(F)(T_m u)(xi) = m(xi) cal(F) u(xi) $
几乎处处确定。若 $omega in C(E, bb(R))$ 且 $t in bb(R)$，则相位传播算子 $"exp"(i t omega(D))$ 是符号为 $e^(i t omega(xi))$ 的乘子，并且是酉算子。
]

乘子的全部信息都记录在符号之中：符号有界保证算子在每个 $H^s(E, F)$ 上有界。因此，频率侧的乘法、截断与相位旋转可以统一地搬到 Sobolev 空间上处理。微分同样如此，它在傅里叶侧表现为乘以线性函数，因而只损失一个阶。

#proposition[方向导数][
对每个 $v in E$，符号 $2 pi i lr(chevron.l xi, v chevron.r) (1 + norm(xi)^2)^(-1/2)$ 定义有界线性算子 $D_v : H^s(E, F) -> H^(s - 1)(E, F)$。当 $E = bb(R)$ 且 $v = 1$ 时，它就是一维微分 $partial_x$；当 $s > 3/2$ 时，该算子与经典微分相容。
]

一般方向上的导数与一维情形完全相同，只是把线性函数换成与该方向的内积。指数 $1/2$ 的衰减恰好补偿一次微分带来的频率增长，因此 $D_v$ 在 $H^s$ 上保持有界；高阶导数以及由它们生成的微分算子可以按同一方式逐次复合得到，其变体无需另行讨论。

#theorem[Sobolev 嵌入与对数凸性][
若 $"dim" E < 2 s$，则 $H^s(E, F)$ 连续嵌入 $L^infinity(E, F)$。又设 $r <= s$，$alpha in [0, 1]$，并令 $theta = (1 - alpha) r + alpha s$，则
$ norm(u)_(H^theta) <= norm(u)_(H^r)^(1 - alpha) norm(u)_(H^s)^alpha. $
]
#proof[嵌入由 $"dim" E < 2 s$ 时权函数 $(1 + norm(xi)^2)^(-s)$ 的可积性与 Cauchy–Schwarz 不等式得到；对数凸性则是对加权 $L^2$ 范数应用 Hölder 不等式的结果。]

实值性也可以在频率侧刻画，这使它与乘子理论自然地结合起来：函数取实值，当且仅当其傅里叶变换关于原点共轭对称。

#definition[实值元素][
称 $u in H^s(E)$ 为实值的，若其 $L^2$ 傅里叶变换几乎处处满足 $overline(cal(F) u(xi)) = cal(F) u(-xi)$。实值元素全体构成 $H^s(E)$ 的实向量子空间。
]

若乘子的符号满足 $overline(m(xi)) = m(-xi)$ 几乎处处，则 $T_m$ 保持实值性。特别地，色散关系 $omega$ 为奇函数时，相位传播算子保持实值性，因为此时符号 $e^(i t omega(xi))$ 本身关于原点共轭对称。

在一维情形，取符号函数为乘子即得 Hilbert 变换，并由此得到 Hardy 投影。

#definition[Hilbert 变换与 Hardy 投影][
$H^s(bb(R))$ 上的 Hilbert 变换 $cal(H)$ 是符号为 $-i op("sgn")(xi)$ 的傅里叶乘子。令
$ P_+ = (1/2)(I + i cal(H)), quad P_- = (1/2)(I - i cal(H)), $
分别称为正、负频率投影。由符号直接算出 $cal(H)^2 = -I$、$P_+ + P_- = I$ 与 $P_+ P_- = 0$，故二者是互补的投影。
]

#theorem[Hardy 代数与二次恒等式][
设 $s > 1/2$，则逐点乘法是 $H^s(bb(R))$ 上的连续双线性运算，且正频率部分在乘法下封闭：
$ P_-(P_+ u dot P_+ v) = 0. $
当 $s > 3/2$ 时，微分对乘法满足 Leibniz 法则。又设 $r > 1/2$ 且 $g in H^r(bb(R))$，则
$ g dot cal(H) g = (-i)(P_+ g)^2 + i (P_- g)^2, $
特别地 $P_+(g dot cal(H) g) = (-i)(P_+ g)^2$。
]
#proof[在傅里叶侧，$P_+$ 的符号是正半轴的示性函数，故正频率函数的乘积仍为正频率函数。二次恒等式由展开 $g = P_+ g + P_- g$ 得到：$cal(H)$ 在正、负频率上分别等于 $-i$ 与 $i$，而交叉项由乘法的交换律相消。
]

上述恒等式表明，Hilbert 变换与逐点乘法的组合在二次项上可以完全由正、负频率部分表出；这正是 Hardy 代数结构在 Sobolev 空间中的体现。
