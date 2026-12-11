== 增生算子、纤维化谱理论与含时传播子

设 $H$ 为实内积空间，$T$ 是 $H$ 上的部分线性映射，其定义域记作 $op("dom") T$。增生性要求 $T$ 与恒等算子在定义域上夹出的内积非负。

#definition[增生算子与 m-增生算子][
称 $T$ 为增生的，若对每个 $x in op("dom") T$ 都有 $0 <= lr(chevron.l x, T x chevron.r)$。称 $T$ 为 m-增生的，若 $T$ 增生，并且存在 $lambda > 0$ 使 $T + lambda I$ 满射。
]

增生性恰好等价于 $-T$ 的耗散性，因而实 Hilbert 空间上的 m-增生理论可以从耗散半群的观点得到。

#theorem[m-增生算子的基本性质][
设 $H$ 为实 Hilbert 空间，$T$ 为 m-增生算子。则 $op("dom") T$ 在 $H$ 中稠密，$T$ 为闭算子；对每个 $lambda > 0$，$T + lambda I$ 满射，$-lambda$ 属于 $T$ 的预解集，且 $norm((T + lambda I)^(-1)) <= lambda^(-1)$。对 $epsilon > 0$，算子 $(1 + epsilon T)^(-1)$ 是压缩，在定义域上与 $T$ 交换，并在 $epsilon -> 0^+$ 时强收敛于恒等算子。又 $T$ 的伴随 $T^dagger$ 增生；反之，若 $T$ 稠定、闭，且 $T$ 与 $T^dagger$ 皆增生，则 $T$ 是 m-增生算子。
]

#proof[
把增生性改写为 $-T$ 的耗散性后，预解式的压缩估计由内积展开直接得到；稠密性与闭性来自伴随算子的增生性，最后的刻画是同一论证的逆向。
]

稠密定义的增生算子总是可闭化的。若 $T - c I$ 对某个 $c > 0$ 为 m-增生算子，则 $0$ 属于 $T$ 的预解集，且 $T^(-1)$ 的范数不超过 $c^(-1)$；m-增生算子也没有真增生扩张。

下面转向复 Hilbert 空间，设 $B : bb(R) -> op("B")(H)$ 是依算子范数连续的算子族。

#definition[含时传播子][
由 Dyson 级数定义
$ U_B(t, s) = sum_(n = 0)^infinity (-i)^n integral_(Delta_n(t, s)) B(tau_n) ... B(tau_1) dif tau_1 ... dif tau_n, $
其中 $Delta_n(t, s)$ 是 $s$ 与 $t$ 之间的有序单纯形，$n = 0$ 时该积分为恒等算子。
]

#theorem[传播子的性质][
映射 $(t, s) |-> U_B(t, s)$ 依算子范数联合连续，并且
$ partial_t U_B(t, s) = -i B(t) U_B(t, s), quad partial_s U_B(t, s) = i U_B(t, s) B(s). $
它满足 Volterra–Dyson 积分方程 $U_B(t, s) = 1 - i integral_s^t B(tau) U_B(tau, s) dif tau$ 与群胚律 $U_B(t, r) U_B(r, s) = U_B(t, s)$。若每个 $B(t)$ 自伴，则 $U_B(t, s)^* = U_B(s, t)$，因而 $U_B(t, s)$ 保持内积并且是等距算子。
]

#proof[
级数的各项由有界算子的连续性控制，逐项求导给出两个微分方程；群胚律与伴随关系则由级数的拼接与反向积分得到。
]

方程 $i partial_t psi(t) = B(t) psi(t)$ 的可微解是唯一的，并由 $psi(t) = U_B(t, s) psi(s)$ 给出。对两个连续族 $B_1, B_2$，Duhamel 公式
$ U_(B_1)(t, s) - U_(B_2)(t, s) = -i integral_s^t U_(B_1)(t, tau) (B_1(tau) - B_2(tau)) U_(B_2)(tau, s) dif tau $
说明传播子如何依赖生成元。

在谱的一侧，设 $T_0$ 是非负自伴算子并令 $A = T_0 + 1$。由谱演算得到的 $A^(1/2)$ 是参考半幂，其定义域 $Q = op("dom")(A^(1/2))$ 是参考形式域；有界算子 $R_A = A^(-1/2)$ 自伴、为正且是压缩，其值域含于 $Q$，并且 $A^(1/2) R_A x = x$，$R_A A^(1/2) u = u$。$T_0 + 1$ 的谱测度支集落在 $[1, infinity)$ 内，而自伴算子平移 $mu$ 时其谱测度随之平移。

#theorem[参考二次型的估计][
对每个 $u in Q$ 有 $norm(u) <= norm(A^(1/2) u)$，对每个 $w in Q$ 有 $norm(w)^2 <= norm(R_A w) norm(A^(1/2) w)$。若 $y in H$ 满足对所有 $z in Q$ 都有 $abs(lr(chevron.l A^(1/2) z, y chevron.r)) <= M norm(z)$，其中 $M >= 0$，则 $y in Q$ 且 $norm(A^(1/2) y) <= M$。
]

#proof[
前两个不等式由 $A >= 1$ 及 $R_A$ 的谱表示得到；最后一条把 $z |-> lr(chevron.l A^(1/2) z, y chevron.r)$ 看作 $Q$ 上的有界泛函，应用 Riesz 表示定理。
]

最后考虑纤维化情形。给定 $bb(R)$ 上的 Borel 谱测度 $P$ 与 Borel 集 $U$，局部绝对连续谱子空间由这样的向量 $psi$ 组成：其对角谱测度限制在 $U$ 上关于 Lebesgue 测度绝对连续；这是一个闭线性子空间。局部化时反复使用的是截断预解符号，即在 $r$ 的 $epsilon$-邻域之外等于 $(r - t)^(-1)$、在其内为零的有界 Borel 函数。

#definition[常纤维直积分算子][
设 $(M, mu)$ 为测度空间，$A(m)$ 是 $H'$ 上的一族部分线性算子。直积分算子（常纤维时记作 $A(m)$ 沿 $mu$ 的直积分）把 $f in L^2(M, H'; mu)$ 映为 $m |-> A(m) f(m)$；其定义域取为极大的，即由使 $m |-> A(m) f(m)$ 仍平方可积的那些 $f$ 组成。
]

直积分算子的对称性由纤维逐点检验；谱一侧则用辅助的谱测度族，即在 $A(m)$ 自伴处取其谱测度、其余处取 $0$ 处的 Dirac 谱测度。
