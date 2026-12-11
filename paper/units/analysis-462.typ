== 涡丝的副法向流与 Hasimoto 变换

设 $L > 0$，记 $bb(T)_L = bb(R) slash (L bb(Z))$。对 $u, v in bb(R)^3$，以 $norm(u)$ 记欧氏范数，以 $u times v$ 记叉积。把 $bb(R)^3$ 逐分量地嵌入 $bb(C)^3$，并对 $N in bb(C)^3$ 逐分量取实部与虚部，记作 $op("Re") N$ 与 $op("Im") N$。称 $N$ 为复标准正交对，如果 $op("Re") N$ 与 $op("Im") N$ 是 $bb(R)^3$ 中互相正交的单位向量；它与单位向量 $T$ 构成右手定向的标准正交标架，如果 $(T, op("Re") N, op("Im") N)$ 是标准正交三元组，并且 $T times op("Re") N = op("Im") N$、$T times op("Im") N = - op("Re") N$。正交变换保持点积与范数，特殊正交变换还与叉积相容：对任意 $Q in "SO"(3)$，有 $(Q u) times (Q v) = Q (u times v)$。复共轭保持复标准正交对。

#definition[Hasimoto 标架方程][
  设 $a in bb(R)$，$psi$ 为时空上的复值函数，$T$ 取值于 $bb(R)^3$，$N$ 取值于 $bb(C)^3$。称 $(T, N)$ 满足 Hasimoto 标架方程，如果在 $t != 0$ 处有
  $ T_x = op("Re")(overline(psi) N), quad N_x = - psi T, $
  以及
  $ T_t = op("Im")(overline(psi_x) N), quad N_t = - i psi_x T - i frac(a^2 - t abs(psi)^2, 2 t) N. $
]

把标架排成矩阵 $F$ 后，上述方程写成 $F_x = F A(psi)$ 与 $F_t = F B(psi, psi_s)$，其中 $A(psi)$、$B(psi, psi_s)$ 是 $frak("so")(3)$ 中的 $3 times 3$ 实矩阵。它们的相容性归结为一条纯代数恒等式，而法平面内的旋转保持切向轴，并使空间矩阵按共轭方式变换；同一套代数还包含 Galilean 推进 $w(t, x) = e^{- i alpha^2 t} u(x - 2 alpha t)$。

#lemma[零曲率恒等式][
  设 $psi$ 满足三次非线性 Schrödinger 方程
  $ i psi_t + psi_(s s) + frac(1, 2) abs(psi)^2 psi = 0. $
  则
  $ A(psi_t) - partial_s B(psi, psi_s) + B(psi, psi_s) A(psi) - A(psi) B(psi, psi_s) = 0. $
]

#proof[将矩阵的各个元素展开，利用 $psi_t$ 的方程与 $abs(psi)^2$ 的乘积法则逐项比较；实部与虚部的等式分别由 $psi$ 的实部和虚部所满足的方程给出。]

周期 Sobolev 空间 $H^s(bb(T)_L, bb(C)^3)$ 中的曲线由 Fourier 系数刻画，实值性等价于 $u_(-n) = overline(u_n)$；当 $s > 1 slash 2$ 时曲线有连续代表，逐点的点积、叉积与数乘都是连续双线性映射，并满足 Leibniz 法则，而叉积还可延拓为 $H^1 times H^0 -> H^0$ 的连续映射。弧长参数化的周期曲线满足 Parseval 型恒等式 $sum_(n in bb(Z)) (2 pi n slash L)^2 norm(u_n)^2 = 1$。分析工具包括一维周期 Gagliardo–Nirenberg 不等式 $norm(u)_(L^infinity)^2 <= 2 norm(u)_(L^2) norm(u_s)_(L^2)$、导数插值 $norm(u_s)_(L^2)^2 <= norm(u)_(L^2) norm(u_(s s))_(L^2)$、Sobolev 范数的中点插值以及积分形式的 Grönwall 不等式。

自由群 $S(t) = e^{i t partial_s^2}$ 在每个 $H^s(bb(T)_L, bb(C))$ 上是酉的，并对 $(t, u)$ 联合连续，从 $H^(s+2)$ 到 $H^s$ 可微。对 $s >= 1$ 有驯服乘积估计
$ norm(a b)_(H^s) <= C_s (norm(a)_(H^s) norm(b)_(H^1) + norm(a)_(H^1) norm(b)_(H^s)) $
以及三次估计 $norm(op("N")(u))_(H^s) <= K_s norm(u)_(H^1)^2 norm(u)_(H^s)$，其中 $op("N")(u) = frac(i, 2) abs(u)^2 u$ 在 $s > 1 slash 2$ 时局部 Lipschitz。

#theorem[周期三次非线性 Schrödinger 方程的整体适定性][
  对任意 $u_0 in H^4(bb(T)_L, bb(C))$，方程 $u_t = i partial_s^2 u + frac(i, 2) abs(u)^2 u$ 存在唯一的整体经典解 $u in C(bb(R), H^4)$，且解连续依赖于初值。对任意 $u_0 in H^2(bb(T)_L, bb(C))$，存在 $u in C(bb(R), H^2)$ 满足同一方程，并在每个紧时间区间上可由 $H^4$ 的整体经典解一致逼近。
]

正向 Hasimoto 变换把每条实值、弧长参数化的周期曲线 $x_0 in H^4(bb(T)_L, bb(R)^3)$ 提升为一个平行的 $"SO"(3)$ 标架，其和乐扭转由初值决定。反过来，对由 $H^4$ 解逼近得到的 $H^2$ 极限，零曲率 Lax 对给出标架的重构，并且在 $k -> infinity$ 的极限过程中保持和乐。

#theorem[周期副法向流的整体存在性][
  设 $L > 0$。对任意实值且弧长参数化的初值 $x_0 in H^4(bb(T)_L, bb(R)^3)$，方程
  $ partial_t x = partial_s x times partial_s^2 x $
  存在整体 $H^4$ 解。
]

#proof[由正向 Hasimoto 变换取标架，用 Lax 对的零曲率表示把标架的演化化为三次非线性 Schrödinger 方程的解，再用上一定理提供的整体 $H^4$ 解及 $H^2$ 逼近，通过标架重构回到原方程。]

#theorem[唯一性][
  在 $H^4$ 类中，周期副法向流具有相同初值的两个解在所有 $t >= 0$ 上相同。因此该流在实值、弧长参数化的初值上是整体适定的。
]

#proof[对两个解之差作 $H^2$ 能量估计，利用弧长参数化与 Sobolev 乘积估计控制非线性项，再用 Grönwall 不等式。]

#corollary[守恒律与圆涡丝][
  若解从弧长参数化的初值出发，则弧长参数化随时间保持，流体冲量 $P[x] = frac(1, 2) integral_0^L x times x_s dif s$ 与曲率能量 $norm(x_(s s)(t))_(L^2)$ 均守恒；该流在 $"SO"(3)$、相移与平移下等变。半径为 $R$ 的圆涡丝 $x^R(s, t) = x_0^R(s) + (t slash R) e_2$ 是周期 $2 pi R$ 上的整体解，并且是相应初值的唯一解。
]

在圆涡丝附近记相对能量为 $E_R[u]$，则沿弧长参数化的解有 $norm(x_(s s)(t))_(L^2)^2 = 2 pi slash R + E_R[x(t) - x^R(t)]$，且相对能量守恒；流体冲量泛函在 $H^1$ 中满足二次稳定性估计。等变性是尖锐的：反射 $op("diag")(1, 1, -1) in "O"(3) without "SO"(3)$ 把圆涡丝的演化变为不满足方程的曲线，而 $2 x_0^R$ 既不满足弧长条件也不满足流方程；初值若不具有实值周期性，则相应的解不存在。
