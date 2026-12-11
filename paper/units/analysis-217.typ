== 谱函数的光滑性、Takagi 分解与瞬态增长

设 $cal(S)_n(bb(R))$ 为 $n$ 阶实对称矩阵空间，赋以逐元素上确界范数，$bb(R)^{n times m}$ 中的矩阵取同一范数。

#definition[有序谱数据][对 $A in cal(S)_n(bb(R))$，以 $lambda(A) in bb(R)^n$ 记其特征值按不增顺序排列所得的向量；对 $X in bb(R)^{n times m}$（$m <= n$），以 $s(X) in bb(R)^m$ 记其奇异值按不增顺序排列所得的向量。若 $g : bb(R)^n -> bb(R)$ 在坐标的任意置换下不变，称其为对称不变的；若 $h : bb(R)^m -> bb(R)$ 在坐标置换与任意变号下不变，称其为符号不变的。]

两个实对称矩阵的有序特征值向量相同，当且仅当它们的特征多项式相同；有序特征值之积等于行列式。特征值向量与奇异值向量都连续依赖于矩阵，并且每个 $X$ 有实奇异值分解 $X = U op("Diag")_(n,m)(s(X)) V^T$，其中 $U in O(n)$、$V in O(m)$。

#theorem[对称谱函数的光滑性][设 $g in C^p(bb(R)^n, bb(R))$ 对称不变，$p in bb(N) union \{infinity\}$。则 $A |-> g(lambda(A))$ 是 $cal(S)_n(bb(R))$ 上的 $C^p$ 函数。]

#proof[紧支情形是核心：光滑轨道 Fourier 核给出 $C^infinity$ 情形，Šilhavý 的齐次 $r$ 阶导数估计（由 Givens 旋转交换子的差商积分得到）给出任意有限阶情形，再用对称化磨光与截断过渡到一般函数。]

局部形式同样成立：若 $g$ 在 $lambda(A_0)$ 的置换稳定子下局部不变，则 $g compose lambda$ 在 $A_0$ 处为 $C^p$ 当且仅当 $g$ 在 $lambda(A_0)$ 处为 $C^p$；这一结论对任意有限指标集以及经连续线性等价得到的任意实赋范模型都成立。

#proposition[奇异值函数的光滑性][设 $m <= n$，$h in C^p(bb(R)^m, bb(R))$ 符号不变。则 $X |-> h(s(X))$ 是 $bb(R)^{n times m}$ 上的 $C^p$ 函数，其局部与逐点形式与对称情形相同。]

#proof[Jordan–Wielandt 扩张 $X |-> mat(delim: "(", 0, X; X^T, 0)$ 把 $bb(R)^{n times m}$ 线性连续地嵌入 $cal(S)_(n+m)$，其特征值由 $s(X)$、$-s(X)$ 与 $n - m$ 个零组成，于是符号不变函数沿相应的符号嵌入延拓为对称不变函数。]

上述假设都是锐的：$cal(S)_2(bb(R))$ 上的最大特征值在零矩阵处不可微；$bb(R)^2$ 上的坐标投影光滑但不对称不变，复合后在原点不可微；若 $n = 1 < 2 = m$，则符号不变的 $h(y_1, y_2) = abs(y_1 y_2)$ 给出恒为零的光滑复合，$h$ 自身却在原点不可微。

#theorem[Autonne–Takagi 分解][设 $T in M_n(bb(C))$ 满足 $T^T = T$。则存在酉矩阵 $U$ 与非负不增的 $d in bb(R)^n$，使 $T = U op("diag")(d) U^T$；$d$ 恰为 $T$ 的奇异值向量。]

#proof[对 $T$ 的奇异值分解作相位修正，把左右奇异向量调整为同一酉矩阵的列；复对称酉矩阵的实正交相位合同刻画保证了这一步可以完成。]

若 $op("rank") T = r$，则 $d$ 的前 $r$ 个分量为正，其余为零。对 $T$ 的任意有序奇异值分解 $T = U op("diag")(d) V^H$，前 $r$ 列给出的信号子空间外积 $P = U_1 V_1^H$ 与分解的选取无关，它是复对称的秩 $r$ 部分等距且为收缩；在零空间上叠加任意酉旋转仍给出这样的对齐，相应的迹配对等于 $r$ 个非零奇异值之和。复对称酉矩阵恰为实正交相位合同 $V op("diag")(e^{i theta}) V^T$；它属于实对称矩阵的 Cayley 变换的像，当且仅当 $det(1 + Theta)$ 可逆。对称化外积 $T = f g^H + (f g^H)^T$ 的奇异值之和为 $2 norm(f)_2 norm(g)_2$，且存在复对称酉矩阵 $Theta_0$ 使 $abs(op("Re")(overline(f)^T Theta_0 g)) = norm(f)_2 norm(g)_2$。

以下设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$A in M_n(bb(K))$。其谱横坐标为 $alpha(A) = sup_(mu in sigma(A)) op("Re") mu$，其反应性为 $r(A) = sup_(norm(x)_2 = 1) op("Re")(overline(x)^T A x)$；若 $r(A) > 0$，称 $A$ 为反应性的。

#theorem[瞬态增长的包络][对一切 $t >= 0$，$norm(e^{t A}) <= e^{t r(A)}$ 且 $e^{t alpha(A)} <= norm(e^{t A})$。并且 $lim_(t -> 0^+) frac(norm(e^{t A}) - 1, t) = lim_(t -> 0^+) frac(log norm(e^{t A}), t) = r(A)$，而 $lim_(t -> +infinity) frac(log norm(e^{t A}), t) = alpha(A)$。]

#proof[上界是数值值域给出的对数范数估计，下界由谱半径控制；$t -> 0^+$ 时的两个极限是 $e^{t A}$ 在原点处的方向导数，$t -> infinity$ 时的极限由谱投影的 Laplace 表示得到。]

因此 $A$ 为反应性的当且仅当存在 $t > 0$ 使 $norm(e^{t A}) > 1$；实矩阵为 Hurwitz 稳定的当且仅当 $alpha(A) < 0$，为耗散的当且仅当 $r(A) <= 0$。

对复方阵 $A in M_N(bb(C))$ 与 $epsilon > 0$，开 $epsilon$-伪谱定义为 $Lambda_epsilon(A) = lr(\{ z in bb(C) | z in sigma(A) or norm((z 1 - A)^(-1)) > epsilon^(-1) \})$。它也可以刻画为存在单位向量 $x$ 使 $norm((z 1 - A) x) < epsilon$，或存在范数小于 $epsilon$ 的扰动 $E$ 使 $z in sigma(A + E)$；它总是开、有界且非空。

#theorem[Kreiss 矩阵定理][记 $alpha_epsilon(A) = sup_(z in Lambda_epsilon(A)) op("Re") z$ 与 $cal(K)(A) = sup_(epsilon > 0) alpha_epsilon(A) / epsilon$。若 $cal(K)(A) < infinity$，则对一切 $t >= 0$ 有 $norm(e^{t A}) <= e N cal(K)(A)$；$A$ 为 Hurwitz 稳定时同样成立。]

#proof[关键是预解式的 Laplace 变换界与 Spijker 的预解积分不等式，后者把半群范数化为右半平面上预解式范数的积分，再由 Kreiss 比值控制。]

在 Kreiss 比值有界时，$cal(K)(A) = sup_(op("Re") z > 0) op("Re") z norm((z 1 - A)^(-1))$；若 $cal(K)(A) > 1$，则存在 $t > 0$ 使 $norm(e^{t A}) > 1$。数值值域给出 $alpha_epsilon(A) <= r(A) + epsilon$，以及当 $op("Re") z > r(A)$ 时 $norm((z 1 - A)^(-1)) <= (op("Re") z - r(A))^(-1)$。矩阵 $A$ 正规当且仅当对一切 $epsilon > 0$，$Lambda_epsilon(A)$ 等于以各特征值为心、半径 $epsilon$ 的开圆盘之并，此时预解式范数等于到谱的距离的倒数。伪谱的每个连通分支至少含一个特征值，故分支数不超过 $N$；二阶对角阵在 $epsilon = 1$ 时有两个分支，在 $epsilon = 3$ 时合并为一个，而二阶幂零 Jordan 块的伪谱严格大于其谱邻域。

二阶情形可以写成显式公式：上三角矩阵的指数由对角元的差商给出，对角元相同时退化为 Jordan 公式，二阶 Kreiss 界则改进为 $norm(e^{t A}) <= 2 e cal(K)(A)$。对实矩阵 $M = mat(delim: "(", a, b; c, d)$，有

$ r(M) = frac(a + d + sqrt((a - d)^2 + (b + c)^2), 2) $

故 $M$ 为反应性的当且仅当 $a + d > 0$ 或 $a d - (b + c)^2 / 4 < 0$；它既 Hurwitz 稳定又为反应性的，当且仅当 $a + d < 0$、$a d - b c > 0$ 且 $a d - (b + c)^2 / 4 < 0$。
