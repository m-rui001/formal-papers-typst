== 有界形变函数与边界邻域的几何

设 $Omega subset.eq bb(R)^n$ 为开集。矩阵空间 $bb(R)^(N times n)$ 赋予 Frobenius 范数，矩阵值向量测度的全变差由它诱导；转置保持全变差，对称化 $mu mapsto frac(1,2)(mu + mu^T)$ 不增大全变差，密度测度的全变差被密度的范数控制。记 $cal(D)(Omega, bb(R))$ 为光滑紧支检验函数空间。开集上对所有光滑检验函数积分为零的符号 Borel 测度必为零，故测度由检验函数上的取值唯一确定。

#definition[分布导数与 BV 空间][设 $u : bb(R)^n -> bb(R)^N$ 在 $Omega$ 上可积。若矩阵值向量测度 $D u$ 满足
$ integral_Omega u_k(x) partial_j phi(x) dif x = - integral_Omega phi(x) dif (D u)_(k j)(x) $
对一切 $phi in cal(D)(Omega, bb(R))$ 及一切 $k$、$j$ 成立，则称 $D u$ 为 $u$ 的分布导数，并称 $u in "BV"(Omega; bb(R)^N)$。]

用 $C^1$ 检验函数检验与用光滑检验函数检验等价。若 $u : bb(R)^n -> bb(R)^n$，且对称矩阵值测度 $E u$ 满足
$ integral_Omega lr(chevron.l u(x), "div" Phi(x) chevron.r) dif x = - integral_Omega lr(chevron.l Phi(x), dif E u(x) chevron.r) $
对一切对称的 $Phi in cal(D)(Omega, bb(R)^(n times n))$ 成立，则称 $E u$ 为 $u$ 的对称分布导数（应变测度），并称 $u in "BD"(Omega)$，范数取为 $norm(u)_("BD"(Omega)) = norm(u)_(L^1(Omega)) + abs(E u)(Omega)$。若 $u in "BV"(Omega; bb(R)^n)$，则 $E u$ 正是 $D u$ 的对称部分，于是 $u in "BD"(Omega)$，且 $E u$ 的全变差不超过 $D u$ 的全变差。

#definition[弱对称梯度、$"LD"$ 与总对称形变][设 $G : bb(R)^n -> bb(R)^(n times n)$ 局部可积且几乎处处对称。若对一切对称的 $Phi in cal(D)(Omega, bb(R)^(n times n))$ 有
$ integral_Omega lr(chevron.l u, "div" Phi chevron.r) dif x = - integral_Omega lr(chevron.l G, Phi chevron.r) dif x, $
则称 $G$ 为 $u$ 的弱对称梯度，记作 $epsilon(u)$；这样的 $G$ 几乎处处唯一。若 $u$ 与 $epsilon(u)$ 均可积，则称 $u in "LD"(Omega)$，其范数为 $integral_Omega norm(u) dif x + integral_Omega norm(epsilon(u))_"HS" dif x$。$u$ 在 $Omega$ 上的总对称形变定义为
$ abs(E u)(Omega) = op("sup") lr(\{ integral_Omega lr(chevron.l u, "div" Phi chevron.r) dif x | Phi "对称且" norm(Phi)_"HS" <= 1 \}), $
而 $"BD"(Omega)$ 即满足 $u in L^1(Omega)$ 且 $abs(E u)(Omega) < infinity$ 的向量场。]

总对称形变关于 $L^1(Omega)$ 强收敛下半连续，其一致有界性在 $L^1$ 极限下保持。具有弱对称梯度 $G$ 的向量场满足 $abs(E u)(Omega) <= integral_Omega norm(G)_"HS" dif x$，因而 $"LD"(Omega) subset.eq "BD"(Omega)$；分量全变差之和亦控制总对称形变，故 $"BV"(Omega; bb(R)^n) subset.eq "BD"(Omega)$。若 $u$ 有弱 Fréchet 导数，则其对称部分即为弱对称梯度。例如平面单位圆盘上的刚性旋转 $x mapsto (-x_2, x_1)$ 的经典导数处处非零，而其弱对称梯度与总对称形变皆为零；恒等膨胀 $x mapsto x$ 的弱对称梯度为恒等算子，总对称形变严格为正。

#theorem[Riesz–Radon 等价与应变分解][对每个向量场 $u : bb(R)^n -> bb(R)^n$，$u$ 属于以检验张量定义的 $"BD"(Omega)$ 当且仅当它属于以对称分布导数定义的 $"BD"(Omega)$，且两种定义给出的总对称形变相同。此外 $E u$ 唯一分解为
$ E u = E^a u + E^s u, quad E^a u = cal(E)(u)(x) dif x, $
其中密度 $cal(E)(u) in L^1(Omega; "Symm"_n)$ 是 $E u$ 关于 Lebesgue 测度的 Radon–Nikodym 导数，而 $E^s u$ 与 Lebesgue 测度相互奇异。]
#proof[两种定义刻画同一个对偶配对：由向量值测度的 Riesz 表示，把 $u$ 与对称检验张量的配对化为对称矩阵值 Radon 测度，其全变差与检验张量上的上确界一致。分解则对每个矩阵元应用 Radon–Nikodym 定理后拼合。]

在 $"LD"(Omega)$ 上奇异部分恒为零，密度 $cal(E)(u)$ 几乎处处等于 $epsilon(u)$；紧支 $"LD"_0(Omega)$ 场的弱对称梯度均值为零。

#theorem[截断、零延拓与仿射变换][设 $u in "BD"(Omega)$。对光滑函数 $eta$ 有 $eta u in "BD"(Omega)$，且
$ E(eta u) = eta dif E u + (u dot.o nabla eta) dif x, $
其中 $a dot.o b = frac(1,2)(a times.o b + b times.o a)$ 满足 $norm(a dot.o b) <= norm(a) norm(b)$。若 $Omega_1 subset.eq Omega$ 为开集，则 $u$ 在 $Omega_1$ 上的零延拓仍属于 $"BD"(Omega)$。对 $x_0 in bb(R)^n$、$r > 0$ 令 $T(z) = x_0 + r z$，则复合 $u compose T$ 保持有界形变性，全变差按相应比例缩放。]
#proof[乘积法则来自检验函数方向导数的链式法则；零延拓是光滑截断在边界附近趋于零的极限；仿射情形对检验张量作变量替换，并比较两种定义下的全变差。]

转向边界。称非空有界开集 $Omega subset.eq bb(R)^N$（$N >= 1$）为 $C^2$ 区域，如果每个边界点附近都有局部 $C^2$ 边界展平微分同胚。该条件与有界 $C^(2,0)$ 区域等价，并蕴含 $C^(1,1)$ 区域；开球与有界开区间即为 $C^2$ 区域。$C^2$ 区域是正则开集，其闭包与边界都紧。记 $nu(x)$ 为 $C^1$ 区域边界上的内法向单位向量场，它连续、模长为一且与局部坐标的选取无关；开球 $B(c, R)$ 上有 $nu(x) = R^(-1)(c - x)$。到边界的距离沿趋近边界点的单位方向具有由内法向决定的爆破极限。

#theorem[边界领函数][设 $Omega subset.eq bb(R)^N$（$N >= 1$）为有界 $C^2$ 区域。存在领宽 $delta_0 > 0$、边界 $partial Omega$ 的开邻域 $W$（包含宽为 $delta_0$ 的边界带的闭包）以及 $C^2$ 函数 $d : W -> bb(R)$，它在 $Omega$ 内为负、在 $Omega$ 外为正、在 $partial Omega$ 上为零，并在边界附近刻画带符号距离。]
#proof[在每个边界点附近用 $C^2$ 展平坐标把边界写成图像，再以单位分解拼接局部函数；爆破极限给出法向与距离的一阶关系，保证所得函数的光滑性与符号条件。]

最后考虑对称矩阵空间 $"Symm"_n$ 上的泛函。对 $f : "Symm"_n -> bb(R)$ 与 $u_0 in "LD"(Omega)$，记 $cal(F)(w) = integral_Omega f(epsilon(w)(x)) dif x$，竞争类为 $u_0 + "LD"_0(Omega)$，其 Lebesgue–Serrin 松弛取 $cal(F)(w_k)$ 在 $L^1(Omega)$ 强收敛 $w_k -> u$ 时的下极限。

#theorem[松弛泛函的极小点与广义极小点][设 $u_0 in "LD"(Omega)$。向量场 $u in "BD"(Omega)$ 在 $"BD"(Omega)$ 上极小化松弛泛函，当且仅当 $u$ 是广义极小点，即存在竞争类中的序列在 $L^1(Omega)$ 中强收敛于 $u$，且其泛函值趋于松弛泛函在 $u$ 处的值。]
#proof[松弛泛函在 $L^1$ 强收敛下下半连续，故极小点可由竞争类中的逼近序列实现；反向由松弛的定义与下极限的取法得到。]

若 $Omega$ 有界且 $f$ 整体凸、线性增长，则由 Jensen 不等式，每个线性场 $x mapsto A_0 x$ 都是广义极小点，因而以其自身为边界数据时也是松弛泛函的 $"BD"$-极小点。由应变分解还可定义零过剩条件：对几乎处处的 $x$，以密度值为参数的零过剩条件成立。同一框架还给出局部 BMO 半范数与局部 Sobolev 空间。
