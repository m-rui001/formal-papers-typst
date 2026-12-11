== Haagerup 性质的核刻画

设 $X$ 为集合。复值核 $K : X times X -> bb(C)$ 称为#emph[复 Hermite 条件负定]的，若它共轭对称，即 $overline(K(x, y)) = K(y, x)$，并且对任意 $n$、任意 $x_1, dots, x_n in X$ 与满足 $sum_i c_i = 0$ 的复数 $c_1, dots, c_n$，都有
$ sum_(i, j) overline(c_i) K(x_i, x_j) c_j <= 0. $
实值核 $K : X times X -> bb(R)$ 视为复核后复条件负定，当且仅当它本身条件负定；因此复理论只是实理论的自然延拓。

#theorem[复 Schoenberg 指数定理][设 $K : X times X -> bb(C)$ 为复值核。则 $K$ 复条件负定，当且仅当对每个 $t > 0$，核 $(x, y) |-> exp(-t K(x, y))$ 半正定。]

#proof[这是 Schoenberg 定理的复形式：由条件负定性得到 $exp(-t K)$ 的半正定性只需对 $t$ 作单调逼近，而反方向则由 $t -> 0$ 时的展开
$ exp(-t K(x, y)) = 1 - t K(x, y) + O(t^2) $
在系数和为零的向量上取极限得到。]

定理中要求对所有 $t > 0$ 成立是本质的：在整数群 $bb(Z)$ 上取左不变核 $psi(m) = (0, 1, 3, 1)(m mod 4)$，则 $exp(-psi)$ 在 $t = 1$ 时半正定，但 $psi$ 并不是条件负定的。

#theorem[Kolmogorov–Delorme–Guichardet 刻画][设 $K : X times X -> bb(R)$ 为对角为零的实核。则 $K$ 条件负定，当且仅当存在实 Hilbert 空间 $cal(H)$ 与映射 $R : X -> cal(H)$，使得
$ K(x, y) = norm(R x - R y)^2 $
对一切 $x, y in X$ 成立；给定基点 $x_0$，可进一步要求 $R(x_0) = 0$。]

#proof[若 $K$ 条件负定，则以 $K(x_0, x) + K(x_0, y) - K(x, y)$ 为内积的预 Hilbert 结构在 $X$ 上良定，其完备化即给出所需的嵌入；反之，Hilbert 空间中的平方距离核条件负定是直接的展开。]

现在设 $G$ 为离散群。函数 $phi : G -> bb(C)$ 称为正定的，若核 $(g, h) |-> phi(g^(-1) h)$ 半正定。

#definition[Haagerup 性质][离散群 $G$ 称为具有 Haagerup 性质，若存在一族正定函数 $phi_i : G -> bb(C)$，使得 $phi_i$ 依余有限滤子趋于 $0$，即对每个有限集 $F subset.eq G$ 与 $epsilon > 0$，存在 $i$ 使 $abs(phi_i(g)) < epsilon$ 对一切 $g in G without F$ 成立。]

Haagerup 性质是局部到整体的：对任意离散群 $G$，$G$ 具有 Haagerup 性质当且仅当它的每个有限生成子群具有 Haagerup 性质；它对有限直积也封闭。此外，若 $H <= G$ 为子群，$H$ 上的正定函数 $phi$ 在 $G$ 上作零延拓后仍正定，并且沿余有限滤子趋于零的性态保持不变。

设 $phi_n$ 为一列正定函数，若 $phi_n(g) -> 1$ 对每个 $g in G$ 成立且 $phi_n$ 沿余有限滤子趋于零，则称 $(phi_n)$ 为 $G$ 的一个序列 Haagerup 逼近；补充条件 $phi_n(1) = 1$ 后称为规范的。是否存在这样的序列与是否要求规范化无关。

实值函数 $psi : G -> bb(R)$ 称为#emph[适当对称条件负定]的，若左不变核 $(g, h) |-> psi(h^(-1) g)$ 条件负定，$psi(g^(-1)) = psi(g)$，并且 $psi(g) -> infinity$ 当 $g$ 趋于无穷时。将其平移为 $g |-> psi(g) - psi(1)$ 后总可设 $psi(1) = 0$，此时 $psi >= 0$。与 Hilbert 空间实现相联系，称 $R : G -> cal(H)$ 为适当左不变的平方距离映射，若 $R(1) = 0$，
$ norm(R(f g) - R(f h))^2 = norm(R g - R h)^2, $
且 $norm(R g)^2 -> infinity$；这等价于说 $R$ 以 $g |-> norm(R g)^2$ 为平方距离实现 $psi$。

#theorem[可数群上的六种刻画][设 $G$ 为可数离散群。则下列条件等价：$G$ 具有 Haagerup 性质；$G$ 存在规范或不规范的序列 Haagerup 逼近；$G$ 上存在适当对称条件负定函数；存在完备实 Hilbert 空间 $cal(H)$ 与适当左不变映射 $R : G -> cal(H)$；存在 $psi$ 与 $R$ 使 $psi(h^(-1) g) = norm(R g - R h)^2$。]

#proof[由适当对称条件负定函数 $psi$ 出发，令 $phi_n(g) = exp(-psi(g) / (n+1))$，则 Schoenberg 定理保证 $phi_n$ 正定，而 $psi$ 的适当性给出沿余有限滤子的消失性，从而得到规范序列逼近。序列逼近可逐点乘积地构造出网状逼近，故它蕴含 Haagerup 性质。反方向在可数群上取一列有限集的有理逼近，对 $1 - "Re" phi_i(g)$ 作适当加权求和，即得到适当的条件负定函数；Hilbert 空间的实现则由 Kolmogorov–Delorme–Guichardet 刻画给出。]

可数性在定理中不可省去。考虑不可数的 Boolean 群
$ G = product.co_(r in bb(R)) bb(Z) slash 2 bb(Z). $
它的每个有限生成子群都是有限的，故由局部到整体刻画可知 $G$ 具有 Haagerup 性质；但 $G$ 上不存在适当对称条件负定函数，也不存在序列 Haagerup 逼近。因此一般群上只能使用网状的定义，而序列与条件负定的刻画依赖可数性。

#example[整数群与自由群][整数群 $bb(Z)$ 是 Haagerup 群：取 $R(n) = n in bb(R)$，则 $psi(n) = n^2$ 是适当对称条件负定的。更一般地，任意可数秩的自由群上都存在适当对称条件负定函数，因而具有 Haagerup 性质。]

最后，当 $A subset.eq G$ 是有限生成集时，字长函数给出的滤子与余有限滤子重合：$g$ 依字长趋于无穷等价于 $g$ 离开任意有限子集。因此在这一常见情形下，“适当”性中的极限条件可以用字长直接表述。
