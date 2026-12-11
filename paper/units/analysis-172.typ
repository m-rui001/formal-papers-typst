== 内积空间中的框架、投影与算子不等式

设 $E$ 为 $bb(R)$ 或 $bb(C)$ 上的内积空间，$iota$ 为有限指标集。框架算子把一族向量与一个正算子联系起来，并由此给出规范对偶与规范 Parseval 框架。

#definition[框架、框架算子与规范对偶][
族 $Phi : iota -> E$ 称为具有界 $(A, B)$ 的框架，若 $0 < A <= B$ 且对一切 $x in E$ 有
$ A norm(x)^2 <= sum_(i in iota) abs(lr(chevron.l Phi_i, x chevron.r))^2 <= B norm(x)^2. $
其框架算子定义为 $S_Phi x = sum_(i in iota) lr(chevron.l Phi_i, x chevron.r) Phi_i$。当 $S_Phi$ 为恒等算子时称 $Phi$ 为 Parseval 框架，当它等于 $A$ 倍恒等算子时称为 $A$-紧框架。对任意框架，族 $S_Phi^(-1/2) Phi$ 仍是 Parseval 框架，称为规范 Parseval 框架；记 $tilde(Phi)_i = S_Phi^(-1) Phi_i$，则它给出对偶重构
$ sum_(i in iota) lr(chevron.l tilde(Phi)_i, x chevron.r) Phi_i = x. $
]

#theorem[最接近的 Parseval 框架][
在 $iota$ 指标族上赋予距离 $d(Phi, Psi) = sqrt(sum_(i in iota) norm(Phi_i - Psi_i)^2)$。设 $E$ 有限维，$lambda_1, dots, lambda_n$ 为 $S_Phi$ 的特征值，则
$ d(Phi, S_Phi^(-1/2) Phi)^2 = sum_(j=1)^n (sqrt(lambda_j) - 1)^2, $
并且对任意 Parseval 框架 $Psi$ 有 $d(Phi, Psi) >= d(Phi, S_Phi^(-1/2) Phi)$，等号成立当且仅当 $Psi = S_Phi^(-1/2) Phi$。
]
#proof[取 $S_Phi$ 的标准正交特征基，把平方距离按合成行分解为各行距离平方之和。每个合成行到单位球面的距离恰在单位化处唯一取到，逐行相加即得结论。]

#lemma[闭值域投影恒等式与 Gram 公式][
设 $A : H_1 -> H_2$ 为 Hilbert 空间之间的有界线性算子，$V$ 为 $H_1$ 的闭子空间，则 $pi_V A^* = pi_V A^* pi_(overline(A V))$。若 $v_1, dots, v_n$ 是实内积空间中线性无关的族，记 $G_(i j) = lr(chevron.l v_i, v_j chevron.r)$、$b_i = lr(chevron.l z, v_i chevron.r)$，并以 $P_V$ 记到 $op("span")(v_1, dots, v_n)$ 上的正交投影，则
$ P_V z = sum_(i=1)^n (G^(-1) b)_i v_i, quad norm(P_V z)^2 = b^top G^(-1) b, $
且由 $z$ 与 $v_1, dots, v_n$ 构成的加边 Gram 矩阵的行列式等于 $op("det")(G) norm(z - P_V z)^2$。
]

#theorem[算子幂不等式与数值半径][
设 $P$ 为完备 Hilbert 空间上的正算子，$x$ 为单位向量。若 $r >= 1$，则 $lr(chevron.l x, P x chevron.r)^r <= lr(chevron.l x, P^r x chevron.r)$；若 $0 < r <= 1$，则不等号反向。又设 $T$ 为有界线性算子，记 $abs(T) = sqrt(T^* T)$，则对 $0 <= t <= 1$ 有
$ abs(lr(chevron.l T x, y chevron.r)) <= norm(abs(T)^t x) norm(abs(T^*)^(1 - t) y), $
且数值半径满足 $w(T) <= frac(1, 2) norm(abs(T) + abs(T^*))$ 与 $w(T^n) <= w(T)^n$。
]
#proof[前两式由 $P$ 的谱分解与函数 $s -> s^r$ 的凸性或凹性得到。混合型不等式由 $abs(T)$ 的连续函数演算与极分解的交织关系导出；数值半径界取 $t = 1/2$ 并估计 $T$ 与 $T^*$ 的实部，幂不等式则由数值半径作为实部范数上确界的刻画与归纳论证得到。]

框架算法给出重构的构造性途径：若自伴算子 $S$ 的二次型夹在 $A norm(x)^2$ 与 $B norm(x)^2$ 之间，则迭代 $psi_(k+1) = psi_k + frac(2, A + B) S (phi - psi_k)$ 以速率 $frac(B - A, B + A)$ 几何收敛到 $phi$，且该步长最优。二次扰动保持框架性：若 $sum_i norm(v_i - w_i)^2 <= R < A$，则 $(w_i)$ 仍是框架，其界为 $((sqrt(A) - sqrt(R))^2, (sqrt(B) + sqrt(R))^2)$。

对有界算子 $K$，有限族 $F$ 是 $K$-框架当且仅当 $K$ 的值域含于 $F$ 的线性张成，也当且仅当存在 $K$-对偶；值域闭时，Parseval $K$-框架的全体 $K$-对偶由规范对偶加上满足 $sum_i lr(chevron.l F_i, x chevron.r) U_i = 0$ 的族 $U$ 给出。去掉有限性后，框架序列只在其闭线性张成上满足框架不等式，并由合成算子在分析算子核的正交补上的下界刻画；等范数 Parseval 框架的平方范数之和等于空间维数，Schur–Horn 型估计给出子族张成维数的下界。有限框架的 spark 给出稀疏唯一性：若 $2 k$ 小于 spark，则每个 $k$-稀疏解唯一。擦除算子 $T_G D_Lambda T_F^*$ 的谱半径在单点擦除时等于 $abs(lr(chevron.l F_i, G_i chevron.r))$，两点擦除时由相应二阶判别式给出。

其余结果涉及投影与空间结构的其他方面。Găvruță 的迭代算子 $(norm(Q)^2 + 1)^(-1) Q pi_V Q^*$ 是正压缩，其 Neumann 级数强收敛到 $pi_(Q V)$；子空间的余弦角满足 $R(V, W)^2 + S(V, W^perp)^2 = 1$，两个余弦角均为正时给出 $V$ 与 $W^perp$ 的代数直和分解；分裂算子恰好是具有有界群逆的算子。此外还有实内积空间的 $L^2$ 复化、Hilbert 张量积与张量幂、Hilbert 维数对正交分解的可加性、有限维 Riesz 系统的奇异系展开、精确系的双正交对偶与 Riesz 基的 Bari 刻画、复对称算子的 Garcia–Putinar 定理、各向同性锥与联合数值值域的道路连通性、Boolean 与代数全 Fock 空间上产生与湮灭算子的交织、字典的变差范数与匹配追踪的有限维指数衰减、Kirszbraun 的扩张定理、实 Hilbert 空间上近似等距的 Hyers–Ulam 稳定性、有限维 Tikhonov 正则化的闭式解，以及 Gazeau–Klauder 相干态的单位分解。
