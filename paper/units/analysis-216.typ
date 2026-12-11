== 矩阵范数、算子均值、极分解与 Lyapunov 稳定性

设 $bb(K) in {bb(R), bb(C)}$，以 $M_(m,n)(bb(K))$ 记 $bb(K)$ 上的 $m times n$ 矩阵，并以 $n$ 记有限指标集的基数。若 $1 <= p <= q <= infinity$，则 $norm(x)_q <= norm(x)_p$，且反向估计 $norm(x)_p <= n^(1/p - 1/q) norm(x)_q$ 中的常数是最优的。把 $ell^2$ 坐标空间与欧氏空间等同之后，可微性沿两种等同相互传递，Fréchet 导数亦逐坐标转移；欧氏梯度与 $v$ 的内积等于原函数导数在 $v$ 上的取值，其第 $i$ 个坐标就是第 $i$ 个偏导数。矩阵 $A$ 诱导的欧氏线性算子在坐标下就是矩阵乘法，其伴随由共轭转置诱导。

参数可分离模型取 $A(p) = sum_i alpha_i(p) A_i$，$B(p)$、$C(p)$ 同理，原始状态为 $x(p) = A(p)^(-1) B(p)$，对偶状态为 $x_d(p) = (A(p)^(*))^(-1) C(p)^(*)$，输出为 $hat(y)(p) = C(p) x(p)$，误差为 $J = integral norm(y(p) - hat(y)(p))_F^2 dif mu(p)$。可容许性要求各系数与 $y$ 可测且平方可积、$A(p)$ 几乎处处可逆，以及由 $norm(A(p)^(-1))$ 与系数绝对值之和构成的加权平方和可积；此时误差可积，梯度有显式公式，例如关于 $C_k$ 的梯度为 $2 integral overline(gamma_k(p)) (hat(y)(p) - y(p)) x(p)^(*) dif mu(p)$。Neumann 级数给出 $norm((A + Delta)^(-1)) <= (1 - norm(A^(-1) Delta))^(-1) norm(A^(-1))$，故可容许矩阵族是开集。

#definition[算子单调与算子均值函数][设 $f : bb(R) -> bb(R)$。若对一切阶数与半正定矩阵 $A <= B$ 都有 $f(A) <= f(B)$，其中 $f(A)$ 由连续函数演算给出，则称 $f$ 在 $[0, infinity)$ 上#emph[算子单调]。二元函数 $Lambda$ 称为 Kubo–Ando #emph[算子均值函数]，若它在 $[0, infinity)^2$ 上连续非负，且存在算子单调、满足 $h(1) = 1$ 的表示函数 $h$，使 $Lambda(s, t) = s h(t / s)$。]

由表示函数立得 $Lambda(s, s) = s$、正齐次性、联合凹性以及 $Lambda(a, b) + Lambda(b, a) <= a + b$。对正定 $A$ 与半正定 $B$，Kubo–Ando 均值 $Lambda(A, B) = A^(1/2) h(A^(-1/2) B A^(-1/2)) A^(1/2)$ 是 Hermitian 的并保持半正定；算术均值、凸组合与对数均值都是算子均值函数。

#theorem[Löwner–Heinz 定理与 Hansen 压缩不等式][对 $0 <= s <= 1$，函数 $t mapsto t^s$ 在 $[0, infinity)$ 上算子单调；对数函数与对数均值 $Lambda(s, t) = (s - t) / (log s - log t)$ 及其在边界处的连续延拓亦然。若 $f$ 在 $[0, infinity)$ 上连续、$f(0) >= 0$ 且算子单调，则对任意半正定 $A$ 与压缩 $C$（即 $C^(*) C <= 1$）有 $C^(*) f(A) C <= f(C^(*) A C)$；特别地 $f$ 是算子凹的。]

#proof[对正定矩阵作合同变换可把问题化为对角情形的谱比较，对数情形由 $log t = lim_(s -> 0) (t^s - 1) / s$ 逼近；压缩不等式把单调性用于 $A$ 与 $C^(*) A C$ 的比较，算子凹性则由凸组合形式推出。]

Donoghue 的有限维二次插值定理给出算子单调函数的二次插值表示。

主矩阵函数由 Riesz–Dunford 全纯函数演算定义：设 $U$ 为包含谱 $sigma(A)$ 的开邻域，$f$ 在 $U$ 上全纯，则 $f(A)$ 由围绕谱的 Cauchy 型积分给出。

#theorem[主矩阵函数的谱性质][$f(A)$ 只依赖于 $f$ 在 $U$ 上的取值；映射 $f mapsto f(A)$ 是保单位的代数同态，$z^k$ 映为 $A^k$，$(w - z)^(-1)$ 映为 $(w I - A)^(-1)$（$w in.not U$），且与 $A$ 可交换的矩阵也与 $f(A)$ 可交换。对可逆 $P$ 有 $f(P A P^(-1)) = P f(A) P^(-1)$；若 $A v = mu v$，则 $f(A) v = f(mu) v$；对角矩阵与可对角化矩阵有逐项公式。谱映射定理 $sigma(f(A)) = f(sigma(A))$ 与复合定理成立；对 Hermitian $A$，$f(A)$ 与实连续函数演算一致，$exp(A)$ 即 Banach 代数指数。若 $A$、$B$ 可逆并记 $tilde(f)(z) = z f(z^(-1))$，则 $A f(A^(-1) B) = B tilde(f)(B^(-1) A)$；若 $A$ 正定，则 $A f(A^(-1) B) = A^(1/2) f(A^(-1/2) B A^(-1/2)) A^(1/2)$。]

#proof[把全纯函数演算沿矩阵与欧氏空间上连续线性映射之间的代数同构转移即可；对偶恒等式与平方根化简由相似等变公式得到。]

矩阵 $A$ 的规范极因子记作 $op("polar")(A)$。

#theorem[极因子与矩阵符号函数][$op("polar")(A)$ 是唯一满足 $op("polar")(A) (A^(*) A)^(1/2) = A$ 且在 $ker A$ 上为零的矩阵；它满足左、右极分解，与共轭转置相容，对正数倍不变且幂等，其平方 Frobenius 范数等于 $op("rank")(A)$，算子范数在 $A != 0$ 时恰为 $1$。若 $A = U D V^(*)$ 是紧奇异值分解且 $D$ 的对角元非负，则 $op("polar")(A) = U E V^(*)$，其中 $E$ 的第 $k$ 个对角元在第 $k$ 个奇异值严格为正时取 $1$，否则取 $0$。对 Hermitian $B$ 有 $op("polar")(B) = op("sgn")(B)$，即矩阵符号函数；此时它与 $B$ 可交换且 $op("polar")(B)^3 = op("polar")(B)$，而 $op("polar")(B)^2$ 是到 $op("range")(B)$ 的正交投影。]

#proof[唯一性来自 $(A^(*) A)^(1/2)$ 在 $ker A$ 的正交补上可逆；奇异值分解公式直接验证极分解与零化条件，Hermitian 情形则把符号函数在谱上的取值与极分解比较。]

以 $sigma_0(A) >= sigma_1(A) >= dots$ 记 $A$ 的奇异值，$A_r$ 记保留前 $r$ 个右奇异向量的截断奇异值分解。

#theorem[Eckart–Young–Mirsky 定理及其谱隙唯一性][$A_r$ 的秩至多为 $r$，前 $r$ 个奇异值严格为正时恰为 $r$；对任意满足 $op("rank")(B) <= r$ 的 $B$，在谱范数与 Frobenius 范数下都有 $norm(A - A_r) <= norm(A - B)$，且 $norm(A - A_r)_F = sqrt(sum_(j >= r) sigma_j(A)^2)$。若 $r >= 1$ 且 $sigma_r(A) < sigma_(r-1)(A)$，则 Frobenius 范数下秩不超过 $r$ 的最佳逼近唯一，只能是 $A_r$。]

#proof[下界由奇异值的极小极大刻画给出，Frobenius 误差公式由奇异值分解直接计算；唯一性则因严格谱隙迫使 $B$ 的行空间落在前 $r$ 个右奇异向量张成的子空间内。]

有界实算子称为 Hurwitz 的，若其复化的谱全在左开半平面；在有限维空间上这等价于一致指数衰减。矩阵 $A$ 的 Lyapunov 算子为 $cal(L)_A (X) = A X + X A^top$，$A$ Hurwitz 稳定当且仅当 $cal(L)_A$ 是 Hurwitz 算子。Kraus 算子 $Phi(X) = sum_k N_k X N_k^top$ 是完全正的。

#theorem[Damm–Benner 广义 Lyapunov 定理][设 $A$ Hurwitz 稳定，$Phi$ 为对称矩阵空间上保持半正定锥的线性算子。则下列条件等价：$cal(L)_A + Phi$ 是 Hurwitz 算子；$cal(L)_A^(-1) Phi$ 的谱半径小于 $1$；对每个正定 $Y$，方程 $cal(L)_A X + Phi X = -Y$ 有唯一正定解；以及小增益条件与 Hermitian 锥上的正性判据这两个表述。对 Kraus 算子，同一五等价在全矩阵空间上成立；若 $(A, B)$ 可控，则取 $Y = B B^top$ 时解是正定的。]

#proof[此时 $cal(L)_A^(-1) W = - integral_0^infinity e^(t A) W e^(t A^top) dif t$，且 $-cal(L)_A^(-1)$ 在对称矩阵上为正；解由 Neumann 级数给出，其余由锥上的单调性得到。]

最后，对 Hermitian 矩阵 $A$ 记 $lambda_min^+(A) = inf { mu in sigma(A) | mu > 0 }$，有效正条件数为 $norm(A) / lambda_min^+(A)$，该下确界在 $ker A$ 的正交补上由 Rayleigh 商达到；Kronecker 恒等提升保持 Hermitian 性、伪逆与正谱隙。
