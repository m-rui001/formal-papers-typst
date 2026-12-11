== 酉三角化、正定锥与奇异值不等式

设 $A^dagger$ 表示复矩阵 $A$ 的伴随，$norm(A)_F$ 为 Frobenius 范数。矩阵的正规性可由它与自身伴随的交换子刻画，而 Schur 三角化把这一性质化为对三角矩阵的估计。

#definition[自交换子与偏离量][
设 $A in M_n(bb(C))$。其自交换子为 $[A^dagger, A] = A^dagger A - A A^dagger$，且 $A$ 正规当且仅当它为零。记 $lambda_1, dots, lambda_n$ 为 $A$ 的特征值（计代数重数），定义 Schur 偏离量
$ Delta_F^2(A) = norm(A)_F^2 - sum_(i=1)^n abs(lambda_i)^2. $
]

#theorem[酉三角化与 Henrici–Eberlein 界][
每个复方阵都酉相似于上三角矩阵；一族两两交换的复方阵可被同一个酉矩阵同时化为上三角矩阵。正规的上三角矩阵必为对角矩阵，因而在 $T = U^dagger A U$ 为上三角时
$ Delta_F^2(A) = sum_(i<j) abs(T_(i j))^2 >= 0, $
并且
$ 12 (Delta_F^2(A))^2 <= (n^3 - n) norm([A^dagger, A])_F^2. $
]
#proof[对维数归纳，每一步取一个特征向量并扩充为标准正交基；交换族情形取公共特征向量。正规性由比较三角矩阵与其伴随的元素得到。末一不等式由自交换子的元素估计与非对角元的平方和估计推出。二阶幂零块满足 $Delta_F^2 = 1$、$norm([N^dagger, N])_F^2 = 2$，说明常数在 $n = 2$ 时最佳。]

对于 Hermite 矩阵，三角化可加强为对角化。

#theorem[交换族的同时对角化][
一族 Hermite 矩阵可由同一个酉矩阵同时对角化，当且仅当它们两两交换；对实对称矩阵，酉矩阵可取为实正交矩阵。指标族不必有限。
]
#proof[必要性来自对角矩阵的交换性。充分性对维数归纳：交换的算子保持彼此的特征空间，且对称算子保持正交补，故可取公共特征向量张成标准正交基。]

若两两交换的实对称矩阵 $W_1, dots, W_m$ 被正交矩阵 $U$ 同时对角化，特征值记为 $lambda_(i k)$，则 Kronecker 铅笔 $I times.o A + sum_i W_i times.o M_i$ 相似于分块对角矩阵，其特征多项式为 $product_k chi_(A + sum_i lambda_(i k) M_i)(X)$。在 $3 times 3$ 的情形，酉相似由七个混合迹不变量完全刻画；六个迹相同而第七个不同的矩阵则不酉相似。

对分块 Hermite 矩阵 $mat(delim: "(", A, B; B^dagger, D)$，当 $D$ 可逆时称 $A - B D^(-1) B^dagger$ 为其 Schur 补。

#theorem[Schur 补的变分刻画与单调性][
设 $D$ 正定。块矩阵半正定当且仅当其 Schur 补半正定，且
$ x^dagger (A - B D^(-1) B^dagger) x = min_u lr((x, u))^dagger mat(delim: "(", A, B; B^dagger, D) lr((x, u)). $
若两组块矩阵在 Loewner 序下有序，右下块均正定，则相应的 Schur 补保持同一序。
]
#proof[配方恒等式给出变分刻画，并由此得到块正性的等价性；单调性由最小值表示直接比较得到。右下块只可逆而不正定时，单调性失效。]

Hadamard 乘积 $A dot.o B$ 与几何平均是正定锥上的两种基本运算。

#theorem[Schur 乘积与几何平均][
两个半正定矩阵的 Hadamard 乘积仍半正定；若其中之一正定而另一个的对角元全为正，则乘积正定。半正定矩阵的 Kubo–Ando 几何平均 $G(A, B)$ 是 $(A + epsilon I)$ 与 $(B + epsilon I)$ 的正定几何平均当 $epsilon -> 0^+$ 时的逐元极限；它对称、幂等、联合单调，满足合同等变性与算术–几何平均不等式，并且是使块矩阵 $mat(delim: "(", A, H; H, B)$ 半正定的最大 Hermite 矩阵 $H$。
]
#proof[Schur 乘积定理由 $A dot.o B = P^dagger (A times.o B) P$ 得到，其中 $P$ 是对角选取矩阵，而 Kronecker 乘积的正性来自谱分解。几何平均的性质由正定情形的相应性质沿单调正则化取极限得到；最大性则由块正性的 Schur 补刻画推出。]

记 $sigma_1(A) >= dots >= sigma_n(A)$ 为奇异值。

#theorem[奇异值重排与行列式不等式][
对任意复方阵 $A, B$ 有
$ abs(op("det")(A + B)) <= product_(i=1)^n (sigma_i(A) + sigma_(n+1-i)(B)). $
特别地 $abs(op("det")(A)) <= (norm(A)_F / sqrt(n))^n$；若各元素模不超过 $M$，则 $abs(op("det")(A)) <= n^(n/2) M^n$。
]
#proof[第一个不等式由反向配对的乘法重排不等式与奇异值分解得到，后两条分别把 Frobenius 范数与元素模的界代入即可。]

乘法重排还给出：若 $B$ 半正定，则
$ log op("det")(I + A B A^T) <= sum_i log (1 + sigma_i(A)^2 sigma_i(B)), $
而 von Neumann 迹不等式取等当且仅当两个矩阵具有同时的正交奇异值分解。扰动方面，奇异值满足 $abs(sigma_i(A) - sigma_i(B)) <= norm(A - B)$；秩为 $r$ 的矩阵 $A$ 与其扰动的前 $r$ 维左奇异子空间满足
$ norm(U U^T - hat(U) hat(U)^T) <= 2 norm(hat(A) - A) / sigma_r(A), $
单个简单奇异向量的主角估计则由奇异值间隙控制。

对角矩阵的秩一扰动可化为长期方程 $f(x) = sum_k w_k / (a_k - x)$：扰动矩阵的行列式分解为 $product_k (a_k - x)(1 - c f(x))$。当 $a_k$ 严格递增、$w_k = v_k^2 > 0$、$c > 0$ 时，$c f(x) = 1$ 的根唯一地与 $a_k$ 交错，相应特征向量构成标准正交基；对称矩阵的对角预解式具有 Stieltjes 分式表示，其奇点集至多有 $2n - 1$ 个点。
