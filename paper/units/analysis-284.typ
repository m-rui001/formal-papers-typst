== 可数矩阵放大、$"II"_infinity$ 型单位角分解与核性

设 $K$ 为复希尔伯特空间，$H = ell^2(bb(N), K)$ 为可数个 $K$ 的希尔伯特直和。第 $i$ 个坐标给出等距嵌入 $iota_i : K arrow.r.hook H$ 与坐标投影 $P_i : H -> K$；对 $T in cal(B)(H)$，其无穷矩阵元定义为 $T_(i j) = P_i T iota_j in cal(B)(K)$。矩阵元完全决定算子，乘法按矩阵元展开为弱收敛级数 $(T S)_(i j) = sum_k T_(i k) S_(k j)$，特别地 $(C^* C)_(i i) = sum_k C_(k i)^* C_(k i)$。记 $e_(i j) = iota_i P_j$ 为矩阵单位。

#definition[可数无限矩阵代数][设 $N subset.eq cal(B)(K)$ 为具体冯·诺依曼代数。令 $M_infinity(N) = lr(\{ T in cal(B)(H) | forall i, j in bb(N), T_(i j) in N \})$，并令对角放大 $N times.o 1$ 由矩阵元只落在对角线上、且对角元属于 $N$ 的算子组成。二者都是 $cal(B)(H)$ 中的冯·诺依曼代数，且 $N$ 与 $N times.o 1$ 典范同构。]

#theorem[矩阵代数与对角放大的换位][对任意具体冯·诺依曼代数 $N subset.eq cal(B)(K)$，有 $(N times.o 1)' = M_infinity(N')$ 与 $M_infinity(N)' = N' times.o 1$。]

#proof[算子 $T$ 与任意元的对角放大换位，当且仅当它的每个矩阵元与该元换位，由此得到第一个等式；第二个等式利用矩阵单位把 $T$ 的各对角元逐一分离出来。]

若 $theta : N_1 -> N_2$ 为两个具体冯·诺依曼代数之间的 $*$‑同构，则逐矩阵元作用给出 $M_infinity(N_1)$ 与 $M_infinity(N_2)$ 之间的 $*$‑同构，并与同构的复合相容；有限阶矩阵放大亦然。

#theorem[空间列分解][设 $M subset.eq cal(B)(H)$，$(e_n)_(n in bb(N))$ 为 $M$ 中两两正交且强收敛于 $1$ 的投影，$(v_n)_(n in bb(N))$ 为部分等距元，满足 $v_n^* v_n = e_0$ 与 $v_n v_n^* = e_n$。则 $H$ 与 $ell^2(bb(N), e_0 H)$ 等距同构，并且 $M$ 与 $M_infinity(e_0 M e_0)$ 之间有 $*$‑同构，其矩阵元为 $v_i^* T v_j$ 在 $e_0 H$ 上的角压缩。]

#proof[各列等距 $v_n$ 限制在 $e_0 H$ 上，其值域两两正交且张成 $H$，故给出所需的酉等价；该等价把 $M$ 中的算子送到矩阵元为相应角压缩的算子。]

现设 $(M, D)$ 为 $"II"_infinity$ 型具体冯·诺依曼代数，$D$ 为 Murray–von Neumann 维数函数。在因子情形，$D$ 取遍 $[0, infinity]$ 且 $D(1) = infinity$；一般地，$M$ 中存在维数为 $1$ 的投影 $p_0$，且任意投影 $p$ 都有维数 $r <= D(p)$ 的子投影。若 $p$ 的维数有限且非零，则角 $p M p$ 仍为 $"II"_1$ 型；维数为 $1$ 的角亦然。投影之间的 Murray–von Neumann 等价满足 Cantor–Bernstein 型定理：若两个投影的值域可互相由部分等距元嵌入，则它们等价。

#definition[可数正交列分割][设 $M subset.eq cal(B)(H)$，$e_0 in M$ 为投影。以 $e_0$ 为锚的列分割是指投影族 $(e_n)$ 与部分等距族 $(v_n)$，满足 $e_n$ 两两正交并强收敛于 $1$、$v_0 = e_0$、$v_n^* v_n = e_0$、$v_n v_n^* = e_n$。此时每个 $e_n$ 与 $e_0$ 等价，且 $v_i^* v_j = 0$（$i != j$）。]

#theorem[$"II"_infinity$ 型因子的单位角分解][设 $(M, D)$ 为可分希尔伯特空间上的 $"II"_infinity$ 型因子，$p_0 in M$ 为满足 $D(p_0) = 1$ 的投影。则存在以某个与 $p_0$ 等价的投影 $e_0$ 为锚的可数正交列分割；特别地，$M$ 与 $M_infinity(e_0 M e_0)$ 同构，而 $e_0 M e_0$ 是 $"II"_1$ 型因子。若 $M$ 可注入，则该角作用在可分的非平凡希尔伯特空间上。]

#proof[用 Zorn 引理取极大的、两两正交且与 $p_0$ 等价的投影族；对余下的角反复对半分割以保证可数性，再由 Cantor–Bernstein 定理把其上确界补足为 $1$，最后配上相应的部分等距元。]

#definition[完全正逼近性质][非含幺 $C^*$‑代数 $A$ 称为核的，如果对任意有限集 $F subset A$ 与 $epsilon > 0$，存在 $n in bb(N)$ 及压缩完全正映射 $phi : A -> M_n(bb(C))$、$psi : M_n(bb(C)) -> A$，使得对所有 $a in F$ 有 $norm(psi(phi(a)) - a) < epsilon$。]

完全正映射在复合、$*$‑同态、合同、坐标乘积与分块对角压缩下封闭；由 Paulsen 范数定理，含幺情形下压缩性等价于 $norm(phi(1)) <= 1$。核性对矩阵代数、$bb(C)$、$*$‑同构、二元直积、近似与精确的压缩完全正收缩、投影角、条件期望下降以及带压缩完全正收缩的有向并（例如 AF 与 UHF 情形）封闭。

#theorem[Elliott 两侧逼近交织定理][设 $(A_n, alpha_(m,n))$ 与 $(B_n, beta_(m,n))$ 为非含幺 $C^*$‑代数的归纳序列，极限锥分别为 $(A_infinity, mu_n)$ 与 $(B_infinity, nu_n)$。若存在阶段映射 $phi_n : A_n -> B_n$、$psi_n : B_n -> A_(n+1)$、子集族 $F_n subset A_n$、$G_n subset B_n$ 及可和的误差列 $(epsilon_n)$，使阶段交换的偏差分别被 $2 epsilon_n$ 与 $epsilon_n + epsilon_(n+1)$ 控制，且各阶段元素可在 $F_n$、$G_n$ 中作范数逼近，则 $A_infinity$ 与 $B_infinity$ 之间存在等距 $*$‑同构 $Phi$，满足 $Phi(mu_m a) = lim_(n -> infinity) nu_n (phi_n (alpha_(m,n) a))$，其逆由 $psi_n$ 的相应阶段极限给出。]

#proof[极限锥的条件可由相容性、渐近半范数与各阶段像之并的稠密性刻画，阶段映射单射时自动等距。正向与反向阶段序列在极限代数中范数柯西，故收敛；这些极限给出互为逆的等距 $*$‑同态。]

对离散群 $G$，在 $ell^2(G)$ 上由 $(J xi)(g) = overline(xi(g^(-1)))$ 定义 Tomita 对合，右乘算子 $R_x = J x^* J$ 落在 $L(G)'$ 中；对含迹子代数 $N$，闭子空间 $L^2(N) = overline(N delta_1)$ 上的 Hilbert 代数换位定理把换位中的算子提升回 $N$，由此得到 $L(G)$ 到 $N$ 的唯一正规保迹条件期望。
