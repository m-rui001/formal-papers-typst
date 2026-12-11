== 算子代数分类中的 Haagerup 约化与 K 理论指数

设 $N$ 是可分希尔伯特空间 $K$ 上的冯·诺依曼代数，$Omega in K$ 是循环且分离的单位向量，$(sigma_t)$ 是相应的模自同构群。令 $G = bb(Z)[1/2]$ 为二进有理数群，$K' = l^2(G, K)$，其上有平移酉算子 $lambda_h$。

#definition[二进交叉积][代数 $N$ 在 $K'$ 上按 $(pi(x) xi)(g) = U(-g) x U(g) xi(g)$ 作用，其中 $U(t)$ 是模酉群；如此生成的冯·诺依曼代数记为 $tilde(N)$。在 $K'$ 上令 $(tilde(J) xi)(g) = U(-g) J (xi(-g))$，并以 $tilde(H)$ 记相应的正模算子，支撑在 $0$ 处的向量 $tilde(Omega)$ 称为真空。]

模数据可以完全由有界算子给出。设 $K_r$ 是 $N$ 的自伴元作用于 $Omega$ 所张成的实子空间的闭包，$P$ 是到 $K_r$ 的实正交投影，$Q$ 是到 $i K_r$ 的实正交补的投影，后者恰为换位代数的实子空间。令 $H = 1 + P - Q$，$T = P + Q - 1$，$R = sqrt(H(2 - H))$，则 $T = J R$，而 $J$ 是反线性的对合酉算子。

#theorem[有界 Tomita 恒等式][若 $Omega$ 对 $N$ 循环，则换位实子空间与 $i K_r$ 实正交；对任意 $y in tilde(N)$ 有
$ sqrt(2 - tilde(H)) (y tilde(Omega)) = sqrt(tilde(H)) tilde(J) (y^* tilde(Omega)) $ 。]
#proof[实正交投影给出 $H$ 的谱分解。关键步骤是预解式引理：对自伴的 $y' in N'$ 与 $lambda > 0$，取 $x in N$ 使 $lambda chevron.l x Omega, b^* Omega chevron.r + lambda^(-1) chevron.l b Omega, x^* Omega chevron.r = chevron.l b Omega, y' Omega chevron.r$ 对一切 $b in N$ 成立，将其极化即得 $R J y' J R = lambda H x (2 - H) + lambda^(-1) (2 - H) x H$，再取平方根。]

Haagerup 的约化由一列扰动的酉群给出。取平移酉算子 $lambda(2^(-n))$ 的 Borel 分支对数 $b_n in (0, 2 pi]$，令 $a_n = 2^n b_n$，$h_n = e^(-a_n / 2)$，$V_n(t) = e^(-i t a_n) tilde(U)(t)$。

#theorem[Haagerup 约化定理][固定点代数 $M_n = lr(\{ y in tilde(N) | forall t in bb(R), V_n(t) y V_n(-t) = y \})$ 构成递增的塔。映射 $E_n(y) = 2^n integral_0^(2^(-n)) V_n(t) y V_n(-t) dif t$ 是到 $M_n$ 的保单位完全正条件期望，在正元上忠实，且 $E_n(pi(x))$ 依弱算子拓扑收敛于 $pi(x)$。归一化向量 $Omega_n = norm(h_n tilde(Omega))^(-1) h_n tilde(Omega)$ 给出的态 $tau_n(y) = norm(h_n tilde(Omega))^(-2) chevron.l h_n tilde(Omega), y h_n tilde(Omega) chevron.r$ 在 $M_n$ 上是忠实的迹，并且 $union.big_n M_n$ 在 $tilde(N)$ 中弱算子稠密。]
#proof[迹性来自对 $M_n$ 上 KMS 恒等式的整函数解析延拓；单调性来自分支对数的倍增关系，稠密性则由 $E_n$ 的收敛性与 $pi(N)$ 的稠密性得到。]

有序 $K_0$ 群是分类的主要不变量。对含对合的半环 $A$，以 $cal(V)(A)$ 记投影的稳定化幺半群，$K_0(A)$ 为它的 Grothendieck 群，正锥取 $cal(V)(A)$ 的像，并记 $u_A = [1_A]_0$。该构造对同态函子化，并满足 $K_0(A times B) tilde.eq K_0(A) times K_0(B)$。

#proposition[迹态配对][若 $tau$ 是 $A$ 上的迹态，则存在唯一的群同态 $K_0(tau) : K_0(A) -> bb(R)$ 使 $K_0(tau)([n, p]_0) = op("Re") sum_i tau(p_(i i))$；当 $tau$ 忠实，它在非零矩阵投影上严格为正。特别地，正锥为尖锥时 $u_A$ 是序单位，而承认忠实迹态的含单位 $C^*$ 代数稳定有限。]
#proof[矩阵迹在投影的稳定化幺半群上可加，故下降到 Grothendieck 群；严格正性由忠实性直接得到。]

对于有限维代数，$cal(V)(M_k(bb(C))) tilde.eq bb(N)$，故 $K_0(M_k(bb(C))) tilde.eq bb(Z)$ 且单位类送到 $k$。于是 $M_k(bb(C))$ 与 $M_m(bb(C))$ 酉同构当且仅当 $k = m$；多矩阵代数的有序 $K_0$ 为 $bb(Z)^m$，Bratteli 图给出的同态在其上正是矩阵乘法。

#theorem[指数同态的正合性][设 $0 -> I arrow.r.hook E arrow.r.twohead Q -> 0$ 为复 $C^*$ 代数的短正合列。存在典范的连接同态 $partial_1 : K_1(Q) -> K_0(I)$，满足 $op("ker") partial_1 = op("im") K_1(q)$ 与 $op("ker") K_0(j) = op("im") partial_1$；对约化群 $"NK"_1$ 与 $"NK"_0$ 同样成立。]
#proof[对酉矩阵 $u$ 取 $op("diag")(u, u^(-1))$ 的酉提升 $W$，则 $W op("diag")(1_n, 0_n) W^*$ 拉回为 $I^+1$ 中的投影，其类与标准投影之差即指数。该类与提升的选取无关，并对直和与同伦不变。]

#corollary[挂悬同构与 Toeplitz 扩张][锥与挂悬给出短正合列 $0 -> S A arrow.r.hook C A arrow.r.twohead A -> 0$，其连接同态是自然同构 $K_1(A) tilde.eq K_0(S A)$。对自同构 $alpha$，Toeplitz 代数 $cal(T)(A, alpha)$ 由 $A$ 与一个等距元 $V$ 泛生成，以紧稳定化理想为核、以 $A$ 关于 $bb(Z)$ 的交叉积为商；典范嵌入 $A arrow.r.hook cal(T)(A, alpha)$ 在 $"NK"_0$ 与 $"NK"_1$ 上诱导同构。]
#proof[挂悬情形用帐篷函数逼近证明 $S$ 保持满射性；Toeplitz 情形把符号映射与 Wold 分解结合，得到核等于理想像，再由三项 Cuntz 同伦推出同构。]

最后，纤维分解把交叉积、Haagerup 生成元与条件期望逐纤维地转移到可数骨架上。在冯·诺依曼代数一侧，可注入性等价于半离散性、换位代数的可注入性与 Schwartz 性质 P；可分可注入的 $"II"_1$ 型因子的任意非零角同构于自身，基本群为全体正实数，而自由群因子既不半离散也不具有 Schwartz 性质 P。核维数、迹拟对角性与极值迹边界的覆盖维数则给出 Toms–Winter 猜想所需的正则性表述。
