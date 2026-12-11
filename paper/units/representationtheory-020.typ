== Schur 超代数与倾斜突变

设 $alpha$ 为有限线性有序指标集，带奇偶标记 $p : alpha -> bb(Z)/2bb(Z)$，$R$ 为交换环，$r in bb(N)$。记 $Sigma_r$ 为 $r$ 个字母的对称群，$alpha^r$ 的元素称为多重指标。

#definition[钩权与权空间截断][
序列 $w : bb(N) -> bb(N)$ 称为分拆序列，若它反单调且最终为零；分拆序列称为 $(m mid n)$-钩权，若 $w(m) <= n$；若它含有 $m times n$ 矩形，即对一切 $i < m$ 有 $n <= w(i)$，则称为矩形钩权。对反单调序列，矩形包含性等价于 $1 <= m => n <= w(m-1)$。在权格 $bb(Z)^(m+n)$ 上，Berezinian 权为 $beta_(m,n) = (1^m mid (-1)^n)$，奇根和权为 $2 rho_1 = (n^m mid (-m)^n)$，二者的坐标和分别为 $m-n$ 与 $0$；相应的平移为 $w |-> w + k beta_(m,n)$ 与 $w |-> w + k 2 rho_1$。权 $mu$ 称为多项式的，若它逐点非负。给定 $R$-模 $M$ 的权空间族 $(W_mu)$ 与权上的谓词 $P$，令 $P$-截断为 $tau_P(W) = sum_(P(mu)) W_mu$，多项式截断为 $tau_(>= 0)(W)$。沿 $delta$ 平移权空间族后再截断，等于对原族沿谓词 $mu |-> P(mu + delta)$ 截断。
]

若 $w$ 含有 $m times n$ 矩形，则当 $k <= n$ 时 $w - k beta_(m,n)$ 是多项式权，$w - 2 rho_1$ 也是多项式权。若权空间族张成 $M$，且每个非零权空间都被某个多项式权逐点控制，则 $tau_(>= 0)(W) = M$。

#definition[Schur 超代数][
双多重指标 $(i, j) in alpha^r times alpha^r$ 称为无奇平方，若不存在 $a != b$ 使 $i(a) = i(b)$、$j(a) = j(b)$ 且 $|i(a)| + |j(a)| = 1$。$Sigma_r$ 同时重排两个指标的坐标，无奇平方的轨道全体记作 $cal(O)_("osf")(alpha, r)$。$r$ 次矩阵超余代数 $A(alpha, r)_R$ 是以 $cal(O)_("osf")$ 为基的自由 $R$-模，余单位在对角轨道上取 $1$；它按轨道奇偶性分解为偶部与奇部的直和，余单位在奇部上为零。其卷积对偶 $S(alpha, r)_R = op("Hom")_R (A(alpha, r)_R, R)$ 称为 $r$ 次 Schur 超代数。
]

对多重指标 $j$ 与 $pi in Sigma_r$，令 $s(j, pi)$ 为满足 $a < b$、$pi(b) < pi(a)$ 且 $j(pi(a))$、$j(pi(b))$ 均为奇的位置对的个数，并置 $epsilon(j, pi) = (-1)^(s(j, pi))$。于是 $epsilon(j, sigma tau) = epsilon(j, sigma) epsilon(j compose sigma, tau)$，即 $epsilon$ 是对称群上的 $1$-上闭链；全偶时它恒为 $1$，全奇时它退化为符号特征，支撑在偶位置上的置换也给出符号 $1$。以将 $(i, j)$ 排成字典序的稳定排序置换 $tau_(i,j)$ 定义正规序定向符号 $eta(i, j) = epsilon((i, j), tau_(i,j))$ 及带符号坐标单项式 $chi_(i,j) = eta(i,j) bar(chi)_(i,j)$。余乘 $Delta$ 由 Koszul 辫符号 $zeta(i, k, j) in lr(\{ plus.minus 1 \})$ 给出，它使 $A(alpha, r)_R$ 成为余结合且带余单位的余代数，并保持 $bb(Z)/2bb(Z)$ 分次。

#theorem[卷积乘法][
对 $phi, psi in S(alpha, r)_R$，
$ (phi * psi)(chi_(i,j)) = sum_k zeta(i, k, j) phi(chi_(i,k)) psi(chi_(k,j)) $
卷积单位在带符号单项式上取 Kronecker 值，且乘法保持分次。相应地，对偶基元素 $xi_(i,j)$ 的乘积按无奇平方轨道的代表元展开，其结构常数由定向符号与 Koszul 配对符号给出。
]

#theorem[张量空间表示与 Schur–Sergeev 对偶][
设 $V = R^alpha$，$V^(times.o r)$ 为 $r$ 重张量幂，$v_i$ 为其标准基。带符号矩阵单位 $e_(i,j) in op("End")_R (V^(times.o r))$ 满足 $e_(i,j) e_(k,l) = delta_(j,k) alpha(epsilon_i + epsilon_j, epsilon_k + epsilon_l) e_(i,l)$，其中 $alpha(epsilon, delta) = product_(a < b) (-1)^(epsilon_b delta_a)$。于是有代数同态 $rho_r : S(alpha, r)_R -> op("End")_R (V^(times.o r))$，它把 $xi_(i,j)$ 送到与 $(i,j)$ 同轨道的矩阵单位按定向符号的线性组合；该表示是忠实的。若 $2$ 在 $R$ 中可逆，则 $rho_r$ 的像恰为带符号置换算子所生成子代数的中心化子；若 $r <= |alpha|$，则 $R[Sigma_r]^op$ 在 $V^(times.o r)$ 上的带符号表示是单射，其像为中心化子 $rho_r(S(alpha, r)_R)$。
]

#definition[加性闭包、预倾斜与极小逼近][
设 $cal(C)$ 为带 $bb(Z)$-平移的预加性范畴，具有有限双积。对象 $Q$ 的加性闭包 $"Add"(Q)$ 是包含 $Q$ 且对有限双积与同构封闭的最小全子范畴，它对生成元单调，并沿全忠实加性函子保持与反映。对象 $T$ 称为预倾斜的，若对一切 $n > 0$ 有 $op("Hom")(T, T[n]) = 0$；称为倾斜的，若它预倾斜且为经典三角生成元。二者沿与平移交换的全忠实函子保持与反映；若存在线性对偶 $op("Hom")(U,V) tilde.eq op("Hom")(V,U)^*$，则按反方向态射消失定义的预倾斜与倾斜概念与上述定义重合。态射 $f$ 称为左极小的，若满足 $g f = f$ 的自态射 $g$ 必为同构；右极小同理。给定对象性质 $cal(P)$，左极小 $cal(P)$-逼近在所逼近对象之下唯一到典范同构，右极小逼近在对偶方向上唯一。
]

由 Fitting 引理，在幂等完备的 $R$-线性范畴中（$R$ 为交换 Artin 环），若 $op("End")(X)$ 有限生成，则 $X$ 不可分解当且仅当 $op("End")(X)$ 是局部环。在同伦范畴 $K(cal(C))$ 中，集中在 $-1$、$0$ 次的二项复形 $P_1 -> P_0$ 同构于对应态射的映射锥，其平移态射群为
$ op("Hom")(P, Q[-1]) tilde.eq lr(\{ u : P_0 -> Q_1 | d_P u = 0, u d_Q = 0 \}) $
与
$ op("Hom")(P, Q[1]) tilde.eq (P_1 -> Q_0) slash lr(\{ f_1 d_Q + d_P f_0 \}) $
而当 $n >= 2$ 时消失。因此二项复形预倾斜当且仅当其到自身的一次平移的态射全为零。

#theorem[Aihara–Iyama 倾斜突变][
设 $cal(C)$ 为具有限双积的预三角范畴，$X plus.o Q$ 预倾斜，$Q' in "Add"(Q)$，而 $X -> Q'$ 是左极小 $"Add"(Q)$-逼近。则 $X -> Q' -> Y -> X[1]$ 的第三项 $Y$ 仍预倾斜；若 $X in.not "Add"(Q)$，则 $Y in.not "Add"(Q)$，特别地 $Y$ 非零；若 $cal(C)$ 为三角范畴且 $X plus.o Q$ 倾斜，则 $Y$ 亦倾斜。对偶地，由右极小逼近 $Q' -> X$ 得到的右突变 $Y'$ 满足相应的结论，且当 $op("End")(X)$ 为局部环时 $op("End")(Y')$ 也是局部环。取 $f : P_0 -> Q'$ 为左极小 $"Add"(Q)$-逼近，则二项复形 $[P_1 -> P_0]$ 与 $Q[0]$ 的双积在 $K(cal(C))$ 中预倾斜，而前者本身不属于 $"Add"(Q[0])$。
]

最后，有界同伦范畴 $K^b(cal(C))$ 是代数三角范畴：其逐项分裂的正合结构是 Frobenius 的，投射-内射对象恰为可缩复形，由此得到 Frobenius 增强与八面体公理。代数性沿三角等价与同构封闭的三角全子范畴遗传，因而 $K^b("proj"-A)$ 与 $K^b("Add"(M))$ 都是代数三角范畴。
