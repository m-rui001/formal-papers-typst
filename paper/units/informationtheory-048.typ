== 酉设计与高阶 Haar 矩

设 $p$ 为素数，$F$ 为 $bb(F)_p$ 的有限扩张，记 $tau(a) = "Tr"_(F \/ bb(F)_p)(a)$ 为域迹。$F$ 的两组 $bb(F)_p$-基 $(alpha_i)_(i in I)$ 与 $(beta_i)_(i in I)$ 称为迹对偶的，若对一切 $i, j in I$ 有 $tau(alpha_i beta_j) = delta_(i j)$。给定一组基，其迹对偶基存在且唯一；在这样一对基下，$tau(a b)$ 恰为 $a$、$b$ 的坐标向量的内积。在 $bb(F)_p$ 上取循环移位矩阵 $T$ 与对角相位矩阵 $R$，后者的第 $x$ 个对角元为本原 $p$ 次单位根的 $x$ 次幂。

#definition[Weyl–Heisenberg 算子与 Pauli 算子][
  对 $u, v in bb(F)_p$ 令 $W_(u v) = T^u R^v$。这些算子满足乘积律与辛交换律：乘积仍是 $W_(u+u', v+v')$ 乘以一个单位根相位，交换相位由辛形式 $u v' - u' v$ 决定；又 $(W_(u v))^dagger = omega^(u v) W_(-u, -v)$。它们在 Hilbert–Schmidt 内积下两两正交，因而构成 $p times p$ 复矩阵空间的一组基。给定迹对偶基对 $(alpha, beta)$ 及 $a, b in F$，将 $a$、$b$ 分别按 $alpha$、$beta$ 展开为坐标，并逐坐标取相应的 $W$ 作张量积，即得单个系统的 Pauli 算子 $E_(a b)$；对有限多个系统再作张量积，即得多系统 Pauli 算子，其共轭转置为 $omega^(chevron.l a, b chevron.r) E_(-a, -b)$，其中 $chevron.l a, b chevron.r$ 是各系统域迹之和。
]

设 $d$ 为有限指标集，记 $n = |d|$，$U(d)$ 为 $d times d$ 复酉矩阵群，赋归一化 Haar 概率测度。

#definition[Haar 旋转与酉设计][
  一阶 Haar 旋转为 $cal(T)_1(O) = integral U O U^dagger dif U$；$k$ 重张量空间上的 Haar 旋转为 $cal(T)_k(O) = integral U^(times.o k) O (U^(times.o k))^dagger dif U$。非空有限酉集合 $S$ 称为酉 $k$-设计，若对一切 $k$ 重算子 $O$，经验平均 $frac(1, |S|) sum_(V in S) V^(times.o k) O (V^(times.o k))^dagger$ 等于 $cal(T)_k(O)$。对酉群上的概率测度可同样定义精确设计，并以算子范数定义 $epsilon$-近似设计。
]

#theorem[一阶 Haar 矩与 Roy–Scott 界][
  设 $n >= 1$。则 $cal(T)_1(O) = frac(op("Tr") O, n) 1$，且与一切酉矩阵交换的矩阵恰为恒等矩阵的数量倍。因此酉 $1$-设计恰为其经验平均等于完全退极化信道 $O mapsto frac(op("Tr") O, n) 1$ 的酉集合；对这样的 $S$，任意矩阵有展开
  $ M = frac(n, |S|) sum_(V in S) op("Tr")(V^dagger M) V, $
  且 $|S| >= n^2$，等号成立当且仅当 $S$ 在 $bb(C)$ 上线性无关。
]
#proof[Haar 平均落在酉作用的换位代数中，由 Schur 引理该代数由恒等矩阵张成，与迹比较即得系数。将矩阵单位按此展开式求和便得重构公式，而基数界由矩阵空间的维数比较得到。]

在 $k$ 重张量空间上，置换 $pi in S_k$ 诱导重排算子 $P_pi$。若 $pi$ 的各循环长度为 $l$，则 $op("Tr")(P_pi A^(times.o k)) = product op("Tr")(A^l)$；特别地 $op("Tr") P_pi = n^(c(pi))$，$c(pi)$ 为循环数。$k$ 重对称子空间的维数为 $binom(n+k-1, k)$，其正交投影是诸 $P_pi$ 的平均；Haar 旋转逐点固定每个 $P_pi$。

#theorem[$k$ 重 Haar 旋转的 Weingarten 展开][
  记置换 Gram 矩阵为 $G(sigma, pi) = n^(c(sigma^(-1) pi))$，并令 $"Wg" = G^(-1)$。若 $G$ 可逆（例如 $k! binom(n+k-1, k) < 2 n^k$），则
  $ cal(T)_k(A) = sum_(sigma in S_k) sum_(pi in S_k) "Wg"(sigma, pi) op("Tr")(A P_pi^dagger) P_sigma. $
  若记 $eta = frac(k! binom(n+k-1,k), n^k) - 1 < 1$，则 $norm("Wg"(1) - n^(-k)) <= n^(-k) frac(eta^2, 1-eta)$，且 $sum_(pi != 1) norm("Wg"(pi)) <= n^(-k) frac(eta, 1-eta)$。
]
#proof[把 Haar 平均按置换算子展开，其系数满足以 $G$ 为系数矩阵的线性方程组，故由 $G$ 的逆给出。误差界来自对 $n^(-k) G = 1 + E$ 的 Neumann 级数求逆。]

#theorem[二阶 Haar 矩与经典影子通道][
  设 $F$ 为二重张量空间上的交换算子，$n >= 2$。与 $U^(times.o 2)$ 对一切酉 $U$ 交换的矩阵恰为 $alpha 1 + beta F$。记 $t = op("Tr") O$，$s = op("Tr")(O F)$，则
  $ cal(T)_2(O) = frac(t - s \/ n, n^2 - 1) 1 + frac(s - t \/ n, n^2 - 1) F. $
  特别地，若 $O F = O$，则 $cal(T)_2(O) = frac(t, n(n+1))(1 + F)$。若 $S$ 为酉 $2$-设计，则测量信道
  $ cal(M)_S(O) = frac(1, |S|) sum_(V in S) sum_(j in d) (V^dagger O V)_(j j) V |j chevron.r chevron.l j| V^dagger $
  等于 $frac(O + op("Tr")(O) 1, n+1)$，其逆为 $O mapsto (n+1) O - op("Tr")(O) 1$。若 $S$ 为酉 $3$-设计而 $O$ 为无迹 Hermite 算子，则该逆估计量的二阶矩不超过 $3 op("Re") op("Tr")(O^2)$。
]
#proof[二重复位代数由 $1$ 与 $F$ 张成，系数由与 $1$、$F$ 配对的迹恒等式解出。影子信道是二阶列矩公式对基投影求和的结果，三阶设计的矩界则由三重复制的 Haar 迹恒等式给出。]

#corollary[极小一阶设计与 Clifford 设计][
  由迹对偶基构造的无相位 Pauli 集合构成酉 $1$-设计，其基数恰为所在矩阵空间维数的平方，故达到 Roy–Scott 界。在单量子位情形，四元射影 Pauli 集合是极小酉 $1$-设计，却不是酉 $2$-设计；二十四元射影 Clifford 集合是酉 $3$-设计。对任意有限量子位集，多量子位 Clifford 群有限，并构成酉 $3$-设计；局部 Clifford 群与 CNOT-二面体群同样有限，其信道旋转可写成显式的超算子投影公式。
]
#proof[Pauli 集合的基数与正交性由张量积结构给出。Clifford 的三阶设计性归结为三重复位代数由六个置换算子张成，而 Clifford 的作用在该代数上与 Haar 作用一致。]

酉设计的阶具有单调性：酉 $k$-设计自动是任意 $t <= k$ 阶设计。平均门保真度与过程保真度满足 Horodecki 关系 $n (1 - F_p) = (n+1)(1 - bar(F))$，二者之比与所选基态无关。
