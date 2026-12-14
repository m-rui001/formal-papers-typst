== 量子信道与量子信息处理

#definition[有限维量子装置][
设 $n$ 级量子系统对应矩阵代数 $M_n(bb(C))$。密度矩阵 $rho$ 是半正定且 $op("Tr") rho = 1$ 的矩阵，纯态为 $psi psi^†$。POVM 是有限族 $A_x$，满足 $A_x >= 0$ 且 $sum_x A_x = 1$；量子仪器 $J_x$ 是有限族完全正映射，且 $sum_x J_x$ 保迹。量子信道 $cal(N)$ 是完全正保迹线性映射 $M_n(bb(C)) -> M_m(bb(C))$。线性映射 $Phi$ 的 Hilbert–Schmidt 伴随由 $op("Tr")(Phi(X)Y)=op("Tr")(X Phi^†(Y))$ 刻画。
]

#theorem[Choi–Kraus–Stinespring 表示][
取矩阵单位 $E_(i j)$，线性映射 $Phi: M_n(bb(C)) -> M_m(bb(C))$ 的 Choi 矩阵为 $C_Phi = sum_(i,j) E_(i j) times.o Phi(E_(i j))$。则 $Phi$ 完全正，当且仅当 $C_Phi$ 半正定，也当且仅当存在有限 Kraus 族 $K_s$ 使 $Phi(X) = sum_s K_s X K_s^†$。此时 $Phi$ 保迹当且仅当 $sum_s K_s^† K_s = 1$，等价地其 Heisenberg 对偶保单位。每个量子信道存在 Stinespring 等距扩张 $V$，满足 $V^† V = 1$ 且 $Phi(X) = op("Tr")_2(V X V^†)$，并可取线性无关的最小 Kraus 族。
]
#proof[Choi 矩阵的半正定分解给出 Kraus 算符；对等距扩张取环境并作部分迹即得 Stinespring 形式，保迹条件由循环性推出。]

#theorem[测量与信道的相容性][
两个 POVM $A,B$ 相容，当且仅当存在联合 POVM $G$，其两个边缘分别为 $A,B$；两个信道 $Phi_1,Phi_2$ 相容，当且仅当存在联合广播信道 $Gamma$，其两个部分迹分别等于 $Phi_1,Phi_2$。POVM 与信道的相容性由联合仪器刻画。每个 POVM 均由矩阵平方根共轭给出的典范仪器实现；若存在联合仪器，Weyl–Heisenberg 扭转保持联合性。非平凡有限维系统上，恒等信道与自身不相容，即不可克隆定理。二维系统中，Pauli-$Z$ 与 Pauli-$X$ 的锐 POVM 互不相容，且 Pauli-$Z$ 观测与恒等信道不相容。
]

锐 POVM 恰为标准正交基的秩一投影族；互相无偏的两组锐 POVM 满足 $op("Tr")(A_x B_y)=1/n$。多时隙量子梳的 Choi 算子恒为正，其与性能张量的连接积配对等于复合信道与目标矩阵的配对。保厄米且保迹的映射可写成两量子信道的实线性组合之差。

#theorem[数据处理与收缩][
设 $cal(N)$ 为任意量子信道。Umegaki 相对熵 $D(rho || sigma)$ 在等迹半正定矩阵对上联合凸，并在 $cal(N)$ 下不增；BKM 度量 $g_sigma(X)$ 满足 $g_(cal(N)(sigma))(cal(N)(X)) <= g_sigma(X)$；根 Uhlmann 保真度 $F_"root"$ 不减，等价地 Bures 距离不增。迹范数、Hockey–Stick 散度及迹距离收缩系数给出同一收缩；等迹正定矩阵的 Umegaki 相对熵由 Frenkel 的 Hockey–Stick 积分表示。若信道保单位，则 von Neumann 熵不减，且相对极大混合态的 Umegaki 相对熵不增。
]

#theorem[GKSL 生成元][
有限维矩阵代数上一族量子信道若构成连续半群 $t -> op("exp")(t L)$（$t >= 0$），则存在厄米矩阵 $H$、半正定 Kossakowski 矩阵 $alpha$ 与跳跃算符 $F_k$，使
$ L(X) = -i lr([H, X]) + sum_(k,l) alpha_(k l) (2 F_k X F_l^† - lr(\{F_l^† F_k, X\})) . $
反之，任一此类生成元生成保迹完全正半群。等价地，生成元可分解为哈密顿交换子与正权耗散项之和，且可对角化跳跃算符。
]

连续变量情形以相空间协方差矩阵 $Gamma$ 与位移向量 $d$ 描述高斯态，其满足不确定性条件 $Gamma + i Omega_mu >= 0$；高斯信道按 $Gamma -> K Gamma K^T + M$ 与位移的仿射变换作用，其中 $M$ 对称并满足完全正条件。对任意复相位空间向量 $w$，在所有高斯态上的二次型下确界为 $inf_rho op("Re")(w^† Gamma_rho w) = abs(w^† Omega_mu w)$。高斯超信道由线性后处理、正交变换与噪声参数刻画，其对信道的作用可分解为顺序复合。
