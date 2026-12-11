== Coxeter 群：抛物子群、根的几何与 Tits 锥

设 $B$ 为指标集，$M=(m_(i j))$ 为 $B$ 上的 Coxeter 矩阵，$W$ 为由满足 $s_i^2=1$ 与 $(s_i s_j)^(m_(i j))=1$ 的简单反射 $s_i$ 生成的群，$ell$ 为相应的长度函数。对 $J subset B$，记 $W_J=chevron.l s_i : i in J chevron.r$，称为标准抛物子群。

#definition[抛物支撑与反射子群][
元素 $w$ 的抛物支撑是所有满足 $w in W_J$ 的指标集 $J$ 的交。它是有限集，且等于 $w$ 的任一约化字中出现的字母之集。共轭于某个 $s_i$ 的元素称为反射；子群 $H$ 称为反射子群，如果它由属于 $H$ 的反射生成。
]

#theorem[标准抛物子群的格结构][
映射 $J |-> W_J$ 与 $H |-> lr(\{ i in B | s_i in H \})$ 构成 $B$ 的子集格与 $W$ 的子群格之间的 Galois 连接：
$ W_J subset.eq H arrow.l.r.double J subset.eq lr(\{ i in B | s_i in H \}). $
因此 $J |-> W_J$ 是完备格同态，把指标集的并送到子群的和、把交送到交。若 $I$ 与 $J$ 不交且 Coxeter 图中没有连接二者的边，则 $W_(I union J) tilde.eq W_I times W_J$，并且 $W_I$ 与 $W_J$ 中元素之积的长度可加。
]

几何表示使 $W$ 作用在有限支撑实向量空间 $V=bb(R)^((B))$ 上，其上有规范的对称双线性型；记 $Phi^+$ 为正根集，$alpha_i$ 为单根。对 $beta in Phi^+$，定义根深度 $d(beta)$ 为把 $beta$ 送到某个单根的元素的最短长度。则 $d(beta)=0$ 当且仅当 $beta$ 为单根，而反射 $s_beta$ 的长度为 $2d(beta)+1$；每个反射都有形如 $mu s_i mu^(-1)$ 的回文约化表示，其中 $ell(mu)=d(beta)$。用单反射共轭非单根的 $s_beta$ 时，长度依 $B(alpha_i,beta)$ 的符号分别减少 $2$、保持不变或增加 $2$，根深度相应地减少 $1$ 或不变。

#theorem[基本腔的刚性与 Tits 锥][
设 $W$ 通过对偶表示作用于代数对偶 $V^*$，$C_0$ 为闭基本腔。对 $phi in C_0$，记 $I(phi)=lr(\{ i in B | phi(alpha_i)=0 \})$。若 $phi,psi in C_0$ 且 $w phi=psi$，则 $phi=psi$ 且 $w in W_(I(phi))$；即 $phi$ 的稳定子恰为标准抛物子群 $W_(I(phi))$。由各 $I$ 给出的基本面两两不交、非空并覆盖 $C_0$，其中 $I=emptyset$ 给出开基本腔，$I=B$ 给出零元。Tits 锥 $cal(C)=union.big_(w in W) w C_0$ 是 $V^*$ 中的凸锥，且 $phi in cal(C)$ 当且仅当 $phi$ 只在有限多个正根上取严格负值。特别地，$W$ 有限、反射集有限与 $cal(C)=V^*$ 三者等价。
]

#theorem[反射子群的规范生成元][
对子群 $H$，令 $N_H(w)$ 为 $w$ 的落在 $H$ 中的左反射逆集，并定义规范生成元
$ D(H)=lr(\{ t in H | t "为反射" and N_H(t)=lr(\{t\}) \}). $
则由 $D(H)$ 生成的子群等于 $H$ 中全体反射生成的子群；特别地，每个反射子群由其规范生成元生成。若 $H=chevron.l R chevron.r$ 由有限个反射生成，则 $D(H)$ 有限且其个数不超过 $R$ 的元素个数；反射 $t$ 属于 $chevron.l R chevron.r$ 当且仅当它在 $chevron.l R chevron.r$ 中共轭于 $R$ 的某个元素。以 $D(H)$ 为简单反射，$H$ 自身成为 Coxeter 群，其 Coxeter 矩阵的 $(s,t)$ 元为 $s t$ 的阶。
]

#theorem[短逆集与二元闭包][
记 $I(w)=lr(\{ beta in Phi^+ | w^(-1)(beta) in -Phi^+ \})$，$E_-(w)=lr(\{ beta in Phi^+ | ell(s_beta w)=ell(w)-1 \})$，并对 $A subset Phi^+$ 令 $op("cone")(A)$ 为 $A$ 的非负实张成与 $Phi^+$ 的交。则 $E_-(w) subset I(w)$，且 $beta in I(w)$ 属于 $E_-(w)$ 当且仅当 $beta in.not op("cone")(I(w) without lr(\{beta\}))$；等价地，$op("cone")(E_-(w))=I(w)$，而对 $A subset I(w)$ 有 $op("cone")(A)=I(w)$ 当且仅当 $E_-(w) subset A$。此外，有限集 $A subset Phi^+$ 与其补集都在二元非负张成下封闭，当且仅当 $A=I(v)$ 对某个 $v$ 成立；并且 $E_-(u)$ 的二元闭包恰为 $I(u)$。
]

每个 $w$ 唯一分解为 $u v$，其中 $u in H$，$v$ 在 $H$ 中没有左反射逆；右乘 $v$ 把 $H$ 的 Bruhat 序保序地嵌入 $W$ 的 Bruhat 序。对标准抛物子群 $W_J$ 作相应分解所定义的 $J$-扭曲 Bruhat 序局部有限，存在饱和链，并在 $W_J$ 有限时经左乘其最长元与通常的 Bruhat 序同构。在 A 型即对称群 $S_n$ 中，强 Bruhat 序由 tableau 判别法刻画：$u<=v$ 当且仅当对一切 $k,m$，$v$ 的秩矩阵元不超过 $u$ 的对应元；等价地，对每个 $k$，$u$ 的前 $k$ 个位置之像在列偏序下不超过 $v$ 的对应像，而 $k$ 元子集对应的 Grassmann 置换正是极大抛物子群 $S_k times S_(n-k)$ 的极小陪集代表。Dyer 的反射余循环理论则表明，Coxeter 生成集上的左反射逆集是唯一的反射余循环，反之反射生成集配上余循环即给出 Coxeter 系。

若对所有 $i != j$ 有 $m_(i j)=infinity$，则 $W$ 是各 $bb(Z)/2bb(Z)$ 的自由积：每个元素由唯一的约化字表出，约化字即无相邻重复字母的字，反射恰为非平凡的 2 阶元。右角 Coxeter 群中的有限阶元素只有 2 阶，且循环约化字的乘积是对合当且仅当其字母两两交换。

#corollary[有限性与残余有限性][
设 $B$ 有限。则对每个 $m$，$m$-小根集与 $m$-低元素集均有限；存在只依赖于该 Coxeter 系的常数 $Q$，使得与 $g$ 的距离超过 $Q$ 的反射墙必被另一反射的墙与 $g$ 分隔。此外 $W$ 残余有限；对任一无限残余有限群，给定避开单位元的有限集 $S$ 与指标界 $n_0$，存在与 $S$ 不交且指标至少为 $n_0$ 的有限指数正规子群。特别地，von Dyck 三角形群残余有限。
]

在三角形群 $Delta(2,k,g)$（$k>=3$，$g>=6$）中，形如 $x y^(a_0) x y^(a_1) dots.c x y^(a_(L-1))$、其中 $1<=L<=g$ 且 $1<=a_i<k$ 的交错字为平凡元，当且仅当 $L=g$ 且全部 $a_i=1$ 或全部 $a_i=k-1$。
