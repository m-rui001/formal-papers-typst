== 射影表示、量子群与箭图

设 $k$ 为交换环，$G$ 为群。归一化因子组是满足 $alpha(1,g) = alpha(g,1) = 1$ 与 $alpha(g,h) alpha(g h,l) = alpha(g,h l) alpha(h,l)$ 的映射 $alpha : G times G -> k^times$。

#definition[射影表示与扭群代数][
$G$ 在 $k$-模 $V$ 上的 $alpha$-射影表示是线性自同构族 $(rho_g)_(g in G)$，使 $rho_g rho_h = alpha(g,h) rho_(g h)$。扭群代数 $k_alpha lr([G])$ 是以 $e_g$ 为基、乘法为 $e_g e_h = alpha(g,h) e_(g h)$ 的结合代数；$rho$ 使 $V$ 成为左 $k_alpha lr([G])$-模，其子模恰是 $rho$-不变子空间。
]

线性映射 $f : V_1 -> V_2$ 满足 $f rho_1(g) = rho_2(g) f$ 时称为两个射影表示的交织映射。射影等价允许两边相差归一化标量：存在线性同构 $e$ 与归一化 $c : G -> k^times$，使 $e rho_1(g) = c(g) rho_2(g) e$；射影等价的表示在 Schur 乘子中同类，不可约性也互相传递。不可约性即不变子空间只有 $0$ 与 $V$，等价于 $V$ 是单 $k_alpha lr([G])$-模。

#lemma[射影 Schur 引理][
不可约射影表示之间的非零交织映射是同构，其自同构环为除环；若 $k$ 为代数闭域且表示有限维，则交织自同构只有标量。
]

#proof[核与像仍是不变子空间，故非零交织映射既单又满；代数闭域情形再用有限维除代数只有 $k$。]

令 $kappa_alpha(x,g) = alpha(x,g) alpha(x g, x^(-1)) alpha(x, x^(-1))^(-1)$，则 $e_x e_g e_x^(-1) = kappa_alpha(x,g) e_(x g x^(-1))$。若凡与 $g$ 交换的 $x$ 都满足 $alpha(x,g) = alpha(g,x)$，称 $g$ 为 $alpha$-正则元；共轭类的所有代表元都正则时称该共轭类正则。

#theorem[扭群代数中心的基][
设 $G$ 有限，$k$ 为整环。对每个 $alpha$-正则共轭类取代表元 $g$，则扭共轭类和 $sum_x e_x e_g e_x^(-1)$（$x$ 遍历 $G$ 对 $g$ 的中心化子的左陪集）构成中心 $Z(k_alpha lr([G]))$ 的一组 $k$-基，从而中心的秩等于 $alpha$-正则共轭类的个数。
]

#proof[和式在左陪集上为常数，故落在中心；把中心元按基元展开并比较各共轭类上的系数，即得结论。]

若 $|G|$ 在 $k$ 中可逆，Reynolds 平均 $f mapsto |G|^(-1) sum_g rho_g f rho_g^(-1)$ 保持交织性，并给出互补投影。

#theorem[扭 Maschke 定理][
设 $G$ 有限，$k$ 为域且 $|G|$ 在 $k$ 中非零。则射影表示的每个不变子空间都有不变直和补，$V$ 是半单 $k_alpha lr([G])$-模，且 $k_alpha lr([G])$ 是半单环。
]

#proof[对投影到不变子空间的线性映射作 Reynolds 平均，得到与 $rho$ 交织的幂等映射，其核即所求的补。]

特征 $2$ 中 $bb(F)_2^2$ 上的上三角剪切说明该条件不可去：不变直线没有不变补，相应的扭群代数也不是半单环。

当 $G$ 为阿贝尔群时，$omega_alpha(x,y) = alpha(x,y) alpha(y,x)^(-1)$ 是反对称双特征，其根 $R_alpha = lr(\{ g | omega_alpha(x,g) = 1 \})$ 恰由 $alpha$-正则元组成；$k_alpha lr([G])$ 交换当且仅当 $R_alpha = G$，而 $R_alpha = bot$ 时它是单环。设 $k$ 为代数闭域、$G$ 有限阿贝尔，则有限维不可约射影表示满足 $(dim_k V)^2 = lr([G : R_alpha])$，对子群的限制按 $R_alpha$ 的陪集作 Clifford 分解；有限循环群上 Schur 乘子为零。一般子群的情形由诱导表示与共轭表示处理，Frobenius 互反律与 Mackey 判别法刻画其不可约性。

量子群部分取 $q in bb(C)^times$。$U_q(frak("sl")_2)$ 的 Lusztig 辫自同构 $T_q$ 由 $E mapsto -F K$、$F mapsto -K^(-1) E$、$K mapsto K^(-1)$ 给出，并固定量子 Casimir 元；阶梯模 $L_m^epsilon$ 上相应的反射算子满足 $T_(m,epsilon)(x v) = T_q(x) T_(m,epsilon)(v)$。取 $s^2 = q$，截断的拟 $R$-矩阵与 Cartan 权配对算子复合得到泛 $R$-矩阵，再与换位复合得到辫同构 $c_(m,n)(s)$。

#theorem[辫关系与缎带平衡][
设 $q$ 为一般量子参数，$s^2 = q$。辫同构满足三重张量积上的 Yang–Baxter 关系；在 Clebsch–Gordan 分解的第 $j$ 个直和项上，双辫复合为标量 $s^(k(k+2) - m(m+2) - n(n+2))$，其中 $k = m + n - 2j$，从而缎带扭曲 $theta_m(s) = s^(m(m+2))$ 满足 $(theta_m times.o theta_n) c_(n,m) c_(m,n) = theta_k$。基本表示上 $hat(R)_1 = s c_(1,1)(s)$ 满足 $(hat(R)_1 - q)(hat(R)_1 + q^(-1)) = 0$。
]

箭图部分设 $Q$ 为箭图。完备路径代数是全体有向路上的系数函数，乘法为后因子在前的卷积，路径代数是其中有限支撑的部分。箭头理想 $frak(m)$ 的幂给出 $frak(m)$-进赋值与非阿基米德 Hausdorff 拓扑，$1 + frak(m)$ 中元素皆可逆。势是支撑在正长度有向圈上的级数，对箭头 $a$ 的循环导数 $partial_a$ 连续且在循环等价下不变；完备 Jacobian 代数是 $hat(k Q)$ 模去由所有 $partial_a W$ 生成的理想之闭包。

固定顶点模 $V = (V_i)$ 后，箭图表示等同于仿射表示空间 $op("Rep")_k(Q,V) = product_(i,j) product_(a : i -> j) op("Hom")_k(V_i, V_j)$ 的点，顶点规范群的轨道对应同构类。轨道切映射 $tau_x$ 的核是 $op("End")_Q(M_x)$，它满射当且仅当 $M_x$ 的自扩张均分裂；有限维时 $dim_k op("im") tau_x = sum_i d_i^2 - dim_k op("End")_Q(M_x)$。闭路迹在规范作用下不变。零锥由正长度闭路均取幂零算子的表示组成，有限维幂零表示的箭头 socle 非零。任意定向的 $A_(N+1)$ 型箭图无圈且 Tits 型正定，其非负整数根恰为闭区间的特征向量，故不可约表示都是区间表示。砖表示即自同构环为除环的非零表示，单表示与稳定表示都是砖。

#theorem[单表示的维数向量][
设 $k$ 为代数闭域，$Q$ 为有限箭图。维数向量 $d$ 是某个有限维单表示的维数向量，当且仅当其支撑非空且强连通，并在每个顶点满足两个 Euler 不等式；支撑为有向圈时 $d$ 在其上恒为 $1$，无圈顶点上的一维单点情形除外。
]

#proof[必要性由单表示的子表示与 Euler 配对得到；充分性先用 Burnside 稠密性把路径算子张成整个自同态代数，再经箭头收缩与单位递减变形归纳构造。]

计数多项式 $n_d(X)$ 给出有限域上幂零表示的个数，幂零表示叠的体积满足 Euler 扭曲反演恒等式 $sum_(e <= d) op("vol")(underline(C)_(d-e)) q^(-lr(chevron.l d - e, e chevron.r)) / (q)_e = delta_(d,0)$。辅助箭图把长度不超过 $d$ 的路展开为分层无圈箭图，循环 McKay 箭图强连通当且仅当权值生成 $bb(Z) slash n bb(Z)$。
