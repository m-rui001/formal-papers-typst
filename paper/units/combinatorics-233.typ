== 图谱：非回溯算子、拉普拉斯谱与典型图族

设 $G$ 为有限简单图，顶点集为 $V$，边集为 $E$。把每条边拆成一对方向相反的箭头，其全体记为 $D$；箭头 $a$ 的起点与终点记为 $s(a)$、$t(a)$，反向箭头记为 $overline(a)$。

#definition[非回溯矩阵与素圈][在 $D$ 上令箭头邻接矩阵 $B$ 的 $(a,b)$ 元在 $t(a)=s(b)$ 时为 $1$，反向矩阵 $J_0$ 的 $(a,b)$ 元在 $b = overline(a)$ 时为 $1$。非回溯矩阵为 $T = B - J_0$，而 $J_0$ 恰为 $B$ 与其转置的逐项乘积。长度为 $n$ 的闭非回溯游走若不是更短闭游走的幂，则称为素圈；素圈按循环旋转等同，长度为 $n$ 的素圈类个数记为 $pi_G(n)$。]

闭非回溯游走与 $T^n$ 的对角元一一对应，于是 $op("Tr")(T^n) = sum_(d divides n) d pi_G(d)$，反演即得 $n pi_G(n) = sum_(d divides n) mu(n/d) op("Tr")(T^d)$。

#theorem[Bass 行列式恒等式][设 $R$ 为交换环，$u in R$，$A$ 为邻接矩阵，$Delta$ 为度矩阵，则
$ (1 - u^2)^(|V|) op("det")(I - u T) = (1 - u^2)^(|E|) op("det")(I - u A + u^2 (Delta - I)) $；
当 $1-u^2$ 可逆或 $|V| <= |E|$ 时，可约去公因子。]
#proof[将 $I - u T$ 按箭头反向配对分块，借助 $J_0$ 为逐项乘积这一事实消元，化为 $2|V|$ 阶的 Bass 伴随矩阵，再用块行列式公式。]

以素圈类为“素数”，定义 Ihara–Selberg zeta 级数 $zeta_G(X) = product_(c) (1 - X^(|c|))$，其中 $c$ 遍历全部素圈类，$|c|$ 为其长度。

#theorem[Ihara–Selberg zeta 级数][设 $R$ 为交换环，则在形式幂级数环 $R chevron.l X chevron.r$ 中 $zeta_G(X) op("det")(I - X T) = 1$；在有理数代数上 $zeta_G(X) = op("exp")(sum_(n >= 1) op("Tr")(T^n) X^n / n)$，且 $zeta_G'(X) op("det")(I - X T) = sum_(n >= 0) op("Tr")(T^(n+1)) X^n$。若 $u in bb(C)$ 且 $norm(u) abs(D) < 1$，则无穷乘积 $product_(c) (1 - u^(|c|))$ 绝对收敛并给出同一函数。]

组合拉普拉斯矩阵 $L = Delta - A$ 实对称，其特征值皆非负，$0$ 的重数等于连通分支数。记 $P_mu$ 为到 $mu$-特征空间的正交投影。

#theorem[拉普拉斯谱分解与热核][各特征空间两两正交，$sum_mu P_mu = I$，$L^k = sum_mu mu^k P_mu$。连续时间热核 $H_t = op("exp")(-t L)$ 满足 $H_(s+t) = H_s H_t$ 与 $H_t^top = H_t$，并有谱展开 $H_t = sum_mu op("exp")(-t mu) P_mu$；它满足热方程 $dif H_t = - L H_t dif t$，每行之和为 $1$。若 $G$ 连通，则 $H_t(u,v) -> 1/abs(V)$，归一化热核 $H_t(u,v)/H_t(u,u) -> 1$；完全图还满足该比值关于 $t$ 单调不减。]

#theorem[典型图族的谱][路径图 $P_n$ 的拉普拉斯特征值为 $4 sin^2(pi k/(2n))$（$0 <= k < n$），代数连通度为 $4 sin^2(pi/(2n))$，其任意重箱积的代数连通度与之相同。圈图 $C_m$（$m >= 3$）的代数连通度为 $2 - 2 cos(2 pi/m)$，最大特征值不超过 $4$，且当 $m$ 为偶数时等于 $4$。$q$ 元 Hamming 图 $H(n,q)$ 的邻接特征值为 $n(q-1) - q i$（$0 <= i <= n$）；Johnson 图的邻接特征值为 $(k-ell)(n-k-ell) - ell$，重数为 $binom(n,ell) - binom(n,ell-1)$。]

超立方体上的连续时间量子游走有显式振幅 $cos^(n-h) t (i sin t)^h$，其中 $h$ 为两端点的 Hamming 距离；于时刻 $pi/2$ 发生对径点间的完全态转移，并以 $pi$ 为周期。诱导子图的邻接特征值与原图满足 Cauchy 交错，而 Rayleigh 商给出星图最大特征值不小于 $sqrt(d)$。Hofmeister 界 $sqrt((sum_v d(v)^2)/abs(V)) <= rho(G)$ 在连通时取等当且仅当图为正则或半正则二部图。以顶点-边关联矩阵作 Gram 分解可得线图的最小邻接特征值不小于 $-2$；对 $r$-正则图，Sachs 恒等式把线图的特征多项式写成 $(X+2)^(|E|-|V|) chi_G(X+2-r)$，迭代线图保持同谱关系。

广义拉普拉斯矩阵在连通图上有简单的最小特征值与正特征向量，Cheeger 型不等式给出 $a(G) <= 2 h(G)$ 与 $h(G)^2 <= 2 Delta a(G)$；结合闭球体积上界 $(Delta+1)^r$，可得围长任意大的有界度边扩张图。有限阿贝尔群上的对称 Cayley 图为整谱图当且仅当其连接集属于由全体子群生成的布尔代数。对有向图，以六次单位根加权的 Hermite 邻接矩阵可由特征标对角化，由此可判定整谱性与 Eisenstein 整性。Grover 游走的演化算子 $U = (2 D D^top - I) S$ 是酉的，其周期性等价于全部特征值均为单位根。
