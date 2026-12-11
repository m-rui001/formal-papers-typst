== 半线性群与域的 Hopf–Galois 结构

设 $R$ 为环。群 $R^times$ 与环自同构群的半直积作用于 $R$ 的加法群：$(a,sigma)$ 把 $x$ 送到 $a sigma(x)$。此作用忠实，其像记为 $Gamma(R)$，称为一维一般半线性群。左乘构成的子群记为 $Gamma_0(R)$，环自同构构成的子群记为 $Gamma_("Gal")(R)$。提取自同构分量给出满射
$ pi_R: Gamma(R) arrow.r.twohead "RingAut"(R) $
其核为 $Gamma_0(R)$，故后者在 $Gamma(R)$ 中正规。对 $D subset.eq Gamma(R)$，令
$ C_R(D)=lr(\{ x in R | forall g in D, g(x)=x \}) $
固定加法子群对子群反变，并在共轭及加法群同构的搬运下相应变化。若 $R$ 无零因子，则 $Gamma_0(R)$ 在非零元上的作用自由；在非平凡无零因子环中，$D subset.eq Gamma_0(R)$ 非平凡当且仅当 $C_R(D)=0$。若 $v$ 为单位，记 $L_v$ 为左乘 $v$，则
$ L_v Gamma_("Gal")(R) L_v^(-1)=C_(Gamma(R))(v) $
即单位 $v$ 的点稳定子群由 Galois 子群共轭得到。若 $F$ 为有限除环，则
$ abs(Gamma(F))=(abs(F)-1)abs("RingAut"(F)) $
特别地，$abs(Gamma(bb(F)_(p^n)))=(p^n-1)n$。

对正整数 $q,r$，若存在正整数 $d$ 使 $r divides q^d-1$，称其中最小者为 $r$ 关于底 $q$ 的乘法嵌入次数，记作 $e_q(r)$；否则约定为 $0$。当 $r>1$ 且 $op("gcd")(q,r)=1$ 时，$e_q(r)$ 就是 $q$ 模 $r$ 的乘法阶。线性算子称为不可约的，如果它没有非零真不变子空间。

#proposition[不可约有限阶算子的次数][设 $F$ 为含 $q$ 个元素的有限域，$V$ 为非零 $F$-向量空间。若 $T in op("End")_F(V)$ 不可约且乘法阶为 $r>=1$，则
$ op("dim")_F(V)=op("deg")(mu_T)=e_q(r) $
其中 $mu_T$ 是 $T$ 的最小多项式。]

#proof[有限阶使 $T$ 整于 $F$，而不可约性迫使 $mu_T$ 不可约。令 $d=op("deg")(mu_T)$；取非零向量后，多项式求值映射是满射，故前 $d$ 个迭代向量构成 $V$ 的基。其根的阶为 $r$，从而 $r divides q^d-1$，而不可约性排除更小的指数。]

在交换环上，半线性元的幂满足
$ (a,sigma)^r=(product_(k=0)^(r-1)sigma^k(a),sigma^r) $
若 $phi$ 在单位群上处处取 $q_0$ 次幂，则 $(a,phi^m)^r$ 的单位分量为 $a^(sum_(k=0)^(r-1)q_0^(m k))$，自同构分量为 $phi^(m r)$。若 $phi$ 的阶为 $n$，而 $(a,phi^j)$ 的阶为素数 $r$，则 $r divides n$，或该元素属于 $Gamma_0(R)$。控制不动点指数的几何和满足
$ op("gcd")(sum_(k=0)^(j-1)a^k,sum_(k=0)^(r-1)a^k)=abs(sum_(k=0)^(op("gcd")(j,r)-1)a^k) $

#definition[域 Hopf–Galois 结构][设 $L/K$ 为有限次域扩张，$H$ 为 $K$-Hopf 代数，并作为左模代数作用于 $L$。典范 $K$-线性映射
$ L times.o_K H -> op("End")_K(L), quad x times.o h arrow.r (y arrow.r x(h tack.r y)) $
称为域 Galois 映射；若它是双射，则称 $H$ 给出 $L/K$ 的域 Hopf–Galois 结构。]

由双射性立得 $op("dim")_K(H)=[L:K]$。若 $op("dim")_K(H)!=1$，且 $H$ 没有非平凡真 Hopf 子代数，则称该结构极小。

再设 $L/K$ 为有限 Galois 扩张，并令 $G="Gal"(L/K)$。置换群 $"Perm"(G)$ 的子群称为 Greither–Pareigis 子群，如果它在 $G$ 上正则，且被左正则子群正规化。对域 Hopf–Galois 结构 $H$，$L times.o_K H$ 中的 $L$-群样元置换 $G$，其像记为 $N_H$，并有 $L$-双代数同构
$ L times.o_K H arrow.l.r.double L[N_H] $
反之，每个 Greither–Pareigis 子群 $N$ 给出
$ H_N=(L[N])^G $
其中 $G$ 同时作用于系数和群基；其基变换恢复 $L[N]$，所得 Greither–Pareigis 子群也恢复 $N$。

#theorem[Greither–Pareigis 分类][设 $H_1,H_2$ 给出同一有限 Galois 扩张 $L/K$ 的域 Hopf–Galois 结构。它们存在保持作用的 $K$-双代数同构，当且仅当 $N_(H_1)=N_(H_2)$。]

#proof[正向构造把 $H$ 的基变换识别为 $L[N_H]$。反向构造取 Galois 不变量，并恢复给定的正则子群。因此具有同一 $N$ 的结构都等价于 $H_N$；反之，保持作用的等价保持群样元及其置换像。]

正则子群 $N$ 将置换运算搬到 $G$ 上，从而赋予 $G$ 斜左 brace 结构；其加法群同构于 $N$，圆群同构于 $G$。

#theorem[Hopf 子代数与左理想][对 $L/K$ 上的域 Hopf–Galois 结构 $H$，其 Hopf $K$-子代数按包含关系同构于 $N_H$ 中在左正则共轭下不变的子群，并进一步同构于相应斜左 brace 的左理想。]

因此，$H$ 极小当且仅当相应 brace 非平凡且没有非平凡真左理想。经典结构 $K[G]$ 对应平凡 brace，亦即右正则子群；由左正则子群下降得到的典范非经典结构满足 $a dot b=b+a$。当 $G$ 非交换时，左右正则子群不同，故该结构确非经典。若 $[L:K]$ 为素数，则经典结构极小；例如 $bb(C)/bb(R)$ 的经典 Hopf–Galois 结构是极小的。
