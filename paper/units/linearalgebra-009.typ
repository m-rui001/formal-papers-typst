== 维数、直和与线性自同态的结构

设 $R$ 为交换环，$M$ 为 $R$-模，$f in op("End")_R(M)$。对 $mu in R$ 与 $k in bb(N)$，置
$ E_mu^k(f) = op("ker")((f-mu op("id")_M)^k), quad I_mu^k(f) = op("im")((f-mu op("id")_M)^k) $。
再令 $E_mu^infinity(f)$ 为各 $E_mu^k(f)$ 的并，$I_mu^infinity(f)$ 为各 $I_mu^k(f)$ 的交。若 $E_mu^1(f) != 0$，称 $mu$ 为特征值；若 $E_mu^1(f) subset E_mu^infinity(f)$，称其为缺陷特征值；若它为特征值且二者相等，则称其为半单特征值。

若 $M=dot.o.big_(i in I)M_i$，称此式为内部直和分解；若 $U=dot.o.big_(i in I)(U inter M_i)$，称 $U$ 为齐次子模。对除环 $K$ 上的线性映射 $h:M->N$，若 $op("dim")_K(N/op("im")h)=1$，则称 $h$ 余秩一。

#lemma[直和与余秩][
设 $R$ 满足强秩条件，且 $M$ 为自由子模族的内部直和。则各分量的基合并为 $M$ 的基，且
$ op("rank")_R M = sum_(i in I) op("rank")_R M_i $，
其中右端按基数求和。若 $U$ 为齐次子模且各 $U inter M_i$ 均为自由模，则
$ op("rank")_R U = sum_(i in I) op("rank")_R(U inter M_i) $。
若 $y in N without op("im")h$，则 $h$ 余秩一当且仅当 $op("im")h+K dot y=N$。在交换域上，这又等价于 $op("dim")_K op("ker")h^*=1$；若 $M,N$ 有限维且维数相等，则还等价于 $op("dim")_K op("ker")h=1$。
]

对 $v in M$，定义 Krylov 子模
$ cal(K)_f(v)=op("span")_R lr(\{ f^n(v) | n in bb(N) \}) $。
若它等于 $M$，则称 $v$ 为循环向量，并称 $f$ 为循环自同态。多项式求值映射以 $p(f)(v)$ 为值，其核是 $v$ 的零化理想。

#theorem[多项式结构与 Fitting 分解][
若 $M$ 同时为诺特模和阿廷模，则对每个 $mu$ 存在指标 $n$ 使上述两滤链同时稳定，并且
$ M=E_mu^n(f) dot.o.big I_mu^n(f)=E_mu^infinity(f) dot.o.big I_mu^infinity(f) $。
若线性同构 $e$ 满足 $e f=g e$，则它把 $E_mu^k(f)$ 与 $I_mu^k(f)$ 分别送到对应的 $E_mu^k(g)$ 与 $I_mu^k(g)$；对直和族有
$ E_mu^k(dot.o.big_(i in I)f_i)=dot.o.big_(i in I)E_mu^k(f_i) $。
在有限维域空间 $V$ 上，$f$ 为循环自同态当且仅当
$ op("deg")mu_(K,f)=op("dim")_K V $，
也当且仅当 $mu_(K,f)=chi_f$；此时把 $V$ 视为 $K[X]$-模，有
$ V_f arrow.l.r.double K[X]/(mu_(K,f)) $，
且 $f$ 的中心化子为 $K[f]$。对有限个两两互素的多项式 $p_i$，
$ op("ker")((product_(i in s)p_i)(f))=dot.o.big_(i in s)op("ker")(p_i(f)) $；
若 $f$ 循环且 $d$ 整除 $mu_(K,f)$，则 $op("dim")_K op("ker")(d(f))=op("deg")d$。
]
#proof[核滤链上升而像滤链下降；在共同稳定处，移位自同态在稳定核上幂零、在稳定像上可逆，由此得到直和分解。循环向量的求值映射满射且其核由极小多项式生成；贝祖等式则给出互素多项式核的直和分解及相应维数公式。]

对偶与换基保持上述多项式结构。有限阶时
$ E_mu^k(f^*)=I_mu^k(f)^perp $；
若 $E_mu^k(f)$ 与 $I_mu^k(f)$ 互补，则限制映射给出
$ E_mu^k(f^*) arrow.l.r.double (E_mu^k(f))^* $。
记 $iota:R->A$ 为交换 $R$-代数的结构映射，$f_A$ 为标量扩张。若 $A$ 平坦，则
$ A times.o_R E_mu^k(f) arrow.l.r.double E_(iota(mu))^k(f_A) $；
忠实平坦性还可检测纯张量的归属、特征值及包含关系。有限维时，$mu$ 为缺陷特征值当且仅当
$ op("dim")_K E_mu^1(f)<op("mult")_mu(chi_f) $，
半单性则对应等号。

以下允许 $R$ 仅为结合环。给定线性函数 $phi:M->R$ 与 $v in M$，秩一自同态 $phi times.o v$ 作用为 $x$ 映到 $phi(x) dot v$。若 $R$ 交换且 $M$ 有限生成射影，则定义分裂无关的反向特征多项式
$ P_f(X)=op("det")_M^("proj")(op("id")_M-X f) $。

#theorem[秩一扰动与射影行列式][
秩一自同态满足
$ (phi times.o v)^(n+1)=phi times.o(phi(v)^n dot v) $。
扰动 $1-(phi times.o v)$ 可逆当且仅当 $1-phi(v)$ 为可逆元；若 $u=1-phi(v)$ 可逆，则其逆为 $1+phi times.o(u^(-1) dot v)$。在有限生成射影模上，
$ op("det")_M^("proj")(op("id")_M-phi times.o v)=1-phi(v), quad P_(phi times.o v)(X)=1-phi(v)X $。
若 $f:M->N$、$g:N->M$ 定义在有限生成射影模之间，则 $P_(g compose f)=P_(f compose g)$。
]
#proof[秩一算子的复合只改变函数或向量槽，因此其幂与可逆性都归结为标量自配对。射影行列式可在分裂后计算，而矩形恒等式保证所得结果与所选分裂无关。]

对 $Delta subset.eq op("End")_R(V)$，若每个向量都含于某个有限生成的 $Delta$-不变子模，则称 $Delta$ 局部有限；若其每个有限子集局部有限，则称其弱局部有限。若对每个向量及 $Delta$ 中的任意序列，某个正长度的前缀乘积 annihilates 该向量，则称 $Delta$ 局部幂零；若长度可对所有字统一选取，则称其一致局部幂零。有限局部幂零集必一致局部幂零，局部幂零集必弱局部有限；有限生成的局部幂零李子代数局部有限。在诺特环上，若 $Delta$ 与 $T$ 均局部有限且对每个 $F in Delta$ 都有 $T F-F T in Delta$，则 $Delta union lr(\{T\})$ 仍局部有限。

#corollary[三个自同构之和][
设 $G$ 为阿贝尔群。$G times G$ 的每个自同态，以及 $G^n$ 的每个自同态（$n>=2$），均可写成三个自同构之和。
]

例如，有限支撑序列空间上的右移是单射却余秩一；$bb(Q)[X]$ 上的求导局部有限，而乘以 $X$ 不局部有限。在 $bb(Z)$ 上取 $f=2op("id")$，模 $2$ 换基后零特征空间严格变大，说明平坦性不可省略；二阶若尔当块给出缺陷特征值，而恒等自同态在二维域空间上不是循环的。
