== 周长、约化边界与可求长集上的微积分

#definition[局部有限周长与约化边界][
设 $E$ 为 $n$ 维实内积空间，$Omega subset.eq E$ 为开集，$s subset.eq E$。称 $s$ 在 $Omega$ 中具局部有限周长，若 $1_s$ 在 $Omega$ 上局部可积，且对每个紧集 $K subset Omega$ 存在开邻域 $U$ 使 $abs(D 1_s)(U) < infinity$；此时记 $P(s;Omega)=abs(D 1_s)(Omega)$。其约化边界 $partial^*(s;Omega)$ 由存在单位外法向 $nu_s(x)$、且相应极密度沿该法向在 $x$ 处等于 $1$ 的点组成。
]

约化边界对零测修改和区域限制不变；对平移、线性等距及加法 Haar 测度的选择按协变方式变化，零维时为空。约化边界及其外法向均 Borel 可测，外法向可延拓到全空间，并在变差测度意义下几乎处处等于负极密度。

#theorem[De Giorgi 结构定理与 Gauss–Green 公式][
在正维数下，任意 $s$ 的 $partial^*(s;Omega)$ 严格可数 $(n-1)$-可求长。若 $s$ 在 $Omega$ 中具局部有限周长，则
$ P(s;Omega)=cal(H)^(n-1)(partial^*(s;Omega)), $
且在其每一点有单位密度
$ lim_(r -> 0^+) frac(abs(D 1_s)(Omega inter B(x,r)), omega_(n-1) r^(n-1)) = 1, $
其中 $B(x,r)$ 为闭球。进而对紧支撑于 $Omega$ 的 $C^1$ 向量场 $phi$，
$ integral_(s) "tr"(D phi(x)) dif x = integral_(partial^*(s;Omega)) chevron.l phi(x), nu_s(x) chevron.r dif cal(H)^(n-1). $
]

#proof[
关键在局部吹胀。缩放约化边界的邻域后，周长度量极限只依赖切超平面，这给出点态单位密度；再以可数 Lipschitz 覆盖参数化，得到可求长性。最后将常向量场代入变差定义并分部积分，再对一般 $C^1$ 场叠加，即得公式。
]

#lemma[Lipschitz 余面积与可求长切片][
设 $f:E -> F$ 为 $K$-Lipschitz，$m="dim" E$，$ell="dim" F <= m$，并记 $J_f(x)$ 为 $D f(x)^*$ 的范数行列式。对可测集 $s subset.eq E$ 及 Borel 函数 $g >= 0$，
$ integral_E g(x) J_f(x) dif x = integral_F lr( integral_(s inter f^(-1)(y)) g(x) dif cal(H)^(m-ell) ) dif y. $
此外，对几乎处处 $y$，临界点（导数不存在或不满射）在相应纤维中的部分为 $cal(H)^(m-ell)$-零集。若 $M$ 可数 $k$-可求长且 $f$ 在 $M$ 上 Lipschitz，则 $M inter f^(-1)(y)$ 对几乎处处 $y$ 可数 $(k-ell)$-可求长；当 $cal(H)^k(M)<infinity$ 时其测度几乎处处有限。
]

#proof[
先用扰动 $f+epsilon w$ 与 Eilenberg 余面积不等式证明临界集纤维的零测性，再对秩满点应用通常的余面积公式。可求长切片则由可数 Lipschitz 覆盖上的余面积估计逐片相加得到。
]

#definition[近似切平面与切向导数][
称 $M subset.eq E$ 严格可数 $k$-可求长，若它被可数多个定义在 $bb(R)^k$ 子集上的 Lipschitz 映射之像覆盖。若 $M$ 的 $k$ 维测度在 $x$ 处按尺度渐近集中于 $k$ 维子空间 $P$，则称 $P$ 为 $x$ 处的近似切 $k$-平面，记作 $T_x M$。沿 $M$，$f:E -> F$ 的近似切向导数 $D_k^M f(x)$ 是消去 $(T_x M)^perp$ 且使 $f(z)-f(x)-D_k^M f(x)(z-x)$ 在 $M$ 上按 $cal(H)^k$ 密度为 $o(norm(z-x))$ 的线性算子；其限制在 $T_x M$ 上的范数行列式及其伴随的范数行列式分别记为 $J_k^M f(x)$ 与 $C_k^M f(x)$。
]

横截的近似切平面点态唯一；可数可求长集上的切平面除零测集外唯一，Lipschitz 图的切平面由任一 Lipschitz 延拓的微分给出。

#theorem[可求长 Rademacher 定理与面积–余面积公式][
设 $M$ 可数 $k$-可求长且 $M$ 上的 $cal(H)^k$ 测度局部有限，$f$ 在 $M$ 上 Lipschitz。则 $f$ 在 $cal(H)^k$-几乎处处的 $x in M$ 具有近似切向导数，且有 Borel 可测选择。若 $f$ 在 $M$ 上单射，则
$ cal(H)^k(f(M)) = integral_M J_k^M f(x) dif cal(H)^k. $
当 $ell="dim" F <= k$ 时，对任意 $g >= 0$，
$ integral_M C_k^M f(x) g(x) dif cal(H)^k = integral_F lr( integral_(M inter f^(-1)(y)) g dif cal(H)^(k-ell) ) dif y. $
]

#proof[
取近等距的双 Lipschitz Borel 分片，先在参数域上应用 Rademacher 定理与链式法则，得到切向导数；再令分片误差趋于零，由奇异值比较得到面积与余面积公式。带重数公式来自对像点计数纤维，Banach 值情形则由 Bochner 积分线性延拓。
]

特别地，等距映射在可求长集上的切雅可比几乎处处为 $1$；Lipschitz 图的超曲面面积由 $sqrt(1+norm(nabla Phi)^2)$ 的积分给出。对有限正测度集 $s$，令 $r_s$ 为等测球半径，定义 Fraenkel 不对称度
$ cal(A)_mu(s)=inf_(x in E) frac(mu(s triangle B(x,r_s)), mu(s)). $

#theorem[Fraenkel 不对称度的刚性、传递与内传][
在非平凡有限维空间及加法 Haar 测度下，每个有限正测度的零可测集 $s$ 满足 $cal(A)_mu(s)<2$，且下确界由某个最佳球达到；$cal(A)_mu(s)=0$ 当且仅当 $s$ 几乎处处为球。对等测集 $s,t$，
$ mu(s) cal(A)_mu(s) <= mu(t) cal(A)_mu(t)+mu(s triangle t). $
若 $U subset Omega$ 且 $frac(mu(Omega without U), mu(Omega)) <= frac(cal(A)_mu(Omega), 4)$，则 $cal(A)_mu(U) >= frac(cal(A)_mu(Omega), 2)$。
]

#proof[
平移与伸缩不变性可将近最佳球归一，有限测度保证中心不逃向无穷，取极限得到最佳球。若不对称度为零，一列等测球在对称差意义下收敛于 $s$，从而 $s$ 几乎处处为球。传递与内传不等式分别由对称差的三角不等式和测度加性直接得到。
]

作为应用，周长 $omega$-拟极小集在球内同竞争集比较时只允许由对称差体积控制的有界误差；半径为 $R$ 的 $n$ 维欧氏球是 $frac(n omega_n, R)$-拟极小集。单位球面上，零均值函数的最佳第一模态 Poincaré 常数为 $n-1$，与全部一阶球面调和函数正交时最佳第二模态常数为 $2n$，分别由线性函数和无迹二次调和多项式取等。
