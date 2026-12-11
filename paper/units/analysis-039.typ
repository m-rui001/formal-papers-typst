== 群胚卷积代数、Schur 乘子与逼近性质

设 $G$ 为拓扑群胚，源映射与靶映射记作 $s$ 与 $r$。若 $s$ 是局部同胚，则称 $G$ 为平展群胚；此时 $r$ 也是局部同胚，求逆与可复合对上的乘法都连续，单位空间 $G^{(0)}$ 与对象空间典范同胚。开双截面是箭头空间中 $s$ 与 $r$ 皆为单射的开集；平展群胚中它们构成箭头空间的拓扑基，并对几何乘积封闭。任一紧集与各纤维 $G_x$、$G^x$ 的交有一致的基数上界，故局部紧 Hausdorff 情形下任意有限开双截面覆盖都有从属于它的单位分解。单位群胚、离散群的单对象群胚与作用群胚以及平展群胚的乘积都是平展群胚。

子群胚称为开的，若其箭头集在箭头空间中开；平展群胚的开子群胚仍是平展群胚。对象子集 $U$ 称为不变的，若箭头的靶在 $U$ 中则其源也在 $U$ 中；限制到不变子集所得的 $G_U$ 是平展群胚，$U$ 开时它还是开子群胚。

设 $A$ 为 $C^*$-代数，$E_0$ 为右预 Hilbert $A$-模。其完备化 $E$ 自然成为完备的 Hilbert $A$-模，$A$ 的作用与内积按连续性延拓；典范嵌入 $E_0 arrow.r.hook E$ 等距且像稠密，故 $E_0$ 上的有界线性映射唯一延拓且范数不增，有界的伴随对延拓为 $E$ 上互为伴随的算子。

#definition[扭与线丛][设 $G$ 为局部紧 Hausdorff 平展群胚。$G$ 上的一个扭是局部平凡的中心圆群扩张 $bb(T) times G^{(0)} arrow.r.hook Sigma arrow.r.twohead G$。它给出 $G$ 上的 Hermitian 复线丛：箭头 $gamma$ 处的纤维为 $L_gamma = (bb(C) times Sigma_gamma) slash bb(T)$，其上 $norm([z, sigma]) = norm(z)$，$chevron.l [z_1, sigma], [z_2, sigma] chevron.r = overline(z_1) z_2$，纤维乘法与共轭线性的对合分别由扭的乘法与求逆诱导。截面的连续性借助开双截面上的局部提升定义；在无穷远处消失的连续截面构成 Banach 空间 $C_0(Sigma; G)$，紧支集者构成 $C_c(Sigma; G)$。]

#theorem[卷积代数][对紧支集截面定义
$ (f * g)(gamma) = sum_(eta in G_(s(gamma))) f(gamma eta^(-1)) g(eta) . $
由纤维上的一致有限性此和有限，结合性与对合的反乘性来自纤维乘法的相应性质。任给箭头 $gamma$ 与 $v in L_gamma$，存在 $f in C_c(Sigma; G)$ 使 $f(gamma) = v$ 且 $norm(f)_infinity = norm(v)$。]

#proof[连续性在开双截面上局部化为有限和，再用从属于有限覆盖的单位分解拼接；逐点实现则取双截面上的紧支集函数作零延拓。]

#definition[Renault $I$-范数][对 $f in C_c(Sigma; G)$，令
$ norm(f)_I = "max" \{ "sup"_(x in G^{(0)}) sum_(gamma in G_x) norm(f(gamma)), "sup"_(x in G^{(0)}) sum_(gamma in G^x) norm(f(gamma)) \} . $]

#theorem[约化群胚 $C^*$-代数][记 $ell^2(Sigma_x; G_x)$ 为沿源纤维 $G_x$ 的平方可和截面所成的 Hilbert 空间，$cal(H)_E$ 为它们按单位空间取的直和。左正则表示 $pi_x(f)$ 的直和把 $C_c(Sigma; G)$ 映为 $cal(H)_E$ 上的非单位 $*$-代数同态。其算子范数闭包 $C_r^*(Sigma; G)$ 是非单位 $C^*$-代数，各纤维表示收缩地延拓到其上。Fourier 系数映射 $j : C_r^*(Sigma; G) -> C_0(Sigma; G)$ 收缩且单射。范数之间有
$ norm(f)_infinity <= norm(f)_2 <= norm(f)_r <= norm(f)_I , $
其中 $norm(f)_2$ 是各纤维平方和的上确界开方，$norm(f)_r$ 是约化范数。]

#proof[逐点公式在开双截面上是有限和，故 $pi_x(f)$ 有界；对合的相容性给出 $*$-同态，取闭包即得 $C^*$-代数，Fourier 系数则由矩阵元读出。]

#theorem[正定函数与 Schur 乘子][函数 $k : G -> bb(C)$ 称为正定的，若对每个 $x in G^{(0)}$ 与任意有限族 $gamma_1, dots, gamma_n in G_x$，矩阵 $lr((k(gamma_i gamma_j^(-1))))_(i j)$ 半正定。连续有界的正定函数按逐点乘法诱导有界的完全正映射 $M_k : C_r^*(Sigma; G) -> C_r^*(Sigma; G)$，其 Fourier 系数截面为 $k dot j(a)$；并且
$ norm(M_k) = "sup"_(x in G^{(0)}) abs(k(x)) , $
它也等于 $abs(k)$ 在 $G$ 上的上确界。
若 $k$ 紧支集，则 $M_k(a)$ 落在 $C_c(Sigma; G)$ 的像中。若 $psi$ 是条件负定函数而 $t >= 0$，则 $gamma mapsto e^(-t psi(gamma))$ 正定。]

自由群提供了具体例子：有限生成自由群的词长球有限，约化词长度量条件负定，因而指数核正定；两个生成元的自由群上，简单随机游走的 Markov 算子范数不超过 $sqrt(3) slash 2$，Haagerup 不等式用 $ell^2$-范数控制左卷积算子；Sanov 嵌入则给出递降的正规同余子群列。

#theorem[HLS 群胚与开支集逼近的失败][设 $Gamma$ 为离散群，$(K_n)$ 为递降的正规子群列且 $inter.big_(n in bb(N)) K_n = \{1\}$。相应的 HLS 群胚以 $bb(N) union \{infinity\}$ 为单位空间，纤维为 $Gamma_n = Gamma slash K_n$ 与 $Gamma_infinity = Gamma$；它是局部紧 Hausdorff 平展群胚，而 $G_(bb(N)) = union.sq.big_(n in bb(N)) Gamma_n$ 是其开不变子群胚。取 $Gamma = bb(F)_2$ 与 $2$-进同余子群列，令 $f_0$ 为四个对称生成元的特征截面之和，$a = phi(Pi(f_0))$，$phi(t) = "max" \{0, t - 2 sqrt(3)\}$。由 Kesten 谱界有 $pi_infinity(a) = 0$，且 $a$ 的开支集落在 $G_(bb(N))$ 内；但每个有限纤维上 $norm(pi_n(a)) >= 4 - 2 sqrt(3)$，故 $a$ 不属于 $C_c(G_(bb(N)))$ 按约化范数取的闭包。]

可均性给出相反方向的结果。拓扑群胚称为拓扑可均的，若对任意紧集与 $epsilon > 0$ 存在连续紧支集实函数 $xi$，其各纤维平方和不超过 $1$，且对称卷积 $k_xi$ 在该紧集上一致逼近单位空间。紧 Hausdorff 平展群胚总是拓扑可均的，单对象群胚拓扑可均当且仅当相应的离散群可均，自由群则不可均。拓扑可均时，$C_r^*(Sigma; G)$ 的任一元素都可由支集含于任意给定开集的紧支集截面按约化范数逼近。反过来，在 $sigma$-紧的局部紧 Hausdorff 平展群胚上，Haagerup 性质等价于存在局部真负型函数，且在 $G^{(0)} != G$ 时可取非零者。

最后，给定长度函数 $L$，加权 Sobolev–Schwartz 范数 $norm(f)_(2,p,L)$ 是各纤维上 $sum norm(f(gamma))^2 (1 + L(gamma))^(2p)$ 的上确界开方；$H^{2,L,p}(Sigma; G)$ 是紧支集截面在此范数下的闭包，Schwartz 空间为 $inter.big_p H^(2,L,p)$，且 $norm(f)_(2,p,L) = norm((1 + L)^p f)_2$。若存在 $c > 0$ 与 $p >= 1$ 使 $norm(g)_r <= c norm(g)_(2,p,L)$ 对一切紧支集截面成立，则 $H^(2,L,p)$ 有界地单射嵌入 $C_r^*(Sigma; G)$。
