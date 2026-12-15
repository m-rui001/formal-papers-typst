== 凸体的常宽、对偶曲率与平面离散极值

#definition[内切半径与局部 Hausdorff 收敛][
设 $Omega subset.eq E$。其内切半径 $r(Omega)$ 是满足 $B(x,r) subset.eq Omega$ 的 $x in Omega$、$r>0$ 的半径上确界，外接半径 $R(Omega)$ 是包含 $Omega$ 的闭球半径下确界，离心率 $e=R/r$。称 $K_n$ 局部 Hausdorff 收敛到 $H$，若对每个与 $H$ 相交的开球 $B(x,r)$，有
$ op("dist")_H(K_n inter B(x,r), H inter B(x,r)) -> 0. $
]

在有限维非平凡空间中，非空有界开集的内切球可达；直径与离心率受控时可作伸缩平移夹逼。局部 Hausdorff 收敛对取闭包稳定，并对算子范数收敛于恒等的线性等距稳定；有界振荡凸函数在缩小球上具受控 Lipschitz 常数。凸集的线空间由互为相反的退缩方向组成；若 $L$ 为线空间，$S_K=K inter L^perp$，则 $K$ 与相对内部都按 $S_K$ 和 $L$ 作正交分解。非空无界闭凸集有非零退缩方向；Soltan 引理给出尖闭凸锥与其对偶锥内部的共同方向。

称凸体 $K$ 常宽 $w$，若各方向宽度均为 $w$。此时 $x in K$ 当且仅当 $op("dist")(x,y)<=w$ 对所有 $y in K$ 成立，故 $K=inter.big_(y in K) overline(B)(y,w)$；若 $K subset.eq overline(B)(c,R)$，则 $overline(B)(c,w-R) subset.eq K$，且 $R<w$ 时 $c in op("int")(K)$。

#theorem[常宽补全与平衡接触][
设 $K$ 是 $n$ 维非平凡实内积空间中直径为 $w$ 的凸体。则 $K$ 含于常宽 $w$ 的凸体中；常宽凸体的最优外接半径可遍取
$ [w/2, sqrt(frac(n,2(n+1))) w]. $
其最优外接球接触可取为至多 $n+1$ 个点的仿射无关平衡配置；当 $n(1-2R^2/w^2)<1$ 时必须取满 $n+1$ 点。
]

#definition[Heilbronn 极值面积][
对平面有限点集 $P$，令 $Delta_k(P)$ 为其 $k$ 元子集凸包面积的最小值（$k=0$ 或 $k>|P|$ 时为 $0$）。对凸集 $C$，令
$ Delta_k(C,n)=sup_(Q subset.eq C, abs(Q)=n) Delta_k(Q). $
以 $Delta_k$、$Delta_k'$、$Delta_k''$ 分别表示 $C$ 取单位正方形、单位面积矩形、任意单位面积凸集时的值。
]

这些极值关于 $n$ 不增，按面积因子伸缩，且 $Delta_k<=Delta_k'<=Delta_k''$。非共线格点集 $S subset.eq bb(Z)^2$ 的凸包面积至少为 $(|S|-2)/2$，共线集面积为零；$alpha$ 列格点中若 $k<=alpha$ 可得 $k$ 个共线点。平面中有界可测集可被过任一点的直线等分面积，单位面积凸集也可被平行凸带等分为任意多份。有限点集处于凸位置，指每点均不在其余点凸包内；删除至多 $epsilon|P|$ 点可达到时称 $epsilon$-接近，等价于最大凸位置子集至少有 $(1-epsilon)|P|$ 点。

#theorem[网格下界与条件上界][
在 $[0,d] times [0,d^{-1}]$ 中取 $alpha$ 列、$k-1$ 行点阵。若 $2<=alpha<=k-1$，则任一 $k$ 元子集的凸包面积至少 $1/(2(alpha-1))$，从而
$ Delta_k'(alpha(k-1)) >= frac(1,2(alpha-1)), $
对 $Delta_k''$ 亦成立。若 $k<=alpha$，同一网格含 $k$ 个共线点。九点型上界假设给出 $Delta_4'(n)=O(1/n)$；若网格最优性对所有 $k$ 成立，则 $Delta_k'(n)=k/(2n)+O(n^(-2))$。
]

边式 $n$-细分由色方案 $chi:\{1,...,d\}->\{1,...,n\}$ 参数化，共得 $n^d$ 个闭子单纯形；它们覆盖原单纯形、内部两两不交，且体积均为原体积的 $n^{-d}$，顶点总数为 $binom(n+d,d)$。

#definition[对偶混合体积与 Wulff 形][
设 $E$ 为 $n$ 维实内积空间，$S_E$ 为单位球面，$rho_K$ 为径向函数。对 $q in bb(R)$，令
$ tilde(V)_q(K,Q)=frac(1,n) integral_(S_E) rho_K(u)^q rho_Q(u)^(n-q) dif sigma(u). $
对 $f:S_E->bb(R)$，其 Wulff 形为
$ [f]=inter.big_(u in S_E) lr(\{ x in E | lr(chevron.l x,u chevron.r)<=f(u) \}). $
当 $0 in op("int")(K)$ 时，径向 Gauss 映射 $alpha_K(u)$ 给出 $rho_K(u)u$ 处的外单位法向；对偶曲率测度 $tilde(C)_q(K,Q;dot)$ 是球面测度沿 $alpha_K$ 的推前并加权 $rho_K^q rho_Q^(n-q)/n$，$L_p$ 对偶曲率测度再乘 $h_K^(-p)$。
]

对偶混合体积非负、正交不变，沿第一变量按 $c^q$ 伸缩，满足 $tilde(V)_q(K,K)=op("vol")(K)$、$tilde(V)_0(K,Q)=op("vol")(Q)$，对星体严格正。Wulff 形对 $f$ 单调，连续正函数生成含原点的凸体，且 $[h_K]=K$ 恢复非空紧凸集。对偶混合熵满足对数平移公式，左伸缩 $c K$ 时增加 $log c dot op("vol")(Q)$。

#theorem[对偶曲率测度的变分与弱连续性][
设 $K$ 含原点于内部，$Q$ 为星体，$f$ 连续，$K_t=[h_K+t f]$。则
$ lim_(t->0) frac(tilde(V)_q(K_t,Q)-tilde(V)_q(K,Q),t)
= q integral_(S_E) frac(f(v),h_K(v)) dif tilde(C)_q(K,Q;v), $
对偶混合熵亦有相应公式。若 $K_m -> K$ 按 Hausdorff 度量收敛，则 $tilde(C)_q(K_m,Q;dot)$ 与 $tilde(C)_(p,q)(K_m,Q;dot)$ 分别弱收敛到极限测度。此外 $L_p$ 表面积、积分曲率与对偶曲率测度分别按 $c^(n-p)$、$c^p$、$c^q$ 伸缩。
]
