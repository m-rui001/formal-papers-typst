== 光滑群上同调、Van Est 同构与复李群约化

设 $G,H$ 为有限维实李群。光滑同态 $Theta:G -> upright("Aut")(H)$ 称为 $G$ 在 $H$ 上的自同构作用。它给出半直积 $H times.r_Theta G$，其乘法为 $(h,a)(h',a')=(h thin Theta(a)(h'), a a')$；相应的李代数自然同构于半直和李代数 $frak(h) times.r_theta frak(g)$。

#definition[光滑交叉同态][
设 $D:G -> H$ 为光滑映射。称 $D$ 是关于 $Theta$ 的交叉同态，如果
$ D(a b)=D(a) thin Theta(a)(D(b)) $
对所有 $a,b in G$ 成立。它在单位元处的微分 $d:frak(g)->frak(h)$ 满足
$ d[X,Y]=theta_X(d Y)-theta_Y(d X)+[d X,d Y], $
其中 $theta_X$ 是 $Theta$ 的无穷小作用。扭曲表示为
$ Theta_D(a)(h)=D(a) thin Theta(a)(h) thin D(a)^(-1), $
其微分是 $theta_d(X)=theta_X+upright("ad")(d X)$，从而在 $frak(h)$ 上给出扭曲模结构 $frak(h)_d$。若 $D$ 可逆，则其逆是关于 $Theta$ 的交叉同态；反之，双射 $B:H -> G$ 若满足
$ B(h_1)B(h_2)=B(h_1 thin Theta(B h_1)(h_2)), $
则 $B^(-1)$ 是交叉同态。等维有限维情形下，Sard 定理保证这样的双射相对 Rota--Baxter 算子自动光滑。
]

#theorem[半直积与李第二定理][
半直积 $H times.r_Theta G$ 的标准嵌入、投影及其李代数对应给出上述半直和李代数同构。若 $G$ 连通且单连通，则任意实李代数同态 $frak(g)->frak(k)$ 都唯一积分成光滑李群同态 $G->K$；同样，任意李代数交叉同态 $d$ 都积分成光滑群交叉同态 $D$。单连通性不能减弱：圆周群到加法实数群的连续同态必平凡，但其李代数间存在不能积分的非零同态。
]

设 $rho:G->upright("GL")(V)$ 为光滑线性表示，其中 $V$ 为实巴拿赫空间。光滑 $k$-上链空间为 $C^k_("sm")(G;V)=C^infinity(G^k,V)$，横棒余边界记作 $partial_k$，其上同调为 $H^k_("sm")(G;V)$。一阶上链是上循环当且仅当
$ c(a b)=c(a)+rho(a)c(b), $
而是上边界当且仅当存在 $v in V$ 使 $c(a)=rho(a)v-v$ 对所有 $a$ 成立。

#theorem[紧群的一阶光滑上同调消失][
设 $G$ 为紧致光滑李群，$rho:G->upright("GL")(V)$ 为巴拿赫空间上的光滑表示。则每个光滑一阶上循环 $c$ 都是上边界，故 $H^1_("sm")(G;V)=0$。若表示与一阶上循环还依赖于一个光滑参数，则相应的原像向量可光滑地选取。
]

#proof[
对 $c$ 关于归一化 Haar 测度积分，令 $w=integral_G c(g) thin dif g$。将 $c(a g)=c(a)+rho(a)c(g)$ 积分并利用 Haar 不变性，得到 $w=c(a)+rho(a)w$；取 $v=-w$ 即得 $c(a)=rho(a)v-v$。参数情形由积分号下求导得到光滑性。
]

另一方面，在原点迭代求导给出 Van Est 上链映射，它把光滑群上链送到交错 Chevalley--Eilenberg 上链，并与两种余边界交换。因此它诱导上同调映射 $H^k_("sm")(G;V) -> H^k(frak(g);V)$。

#theorem[Van Est 同构][
设 $G$ 为连通有限维实李群，$rho$ 为其光滑表示。若 $pi_m(G,1)$ 对 $1 <= m <= n$ 均为平凡群，则 Van Est 映射在 $0 <= k <= n$ 上给出同构
$ H^k_("sm")(G;V) tilde.eq H^k(frak(g);V). $
对光滑交叉同态 $D$，同一结论给出 $H^k(D) tilde.eq H^k(frak(g);frak(h)_d)$。特别地，结合性在 $k=0$ 时已给出连通群上的同构；若 $G$ 不连通则可能失效。连通性亦不可随意减弱：圆周群在 $k=1$、实表示处的 Van Est 映射不是双射，而在 $bb(R)^times$ 的符号表示上，零阶同构失败。
]

最后转向有限维复李群。复李群自动复解析；限制标量后成为同维实李群，其复指数映射、复伴随算子及复伴随表示均全纯。复线性化子 $L(G)$ 定义为所有有限维全纯表示 $rho:G->upright("GL")_n(bb(C))$ 的核之交。它是闭正规复李子群，在全纯同态下保持不变，并在预连通群上包含于中心。若 $G$ 存在单的全纯同态到某个 $upright("GL")_n(bb(C))$，则称 $G$ 为复线性的；商 $G/L(G)$ 的复线性化子平凡。

类似地，Morimoto 子群 $M(G)$ 定义为所有使商 $G/N$ 为 Stein 流形的闭正规复李子群 $N$ 之交。

#theorem[Morimoto 约化与复线性性][
设 $G$ 为连通有限维复李群。则 $M(G)$ 是连通的中心闭正规复李子群，$G/M(G)$ 是 Stein 流形，所有全局全纯函数在 $M(G)$ 的陪集上为常数；并且任一具有此常数性的闭复李子群都包含于 $M(G)$。从而紧致预连通群满足 $M(G)=G$，而 Stein 群满足 $M(G)=1$。复线性性由可解根基决定：$G$ 复线性当且仅当其复可解根基复线性；等价地，连通时 $G$ 复线性当且仅当 $L(G)=1$。例如 $bb(C)^times$ 与所有复代数环面 $(bb(C)^times)^k$ 均为 Stein 且复线性，而紧复一环面 $bb(C)\/bb(Z)[i]$ 的 Morimoto 子群为整个群，且它不是复线性的。
]
