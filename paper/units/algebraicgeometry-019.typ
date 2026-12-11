== 模域、非交换上同调与射影构造

设 $L/K$ 为域扩张，$Gamma$ 为 $L$ 的 $K$-自同构群，它作用在一族 $L$ 上对象的同构类之集 $M$ 上。

#definition[模域][对 $c in M$，记 $Gamma_c$ 为 $c$ 的稳定子群，$c$ 相对于 $K$ 的模域 $M_(L/K)(c)$ 是 $Gamma_c$ 逐点固定的元所成的中间域。称中间域 $E$ 稳定 $c$，若每个逐点固定 $E$ 的自同构都固定 $c$。]

#theorem[模域的基本性质][稳定子与模域对共轭等变。等变映射 $pi : M_1 -> M_2$ 给出 $Gamma_c subset.eq Gamma_(pi c)$ 与 $M_(L/K)(pi c) subset.eq M_(L/K)(c)$；若 $pi$ 在 $c$ 的轨道上单射，则两式均取等。若 $L/E$ 为伽罗瓦扩张且 $E$ 稳定 $c$，则模域含于 $E$。当 $L/K$ 有限伽罗瓦时，中间域含模域当且仅当它稳定 $c$，且 $ [M_(L/K)(c) : K] = [Gamma : Gamma_c] = |Gamma dot c| $。]

#proof[由稳定子群的定义与伽罗瓦对应即得。]

设群 $G$ 作用于群 $A$，$A$ 不必交换。映射 $f : G -> A$ 的缺陷 $delta_f(sigma, tau) = f(sigma)(sigma dot f(tau)) f(sigma tau)^(-1)$ 处处为零，当且仅当 $f$ 是非交换 1-上闭链；它们模 $a^(-1) f(sigma)(sigma dot a)$ 取商得 $H^1(G, A)$。

#theorem[Giraud–Dèbes–Douai 恒等式][以 $f$-扭作用 $tilde(sigma)_f (x) = f(sigma)(sigma dot x) f(sigma)^(-1)$ 扭转后，对任意 $sigma, tau, rho in G$ 有
$ tilde(sigma)_f (delta_f(tau, rho)) delta_f(sigma, tau rho) = delta_f(sigma, tau) delta_f(sigma tau, rho). $
若 $A$ 平凡，则每个 1-上链的缺陷恒为零，$H^1(G, A)$ 只含一点；若 $A$ 交换，则上式退化为通常的 2-上闭链条件，且 $f$ 乘以 1-上链时缺陷乘以该上链的 2-上边缘。]

#proof[把 $f$ 看作 $G$ 在 $A ⋊ G$ 中的截面的乘法缺陷，展开结合律即得。]

在 $bb(Q)(i)$ 上，$i$ 的模域是整个域，$1$ 的模域是 $bb(Q)$；与无点二次曲面 $X^2+Y^2+Z^2=0$ 相应的 2-上闭链不是 2-上边缘，因为范数恒非负。

取整 de Rham 周期环 $B_"dR"^+$ 的一致化子 $xi$，便有相容的同构 $B_"dR"^+ tilde.eq C^sharp[[xi]]$ 与 $B_"dR" tilde.eq C^sharp((xi))$。对交换环 $R$，代数圈群是 $"GL"_n(R((t)))$，弧子群是 $"GL"_n(R[[t]])$ 的像，二者的商即代数仿射 Grassmannian。

#proposition[直到倾斜的图卡][相容的同构把 $"GL"_n(i_"dR")$ 的像送到弧子群，从而给出圈群商 $"GL"_n(B_"dR") slash op("im")("GL"_n(i_"dR"))$ 与代数仿射 Grassmannian 的典范双射，并对应由相互缠绕的自同态诱导的不动点轨迹。]

#proof[在上述同构下 $i_"dR"$ 就是自然嵌入，故两边的像重合。]

形式 Laurent 图卡对每个交换环 $C^sharp$ 都相容。权 10 的水平 1 模形式空间秩为 1，由 $E_4 E_6 = E_10$ 张成，其 $q$-展开对 $n>0$ 的系数为 $-264 sigma_9(n)$。对整 Gram 矩阵 $G$、整数 $h$ 与向量 $d$，加边 Noether–Lefschetz 判别式为
$ Delta_G(h, d) = (-1)^(|iota|) det mat(delim: "(", G, d; d^T, 2h-2), $
它等于 $(-1)^(|iota|-1) d^T op("adj")(G) d - (2h-2) Delta(G)$。判别群上的对偶 Weil 算子在平凡判别群上为恒等，而条件 $8 divides "sig"$ 是尖锐的。

次数 $r$ 的齐次 Veronese 向量为 $(u^r, u^(r-1)v, dots, v^r)$，$2 times 2$ 矩阵在其上的对称幂作用给出 $(r+1) times (r+1)$ 矩阵，它在无限域上可乘并保持非奇异性。齐次二次型在 $2r+1$ 个互异仿射采样点上为零，当且仅当它在整条 Veronese 曲线上为零。

#theorem[Lagrange 参数化][设 $e$ 可逆、权重 $alpha_m$ 非零、节点 $a_m$ 两两互异。以第 $m$ 行为 $product_(l != m)(u - a_l v)$ 的系数构成 Lagrange 基矩阵 $L(a)$，则 $e op("diag")(alpha) L(a)$ 非奇异，它参数化一条在 $(a_m,1)$ 处取 $e$ 的第 $m$ 列的次数 $r$ 有理正规曲线；过处于一般线性位置的 $r+2$ 个点的此类参数化唯一。]

#proof[节点互异保证 $L(a)$ 可逆；在 $(a_m,1)$ 处求值时只有第 $m$ 个基多项式非零。]

两个次数 $D$ 的二元齐次型的 Sylvester 行列式非零蕴含二者在 $K^2$ 中无公共非零零点，代数闭域上反之亦然。其依据是：无限域上有限个真子空间不能覆盖全空间，故矩阵的秩下半连续，避开有限个根即可使核的维数不增。

对概形 $S$ 上的拟凝聚模 $E$，相对射影丛 $bb(P)_S(E) = "Proj"_S("Sym"_(cal(O)_S)(E))$ 带结构态射与各次扭转层，沿模的满射反向函子化，在仿射基 $"Spec" R$ 上典范同构于 $"Proj"("Sym"_R M)$。称 $f : X -> S$ 射影，若存在有限型拟凝聚模 $E$ 与闭浸入 $X arrow.r.hook bb(P)_S(E)$；此时 $f$ 固有且拟射影。

对可复合的 $f : X -> Y$ 与 $g : Y -> Z$，相对图 $Gamma_(f/Z) : X -> X times_Z Y$ 是由两个投影唯一确定的拉回提升。它是分裂单射且总是浸入；$g$ 分离时为闭浸入，因而固有；$g$ 非分歧时为开浸入。拟射影态射可分解为稠密开浸入与射影态射的复合，故可紧化；沿有限型拟凝聚理想层的爆破是射影的。

#theorem[特征零中的单射支配态射][设 $K$ 为特征零的代数闭域，$f : X -> Y$ 为代数簇之间的支配 $K$-态射，且在闭点上单射。则存在 $Y$ 的稠密开子概形 $U$，使 $f$ 限制为同构 $f^(-1)(U) -> U$。]

#proof[由 Chevalley 定理得到稠密开集上的逆；特征零排除纯不可分扩张，故该逆为概形态射。]

去掉原点的仿射直线开浸入是这种态射，但整体不是同构；特征 2 时相对 Frobenius $t |-> t^2$ 支配且在闭点上单射，却在任何稠密开子概形上都不是同构。

亏格零的带标点模空间 $M_(0,I)(K)$ 是 $bb(P)^1(K)$ 上两两互异的 $I$-标点构形按 $"PGL"_2(K)$ 的对角作用取商。取三个互异标点并规范化为 $(0,1,infinity)$，得到图卡双射
$ M_(0,I)(K) arrow.l.r.double { x : I without {i_0,i_1,i_2} -> K | x "单射且取值均不属于" {0,1} }. $
遗忘映射在此图卡下就是坐标限制，重指标化给出双射，域同态诱导单射的基域变换。四点情形由交比给出 $K without {0,1}$，三点情形空间只有一个点；穿孔构形空间是判别多项式 $product_j X_j (X_j-1) product_(i<j)(X_i-X_j)$ 的非零轨迹，故为 $K^J$ 中的 Zariski 开集。
