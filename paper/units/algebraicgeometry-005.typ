== 代数闭链、解析化、极小模型与 Arakelov 除子

设 $R$ 为交换半环，$X$ 为概形，以 $Z(X; R)$ 记系数在 $R$ 中的代数闭链群。沿开浸入 $j : U arrow.r.hook X$ 的限制 $j^* : Z(X; R) -> Z(U; R)$ 逐点定义；当 $U$ 拟紧时有零延拓 $j_! : Z(U; R) -> Z(X; R)$。若 $j$ 是局部 Noetherian 整概形之间的支配开浸入，则 $j^*$ 与取非零有理函数的主闭链可交换。

#definition[纤维重数与平坦拉回][设 $X$ 为局部 Noetherian 概形，$f : X -> Y$ 为态射，$x in X$。以 $frak(m)_(f(x)) cal(O)_(X,x)$ 记 $cal(O)_(Y, f(x))$ 的极大理想在 $cal(O)_(X,x)$ 中生成的理想。在纤维 $f^(-1)(f(x))$ 的不可约分支的生成点 $x$ 处，纤维重数 $m_f(x)$ 定义为商模 $cal(O)_(X,x) without frak(m)_(f(x)) cal(O)_(X,x)$ 的长度；在其余点处取 $0$。若 $f$ 平坦，则拉回 $f^* : Z(Y; R) -> Z(X; R)$ 逐点以 $m_f(x)$ 为权；若 $f$ 是域 $k$ 上局部有限型概形之间纯相对维数 $d$ 的平坦态射，则它限制为分次映射 $Z_m(Y) -> Z_(m+d)(X)$。]

#theorem[有限平坦态射的度数公式][设 $f : X -> Y$ 为有限平坦态射。则对每个 $y in Y$，
$ sum_(x in f^(-1)(y)) m_f(x) lr([ kappa(x) : kappa(y) ]) = "deg"_y f $，
右端为 $f$ 在 $y$ 处的纤维秩。特别地，若 $f$ 在 $k$ 上秩恒为 $r$，则闭链沿 $f$ 拉回再推前，其度数变为原来的 $r$ 倍。]

例如 $pi : "Spec" (k[epsilon] without (epsilon^2)) -> "Spec" k$ 是分歧的二重点投影。又如对 $"Spec" k[X] -> "Spec" k$，生成点 $(0)$ 的纤维重数为 $1$，闭点 $(X)$ 的纤维重数为 $0$。

#definition[解析化][设 $K$ 为交换环，$X$ 为 $"Spec" K$ 上的概形。$X$ 的 $K$-值点空间 $X^("an")_K$ 是结构态射 $X -> "Spec" K$ 的截面 $"Spec" K -> X$ 所成的集合。局部截面 $s in Gamma(X, U)$ 在满足 $p^(-1)(U) = "Spec" K$ 的点 $p$ 处取值于 $K$。若 $K$ 是拓扑环，则由集合 $lr(\{ p | p^(-1)(U) = "Spec" K, s(p) in W \})$（其中 $U$ 为 Zariski 开集，$W subset K$ 为开集）生成的拓扑称为解析拓扑。]

解析化对态射是函子式的：同构给出同胚，开浸入给出开嵌入。$"Spec" K$ 自身的解析化只有一个点；若 $K$ 代数闭且 $X$ 在 $K$ 上局部有限型，则 $K$-值点与 $X$ 的闭点一一对应。对仿射概形 $X$，整体截面的取值给出 $X^("an")_K$ 与 $K$-代数同态 $cal(O)_X (X) -> K$ 的一一对应；对 $K$-代数 $A$，$"Spec" A$ 的 $K$-值点即 $K$-代数同态 $A -> K$，而仿射空间 $bb(A)^n_K$ 的 $K$-值点即 $K^n$ 中的坐标组。

#theorem[解析化的拓扑性质][设 $K$ 为 $T_1$ 拓扑域，环运算连续且非零元取逆连续。则闭浸入诱导解析化之间的闭拓扑嵌入；$"Spec" K$ 上的纤维积与解析化可交换，相差一个典范同胚；分离的 $"Spec" K$-概形的解析化是 Hausdorff 空间。若 $K$ 的闭球是紧的（如 $bb(C)$），则射影 $K$-概形的解析化是紧 Hausdorff 空间。]

#proof[闭浸入的解析化像由底层 Zariski 点落在其像中的 $K$-值点刻画，纤维积的 $K$-值点即相容的点对，分离性由相对对角线是闭浸入得到；射影情形则用标准仿射图覆盖并利用闭球的紧性。]

具体地，$bb(P)^n_K = "Proj" K[Z_0, dots, Z_n]$ 的 $n+1$ 个标准开集 $D_+(Z_i)$ 同构于 $bb(A)^n_K$，它们的解析像覆盖 $bb(P)^(n, "an")_K$；在 $bb(C)$ 上后者同胚于复射影空间。齐次理想给出的 $"Proj"$ 是 $bb(P)^n_K$ 的闭子概形。双原点直线不是分离的，它在非平凡赋范域上的解析化不是 Hausdorff 的。

在解析极小模型一侧，设 $Delta$ 为 $bb(R)$-Weil 除子。逐系数地取下整、上整与小数部分得到 $floor(Delta)$、$ceil(Delta)$ 与 $lr(\{ Delta \})$；dlt 截断为 $Delta^(lt.eq 1) = sum_x op("min")(Delta(x), 1) lr([x])$，超出部分为 $Delta - Delta^(lt.eq 1)$。赋值 $e$ 的对数差异为 $a(e; X, Delta) = 1 + a_0(e) - op("mult")_e (Delta)$。要求它对中心与给定开集相交的赋值非负，便得到区域对数典范条件；把非负改为严格为正得到 klt 条件，再对例外赋值加强即得 plt 条件，结合简单正规交叉轨迹即得 dlt 条件。

#theorem[带缩放的极小模型程序][沿极小模型程序的每一步，要么是除数收缩，使相对 Picard 数减 $1$；要么是小翻转，保持相对 Picard 数不变。因此前 $N$ 步中除数收缩的次数加上第 $N$ 步的相对 Picard 数等于初始的相对 Picard 数，特别地除数收缩至多发生初始 Picard 数次。沿无限序列，存在 $i_0$，使第 $i_0$ 步之后全为小翻转且相对 Picard 数稳定。缩放阈值逐级不增，并收敛于 $lr([0, 1])$ 中的极限。]

#proof[每一步使相对 Picard 数减 $1$ 或不变，故计数恒等式由归纳得到；自然数上的非增序列最终稳定，于是得到小翻转的尾部。缩放阈值是使 $D_i + mu H_i$ 保持 nef 的非负参数 $mu$ 的下确界，因而单调不增且有下界。]

极值射线由支撑泛函刻画：非零向量 $v$ 生成极值射线，当且仅当 $v = x + y$、$x, y$ 属于锥时 $x$ 与 $y$ 都与 $v$ 共线。极值收缩给出正合列 $0 -> W -> V -> bb(R) -> 0$，从而 $dim W + 1 = dim V$；小翻转保持维数，并使翻转曲线上的配对变号。对数差异沿各步不减，故不可能循环。复流形可视为 $"Spec" bb(C)$ 上的局部环空间，此嵌入对全纯映射是全忠实的；$bb(C)^n$ 与开多圆盘是 Stein 流形，而 $bb(C)^2 without lr(\{0\})$ 不是。

#definition[Arakelov 除子][设 $K$ 为数域，$cal(O)_K$ 为其整数环。$overline("Spec" cal(O)_K)$ 上的 Arakelov 除子是二元组 $D = (D_"fin", D_infinity)$，其中 $D_"fin"$ 是高度一素理想上的有限支撑整系数形式组合，$D_infinity$ 是阿基米德位上的实值函数。其加法群典范同构于 $cal(O)_K$ 上有限 Weil 除子群与阿基米德位上实函数空间的直积；$D$ 有效当且仅当 $0 <= D$。]

除子 $D$ 决定可逆分式理想 $cal(O)_K (D) = product_frak(p) frak(p)^(-D_"fin"(frak(p)))$ 与逐位的阿基米德度量 $norm(f)_(D, w) = abs(f)_w exp(-D_infinity(w))$。整体截面 $H^0_"Ar" (D) = lr(\{ f in cal(O)_K (D) | forall w, norm(f)_(D, w) <= 1 \})$ 是有限集，因为它的 Minkowski 像落在离散理想格与有界球的交中。Arakelov 度是加法同态
$ "deg"_"Ar" (D) = sum_frak(p) D_"fin" (frak(p)) log N(frak(p)) + sum_w n_w D_infinity (w) $，
而 $frak(N)(D) = exp("deg"_"Ar" (D))$ 满足恒等式 $N(cal(O)_K (D)) frak(N)(D) = exp(sum_w n_w D_infinity (w))$。
