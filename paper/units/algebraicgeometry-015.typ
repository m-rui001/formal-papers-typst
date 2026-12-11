== 理想层与 K3 曲面

设 $X$ 为概形，$cal(I)$ 为 $X$ 上的拟凝聚理想层，$V(cal(I))$ 为它割出的闭子概形，$cal(I)(U)$ 为它在仿射开集 $U$ 上对应的理想。把 $cal(I)$ 看作 $cal(O)_X$-模，称它是有限型的，如果它在局部由有限多个截面生成。

#theorem[有限型理想层的刻画][把 $cal(I)$ 看作 $cal(O)_X$-模是有限型的，当且仅当闭浸入 $V(cal(I)) arrow.r.hook X$ 局部有限表示，也当且仅当对每个仿射开集 $U$ 理想 $cal(I)(U)$ 有限生成；后一条件只需在一族仿射开覆盖上验证。]

#proof[三个条件都是局部性质，在仿射开集上归结为环中有限生成理想与有限表示代数之间的对应，再沿覆盖黏合。]

有限型理想层对和、有限乘积与自然幂封闭，沿任意概形态射的拉回仍为有限型；由整体截面的有限生成理想生成的理想层以及有效 Cartier 除子的理想层都是有限型的，局部 Noether 概形上的拟凝聚理想层亦然。有限型条件与幂等条件 $cal(I) * cal(I) = cal(I)$ 合起来恰好刻画既开又闭的子概形：闭浸入 $V(cal(I)) arrow.r.hook X$ 是开浸入，当且仅当 $cal(I)$ 有限型且幂等。此外，若 $cal(I)$ 有限型，则开补 $X without "Supp"(cal(I))$ 的典范浸入是拟紧的。例如在 $"Spec" bb(Q)[X_n | n in bb(N)]$ 上，由全部变元生成的理想层不是有限型的，其开补也不是拟紧的；而在 $"Spec"(product_(n in bb(N)) bb(F)_2)$ 上，有限支撑序列生成的理想层是幂等的却不是有限型的，因而它割出的闭子概形不是开子概形。

理想层的格运算与闭子概形的几何运算相对应：$V(cal(I) inter cal(J))$ 是 $V(cal(I))$ 与 $V(cal(J))$ 的概形论并，$V(cal(I) union.sq.big cal(J))$ 是它们的纤维积，而 $V(cal(I))$ 为空当且仅当 $cal(I) = cal(O)_X$。

#theorem[余素理想层与不交并][若 $cal(I) union.sq.big cal(J) = top$，则 $cal(I)$ 与 $cal(J)$ 的支撑不交，且 $cal(I) * cal(J) = cal(I) inter cal(J)$；此时自然态射 $V(cal(I)) union.sq.big V(cal(J)) -> V(cal(I) inter cal(J))$ 是同构。特别地，若 $cal(A)$ 与 $cal(B)$ 在格中互补，则 $V(cal(A))$ 与 $V(cal(B))$ 是 $X$ 的一对互补的既开又闭子概形，且 $V(cal(A)) union.sq.big V(cal(B)) tilde.eq X$。]

#proof[支撑不交时两个理想在每点处生成单位理想，由此 $cal(I) * cal(J) = cal(I) inter cal(J)$；相应的闭子概形互不相交，纤维积与余积的泛性质给出所述同构。]

对任意理想层 $cal(I)$，$V(sqrt(cal(I)))$ 是约化的，典范态射 $V(sqrt(cal(I))) -> V(cal(I))$ 是概形的增厚，其核理想层是 $V(cal(I))$ 的幂零根；每个约化概形到 $V(cal(I))$ 的态射唯一地穿过它。例如在 $"Spec" bb(Q)[X]$ 上，$V(X) -> V(X^2)$ 是一阶增厚而不是同构。

#definition[商理想层与饱和][对拟凝聚理想层 $cal(I), cal(J)$，商理想层 $(cal(I) : cal(J))$ 是满足 $cal(K) * cal(J) subset.eq cal(I)$ 的最大拟凝聚理想层 $cal(K)$。零理想层对 $cal(I)$ 的商称为 $cal(I)$ 的零化子；$(cal(I) : cal(J)^infinity) = union.big_(n in bb(N)) (cal(I) : cal(J)^n)$ 称为 $cal(I)$ 关于 $cal(J)$ 的饱和。]

按截面逐点取商理想一般不与基本开集上的局部化交换，因此上述商理想层须借助拟凝聚理想层的核反射子来定义；当 $cal(J)$ 为有限型时，它在每个仿射开集上就等于截面理想的商。商运算在第一个变元中保持任意交，在第二个变元中把任意并变为交，并满足 $(cal(I) : cal(J)_1 cal(J)_2) = ((cal(I) : cal(J)_1) : cal(J)_2)$。

#theorem[剩余交与饱和闭包][设 $cal(D)$ 为有效 Cartier 除子的理想层。则对任意理想层 $cal(I)$ 有 $cal(I) inter cal(D) = cal(D) * (cal(I) : cal(D))$，且 $cal(I) subset.eq cal(D)$ 当且仅当 $cal(I) = cal(D) * (cal(I) : cal(D))$。若 $cal(J)$ 为有限型，则关于 $cal(J)$ 的饱和是幂等的，开补浸入 $X without "Supp"(cal(J)) arrow.r.hook X$ 的核理想层等于 $(0 : cal(J)^infinity)$，而把 $cal(I)$ 限制到该开补再推前即得到 $cal(I)$ 的饱和。]

#proof[第一部分在仿射局部上归结为有效 Cartier 除子的局部主方程所给出的理想分解；饱和的幂等性与闭包描述则由有限型时商运算与局部化相交换得到。]

例如在 $"Spec" bb(Z)$ 上有严格链 $(12) < ((12) : (2)) = (6) < ((12) : (2)^infinity) = (3) < top$。

设 $X$ 为射影 K3 曲面，其 Néron–Severi 格 $N = "NS"(X)$ 带有符号为 $(1, rho(X) - 1)$ 的对称相交配对 $B$。取次数为 $2d$ 的极化类 $h$，即 $B(h,h) = 2d > 0$；自交数为 $-2$ 的类称为节点类，对应光滑有理曲线。典范类平凡，故除子类 $D$ 的算术亏格为 $p_a(D) = 1 + B(D,D) / 2$。

#theorem[Hodge 指数不等式][设 $B$ 为对称双线性形式，$h$ 满足 $B(h,h) > 0$，且 $B$ 在 $h^perp = lr(\{x | B(h,x) = 0\})$ 上负定。则对任意 $x$ 有 $B(h,h) B(x,x) <= B(h,x)^2$，等号成立当且仅当 $B(h,h) x = B(h,x) h$。]

#proof[令 $pi_h(x) = B(h,h) x - B(h,x) h$，则 $pi_h(x) in h^perp$ 且 $B(pi_h(x), pi_h(x)) = B(h,h) lr((B(h,h) B(x,x) - B(h,x)^2))$；负定性给出不等式，等号情形即 $pi_h(x) = 0$。]

特别地，与 $h$ 正交且自交数非负的类必为零，正锥中与 $h$ 配对为正的两个类彼此配对为正。对节点类 $delta$，反射 $s_delta(x) = x + B(x, delta) delta$ 是保距自同构，保持节点类不变，在有限自由模上其行列式为 $-1$。由伴随公式，$p_a(D_1 + D_2) = p_a(D_1) + p_a(D_2) + B(D_1, D_2) - 1$；若线性系中的曲线有 $delta$ 个普通二重点，其 Severi 亏格为 $p_a(D) - delta$，于是亏格非负当且仅当 $delta <= p_a(D)$，亏格为零当且仅当 $delta = p_a(D)$。秩二模型 $B_d((a,b),(a,b)) = 2d a^2 - 2b^2$ 给出了具体例子：$h = (1,0)$ 是次数 $2d$ 的极化类，$(0,1)$ 是节点类。

Beauville–Voisin 重言环把 K3 曲面的周环压缩为分次代数 $"BV"(B)$，其元素形如 $(r, D, s)$，分别处在 $0$、$1$、$2$ 次；点类为 $c_X = (0,0,1)$，$c_2(T_X) = 24 c_X$。乘积由 $B$ 决定，它交换当且仅当 $B$ 对称；由二次数分量给出的迹配对非退化当且仅当 $B$ 非退化。取 Todd 类 $"td"_X = 1 + 2c_X$ 与 Mukai 向量 $v$，Mukai 的欧拉配对 $chi(x,y) = integral_X (x^* y "td"_X)$（$x^*$ 为 $x$ 的对偶）满足
$ chi(x,y) = -(B(v(x)_1, v(y)_1) - v(x)_0 v(y)_2 - v(x)_2 v(y)_0) $.

#theorem[Yau–Zaslow 递推][设 $sigma_1(k) = sum_(d divides k) d$，并令 $N_c(n)$ 为形式幂级数 $product_(m >= 1) (1 - q^m)^(-c)$ 中 $q^n$ 的系数。则对每个 $n$ 有 $(n+1) N_c(n+1) = c sum_(k=1)^(n+1) sigma_1(k) N_c(n+1-k)$。当 $c > 0$ 时所有 $N_c(n)$ 严格为正；取 K3 曲面的 $c = 24$ 所得序列严格递增，且 $N_(24)(0) = 1$，$N_(24)(1) = 24$，$N_(24)(3) = 3200$，$N_(24)(4) = 25650$。]

#proof[对生成函数取对数导数并比较 $q^n$ 的系数即得递推；正性与严格递增由递推归纳得到。]
