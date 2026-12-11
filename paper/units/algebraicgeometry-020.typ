== 动机、对数结构与 Newton–Okounkov 理论

设 $F$ 为域，$A$ 为 $F$-代数。线性泛函 $tau : A -> F$ 称为迹性的，若 $tau(a b) = tau(b a)$ 对一切 $a, b in A$ 成立。

#definition[迹根式][迹性泛函 $tau$ 的迹根式是双边理想 $op("rad")(tau) = lr(\{ a in A | forall b in A, tau(a b) = 0 \})$。]

设 $K$ 为 $F$ 的扩域，$sigma_i : A -> op("End")_K(V_i)$ 是 $A$ 在有限维 $K$-向量空间 $V_i$ 上的一族 $F$-代数表示，$w_i in K$ 为权。若 $tau(a) = sum_i w_i op("tr")(sigma_i(a))$ 对一切 $a$ 成立，则称 $tau$ 可由带权分次迹实现。

#theorem[Jannsen 代数引理][若 $tau$ 可由带权分次迹实现，则商环 $A slash op("rad")(tau)$ 是 $F$ 上的半单环，其维数不超过 $sum_i (op("dim")_K V_i)^2$；特别地，该商中没有非零幂零元。]

#proof[各表示核的交落在迹根式中，而位移 Vandermonde 幂和的消去表明商的元素可由有限多个二次型坐标控制，由此得到维数界。商的幂零元之迹为零，故其幂零左理想与 Jacobson 根消失，再由 Artin–Wedderburn 分解得到半单性。]

特征零的 Dubnov–Ivanov–Nagata–Higman 定理断言：若 $bb(Q)$-代数 $R$ 的双边理想 $J$ 满足 $x^n = 0$ 对一切 $x in J$ 成立，则任意 $2^n - 1$ 个 $J$ 中元素之积为零；模幂零双边理想的幂等元可由三次 Newton–Hensel 迭代提升。

#theorem[范畴半单性判据][设 $cal(C)$ 是具有有限双积的幂等完备预加性范畴。则 $cal(C)$ 的每个自同态环都半单，当且仅当 $cal(C)$ 可赋予阿贝尔范畴结构且是有限半单的；其 Karoubi 包络保持这一性质。]

其机制是 von Neumann 正则性：半单环中每个 $a$ 都有内逆 $b$ 使 $a b a = a$；此时单态射皆分裂，核由幂等元 $op("id") - f g$ 的分裂得到，从而得到阿贝尔结构。

在球面刚性幺半范畴 $cal(C)$ 中，态射 $f : X -> Y$ 称为数值可略的，若对一切 $g : Y -> X$ 有 $op("tr")(f g) = 0$。全体数值可略态射构成张量理想 $cal(N)$。若单位对象的自同态环是单环，则任何真张量理想都包含于 $cal(N)$，即 $cal(N)$ 是张量理想格中的余原子。若该环同构于域 $F$，则数值商范畴的 Karoubi 包络是有限半单阿贝尔范畴，这正是纯数值动机的 Jannsen 半单性定理。

#definition[对数结构][设 $M$ 为交换幺半群。幺半群同态 $alpha : M -> R$ 称为 Kato 对数结构，若 $R$ 的每个可逆元都在 $alpha$ 的像中，且 $alpha$ 在被映为可逆元的元素上单射。]

加法交换幺半群 $P$ 称为尖的，若其唯一可逆元是 $0$；整的，若可消去；饱和的，若整且在其 Grothendieck 群中的像对除法封闭。有限生成的整幺半群是 fine 的，有限生成的饱和幺半群是 fs 的。把可逆元模去所得的商 $bar(P)$ 是尖的。同态称为局部的，若它反映可逆元。

预对数结构 $alpha$ 的 Kato 对数化 $M^a$ 是 $M times R^times$ 模去适当同余的商，它自带对数结构并满足到任意对数结构的泛性质。若图表是 neat 的，则其定义域是尖的，且同构于对数化的特征幺半群。相对代数正规交叉对的图表给出边界预对数结构 $bb(N)^r -> R$，$m |-> product_i x_i^(m_i)$。模型图表的边界图表是 neat 的，特征幺半群为 $bb(N)^r$；沿该生成元局部化到开内部后，特征幺半群退化为平凡。

设 $S$ 为概形。把基概形送到 $1$、空概形送到 $0$、对同构不变并满足闭开分解 $mu(X) = mu(Z) + mu(U)$ 的映射称为动机不变量，Grothendieck 环 $K_0("Var"_S)$ 是由这些关系生成的环。

#theorem[Grothendieck 环的泛性质][对任意交换环 $R$，环同态 $K_0("Var"_S) -> R$ 与取值于 $R$ 的动机不变量一一对应。]

记 $bb(L)_S = [bb(A)_S^1]$。闭开分解给出 $[bb(G)_(m, A)] = bb(L)_("Spec" A) - 1$。对 $bb(L)_S$ 局部化得 $M_S$。若 $k$ 有到有限域 $L$ 的 $k$-代数同态，则 $L$-有理点计数 $X |-> abs(X(L))$ 是动机不变量，给出 $K_0("Var"_("Spec" k)) -> bb(Z)$，并唯一扩张为 $M_("Spec" k) -> bb(Q)$。于是 $K_0("Var"_(bb(Z)))$ 非平凡，且 $bb(L)$ 的各次幂两两不同。

设 $k$ 为除环，$E$ 为 $k$-向量空间，$Gamma$ 为线性序交换群。线性赋值是映射 $v : E -> Gamma union \{ infinity \}$，满足 $v(0) = infinity$、$v(x + y) >= min(v(x), v(y))$，且 $v(x) = infinity$ 蕴含 $x = 0$。$gamma$ 处的叶空间是 $E_(>= gamma)$ 模 $E_(> gamma)$ 的商。基 $b$ 称为适配的，若 $gamma <= v(x)$ 当且仅当对 $x$ 的展开支撑中的每个 $i$ 都有 $gamma <= v(b_i)$；等价地每个 $E_(>= gamma)$ 由满足 $gamma <= v(b_i)$ 的基向量张成。若各叶空间维数至多一且 $E$ 有限维，则取值集合的基数等于 $op("dim")_k E$。代数赋值还要求 $v(1) = 0$ 与 $v(x y) = v(x) + v(y)$，此时 $A$ 是整环。

#definition[Newton–Okounkov 体][设 $S subset M times bb(N)$ 为分次子幺半群，$iota : M -> E$ 为到实向量空间的加法同态。$m$ 次层是 $S_m = lr(\{ x in M | (x, m) in S \})$，重标层是 $m^(-1) iota(S_m)$。$S$ 沿 $iota$ 的 Newton–Okounkov 体 $Delta(S)$ 是所有正次数重标层的凸包之闭包。]

#theorem[渐近体积定理][设 $S subset bb(Z)^d times bb(N)$，其重标点集有界，且 $S$ 生成整个群 $bb(Z)^d times bb(Z)$。则 $frac(abs(S_m), m^d) -> op("vol")(Delta(S))$。若 $v$ 的叶空间维数至多一而 $W$ 是分次线性系，则 $abs(Gamma_v(W)_m) = op("dim")_k W_m$，从而 $frac(op("dim")_k W_m, m^d) -> op("vol")(Delta_v(W))$。]

#proof[叶空间至多一维给出精确的 Hilbert 实现，故格点计数等于维数；上界由凸包体积给出，下界由有界性与超加性给出。]

重标点集对有理凸组合封闭，故 $Delta(S)$ 等于它的闭包，也等于 Okounkov 锥闭包的高度一截面。有限生成且零次基平凡的分次半群给出多面体体；四分之一圆盘半群的体是闭的单位四分之一圆盘，有无穷多个极点，故该半群不是有限生成的。锥的纤维切片体积是对数凹的，由此得到 Newton–Okounkov 体体积对半群和以及线性系乘积包含关系的超加性。
