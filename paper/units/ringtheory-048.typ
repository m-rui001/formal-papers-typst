== 整完美oid环、倾斜域与泊松代数

固定素数 $p$。对交换环 $A$，以 $bb(W)(A)$ 表示 Witt 向量环，以 $theta_A : bb(W)(A^♭) -> A$ 表示 Fontaine 映射；预倾斜 $A^♭$ 是 $A/(p)$ 的完美化，元素由各次坐标组成。模 $p$ 约化与完美化均沿环同态逐坐标作用，完美 $bb(F)_p$-代数上的特异 Witt 向量均为正则元。

若 $p$ 在交换环 $O$ 中不是单位，则 $O^♭$ 中的单位由零次坐标判定，零次坐标属于 Jacobson 根的元素仍属于该根。若 $t in O^♭$ 的零次坐标为零，或其某个正整数次幂为零，则 $O^♭$ 对 $(t)$-进拓扑自动完备且分离；模 $p$ 的 Frobenius 映射满射时，零次坐标映射也满射。

整完美oid环的 Fontaine 映射满射。若 $xi$ 生成其核，则 $xi$ 特异且正则，任意两个这样的生成元相差唯一单位。整完美oid性对环同构和二元直积封闭，完美oid Tate 环的幂有界子环仍为整完美oid环。

#theorem[特异 Witt 商的反倾斜][设 $S$ 为完美 $bb(F)_p$-代数，关于 $(pi.alt)$-进拓扑完备且分离，且 $xi in bb(W)(S)$ 为特异 Witt 向量，其零次系数满足 $xi_0 in sqrt((pi.alt))$。若 $p$ 在 $A=bb(W)(S)/(xi)$ 中不是单位，则 $A$ 是 $p$ 处的整完美oid环，并有典范同构 $tau_xi : S tilde.equiv A^♭$。对每个 $w in bb(W)(S)$，有 $theta_A(bb(W)(tau_xi)(w))=q_xi(w)$，且 $op("ker") theta_A=(bb(W)(tau_xi)(xi))$。反之，若 $B$ 是整完美oid环且 $p$ 不是单位，则 $B tilde.equiv bb(W)(B^♭)/op("ker")theta_B$。]

#proof[零次坐标约化给出 $(bb(W)(S)/(xi))/(p) tilde.equiv S/(xi_0)$；根理想中元素生成的进拓扑仍完备，而特征 $p$ 下的商与完美化相容。由此构造 $tau_xi$，再由 Witt 向量的泛性质验证反倾斜恒等式及核的识别。]

对超度量域 $K$，记其赋值环为 $cal(O)_K=lr(\{x in K | norm(x)<=1\})$。完备超度量非平凡赋范域的赋值环是 Henselian 局部环，其诱导赋值秩为一。

#theorem[完美oid域的倾斜对应][设 $K$ 为完备超度量完美oid域。其倾斜 $K^♭$ 是完备超度量非平凡赋范域，倾斜前后的乘法值群保序同构，剩余域也典范同构。存在 $cal(O)_(K^♭)$ 的极大理想中的非零元 $pi.alt$，使 $norm(p)<=norm(pi.alt^♯)$ 且 $cal(O)_K/(pi.alt^♯) tilde.equiv cal(O)_(K^♭)/(pi.alt)$；混合特征时还可取 $cal(O)_K/(p) tilde.equiv cal(O)_(K^♭)/(pi.alt)$。若 $K$ 的特征为 $p$，则 $K^♭ tilde.equiv K$。]

#proof[秩一赋值与倾斜的逐坐标构造给出 $K^♭$ 上的完备超度量范数；尖映射的乘法性给出值群对应，约化模极大理想给出剩余域对应。伪一致化子由值群的非离散性选取，特征 $p$ 时的同构则由 Frobenius 的完美性得到。]

例如，特征 $p$ 的秩一 Hahn 级数域 $k⟦Gamma⟧$ 在 $k$ 完美且 $Gamma$ 为 $p$-可除时是完美oid域，而取 $Gamma=bb(Z)$、$k=bb(F)_p$ 时不是。域 $bb(Q)_p(mu_infinity)$ 的完备化也是完美oid域，其剩余域代数封闭；对素数 $q != p$，值 $v_p(p)$ 在值群中为 $q$ 次幂当且仅当 $q divides p-1$。其代数部分可由两层有限分圆扩张穷尽。

现在设 $R$ 为交换环。泊松 $R$-代数是带有 $R$-双线性括号 $B$ 的交换 $R$-代数，括号满足反对称、两个 Leibniz 规则和 Jacobi 恒等式。泊松导子构成导子 Lie 代数的子代数，Hamilton 导子构成其 Lie 理想；映射 $f mapsto X_f$，其中 $X_f(g)=B(f,g)$，给出正合列
$ 0 -> Z_"Pois"(P) -> P -> op("Der")_"Pois"(P) -> H_"Pois"^1(P) -> 0 . $

对结合 $R$-代数 $A$ 的递增环滤过 $F$，记 $op("gr")_F A=plus.o.big_(i>=0) F_i A/F_(i-1) A$，并以 $sigma_i$ 表示主符号。若 $x in F_i A$、$y in F_j A$，换位子次数 $d$ 要求 $i+j<d$ 时 $[x,y]=0$，而 $i+j>=d$ 时 $[x,y] in F_(i+j-d)A$。

#theorem[半经典括号][设递增环滤过 $F$ 的换位子次数为 $d>=1$。则 $op("gr")_F A$ 为交换分次 $R$-代数，并存在唯一的次数 $-d$ 的分次泊松括号，使
$ lr(\{ sigma_i(x), sigma_j(y) \}) = cases(0 & "若" i+j<d, sigma_(i+j-d)([x,y]) & "若" i+j>=d) $
对相应滤过层中的 $x,y$ 成立。同一换位子次数的滤过代数同态在伴随分次上诱导泊松同态。]

#proof[换位子次数条件保证右端在相邻滤过层上良定义，括号再由双线性延拓唯一确定。Leibniz 规则来自乘积换位子公式，Jacobi 恒等式来自结合代数中换位子的 Jacobi 恒等式，分次性则由次数计算给出。]

Grothendieck 微分算子的阶滤过具有换位子次数 $1$，故其符号代数带次数 $-1$ 的泊松括号；有限阶算子子代数给出同一结构。例如在非平凡环上，若 $m_X$ 表示乘以 $X$，则 $lr(\{sigma_1(partial_X),sigma_0(m_X)\})=sigma_0(1) != 0$。

泊松理想对任意交、和、积、幂、理想除法及零化子封闭，泊松核是包含于给定理想的最大泊松理想。泊松括号可唯一延拓到局部化，直积与张量积也分别携带自然的泊松括号。Kähler 微分 $Omega_(P/R)$ 上的 Hamiltonian 锚与 Lie 导数给出余切 Lie–Rinehart 代数，其 Lie–Rinehart 模结构与泊松模结构典范等价。

多项式代数上，生成元之间的取值唯一确定双导子；它成为泊松括号当且仅当这些取值对角为零、反对称并满足 Schouten–Jacobi 恒等式。Darboux 括号满足 $lr(\{q_i,p_j\})=delta_(i j)$；若 $R$ 无加法挠，其泊松中心为标量，特征零域上代数泊松单，而特征 $p$ 时 $q_i^p$ 给出非零真泊松理想。自由泊松代数实现为自由 Lie 代数的对称代数并带 Lie–Poisson 括号，满足相应的泛性质；其阿贝尔化的核由长度至少为二的左结合迭代括号生成。泛包络代数由 $M_a,H_a$ 生成，满足
$ H_(B(a,b))=H_a H_b-H_b H_a, quad M_(B(a,b))=H_a M_b-M_b H_a, quad H_(a b)=M_a H_b+M_b H_a, $
并以兼容的代数同态与线性映射对为泛对象；其延拓标量作用的表示与泊松模联络等价。
