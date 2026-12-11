== 共形代数、Borcherds 恒等式与带电自由费米子

设 $R$ 为交换环，$A$ 为 $R[∂]$-模。

#definition[共形代数][
共形 $lambda$-乘积是 $R$-双线性映射 $c:A times A -> A[lambda]$，记 $c(a,b)=a∘_lambda b$，并满足
$ (∂a)∘_lambda b=-lambda(a∘_lambda b), quad a∘_lambda(∂b)=(∂+lambda)(a∘_lambda b). $
其第 $n$ 个系数给出 $a_(n)b$，乘以 $n!$ 得到除幂模乘积；零次乘积还给出左乘。共形转置由
$ c^"op"(a,b)=b∘_(-∂-lambda)a $
定义。保持乘积的 $R[∂]$-线性映射是态射，满足
$ D(a∘_lambda b)=D(a)∘_lambda b+a∘_lambda D(b) $
的 $R[∂]$-线性自同态是共形导子。平移算子 $∂$ 本身总是共形导子。
]

结合性要求 $x∘_lambda(y∘_mu z)=(x∘_lambda y)∘_(lambda+mu)z$，交换性要求 $x∘_lambda y=y∘_(-∂-lambda)x$。反对称转置与共形 Jacobi 恒等式定义李共形代数；Hom-Lie、左对称、Novikov 与泊松结构由相应的扭曲 Jacobi、预结合及 Leibniz 条件给出。

#lemma[算子值求值与移位恒等式][
在多参数空间 $A[lambda_i]$ 上，可把谱多项式代入算子 $P in (R[lambda_i])[∂]$，所得乘积记为 $u∘_P v$，求值记为 $op("ev")_P$。对任意 $Q$ 有
$ (Q(∂)u)∘_P v=Q(-P)(u∘_P v), quad op("ev")_P(c^"op",u,v)=op("ev")_(-∂-P)(c,v,u). $
特别地，混合结合律给出移位恒等式
$ x∘_lambda(y ast_(-∂-mu)z)=(x∘_lambda y) ast_(-∂-mu)z. $
]

该求值与纯谱变量代换、共形导子及共形同构相容；二元、三元恒等式只需在 $R[∂]$-生成集上验证。左对称乘积的转置差 $x ast_lambda y-y ast_(-∂-lambda)x$ 是李共形括号；交换乘积与反对称括号情形下，两种 Leibniz 形式等价。

现设 $V$ 为形式顶点代数，即带有真空、平移算子、状态—场对应及局部性公理。状态 $a$ 对应场
$ Y(a,z)=sum_(n in bb(Z))a_(n)z^(-n-1), $
并以 $T$ 记平移。在 $bb(Q)$-代数上，局部性与唯一性给出状态—场乘积恒等式
$ Y(a_(n)b,z)=Y(a,z)_(n)Y(b,z). $
当 $n=-1$ 时它是正规序，负模由 Hasse 导数表示。

#theorem[Borcherds 迭代公式][
设 $R$ 为 $bb(Q)$-代数，$a,b,c in V$，$q,n in bb(Z)$。则
$ (a_(q)b)_(n)c=sum_(i=0)^infinity(-1)^i binom(q,i)a_(q-i)(b_(n+i)c)-sum_(i=0)^infinity(-1)^i binom(q,i)(-1)^q b_(n+q-i)(a_(i)c). $
其中两个级数逐点有限。
]

#proof[由状态—场乘积恒等式把各项化为顶点算子，利用互局部性和 Cauchy–Jacobi 恒等式展开，再比较形式变量的系数。局部阶保证各级数逐点有限，Hasse 导数给出所需的除幂形式。]

对互局部顶点算子，相应的 Cauchy–Jacobi 恒等式在任意交换环上成立。在 $bb(Q)$-代数上，若两场的局部阶为 $N$，则有
$ lr([a_(m),b_(n)])=sum_(j=0)^(N-1)binom(m,j)(a_(j)b)_(m+n-j), $
而斜对称性为
$ a_(n)b=sum_(j=0)^infinity frac((-1)^(n+j+1),j!)T^j(b_(n+j)a). $
零模满足 Leibniz 规则，诱导 $V$ 对 $T$ 的像之商上的括号，并在 $bb(Q)$-代数上给出到 $op("End")_R(V)$ 的李代数同态。中心元素恰为各模与所有场模交换者，亦可由非负模与所有 $(-1)$-模交换刻画；在 $bb(Q)$-代数上，中心是顶点子代数，其 $(-1)$-乘积结合，且
$ a_(-k-1)b=frac(1,k!)(T^k a)_(-1)b. $

#definition[带电自由费米子代数][
令 $M=(bb(Z) arrow.r_0 R) times (bb(Z) arrow.r_0 R)$，并赋予由第一、第二分量配对得到的双曲二次型 $q$。带电自由费米子代数定义为 $cal(F)_R=op("Cl")(M,q)$。记两族典范生成元为 $psi_m$ 与 $psi_n^ast$，它们满足
$ psi_m^2=(psi_n^ast)^2=0, quad psi_m psi_n+psi_n psi_m=0, quad psi_m psi_n^ast+psi_n^ast psi_m=delta_(m,n). $
]

任意满足这些关系的两族元素唯一延拓为代数同态。厄米共轭交换两族生成元并反转乘积次序；指标平移把两族指标同时加 $r$，电荷共轭把 $psi_k$ 与 $psi_(-1-k)^ast$ 互换，二者分别给出自同构。以 $psi_m$（$m<0$）及 $psi_n^ast$（$n>=0$）为湮灭模，正规序把产生模置于左侧，并线性延拓到自由代数；特别地，
$ op("NO")(psi_k psi_(k+m)^ast)=cases(psi_k psi_(k+m)^ast & "若" k >= 0, -psi_(k+m)^ast psi_k & "若" k < 0). $

其 Fock 空间是以有限子集为指标的基向量的有限支撑线性组合。带 Koszul 符号的产生、湮灭算子给出 $cal(F)_R$ 的表示，每个向量均由真空经代数作用得到。对偶空间上的右作用与真空期望配对互为伴随，且该配对左右非退化；移位真空归一化，真空期望在指标平移与电荷共轭下不变。

#theorem[带电 Wick 定理][
对任意 $s in bb(Z)$、$r in bb(N)$ 及整数指标 $m_i,n_j$，有
$ lr(chevron.l s | psi_(m_0) dots psi_(m_(r-1)) psi_(n_(r-1))^ast dots psi_(n_0)^ast | s chevron.r)=op("det")_(i,j)lr(chevron.l s | psi_(m_i) psi_(n_j)^ast | s chevron.r). $
]

反向次序的共轭公式、多线性有限和及 Fock 自同态版本同样成立。二点函数满足
$ lr(chevron.l s | psi_p psi_q^ast | s chevron.r)=delta_(p,q)1_(p<s), quad lr(chevron.l s | psi_q^ast psi_p | s chevron.r)=delta_(q,p)1_(s<=p). $
以这些二点函数为系数的形式 Laurent 级数 $G_r$ 满足 $(1-z w)G_r=z^(-r)w^(-r)$。

正规序二次型在每个 Fock 基向量上只有有限贡献，故电流算子
$ a_m=sum_(k in bb(Z))op("NO")(psi_k psi_(k+m)^ast) $
定义良好。它们满足
$ lr([a_m,a_n])=m delta_(m+n,0)op("id"), quad lr([a_m,psi_n])=psi_(n-m), $
保持费米子电荷并使权下降 $2m$。零模按电荷对角作用，正模逐点幂零并湮灭移位真空；对偶电流与真空期望配对相伴随。

在 $bb(Q)$-代数上，零常数项的非交换幂级数指数可逆，交换元满足指数加法律；交换情形中的形式对数满足 $op("exp")(-sum_(n=1)^infinity frac(u^n,n))=1-u$。中心标量级数可移入指数，并给出伴随型 BCH 恒等式。正模哈密顿量
$ H_+(t)=sum_(n=1)^infinity t_n a_n $
两两交换，其指数满足群律并固定移位真空；负模指数由 $H_-(y)=sum_(n=1)^infinity frac(y^n,n)a_(-n)$ 构造并保持对偶真空。相应共轭按形式级数平移费米子模，例如
$ e^(H_+(t))a_(-n)e^(-H_+(t))=a_(-n)+n t_n op("id"). $
对有限字母表，正负模顶点算子满足 Weyl 关系
$ e^(H_+(X))e^(-H_-(Y))=product_(i,j)(1-X_i Y_j)e^(-H_-(Y))e^(H_+(X)). $

最后，自由秩一与秩二模上的共形乘积分别由一个和八个结构多项式唯一决定。Virasoro 括号为
$ lr([L_lambda L])=(∂+2lambda)L, $
而 $W(a,b)$ 由
$ lr([L_lambda M])=(∂+a lambda+b)M, quad lr([M_lambda L])=((a-1)∂+a lambda-b)M, quad lr([M_lambda M])=0 $
给出。它们在任意交换环上均为有限生成 $R[∂]$-模上的李共形代数。
