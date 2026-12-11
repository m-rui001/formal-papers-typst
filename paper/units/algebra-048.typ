== 非结合代数的容许结构与结构级数

设 $R$ 为交换环，$A$ 为 $R$-模，并给定 $R$-双线性乘法 $mu$；以下不要求单位元或结合性。

#definition[基本结构][
记结合子、交换子及左、右乘算子为
$ alpha_mu(x,y,z)=mu(mu(x,y),z)-mu(x,mu(y,z)), quad lr([x,y])_mu=mu(x,y)-mu(y,x), quad L_x(y)=mu(x,y), quad R_x(y)=mu(y,x), $
并令
$ K_mu(x,y)=lr([L_x,L_y])-L_(mu(x,y)-mu(y,x)), $
$ J_mu(x,y,z)=lr([lr([x,y])_mu,z])+lr([lr([y,z])_mu,x])+lr([lr([z,x])_mu,y]). $
结合子关于前两个变量对称时称乘法左对称；交换子满足 Jacobi 恒等式时称其 Lie 容许；左对称且满足
$ mu(mu(x,y),z)=mu(mu(x,z),y) $
时称左 Novikov 乘法。反交换括号与三加性运算满足六项 Teichmüller–Akivis 恒等式时称为 Akivis 代数。令 $sigma(x,y)=mu(x,y)+mu(y,x)$；若
$ sigma(sigma(x,y),mu(x,x))=sigma(x,sigma(y,mu(x,x))), $
则称乘法 Jordan 容许。右嵌套幂由 $p_1(x)=x$、$p_(n+1)(x)=mu(x,p_n(x))$ 给出；若对正整数 $m,n$ 有 $mu(p_m(x),p_n(x))=p_(m+n)(x)$，则称代数幂结合。
]

#lemma[曲率与 Akivis 恒等式][
恒有
$ alpha_mu(x,y,z)-alpha_mu(y,x,z)=-K_mu(x,y)z, $
以及 Bianchi 恒等式
$ lr([x,lr([y,z])_mu])_mu+lr([y,lr([z,x])_mu])_mu+lr([z,lr([x,y])_mu])_mu=K_mu(x,y)z+K_mu(y,z)x+K_mu(z,x)y. $
任意非结合环中，
$ J_mu(x,y,z)=alpha_mu(x,y,z)+alpha_mu(y,z,x)+alpha_mu(z,x,y)-alpha_mu(x,z,y)-alpha_mu(z,y,x)-alpha_mu(y,x,z). $
因此左对称等价于曲率恒为零，Lie 容许等价于曲率的循环和恒为零，而交换子与结合子构成 Akivis 代数。
]
#proof[前两式由定义展开得到；将交换子逐项展开后，三重乘积恰按六项结合子重组。]

对反交换乘法，Malcev 恒等式为
$ J_mu(x,y,lr([x,z])_mu)=lr([J_mu(x,y,z),x])_mu, $
Tortkara 恒等式为
$ mu(mu(a,b),mu(c,b))=mu(J_mu(a,b,c),b). $
交换且 $J_mu=0$ 的代数称为 Mock-Lie 代数；二元 Lie 代数则是满足四元 Koszul 符号恒等式的反交换代数。

对子模 $S$，定义下幂、导序列及右、左幂为
$ S^1=S, quad S^k=sum_(i=1)^(k-1)S^i thin S^(k-i), $
$ S^((0))=S, quad S^((m+1))=S^((m)) thin S^((m)), $
$ S_R^1=S_L^1=S, quad S_R^(k+1)=S_R^k thin S, quad S_L^(k+1)=S thin S_L^k. $
相应序列到达零子模时，分别称代数幂零、可解、右幂零或左幂零。

交换结合乘法 $m$ 与左 Novikov 乘法 $nu$ 若满足
$ nu(m(x,y),z)=m(x,nu(y,z)), $
$ m(nu(x,y),z)-nu(x,m(y,z))=m(nu(y,x),z)-nu(y,m(x,z)), $
则称二者构成 Novikov–Poisson 代数。

#theorem[Novikov 结构][
在左 Novikov 代数中，右乘算子两两交换。若它有左单位元，则乘法交换且结合；右 Novikov 的对应结论由对偶得到。设 $m$ 交换结合，$D$ 为其导子，$a in A$，则
$ nu(x,y)=m(x,D(y))+m(m(a,x),y) $
与 $m$ 构成 Novikov–Poisson 代数。若 $m$ 有左单位元 $e$，则
$ D_e(x)=nu(e,x)-m(nu(e,e),x) $
是 $m$ 的导子，且每个具左单位元的 Novikov–Poisson 结构均由 $D_e$ 和平移元 $nu(e,e)$ 的上述构造恢复。这类结构对张量积封闭。特征零域上，乘法非零的有限维单左 Novikov 代数有左单位元，因而是域。
]
#proof[右交换性直接给出右乘算子交换；代入左单位元并结合左对称即得交换性与结合性。导子规则展开验证所述构造，Xu 算子的结论由左单位元逐项化简。单代数情形先对右乘子包络作 Fitting 分解，再应用刚性定理。]

对反交换括号，Sagle 缺陷为
$ S(x,y,z,t)=lr([lr([x,z]),lr([y,t])])-lr((lr([lr([lr([x,y]),z]),t])+lr([lr([lr([y,z]),t]),x])+lr([lr([lr([z,t]),x]),y])+lr([lr([lr([t,x]),y]),z]))), $
Sagle 内算子为
$ D_(a,b)(z)=lr([a,lr([b,z])])-lr([b,lr([a,z])])+lr([lr([a,b]),z]). $
Malcev 代数的 Lie 核由所有满足 $J_mu(n,x,y)=0$ 的元素 $n$ 组成。

#theorem[Malcev 结构][
Lie 核在括号下封闭，并成为 Lie 代数。任意 Malcev 代数均满足
$ 2 thin S(x,y,z,t)=0. $
故在加法群无挠或底环中 $2$ 可逆时，Sagle 恒等式成立，所有 Sagle 内算子均为导子。交错环的交换子代数是 Malcev 代数并满足 Sagle 恒等式，且
$ J_mu(x,y,z)=6 thin alpha_mu(x,y,z). $
若 $6$ 零化整个环，则该交换子代数成为 Lie 代数。
]
#proof[前一部分由 Malcev 恒等式的线性化得到；Sagle 缺陷的二倍消去给出恒等式及导子结论。交错情形归结为 Kleinfeld 恒等式，将结合子公式代入即可。]

若 $A$ 的加法群无 $2$-挠，则 Jordan 容许等价于反交换子代数 $A^+$ 为交换 Jordan 代数；$2$ 可逆时，等价于归一化对称化代数为 Jordan 代数。交错环总是 Jordan 容许且幂结合，$2$ 可逆的交换 Jordan 代数亦幂结合。

#theorem[结构级数][
一般非结合代数中，幂零推出左幂零，左幂零推出可解。结合代数中，任意子模的下幂等于右幂，且
$ S^((m))=S^(2^m). $
左 Novikov 代数中，两个双边理想的乘积仍为双边理想，幂零理想之和仍幂零；右幂零、$A^2$ 幂零与可解彼此等价。域上的有限维左 Novikov 代数具有唯一最大的幂零双边理想。
]
#proof[理想乘积的封闭性由 Osborn 引理给出，归纳即得各幂仍为理想。结合情形的等式来自重新加括号；Shestakov–Zhang 的包含关系给出三种幂零性的等价，极大幂零理想则由有限维性得到。]

设 $F$ 为交换环，$M$ 为非单位非结合 $F$-代数。其特殊普遍包络 $U_s(M)$ 是约化张量代数 $T^+(M)$ 对由所有
$ r thin lr((iota(x) thin iota(y)+iota(y) thin iota(x)-iota(mu(x,y)))) $
生成的 $F$-不变双边理想所作的商。于是，对任意非单位结合 $F$-代数 $B$，从 $M$ 到 $B^+$ 的非单位代数同态与从 $U_s(M)$ 到 $B$ 的结合代数同态一一对应。非单位 Jordan 同态就是保持反交换子的线性映射；目标无 $2$-挠时它还保持平方。对于结合环上的反对称双加性映射 $f$，若目标群无 $2$-挠且 $f(x^2,x)=0$，则循环缺陷
$ f(x y,z)+f(y z,x)+f(z x,y) $
在双重交换子生成的非单位子环上恒为零。

Zinbiel 代数的交换子代数是 Tortkara 代数；Lie 代数都是二元 Lie 代数，二元 Lie 超代数的偶部仍为二元 Lie 代数，奇部是偶部上的模。维数至多 $4$ 且 $2$、$3$ 可逆的有限维 Mock-Lie 代数二步幂零。若 $omega$ 是非退化、交错且左不变的双线性形式，则积子模 $A^2$ 是双边理想，且 $u$ 属于其正交补当且仅当 $R_u=0$；在交换左对称且 $2$ 可消去时三重乘积消失，$A^2$ 各向同性。两个结合乘法之和结合，当且仅当它们满足
$ mu_2(mu_1(x,y),z)+mu_1(mu_2(x,y),z)=mu_1(x,mu_2(y,z))+mu_2(x,mu_1(y,z)). $
在平方为零或含单位的结合代数上，每个完全相容结构都是形心乘法与零化子值乘法之和。

#example[分离例][
在特征 $p$ 的域上，秩 $p^n$、带参数 $a,b$ 的 Albert–Frank–Osborn–Xu 除幂代数在 $p^n>=3$ 时是单左 Novikov 代数且没有左单位元；特征 $3$ 的秩 $3$ 情形说明特征零假设不可删去。由偶元 $e$ 与奇元 $x$ 张成的 $B_2(R)$ 满足
$ e thin e=0, quad e thin x=-x thin e=x, quad x thin x=e, $
而 $B_2(bb(Q))$ 是非 Lie 的单二元 Lie 超代数。Zorn 分裂八元数的交换子代数在 $6!=0$ 时是非 Lie 的 Malcev 代数。
]
