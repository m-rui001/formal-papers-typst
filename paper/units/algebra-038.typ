== 李代数的多变量特征多项式与 Lie–Rinehart 代数

设 $R$ 为交换环，$L$ 为 $R$ 上李代数，$B=(b_i)_(i in iota)$ 为有限基，$V$ 为带 $L$ 作用的有限自由 $R$-模。记 $rho_V(b)$ 为 $b$ 在 $V$ 上的作用。

#definition[多变量特征多项式][在 $R[X_0,(X_i)_(i in iota)]$ 中定义
$ p_(L,V,B)(X_0,(X_i)_(i in iota)) = op("det")(X_0 op("id")_V + sum_(i in iota) X_i rho_V(b_i)) $，
称其为 $V$ 相对于 $B$ 的多变量特征多项式。]

此定义与 $V$ 的基无关，是次数为 $op("dim")_R V$ 的齐次式；更换 $L$ 的基只作可逆线性坐标变换，因而零点锥线性等价。该多项式对短正合列和有限直和可乘，并与模同构、伴随自同构及标量扩张相容。

对有限指标集 $iota$ 及权 $w:iota -> K$，令 $ell_w=X_0+sum_(i in iota)w_i X_i$。有限支撑多重集 $mu$ 对应权多项式
$ cal(W)_mu=product_(w in op("supp")(mu))ell_w^(mu(w)) $。
在整环上 $cal(W)$ 单射，多重集的卷积由此传送为权多项式上的分解乘法，单位元为 $X_0$。称多项式线性分裂，是指它能写成总次数为 $1$ 的多项式之积；这一性质对乘积、单射系数扩张、变量重命名及可逆线性坐标变换封闭。

#theorem[Hu–Zhang 可解性判据][设 $K$ 为特征零代数闭域，$L$ 为有限维李代数，$V$ 为有限维 $L$-模。则表示像 $rho_V(L)$ 可解，当且仅当 $p_(L,V,B)$ 线性分裂。对核、忠实表示及伴随表示分别得到相应的可解性判别。]

若表示像可解，Lie 定理给出使全部作用同时上三角化的基，故特征多项式分解为线性因子；反向由 Hu–Zhang 的谱分解论证得到。

对不可约晶体 Dynkin 型，根与余根的配对重数 $m_alpha(r)$ 仅在 $-3$ 至 $3$ 之间非零，满足 Weyl 群不变性，且每个根都可化归到某个单根；它们给出伴随表示中根余根作用的特征空间维数。

设 $K$ 为特征零域，$L$ 为有限维 Killing 李代数，$H$ 为分裂 Cartan 子代数。记形式特征标 $op("ch")(M)=sum_lambda op("dim")_K M_lambda e^lambda$，Weyl 交替和 $A_mu=sum_(w in W)op("sgn")(w)e^(w dot mu)$。

#theorem[最高权分解与 Weyl 公式][每个有限维 $L$-模唯一分解为支配整权所对应的不可约最高权模 $L(lambda)$，形式特征标是这些不可约特征标的带重数和；权重数与形式特征标均为 Weyl 不变量，且
$ A_rho op("ch")(M)=sum_(lambda in P^+)c_lambda A_(lambda+rho) $。
由此得到 Weyl 特征标公式与分母恒等式。]

最高权向量的存在性与完全可约性给出不可约分解，重数由特征标展开唯一确定；根反射保持权空间维数，再以交替和反演即可读出每个最高权模的重数。特别地，将 $L$ 的特征多项式限制到 $H$ 并消去补基变量，所得多项式恰为权多项式 $cal(W)_(mu_V)$；形式特征标相等、Cartan 特征多项式相等及 $L$-模同构彼此等价，两个模的张量积对应于 Cartan 特征多项式的分解乘法。

在特征零情形，抛物子代数在代数闭扩域上成为 Borel 子代数，当且仅当其伴随特征多项式线性分裂；标准 Borel 子代数的幂零根基由正根空间组成，其伴随特征多项式含 $X_0^(op("dim")_K H)$ 及每个正根给出的线性因子。

设 $R,A$ 为交换环，$A$ 为 $R$-代数。

#definition[Lie–Rinehart 代数][设 $L$ 同时为 $R$ 上李代数和 $A$-模，并给定锚映射 $alpha:L -> op("Der")_R(A)$。若 $alpha$ 为李同态，且
$ alpha(a dot x)=a alpha(x), quad lr([x,a dot y])=a dot lr([x,y])+alpha(x)(a) dot y, $
则称 $(R,A,L)$ 为 Lie–Rinehart 代数。]

保基态射是 intertwining 锚的 $A$-线性李同态；锚核是最大竖直理想并带有 $A$-李代数结构，商代数满足泛性质与第一同构定理。$A$ 自身是典范模，零锚李代数与由导子作用构造的变换代数 $A ⋊_alpha frak(g)$ 给出两类基本例子。

对 $(R,A)$-模 $M$，一个 $(A,L)$-联络是 $R$-线性的算子族 $nabla_x$，满足
$ nabla_(a dot x)m=a nabla_x m, quad nabla_x(a m)=lr([x,a])m+a nabla_x m $。
联络构成 $op("Hom")_A(L,op("End")_A(M))$ 上的仿射 torsor，其曲率为
$ R_nabla(x,y)=nabla_x n a b l a_y-nabla_y n a b l a_x-nabla_lr([x,y]) $。

#theorem[平坦联络与 Rinehart 上同调][联络平坦当且仅当 $R_nabla=0$，也当且仅当 $d_1^nabla d_0^nabla=0$。平坦联络与 $M$ 上的 Lie–Rinehart 模结构一一对应；内 Hom、对偶及张量积联络保持平坦性，曲率满足代数与微分 Bianchi 恒等式。平坦联络的外微分平方为零，因而定义 Rinehart 上同调。]

展开曲率定义即得 Bianchi 恒等式；令 $lr([x,m])=nabla_x m$ 得到 Lie–Rinehart 模结构，反之模作用给出满足两条规则的典范联络。

Rinehart 包络代数 $V(A,L)$ 是张量代数按 $A$ 的乘法、$A$-模结构、锚及李括号相容关系生成的商代数，带典范映射 $iota_A$ 与 $iota_L$。

#theorem[Rinehart 包络代数][$V(A,L)$ 由 $iota_A(A)$ 与 $iota_L(L)$ 生成，并满足泛性质：$A$ 与 $L$ 到任意 $R$-代数的相容对，恰好对应一个代数同态 $V(A,L)->B$；映射 $iota_A$ 恒为单射。阶滤过 $F_0=iota_A(A)$ 穷尽 $V(A,L)$，满足
$ F_p F_q subset.eq F_(p+q), quad lr([F_p,F_q]) subset.eq F_(p+q-1) quad (p+q>=1). $
平坦 $(A,L)$-联络与延拓 $A$-作用的 $V(A,L)$-表示一一对应。]

商代数的定义关系给出泛性质，滤过归纳同时给出生成性与乘法封闭性；在生成元上指定作用并验证关系，则给出平坦联络与包络代数表示之间的互逆对应。零锚情形下 $V(R,frak(g))$ 典范同构于通常的泛包络代数 $U(frak(g))$。
