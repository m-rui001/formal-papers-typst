== 参数信息测度、熵多拟阵与软化最大分布

本节先固定概率单形及基本分割运算，再讨论参数方程与信息测度的分类。

#definition[概率单形与参数信息方程][
对 $n>=1$，开概率子单形与开概率单形分别为
$ D_n = lr(\{ p in bb(R)^n | forall i, 0 < p_i < 1 and 0 < sum_(i=1)^n p_i < 1 \}), quad Gamma_n^o = lr(\{ p in bb(R)^n | forall i, 0 < p_i < 1 and sum_(i=1)^n p_i = 1 \}) . $
其半闭版本以 $[0,1)$ 取代 $(0,1)$，并允许坐标和不超过 $1$；特别地，开三角形为
$ D_2 = lr(\{ (x,y) in bb(R)^2 | x>0, y>0, x+y<1 \}) . $
给定 $f:bb(R)->bb(R)$ 与 $alpha in bb(R)$，置
$ L_alpha(f;x,y)=f(x)+(1-x)^alpha f(y/(1-x)) . $
称 $f$ 满足度 $alpha$ 参数信息方程，若
$ L_alpha(f;x,y)=L_alpha(f;y,x) quad ((x,y) in D_2) . $
]

#theorem[参数信息方程的通解][
设 $alpha in bb(R) without \{0,1\}$。函数 $f$ 在 $D_2$ 上满足度 $alpha$ 参数信息方程，当且仅当其在 $(0,1)$ 上与某个
$ c x^alpha + d(1-x)^alpha - d quad (c,d in bb(R)) $
一致。该模型可延拓到半闭三角形，在 $x=0$ 取 $0$，在 $x=1$ 取 $c-d$；此时参数 $c$ 在 $(0,1)$ 上唯一确定。若 $alpha=0$ 或 $alpha=1$，上述模型族并不穷尽所有解：例如 $log(1-x)$ 给出度 $0$ 的额外解，二元香农熵函数则不与任何度 $1$ 模型一致。
]

#proof[
令 $G_f(x,y)=f(x)+(1-x)^alpha f(y/(1-x))-f(x+y)$。原方程等价于 $G_f$ 在 $D_2$ 上对称；三元开单形上的闭链恒等式给出 $G_f$ 的缩放齐次性，余下的函数方程化为柯西型方程并解得上述形式。退化阶数 $alpha=0,1$ 分别由对数型可乘可加函数与香农熵产生额外解。
]

在开概率单形上，定义位归一化度 $alpha$ 熵
$ H_n^alpha(p)=frac(sum_(i=1)^n p_i^alpha - 1, 2^(1-alpha)-1) quad (alpha != 1), $
而在 $alpha=1$ 处取香农极限 $H_n^1(p)=-(log 2)^(-1) sum_(i=1)^n p_i log p_i$；它满足 $H_2^alpha(1/2,1/2)=1$ 且非负。把前两坐标合并为和的收缩记作 $C$，把前两坐标归一化为二点分布的算子记作 $N$。一族映射 $I_n$ 称为 $alpha$-递归，若对任意 $p in Gamma_(m+3)^o$，
$ I_(m+3)(p)=I_(m+2)(C p)+(p_1+p_2)^alpha I_2(N p) . $
再称 $I$ 为三点半对称，若 $I_3(p_1,p_2,p_3)=I_3(p_1,p_3,p_2)$；二元对称则交换两个坐标不变。记模型族
$ I_n^(a,b,alpha)(p)=a H_n^alpha(p)+b(p_1^alpha-1) . $

#theorem[α-递归信息测度的刻画][
设 $alpha in bb(R) without \{0,1\}$。定义在开概率单形上的一族映射 $I_n$ 同时为 $alpha$-递归且三点半对称，当且仅当存在 $a,b in bb(R)$，使得对所有 $n>=2$ 与 $p in Gamma_n^o$，均有 $I_n(p)=I_n^(a,b,alpha)(p)$。若再要求二元对称，则必有 $b=0$，故这些测度恰为 $a H_n^alpha$ 的标量倍数。参数 $(a,b)$ 由其二元值唯一确定；度 $alpha$ 熵与首坐标幂缺陷本身对每个 $alpha$ 都是 $alpha$-递归且三点半对称的。
]

对有限指标集 $I$ 上的集函数 $f$，称条件秩 $f(A|B)=f(A union B)-f(B)$。若 $f$ 单调、次模且 $f(emptyset)=0$，则为多拟阵秩函数。若存在有限随机变量族 $(X_i)_(i in I)$，使 $f(S)$ 等于联合熵 $H(X_S)$，则称 $f$ 为熵秩函数；其在逐点拓扑中的闭包给出几乎熵剖面。条件秩满足链式法则、非负性与关于条件集的单调性，子模条件互信息非负。

#theorem[熵多拟阵与几乎熵锥][
熵秩函数对限制、补零扩张及坐标分组拉回封闭；逐点和由独立乘积实现。几乎熵剖面构成凸锥，并在坐标拉回、求和、对称化、条件独立黏合及复制运算下封闭。任一熵秩函数均满足四变量 Zhang--Yeung 非香农不等式；另一方面，四元素 Vámos 型多拟阵秩函数给出非熵可实现的分离例子。
]

对有限状态空间 $Y$，给定 $beta in bb(R)$ 与 $z:Y->bb(R)$，令
$ Z(beta,z)=sum_(y in Y) exp(beta z_y), quad sigma_beta(z)_y=frac(exp(beta z_y), Z(beta,z)) . $
若 $p$ 非负且至少有一个正坐标，其幂软化分布为
$ p_beta(y)=frac(p(y)^beta, sum_(y' in Y) p(y')^beta) . $
又记 $alpha$ 阶 Rényi 熵 $H_alpha(p)=(1-alpha)^(-1) log sum_y p(y)^alpha$。

#theorem[软化最大分布的变分、主序化与投影][
对任意概率分布 $q$，有
$ beta E_q[z]+H(q)+D_("KL")(q,sigma_beta(z))=log Z(beta,z), $
故 $sigma_beta(z)$ 是 Gibbs 变分原理的唯一极大者。当 $0<=beta_1<=beta_2$ 时，逆温度增大使分布按主序化集中；Shannon 熵与 Rényi 熵均随之不增，非均匀时严格。KL 散度满足 Bregman--Pythagorean 恒等式；在等熵切片 $H(q)=H(p_beta)$ 且 $op("supp")(q) subset.eq op("supp")(p)$ 时，
$ beta (D_("KL")(q,p)-D_("KL")(p_beta,p))=D_("KL")(q,p_beta), $
从而得到等熵 KL 投影的存在唯一性。当 $beta->0$ 时，软化分布趋于均匀，幂软化分布趋于支撑上的均匀；当 $beta->infinity$ 时，两者集中于最大坐标集上的均匀分布，唯一最大时集中于一点，香农熵趋于 $log abs(M)$。对全支撑且唯一最大的 $p$ 与目标熵 $h_0 in (0,log abs(Y)]$，存在唯一 $beta>=0$ 使 $H(p_beta)=h_0$；支撑受限情形亦然。
]
