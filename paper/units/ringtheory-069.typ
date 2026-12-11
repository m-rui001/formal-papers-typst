== Castelnuovo–Mumford 正则性与单项式理想的离散 Morse 解消

设 $K$ 为域，$R_n=K[x_1,dots,x_n]$ 取标准分次，$frak(m)_n=(x_1,dots,x_n)$，并把 $R_n/frak(m)_n$ 视为集中在零次的分次模。

#definition[Castelnuovo–Mumford 正则性][若对所有 $i in bb(N)$、$j in bb(Z)$，由 $r<j-i$ 可推出 $"Ext"^i_(R_n)(M,R_n/frak(m)_n)_j=0$，则称分次 $R_n$-模 $M$ 为 $r$-正则的。定义
$ "reg" M = sup lr(\{ j-i | i in bb(N), j in bb(Z), "Ext"^i_(R_n)(M,R_n/frak(m)_n)_j != 0 \}) $
其值允许无穷大与负无穷；齐次理想 $I$ 的正则性指 $I$ 作为分次模的正则性。]

分次 Hilbert 合冲定理说明，下有界分次模的上述 Ext 在同调次数 $i>n$ 时消失；有限生成分次模下有界，故其正则性有限。有限维非零分次模的正则性等于其最高非零次数 $d$，且 $"Ext"^n_(R_n)(M,R_n/frak(m)_n)_(d+n)$ 非零。短正合列给出中间项正则性不超过两端的较大者。对非零真齐次理想，有 $"reg" I="reg"(R_n/I)+1$。沿令 $x_1=0$ 的分次满同态限制标量不改变正则性；若 $I'$ 是 $I$ 在 $R_n$ 中的像，则
$ "reg"(R_(n+1)/(I+(x_1)))="reg"(R_n/I') $
且当 $I'!=0$ 时，$"reg"(I+(x_1))="reg"I'$；若 $I'=0$，前一理想 $I+(x_1)$ 的正则性为 $1$。可逆线性坐标变换也保持商模的正则性。

次数为 $1$ 的齐次元 $ell$ 称为 $M$ 的拟正则元，如果 $op("Ann")_M(ell)=lr(\{x in M | ell x=0\})$ 在 $K$ 上有限维。对有限生成模，这等价于该零化子只有有限多个非零齐次分量。

#theorem[线性形式的正则性约化][设 $M$ 为有限生成的分次 $R_n$-模，$ell$ 为其拟正则的一次齐次元，则
$ "reg" M = max lr(\{ "reg"(M/(ell M)), "reg"(op("Ann")_M(ell)) \}) . $]

#proof[比较乘以 $ell$ 所给出的正合列及其 Ext 长正合列。拟正则性使零化子只贡献有限多个次数，两个方向所得的正则性界合并为所述等式。]

以下设 $k$ 为非平凡交换环，$V$ 为有限变量集，$S=k[x_v | v in V]$，并设 $I$ 为单项式理想。其最小首一单项式生成元集 $cal(G)(I)$ 是有限反链。Taylor 胞腔是 $cal(G)(I)$ 的有限子集 $sigma$，记 $m_sigma=op("lcm")(sigma)$。给定生成元的线性序后，余维一面的包含关系构成 Taylor 有向图，并由此确定带符号的关联数 $lr([sigma:tau])$。匹配 $A$ 由端点互不相交的弧组成；反转这些弧得到 Morse 有向图。若每条匹配弧两端的最小公倍式相同，则称匹配齐次；若反转后的图无环，则称其无环。未被匹配的胞腔称为临界胞腔。

记 $Delta_r=lr(\{sigma subset.eq cal(G)(I) | abs(sigma)=r\})$。Taylor 链复形的第 $r$ 项为
$ F_r=plus.o.big_(sigma in Delta_r) S(-op("deg")m_sigma) $
其微分由
$ partial e_sigma = sum_(sigma' in Delta_(r-1), sigma' subset.eq sigma) lr([sigma:sigma']) (m_sigma/m_(sigma')) e_(sigma') $
给出，并以空胞腔到 $S/I$ 的增广作终结。

#theorem[Taylor–Morse 解消][上述 Taylor 复形是 $S/I$ 的分次自由解消，投射维数不超过 $abs(cal(G)(I))$。对任意齐次无环匹配 $A$，以 $r$ 个元素的临界胞腔为基的自由复形
$ F_r^A=plus.o.big_(sigma in cal(C)_r^A) S(-op("deg")m_sigma) $
也是 $S/I$ 的分次自由解消，并与 Taylor 复形链同伦等价；其微分系数由 Morse 有向图中梯度路径的带符号和给出。两种复形在 $r>abs(cal(G)(I))$ 时均为零。]

#proof[Taylor 微分的平方为零来自单纯形菱形符号恒等式，而按多重次数构造的收缩同伦给出正合性。对匹配取匹配同伦 $V$ 及流 $Phi=1+partial V+V partial$；投影与稳定化包含满足一侧复合为恒等、另一侧为 $Phi^(2N)$，其中 $N$ 为全部 Taylor 胞腔数。无环性保证路径有限且流稳定，故二者为链同伦逆。]

在生成元线性序下，按降序前缀及整除阈值构造的 Lyubeznik 匹配是齐次无环匹配，其临界胞腔对取子集封闭，因而组成单纯复形。若 $m in sigma$ 且删去 $m$ 不改变 $m_sigma$，则称 $m$ 为桥。Barile–Macchia 算法逐层选取最小桥，在任意胞腔族上给出齐次无环匹配；将其用于 Lyubeznik 临界复形后，所得并集仍无环。按同一最小公倍式分片的无环匹配也可粘合。

#corollary[Morse 解消的极小性][设 $k$ 为域。Morse 解消极小，当且仅当临界基元之间每个微分矩阵元的常数项均为零；等价地，$S/I$ 的总 Betti 数在每个同调次数都等于相应的临界胞腔数。]

记第 $r$ 个 Morse 秩为 $m_r$，以 $partial_r^*$ 表示常数系数对偶映射，则 $beta_0+op("rank")(partial_1^*)=m_0$，而对 $r>=1$ 有
$ beta_r+op("rank")(partial_r^*)+op("rank")(partial_(r+1)^*)=m_r. $
相邻临界胞腔的最小公倍式互异，或没有梯度路径贡献非零常数系数时，解消必为极小；反之，等最小公倍式的一对相邻临界胞腔若给出非零常数梯度系数，则相邻两个总 Betti 数均严格小于相应的 Morse 秩。

例如，在 $bb(Q)[x_0,x_1,x_2]$ 中取 $I=(x_0x_1,x_1x_2,x_0x_2)$。该理想具有桥友好序，其 Barile–Macchia 匹配只有一个配对，所得 Morse 秩依次为 $1,3,2,0$，从而给出在三次同调次数消失的精确分次自由解消。
