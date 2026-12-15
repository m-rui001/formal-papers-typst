== Pisot 替换的物理带与整块质量

设 $sigma$ 为有限字母表上的替换，$M_sigma$ 为其关联矩阵。若存在 $n>0$ 使 $M_sigma^n$ 的所有元素严格为正，则称 $sigma$ 本质。记 $chi_sigma$ 为 $M_sigma$ 的特征多项式。若 $chi_sigma$ 在 $bb(Q)$ 上不可约，有一个实根 $beta>1$，且其余根的模严格小于 $1$ 且不为零，则称 $sigma$ 满足 Pisot 条件；该条件与通常关于共轭根模长的假设等价。其合法双边词组成合法双边子移位 $X_sigma$；取 $M_sigma$ 的一个正左 Perron 向量作为字母块长，可在 $X_sigma$ 上构造几何悬挂流。

#definition[物理带][
设字母长度 $ell_i$ 非负，$h(u)$ 表示位置 $u$ 的物理高度，链的 Laurent 系数记为 $c_(i u)$。称有符号链 $P$ 位于由 $a,b$ 确定的物理带内，如果对每个字母 $i$ 及每个满足 $c_(i u)!=0$ 的位置 $u$，均有
$ a <= h(u) and h(u)+ell_i <= b. $
]

这一整块支撑界由替换词中的前缀出现推出，并对任意有符号链成立。

#definition[物理块与整块质量][
给定位置 $u$ 与字母 $i$，其物理块是左开右闭区间
$ I_ell(u,i) = \{ t in bb(R) | h(u) < t <= h(u)+ell_i \}. $
对有符号链 $C$，先按实际位置与字母合并 Laurent 系数 $c_(i u)$，再定义
$ m_C(t) = sum_i sum_(u in "supp" C_i) abs(c_(i u)) chi_(I_ell(u,i))(t). $
它把每个系数的绝对值均匀铺满对应的整个物理块。
]

#theorem[整块质量积分][
对任意有符号链 $C$ 与非负字母长度 $ell_i$，
$ integral_(-infinity)^infinity m_C(t) dif t = sum_i sum_(u in "supp" C_i) abs(c_(i u)) ell_i. $
]
#proof[关键是把对物理点的求和换回对整块的求和。每个指示函数的积分等于其物理块长度 $ell_i$，而链的支集有限，故可逐项积分并交换求和次序，即得长度加权系数范数。]

在合法双边子移位上，对任意整数 $k$，映射 $x arrow.r "shift"^k x$ 是同胚，其逆为 $x arrow.r "shift"^(-k) x$；这由移位复合满足 $"shift"^(a+b)$ 及柱集拓扑直接得到。

#proposition[Pisot 替换目标命题][
设 $sigma$ 为本质 Pisot 替换。则其合法双边子移位 $X_sigma$ 连同按正左 Perron 向量块长构造的几何悬挂流，具有纯离散谱。该命题的证明仍需建立定位整块的几何与均匀占据之间的定量联系。
]

#definition[返回时间集][
对流 $phi$、集合 $B$、$T>0$ 和初点 $y$，定义访问 $B$ 的返回时间集
$ R_(T,B)(y) = \{ t in bb(R) | 0 < t <= T and phi_t y in B \}. $
]

#proposition[均匀占据到整块质量][
若每个定位整块都被轨道以一致的正比例访问，即支配假设成立，则沿轨道的均匀占据估计可推出候选 Pisot 论证所需的小循环质量界。该支配假设需先由替换包的几何加以证明，才能从本命题得到实际链上的小循环质量界。
]
