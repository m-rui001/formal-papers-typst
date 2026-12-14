== Rényi 信道容量与信源编码

设 $X,Y$ 为有限字母表，$W$ 为离散信道，$W(y | x)$ 表条件转移概率，$cal(P)(X)$ 表输入分布集。对 $p in cal(P)(X)$，记 $I(p,W)$ 为以自然对数计的 Shannon 互信息，$C(W)=sup_(p in cal(P)(X)) I(p,W)$。下面把 Shannon 容量推广到 Rényi 阶。

#definition[Rényi 容量][对 $0 < alpha < infinity$ 且 $alpha != 1$，定义 Sibson 互信息 $ I_alpha(p,W) = frac(alpha, alpha - 1) log sum_(y in Y) lr((sum_(x in X) p(x) W(y | x)^alpha))^(1/alpha) $ 及 Rényi 信道容量 $R_alpha(W)=sup_(p in cal(P)(X)) I_alpha(p,W)$；端点阶 $alpha=0,1,infinity$ 由相应闭式或极限延拓。]

#theorem[极小极大与端点][记 $W_x$ 为由输入 $x$ 决定的输出分布。对 $0 < alpha < infinity$、$alpha != 1$，当输入字母表非空时，Rényi 容量满足 Csiszár 极小极大公式 $ R_alpha(W) = inf_(q in cal(P)(Y)) sup_(x in X) D_alpha(W_x || q), $ 其中 $D_alpha$ 为 Rényi 散度；容量达到时对应的 Sibson 倾斜输出唯一。其连续延拓在端点为 $R_1(W)=C(W)$，$ R_infinity(W)=log sum_(y in Y) max_(x in X) W(y | x), $ 以及 $ R_0(W)=log alpha^*(W)=log tau^*(W) = -log min_(p in cal(P)(X)) max_(y in Y) sum_(x in X : W(y | x)>0) p(x), $ 其中分数填充数 $alpha^*(W)$ 与分数横截数 $tau^*(W)$ 由相应线性规划定义，且二者相等。]

若 $w_("min")$ 是最小正转移概率，则对 $0<alpha<1$ 有 $ R_alpha(W) <= R_0(W) + frac(alpha, 1-alpha)(-log w_("min") + log abs(Y)), $ 故 $lim_(alpha arrow.b 0) R_alpha(W)=R_0(W)$；当 $alpha arrow.t infinity$ 时容量也趋于 $R_infinity(W)$。此外，Sibson 互信息与容量在独立平行乘积信道上可加，且 $n$ 重无记忆扩展的容量等于 $n R_alpha(W)$。

二进制前缀码若满足 $sum_(x in X) 2^(-L(x))=1$，称为完全前缀码，其中 $L(x)$ 是码字长度。对满支撑分布 $p$，Shannon–Fano–Elias 二进区间编码取 $L(x)=ceil(-log_2 p(x))+1$，它在每点满足 $L(x)< -log_2 p(x)+2$，并给出前缀码；在非平凡字母表上亦可唯一译码。称一个由过去上下文指定下一符号分布的映射为因果信源，其顺序交叉熵率为沿轨迹的条件对数损失平均。

#theorem[预测—压缩对偶][设对每个上下文 $u$，二元码 $c_u$ 为完全前缀码，则令下一符号条件分布为 $q(a | u)=2^(-L_u(a))$ 所得的因果信源，其比特顺序交叉熵率恰等于平均顺序码长。反过来，任意满支撑因果信源在任意给定正余量下，都可用长度 $n$ 轨迹上的单射前缀码使每符号平均码长任意接近其顺序交叉熵率。]

对遍历有限字母过程，Shannon–McMillan–Breiman 定理断言归一化负对数前缀概率几乎处处收敛到过程熵率。对满支撑有限记忆因果预测器，其经验顺序交叉熵亦几乎处处收敛，并满足 Cover–King 下界：不小于过程熵率；公平硬币上的均匀预测达到等号，而偏置预测严格大于熵率。

把 $\{0, 1, ..., T-1\}$ 分成连续非空区间的划分 $B$ 称为区间划分。记第 $i$ 箱的概率为 $w_i$、长度为 $n_i$，其 $D$ 进分箱比特代价为 $ sum_i frac(w_i log_D n_i - w_i log w_i, log D). $ 该代价总是不小于 Shannon 熵，而细分为单点箱时取等号。

#proposition[分箱冗余][对单调分布及整数 $k>=2$，存在不超过 $k$ 箱的区间划分，使分箱代价与熵之差为 $O((log_2 T)/(k-1))$；若分布由 $s$ 个互不相交区间上的单调分量组成且 $2s<k$，则存在划分使差为 $O((s log_2 T)/(k-2s))$。总冗余可按外层箱作精确混合条件分解，且在九点均匀分布上存在说明上述界阶为锐的例子。]

最后，由左正则不平衡二部扩展图的存在性，结合 Hall 婚配定理与多数票译码，可构造零误差稀疏向量压缩器；配合扩展图技术还可得到强局部编码。

#corollary[强局部信源编码][对任意有限非空字母表、无记忆信源 $p$ 及任意率 $R>H_2(p)$，存在常数查询局部性与分块码，使每符号错误概率和整块错误概率分别以 $2^(-c n)$ 的速度衰减，其中 $c>0$ 为常数。]
