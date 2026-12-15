== 次模优化中的相关间隙、次模比与贪心逼近

设 $E$ 为有限集，$f$ 为 $E$ 的有限子集上的实值函数，记 $Delta_f(i | S)=f(S union \{i\})-f(S)$ 与 $Delta_f(S | L)=f(L union S)-f(L)$。

#definition[集合分布与相关间隙][
对 $x in [0,1]^E$，记 $cal(D)(x)$ 为单点边际等于 $x$ 的随机子集分布全体，$cal(D)_("pw")(x)$ 为其中满足 $sum_(S: i,j in S) theta(S)=x_i x_j$（$i != j$）的两两独立分布全体。令 $theta_x$ 为独立乘积分布 $theta_x(S)=product_(i in S) x_i product_(i in E without S)(1-x_i)$，并定义
$ F_f(x) = sum_(S subset.eq E) theta_x(S) f(S), quad f^+(x) = op("sup")_(theta in cal(D)(x)) sum_(S subset.eq E) theta(S) f(S), quad f^("pw")(x) = op("sup")_(theta in cal(D)_("pw")(x)) sum_(S subset.eq E) theta(S) f(S). $
比值 $f^+(x) / F_f(x)$ 与 $f^+(x) / f^("pw")(x)$ 分别称为独立相关间隙和两两独立相关间隙。非负加权覆盖函数 $S mapsto sum_(u in union.big_(i in S) C_i) w(u)$ 是多拟阵函数的重要实例。
]

#definition[次模比、曲率与弱次模常数][
对 $L subset.eq U$、$S inter L = emptyset$、$abs(S) <= k$ 且 $Delta_f(S | L) != 0$，定义
$ gamma_(U,k)(f) = op("min")_(L,S) frac(sum_(i in S) Delta_f(i | L), Delta_f(S | L)), $
空族时取 $1$；交换分子分母得到超模比 $eta_(U,k)(f)$。总曲率与 $k$ 限制曲率为
$ kappa_f = 1 - op("min")_(e in E, f(\{e\}) > 0) frac(Delta_f(e | E without \{e\}), f(\{e\})), quad kappa_k(f) = 1 - op("min")_(abs(A) < k, e in.not A, f(\{e\}) > 0) frac(Delta_f(e | A), f(\{e\})), $
无活动项时后者取 $0$。又令
$ c_U = op("sup")_(X subset.eq Y subset.eq U, i in.not Y, Delta_f(i | X) > 0) frac(Delta_f(i | Y), Delta_f(i | X)) $
为弱次模常数，其倒数给出与 $gamma$ 同型的压缩参数。
]

#theorem[相关间隙与均匀拟阵界][
设 $f$ 非负、单调且次模，$x in [0,1]^E$。当 $abs(E) <= 3$ 时，
$ f^+(x) <= 4/3 f^("pw")(x); $
一维界为 $1$，二维常数 $4/3$ 是尖锐的。对秩 $d<r$ 的均匀拟阵，置
$ c_(d,r) = 1 - binom(r, d) (d/r)^d (1-d/r)^(r+1-d), quad gamma_d = 1 - e^(-d) d^d / d!. $
则 $0 < gamma_d <= c_(d,r)$，$c_(d,r)$ 随 $r$ 增大不增且趋于 $gamma_d$；并有
$ gamma_d^(-1) = 1 + (2 pi d)^(-1/2) + O(d^(-1)). $
该拟阵秩函数的多线性延拓对任意边际向量 $q$ 满足
$ F_(d,r)(q) >= c_(d,r) op("min")(d, sum_i q_i). $
]
#proof[
将二元、三元两两独立分布写成有限维线性规划，二维由二变量不等式 $op("min")(1,u+v) <= 4/3 (u+v-u v)$ 得到，三维在八个单调次模生成元上分片验证。均匀拟阵部分先以边际平均化操作降低延拓值，再化为中心概率的截断二项期望，最后代入 $p=d/r$ 并用 Stirling 公式。
]

#theorem[受控贪心逼近][
设 $f$ 单调且 $f(emptyset)=0$。对所有 $U$ 与 $k >= 1$，条件 $1 <= gamma_(U,k)(f)$ 等价于 $f$ 次模。若参数 $gamma in [0,1]$ 满足 $gamma Delta_f(S | L) <= sum_(i in S) Delta_f(i | L)$，则 $p$ 步候选池贪心所得 $S_G$ 对任意 $abs(T) <= p$ 有
$ f(S_G) >= (1 - (1 - gamma/p)^p) f(T) >= (1 - op("exp")(-gamma)) f(T). $
曲率为 $kappa in (0,1]$ 时，相应因子可加强为 $(1 - (1-kappa/p)^p)/kappa$ 与 $(1 - op("exp")(-kappa))/kappa$，$kappa=0$ 时取 $1$；弱次模常数 $c$ 则取 $gamma=1/c$。分批贪心、受限族贪心、加性弱次模与两阶段抗删除估计均有同型保证；次模特例给出基数约束的 $1-e^(-1)$、划分拟阵的 $1/2$、加权集覆盖的对数界，以及背包的 $1-e^(-1)$ 与 $(1-e^(-1))/2$ 下界。
]
#proof[
把最优集尚未选元素的边际和与每一步贪心增益比较，并对剩余最优值归纳，得到精确余量递推；曲率情形再用 $Delta_f(i | S) >= (1-kappa) Delta_f(i | emptyset)$ 控制每一步的损失。
]

#proposition[对偶、舍入与连续松弛][
对所有 $f$ 与 $x in [0,1]^E$，强线性规划对偶给出
$ f^+(x) = op("min")_(lambda_0,lambda_1) lr( lambda_0 + sum_i lambda_1(i) x_i ), $
其中下确界取遍满足 $f(S) <= lambda_0 + sum_(i in S) lambda_1(i)$ 的仿射模上包络；类似地，
$ f^("pw")(x) = op("min")_(lambda_0,lambda_1,lambda_2) lr( lambda_0 + sum_i lambda_1(i) x_i + sum_(i<j) lambda_2(i,j) x_i x_j ), $
其中包络在全部 $S subset.eq E$ 上逐点控制 $f$。任意拟阵基多面体中的点经确定性逐对舍入得到一个基且不降低多重线性延拓；独立集多面体先作坐标提升再舍入，基数限制下分别得到至多 $r$ 与恰为 $r$ 的舍入集。从 $0$ 出发、总速度不超过 $1$ 的分段可微连续贪心轨迹 $y$ 满足 $F_f(y(1)) >= (1-e^(-1)) f(T)$，其中 $T$ 为任意可行目标集。
]
#proof[
对偶式由模函数与二次函数的期望恒等式及有限线性规划强对偶直接得到。逐对舍入每一步保持多面体并增大紧致子空间维数，故有限步终止。连续贪心则由分段积分和次模性得到轨迹的单调增长估计。
]

#example[二维尖锐例][
取 $E=\{0,1\}$，$f(S)=cases(1 & S != emptyset, 0 & S = emptyset)$，并取 $x=(1/2,1/2)$。此时 $F_f(x)=3/4$，$f^("pw")(x)=3/4$，而 $f^+(x)=1$，所以两个相关间隙都等于 $4/3$，说明二维常数不能降低。另一方面，二次基数函数 $S mapsto abs(S)^2$ 在二元集上满足 $gamma_(emptyset,2)(f)=1/2$，显示单调而非次模情形确实会出现严格小于 $1$ 的次模比。
]
