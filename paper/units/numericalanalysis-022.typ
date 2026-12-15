== 有限元逼近的稳定性、误差估计与自适应标记

设 $V$ 为实 Hilbert 空间，$B$ 为 $V$ 上的连续双线性形式。先考察强制情形下的 Galerkin 逼近。

#definition[Galerkin 投影][
设 $W subset.eq V$ 为完备线性子空间，且存在 $alpha > 0$ 使 $B(v,v) >= alpha norm(v)^2$。对 $ell in V^*$，离散 Galerkin 解 $u_W in W$ 由
$ B(u_W, w) = ell(w), quad forall w in W $
唯一确定；对 $v in V$，投影 $P_W v in W$ 由 $B(P_W v,w)=B(v,w)$ 定义。若 $B$ 对称，则 $u_W$ 是能量
$ J(v) = frac(1,2) B(v,v) - ell(v) $
在 $W$ 上的唯一极小点，且 $J(w)-J(u_W)=frac(1,2) B(w-u_W,w-u_W)$。
]

#theorem[Céa 准最优性与对偶误差][
记 $M = norm(B)$。对所有 $w in W$ 有
$ norm(v-P_W v) <= frac(M, alpha) norm(v-w). $
若 $B$ 对称，常数可改进为 $sqrt(M/alpha)$。进一步，设 $iota: V -> H$ 为连续嵌入，$psi$ 为对偶问题的解，$sigma_W$ 为相应逼近距离，则
$ norm(iota(v-P_W v)) <= M sigma_W norm(v-P_W v) <= frac(M^2, alpha) sigma_W norm(v-w). $
对称情形中，相应常数分别改为 $M sqrt(M/alpha)$ 与 $M sigma_W sqrt(M/alpha)$。
]

对未必强制的有界半双线性形式 $A$，若存在 $gamma>0$ 使 $gamma norm(u) <= norm(A u)$ 对所有 $u$ 成立，称其满足试验下确界条件；若 $A u v=0$ 对所有 $u$ 蕴含 $v=0$，称其伴随非退化。由此得到非对称与鞍点问题的基本稳定性。

#theorem[Babuška–Céa 与 Schatz 吸收][
在实或复 Hilbert 空间上，试验下确界条件与伴随非退化性保证 $A$ 的 Riesz 算子是连续线性同构，故 $A u = phi$ 对每个连续共轭线性泛函 $phi$ 有唯一解。对有限维子空间 $W$，离散下确界稳定蕴含离散解唯一；若 $u_h in W$ 满足 $A(u-u_h)w_h=0$，则
$ norm(u-u_h) <= (1 + frac(M, gamma)) op("inf")_(w_h in W) norm(u-w_h), $
且非平凡空间中常数 $1+M/gamma$ 可改进为 $M/gamma$。若 $A$ 满足 Gårding 不等式
$ C_0 norm(w)^2 <= op("Re") A(w,w) + beta norm(J w)^2, $
并在 $W$ 上可吸收 $beta norm(J w)^2 <= theta C_0 norm(w)^2$（$theta<1$），则相应误差以 $frac(M,(1-theta)C_0)$ 乘逼近距离为上界。
]

逼近阶本身由多项式再生与 Bramble–Hilbert 引理给出。设线性映射 $iota,T$ 在某个多项式子空间 $P$ 上相等，且分别在范数意义下有界，常数记为 $C_iota,C_T$，则对 $p in P$，
$ norm(iota v - T v) <= (C_iota+C_T) norm(v-p), $
从而得到用商距离或导数表示的逼近估计。一维情形可具体写为如下结论。

#theorem[Bramble–Hilbert 与一维线性插值][
设 $[a,b]$ 上的分片线性插值为 $I u$，$u in C^2$，记 $h=b-a$。则局部误差满足
$ integral_a^b ((I u)'(x)-u'(x))^2 dif x <= h^2 integral_a^b (u''(x))^2 dif x, $
$ integral_a^b (I u(x)-u(x))^2 dif x <= h^4 integral_a^b (u''(x))^2 dif x. $
以步长 $h_N=(b-a)/N$ 均分区间并作分片线性插值，单元求和后仍给出 $O(h_N^2)$ 的 $H^1$ 平方估计；当 $u(a)=u(b)=0$ 时，整体 $L^2$ 误差平方不超过 $h_N^4 integral_a^b (u'')^2 dif x$。高维单纯形上的相应结论由 Bos 唯一可解性保证。
]

#theorem[阈值标记、Dörfler 判据与误差抵消][
设有限网格 $T$ 上指标 $eta_K in bb(R)$，$eta_"max"(T)=op("max")_(K in T) eta_K$（空集时为 $0$）。全局阈值标记取
$ M_gamma = lr(\{ K in T | gamma eta_"max"(T) < eta_K \}). $
在非负指标且 $0<=gamma<1$ 时，$M_gamma$ 是 Dörfler 意义下的块标记，可取代参数 $1/(1+(abs(T)-1)gamma^2)$，特别可取 $1/abs(T)$；对每个 $theta<=1$，极小基数的 Dörfler 标记子集存在。又若误差项 $e_K$ 同时含正负项，则
$ abs(sum_(K in T) e_K) + 2 op("min")(e^+, -e^-) <= sum_(K in T) abs(e_K), $
其中 $e^+,e^-$ 分别为正、负项中的代表；等号成立当且仅当所有 $e_K$ 同号。因此阈值标记既要控制总量，也应避免全局最大值造成子区域饥饿。
]

最后讨论离散极值原理。若有限方阵 $A$ 可逆且 $A^(-1)$ 逐项非负，则称 $A$ 为单调矩阵。此时 $A y=F$ 与 $F<=0$ 推出 $y<=0$；若基函数 $phi_i>=0$，便有
$ op("sup")_(x in s) sum_i y_i phi_i(x) <= 0. $
非奇异 M 矩阵恰为 Z 矩阵与单调矩阵的交，Stieltjes 矩阵必为单调矩阵，因而上述原理成立。

#theorem[离散极值原理与 Strang–Fix 条件][
实方阵中，非奇异 M 矩阵与单调 Z 矩阵等价；对称正定的 Z 矩阵及 Stieltjes 矩阵均满足上段所述比较原理。对三角形相邻角 $alpha,beta in (0,pi)$，余切恒等式给出
$ op("cot") alpha + op("cot") beta = frac(op("sin")(alpha+beta), op("sin") alpha op("sin") beta), $
故 $-(1/2)(op("cot") alpha+op("cot") beta)<=0$ 当且仅当 $alpha+beta<=pi$；这正是保证二维刚度矩阵非对角元非正的 Strang–Fix 判据。该条件允许个别钝角，但要求相邻角之和不超过平角。
]

这些工具也适用于自适应加密：三维四面体红绿加密每步改变节点数满足 $3 abs(V_"changed") <= 2 abs(E_"mid")$，累计平滑节点数不超过 $(5 abs(V_J)-2 abs(V_0))/3$；而 Oswald 节点平均在形状正则网格上给出协调的 $L^2$ 与 $H^1$ 误差估计。
