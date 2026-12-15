== 黎曼曲率比较、调和曲率与霍奇分解

设 $(M,g)$ 为无边界光滑黎曼流形。在指数映射定义的正规球 $B(p,r)$ 上记
$ r_p(q) = op("dist")(p,q), quad v = op("log")_p q, quad u = frac(v, norm(v)), $
并沿径向测地线 $gamma(t) = op("exp")_p(t u)$ 考察径向截面曲率 $K(u,gamma'(t))$。

#theorem[黑塞比较定理][
若 $K(u,gamma'(t)) <= b$，则距离函数 $r_p$ 及由 $phi.alt_b(r_p)$ 在球心光滑延拓所得的径向势 $Phi_b$ 的黑塞形式受模型函数 $C_b(r_p)$ 的上界控制；若 $K(u,gamma'(t)) >= kappa$，则受 $C_kappa(r_p)$ 的下界控制。对 $frac(1,2) r_p^2$ 的比较在包含球心 $p$ 的整个正规球上成立。
]

#proof[
沿径向测地线比较正交 Jacobi 场，再把其长度与导数代入距离函数黑塞形式的迹公式，并在球心取光滑极限即可。同一估计还给出 Günther 面积密度单调性与球体积比较。
]

当曲率非正、流形完备且单连通时，指数映射为双射，任意两点由唯一极小测地线相连，对数映射非扩张，距离平方沿测地线凸；此即 Hadamard 流形。

对曲线 $gamma:[a,b]-> M$ 上的向量场 $V,W$，定义测地指数形式
$ I_{a,b}^gamma(V,W) = integral_a^b lr(( chevron.l D_t V, D_t W chevron.r - chevron.l R(V,gamma')gamma', W chevron.r )) dif t . $
分部积分把它化为边界项减去 $integral_a^b chevron.l D_t^2 V + R(V,gamma')gamma', W chevron.r dif t$，故端点为零的 $W$ 消去边界项后，$C^2$ 场 $V$ 是 Jacobi 场当且仅当它与所有这些 $W$ 指数形式正交；等价地，$V$ 是固定端点变分下二次指数形式的临界点。平面给出正变分，而长度超过 $pi$ 的球面大圆给出负变分。

若 $f:M-> F$ 是到实内积空间的光滑等距浸入，将 $d f$ 作切向与法向分解得到第二基本形式 $op("II")$ 及其迹 $H$，即平均曲率向量；等距性使 $op("II")$ 对称并取法空间值。

#theorem[等距浸入的高斯方程][
对任意切向量 $u,v,w,z$，有
$ op("Rm")(u,v,w,z) = chevron.l op("II")(u,z), op("II")(v,w) chevron.r - chevron.l op("II")(u,w), op("II")(v,z) chevron.r . $
取任意正交标架 $b_1,...,b_n$，还得到
$ op("Ric")(u,v) = chevron.l H, op("II")(u,v) chevron.r - sum_k chevron.l op("II")(u,b_k), op("II")(v,b_k) chevron.r, $
$ op("Scal") = norm(H)^2 - sum_(j,k) norm(op("II")(b_j,b_k))^2 . $
]

#proof[
将 $D_X d f(Y)$ 分解为 $d f(nabla_X Y)+op("II")(X,Y)$，代入曲率张量后法向导数相消，即得第一式；按正交标架取迹便得到 Ricci 与标量曲率公式。
]

于是等距浸入不增加长度且 $dim M <= dim N$；非空紧致无边正维流形不能等距浸入同维欧氏空间。圆球与坐标包含给出基本例子，缩放紧致嵌入可成为任意小球内的严格短嵌入。正交投影嵌入诱导有限格拉斯曼流形的标准度量，秩一情形等距于实射影空间；圆周、平坦二维环面与伪球面给出典型例。

若 $delta op("Rm") = 0$，称 $(M,g)$ 具有调和曲率；缩并第二 Bianchi 恒等式表明这等价于 $op("Ric")$ 为 Codazzi 张量，即
$ nabla_X op("Ric")(Y,Z) = nabla_Y op("Ric")(X,Z). $
此条件对局部等距不变，对黎曼直积有逐因子充要性，并在连通流形上推出标量曲率常值。Ricci 平行推出调和曲率，局部对称推出 Ricci 平行；齐性流形上调和曲率是否推出 Ricci 平行仍为公开问题，局部对称空间、欧氏空间与圆球满足之。Heisenberg 群齐性但不 Ricci 平行且无调和曲率，说明该假设不可去。

记权重为 $e^{-h} dif V_g$ 的加权拉普拉斯 $Delta_h u = Delta_g u - chevron.l nabla h, nabla u chevron.r$，并记黑塞形式的 Hilbert–Schmidt 范数为 $|op("Hess")u|_("HS")$。局部 $C^3$ 加权 Bochner 公式把 $frac(1,2)Delta_h norm(nabla u)^2$ 表为 $norm(op("Hess")u)_("HS")^2$、$chevron.l nabla u, nabla Delta_h u chevron.r$ 与加权 Ricci 项之和；乘以紧支测试函数并分部积分，即得加权 Bochner 积分恒等式。若 $Delta_h u = norm(nabla u)^2 - Q$，相应项可进一步合并。证明用到黑塞形式的 Hilbert–Schmidt 结构不等式，其在二维取等。

设 $(M,g,o)$ 为紧致、Hausdorff、无边定向黎曼流形，$m=k+l$。记 $Omega^k(M)$ 为光滑 $k$-形式空间，$Delta = d d^* + d^* d$，$cal(H)^k(M) = op("ker") Delta$，$B^k(M) = op("im") d$，$B_*^k(M) = op("im") d^*$。

#theorem[霍奇分解与格林算子][
每个 $k$-形式唯一分解为 $eta = alpha + beta + gamma$，其中 $alpha in cal(H)^k(M)$，$beta in B^k(M)$，$gamma in B_*^k(M)$，且三项在 $L^2$ 内积下两两正交；$cal(H)^k(M)$ 有限维，调和形式到 de Rham 上同调 $H^k_("dR")(M)$ 为线性同构。由霍奇星诱导的配对给出庞加莱对偶 $b_k(M) = b_l(M)$。此外，$Omega^k(M)$ 是 $op("ker") Delta$ 与 $op("im") Delta$ 的直和，且存在唯一格林算子 $G$，它在调和形式上为零并满足
$ Delta(G alpha) + H alpha = alpha, $
其中 $H$ 为调和投影；$G$ 自伴、非负，且与霍奇星及外微分交换。
]

#proof[
在 $L^2$ 闭形式中，外微分的伴随是余微分，调和形式恰为闭且余闭者。椭圆正则性与包含映射的紧性使 $Delta$ 在正交补上具有闭值域和紧预解式，Fredholm 二择一遂给出直和分解与有限维核。将非调和部分用 $Delta$ 的逆定义 $G$，即得存在唯一性及其对称性。
]

紧致性不可省略：非紧 $bb(R)$ 上，调和形式未必闭且可与恰当形式相交；在 $bb(R)^2$ 上调和 $0$-形式空间无限维。作为正例，$S^n$ 仅在 $0,n$ 次有非零调和形式，而 $S^1$ 的一次调和形式空间为一维。
