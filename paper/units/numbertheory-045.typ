== $theta$-展开、唯一基展开、数墙与射影 Hilbert 函数

设 $theta>0$。广义 Gauss 映射 $T_theta$ 在 $(0,theta]$ 上由 $T_theta(x)=1/x-theta floor(1/(theta x))$ 给出，在其外取 $0$；它保持 $[0,theta]$ 不变。对 $x in (0,theta]$，第 $n$ 个 $theta$-数字为 $d_n(x)=floor(1/(theta T_theta^(n-1) x))$，迭代落入 $0$ 后展开即终止。本节主要关心 $theta^2=1/m$（$m$ 为正整数）的情形：此时 $[0,theta]$ 中各点的数字至少为 $m$。

给定从 $1$ 开始编号的数字序列 $a$，令 $P_0=0$、$P_1=1$、$P_(n+2)=a_(n+2) theta P_(n+1)+P_n$，并以同一递推定义 $Q_n$。$n$ 阶柱集 $C_n(a)=lr(\{ x in [0,theta] | d_i(x)=a_i, 1<=i<=n \})$ 由 Möbius 映射 $psi_n(y)=frac(P_n+y P_(n-1), Q_n+y Q_(n-1))$ 的像描述，后者满足移位 $psi_(n+1)(y)=psi_n((a_(n+1) theta+y)^(-1))$。

#lemma[连续分式恒等式与柱集长度][
设 $theta>0$，$a_1,dots,a_n>=1$。则
$ P_n Q_(n-1)-P_(n-1)Q_n=(-1)^(n+1), quad Q_n>0. $
若 $theta^2=1/m$ 且 $a_i>=m$，则 $Q_(n-1)<=theta Q_n$ 且 $Q_n>=(m+1)^((n-1)/2)$；此时 $C_n(a)$ 的直径与 $Q_n^(-2)$ 同阶，删去第 $k$ 个数字后所得的 $Q_(n-1)$ 与原来的 $Q_n$ 之比夹在 $(a_k+m)theta/2$ 与 $(a_k+m)theta$ 之间。
]
#proof[行列式恒等式来自对步矩阵乘积取行列式；指数下界由相邻界迭代得到，柱集长度则由 $psi_n$ 的精确距离公式给出。]

编码 $w |-> lim_(n->infinity) psi_n(theta;w;0)$ 的值属于所有柱集且数字恰为 $w$，而 $[0,theta]$ 中每个非终止展开的点都由自身的数字序列这样重构。$[0,theta]$ 上密度为 $frac(1,log(1+theta^2)) frac(theta,1+theta x)$ 的概率测度 $gamma_theta$ 是 $T_theta$ 的不变测度；当 $theta^2=1/m$ 时，线性伸缩把 $m$-连分数的 Gauss 映射及其不变测度送到 $T_theta$ 与 $gamma_theta$，故该系统强混合。

#theorem[Jarník 型 Hausdorff 维数界][
设 $0<theta<1$，$theta^2=1/m$，$M>2m+1$，并令
$ X_M=lr(\{ x in [0,theta] | forall n>=1, m<=d_n(x)<=M \}). $
则
$ 1-frac(2(m+1),(M+1)log(m+1)) <= dim_H X_M <= 1-frac(m,(M+2)log(2M(M+1)/m)). $
特别地，$[0,theta]$ 中数字有界且都至少为 $m$ 的无理数全体的 Hausdorff 维数为 $1$。
]
#proof[上界由柱集直径的 $Q_n^(-2)$ 上界与 $Q_n$ 的指数下界经覆盖计数得到；下界用删去一个数字的敏感度界控制质量，构造 Cantor 子集。]

现在转向非整数基展开。固定字母表 $lr(\{0,1,dots,M\})$，对 $q>1$ 令 $pi_q(d)=sum_(n>=0) d_n q^(-(n+1))$；当 $1<q<=M+1$ 时它是到 $[0,M/(q-1)]$ 的满射。恰有一个 $q$-展开的实数构成唯一展开集 $U_(M,q)$；若 $1$ 恰有一个 $q$-展开，则称 $q$ 为唯一基，记 $q in cal(U)(M)$。贪心展开 $beta(q)$ 与修正的拟贪心展开 $alpha(q)$ 由字典序刻画：$alpha$ 无限，且每当 $alpha_n<M$ 时 $sigma^(n+1)alpha$ 字典序不超过 $alpha$，$beta$ 则要求严格小于。Parry 定理断言 $q |-> alpha(q)$ 是 $[1,M+1]$ 到拟贪心序列的严格递增双射，且 $alpha$ 在 $(1,M+1]$ 上左连续。

对有限字 $c$，以 $c^(+)$ 表示末位加一、$overline(c)$ 表示逐位反射 $d |-> M-d$，定义广义 Thue–Morse 代换 $g(c)=c^(+) overline(c^(+))$ 与极限序列 $Theta(t)=lim_(n->infinity) g^n(t)$。非空字 $t$ 称为可容许块，若 $overline(t^(+))$ 字典序小于 $t^(+)$ 且各真前缀满足相应的移位不等式。Komornik–Loreti 常数 $q'(M)$ 是 $cal(U)(M)$ 中最小的基，其拟贪心展开是某个可容许块的 $Theta(t)$。

#theorem[唯一基集合的闭包与连通分支][
设 $M>=1$。称 $q in (1,M+1]$ 为移位有界的，若 $q=M+1$，或对每个 $n>=1$，$overline(alpha(q))$ 字典序严格小于 $sigma^n alpha(q)$，而后者又严格小于 $alpha(q)$。则 $cal(U)(M)$ 的闭包恰为移位有界基的集合，并且
$ (1,M+1] without overline(cal(U)(M)) = (1,q'(M)) union.big_(t) (q_0(t),q_0^*(t)), $
其中 $t$ 遍历分量块，$q_0(t)$ 是使 $alpha(q)=t^infinity$ 的基，$q_0^*(t)$ 是使 $alpha(q)=Theta(t)$ 的唯一基。闭包没有内点。
]
#proof[由 $alpha$ 的左连续性与字典序刻画，移位有界基的集合是闭的且唯一基在其中稠密；分支端点由 $alpha$ 的严格单调性与 $Theta(t)$ 的移位不等式确定。]

#theorem[Komornik–Loreti 常数以下的零维数][
设 $1<r<M+1$，$1<rho$，$S$ 是基 $r$ 的符号唯一码集的子集。则
$ dim_H pi_rho(S) <= frac(log(M+1),log rho) dim_H pi_(M+1)(S). $
特别地，基 $M+1$ 下 $q'(M)$ 的符号唯一码集的投影的 Hausdorff 维数为 $0$，对每个 $1<r<q'(M)$，唯一展开集 $U_(M,r)$ 的 Hausdorff 维数也为 $0$。
]
#proof[比较界由 $pi_rho$ 与 $pi_(M+1)$ 在码集上的双 Lipschitz 型估计给出；零维数来自广义 Thue–Morse 级联结构，它在逐位反射与有限前缀移位下保持不变。]

数墙是另一类行列式结构。设 $R$ 为交换环，$S:bb(Z) -> R$ 为双向无穷序列；$(m+1)$ 阶 Toeplitz 方阵的 $(i,j)$ 元为 $S(n+j-i)$，数墙的 $(m,n)$ 元 $W(m,n)$ 是它的行列式，其中 $m=-1$ 时取 $1$、$m<=-2$ 时取 $0$。Desnanot–Jacobi 凝聚给出第一框约束
$ W(m,n)W(m-2,n)=W(m-1,n-1)W(m-1,n+1)-W(m-1,n)^2. $

#theorem[方窗定理与内框比][
设 $K$ 为域。一个 $l times l$ 的零方块称为窗，若其内框各元均非零。则含公共格的两个窗必相同，因而不同窗的内部不交；若零方块的边长有界，则充分靠右的每个零元都属于唯一窗。对每个窗，内框的四条边都是等比数列，公比由相邻内框元之比显式给出；对 $k<=l+1$ 有 $D_k=(-1)^(l k) B_k C_k / A_k$，外框各元则由这些公比唯一确定。
]
#proof[在最上方零点处取唯一的首一消去递推，其偏差在左右两侧不恒为零便给出窗的边长；伴随移位律给出内框的等比性，其余等式由同一递推逐格推出。]

沿对角线对齐的半墙就是 Hankel 行列式；Lunnon 判别准则用奇偶相消、菱形恒等式以及内外框关系四条公理刻画这类半墙。

最后考虑射影一侧。设 $K$ 为域，$I$ 是 $K[X_0,dots,X_(M-1)]$ 中的齐次理想，其 Hilbert 函数为 $H_I(t)=dim_K (S/I)_t$。若存在 $m,delta>=1$ 使 $m! H_I(t)/t^m -> delta$，则称 $I$ 的渐近 Hilbert 维数为 $m$、射影度为 $delta$；二者唯一。$bb(P)^(M-1)$ 的维数为 $M-1$、度为 $1$，$e$ 次超曲面的维数为 $M-2$、度为 $e$。

#proposition[Veronese 嵌入下的 Hilbert 函数][
设 $d>=1$，$I$ 为齐次理想。$d$ 次 Veronese 同态把 $K[Y_k]$ 送入 $K[X_0,dots,X_(M-1)]$，并把 $t$ 次齐次多项式满射地送到 $d t$ 次齐次多项式。设 $I^((d))$ 为 $I$ 沿该同态的原像理想，则它是齐次理想，
$ H_(I^((d)))(t)=H_I(d t), $
从而若 $I$ 的渐近维数与度为 $(m,delta)$，则 $I^((d))$ 的渐近维数与度为 $(m,d^m delta)$。拉回理想则保持 Hilbert 函数与素性。
]
#proof[Veronese 同态把 $d t$ 次齐次分量逐块分解为 $t$ 次 Veronese 单项式的多项式，故两个商在 $t$ 次分量上同构；度的缩放由把 $t$ 换成 $d t$ 直接得到。]

射影点的绝对乘性 Weil 高度 $H(p)=H_K(p)^(1/[K:bb(Q)])$ 至少为 $1$，在 $d$ 次 Veronese 嵌入下恰按 $d$ 次幂缩放，并在数域上满足 Northcott 有限性。
