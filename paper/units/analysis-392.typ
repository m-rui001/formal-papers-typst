== 凸域上的 Poincaré 不等式、Dirichlet 曲率空间与格点离散 Sobolev 理论

设 $E$ 为赋范空间，$mu$ 为其上的 Haar 测度，$V : E -> bb(R)$ 为势函数。

#definition[束缚势与加权 Sobolev 空间][称 $V$ 关于 $mu$ 是束缚的，若它强可测、几乎处处满足 $V >= a_0 > 0$，且 $integral_E V dif mu = infinity$。加权 Sobolev 空间 $H_V(E)$ 是 $W^(1,2)(E)$ 中使 $x mapsto V(x) u(x)^2$ 关于 $mu$ 可积的函数所成的子空间，其内积为
$ lr(chevron.l u, v chevron.r) = integral_E lr(chevron.l nabla u, nabla v chevron.r) dif mu + integral_E V u v dif mu. $]

空间 $H_V(E)$ 关于此内积完备，并连续嵌入 $W^(1,2)(E)$ 与 $L^2(E)$，光滑紧支测试函数都属于其中。若 $E$ 是 proper 空间，则连续、下有正界且沿余紧集趋于 $+infinity$ 的势都是束缚的，典型例子是 $V(x) = norm(x)^2 + a_0$。加权条件并非平凡：在 $bb(R)$ 上 $u(x) = exp(-x^2 slash 2)$ 属于 $W^(1,2)(bb(R))$，但对 $V(x) = exp(x^2) + 1$ 不属于 $H_V(bb(R))$。

下面转向凸域。设 $Omega subset bb(R)^d$ 为非空有界开凸集。

#theorem[Payne–Weinberger 不等式][若对所有 $x, y in Omega$ 有 $norm(x - y) <= D$，则对任意 $u in W^(1,2)(Omega)$，
$ integral_Omega (u(x) - bar(u))^2 dif x <= (D slash pi)^2 integral_Omega norm(nabla u(x))^2 dif x, quad bar(u) = frac(1, abs(Omega)) integral_Omega u dif x. $]

#proof[核心是一维情形：若 $w$ 是 $(a,b)$ 上正且有限的对数凹权，$g in C^1([a,b])$ 满足 $integral_a^b g w dif t = 0$，则 $integral_a^b g^2 w dif t <= ((b-a) slash pi)^2 integral_a^b (g'(t))^2 w dif t$。在凸域上，先用单位法向量落在某个坐标平面内的超平面把区域二分，使两半的投影面积相等且 $u - bar(u)$ 在每一半上积分为零；循环对所有坐标对作这样的分割，得到有限多个开凸胞腔，在每个胞腔上沿最宽方向应用一维不等式再求和。最后由内凸穷竭与稠密性过渡到 $W^(1,2)(Omega)$。]

一维不等式先对 $C^2$ 对数凹权 $w = exp compose phi$（$phi'' <= 0$）证明，再过渡到在 $(a,b)$ 上正且有限的一般对数凹权；高维情形的常数 $(D slash pi)^2$ 是最优的。

另一类结构来自区间上的曲率型 Sobolev 正则性。

#definition[齐次 Dirichlet 曲率空间][设 $a < b$。$W([a,b])$ 由 $[a,b]$ 上满足 $f(a) = f(b) = 0$ 的函数组成，其零延拓 $tilde(f)$ 满足：$tilde(f)$ 与它的一阶相对导数在 $[a,b]$ 上绝对连续，且二阶相对导数属于 $L^2([a,b])$。内积取
$ lr(chevron.l f, g chevron.r) = integral_a^b f''(t) g''(t) dif t. $]

相对导数在 $[a,b]$ 上满足微积分基本定理，并与通常导数几乎处处一致，故上述二阶导的写法不依赖于端点处的导数约定；$C^2$ 函数都满足这一正则性条件。

Green 二阶导核由 $K_(a,b)(y,z) = (a-y)(b-z) slash (b-a)$（当 $y <= z$）给出，并按对称性延拓；它在 $[a,b]^2$ 上连续、非正，且满足 $abs(K_(a,b)(y,z)) <= b - a$。

#theorem[Green 表示与二阶导等距][对任意 $f in W([a,b])$ 与 $y in [a,b]$，
$ f(y) = integral_a^b K_(a,b)(y,z) f''(z) dif z. $
映射 $f mapsto f''$ 是线性等距 $W([a,b]) arrow.l.r.double L^2([a,b])$，其逆把 $h in L^2([a,b])$ 送到 $y arrow.r.bar integral_a^b K_(a,b)(y,z) h(z) dif z$。因此 $W([a,b])$ 是再生核 Hilbert 空间，其再生核 $G_(a,b)(y,t)$ 是分片三次函数，对角线上 $G_(a,b)(y,y) = (y-a)^2 (b-y)^2 slash (3(b-a))$，并且逐点有 $abs(f(y)) <= (b-a)^(3 slash 2) norm(f)$。]

若 $w in L^1([a,b])$，则加权积分泛函 $I_w(f) = integral_a^b w(y) f(y) dif y$ 连续，其 Riesz 表示元由 $H_w(z) = integral_a^b K_(a,b)(y,z) w(y) dif y$ 经 Green 解算子给出；$H_w$ 在 $[a,b]$ 上连续且属于 $L^2([a,b])$。

最后考虑格点 $bb(Z)^N$。对 $1 <= p$，齐次离散 Sobolev 空间 $D^(1,p)(bb(Z)^N)$ 是有限支撑函数的前向差分在 $ell^p$ 中张成的闭子空间，其范数为 $norm(u) = lr((frac(1,2) sum_x sum_(y in N(x)) abs(u(y) - u(x))^p)^(1 slash p))$，其中 $N(x)$ 是 $x$ 的最近邻点集；当 $p > 1$ 时它自反。

#definition[离散 Schwarz 重排][取螺旋枚举 $sigma : bb(N) arrow.l.r.double bb(Z)$，其取值依次为 $0, 1, -1, 2, -2, dots$。称非负函数 $u$ 可重排，若对每个 $t > 0$ 超水平集 $lr(\{ x | u(x) > t \})$ 有限。对每个坐标 $i$，把 $u$ 限制在第 $i$ 条纤维上按螺旋秩作一维重排而保持其余坐标不变，再依次对 $i = 0, dots, N-1$ 复合，得到 $u^*$。]

重排保持每个正阈值超水平集的基数，因而对满足 $Phi(0) = 0$ 的 $Phi$ 有 $sum_x Phi(u^*(x)) = sum_x Phi(u(x))$；特别地它保持 $ell^q$ 范数与上确界，并与正部截断可交换。重排的不动点恰是沿每条坐标纤维按螺旋秩单调不增的函数；这类函数有盒型逐点衰减界，并在 $alpha > p > 0$ 时紧嵌入 $ell^alpha(bb(Z)^N)$。

#theorem[离散 Sobolev 嵌入与 Pólya–Szegő 不等式][设 $1 <= p < N$，$p^* = N p slash (N - p)$。则对有限支撑函数 $phi$，
$ norm(phi)_(ell^(p^*)) <= frac(p (N - 1), N - p) (2 N)^(-1 slash p) norm(nabla phi)_(ell^p), $
且 $D^(1,p)(bb(Z)^N)$ 连续嵌入 $ell^(p^*)(bb(Z)^N)$，进而嵌入 $ell^q(bb(Z)^N)$（$q >= p^*$）。若 $F$ 在 $[0, infinity)$ 上凸且单调、$F(0) = 0$，则对非负有限支撑函数 $u$，
$ sum_x sum_(y in N(x)) F(abs(u^*(y) - u^*(x))) <= sum_x sum_(y in N(x)) F(abs(u(y) - u(x))). $]

临界情形的最优常数 $S_p = inf norm(u)^p slash norm(u)_(ell^(p^*))^p$ 严格为正，并满足 $S_p norm(u)_(ell^(p^*))^p <= norm(u)^p$。Pólya–Szegő 不等式来自离散 Riesz 重排不等式，其核由 $(s,t) mapsto -F(abs(s-t))$ 的超模性给出。例如 $N = 1$、$F(s) = s^2$、$u = 1_(lr(\{0, 2\}))$ 时，$u^* = 1_(lr(\{0, 1\}))$，相邻点对上的能量和由 8 降为 4。
