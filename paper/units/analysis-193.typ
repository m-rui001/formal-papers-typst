== 线性正则变换与利普希茨延拓

设 $A = mat(delim: "(", a, b; c, d) in "SL"(2, bb(R))$。三个基本因子是下三角剪切 $Q(kappa) = mat(delim: "(", 1, 0; kappa, 1)$、正对角伸缩 $S(s) = mat(delim: "(", s, 0; 0, s^(-1))$（$s > 0$）与平面旋转 $R(theta)$。剪切构成单参数子群，$Q(kappa_1 + kappa_2) = Q(kappa_1) Q(kappa_2)$，$Q(kappa)^(-1) = Q(-kappa)$；$S(s)$ 是参数为 $2 op("log") s$ 的双曲膨胀；转角为 $pi/2$ 的旋转是傅里叶矩阵，其平方为 $-1$。由第一行可读出规范参数 $s = sqrt(a^2 + b^2)$、$eta = op("log") s$、$kappa = (a c + b d)/(a^2 + b^2)$ 与 $theta = op("arg")(a + i b) in (-pi, pi]$。

#theorem[剪切–伸缩–旋转分解][
每个 $A in "SL"(2, bb(R))$ 可写成 $A = Q(kappa) S(s) R(theta)$，参数由上述公式给出；当两个转角都取在 $(-pi, pi]$ 内时，这样的三元组唯一确定。
]
#proof[逐项比较 $Q(kappa) S(s) R(theta)$ 与 $A$ 的矩阵元：第一行给出 $s$ 与 $theta$，第二行给出 $kappa$。参数化 $(kappa, eta, theta) mapsto Q(kappa) S(e^eta) R(theta)$ 光滑且满射，参数相等的判别归结为 $R(theta_1) = R(theta_2)$。]

当 $b != 0$ 时，一维线性正则变换的核为
$ K_A(x,u) = (2 pi abs(b))^(-1/2) e^(i (a x^2 - 2 x u + d u^2)/(2b)) $，
其模为常数 $(2 pi abs(b))^(-1/2)$；当 $b = 0$ 时，变换退化为归一化伸缩与二次啁啾乘法的复合。

#theorem[一维线性正则变换][
对每个 $A in "SL"(2, bb(R))$，算子 $cal(L)_A f(u) = integral f(x) K_A(x,u) dif x$ 是 Schwartz 空间 $cal(S)(bb(R), bb(C))$ 上的连续线性同构，并唯一地延拓为 $L^2(bb(R))$ 上的酉算子。在 $b != 0$ 时该延拓的逆为 $cal(L)_(A^(-1))$；在 $b = 0$ 且 $d < 0$ 时主值平方根带来一个负号，即 $cal(L)_(A^(-1)) cal(L)_A f = -f$。
]
#proof[把算子分解为啁啾乘法、$L^2$ 归一化伸缩与酉傅里叶变换的复合，各步都是酉的；Schwartz 空间在 $L^2$ 中稠密，故延拓唯一。]


偏移变换再引入仿射参数 $(p,q)$：$K_(A,p,q)(t,w) = e^(i q w) K_A(t, w - p)$，于是 $cal(L)_(A,p,q) = M_q T_p cal(L)_A$，其中 $T_p f(w) = f(w - p)$，$M_q f(w) = e^(i q w) f(w)$；零偏移时它退化为 $cal(L)_A$。

#theorem[偏移变换的 Plancherel–Parseval 恒等式][
设 $b != 0$，$f, g in L^1(bb(R)) inter L^2(bb(R))$，则 $cal(L)_(A,p,q) f in L^2(bb(R))$，且
$ integral norm(cal(L)_(A,p,q) f(w))^2 dif w = integral norm(f(t))^2 dif t $，
$ integral overline(cal(L)_(A,p,q) f(w)) cal(L)_(A,p,q) g(w) dif w = integral overline(f(t)) g(t) dif t $。
若 $f$ 及其变换都可积，则反演公式 $integral cal(L)_(A,p,q) f(w) overline(K_(A,p,q)(t,w)) dif w = f(t)$ 几乎处处成立，$f$ 连续时逐点成立。
]


记 $bb(H)$ 为实四元数代数，$i$、$j$ 为其两个虚单位。对非对角元 $b_1, b_2$ 均非零的 $M_1, M_2 in "SL"(2, bb(R))$，双边四元数线性正则变换为
$ cal(Q)_(M_1,M_2) f(w) = integral_(bb(R)^2) K_(M_1)^i (x_1, w_1) f(x) K_(M_2)^j (x_2, w_2) dif x $。它可分解为啁啾算子与四元数傅里叶变换的复合，在 $L^1 inter L^2$ 上满足 Plancherel 恒等式与几乎处处反演，并延拓为 $L^2(bb(R)^2, bb(H))$ 上的实线性等距同构。

#theorem[方向型不确定性原理][
设 $f in cal(S)(bb(R)^2, bb(H))$，$s in lr(\{1, 2\})$ 为方向指标，$B_s$ 为 $M_s$ 的非对角元。则
$ (abs(B_s)/2) integral norm(f(x))^2 dif x <= sqrt(integral x_s^2 norm(f(x))^2 dif x) sqrt(integral w_s^2 norm(cal(Q)_(M_1,M_2) f(w))^2 dif w) $。
]


转向利普希茨延拓。在有限维实内积空间 $E$ 中，凸多面体是有限点集的凸包，有界多面体是有界的有限个闭仿射半空间之交，紧多面体集是有限个凸多面体之并；闭单纯形是非空仿射无关有限点集的凸包，其面由顶点子集张成，满维指内部非空。Minkowski–Weyl 定理断言有界多面体与凸多面体是同一类集合；每个凸多面体是有限个闭单纯形之并，闭单纯形满维当且仅当其顶点数为 $op("dim") E + 1$。对 $T$ 的有限单纯剖分，若 $op("dim") E >= 2$、$T = overline(op("int") T)$ 且内部连通，则任意两个满维单纯形可由一列满维单纯形相连，相邻两者交于一个余维一的面。

在伪度量空间的有限子集 $S$ 上，多尺度球平均按半径 $r in [a,b]$ 上闭球 $overline(B)(x,r) inter S$ 的计数对 $S$ 中的点加权平均 $f$；当 $f$ 在半径 $b$ 的球上与某向量相距不超过常数时，平均值与该向量的偏差受此常数控制，而两个中心处的平均值之差由半径 $a - d(x,y)$ 与 $b + d(x,y)$ 处球内点数之比的对数控制。粘合引理说明：两两不交的开集上各自在闭包上 $L$-利普希茨的映射，与并集之外的一个全局 $L$-利普希茨映射，可以拼成全局 $L$-利普希茨映射；局部利普希茨与边界利普希茨的条件同样足以粘合。实值情形里，与锥从上、从下的比较刻画了绝对极小利普希茨延拓，从而任意实赋范空间上任意利普希茨实值函数都存在绝对极小利普希茨延拓；值域为实 Hilbert 空间时，任意子集上的利普希茨映射都可保半范数地延拓到全空间。

#definition[有限基数延拓常数][
设 $M$ 为扩张伪度量空间，$X$ 为实赋范阿贝尔群，$k$ 为自然数。令 $e_k(M, X)$ 为所有 $lambda > 0$ 的下确界，使得对每个基数不超过 $k$ 的有限子集 $S subset M$ 及每个有限利普希茨映射 $f: S -> X$，存在 $g: M -> X$ 在 $S$ 上等于 $f$ 且 $op("Lip")(g) <= lambda op("Lip")(f)$。
]

#theorem[Lee–Naor 定理][
对每个 $k >= 3$、每个扩张伪度量空间 $M$ 与每个实赋范空间 $V$，有
$ e_k(M, V) <= 256 frac(op("log") k, op("log") op("log") k) $。
因此，$M$ 的任意至多 $k$ 个点的子集上的 $c$-利普希茨映射都能延拓到 $M$，其利普希茨常数不超过 $256 c frac(op("log") k, op("log") op("log") k)$。
]
#proof[以球平均核的偏差估计把给定值逐层外推，再用粘合引理控制跨层误差。]

$e_k$ 关于 $k$ 单调且不超过全空间延拓常数，$M$ 本身至多 $k$ 个点时两者相等；$k <= 1$ 或 $X$ 平凡时 $e_k = 0$。McShane–Whitney 给出 $e_k(M, bb(R)) <= 1$，Kirszbraun 定理给出实内积空间到实 Hilbert 空间时 $e_k <= 1$，这两种情形在 $k >= 2$ 时都等于 $1$；但 $e_3(bb(R)^2, ell^2_2) > 1$，故一般赋范值域不能降到 $1$。
