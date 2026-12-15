== Siegel 空间、双曲三角学与单形

#definition[Siegel 域与 Heisenberg 群][
设 $E$ 为复内积空间。在 $bb(C) times E times bb(C)$ 上，对 $Z=(z,w,t)$、$Z'=(z',w',t')$ 定义
$ Phi(Z,Z') = - (overline(z) t' + overline(t) z') + chevron.l w, w' chevron.r . $
在 $bb(C) times E$ 上写 $p=(z,w)$，置
$ h(p)=2 op("Re") z - norm(w)^2 . $
开 Siegel 域与有限理想边界分别为 $cal(S)(E)=lr(\{p | h(p)>0\})$ 与 $h(p)=0$。齐次提升为 $iota(z,w)=(z,w,1)$。Cayley 坐标
$ u_0(p)=frac(z-1/2,z+1/2), quad u_h(p)=(z+1/2)^(-1) w $
满足
$ 1 - abs(u_0(p))^2 - norm(u_h(p))^2 = frac(h(p), abs(z+1/2)^2). $
Siegel Heisenberg 群 $frak(N)(E)=E times bb(R)$ 的中心是垂直子群 $\{0\} times bb(R)$，其伸缩自同构与平移均保持 $h$；它在每个高度等值面上单传递，并且由 $(w,t)$ 对应到边界点 $(frac(1,2) norm(w)^2 + i t, w)$ 给出与有限理想边界的等变双射。
]

#theorem[Siegel 双曲度量][
对开 Siegel 域中的 $p,q$，反转 Hermite Cauchy–Schwarz 不等式
$ h(p) h(q) <= abs(Phi(iota(p),iota(q)))^2 $
成立，等号当且仅当 $p=q$。因此
$ cosh d(p,q) = frac(abs(Phi(iota(p),iota(q))), sqrt(h(p) h(q))) $
给出内在复双曲度量，基点为 $o=(1/2,0)$，而 $frak(N)(E)$ 的作用由复双曲等距组成。
]

#proof[
关键是把 $iota(p)$ 与 $iota(q)$ 张成的二维子空间上的 Gram 行列式写开，其非负性正由 $h(p),h(q)>0$ 给出。等号迫使两向量线性相关，比较提升的第三坐标即得 $p=q$。同一恒等式整理为双曲余弦公式，并满足三角不等式，从而得到所述内在度量。
]

在实内积空间 $E$ 的上半单位双曲面 $cal(H)_E$ 上取内蕴距离 $d$，并记 Lorentz 配对为 $B$。对 $q,r != p$，记 $T_p(q)$ 为 $q$ 在 $p$ 处切空间上的正交投影，定义顶点角
$ theta_p(q,r) = arccos frac(B(T_p(q),T_p(r)), sinh d(p,q) sinh d(p,r)) in lr([0,pi]). $
三点 $p,q,r$ 称为非共线，若三条严格三角不等式均成立。其振幅与角亏分别为
$ cal(A)(p,q,r) = 1 - cosh^2 d(q,r) - cosh^2 d(p,r) - cosh^2 d(p,q) + 2 cosh d(q,r) cosh d(p,r) cosh d(p,q), $
$ delta(p,q,r) = pi - lr(theta_p(q,r) + theta_q(r,p) + theta_r(p,q)). $

#theorem[双曲三角基本定理][
对 $q,r != p$，第一余弦定律为
$ cosh d(q,r) = cosh d(p,q) cosh d(p,r) - sinh d(p,q) sinh d(p,r) cos theta_p(q,r). $
由此，$theta_p(q,r)=pi/2$ 等价于 $cosh d(q,r)=cosh d(p,q)cosh d(p,r)$，此时斜边严格长于两条直角边；而 $theta_p(q,r)=pi$ 与 $0$ 分别刻画度量介于和同射线关系。正弦定律为
$ sinh d(p,r) sin theta_p(q,r) = sinh d(q,r) sin theta_q(p,r), $
对非共线三点还有第二余弦定律
$ cosh d(q,r) = frac(cos theta_q(r,p) cos theta_r(p,q) + cos theta_p(q,r), sin theta_q(r,p) sin theta_r(p,q)). $
非共线时任意两角之和及三角之和均小于 $pi$；对互异三点，角亏非负，且其严格为正当且仅当三点非共线。此外，即使位于不同实内积空间，非共线双曲三角形的对应角相等也必推出对应边相等，即具有 AAA 刚性。
]

#theorem[平行角与渐近直角三角形][
定义 Lobachevsky 平行角
$ Pi(d)=2 arctan(exp(-d)). $
它取值于 $lr((0,pi))$，满足 $sin Pi(d)=1\/cosh d$、$cos Pi(d)=tanh d$、$Pi(d)=arccos(tanh d)$，在 $bb(R)$ 上严格递减，且 $lim_(d -> +infinity) Pi(d)=0$；当 $d>0$ 时 $tan Pi(d)=1\/sinh d$。在 $cal(H)_E$ 中，从 $p$ 沿单位切向量 $v$ 出发的单位速度测地射线为
$ r(t)=cosh t thin p + sinh t thin v. $
若 $q != p$，则当 $t>0$ 时 $theta_q(p,r(t))<Pi(d(p,q))$，并且当 $t -> +infinity$ 时该内角趋于 $Pi(d(p,q))$。
]

在 $cal(H)_(bb(R)^n)$ 中，由顶点 $v_0,dots.h,v_n$ 给出一个 $n$-单形；齐次坐标线性无关时称其非退化。设 $V$ 为顶点齐次坐标组成的矩阵，令边矩阵的元素为 $E_(i j)=cosh d(v_i,v_j)$，取 $J=op("diag")(1,-1,dots.h,-1)$，并以 $J V^(-1)$ 的列定义对偶向量 $v^i$。将其归一化得到唯一的外向单位类空面法向量 $n_i$，并定义面 Gram 矩阵 $G_(i j)=B(n_i,n_j)$ 与二面角 $theta_(i j)=arccos(-G_(i j))$。

#theorem[双曲单形的对偶与刚性][
非退化单形的边矩阵满足 $E=V J V^T$，故 $det E=(-1)^n (det V)^2$。对偶向量的 Lorentz 配对等于 $-E^(-1)$；对 $n>=1$，每个对偶向量严格类空，其归一化给出唯一的外向单位类空面法向量。对 $n>=2$ 及 $i != j$，有 $theta_(i j) in lr((0,pi))$。当 $n=3$ 时，$G$ 的行列式为负而所有余子式为正；若 $C_(i j)$ 为 $G$ 的余子式，则极对偶公式
$ E_(i j)=frac(C_(i j),sqrt(C_(i i) C_(j j))) $
恢复边矩阵。最后，在保持时间方向的 Lorentz 等距群 $O^+(1,n)$ 下，非退化单形由其边矩阵唯一决定；两个单形中只要有一个非退化，它们全等当且仅当边矩阵相同。对四面体，Lorentz 全等、边矩阵相等与面 Gram 矩阵相等三者等价。
]
