== 连分数的矩阵方法、周期性与维数

#definition[基本对象][设 $F$ 为除环；有限列 $l=(c_0,dots.h,c_r)$ 在各尾分母非零时表示嵌套有限连分数。在交换半环中令
$ R(c)=mat(delim: "(", c, 1; 1, 0), quad S(c)=mat(delim: "(", 0, 1; 1, c) $
以及
$ C(l)=product_(i=0)^r R(c_i), quad M(l)=product_(i=0)^r S(c_i), quad kappa(l)=C(l)_(0 0). $
广义连分数形如
$ h+frac(a_0,b_0+frac(a_1,b_1+dots.h)) $，
其收敛子与连行列式分母分别记为 $f_n$ 与 $Q_n$。对 $0<x<1$ 的无理数，令
$ T(x)=x^{-1}-floor(x^{-1}), quad a_n(x)=floor((T^{n-1}(x))^{-1}) $；
有理数的数字在终止后置零，相应正则收敛子记为 $p_n/q_n$。]

交换矩阵 $J=mat(delim: "(", 0, 1; 1, 0)$ 满足 $J M(l)J=C(l)$，所以 $M(l)$ 的元素均由连行列式给出，且 $op("det")M(l)=(-1)^{r+1}$。正整数非空列对应的 $M(l)$ 称为约化矩阵；这种表示唯一，约化矩阵对乘法与转置封闭。整数矩阵 $N$ 约化，当且仅当
$ abs(op("det")N)=1, quad 1<=N_(0 1), quad 1<=N_(1 0), quad 0<=N_(0 0)<=op("min")(N_(0 1),N_(1 0)), quad op("max")(N_(0 1),N_(1 0))<=N_(1 1). $
若交换环中 $epsilon^2=1$，则
$ R(x-epsilon)R(x+epsilon)=mat(delim: "(", x^2, x-epsilon; x+epsilon, 1) $，
从而得到连行列式折叠恒等式
$ kappa(u,x-epsilon,x+epsilon,u^"rev")=kappa(u,x)^2. $
尾一与零项消去分别给出 $kappa(l,c,1)=kappa(l,c+1)$ 及有限连分数的相应化简。

每个有理数都有唯一的奇长度正则展开，首项之外的各部分商均为正。在单位区间中，$0$、末项至少为 $2$ 的有限正则展开以及无理无限展开三者互斥且穷尽全部情形。令 $sigma$ 表示移位，则连行列式分母满足
$ q_n(c)=q_k(c)q_(n-k)(sigma^k c)+q_(k-1)(c)q_(n-k-1)(sigma^(k+1)c). $
逐项单调性与尾比的两侧估计由此给出 Shulga 的连行列式商下界。常数数字 $k>=1$ 的无限连分数值为
$ mu_k=(k+sqrt(k^2+4))/2 $，
而 $lr([0;k,dots.h,k])=q_n(k)/q_(n+1)(k)$，并满足
$ q_n(k)^2-q_(n+1)(k)q_(n-1)(k)=(-1)^n. $

对首项为零的不终止广义连分数，只要尾分母非零，后向有限求值便与递推收敛子一致。若整数指标序列 $y$ 满足三项递推 $y_m=b_m y_(m-1)+a_m y_(m-2)$，且 $y_0-b_0y_(-1)!=0$、$Q_n$ 最终非零以及 $y_(n-1)/Q_n->0$，则
$ lim_(n->infinity)f_n=-frac(a_0y_(-1),y_0-b_0y_(-1)). $
反向地，若 $a_0!=0$ 且 $f_n->L$，则存在规范解满足 $y_(n-1)/Q_n=L-f_n$。当 $2 norm(a_n)+2<=norm(b_n)$ 最终成立且所有 $a_n!=0$ 时，有界解自动满足上述消失条件。其依据是连行列式表示给出的精确余项恒等式。

#theorem[勒让德判据与模剩余][同一有理数在 $bb(Q)$ 与 $bb(R)$ 中构造的收敛子逐项一致。若 $p,q in bb(Z)$、$q>0$，且
$ abs(p/q-x)<frac(1,2q^2), $
则 $p/q$ 是 $x in bb(R)$ 的某个正则收敛子；这里不要求 $p,q$ 互素。设 $t,M,B in bb(Z)$ 且 $M,B>0$。若 $0<v<=B$、$2v B<M$ 且 $op("rem")_M(t v)>=M-B$，则
$ frac(1+floor(t v/M),v) $
是 $t/M$ 的收敛子。若对每个正整数 $v<B$ 均有 $2v B<M$，则存在这样的 $v$ 当且仅当某个收敛子的既约分母 $q'<B$ 满足 $op("rem")_M(t q')>=M-B$。此外，置
$ d=op("gcd")(v,1+floor(u v/M)), $
则
$ op("rem")_M(u(v/d))=M+frac(op("rem")_M(u v)-M,d), $
且余数下界 $M-B$ 在约分后加强为 $M-B/d$。]

#proof[写 $t v=M k+r$，其中 $0<=r<M$，则候选分数与 $t/M$ 的距离为
$ abs(frac(1+k,v)-frac(t,M))=frac(M-r,M v)<=frac(B,M v)<frac(1,2v^2), $
故勒让德判据适用。约分恒等式由 $d$ 同时整除 $v$ 与 $k+1$ 得到；反向等价性直接取 $v=q'$。]

#theorem[周期谱、Binet 公式与二次无理数][设正整数列从 $s+1$ 起以 $m>=1$ 为周期，周期块的转移矩阵为
$ P=C(a_(s+1),dots.h,a_(s+m)). $
则 $op("det")P=(-1)^m$、$op("tr")P>=1$，且 $P$ 具有实无理谱；偶周期时两个特征值均为正无理数。令
$ Delta=op("tr")(P)^2-4op("det")(P), quad eta=frac(op("tr")(P)+sqrt(Delta),2)>1. $
存在由尾值显式给出的可逆矩阵 $U$，使
$ P^k=U mat(delim: "(", eta^k, 0; 0, ((-1)^m eta^{-1})^k) U^{-1}. $
若 $alpha$ 是该连分数的值，则存在 $E_r>0$、$G_r>0$ 及实数 $F_r$，使
$ q_(s+k m+r)=E_r eta^k+F_r((-1)^m eta^{-1})^k, $
$ abs(q_(s+k m+r)alpha-p_(s+k m+r))=G_r eta^{-k}, $
并有 $op("log")q_(s+k m)=k op("log")eta+O(1)$。每个最终周期的正正则连分数都是二次无理数，并属于 $bb(Q)(sqrt(Delta)) without bb(Q)$；反之，每个实二次无理数的小数部分数字最终周期，且可取正偶周期。若 $alpha'$ 是其二次共轭，则连分数纯周期当且仅当 $alpha>1$ 且 $-1<alpha'<0$。特别地，二次无理数都是坏逼近数。]

#proof[周期矩阵控制分子与分母的二阶递推，谱分解给出 Binet 公式及误差的指数衰减。周期 Möbius 变换的不动点产生整数二次方程；反向结论对约化完全商的有限状态应用抽屉原理。纯周期情形沿完全商跟踪二次共轭即可。]

对正整数字母表 $A$，令
$ X_A=lr(\{x in bb(R) | 0<=x<1 and forall n>=1,\ a_n(x) in A\}) $；
全体正整数对应的系统恰为单位区间中的无理数。长度 $n$ 的字 $w$ 给出逆分支
$ phi_w(x)=frac(p_n(w)+x p_(n-1)(w),q_n(w)+x q_(n-1)(w)). $
在无理点有 $T'(x)=-x^{-2}$，且
$ product_(j<n)abs(T'(T^j(phi_w(x))))=(q_n(w)+x q_(n-1)(w))^2, $
其值介于 $q_n(w)^2$ 与 $4q_n(w)^2$ 之间。令 $B_n psi$ 为 Birkhoff 和，并定义
$ Z_n(A,psi)=sum_(w in A^n)op("sup")_(x in X_A)op("exp")(B_n psi(phi_w(x))). $
若一阶柱变差有限，则 $frac(op("log")Z_n(A,psi),n)$ 收敛；若柱变差趋于零，上确界可换成任一固定基点，且全系统压力是有限非空子系统压力的上确界。几何势
$ psi_(s,c)(x)=-s op("log")abs(T'(x))+c $
的柱变差趋于零，其压力由
$ sum_(w in A^n)op("exp")(n c)q_n(w)^(-2s) $
的归一化对数极限给出。二元系统的零势压力为 $op("log")2$，全正整数系统的零势压力为 $+infinity$。这些结论来自同一柱上 Birkhoff 和之差受柱变差控制。

固定前 $n$ 个数字并允许下一数字至少为 $M$ 的尾柱并集，其直径不超过 $1/(M q_n^2)$；Rankin 求和据此控制这些尾柱直径的幂和。

#theorem[尾柱覆盖与双尺度维数][若 $Y$ 是单位区间中的集合，并且其上数字的几何平均趋于无穷，或者对每个 $K>=2$ 及每个 $x in Y$，不等式
$ product_(k=1)^n a_k(x)>=K^n $
对无穷多个 $n$ 成立，则 $op("dim")_H Y<=1/2$。再设实数列满足 $s_n>=1$ 且
$ frac(1,n)sum_(k=1)^n op("log")s_k->infinity. $
定义
$ E(s)=lr(\{x in bb(R) | 0<x<1 and forall n>=1,\ s_n<=a_n(x)<=2s_n\}). $
则
$ op("dim")_H E(s)=lr((2+op("limsup")_(n->infinity) frac(op("log")s_(n+1),sum_(k=1)^n op("log")s_k)))^(-1). $]

#proof[上界选取实现上极限的子列，按下一数字的大小分解为尾柱并集，再应用直径估计与 Rankin 求和。下界将各位置允许数字上的均匀分支测度推前到 $E(s)$，并用连行列式估计验证点态质量分布原理。]

例如，$sqrt(2)-1=lr([0;2,2,dots.h])$ 的周期矩阵为 $mat(delim: "(", 2, 1; 1, 0)$，而 $sqrt(3)-1=lr([0;1,2,1,2,dots.h])$ 的周期矩阵为 $mat(delim: "(", 3, 1; 2, 1)$。折叠恒等式给出 $lr([0;1,2,2,4,3])=71/100$；黄金比则满足 $(1+sqrt(5))/2=lr([1;1,1,dots.h])$。
