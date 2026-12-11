== Bernstein 逼近、相容单位根与 Mahler 差分

对 $n>=1$，记 $b_(n,k)(x)=binom(n,k)x^k(1-x)^(n-k)$。对任意函数 $f:bb(R)->bb(R)$，定义代数 Bernstein 算子
$ B_n(f)(X)=sum_(k=0)^n f(k/n)b_(n,k)(X), $
并约定 $B_0(f)$ 为常数多项式 $f(0)$。该算子对 $f$ 是实线性的，且 $B_n(f)$ 的次数不超过 $n$。当 $n>=1$ 时，它在端点 $0,1$ 处插值 $f$，并保持所有仿射函数不变。若 $f$ 在 $[0,1]$ 上连续，此定义与通常的连续函数 Bernstein 逼近一致。

由二项式定理可得二次矩公式
$ B_n(f)=X^2+frac(1,n)X(1-X) quad (f(x)=x^2), $
从而在 $[0,1]$ 上有方差恒等式
$ sum_(k=0)^n (x-k/n)^2b_(n,k)(x)=frac(x(1-x),n). $

#theorem[Bernstein 误差估计][设 $n>=1$ 且 $x in [0,1]$。若 $f$ 在 $[0,1]$ 上满足 $L$-Lipschitz 条件，则
$ abs(B_n(f)(x)-f(x))<=L sqrt(frac(x(1-x),n)). $
若 $delta>0$、$omega>=0$，且对满足 $abs(u-v)<=delta$ 的 $u,v in [0,1]$ 均有 $abs(f(u)-f(v))<=omega$，则
$ abs(B_n(f)(x)-f(x))<=lr((1+frac(x(1-x),n delta^2)))omega<=lr((1+frac(1,4n delta^2)))omega. $
特别地，取 $delta=1/sqrt(n)$ 得到统一的 $5omega/4$ 误差界。]

#proof[基函数在 $[0,1]$ 上非负且总和为一。由方差恒等式与 Cauchy–Schwarz 不等式，
$ sum_(k=0)^n abs(x-k/n)b_(n,k)(x)<=sqrt(frac(x(1-x),n)), $
代入 Lipschitz 条件即得第一项估计。对模连续条件，将区间分割成长度不超过 $delta$ 的小段，可得 $abs(f(t)-f(x))<=(1+(t-x)^2/delta^2)omega$；按 Bernstein 权重取平均并使用方差恒等式，再由 $x(1-x)<=1/4$ 得第二项估计。]

#theorem[带插值约束的紧区间逼近][设 $a<=b$，$S subset bb(R)$ 为有限集，$f:bb(R)->bb(R)$ 在 $[a,b]$ 上连续，并设连续函数 $epsilon:bb(R)->bb(R)$ 在 $[a,b]$ 上处处为正。则存在 $p in bb(R)[X]$，使得
$ p(s)=f(s) quad (s in S), $
且
$ abs(p(x)-f(x))<epsilon(x) quad (x in [a,b]). $
]

#proof[先取在 $S$ 上插值 $f$ 的 Lagrange 多项式。对区间外的节点，乘上在这些节点消失而在 $[a,b]$ 上无零点的有限乘积；对区间内的节点，则对 Weierstrass 逼近多项式作 Lagrange 修正，使其在相应节点消失。由于 $epsilon$ 在紧区间上具有正下界，可将一致逼近误差取得足够小，从而同时满足全部插值约束和严格逐点误差。]

现设 $K$ 为域，$p>=1$。相容的 $p$ 幂单位根系是序列 $(zeta_n)_(n>=0)$，其中每个 $zeta_n$ 是 $p^n$ 次本原单位根，并且对 $l<=n$ 有
$ zeta_n^(p^l)=zeta_(n-l). $
在有理函数域 $K(x)$ 上，由把不定元映为 $x^p$ 的多项式自同态诱导 Mahler 算子
$ sigma_p(f(x))=f(x^p), quad Delta_p=sigma_p-op("id"). $
若存在 $g in K(x)$ 使 $f=Delta_p(g)$，则称 $f$ 为 Mahler 可和的。在 Laurent 多项式环 $K[x,x^(-1)]$ 上相应定义
$ sigma_(L,p)(x^m)=x^(p m), quad Delta_(L,p)=sigma_(L,p)-op("id"), quad m in bb(Z). $

#theorem[相容单位根的存在][设 $K$ 为特征零的代数闭域，且 $p>=2$，则 $K$ 中存在相容的 $p$ 幂单位根系。对任一这样的系统，都有
$ zeta_(n+1)^p=zeta_n, quad zeta_n^(p^n)=1. $
此外，当 $n>=1$ 时，$zeta_n$ 的任一 $p$ 次根都是 $p^(n+1)$ 次本原单位根。]

#proof[先选取一个 $p$ 次本原单位根。已构造 $zeta_n$ 后，由代数闭性可取其 $p$ 次根；阶的计算表明，当 $n>=1$ 时该根必为 $p^(n+1)$ 次本原单位根。逐次进行此构造，并对相容关系反复取 $p$ 次幂，即得到所需系统。]

典范的 $K$-代数嵌入 $iota:K[x,x^(-1)] arrow.r.hook K(x)$ 满足 $iota(x^m)=x^m$。对每个 Laurent 多项式 $F$，直接比较单项式可得
$ iota(sigma_(L,p)(F))=sigma_p(iota(F)), quad iota(Delta_(L,p)(F))=Delta_p(iota(F)). $
因此 Laurent 多项式上的 Mahler 替换与差分经此嵌入后正好成为有理函数域上的相应运算。
