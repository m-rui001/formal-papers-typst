#import "/paper/lib/preamble.typ": *
#let unit-label = "代数学"
#set document(title: "代数学（2/2）——Algebra", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[代数学（2/2）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Algebra]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[43 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 多项式的矩阵、差分与结构定理

设 $R$ 为交换环，$f = sum_k f_k X^k$，$g = sum_k g_k X^k$。令
$ b_(i j)(f,g) = sum_(r=0)^(op("min")(i,j)) (f_(i+j+1-r) g_r - g_(i+j+1-r) f_r) $，
并令 $B_n(f,g) = (b_(i j)(f,g))_(i,j<n)$。它是差商多项式 $frac(f(X)g(Y)-g(X)f(Y),X-Y)$ 中 $X^i Y^j$ 的系数。该矩阵对称，交换两个多项式使其变号，并与环同态相容。若次数均不超过 $n$，则
$ (x-y) sum_(i<n) sum_(j<n) b_(i j)(f,g)x^i y^j = f(x)g(y)-g(x)f(y) $；
令 $y=x$ 得
$ sum_(i<n) sum_(j<n) b_(i j)(f,g)x^(i+j) = f'(x)g(x)-g'(x)f(x) $。
降列版本还给出根向量、伴随矩阵求值及公根奇异性。

#theorem[贝祖秩定理][设 $K$ 为域，$f,g in K[X]$ 的次数均不超过 $n$，则
$ op("rank")(B_n(f,g)) = op("max")(op("deg")(f),op("deg")(g)) - op("deg")(op("gcd")(f,g)) $。
在次数界内补零不改变秩；若最大次数为 $n$ 且二者不同时为零，则矩阵可逆当且仅当 $f,g$ 互素。]

#proof[利用差商生成式作欧几里得消元，可将问题约至互素情形。公因式使秩按其次数下降，而补零仅添加零行与零列。]

将二元多项式写成 $R[X][Y]$。偏次数、总次数及加权次数给出结式的次数界，特别有
$ op("deg")_X (op("Res")_Y(g,h)) <= op("deg")_Y(h) thin op("deg")_X(g) + op("deg")_Y(g) thin op("deg")_X(h) $；
总次数界与 Gauss 引理分别给出 Bézout 型估计和公因子判据。二元 Laurent 环 $S[X,X^{-1},Y,Y^{-1}]$ 在整环系数下的单位恰为 $u X^l Y^m$，其中 $u$ 为系数环的单位；在整数系数下，带符号单项式等价与相伴一致，赋值同态由常数及两个变量的单位像唯一决定。平移、对角及非负偏代入保持系数非负，逐系数上、下确界仍为多项式。Newton 迭代在简单纤维根处逐次改进并可精确恢复多项式根；二次 Hensel 提升逐次使模幂翻倍，并具有 $d thin 5^i$ 的次数界。多项式中国剩余定理给出唯一的低次余式；若 $Q$ 在各点 $(alpha,f(alpha))$ 的 Hasse 重数之和大于其加权次数，则线性因子 $Y-C f$ 整除 $Q$。

后向差分 $Delta_h F(m) = F(m)-F(m-h)$ 与前向差分只差平移和符号。其 $k$ 阶单位步长差分零化次数小于 $k$ 的多项式，而加权交错二项式组合可抽取指定系数。特征零域上，非零步长的移位不变算子彼此交换，delta 算子恰使正次数降低一，Rota 展开以差分幂表示这些算子。Lagrange 差商是插值多项式的最高系数；Rolle 定理、Vandermonde 余因子及消分母公式给出导数中值式和 Serre 型整数值判据。上升阶乘多项式在严格有序半环的正元处取正值，而
$ c_n(X) = (n!)^{-1} product_(i<n) (X-i) $
在特征零域上满足 $c_n(x)=binom(x,n)$。二阶节点残差恒等式则给出简单根多项式解的 Bethe 判据。

Hasse–Schmidt 导数 $D^{(r)}$ 满足
$ D^{(r)}(X^m) = binom(m,r)X^(m-r) $
及相应的 Leibniz 型乘积法则。在特征 $p$ 下，若 $p$ 不整除 $r$，则 $D^{(r)}(f^p)=0$，且
$ D^(p k)(f^p) = (D^(k)f)^p $。
令
$ cal(W)_H((f_j)_(j<m)) = op("det")((D^(i)f_j)_(i,j<m)) $。

#theorem[Hasse–Wronskian 判据][设 $K$ 为域，$k$ 为自然数，并假设 $op("char")(K)=0$ 或 $k <= op("char")(K)$。若多项式族 $(f_j)_(j<m)$ 的次数均小于 $k$，则它线性无关当且仅当 $cal(W)_H((f_j)_(j<m)) != 0$。]

#proof[标准单项式基的 Hasse Wronskian 为 $1$，而作线性组合使其乘以系数矩阵的行列式。结合次数上界与公因子整除性即可得到所述判据。]

有限域上，若 $gamma$ 生成乘法群且 $k < op("card")(bb(F))$，则折叠 Wronskian 给出同一判据。界是尖锐的：在 $bb(F)_2$ 上，$1,X^2$ 线性无关而其 Hasse Wronskian 为零。

在布尔立方体上，基本对称式满足 $e_d(a)=binom(op("wt")(a),d)$；Lucas 约化与 Ben-Or 插值由此展开。非负输入满足
$ r! thin e_r(a) <= (sum_i a_i)^r $，
而总次数不超过 $d$ 的对称多项式可写成前 $d$ 个基本对称式的多项式。对指数向量 $a$ 令
$ cal(D)_a = product_i product_(j != i) (X_j-X_i)^(a_i), quad d_j = sum_(i != j) a_i $。
Good 递推每次降低一个正指数，并给出
$ lr([product_j X_j^(d_j)]) cal(D)_a = frac((sum_i a_i)!, product_i (a_i!)) $，
右端为自然数多项式系数在 $R$ 中的像。

对 $n$ 次多项式 $p$，Cauchy 比较多项式为
$ Q_p(X) = norm(p_n)X^n - sum_(j<n) norm(p_j)X^j $。
有低次非零系数时它有唯一正根；其最大非负根控制 $p$ 的全部根的模，并严格小于通常的 Cauchy 界。整数系数范数进一步给出首一多项式的根界及 Lagrange 插值系数界。令 $V_P(x)$ 为导数序列在 $x$ 处的变号数。

#theorem[Budan–Fourier 定理][设 $R$ 为实闭有序域，$P in R[X]$，$a<=b$，并记 $N_P(a,b)$ 为 $(a,b]$ 内按重数计的根数。则存在 $d in bb(N)$ 使
$ N_P(a,b)+2d = V_P(a)-V_P(b) $。
因此变号下降量是根数的上界，缺陷为偶数；下降量为一时间隔离唯一单根，并推出 Descartes 规则的奇偶形式。]

#proof[Taylor 平移把一点处的导数变号化为系数变号。逐根比较左右变号跳跃后，未计入的变号成对出现。]

Casas–Alvero 条件在 Taylor 平移下不变，且该猜想在次数不超过 $4$ 时成立。在二次且三次闭的域上，三次多项式的根数由判别式及其特征 $2$、$3$ 的约化式分类。无零因子时，次数小于 $4$ 或次数为素数的多项式不可分解，可逆仿射变换保持可分解性。Dickson 多项式具有显式二项式展开，并在无限域上由其函数方程唯一刻画。Joukowsky 自倒数提升把根对应到 $x+x^(-1)$，其可分性由原多项式的可分性及 $Q(2)!=0$、$Q(-2)!=0$ 判定；四次和六次情形有整数丢番图不可约判据。Fox–Milnor 条件对乘法封闭，并满足非零因子的二取三消去律。

最后令 $b_(n,j)=X^j(1+X)^(n-2j)$，并定义
$ Gamma_n(gamma) = sum_(j=0)^(floor(n/2)) gamma_j b_(n,j) $。
交换环上，形式次数为 $n$ 的回文多项式有唯一伽马展开。交换有序半环上的伽马正多项式系数非负，以 $floor(n/2)$ 为众数并单峰；伽马正性对加法、乘法及乘以 $X$ 的中心移位封闭。例如 $1+4X+X^2$ 是伽马正的，$1+X+X^2$ 回文且单峰却非伽马正，$1+X^2$ 回文而非单峰。

== 一元多项式的结构、判别与算法

设 $R$ 为交换环，在只涉及非负系数时允许交换半环。写 $p=sum_k p_k X^k$：奇次系数全消失时称偶多项式，偶次系数全消失时称奇多项式；若 $op("deg")p<=d$ 且 $p_k=p_(d-k)$，称 $p$ 在形式次数 $d$ 处互反。Laurent 多项式在 $T->T^(-1)$ 下不变时称为对称。对 $m>0$ 及 $0<=r<m$，令
$ p_(m,r)=sum_j p_(m j+r)X^j $，
并对有限节点集 $s$ 记 $Q_s=product_(i in s)(X-r_i)$。

在域上且节点互异时，
$ Q_s'(x)/Q_s(x)=sum_(i in s)1/(x-r_i) $，
$ Q_s''(x)/Q_s(x)-(Q_s'(x)/Q_s(x))^2=-sum_(i in s)1/(x-r_i)^2 $；
带重数时右端以重数加权。同一展开给出重心插值
$ P=sum_(k in s)P(r_k)/Q_s'(r_k) product_(i in s,i!=k)(X-r_i) $
（$op("deg")P<abs(s)$）。

#theorem[系数结构定理][
在交换半环上，偶、奇多项式分别恰可写成 $q(X^2)$ 与 $X q(X^2)$。$m$-分截具有唯一分解
$ p=sum_(r=0)^(m-1)X^r p_(m,r)(X^m) $。
对交换环，映射
$ cal(L)_m(Q)=sum_(j=0)^m q_j X^(m-j)(X^2+1)^j $
给出次数不超过 $m$ 的多项式与形式次数 $2m$ 的偶次互反多项式之间的线性双射，并在相应次数界下保持乘法。在特征零的域上，若 Laurent 多项式 $g$ 的所有正幂常数项均为零，则其支撑全在正指数或全在负指数中；在素特征 $p$ 的交换环上，
$ op("ct")(g^p)=op("ct")(g)^p $。
]

#proof[
奇偶性与分截由系数唯一性得到；提升公式展开 $X^m Q(X+X^(-1))$ 即得双射及乘法性。常数项结论由正负支撑分离和特征零中的消去律得到，素特征情形则是 Frobenius 展开。
]

奇偶性对和、积、幂及适当复合封闭；互反分截的非零余类成对反射，分级互反性经清分母仍保持。对称整数 Laurent 多项式仅相差单位时相等或相差符号，在 $T=1$ 处同取 $1$ 时只能相等；非负、互反且单峰的多项式在乘法下仍具有这些性质。特征 $2$ 中，$T+T^(-1)$ 的所有正幂常数项均为零，说明特征零条件不可删去。

#theorem[判别式与根分布][
对三次式令
$ Delta_3(a,b,c,d)=b^2c^2-4a c^3-4b^3d-27a^2d^2+18a b c d $；
对四次式令
$ I=12a_4a_0-3a_3a_1+a_2^2 $，
$ J=72a_4a_2a_0+9a_3a_2a_1-27a_4a_1^2-27a_3^2a_0-2a_2^3 $，
并以 $Delta_4$ 表示其判别式。则
$ 27Delta_4=4I^3-J^2 $，
且预解式 $R=X^3-3I X+J$ 满足 $op("disc")(R)=27^2Delta_4$。在无自然数挠的环上，首一 $n$ 次多项式满足
$ op("disc")(f)=(-1)^(n(n-1)/2)op("Res")(f',f) $。
实三次式在 $Delta_3>0$ 时有三个不同实根，在 $Delta_3=0$ 且 $b^2-3a c!=0$ 时有两个不同实根，其余情形恰有一个。分裂四次式的根重数分拆唯一地属于 $1+1+1+1$、$2+1+1$、$2+2$、$3+1$ 或 $4$。
]

#proof[
结式的欧几里得除法公式和根乘积公式给出判别式关系；展开不变量得到基本恒等式，Euler–Cayley 根配对给出预解式。实根分类由复共轭分解及临界点交错推出。
]

Tschirnhaus 平移消去四次式的三次项后，若 $s^2$ 是 $X^3+2p X^2+(p^2-4r)X-q^2$ 的根，Ferrari 公式即将其分解为两个首一二次式。若 $P$ 是次数 $2k$ 的首一互反多项式，记其互反迹为 $tau_k(P)$，则
$ op("disc")(P)=(-1)^k P(1)P(-1)op("disc")(tau_k(P))^2 $。
在每个二次式均有根的域上，两个二次式的公共根集只可能为空、单点、两点或无限，特征 $2$ 另行分类。实三次式在 $a>0$ 时严格递增当且仅当 $b^2<=3a c$。分裂实多项式的正根数等于系数符号变差；Jury 内行列式均非零时，其交错符号序列的变差给出不同实根数。

实多项式在全实轴上非负当且仅当 $p=f^2+g^2$，在非负半轴上非负当且仅当
$ p=f_1^2+f_2^2+X(g_1^2+g_2^2) $。
首一非负多项式唯一分解为多重集的首一非负二次式；严格正情形则唯一分解为不可约二次式。四次情形可由降次后的系数与判别式给出精确判据。

称非零实多项式为 Hurwitz 稳定的，若其复根均满足 $op("Re")z<0$；称其为 Schur 稳定的，若其复根均满足 $abs(z)<1$。正首项系数的实 Hurwitz 多项式各系数均为正，其乘积及非恒定导数仍稳定，次数一至四由 Routh–Hurwitz 系数不等式完全判定。对首一 $p$，
$ cal(C)_n(p)(w)=sum_(k=0)^n p_k(w+1)^k(w-1)^(n-k) $
是 Cayley 变换；$p$ 为 Schur 稳定当且仅当 $p(1)>0$ 且该变换为 Hurwitz 稳定。一般 Schur–Cohn 判据要求 $p(1)>0$、$(-1)^n p(-1)>0$，以及所有与 $n$ 奇偶性不同的 $0<i<n$ 均有 $Delta_i^+>0$、$Delta_i^->0$。若实根多项式 $Q$ 次数 $k>=2$ 且系数非负，则
$ ((k-1)/k)^(k-1)op("inf")_(t>0)Q(t)/t<=q_1 $，
非退化等号情形恰为 $Q=b(t+a)^k$，其中 $a,b>0$。

称非零 $P=sum_(j=0)^d p_j X^j$ 零化有限序列段 $x_0,dots.h,x_N$，若 $d<=N$ 且对所有 $0<=j_0<=N-d$ 均有
$ sum_(j=0)^d p_j x_(j+j_0)=0 $。

#theorem[可计算与不可约判据][
在域或整数环上，若 $P_1,P_2$ 零化同一序列段且 $op("deg")P_1+op("deg")P_2<=N$，则 $op("gcd")(P_1,P_2)$ 也零化该序列段。平衡子乘积树的根多项式为 $product_(i=1)^n(X-a_i)$，自顶向下的首一余式遍历给出全部点值；对 $n$ 个点，深度至多 $ceil(op("log")_2n)+1$，内部乘法与除法的次数权至多 $n c e i l(op("log")_2n)$。有理系数 Sturm 序列可精确计算四种端点区间内的不同实根数，并认证无根及严格正性。Rabin 不可约性检验在 $bb(F)_p$ 上可靠；不可约模约化以及两个素数处因子次数子集和不相交的证书，均推出整数多项式在 $bb(Z)[X]$ 与 $bb(Q)[X]$ 中不可约。若本原偶次互反整数多项式的互反迹不可约，且 $abs(p(1))$、$abs(p(-1))$ 至少一个不是自然数平方，则原多项式不可约；反向 Eisenstein 判据亦成立。
]

#proof[
有限视野内的欧几里得消元给出最大公因式结论；子乘积树的正确性来自首一除法与余式同余。Sturm 变差、Frobenius 幂和因子次数整除性分别给出实根与模不可约证书；互反迹及 Gauss 引理则给出整数不可约判据。
]

作为构造性对照，Schinzel 定理断言：若 $f in bb(Z)[X]$ 的次数 $d>2$ 且首项系数为正，则存在次数 $d-1$、首项系数为正的 $h$，使 $f(h(X))$ 具有次数 $d$ 的本原因子。二次式 $X^2+X+1$ 表明次数条件 $d>2$ 是尖锐的。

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

== 多项式恒等式与矩阵代数

设 $R$ 为交换环，$X$ 为字母表。自由结合代数 $R lr(chevron.l X chevron.r)$ 的元素是有限支撑的字和 $f=sum_(w in W)c_w w$，其中 $W$ 为含空字的自由幺半群，$c_w$ 称为字系数。若某个 $c_w$ 是单位，则称 $f$ 具有单位字系数；在域上这等价于 $f != 0$。单射改名逐字保持系数，不交字母块中乘积的字系数由因子系数相乘，反向同构则把字倒写。

赋值 $v:X -> A$ 唯一延拓为求值同态。若对所有赋值均有 $"ev"_v(f)=0$，则称 $R$-代数 $A$ 满足 $f$；若它满足某个有限字母的单位字系数多项式，则称 $A$ 为 PI 代数。全体恒等式组成双边理想 $"Id"_R(A)$，并且对自由代数的每个自同态不变，故为 $T$-理想。恒等式对多项式代入、满同态像、子代数、直积及同构封闭，反向代数的情形由字反转给出；模去该理想所得的相对自由代数仍具有同一恒等理想。

无单位情形改用自由半群代数。无限域上，恒等式的各多重齐次分量仍为恒等式。$cal(P)_n$ 由排列单项式张成，当 $n>0$ 时维数为 $n!$；普通余维数 $c_n(A)$ 是其模去与恒等理想之交后的维数。对有限阿贝尔群的作用，在含足够单位根的域上，特征标本征空间给出分次，并使自由 $G$-代数与自由特征标分次代数同构；因此普通 $G$-恒等式以及关于不变李子代数的弱 $G$-恒等式分别对应于分次恒等式。

给定 $c:frak(S)_d -> R$，齐次多重线性多项式为
$ M_d(c)=sum_(sigma in frak(S)_d)c_sigma product_(i=0)^(d-1)X_(sigma(i)) $。
标准多项式为 $S_d=M_d(op("sgn"))$，其中 $S_2=lr([X_0,X_1])$。交换两个自变量使 $S_d$ 的值乘以相应符号，故有重复自变量时其值为零，且此结论不依赖特征。若 $d$ 个自变量由少于 $d$ 个元素线性张成，其值亦为零；因而秩小于 $d$ 的有限自由代数满足 $S_d=0$。恒等式 $S_d=0$ 还推出所有 $S_m=0$，其中 $m>=d$。

#theorem[Amitsur–Levitzki 定理][设 $I$ 为有限指标集且 $abs(I)=n$。对任意交换环 $R$，矩阵代数 $M_I(R)$ 满足 $S_(2n)=0$。若 $R$ 非平凡且 $n>=1$，则对 $1<=d$，$S_d=0$ 是 $M_I(R)$ 的恒等式当且仅当 $2n<=d$。]

#proof[令 $C=sum_(k=0)^(2n-1)X_k e_k$ 为外代数系数的矩阵，并置 $B=C^2$。顶次外幂恒等式表明 $C^(2n)$ 的矩阵元是 $S_(2n)(X)$ 乘以顶次外积，而 $B$ 位于交换的偶次外代数中。Rosset 的迹恒等式给出 $2 thin op("tr")(B^r)=0$，Newton 恒等式遂给出 $B^n=0$。先对整系数泛矩阵作无挠论证，再作基变换即可覆盖任意交换环；阶梯矩阵单位序列给出下界。]

特别地，非平凡交换环上 $M_n(R)$ 的最小首一整数多项式恒等式次数为 $2n$，其 PI 次数为 $n$。

若多项式常数项为零、所有取值均属于中心且不恒为零，则称其为中心多项式。令 $q_n$ 为如下 $n+1$ 元交换多项式：
$ q_n=product_(i=1)^(n-1)(t_0-t_i)(t_n-t_i) product_(i=1)^(n-1)product_(j=i+1)^(n-1)(t_i-t_j)^2 $。
若 $sigma$ 为 $n$ 个变量 $y$ 的循环移位，则 Formanek 多项式为
$ F_n(x;y)=sum_(k=0)^(n-1)q_n(x,sigma^k y) $。

#theorem[Formanek 中心多项式定理][对任意交换环 $R$ 和 $n>=1$，$F_n$ 在 $M_n(R)$ 中的所有取值均为标量矩阵。若 $K$ 为域，则其值域恰为全部标量矩阵，故 $F_n$ 是 $M_n(K)$ 的中心多项式；当 $k<n$ 时，它在 $M_k(R)$ 上恒为零。]

#proof[中心性先在泛矩阵上验证，继而适用于任意交换环。取特征多项式可分的矩阵及循环矩阵单位，所得值是非零判别式平方乘以单位矩阵；再利用对 $y$ 的多重线性性即可得到全部标量矩阵。秩小于 $n$ 时，相应的矩阵单位链不能贯穿所有位置，故多项式恒为零。]

部分线性化把具有单位最高次字系数的恒等式化为首一齐次多重线性恒等式，而后者在标量扩张下保持。Kaplansky 定理据此断言：左本原 PI 代数在其中心上有限维，单 PI 环是其中心上的有限维中心单代数；Levitzki 引理说明素 PI 代数的幂零理想为零。进一步，素 PI 代数的每个非零双边理想都含有非零中心元，这是 Rowen 定理。其 Posner 商把问题化为有限维中心单代数，再由 Formanek 多项式产生所需的中心元。

令 $T_m(R)$ 为 $m$ 阶上三角矩阵代数。其理想 $J_t$ 由所有在 $j<=i+t$ 时矩阵元为零的矩阵组成，满足
$ J_(t_1)J_(t_2) subset.eq J_(t_1+t_2+1) $，
且所有换位子属于 $J_0$，$J_(m-1)=0$。记自由代数中由全部换位子张成的双边理想为 $C$。

#theorem[Drensky 定理][设 $K$ 为无限域。对任意字母表 $X$，上三角矩阵代数的恒等理想满足 $"Id"_K(T_m(K))=C^m$。在可数字母表上，该 $T$-理想由 $m$ 个变量互不相交的二变量换位子之积生成。]

#proof[滤过理想包含关系表明 $C^m$ 中每个多项式都在 $T_m(K)$ 上消失。反向包含由无限域上的多重齐次分解、正规形及矩阵单位取值得到。]

无限域条件不可删除：在 $bb(F)_2$ 上，$x_0^2-x_0$ 是 $T_1(bb(F)_2)$ 的恒等式，却不属于换位子理想 $C$。

== 伪 MV 代数与单位区间表示

#definition[伪 MV 代数][设 $M$ 是有界分配格，并带加法幺半群结构、零元 $0$ 与最大元 $1$。若 $M$ 上有两个否定 $x^-$、$x^(tilde)$，满足 $x+1=1+x=1$、$1^-=1^(tilde)=0$，两种否定互为逆，并满足 Georgescu–Iorgulescu 的其余极小等式公理，则称 $M$ 为伪 MV 代数。定义强合取 $x dot.o y=(y^-+x^-)^(tilde)$；左、右蕴涵分别为 $x^-+y$ 与 $y+x^(tilde)$；左、右截断差分别为 $x dot.o y^-$ 与 $y^(tilde) dot.o x$；幂由 $x^0=1$、$x^(n+1)=x^n dot.o x$ 递归定义。]

对任意加法格序群 $G$ 及 $u>=0$，区间 $Gamma(G,u)=lr([0,u])$ 带典范的伪 MV 代数结构。交换情形与 MV 代数互相转化，布尔代数则给出对称的伪 MV 代数。若 $y dot.o x=0$，称部分和 $x+y$ 有定义。定义进位 $c(x,y)=x^(tilde tilde) dot.o y$；若 $a^(tilde) and b=0$，则称 $(a,b)$ 为好对。

#proposition[序、部分和与进位][自然序 $x<=y$ 等价于 $x^-+y=1$、$y+x^(tilde)=1$、$x dot.o y^-=0$、$y^(tilde) dot.o x=0$，或分别存在 $a,b$ 使 $x+a=y=b+x$。否定给出对偶序同构，强合取满足剩余伴随 $x dot.o y<=z <=> y<=x^-+z$。并、交可写成 $x or y=x+(x^(tilde) dot.o y)=(x dot.o y^-)+y$ 及 $x and y=x dot.o(x^-+y)=(x+y^(tilde)) dot.o y$。若 $x<=a+b$，则有 $a'<=a$、$b'<=b$ 使 $x=a'+b'$。部分和可左消去，并在链上严格单调；进位为零当且仅当相应部分和有定义，归一化 $(x+y,c(x,y))$ 产生好对并满足两条辫方程。]

若 $e+e=e$，则称 $e$ 为布尔元；这等价于强合取幂等及两种补关系。布尔元对加法与强合取均中心，布尔骨架构成布尔代数。任意布尔元给出典范同构 $M tilde.eq lr([0,e] times [0,e^-])$，且 $lr([e,1]) tilde.eq lr([0,e^-])$。

称 $r$ 为弱平方根，若 $r(x) dot.o r(x)=x$，且 $y dot.o y<=x => y<=r(x)$。若还满足 $r(x^-)=r(x)^-+r(0)$ 与 $r(x^(tilde))=r(0)+r(x)^(tilde)$，则称其为平方根；再满足 $r(0)=r(0)^-$ 时称为严格平方根。弱平方根唯一，是序嵌入并保交；平方根还保并，交换情形下两种平方根重合。令 $v=r(0)^- dot.o r(0)^-$，则 $v$ 为布尔元且 $r(x)=(x and v) or (r(x and v^-) and v^-)$。严格性等价于 $v=0$，也等价于每个元素均可写成有定义的部分二倍。有平方根的伪 MV 代数必对称；链上若有平方根，则它或为恒等且代数只有 $0,1$，或严格且二可分。

理想是向下封闭的加法子幺半群；主理想为 $chevron.l a chevron.r=lr(\{x in M | exists n in bb(N), x<=n thin a\})$。理想 $I$ 正规，若 $x dot.o y^- in I$ 当且仅当 $y^(tilde) dot.o x in I$。素理想是真理想，且由 $x and y in I$ 可推出 $x in I$ 或 $y in I$。可表示性要求所有素正规理想的交为 $\{0\}$；根理想是所有极大理想的交，其为零时称代数半单。

#theorem[理想、商与可表示性][理想按包含构成完备 Heyting 代数，生成算子与包含构成 Galois 插入。同余与正规理想之间有保包含的序同构；正规理想给出商代数、满射投影及泛分解，并满足第一与第四同构定理。任意理想 $I$ 与 $a in.not I$ 可由一个不含 $a$ 的素理想分离，故每个理想等于包含它的素理想之交；极大理想皆为素理想，真理想包含于极大理想。正规商是伪 MV 链当且仅当相应理想为素理想。代数可表示当且仅当到各素正规理想之商的典范评价同态为单射；可表示性对同构、子代数、直积、满同态像及正规商封闭，并蕴含根的唯一提取。交换伪 MV 代数与伪 MV 链均可表示。]

有限支撑序列 $(a_i)_(i in bb(N))$ 若满足 $a_i^(tilde) and a_(i+1)=0$，则称为好序列。好序列构成可消去、双侧可减的分配格幺半群，其 Ore 局部化给出泛幺元格序群。

#theorem[Dvurečenskij 表示定理][好序列幺半群的 Ore 局部化给出带强序单位 $u_M$ 的格序群 $G_M$，且每个伪 MV 代数均有典范同构 $M tilde.eq Gamma(G_M,u_M)$。任一同态 $M -> Gamma(H,v)$ 唯一延拓为保单位的格序群同态 $G_M -> H$。在强序单位条件下，$Gamma$ 函子给出格序群同态与伪 MV 代数同态之间的双射，并同样给出同构之间的双射。]

#proof[好序列幺半群的双侧消去与双侧减法给出 Ore 条件，故可作局部化；进位演算把相邻好对拼接成群中的分解，并验证单位区间上的运算。泛性质随即由局部化的泛性质得到。]

强序单位下，交换性、全序性与可表示性均在 $G$ 与 $Gamma(G,u)$ 之间相互反映。若元素的所有部分自然数倍均有定义，则称其为无穷小；仅以 $0$ 为无穷小元的代数称为 Archimedean。非平凡且仅有 $\{0\}$ 与 $M$ 两个理想的代数称为简单代数。

#corollary[Hölder 嵌入][简单伪 MV 代数恰为 Archimedean 伪 MV 链。此时加法交换，代数典范地成为 MV 代数，并存在唯一的单射同态进入 $Gamma(bb(R),1)$。若所有正规极大理想的交为零，则由各商到实单位区间的嵌入所组成的典范评价同态也是单射。]

对非平凡线性有序交换幺元格序群 $(H,u)$，强 $(H,u)$-完美代数由 $Gamma(H,u)$ 指标的纤维分解及强中心截面定义。表示定理表明，它恰为某个 $Gamma(H times_("lex") G,(u,0))$；强完美代数必对称。三元素 Łukasiewicz 链对称、Archimedean 且半单，但不可二分，也没有弱平方根；扭曲 Komori–Chang 代数非对称、非 Archimedean、不可表示，并含非正规理想。实单位区间可分且根唯一，其严格平方根为 $r(x)=(x+1)/2$；正仿射群的单位区间有弱平方根而无平方根，有理 Heisenberg 字典序链则有严格平方根。

== 二次代数的结构与迭代构造

#definition[二次代数][设 $R$ 为交换环，$a,b in R$。令
$ A_(a,b)=R[X]/(X^2-b X-a) $，
并以 $omega$ 记 $X$ 的像。每个元素唯一写成 $x+y omega$，乘法由
$ omega^2=a+b omega $ 决定。定义
$ T(x+y omega)=2x+b y, quad N(x+y omega)=x^2+b x y-a y^2, quad sigma(x+y omega)=(x+b y)-y omega. $
对每个 $z$ 有
$ z sigma(z)=N(z), quad z^2-T(z)z+N(z)=0. $
令
$ f_(a,b)(X)=X^2-b X-a, quad Delta_(a,b)=b^2+4a $；
后者称为判别式。以 $R[epsilon]/(epsilon^2)$ 表示对偶数代数。]

#lemma[范数形式与正则表示][范数 $N$ 给出乘法二次型，其极化双线性型为
$ B(u,v)=T(u sigma(v)) $。
在标准基 $(1,omega)$ 下，其 Gram 矩阵为
$ mat(delim: "(", 2, b; b, -2a) $，
行列式为 $-Delta_(a,b)$。因此极化形式非退化当且仅当判别式是正则元，即非零因子；它成为完美配对当且仅当判别式可逆。若 $2$ 可逆，则该二次型等距于
$ lr(chevron.l 1,-Delta_(a,b) chevron.r) $。
对 $z=x+y omega$，左乘的正则矩阵为
$ M_z=mat(delim: "(", x, a y; y, x+b y) $。
该表示忠实，且
$ op("tr")(M_z)=T(z), quad op("det")(M_z)=N(z), quad op("adj")(M_z)=M_(sigma(z)) $。
其特征多项式为 $X^2-T(z)X+N(z)$，故
$ z^(n+2)=T(z)z^(n+1)-N(z)z^n $。
若 $omega^n=x_n+y_n omega$，还有
$ x_n y_(n+1)-y_n x_(n+1)=(-a)^n $。]

#theorem[环上的结构定理][在任意交换环上，定义多项式可分当且仅当 $Delta_(a,b)$ 可逆。以下条件等价：$A_(a,b)$ 分裂为 $R times R$；存在 $e$ 满足 $T(e)=1$、$N(e)=0$；存在 $r,s in R$ 使
$ f_(a,b)=(X-r)(X-s), quad r-s in R^times $。
此时 $e$ 为幂等元，$sigma(e)=1-e$，并给出佩尔斯分解。代数同构于对偶数代数当且仅当
$ f_(a,b)=(X-r)^2 $，
等价于 $a=-r^2$、$b=2r$。若 $R$ 约化，则 $z$ 幂零当且仅当 $T(z)=N(z)=0$，且判别式正则时 $A_(a,b)$ 约化；若 $R$ 为整环，则 $A_(a,b)$ 为整环当且仅当范数形式没有非零零点。此外，对任意 $A_(a,b)$-模 $M$，在 $omega$ 处求值把 $R$-导子线性同构到 $omega-sigma(omega)$ 的零化子，故任意导子 $D$ 满足
$ Delta_(a,b)D(z)=0 $；
判别式可逆时导子只有零。]

#proof[恒等式 $(2X-b)^2-4f_(a,b)=Delta_(a,b)$ 给出可分性判据。由 $z^2-T(z)z+N(z)=0$ 可直接得到幂等元及佩尔斯投影；根的分解与分裂同构互相对应，而双根情形经平移生成元得到对偶数代数。幂零、约化与整环判据由坐标展开得到；导子的陈述则由在 $omega$ 处求值及乘法规则推出。]

#theorem[共轭、伽罗瓦理论与希尔伯特第九十定理][若 $z=x+y omega$，则
$ sigma(z)=z arrow.l.r.double b y=0 and 2y=0 $。
若判别式或 $2$ 正则，共轭的不动点子代数就是 $R$。每个 $R$-代数自同构由
$ omega arrow.r k+u omega $ 决定，其中 $u in R^times$，并满足
$ a=u^2a-u b k-k^2, quad b=u b+2k $。
在判别式非零的整环上，自同构只有恒等与共轭。每个二次域扩张均正规，判别式非零时为伽罗瓦扩张。令
$ U=lr(\{u in A_(a,b)^times | N(u)=1\}) $，
则
$ h:A_(a,b)^times -> U, quad h(u)=u sigma(u)^(-1) $。
若底环为域且定义多项式无根，则 $h$ 满射；在可分情形，$A_(a,b)^times/R^times$ 与 $U$ 同构。特征为 $2$ 且 $b != 0$ 时，缩放生成元给出
$ A_(a,b) tilde.eq A_(a/b^2,1) $；
后者为域当且仅当 $a/b^2$ 不在映射 $t arrow.r t^2+t$ 的像中，分裂当且仅当它在此像中。两个这样的代数 $A_(c,1)$、$A_(c',1)$ 同构当且仅当 $c+c'$ 属于该像。]

#proof[自同构由生成元的像决定，代入定义关系即得参数方程；在整环且判别式非零时，方程只有恒等与共轭两组解。希尔伯特第九十定理由秩二线性方程解出；特征二中的正规形来自生成元缩放，平移则给出同构判据。二次扩张的正规性与伽罗瓦判据由次数为二及判别式条件推出。]

设 $F$ 为含 $q$ 个元素的有限域。判别式为零当且仅当 $A_(a,b)$ 同构于对偶数代数；判别式非零时，它或者分裂，或者为域，且任意两个二次域扩张同构。在域情形有 $z^q=sigma(z)$，其固定点恰为 $F$；分裂情形有 $z^q=z$，对偶数情形中 $q$ 次幂消去幂零分量。范数及其在单位群上的限制满射，当且仅当代数约化或 $q$ 为偶数。域、分裂与对偶三种情形的单位群阶分别为 $q^2-1$、$(q-1)^2$ 与 $q(q-1)$，域情形的酉群阶为 $q+1$。

取 $R=bb(Z)$、$(a,b)=(1,1)$，则 $omega^n$ 的 $omega$-系数是第 $n$ 个斐波那契数。分裂复代数 $A_(1,0)$ 在 $2$ 可逆时经零坐标映射同构于 $R times R$，在 $2=0$ 时同构于对偶数代数。双复代数是两个 $A_(-1,0)$ 的张量积，具有基 $(1,i,j,i j)$；三个符号共轭组成克莱因四元群，四重范数判别单位，判别式可逆时佩尔斯分解给出两个 $A_(-1,0)$ 的乘积。在 $bb(R)$ 上它同构于 $bb(C) times bb(C)$，坐标点积给出完备欧氏结构，乘法满足尖锐估计
$ norm(x y)<=sqrt(2)norm(x)norm(y) $，
且指数级数无条件可和并满足
$ op("exp")(w_1+w_2)=op("exp")(w_1)op("exp")(w_2) $。
双双曲代数是分裂复代数的再次迭代，具有基 $(1,j_1,j_2,j_3)$，其中 $j_1^2=j_2^2=j_3^2=1$、$j_1j_2=j_3$；当 $2$ 可逆时，零坐标给出它与 $R^4$ 的同构。

== 架、拟群及其表示

#definition[左分配系、架与拟群][设 $S$ 带二元运算 $x t r i a n g l e r i g h t y$。若 $ x t r i a n g l e r i g h t (y t r i a n g l e r i g h t z)=(x t r i a n g l e r i g h t y) t r i a n g l e r i g h t (x t r i a n g l e r i g h t z) $，则称 $S$ 为左分配系；若每个左平移 $L_x$ 均为双射，则称 $S$ 为架；若再有 $x t r i a n g l e r i g h t x=x$，则称 $S$ 为拟群。保持运算的映射称同态，双射同态称同构。]

右作用约定由 $x t r i a n g l e r i g h t_R y=y t r i a n g l e r i g h t_L x$ 与左作用约定互化，两者的范畴同构。平凡性要求 $x t r i a n g l e r i g h t y=y$；对合性要求每个 $L_x$ 为对合；中置性由 $ (x t r i a n g l e r i g h t y) t r i a n g l e r i g h t (z t r i a n g l e r i g h t w)=(x t r i a n g l e r i g h t z) t r i a n g l e r i g h t (y t r i a n g l e r i g h t w) $ 刻画。忠实性要求从 $x$ 到 $L_x$ 的映射单射；连通性与齐次性分别要求 $op("Inn")(R)$ 与 $op("Aut")(R)$ 在非空载体上传递；拉丁性要求各右平移 $R_y(x)=x t r i a n g l e r i g h t y$ 双射。内自同构生成 $op("Aut")(R)$ 的正规子群，拟群与同态构成具体范畴。

群 $G$ 给出共轭拟群 $x t r i a n g l e r i g h t y=x y x^(-1)$、$n$ 重共轭拟群 $x^n y x^(-n)$ 及核心拟群 $x y^(-1)x$。左模上的 Alexander 拟群由 $x t r i a n g l e r i g h t y=t y+(1-t)x$ 给出，群上的广义 Alexander 拟群由 $x t r i a n g l e r i g h t y=phi(y x^(-1))x$ 给出，二面体拟群则为 $x t r i a n g l e r i g h t y=2x-y$。若 $phi$ 逐点固定子群 $H$，则陪集上的 Joyce 运算为 $ (a H) t r i a n g l e r i g h t (b H)=a phi(a^(-1)b)H $。中置目标使同态集逐点成为架或拟群；整数迭代运算为 $x t r i a n g l e r i g h t_n y=L_x^n(y)$。

子分配系、子架和子拟群按包含构成完备格，闭包、像与原像均具有通常的泛性质。

#lemma[有限性相容][架同态自动保持逆作用。有限架的有限子分配系自动是子架，有限架上的分配系同余自动是架同余；无限平移架说明这两项有限性假设均不可删去。]

同态核给出同余，商映射具有泛性质，第一同构定理把核商等同于像。收缩同余识别具有相同左平移的元素；非平凡架为单架当且仅当只有相等与全等同余，故单拟群或者忠实，或者为二元平凡拟群。最小生成同余给出呈示架，自由架再模去幂等关系得到自由拟群。中置化、交换化和平凡化是相应的泛商，其中平凡化同构于内自同构轨道集上的平凡拟群。强补子架的补集仍为子架，逆极限是直积中的子拟群。

#theorem[包络群与齐次表示][对任意架 $R$，存在由生成元 $iota(x)$ 及关系 $ iota(x t r i a n g l e r i g h t y)=iota(x)iota(y)iota(x)^(-1) $ 刻画的群 $E(R)$，并给出到共轭拟群的同态的泛性质。典范作用 $E(R) arrow.r op("Aut")(R)$ 的像为 $op("Inn")(R)$，且 $ op("Ab")(E(R)) tilde.eq bb(Z)^((R/op("Inn")(R))) $；连通时右端为 $bb(Z)$。架在范畴 $cal(V)$ 中的表示范畴与 $E(R)$ 的作用范畴等价。若传递子群 $G$ 被 $L_(x_0)$ 规范化，则相应拟群同构于 $cal(Q)(G,H,phi)$，其中 $H$ 是 $x_0$ 的稳定子，$phi$ 由 $L_(x_0)$ 的共轭给出。每个架还经 $E(R)$ 同构于一个增广架。]

加法及模 Alexander 拟群的典范包络映射均为单射；自由架的包络群是自由群，自由拟群嵌入自由群的共轭拟群。

交叉辫 $c(x,y)=(x t r i a n g l e r i g h t y,x)$ 是 Yang--Baxter 方程的解当且仅当原运算左分配，非退化性则等价于每个左平移双射。设 $A$ 为加法阿贝尔群；映射 $phi:S times S arrow.r A$ 是架二上闭链，当且仅当 $ phi(x,y t r i a n g l e r i g h t z)+phi(y,z)=phi(x t r i a n g l e r i g h t y,x t r i a n g l e r i g h t z)+phi(x,z) $。拟群二上闭链还要求 $phi(x,x)=0$，上边缘由 $(delta gamma)(x,y)=gamma(x t r i a n g l e r i g h t y)-gamma(y)$ 给出。取上闭链模上边缘得到二阶上同调。链复形由 $d_2(x,y)=(x t r i a n g l e r i g h t y)-y$ 及 $ d_3(x,y,z)=(x,y t r i a n g l e r i g h t z)+(y,z)-(x t r i a n g l e r i g h t y,x t r i a n g l e r i g h t z)-(x,z) $ 给出；模去对角退化链后得到拟群二阶同调。

#theorem[上同调、扩张与同调][扭曲运算 $ (x,a) t r i a n g l e r i g h t_(phi) (y,b)=(x t r i a n g l e r i g h t y,b+phi(x,y)) $ 左分配当且仅当 $phi$ 是架二上闭链；其成为拟群运算当且仅当 $phi$ 在对角线上为零。两个上闭链扩张由规范双射同构，当且仅当相应上闭链之差为上边缘。满射架同态的各纤维等势时，它同构于一个动力学上闭链扩张。上同调与同调之间有典范 Kronecker 配对。若为每个内自同构轨道选取代表元 $x_(cal(O))$，并令 $epsilon$ 为把每个生成元映到 $1$ 的增广，则 $ H_2^Q(Q) tilde.eq plus.o.big_(cal(O) in Q/op("Inn")(Q)) op("Ab")(op("Stab")_(E(Q))(x_(cal(O))) inter op("ker")(epsilon)) $；连通时直和只有一项。]

#proof[包络群由自由群按共轭关系取商得到，其泛性质同时给出函子性、增广作用及表示范畴的等价。阿贝尔化中共轭消失，生成关系恰好按内自同构轨道合并。Joyce 表示取稳定子，并以 $L_(x_0)$ 的共轭定义陪集上的自同构。展开扭曲运算可得上闭链条件，规范变换正是纤维坐标的改变。链复形计算给出 Kronecker 配对，轨道稳定子公式则由二闭链在各轨道上的稳定子分量得到。]

有限连通拟群的各左平移具有相同循环型，Hayashi 条件等价于这些左平移具有正则循环。在四元二面体拟群 $R_4$ 上，存在非上边缘的二元系数拟群二上闭链，故相应二阶上同调与同调均非平凡；对应的动力学扩张不可分裂。

#corollary[有限循环型][若有限连通拟群的循环长度型严格递增，则它为拉丁拟群。若两个子集覆盖整个循环长度型，则它们的最小公倍数必有一个整除另一个。特别地，循环长度型为 $lr([1,1,l])$ 且 $l>=3$ 时，必有 $l=4$。]

== 量子格、动量映射与形变量子化

#definition[量子格、核与余量子格][设 $Q$ 为带结合乘法的完全格。若左、右乘法均与任意上确界分配，则称 $Q$ 为量子格；不要求对合。态射保持任意上确界和乘法，同构还保持且反映次序，子量子格是非空且对任意上确界和乘法封闭的子集。核 $j$ 是扩张、单调、幂等并满足 $j(a)*j(b) <= j(a*b)$ 的映射。若每个满态射或为双射，或其目标只有一个元素，则称 $Q$ 单纯。将上确界换成下确界得到余量子格，序对偶给出两者的态射与同构。余核是收缩、单调、幂等且满足 $sigma(a*b) <= sigma(a)*sigma(b)$ 的映射，其不动点像仍为余量子格。]

#theorem[核商表示定理][若 $j$ 为量子格核，则
$ j(j(a)*j(b))=j(a*b) $.
因而其不动点集按继承次序及乘法 $j(a*b)$ 构成量子格，映射 $q arrow.r.bar j(q)$ 是满态射。若 $k:Q -> S$ 为满量子格态射，记 $k^R$ 为其右伴随，则 $j(q)=k^R(k(q))$ 定义 $Q$ 上的核，并且
$ S arrow.l.r.double lr(\{x in Q | j(x)=x\}) $.]

#proof[由 $a <= j(a)$、乘法的单调性及核不等式，可在 $j(j(a)*j(b))$ 与 $j(a*b)$ 之间作双向比较。满态射的右伴随给出相应的闭包核，其不动点商由 $k$ 的值域识别。]

对完全格 $L$，保任意上确界的自同态 $op("SupEnd")(L)$ 关于复合构成含幺量子格，Paseka 定理断言它是单纯的；阈值与阶梯自同态的矩阵单位式分离律是证明的关键。每个量子格都可经单位化后的左作用嵌入这样的含幺自同态量子格。保下确界的自同态由序对偶给出余量子格；非平凡完全格上，全体单调自同态关于复合则不构成量子格。

#definition[量子动量映射与泊松括号][设 $R$ 为交换环，$L$ 为李 $R$-代数，$A$ 为含幺结合 $R$-代数，并设 $rho:L -> op("Der")_R(A)$ 为导子作用。不变元构成子代数
$ A^L=lr(\{a in A | forall x in L, rho(x)(a)=0\}) $.
量子动量映射是关于换位子李括号的同态 $Phi:L -> A$，满足
$ Phi(x)*a-a*Phi(x)=rho(x)(a) $.
在交换 $R$-代数 $P$ 上，代数泊松括号是 $R$-双线性映射 $B$，满足
$ B(f,f)=0 $、
$ B(f,B(g,h))+B(g,B(h,f))+B(h,B(f,g))=0 $
以及
$ B(f,g*h)=B(f,g)*h+g*B(f,h) $.
若 $rho:L -> op("Der")_R(P)$，经典余动量映射是 $R$-线性映射 $mu:L -> P$，满足
$ B(mu(x),mu(y))=mu(lr([x,y])) $ 与 $ B(mu(x),f)=rho(x)(f) $.]

交换目标上的量子动量映射存在当且仅当导子作用为零。若代数同态 $U(L) -> A$ 限制为量子动量映射，则它把 $op("Z")(U(L))$ 映入 $op("Z")(A^L)$。泊松代数中，哈密顿导子的换位子仍是哈密顿导子，泊松中心是其核；泊松理想诱导商括号，理想化子给出 Marsden–Weinstein–Meyer 约化。经典余动量映射生成的零层理想是余各向同性的，其理想化子恰由模该理想不变的可观测量组成。对称代数 $op("Sym")_R(L)$ 上存在唯一的 Lie–Poisson 括号，它在生成元上还原李括号，标准嵌入是对伴随导子作用的余动量映射。

设 $pi:A -> P$ 为满 $R$-代数同态，$P$ 交换，$h$ 为 $A$ 的中心元，左乘 $h$ 单射，且
$ op("ker") pi=op("span") lr(\{h\}) $；
称此为参数 $h$ 的中心正则量子化。$h$-缩放量子动量映射是满足
$ Phi(x)*Phi(y)-Phi(y)*Phi(x)=h*Phi(lr([x,y])) $
及
$ Phi(x)*a-a*Phi(x)=h*rho(x)(a) $
的线性映射。

#theorem[半经典极限][每个换位子可唯一除以 $h$，所得映射下降为 $P$ 上的 Poisson 括号
$ lr(\{pi(a),pi(b)\})=pi(delta_h(a,b)) $.
若 $rho(x)(h)=0$，则导子作用下降为 $P$ 上的作用；此时 $h$-缩放量子动量映射经 $pi$ 约化后成为经典余动量映射。任意李代数 $L$ 的 PBW Rees 生成元映射是缩放量子动量映射；若 $L$ 作为 $R$-模自由，则参数置零给出 $op("Sym")_R(L)$ 的中心正则量子化，其半经典括号正是 Lie–Poisson 括号，下降作用正是伴随作用。]

#proof[$P$ 的交换性与核条件保证换位子属于 $h A$，而左乘 $h$ 的单射性给出唯一商。Jacobi 恒等式与 Leibniz 法则在除以 $h$ 并模去 $h$ 后保留；Rees 代数的结论由 PBW 定理及其置零特殊化得到。]

设 $c_n$ 为交换代数 $P$ 上的 $R$-双线性上链，其中 $c_0$ 是普通乘法，高阶上链在任一自变量为 $1$ 时为零，并逐阶满足 Gerstenhaber 结合恒等式。它们定义形式星积代数 $cal(F)(c)$；其一阶反对称括号为 $c_1(a,b)-c_1(b,a)$。若每个 $c_n$ 对两个变量都是有限阶微分算子，则称星积为双微分的。把形式参数记为 $h$，若 $h f in S$ 蕴含 $f in S$，则称 $R[X]$-子代数 $S$ 为 $h$-饱和的。常数项映射本身是参数 $h$ 的中心正则量子化。

#theorem[形式星积的饱和商][设 $S$ 含有全部常数级数。常数项映射在 $S$ 上的限制是中心正则量子化，当且仅当 $S$ 是 $h$-饱和的；等价地，诱导映射
$ S "/" h S -> P $
为双射，因而给出 $R$-代数同构。]

#proof[限制映射的核显然包含 $h S$。反向包含恰由饱和条件得到，因此核等于 $h S$；满射性来自常数级数，而 $h$ 的中心性与非零因子性质给出量子化条件。]

泊松代数 $(P,B)$ 的包络代数 $U(P,B)$ 是由两份 $R$-线性拷贝 $m,h$ 生成的结合含幺代数，满足
$ m(a)*m(b)=m(a*b),quad m(1)=1,quad h(B(a,b))=h(a)*h(b)-h(b)*h(a), $
$ h(a*b)=m(b)*h(a)+m(a)*h(b),quad h(a)*m(b)=m(B(a,b))+m(b)*h(a). $

#theorem[泊松包络代数的泛性质][对任意结合含幺 $R$-代数 $A$，$R$-代数同态 $U(P,B) -> A$ 与满足上述关系的 $R$-线性映射对 $(m,h)$ 一一对应；这样的对应在泊松代数同态下具有函子性。]

#proof[将自由代数模去所列关系即得到生成元上的泛性质；结构归纳保证在两份生成拷贝上相等的同态处处相等。]

其正则表示把 $m(a)$ 送到左乘 $a$，把 $h(a)$ 送到哈密顿导子。对自由泊松代数，元素 $m(a)h(x_1) dots.h h(x_n)$ 给出 PBW 型基；零括号时包络代数交换，而单生成元自由泊松代数的包络代数同构于两个变量的多项式代数。

== 量子矩阵、辫化结构与有理 qKZ 方程

设 $R$ 为交换环，$q in R^times$。

#definition[量子矩阵代数][在任一 $R$-代数中，称四元组 $(a,b,c,d)$ 为量子矩阵四元组，若
$ a b=q b a, quad a c=q c a, quad b d=q d b, quad c d=q d c, quad b c=c b, quad a d-d a=(q-q^(-1))b c. $
量子矩阵代数是由这些关系给出的迭代 Ore 扩张
$ M_q(2;R)=(R[b,c][a;sigma_a,0])[d;sigma_d,delta_d]. $
其量子行列式定义为 $op("det")_q=a d-q b c$。]

#theorem[量子矩阵与量子特殊线性群][该代数具有上述关系的商表示与泛性质，并具有 PBW 基
$ lr(\{b^i c^j a^m d^n | (i,j,m,n) in bb(N)^4\}). $
矩阵乘法型余乘由
$ Delta(a)=a times.o a+b times.o c, quad Delta(b)=a times.o b+b times.o d, quad Delta(c)=c times.o a+d times.o c, quad Delta(d)=c times.o b+d times.o d $
给出，余单位取单位矩阵的四个元素。它们使 $M_q(2;R)$ 成为双代数，并使量子平面成为右余模代数。量子行列式是中心群样元，满足 Laplace 余子式恒等式；商代数
$ "SL"_q(2;R)=M_q(2;R)/lr((op("det")_q-1)) $
是 Hopf 代数，并对行列式为一的四元组具有泛性质。当 $q^2!=1$ 时，其平方对极不是恒等映射。]

#proof[两次 Ore 扩张给出商表示、PBW 基及生成元上的唯一延拓。余乘、余单位和量子平面的余作用直接由矩阵乘法关系验证；量子行列式的中心性、群样性及其商代数的 Hopf 结构来自余子式恒等式。平方对极可写成对角生成元的缩放，故在 $q^2!=1$ 时非平凡。]

再设 $K$ 为交换环，$A$ 为含幺结合 $K$-代数，并假定所出现的标量均可逆。

#definition[Yang 有理 $R$ 矩阵][设 $I$ 为指标集，$rho:S_I -> A^times$ 为对称群的表示。令 $P_(a b)$ 为换位 $(a,b)$ 的像，定义
$ R_(a b)(u;eta)=(u+eta)^(-1)lr((u dot 1+eta dot P_(a b))). $
其归一化形式取 $eta=1$。]

换位元满足对合性、不相交支撑交换性及辫关系。有理 $R$ 矩阵关于两条腿对称，在谱零点退化为换位元，并满足酉性
$ R_(a b)(u;eta)R_(a b)(-u;eta)=1. $
若 $P_(a b)!=1$、$eta!=0$ 且分母非零，则
$ R_(a b)(u;eta)R_(a b)(v;eta)=1 arrow.l.r.double u+v=0. $
不相交支撑上的矩阵彼此交换，并满足加法参数、谱差及杂质形式的 Yang–Baxter 方程。

范畴化地，若幺半范畴中的自同构 $c:X times.o X -> X times.o X$ 满足
$ c_(12)c_(23)c_(12)=c_(23)c_(12)c_(23), $
则其在张量幂上的局部交叉给出辫群表示
$ B_n -> op("Aut")(X^(times.o n)). $
若 $c^2$ 为恒等映射，所得表示下降为对称群表示；辫化幺半范畴中的自身辫化以及线性 $R$ 矩阵均给出相应塔结构。

对角型辫化矩阵 $Q$ 给出多阶双特征 $chi_Q$，并在 Nichols 代数 $cal(B)(Q)$ 上诱导辫化交换子
$ [x,y]_c=x y-chi_Q(d_1,d_2)y x $
其中 $x,y$ 分别齐次于次数 $d_1,d_2$。它满足辫化 Leibniz 规则和结合缺陷公式；当 $chi_Q(d_1,d_2)chi_Q(d_2,d_1)=1$ 时还满足颜色 Jacobi 恒等式。由一次生成元经此交换子生成的最小子模称为 Nichols 辫化李代数。域上 Nichols 代数有限维时，该李代数亦有限维；在特征零且某个 $q_(i i)=1$ 并具有非平凡相互辫化时，它反而无限维。

设 $T$ 为加法交换群，$V=K^M$。二点算子可嵌入 $V^(times.o N)$ 的任意两条腿，支撑不相交的嵌入彼此交换。差型 $R$ 矩阵满足酉性 $R(d)R^((21))(-d)=1$，而差型 Yang–Baxter 方程可提升到任意三条不同的腿。固定一条腿并将其余因子按指定次序排列，得到 qKZ 传输算子 $Z_j(w;kappa)$；左右移动参数拼接后得到双手征形式。

在 Yang 有理情形，以位点 $0$ 为杂质位点，粒子位点为 $1,dots,N$。令
$ M_j(u;u_0,kappa)=product_(k>j)R_(j+1,k+1)(u_j-u_k-kappa;eta) R_(j+1,0)(u_j-u_0;eta) product_(k<j)R_(j+1,k+1)(u_j-u_k;eta), $
其中乘积按粒子指标递增排列。

#theorem[qKZ 零曲率与有理单值关系][若 $R$ 满足差型 Yang–Baxter 方程，则任意不同位点上的传输算子满足离散零曲率关系；双手征形式及其左右手部分分别满足相应移位关系。对 Yang 有理 $R$ 矩阵，在所有分母非零时有
$ M_i(u-kappa e_j)M_j(u)=M_j(u-kappa e_i)M_i(u). $
二粒子逆命题表明，在非退化配置下，交换关系反过来迫使相应的谱移恒等式成立。]

#proof[腿嵌入将三项 Yang–Baxter 恒等式搬运到任意三条腿。将有序积在指标 $i,j$ 处分拆后，列表交织关系逐次交换各 $R$ 因子，边界因子则由不相交支撑处理；二粒子情形归结为单个 $R$ 矩阵乘积的精确逆命题。]

一般六顶点矩阵由三个 Boltzmann 权确定，对腿交换不变，乘积仍为六顶点型，并具有精确的归一化 Yang–Baxter 多项式判据。双曲与三角 XXZ 矩阵是其特例；经谱规范变换和腿翻转后，它们与 $U_q(frak(s l)_2)$ 基本模上的 Baxter 化算子相接。

XXX 链中，Pauli 点积等于 $2P_(i j)-1$，总自旋生成元及全局自旋翻转均与之交换。其有理矩阵为 $(u-c)^(-1)(u dot 1-c dot P_(i j))$，多项式 Yang–Baxter 方程精确等价于 $c^2(u+w-v)=0$；相应 Cayley 自旋交换矩阵对实耦合满足酉性。Lax 矩阵的 RTT 关系、子链单值矩阵和辅助空间迹恒等式给出代数 Bethe 构造。格点可和性与一致优超级数保证离壳 Bethe qKZ 向量在非共振域内全纯；该向量满足循环移位方程和 qKZ 差分方程，而转移算子彼此交换并可分解为有序 $R$ 矩阵积。

== 量子代数、椭圆动力学 R 矩阵与可积模型

设 $R$ 为交换半环，$Q=(q_(i j))$ 为 $n$ 阶参数矩阵。量子仿射空间 $cal(O)_Q$ 以有序单项式 $e_alpha$ 为基，乘法由
$ e_alpha e_beta = product_(i<j) q_(i j)^(alpha_j beta_i) e_(alpha+beta) $
给出。若 $Q$ 乘法反对称，即 $q_(i i)=1$ 且 $q_(i j)q_(j i)=1$，则坐标满足 $x_j x_i=q_(i j)x_i x_j$；有序单项式给出 PBW 分解和泛性质，总次数给出 $bb(N)$ 分次，全 $1$ 参数恢复多项式代数。再取 $q in R^times$，量子环面以 Laurent 单项式 $e_(a,b)=x^a y^b$ 为基，并令
$ e_(a,b)e_(c,d)=q^(b c)e_(a+c,b+d). $
所有单项式均可逆，$deg e_(a,b)=a-b$ 给出 $bb(Z)$ 分次，常数项是对称迹。

#definition[奇 Riemann theta 函数与椭圆 R 矩阵][设 $K$ 为交换环。函数 $theta:K->K$ 称为奇 Riemann theta 函数，若 $theta(0)=0$、$theta(-u)=-theta(u)$，并满足 Riemann 三项加法恒等式。对 $epsilon in lr(\{1,-1\})$，令
$ B_epsilon(u,t)=frac(theta(u)theta(t+epsilon),theta(u+1)theta(t)), quad C(u,t)=frac(theta(1)theta(t+u),theta(u+1)theta(t)). $
对称 JMO 辫子矩阵 $R^"br"_epsilon(u,s)$ 的作用为
$ R^"br"_epsilon(u,s)(e_i times.o e_j)=cases(e_i times.o e_j & "若" i=j, C(u,s_j-s_i)e_i times.o e_j+B_epsilon(u,s_i-s_j)e_j times.o e_i & "若" i!=j). $
按有序指标取归一化 Boltzmann 权所得的矩阵记为 $overline(R)(u,s)$。]

#definition[反射方程代数][设 $R_0$ 为交换环，$q in R_0^times$，$A$ 为结合 $R_0$-代数。Drinfeld Hecke 矩阵为
$ R=sum_(i<j)(q-q^(-1))E_(i i) times.o E_(j j)+sum_(i,j)q^(delta_(i j))E_(i j) times.o E_(j i). $
对 $A$ 上的 $n$ 阶矩阵 $L$，令 $L_1=L times.o I$；若
$ R L_1 R L_1=L_1 R L_1 R, $
则称 $L$ 为反射矩阵。普适反射方程代数 $cal(A)(R,n)$ 是由矩阵元 $l_(i j)$ 生成的自由结合代数对上述逐项关系的商。]

在 $n$ 重张量空间取最高 $q$-外向量
$ omega_n=sum_(sigma in S_n)(-q)^(op("ell")(sigma)) times.o.big_(k=1)^n e_(sigma(k)). $
以相邻 Hecke 算子递推 $L_(overline(k+1))=R_(k,k+1)L_(overline(k))R_(k,k+1)^(-1)$，所得有序辫子乘积作用于 $omega_n$ 后取恒等多指标处的分量，再乘 $q^(-n(n-1))$，定义 $op("det")_q(L)$。对任意子集及方阵族，分别以自由代数商定义普适非交换局部化与 Cohn 矩阵局部化；应用于 $cal(A)(R,n)$ 即得到局部化反射方程代数。

设 $iota$ 为有限指标集。多重 $frak("sl")_2$ 的泛包络代数可递归分解为张量积，第 $j$ 个站点的生成元满足
$ [S_j^z,S_j^+]=S_j^+, quad [S_j^z,S_j^-]=-S_j^-, quad [S_j^+,S_j^-]=2S_j^z, $
不同站点的生成元两两交换。非齐次 Gaudin Lax 矩阵 $cal(T)(u)$ 的代表元为
$ cal(T)_(11)(u)=alpha+sum_j frac(2u^2,u^2-epsilon_j^2)S_j^z, quad cal(T)_(12)(u)=u beta+sum_j frac(2u epsilon_j,u^2-epsilon_j^2)S_j^+. $
代数转移矩阵为 $tau(u)=sum_(a=1)^2 sum_(b=1)^2 cal(T)_(a,b)(u)cal(T)_(b,a)(u)$。

在普适 Laurent 环 $bb(Z)[T,T^(-1)]$ 中记量子整数为 $[r]_v$，并考虑其在域参数 $q$ 下的对称模型及环参数 $delta$ 下的 Chebyshev 模型。量子阶乘的商给出高斯二项式；对称量子 Catalan 数定义为
$ C_n(v)=T^n mat(delim: "[", 2 n; n)_v-T^(n+1)mat(delim: "[", 2 n; n+1)_v. $
量子阶数是使相应量子整数消失的最小正整数，不存在时取无穷。

#theorem[椭圆 R 矩阵的恒等式与性质][在任意域上，三项加法公式给出
$ theta(u+v)theta(u-v)theta(w)^2=theta(u+w)theta(u-w)theta(v)^2-theta(u)^2theta(v+w)theta(v-w), $
且四项 Fay 恒等式在特征 $2$ 下仍然成立。对任意奇 theta 函数及 $epsilon in lr(\{1,-1\})$，$R^"br"_epsilon$ 满足辫子型动力学 Yang–Baxter 方程，冰规则算子的三重张量嵌入保持颜色多重集。归一化矩阵满足冰规则、权守恒和平移不变性；在有关 theta 因子非零时，
$ overline(R)(0,s)=P, quad overline(R)(u,s)overline(R)^(21)(-u,s)=I, $
且无条件地有 $overline(R)(u,s)^T=overline(R)(u,-s)$。]

#proof[将三重张量空间按颜色多重集分解，冰规则把每个纤维化为二色或三色标量恒等式，再分别使用 Fay 与 Weierstrass 公式。初始条件、权守恒和酉性由 Boltzmann 权直接计算。]

#theorem[Gaudin 模型的可积性][Skrypnyk–Links 非反对称经典 $r$ 矩阵满足修正经典 Yang–Baxter 方程，并与边界矩阵 $cal(J)(u)$ 线性相容。Lax 矩阵满足
$ [cal(T)_1(u),cal(T)_2(v)]=[cal(T)_2(v),r_(12)(u,v)]-[cal(T)_1(u),r_(21)(v,u)]. $
由代数转移矩阵的系数得到的 Gaudin Hamilton 量两两交换。]

#proof[将 Lax 交换关系与 $r$ 矩阵的修正经典 Yang–Baxter 方程组合，边界项在转移矩阵的相应系数中相消，从而得到 Hamilton 量的交换性。]

#theorem[量子整数、高斯二项式与 Catalan 数][对域上的对称模型，恒有
$ [r]_{-q}=-(-1)^r[r]_q, quad [a b]_q=[a]_q[b]_(q^a), $
以及 d'Ocagne 恒等式和 Clebsch–Gordan 乘积公式
$ [a]_q[b+c]_q-[b]_q[a+c]_q=[a-b]_q[c]_q, quad [m]_q[r]_q=sum_(k=0)^(m-1)[r-m+1+2k]_q. $
Chebyshev 模型满足 Cassini 恒等式及强整除关系
$ chevron.l [m]_delta,[n]_delta chevron.r=chevron.l [op("gcd")(m,n)]_delta chevron.r. $
若量子阶数为 $ell$，则 $[n]_delta=0$ 当且仅当 $ell divides n$。普适高斯二项式的系数非负且回文，其支集满足 $abs(m)<=k(n-k)$，并具有 Kummer 分圆分解；根单位处的消失由余数进位条件刻画。量子 Catalan 数满足
$ [n+1]_v C_n(v)=mat(delim: "[", 2 n; n)_v, $
在 $T$ 与 $T^(-1)$ 互换下不变，属于 $bb(Z)[T+T^(-1)]$，并在 $T=1$ 时恢复经典 Catalan 数。]

#proof[先在普适 Laurent 环中证明代数恒等式、三角正交关系和分圆分解，再作参数特化。高斯二项式反演给出 Catalan 吸收式，根单位判据则由分圆因子的重数直接得到。]

#theorem[反射方程代数的结构][Drinfeld 矩阵满足
$ R^2=(q-q^(-1))R+I, quad R_(12)R_(23)R_(12)=R_(23)R_(12)R_(23). $
生成矩阵满足反射方程，并给出 $cal(A)(R,n)$ 的泛性质。若可逆矩阵 $T$ 满足 RTT 关系，且反射矩阵 $K$ 的元素与 $T,T^(-1)$ 的元素交换，则 $T K T^(-1)$ 仍为反射矩阵。二阶与三阶情形中，Pyatov 的 $6$ 条与 $36$ 条有序直化关系分别等价于反射方程。标量局部化与 Cohn 矩阵局部化均保持相应泛性质和中心元，局部化后的生成矩阵仍满足反射方程。辫子外行列式具有函子性，$op("det")_q(I)=q^(-n(n-1))$，并在 $n=0,1,2,3$ 时位于普适代数的中心；特别地，
$ op("det")_q(L)=L_(00)L_(11)-L_(01)L_(10)-(q-q^(-1))q^(-1)L_(00)^2 quad (n=2). $]

#proof[Hecke 关系直接给出辫子关系；RTT 共变性由代入反射关系验证，局部化结论来自泛性质。PBW 等价性由逐项直化得到，而最高 $q$-外向量是相邻 Hecke 算子的共同特征向量，由此推出辫子行列式的中心性。]

例如，恒等函数以及实、复正弦函数都是奇 Riemann theta 函数，而 $u mapsto u^3$ 在 $bb(Q)$ 上不满足加法恒等式。参数 $q=-1$ 的量子环面非交换。量子环面还给出具有可逆矩阵元的二阶、三阶反射矩阵表示；对二阶生成元 $l_(01)$ 作局部化所得代数非平凡。在 $q=i$ 时，高斯二项式满足 $mat(delim: "[", 4; 2)_i=2$、$mat(delim: "[", 4; 1)_i=0$，且 $C_2(i)=-2$。

== 量子包络代数 $U_q(frak("gl")_2)$、FRT 呈示与 $U_q(frak("sl")_2)$

#definition[量子包络代数及其 Hopf 结构][设 $bb(k)$ 为域，$q in bb(k)$。代数 $U_q(frak("gl")_2)$ 由 $E,F,K_1,K_1^{-1},K_2,K_2^{-1}$ 生成，满足
$ K_i thin K_i^{-1}=K_i^{-1} thin K_i=1,quad K_1 thin K_2=K_2 thin K_1, $
$ K_1 thin E=q thin E thin K_1,quad K_1 thin F=q^{-1} thin F thin K_1,quad K_2 thin E=q^{-1} thin E thin K_2,quad K_2 thin F=q thin F thin K_2, $
$ E thin F-F thin E=frac(K_1 thin K_2^{-1}-K_1^{-1} thin K_2,q-q^{-1}). $
记
$ Omega_1=K_1 thin K_2,quad Omega_2=F thin E+frac(q thin K_1 thin K_2^{-1}+q^{-1} thin K_1^{-1} thin K_2,(q-q^{-1})^2). $
中心商
$ overline(U)_q=U_q(frak("gl")_2)/lr(chevron.l K_1 thin K_2-1 chevron.r) $
中 $K_2=K_1^{-1}$；由 $E,F,K_1 thin K_2^{-1},K_1^{-1} thin K_2$ 生成的子代数给出量子 $frak("sl")_2$。其 Hopf 映射定义为
$ Delta(E)=E times.o 1+K_1 thin K_2^{-1} times.o E,quad Delta(F)=F times.o K_1^{-1} thin K_2+1 times.o F,quad Delta(K_i)=K_i times.o K_i, $
$ epsilon(E)=epsilon(F)=0,quad epsilon(K_i)=epsilon(K_i^{-1})=1, $
$ S(E)=-K_1^{-1} thin K_2 thin E,quad S(F)=-F thin K_1 thin K_2^{-1},quad S(K_i)=K_i^{-1}. $
]

该呈示具有泛性质：满足定义关系的六元组唯一诱导代数同态，同态由 $E,F,K_1,K_2$ 上的值决定，代数归纳将验证归约到生成元及加法、乘法。符号特征把 $E,F$ 送到 $0$，把 $K_i,K_i^{-1}$ 送到 $-1$，故代数对任意参数非平凡。当 $q != 0$ 且 $q-q^{-1} != 0$ 时，基本二维表示由 $E arrow.r E_(0 1)$、$F arrow.r E_(1 0)$、$K_1 arrow.r op("diag")(q,1)$、$K_2 arrow.r op("diag")(1,q)$ 给出。

#definition[张量腿、XXZ 矩阵与 FRT 呈示][对非交换代数 $A$ 上的二阶矩阵 $M$，以 $M_1=M times.o I_2$、$M_2=I_2 times.o M$ 表示第一、第二张量腿，并令 $P$ 为换位矩阵。总迹定义为
$ op("tr")_(12)(N)=sum_p N_(p p). $
三腿嵌入及分块重排与矩阵乘法相容。常参数矩阵及其 Hecke 生成元为
$ R(q)=mat(delim: "(", q,0,0,0; 0,1,0,q-q^{-1}; 0,0,1,0; 0,0,0,q),quad U(q)=P thin R(q)-q thin I_4, $
并令 $R_(21)=P thin R(q) thin P$。带谱参数的 XXZ 矩阵为
$ R(u)=mat(delim: "(", u thin q-u^{-1} thin q^{-1},0,0,q-q^{-1}; 0,u-u^{-1},0,0; 0,0,u-u^{-1},0; q-q^{-1},0,0,u thin q-u^{-1} thin q^{-1}), $
而非对称形式为
$ R^("ns")(u)=u thin R(q)-u^{-1} thin (R(q)^{-1})_(21). $
FRT 代数 $cal(F)_q$ 由上三角矩阵 $cal(L)^+$ 与下三角矩阵 $cal(L)^-$ 的六个非零位置生成：
$ cal(L)^+=mat(delim: "(", l_(11)^+,l_(12)^+;0,l_(22)^+),quad cal(L)^-=mat(delim: "(", l_(11)^-,0;l_(21)^-,l_(22)^-). $
其对角元互为逆元，并满足 $R(q) thin A_1 thin B_2=B_2 thin A_1 thin R(q)$，其中 $(A,B)$ 分别取三种正负组合。RTT 关系对环同态与张量积封闭。其余乘积由矩阵张量乘法给出，余单位满足 $epsilon(cal(L)^plus.minus)=I_2$，反自同态满足 $S(cal(L)^plus.minus)=(cal(L)^plus.minus)^{-1}$。
]

标准同态 $Psi:cal(F)_q -> U_q(frak("gl")_2)$ 由
$ Psi(cal(L)^+)=mat(delim: "(", K_1,(q-q^{-1}) thin K_1 thin F;0,K_2),quad Psi(cal(L)^-)=mat(delim: "(", K_1^{-1},0;-(q-q^{-1}) thin E thin K_1^{-1},K_2^{-1}) $
给出。当 $q != 0$ 且 $q-q^{-1} != 0$ 时，反向映射定义为
$ Phi(E)=-frac(l_(21)^- thin l_(11)^+,q-q^{-1}),quad Phi(F)=frac(l_(11)^- thin l_(12)^+,q-q^{-1}), $
$ Phi(K_1)=l_(11)^+,quad Phi(K_1^{-1})=l_(11)^-,quad Phi(K_2)=l_(22)^+,quad Phi(K_2^{-1})=l_(22)^-. $
以总迹定义
$ D_1=op("tr")_(12)(U_(12) thin Psi(cal(L)^+)_1 thin Psi(cal(L)^+)_2),quad D_2=op("tr")_(12)(U_(12) thin Psi(cal(L)^+)_1 thin Psi(cal(L)^-)_2). $

#definition[$U_q(frak("sl")_2)$ 的两种呈示][Chevalley 型代数 $U_q^("chev")(frak("sl")_2)$ 由 $E,F,K,K^{-1}$ 生成，满足
$ K thin K^{-1}=K^{-1} thin K=1,quad K thin E=q^2 thin E thin K,quad K thin F=q^{-2} thin F thin K, $
$ E thin F-F thin E=frac(K-K^{-1},q-q^{-1}). $
equitable 呈示 $U_q^("eq")(frak("sl")_2)$ 由 $X,X^{-1},Y,Z$ 生成，满足
$ frac(q thin X thin Y-q^{-1} thin Y thin X,q-q^{-1})=1 $
及其循环置换。由 $Y,Z$ 生成的非齐次 Borel 代数记为 $cal(B)_q$；去掉 $X^{-1}$ 所得的二次型 $U_q^("quad")(frak("sl")_2)$ 具有三阶循环自同构 $X arrow.r Y$、$Y arrow.r Z$、$Z arrow.r X$。两种 Casimir 元为
$ Omega_c=F thin E+frac(q thin K+q^{-1} thin K^{-1},(q-q^{-1})^2),quad Omega_e=q thin X+q^{-1} thin Y+q thin Z-q thin X thin Y thin Z. $
Chevalley 型代数上的 Hopf 映射由
$ Delta(E)=E times.o 1+K times.o E,quad Delta(F)=F times.o K^{-1}+1 times.o F,quad Delta(K)=K times.o K, $
$ epsilon(E)=epsilon(F)=0,quad epsilon(K)=epsilon(K^{-1})=1,quad S(E)=-K^{-1} thin E,quad S(F)=-F thin K,quad S(K)=K^{-1} $
确定。
]

两种呈示均由生成元关系的泛性质刻画，同态分别由 $E,F,K$ 或 $X,Y,Z$ 上的值唯一确定。

#theorem[R 矩阵、FRT 与 Hopf 结构][常参数矩阵满足 Yang–Baxter 方程
$ R_(12) thin R_(13) thin R_(23)=R_(23) thin R_(13) thin R_(12), $
当 $q,u,v$ 均非零时还有
$ R_(12)(u/v) thin R_(13)(u) thin R_(23)(v)=R_(23)(v) thin R_(13)(u) thin R_(12)(u/v). $
当 $q != 0$ 时，
$ U^2=-(q+q^{-1}) thin U,quad U_(12) thin U_(23) thin U_(12)=U_(12); $
若 $u,v$ 有非零平方根，则 $R^("ns")(u/v)$ 与 $R(u/v)$ 对角相似。若 $q != 0$ 且 $q-q^{-1} != 0$，则 $Psi$ 与 $Phi$ 互逆，并给出 $cal(F)_q$ 与 $U_q(frak("gl")_2)$ 的 Hopf 代数同构。元素 $Omega_1,Omega_2$ 均为中心元，且
$ Omega_2=E thin F+frac(q^{-1} thin K_1 thin K_2^{-1}+q thin K_1^{-1} thin K_2,(q-q^{-1})^2). $
量子行列式满足
$ D_1=-(q+q^{-1}) thin Omega_1,quad D_2=-(q-q^{-1})^2 thin Omega_2, $
其中第二个等式在上述非退化条件下成立。此外，$l_(11)^+ thin l_(22)^+$ 是中心可逆元，逆元为 $l_(11)^- thin l_(22)^-$；相应商代数继承 Hopf 结构，并同构于 $overline(U)_q$。

另一方面，上述映射使 $U_q(frak("gl")_2)$ 成为 Hopf 代数，且
$ S^2(x)=K_1^{-1} thin K_2 thin x thin K_1 thin K_2^{-1},quad S^{-1}(x)=K_1 thin K_2^{-1} thin S(x) thin K_1^{-1} thin K_2. $
理想 $lr(chevron.l K_1 thin K_2-1 chevron.r)$ 是 Hopf 理想。Chevalley 型代数具有 Hopf 结构并满足 $S^2(x)=K^{-1} thin x thin K$；映射 $E,F,K arrow.r E,F,K_1 thin K_2^{-1}$ 给出到 $U_q(frak("gl")_2)$ 及其中心商的 Hopf 单射。在复数域上，该中心商同构于由两份 $U_q(frak("sl")_2)$ 构成的交叉积，每元唯一写成 $a+b thin K_1$。若 $q-q^{-1} != 0$，equitable 与 Chevalley 呈示 Hopf 同构，且 $S^2(x)=X^{-1} thin x thin X$；在此同构下
$ Omega_e arrow.r (q-q^{-1})^2 thin Omega_c. $
元素 $Omega_c,Omega_e$ 均为中心元，非齐次 Borel 子代数及其在各模型中的像均为右余理想；二次型的循环自同构固定 $Omega_e$。
]

#proof[矩阵恒等式可按有限个指标逐项展开，谱参数情形与 Hecke 关系同理由矩阵乘法验证，对角相似则由所选平方根给出。FRT 的两个方向由泛性质构造，互逆性只需在生成元上检查；量子行列式展开总迹后分别化为 $Omega_1$ 与 $Omega_2$，中心性归结为与生成元交换。Hopf 公理及反自同态平方公式先在生成元上验证，再由代数归纳推广；中心商的 Hopf 结构由 Hopf 理想下降，交叉积同构由两个方向的互逆同态给出。equitable 与 Chevalley 之间的同构同样由泛性质构造，Casimir 的对应及 Borel 子代数的右余理想性质均可在生成元上检查。]

#example[有限维阶梯表示][设 $q != 0$、$q-q^{-1} != 0$，$m in bb(N)$。在基 $v_0,dots,v_m$ 上令
$ X_(i j)=delta_(i j) thin q^(m-2i),quad Y_(i j)=cases(q^(2i-m) & i=j, q^m-q^(2j-m) & i=j+1, 0 & "其余"). $
第三个生成元的矩阵由
$ q thin Z thin X-q^{-1} thin X thin Z=q-q^{-1} $
唯一确定。这些矩阵给出 $(m+1)$ 维 equitable 表示，低维情形与通常的阶梯表示一致。特别地，在 $bb(C)$ 上取 $q=2$ 时 $Omega_e$ 非零，故 equitable 代数非平凡。]

== 杨代数的 Drinfeld 实现、RTT 实现与最高权表示

设 $I$ 为指标集，$A=(a_(i j))$ 为整数矩阵，$(d_i)_(i in I)$ 为复数族，并约定 $[x,y]=x y-y x$。定义 $Y(A,d)$ 为由 $X_(i,r)^+,X_(i,r)^-,H_(i,r)$（$i in I$，$r in bb(N)$）生成并按 Drinfeld 第二实现的六组关系取商所得的复结合代数。其中 Cartan 生成元两两交换，且
$ [H_(i,0),X_(j,s)^+]=d_i a_(i j)X_(j,s)^+, quad [H_(i,0),X_(j,s)^-]=-d_i a_(i j)X_(j,s)^- $
高次关系由迭代换位子及 Serre 型关系给出。单点指标、Cartan 矩阵 $(2)$ 与标准对称化标量给出 $Y(frak("sl")_2)$，其生成元记为 $e_r,f_r,h_r$。另一方面，令 $Y(frak("gl")_2)$ 由 $t_(i j)^(m)$（下标取 $1,2$，$m>=1$）生成，规定 $t_(i j)^(0)=delta_(i j)$ 及
$ t_(i j)(u)=sum_(m>=0)t_(i j)^(m)u^(-m) $
并以二阶矩阵 $T(u)=(t_(i j)(u))$ 的 RTT 关系为定义关系。

记 $Y^+,Y^-,Y^0$ 分别为由所有正生成元、负生成元和 Cartan 生成元生成的子代数。

#proposition[代数结构][
两套实现均有泛性质：满足定义关系的生成元族唯一诱导代数同态，并可按生成元归纳。子代数 $Y^0$ 交换，且作为复向量空间有 $Y=Y^-Y^0Y^+$。若 $a_(i i)=2$ 且 $d_i !=0$，则典范嵌入 $Y(frak("sl")_2) arrow.r.hook Y(A,d)$ 的像正是由第 $i$ 个顶点的三类生成元生成的子代数。在秩一情形，令 $t=h_1-frac(1,2)h_0^2$，则
$ e_(l+1)=frac(1,2)[t,e_l], quad f_(l+1)=-frac(1,2)[t,f_l], quad h_r=[e_r,f_0] $
故 $Y(frak("sl")_2)$ 由 $e_0,f_0,h_0,h_1$ 生成，四个低次生成元的有限关系仍给出泛性质。RTT 余乘由
$ Delta(t_(i j)^(m))=sum_(k=1)^2 sum_(r=0)^m t_(i k)^(r) times.o t_(k j)^(m-r) $
给出；转置 $t_(i j)^(m) arrow.r t_(j i)^(m)$ 给出到反代数的反同态，而 Gauss 分解给出 Drinfeld–Gauss 嵌入 $Y(frak("sl")_2) arrow.r.hook Y(frak("gl")_2)$。低次泛性质还给出 $Y(frak("sl")_2)$ 的余结合余乘法。
]
#proof[
泛性质与归纳原理直接来自商代数的定义。三角分解由换位包含关系及对生成元词长的归纳得到，顶点嵌入的像由其定义生成元生成。低次公式由秩一关系逐次换位得到；Gauss 分解及生成元上的计算验证其余同态，余结合性只需在低次生成元上检验。
]

在无穷远形式 Laurent 级数环 $bb(C)((u^(-1)))$ 中，多项式自然嵌入，平移 $u arrow.r u+c$ 与非零伸缩 $u arrow.r u/d$ 均诱导代数自同构。给定 $\mu:bb(N) -> bb(C)$，定义权级数
$ W_mu(u)=1+sum_(r>=0)mu_r u^(-r-1) $
若 $P in bb(C)[u]$ 首一且 $W_mu(u)=frac(P(u+d),P(u))$，则称 $P$ 为权序列 $\mu$、平移参数 $d$ 的 Drinfeld 多项式。两个权级数相乘时，第 $r$ 个系数为
$ mu_r+nu_r+sum_(s=0)^(r-1)mu_s nu_(r-1-s) $
其中空和取零。

#theorem[Laurent 分解与伸缩][
若 $\mu_0=n in bb(N)$，则存在唯一首一 $n$ 次形式 Laurent 级数 $Q$ 满足
$ W_mu(u)=frac(Q(u+1),Q(u)) $
其非负次系数可递归确定；$Q$ 是多项式当且仅当其关于 $u$ 的负次项全部消失。若 $d !=0$ 且 $tilde(P)$ 首一，则
$ frac(tilde(P)(u+1),tilde(P)(u))=1+sum_(r>=0)d^(-r-1)mu_r u^(-r-1) $
当且仅当 $P(u)=d^(op("deg") tilde(P))tilde(P)(u/d)$ 满足
$ frac(P(u+d),P(u))=1+sum_(r>=0)mu_r u^(-r-1) $
特别地，首一 Drinfeld 多项式唯一，且 $\mu_0=d op("deg") P$。
]
#proof[
逐次比较 $u^(-r-1)$ 的系数得到递推式，从而给出存在唯一性。伸缩结论由代入 $u/d$ 得到。负次项全部消失等价于级数仅含有限个非负次项，因而恰为多项式。
]

对 $Y(A,d)$-模 $V$，定义权空间
$ V_mu=lr(\{v in V | H_(i,r)v=mu_(i,r)v\}) $
其中等式对所有 $i,r$ 成立。非零的 $v in V_mu$ 若满足 $X_(i,r)^+v=0$，称为本原向量；若它还生成 $V$，则称为最高权向量。秩一情形常只按 $h_0$ 的本征空间分次，权模是这些权空间的直和，而 $e_0,f_0$ 分别使权升降 $2$；最低权模由被所有 $f_r$ 零化的循环本征向量定义。令 $I_mu$ 为由所有 $X_(i,r)^+$ 与 $H_(i,r)-mu_(i,r)$ 生成的左理想，则 $M(mu)=Y(A,d)/I_mu$ 是 Verma 模；若 $N$ 是其极大真子模，则 $L(mu)=M(mu)/N$。

#theorem[最高权表示][
设 $A$ 的复化行列式非零，且所有 $d_i !=0$。则每个非零有限维模均含本原向量，每个有限维不可约模都是最高权模。由最高权向量生成的循环模按根格分次，各分次块张成该模且相互直和，其子模也按此分次。由顶点嵌入得到的秩一循环子模 $Y_i v$ 是权为
$ r arrow.r d_i^(-r-1)mu_(i,r) $
的最高权 $Y(frak("sl")_2)$-模；若 $V$ 不可约，则 $Y_i v$ 不可约。Verma 模 $M(mu)$ 具有泛性质，$L(mu)$ 不可约，并且同权的两个不可约最高权模同构。
]
#proof[
真空子空间在 Cartan 生成元作用下稳定；有限维性与非退化条件给出其中非零的公共本征向量。三角分解和根格换位关系给出分次及相互独立性，因而子模也分次。Verma 模的商构造给出泛性质，极大真子模的商不可约，而同一最高权向量诱导的同态给出唯一性。秩一结论由顶点嵌入的限制及权换算得到。
]

作为例子与推论，$Y(frak("sl")_2)$ 有以 $w_0$ 至 $w_m$ 为基的 $m+1$ 维赋值表示 $W_m(a)$，且 $(h_0,e_0,f_0)$ 构成一个 $frak("sl")_2$-三元组。$Y(frak("gl")_2)$ 的二维基本赋值表示具有权为 $r arrow.r a^r$、Drinfeld 多项式为 $u-a$ 的最高向量。余乘诱导张量积模，其中本原向量的张量仍为本原向量，权级数与 Drinfeld 多项式分别相乘。每个首一 Drinfeld 多项式均出现在某个有限维 $Y(frak("sl")_2)$-模的本原向量上；对任意权序列，Verma 左理想均为真理想。

== 四元数代数、旋转与算术群

#definition[广义四元数代数][
设 $R$ 为交换环。记 $bb(H)[R,c_1,c_2,c_3]$ 为具有标准基 $1,i,j,k$ 的四元数代数，元素写成 $x=x_0+x_1 i+x_2 j+x_3 k$。共轭 $x arrow.r.bar overline(x)$ 是反自同构，约化迹与约化范数分别满足
$ op("trd")(x)=2x_0+c_2x_1, quad x overline(x)=overline(x)x=op("Nrd")(x). $
实部为零的元素称为纯四元数；纯四元数构成秩三的自由子模，并与标量子代数直和。
]

#theorem[约化凯莱—哈密顿恒等式][
对任意 $x in bb(H)[R,c_1,c_2,c_3]$，有
$ x^2-op("trd")(x)x+op("Nrd")(x)=0. $
]
#proof[按四个坐标展开乘法并比较系数；纯元平方公式及范数的极化形式给出同一恒等式。]

因此每个四元数都是整元。约化迹在乘积上对称并具有循环不变性，且在交换子上为零；范数的极化形式等于 $op("trd")(x overline(y))$。左乘 $x$ 的行列式以及代数范数均为 $op("Nrd")(x)^2$。元素可逆当且仅当其约化范数是 $R$ 中的单位；它是非零因子当且仅当约化范数在 $R$ 中非零因子。域上，非标量元的极小多项式正是其二次约化特征多项式，标量元的极小多项式则为一次式。

在二参数情形 $bb(H)[R,a,b]$ 中，纯元 $u,v$ 满足 $u v+v u=-B(u,v)$，其中 $B$ 是约化范数的极化形式。特征自由的叉积由纯部乘积定义，交换子满足 $lr([u,v])=2(u times v)$；叉积自身满足 Jacobi 恒等式及广义 Lagrange 恒等式。内导子保持纯部，并关于 $B$ 反对称。

分裂四元数是 $bb(H)[R,-1,0,1]$。混合数由 $i^2=-1$、$epsilon^2=0$、$h^2=1$ 及 $i h=-h i=i+epsilon$ 生成；Cartan 数则满足 $i^2=1$、$j^2=k^2=0$、$i j=j$、$j k=1+i$ 等关系。

#proposition[矩阵模型与偶 Clifford 模型][
三参数模型 $bb(H)_3[R,c_1,c_2,c_3]$ 的约化范数为
$ q_0^2+c_1c_2q_1^2+c_1c_3q_2^2+c_2c_3q_3^2, $
且它同构于相应三元二次型 $Q$ 的偶 Clifford 代数 $op("Cl")^0(Q)$。若 $2$ 在 $R$ 中可逆，则分裂四元数、混合数与 Cartan 数均同构于 $M_2(R)$；混合数还在任意交换环上同构于分裂四元数。
]
#proof[坐标乘法表直接给出矩阵表示；Clifford 模型则由二次型的泛性质得到。]

当实参数均为负时，约化范数正定，相应四元数代数是除代数，并同构于 Hamilton 四元数。每个首一二次方程都有解，三个 Huang–So 不变量给出唯一解与无限解的完整判别。实分裂四元数的指数按纯范数的符号分为椭圆、双曲与抛物三支。复化四元数中，$-1$ 的根除两个中心标量根外均为纯元，并满足
$ op("Nrd")(xi_R)-op("Nrd")(xi_I)=1, quad lr(chevron.l xi_R,xi_I chevron.r)=0. $

将 $bb(R)^3$ 与纯四元数等同，单位四元数通过 $q v overline(q)$ 作用。若 $u$ 为单位轴，则 $cos(theta/2)+u sin(theta/2)$ 给出绕 $u$ 转过 $theta$ 的旋转，并满足 Rodrigues 公式。

#theorem[四元数旋转覆盖][
单位四元数群 $S^3$ 到 $op("SO")(3)$ 的共轭作用是双覆盖，核为 $\{1,-1\}$。映射
$ Phi:S^3 times S^3 arrow.r.twohead op("SO")(4), quad Phi(a,b)(x)=a x overline(b) $
也是双覆盖，其核为 $\{(1,1),(-1,-1)\}$；此外 $op("U")(2)$ 自然嵌入 $op("SO")(4)$。
]
#proof[范数乘法保证作用保持内积与叉积，结合律给出同态性；分别考察标准基上的作用即可确定两个核。]

二元多面体群给出 $S^3$ 的经典有限子群：$D^(star)_(4n)$、$T^(star)$、$O^(star)$、$I^(star)$ 的阶分别为 $4n,24,48,120$。连续姿态方程 $dot(q)=q omega/2$ 保持四元数范数，并给出 $dot(R_q)=R_q Omega(omega)$。Hopf 比值映射对单位四元数诱导的 Möbius 作用等变。

令 $epsilon^2=0$，则对偶四元数代数自然同构于 $bb(H)[R][epsilon]$。元素 $p+epsilon d$ 位于 Study 二次曲面上，当且仅当 $op("Nrd")(p)=1$ 且 $B(p,d)=0$。

#theorem[单位对偶四元数的螺旋分解][
若 $2$ 在 $R$ 中可逆，则
$ (p,t) arrow.r.bar p+frac(1,2)epsilon t p $
给出单位四元数 $p$ 与纯元 $t$ 的乘积到位偶四元数群的 bijection，并将该群分解为纯平移群与单位四元数群的半直积。其螺旋作用为
$ q tack.r v=p v o v e r l i n e(p)+d o v e r l i n e(p)-p o v e r l i n e(d). $
]
#proof[比较乘积的对偶部分，并利用 Study 条件验证参数化及其逆；半直积乘法律由平移部分被旋转共轭得到。]

对偶四元数多项式称为运动多项式，若 $P P^(star)$ 是标量系数多项式。线性首一运动多项式按原始部分的虚部是否为零分为定轴转动与纯平移。竖直 Darboux 运动多项式的范数为 $(t^2+1)^3$，每点的轨迹均位于一个平面内；它能分解为三个线性运动多项式当且仅当两个平移参数均为零。

最后，设分裂四元数序由实数域的有限次子域 $k$、$M_2(bb(R))$ 中张成全矩阵代数的四维 $k$-子代数 $B$，以及 $B$ 中的整数序 $cal(O)$ 组成。范数一的单位群在 $op("PSL")(2,bb(R))$ 中的投影记为 $Gamma_cal(O)$，正行列式可逆元之投影记为 $P(B^(times,+))$。

#theorem[四元数序的轴刚性][
若 $Gamma_cal(O)$ 的双曲轴集合非空，则保持该轴集合的群满足
$ op("Aut")_"ax"(Gamma_cal(O))=P(B^(times,+))=op("Comm")(Gamma_cal(O)). $
若两个四元数序的单位群具有相同的非空双曲轴集合，则这两个单位群可公度。
]
#proof[矩阵的迹与行列式落在 $k$ 中，共轭关系化为线性交织方程；再利用 $B$ 在 $M_2(bb(R))$ 中的稠密性确定全部轴变换。]

特别地，射影正行列式群及其可公度化子在 $op("PSL")(2,bb(R))$ 中稠密。射影群相同的两个序具有相同的域与四元数代数，而同一代数中的任意两个序具有可公度的单位群。模序 $M_2(bb(Z))$ 的范数一单位群正是 $op("PSL")(2,bb(Z))$。

== 环、Schur 环与半堆

设 $A$ 为交换半环 $R$ 上的含幺结合代数，交换子记为 $lr([x,y])=x y-y x$。形式实环要求任意非空个非零元的平方和不为零；半实环要求 $-1$ 不是平方和。Lam 水平 $s(R)$ 是使 $-1$ 表示为若干平方之和的最小正整数，不存在时取 $infinity$。中心幂等元 $e$ 给出两个互补分量。

#theorem[换位、平方和与 Peirce 分解][
若 $lr([x,y])=z$ 且 $lr([y,z])=0$，则对每个多项式 $P$ 有 $lr([x,P(y)])=P'(y) z$。若加法导子 $delta$ 满足 $delta^2(y)=0$，则 $delta^m(y^r)=0$（$r \< m$），且 $delta^n(y^n)=n! thin (delta y)^n$。非平凡形式实环必半实，且 $s(R)=infinity$ 当且仅当 $R$ 半实。若 $e$ 为中心幂等元，则对正整数 $n$ 有
$ (e x+(1-e)y)^n=e x^n+(1-e)y^n $；
该元素为单位当且仅当 $e x$ 与 $(1-e)y$ 分别在 $e thin R$ 与 $(1-e) thin R$ 中可逆。
]
#proof[换位公式对单项式归纳，导子公式由 Leibniz 法则展开；二阶导数为零使含两个导数的项消失。形式实性由非零的 $1$ 推出半实性，Peirce 公式则由 $e(1-e)=0$ 逐分量计算。]

形式实性对子环、相反环、二元积、形式幂级数及多项式封闭；非平凡环上的阶至少二的矩阵环不形式实。水平沿含幺同态反向下降，且 $s(bb(Z)/2 bb(Z))=1$、$s(bb(Z)/3 bb(Z))=2$、$s(bb(Z)/4 bb(Z))=3$。若 $1-a b$ 可逆，则 $1-b a$ 的逆为 $1+b(1-a b)^(-1)a$；Cline 转移说明 $a b$ 与 $b a$ 同时拟正则。非结合环中，换位子对乘积的导子偏差由三个结合子给出；在相应梯形关系下，峰词化为谷词时带符号 $(-1)^(r s)$。若 $j^2=-1$ 且 $eta$ 为 $j$-反线性，则在 $1+eta$ 可逆时 Cayley 参数为 $j(1-eta)^(-1)(1+eta)$，并对环同态与内共轭自然。

设 $F$ 为域，$G$ 为群。对有限子集 $D subset G$，其简单量为 $sum_(g in D) g$。Schur 环是 $F[G]$ 的含幺子代数，由 $G$ 的一个分割的各部分之简单量张成；各部分有限、非空且取逆封闭，其中 $lr(\{1\})$ 本身是一部分。这些部分称为基本集，其并称为 $cal(A)$-集合；结构常数是基本简单量乘积在任一基本集上的共同系数。

#theorem[Schur–Wielandt 原理与分类][
元素属于 $cal(A)$ 当且仅当其系数在每个基本集上常值；若 $alpha in cal(A)$，则每个非零水平集 $lr(\{g in G | alpha_g=c\})$ 及其支集均为 $cal(A)$-集合。反之，含幺子代数若对 Hadamard 积和逆对合封闭，且其元素支集覆盖 $G$，则它是 Schur 环。特征零时，$cal(A)$-集合对逐点乘积封闭；若 $G$ 交换且整数 $m$ 与每个挠元的阶互素，则 $g arrow.r g^m$ 诱导的 Frobenius 映射保持 $cal(A)$。无限循环群上的 Schur 环仅有离散型与对称型，基本集分别为单点集或逆元对。
]
#proof[简单量的 Hadamard 积对应交集，逆对合对应取逆；逐层取系数水平集便得到基本集。乘子定理先处理素数再归纳，无限循环群情形只需考察生成元的基本集。]

有限群上的整系数 Schur 环按包含构成完全格；离散、有限群的平凡环、轨道、张量积与楔积给出传统构造。楔积的核有限，故无挠群上无楔积；特征零时，正规 $cal(A)$-子群给出商 Schur 环。非空有限集合的左稳定子有限，特征零时 $cal(A)$-集合的稳定子为 $cal(A)$-子群。对有限群上的整系数情形，基本 Cayley 有向图的二步游走数等于结构常数；Schur 环的自同构群是基本图自同构群的交，并满足 Muzychuk–Ponomarenko 对偶。逆封闭的连接集生成平凡 Schur 环时，相应无向 Cayley 图为 GRR，即其自同构群恰为左正则群。

三元系是带三元括号的集合。半堆满足
$ lr([lr([a,b,c]),d,e])=lr([a,lr([d,c,b]),e])=lr([a,b,lr([c,d,e])]) $。
固定中项 $a$，运算 $lr([x,a,y])$ 给出结合半群；双单位元 $e$ 满足 $lr([e,e,x])=x=lr([x,e,e])$，堆则要求每个元素均为双单位元。堆运算也可由外结合律与两条 Mal'cev 恒等式刻画。带基点堆是选定基点的堆。半环上的三元代数是括号对三个变量均线性的模。九槽收缩图把三个三阶张量的九个指标槽分成三个自由输出与三对收缩；可容许性要求无自缩、收缩图连通且自由指标次序保持。

#theorem[Wagner 嵌入与收缩图分类][
每个半堆 $S$ 可单射到带反乘法对合 $iota$ 的幺半群 $M$，使
$ f(lr([a,b,c]))=f(a) thin iota(f(b)) thin f(c) $；
每个堆可单射到群。固定带基点堆的基点 $e$，运算 $x y=lr([x,e,y])$、单位 $e$ 与逆 $lr([e,x,e])$ 给出群；反之，群以 $lr([a,b,c])=a b^(-1)c$ 给出带基点 $1$ 的堆，二者范畴等价。每个可容许且满足广义结合律的九槽收缩图，都化为四个典范三阶超矩阵乘积之一。
]
#proof[在带极性字母的自由对合幺半群中模去三元括号关系；交替块求值在关系下不变，并给出典范映射的单射性。基点群律由 Mal'cev 恒等式验证。对收缩图，先用九槽分割、无自缩和连通性枚举配对，再由广义结合律排除其余情形，恰留四种。]

非空子堆 $B$ 诱导的关系为：存在 $b in B$ 使 $lr([a_1,a_2,b]) in B$；它为同余当且仅当 $B$ 正规，此时商堆满足通常泛性质，交换堆的子堆均正规。结合代数、星代数和矩形矩阵分别以 $lr([a,b,c])=a b c$、$lr([a,b,c])=a thin iota(b) thin c$ 与 $lr([A,B,C])=A B^T C$ 给出三元代数。四个超矩阵乘积在二元指标集与 $bb(Q)$ 上两两不同；逐项乘积不可由九槽图表示，反向图说明自由指标次序不可省。第一乘积为
$ (A,B,C)_(i j k)=sum_(l in V)sum_(m in V)sum_(n in V) A_(i l m)B_(n l m)C_(n j k) $，
并有正交等变性；对角示性超矩阵在不同乘积中分别给出左、右双单位元，而第一乘积在非平凡交换环上无右双单位元。

== 半模的零和自由性、范畴结构与素子模

设 $R$ 为含幺半环，$M$ 为交换加法幺半群并带有 $R$ 的作用，子半模记作 $N <= M$。先考察加法中零的分解。

#definition[零和自由性][若带零的加法幺半群 $M$ 满足 $a+b=0 => a=0 and b=0$，则称 $M$ 为零和自由，亦称无负。]

零和自由加法群必为单点群。布尔半域 $bb(B)=lr(\{0,1\})$ 的加法满足 $1+1=1$，乘法为通常的布尔乘法。若半环 $A$ 满足 $1+1=1$，则把两个布尔值分别送到 $0,1$ 得到典范半环同态 $bb(B) arrow.r A$。

#proposition[布尔特征与群完备化][半环 $A$ 满足 $1+1=1$，当且仅当其加法处处幂等，也当且仅当存在半环同态 $bb(B) arrow.r A$。若 $A$ 交换，则存在半环同态 $A arrow.r bb(B)$ 当且仅当对所有 $y in A$ 均有 $1+y != 0$。因此每个非平凡零和自由交换半环都有布尔特征；每个非平凡交换 $bb(B)$-代数也都有到 $bb(B)$ 的 $bb(B)$-代数同态。对交换加法幺半群 $M$，$bb(Z) times.o_(bb(N)) M$ 是其群完备化：每个元素均可写成 $1 times.o m_1+(-1) times.o m_2$，且 $m_1,m_2$ 的典范像相等当且仅当存在 $c in M$ 使 $m_1+c=m_2+c$。典范映射 $m arrow.r 1 times.o m$ 单射当且仅当 $M$ 加法可消去。该完备化为零当且仅当每个 $m$ 都被某个 $c$ 吸收，即 $m+c=c$；而 $bb(B) times.o_(bb(N)) M=0$ 当且仅当每个 $m$ 都有加法逆元。对交换半环 $R$，下列条件等价：每个 $R$-代数零和自由；$bb(Z) times.o_(bb(N)) R=0$；存在 $r in R$ 使 $r+1=r$。]

对 $M$ 上的二元关系 $r$，取包含 $r$ 的最小模同余。其商投射是满的，凡在 $r$ 上取等值的 $R$-线性映射都唯一下降；余积则可由有限支撑直和实现。

#proposition[半模范畴的结构][半模范畴在相应的宇宙界限内具有余等化子、余积及所需大小的余极限，遗忘到交换加法幺半群或底层集合的函子保持滤过余极限。有限表示可描述为有限自由半模对由有限关系生成的模同余的商；它恰为紧对象，并且在环上与通常由核描述的有限表示一致。有限生成也可由沿单射的滤过余极限来刻画。若 $R$ 交换，内部同态对象 $op("Hom")_R(M,N)$ 与张量给出自然双射 $op("Hom")_R(M times.o_R N,P) tilde.eq op("Hom")_R(N,op("Hom")_R(M,P))$，从而半模范畴成为闭对称幺半范畴。]

#proof[布尔同态的判据由 $0,1$ 的运算逐项验证；群完备化的等式与消失判据分别归结为公共加数、吸收元及加法逆元，普遍零和自由性的三个条件则由这些判据互相推出。模同余的商给出余等化子，有限支撑直和给出余积；紧致性与闭幺半结构分别来自有限表示的泛性质和张量—同态伴随。]

对子半模 $N$，若 $x+y in N$ 且 $y in N$ 时必有 $x in N$，则称其为减法子模或 $k$-子半模。其 $k$-闭包为 $lr(\{x in M | exists y, y in N and x+y in N\})$，这是包含 $N$ 的最小减法子模。若 $x+y in N$ 总推出 $x,y in N$，则称 $N$ 为强子半模。Bourne 同余由 $x tilde.eq_N y <=> exists u, exists v, u in N and v in N and x+u=y+v$ 定义；相应商投射为满射，且在 $N$ 上为零的线性映射唯一下降。在 $bb(N)$ 上，零子模是强的，$2bb(N)$ 减法但不强，而由 $2,3$ 生成的子半模不是减法的；在 $bb(Z)$ 上，零子模减法而不强。

以下设 $R$ 交换。对真子模 $P$，记 $(P:M)=lr(\{r in R | forall x in M, r dot x in P\})$。素子模要求 $r dot x in P => x in P or r in (P:M)$；弱素子模只在乘积非零时作此要求。令 $S_N=lr(\{r in R | forall x in M, r dot x in N => x in N\})$；称 $N$ 为 primal 子半模，若 $N$ 为真子模且 $R without S_N$ 为理想，这等价于 $R without S_N$ 对加法封闭。记 $V(N)$ 为包含 $N$ 的素子模全体；若对任意 $N_1,N_2$ 均存在 $N_3$ 使 $V(N_1) union V(N_2)=V(N_3)$，则称 $M$ 为顶半模。素根 $op("rad")(N)$ 是包含 $N$ 的全部素子模之交；满足 $op("rad")(N)=N$ 的子半模称为素交子模。素子模 $N$ 称为非凡的，若对素交子模 $L,K$，由 $L inter K <= N$ 可推出 $L <= N$ 或 $K <= N$。完全不可约子模则要求：每当它等于一族子半模的交时，它本身必为该族中的成员。

#theorem[素子模的结构][每个极大子半模都是素子模。顶半模至多含两个同时为格原子和素子模的子半模。素根幂等；若 $N <= K$ 且 $K$ 为极大真子半模，则 $op("rad")(N) <= K$，故 $op("rad")(K)=K$。在余原子格（例如有限生成模的子半模格）中，真子半模的素根仍为真子半模，且 $op("rad")((N:M)) <= (op("rad")(N):M)$。强不可约与不可约子半模分别由真性及交素性、交不可约性刻画；每个余原子均完全不可约。若 $M$ 是交换环 $R$ 上的有限生成模，$frak(p)$ 为素理想，则存在素子模 $Q$ 使 $(Q:M)=frak(p)$，当且仅当 $(0:M) <= frak(p)$。]

#proof[极大子模的素性由相应商模的非零性得到；素根的幂等性及其对余原子的包含关系直接来自素子模之交的定义。顶半模中的原子界由闭素支撑集对并的封闭性与原子的极小性推出。不可约性刻画归结为交运算的泛性质；上跨结论则利用有限生成模的余原子性，把素子模的构造化为相应的素理想条件。]

例如，$bb(Z)/4bb(Z)$ 是顶半模，其唯一素子模由 $2$ 生成；$bb(Z) times bb(Z)$ 不是顶半模。$bb(Z)/2bb(Z) times bb(Z)/3bb(Z)$ 是顶半模，而 $bb(Z)/2bb(Z) times bb(Z)/2bb(Z)$ 不是，后者含有三个素原子。

== 半环的商、序与幂等簇

#definition[减法理想与 Bourne 商][设 $R$ 为有单位半环，$I$ 为左理想。若 $x+y in I$ 且 $y in I$ 蕴含 $x in I$，称 $I$ 为减法理想；定义
$ op("cl")(I)=lr(\{ x in R | exists y in I, x+y in I \}) $。
若 $I$ 为双边理想，规定
$ a equiv_I b <=> exists u in I, exists v in I, a+u=b+v $，
所得商半环称为 $I$ 的 Bourne 商。]

减法闭包是包含 $I$ 的最小减法理想，闭理想恰为半环同态的核；商映射有下降同态的泛性质，且 $I$ 与其闭包给出同一商。若 $f(a)=f(b)$ 总推出 $a,b$ 在其核的 Bourne 同余下等价，称 $f$ 为 Bourne 正则。

#theorem[Bourne 第一同构定理][若 $f:R -> S$ 是满的 Bourne 正则半环同态，则其核的 Bourne 商与 $S$ 半环同构。]
#proof[把 $f$ 下降到核的 Bourne 商；满性给出满射，正则性排除同一纤维中的非等价元素，故下降映射也是单射。]

有序 rig 是带偏序的半环，加法和乘法在所有元素上均对两个变量单调，且不要求 $0 <= 1$。非负有序环和离散等序给出例子，负数乘法说明 $bb(Z)$、$bb(R)$ 不是有序 rig。二元 $Gamma$-半环由交换加法幺半群 $S$、$Gamma$ 和对三个变量加法线性、结合的三元乘法 $a alpha b$ 组成；交换情形要求 $a alpha b=b alpha a$，同态同时作用于载体与参数。交换环中，子半环 $P,Q$ 同构当且仅当负锥 $-P,-Q$ 作为自参数化 $Gamma$-半环同构。

在全序可消交换幺半群 $G$ 上，标准超热带半环由吸收零及带赋值、幽灵标记的元素组成；实体轨迹、幽灵轨迹和幽灵投影是基本结构，幽灵轨迹为理想，幽灵超越关系指存在幽灵元 $z$ 使 $x=y+z$。超热带矩阵以永久式为行列式，永久伴随给出幽灵误差伪逆，Cayley–Hamilton 定理断言特征多项式代入后逐项为幽灵。

双边素理想由 McCoy 条件刻画：真双边理想 $P$ 满足“对所有 $x$，若 $a x b in P$，则 $a in P$ 或 $b in P$”。交换时它与素理想一致；其 Zariski 闭集是双边理想的零点轨迹，拓扑为 $T_0$，并与通常素谱同胚。零和自由交换半环的可逆矩阵由单位对角矩阵乘以置换矩阵的完全正交幂等组合给出；非平凡无零因子的非交换情形则恰为单项矩阵。幂等半环上的多项式、幂级数及非负实数序列的 $Theta$ 商分别带有吸收序和渐近序，主单项式理想的 Bourne 同余由低次系数相等刻画，$Theta$ 商中的序就是大 $O$。

非平凡二元有单位半环只有布尔半域和 $bb(Z)/2bb(Z)$ 两种；在交换条件下，幂零且加法可逆的误差可作 Newton 幂等提升，中心正交幂等元给出 Peirce 乘积分解。吸收且全幂等的交换半环对应有界分配格，单位区间上的最大值—乘法半环经负对数同构于最小热带半环。

#definition[无常数加法幂等半环][设 $S$ 带交换幂等加法半群和结合乘法半群，乘法对加法双侧分配；不要求加法零元或乘法单位。自然序定义为 $a <= b <=> a+b=b$，有限非空和是该序的并。]

六条等式公理有限公理化这类半环；分配律把项化为有限非空词集，词支持相同的项在所有模型中相等，吸收恒等式遂化为逐词吸收。常数自由半环、加法带半环和这类半环形成层级；加法带半环按 Green 的 $cal(D)_+$ 同余得到泛的加法幂等半环商，非空、双侧乘法吸收且加法向上封闭的理想滤子给出塌缩子集的商。平坦半环的特征是不同元素之和为乘法吸收零，并可由带零的零可消半群刻画；词平坦半环由连续子词组成并有子直表示，交换版本用非空多重集。有限非空指标集上的矩阵乘法以有限并定义，幂集半环以并集和逐点乘法为运算；非空幂集在有限的这类半环上由取和同态满射。记 $V(S)$ 为由 $S$ 生成的等式簇。

#theorem[最小词判别定理][对这类半环 $S$ 和非空词 $w$，以下等价：$w$ 极小（即 $S$ 满足 $w approx w+u$ 时必有 $u=w$）；任一在 $S$ 中与 $w$ 相等的项，其词支持只有 $w$；由 $w$ 生成的平坦词半环 $S_w$ 属于 $V(S)$。]
#proof[分配律把项化为词支持的并，吸收关系即可逐词检查，极小性与等支持性由此互相转化。平坦词半环的子词结构实现这些吸收，故其属于 $V(S)$ 当且仅当上述条件成立。]

例如，二元这类半环恰分为 $L_2,R_2,M_2,D_2,T_2,N_2$ 六类；$S_c("abc")$ 是八元交换平坦半环，而 $S("ab")$ 不交换。矩阵簇在 $N_2$ 上不增长，在 $D_2$ 上严格增长；零的添入、极限簇和 Cross 簇给出有限基问题的边界例子。

== 多元半近环与中心本质半环

#definition[多元半近环][设 $R$ 为非空集合。对 $m$ 元运算 $f$，若在任意 $2m-1$ 元组的任一连续 $m$ 段上先计算 $f$，将所得值放回该段后再计算一次，结果与所选段无关，则称 $f$ 多元结合；在自变量的一切置换下不变时，称其多元交换。设 $g$ 为 $n$ 元运算。若把 $n$ 元组的第 $t$ 位换成 $f(a_1, dots, a_m)$ 后计算 $g$，等于把该位分别换成各 $a_i$ 后计算 $g$，再对所得 $m$ 个值计算 $f$，则称 $g$ 在第 $t$ 位对 $f$ 可分配。非空集 $R$ 上多元结合的 $m$ 元加法与 $n$ 元乘法，若乘法在第 $t$ 位对加法可分配，则构成 $t$-$(m,n)$-半近环；首位、末位的情形分别称为右、左半近环，每一位均可分配时称为完全分配。]

若加法还多元交换，并配有作为加法恒等元和乘法吸收元的零元，且乘法完全分配，则得到 $(m,n)$-半环。幂集上的 $m$ 元并与 $n$ 元交，以及通常半环上的 $m$ 项和与 $n$ 项有序积，都给出标准实例。

非空且对两种运算封闭的子集称为子半近环；在第 $i$ 位还吸收乘法的子半近环称为第 $i$ 位理想，所有位均吸收时称为双侧理想，左、右理想分别对应末位与首位。两类子结构都对非空交封闭。保持两种运算的映射称为同态，其像为子半近环；满同态把双侧理想映为双侧理想。与两种运算逐坐标相容的等价关系称为同余。

#proposition[商结构与同态][设 $rho$ 是 $t$-$(m,n)$-半近环 $S$ 上的同余。则商集 $R / rho$ 带有典范商半近环结构，典范投影是满同态；任何满足 $rho(x,y) => psi(x)=psi(y)$ 的同态 $psi$ 都唯一地下降为商上的同态。若 $phi:S_1 -> S_2$ 是满同态，则其核关系是同余，且 $R_1 / "Ker"(phi) tilde.eq R_2$。]

若在 $n$ 元乘积的任一位置放 $a$，其余位置全放 $e$ 时结果均为 $a$，称 $e$ 为乘法单位元。设 $n >= 2$，定义 $u star_e v = g(u,v,e,dots,e)$，其中尾部有 $n-2$ 个 $e$；若 $a star_e b=b star_e a=e$，称 $b$ 为 $a$ 的逆元。

#proposition[单位元约化][设 $n >= 2$。在 $(n-1)$ 元组的任意位置插入单位元，乘积不变；$star_e$ 结合并以 $e$ 为单位元，且 $g(a_1,dots,a_n)=a_1 star_e a_2 star_e dots star_e a_n$。含单位元的双侧理想等于整个载体。逆元唯一；若每个 $b_i$ 是 $a_i$ 的逆元，则 $g(b_n,dots,b_1)$ 是 $g(a_1,dots,a_n)$ 的逆元。]

#definition[中心本质半环][设 $S$ 为含幺半环，乘法中心记为 $Z(S)$。若对每个 $x != 0$，存在非零的 $y in Z(S)$，使 $x y$ 仍为非零中心元，则称 $S$ 中心本质；等价地，可要求存在非零的 $y,z in Z(S)$ 使 $x y=z$。]

加法结构称为半可减的，若任意 $a,b$ 都有 $x$ 使 $a+x=b$ 或 $b+x=a$。半环称为 Chermnykh 约化的，若 $x^2+y^2=x y+y x$ 蕴含 $x=y$；约化表示无非零幂零元，半素表示每个幂零双侧理想为零。Grothendieck 差环记作 $D(S)$；典范映射 $S -> D(S)$ 单射当且仅当加法可消去，且差环在同构意义下唯一。若 $e^2=e$ 且存在 $f^2=f$ 使 $e+f=1$，称 $e$ 为补幂等元；加法可消去时，中心本质半环中的补幂等元必为中心。非平凡可消去半环上阶至少为二的矩阵半环及上三角矩阵半环均不中心本质。

#theorem[中心本质半环的交换性][若含幺环 $R$ 中心本质且 $Z(R)$ 约化，则 $R$ 交换；特别地，约化或半素的中心本质环均交换。设 $S$ 加法可消去、半可减且中心本质，则 $D(S)$ 中心本质，并且 $S$ 半素、$Z(S)$ 半素、$S$ 约化以及“$S$ 交换且约化”彼此等价；若 $D(S)$ 无零因子，则 $S$ 交换。对加法可消去的 Chermnykh 约化半环，$S$ 交换当且仅当 $D(S)$ 中心本质。左乘可消去的中心本质半环以及中心本质除半环也都交换。]

#proof[环情形由 Markov–Tuganbaev 定理给出。半环情形先把问题传入差环，再分别使用半素性的夹心判据、Chermnykh 约化条件与乘法消去律；差环的唯一性保证所得结论回到原半环。]

作为分离例，令 $Q_8$ 为四元数群，$S=bb(Q)_(>= 0)[Q_8]$。则 $S$ 中心本质、无零因子、非交换且 Chermnykh 约化，但不是半可减的，并且左、右乘法均不可消去。其差环同构于 $bb(Q)[Q_8]$；后者约化且非交换，却有非零零因子，因而不中心本质。这些性质表明半可减性及差环无零因子的条件均不能省略。

== 星代数的形式参数、正性与结构

设 $R$ 为含幺结合星环，以 $a^\*$ 表示对合。中心元 $epsilon$ 满足 $epsilon in Z(R)$ 与 $epsilon epsilon^\*=1$ 时称为对称元。给定加法子群 $Lambda$，若
$ lr(\{a-epsilon a^\* | a in R\}) subset.eq Lambda subset.eq lr(\{a in R | a=-epsilon a^\*\}) $
且对 $a in Lambda$、$x in R$ 有 $x^\* a x in Lambda$，则称 $Lambda$ 为 Bak $epsilon$-形式参数。其共轭对偶为 $Lambda^\*=lr(\{a in R | a^\* in Lambda\})$；使 $Lambda$ 在左乘下稳定的中心自伴元组成标量子环。理想 $I$ 满足 $a in I$ 蕴含 $a^\* in I$ 时称为星闭理想。

#lemma[形式参数的保持][若 $Lambda$ 为 $epsilon$-形式参数，则其共轭对偶是 $epsilon^\*$-形式参数。沿满的保星环同态，其像仍为相应形式参数；模去星闭双边理想后亦然。任意含幺星环的 Jacobson 根均为星闭理想，故可在模去该根后取形式参数的像。在 $R[X]$ 上逐项共轭系数并固定 $X$ 时，系数均属于 $Lambda$ 的多项式构成 $C(epsilon)$-形式参数，并对标量子环中的仿射平移稳定。若 $S$ 为中心自伴的 Ore 子幺半群，则
$ Lambda_S=lr(\{a/(s^\*s) | a in Lambda, s in S\}) $
是 $R[S^{-1}]$ 中的形式参数，且其中多项式的系数可以统一清分母。]

在交换星半环 $R$ 上，由自伴不定元 $X_i$ 生成的自由含幺星代数以词单项式为 $R$-模基；对合反转词序并共轭系数，词系数唯一确定元素，任意自伴族唯一延拓为保星同态。增广把各 $X_i$ 送到零，其核为增广理想。复线性泛函 $phi$ 满足 $phi(1)=1$ 与 $phi(a^\*a)>=0$ 时称为态；条件正定泛函满足 $psi(1)=0$，并在增广理想上非负。态减去增广泛函仍为条件正定泛函。词次数与 Helton 的 Gram 矩阵引理给出平方和的线性矩阵刻画，并可由截断矩矩阵表述能量极小态的一、二阶条件。对一般自由星多项式代数，二元关系先取对合闭包，再模去所生成的理想同余；从商出发的保星同态恰与湮灭该关系的原同态一一对应。

对自伴元 $x,y$，Jordan 和 $x y+y x$ 自伴，而 Lie 交换子 $x y-y x$ 斜自伴。交换星幺半群上的范数 $x arrow.r x x^\*$ 是乘法同态，可逆元的比值 $u^\*u^{-1}$ 落在酉群中。斜 Hermitian 型满足 $B(x,y)^\*=-B(y,x)$，其符号判别式为
$ Delta(M)=(-1)^(n(n-1)/2)op("det") M $。
保型自同构组成酉等距群；对反射配对，子空间根链依次经过 $X inter X^perp$、$X+X^perp$ 与 $(X inter X^perp)^perp$。另一方面，若 $A$ 为带乘法和相容对合的 $R$-模，子模乘积 $op("span")_R(V W)$ 与子模对合 $V^\*=lr(\{a in A | a^\* in V\})$ 使子模格成为带对合的 quantale；乘积左分配于任意并，对合反转乘法，并具有保星同态下的函子性。矩阵单位子空间说明这种乘法一般不交换。

称星环 $K$ 很适当，若有限和 $sum_(i=1)^n a_i^\*a_i=0$ 蕴含所有 $a_i=0$；很适当蕴含适当。

#definition[平方和锥与 Loewner 序][平方和锥是
$ Sigma^2 K=lr(\{sum_(i=1)^n a_i^\*a_i | n in bb(N), a_i in K\}) $，
即由 Hermitian 平方生成的加法子幺半群。定义 $a <=_L b$ 当且仅当 $b-a in Sigma^2 K$；所得关系在任意星环上为预序，在很适当星环上为偏序。]

平方和锥对合同、保星同态及矩阵合同封闭。实子空间 $V$ 中的 $u$ 称为序单位，若对每个自伴的 $v in V$，存在 $r>=0$ 使 $v+r u in Sigma^2 K$。若赋范星环的内积满足
$ chevron.l a b, c chevron.r=chevron.l b, a^\* c chevron.r $，
则称其与伴随相容；此时该星环很适当。矩阵的 Frobenius 内积满足这一恒等式，并给出酉乘法的等距性及正交投影的勾股公式。

#theorem[有限维结构定理][设 $A$ 为有限维含幺很适当星代数。若基域为 $bb(R)$，则有保星同构
$ A tilde.eq product_(rho) "Mat"_(d_rho)(D_rho), quad D_rho in lr(\{bb(R),bb(C),bb(H)\}) $，
其中各 $d_rho$ 为正整数，各块取标准对合；若基域为 $bb(C)$，则
$ A tilde.eq product_(rho) "Mat"_(d_rho)(bb(C)) $。
若 $A$ 还带有伴随相容内积，则存在正权 $c_rho$，使各块映射 $pi_rho$ 满足
$ chevron.l a, b chevron.r=sum_(rho)c_rho chevron.l pi_rho(a), pi_rho(b) chevron.r, quad norm(a)^2=sum_(rho)c_rho norm(pi_rho(a))^2 $。]
#proof[很适当性迫使有限维代数半单；应用半单代数的矩阵块分解与实除代数分类，并检查对合即得各块。将内积经结构同构搬到各块后，伴随恒等式逐块迫使它成为 Frobenius 内积的正标量倍。]

#theorem[合同标准形][令 $I_(p,q)$ 为含 $p$ 个 $1$ 与 $q$ 个 $-1$ 的对角阵。在 $bb(R)$、$bb(C)$ 与 $bb(H)$ 上，每个可逆 Hermitian 矩阵均共轭合同于某个 $I_(p,q)$，且精确合同唯一确定符号 $(p,q)$。复可逆对称矩阵转置合同于单位阵；特征不为二的域上，可逆反对称矩阵维数为偶数并合同于标准交替块。复斜 Hermitian 矩阵在允许乘以非零标量时合同于满足 $q<=p$ 的符号对角阵，四元数斜 Hermitian 矩阵则共轭合同于 $i I$。]
#proof[对 Hermitian 型作正交分解，正、负子空间的维数给出惯性及其唯一性。复对称型利用各向同性向量分裂，反对称型在特征不为二时逐对配成标准块；斜 Hermitian 情形再分别归约到符号型或纯虚数单位块。]

有限维交换很适当实星代数是有限个 $bb(R)$ 与 $bb(C)$ 的乘积，交换复情形是有限个 $bb(C)$ 的乘积。$bb(R)$、取复共轭的 $bb(C)$ 及实四元数代数均很适当；$bb(C)$ 取平凡对合时虽适当却不很适当，因为 $1^\*1+i^\*i=1+i^2=0$。四元数块与非交换矩阵块 $"Mat"_2(bb(R))$ 分别说明上述分类不能删去四元数因子与大于一的块大小。

== 超代数、主体理想与标准模型

设 $R$ 为交换环。对加法交换群 $Gamma$，换位因子是取值于 $R$ 的单位群、满足 $epsilon(a,b)epsilon(b,a)=1$ 的乘法双特征。其对角映射是二次单位根同态；任意双特征可作 Scheunert 反对称化，自由阿贝尔群上的换位因子具有相应的分解。循环群上的换位因子均对称，量子平面与 Heisenberg 因子则给出非对称例子。以下取 $Gamma=bb(Z)_2$ 及 Koszul 因子 $epsilon(i,j)=(-1)^(i j)$。

一个 $R$-超空间是带有内部直和分解 $M=M_0 plus.o M_1$ 的 $R$-模，$M_0$ 与 $M_1$ 分别称为偶部和奇部。以 $pi_i$ 记齐次投影，则 $sigma=pi_0-pi_1$ 是奇偶对合。若结合代数 $A=A_0 plus.o A_1$ 满足 $A_i A_j subset.eq A_(i+j)$，则称其为超代数。齐次元 $x,y$ 的超交换子定义为 $[x,y]_s=x y-epsilon(i,j)y x$。奇偶性为 $d$ 的齐次线性映射 $D$ 若满足 $D(x y)=D(x)y+(-1)^(d i)x D(y)$，便称为超导子。若齐次元恒满足 $x y=epsilon(i,j)y x$，则称 $A$ 超交换。由 $A_1$ 生成的左理想称为主体理想，它与 $A_0$ 的交称为灵魂理想。

偶、奇子模互补，线性映射由其在两个齐次部分上的取值唯一确定；$op("End")_R(M)$ 由此获得超代数分次，而 $sigma$ 是对合代数自同构。在超交换代数中，偶元属于中心，奇元两两反交换并满足 $2x^2=0$；若 $2$ 可逆，则 $x^2=0$。超交换子满足分级反对称性与 Jacobi 恒等式，齐次超导子对超交换子封闭。

保持分次且平方为恒等的线性对合 $h$，若满足 $h(x y)=epsilon(i,j)h(y)h(x)$，称为超对合；若满足 $h(x y)=h(y)h(x)$，则称为分次对合。

#lemma[对合与分次][
若 $2$ 在 $R$ 中可逆，则齐次线性对合给出四分分解
$ A=A_0^+ plus.o A_0^- plus.o A_1^+ plus.o A_1^- $，
其中 $A_i^plus.minus$ 是 $A_i$ 中 $h$-特征值为 $plus.minus 1$ 的部分；相应投影为 $frac(1,2)(pi_i+h pi_i)$ 与 $frac(1,2)(pi_i-h pi_i)$。对合代数自同构的正、负特征空间给出超代数分次，其奇偶对合恢复原来的自同构；反之，对奇偶对合取特征空间即恢复原分次。
]

#theorem[主体—偶部对应][
设 $A$ 为超交换代数。其主体理想 $frak(b)_A$ 是齐次双边理想，商 $A/frak(b)_A$ 是交换环。商映射限制为满射 $A_0 arrow.r.twohead A/frak(b)_A$，其核为灵魂理想 $frak(s)_A$；特别地，若 $frak(s)_A$ 为零，则偶部与主体商典范同构。含 $frak(b)_A$ 的理想与偶部中含 $frak(s)_A$ 的理想保序对应。若 $2$ 可逆，则 $frak(b)_A$ 中每个元素均幂零，$frak(s)_A$ 含于偶部的幂零根，故主体的素谱与偶部的素谱 Zariski 同胚。
]
#proof[
齐次分解及超交换关系直接给出主体理想的双边性和齐次性；模去主体理想后每个元素只余偶部，故限制映射满且其核正是灵魂理想。奇生成元的有限乘积在 $2$ 可逆时因重复因子而消失，由此得到幂零性；素谱同胚随即由幂零核的商映射给出。
]

分次代数同态保持主体理想与灵魂理想，并诱导主体商之间的同态；当 $2$ 可逆时，元素的可逆性可由其偶投影或主体商中的像判定。齐次理想格是余原子格，因而每个真齐次理想都包含于极大齐次理想。超交换代数中的齐次左理想自动为双边理想，而含主体理想的左理想自动齐次。唯一极大齐次理想定义分级局部环；纯偶分次下，这退化为通常的局部环条件。

令 $G$ 为可数秩 Grassmann 代数。分次代数 $J$ 的 Grassmann 包络是 $J_0 times.o G_0 plus.o J_1 times.o G_1$；若该包络是交换 Jordan 代数，则称 $J$ 为 Jordan 超代数。

#theorem[非结合超代数][
Jordan 超代数必为 Koszul 超交换代数。若 $A$ 是非幺交换代数，$D$ 是其导子，则 Kantor 双构造 $A plus.o bar(A)$ 是 Jordan 超代数。另一方面，对偶双线性乘法，以 $a(x,y,z)=(x y)z-x(y z)$ 记结合子；若齐次元满足 $a(x,y,z)=epsilon(i,j)a(y,x,z)$，则其超交换子给出 Lie 超代数。再满足右超交换性便得到 Novikov 超代数；Balinsky–Novikov 情形在 $2$ 可逆时同样给出 Lie 超代数。
]
#proof[
在 Grassmann 包络中代入奇生成元即可恢复所有分级符号，Kantor 乘法则可直接展开验证 Jordan 恒等式。Lie 容许性来自结合子的分级对称性在 Jacobi 展开中的相消。
]

#example[标准模型与尖锐性][
任意 $R$-模 $M$ 的外代数 $Lambda_R(M)$ 按外次数的奇偶性成为超交换代数。对 $phi in M^*$，内收缩 $iota_phi$ 是平方为零的奇超导子，并与外乘 $L_m$ 满足 $[L_m,iota_phi]_s=phi(m) dot 1$。消灭全部生成元的增广同态以主体理想为核，故 $Lambda_R(M)/frak(b) equiv R$；秩一情形给出 $Lambda_R(R) equiv R[xi]/(xi^2)$。平方零扩张 $R plus.o M$ 的主体理想为 $M$，灵魂理想为零。超交换微分代数由平方为零的奇超导子 $d$ 定义，其上同调为 $op("ker")d/op("im")d$。半自由模型 $S=R[x_i] times.o_R Lambda_R(theta_j)$ 在代数闭域、$2$ 可逆且偶生成元有限时，无超增广、增广轨迹为空、$1 in op("im")d$ 与上同调为零彼此等价。可数维 $bb(Q)$ 外代数上的标准分次与一个剪切分次作为分次代数同构，但后者不是齐次 Grassmann 分次。
]

== Temperley–Lieb 代数、T-拟群、张量积与转置 Poisson 结构

#definition[Temperley–Lieb 代数与量子整数][设 $R$ 为交换环，$delta in R$。对 $n>=2$，$n$ 股 Temperley–Lieb 代数 $cal(T)_n(R,delta)$ 由 $e_i$（$0<=i<=n-2$）生成，并满足
$ e_i^2=delta e_i, quad e_i e_j=e_j e_i quad (abs(i-j)>=2), quad e_i e_(i+1)e_i=e_i, quad e_(i+1)e_i e_(i+1)=e_(i+1). $
量子整数由 $q_0(delta)=0$、$q_1(delta)=1$ 及 $q_(r+1)(delta)=delta q_r(delta)-q_(r-1)(delta)$ 定义；特别地，
$ q_3(delta)=delta^2-1, quad q_r(-delta)=(-1)^(r+1)q_r(delta). $]

以 $cal(H)_(n,k)$ 表示 $n$ 个点上恰有 $k$ 个缺陷的非交叉部分配对。胞腔模 $C_(n,k)(R,delta)$ 是以 $cal(H)_(n,k)$ 为标准基的自由 $R$-模，生成元按封顶手术作用。在 $m+1$ 股代数中，令
$ U_(r,s)=product_(j=r)^s e_(j-1); $
由端点均严格递减的区间列给出的标准约化单项式张成整个代数，其数目为第 $m+1$ 个 Catalan 数。环同态诱导换底同态；若 $S$ 为交换 $R$-代数且 $delta_S$ 是 $delta$ 的像，则标量扩张满足
$ S times.o_R cal(T)_n(R,delta) tilde.eq cal(T)_n(S,delta_S). $
词反向给出到反代数的同构，水平反射给出自反代数自同构，圈符号对偶给出 $cal(T)_n(R,-delta)$ 与 $cal(T)_n(R,delta)$ 的同构。词反向和圈符号对偶无条件保持 Jones–Wenzl 元。

#theorem[Wedderburn–Artin 分解][设 $K$ 为域，且 $q_r(delta)!=0$ 对所有 $1<=r<=n$ 成立。令 $cal(D)_n$ 为满足 $k<=n$ 且 $n-k$ 为偶数的缺陷数所成集合，则
$ cal(T)_n(K,delta) tilde.eq product_(k in cal(D)_n) op("Mat")_(cal(H)_(n,k))(K). $
各容许胞腔模均为单模，不同缺陷数的胞腔模互不同构；特别地，该代数半单，且其维数恰为第 $n$ 个 Catalan 数。]

#proof[约化单项式给出 Catalan 维数上界。非零量子整数保证胞腔模不可约、其自同态空间为一维，并使块同态满射。比较矩阵代数乘积与原代数的维数，即得所述同构。]

二股代数是以 $1,e_0$ 为基的自由模，其二维矩阵表示忠实；股数不超过 $2$ 时代数交换。对相邻杯帽元对 $(e_1,e_2)$，若 $q r=1$ 且 $delta=-(q^2+r^2)$，则
$ sigma(e)=q 1+r e, quad sigma^(-1)(e)=r 1+q e $
满足辫关系，并给出三股辫群表示。若量子整数均为单位，则在 $m+1$ 股 Jones–Wenzl 元的约化单项式展开中，
$ c(U_(1,k))=(-1)^k q_(m+1-k)(delta)q_(m+1)(delta)^(-1). $
在特征零域中取 $delta=2epsilon$、$epsilon^2=1$，该系数化为
$ (-epsilon)^k frac(m+1-k,m+1). $
在相应非零条件下，$cal(T)_(m+2)$ 中由 $delta^(-1)e_m$ 与 $delta^(-1)e_0$ 给出的边界幂等元，其角代数均同构于 $cal(T)_m$；角定位保持胞腔模的重数。

若每个右平移均为双射，则称左拟群；若每个左平移均为双射，则称右拟群，二者合起来给出拟群，Birkhoff 的六条除法恒等式给出其等式刻画。设 $Q$ 为阿贝尔群，$phi,psi$ 为加法自同构，$a in Q$。乘法
$ x dot y=phi(x)+psi(y)+a $
自动给出 T-拟群。若 $(x dot y) dot (u dot v)=(x dot u) dot (y dot v)$，则称乘法中结合。Toyoda–Bruck 判别表明，这种乘法中结合当且仅当 $phi$ 与 $psi$ 逐点交换；它幂等当且仅当 $a=0$ 且 $phi(x)+psi(x)=x$。具有双侧单位的 T-拟群必为结合的。例如 $bb(Z)/3bb(Z)$ 上的 $x dot y=x+2y$ 是非结合的中结合 T-拟群，有右单位而无左单位。

设 $k$ 为交换环，$A,B$ 为 $k$-代数。与 $k$ 相容的 $A times.o_k B$-模结构，恰好对应于一对逐点交换且分别与 $k$ 相容的 $A$-作用和 $B$-作用；限制到两个因子再重组互为逆过程。若 $M,N$ 分别为 $A$-模、$B$-模，则外张量积上的作用为
$ (a times.o b) dot (m times.o n)=(a dot m) times.o (b dot n). $
与两个因子嵌入相容的 $k$-线性同构可提升为张量积代数上的线性同构。若两个因子中各有一对反交换元，则相应纯张量彼此交换。

#definition[转置 Poisson 括号][设 $A$ 为不必有单位的交换结合 $R$-代数。若 $R$-双线性映射 $B$ 是 Lie 括号，并满足
$ 2(z B(x,y))=B(z x,y)+B(x,z y), $
则称其为转置 Poisson 括号。若 $A$ 为整数分级代数，且 $x in cal(A)_p$、$y in cal(A)_q$、$z in cal(A)_r$，则次数为 $k$ 的分级转置 Leibniz 规则为
$ 2(z B(x,y))=B(z x,y)+(-1)^(r(p+k))B(x,z y). $
Koszul 分级交换乘法还满足 $a b=(-1)^(p q)b a$。]

转置 Leibniz 规则给出混合乘积恒等式
$ B(x u,y v)+B(x v,y u)=2u v B(x,y), $
以及相应的循环恒等式；用任意元缩放括号仍得到转置 Poisson 括号。令
$ P_x(y,z)=B(x,y z)-B(x,y)z-y B(x,z). $
若 $2$ 在 $R$ 中可逆，则每个转置 Poisson 代数均为 $F$-流形代数，而每个 Poisson 代数在任意特征下均如此；有单位情形的转置 Poisson 结构对张量积封闭。

#theorem[有单位情形的分类][设 $A$ 为有单位的交换 $R$-代数，且 $2$ 在 $R$ 中可逆。记转置 Poisson 括号构成的 $R$-模为 $cal(P)(A)$，则
$ op("Der")_R(A) tilde.eq cal(P)(A), quad B_D(x,y)=x D(y)-y D(x), quad D_B(x)=B(1,x). $
在有单位的 Koszul 分级交换整数分级代数中，偶次数 $k$ 的括号由次数为 $k$ 的分级导子按 $B_D(x,y)=x D(y)-D(x)y$ 分类；奇次数 $k$ 的括号由 $theta in cal(A)_k$ 按
$ B_theta(x,y)=(x epsilon(y))theta, quad epsilon(y)=(-1)^q y quad (y in cal(A)_q) $
分类。两种情形的逆分别由 $B mapsto B(1,-)$ 和 $B mapsto B(1,1)$ 给出。]

#proof[反对称性与转置 Leibniz 规则迫使 $D_B(x)=B(1,x)$ 为导子，反向代入即恢复 $B$。分级情形按齐次次数展开；偶次数时 Koszul 符号化为导子条件，奇次数时全部括号由 $B(1,1)$ 决定。]

特别地，非负分级代数上的转置 Gerstenhaber 括号必为零；任何同时为 Gerstenhaber 与转置 Gerstenhaber 的有单位括号也恒为零。在固定 Lie 代数上，交换结合乘法为转置 Poisson 结构，当且仅当每个左乘为 $1/2$-导子；缺少非标量 $1/2$-导子时产生刚性。Filippov 定理把参数不等于 $0,1$ 的 $delta$-导子转化为 Hom-Lie 结构。对交替 Filippov $n$ 元括号，若 $x^(i)$ 表示把第 $i$ 个变元换成 $h x_i$ 所得的元组，则转置规则为
$ n h mu(x)=sum_(i=1)^n mu(x^(i)); $
三元情形等价于左乘为 $1/3$-导子，域上三维非平凡 $3$-Lie 代数在同构意义下唯一。外代数上，Atiyah 导子分类零次括号，负次数括号在 $2$ 可逆时消失；Lie–Rinehart 结构则在外代数上唯一确定 Schouten–Rinehart Gerstenhaber 括号。

== 热带代数与热带几何

设 $Gamma$ 为线性有序加法交换群。max-plus 热带半环在 $Gamma union lr(\{ -infinity \})$ 上以最大值为加法、原加法为乘法；min-plus 情形取最小值并扩入正无穷，取负给出二者的同构。非零元素没有加法逆元；方阵可逆当且仅当它是每行每列恰有一个有限元的广义置换矩阵。

对 $h>1$，Maslov 脱量化半环以通常加法为乘法，其加法由 $op("log")_h(h^a+h^b)$ 给出，并满足
$ op("max")(a,b) <= op("log")_h(h^a+h^b) <= op("max")(a,b)+op("log")_h 2 $。
对非空有限指标集 $s$ 还有
$ lim_(h -> infinity) op("log")_h sum_(i in s) h^(w_i)=op("max")_(i in s) w_i $。
故经典非负实数半环与相应脱量化半环同构。

#definition[热带多项式与超曲面][设 $cal(W) subset.eq bb(R)^n$ 为非空有限集，并给定系数 $a_w in bb(R)$。定义
$ f(x)=op("max")_(w in cal(W))(a_w+chevron.l w,x chevron.r) $。
达到最大值的指数组成活跃单项式集
$ cal(A)(f,x)=lr(\{w in cal(W) | a_w+chevron.l w,x chevron.r=f(x)\}) $。
Newton 多面体与对偶胞腔分别为
$ Delta(f)=op("conv")(cal(W)), quad Delta_x(f)=op("conv")(cal(A)(f,x)) $，
而热带超曲面定义为
$ cal(H)(f)=lr(\{x in bb(R)^n | op("card") cal(A)(f,x)>=2\}) $。
若 $B subset.eq cal(W)$，则相应闭胞腔为
$ xi(f,B)=lr(\{x in bb(R)^n | B subset.eq cal(A)(f,x)\}) $。]

#lemma[角点集刻画][点 $x$ 属于 $cal(H)(f)$，当且仅当 $f$ 在 $x$ 的任何邻域上都不能与同一个仿射线性函数重合。]

#proof[单点活跃时，有限性给出严格间隙，故邻域内仅有一个仿射函数取最大；多个活跃指数的线性部分不同，其上包络在该点形成折点。]

在无零因子的交换半环上，经典多项式的 Newton 多面体满足
$ op("Newt")(f g)=op("Newt")(f)+op("Newt")(g) $，
有限族的联合多面体为紧格多面体。解耦一元系统服从次数乘积的 Bézout 界，而总次数同伦的起始系统在复数域达到同一乘积；多面体同伦在非零参数处保持支撑。正权热带乘积的超曲面是各因子超曲面之并，其 Newton 多面体和对偶胞腔均为加权 Minkowski 和，Cayley 截面恢复它们。上图暴露面与斜率法胞腔互为对偶，相对内部条件刻画闭胞腔及其有界性。热带簇由理想中弯曲轨迹的交给出，热带基在逐点函数半环中保持；有限维紧集上的连续函数可由两个具有有限实系数和非负整数指数的热带多项式之差任意精度地一致逼近。

Berkovich 非阿基米德乘法半范数满足等腰原理
$ v(x)!=v(y) => v(x+y)=op("max")(v(x),v(y)) $，
其支撑理想为素理想，闭单位集构成子环；加法赋值有唯一严格最小项原理。对除环 $k$ 上的模 $E$，热带预赋值取值于吸收幂等交换半环 $O$，满足
$ v(0)=0, quad v(x)+v(y)<=v(x+y), quad v(c x)=v(x) (c!=0) $。
其滤过
$ G_r(v)=lr(\{x in E | r<=v(x)\}) $
给出分次模；适配基由各滤过中达到阈值的基向量张成。对域 $k$ 上代数，min-plus 值域的热带赋值与在非零标量上为零的加法赋值规范等价；有限权重多项式预赋值的乘法性来自初始形式。

对赋值域 $K$ 上的 $p=sum_i c_i X^i$，定义
$ tau_p(omega)=op("min")_i(v(c_i)+i omega) $。
至少两个不同支撑次数同时达到最小值时，称 $omega$ 为热带根。Gauss 引理对非零 $p,q$ 给出
$ tau_(p q)(omega)=tau_p(omega)+tau_q(omega) $；
在实值情形，热带根恰是 $tau_p$ 的不可微点。

#theorem[Puiseux 级数上的一维基本定理][设 $K$ 为特征零的代数闭域，$L$ 为 $K$ 上的 Puiseux 级数域，$v$ 为标准赋值。对每个非零 $p in L[X]$ 及 $omega in bb(Q)$，$omega$ 是 $p$ 的热带根，当且仅当存在 $r in L$，$r!=0$，使 $p(r)=0$ 且 $v(r)=omega$。$p$ 的热带根有限，并恰为非零根的赋值集合。]

#proof[根的非阿基米德估计与消去给出必要性；热带根的初始形式含至少两个单项式，代数闭性与特征零保证它提升为 Puiseux 根。有限性来自多项式根的有限性。]

在复代数环面上令
$ op("Log")(z)_i=op("log") norm(z_i) $，
它在零点集上的像给出 amoeba。Ronkin 区域彼此不交且与 amoeba 不交，并包含于阿基米德热带化的开胞腔。复子空间的对数临界性即限制实部映射不满；有限维时，Madani–Nisse 准则给出
$ 2 op("dim")_(bb(C)) W+1 <= op("card") iota+op("dim")_(bb(R))(W inter (sqrt(-1) bb(R))^iota) $。
二元情形的 Bergman–GKZ 定理断言，非零复多项式零集的对数极限方向恰为 Newton 多边形的边外法向。

秩二 Plücker 理想是二阶子式映射的核。Speyer–Sturmfels 定理断言，在特征零域上，max-plus 热带 Grassmannian 的点恰为满足全部四点树度量条件的权向量；三项 Plücker 二次式在热带环面内已将其切出，故定义不依赖特征零基域。

将热带多项式按所有实点取值相等作商，得到乘法可消去的函数半环；在非零因子处局部化得到热带有理函数半域。非零有理函数连续且在有限变量时全局 Lipschitz，一元情形分段整斜率仿射。同余簇是闭集，扭积同余给出并集；热带凸起函数使每个欧氏闭集成为同余簇，故有限维实空间的热带 Zariski 拓扑等于欧氏拓扑。

在 Hahn 级数多项式的 Kapranov 热带化下，非退化热带解与已实现混合线段胞腔一一对应，符号条件给出正 patchworking；坐标轴 Hahn 多项式族达到 Kouchnirenko 界，故该界是尖锐的。

在有限指标集上，射影热带环面是实向量空间模去常向量的商。非对称距离是弱度量，对称距离是度量，并有两种热带凸性及非扩张投影。非空有限数据集的 Fermat–Weber 集非空，在规范固定图中紧且经典凸，兼具两种热带凸性并包含于数据集的热带凸包。极小热带顶点的算术平均给出属于该集的热带中位数。

#example[平面热带直线][复多项式 $1+X_0+X_1$ 的热带超曲面是
$ lr(\{t(0,-1) | t>=0\}) union lr(\{t(-1,0) | t>=0\}) union lr(\{t(1,1) | t>=0\}) $，
其零集的对数极限方向恰为 $(-1,0)$、$(0,-1)$ 与 $(1,1)$ 的正倍数。]

== 泛代数中的同余、多项式与判别子

设 $L$ 为一阶语言，$M$ 为 $L$-结构，记同余格为 $"Con"(M)$。多项式运算是坐标投影、常值和基本运算经有限复合所得的运算，亦即带参数项实现的运算。偏运算按子函数排序；含投影且对多元复合封闭者为偏克隆，再对子函数封闭即为强偏克隆。保持关系 $rho$ 的正元数偏运算组成强偏克隆，其全运算部分即通常的多态克隆。

同余 $c,d$ 可置换，指其关系复合在两种次序下相同。因子同余对 $(theta,eta)$ 满足 $theta inter eta = ⊥$，且任意两元可先由 $theta$ 再由 $eta$ 相连；代数语言中，它给出 $M$ 到两个商结构直积的典范同构。子宇宙 $B$ 对基本运算封闭；$(B times B) union Delta_M$ 为同余时称 Rees 同余，其中 $Delta_M$ 是相等对角线。紧同余即有限生成同余，其并半格对偶 Brouwerian，指每对 $a,b$ 有最小 $x$ 使 $a <= b ⊔ x$。带闭项 $1$ 时，以 $"Cg"(1,a)$ 的反向包含定义点态序；若 $"Cg"(1,a)="Cg"(1,b)$ 必有 $a=b$，且每个同余由其 $1$-类唯一决定，则称该结构为 Fregean。

马尔采夫项满足 $p(x,x,y)=y$ 与 $p(x,y,y)=x$；多数项在至少两个输入相等时返回公共值；皮克斯利项满足 $t(x,y,y)=t(x,y,x)=t(y,y,x)=x$。判别子项满足 $u(a,a,c)=c$，且 $a != b$ 时 $u(a,b,c)=a$。对偶判别子项的项论约定满足 $v(a,a,c)=a$，且 $a != b$ 时 $v(a,b,c)=c$；关系论中采用的约定则是多数运算，并在三个输入互异时返回第一个输入。

若有限非空组四元项对 $(p_i,q_i)$ 的全部等式恰刻画 $(c,d) in "Cg"(a,b)$，称主同余等式可定义。半退化簇的非平凡成员均不含非空单点子结构；一元零一项是一组闭项，其在一点全部取值相等会迫使任意两点相等。

#lemma[链与推出同余][同余 $c,d$ 的并由有限交替链刻画，且二者可置换当且仅当该并就是一次关系复合。由二元关系 $R$ 生成的同余，恰由有限次一元多项式平移连接。对满同态 $phi : M arrow.r.twohead N$，推出同余与拉回同余构成 Galois 连接；若 $op("ker")(phi) subset.eq c$，则 $c$ 的推出同余就是其关系像，而拉回该推出同余等于 $c$ 与核同余在同余格中的并。]

#proof[交替链由关系复合的结合律归纳得到，生成同余的链刻画则由多项式对同余的保持性得到；满同态情形由商映射的泛性质与核同余的饱和性推出。]

#theorem[马尔采夫—皮克斯利定理][设 $L$ 为代数语言，$K$ 为一类 $L$-结构。由 $K$ 生成的等式簇 $"HSP"(K)$ 同余可置换，当且仅当 $K$ 有统一的马尔采夫项。该簇为算术簇，即同余可置换且分配，当且仅当 $K$ 有统一的皮克斯利项；等价地，$K$ 有统一的马尔采夫项，并另有统一的多数项或 Jónsson 项列。]

#proof[可置换性在自由代数上由主同余构造马尔采夫项，反之该恒等式使两个同余的复合可交换。皮克斯利项给出马尔采夫项和嵌套多数项；多数项给出 Jónsson 项列，而马尔采夫项与多数项可复合成皮克斯利项。]

#theorem[同余结构定理][设 $V$ 为代数语言上的等式簇。$V$ 的主同余等式可定义，当且仅当每个 $M in V$ 的紧同余并半格均对偶 Brouwerian；此时 $"Con"(M)$ 分配。若每个成员同余分配，则其因子同余组成布尔代数。此外，$V$ 半退化，当且仅当每个成员的泛同余紧，当且仅当 $V$ 有一元零一项。]

#proof[主同余等式给出紧同余的余差，自由代数上的刻画再沿子代数、直积和商结构传递；同余分配性保证因子余补存在且唯一。紧顶同余与零一项的等价则归结为自由代数中有限生成同余的紧性与闭项等式之间的对应。]

Rees 代数对子结构和满同态像封闭，并由其有限生成子结构完全决定。多数多态保持的非空有限元数关系由全部二元投影决定；故在各关系均由该多数运算保持的有限路径一致（即三元一致）二元约束网络中，每个允许的二元赋值皆可扩张为全局解。对偶判别运算保持的二元关系恰为置换关系（每个坐标唯一确定另一个）、完全关系（等于两投影的直积）或双扇关系（一个枢轴行与一个枢轴列的并）。

判别子项使非平凡结构成为单结构；判别子簇和对偶判别子簇要求统一项在每个次直不可约成员上实现相应运算，滤子簇由相应的直积嵌入条件刻画。有限单马尔采夫代数若不满足二元项条件便多项式完备；有限非平凡拟群多项式完备，当且仅当它单且不是 $T$-拟群。

布尔环簇是判别子簇，并有皮克斯利项及等式可定义主同余；异或二元代数簇虽同余可置换，却非算术且无等式可定义主同余。五元非仿射单拟群多项式完备，三元仿射拟群虽单而仿射，故不完备。以 $0$ 为点，模 $2$ 环是 Fregean 的，模 $3$ 环虽 $1$-正则却不可序。

== 泛代数的自由构造、克隆与同余性质

设 $Delta$ 为运算符号组，每个符号 $i$ 的元数为集合 $K_i$；$Delta$-代数以 $f_i : (K_i -> A) -> A$ 解释各符号。项由变量和运算归纳生成；等式是同变量集上的两项，等式类由恒等式组给出，并对积、子代数和同态像封闭。函数克隆是含投影且对叠加封闭的正整数元数有限元运算族；抽象克隆允许零元运算，以分次投影和结合的叠加为数据，纯投影克隆与单元克隆分别为始、终对象。无常元时，项克隆由正元数基本运算生成；多项式克隆再加入全部一元常运算。

重心代数对每个 $p in (0,1)$ 配备二元运算 $m_p$，满足幂等、斜交换和斜结合律。实仿射空间、凸集和半格均给出模型，半格把每个 $m_p$ 解释为交。公理推出熵律
$ m_q(m_p(x,y),m_p(z,w)) = m_p(m_q(x,z),m_q(y,w)) $；
仿射模型可消去，非平凡半格模型不可消去。

对 $f : (K -> F) -> F$，支集滤子由足以决定 $f$ 的坐标子集组成，本质秩取其中最小基数。克隆 $cal(C)$ 的正元数代数集是其中等式组的解集；多态克隆由保持给定关系的运算组成。常值克隆含全部一元常运算，马尔采夫克隆含相应的三元运算。

同余三可置换要求任意两个同余的两种三次交错复合相等；正则性要求任一同余类唯一决定同余，常元 $c$ 处的弱正则性则使用 $c$ 的同余类。紧交、主交性质分别要求紧同余、主同余的交仍为紧同余、主同余；有限次直不可约性要求相等同余在同余格中有限交不可约。

#theorem[自由构造][对任意 $Delta$-代数 $A$，限制到变量给出自然双射
$ op("Hom")_Delta(op("Term")_Delta X, A) tilde.eq (X -> A) $。
自由项代数的每个子代数由其不可分解元自由生成，故两个自由项代数同构当且仅当生成集等势。相对自由代数由项代数按等式类中的全部恒等式作商，并给出自由—遗忘伴随；该范畴的正则满态射恰为满射同态。若该类为 Schreier 类，即相对自由代数的子代数仍相对自由，则正则投射对象恰为相对自由代数。项诱导运算的本质秩不超过
$ kappa(Delta) = op("max")(aleph_0, op("sup")_i op("card")(K_i)) $，
全部代数运算的簇秩也受此界控制，且求值同态满射到 $X$ 元代数运算子代数。自由重心代数以点质量为生成元，由 $X$ 上有限支集且支集上权为正的概率分布组成；它具有泛性质，在线性有序的 $X$ 上有唯一严格递增链正规形。实向量空间中，生成的重心子代数等于凸包。]

#proof[项构造子互不相交且对同态稳定，结构递归给出唯一求值；不可分解项给出子代数的自由基。相对自由情形由商项的泛性质得到，Schreier 性质随即给出投射刻画。变量出现集给出秩界，重心闭包则由有限凸组合识别，链正规形来自正权唯一性。]

这些具体范畴的遗忘函子具有外延性，带底层集合自然同构的范畴同构可严格化；等式类中同样成立。

#theorem[克隆的代数几何与有限相关性][代数集对任意交封闭。闭包 $V_cal(C)(X)$ 是包含 $X$ 的最小代数集；点 $a$ 属于该闭包，当且仅当 $cal(C)$ 中任意两个在 $X$ 上相等的 $n$ 元运算在 $a$ 处也相等。因此两个克隆代数等价，当且仅当它们在每个正元数上给出相同闭包。对一阶结构，项方程定义的代数集与项克隆的代数集相同。有限载体上的每个常值马尔采夫克隆都是某个有限元数关系的多态克隆；故有限相关克隆与常值马尔采夫克隆均至多可数。]

#proof[闭包性质来自解集对交封闭，点分离由闭包外的一对分离运算得到。有限载体上，运算表关系逐元数逼近原克隆；常值性、马尔采夫子幂刚性与子字抽取使该逼近在有限元数处稳定。]

在二元布尔集上，投影克隆与全克隆代数不等价，而单调克隆与全克隆虽不同却代数等价；有限加法群的多项式克隆有限相关。

#theorem[同余项与 Jónsson 定理][在代数语言中，同余三可置换性由满足 $t_1(x,y,y)=x$、$t_1(x,x,y)=t_2(x,y,y)$、$t_2(x,x,y)=y$ 的三元项对刻画；正则性由满足 $forall i, thin u_i(x,y,z)=z <=> x=y$ 的三元项列刻画，常元 $c$ 处的弱正则性由满足 $forall i, thin v_i(x,y)=c <=> x=y$ 的二元项列刻画。可置换弱正则项组产生马尔采夫项。以四元项对族计算主同余之交的无参数交项系推出同余分配；在同余分配等式类中，紧交性质给出有限交项系，主交性质给出单个四元项对。若由 $K$ 生成的簇同余分配，则每个有限次直不可约成员都是 $K$ 中成员的超积的非空子结构的同态像；若生成元 $A$ 有限，则可取为 $A$ 的非空子结构。有限结构与其任意超幂同构。]

#proof[自反相容关系可补成同余，项恒等式沿同余传递，得到各项列刻画。交项系计算主同余之交，同余分配与紧性给出有限化，主交情形压缩为一项对。Jónsson 论证用有限交不可约性在超积中实现提升，有限超幂刚性给出最后简化。]

== 关系代数表示与同余模性

#definition[关系代数][设 $A$ 为布尔代数，并带有结合且有单位的复合运算 $x ; y$、单位 $1'$ 以及对合的逆运算 $x^"conv"$，补运算记作 $x^c$。若复合对并分配，逆运算保并并反转复合次序，即
$ (x ; y)^"conv" = y^"conv" ; x^"conv" $，
且满足 Peirce–Tarski 律
$ x^"conv" ; (x ; y)^c inter y = bot $，
则称 $A$ 为关系代数。]

由公理可推出复合对两个变元单调并对有限并分配，逆运算是序自同构并与补及相对补相容，Tarski 残差律则刻画复合的序关系。满足 $e <= 1'$ 的子恒等元均对称、幂等，且其复合等于布尔交。定义域元为
$ op("dom")(a) = 1' inter (a ; a^"conv") $，
并满足 $a <= op("dom")(a) ; a$ 及 $op("dom")(a) ; a = a$。若 $1'$ 是布尔原子，则称关系代数是整的；若每个非零元 $a$ 都满足 $top ; a ; top = top$，则称其为单的。整关系代数必为单关系代数。

集合 $X$ 上的全部二元关系组成全关系代数 $cal(P)(X times X)$；当 $X$ 非空时它是单的，并且是整的当且仅当 $X$ 至多有一个元素。更一般地，若 $E$ 是 $X$ 上的等价关系，则 $cal(P)(E)$ 对限制在 $E$ 内的关系复合与逆关系成为广义真集合关系代数；取 $E = X times X$ 即恢复全关系代数。

#definition[约化表示与有限表示性质][固定由零元、顶元、补、并、交、恒等元、逆和复合组成的八元语言。对符号子集 $tau$，仅保留其中运算所得的结构称为 $tau$-约化。设 $E$ 为基集 $X$ 上的等价关系；一个 $tau$-结构到 $cal(P)(E)$ 的某个 $tau$-子结构上的同构称为真 $tau$-表示。若可取 $E = X times X$，则称为方形真表示。若基集可取为有限集，则称结构有限可表示。称 $tau$ 具有有限表示性质，若每个有限且可表示的 $tau$-结构都有限可表示。]

#theorem[Cayley 有限表示定理][若约化符号集是恒等元与复合运算的子集，则它具有有限表示性质。]

#proof[若复合运算出现，有限可表示结构的底集是有限半群；若恒等元也出现，则为有限幺半群。缺少恒等元时添入单位元，再以右正则关系
$ R_a = lr(\{ (x, x a) | x in N \}) $
表示每个元素；关系复合满足 $R_a ; R_b = R_(a b)$，而 $(1,a) in R_a$ 保证表示单射。只含恒等元或不含运算的情形可直接选取有限关系模型。]

Šemrl 猜想断言，$tau$ 具有有限表示性质，当且仅当它既不同时含补与复合，也不同时含交与复合。广义真表示不能一律替换为方形真表示：两个二值关系代数的直积满足 $1' = top$，因而不存在保留顶元与恒等元的方形表示。

#definition[项条件换位子与同余性质][设 $M$ 是语言 $L$ 的结构。对同余 $alpha,beta,delta$，记号 $C(alpha,beta;delta)$ 表示：对每个多项式运算 $t(x,u_1,dots,u_n)$，只要
$ alpha(a,b), quad beta(u_i,v_i), quad delta(t(a,u),t(a,v)) $
对所有 $i$ 成立，就有
$ delta(t(b,u),t(b,v)) $。
换位子 $[alpha,beta]_M$ 是满足 $C(alpha,beta;delta)$ 的最小同余。它对两个变元单调，且
$ [alpha,beta]_M <= alpha inter beta $。
若 $[top,top]_M = bot$，则称 $M$ 为阿贝尔结构；此时所有换位子均为零。若 $M$ 的同余格是模格或分配格，则分别称 $M$ 同余模或同余分配。]

四元项列若满足 Day 位移恒等式，称为 Day 项列；三元项列若满足 Jónsson 恒等式，称为 Jónsson 项列。一个结构类承认相应项列，是指其中每个成员都解释该序列。

#theorem[Day–Jónsson 刻画与换位子—交定理][设 $K$ 为代数语言中的一族结构。$"HSP"(K)$ 同余模，当且仅当 $K$ 承认 Day 项列；$"HSP"(K)$ 同余分配，当且仅当 $K$ 承认 Jónsson 项列。若 $M$ 承认 Jónsson 项列，则对任意同余 $alpha,beta$ 都有
$ [alpha,beta]_M = alpha inter beta $。
因此同一等式在每个同余分配簇的成员中成立。]

#proof[平衡步链与项运算相容，Day 位移引理据此将四元相容关系沿交错同余链推移，从而得到模性。Jónsson 项列给出分配性；把相应恒等式代入项条件，并结合换位子不超过交的一般上界，即得换位子与交相等。]

二元布尔格以中位项给出 Jónsson 项列，故其生成簇同余分配。二元异或群具有 Day 项列 $(x_0,(x_1 x_2)x_3,x_3)$，但其平方的同余格含有 $M_3$，因而不同余分配且不承认 Jónsson 项列。空语言的四元集之同余格含有 $N_5$，故不同余模且不承认 Day 项列；二元交半格则不是阿贝尔结构，其顶同余的换位子仍为顶同余。

== 向量格中的序结构、表示与主理想函数演算

设 $R$ 为交换环，$X$ 为集合，$A subset.eq R^X$ 为 $R$-子模。函数 $f in A$ 视为强度量，$A$ 上取值于 $R$-模 $M$ 的 $R$-线性映射 $Phi$ 视为广延量，点值 $delta_x(f)=f(x)$ 是基本例子。有限支撑权 $w$ 给出
$ Phi_w(f)=sum_(x in op("supp")(w)) w(x)f(x) $。
若 $A$ 含各点特征函数，则此对应为单射；在有序交换半环上，$Phi_w$ 保持非负性当且仅当各 $w(x)$ 非负。严格正映射是正线性映射且在正锥上无核。密度作用定义为 $(g*Phi)(f)=Phi(g f)$；在平方非负的约化交换 $R$-代数中，严格正性保证
$ g_1*mu_0=g_2*mu_0 => g_1=g_2 $。
沿代数同态 $alpha$ 的推前还满足互反律
$ alpha_*(alpha(b)*Phi)=b*alpha_*Phi $。

对预序 $R$-模间的线性映射 $T$，若每个序区间的像均有界，则称 $T$ 序有界；若 $T=T_1-T_2$，其中 $T_1,T_2$ 为正线性映射，则称 $T$ 正则。正映射均序有界，而序有界性只需在每个正区间 $[0,x]$ 上检验；这类映射对加法、数乘和复合封闭。

#theorem[Riesz–Kantorovich 定理][设 $K$ 为线性有序域，$E$ 为格序 $K$-向量空间，$F$ 为 Dedekind 完备的格序 $K$-向量空间。则 $cal(L)_b(E,F)$ 是 Dedekind 完备的格序向量空间。对 $T in cal(L)_b(E,F)$ 及 $x>=0$，有
$ T^+x=op("sup")lr(\{T y|0<=y<=x\}) $，$ T^-x=op("sup")lr(\{-T y|0<=y<=x\}) $，
以及
$ abs(T)x=op("sup")lr(\{abs(T y)|abs(y)<=x\}) $。
此外，$T$ 序有界当且仅当 $T$ 正则，且 $T=T^+-T^-$ 是最小的 Jordan 分解。]
#proof[正部由正区间上确界的上包络作加法与正齐次延拓得到，负部、模及格运算随即由逐点公式确定。正则性等价与最小性则由正算子序的逐点比较推出。]

在偏序阿贝尔群中，Riesz 分解性质要求由 $0<=u<=x+y$ 分解出 $u=u_1+u_2$，其中 $0<=u_1<=x$ 且 $0<=u_2<=y$。它与有限集 Riesz 插值及非负 $2 times 2$ 细分等价，格序阿贝尔群均满足这一性质。保二元上确界的线性映射称为 Riesz 同态；它等价于保下确界、正负部、模或正负部不交，其核是实心子集。

在向量格中，$x perp y$ 指 $abs(x)⊓abs(y)=0$；若 $y perp x-y$，则称 $y$ 为 $x$ 的片段。实心子空间称为序理想，对任意存在的上确界封闭的序理想称为带。在 Archimedean 向量格中，不交补 $S^d$ 是带，且由 $S$ 生成的带等于 $S^(d d)$。若每个元均可分解为带及其不交补中的元之和，则得到带投影；Dedekind 完备时每个带均为投影带。

序收敛由下确界为零的向下有向集控制误差，强序收敛则由同指标的递减网控制。Dedekind 完备格序群中二者等价，序柯西网恰为序收敛网；Dedekind $sigma$-完备性给出相应的序列结论。由真 Dedekind 切割得到的完备化中，原空间的嵌入保序、保一切已存在的上下确界且像序稠密；相对一致完备化则取该像的相对一致闭包。

对拓扑空间 $X$，令 $S(X)$ 为稠密开集上的连续实函数按定义域交上相等所得的商空间；它是 Archimedean 向量格，并包含 $C(X,bb(R))$。若 $u$ 为强序单位，则定义
$ norm(x)_u=op("inf")lr(\{r>=0|abs(x)<=r u\}) $。
#theorem[Krein–Kakutani 与 Ogasawara–Maeda 表示][若 $E$ 为具有强序单位 $u$ 的 Archimedean 实向量格，则归一化实 Riesz 特征组成紧 Hausdorff 空间 $Omega_u$，赋值映射
$ E -> C(Omega_u,bb(R)) $
是等距序嵌入，其像一致稠密，并把 $u$ 映为常函数 $1$。对任意 Archimedean 实向量格 $E$，带格是完备布尔代数；其 Stone 谱 $Omega_E$ 给出忠实表示，使每个 $x in E$ 对应于某个稠密开集上的连续函数，并在公共定义域上保持线性运算和格运算。]
#proof[归一化特征空间是紧区间乘积中的闭集；范数达到与分离引理给出等距性和序嵌入，格正规形给出稠密性。一般情形则选取极大两两不交正元族，以谱带定义局部 Dedekind 切割；局部函数的连续性及表示的忠实性由带演算得到。]

逐点乘积诱导 Riesz 双同态 $S(X_1) times S(X_2) -> S(X_1 times X_2)$；在 $bb(R)$ 上，定义于 $bb(R) without \{0\}$ 的倒数函数表明 $S(bb(R))$ 严格大于全局连续函数空间。Riesz 子空间是对上确界封闭的线性子空间；由线性子空间生成的 Riesz 子空间具有有限“上确界—下确界”和对偶的正规形。Riesz 双同态在每个非负切片上保格。正交可加算子在不交元之和上可加；Popov 算子再要求片段集上的像序有界，Uryson 算子则要求整体序有界，由此得到 $U(E,F) subset P(E,F) subset O(E,F)$，倒数算子说明第一个包含可以严格。

设 $e>=0$，主序理想为
$ E_e=lr(\{x in E|exists c in bb(R), c>=0 and abs(x)<=c e\}) $。
这里 $f$-代数是指非负元乘积非负且乘法与两侧格运算相容的格序代数。
#theorem[主序理想上的函数演算][设 $E$ 为 Dedekind 完备实向量格且 $e>=0$。则 $E_e$ 具有以 $e$ 为单位的交换实 $f$-代数结构；$e$ 的片段是幂等元，并通过带投影作用于 $E_e$。对 $q>0$，正锥上存在实幂 $x^q$；它在阶梯函数上逐片计算，并满足
$ x^p x^q=x^(p+q) $，$ (x^p)^q=x^(p q) $，$ (x y)^q=x^q y^q $。
实幂还具有正齐次性、下方序连续性以及相应的 Young、Bernoulli 和凸性不等式。]
#proof[乘积由 Freudenthal 二进带投影和的序上确界构造，再用正负部作双线性延拓；片段上的计算给出结合律、交换律和单位律。实幂由伸缩的二进 Riemann–Stieltjes 和定义，阶梯函数上的精确公式及单调逼近推出幂律和不等式。]

== 形式顶点代数：局部性、重构与共形实现

设 $R$ 为交换环，$V$ 为 $R$-模。形式顶点算子是系数属于 $op("End")_R(V)$ 的下截断形式分布
$ A(z)=sum_(n in bb(Z)) A_n z^(-n-1) $，即对每个 $v in V$，当 $n$ 充分大时 $A_n v=0$。

#definition[形式场运算][对 $k in bb(N)$，定义 Hasse 除幂导数
$ D_k A(z)=sum_(m in bb(Z)) (-1)^k binom(-m-1,k) A_(-m-1-k) z^(-m-1) $。
它满足 $D_0 A=A$、$D_1 A=partial A$ 及 $k!D_k A=partial^k A$。令 $cal(N)$ 表示正规序，统一的整数次场乘积定义为
$ A_(n)B=cases(A_(n)^"res" B & n>=0, cal(N)(D_k A,B) & n=-k-1, k in bb(N)) $，
其中 $A_(n)^"res" B=op("Res")_z (z-w)^n A(z)B(w)$。常数场 $r op("id")_V z^0$ 的正阶 Hasse 导数为零，是正规序的左单位，并与任意场零阶局部。给定 $T in op("End")_R(V)$，若 $lr([T,A_n])=(partial A)_n$ 对所有 $n$ 成立，则称 $A$ 关于 $T$ 平移协变；若
$ (z-w)^N lr([A(z),B(w)])=0 $，则称 $A,B$ 相互局部，局部阶为 $N$。]

这些运算满足统一的 Leibniz 法则与左导数恒等式
$ partial(A_(n)B)=(partial A)_(n)B+A_(n)(partial B), quad (partial A)_(n)B=(-n)A_(n-1)B $。
Borcherds 迭代公式将 $(X_(q)Y)_n$ 展开为 $X,Y$ 的模所组成的双重级数。平移协变性对加法、数乘、导数、正规序及场乘积封闭。

#lemma[Dong 引理][设 $A,B,C$ 两两局部，且 $A$ 与 $C$、$B$ 与 $C$、$A$ 与 $B$ 的局部阶分别为 $N_1,N_2,N_3$。则 $A_(n)B$ 与 $C$ 的局部阶在 $n>=0$ 时不超过 $N_1+N_2+N_3$，在 $n=-k-1$ 时不超过 $N_1+N_2+N_3+k+1$。]

形式顶点代数由真空向量、翻译算子和状态—场对应组成，满足真空、创生、导数、协变与局部性公理。

#theorem[存在与重构定理][设 $R$ 为 $bb(Q)$-代数，$1 in V$ 为真空向量，$T in op("End")_R(V)$，并给定一族形式场 $F^i$。假设 $T_1=0$，每个 $F^i$ 关于 $T$ 平移协变，$F_n^i_1=0$ 对所有 $n>=0$ 成立，任意两个生成场相互局部，且迭代负模单项式张成 $V$。则存在唯一的形式顶点代数结构，使得
$ Y(F_(-1)^i_1,z)=F^i(z) $。
其状态—场对应在负模单项式上由右嵌套场乘积给出，并满足创生公式
$ F_(-k-1)^i_1=frac(1,k!)T^k(F_(-1)^i_1) $。]

#proof[负模张成的结构归纳保证状态—场对应良定，Dong 引理给出局部性，其余公理由协变性和真空条件直接验证。若另一结构在生成态上给出相同场，则创生公式迫使它在全部负模单项式上一致。]

#proposition[张量积][任意两个形式顶点代数在 $V_1 ⊗_R V_2$ 上具有典范张量积结构，其纯张量模满足
$ (a_1⊗a_2)_(n)(b_1⊗b_2)=sum_(p in bb(Z)) (a_1)_(p)b_1⊗(a_2)_(n-1-p)b_2 $。
其真空为 $1⊗1$，翻译算子为 $T_1⊗op("id")+op("id")⊗T_2$；若两个因子的局部阶分别为 $N_1,N_2$，则张量积中的相应局部阶为 $N_1+N_2$。]

设 $R$ 为 $bb(Q)$-代数。对状态 $omega$，令 $L_n=omega_(n+1)$。称 $omega$ 是中心荷为 $c$ 的共形向量，若
$ omega_(0)=T, quad omega_(1)omega=2omega, quad omega_(2)omega=0, quad omega_(3)omega=frac(c,2)1, quad omega_(j)omega=0 "(j>=4)" $。
若 $L_0v=Delta v$，则称 $v$ 的共形权为 $Delta$；再要求 $L_n v=0$ 对所有 $n>0$ 成立时称其为初级态，而仅要求 $L_1v=0$ 时称其为拟初级态。

#theorem[Virasoro 刻画][状态 $omega$ 是中心荷为 $c$ 的共形向量，当且仅当 $L_(-1)=T$ 且对所有整数 $m,n$ 有
$ lr([L_m,L_n])=(m-n)L_(m+n)+frac(m^3-m,12)c delta_(m+n,0)op("id")_V $。
若真空向量无 $R$-挠，则中心荷唯一。]

特别地，权为 $Delta$ 的状态 $v$ 为初级态，当且仅当
$ lr([L_m,v_(n)])=((m+1)Delta-m-n-1)v_(m+n) $
对所有整数 $m,n$ 成立。共形向量自身局部阶为 $4$，初级态与共形向量的局部阶为 $2$。

分级限制条件要求 $V$ 由整数次空间 $V_(n)$ 直和分解，各空间有限维且负次部分消失，并满足 $1 in V_(0)$ 及
$ u_(k)v in V_(m+n-k-1) quad (u in V_(m), v in V_(n)) $。
此时翻译使权增加 $1$，且 $lr([L_0,u_(k)])v=(m-k-1)u_(k)v$。在特征零域上，$V_(n)$ 恰为 $L_0$ 的 $n$-特征空间；$L_0$-对称双线性型使不同权空间正交，有限维对偶基收缩与基的选取无关。配置空间上的逆洗牌交替和给出余单纯上边缘，其平方为零。

对形式顶点代数模 $W$，由集合 $S$ 生成的子模是所有单模向量 $v_(n)s$ 的线性张成。Li 的局部系统换位公式把留数乘积穿过正规序，并留下有限修正项。若 $rho$ 满足 $omega_(0)^W rho=0$，则真空样向量引理给出从伴随模到 $W$ 的典范模同态；当伴随模不可约且 $rho!=0$ 时该同态单射。$bb(N)$-可分级模以及 CFT 型、全纯和有理性条件均沿相应分级与完全可约结构定义。

作为重构定理的例子，设 $K$ 为特征零域，$L$ 带对称不变双线性型，中心参数为 $a$。真空模上的电流场 $J^x(z)$ 相互二阶局部，负模张成整个真空模，且 $x mapsto (J^x)_(-1)1$ 单射；故得到唯一的泛仿射形式顶点代数，并满足
$ (x_(-1)1)_(0)(y_(-1)1)=([x,y])_(-1)1 $。
若 Heisenberg 空间 $H$ 有归一化对偶框 $(e_i,f_i)$，则
$ omega_("Heis")=frac(1,2)sum_i (e_i)_(-1)(f_i)_(-1)1 $
是中心荷为 $op("dim")_K H$ 的共形向量，生成电流态均为权 $1$ 的初级态。

最后，在特征零域上，小 $N=4$ 超共形李超代数具有 Neveu–Schwarz 与 Ramond 两个扇区，其生成元为中心元、Virasoro 模、三个电流模及四个费米模，并带有典范奇偶分级和三角分解。不可约最高权模 $L(c,h,s;p_0)$ 由中心荷、共形权、电流荷与真空奇偶完全分类。复数域上的归一化特征标在平凡模上取 $1$ 或 $-1$；Wakimoto 分母可写成 theta 商，满足模 $S$、$T$ 变换及半周期平移的符号规律，并在相应收敛带内不为零。

== 共形代数、Borcherds 恒等式与带电自由费米子

设 $R$ 为交换环，$A$ 为 $R[∂]$-模。

#definition[共形代数][
共形 $lambda$-乘积是 $R$-双线性映射 $c:A times A -> A[lambda]$，记 $c(a,b)=a∘_lambda b$，并满足
$ (∂a)∘_lambda b=-lambda(a∘_lambda b), quad a∘_lambda(∂b)=(∂+lambda)(a∘_lambda b). $
其第 $n$ 个系数给出 $a_(n)b$，乘以 $n!$ 得到除幂模乘积；零次乘积还给出左乘。共形转置由
$ c^"op"(a,b)=b∘_(-∂-lambda)a $
定义。保持乘积的 $R[∂]$-线性映射是态射，满足
$ D(a∘_lambda b)=D(a)∘_lambda b+a∘_lambda D(b) $
的 $R[∂]$-线性自同态是共形导子。平移算子 $∂$ 本身总是共形导子。
]

结合性要求 $x∘_lambda(y∘_mu z)=(x∘_lambda y)∘_(lambda+mu)z$，交换性要求 $x∘_lambda y=y∘_(-∂-lambda)x$。反对称转置与共形 Jacobi 恒等式定义李共形代数；Hom-Lie、左对称、Novikov 与泊松结构由相应的扭曲 Jacobi、预结合及 Leibniz 条件给出。

#lemma[算子值求值与移位恒等式][
在多参数空间 $A[lambda_i]$ 上，可把谱多项式代入算子 $P in (R[lambda_i])[∂]$，所得乘积记为 $u∘_P v$，求值记为 $op("ev")_P$。对任意 $Q$ 有
$ (Q(∂)u)∘_P v=Q(-P)(u∘_P v), quad op("ev")_P(c^"op",u,v)=op("ev")_(-∂-P)(c,v,u). $
特别地，混合结合律给出移位恒等式
$ x∘_lambda(y ast_(-∂-mu)z)=(x∘_lambda y) ast_(-∂-mu)z. $
]

该求值与纯谱变量代换、共形导子及共形同构相容；二元、三元恒等式只需在 $R[∂]$-生成集上验证。左对称乘积的转置差 $x ast_lambda y-y ast_(-∂-lambda)x$ 是李共形括号；交换乘积与反对称括号情形下，两种 Leibniz 形式等价。

现设 $V$ 为形式顶点代数，即带有真空、平移算子、状态—场对应及局部性公理。状态 $a$ 对应场
$ Y(a,z)=sum_(n in bb(Z))a_(n)z^(-n-1), $
并以 $T$ 记平移。在 $bb(Q)$-代数上，局部性与唯一性给出状态—场乘积恒等式
$ Y(a_(n)b,z)=Y(a,z)_(n)Y(b,z). $
当 $n=-1$ 时它是正规序，负模由 Hasse 导数表示。

#theorem[Borcherds 迭代公式][
设 $R$ 为 $bb(Q)$-代数，$a,b,c in V$，$q,n in bb(Z)$。则
$ (a_(q)b)_(n)c=sum_(i=0)^infinity(-1)^i binom(q,i)a_(q-i)(b_(n+i)c)-sum_(i=0)^infinity(-1)^i binom(q,i)(-1)^q b_(n+q-i)(a_(i)c). $
其中两个级数逐点有限。
]

#proof[由状态—场乘积恒等式把各项化为顶点算子，利用互局部性和 Cauchy–Jacobi 恒等式展开，再比较形式变量的系数。局部阶保证各级数逐点有限，Hasse 导数给出所需的除幂形式。]

对互局部顶点算子，相应的 Cauchy–Jacobi 恒等式在任意交换环上成立。在 $bb(Q)$-代数上，若两场的局部阶为 $N$，则有
$ lr([a_(m),b_(n)])=sum_(j=0)^(N-1)binom(m,j)(a_(j)b)_(m+n-j), $
而斜对称性为
$ a_(n)b=sum_(j=0)^infinity frac((-1)^(n+j+1),j!)T^j(b_(n+j)a). $
零模满足 Leibniz 规则，诱导 $V$ 对 $T$ 的像之商上的括号，并在 $bb(Q)$-代数上给出到 $op("End")_R(V)$ 的李代数同态。中心元素恰为各模与所有场模交换者，亦可由非负模与所有 $(-1)$-模交换刻画；在 $bb(Q)$-代数上，中心是顶点子代数，其 $(-1)$-乘积结合，且
$ a_(-k-1)b=frac(1,k!)(T^k a)_(-1)b. $

#definition[带电自由费米子代数][
令 $M=(bb(Z) arrow.r_0 R) times (bb(Z) arrow.r_0 R)$，并赋予由第一、第二分量配对得到的双曲二次型 $q$。带电自由费米子代数定义为 $cal(F)_R=op("Cl")(M,q)$。记两族典范生成元为 $psi_m$ 与 $psi_n^ast$，它们满足
$ psi_m^2=(psi_n^ast)^2=0, quad psi_m psi_n+psi_n psi_m=0, quad psi_m psi_n^ast+psi_n^ast psi_m=delta_(m,n). $
]

任意满足这些关系的两族元素唯一延拓为代数同态。厄米共轭交换两族生成元并反转乘积次序；指标平移把两族指标同时加 $r$，电荷共轭把 $psi_k$ 与 $psi_(-1-k)^ast$ 互换，二者分别给出自同构。以 $psi_m$（$m<0$）及 $psi_n^ast$（$n>=0$）为湮灭模，正规序把产生模置于左侧，并线性延拓到自由代数；特别地，
$ op("NO")(psi_k psi_(k+m)^ast)=cases(psi_k psi_(k+m)^ast & "若" k >= 0, -psi_(k+m)^ast psi_k & "若" k < 0). $

其 Fock 空间是以有限子集为指标的基向量的有限支撑线性组合。带 Koszul 符号的产生、湮灭算子给出 $cal(F)_R$ 的表示，每个向量均由真空经代数作用得到。对偶空间上的右作用与真空期望配对互为伴随，且该配对左右非退化；移位真空归一化，真空期望在指标平移与电荷共轭下不变。

#theorem[带电 Wick 定理][
对任意 $s in bb(Z)$、$r in bb(N)$ 及整数指标 $m_i,n_j$，有
$ lr(chevron.l s | psi_(m_0) dots psi_(m_(r-1)) psi_(n_(r-1))^ast dots psi_(n_0)^ast | s chevron.r)=op("det")_(i,j)lr(chevron.l s | psi_(m_i) psi_(n_j)^ast | s chevron.r). $
]

反向次序的共轭公式、多线性有限和及 Fock 自同态版本同样成立。二点函数满足
$ lr(chevron.l s | psi_p psi_q^ast | s chevron.r)=delta_(p,q)1_(p<s), quad lr(chevron.l s | psi_q^ast psi_p | s chevron.r)=delta_(q,p)1_(s<=p). $
以这些二点函数为系数的形式 Laurent 级数 $G_r$ 满足 $(1-z w)G_r=z^(-r)w^(-r)$。

正规序二次型在每个 Fock 基向量上只有有限贡献，故电流算子
$ a_m=sum_(k in bb(Z))op("NO")(psi_k psi_(k+m)^ast) $
定义良好。它们满足
$ lr([a_m,a_n])=m delta_(m+n,0)op("id"), quad lr([a_m,psi_n])=psi_(n-m), $
保持费米子电荷并使权下降 $2m$。零模按电荷对角作用，正模逐点幂零并湮灭移位真空；对偶电流与真空期望配对相伴随。

在 $bb(Q)$-代数上，零常数项的非交换幂级数指数可逆，交换元满足指数加法律；交换情形中的形式对数满足 $op("exp")(-sum_(n=1)^infinity frac(u^n,n))=1-u$。中心标量级数可移入指数，并给出伴随型 BCH 恒等式。正模哈密顿量
$ H_+(t)=sum_(n=1)^infinity t_n a_n $
两两交换，其指数满足群律并固定移位真空；负模指数由 $H_-(y)=sum_(n=1)^infinity frac(y^n,n)a_(-n)$ 构造并保持对偶真空。相应共轭按形式级数平移费米子模，例如
$ e^(H_+(t))a_(-n)e^(-H_+(t))=a_(-n)+n t_n op("id"). $
对有限字母表，正负模顶点算子满足 Weyl 关系
$ e^(H_+(X))e^(-H_-(Y))=product_(i,j)(1-X_i Y_j)e^(-H_-(Y))e^(H_+(X)). $

最后，自由秩一与秩二模上的共形乘积分别由一个和八个结构多项式唯一决定。Virasoro 括号为
$ lr([L_lambda L])=(∂+2lambda)L, $
而 $W(a,b)$ 由
$ lr([L_lambda M])=(∂+a lambda+b)M, quad lr([M_lambda L])=((a-1)∂+a lambda-b)M, quad lr([M_lambda M])=0 $
给出。它们在任意交换环上均为有限生成 $R[∂]$-模上的李共形代数。

== 形式顶点代数的态射、模与 Zhu 归纳

设 $R$ 为交换环。形式顶点代数 $A$ 在 $R$-模 $V$ 上由真空向量、平移 $T$ 和场 $ Y(a,z)=sum_(n in bb(Z)) a_(n)z^(-n-1) $ 给出；顶点算子逐向量截断，而满足截断条件的模式族可反向构造顶点算子。保持真空及全部模式的 $R$-线性映射称为同态，双射同态称为等价。含真空且对模式封闭的子模称为顶点子代数，吸收两侧模式的子模称为双边顶点理想；顶点中心为 $ cal(C)(A)=lr(\{a in V | forall n in bb(N), a_(n)=0\}) $。子代数对交、像与原像封闭且自动为 $T$-不变，同态的核是理想；理想给出带泛提升的商代数。等价保持并反映这些结构，代数结构可沿模式交织的单射、满射或线性等价转移，局域性亦随之传递。

#definition[顶点模][设 $M$ 为 $R$-模。$A$ 在 $M$ 上的模结构是关于 $a$ 线性的顶点算子族 $Y_M(a,z)$，满足真空归一化 $Y_M(chevron.l 0 chevron.r,z)=1_M(z)$、平移协变 $Y_M(T a,z)=partial_z Y_M(a,z)$、两两局域以及场乘积结合性 $Y_M(a_(n)b,z)=Y_M(a,z)_(n)Y_M(b,z)$。模同态是满足 $phi(a^M_(n)u)=a^N_(n)phi(u)$ 的 $R$-线性映射。]

这些公理给出模的 Borcherds–Cauchy–Jacobi 恒等式及换位形式，特别有 $ lr([a^M_(0),b^M_(n)])=(a_(0)b)^M_(n) $。在 $bb(Q)$-代数上，状态空间自身是伴随模；零模、直积、限制标量及线性转移均自然构造。模式稳定的子模诱导子模与商模，并具有泛提升。称非平凡且无真非零理想者为单纯代数，称非平凡且无真非零子模者为不可约模。

#theorem[同构、不可约性与零化子][若 $f:A -> B$ 为代数同态，则 $A/op("ker")f tilde.eq op("im")f$；若 $phi:M_1 -> M_2$ 为模同态，则 $M_1/op("ker")phi tilde.eq op("im")phi$。非平凡代数单纯，当且仅当它到任一非平凡形式顶点代数的同态均为单射；不可约模之间的同态为零或同构。零化子 $op("Ann")_V(M)=op("ker")Y_M$ 是双边顶点理想，真空属于其中当且仅当 $M$ 为零模。若 $I subset.eq op("Ann")_V(M)$，则模作用唯一下降到 $A/I$，且下降模的零化子为 $op("Ann")_V(M)/I$。]

在 $bb(Q)$-代数上，顶点理想恰为 $T$-不变子模；伴随模不可约则原代数单纯。

复数情形中，固定真空和共形向量并交织全部模式的二阶反线性对合，与满足 Dong–Lin 伴随律的正定 Hermitian 型定义酉性。酉性给出 $B(L_(-r)u,v)=B(u,L_r v)$，故 $L_0$ 自伴；不同权空间彼此正交，所有负权空间消失。对子模 $S$，其交换子为 $op("Com")(S,V)=lr(\{v in V | forall alpha in S, forall n in bb(N), alpha_(n)v=0\})$；在 $bb(Q)$-代数上它是顶点子代数，而由集合生成的顶点子代数是包含该集合的最小者。

#proposition[酉 Heisenberg 分解][设 $V$ 非负分级，$w$ 为权一秩一 Heisenberg 生成元且 $L_1w=0$。令 $omega_w=frac(1,2)w_(-1)w$，则 $omega_w$ 是中心荷为 $1$ 的共形向量，且 $omega-omega_w in op("Com")(chevron.l w chevron.r,V)$。若代数酉，则负模式单项式按多重指标正交；指标相同时内积为 $product_n n^(mu(n))mu(n)!B(b,b')$。由纯张量 $alpha times.o b$ 到 $alpha_(-1)b$ 的映射给出 $chevron.l w chevron.r times.o op("Com")(chevron.l w chevron.r,V)$ 与 $V$ 的线性等价，并兼容全部模式。]

#proof[伴随律与 Heisenberg 换位关系给出上述内积公式；精确正交性、生成性和模式公式遂给出该线性等价。]

以下设 $K$ 为特征零域，$A$ 分级限制。对 $a in V_(k)$，定义 $ a∘b=sum_(j>=0)binom(k,j)a_(j-2)b $ 及 $ a ast b=sum_(j>=0)binom(k,j)a_(j-1)b $。令 $O(V)=op("span")_K lr(\{a∘b | a,b in V\})$，则星乘积使 $A(V)=V/O(V)$ 成为结合代数。模中由全部正模式消去的向量组成奇异子空间 $Omega(M)$，其上由零模式诱导典范的 $A(V)$-作用。

模式 Lie 代数为
$ hat(frak(g))(V)=(V times.o_K K lr([t,t^(-1)]))/op("im")(T times.o 1+1 times.o upright("d")/upright("d")t) $，
其换位关系为
$ lr([a_([m]),b_([n])])=sum_(j>=0)binom(m,j)(a_(j)b)_([m+n-j]) $。
每个顶点模诱导其表示。若 $a in V_(k)$，则 $D_0(a_([n]))=(k-n-1)a_([n])$ 给出内部 $bb(Z)$-分级及三角分解；非正次数部分典范映到 $A(V)$，零次数生成元 $a_([k-1])$ 映为 $lr([a])$，负次数生成元映为零。

对满足 $h_(0)=0$、$h_(1)h=chevron.l 0 chevron.r$ 且 $h_(n)h=0$（$n>=2$）的权一状态，Li 算子
$ Delta(lambda h,z)=op("exp")(sum_(k>=1)frac(lambda(-1)^(k+1),k)h_(k)z^(-k)) $
给出移位模；其中 $h_(0)$ 作用为标量 $lambda$，子模与不可约性不变，非平凡情形下 $lambda != 0$ 时它不同构于伴随模。

对任意左 $A(V)$-模 $Z$，广义 Verma 模 $M_0(Z)=U(hat(frak(g))(V)_+)times.o_K Z$ 具有内部 $bb(N)$-分级，其场相互局域并满足非负留数乘积相容性。定义正规序偏差场 $D(a,b;z)=Y_0(a_(-1)b,z)-:Y_0(a,z)Y_0(b,z):$；其全部模式生成的子模记为 $R(Z)$，它是分级顶点子模，且与零次部分交为零。

#theorem[Zhu 归纳与不可约对应][商模 $M(Z)=M_0(Z)/R(Z)$ 是 $bb(N)$-可分级的形式顶点模，其零次部分典范同构于 $Z$，并由该部分生成。每个映入形式顶点模、取值于奇异子空间且交织 $A(V)$-作用的线性映射，均唯一提升为模同态。令 $J(Z)$ 为所有与 $M(Z)_(0)$ 交为零的分级顶点子模之和，并置 $L(Z)=M(Z)/J(Z)$；则 $L(Z)$ 的零次部分仍同构于 $Z$。若 $Z$ 是简单 $A(V)$-模，则 $L(Z)$ 的分级顶点子模只有零与全模；若 $lr([omega])$ 在 $Z$ 上为标量 $c_0$，则 $L_0$ 在 $L(Z)_(d)$ 上为 $c_0+d$，且 $L(Z)$ 作为形式顶点模不可约。]

#proof[模式 Lie 代数的三角分解及包络代数的分级给出 $M_0(Z)$ 的分级和局域场。偏差场的换位公式与零次消失表明 $R(Z)$ 对全部场模式稳定，故商继承模结构。零次交为零及 $A(V)$ 的零模式作用给出顶层同构、生成性和泛提升。最后，$J(Z)$ 的极大性、$Z$ 的简单性以及标量 $L_0$-作用分别给出分级不可约性与完全不可约性。]

例如，$bb(C)$ 上共形向量为零的代数取复共轭与标准正定 Hermitian 型后是酉的，其 Zhu 代数同构于 $bb(C)$，相应简单诱导模非平凡。又如 $bb(Q)lr([X])$ 的零导数代数因理想 $(X)$ 而不单纯，而导数 $upright("d")/upright("d")X$ 给出的代数是单纯的。

== Virasoro 代数与加权 Leavitt 路径代数

设 $K$ 为交换环。Virasoro 代数的底层是有限支撑函数空间 $K^{(bb(Z))}$ 与 $K$ 的直积，基元记为 $d_n$ 与 $C$。若 $K$ 为 $bb(Q)$-代数，定义
$ lr([d_m,d_n]) = (n-m)d_(m+n) + delta_(m+n,0) frac(m^3-m,12) C. $
每个元素唯一地写成有限线性组合，物理约定取 $L_n=-d_n$。其中心为 $K C$，导理想为自身；负、零、正三角部分分别由 $d_n$（$n<0$）、$d_0,C$ 及 $d_n$（$n>0$）张成，正部分由 $d_1,d_2$ 生成。更一般的中心二闭上链为 $ (c m^3+h m)delta_(m+n,0) $，其中线性项可由零模平移消去。

在特征零域 $K$ 上，对 $alpha,beta in K$ 令 $V_(alpha,beta)$ 具有基 $lr(\{v_k | k in bb(Z)\})$，并令
$ d_n v_k=(alpha+k+beta n)v_(n+k). $
于是 $d_0$ 的特征值为 $alpha+k$，其特征空间张成整个模。

#theorem[中间系列模的分类][模 $V_(alpha,beta)$ 不可约，当且仅当 $alpha in.not bb(Z)$ 或 $beta in.not lr(\{0,1\})$。在可约情形，规范上子模对其下子模的商仍不可约；整数平移 $alpha |-> alpha+m$ 以及 $beta=0,1$ 之间的对偶均给出相应的模同构。]

再令 $d_n$ 的次数为 $n$，$C$ 的次数为 $0$；该分级李代数由 $d_(-2),d_(-1),d_1,d_2$ 生成。线性映射 $delta$ 称为半导子，若
$ delta(lr([x,y]))=frac(1,2)lr((lr([delta(x),y])+lr([x,delta(y)]))). $

#theorem[分级与刚性][每个次数非零的齐次半导子恒为零，而零次齐次半导子均为恒等映射的标量倍。因此所有半导子恰为 $K$ 乘以恒等映射，且不存在非平凡的转置 Poisson 结构。]

#proof[$d_0$ 的特征空间均为直线；不变子模与这些特征空间的交仍张成该子模，模作用在整数指标间的传递关系遂给出不可约性判据。对四个生成元计算半导子并利用换位关系递推，可确定所有齐次半导子；非零次数者消失，零次者只剩标量恒等映射。]

扭曲 $N=2$ 超共形李超代数含参数 $nu$：$nu=frac(1,2)$ 给出 Neveu–Schwarz 情形，$nu=0$ 给出 Ramond 情形；它具有二分级、Virasoro 嵌入及谱流自同构。级 $k$ 的极小模型中心荷为 $c_k=frac(3k,k+2)$，初级场标号为满足选择奇偶条件的 $(l,q,s)$，其共形权与 $U(1)$ 荷分别为
$ h=frac(l(l+2)-q^2,4(k+2))+frac(s^2,8), quad Q=frac(q,k+2)-frac(s,2). $
在 $s=0$、$abs(q)<=l$ 时有 $frac(abs(Q),2)<=h$，且 $h=Q/2$ 当且仅当 $q=l$；在 $s=plus.minus 1$、$abs(q-s)<=l$ 时有 $frac(c_k,24)<=h$，等号当且仅当 $q=s(l+1)$。场识别保持 $Q$ 及 $h$ 模整数不变，电荷共轭保持 $h$ 并使 $Q$ 变号。张量积满足
$ c_("tot")=3abs(I)-6sum_(i in I)frac(1,k_i+2), $
故临界条件 $c_("tot")=3(abs(I)-2)$ 等价于 $sum_(i in I)frac(1,k_i+2)=1$。

光滑圆周上，万有覆盖的保向微分同胚群作用于周期向量场。Gelfand–Fuchs 上闭链为
$ omega(xi,eta)=frac(1,2pi)integral_0^(2pi) xi(theta)eta^((3))(theta) dif theta, $
由此得到光滑 Virasoro 中心扩张。其正则对偶上的有限余伴随作用含 Schwarzian 项，无穷小作用由三阶 Bol 算子
$ xi u'+2xi'u+q x i^((3)) $
给出，并满足配对不变性及 Kirillov 型公式。矩阵圈群相应的 Kac–Moody 上闭链为
$ frac(1,2pi)integral_0^(2pi)op("tr")(Lambda_1(theta)Lambda_2'(theta))dif theta; $
其规范余伴随作用与圆周向量场组成半直积，经典 Sugawara 势为 $D-frac(1,2kappa)op("tr")(A^2)$。

设 $k$ 为交换环，$V$ 为箭图，每条箭头 $e$ 带有正整数权 $w(e)$。加权 Leavitt 路径代数 $L_k(V,w)$ 是由顶点 $u$、实箭头副本 $e_i$ 及幽灵箭头副本 $e_i^*$（$i<w(e)$）生成的自由非幺代数按加权关系所得的商，并由此获得泛性质。单位权情形与通常的未加权 Leavitt 路径代数典范同构；交换实、幽灵箭头的对合以及由箭头副本给出的整数分级也是典范的。

在每个正则顶点选取一条权最大的出边作为特殊边。双图字母由实、幽灵副本组成，相邻字母若构成由特殊边产生的禁用对则不能相连；不含禁用相邻对的路径称为正规双路径。无出口圈是顶点简单且没有出口的闭路；其顶点按相互可达性分成类 $Gamma$，每类 $gamma$ 具有基圈和目标路径集 $Lambda_gamma$。由这些圈上的顶点生成的理想记为 $I(P_c(V))$；实、幽灵路径的单项式张成整个代数，并满足前缀三歧性。

#theorem[Hazrat–Preusser 正规形][对任意交换环 $k$、任意箭图及任意合法特殊边选择，所有正规双路径的取值构成 $L_k(V,w)$ 的 $k$-基。其左正则表示是忠实的；若 $k$ 非平凡，则每个顶点及每条正规双路径的取值均非零。]

#theorem[无出口圈与理想结构][无出口圈理想同构于以 $Gamma$ 为指标、系数为 $k[x,x^(-1)]$、行列指标集为 $Lambda_gamma$ 的有限支撑矩阵代数直和。域上任意箭图的每个非零元经双侧乘法可化为一个顶点幂等元，或化为无出口圈上常数项非零的多项式。对行有限箭图，不含非零幂等元的理想包含于 $I(P_c(V))$，理想乘法交换且理想格分配；遗传饱和顶点集生成的商同态之核正是相应顶点理想。有限顶点集时单位元为全体顶点之和，而无出口圈上的顶点角代数同构于 $k[x,x^(-1)]$。]

#proof[定义关系把任意双路径化为正规双路径；左正则表示把目标顶点基元送到路径基元，从而同时给出张成性与线性无关性。实、幽灵单项式张成及前缀三歧性给出矩阵--Laurent 分解，双侧乘法则给出约化定理。顶点迹与矩阵元引理推出理想格结论，圈的正负整数幂给出角代数同构。]

单圈玫瑰箭图的路径代数典范同构于 Laurent 多项式环；双圈箭图中第一圈有出口，故其角元素不可逆。无圈的双顶点箭图没有无出口圈，因而其非零双边理想必含非零幂等元。

== 复 Hurwitz 连分数、Jacobi–Perron 算法与数字平均

#definition[复 Hurwitz 连分数][
设 $alpha=(alpha_1,alpha_2)in bb(R)^2$。对 $z=x+i y in bb(C)$，定义
$ lr([z])_alpha=lr(chevron.l floor(x-alpha_1)+1, thin floor(y-alpha_2)+1 chevron.r), quad U_alpha=lr(\{x+i y in bb(C) | alpha_1-1<=x<alpha_1, thin alpha_2-1<=y<alpha_2\}). $
当 $alpha=(frac(1,2),frac(1,2))$ 时省略下标。令 $T_alpha(0)=0$，并在 $z!=0$ 时令 $T_alpha(z)=z^(-1)-lr([z^(-1)])_alpha$。定义余项 $r_(alpha,n)(z)=T_alpha^n(z-lr([z])_alpha)$，以及数字 $a_(alpha,0)(z)=lr([z])_alpha$、$a_(alpha,n+1)(z)=lr([r_(alpha,n)(z)^(-1)])_alpha$；终止后数字置零。由这些数字的转移矩阵定义分子、分母 $p_(alpha,n),q_(alpha,n)$ 及收敛分数 $p_(alpha,n)/q_(alpha,n)$。称 $alpha$ 可容许，若 $alpha_1+i alpha_2$ 到 $0$ 的距离小于 $1$，到 $1,i,1+i$ 的距离均不超过 $1$；四个距离都严格小于 $1$ 时称为严格可容许。可容许参数集记为 $cal(D)$。
]

每个 $U_alpha$ 的面积为 $1$，边界面积为 $0$，删去 $bb(Q)(i)$ 不改变面积。经典参数下，去心方块的反演像是以 $-1,i$ 为圆心的闭单位圆外域与以 $1,-i$ 为圆心的开单位圆外域之交；闭方块删去原点后的反演像到闭单位圆盘的距离为 $sqrt(2)-1$。

#lemma[柱集与有限分割][
对 $b in bb(Z)[i]$，令
$ cal(C)_alpha(b)=lr(\{z in U_alpha without lr(\{0\}) | lr([z^(-1)])_alpha=b\}). $
这些柱集构成去心方块的可数 Borel 分割，$T_alpha$ 在每个柱集上双射到其像，逆映射为 $w arrow.r (w+b)^(-1)$。映射及其迭代的正像和逆像均保持平面零集。若边界轨道
$ S_alpha=union.big_(j>=0)T_alpha^j(partial U_alpha) $
被有限多个广义圆覆盖，则 $T_alpha$ 承认模零意义下的有限分割，其原子可取为 $U_alpha$ 内部删去这些圆后所得集合的非空开子集。可容许时零柱集为空。
]
#proof[取整函数可测，而 $z^(-1)-b in U_alpha$ 给出局部逆。反演保持零集，有限圆覆盖控制边界轨道，因而各柱集之像与有限个原子之并只差零集。]

#theorem[终止与收敛][
若 $alpha in cal(D)$，则 $z in bb(Q)(i)$ 当且仅当某个 $r_(alpha,n)(z)$  vanishes；在最小终止指标处，分母非零且 $z=p_(alpha,n)/q_(alpha,n)$。经典参数下，若 $z in.not bb(Q)(i)$，则 $norm(a_n(z))>=sqrt(2)$ 对所有 $n>=1$ 成立，分母在终止前严格增长，且 $p_n/q_n -> z$。当 $r_n(z)!=0$ 时，
$ norm(z-p_n/q_n)<=kappa^(-1)/(norm(a_(n+1))norm(q_n)^2), quad kappa=op("min")(1-frac(1,2)(1+frac(1,sqrt(2))), frac(sqrt(2)-1,sqrt(2)))>0. $
除参数 $(1-frac(sqrt(3),2),frac(1,2))$ 外，一般可容许参数下的每个不终止轨道均收敛。在该例外参数处，$z_0=-frac(sqrt(3),2)-frac(i,2)$ 是 $T_alpha$ 的不动点，其正指标数字恒为 $i$，且 $q_(3k+2)(z_0)=0$，故收敛分数及直接有限求值均不收敛到 $z_0$。
]
#proof[转移矩阵满足 Euler–Cassini 恒等式，并给出互素性、分母增长及完全商重构；仿射完全商恒等式和余项乘积公式即使在分母为零时仍成立。可容许性使闭方块落入闭单位圆盘，严格可容许时还落入某个半径小于 $1$ 的圆盘；角点排除与紧致性产生两步压缩，唯一障碍由上述不动点实现。]

#definition[Jacobi–Perron 算法][
设 $R$ 为交换环，$m>=0$。对 $b=(b_0,dots,b_m)in R^(m+1)$，令 $B(b)$ 为 $(m+2)$ 阶矩阵，其前 $m+1$ 列构成下移位块，最后一列为 $lr((1,b_0,dots,b_m))^T$。于是 $op("det")B(b)=(-1)^(m+1)$，且 $B(b)$ 幺模。对数字列 $(b_k)$，定义累计矩阵 $P_0=I$、$P_(k+1)=P_k B(b_k)$。对 $v in bb(R)^(m+1)$，令 $v_0=v$，并取 $b_k=(floor(v_(k,0)),dots,floor(v_(k,m)))$；若 $op("fract")(v_(k,0))!=0$，则
$ v_(k+1)=lr((op("fract")(v_(k,1))/op("fract")(v_(k,0)), dots, op("fract")(v_(k,m))/op("fract")(v_(k,0)), 1/op("fract")(v_(k,0)))), $
否则算法终止。$m=0$ 时，经坐标交换后与通常连分数的转移矩阵共轭。
]

每个非负整数数字列还在 $bb(Z)^(m+2)$ 上诱导幺模维数群，严格正向量是其序单位。

#theorem[射影收敛与对偶锥][
记 $theta_i^((k))=(P_k)_(i+1,m+1)/(P_k)_(0,m+1)$。若 $(P_k)_(0,m+1)$ 最终为正且各 $theta_i^((k))$ 趋于 $theta_i$，则称数字列收敛到 $theta$。对非负数字列，收敛到 $theta$ 等价于相应嵌套对偶锥的交恰为
$ lr(\{t lr((1,theta)) | t>=0\}). $
若末位数字最终至少为 $1$，这又等价于相应维数群只有一个归一化维数态。若 $b_(k,i)>=0$、$b_(k,m)>=1$，且存在 $C$ 使 $b_(k,i)<=C b_(k,m)$，则数字列收敛；非负而非终止的取整轨道，其数字列收敛回初值。周期可容许数字列收敛到正向量 $theta$，使 $lr((1,theta))$ 成为某个 $P_p$ 的 Perron 特征向量。令 $m=1$、$b_k=(beta_k,0)$。若 $beta_k>=1$ 单调不减且 $sum_(k>=0)frac(1,beta_k)<infinity$，则对偶锥交含两个线性无关向量；但存在非单调序列满足 $beta_k>=1$ 与 $sum_(k>=0)frac(1,beta_k)<1$，其连分数仍收敛并具有唯一归一化维数态。
]
#proof[显式逆矩阵、行列式公式和 Bernstein 递推给出累计矩阵的结构。恒等式
$ P_k lr((1,v_k))^T=(product_(j<k)op("fract")(v_(j,0)))^(-1)lr((1,v))^T $
联系余项与射影极限；取整轨道的末位数字支配其余数字，故满足有界比条件。对偶锥刻画全部可能极限，而周期性与 Effros–Shen 构造分别给出坍缩和发散情形。]

设 $x=lr([0;a_1,a_2,dots])$ 为 $(0,1)$ 中的无理数。记 $cal(E)_beta$ 为满足 $sum_(i=1)^m a_i<=m beta$ 对所有 $m>=1$ 成立的数集，严格不等号对应的数集记为 $cal(E)_(<alpha)$；又令
$ cal(C)_N=lr(\{x=lr([0;a_1,a_2,dots]) | 1<=a_i<=N thin (i>=1)\}). $
对 $L>=1$，周期插入映射在每个长度为 $L$ 的数字块前插入一个 $1$，使原数字 $a_m$ 位于第 $m+floor(frac(m-1,L))+1$ 位；提取这些位置所得映射是插入映射在无理数上的左逆。

#theorem[前缀平均与有界数字 Cantor 集][
若 $1<alpha<beta$ 且 $L(beta-alpha)<alpha-1$，则周期插入把 $cal(E)_beta$ 映入 $cal(E)_(<alpha)$，提取映射在该像上是指数 $frac(L,L+6)$ 的 Hölder 映射，从而
$ op("dim")_H(cal(E)_beta)<=(1+frac(6,L))op("dim")_H(cal(E)_(<alpha)). $
又 $cal(C)_N$ 紧且随 $N$ 单调，$cal(C)_0=emptyset$，$cal(C)_1=lr(\{lr([0;1,1,dots])\})$。若 $d<1$、$N>=2$ 且 $2^(d-1)<=1-frac(2,N+1)$，则 $d<=op("dim")_H(cal(C)_N)$，故 $op("dim")_H(cal(C)_N)->1$。
]
#proof[插入后的前缀和由若干个 $1$ 与原序列的一个前缀组成，故前缀平均严格下降。连续分母的指数估计及其块尺度版本给出 Hölder 指数；柱集覆盖给出 $cal(C)_N$ 的维数下界，令 $N$ 趋于无穷即得极限。]

例如，$sqrt(2)-1$ 的经典 Hurwitz 数字为 $0,2,2,dots$；$z_1=(1-frac(sqrt(2),2))(1+i)$ 的数字在 $0$ 后交替为 $2-2i$ 与 $-2-2i$。全 $1$ 的二维 Jacobi–Perron 数字收敛到黄金比，三维数字 $(0,1)$ 收敛到 $(lambda^(-1),lambda)$，其中 $lambda^3=lambda^2+1$；取 $beta_k=4^(k+1)$ 则得到单调发散的 Effros–Shen 例。

== $delta$-导子、Hom-代数、4-代数与自由反交换代数

设 $R$ 为交换环，$A$ 为非结合 $R$-代数。其交换中心为
$Z_"comm"(A)=lr(\{c in A | forall x in A, c x=x c\})$；形心映射是满足
$phi(x y)=phi(x)y=x phi(y)$ 的 $R$-线性自同态。给定 $delta in R$，满足
$phi(x y)=delta(phi(x)y+x phi(y))$ 的线性映射称为 $delta$-导子，参数为 $1$ 时即通常导子。零映射、$delta=0$、$delta=1$ 或形心映射均属平凡情形。若 $A$ 有单位元，代入单位元可得 $(1-2delta)phi(1)=0$。

#proposition[$delta$-导子的刚性][设 $K$ 为域，$A$ 为有单位元的非结合 $K$-代数。每个非平凡 $delta$-导子都满足 $delta=2^(-1)$；特别地，特征为 $2$ 时不存在非平凡 $delta$-导子。若 $2 != 0$，则 $A$ 无非平凡 $delta$-导子，当且仅当每个 $2^(-1)$-导子都是形心映射。该性质在保持乘法的线性等价下不变，并对任意直积封闭。]

#proof[单位元等式先给出 $(1-2delta)phi(1)=0$。当 $2$ 可逆且 $delta != 2^(-1)$ 时，$phi(1)=0$，继续比较左右乘法即可归入零映射、$delta=0$、$delta=1$ 或形心映射；特征为 $2$ 时同样由单位元约化得到结论。直积情形逐坐标考察支撑即可，等价情形则由共轭得到。]

在 $R$-模 $A$ 上，Hom-代数由双线性乘法 $B$ 与线性扭曲 $alpha$ 组成。反对称且满足
$B(alpha x,B(y,z))+B(alpha y,B(z,x))+B(alpha z,B(x,y))=0$
时称为 Hom-Lie 代数；满足
$B(alpha x,B(y,z))=B(B(x,y),alpha z)+B(alpha y,B(x,z))$
时称为 Hom-Leibniz 代数。乘法性要求
$alpha(B(x,y))=B(alpha x,alpha y)$，而 Hom-Lie 代数恰为反对称的 Hom-Leibniz 代数。取 $alpha$ 为恒等映射即恢复通常的 Lie 代数与左 Leibniz 代数；Yau 扭曲以及子代数、理想、商和第一同构定理均保持相应结构。

若 $P$ 与 $alpha$ 交换且
$B(P x,P y)=P(B(P x,y))=P(B(x,P y))$，则称 $P$ 为平均算子。其像为 Hom-子代数，满射时其核为双侧理想；诱导括号 $B_P(x,y)=B(P x,y)$ 保持 Hom-Leibniz 恒等式与乘法性。幂等平均算子还由其像与核的内部直和刻画。

设 $A$ 具有由 $(A_m)_(m in bb(Z))$ 给出的内部 $bb(Z)$-分次，并满足
$B(A_m,A_n) subset.eq A_(m+n)$ 及 $alpha(A_m) subset.eq A_(m+k)$。

#proposition[分次 Hom-代数的乘法性][若 $k != 0$，则 $(A,B,alpha)$ 是乘法性的，当且仅当对所有 $x,y in A$ 都有 $B(alpha x,alpha y)=0$ 与 $alpha(B(x,y))=0$。若 $k=0$，只需在齐次元上检验乘法性；若 $k != 0$ 且 $alpha$ 为满射，则乘法性迫使 $B=0$。]

#proof[对齐次元 $x in A_m$、$y in A_n$，乘法性等式两侧分别落在 $A_(m+n+2k)$ 与 $A_(m+n+k)$ 中；当 $k != 0$ 时内部分次的这两个分量交为零，故等式成立当且仅当两侧均为零。双线性给出 $k=0$ 时的齐次检验，满射性则使 $B(alpha x,alpha y)=0$ 推出 $B=0$。]

$4$-代数是满足 $(a^2)(a^2)=0$ 的交换非结合代数。无特征假设时，线性化给出
$4 thin lr(((a^2)(b^2)+2(a b)^2))=0$ 与
$8 thin lr(((a^2)(a b)+(b^2)(a b)))=0$。若 $2$ 可逆，则有
$(a^2)(b^2)+2(a b)^2=0$ 及
$(a b)(c d)+(a c)(b d)+(a d)(b c)=0$；若此外某个 $c^3-c$ 为单位，或 $3$ 可逆，则 $(a^2)(a b)=0$。该类对同构、子代数、理想和商封闭。平方理想 $A^2$ 是由所有乘积生成的双侧理想，而 $A$ 为亚交换代数当且仅当 $A^2$ 上的乘法恒为零。满足 $rho(a^2)rho(a)=0$ 的作用称为 Eilenberg 模；其分裂零扩张总是 $4$-代数，而当 $2$ 可逆时，该扩张为 $4$-代数也反过来刻画模条件。

自由反交换代数 $F(X)$ 是自由非幺非结合代数对由所有平方生成的理想之商，具有自然 $bb(N)$-分次和泛性质。再对由所有双重乘积 $(a b)(c d)$ 生成的理想取商，得到自由亚交换反交换代数。记 $P$ 为二者之一，齐次投影 $pi_d$ 给出精确的幂理想刻画：当 $m>=1$ 时，
$a in P^m <=> pi_d(a)=0 quad (d<m)$。

在非结合词上，次数—字典序先比较次数，再依次比较左右子树。生成元均为正则词；复合词 $u v$ 正则，当且仅当 $u,v$ 正则且 $v<u$。

#theorem[Shirshov 正则词基][设 $X$ 为线性有序集，$R$ 为任意交换环。则所有正则词在自由反交换代数 $F(X)$ 中的像构成一个 $R$-基；特别地，它们在任意特征下线性无关，并在 $R$ 非零时均非零。]

#proof[反复利用反交换关系与次数—字典序，可将每个词化为零，或化为同次数正则词及其负号，故正则词张成 $F(X)$。线性独立性由首项指数互异且高次项消失的三角判据得到；首项系数为 $1$，因而论证不依赖 $R$ 的特征。]

借助该基，可取以正则词为生成元的自由结合含幺代数 $U(X)$，并以右乘嵌入 $rho$ 表示 $F(X)$。泛导子给出 Fox 偏导数，满足
$partial_x(a b)=partial_x(a)rho(b)-partial_x(b)rho(a)$。生成元赋值可唯一延拓为导子；自同态诱导 $U(X)$ 的自同态，并满足偏导数及雅可比矩阵的链式法则。有限字母表上，导子的循环散度是雅可比矩阵的迹在交换子商中的像。

上述限制具有尖锐性：特征为 $3$ 的五维 $4$-代数不满足 $(a^2)(a b)=0$，其正则作用也不是模；特征为 $2$ 的二维 $4$-代数可以不是亚交换的。域上二维 $4$-代数在 $2$ 可逆时恰有三个同构类，而交换 Heisenberg $4$-代数给出维数为 $2n+1$ 的亚交换例子。在 $R times R$ 上，次数为 $1$ 的分次移位还给出乘法非零的乘法性 Hom-Lie 代数。

== 阿贝尔堆、桁、弱左括号与 Zinbiel 代数

设 $T$ 为可能为空的集合。若三元运算 $lr([x,y,z])$ 满足
$ lr([x,y,y]) = x = lr([y,y,x]), quad lr([x,y,z]) = lr([z,y,x]), quad lr([x,lr([y,z,u]),v]) = lr([x,u,lr([z,y,v])]) $，
则称 $T$ 为阿贝尔堆。给定 $e in T$，令 $x +_e y = lr([x,e,y])$，并以 $e$ 为零元、$lr([e,x,e])$ 为 $x$ 的逆元，则得到阿贝尔群，称为 $e$-收缩。若阿贝尔堆上还给定结合乘法，并对堆运算两侧分配：
$ a dot lr([b,c,d]) = lr([a dot b, a dot c, a dot d]), quad lr([a,b,c]) dot d = lr([a dot d, b dot d, c dot d]) $，
则称 $T$ 为结合的双侧桁。保持三元运算的映射称为堆同态，同时保持乘法者称为桁同态；对两种运算封闭的子集称为子桁。满足 $e dot t = t dot e = e$ 的元素称为吸收元；乘法半群具有双侧单位元与双侧逆元的桁称为可括号化桁。

改变基点时，$lr([x,e_1,e_2])$ 给出两个收缩之间的群同构，而交换群上的 $lr([x,y,z]) = x - y + z$ 是堆的标准来源；堆同态在基点处诱导收缩群之间的同态。环 $R$（不必有单位）由此成为桁 $cal(T)(R)$，其零元为吸收元；反之，吸收元 $e$ 处的收缩连同原乘法是非幺结合环 $cal(R)(T;e)$，且 $cal(R)(cal(T)(R);0) tilde.eq R$、$cal(T)(cal(R)(T;e)) tilde.eq T$。子桁按包含构成完备格，并沿同态取像与原像；同构把子桁、吸收元与可括号化性互相转移。

在乘积堆 $T times T$ 上，
$ (a,x) op("tw")_e (b,y) = (a dot b, lr([a dot y, e dot x dot y, x dot b])), quad (a,x) op("sd")_e (b,y) = (a dot b, lr([a dot y, e, x dot b])) $
分别是扭曲积与半直积乘法：$e$ 为中心元时前者是桁乘法，$e$ 为吸收元时后者是桁乘法，且此时二者同构。图 $lr(\{ (f(x), x) | x in T \})$ 为子桁，当且仅当 $f$ 是堆同态并满足带权 Rota–Baxter 型恒等式，例如 $f(x) dot f(y) = f(lr([f(x) dot y, e, x dot f(y)]))$。乘法 $(a,x) t r i a n g l e r i g h t (b,y) = (a dot b, a dot y)$ 与 $(a,x) t r i a n g l e l e f t (b,y) = (a dot b, x dot b)$ 也给出桁，其图子桁分别由左、右平均恒等式 $f(x) dot f(y) = f(f(x) dot y)$ 与 $f(x) dot f(y) = f(x dot f(y))$ 刻画。

#theorem[Prüfer–Baer–Brzeziński 对应][$T$ 上的三元运算可写成某个阿贝尔群结构下的 $x-y+z$，当且仅当 $T$ 非空且该运算满足阿贝尔堆公理。桁可括号化当且仅当其乘法半群可扩张为群；此时 $1$-收缩连同原乘法是双侧左括号。反之，双侧左括号 $A$ 以 $lr([x,y,z]) = x-y+z$ 及原乘法成为可括号化桁。]
#proof[固定基点后，堆公理给出收缩群的结合律、交换律与逆元，故非空堆与阿贝尔群互相确定。可括号化时，单位元与逆元使乘法成为群，两侧分配律把 $x +_1 y$ 翻译为左、右括号恒等式；反向由括号恒等式与群公理直接验证。]

设 $R$ 为含单位结合环，$S$ 为其中每个元素皆幂零的非幺子环，则 $1+S$ 是 $cal(T)(R)$ 的可括号化子桁。对非幺子环 $S_1,S_2,S_3$，$R = S_1 + S_2 + S_3$ 等价于 $R = lr([1+S_1, 1+S_2, 1+S_3])$。例如 $bb(Z)$ 中的奇数构成子桁 $2bb(Z)+1$，但它不可括号化；$bb(Z)/4bb(Z)$ 中的 $lr(\{1,3\})$ 则可括号化。

设 $R$ 为交换环，$Z$ 为非幺非结合 $R$-代数。若
$ (x * y) * z = x * (y * z) + x * (z * y) $，
则称 $Z$ 为 Zinbiel 代数。此时 $(x * y) * z = (x * z) * y = x * (y circle.small z)$，其中对称化乘积 $x circle.small y = x * y + y * x$ 交换且结合，右乘算子两两交换。定义左幂滤过 $gamma_0(Z)=Z$、$gamma_(k+1)(Z) = Z * gamma_k(Z)$ 与双边下中心列 $L_0(Z)=Z$、$L_(k+1)(Z) = L_k(Z) * Z + Z * L_k(Z)$；二者重合，滤过递减，且 $gamma_i(Z) * gamma_j(Z) subset.eq gamma_(i+j+1)(Z)$。因此 $Z$ 幂零当且仅当某个 $gamma_k(Z)$ 为零。双边理想 $I$ 的商 $Z/I$ 仍是 Zinbiel 代数，其理想与子代数对应于 $Z$ 中包含 $I$ 者。

#theorem[有限维 Zinbiel 代数的可解性][设 $F$ 为任意域，$Z$ 为有限维 Zinbiel $F$-代数。则其对称化代数中每个元素幂零，存在 $M$ 使所有 $M$ 重对称化乘积为零；$Z$ 右幂零，因而可解。]
#proof[有限维性与右交换性给出对称化代数中逐元素幂零及一致幂零界；结合右乘迭代的阶乘公式，右幂级数有限步归零。导序列包含于右幂级数，故右幂零蕴含可解。]

元素 $z$ 的左迭代幂 $z^(lr([1])) = z$、$z^(lr([n+1])) = z * z^(lr([n]))$ 满足
$ z^(lr([m])) * z^(lr([n])) = binom(m+n-1, m-1) z^(lr([m+n])) $，
且对称化的 $n$ 重幂等于 $n!$ 倍的左迭代 $n$ 次幂；特别地，在特征 $p$ 的环上，右乘算子的 $p$ 次迭代恒为零。沿交换 $R$-代数 $Omega$ 的标量扩张 $Omega times.o_R Z$ 仍是 Zinbiel 代数，并与子模乘积、左幂滤过及导序列相容；在域扩张下，幂零性与可解性由扩张代数下降。作为模型，$cal(D)_R = plus.big_(m in bb(N)) R e_m$，$e_m * e_n = binom(m+n+1, m) e_(m+n+1)$，在特征零时不可解；其 $d$ 阶截断在域上幂零。

弱左括号 $S$ 同时是加法逆半群与乘法逆半群，并满足 $a dot (b+c) = a dot b - a + a dot c$ 与 $a dot a^* = -a + a$；斜左括号与 Clifford 半群都自然给出这种结构。令 $lambda_a(b) = -a + a dot b$，$rho_b(a) = lambda_a(b)^* dot a dot b$。

#theorem[弱左括号的辫子解][在弱左括号 $S$ 中，加法与乘法的幂等元集合相同，且两种运算在幂等元上一致；加法半群是 Clifford 半群。映射 $r_S(a,b) = (lambda_a(b), rho_b(a))$ 满足辫子方程，并且完全正则，即它属于某个子群。]
#proof[括号恒等式把加法侧的局部群结构转移到乘法侧，故幂等元重合且加法半群为 Clifford 半群。$lambda$ 为同态、$rho$ 为反同态，给出辫子方程；完全正则性由元素具有交换逆元得到。]

若乘法逆半群也是 Clifford 半群，则称 $S$ 为对偶弱左括号；其结构理论包括弱子括号、理想与商，以及由斜左括号构成的强半格。

== 非幺泊松代数与八元数结构

设 $R$ 为交换环。以下先讨论不要求乘法单位的泊松代数，再研究由 Cayley–Dickson 倍增产生的八元数。

#definition[非幺泊松代数][设 $P$ 为交换结合 $R$-代数，不要求有单位。若 $R$-双线性映射 $B:P times P -> P$ 满足
$ B(x,x)=0, quad B(x,B(y,z))+B(y,B(z,x))+B(z,B(x,y))=0, quad B(x,y z)=B(x,y)z+y B(x,z), $
则称 $(P,B)$ 为非幺泊松代数。同时对乘法与括号封闭的子模称为泊松子代数；若 $P I subset.eq I$ 且 $B(P,I) subset.eq I$，则称 $I$ 为泊松理想。若每个泊松子代数都是泊松理想，则称该代数为 Dedekind 代数。]

括号恒为零的元构成泊松中心，括号像的线性张成构成导出子模；$P^2$ 与零化子均为泊松理想。若 $2$ 在 $R$ 中可逆，定义乘积 $x * y=x y+B(x,y)$，并称每个乘法封闭子模均为双边理想的代数为 $H$-代数。

#theorem[非幺泊松代数的结构][代数 $(P,B)$ 为 Dedekind，当且仅当每个单生成泊松子代数均为泊松理想；泊松理想之商仍为 Dedekind。域上 Dedekind 代数满足 $[P,P] subset.eq P^2$。若 $2$ 可逆，则 $(P,B)$ 为 Dedekind 当且仅当以 $x * y=x y+B(x,y)$ 为乘积的代数是 $H$-代数。]

此外，域上的有限维交换结合代数若满足 $A^2=A$，则必有乘法单位。

设 $A$ 为有单位的非结合 $R$-代数，并带 $R$-线性对合。若对每个 $x$ 存在 $t_x,n_x in R$，使
$ x+overline(x)=t_x 1, quad x overline(x)=n_x 1, $
则称该对合为标量对合。此时每个元素满足
$ x^2-t_x x+n_x 1=0, $
其正幂均落在线性张成的 $1,x$ 中，故代数是幂结合的。参数化 Cayley–Dickson 倍增 $cal(D)_gamma(A)$ 的底层模为 $A times A$；迭代塔 $A_t(R;gamma)$ 从 $R$ 出发逐次倍增。倍增后仍交换当且仅当原代数交换且对合恒等，仍结合当且仅当原代数交换且结合；标量对合还保持柔性。带标量对合的交错代数是 Allison 可结构化代数。

Zorn 分裂八元数由二阶向量矩阵实现，元素分解为两个互补的对角幂等元以及上、下两个三维向量分量，其乘法由三维点积和叉积给出。

#theorem[Cayley–Dickson 阶梯与分裂八元数][迭代塔具有典范基 $e_0,dots,e_(2^t-1)$；若 $R$ 满足强秩条件，其自由秩为 $2^t$。存在由参数递归决定的系数，使
$ e_i e_j=sigma_t(i,j)e_k, quad N(x)=sum_(i=0)^(2^t-1) eta_i x_i^2, $
其中 $k$ 是 $i,j$ 的逐位异或。当 $t<=3$ 时代数是交错的且范数可乘；当 $t>=4$ 且 $2!=0$ 时不再交错，并在 $4 gamma_0 gamma_1 gamma_2 gamma_3!=0$ 时失去范数合成性。Zorn 分裂八元数满足
$ x^2=op("tr")(x)x-N(x)1, $
且 $x$ 可逆当且仅当 $N(x)$ 是 $R$ 中的单位；其交换中心、三个核及结合中心均为 $R 1$。由 $1,x,y$ 生成的子代数线性张成于 $1,x,y,x y$，因而是结合的。]

实数域上参数全为 $-1$ 且 $t<=3$ 时得到除代数；特征非二的有限域上，非零参数的四元数及更高层均分裂。非平凡环上的 Zorn 分裂八元数则已有非零零因子和平方零元。

记实数域上参数全为 $-1$ 的三层塔为紧八元数 $bb(O)$。Cayley–Dickson 三元组由三个两两正交的单位虚元组成，第三个还与前两个之积正交。对分裂八元数 $O_s$，记 $L_x,R_x$ 为左右乘，并令 $c(x,y)=x y-y x$、$a(x,y,z)=(x y)z-x(y z)$。

#proposition[例外群与导子][环自同构群 $op("Aut")(bb(O))$ 即 $G_2$；其元素自动为实线性的，并保持范数与叉积。$G_2$ 在 Cayley–Dickson 三元组、正交单位虚元对及单位球面 $S^6$ 上传递，且
$ op("Sp")(1) tilde.eq op("SU")(2) arrow.r.hook op("SU")(3) arrow.r.hook G_2 $
分别描述相应的稳定子链。特征零的域上，$op("Der")_K(O_s) tilde.eq frak(g)_2$，后者是十四维单李代数。任意交换环上，
$ D_(x,y)=(L_x L_y-L_y L_x)+(L_x R_y-R_y L_x)+(R_x R_y-R_y R_x) $
是导子，且 $D_(x,y)(z)=c(c(x,y),z)-3a(x,y,z)$。]

最后，对非结合环 $S$ 记其交换结合中心为 $cal(Z)(S)$。中心正则元是非零且左乘为单射的中心元；形式分数 $r/c$ 构成有单位的中心商环。正则元非空时，$S$ 典范嵌入其中；无零因子且中心非平凡时，中心的分式环是域，并与中心商环的结合中心典范同构。

#theorem[Bruck–Kleinfeld 定理][设 $D$ 为特征非二域 $F$ 上无零因子的有单位非结合交错代数，且其交换结合中心为 $F 1$。则 $D$ 是八维非结合除代数，并同构于一个 Cayley–Dickson 八元数代数。若 $S$ 不一定有单位，但为无零因子的非结合交错环，中心非平凡且 $2S!={0}$，则其中心商环是中心分式域上的八维交错除代数，并同构于一个 Cayley–Dickson 八元数代数。]

#proof[先证明核与中心一致且换位子的平方落在中心，由此得到每个元素满足首一二次方程，并构造迹、共轭及各向异性范数。再对含单位的有限维真子代数取范数正交补，识别所得扩张为 Cayley–Dickson 倍增；反复倍增迫使维数为八。非幺情形先过渡到中心商环。]

== 单纯形维数群与含单位的偏序阿贝尔群

#definition[带点与含单位的偏序阿贝尔群][设 $A$ 为加法交换群，偏序对平移不变。指定非负元 $x$ 后，$(A,x)$ 称为带点偏序阿贝尔群；若对每个 $a$ 存在 $n in bb(N)$ 使 $-n x <= a <= n x$，则称 $x$ 为序单位，并称 $(A,x)$ 为含单位的偏序阿贝尔群。态射是保持指定元的单调加法同态。对 $P=(A,x)$，集合
$ A_x = lr(\{ a in A | exists n in bb(N), -n x <= a <= n x \}) $
是以 $x$ 为序单位的最大加法子群。]

分别以带点群与含单位群为对象的范畴记作 $cal(P)$ 与 $cal(U)$。遗忘单位性质的函子以把 $P$ 送到 $P_x$ 的函子为右伴随。对含单位群 $A,B$，同态群 $[A,B]$ 取逐点正锥；给定保单位同态 $h:A arrow.r B$，$[A,B]_h$ 是其中以 $h$ 为序单位的最大子群。状态是取值于 $bb(R)$、保持正锥并把序单位映为 $1$ 的加法同态；维数群是有向且满足 Riesz 插值性质的偏序阿贝尔群。

#theorem[单纯形直接极限与权序列][设 $r_k$ 为正整数，$M_k$ 为 $r_(k+1) times r_k$ 阶非负整数矩阵。记 $M_(i,j)$ 为从第 $i$ 级到第 $j$ 级的过渡矩阵之积，并令
$ G = lim_(k -> infinity) bb(Z)^(r_k), quad G^+ = union.big_k iota_k(bb(Z)_+^(r_k)) $
则 $G^+$ 是尖锥，$G$ 为维数群。若对每个 $k$ 存在 $m_k$ 使 $m_k M_(0,k)u_0 in bb(Z)_(>0)^(r_k)$，则 $iota_0(u_0)$ 是序单位；步进不变的正向量列与无零行条件分别给出特例。固定 $u_0 in bb(Z)^(r_0)$，归一化状态与非负权序列一一对应，其中
$ w_k in bb(R)^(r_k), quad w_k >= 0, quad M_k^T w_(k+1)=w_k, quad sum_(i=1)^(r_0) w_0(i)u_0(i)=1. $]

#proof[非负矩阵保持各级的标准正锥，插值性质沿直接极限传递，而尖性由有限级表示得到。状态在各级限制为非负线性泛函，其兼容条件正是转置矩阵方程，反向粘合便给出所需双射。]

#theorem[幺模并锥与对偶锥][设 $A_k$ 为元素均非负的可逆整数矩阵，令
$ C_0=I, quad C_(k+1)=A_k C_k, $
$ P(A)=union.big_k C_k^(-1)(bb(Z)_+^n), quad K^*(A)=inter.big_k C_k^T(bb(R)_+^n). $
则 $(bb(Z)^n,P(A))$ 与等秩单纯形直接极限序同构，因而是维数群；每个 $u_0 in bb(Z)_(>0)^n$ 都是序单位。其状态与
$ lr(\{ w in K^*(A) | chevron.l w,u_0 chevron.r=1 \}) $
一一对应。当 $n>0$ 时状态存在，且状态唯一当且仅当 $K^*(A)$ 是单一非负射线。]

范畴 $cal(U)$ 有显式余等化子与余积。对 $f,g:A arrow.r B$，余等化子可取为按所有 $f(a)-g(a)$ 作出的商群，其正锥是 $B^+$ 的像；余积粘合各分量的单位，其正锥由公共单位及各分量正锥的像生成。因此 $cal(U)$ 是余完备的。另一方面，张量积的正锥由正元纯张量生成；Goodearl–Handelman 定理保证该锥是尖的，而两个单位的纯张量是序单位。每个保单位的正双加法映射唯一延拓为张量积上的保单位同态，由此得到以整数群为单位的幺半范畴结构。

对含单位群 $(A,u)$，区间 $Gamma(A,u)=[0,u]$ 是效应代数。对效应代数 $E$，$"Gr"(E)$ 是由 $E$ 生成并满足正交和关系的含单位偏序群，其正锥由 $E$ 的像的有限和组成。由此有 Mundici 伴随 $"Gr" tack.r Gamma$；最大序单位子群不改变相应区间。同态群中不超过单位的子同态构成广义效应代数，并给出该伴随的内部形式。

#theorem[Ravindran 等价][记 $cal(E)_R$ 为满足 Riesz 分解性质的效应代数全子范畴，$cal(U)_R$ 为满足 Riesz 插值性质的含单位偏序群全子范畴；后一性质要求由 $a_i<=b_j$（$i,j=1,2$）可求得 $c$ 使 $a_i<=c<=b_j$。函子 $"Gr"$ 与 $Gamma$ 限制为伴随等价
$ cal(E)_R arrow.l.r.double cal(U)_R. $
具体而言，插值性质推出区间效应代数的分解性质，并使余单位 $"Gr"(Gamma(A)) arrow.r A$ 为同构；分解性质推出普遍群的插值性质，并使单位 $E arrow.r Gamma("Gr"(E))$ 为同构。]

#proof[群中的插值把区间内的分解提升为普遍群中的分解，反向则由效应代数中的有限分解构造插值。普遍性质随即表明伴随的单位与余单位在相应全子范畴中互为逆同构。]

例如，对驻定矩阵 $A=mat(delim: "(", 2, 1; 1, 1)$ 及 $u_0=(1,1)$，有
$ K^*(A)=bb(R)_(>=0)((1+sqrt(5))/2,1), $
而相应权序列为
$ w_k=((3+sqrt(5))/2)^(-(k+1))((1+sqrt(5))/2,1). $
因此该幺模并锥只有一个归一化状态。

== 多项式算子演算与范德蒙德商

设 $K$ 为特征零的域，$h in K$ 且 $h != 0$。在 $K[X]$ 上令 $E_h f(X)=f(X+h)$，并记 $M_X$ 为乘以 $X$ 的线性算子。与 $E_h$ 交换的线性算子称为 $h$-移位不变算子。若移位不变算子 $Q$ 满足 $Q 1=0$，且 $Q M_X 1$ 为非零常数，则称 $Q$ 为 delta 算子；其 Pincherle 导数为 $Q'=Q M_X-M_X Q$。记 $D$ 为通常导数。满足 $p_0=1$、$p_n(0)=0$（$n>0$）以及 $Q p_n=n p_(n-1)$ 的序列称为 $Q$ 的基本多项式序列。

#lemma[逆算子与共轭关系][设 $T$ 为 $h$-移位不变算子，且 $c=(T 1)(0) != 0$。则 $T$ 有唯一双侧逆，而且任何右逆都等于它；在多项式 $p$ 上，该逆由
$ T^(-1)p=c^(-1) sum_(j=0)^infinity (1-c^(-1)T)^j p $
给出，其中级数只有有限项非零。若 $Q$ 为 delta 算子，则 $Q'1=Q M_X 1$ 是非零常数；令 $beta=(Q')^(-1)$，便有
$ lr([Q,M_X beta])=Q(M_X beta)-(M_X beta)Q=1. $
]

#theorem[Rota 伞代数定理][对每个 delta 算子 $Q$，多项式 $p_n=(M_X beta)^n 1$ 构成 $Q$ 的唯一基本多项式序列。由 $U_Q(X^n)=p_n$ 确定的线性映射 $U_Q$ 是线性同构。定义非局部乘积
$ f *_Q g=U_Q(U_Q^(-1)f thin U_Q^(-1)g), $
则
$ Q(f *_Q g)=(Q f) *_Q g+f *_Q(Q g). $
若 $S_n$ 将 $K[[X]]$ 中的级数截取到次数小于 $n$，再经 $U_Q$ 映为基本多项式之和，则 $S_n D=Q S_n$。
]

#proof[由移位不变性作差商并归纳，可知 $1-c^(-1)T$ 严格降低多项式次数，故诺伊曼级数逐多项式终止并给出所求逆算子。$Q'$ 及其逆仍为移位不变算子，而移位不变算子可按 $D$ 的幂展开并彼此交换，因此 Pincherle 恒等式给出所述共轭关系。由该交换子归纳可得 $Q p_n=n p_(n-1)$；其余条件由 $p_n$ 被 $X$ 整除及次数的三角性得到。最后，$Q U_Q=U_Q D$，故搬运通常乘法后 Leibniz 法则成立；截断与形式微分相容即给出最后一个等式。
]

现设 $B$ 为交换环，$n>=1$。对 $p=(p_0,dots,p_(n-1))$，其中各 $p_r in B[X]$，令
$ V_n=op("det") lr((X_c^r)_(r,c<n)), quad W_p=op("det") lr((p_r(X_c))_(r,c<n)). $
若 $V_n divides W_p$，则称其商 $Q_p$ 为 $p$ 的上升次序范德蒙德商；下面的定理保证该商总是存在且唯一。

#proposition[分块列范德蒙德消元][设 $A$ 为交换环，$U$ 为 $m$ 行 $m+k$ 列矩阵，$V$ 为 $k+1$ 行 $m+k$ 列矩阵，其各行记为 $v_0,dots,v_k$。对 $x in A$，令 $w(x)$ 为分量依次是 $1,x,dots,x^k$ 的列向量，并令 $C(U,V,x)$ 依次以 $U$ 的各行及 $x v_0-v_1,dots,x v_(k-1)-v_k$ 为行。则
$ op("det") mat(delim: "(", U, 0; V, w(x))=op("det") C(U,V,x). $
]

#theorem[泛范德蒙德除法][对每个交换环 $B$，$V_n$ 是 $B[X_0,dots,X_(n-1)]$ 中的正则元，即非零因子。对每个多项式组 $p$，存在唯一多项式 $Q_p$ 满足
$ V_n Q_p=W_p. $
该商关于变量对称；按置换 $sigma$ 重排 $p$ 的分量时，$Q_p$ 乘以 $op("sgn")(sigma)$，而沿环同态的基变换与取商相容。若某个 $p_r=0$，或所有 $p_r$ 的次数均严格小于 $n-1$（零多项式的次数取 $-infinity$），则 $Q_p=0$。对 $alpha in B^n$，$Q_p(alpha)$ 在坐标置换下不变，并且
$ V_n(alpha)Q_p(alpha)=op("det") lr((p_r(alpha_c))_(r,c<n)). $
]

#proof[对 $n>=2$，有 $V_n=V_(n-1) product_(c=0)^(n-2)(X_(n-1)-X_c)$；首一线性因子以及归纳所得因子在逐次扩张的变量环中均非零因子。分块恒等式可将 $V$ 的各行变为 $x v_r-v_(r+1)$（$r<k$）及 $v_0$ 得到：此变换的行列式为 $1$，而最后一列随之变为仅有末项为 $1$。另一方面，$W_p$ 是变量中的交替多项式，逐次应用差因子分解可得 $V_n divides W_p$；正则性给出商的唯一性，交替性则给出对称性与置换符号。次数消失是因为 $W_p$ 可分解为一个 $n$ 行 $n-1$ 列的系数矩阵与一个 $n-1$ 行 $n$ 列的幂矩阵之积；基变换和求值性质则由同一行列式恒等式保持。
]

例如，取 $B=bb(Z)$、$n=2$ 及 $p=(1,X^2)$，则 $V_2=X_1-X_0$，$W_p=X_1^2-X_0^2$，从而 $Q_p=X_0+X_1 != 0$；而对 $p=(1,2)$，次数消失给出 $Q_p=0$。

== 对称架、对称 quandle 及其相伴群与环

#definition[良好对合与对称结构][
设 $R$ 为架，运算按左作用记为 $y ◃ x$。映射 $sigma:R -> R$ 称为良好对合，若对任意 $x,y in R$，
$ sigma(sigma(x))=x, quad sigma(y ◃ x)=y ◃ sigma(x), quad sigma(y) ◃ x=y ◃^(-1)x. $
这里 $◃^(-1)$ 表示逆左作用。配备良好对合的架称为对称架；若还满足 $x ◃ x=x$，则称对称 quandle。
]

良好对合与逆左作用交换。恒等映射为良好对合当且仅当 $R$ 为对合架，因而平凡良好对合只出现在对合架上。相反架、二元及指标直积和单点对象均继承对称结构。对称架同态同时保持运算与良好对合，双射同态给出同构；自同构群按复合成群。若其作用在非空 $R$ 上传递，则称 $R$ 齐次；此性质在同构下不变，并推出底层架齐次。

标准例子包括：平凡 quandle $x ◃ y=y$ 可配任意对合；群 $G$ 的共轭 quandle 可配逆元映射；核心 quandle 可配恒等映射或中心对合的左乘，加法核心 quandle 则配恒等映射。三次对称群的共轭 quandle 非对合，故恒等映射不是良好对合；模 $5$、参数 $2$ 的 Alexander quandle 没有任何良好对合。二元平凡 quandle 上的换位对合无不动点，说明对合 quandle 不必具有平凡良好对合。

保持上述结构的映射组成对称架范畴和对称 quandle 范畴。等化子与纤维积分别可取为
$ lr(\{ x in R_1 | f(x)=g(x) \}) $
和
$ lr(\{ (x,y) in R_1 times R_2 | f(x)=g(y) \}). $
单点对象是终对象，直积和等化子给出全部有限极限，拉回即上述纤维积；这些泛性质由逐坐标提升的唯一性直接验证。忘掉幂等性的函子全忠实，相应遗忘函子保持有限极限。态射为同构当且仅当底层映射双射，为单态射当且仅当底层映射单射。对象 $X$ 上的切片范畴具有笛卡尔张量结构，其张量积由纤维积实现，并带辫结构。

#definition[相伴群][
对对称架 $R$，令 $cal(A)(R)$ 为由 $e_x$ 生成并满足
$ e_(y ◃ x)=e_y^(-1)e_x e_y, quad e_(sigma(x))=e_x^(-1) $
的群。
]

#theorem[相伴群的泛性质与典范作用][
对任意群 $G$，满足
$ f(y ◃ x)=f(y)^(-1)f(x)f(y), quad f(sigma(x))=f(x)^(-1) $
的映射 $f:R -> G$ 与群同态 $cal(A)(R) -> G$ 一一对应。令 $L_y(z)=y ◃ z$，则 $cal(A)(R)$ 在 $R$ 上有典范右作用，其中 $e_y$ 按 $L_y$ 作用，其逆按逆左平移作用；每个作用元均保持运算与良好对合。
]
#proof[自由群上的映射由生成元唯一延拓，而两条关系保证它下降且唯一。左平移满足 $L_(y ◃ x)=L_y L_x L_y^(-1)$ 与 $L_(sigma(x))=L_x^(-1)$，故给出所述作用。]

奇偶增广把每个生成元映到模二群的非平凡元，故每个生成元非平凡，相伴群非平凡当且仅当 $R$ 非空。二元换位例的相伴群同构于整数群；共轭 quandle 的相伴群满射到 $G$ 的相反群，而三次对称群给出非交换相伴群。

#definition[shelf 环与 quandle 环][
设 $k$ 为半环，$S$ 为 shelf。$k[S]$ 是以 $e_x$ 为基的自由 $k$-模，乘法由
$ e_x e_y=e_(y ◃ x) $
唯一地双线性延拓。当 $S$ 为 quandle 时，称其为 quandle 环。
]

#theorem[shelf 环的泛性质][
对任意非含幺 $k$-代数 $A$，满足
$ g(y ◃ x)=g(x)g(y) $
的映射 $g:S -> A$ 与非含幺 $k$-代数同态 $k[S] -> A$ 一一对应。
]
#proof[基元素张成自由模，故先规定 $e_x$ 的像即可；相容条件保证乘法保持，线性延拓给出唯一同态。]

shelf 同态与等价分别诱导代数同态与同构。rack 环中，右乘 $e_y$ 正是由 $z -> y ◃ z$ 诱导的代数自同构。quandle 环的基元均幂等；在非平凡交换半环上，其结合性等价于 quandle 平凡。同一系数条件下，一般 shelf 环交换当且仅当 shelf 交换，满足 medial 恒等式当且仅当 shelf 满足该恒等式。

设 $k$ 为交换环，定义增广 $epsilon(e_x)=1$，并令 $Delta$ 为其核。

#theorem[增广理想及其幂][
若 $S$ 非空，固定 $x_0 in S$，则 $Delta$ 是双边理想，并以
$ lr(\{ e_y-e_(x_0) | y != x_0 \}) $
为自由基；在满足强秩条件且 $S$ 有限时，其秩加一等于 $S$ 的基数。令 $Delta^0=k[S]$、$Delta^1=Delta$，并递归取 $Delta^(n+2)$ 为 $Delta^(n+1)$ 与 $Delta$ 的子模乘积，则这些幂构成降链，且均对右乘封闭。若 $Q$ 为 medial quandle，则每个幂均为双边理想，并可取相邻两项的商。
]
#proof[从任意元素减去其增广与 $e_(x_0)$ 的乘积即落入 $Delta$；对 $Delta$ 中元素，系数和为零，故差元给出唯一展开。幂链的结论由子模乘积的生成描述及右乘的自分配性得到，medial 条件进一步给出左乘封闭。]

== 杨–巴克斯特方程的括号与圈集理论

设 $X$ 为集合。对 $r:X times X -> X times X$，以 $r_(12),r_(13),r_(23)$ 表示它在 $X^3$ 各因子上的作用。

#definition[集合论方程][
量子杨–巴克斯特方程、辫方程和五边形方程分别为
$ r_(12) compose r_(13) compose r_(23) = r_(23) compose r_(13) compose r_(12) $，
$ r_(12) compose r_(23) compose r_(12) = r_(23) compose r_(12) compose r_(23) $，
$ s_(23) compose s_(13) compose s_(12) = s_(12) compose s_(23) $。
换位映射 $tau$ 将量子解与辫解互换。若所有坐标平移均双射，称解非退化；若 $r^(21) compose r=op("id")$，称酉，其中 $r^(21)=tau compose r compose tau$。
]

交换性、余交换性及 Long、FS 方程给出 BLS、FS 等类型；Lyubashenko 型解构成全忠实子范畴。

#definition[括号结构][
斜左括号在同一载体上带两个群结构，并满足
$ a dot (b+c)=a dot b-a+a dot c $。
加法交换时称左括号。右括号满足
$ (a+b) dot c=a dot c+b dot c-c $。
兼有两条规律的括号称为双侧括号。弱括号把两个群换成逆半群并满足同一斜左规律；乘法逆半群为 Clifford 半群时称对偶弱括号。
]

群括号中 $1=0$。斜左括号有加法自同构 $lambda_a(b)=-a+a dot b$，且 $lambda_(a dot b)=lambda_a compose lambda_b$；右括号有 $mu_a(b)=b dot a-a$，且 $mu_(a dot b)=mu_b compose mu_a$。弱括号中的 $lambda_a$ 仅为加法自同态。

圈集是带双射左平移并满足 Rump 圈集恒等式的原群；线性圈集还要求载体为交换群，且逆平移保持加法并满足相应复合律。

#theorem[括号、圈集与解][
对斜左括号 $A$，令
$ rho_b(a)=lambda_a(b)^(-1) dot a dot b $，
$ r_A(a,b)=(lambda_a(b),rho_b(a)) $。
则 $r_A$ 是双射、非退化的辫解。对弱括号，以 $rho_b(a)=lambda_a(b)^* dot a dot b$ 代替上式仍得到辫解；加法反向所得解是它的交换相对逆。

固定交换群 $(A,+)$，右括号结构与线性圈集结构一一对应，互逆公式为 $sigma_x=mu_x^(-1)$ 与 $a dot b=sigma_b^(-1)(a)+b$。任意圈集与左非退化酉量子解一一对应，其解映射为
$ R(x,y)=(sigma_y^(-1)(x),sigma_y^(-1)(x) dot y) $。
]

#proof[
分解恒等式 $lambda_a(b) dot rho_b(a)=a dot b$ 及 $lambda,rho$ 的复合律直接给出辫关系。右括号与线性圈集由上述互逆公式恢复；圈集情形则由酉性和第一坐标平移的双射性重构 $sigma$。
]

线性圈集自动非退化，且右括号同态与线性圈集同态对应。$q$-圈集带两种运算，第一种左平移双射并满足混合恒等式；第二种左平移均双射时称正则，正则且两个平方映射均双射时称非退化。正则 $q$-圈集给出双射辫解，非退化 $q$-圈集给出非退化解；每个斜左括号带典范非退化 $q$-圈集。非退化圈集等价于存在对偶运算，有限圈集自动非退化，其收缩仍为非退化圈集当且仅当原圈集非退化。

范畴上，左非退化对合辫解与圈集等价，左非退化对合二次集与左拟群等价；$Delta$-双射性刻画非退化圈集。若 $r$ 为左非退化辫解，其 Soloviev 导出映射为
$ r'(a,b)=(lambda_a(rho_(lambda_b^(-1)(a))(b)),a) $。
它仍为辫解，第一坐标运算自分配，并由剪切双射 $(a,b) mapsto (lambda_a(b),a)$ 与 $r$ Drinfeld 等价；对合时 $r'$ 即换位映射。

非幺环 $R$ 若对每个 $a$ 存在 $b$ 使 $a+b+a ast b=0$，称为 Jacobson 根环。括号上的环乘法定义为 $a ast b=a dot b-a-b$。

#theorem[根环、双侧括号与根基列][
每个元素均幂零的非幺环是 Jacobson 根环；根环中每个元素有唯一双侧拟逆。根环与双侧括号由
$ a compose b=a+b+a ast b $
及 $a ast b=a dot b-a-b$ 互逆对应。

右括号的根基为
$ op("Soc")(A)=op("ker")(mu)=lr(\{ a in A | forall b in A, b ast a=0 \}) $。
其上升根基列满足 $op("Soc")_0(A)=0$，且
$ x in op("Soc")_(n+1)(A) <=> forall a in A, a ast x in op("Soc")_n(A) $。
第 $n$ 项由所有 $n$ 重右结合环乘积消失刻画。对双侧括号，$op("Soc")_n(A)=A$ 当且仅当相应根环中每个 $(n+1)$ 重乘积均为零。
]

右理想是 $mu$-不变的乘法子群，并自动成为加法子群；正规右理想给出商括号。右括号模等价于乘法群的反群到 $op("Aut")(M)$ 的群同态。右括号的典范圈集非退化，其收缩同构于按根基作加法商所得的括号。

Płonka 和把交半格上的左自分配原群粘合，指标投影把运算送到交。强半格解丛则由带解的纤维 $X_alpha$ 及相容连接映射组成，总空间为 $union.sq.big_(alpha in Y) X_alpha$。

#proposition[半格构造与五边形分解][
强半格总映射先把两个元素下降到指标交所在的纤维，再施以该纤维的解；若所有纤维均为辫解，则总映射也是辫解。若各纤维满足 $r_alpha^m=op("id")$，则总映射满足 $R^(m+1)=R$；特别地，对合纤维给出 $R^3=R$。

另一方面，写 $x dot y=(s(x,y))_1$、$theta_x(y)=(s(x,y))_2$。映射 $s$ 满足五边形方程，当且仅当 $dot$ 结合且
$ theta_x(y) dot theta_(x dot y)(z)=theta_x(y dot z) $，
$ theta_(theta_x(y))(theta_(x dot y)(z))=theta_y(z) $。
对合五边形解必交换且非退化。
]

在有限集上，Kashaev–Sergeev 反变线性化给出线性五边形算子；群上的五边形解由正规子群、右横截及选择函数刻画。强半格斜左括号的总空间是对偶弱括号，其左、右映射半群均为 Clifford 半群。有限非平凡斜左括号的辫置换具有正偶数阶。

例子表明这些条件彼此独立：$bb(Z)/4bb(Z)$ 上有非平凡双侧括号，六阶二面体左括号却不是双侧括号；严格上三角 $3 times 3$ 矩阵环给出无限非交换双侧括号；存在根基列恒平凡的八元右括号；五元 Brandt 半群 $B_2$ 是弱括号但不是对偶弱括号。

== 齐次字级数与形式线性微分方程

设 $R$ 为交换环，$iota$ 为字母集。记 $iota$ 上的自由幺半群为 $cal(M)_iota$，并记 $cal(W)_iota(R)$ 为以该幺半群为基、系数在 $R$ 中的非交换字级数空间，其乘法由字的拼接诱导。对字 $w in cal(M)_iota$，以 $abs(w)$ 表示其长度，以 $S_w$ 表示字级数 $S$ 在 $w$ 处的系数。

#definition[字长滤过与齐次分量][
对 $d in bb(N)$，定义字长滤过
$ cal(F)_d = lr(\{ S in cal(W)_iota(R) | forall w in cal(M)_iota, abs(w) < d => S_w = 0 \}) . $
若对所有满足 $abs(w) != d$ 的字 $w$ 均有 $S_w=0$，则称 $S$ 为 $d$ 次齐次。齐次投影 $P_d(S)$ 保留 $S$ 在长度恰为 $d$ 的字上的系数，并将其余系数置零。
]

由定义，$P_d(S)$ 总是 $d$ 次齐次的，而 $d$ 次齐次级数属于 $cal(F)_d$；若它同时属于 $cal(F)_(d+1)$，则必为零。若 $S in cal(F)_d$，则
$ S-P_d(S) in cal(F)_(d+1), $
故可逐次作齐次分解。特别地，$cal(F)_1$ 恰由常数项为零的级数组成。字长在拼接下相加，因此该滤过对字级数乘法封闭。零级数在每个次数上都是齐次的；常数级数与乘法单位为 $0$ 次齐次，单个字母生成元为 $1$ 次齐次。

#definition[形式时间级数的卷积与导数][
形式时间级数是序列 $F=(F_k)_(k in bb(N))$，其中每个 $F_k$ 都是字级数。其柯西卷积与形式时间导数分别定义为
$ (F*G)_k = sum_(i=0)^k F_i G_(k-i), quad (D_t F)_k = (k+1)F_(k+1). $
以 $tau(S)$ 表示第零项为 $S$、正次数项均为零的常时间级数。若 $F_k in cal(F)_k$ 对所有 $k$ 成立，则称 $F$ 为滤过序列，并定义其滤过求和 $cal(S)(F)$，使
$ cal(S)(F)_w = sum_(k=0)^(abs(w)) (F_k)_w. $
]

#lemma[时间演算与滤过的相容性][
对任意形式时间级数 $F,G$，有
$ D_t(F*G) = (D_t F)*G + F*(D_t G). $
若 $F,G$ 均为滤过序列，则 $F*G$ 也是滤过序列，且
$ cal(S)(F*G) = cal(S)(F)cal(S)(G). $
]

#proof[卷积中的字长相加，因此 $F_i G_(k-i) in cal(F)_k$，从而得到滤过性质。导数公式由有限和的重新编号得到；固定一个字后，滤过求和只有有限项贡献，故求值与卷积可交换。]

现在假定 $R$ 为交换 $bb(Q)$-代数。对任意字级数 $U$，定义时间指数 $E_t(U)$ 为
$ E_t(U)_k = frac(1,k!) U^k. $
这里 $frac(1,k!)$ 通过 $bb(Q)$ 到 $R$ 的标量作用解释。

#theorem[形式线性初值问题的唯一性][
设 $R$ 为交换 $bb(Q)$-代数。若形式时间级数 $B,F,G$ 满足
$ D_t F=B*F, quad D_t G=B*G, quad F_0=G_0, $
则 $F=G$。
]

#proof[令 $H=F-G$，则 $H_0=0$ 且 $D_t H=B*H$。若 $H_0,dots,H_k$ 均为零，则第 $k$ 个系数给出
$ (k+1)H_(k+1)=sum_(i=0)^k B_i H_(k-i)=0. $
由于每个正整数在 $bb(Q)$-代数中可逆，归纳可得所有 $H_k$ 均为零。]

#theorem[时间指数的微分方程与逆][
对任意 $U in cal(W)_iota(R)$，时间指数满足
$ D_t E_t(U)=tau(U)*E_t(U), quad E_t(-U)*E_t(U)=tau(1). $
]

#proof[第一个等式由阶乘递推式直接得到。令 $H=E_t(-U)*E_t(U)$；由于 $E_t(-U)$ 的每一项都是 $U$ 的多项式，它与 $tau(U)$ 交换，故乘积法则给出 $D_t H=0$。又 $H_0=1$，取零时间级数作为方程的系数并应用唯一性定理，即得 $H=tau(1)$。]

#corollary[字级数指数的左逆][
若 $U in cal(F)_1$，则 $E_t(U)$ 是滤过序列，其滤过求和定义字级数指数
$ op("exp")(U)=cal(S)(E_t(U))=sum_(k=0)^infinity frac(1,k!)U^k, $
并且
$ op("exp")(-U) thin op("exp")(U)=1. $
]

#proof[由 $U in cal(F)_1$ 可得 $U^k in cal(F)_k$，故每个字的系数只有有限项。对时间指数的逆等式应用滤过求和与卷积的相容性，即得所述恒等式。]

== 斜左括号的结构、级数与群论对应

#definition[斜左括号][设 $(A,+)$ 与 $(A,\cdot)$ 是同一载体上的两个群，$0=1$，并且
$ a dot (b+c)=a dot b+a dot c-a $。
令 $lambda_a(b)=-a+a dot b$，则 $lambda_a$ 是加法群自同构，各 $lambda_a$ 构成乘法群到 $op("Aut")(A,+)$ 的同态，且 $a dot b=a+lambda_a(b)$。]

对元素定义星乘积 $a ast b=-a+a dot b-b=lambda_a(b)-b$；对子集 $X,Y$，记 $X ast Y$ 为所有 $x ast y$ 生成的加法子群。同态同时保持两种群运算。子括号对两种运算均封闭；左理想还要求对所有 $lambda_a$ 不变，强左理想还要求加法正规，理想则进一步要求乘法正规。将加法反序而保留乘法得到相反斜左括号；保留加法而取 $x dot y=y+x$ 得到几乎平凡结构。若交换两种运算后仍为斜左括号，则称双斜括号；若还满足 $(a+b) dot c=a dot c-c+b dot c$，则称双边斜左括号。

#lemma[星乘积的基本性质][星乘积由 $a ast b=lambda_a(b)-b$ 与 $a dot b=a+(a ast b)+b$ 互相确定，并满足
$ x ast (y+z)=x ast y+y+x ast z-y $
及其负元、乘法变体。斜左括号同态保持 $lambda$、星乘积及集合星子群；$X ast A$ 是加法正规子群。$A$ 平凡当且仅当所有星乘积为零，也当且仅当 $A ast A=bot$。]

取相反结构两次可典范地恢复原结构。在双斜括号中，每个 $lambda_a$ 都是斜左括号自同构，$op("ker")(lambda)$ 是理想，其商几乎平凡。在加法交换的双边情形，星乘积结合，左右星序列逐项相同，且有限结构右幂零。理想格是模格；对左理想 $L$ 有 $a+L=a dot L$。记 $A^2$ 为 $A ast A$ 生成的理想。

#theorem[商与同构定理][若 $I$ 是理想，则 $A/I$ 具有斜左括号结构，典范投射具有泛性质。任何在 $I$ 上为零的同态均唯一地下降，且
$ A/op("ker") f tilde.eq f(A) $。
此外，
$ S/(S inter I) tilde.eq (S+I)/I, quad (A/J)/(I/J) tilde.eq A/I $
分别给出第二、第三同构定理；$A/J$ 的子括号与理想分别同构于 $A$ 中包含 $J$ 的子括号与理想。商 $A/I$ 平凡当且仅当 $A^2 subset.eq I$。]

对理想 $I,J$，定义 $[I,J]^A$ 为 $I ast J$、$J ast I$ 及加法交换子 $[I,J]_+$ 生成的理想。相对左、右星序列由
$ L^0(X,Y)=lr(chevron.l Y chevron.r)_+, quad L^(n+1)(X,Y)=X ast L^n(X,Y) $
及
$ R^0(X,Y)=lr(chevron.l X chevron.r)_+, quad R^(n+1)(X,Y)=R^n(X,Y) ast Y $
递归定义；扩张序列在每一步再加入加法交换子。取 $X=Y=A$ 得到全局左右序列。基座与中心分别为
$ op("Soc")(A)=op("ker")(lambda) inter Z(A,+), quad zeta(A)=op("Soc")(A) inter Z(A,dot) $。
上升基座列和中心列由相继商中的基座、中心原像定义；下降中心列与导列满足
$ Gamma_1(A)=top, quad Gamma_(n+1)(A)=[Gamma_n(A),A]^A, $
$ partial_0(A)=top, quad partial_(n+1)(A)=[partial_n(A),partial_n(A)]^A $。
主列是理想格中从 $bot$ 到 $top$ 的合成列，因子中心化子 $C_A(I/J)$ 是满足 $[X,I]^A subset.eq J$ 的理想之并。

#theorem[根性、可解性与主列][对每个 $n$，
$ zeta_n(A)=top <=> Gamma_(n+1)(A)=bot $。
基座幂零等价于右幂零且加法群幂零；中心幂零等价于基座幂零且左幂零，亦即左幂零、右幂零与加法群幂零同时成立。扩张右序列满足
$ R_s^(n+1)(X,A) subset.eq op("Soc")_m(A) <=> R_s^n(X,A) subset.eq op("Soc")_(m+1)(A) $。
$A$ 可解当且仅当存在有限上升理想链，其各因子均为阿贝尔斜左括号。每个有限斜左括号都有经过任意给定理想的主列；任意两主列等长，并可配对出同构的主因子，同时保持因子中心化子以及其 $s$-因子、$c$-因子性质。]

设 $B$ 为加法群、$C$ 为乘法群。双射 $1$-上循环由作用 $lambda:C -> op("Aut")(B,+)$ 和双射 $delta:C -> B$ 组成，满足
$ delta(c dot d)=delta(c)+lambda_c(delta(d)) $。
它把乘法搬到 $B$ 上，从而给出斜左括号。令 $G_A$ 为 $(A,+)$ 按 $lambda$ 与 $(A,dot)$ 形成的半直积，并记两个因子及对角嵌入的像为 $K,C,D$。群 $G$ 的全纯群记作 $op("Hol")(G)$，其中投影为双射的子群称为正则子群。若 $lambda$ 同时是加法群同态，则称该结构为 $lambda$-同态斜左括号。$pi$-子括号要求两种群结构均为 $pi$-群；Hall $pi$-子括号还要求指数有限且不被 $pi$ 中素数整除，Sylow $p$-子括号是单点素数集情形。

#theorem[群论对应与存在定理][每个斜左括号典范地来自其恒等双射 $1$-上循环，反之亦然。半直积满足三重分解
$ G_A=K C=D C=K D $，
并有换位子公式
$ [iota_C(x),iota_K(y)]=iota_K(x ast y) $。
固定加法群上的斜左括号结构与全纯群的正则子群一一对应，同构类则与正则子群的共轭类一一对应；有限 $p$-群情形可缩减到某个 Sylow $p$-子群内部。图集合成为正则子群，当且仅当对生成元 $x,y$ 有
$ x^(-1) phi(y)x in op("ker") phi $；
其加法版本给出由生成元构造 $lambda$-同态斜左括号的方法。若有限斜左括号的加法群与乘法群均可解，则对每个 $pi$ 存在 Hall $pi$-子括号；每个有限斜左括号都存在 Sylow $p$-子括号。若素数 $p$ 整除 $abs(A)$，则 $A$ 含一个同构于素数阶平凡斜左括号的 $p$ 阶子括号。]

#proof[上述结论分别由如下思路得到。星乘积及相反、双斜、双边情形由定义和两条分配律直接展开；理想在两种群运算下正规，故商结构与同构定理来自通常的群论构造。理想交换子的泛性质给出各幂零性、可解性及上升、下降序列之间的对偶，主列定理则由蝴蝶二分和主因子等价得到。双射上循环搬运乘法，半直积与全纯群中的图子群分别实现其逆对应。Hall、Sylow 与 Cauchy 结论由 $G_A$ 的群论定理及子括号—子群对应下降得到。]

有限可解斜左括号的极小理想是阿贝尔的，并具有素数幂阶 $q^n$，且对每个元素有 $q dot x=0$ 与 $x^q=1$；有限单可解斜左括号因此为素数阶。每个非平凡有限斜左括号含极小非平凡子括号，而后者必为素数阶平凡结构。例如，$bb(Z)/4bb(Z)$ 上的 $a dot b=a+(1+2a)b$ 给出非平凡的二阶中心幂零结构，且该加法群上恰有两个左括号同构类；$S_3$ 上的平凡结构可解但不中心幂零；$bb(Z)/8bb(Z)$ 上的 $a dot b=a+b+2a b$ 是既非平凡也非几乎平凡的双边结构，其幂零指数为 $3$。

== 超代数的范畴几何与半交错结构

设 $R$ 为交换环。超空间是带直和分解 $M=M_0 plus.o M_1$ 的 $R$-模；满足 $M_i M_j subset.eq M_(i+j)$ 的双线性乘法给出超代数。Koszul 符号为 $epsilon(i,j)=(-1)^(i j)$，超交换性即 $x y=epsilon(i,j)y x$。对齐次元，未归一化超换位子为 $lr([x,y])_s=x y-epsilon(i,j)y x$，Jordan 超乘积为 $x y+epsilon(i,j)y x$，并按齐次分解双线性延拓；若 $2$ 可逆，二者各除以 $2$ 后相加恢复原乘法。

在 $I$-分次的 $R$-线性辫状幺半范畴中，单位值乘法性双特征 $beta:I times I -> R^times$ 在各齐次分量上扭转原辫子。乘法性给出六边形恒等式；若底范畴对称且 $beta(i,j)beta(j,i)=1$，所得结构也对称。取 $I=bb(Z)/2bb(Z)$ 及 Koszul 符号，即得超对象的 Koszul 对称结构。

在线性超空间上，令奇偶对合 $P$ 在 $M_0,M_1$ 上分别作用为 $1,-1$，并定义 $op("str")_M(f)=op("tr")(P f)$。若两个齐次分次有限自由，则 $op("str")_M(f)=op("tr")(f_(00))-op("tr")(f_(11))$，超维数为两个分次秩之差。范畴上，对双积 $X_0 plus.o X_1$ 的奇偶对合与自同态复合后取枢轴迹；球形情形下左右超迹相同。设 $A$ 为超交换超代数，偶超矩阵写作 $M=mat(delim: "(", P, Q; R, S)$，其中 $P,S$ 取偶值，$Q,R$ 取奇值；其矩阵超迹为 $op("tr")(P)-op("tr")(S)$。若 $S$ 可逆，定义 $op("Ber")(M)=op("det")(P-Q S^(-1)R)op("det")(S)^(-1)$。超张量积 $A hat(times.o)_R B$ 的底层模为普通张量积，其纯张量乘法为
$ (a_1 hat(times.o) b_1)(a_2 hat(times.o) b_2)=(-1)^(abs(b_1)abs(a_2))(a_1a_2 hat(times.o) b_1b_2) $。

#lemma[超迹的 Koszul 性质][
若 $f,g$ 分别为次数 $i,j$ 的齐次自同态，则
$ op("str")_M(f g)=epsilon(i,j)op("str")_M(g f) $。
因此超换位子的超迹为零；奇自同态的超迹在 $2$ 可逆时为零，在两个齐次分次有限自由时亦为零。保奇偶线性同构的共轭不改变超迹。范畴版本中，与奇偶对合交换或反交换的态射分别满足循环与 Koszul 反循环公式，非对角块不贡献超迹。
]

#theorem[范畴超几何的结构定理][
上述扭转辫子满足辫状幺半公理；在对称且斜对合时为对称结构。模的 Koszul 超对象范畴中，交换幺半对象恰对应超交换超代数；秩二外代数给出非平凡例子，且在 $2 != 0$ 时不是未扭转分次范畴中的交换幺半对象。若 $2$ 在基环中可逆，则偶超矩阵可逆当且仅当 $P,S$ 均可逆；当二者可逆时，
$ op("Ber")(M)=op("det")(P)op("det")(S-R P^(-1)Q)^(-1) $，
且 Berezin 超行列式对乘法、奇偶块交换及分次基变换相容，并在双数代数上一阶线性化为超迹。记超交换 $R$-超代数范畴为 $cal(S)_R$，则超张量积是其中的二元余积；约化体函子左伴随于纯偶嵌入，纯偶嵌入又左伴随于偶部函子。点函子嵌入全忠实，超张量积表示点函子的乘积；当 $2$ 可逆且奇指标有限时，仿射 $(m|n)$-超空间由偶变量多项式代数与 $n$ 个奇生成元的外代数之超张量积表示，而 Berezin 超行列式给出从 $op("GL")_(m|n)$ 到偶部单位群的自然群同态。
]

#proof[
双特征的乘法性逐分量验证辫子与结合子的相容性，斜对合性则使辫子平方为恒等。Berezin 超行列式的乘法性由 Schur 补恒等式及奇矩阵行列式互反式推出。超张量积和仿射超空间的结论分别由纯张量上的泛性质以及多项式代数、外代数的泛性质拼合而成。
]

#definition[非结合超代数的主要簇][
偶双线性映射 $theta$ 称为超对称的，若 $theta(x,y)=epsilon(i,j)theta(y,x)$；称为超反对称的，若右端再乘以 $-1$。对偶双线性乘法 $mu$，记结合子为 $(x,y,z)=(x y)z-x(y z)$。半交错性要求
$ (x,y,z)=epsilon(i,j+k)(y,z,x) $；
结合对称性要求 $(x,y,z)=epsilon(i,j)(y,x,z)$ 及 $(x,y,z)=epsilon(j,k)(x,z,y)$；置换超代数是结合的，并满足 $(x y)z=epsilon(i,j)(y x)z$。对括号 $b$，齐次 Jacobiator 为
$ J_b(x,y,z)=epsilon(i,k)b(b(x,y),z)+epsilon(i,j)b(b(y,z),x)+epsilon(j,k)b(b(z,x),y) $。
若超换位子的 Jacobiator 恒为零，则乘法称为李可容许的；偶、超反对称且四变量 Sagle 缺陷为零的括号称为 Malcev 超括号。
]

固定超反对称括号 $b$，令 $Z^2(M,b)$ 由使 $b+theta$ 半交错的偶超对称映射 $theta$ 组成；偶括号自同构按共轭作用于这些映射。

#theorem[半交错结构与形变][
在任意交换环上，结合且超交换的乘法是置换的，结合超代数结合对称且半交错，结合对称超代数李可容许。若 $3$ 可逆，则超交换的半交错超代数必结合，且结合对称等价于半交错与李可容许。偶超反对称括号若满足超 Jacobi 恒等式，便满足 Sagle 恒等式；特别地，李超代数的括号是 Malcev 超括号。所有上述性质均在偶线性同构下保持。若 $2$ 可逆，半交错乘法的 Jordan 超乘积属于 $Z^2(M,lr([,])_s)$，并与超换位子相加恢复原乘法；对超反对称括号 $b$ 及超对称映射 $theta,theta.alt$，超代数 $(M,b+theta)$ 与 $(M,b+theta.alt)$ 同构，当且仅当存在偶的 $b$-自同构通过共轭将 $theta$ 送到 $theta.alt$。
]

#proof[
各恒等式先在齐次元上展开，再用奇偶投影延拓；结合对称情形下，Jacobiator 分解为六个带 Koszul 符号的结合子。$3$ 可逆时循环置换这些等式即可消去非结合项。形变结论则把乘法分解为超换位子与 Jordan 超乘积，并用偶自同构的共轭作用比较两个上同调代表。
]

== 交换 Jordan 代数的表示、扩张与谱理论

设 $R$ 为交换环。交换 Jordan 代数是满足 $(x^2y)x=x^2(y x)$ 的交换非结合 $R$-代数，此性质对子代数、直积与同构封闭。记 $L_x$ 为左乘算子。右 Jordan 作用是满足 $r(r(x,a^2),a)=r(r(x,a),a^2)$ 的双线性映射；交换参数得到左作用。Jordan 双模由对称的左右作用和交叉相容恒等式组成，正则、对偶及零作用是基本例子。

#definition[基本算子][在交换非结合代数 $J$ 上，令
$ U_x(y)=2x(x y)-x^2 y, quad U_(x,z)=U_(x+z)-U_x-U_z, quad V_(x,y)=L_(x y)+lr([L_x,L_y]) $
以及
$ lr(\{x,y,z\})=lr((x y)z)+lr((y z)x)-lr((x z)y). $
它们依次称为二次算子、极化二次算子、三重乘积算子和 Jordan 三重积。]

#theorem[Macdonald 基本公式][若 $J$ 为交换 Jordan 代数，则
$ U_(U_x(y))=U_x U_y U_x, quad U_(U_x(y),U_x(z))=U_x U_(y,z) U_x, $
且
$ lr(\{U_x(y),w,U_x(z)\})=U_x(lr(\{y,U_x(w),z\})). $]

#proof[将 Jordan 恒等式线性化，先得 $L_x U_x=U_x L_x$ 及极化夹心公式，再对所得公式作极化。]

在含单位代数中，若 $b$ 满足 $x b=1$ 与 $x^2b=x$，则称其为 $x$ 的 Jordan 逆；$2$ 可逆时逆唯一。内导子 $D_(x,y)=lr([L_x,L_y])$ 的线性张成是导子 Lie 代数的理想。$2$ 可逆时，结构 Lie 代数 $frak("str")_R(J)$ 由相容的算子对组成，其 Tits–Kantor–Koecher 代数是 $J$、$frak("str")_R(J)$ 与另一个 $J$ 的直和；双重换位恢复 $V_(x,y)$，再乘以 $2$ 即恢复三重积。

设 Jordan 代数 $A,V$ 带有 $A$ 在 $V$ 上的右作用 $r$ 和 $V$ 在 $A$ 上的左作用 $l$。若二者满足六条交叉恒等式，则称其构成匹配对。

#proposition[双交叉积][在 $A times V$ 上令
$ (a,x)(b,y)=(a b+l(x,b)+l(y,a),r(x,b)+r(y,a)+x y). $
该乘积给出交换 Jordan 代数，当且仅当两组作用构成匹配对。]

#proof[逐分量展开 Jordan 恒等式，所得各项恰由六条交叉恒等式抵消。]

零作用给出直积，满足相应单侧条件的作用给出半直积，而 Jordan 双模给出零分裂扩张。扩张是短正合列 $0 -> L -> J -> M -> 0$；平凡扩张等价于直积扩张，中心扩张的核包含于零化子 $Z(J)$，故核的乘法为零。给 $V$ 赋予零乘法后，对称双线性映射 $theta$ 若满足 $theta(x^2,x y)=theta(x,x^2 y)$，便称为 Jordan 二闭上链。上边缘由 $(delta f)(x,y)=f(x y)$ 给出，且
$ H^2(J,V)=Z^2(J,V)/delta C^1(J,V). $
相应中心扩张 $J_theta$ 的乘法为 $(x,v)(y,w)=(x y,theta(x,y))$。若 $J$ 是两个理想的直和，其中一个非零且包含于 $Z(J)$，则称 $J$ 有非零中心分量。

#theorem[中心扩张与幂零分类][具有线性截面的中心扩张均同构于某个 $J_theta$；相差上边缘的闭上链给出等价扩张，上边缘给出直积。设 $K$ 为域，$A$ 有限维幂零且 $s>0$。则 $op("Aut")(A)$ 在满足
$ op("dim")_K W=s, quad Z(A) inter W^perp=0 $
的子空间 $W subset.eq H^2(A,K)$ 上的轨道，与满足 $op("dim")_K Z(J)=s$、$J/Z(J) tilde.eq A$ 且无中心分量的幂零代数 $J$ 的同构类一一对应。结合中心分量分裂与一维因子消去，可递归分类全部有限维幂零 Jordan 代数。]

#proof[截面的乘法缺陷给出闭上链，剪切映射消去上边缘；自同构作用给出轨道。固定商与零化子维数后，中心分量分解及消去律完成归纳。]

在特征零域上，若有限维交换 Jordan 代数的所有左乘算子均幂零，或其迹均为零，则代数为幂零；没有非零幂等元时亦然。

形式实代数是指有限个平方之和为零时各平方均为零的代数。在有序交换环上，满足 $tau((x y)z)=tau(x(y z))$、$tau(x^2)>=0$ 且 $tau(x^2)=0$ 仅在 $x=0$ 时成立的线性泛函称为欧几里得迹形式；它使 $L_x$、$U_x$ 自伴而内导子斜自伴。有限维实含单位 Jordan 代数若带有满足
$ lr(chevron.l x y, z chevron.r)=lr(chevron.l x, y z chevron.r) $
的内积，便称为欧几里得 Jordan 代数，并必为形式实的。原始幂等元是不能分解为两个非零正交幂等元之和的非零幂等元；两两正交的原始幂等元之和为 $1$ 时构成 Jordan 标架。

#theorem[欧几里得谱定理][每个有限维欧几里得 Jordan 代数分解为简单理想。任意元素 $x$ 均可写成
$ x=sum_(i=1)^r lambda_i c_i, $
其中 $(c_i)_(i=1)^r$ 是 Jordan 标架，$lambda_i in bb(R)$。所有 Jordan 标架长度相同，而且同一特征值对应的标架幂等元之和唯一。]

#proof[利用 Peirce 投影的正交性，对中心幂等元归纳得到简单分解，再在各因子上分解幂等元；特征值分组由相应正交投影唯一确定。]

简单因子上 $op("tr")(L_c)$ 对原始幂等元为常数。典范迹在原始幂等元上取值 $1$，在单位元上取值等于秩。两个元素的左乘算子交换，当且仅当它们可由同一 Jordan 标架同时对角化。在典范迹诱导的内积下，有序特征值映射保范且满足
$ norm(lambda(x)-lambda(y))<=norm(x-y), $
并满足对角优超关系与 Fan–Theobald–von Neumann 不等式；其方向导数由各重特征值块的 Peirce $1$-子代数给出。平方锥是闭、尖且自对偶的锥，实对称矩阵给出标准模型。

Jordan–Banach 代数是 $bb(R)$ 或 $bb(C)$ 上完备且乘法满足 $norm(x y)<=norm(x)norm(y)$ 的 Jordan 代数；实 JB 代数还满足 $norm(x^2)=norm(x)^2$ 与 $norm(x^2)<=norm(x^2+y^2)$。乘法、二次算子和三重积均有界，单个元素生成的闭含单位子代数是结合的，含单位复星代数的自伴部分给出典型例子。元素 $a$ 的 Jordan 谱是其在单生成闭结合子代数中的实谱。

#theorem[连续函数演算][对含单位 JB 代数中的 $a$，$op("Sp")(a)$ 是 $[-norm(a),norm(a)]$ 内的非空紧集。存在唯一的等距含单位实代数同态
$ Phi_a:C(op("Sp")(a),bb(R)) -> A $
把坐标函数送到 $a$，其像包含于 $a$ 生成的闭结合子代数；并且
$ op("Sp")(Phi_a(f))=f(op("Sp")(a)), $
函数复合对应逐点复合。]

#proof[在单生成闭结合 Banach 代数上应用 Gelfand 变换得到等距同构，再由多项式在连续函数空间中的稠密性得到唯一性。]

正元素由 $norm(norm(a) thin 1-a)<=norm(a)$ 定义；在非平凡情形，这等价于 $op("Sp")(a) subset.eq [0,infinity)$，也等价于 $a$ 为平方。正锥是闭的尖凸锥，严格正性等价于谱包含于 $(0,infinity)$。若 $norm(x)<1$，则 $1-x$ Jordan 可逆，其逆为 $sum_(n=0)^infinity x^([n])$；此外 $1+x^2$ 恒可逆，且 Jordan 可逆的 $a$ 与正元 $b$ 满足 $U_a(b)>0$。

== 二维非结合代数的结构与分类

设 $F$ 为域。以下代数均不要求有单位或结合律。

#definition[结构常数与迹行列式][设
$ M=mat(delim: "(", alpha_1, alpha_2, alpha_3, alpha_4; beta_1, beta_2, beta_3, beta_4) $。
令 $A_M$ 为向量空间 $F^2$ 上的代数，其标准基 $e_1,e_2$ 满足
$ e_1^2=alpha_1 e_1+beta_1 e_2, quad e_1 e_2=alpha_2 e_1+beta_2 e_2, quad e_2 e_1=alpha_3 e_1+beta_3 e_2, quad e_2^2=alpha_4 e_1+beta_4 e_2 $。
对 $x in A_M$，分别以 $L_x$、$R_x$ 表示左、右乘法。定义
$ Delta(M)=op("det") mat(delim: "(", op("tr")(L_(e_1)), op("tr")(R_(e_1)); op("tr")(L_(e_2)), op("tr")(R_(e_2))) $，
并称其为 $M$ 的迹行列式。]

任一二维非结合 $F$-代数在选定基后均同构于某个 $A_M$。两个结构常数代数 $A_M$、$A_N$ 同构，当且仅当 $N$ 由 $M$ 经某个 $g in "GL"_2(F)$ 换基得到。换基时左右乘法迹向量同步作线性变换，因而 $Delta(M)$ 是否为零保持不变。

对线性子空间 $I$，若 $A_M I subset.eq I$，则称其为左理想；若 $I A_M subset.eq I$，则称其为右理想；同时满足两条件者称为双侧理想。乘法非零且仅有零理想与整个代数为双侧理想的代数称为单纯代数。元素 $q$ 称为左拟单位元，若对任意 $u,v$ 都有
$ q(u v)=(q u)v+u(q v)-u v $。
代入 $q=x_0e_1+y_0e_2$ 后，该恒等式等价于八个坐标残差同时为零。同构分别保持非零真子代数、非零幂等元以及左拟单位元的集合，故这些对象的 existence 与基数均不变；这里非零幂等元指满足 $u != 0$ 且 $u^2=u$ 的元素。

一维子空间只有 $F e_2$ 与 $F(1,y)$ 两种形式。竖直线 $F e_2$ 是左理想当且仅当 $alpha_2=alpha_4=0$，是右理想当且仅当 $alpha_3=alpha_4=0$。斜线 $F(1,y)$ 是左理想当且仅当
$ l_1(y)=alpha_4y^2+(alpha_3-beta_4)y-beta_3=0, quad l_2(y)=alpha_2y^2+(alpha_1-beta_2)y-beta_1=0 $。
右理想由将乘法两侧对调所得的另一对二次式刻画，双侧理想的斜率集合则是左右斜率集合的交；交换情形下两套条件重合。

#lemma[理想计数与单纯性][若 $A_M$ 的乘法非零，则其非零真双侧理想恰有零个、一个或两个。若 $F$ 为无限域，则 $A_M$ 的非零真左理想恰有零个、一个、两个或无限多个。上述坐标条件合并为单纯性的四种情形；特别地，二维代数单纯当且仅当没有非零真双侧理想。]

#proof[将一维子空间写成竖直线或斜线并展开乘法，左理想条件即化为两个二次方程，右理想与双侧理想条件则由相应方程组给出。非零二次式至多有两个根；双侧情形再按竖直线及斜线方程的退化情况分类，即得所述计数与单纯性判别。]

标准形表由 $A_1$ 至 $A_12$ 以及特征 $2$、$3$ 的专门变形组成，每个标签 $c$ 对应一个结构常数代数 $A_c$。特征不为 $2,3$ 时，标准等价关系仅在 $A_2$、$A_6$ 中允许将 $beta_1$ 换成 $-beta_1$；特征 $2$ 时没有这种符号歧义，同构的标准形标签必须相同。

#theorem[特征不为 $2,3$ 时的分类][设 $F$ 为二次且三次闭域，即每个非常数二次、三次多项式分别有根，并设 $op("char") F != 2,3$。每个乘法非零的二维非结合 $F$-代数均同构于某个标准形代数 $A_c$。两个标准形代数同构，当且仅当其标签属于同一个标准等价类。]

#proof[先取基将代数化为 $A_M$。若 $Delta(M) != 0$，换基约化将其化为 $A_1$ 型；其余情形按标准形表分层，并利用二次、三次闭性选取换基。存在性由结构常数代数与抽象代数之间的基对应得到，唯一性则来自标准形的两两非同构性。]

若 $F$ 是严格有序域，且每个非负元都有平方根、每个三次多项式都有根，则称 $F$ 为实二次且三次闭域。此时标准形细分为十五个实标准形族，并在四个含符号歧义的族中以 $beta_1 >= 0$ 作为规范条件。实数域满足这些条件，而有理数域不满足。

#corollary[实有序域上的唯一规范形][在实二次且三次闭的有序域上，每个乘法非零的二维非结合代数恰有一个规范化的实标准形标签。特别地，实数域上的此类代数由唯一规范化标准形分类。]

== MV-代数：链表示、结构分类与多面体对偶

#definition[MV-代数与自然序][
设 $A=(A,0,¬,⊕)$ 为满足 Chang 公理的 MV-代数。记 $1=¬0$，并定义 $x⊙y=¬(¬x⊕¬y)$、$x⊖y=x⊙¬y$ 与 $x arrow.r y=¬x⊕y$。令 $S_0(x)=0$、$S_(n+1)(x)=S_n(x)⊕x$。自然序由 $x<=y <=> x arrow.r y=1$ 给出。若 $x⊙y=0$，称部分和有定义；所有正整数重的部分和均有定义的元素称无穷小。仅以零为无穷小的代数称阿基米德 MV-代数；非平凡且自然序为全序者称 MV-链。
]

Chang 距离 $d(x,y)=(x⊖y)⊕(y⊖x)$ 分离点，并满足三角不等式 $d(x,z)<=d(x,y)⊕d(y,z)$。Riesz 分解断言，若 $z<=x⊕y$，则存在 $x_1<=x$、$y_1<=y$，使 $x_1 perp y_1$ 且 $z=x_1⊕y_1$。Wajsberg 代数由蕴涵、取否、单位及相应公理组成；令 $0=¬1$、$x⊕y=(¬x) arrow.r y$ 可得到 MV-代数，反向构造由 $x arrow.r y=¬x⊕y$、$1=¬0$ 给出，二者互为逆。

MV-同态保持零、取否与 Łukasiewicz 加法。子代数含零并对取否和加法封闭；理想含零、下闭且对加法封闭；滤子含单位、上闭且对乘法封闭。取否定给出滤子与理想间的序同构，同余与滤子亦序同构，相应商代数自然同构。根理想是所有极大理想之交；根理想为零时称半单，无非平凡真理想时称简单。满足 $e⊕e=e$ 的元素称布尔元，其全体组成布尔骨架，并给出分解 $A tilde.eq lr([0,e]) times lr([0,¬e])$。MV-项由变量、零、取否与 Łukasiewicz 加法递归生成。

#theorem[链表示与等式完备性][
每个 MV-链均同构于某个非平凡全序阿贝尔群 $G$ 的单位区间 $lr([0,u])$，其中 $u$ 是强序单位且 $0<u$。对任意变量集上的 MV-项 $t,s$，等式 $t=s$ 在所有 MV-代数中成立，当且仅当它在所有 MV-链中成立，也当且仅当它在标准代数 $lr([0,1])$ 中成立。
]
#proof[链的通用群构造给出全序阿贝尔群表示。整系数线性方程与严格不等式经 Fourier-Motzkin 消元得到有理解，再将恒等式问题化为标准单位区间上的检验。]

记 $cal(L)_(n+1)=lr([0,n]) subset.eq bb(Z)$ 为有限 Łukasiewicz 链。

#theorem[有限 MV-代数的分解][
每个有限 MV-代数都是阿基米德且半单的，并同构于有限个非平凡有限 Łukasiewicz 链的直积。每个非平凡有限 MV-链均同构于某个 $cal(L)_(n+1)$，且是简单的。
]
#proof[对极大理想取商并应用中国剩余同构即可得到直积分解；有限链的基数和线性序结构给出其分类。]

若完备格结构与自然序一致，则称该代数为完全 MV-代数。若存在 $n$ 使 $S_(n+1)(a)=S_n(a)$，称 $a$ 为阿基米德元素；所有元素均为阿基米德元素的代数称超阿基米德 MV-代数。

#theorem[完全与超阿基米德结构][
每个完全 MV-代数都是阿基米德的，其自然序格是框架且完全分配。每个完全 MV-链同构于一个非平凡有限 Łukasiewicz 链或标准代数 $lr([0,1])$。若完全 MV-代数的布尔骨架是原子性的，则该代数同构于有限 Łukasiewicz 链与标准代数副本的直积。此外，代数超阿基米德当且仅当其每个素理想都是极大理想。
]
#proof[无限分配律给出框架与完全分配格结构，原子分解和完全链分类给出乘积分解。素理想与极大理想的理想格刻画给出最后一项等价。]

自由 MV-代数是 MV-项按全部 MV-恒等式所作的商，记 $F_n$ 为 $n$ 个生成元上的自由代数。令 $cal(M)_n$ 为 $lr([0,1]^n)$ 上连续、分片整数仿射且取值于 $lr([0,1])$ 的 McNaughton 函数所成的 MV-代数。有理多面体是有限个由有限组整数仿射形式截出的集合之并。$\bb(Z)$-映射是 McNaughton 函数组成的元组；限制后互为逆的两个 $\bb(Z)$-映射给出 $\bb(Z)$-同胚，幂等 $\bb(Z)$-映射的值域称 $\bb(Z)$-收缩。自由元素取值恒为 $1$ 的点集称其一集。对 $P subset.eq lr([0,1]^n)$，令 $cal(F)_P$ 为在 $P$ 上恒等于 $1$ 的 $F_n$ 元素所成的滤子。若对每个满同态 $g:C arrow.r.twohead B$ 及同态 $f:A arrow.r B$，均存在 $h:A arrow.r C$ 使 $g$ 与 $h$ 的复合等于 $f$，则称 $A$ 为射影 MV-代数。

#theorem[McNaughton 表示与多面体对偶][
对每个 $n$，自由代数 $F_n$ 同构于 $cal(M)_n$，且有理多面体恰为自由元素的一集。对有理多面体 $P subset.eq lr([0,1]^m)$ 与 $Q subset.eq lr([0,1]^n)$，商代数 $F_m slash cal(F)_P$ 与 $F_n slash cal(F)_Q$ 同构，当且仅当 $P$ 与 $Q$ 是 $\bb(Z)$-同胚的。有限生成 MV-代数是射影的，当且仅当它同构于某个 $\bb(Z)$-收缩 $P$ 所对应的商 $F_n slash cal(F)_P$。
]
#proof[整数仿射截断可由自由项实现，结合有理 Weyl-Minkowski 定理得到一集对应。$\bb(Z)$-映射的拉回给出商代数间的同态，互逆映射给出同构；收缩所产生的分裂刻画射影性。]

若 $Z_f$ 表示自由元素 $f$ 的零点集，则分段线性 Łojasiewicz 界为
$ Z_f subset.eq Z_g <=> exists m in bb(N), quad g<=S_m(f). $
其证明依赖各线性胞腔上的仿射 Farkas 引理。

#corollary[有限逼近与链并合][
任意 MV-链 $C$ 的有限子集 $S$ 均可强部分嵌入某个非平凡有限 Łukasiewicz 链：存在 $m>=1$ 及映射 $f:C arrow.r cal(L)_(m+1)$，它在 $S$ 外恒为零，在 $S$ 上保序并反射序，并在有关元素及运算结果均属于 $S$ 时保持零、单位、取否、加法与蕴涵。因此，在所有非平凡有限 Łukasiewicz 链中成立的有限准等式在所有 MV-链中成立；等式在所有 MV-代数中成立，当且仅当它在这些有限链中成立。又若 MV-链 $C_0$ 单射嵌入非空族 $B_i$，则存在 MV-链 $V$ 及单射 $beta_i:B_i arrow.r V$，使各复合 $beta_i e_i$ 相同。
]
#proof[有限嵌入由链表示及有限链中的部分嵌入构造得到。并合先提升到全序阿贝尔群，借助可除包络、Levi 锥扩张与有序群并合，再限制到单位区间。]
#context metadata(counter(page).get().first()) <pages>
