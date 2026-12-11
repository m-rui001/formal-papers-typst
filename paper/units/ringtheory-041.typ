== Macaulay 结式、泛行列式与 Borel 理想

#definition[Macaulay 矩阵与多元结式][
设 $R$ 为交换环，$n>=1$，并令 $d_i>=1$。对次数为 $d_i$ 的齐次式 $F_i$，记
$ D=1+sum_(i=0)^(n-1)(d_i-1) $。
每个 $D$ 次指数 $alpha$ 至少满足一个 $alpha_i>=d_i$；取最小的这种 $i$，以 $X^(alpha-d_i e_i)F_i$ 的系数作第 $alpha$ 行，得到 Macaulay 矩阵 $M(F)$。以独立系数 $u_(i,beta)$ 构造泛齐次式
$ cal(F)_i=sum_(abs(beta)=d_i)u_(i,beta)X^beta $。
泛 Macaulay 行列式中经纯幂系统规范化为 $1$ 的因子称为泛结式；把 $u_(i,beta)$ 特化为 $F_i$ 的系数，即得 $op("Res")_d(F_0,dots,F_(n-1))$。
]

令 $Delta_m$ 为以独立变量为元素的 $m$ 阶泛行列式。其对角乘积单项式的系数为 $1$，故 $Delta_m$ 是本原多项式；在整环上它不可约，在唯一分解整环上它是素元。多元 Gauss 引理说明，本原多项式在最大公因数整环与其分式域之间保持整除与不可约性，变量集不相交的本原多项式互素。

对 $m+1$ 个 $k$ 次齐次式 $F_0,dots,F_m$，令 $f_i=x_i^k-t F_i$，并以 $f_i^0$ 表示限制 $x_m=0$ 所得的式子。在形式幂级数环 $R"[[t]]"$ 上，模去关系
$ z_i^k-t F_i(z,1) quad (0<=i<m) $
所得商代数以 $z^e$（$0<=e_i<k$）为自由基。记 $M_(1-t F_m(z,1))$ 为乘以 $1-t F_m(z,1)$ 的矩阵。

#theorem[Macaulay 结式的基本定理][
设 $K$ 为代数闭域，$F_i$ 为次数 $d_i$ 的齐次式，则
$ op("Res")_d(F_0,dots,F_(n-1))=0 arrow.l.r.double exists x in K^n without lr(\{0\}), forall i, F_i(x)=0. $
泛结式在 $bb(Z) lr([u_(i,beta)])$ 中不可约，并在特征零域上绝对不可约；整数系数关联图的核由它生成。

在任意交换环上，结式对同步置换方程与变量不变，并满足多重齐次律
$ op("Res")_d(c_0F_0,dots,c_(n-1)F_(n-1))=product_(i=0)^(n-1)c_i^(product_(j in lr(\{0,dots,n-1\}) without lr(\{i\}))d_j)op("Res")_d(F_0,dots,F_(n-1)). $
以矩阵 $M$ 作线性变量代换使结式乘以 $op("det")(M)^(product_j d_j)$，而等次数方程之间的倍加不改变结式。若 $F$ 与 $G$ 的次数分别为 $d_1$ 与 $d_2$，则复合公式为
$ op("Res")_(d_1d_2)(F_0(G),dots,F_(n-1)(G))=op("Res")_(d_1)(F)^(d_2^(n-1))op("Res")_(d_2)(G)^(d_1^(n-1)). $
对上述变形系统，还有 Poisson 乘积公式
$ op("Res")_(k,dots,k)(f_0,dots,f_m)=op("Res")_(k,dots,k)(f_0^0,dots,f_(m-1)^0)^k op("det")M_(1-t F_m(z,1)). $
]

#proof[鸽巢原理保证枢轴存在，而 Cramer 法则给出 $x^\mu op("det")M(F)=0$；在 $x_(n-1)=1$ 的泛关联图上，这迫使泛行列式消失。反向由关联图消元、特征零时函数域扩张的有限性及射影特化得到。不可约性所需的本原性与整除下降由泛行列式和多元 Gauss 引理给出。多重齐次性、线性代换律与非退化齐次映射的射影满射性给出复合公式。变形公式先在泛系数环上化为商代数的乘法行列式，再用边界特化及雅可比留数—迹公式识别其因子，最后下降到任意交换环。]

特别地，纯幂系统的结式为 $1$；所有次数均为 $1$ 时，结式就是线性系数行列式；二元齐次式的结式与经典结式一致。

#definition[下降强稳定理想与 Gotzmann 理想][
设 $S=R lr([X_0,dots,X_r])$。若单项式理想 $I$ 满足
$ X^alpha in I, i<j, alpha_j>0 arrow.r.double.long X^(alpha-e_j+e_i) in I, $
则称 $I$ 为下降强稳定理想。若 $I$ 在所有可逆上三角线性代换下不变，则称其为 Borel 不动理想；在变量置换下不变的单项式理想称为对称理想。

对指数 $alpha$ 定义前缀和
$ psi(alpha)_k=sum_(i<=k)alpha_i. $
有限次交换 $alpha-e_j+e_i$（$i<j$）称为 Borel 移动，包含给定指数集的最小下降强稳定理想称为其 Borel 闭包。齐次理想若在每个次数 $m$ 上，由其 $m$ 次齐次分量生成的理想在 $m+1$ 次达到 Macaulay 增长上界，则称为 Gotzmann 理想；主 Borel 闭包为 Gotzmann 理想的单项式称为 Gotzmann 单项式。
]

#theorem[Borel 理想的结构与 Gotzmann 判别][
下降强稳定理想在任意交换环上都是 Borel 不动的；在特征零域上，单项式理想为 Borel 不动当且仅当它下降强稳定。存在从 $alpha$ 到 $beta$ 的 Borel 移动，当且仅当二者总次数相同且 $psi(alpha)<=psi(beta)$。每个下降强稳定理想由唯一有限的极小 Borel 指数集作 Borel 闭包得到。

设 $S=K lr([X_0,dots,X_n])$，$B$ 为 $d$ 次下降强稳定指数集，$I$ 为其生成的单项式理想，并令 $lambda(v)$ 为 $v$ 的最大活跃指标。记 $cal(M)_(n,d)$ 为全部 $d$ 次指数，则
$ op("H")_(S/I)(d+t)=sum_(v in cal(M)_(n,d) without B)binom(n-lambda(v)+t,t). $
此外，$I$ 为 Gotzmann 理想，当且仅当 $B$ 的末位活跃指标分布与同余维字典序上段的相应分布相同。对主 Borel 闭包，这等价于最大生成指数与字典序区间的路径代价相同。
]

#proof[基本交换步骤可由上三角线性代换实现，特征零中的反向结论则由单项式理想的线性不变性恢复交换封闭性。前缀和及其差分给出 Borel 移动的偏序刻画，并由此得到极小 Borel 生成集。按末位活跃指标分解标准单项式即可计数；字典序区间的末位指标分布与 Macaulay 上界则给出 Gotzmann 判别。]

Macaulay 稳定化定理还指出：若序列 $h(m)$ 满足 $h(m)<=binom(n+m,m)$ 及 $h(m+1)<=op("M")_m(h(m))$，其中 $op("M")_m$ 为 Macaulay 上界算子，则从某项起必有等号。乘以最后一个变量足够多次会使任意主 Borel 闭包成为 Gotzmann 理想，其最小次数称为 Gotzmann 阈值。对称单项式理想的极小生成指数集则是单调反链的置换闭包。
