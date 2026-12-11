== 有限二次模、Witt 群与高斯子空间

#definition[有限二次模][
设 $A$ 为有限阿贝尔群，$b:A times A -> bb(Q)/bb(Z)$ 为对称双线性型。对子群 $H$ 令
$ H^perp = lr(\{ x in A | forall h in H, b(x,h)=0 \}) $，
并定义 $op("rad")(A)=A^perp$；根为零时称 $A$ 非退化。若 $q:A -> bb(Q)/bb(Z)$ 的极化形式为 $b$，则称 $(A,q)$ 为有限二次模。配对限制为零或 $q$ 在其上为零分别定义双线性迷向与二次迷向；满足 $H=H^perp$ 的相应子群称为拉格朗日子群，存在时称模为代谢的。若 $q(x)=0$ 仅在 $x=0$ 时成立，则称模为各向异性的；极大二次迷向子群 $H$ 的商 $H^perp/H$ 称为各向异性核。整数 $k$ 扭曲把 $(b,q)$ 换成 $(k b,k q)$，并记模 $8$ Gauss 和不变量为 $epsilon(A)$。
]

对有限阿贝尔群 $G$，在 $G times op("Hom")(G,bb(Q)/bb(Z))$ 上以评估配对定义典范双曲二次模 $H(G)$。在组合部分，设 $R$ 为半环，递归定义
$ binom(n,0)_q=1, quad binom(0,k+1)_q=0, quad binom(n+1,k+1)_q=q^(k+1)binom(n,k+1)_q+binom(n,k)_q $。
对有限除环 $F$ 及有限维左向量空间 $V$，记 $cal(G)_k(V)$ 为 $k$ 维子空间集，$Omega_k=bb(R)^(cal(G)_k(V))$。包含关系给出算子 $W_(j,k)$ 及其伴随 $W_(j,k)^*$；令 $U_(k,i)=op("im")(W_(i,k)^*)$，并递归定义谐波子空间 $cal(H)_(k,0)=U_(k,0)$ 与 $cal(H)_(k,i+1)=U_(k,i+1) inter cal(H)_(k,i)^perp$。以交为零为核的关联算子记为 $K_(s,k)$。

在复函数空间 $bb(C)^A$ 上赋予标准 Hermite 内积。令 $e(t)=exp(2 pi upright("i")t)$，定义
$ (C_A f)(x)=f(-x), quad (T_A f)(x)=e(q(x))f(x), quad (cal(F)_A f)(x)=sum_(y in A)e(-b(x,y))f(y), quad S_A=cal(F)_A/sqrt(abs(A)) $。

#lemma[正交结构][
对任意子群 $H,K$，有
$ (H+K)^perp=H^perp inter K^perp, quad (H inter K)^perp supset.eq H^perp+K^perp $；
若 $op("rad")(A) subset.eq H$，第二个包含取等。非退化时，正交补是子群格的反序对合，并给出 $A/H^perp$ 与 $H$ 的特征群、$H^perp$ 与 $A/H$ 的特征群之间的典范同构。非退化模之间的同态 $f$ 有唯一伴随 $f^*$，满足
$ b_A(f^*(y),x)=b_B(y,f(x)), quad op("ker")(f^*)=(op("im")(f))^perp, quad op("im")(f^*)=(op("ker")(f))^perp $。
若 $H$ 二次迷向，则 $H^perp/H$ 的子群与中间子群 $H subset.eq K subset.eq H^perp$ 保序对应，嵌套子商之间有典范等距。
]

#theorem[二次模的结构与 Weil 表示][
非退化二次模等距于某个 $H(G)$，当且仅当它有一对互补的二次拉格朗日子群。称 $A$ 与 $B$ Witt 等价，若 $A perp (-B)$ 代谢；非退化模 Witt 等价当且仅当其各向异性核等距，而模代谢当且仅当其各向异性核平凡。等价类以正交和为加法、形式变号为负组成阿贝尔群 $cal(W)$，其指数为 $8$，奇数阶模的类被 $4$ 零化；$epsilon$ 下降为满同态
$ epsilon:cal(W) -> bb(Z)"/"8 bb(Z) $，
其核非平凡且 $cal(W)$ 中有八阶元素。

对非退化 $A$，有 $S_A^2=C_A$ 及
$ T_A S_A T_A S_A T_A=e(epsilon(A)/8)S_A $。
这些关系给出辛群双覆盖的酉 Weil 表示；若 $4epsilon(A)=0$，该表示下降到 $"SL"(2,bb(Z))$。当 $A$ 被奇素数幂 $p^k$ 零化时，Bruhat 生成元关系使表示进一步经过 $"SL"(2,bb(Z)"/"p^k bb(Z))$；若 $2q=0$，则水平 $2$ 的主同余子群作用平凡。
]

#theorem[高斯计数与 Grassmann 极值][
在交换半环中，Cauchy 恒等式为
$ product_(i=0)^(n-1)(1+z q^i)=sum_(m=0)^n z^m q^(binom(m,2))binom(n,m)_q $，
并有相应的吸收、加权弱合成、$q$-Vandermonde 及反演公式。若 $abs(F)=q$、$n$ 为 $V$ 的维数，则
$ abs(cal(G)_k(V))=binom(n,k)_q $，
仿射 $k$-平坦的数目为 $q^(n-k)binom(n,k)_q$，而 $m times n$ 矩阵中秩为 $r$ 的数目为
$ binom(m,r)_q product_(i=0)^(r-1)(q^n-q^i) $。
Grassmann 格还具有保补双射。子空间格的 Möbius 系数在 $U subset.eq W$ 时为
$ mu(U,W)=(-1)^d q^(binom(d,2)) $，
其中 $d$ 为维数差；否则为零，并由此得到区间反演。

空间 $Omega_k$ 有正交谐波分解，$K_(k,k)$ 在 $cal(H)_(k,i)$ 上以
$ lambda_i=(-1)^i q^(k(k-i)+binom(i,2))binom(n-k-i,k-i)_q $
为特征值；Grassmann 邻接算子同样在谐波分量上对角化，并给出 Poincaré 不等式。因此，当 $1<=k$ 且 $2k<=n$ 时，$k$-一致交族满足
$ abs(cal(F))<=binom(n-1,k-1)_q $；
$2k<n$ 时等号仅由星族取得，$n=2k$ 时还包括超平面余星族，而 $n=2k-1$ 时整个 Grassmannian 是唯一极值族。实变量延拓给出 Lovász 下阴影与 Chowdhury–Patkós 余阴影界及其等号刻画。对实 $q>1$，令
$ C_q=product_(j=0)^infinity(1-q^(-(j+1)))^(-1) $，
则 $q^(r(n-r))<=binom(n,r)_q<=C_q q^(r(n-r))$，且当 $q -> infinity$ 时该比值一致趋于 $1$。此外，一般位置线性映射在维数条件或指标数不超过 $abs(F)$ 时存在；零填充在 $m<=n$ 时为线性等距嵌入，固定行空间及行扩张的矩阵纤维具有乘积公式。
]

#proof[
正交补、伴随与子商规律由配对逐点检验及有限特征标对偶得到，关系复合依赖根修正后的交并律。Witt 部分先以双曲模和代谢核作稳定分解，再用极大迷向商的唯一性；Gauss 符号按素数主分量分解。Weil 关系来自有限 Fourier 变换与 Gauss 和计算，Bruhat 生成元关系遂给出同余下降。计数部分由 $q$-Pascal 递推、Cauchy 乘积及子空间格 Möbius 反演归纳；谐波分解则把极值问题化为特征值估计。
]

#example[二元情形][
在 $(bb(F)_2)^4$ 的二平面 Grassmann 图上，度为 $18$，谐波特征值为 $18,3,-3$；极大交族有 $binom(3,1)_2=7$ 个成员，等号恰由星族或超平面余星族取得。空间 $(bb(F)_2)^3$ 有 $7$ 个一维子空间和 $28$ 条仿射直线。对二元 Grassmann 概形，当 $m>=2$ 且 $m+2<=n$ 时，次数一布尔函数在取补意义下只有常值零函数、点指标、超平面指标及二者不交之和；射影对偶互换点指标与超平面指标。
]
