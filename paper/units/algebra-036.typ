== 二步李代数、舒尔乘子与特殊线性李代数

设 $R$ 为交换环，$alpha$ 为指标集，$V$ 为以 $alpha$ 为基的自由 $R$-模。二步自由李代数 $cal(F)_2(R,alpha)$ 的底层模为 $V times Lambda_R^2 V$，括号为
$ lr([(u,w),(u',w')])=(0,u and u') $，
生成元为 $x_i=(e_i,0)$。三元括号恒为零，故其幂零类至多为二，并典范同构于自由李代数模去下中心列第二项。若 $alpha$ 非平凡，其中心等于导出理想；有限基数为 $d$ 且 $R$ 为域时，全空间与导出理想的维数分别为 $d+binom(d,2)$ 与 $binom(d,2)$。

辛 Heisenberg 代数 $H_m$ 的底层模为 $R^(2m) times R$，括号由
$ omega(u,v)=sum_(i=0)^(m-1)(u_(2i)v_(2i+1)-u_(2i+1)v_(2i)) $
给出，即 $lr([(u,a),(v,b)])=(0,omega(u,v))$。当 $m>0$ 时，其中心与导出理想均为中心直线；在域上维数为 $2m+1$，而 $H_1$ 是通常的三维 Heisenberg 代数。

记 $Z(L)$ 与 $L'$ 分别为 $L$ 的中心和导出理想。双线性映射
$ beta_L:L/Z(L) times L/Z(L) -> L', quad beta_L(x+Z(L),y+Z(L))=lr([x,y]) $
良定义。
#definition[等倾][两个 $R$-李代数 $L,M$ 等倾，是指存在李代数同构 $phi:L/Z(L) tilde.eq M/Z(M)$ 与 $psi:L' tilde.eq M'$，使 $psi(beta_L(x+Z(L),y+Z(L)))=beta_M(phi(x+Z(L)),phi(y+Z(L)))$。]

等倾是等价关系；李代数同构诱导等倾，而与交换李代数作直积不改变等倾类。

#definition[非交换外平方与乘子][在以 $L times L$ 为生成元集的自由李代数中，模去双线性关系、两个变元中的 Jacobi 型关系、交叉括号关系及 $m and m=0$，所得商记为 $L and L$。典范同态 $kappa:L and L -> L$ 满足 $kappa(m and n)=lr([m,n])$。定义 $cal(M)(L)=op("ker") kappa$，令 $cal(M)_0(L)$ 为所有满足 $lr([m,n])=0$ 的 $m and n$ 生成的理想，并令 $cal(B)(L)=cal(M)(L)/cal(M)_0(L)$。]

该呈现具有泛性质，并典范同构于 Garland 外平方覆盖；$cal(M)_0(L)$ 位于 $cal(M)(L)$ 的中心，且 $cal(M)(L) tilde.eq H_2(L;R)$。

#theorem[辛 Heisenberg 代数的上同调][设 $V=R^(2m)$，$L_omega$ 表示辛形式外乘。对 $n>=0$，限制到 $V$ 并对中心生成元收缩，给出
$ C^(n+1)(H_m;R) tilde.eq Lambda^(n+1)V^* times Lambda^n V^*, quad d(alpha,beta)=(-omega and beta,0). $
故对 $k>=0$，
$ H^(k+2)(H_m;R) tilde.eq frac(Lambda^(k+2)V^*, L_omega(Lambda^k V^*)) times op("ker") L_omega, $
其中核取在 $Lambda^(k+1)V^*$ 上。若 $m>=1$，则 $H^1(H_m;R) tilde.eq Lambda^1V^*$；若 $m>=2$，则 $H^2(H_m;R) tilde.eq frac(Lambda^2V^*,R omega)$。在域 $F$ 上，相应维数为 $2m$ 与 $2m^2-m-1$，而 $m=1$ 时 $op("dim") H^2(H_1;F)=2$。特征零时，对 $2<=q<=m$，
$ op("dim") H^q(H_m;F)=binom(2m,q)-binom(2m,q-2). $
在特征 $p$ 的域上，$q<2p-1$ 时同一公式仍成立；越过该阈值后，第二因子由模 Lefschetz 核给出。若 $k+1=j+2(p-1)$ 且 $k+2<=m$，该核等于 $L_omega^(p-1)(Lambda^j V^*)$ 的像。]

#theorem[Hopf–Batten 公式与五项序列][设 $K$ 为域，$pi:F arrow.r.twohead L$ 为自由呈示，$I=op("ker") pi$，$cal(P)(F)$ 为纯换位子集合。则
$ H_2(L;K) tilde.eq frac(F' inter I,lr([F,I])), quad cal(B)(L) tilde.eq frac(F' inter I,lr(chevron.l cal(P)(F) inter I chevron.r)), $
且
$ H^2(L,K) tilde.eq op("Hom")_K(frac(F' inter I,lr([F,I])),K). $
对任意平凡 $L$-模 $V$，有 $H^2(L,V) tilde.eq op("Hom")_K(H_2(L;K),V)$。若 $H$ 为 $L$ 的中心理想，$A$ 为交换李代数，各上同调取平凡系数，则
$ 0 -> op("Hom")(L/H,A) -> op("Hom")(L,A) -> op("Hom")(H,A) -> H^2(L/H,A) -> H^2(L,A) $
正合，其中同态空间均指李代数同态。特别地，$chi:H -> A$ 可延拓到 $L$ 当且仅当它在 $L' inter H$ 上为零；自由呈示与茎覆盖情形中的相应超越映射分别为满射与双射。]

现在设 $n$ 为有限指标集，$"sl"_n(R)$ 为迹零矩阵李代数。其对角 Cartan 子代数由迹零对角矩阵组成。给定预序集 $beta$ 及分块 $b:n -> beta$，上块抛物子代数只允许满足 $b(i)<=b(j)$ 的项，下块抛物子代数采用反向条件，海藻子代数是二者之交；标准 Borel 与最大抛物子代数均为其特例。在域上，若指标集基数不为二或 $2!=0$，则每个包含对角 Cartan 的子代数均自正规化。标准 $m$ 阶情形中，Kostant 主对角元的对角元为 $m-1-2i$。若 $K$ 为域且 $m=0$ 或 $m$ 在 $K$ 中非零，则第一最大抛物子代数是 Frobenius 李代数。

#theorem[Killing 形式与根系][若 $2$ 与指标集 $n$ 的基数在 $R$ 中均为单位，则 $"sl"_n(R)$ 的 Killing 形式非退化，因而它是 Killing 李代数。设 $K$ 为特征零域；在标准 $"sl"_(r+1)(K)$ 中，对角 Cartan 子代数可三角化，其根为 $epsilon_i-epsilon_j$（$i!=j$），相应余根为 $E_(i i)-E_(j j)$。单根为 $alpha_k=epsilon_k-epsilon_(k+1)$，正根对应 $i<j$；当 $r>=1$ 时最高根为 $epsilon_0-epsilon_r$，故该根系为 $A_r$。]

#theorem[平方零保持自同构的分类][设 $K$ 为特征零的代数闭域。$"sl"_n(K)$ 的每个保持平方零锥的 $K$-线性自同构 $Phi$，均满足
$ Phi(X)=c A X A^(-1) quad "或" quad Phi(X)=c A X^T A^(-1) $
其中 $c!=0$ 且 $A$ 可逆。反之，在任意交换环上，当 $c$ 为单位且 $A$ 可逆时，这两类映射均保持平方零元。若 $n>=3$，则任意域上的平方零保持自同构还保持秩一平方零元。二阶情形中，$q(X)=-op("det")(X)$ 是非退化二次型，且 $X^2=-op("det")(X)I$；在特征不为 $2,3$ 的代数闭域上，保持平方零元的线性自同构均为非零标量乘以共轭。]

#proof[上述结果分别证明如下。辛上同调的分裂把微分化为辛形式外乘；低次结论来自零次与一次外乘的单射性，特征零和模特征结论分别来自通常与模 Lefschetz 性质。Hopf 公式由 Garland 覆盖与 $(F/lr([F,I]))'$ 的识别读出，五项序列则由限制、截面无关的超越映射及上同调的函子性得到。Killing 形式与根矩阵单位及对角差配对分别提取 $2N X_(j i)$ 与 $2N(X_(i i)-X_(j j))$，其中 $N$ 为指标集基数，故可逐坐标判定其核；根的计算直接给出 $A_r$ 的 Cartan 矩阵。平方零情形中，对秩一平方零元 $X$，所有使 $X+B$ 仍平方零的平方零元 $B$ 所张成的空间维数至少为 $n^2-2n$，而在 $n>=4$ 且秩至少二时严格小于此数；秩至多一的子空间必含于列直线或行直线空间，二阶情形再由二次型反射分解归结为共轭。]

作为分离例子，$H_1(bb(Q))$ 与 $H_1(bb(Q)) times bb(Q)$ 等倾但不同构，二者维数分别为三和四；$cal(B)(bb(Q) times bb(Q))=0$，而其第二同调非零。对 $H_1(bb(Q))$，由中心到 $H^2(H_1(bb(Q))/Z(H_1(bb(Q)));bb(Q))$ 的超越映射为双射，相应膨胀映射为零。任意交换李代数 $L$ 均有 $cal(B)(L)=0$；若 $2$ 在 $R$ 中为单位，则 $cal(B)("sl"_2(R))=0$。在 $bb(F)_2$ 上，$"sl"_2$ 的 Killing 形式恒为零。在 $"sl"_2(bb(Q))$ 上，数乘 $2$ 保持平方零锥并将 $q$ 缩放为 $4q$，但不存在把 $q$ 缩放为 $2q$ 的有理线性自同构；零映射保持平方零锥却不是自同构，说明双射性不可省略。
