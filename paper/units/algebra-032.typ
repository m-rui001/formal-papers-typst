== 对角权、欧几里得、Filippov 与自由亚交换李代数

设 $R$ 为交换环，$w=(w_i) in R^n$。对角权李代数 $cal(g)_w(R)=R^n arrow.r.squiggly R$ 的元素记为 $(a,t)$，其括号为
$ lr([(a,t),(b,s)]) = lr(((w_i(s a_i-t b_i))_i,0)) $.
标准生成元 $e_i=(delta_i,0)$ 与 $d=(0,1)$ 满足 $lr([e_i,d])=w_i e_i$、$lr([e_i,e_j])=0$，并构成标准基；若 $R$ 满足强秩条件，则其秩为 $n+1$。

#theorem[对角权代数的不变量][
记 $C^(k+1)(cal(g)_w)$ 为下中心列。则
$ cal(g)_w^((1)) = lr(\{ (a,0) | forall i,\ a_i in R w_i \}), quad C^(k+1)(cal(g)_w) = lr(\{ (a,0) | forall i,\ a_i in R w_i^(k+1) \}) $.
第二导出理想恒为零，故 $cal(g)_w$ 可解；它幂零当且仅当每个 $w_i$ 都是幂零元，交换当且仅当所有 $w_i$ 均为零。中心由
$ (a,t) in Z(cal(g)_w) arrow.r.double.long forall i,\ w_i a_i=0 and w_i t=0 $
刻画。在域上，所有正阶下中心项均稳定于第一导出理想。
]
#proof[由括号公式可直接得到第一导出理想；每作一次括号，各坐标再乘以相应权元，故下中心列的公式由归纳得到。中心条件来自与全部标准生成元的括号，幂零性和交换性的判据则分别由权元的幂零性及恒零性得出。]

在实数情形，平移自同构与伸缩自同构分别作用于
$ (a,t) arrow.r.bar lr(((a_i+v_i w_i t)_i,t)) $ 和 $ (a,t) arrow.r.bar lr(((e^(w_i s)a_i)_i,t)) $。
二者生成的伴随内自同构群保持第一导出理想及尺度坐标是否为零这两个分层。若 $w in R^4$ 满足 $w_0>0$、$w_1>0$、$w_2=w_1$、$w_3=0$，则存在一个由五族向量组成的奥夫相尼科夫一维最优系统；权向量 $(1,2,2,0)$ 与 $(1,1,1,0)$ 给出两个具体实例。

设 $I$ 为有限指标集。欧几里得李代数
$ cal(e)_I(R)=R^I arrow.r.squiggly op("so")_I(R) $
由正交李代数在平移空间上的矩阵作用构成。旋转投影的核是交换平移理想 $H$，其像的补空间是旋转子代数 $K$，且 $cal(e)_I/H equiv op("so")_I(R)$。当 $2$ 为单位时，标准旋转元与平移元构成秩为 $binom(op("card")(I),2)+op("card")(I)$ 的基，并可将 $cal(e)_I$ 实现为分块上三角正交代数。任意导子按 $bb(Z)/2bb(Z)$ 分次分解为偶部与奇部；奇部在 $H$ 上恒为零。伸缩导子在非平凡环上不是内导子，而局部导子经旋转投影与嵌入压缩后仍为局部导子。对于 $I=bb("Fin" 2)$，基 $p_0,p_1,r$ 给出三维平面欧几里得代数，其中心为零；在无零因子且 $2!=0$ 时，第一导出理想为 $H$，第二导出理想为零，Killing 型为 $op("diag")(0,0,-2)$。在实数情形，由平移指数自同构和旋转生成的群下，$lr(\{r,p_0\})$ 是一维最优系统。

#definition[Filippov $n$-李代数][
Filippov $n$-李代数是带有交错 $R$-多线性 $n$ 元括号的 $R$-模 $L$，并满足
$ lr([x_1,dots,x_(n-1),lr([y_1,dots,y_n])]) = sum_(i=1)^n lr([y_1,dots,y_(i-1),lr([x_1,dots,x_(n-1),y_i]),y_(i+1),dots,y_n]) $.
二元情形与通常李代数一致，三元情形与三元李代数一致；同态、同构、直积及标量扩张均按分量或泛性质构造。
]

对线性自同态 $N$，令 $S_j^N$ 为在全部 $j$ 元位置子集上插入 $N$ 后所得各项之和，并递推定义 $B_N^0$ 为原括号、$B_N^(j+1)=S_(j+1)^N-N(B_N^j)$。若
$ lr([N x_1,dots,N x_n])=N(B_N^(n-1)(x_1,dots,x_n)) $，
则称 $N$ 为 Nijenhuis 算子。Kasymov 表示是取值于 $op("End")_R(V)$ 的交错 $(n-1)$ 元作用，并满足交换子及括号相容条件；线性形式 $f$ 若在所有 $n$ 元括号上为零，则称为括号迹。

#theorem[Filippov 代数的标准构造][
内伴随映射提升为 $Lambda^(n-1)L arrow.r op("End")_R(L)$，其基本乘法满足左 Leibniz 恒等式。若 $N$ 为 Nijenhuis 算子，则 $B_N^(n-1)$ 给出新的 Filippov 结构，且 $N$ 是从变形代数到原代数的同态。若 $f$ 为括号迹，则
$ sum_(i=0)^n (-1)^i f(x_i) lr([x_0,dots,hat(x_i),dots,x_n]) $
给出 $(n+1)$ 元 Filippov 结构，并仍被 $f$ 零化。Kasymov 表示所对应的 $L times V$ 上的半直积括号满足 Filippov 恒等式，当且仅当该作用满足 Kasymov 两项条件。
]
#proof[基本乘法的 Leibniz 恒等式是 Filippov 恒等式的算子形式。Nijenhuis 情形通过截断多项式环中的幂零扰动并比较次数得到，不需要任何可逆性假设；迹扩张由交错展开及 $f$ 对括号的零化推出，半直积情形则由逐项展开 Filippov 恒等式得到。]

恒等算子、标量倍数、零算子以及直积上的分量算子均保持 Nijenhuis 性质。Takhtajan 上链复形以 $Lambda^(n-1)L$ 的 $k$ 个参数和最后一个 $L$ 参数组成 $k+1$ 次上链；四项 coboundary 保持交错上链并满足平方为零。Cartan 公式及 Lie 导数与 coboundary 的交换关系均成立，一阶上闭链模线性同构等同于导子空间。在 $R^(n+1)$ 上，第 $k$ 个坐标为删去第 $k$ 列所得子式乘以 $(-1)^k$ 的行列式括号给出非交换的典型 Filippov 代数。对交换结合代数 $A$，三阶行列式括号统一给出迹—导数型 $op("det")(f,D,op("id"))$、Wronskian 型 $op("det")(op("id"),D_1,D_2)$ 及 Nambu–Poisson 型 $op("det")(D_1,D_2,D_3)$；相应导数交换或迹对称条件保证其为三元 Filippov 代数。

设 $A_X=R chevron.l X chevron.r$ 为自由结合代数，$epsilon$ 为其增广。左 Fox 导数由 $partial_i(1)=0$、$partial_i(w x_j)=delta_(i j)w$ 及
$ partial_i(f g)=partial_i(f)epsilon(g)+f partial_i(g) $
唯一确定，并满足基本恒等式
$ f=epsilon(f)+sum_j partial_i(f)x_i $。
自同态的 Fox Jacobian 以 $partial_j(phi(x_i))$ 为第 $(i,j)$ 项。结合交换子张成的子模恰由循环迹判据刻画：元素属于该子模，当且仅当它在每个循环等价词类上的系数之和为零；这一性质沿单射系数换环下降。词长齐次投影与 Fox 导数及自由李代数到自由结合代数的嵌入相容。

称李代数 $L$ 为亚交换的，若 $L^((2))=0$。自由亚交换李代数为 $M_X=L_X/L_X^((2))$，其中 $L_X$ 是自由李代数。令 $cal(P)_X$ 为多项式代数，Shmel'kin  wreath 乘积由有限支撑对 $(a,t)$ 组成，其括号为
$ lr([(a,t),(b,s)])=(0,a(Y)s-b(Y)t) $。
自由生成元 $x$ 映至 $y_x+t_x$，由此得到典范同态 $Phi:M_X arrow.r W_X$。

#theorem[Shmel'kin 嵌入][
同态 $Phi$ 对任意交换环和任意生成元类型均为单射。若 $Phi(f)=(a,t)$，则 $a(Y)$ 是 $f$ 的交换化，$t_j=partial_j f$ 是亚交换 Fox 导数，并满足
$ sum_j (partial_j f)Y_j=a(Y) $。
此外，$f$ 属于第一导出理想当且仅当 $a=0$。元素 $(a,t)$ 属于 $Phi$ 的像，当且仅当
$ sum_j t_j Y_j=a(Y) $。
]
#proof[自由性给出 $Phi$，而 $t$ 坐标满足亚交换 Fox 导数的 Leibniz 法则，由此得到基本恒等式和导出理想判据。单射性及精确像的刻画归结为 Koszul 一循环的消去；括号公式表明所述关系在 wreath 乘积中封闭。]

基本自同构将一个生成元变为其单位倍数加上由其余生成元张成的李子代数中的元素；它们生成的群称为 tame 自同构群。自由李代数的自同构可下降为 $M_X$ 的自同构，且每个 tame 的亚交换自同构均可提升。亚交换 Jacobian 满足链式法则，并在恒等于恒等模下中心列的群 $op("IAut")_1$ 上单射；线性共轭的剪切具有形如 $1+Phi Psi^T$ 的秩一 Jacobian，域上的 tame $op("IAut")_1$ 由这些共轭剪切生成。若 $z$ 属于 $M_X$ 的导出理想，则 $op("ad")_z^2=0$，故 $op("exp")(op("ad")_z)=1+op("ad")_z$；其 Jacobian 为恒等矩阵减去一个秩一项，而秩二时每个非零的此类内自同构都是 wild 的。最后，在任意域上，自由李代数的 tame 自同构若属于 $op("IAut")_k$，其 $k+1$ 次首项扰动的左 Fox 迹均属于结合交换子子模。
