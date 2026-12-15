== 变分分析与非光滑优化

本节围绕集值映射的局部正则性、Clarke 非光滑微积分、共轭对偶与 Asplund 空间上的变分原理展开。以下恒设 $X,Y$ 为实 Banach 空间，$E,F$ 为实赋范空间。

#definition[度量正则与 Aubin 性质][称单值映射 $h:X->Y$ 在 $bar x$ 处度量正则，若存在 $kappa>0$ 及 $bar x$ 与 $h(bar x)$ 的邻域 $U,V$，使任意 $x in U$、$y in V$ 都存在 $z in X$ 满足 $h(z)=y$ 且
$ norm(z-x) <= kappa norm(y-h(x)). $
对集值映射 $F:X->cal(P)(Y)$，Aubin 性质是在 $(x_0,y_0) in "gph" F$ 附近以
$ op("dist")(y,F(x')) <= kappa norm(x-x') $
表达的局部伪 Lipschitz 条件。图局部闭、局部有界与序列紧性相互配合，可刻画上半连续性；Berge 最大值定理进一步说明，当约束对应连续且非空紧值、目标函数连续时，参数值函数连续，最大值对应保持上半连续与紧值。]

#theorem[Lyusternik–Graves 定理][设 $h:X->Y$ 在 $bar x$ 处具有严格 Fréchet 导数 $A:X->Y$。若 $A$ 满射，则 $h$ 在 $bar x$ 处度量正则。伴随 $A^*:Y^*->X^*$ 有下界，即存在 $c>0$ 使
$ c norm(y^*) <= norm(A^* y^*), quad y^* in Y^*; $
并且 $A^*$ 的值域在 $X^*$ 中范数闭且弱$*$闭。]

#proof[由开映射定理，$A$ 将单位球映为包含某个双球的集合；取极得到 $A^*$ 的下界。对核方向 $A v=0$，先用 $A$ 解出目标差的线性部分，再以严格可微性的余项作迭代修正。每一步的修正量由下界控制，误差按几何级数缩小，因而得到具有线性率的切线选择与度量正则性。对偶结论则由核的零化子刻画和弱$*$闭性推出。]

对局部 Lipschitz 函数 $f:E->bb(R)$，定义 Clarke 方向导数 $D_C f(x;v)$ 为差商
$ frac(f(y+t v)-f(y), t) $
当 $y->x$、$t->0^+$ 时的上极限，并令
$ partial_C f(x) = lr(\{ xi in E^* | forall v in E, thin xi(v) <= D_C f(x;v) \}). $
局部 Lipschitz 性保证 $D_C f(x;dot.op)$ 有限、正齐次且次可加，故 $partial_C f(x)$ 是非空弱$*$紧凸集。Clarke 正则性等价于沿各方向的单侧差商收敛到该方向导数。对向量值映射，取可微点线性导数沿序列极限的闭凸包，得到 Clarke 广义 Jacobian；有限维中它非空且具有闭图上半连续。Clarke 逆函数定理指出，在等维有限维空间中，若广义 Jacobian 的每个元素都双射，则映射具有局部 Lipschitz 逆。

#theorem[Clarke 变分法则][设 $f:E->bb(R)$ 在线段 $[x,y]$ 上局部 Lipschitz。则存在 $z in (x,y)$ 与 $xi in partial_C f(z)$ 使
$ f(y)-f(x)=xi(y-x). $
若 $x$ 是 $f$ 在闭集 $S$ 上的局部极小点，则
$ 0 in partial_C f(x)+N_C(S,x); $
特别地，无约束时 $0 in partial_C f(x)$。有限和与逐点最大值的相应次微分包含规则同样成立。]

上述中值结论由一维情形沿线段积分并用 Hahn–Banach 分离得到；约束极小情形则对精确距离罚函数应用无约束规则。

在配对 $B:E times F->bb(R)$ 下，凹共轭定义为 $g_*(v)=op("inf")_(x in E)(B(x,v)-g(x))$。Fenchel–Moreau 定理给出闭凸函数的双共轭恒等式；当像集凸时，凹–指标对偶取强形式。在实 Hilbert 空间 $H$ 中，记 $e_lambda^2 psi$ 为二阶 Moreau 包络，Asplund 函数定义为
$ A_lambda psi(x) = op("sup")_(z in H) lr(( lambda^(-1) chevron.l z, x chevron.r - frac(norm(z)^2, 2 lambda) - psi(z) )). $

#theorem[Moreau–Asplund 分解与包络][设 $psi:H->overline(bb(R))$ 为真下半连续函数，$0<lambda$。则
$ e_lambda^2 psi(x)+A_lambda psi(x)=frac(norm(x)^2,2 lambda). $
若 $f:H->bb(R)$ 可微，则前向–后向包络满足
$ phi_lambda(x)=f(x)-frac(lambda,2)norm(op("grad") f(x))^2+e_lambda^2 psi(x-lambda op("grad") f(x)). $
当 $op("grad") f$ 为 $L$-Lipschitz 且 $L lambda<1$ 时，
$ op("inf")_x phi_lambda(x)=op("inf")_x (f(x)+psi(x)). $]

称实 Banach 空间 $X$ 为 Asplund 空间，若每个可分线性子空间都有可分强对偶；有限维空间、强对偶可分空间与 Hilbert 空间均属此类。Kadec–Asplund 重赋范和 Borwein–Preiss 光滑变分原理表明，Fréchet 次梯度可由光滑扰动逼近。以 Fréchet 次梯度的序列极限定义 Mordukhovich 次微分 $partial_M f$ 与法锥 $N$。

#theorem[Asplund 空间上的 Mordukhovich 最优性][设 $X$ 为实 Banach Asplund 空间，$Omega$ 在 $bar x$ 处局部闭，$f:X->bb(R)$ 在 $bar x$ 附近局部下半连续且 $f(bar x)$ 有限。在 $f$ 或 $Omega$ 的适当奇异资格条件下（局部 Lipschitz 情形自动满足），若 $bar x$ 是 $f$ 在 $Omega$ 上的局部极小点，则
$ 0 in partial_M f(bar x)+N(Omega,bar x). $]

#proof[先在极小点附近用 Borwein–Preiss 光滑变分原理构造扰动函数的光滑极小点，使 Fréchet 法锥向量逼近原问题的法向量；再由 Asplund 空间中 Fréchet 法锥的序列刻画过渡到极限法锥与 Mordukhovich 次微分，得到上述包含关系。]

最后，有限维实内积空间上的实解析函数满足 Lojasiewicz 梯度不等式及双边 Kurdyka–Lojasiewicz 性质，并在紧集上具有一致版本；这给出梯度流的定量收敛。

#corollary[实解析梯度流的收敛][设 $f:E->bb(R)$ 在有限维实内积空间上实解析，$u$ 为梯度流 $u'=-op("grad") f(u)$ 的轨道。若轨道有界且其尾闭包位于解析区域内，则 $u$ 具有有限长度并收敛。]

这些界在简单例中已经显现：$t -> abs(t)$ 在原点处的 Clarke 广义梯度为单位对偶球，而 $t -> -abs(t)$ 在原点处的 Fréchet 次梯度为空。
