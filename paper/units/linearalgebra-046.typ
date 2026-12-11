== 量子通道、奇异值分解与自旋链动力学

设 $I,K$ 为有限指标集。矩阵 $A$ 的 Frobenius 范数满足
$ norm(A)_F^2 = sum_(i in I) sum_(j in K) abs(A_(i j))^2 = op("Re") op("tr")(A^dagger A) $。
对向量 $psi$，未归一化纯态矩阵由 $rho_psi(i,j)=psi_i overline(psi_j)$ 给出；它总是厄米且半正定，迹为 $norm(psi)^2$，归一化时即为密度矩阵。

#theorem[矩形奇异值分解与 Schmidt 分解][设 $bb(F)=bb(R)$ 或 $bb(C)$。任意矩阵 $A in M_(I,K)(bb(F))$ 均可写成
$ A=U D_sigma V^dagger $，
其中 $U,V$ 为适当阶数的正交矩阵或酉矩阵，$D_sigma$ 为矩形对角矩阵，$sigma_k>=0$，并且 $norm(A)_F^2=sum_k sigma_k^2$。特别地，每个归一化二分纯态都可表示为
$ psi(i,j)=sum_k sigma_k phi_k^A(i) phi_k^B(j) $，
其中两族向量分别标准正交，$sigma_k>=0$ 且 $sum_k sigma_k^2=1$。]

#proof[对 $A^dagger A$ 作谱分解，并在两侧补足正交基或酉基，即得矩形分解。将二分态的振幅排成矩阵并应用该分解，便得到 Schmidt 形式。]

若二分态振幅按行主序排成矩阵 $R$，右偏迹给出 $R R^dagger$；按列主序向量化时，左偏迹亦然。破坏性交换检验先从第二寄存器向第一寄存器逐位施加受控非门，再对第一寄存器施加 Hadamard 变换。记 $p(x,w)$ 为其对 $sigma times.o tau$ 作联合计算基测量的概率，其中 $x,w$ 为 $n$ 位串。

#corollary[破坏性交换检验][对任意两个 $n$ 量子比特密度矩阵 $sigma,tau$，测量概率非负且总和为一，并有
$ sum_x sum_w (-1)^(chevron.l x,w chevron.r) p(x,w)=op("tr")(sigma tau) $。]

#proof[密度矩阵与投影测量给出非负概率，酉性保证归一。将测量算子按计算基展开后，按奇偶符号求和即得所述迹恒等式。]

对有限指标集 $I,J$ 和线性超算子 $Phi:M_I(bb(C))->M_J(bb(C))$，其 Choi 矩阵由
$ (C_Phi)_((p,b),(q,c))=Phi(E_(p q))_(b c) $
确定，其中 $E_(p q)$ 为矩阵单位。这给出线性超算子与矩阵之间的线性同构；辅助系统上的恒等扩充与偏迹满足相应的交换关系。钻石范数即完全有界迹范数，定义为
$ norm(Phi)_"diamond"=op("sup")_(norm(X)_1<=1) norm((op("id")_I times.o Phi)(X))_1 $。
再令 $p(Phi)$ 为所有满足下列条件的 $alpha$ 的下确界：存在半正定矩阵 $P,Q$，使
$ C_Phi=P-Q, quad op("Tr")_J P<=alpha I_I, quad op("Tr")_J Q<=alpha I_I $。

#theorem[钻石范数的 Choi 半定规划][若 $Phi$ 将厄米矩阵映为厄米矩阵，则极化块态与可行分解的配对给出弱对偶。若上述规划严格可行，则
$ norm(Phi)_"diamond"=p(Phi) $，
且原问题达到最优值；其对偶可写成二分密度矩阵上的极大化，并由密度矩阵达到。]

#proof[将 Choi 分解与极化块态配对即得弱对偶。严格可行性触发有限维半定规划的强对偶，而有限维性保证相应最优值被取到。]

固定 $N,d$，以 $I_N,I_d$ 分别表示格点集与局部能级集。自旋链空间 $cal(H)_(N,d)$ 是以配置 $x:I_N->I_d$ 标记的计算基张成的有限维 Hilbert 空间，其算子代数记为 $cal(M)_(N,d)$。子集 $S$ 上的局部算子按其余格点上的恒等算子延拓；这种嵌入在 $d!=0$ 时保持算子范数。若算子在某集合外作用平凡，则称其支撑于该集合；支撑不相交的算子彼此交换。对格点子集 $omega$，令 $Phi_omega(A)$ 为先迹去 $omega$、再在该区域置入最大混合态所得的算子，并令 $cal(P)_omega=op("id")-Phi_omega$；二者均为连续线性超算子。

#proposition[偏迹旋转与支撑投影][当 $d!=0$ 时，$Phi_omega$ 是 $omega$ 上离散 Weyl–Heisenberg 酉群共轭的均匀平均，并且
$ norm(Phi_omega(A))<=norm(A), quad norm(cal(P)_omega(A))<=2norm(A) $。
此外，$Phi_omega(A)$ 支撑于 $omega^c$；$cal(P)_omega$ 消去与 $omega$ 不交的支撑，保持由 $omega$ 内算子产生的换位，满足嵌套关系，并与支撑在 $omega$ 内或外的酉共轭交换。]

#proof[在计算基上展开并利用 Weyl 算子的正交性，酉平均恰好保留在 $omega$ 上为恒等的分量。偏迹的收缩性与三角不等式给出范数界，其余性质由支撑条件直接验证。]

对连续自伴的 $H(r)$，令 $cal(L)_H(r)(B)=upright("i")lr([H(r),B])$。由 Dyson 级数定义时间有序传播子 $U_H$，满足
$ partial_t U_H(t)=-upright("i")H(t)U_H(t), quad U_H(0)=I $；
以 $V_H$ 表示反向传播子，再定义
$ alpha_H(t)(A)=U_H(t)^dagger A U_H(t), quad cal(U)_H(t,s)(B)=V_H(t)V_H(s)^dagger B V_H(s)V_H(t)^dagger $。

#proposition[时间传播子][令 $H_T(r)=H(T-r)$，则
$ V_(H_T)(T)=U_H(T)^dagger, quad alpha_H(T)(A)=cal(U)_(H_T)(T,0)(A) $。
若 $H=H_0+W$，其中 $H_0,W$ 连续自伴，则
$ cal(U)_H(t,s)(B)=cal(U)_(H_0)(t,s)(B)+integral_s^t cal(U)_(H_0)(t,r)cal(L)_W(r)cal(U)_H(r,s)(B) dif r $。
若闭实子空间在每个 $cal(L)_H(r)$ 下不变，则它在 $cal(U)_H(t,s)$ 下也不变；若 $H_0=H_1+H_2$ 将 $omega$ 与其补集解耦，则 $cal(P)_omega$ 与 $cal(U)_(H_0)(t,s)$ 交换。]

#proof[时间反演恒等式由反向 Dyson 级数作变量替换得到，Duhamel 公式则由传播子的积分方程展开。不变性与解耦情形分别由线性微分方程的唯一性和支撑投影的交换性推出。]

一维最近邻链由范数不超过 $J$ 的连续自伴键相互作用及局部场组成；局部场可由显式乘积酉变换精确移除。记 $cal(P)_k$ 为坐标不小于 $k$ 的格点所对应的支撑投影，并令
$ f_x(k,t)=norm(cal(P)_k(alpha_H(t)(A_x))) $，
其中 $A_x$ 支撑于单格点 $x$。

#theorem[最近邻 Lieb–Robinson 界][在该最近邻链条件下，若 $0<=x<=y<N$ 且 $t>=0$，则
$ norm(cal(P)_y(alpha_H(t)(A_x))) <= 2norm(A_x) frac((4J t)^(y-x),(y-x)!) <= 2norm(A_x)op("exp")(4 upright("e")J t-(y-x)) $。]

#proof[在固定终点的时间反转链上，移除局部场后只需估计跨越区域边界的键相互作用，由此得到局部积分不等式 $f_(x,T)(j+1,s)<=4J integral_0^s f_(x,T)(k,u) dif u$。嵌套积分归纳给出阶乘界，再应用 $u^m/m!<=op("exp")(upright("e")u-m)$ 得到指数界。]

同一方法还给出单格点可观测量与归一化态的线性响应换位子界。三格点量子比特链中，同一格点的 Pauli-$X$ 与 Pauli-$Z$ 嵌入不交换，而不同格点上的嵌入交换；四格点最近邻例在 $J=1$ 时具有非交换的 Pauli-$Z$ 局部场及严格为正的 Heisenberg 换位子范数。
