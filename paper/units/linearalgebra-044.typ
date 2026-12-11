== 量子信息中的态、演化、编码与局部算符

设 $H$ 为复内积空间，范数为 $1$ 的向量称为归一化态。对复线性算子 $A$ 令
$ E_psi(A) := op("Re") lr(chevron.l psi, A psi chevron.r), quad Delta_psi A := A-E_psi(A) I, $
并定义
$ op("Var")_psi(A) := norm((Delta_psi A) psi)^2, quad sigma_psi(A) := norm((Delta_psi A) psi). $
交换子与反交换子
$ lr([A,B])=A B-B A, quad lr(\{A,B\})=A B+B A $
满足 Jacobi 恒等式、Leibniz 规则及乘积分解；期望对算子加法与实数倍线性。

#lemma[方差与本征态][
若 $A$ 为厄米算子且 $psi$ 归一化，则
$ op("Var")_psi(A)=E_psi(A^2)-E_psi(A)^2. $
零方差、零标准差与 $A psi=E_psi(A)psi$ 等价，亦即 $psi$ 是具有实特征值的特征向量。
]
#proof[
将 $A psi$ 分解为期望方向与正交分量；厄米性使交叉项消失，零范数判据给出各等价条件。
]

对单位向量定义 Fubini–Study 角
$ theta_"FS"(psi,phi) := op("arccos") lr((norm(lr(chevron.l psi,phi chevron.r)))). $
它对独立的单位相位不变，零角刻画同一射线，并满足三角不等式。对有界算子定义不确定度
$ cal(U)_psi(A) := norm(A psi-lr(chevron.l psi,A psi chevron.r) psi). $

#theorem[量子速度极限][
设 $h>0$。若单位向量曲线 $psi(t)$ 在 $a<=t<=b$ 上可微，且射影切速度
$ norm(psi'(t)-lr(chevron.l psi(t),psi'(t) chevron.r) psi(t)) <= v, $
则 $theta_"FS"(psi(a),psi(b))<=v(b-a)$。若
$ psi'(t)=-frac(upright("i"),h)A(t)psi(t), $
且不确定度连续，则
$ theta_"FS"(psi(a),psi(b)) <= frac(1,h) integral_a^b cal(U)_(psi(t))(A(t)) dif t. $
特别地，一致界 $cal(U)_(psi(t))(A(t))<=E_"max"$ 给出 $theta_"FS"<=E_"max"(b-a)/h$。若 $g>0$、$norm(A(t))<=h g$ 且两端正交，则正交化时间满足 $tau>=pi/(2g)$。
]
#proof[
细分区间并对 Fubini–Study 角应用三角不等式；薛定谔演化下射影切速度等于不确定度除以 $h$，积分即得各估计。
]

正交归一的 $u,v$ 给出两能级 Rabi 测地线
$ gamma(t)=op("cos") lr((g t))u-upright("i")op("sin") lr((g t))v. $
它保持单位范数，角度按 $g$ 线性增长，并在 $pi/(2g)$ 时到达 $-upright("i")v$，从而使正交化下界取等。

结果可数的测量由满足
$ sum_x norm(M_x psi)^2=norm(psi)^2 $
的有界算子族组成，其 Born 概率为 $norm(M_x psi)^2$；投影测量中概率为 $1$ 当且仅当相应投影固定该态。本原 $d$ 次单位根给出两两交换的 $d$-挠酉族与投影测量之间的傅里叶谱双射，而加法同态的谱推前刻画算子方程的 Born 必然性。有限维密度算子是正半定且迹为 $1$ 的算子；Kraus 映射
$ Phi_K(rho)=sum_i K_i rho K_i^dagger $
在 $sum_i K_i^dagger K_i=I$ 时保持正性、迹和密度算子。若保迹通道把纯态的秩一投影映为纯态，则每个 Kraus 分量都把输入向量送到输出向量的标量倍。

#theorem[耗散演化与 Duhamel 公式][
对连续厄米矩阵 $H(t)$ 及矩阵族 $L_a$，令
$ cal(L)_(H,L)(rho)=-upright("i")lr([H,rho])+sum_a lr((L_a rho L_a^dagger-frac(1,2)lr(\{L_a^dagger L_a,rho\}))). $
初值问题 $rho'(t)=cal(L)_(H(t),L)(rho(t))$ 有唯一整体解，并保持迹、厄米性及前向正半定性。令
$ J(t)=-upright("i")H(t)-frac(1,2)sum_a L_a^dagger L_a, quad cal(J)_L(rho)=sum_a L_a rho L_a^dagger, $
并令 $U(t,s)$ 为满足 $U'(t,s)=J(t)U(t,s)$、$U(s,s)=I$ 的传播子，则该初值问题等价于
$ rho(t)=U(t,t_0)rho(t_0)U(t,t_0)^dagger+integral_(t_0)^t U(t,s)cal(J)_L(rho(s))U(t,s)^dagger dif s. $
]
#proof[
有限维线性方程给出整体唯一性；将生成元分裂为 $J$、$J^dagger$ 与跳跃项后，常数变易法给出 Duhamel 公式。
]

令 $cal(H)_n$ 为以 $n$ 比特串为指标的复欧氏空间，计算基记为 $e_x$。单比特 Pauli 矩阵及其逐点嵌入给出 $X_i,Y_i,Z_i$，受控、交换与扩散门给出多比特寄存器实现。若 $w(x)$ 为 Hamming 重量，则
$ D_k^n=binom(n,k)^(-1/2)sum_(w(x)=k)e_x. $
固定重量子空间由相应基向量张成，不同重量彼此正交。张量积保持范数乘法；有限维素数维空间不存在非平凡二分张量分解，而 $0<k<=a$、$b>0$ 时，$D_k^a times.o e_(0^b)$ 与 $D_k^(a+b)$ 不成比例。

有限有序指标集上的 Fock 空间以有限占据集为基，产生与湮灭算子满足
$ c_a^dagger c_b+c_b c_a^dagger=delta_(a b)I, quad c_a c_b+c_b c_a=0. $
正交归一 Slater 行列式的一体约化密度矩阵为
$ P_(b a)=sum_i v_i(b)overline(v_i(a)), $
二体 Wick 公式为
$ lr(chevron.l Psi,c_a^dagger c_b^dagger c_c c_d Psi chevron.r)=P_(d a)P_(c b)-P_(c a)P_(d b). $
每个迹为 $r$ 的厄米幂等矩阵均由某个 $r$ 粒子 Slater 行列式实现。Jordan–Wigner 变换在量子比特寄存器上实现这些反对易关系，并给出 $c_i^dagger c_i=(I+Z_i)/2$。截断玻色算子满足 $K_N=n_N^2-n_N$，其交换子除最高能级为 $-(N-1)$ 外均为 $1$；二能级截断中 $a_2-a_2^dagger=upright("i")Y$，截断 transmon 哈密顿量为 $H_"tr"=omega n_N-(xi/2)K_N$。

单、双比特 Pauli 群的阶分别为 $16$ 与 $64$。$n$ 比特 Clifford 群是 Pauli 群在酉群中的正规化子；Hadamard、受控 $Z$、CNOT、比特置换及 Pauli 四分之一转动均属于该群，而 $T$ 门不属于。与所有逐点 Pauli 生成元交换的矩阵只能是标量矩阵，由此射影 Clifford 群有限。稳定子态是 Clifford 轨道中的态，其 Pauli 稳定子群阶为 $2^n$；任意归一化纯态的稳定子群阶整除 $2^n$。相对 Clifford 群与单点 $T$ 门定义的 $T$-计数次可加，且为零当且仅当该酉算子属于 Clifford 群。QAOA 混合器满足
$ U_M(-beta) Z_i U_M(beta)=op("cos") lr((2 beta))Z_i+op("sin") lr((2 beta))Y_i, $
由此得到单层 Ising QAOA 的单点与两点期望闭式。

给定 $bb(F)_2^N$ 的线性码 $C_X,C_Z$，由 $X(C_X)$ 与 $Z(C_Z)$ 生成的群称为 CSS 稳定子群，其公共 $+1$ 特征空间称为码空间。

#theorem[CSS 码的逻辑基与维数][
若 $C_X subset.eq C_Z^perp$，则 CSS 稳定子彼此交换，码空间以 $C_Z^perp/C_X$ 为指标具有正交归一逻辑基，并且
$ op("dim")_(bb(C)) cal(C)(C_X,C_Z)=2^(N-op("dim")_(bb(F)_2) C_X-op("dim")_(bb(F)_2) C_Z). $
]
#proof[
逻辑陪集态支撑在 $C_Z^perp$ 上并在 $C_X$ 的陪集上取常值；不同陪集不相交，故这些态正交，计数陪集即得维数。
]

若酉矩阵 $U$ 的指定辅助主子块为 $alpha^(-1)A$，则称其为 $A$ 的 $(alpha,a_0)$ 块编码；后选择成功概率是投影后向量的范数平方，纯态保真度为 $norm(lr(chevron.l u,v chevron.r))^2$。

#theorem[块编码与多项式变换][
若 $B$ 为厄米收缩，且 $S=sqrt(I-B^2)$ 由连续函数演算定义，则
$ mat(delim: "(", B, S; S, -B) $
是酉矩阵；因此 $norm(A)<=alpha$ 时，它给出厄米矩阵 $A$ 的单辅助比特块编码。若制备酉矩阵给出非负权重 $w_j$ 且 $sum_j w_j=alpha$，则 LCU 电路块编码 $sum_j w_j U_j$；嵌套近似块编码的误差为 $sum_j w_j epsilon_j$。若实多项式 $f$ 的次数不超过 $d$、奇偶性与 $d$ 相同，并存在补多项式 $q$ 使
$ f(t)^2+(1-t^2)norm(q(t))^2=1 quad (t in lr([-1,1])), $
则存在相位序列，使 Hadamard 夹持的交替 QSVT 电路在指定扇区实现 $f(A)$；复多项式有相应版本。
]
#proof[
Halmos 扩张的酉性来自函数演算；LCU 的指定块由逐项展开得到，Householder 反射给出权重制备酉矩阵。QSVT 结论由单比特量子信号处理逐特征值提升，并应用连续函数演算得到。
]

在周期 $N$ 点链上，单点矩阵基诱导乘积基，循环平移给出代数自同构。以包含恒等元与无迹元的单点基定义周期支撑长度 $op("len")_b$、严格 $k$-局部子空间及交换子有界子空间；最近邻交换子至多使支撑长度增加一。迭代倍增算子与桥算子消去边界项，局部交换子单射性则使相邻交换子有界子空间之间的提升映射成为线性同构。

#theorem[局部守恒量的下降][
设最近邻相互作用满足局部交换子单射性，且长度为 $2$ 的交换子有界子空间是一维的。若 $3<=m$、$2m<=N$，
$ op("len")_b(Q)=m, quad op("len")_b(lr([Q,H]))<=m-1, $
则存在三局部算子 $R$ 使 $op("len")_b(lr([R,H]))<=2$。
]
#proof[
最近邻交换子只在外端产生新支撑；边界抵消与桥分解唯一地逐步缩短支撑，再由提升同构和 $m=3$ 的基例完成归纳。
]

因此，若不存在这样的三局部算子，就不存在满足 $3<=k$、$2k<=N$ 的 $k$-局部守恒量。各向异性自旋 $1/2$ 的 XYZ 相互作用给出了局部交换子单射性的具体见证。
