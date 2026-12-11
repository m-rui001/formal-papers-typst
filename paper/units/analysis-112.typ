== 剪切流稳定性、点涡动力学与 Fock 空间上的算子

设 $U$ 为区间 $[a,b]$ 上的速度剖面，$k in bb(R)$ 为波数，$c in bb(C)$ 为复相速度。函数 $phi$ 称为 Rayleigh 剪切模态，若 $phi(a)=phi(b)=0$、在 $[a,b]$ 上二阶连续可微且满足 $ (U(y)-c)(phi''(y)-k^2 phi(y))-U''(y)phi(y)=0. $ 相应的 Rayleigh 泛函为 $ cal(Q)_k(phi;a,b)=integral_a^b (abs(phi'(y))^2+k^2 abs(phi(y))^2) dif y. $

#theorem[Rayleigh、Fjørtoft 与 Howard 定理][设 $U$ 与 $U''$ 在 $[a,b]$ 上连续，且存在模态使 $op("Im")(c)!=0$。则
$ integral_a^b frac(U''(y),abs(U(y)-c)^2)abs(phi(y))^2 dif y=0. $
因此存在 $y_* in (a,b)$ 使 $U''(y_*)=0$；并且对每个 $U_s in bb(R)$，存在 $y in (a,b)$ 使 $U''(y)(U(y)-U_s)<0$。若 $op("Im")(c)>0$ 且 $U_min<=U(y)<=U_max$，则 $c$ 位于以 $[U_min,U_max]$ 为直径的半圆盘内。]

#proof[将模态方程乘以 $overline(phi)$ 并分部积分，得到 $ cal(Q)_k(phi;a,b)+integral_a^b frac(U''(y),U(y)-c)abs(phi(y))^2 dif y=0, $ 其虚部即第一式，其实部给出 $cal(Q)_k$ 的正性；拐点与 Fjørtoft 条件由被积函数的符号讨论得到。半圆盘结论则由约化振幅 $W=phi/(U-c)$ 的散度型方程乘以 $overline(W)$ 后取实部得到。]

平面无粘点涡动力学由 Biot–Savart 核 $K(z)=i z/(2 pi abs(z)^2)$ 给出：它在去心平面上无散且无旋，沿任意正向圆周的切向环量为 $1$。给定有限指标集上的环量 $Gamma_j$ 与位置 $z_j$，Kirchhoff 速度场为 $V_Gamma(z)_j=sum_k Gamma_k K(z_j-z_k)$，相互作用 Hamilton 量为 $H_Gamma(z)=frac(1,2)sum_(j,k)Gamma_j Gamma_k G(z_j-z_k)$，其中 $G(z)=-(2 pi)^(-1)op("log")abs(z)$。

#theorem[Kirchhoff 点涡系统的辛结构与守恒律][设 $z(t)$ 为无碰撞轨道并满足 $z'_j(t)=V_Gamma(z(t))_j$。则 $V_Gamma$ 是 $H_Gamma$ 的辛梯度，即对任意切向量 $dot(z)$ 有 $ D H_Gamma(z)(dot(z))=sum_j Gamma_j lr(chevron.l i V_Gamma(z)_j, dot(z)_j chevron.r). $ 沿轨道，线性冲量 $sum_j Gamma_j z_j$、角冲量 $sum_j Gamma_j abs(z_j)^2$、涡间位力 $sum_(j,k)Gamma_j Gamma_k abs(z_j-z_k)^2$ 以及 $H_Gamma$ 均为常数。若所有 $Gamma_k>=0$ 且 $Gamma_j>0$，则 $abs(z_j(t))$ 沿轨道有界。]

#proof[辛梯度表示来自 $G$ 的导数是垂直于径向的 $K$；各守恒律分别对应平移、旋转、缩放对称性及 Hamilton 量沿流的守恒，最后一个结论由角冲量的守恒与环量的非负性推出。]

在上半平面，核满足 $overline(K(w))=-K(overline(w))$，故不可穿透边界可由镜像法实现：把每个涡旋关于实轴反射为反号像涡，速度场取物理涡与像涡贡献之差，Hamilton 量为加倍系统相互作用能的一半。该速度场在无碰撞构型空间上任意阶光滑且局部 Lipschitz，故初值问题局部适定，且上半平面的轨道恰为反射对称的 Kirchhoff 轨道。沿轨道，水平冲量 $sum_j Gamma_j op("Im")(z_j)$ 与 Hamilton 量守恒。等环量对旋涡对、反号平移偶极子及平行于边界运动的单涡给出整体解；反之，静止的相异涡旋与非零环量的静止单涡都不是解。

Fock 空间一侧固定 $alpha>0$。对可测符号 $phi$，高斯热变换 $B_beta phi(z)=frac(beta,pi)integral_(bb(C)) phi(w)e^(-beta abs(z-w)^2) dif A(w)$ 与 $t$-Berezin 变换 $tilde(phi)_t=B_(alpha t/2)phi$ 在 $phi in "BMO"(bb(C),dif A)$ 时连续，并满足只依赖于 $beta$ 的估计 $ frac(beta,pi)integral_(bb(C)) abs(phi(w)-B_beta phi(z))e^(-beta abs(z-w)^2) dif A(w)<=C_beta norm(phi)_"BMO"；$ 属于 $L^infinity$ 与在无穷远处消失这两种性质均与参数无关。对正 Borel 测度 $mu$，其 Berezin 变换与球质量 $mu(B(z,delta))$ 在 $L^p$、$C_0$ 及格点序列的 $ell^p$、$c_0$ 意义下彼此等价。

Banach Fock 空间 $F_alpha^p$ 由满足 $f e^(-alpha abs(z)^2/2) in L^p$ 的整函数组成，范数随指标单调，故有连续包含 $F_alpha^p subset.eq F_alpha^q$；再生核 $K_z(w)=e^(alpha overline(z) w)$ 的范数恰为 $1$。在 $bb(C)^d$ 上，多指标偏导 $partial^beta$ 满足多元 Leibniz 法则，并与原点处的全纯 Taylor 系数相差一个阶乘。指数型整函数类 $cal(E)_d$ 等于 $union_(r>0) E_r^(d)$，其中 $E_r^(d)$ 以 $q_r(U)=sup_beta abs(partial^beta U(0))/r^(abs(beta))$ 为范数并与 $ell^infinity$ 线性等距，其 Taylor 多项式在 $s>r$ 的范数下以 $(r/s)^(m+1)$ 的速率收敛。平方可积整函数空间 $cal(F)_alpha^2(bb(C)^d)$ 以归一化单项式为标准正交 Hilbert 基，并满足 $ norm(f)^2=sum_beta frac((product_j (beta_j)!)abs(hat(f)(beta))^2,alpha^(abs(beta))). $ 对 $m<=n$，沿前 $m$ 个坐标的限制算子是压缩的，其伴随是柱状的最小 $L^2$ 全纯延拓，消失子空间的正交补给出正交 Bergman 投影。无界 Toeplitz 算子 $T_v h=P(v h)$ 定义在使 $v h$ 平方可积的元素上，并在由 $c<1/2$ 的高斯增长全纯函数组成的稠密子空间上保持不变。

#theorem[加权复合算子的有界性与复对称性][设 $psi,phi$ 为整函数。若对每个 $h in cal(F)_alpha^2(bb(C))$ 都有 $z mapsto psi(z)h(phi(z))$ 平方可积，则 $W_(psi,phi)h(z)=psi(z)h(phi(z))$ 定义有界算子，且 $ W_(psi,phi)^* K_w=overline(psi(w))K_(phi(w)), quad abs(psi(w))e^(alpha abs(phi(w))^2/2)<=norm(W_(psi,phi))e^(alpha abs(w)^2/2). $ 对仿射指数符号 $(C e^(D z), A z+B)$，条件 $norm(A)<1$，或 $norm(A)=1$ 且 $D+alpha A overline(B)=0$，保证有界性；给定仿射指数反酉共轭 $J$，$W_(psi,phi)$ 为 $J$-对称的当且仅当 $phi$ 是仿射映射而 $psi$ 是相应的指数型权函数。]

#proof[有界性由闭图定理得到，核的伴随公式由再生性直接验证；仿射指数情形通过在再生核上估值得到，复对称性判据则由共轭在再生核上的显式作用与核的完全性推出。]
