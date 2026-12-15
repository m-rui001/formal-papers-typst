== 伪黎曼共形曲率与洛伦兹时空

设 $(M,g)$ 为 $n$ 维光滑伪黎曼流形，符号任意。记 $R(u,v,w,z)=g(R(u,v)w,z)$，$"Ric"$ 与 $"Scal"$ 分别为 Ricci 与数量曲率。

#definition[度量曲率与代数 Weyl 张量][
对双线性形式 $B$，定义无迹部分
$ B_"tf" = B - frac("tr"_g B, n) g . $
称四线性形式 $W$ 为代数 Weyl 张量，若它关于前两变量与后两变量分别反对称，交换变量对时对称，满足第一 Bianchi 恒等式，且关于 $g$ 无迹。当 $n != 2$ 时，令
$ P = frac(1, n-2) lr( "Ric" - frac("Scal", 2(n-1)) g ), quad W = R - P dot.o g , $
$ "Cot"(u,v,w) = (nabla_w P)(u,v) - (nabla_v P)(u,w) , $
分别称为 Schouten 张量、Weyl 曲率张量与 Cotton 张量；每点处的 $W$ 是代数 Weyl 张量。这里 $dot.o$ 表示 Kulkarni–Nomizu 积。若对某常数 $a$ 有 $"Ric"=a g$，则称 $g$ 为 Einstein 度量。
]

#theorem[四维 Lanczos 恒等式与 Weyl 散度][
设 $W$ 为代数 Weyl 张量。以 $Q_g(W)$ 记对 $W$ 的后三指标与首指标缩并所得的双线性形式，以 $abs(W)_g^2$ 记其 $g$-迹。若 $n=4$，则
$ Q_g(W) = frac(1, 4) abs(W)_g^2 g . $
该恒等式在五维失效：五维 Minkowski 空间存在满足第一 Bianchi 恒等式的代数 Weyl 张量，其二次标量非零而上述比例关系不成立。对流形上的 Weyl 张量，四维时同样有上述恒等式，并且
$ sum_i (nabla_(b_i) W)(d_i, u, v, w) = "Cot"(u, v, w) , $
其中 $(b_i)$ 为任意有限基，$(d_i)$ 为其 $g$-对偶基。特别地，在 $n in.not lr(\{2, 3\})$ 时，若 $W$ 在一点的邻域内恒为零，则该点 Cotton 张量为零；Einstein 度量的 Cotton 张量恒为零。
]

#proof[
关键是在一点取 $g$-伪正交基并展开缩并。四维时，Weyl 张量的反对称性、变量对对称性与无迹条件使中间项成对抵消，余下部分正比于 $g$，比例系数由取度量迹确定。五维多出一个独立分量，循环和不再完全抵消，故出现反例。收缩恒等式由第二 Bianchi 恒等式及 $W=R-P dot.o g$ 直接求和得到；若 $W$ 在邻域为零，其协变导数在该点为零，于是 Cotton 张量为零。
]

对 $1$-形式场 $eta$，令
$ Gamma_g(eta)(y,v) = eta(v)y + eta(y)v - g(y,v) eta^g , quad nabla^eta_v Y = nabla^g_v Y - Gamma_g(eta)(Y,v) , $
其中 $eta^g$ 为经 $g$ 提升所得的向量。则 $nabla^eta$ 无挠并满足 $(nabla^eta_v g)(u,w)=2 eta(v)g(u,w)$。对光滑正函数 $Theta$，令 $g=Theta^2 g_0$，并记 $Upsilon=Theta^(-1) dif Theta$。

#theorem[共形变换律][
若 $g=Theta^2 g_0$ 且 $Upsilon=Theta^(-1) dif Theta$，则 $nabla^Upsilon$ 是 $g_0$ 的 Levi-Civita 联络。当 $n>=3$ 时，
$ P_g(u,v) = P_(g_0)(u,v) - Upsilon(u)Upsilon(v) + frac(1,2) abs(Upsilon)_g^2 g(u,v) - (nabla^g_v Upsilon)(u) . $
当 $n != 2$ 时，$W_g = Theta^2 W_(g_0)$，$(1,3)$ 型 Weyl 自同态在此变换下不变，且
$ abs(W_(g_0))^2 = Theta^4 abs(W_g)_g^2 . $
Cotton 张量满足
$ "Cot"_(g_0)(a,e,b) = "Cot"_g(a,e,b) - W_g(a, Upsilon^g, b, e) . $
在四维且 $abs(W_g)_g^2 != 0$ 的点，由 $W_g$ 与 $"Cot"_g$ 构造的 Gover–Nurowski $1$-形式给出局部共形于 Einstein 度量的判别条件。
]

对实参数 $a,b$，在 $bb(R)^4$ 上取
$ g_(a,b) = -e^(-2 a x_1) dif x_0^2 + dif x_1^2 + e^(-2 b x_3) dif x_2^2 + dif x_3^2 . $
该度量的数量曲率为 $-2(a^2+b^2)$，二次 Weyl 标量为 $frac(4 (a^2+b^2)^2, 3)$，Ricci 与 Schouten 张量均平行，Cotton 张量为零；它是 Einstein 度量当且仅当 $a^2=b^2$。当 $a=b=1$ 时得到弯曲的四维洛伦兹 Einstein 时空。

#definition[Einstein 方程与能量条件][
定义 Einstein 张量
$ G = "Ric" - frac(1,2) "Scal" g . $
带宇宙常数 $Lambda$ 与应力-能量张量 $T$ 的 Einstein 方程为 $G + Lambda g = T$；$T=0$ 时为真空方程。对任意类光 $k$，条件 $T(k,k)>=0$ 称为零能量条件；对任意类时 $u$，条件 $T(u,u)>=0$ 称为弱能量条件；条件
$ T(u,u) - frac("tr"_g T, n-2) g(u,u) >= 0 $
对一切类时 $u$ 成立称为强能量条件。主能量条件要求由 $T$ 经 $g$ 提升所得的向量 $-T^g(u)$ 对所有未来指向因果向量 $u$ 保持零或未来指向。将 $T$ 换为 $"Ric"$ 即得零收敛条件与类时收敛条件。
]

#theorem[Einstein 方程的基本推论][
恒有
$ "tr"_g G = lr(1 - frac(n, 2)) "Scal" , quad "div"_g G = 0 . $
因此任何解 $G+Lambda g=T$ 自动满足 $"div"_g T=0$。当 $n != 2$ 时，场方程等价于
$ "Ric" = T - frac("tr"_g T, n-2) g + frac(2 Lambda, n-2) g , $
从而真空方程等价于 $g$ 为 Einstein 度量，比例常数为 $frac(2 Lambda, n-2)$。若满足零能量条件，则对任意 $Lambda$ 都有零收敛条件；当 $Lambda=0$ 且 $n != 2$ 时，强能量条件与类时收敛条件等价。此外，若 $n != 2$ 且 $"Ric"=a g$ 在整个预连通流形上成立，则 $a$ 为常数。
]

若 Killing 场 $xi$ 在某点 $x$ 类光且 $(nabla_xi xi)(x)=kappa xi(x)$，则称 $x$ 为表面重力 $kappa$ 的 Killing 视界点。

在时间定向洛伦兹流形上，无闭合未来类时曲线称为时序性；未来与过去时序集均为单射称为区分性；每点邻域内不存在返回的未来因果曲线称为强因果性。对无边界 Hausdorff 流形，存在连续时间函数蕴含强因果性，且
$ "强因果" => "区分" => "时序" , quad "因果" => "时序" . $
未来 Cauchy 视界 $H^+(S)$ 是非时序集。以未来因果曲线长度的上确界定义时间分离 $d(x,y)$，则 $d(x,y)>0$ 当且仅当 $x$ 时序先于 $y$，且 $d$ 满足洛伦兹反向三角不等式；二维 Minkowski 时空强因果。
