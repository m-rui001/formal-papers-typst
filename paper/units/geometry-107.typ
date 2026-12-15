== 辛 Floer 理论中的作用量、指标与非压缩性

#definition[哈密顿微分同胚][设 $(M, sigma)$ 为辛流形，$H : bb(R) times M -> bb(R)$ 光滑，且时变哈密顿向量场 $X_(H_t)$ 完备；它由
$ iota_(X_(H_t)) sigma = upright("d") H_t $
确定。沿 $X_(H_t)$ 的流在时刻 $1$ 的映射称为哈密顿微分同胚。固定点 $x$ 称为非退化的，若切映射 $upright("d") phi_x$ 与恒等映射之差可逆；所有固定点均非退化时，称 $phi$ 非退化。]

闭辛流形上非退化哈密顿微分同胚的固定点数下界即 Arnold 固定点界。为处理其指标计数，对实辛矩阵 $A$，将图复化后取极分解的酉因子，得图酉标架 $cal(U)_Gamma(A)$，再令 Souriau 矩阵 $cal(W)_Gamma(A)=cal(U)_Gamma(A)cal(U)_Gamma(A)^T$。用相对标架拉直对角拉格朗日图后，路径指标由相对 Souriau 矩阵行列式的绕行角及端点谱角和给出。

#theorem[Conley–Zehnder 指标的公理性质][对实辛矩阵间的连续路径 $Psi$，指标 $mu_"CZ"(Psi)$ 在固定端点的相对同伦下不变，常值路径取 $0$，拼接可加，反向变号。若路径上特征值 $1$ 的几何重数恒定，特别地若路径避开 $1$，则指标为 $0$。闭辛环的指标等于其 Maslov 环指标的两倍，且指标对辛直和可加；此外，该指标有显式的 Souriau 谱角公式。]

#definition[Hofer 振荡伪范数][对 $f:X->bb(R)$，令
$ op("osc")(f)=op("sup") f(X)-op("inf") f(X) . $
对时变哈密顿量 $H$，定义正、负 Hofer 变分与 Hofer 振荡伪范数
$ cal(E)^+(H)=integral_0^1 op("sup") H_t(X) dif t, quad cal(E)^-(H)=integral_0^1 -op("inf") H_t(X) dif t, $
$ norm(H)_"H"=integral_0^1 op("osc")(H_t) dif t . $
沿映射族 $psi$ 的组合哈密顿量在 $(t,x)$ 处取 $H_t(x)+G_t(psi_t(x))$；沿 $phi$ 的逆哈密顿量取 $-H_t(phi_t(x))$。]

由极值的基本性质，$op("osc")$ 在平移下不变且次可加，故
$ norm(H)_"H"=cal(E)^+(H)+cal(E)^-(H)>=0 . $
仅依赖时间的平移不改变 Hofer 伪范数；沿逐片满射的映射族取逆时正负变分互换，因而伪范数不变；沿任意映射族的组合满足三角不等式。

取实 Hilbert 空间 $V$，在余切空间 $T^*V=V times V^*$ 上考虑 $W^(1,2)$ 弦路径空间，路径在 $t=0,1$ 的底点分别为 $q_0,q_1$。记 $lambda$ 为 Liouville 形式，对哈密顿量 $H$、常数 $c$ 和实参数 $eta$，定义 Rabinowitz 作用量
$ cal(A)_(q_0,q_1)^(H-c)(v,eta)=integral_0^1 lambda(v'(t)) dif t - eta integral_0^1 (H(v(t))-c) dif t . $
其临界点恰满足 $v'(t)=eta X_H(v(t))$、$H(v(t))=c$ 的哈密顿 Reeb 弦；这一变分等价性对 $C^1$ 哈密顿量成立。

平面磁情形取 $V=bb(R)^2$，自由哈密顿量为
$ H_0(q,p)=frac(1,2)norm(p)^2+p_1 q_2-p_2 q_1 . $
扰动类 $cal(H)$ 由光滑函数 $h$ 组成，其微分具有紧支集，且 $h>0$ 以及 $h-upright("d")h(p partial_p)>0$。

#theorem[平面磁扰动的正作用量临界点][设 $h in cal(H)$，$q_0 != q_1$。则 $op("Crit")^+(cal(A)_(q_0,q_1)^(H_0-h))$ 非空，因而存在 $eta>0$ 及一条连接 $q_0$ 与 $q_1$ 的哈密顿 Reeb 弦。该结论涵盖常值扰动，也存在真正非恒定的光滑扰动。正性条件不可省略：当 $q_0=q_1=0$、$h equiv c>0$ 时没有正作用量临界点；当 $h equiv 0$ 时，对任意 $q_1$，从 $0$ 到 $q_1$ 也没有正作用量临界点。]

存在性的分析基础是有限维 Galerkin 近似与连接柱面上的极小极大原理：Fourier 模给出 $H^1$ 紧性，圆柱作用量满足连接界与 Palais–Smale 条件。在流形一侧，椭圆自举、等温坐标、有限 Darboux 图册、能量量子化及环带颈部的衰减与紧性，为局部伪全纯曲线的收敛和冒泡分析提供统一估计。

记开辛球与开辛柱为
$ B^(2n)(R)=lr(\{ (q,p) | sqrt(norm(q)^2+norm(p)^2)<R \}), quad Z^(2n)(r)=lr(\{ (q,p) | sqrt(q_0^2+p_0^2)<r \}) . $
集合 $U subset.eq bb(R)^(2n)$ 的 Gromov 宽度 $c_G(U)$ 是使某辛球可辛嵌入 $U$ 的半径平方乘以 $pi$ 的上确界。

#theorem[Gromov 非压缩定理][设 $n>=1$、$R,r>0$。开辛球 $B^(2n)(R)$ 可辛嵌入开辛柱 $Z^(2n)(r)$ 当且仅当 $R<=r$；当 $R>r$ 时不存在这样的嵌入。等价地，开辛柱的 Gromov 宽度为 $pi r^2$。更一般地，夹在 $B^(2n)(R)$ 与 $Z^(2n)(R)$ 之间的集合宽度为 $pi R^2$。]

#proof[不妨设 $R>r$ 并假设存在辛嵌入。将球上的标准相容复结构拉回，利用有限 Darboux 图册、能量量子化与颈部紧性，若发生冒泡便得到面积至少 $epsilon_0>0$ 的非恒定伪全纯球；而嵌入到半径 $r$ 的柱中把相应能量限制在 $pi r^2$ 以下，矛盾。等价地，也可把压缩转为圆柱上作用量过大的 Hofer–Zehnder 周期轨道，再与周期轨道的作用量上界比较。$n=1$ 时结论就是面积保持；$R<=r$ 由恒等嵌入直接得到。]

将非压缩性作为公理之一，可在 $bb(R)^(2n)$ 上引入欧氏辛容量：单调、共形且归一化的容量对球和柱均取值 $pi$。Gromov 宽度与柱容量 $c_Z(U)$ 满足体积界 $c_G(U)^n/n! <= op("vol")(U)$；Hofer–Zehnder 容量则由光滑紧支哈密顿量的作用量阈值给出。$B^(2n)(R) subset.eq U subset.eq Z^(2n)(R)$ 时 $c_G(U)=pi R^2$。Viterbo 体积猜想断言任意归一化容量满足 $c(X)^n/n! <= op("vol")(X)$，强猜想进一步声称所有归一化容量在凸开集上相等。
