== 小波多分辨分析、弱级数与全空间 Schrödinger 算子

离散 Haar 滤波器组由尺度滤波器 $h = (1/sqrt(2), 1/sqrt(2))$ 与母小波滤波器 $g = (1/sqrt(2), -1/sqrt(2))$ 组成。二者都是单位 $ell^2$ 能量向量，$g$ 的分量之和为零，$h$ 的分量之和为 $sqrt(2)$，且 $h$ 与 $g$ 正交。两点恒等式 $((u+v)/sqrt(2))^2 + ((u-v)/sqrt(2))^2 = u^2+v^2$ 是全部能量守恒律的来源。

#definition[离散 Haar 变换与多分辨金字塔][
对离散信号 $f : bb(N) -> bb(R)$，令 $a_0 = f$，并递归定义第 $j+1$ 层的逼近系数为 $a_(j+1)(k) = (a_j(2k) + a_j(2k+1))/sqrt(2)$，细节系数由母小波滤波器 $g$ 与同一对相邻点作内积得到。尺度 $j$ 的重构逼近是分块常值信号 $tilde(f)_j (n) = a_j (floor(n/2^j))/sqrt(2^j)$，重构细节为相邻两级逼近之差。对有限周期信号以循环平移代替抽取，即得最大重叠变换；因果的不抽样变换则取过去 $2^j$ 个样本的滑动平均作为尺度 $j$ 的逼近。
]

#theorem[离散 Parseval 恒等式与精确重构][
对任意信号 $f$ 及 $J, M in bb(N)$，信号在 $0 <= n < 2^J M$ 上的能量正交地分解为第 $J$ 层粗逼近的能量与各层细节能量之和，并且逐点有 $f(n) = tilde(f)_J (n) + sum_(j=1)^J tilde(d)_j (n)$。最大重叠变换满足同样的能量守恒与逐点重构，其逼近系数对循环平移等变，各尺度细节能量对循环平移不变。
]

#proof[逐层对相邻两点应用两点恒等式，再对层数归纳。]

因果不抽样变换的局部尺度能量与局部带能量给出波动与趋势之比的中位数归一化指标。

在 $L^2(bb(R), bb(C))$ 上，角频率的 Bochner–Plancherel 变换把谱支集落在 $[-Omega, Omega]$ 内的函数组成一个闭子空间。归一化采样函数 $s_n (x) = sqrt(Omega/pi) "sinc"(Omega x - n pi)$ 的谱是 $[-Omega, Omega]$ 上的指示函数乘以一个指数因子。

#theorem[Whittaker–Shannon–Kotelnikov 采样定理][
设 $Omega > 0$。族 $(s_n)_(n in bb(Z))$ 构成带限子空间的一组 Hilbert 基；每个带限的 $f in L^2(bb(R), bb(C))$ 在该基下无条件展开，其系数等于 $sqrt(pi/Omega)$ 乘以其典范连续代表在 $n pi/Omega$ 处的值，样本的平方和等于 $(Omega/pi) norm(f)^2$。若 $f$ 本身连续，则展开逐点成立。
]

#proof[由谱侧的正交完备性与 Parseval 恒等式得到。]

设 $T_a$ 为平移，$hat(f)$ 为角频率 Fourier 变换。谱周期化括号 $[f,g](xi) = sum_(k in bb(Z)) overline(hat(f)(xi + 2 pi k)) hat(g)(xi + 2 pi k)$ 刻画整数平移的正交性：$(T_n f)$ 与 $(T_m g)$ 全体正交当且仅当 $[f,g] = 0$ 几乎处处，$(T_n phi)$ 标准正交当且仅当 $sum_k abs(hat(phi)(xi + 2 pi k))^2 = (2 pi)^(-1)$ 几乎处处。若 $phi$ 可细分，$hat(phi)(2 xi) = m_0 (xi) hat(phi)(xi)$，则正交镜像条件 $abs(m_0 (xi))^2 + abs(m_0 (xi + pi))^2 = 1$ 成立；配以典范高通 $m_1 (xi) = e^(-i xi) overline(m_0 (xi + pi))$，相应的二阶多相矩阵逐点酉。

复二进多分辨分析由 $L^2(bb(R), bb(C))$ 中的一列闭子空间 $(V_k)_(k in bb(Z))$ 与尺度函数 $phi in V_0$ 组成：$V_k subset V_(k+1)$，二进伸缩把 $V_k$ 等距地送到 $V_(k+1)$，$inter.big_k V_k = \{0\}$，$union.big_k V_k$ 稠密，且 $(T_n phi)$ 是 $V_0$ 的 Hilbert 基。

#theorem[Mallat–Meyer 小波基定理][
设 $(V_k, phi)$ 为复二进多分辨分析，$W_k = V_(k+1) inter V_k^perp$。则 $L^2(bb(R), bb(C)) = plus.o.big_(k in bb(Z)) W_k$，且存在典范母小波 $psi in W_0$，其整数平移构成 $W_0$ 的 Hilbert 基，从而 $(D_(2^k) T_n psi)_((k,n) in bb(Z) times bb(Z))$ 是 $L^2(bb(R), bb(C))$ 的 Hilbert 基。
]

#proof[取 $psi = sum_k (-1)^(1-k) overline(c_(1-k)) phi_(1,k)$，其中 $c_n = chevron.l phi_(1,n), phi chevron.r$ 为二尺度系数。由谱转移关系与正交镜像条件，其高通滤波恰为典范高通；再由各尺度细节子空间的两两正交与稠密性得到结论。]

Haar 尺度函数 $bold(1)_([0,1))$ 生成的分片常值空间给出 MRA，其典范母小波几乎处处在 $[0,1/2)$ 上取 $-1$、在 $[1/2,1)$ 上取 $1$。广义 Meyer 构造取连续截断函数 $theta$，令谱剖面在 $abs(xi) <= pi + a$ 上为 $cos(theta(abs(xi) - pi))$，其余为零；平方和恒为 $1$，所得空间夹在带宽为 $2^k (pi - a)$ 与 $2^k (pi + a)$ 的带限空间之间。带限空间 $V_k = B_(2^k pi)$ 与 $phi = s_0$ 给出 Shannon MRA。对任意 $a > 1$、$b > 0$，若仿射小波系 $(D_(a^j) T_(k b) psi)$ 是 Hilbert 框架，Calderón 许可不等式给出由框架界控制的、几乎处处成立的频率侧估计；反之存在带限的 Parseval 小波框架。

设 $E$ 为实或复半赋范空间。序列弱 Cauchy 指它在每个连续线性泛函下的像都收敛；级数弱无条件 Cauchy 指对每个连续线性泛函 $F$ 都有 $sum_n abs(F(x_n)) < infinity$；子级数弱收敛指每个指标子集对应的部分和都弱收敛。

#theorem[Orlicz–Pettis 定理][
在任何实或复半赋范空间中（不假设完备），若级数 $sum_n x_n$ 的每个子级数都弱收敛，则它无条件地依范数收敛。进一步，在弱序列完备的空间中，每个弱无条件 Cauchy 级数都有无条件范数和。
]

#proof[对连续泛函空间应用 Banach–Steinhaus 定理得到一致界，再由子级数的弱极限推出范数可和性。]

自反赋范空间、有限维空间以及 $ell^p$（$1 < p < infinity$）都是弱序列完备的，而 $c_0$ 不是：其标准基的部分和弱 Cauchy 而无弱极限。

设 $E$ 为有限维实内积空间。全空间 Sobolev 空间 $H^2(E)$ 赋予图内积 $chevron.l u, v chevron.r_(H^2) = chevron.l u, v chevron.r_(L^2) + chevron.l Delta u, Delta v chevron.r_(L^2)$；由 Calderón–Zygmund 估计，该范数与通常的 Sobolev 范数等价。实 Schwartz 函数在 $C_0(E, bb(R))$ 中一致稠密，因而乘以 $V in C_0(E, bb(R))$ 的算子 $H^2(E) -> L^2(E)$ 是紧的。

#theorem[全空间 Schrödinger 算子][
设 $E$ 非平凡，$delta > 0$，$V in C_0(E, bb(R))$。则 $-Delta + delta + V : H^2(E) -> L^2(E)$ 是指标为零的 Fredholm 算子，单射时为连续线性同构。其复化算子在 $L^2(E, bb(C))$ 上自伴，定义域为 $H^2(E, bb(C))$，本质谱为 $[delta, infinity)$。
]

#proof[对 $c > 0$，$-Delta + c$ 是连续线性同构，而势的乘法算子紧，故由紧扰动理论得 Fredholm 性；复化算子的自伴性由 Kato–Rellich 定理给出，本质谱由 Weyl 定理得到。]

条件 $delta > 0$ 是尖锐的：在 $delta = 0$、$V = 0$ 时，$-Delta$ 在 $H^2(E)$ 上没有下界，零维时它恒为零。
