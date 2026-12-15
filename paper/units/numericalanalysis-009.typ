== 三次样条与切比雪夫逼近

#definition[三次 Hermite 插值][
设 $x_0 < x_1 < dots < x_N$，给定节点值 $y_i$ 与斜率 $m_i$。在 $[x_i, x_(i+1)]$ 上，三次多项式 $H_i$ 由
$ H_i(x_i)=y_i, quad H_i(x_(i+1))=y_(i+1), quad H_i'(x_i)=m_i, quad H_i'(x_(i+1))=m_(i+1) $
唯一确定。采用仿射坐标 $t=(x-x_i)/(x_(i+1)-x_i)$，它可写成参考基
$ H_0(t)=(1-t)^2(1+2t), quad H_1(t)=t^2(3-2t), quad K_0(t)=t(1-t)^2, quad K_1(t)=t^2(t-1) $
的组合。逐段拼接所得函数 $S$ 满足 $S(x_i)=y_i$ 与 $S'(x_i)=m_i$，称为分段三次 Hermite 样条；它全局 $C^1$，并在每条小区间上次数不超过 $3$。
]

#theorem[夹持三次样条][
设节点严格递增并给定边界斜率 $d_0,d_N$。若要求拼接出的分段三次样条全局 $C^2$，则内节点斜率满足一个严格对角占优的三对角线性方程；其系数非负且相邻和为一，故矩阵可逆，解唯一。所得夹持三次样条 $S$ 满足 $S(x_i)=y_i$、$S'(x_0)=d_0$、$S'(x_N)=d_N$，并在 $bb(R)$ 上 $C^2$。三对角逆具有相邻行几何衰减，因而边界斜率扰动按节点距离指数衰减。若 $f in C^4$ 且 $abs(f^((4))) <= M_4$，令 $h="max"_i h_i$，则
$ norm(S-f)_infinity <= (5 / 384) M_4 h^4, quad abs(f'(x_i)-S'(x_i)) <= M_4 / 24 h^3 . $
单区间 Hermite 插值的最佳常数为 $1/384$。非均匀网格上的 Birkhoff--de Boor 估计还以网格比 $M$ 及因子 $3M(1+M)^2$ 控制高阶导数误差；自然边界条件有相应的 $O(h^4)$ 界。
]

#proof[
$C^2$ 条件在每个内节点给出一个线性方程；非负权重之和为一使该三对角矩阵严格对角占优，故可逆，从而内节点斜率唯一。单区间误差由四次 Hermite 余项得到，拼接后取各区间上的最大常数即得 $5/384$ 的整体界；节点导数误差则由三对角方程与右端余项的稳定性估计得到。
]

转而考虑 $[-1,1]$ 上的谱逼近。记 $T_k$ 与 $U_m$ 分别为第一、第二类切比雪夫多项式。对连续函数 $f$ 定义余弦系数与 $n$ 点离散系数
$ c_k(f)=frac(2, pi) integral_0^pi f(cos theta) cos(k theta) dif theta, quad c_(k,n)(f)=frac(2,n) sum_(l=0)^(n-1) f(t_l) T_k(t_l), $
其中 $t_l=cos((2l+1)pi/(2n))$ 是第一类零点。截断和记为 $C_d[f](x)=c_0/2+sum_(k=1)^d c_k T_k(x)$。对一般区间 $[a,b]$，通过仿射映射 $G(y)=a+(b-a)(y+1)/2$ 作变量替换，所有系数与节点随之搬运。

#theorem[离散正交与 Fox–Parker 混叠][
在第一类零点上，切比雪夫多项式满足离散正交性；更一般地，高斯--切比雪夫节点和满足全频恒等式：当 $2n divides r$ 时 $sum_(l=0)^(n-1) T_r(t_l)=(-1)^(r/(2n)) n$，否则为零。若 $f$ 在 $[-1,1]$ 连续且 $sum_k abs(c_k(f))<infinity$，则对 $1 <= n$ 与 $d < 2n$ 有混叠展开
$ c_(d,n)(f)-c_d(f)=sum_(j=0)^infinity (-1)^(j+1)(c_(2(j+1)n-d)(f)+c_(2(j+1)n+d)(f)) . $
该展开将 $L^infinity$、$L^1$ 与 Padé--切比雪夫截断误差化为单侧系数尾和。若 $f$ 的 $k$ 阶导数绝对连续且切比雪夫 $T$ 半范数 $V_k$ 有限，则系数按步长为 $2$ 的算术级数乘积分母衰减，从而得到 Trefethen--Majidian 型的一致与 $L^1$ 误差界。
]

#theorem[切比雪夫插值的 Lebesgue 常数][
对切比雪夫--洛巴托节点 $x_j=cos(j pi/n)$ 的 Lagrange 插值，Lebesgue 常数 $Lambda_n^("CC")$ 满足
$ frac(1,2pi) log(floor(n/2)+1) <= Lambda_n^("CC") <= 2pi+6+3log n . $
对由 $n+1$ 个第一类零点构成的节点组，Rivlin 界为
$ frac(2,pi) log(n+1) <= Lambda_n^("Cheb") <= frac(2,pi) log(n+1)+1, $
且其 Lebesgue 函数在端点 $x=1$ 达到最大值。两组插值算子范数均随 $n$ 无界增长；由一致有界性原理，存在连续函数使其插值不收敛。离散正交性同时保证从一致范数到节点平方和范数的稳定估计。
]

#theorem[平均算子的谱下界][
设 $K_rho$ 为切比雪夫平均算子，它在 $U_m$ 上为特征函数，特征值为
$ lambda_m(rho)=frac("sinc"((m+1)rho), "sinc" rho) . $
对 $0 < lambda < 1$ 与 $rho=lambda pi/r$，平均算子的逆在次数不超过 $r-1$ 的多项式空间上一致有界。由此，任何在该空间上重现 $K_rho$ 的有界线性算子 $L$ 都满足
$ norm(L) >= A log r - B, $
其中 $A,B>0$ 不依赖 $r$。若额外要求 $L$ 为到该多项式空间上的投影，同样有对数下界。
]

#theorem[Jackson 与有界变差速率][
若 $f in C^m([-1,1])$ 且其 $m$ 阶导数满足 $alpha$--Hölder 条件，常数记为 $kappa$，则最佳逼近满足
$ E_n(f) <= C frac(kappa, n^(m+alpha)), $
从而 Clenshaw--Curtis 插值误差为 $O(kappa(1+log n)/n^(m+alpha))$。若 $f^((m-1))$ 的变差为 $V$，则 Trefethen 型界给出无对数的一致误差
$ norm(L_n^("CC") f - f)_infinity <= C frac(V, n^m) . $
这两类估计与前述 Lebesgue 对数增长相容：光滑性越好，尾部衰减越快。
]
