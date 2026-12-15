== 上同调、轨形 BMY 不等式与复 Monge–Ampère 方程

#definition[三项复形与分次 Čech 复形][
设 $0 -> C^0 -> C^1 -> C^2 -> 0$ 为复向量空间的三项上链复形，微分记作 $d^0,d^1$，且 $d^1 d^0=0$。定义
$ H^0 = op("ker") d^0, quad H^1 = op("ker") d^1 \/ op("im") d^0, quad H^2 = C^2 \/ op("im") d^1. $
若三者均有限维，令
$ chi(C^bullet) = op("dim") H^0 - op("dim") H^1 + op("dim") H^2. $
对 $S=bb(C)[X_0,X_1,X_2]$ 的 $bb(Z)$-分次模 $M$，在标准覆盖 $D_+(X_0),D_+(X_1),D_+(X_2)$ 上取一、二、三重交的零次局部化，得到三项 Čech 复形 $C^bullet(M)_0$；分次模同态诱导其态射。
]

#theorem[短正合列的上同调性][
设 $0 -> A -> B -> C -> 0$ 为三项复形的短正合列，则有长正合列
$ 0 -> H^0(A) -> H^0(B) -> H^0(C) -> H^1(A) -> dots.h -> H^2(C) -> 0. $
若 $A$ 与 $C$ 的各阶上同调有限维，则 $B$ 的上同调也有限维，且
$ chi(B)=chi(A)+chi(C). $
]
将长正合列按核、像与商切成三段短正合列，取交错维数并令内部项抵消，即得上述传播与可加性。若一个分次正合列在非负次数正合，且乘以各坐标变量的充分高次幂后逐项满射，则相应 Čech 复形序列短正合。扭曲模 $S(k)$ 满足 $2 chi(S(k))=(k+2)(k+1)$。

设 $K$ 为域，$cal(A)$ 是 $bb(P)^2_K$ 中的有限条射影直线之族。对点 $p$，记 $m_cal(A)(p)$ 为过 $p$ 的直线数，$op("Sing")(cal(A))$ 为奇点集。权 $alpha in bb(Q)$ 称为容许的，若
$ 0 <= alpha <= 1, quad 3 <= alpha abs(cal(A)), quad forall p, quad 1 <= alpha(abs(cal(A)) - m_cal(A)(p)). $
记 $c_1^2(Y, Delta_alpha)=(K_Y+Delta_alpha)^2$，并以 $e_"orb"(Y, Delta_alpha)$ 表示相应的全局对数轨形欧拉数。

#theorem[Langer 轨形 BMY 不等式][
在 $bb(P)^2(bb(C))$ 上，对任意射影直线配置 $cal(A)$ 与容许权 $alpha$，有
$ c_1^2(Y, Delta_alpha) <= 3 e_"orb"(Y, Delta_alpha). $
若域 $K$ 到 $bb(C)$ 存在域同态，则 $bb(P)^2_K$ 也满足此不等式；实射影平面亦然。证明的核心是重数平衡界
$ 4 abs(cal(A))^2 <= 3 sum_(p in op("Sing")(cal(A))) m_cal(A)(p)^2, $
它在 $3 m_cal(A)(p) <= 2 abs(cal(A))$ 时成立，而原不等式可由该界经纯组合约化得到。特征 $2$ 的七线 Fano 配置给出反例，故特征零假设不可去。
]

#proof[
先作 $op("GL")_3$ 坐标变换，使所有不同交点落入坐标环面。将沿各直线的消失阶滤子 $L_0^(e_a) divides g_(a,b,c)$ 在每个交点处相交，构造 $H_n subset E_0(n)$，其中 $E_0(n) = (op("Sym")^(2n) Omega^1_(bb(P)^2))(6 n)$。Čech 欧拉数的渐近下界给出
$ (4 abs(cal(A))^2 - 3 sum_p m_cal(A)(p)^2)n^3 - C n^2 <= abs(cal(A))^2 chi(H_n). $
若平衡界失败，取 $n=m d$ 充分大即有 $chi(H_n)>0$。若 $-1$ 次截面不存在，则 $H^0$ 的上界与 Serre 对偶给出的 $H^2$ 上界均只有 $O(n^2)$，与三次正下界矛盾，故存在非零负次数截面。对相应对称多项式作唯一分解并取不可约因子，再用二元 Sylvester 结式与框架权估值排除全部可能的纤维次数，得到矛盾。于是平衡界成立，组合约化遂给出 BMY 不等式；域同态拉回完成降域。
]

转向紧 Kähler 流形上的复 Monge–Ampère 方程，设 $(M,sigma)$ 为紧连通 Kähler 流形，考虑
$ (sigma + i partial overline(partial) phi)^n = e^(G+c) sigma^n, $
其中 $G$ 为给定光滑实函数，$c$ 为实常数。

#theorem[Yau 的 $C^2$ 估计与 Calabi 猜想][
若 $phi$ 为上述方程的光滑严格 Kähler 势，则存在仅依赖背景几何、$G$ 的界与维数 $n$ 的常数，使 $sigma + i partial overline(partial) phi$ 的特征值有统一两侧界，从而 $phi$ 满足 $C^2$ 先验估计。进一步，任意 $C^(2, alpha)$ 解都可提升为光滑解；满足体积条件时连续性路径既开又闭，故方程存在光滑解，即 Yau 对 Calabi 猜想的解。
]

#proof[
关键想法是统一先验估计与连续性方法。由迹上界和行列式下界估计相对矩阵的特征值，得到相对于 $sigma$ 的一致椭圆性与 $C^2$ 界，并借助有限全纯图册拼成整体估计。方程取对数后成为非线性一致椭圆方程；线性化算子的全局 Schauder 估计与最大值原理给出 $C^(2, alpha) -> C^(3, alpha)$ 及更高阶提升。隐函数定理给出路径的开性，紧流形上的先验界给出闭性；在积分式中控制常数 $c$，极限处体积归一化仍成立，故解存在。
]

分析工具方面，Demailly 正则化极大函数 $"regMax"_epsilon$ 光滑凸，满足 $max(t,0) <= "regMax"_epsilon(t) <= max(t,0)+epsilon$，且与 $i partial overline(partial)$ 复合保持正性；对数二次隆起 $epsilon log(1+epsilon^(-1)(a norm(z_1)^2+b norm(z_2)^2))$ 给出全纯势，并在原点外有 $O(epsilon slash r^2)$ 的二阶估计。势论还包括全纯调和函数的 Levi 判据与强极值原理，以及 Kawamata 对数终端权 $norm(z)^(-2a)$ 的 $L^p$ 可积阈值 $p a<1$。度量方面，缩放空间满足 $d_"GH"(X_s,Y_s)=s d_"GH"(X,Y)$；实赋范空间沿任意正半径缩放都以自身为切锥，同一缩放序列的适当切锥唯一，Gromov–Hausdorff 极限的唯一性进一步给出轨道特化闭性与粗模空间下降。
