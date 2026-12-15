== 复几何中的亚纯映射、叶状结构与射影度量

#definition[弱亚纯映射][
设 $X$ 为无边 Hausdorff 复流形，$Y$ 为拓扑空间，$A subset X$，$phi:X -> Y$。对 $p_0 in A$ 与满足 $C inter A = overline(C) inter A = lr(\{p_0\})$ 的一维复解析子流形 $C subset X$，记 $cal(A)_phi(p_0,C)$ 为沿 $C without A$ 趋于 $p_0$ 的序列的像聚点集。若此集恒至多单点，则称 $phi$ 跨 $A$ 弱亚纯。在无边 Hausdorff 情形，闭包条件可省。
]

Stoll 的范围限制表明，连续单射 $g:Y -> Z$ 若使复合映射弱亚纯，则 $phi$ 本身弱亚纯；拓扑嵌入、子空间核化以及闭包条件的化简都是其变体。曲线图判据把弱亚纯性化为一维子流形上闭包图纤维的单点性；Osgood 空间判据则要求各坐标沿只与 $A$ 交于一点的局部全纯曲线的拉回为亚纯函数。

亚纯图由闭无处稠密极点集 $P$ 与 $X without P$ 上的连续复值函数给出，其闭图位于 $X times bb(P)^1(bb(C))$，正则集的补即极小极点集。群作用保持闭图时极小极点集也保持，且不变图可在轨道商上下沉。反例 $z mapsto op("exp")(1/z)$ 在 $0$ 附近有多个聚点，故不弱亚纯；$z mapsto z^{-1}$ 是跨 $lr(\{0\})$ 的正例。

环面 Kähler 表面在作用–角坐标中由实矩阵 $G$ 控制：辛块
$ omega_4 = mat(delim: "(", 0, -1; 1, 0), quad g_4 = mat(delim: "(", G, 0; 0, G^{-1}), quad J_4 = mat(delim: "(", 0, -G^{-1}; G, 0). $
当 $G$ 正定时，$g_4$ 正定且 $J_4$ 关于 $g_4$ 正交；对可逆 $G$，有 $J_4^2=-1$、$op("det") g_4=1$ 及 Kähler 相容关系 $g_4 J_4=omega_4$。体积等温坐标中共形因子 $frac(op("det") A, x)$ 与纤维 Gram 矩阵 $frac(x, op("det") A) A A^T$ 的行列式为 $x^2$，逆 Gram 拉回等式和体积密度恒等式成立。

#definition[半平面矩算子][
对 $U subset bb(R)^2$ 与 $phi:bb(R)^2 -> bb(R)$，令
$ L phi(x,y) = x(phi_(x x)+phi_(y y))-phi_x . $
若 $phi$ 在 $U$ 上 $C^2$ 且 $L phi=0$，称 $phi$ 为半平面矩方程的解。
]

解空间对仿射组合封闭；$1$、$y$、$x^2$ 处处为解，平移径向势 $sqrt(x^2+(y-y_0)^2)$ 在 $x>0$ 为解。变换 $phi=x^2 psi$ 满足
$ L(x^2 psi)=x^3(psi_(x x)+psi_(y y)+frac(3,x)psi_x) quad (x>0), $
故半平面矩方程等价于五维轴对称调和方程。四维曲率代数中，对称 $J_0$-不变无迹双线性形式 $R$ 给出反自对偶的 $rho(u,v)=R(J_0 u,v)$，并有 $rho and rho = -frac(1,2) norm(R)_("HS")^2 upright("vol")$。

半正 $(1,1)$-形式满足
$ (sigma_x(u,v))^2 <= sigma_x(u,J_M u) sigma_x(v,J_M v), $
其核由 $sigma_x(u,J_M u)=0$ 刻画且 $J_M$-不变；全纯拉回保持该刻画。闭常秩形式的核分布生成特征零叶状。

#theorem[零叶状与紧复曲线][
设 $M$ 为 Hausdorff 复流形，$sigma$ 是其上的恰当闭常秩半正 $(1,1)$-形式。若零叶状的每一叶都允许从有限维复向量空间的开集到 $M$ 的单射全纯积分浸入，则 $M$ 不存在紧的一维复解析子流形。
]

#proof[
恰当且半正使来自紧连通 Riemann 面的全纯映射水平，于是其像落在一条叶中。沿叶的积分浸入把它化为有限维复空间上的全纯映射，而紧连通 Riemann 面上的这种映射为常值；若存在紧复曲线，取恒等嵌入即得矛盾。
]

例如 $bb C^2$ 上 $sigma=i partial overline(partial) norm(z_1)^2=2 dif x_1 and dif y_1$ 的零叶状叶为竖直线 $w mapsto (y_1,w)$，与上述结论一致。

复环面 $E/L$ 的平移 $x mapsto x+a$ 为全纯微分同胚；同源指满射且有限核的群同态。对子格 $L' subset.eq L$，商满射 $E/L' -> E/L$ 为同源当且仅当 $L'$ 在 $L$ 中有限指数；乘以 $n$ 的核有 $n^(op("dim") E)$ 个元素，故为同源。挠 Chern 类的提升在 $H^2$ 无挠及相关正合时存在，零 Chern 情形的非唯一性由 $op("ker") q inter op("ker") c'$ 控制；去掉相应假设则提升可缺失。

#definition[常余循环环面丛][
设 $\{U_i\}_{i in I}$ 为 $Y$ 的覆盖，$a_(i j) in A$ 是常转移族，满足 $a_(i i)=0$，且当 $U_i inter U_j inter U_k != emptyset$ 时 $a_(i j)+a_(j k)=a_(i k)$。在无交并的各 $U_i times A$ 上令 $(i,y,t)$ 与 $(j,y,t+a_(i j))$ 等价，所得商 $(Y times A)^eta$ 称为常余循环环面丛。它投影到 $Y$，局部平凡化的转移规律为 $t mapsto t+a_(i j)$。
]

零余循环给出平凡积丛，拉回、前推、局部切片黏合与满射映射的纤维—核对应均与构造相容。还存在对角线为零却非余循环的反例，说明余循环条件不能省略。

在 $bb(P)^d(bb(C))$ 上取单位曲率 Fubini–Study 度量 $g_1=2g_("FS")$；酉群 $U(d+1)$ 等距且传递地作用，诱导典范近复结构 $J$。仿射坐标中的 Christoffel 符号使沿曲线协变导数可显式计算。

#theorem[Fubini–Study 曲率][
对任意非零切向量 $u,v$，截面曲率为
$ K(u,v)=frac(1,4)+frac(3,4) frac(lr(chevron.l J u, v chevron.r)^2, norm(u)^2 norm(v)^2-lr(chevron.l u, v chevron.r)^2). $
因此 $frac(1,4)<=K(u,v)<=1$，且 $K(u,J u)=1$；当 $lr(chevron.l J u, v chevron.r)=0$ 时 $K(u,v)=frac(1,4)$。
]

#proof[
由酉传递性可把 $u,v$ 化为标准正交对，直接计算曲率张量内积
$ chevron.l R(u,v)v, u chevron.r = frac(1,4)(norm(u)^2 norm(v)^2-chevron.l u,v chevron.r^2)+frac(3,4)chevron.l J u,v chevron.r^2. $
将其除以面积项即得公式，其余界与等号情形随即得到。
]

令
$ S(n;a,b)=sum_(j=0)^a binom(n-j+1,n-j)+b . $
当 $a<n$ 时，对偶下 Macaulay 算子固定 $S(n;a,b)$；当 $a+b+1<=n$ 时，显式级联元组给出它的第 $n$ 个 Macaulay 阶梯，并且当 $a+b+2<=n$ 时下降一步将 $S(n;a,b)$ 变为 $S(n-1;a,b)$。设 $P_m(g)$ 为 $g in "GL"(n+1,bb(C))$ 的前 $m+1$ 列所张成子空间的射影化，则 $P_m(g)$ 为 $m$ 维射影子空间，对 $m$ 单调并与 $"GL"$ 作用相容。

#theorem[迭代超平面限制][
设 $U subset bb(P)^n(bb(C))$ 连通开，$f:U -> bb(P)^M(bb(C))$ 全纯，且像张成的射影维数至少 $S(n;a,b)$，其中 $a+b+1<=n$。则可沿一般位置的射影超平面作迭代限制，所得到各维数射影子空间上的全纯映射，其像的射影维数满足下降 Macaulay 阶梯给出的下界。
]

#proof[
射影子空间由 $"GL"$ 框架参数化，框架空间的开性保证可选一般位置子空间。每下降一维，像维数下界按对偶下 Macaulay 步递减，归纳即得全部限制。
]

二次 Veronese 型映射
$ [v_0:v_1:v_2:v_3] mapsto [v_0^2:v_1^2:v_2^2:v_3^2:v_0 v_1:v_2 v_3] $
的像张成 $bb(P)^5$，且 $S(3;0,1)=5$，表明条件非空。
