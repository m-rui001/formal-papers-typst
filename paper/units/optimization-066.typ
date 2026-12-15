== 非凸优化中的网络潮流、稀疏正则与弱凸一阶分析

#definition[交流网络][
设 $B$ 为母线集，$E$ 为有向支路集，支路 $e$ 的起点、终点与复导纳分别为 $s(e)$、$t(e)$、$y_e$。记 $u_e=V_{s(e)}$、$v_e=V_{t(e)}$，支路电流定义为 $I_e=y_e(u_e-v_e)$，其发送端复功率为 $S_e=u_e overline(I_e)$。把所有以母线 $i$ 为端点的支路电流、复功率按离开 $i$ 的方向相加，分别记为 $I_i$、$S_i$。若 $I_i$ 等于指定电流注入，则称满足节点电流定律；若 $S_i$ 等于指定复功率注入，则称满足复功率平衡。
]

#theorem[特勒根功率恒等式][
在任一交流网络中，
$ sum_(i in B) I_i = 0, quad sum_(i in B) S_i = sum_(e in E) overline(y_e) norm(u_e-v_e)^2 . $
当所有 $op("Re") y_e >= 0$ 时，总流出有功功率 $sum_i op("Re") S_i$ 非负。又若 $V_i != 0$ 且注入满足 $S_i=V_i overline(I_i)$，则节点电流定律与复功率平衡等价。
]
#proof[
将每条支路的两个端点贡献相加，立即得到上面的复功率恒等式，而电流项逐支路抵消。取实部后，各项乘以 $op("Re") y_e$，从而得到非负性。相容注入下，将 $S_i=V_i overline(I_i)$ 除以 $overline(V_i)$，即知两种平衡等价。
]

极坐标下写 $V_k=v_k e^(upright("i") theta_k)$。对串联导纳为 $g+upright("i") b$、总充电电纳为 $b_c$ 的 $Pi$ 型支路，发送端有功潮流为
$ P_(1,2) = g v_1^2 - g v_1 v_2 cos(theta_1-theta_2) - b v_1 v_2 sin(theta_1-theta_2). $
反向潮流交换两端即可。把母线上的并联电导和关联支路的潮流相加，得到节点有功注入。

#proposition[$Pi$ 型支路的损耗与全局守恒][
正反两向有功潮流之和为
$ P_(1,2)+P_(2,1) = g norm(V_1-V_2)^2 = g(v_1^2+v_2^2-2v_1v_2 cos(theta_1-theta_2)). $
因此 $g>=0$ 时支路有功损耗非负；全网节点有功注入之和等于节点并联损耗与全部支路串联损耗之和。节点有功注入在全体相角平移下不变，无功潮流则分解为串联无功与线路充电两部分。
]
#proof[
支路复电流取实部即给出极坐标有功公式。正反两向相加时含 $b$ 的项抵消，只剩 $g norm(V_1-V_2)^2$；对全网求和后，跨母线项两两抵消，余下并联项与各支路损耗。
]

考察闭区间 $[a,b]$ 上严格单峰的函数，即存在 $x^*$ 使函数在 $[a,x^*]$ 严格增、在 $[x^*,b]$ 严格减。令 $phi$ 为黄金比，定义两个内点
$ x_L=frac(b+phi a,1+phi), quad x_R=a+(b-x_L). $
若 $f(x_L)>f(x_R)$，保留 $[a,x_R]$，否则保留 $[x_L,b]$。

#proposition[黄金分割搜索][
黄金比满足 $phi^2=phi+1$，故 $x_L=a+frac(b-a,phi^2)$，且上述两个子区间各有一个探测点恰为原来的另一个探测点。第 $n$ 次迭代后的区间宽度为原宽度的 $phi^(-n)$ 倍并趋于 $0$；若初区间包含单峰函数的峰点，则每个迭代区间都包含它，左探测点收敛于该峰点，而且区间内任一点 $y$ 满足
$ abs(y-x^*) <= frac(b-a,phi^n). $
因此达到任意绝对或相对宽度容差都只需有限步。
]
#proof[
一次截断后保留子区间的长度恰为原长的 $phi^(-1)$，重合的探测点可直接复用。严格单峰性保证较优探测点所在的一侧必含峰点，故归纳得区间包含峰点；几何收缩给出误差界与有限终止。
]

稀疏正则方面，设形状参数 $a>0$，定义标量变换 $l_1$ 罚函数与其互补罚函数
$ rho_a(x)=frac(abs(x),a+abs(x)), quad c_a(x)=1-rho_a(x). $
在有限个半范数空间的乘积上，令 $sum_i c_a(norm(w_i))$ 为分块互补罚函数。它的系数趋于零时，分块罚函数趋于零范数块的个数，而 $rho_a$ 趋于非零指示函数。再令
$ Omega_m=lr(\{ w | w "的非零坐标数不超过" m \}), $
以 $iota_m$ 记其特征指示函数。取绝对值最大的 $m$ 个坐标所对应的指标集 $J$ 与截断向量 $w_J$，所有硬阈值向量构成集合 $cal(S)_m(w)$，并定义尾截断逼近
$ tilde(iota)_(m,gamma)(w)=frac(1,2 gamma) sum_(j in J^c) w_j^2 . $

#theorem[稀疏阈值化与 Moreau 包络][
对任意 $w$，$cal(S)_m(w)$ 恰是 $Omega_m$ 对 $w$ 的欧氏度量投影集，且对任意 $tau>0$，
$ op("prox")(tau iota_m)(w)=cal(S)_m(w). $
尾截断逼近与所选的极大指标集 $J$ 无关，并且满足
$ tilde(iota)_(m,gamma)(w)=frac(1,2 gamma) norm(w-y)^2 quad (y in cal(S)_m(w)). $
当 $gamma arrow.b 0^+$ 时，$tilde(iota)_(m,gamma)(w)$ 单调增至 $iota_m(w)$，且 $iota_m$ 的 Moreau 包络正是 $tilde(iota)_(m,tau)$。因此尾截断 $l_0$ 极小化等价于变量分裂问题：对某个 $y$ 极小化
$ P(v)+frac(1,2 gamma) norm(A v-y)^2+iota_m(y). $
]
#proof[
按绝对值从大到小截断，是 $l_2$ 距离下向 $m$-稀疏集投影的刻画；任一极大指标集对应的尾部和相同，故尾截断逼近良定义。直接展开 Moreau 包络的极小化即得 $tilde(iota)_(m,tau)$，而分裂变量 $y$ 的最优位置属于 $cal(S)_m(A v)$，遂得两种极小化等价。
]

最后转向弱凸光滑分析。设 $C$ 是实内积空间中的凸集。称 $f$ 在 $C$ 上 $L$-光滑，若其梯度场在 $C$ 上 $L$-Lipschitz；称 $rho$ 阶弱凸，若 $f(x)+frac(rho,2)norm(x)^2$ 在 $C$ 上凸。凸集上的光滑性给出二次下降估计
$ f(y) <= f(x)+chevron.l g(x),y-x chevron.r + frac(L,2) norm(y-x)^2, $
而弱凸性给出反向的二次下界
$ f(y) >= f(x)+chevron.l g(x),y-x chevron.r - frac(rho,2) norm(y-x)^2. $
在 Hilbert 空间中记正则次微分为 $partial$。对 $Phi=f+g$，其中 $f$ 光滑且 $g$ 全局 $rho$-弱凸，定义右方向导数 $Phi'_+(x;d)$ 及平稳性测度
$ alpha(Phi,x) = - inf_(norm(d)<=1) Phi'_+(x;d). $
令 $hat g(y)=g(y)+frac(rho,2)norm(y)^2$，并定义复合平稳集
$ S_x=lr(\{ nabla f(x)+v-rho x | v in partial hat(g)(x) \}). $

#theorem[方向平稳性的距离刻画][
有支撑函数公式
$ Phi'_+(x;d) = max_(w in S_x) chevron.l w,d chevron.r . $
因此 $alpha(Phi,x)$ 等于原点到 $S_x$ 的距离，也等于最小范数投影的范数；并且 $Phi$ 在 $x$ 方向平稳当且仅当 $0 in S_x$。特别地，在零点处对范数函数有 $alpha=0$；而线性方向 $f(y)=chevron.l e,y chevron.r$、$g=0$ 在非平凡空间上给出原点不平稳的分离例子。
]
#proof[
对凸函数 $hat g$ 应用 Moreau--Rockafellar 极大公式，得到 $Phi'_+(x;d)$ 是 $S_x$ 上的最大内积。于是单位球上的下确界等于 $-op("dist")(0,S_x)$，且最小值由指向原点的投影给出。最后，平稳性要求所有方向导数非负，这等价于零向量属于该闭凸平稳集。
]
