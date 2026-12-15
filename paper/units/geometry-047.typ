== 几何流中的极小极大原理与紧性

设 $X$ 为赋范空间，$phi:X -> bb(R)$ 连续。对连续道路 $gamma:[0,1] -> X$，记
$ "Tau"(phi,gamma) = sup_(t in [0,1]) phi(gamma(t)) . $
若 $cal(P)$ 是一族连续道路，则定义极小极大宽度
$ "Width"(phi,cal(P)) = inf_(gamma in cal(P)) "Tau"(phi,gamma) . $
连接 $x_0,x_1$ 的道路族记为 $cal(P)_(x_0,x_1)$，相应的下确界称为山口值 $ "MP"(phi,x_0,x_1) $。

#definition[扫出宽度与山口值][
以上 $ "Tau" $、$ "Width" $ 与 $ "MP" $ 分别称为扫出上确界、极小极大宽度与山口值。
]

#theorem[极小极大与山口定理][
设 $cal(P)$ 非空。若每条 $gamma in cal(P)$ 都与 $S subset X$ 相交，$phi circle.small gamma$ 有上界，且 $S$ 上 $phi >= alpha$，则 $alpha <= "Width"(phi,cal(P))$。若 $0 <= r <= norm(x_1-x_0)$，且当 $norm(x-x_0)=r$ 时 $phi(x)>=alpha$，则 $alpha <= "MP"(phi,x_0,x_1)$。进一步，当 $X$ 为完备实内积空间、$phi$ 为 $C^1$、$0<r<norm(x_1-x_0)$、$max(phi(x_0),phi(x_1))<alpha$、球面障碍成立且 $phi$ 在相应水平满足 Palais–Smale 条件时，该水平存在临界点。
]
#proof[
交集条件使每条道路的扫出上确界至少为 $alpha$，取下确界即得连接下界；球面障碍由连接球内点与球外点的道路必穿过球面得到。完备内积空间上的存在性由定量严格极小极大 $epsilon$-临界原理与 Palais–Smale 序列推出。
]

#theorem[抛物极值与演化公式][
设 $M$ 为紧致无边连通光滑流形。沿光滑 Ricci 流，标量曲率满足
$ partial_t R = Delta R + 2 norm("Ric")^2 - 2 r R / n , $
且对光滑函数 $F$ 有
$ dif/(dif t) integral F dif V = integral (partial_t F - F R) dif V , quad dif/(dif t) "Vol"(M,g(t)) = - integral R dif V . $
沿 Yamabe 流则有 $ partial_t R = (n-1) Delta R + R^2 $。非负扩散系数下的弱抛物比较原理成立。强极小值原理断言：若 $R(a)>=m>=0$，且某点 $x_0$ 满足 $R(a,x_0)>m$，则一切 $t>a$ 与 $x in M$ 都有 $R(t,x)>m$；Yamabe 流在 $n>=2$ 时同样成立。三维中，张量极大值原理保持 $ "Ric">=0 $，并在初始满足 $ "Ric"(a)<=gamma R(a)g(a) $、$gamma>=1/3$ 时保持该上界。
]
#proof[
最大值原理作用于演化方程：在极值点 $Delta u$ 的正性控制扩散项，时间导数给出单调性，低阶项按假设控制符号。三维张量情形在每点取对称二张量的最小 Rayleigh 商，把标量比较提升到张量比较，故非负性与上界在流下保持。
]

#theorem[短时存在与 Shi 估计][
任一紧致无边光滑黎曼流形上，Ricci 流存在短时光滑解。先求 Ricci–DeTurck 严格抛物方程的解，再沿 DeTurck 向量场生成的时间依赖微分同胚拉回即可。三维情形下，对每个 $m>=0$，沿光滑 Ricci 流在紧含于时间区间内的任意点，第 $m$ 阶协变导数曲率满足仅依赖初始 Ricci 上界、时间跨度与 $m$ 的普适 Bernstein–Shi 内估计；权重
$ A_(m j) = (m!)/(j! 2^(m-j)) $
用于构造加权检验函数。
]
#proof[
DeTurck 项通过李导数消去 Ricci 流的退化性，使方程成为严格抛物系统；其解经拉回得到 Ricci 流。Shi 估计对 $norm(nabla^j "Ric")^2$ 的演化方程作加权组合，用抛物极值原理控制低阶项并归纳得到统一常数。
]

称三维黎曼流形具有正 Ricci 曲率，若对每个 $x$ 与 $v != 0$ 有 $ "Ric"_x(v,v)>0 $；称其逐点严格四分之一夹逼，若每个切二维平面的截面曲率 $K>0$，且同点任意两个二维平面满足 $K_1<4K_2$。常曲率 $1$ 的球面被有限群自由作用所得的商称为光滑球面空间形式。

#theorem[Hamilton 球面定理][
设 $M$ 为紧致连通无边光滑三维流形。若 $M$ 具有正 Ricci 曲率，或逐点严格四分之一夹逼，则 $M$ 是光滑球面空间形式；因而具有 Thurston 球面几何、有限基本群与正标量曲率度规，单连通时微分同胚于 $S^3$。其基础是正曲率 Killing–Hopf 定理：常曲率 $1$ 的紧致连通流形是球面的黎曼覆盖商；三维正 Einstein 度规经尺度变换也归入常曲率情形。
]
#proof[
DeTurck 定理给出短时 Ricci 流；三维张量极大值原理依次保持正 Ricci 曲率与改进的四分之一夹逼，Shi 估计给出曲率及其导数的一致控制，使流可延伸至归一化极限。极限为常曲率正度规，由 Killing–Hopf 定理识别为球面的有限自由商。
]

设 $V$ 是欧氏空间 $E$ 中的 $k$ 维变分流形，$x_0 in E$。对径向截断 $eta$，定义平滑质量比
$ Theta_eta(V,k,x_0,r) = r^(-k) integral eta(norm(p-x_0)^2/r^2) dif V(p) , $
并令高斯 $k$ 面积泛函为
$ F^k_(x_0,sigma)(V) = (4 pi sigma)^(-k/2) integral exp(-norm(p-x_0)^2/(4 sigma)) dif V(p) . $

#theorem[Allard 单调性与高斯面积][
设 $V$ 在区域 $Omega$ 内驻定，$1<=k$。当 $eta$ 非增时，$r -> Theta_eta(V,k,x_0,r)$ 在 $0<r<"dist"(x_0,partial Omega)$ 上单调不增；故 $r -> 0^+$ 的 $k$ 维密度极限存在，下密度有限且在 $Omega$ 上上半连续。欧氏空间中不存在非平凡紧支驻定 $k$ 维变分流形。对 $k$ 维平面 $W$ 及 $sigma>0$，有
$ F^k_(x_0,sigma)(W)=1 quad <=> quad x_0 in W . $
自收缩子由高斯加权一阶变分方程刻画。
]
#proof[
对径向场 $X=eta(norm(x-x_0)^2/r^2)(x-x_0)$ 应用驻定性的一阶变分；切向散度公式将导数化为含 $eta'$ 的非正积分，从而得到单调性。单调有界量必有极限，上半连续性来自密度的定义。平面高斯泛函的等式由高斯积分直接计算，自收缩子刻画来自加权一阶变分。
]
