== 复流形上的度量、曲率与双曲性

设 $M$ 为复流形，$J$ 为其复结构。Hermitian 向量丛上的 Chern 联络至多唯一，其曲率为斜 Hermitian 的纯 $(1,1)$-型；Bott–Chern 非负的曲率矩阵蕴含 Griffiths 半正性。

#definition[Kähler 形式与势函数][
设 $sigma$ 为光滑实 $2$-形式。若 $sigma(J u,J v)=sigma(u,v)$ 且 $g_sigma(u,v)=sigma(u,J v)$ 正定，则称 $sigma$ 为 Hermitian 形式；若还满足 $upright("d") sigma=0$，则称 Kähler 形式。对光滑实函数 $phi.alt$，置 $sigma_phi.alt=sigma+D phi.alt$，其中 $D$ 是实 $upright("d") upright("d")^c$ 算子；使 $sigma_phi.alt$ 驯服 $J$ 的 $phi.alt$ 全体构成 $sigma$ 的 Kähler 势空间。
]

#theorem[Kähler 几何与 Monge–Ampère 体积][
实 $(1,1)$-形式恰为复化后呈 $(1,1)$ 型的形式。Kähler 与 Hermitian 条件对正倍数、凸组合及双全纯拉回封闭，$D phi.alt$ 保持闭性与 $J$-不变性。若 $sigma$ 为 Kähler 形式，则 $sigma_phi.alt$ 为 Kähler 当且仅当 $phi.alt$ 属于其势空间，且势空间凸。紧致复流形上，对复维数 $n >= 1$ 有
$ integral_M sigma_phi^n = integral_M sigma^n , $
故 Kähler 形式的 Monge–Ampère 总体积为正，并可用唯一常数平移使势函数零均值。
]

半正 $(1,1)$-形式给出逐点序；紧致时任一 Hermitian 形式都在正倍数意义下支配任一实 $(1,1)$-形式。Gauduchon 形式由 $upright("d") upright("d")^c sigma^(n-1)=0$ 刻画，Kähler 形式必为 Gauduchon，复曲线上的 Hermitian 形式亦然。全纯自同构中，实微分同胚为全纯自同构当且仅当它与 $J$ 伪全纯；恒等分支是闭正规子群，连通拓扑群的连续同态唯一穿过它。二维流形上，定向与黎曼度量通过逐点旋转 $pi/2$ 确定殆复结构，任意两个相容度量均光滑共形等价，故全纯性等于保定向的共形性。

#definition[Norden 度量与特殊类][
设 $J$ 为实向量空间 $V$ 上的殆复结构。对称非退化双线性型 $g$ 若满足 $g(J u,J v)=-g(u,v)$，称为 Norden 度量；其伴随度量为 $tilde(g)(u,v)=g(u,J v)$。置 $F(x,y,z)=g((nabla_x J)y,z)$，并以 Lee 形式与 $F$ 刻画 Ganchev–Borisov 类 $cal(W)_0,cal(W)_1,cal(W)_2,cal(W)_3$ 及共形 Kähler 类 $cal(W)_1^0$。
]

在 Norden 空间中，$g$ 与 $tilde(g)$ 线性无关且均为中性签名；$cal(W)_1$ 的 Nijenhuis 张量为零，$cal(W)_2$ 由 Nijenhuis 张量与 Lee 形式同时为零刻画；共形变换 $bar(g)=e^(2u)g$ 保持 $cal(W)_1$，当 $u$ 多调和时保持 $cal(W)_1^0$。Kulkarni–Nomizu 块构造 Weyl 与 Bochner 张量；四维实李代数上非退化 Nijenhuis 挠率给出二维挠率子模与到符号唯一的区分向量。

#definition[Kobayashi–Carathéodory 度量][
记 $bb(D)$ 为单位圆盘。以 $bb(D)$ 到 $M$ 的全纯圆盘链连接 $z,w$，将各段 Poincaré 距离相加并取下确界，得 Kobayashi 伪距离 $k_M$；只取单个圆盘得 Lempert 函数 $l_M$。以 $M$ 到 $bb(D)$ 的全纯映射的 Poincaré 距离取上确界，得 Carathéodory 伪距离 $c_M$。以圆盘在一点的速度定义 Kobayashi–Royden 伪度量 $kappa_M$ 与 Carathéodory–Reiffen 伪度量 $gamma_M$，并置指标域
$ I_M(p)=lr(\{ X in T_p M | kappa_M(p; X)<1 \}) . $
]

#theorem[双曲性与 Lempert 流形][
Kobayashi、Lempert 与 Carathéodory 距离在全纯映射下不增，在双全纯映射下不变，且 $gamma_M <= kappa_M$。若 $k_M$ 分离不同点，称 $M$ 为 Kobayashi 双曲，此时不存在非平凡整曲线；该性质双全纯不变。若全纯圆盘序列要么紧致发散、要么有紧致收敛子列，则称 $M$ 为 taut 流形；在 taut 流形上极值全纯圆盘达到 $kappa_M$。若 taut 流形满足 $l_M=k_M=c_M$ 且 $kappa_M=gamma_M$，则称其为 Lempert 流形；此时指标域为开的平衡有界集，其 Minkowski 规范等于 $kappa_M$，闭包与边界分别由 $kappa_M <= 1$ 与 $kappa_M=1$ 给出。单位圆盘与双圆盘均为 Lempert 流形，圆盘上各距离等于 Poincaré 距离，双圆盘上由坐标 Poincaré 距离的上确界给出；圆盘上任意 Kobayashi 距离等距必为全纯或反全纯自同构，验证了 Gaussier–Seshadri 猜想的对象版本。
]

#theorem[复射影空间][
在 $bb(C)P^d$ 上，Fubini–Study 形式 $omega_("FS")$ 是 Kähler 形式，归一化使常全纯截曲率 $H=2$；酉群 $"U"(d+1)$ 在其上传递且保持度量，Ricci 张量满足 $"Ric"=(d+1)g$，标量曲率为 $2d(d+1)$。令 $g_1=2g_("FS")$，取单位向量 $u,v$ 并记 $h=chevron.l u, v chevron.r$，则
$ "dist"([u], [v]) = 2 op("arccos") abs(h) . $
闭测地线 $gamma(t)=[op("cos")(t/2)u+op("sin")(t/2)v]$ 的周期为 $2 pi$，直径为 $pi$。切空间的 Hermitian 内积、实角、全纯角与相位角满足 Shirokov 余弦律 $op("cos") alpha=op("cos") theta op("cos") psi$；割迹上的平行移动受该内积控制，实射影平面中闭测地线的和乐为 $-1$。全纯映射像的射影线性张成在连通开集上不变；当张成维数充分大时，满足维数下界的超平面截面方向构成稠密开集。
]

特别地，Hermitian Rayleigh 商 $f_A$ 满足 $Delta f_A=-2(d+1)f_A+2 op("tr")(A)$；迹为零时给出零均值特征函数。
