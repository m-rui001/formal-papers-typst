== 欧氏空间中的管状几何、直纹曲面与极值构形

#definition[程函函数与管状回缩][
设 $V$ 为有限维实内积空间，$phi: V -> bb(R)$。对 $h in bb(R)$ 与 $R>0$，记水平集与开管
$ Gamma_h = lr(\{ x in V | phi(x)=h \}), quad U_R = lr(\{ x in V | abs(phi(x))<R \}). $
若 $phi$ 在开集上可微且处处满足 $norm(nabla phi(x))=1$，则称它为程函函数。此时定义最近点回缩、水平收缩与平移：
$ P_phi(x)=x-phi(x) nabla phi(x), quad R_(phi,h)(x)=x-h nabla phi(x), quad S_(phi,h)(y)=y+h nabla phi(y). $
]

#theorem[法射线恒常性与平行水平集][
设 $phi$ 在开集 $U$ 上二次连续可微且为程函函数。则任意完全位于 $U$ 内的法射线 $gamma(t)=y+t nabla phi(y)$ 上，$nabla phi$ 恒定，且 $phi(y+t nabla phi(y))=phi(y)+t$。若 $phi$ 在 $U_R$ 上连续并保持上述正则性，则对 $abs(h)<R$，$R_(phi,h)$ 与 $S_(phi,h)$ 互逆，故 $Gamma_h$ 同胚于 $Gamma_0$。又若 $abs(phi(x)) <= norm(x-y)$ 对所有 $y in Gamma_0$ 成立，则 $P_phi(x)$ 是 $Gamma_0$ 的最近点；当最近点唯一或管的半径不超过触及半径时，它就是最近点投影。
]
#proof[
对 $norm(nabla phi)^2=1$ 求导，得 $D(nabla phi)(x)(nabla phi(x))=0$，这迫使梯度沿法射线恒定，第二式随即由积分得到。两水平集映射的复合为恒等映射；最近点性质则比较 $x$ 到任意 $y in Gamma_0$ 的距离与到 $P_phi(x)$ 的距离即可。
]

当 $phi$ 为程函函数时，$P_phi=I-nabla phi times.o nabla phi$ 对称、幂等且迹为 $d-1$；由此可定义切向梯度、切向散度与曲面拉普拉斯算子。在二次连续可微的程函管中，最近点延拓在零水平集上保持切向导数，其欧氏散度与拉普拉斯分别等于原函数的切向散度与 Laplace–Beltrami 算子。球面的内蕴测地距离为
$ d_(S_r)(x,y)=r op("arccos")(frac(lr(chevron.l x, y chevron.r), norm(x) norm(y))), $
关于尺度齐次；在半径为 $r$ 的圆周上，它只依赖于夹角差，并在夹角差不超过 $pi$ 时等于弧长 $r abs(theta_1-theta_2)$。

#proposition[环面与平面曲线的管状模型][
设 $R>0$、$0<r<R$，令 $rho=sqrt(x_0^2+x_1^2)$，$s_R=sqrt((rho-R)^2+x_2^2)$，$phi_(R,r)=s_R-r$。在子焦域 $lr(\{ rho>0, s_R>0 \})$ 上，$phi_(R,r)$ 实解析，$nabla phi_(R,r)$ 是单位外法向，环向与极向单位切向量同它组成正交标架；主曲率为 $kappa_eta=1/s_R$ 与 $kappa_theta=(rho-R)/(rho s_R)$，相应的管雅可比分解为 $(1-phi_(R,r) kappa_theta)(1-phi_(R,r) kappa_eta)$。在环面 $phi_(R,r)=0$ 上，$kappa_eta=1/r$ 且 $kappa_theta<kappa_eta$。对平面正则闭曲线，在 $R abs(kappa)<1$ 的开管内有符号距离 $phi$，其梯度为外法向，且 Hessian 满足
$ H_phi T=frac(kappa, 1+h kappa)T, quad H_phi N=0. $
于是沿弧长定义的输运波 $u(x,t)=g(s(theta(x))-t)$ 在法向上恒定，并满足相应的平流方程。
]

三维特殊欧氏群 $"SE"(3,bb(R))$ 是 $"SO"(3,bb(R))$ 与 $bb(R)^3$ 的半直积，借助 $4 times 4$ 齐次矩阵得到忠实表示；六维螺旋向量 $(omega,v)$ 的伴随作用与余伴随作用保持虚功配对，并使 Klein 互易积保持不变。

平面中，中心方形在二面体群 $D_4$ 下不变，圆盘与方形的交面积有精确内点值 $pi r^2$ 及角点、边界附近的上下界。尺规构造以过两不同点的直线和圆心半径定圆为基本曲线：$k$ 步后所绘曲线数不超过 $k$，非退化直线至多交于一点，两圆至多交于两点；等边三角形的第三顶点可在两步内作出。

#theorem[直纹曲面的非正高斯曲率][
设 $c,d: bb(R)->bb(R)^3$ 为 $C^2$ 曲线，直纹面为
$ X(t,v)=(1-v)c(t)+v d(t). $
若法向量 $nu=X_t times X_v$ 非零，则高斯曲率满足
$ K(t,v)=-frac([c'(t),d'(t),d(t)-c(t)]^2, norm(nu(t,v))^4) <= 0. $
因此直纹曲面没有椭圆点；第二基本形式沿直母线方向的系数为零，其行列式非正。
]
#proof[
固定 $t$ 时 $X(t,v)$ 对 $v$ 是一次函数，故纯母线方向二阶导数为零；将 $X_t=(1-v)c'+v d'$ 与 $X_v=d-c$ 代入混合项，再用高斯方程，即得上述负平方公式。
]

设 $P$ 是实内积空间 $E$ 的有限点集。斯坦纳树是顶点集包含 $P$ 的有限树，其长为各边欧氏长度之和；使长度最小且无二度斯坦纳点的树称为最优树。若每个斯坦纳点度数为 $3$，且任一共顶点的两条边夹角至少 $2pi/3$，则称为候选最优树；斯坦纳点数为 $abs(P)-2$ 时称为满树。

#theorem[最优斯坦纳树的结构][
设 $abs(P)>=2$。任一最优斯坦纳树的全部顶点位于 $P$ 的凸包中，同一顶点处任意两条不同边夹角至少 $2pi/3$，故顶点度数至多为 $3$，每个斯坦纳点度数恰为 $3$；最优树至多有 $abs(P)-2$ 个斯坦纳点。满候选最优树的每个斯坦纳点都是全部终端的严格正凸组合，并落在凸包的本征内部。在非退化且每个斯坦纳点度数为 $3$ 的固定拓扑下，极小实现唯一；终端仿射无关时，这一实现存在且唯一。
]
#proof[
将树正交投影到凸包不会增加边长；对单个顶点的局部变分给出任意两条邻边的夹角至少为 $2pi/3$；其余上界由树的度数和得到。
]

#theorem[Huisken–Minkowski 不等式][
设 $Omega subset bb(R)^3$ 是紧致光滑边界且外极小化的区域，记 $P(Omega)$ 为其周长（即边界面积），$H$ 为边界平均曲率。则
$ sqrt(16 pi P(Omega)) <= integral_(partial Omega) H dif sigma. $
区域非空时等号成立当且仅当 $Omega$ 为闭球。对 $bb(R)^n$（$n>=3$）中的凸紧致光滑区域也有经典 Minkowski 不等式，等号仅由正半径闭球达到。
]

去掉外极小化条件后，同心球壳可使上述不等式失效；两个分离的单位球则给出严格不等式。
