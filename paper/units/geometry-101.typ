== 欧氏空间中的球面几何

设 $V$ 为实内积空间，记其单位球面为 $S(V)=lr(\{x in V | norm(x)=1\})$。

#definition[球帽与半球][
对 $a in V$ 与 $t in bb(R)$，球面 $S(V)$ 上以 $a$ 为方向的闭球帽、开球帽分别定义为
$ C(a,t)=lr(\{x in S(V) | t <= chevron.l x, a chevron.r\}), quad C^circle.small(a,t)=lr(\{x in S(V) | t < chevron.l x, a chevron.r\}). $
$t=0$ 时称 $C(a,0)$ 为闭半球；集合 $lr(\{x in S(V) | chevron.l x, a chevron.r=0\})$ 称为赤道。
]

对单位向量 $x,a$，极化恒等式给出
$ norm(x-a)^2=2(1-chevron.l x,a chevron.r). $
因此 $C(a,t)$ 恰是弦度量下的闭球，半径为 $sqrt(2(1-t))$；开球帽对应开球。相反的两个闭半球覆盖整个球面，其交恰为赤道，且赤道是闭半球在球面中的边界。类似地，任意正交单位对 $p,q$ 决定大圆 $theta mapsto cos theta p + sin theta q$，其上两点内积为 $cos(theta-phi)$，弦距为 $2 abs(sin((theta-phi)\/2))$。

#definition[球面距离与大子球面][
在半径 $R$ 的球面 $S_R(V)=lr(\{x in V | norm(x)=R\})$ 上，令
$ d_R(p,q)=R\,theta(p,q), $
其中 $theta(p,q)$ 是 $p,q$ 的无向中心角；此即内在弧长距离。若 $k in bb(N)$，称 $S subset S_R(V)$ 为一个大 $k$-子球面，如果存在 $V$ 的 $(k+1)$ 维线性子空间 $W$，使 $S=S_R(V) inter W$。
]

当 $R>0$ 时，$d_R$ 是度量；球面上的点集 $S_R(V) inter W$ 的张成恢复 $W$，故大 $k$-子球面与 $(k+1)$ 维线性子空间一一对应，线性等距把它们送到相应的大子球面，并给出其与模型球面 $S_R(bb(R)^(k+1))$ 的等距。任意非对跖 $x != -y$ 由唯一大圆匀速弧连接，这就是球面线性插值；其球面对数位于 $x$ 的切空间内，范数等于中心角。开半球在此插值下是测地凸的。在经纬或余纬坐标中，球面梯度、散度、旋度与 Laplace–Beltrami 算子由坐标偏导给出；球极投影则把球面 Laplace–Beltrami 算子与平面极坐标拉普拉斯按共形因子相联。

#definition[球面单形][
$V$ 中的 $n$ 顶点球面单形是一列互异的单位向量 $u_0, dots, u_(n-1)$。若这些向量线性无关，则称该单形非退化。两个 $n$ 顶点球面单形 $U=(u_i)$ 与 $V=(v_i)$ 互极，是指 $i != j$ 时 $chevron.l u_i, v_j chevron.r=0$，且对每个 $i$ 有 $chevron.l u_i,v_i chevron.r>0$。
]

称 $(t,alpha)$ 为单形的外接球，如果 $norm(t)=1$、$0<alpha<pi\/2$，且 $chevron.l u_i,t chevron.r=cos alpha$ 对所有顶点成立；内切球由位于顶点凸锥内的单位向量 $t$ 与角半径 $B$ 给出，使 $t$ 到各面的内在距离均为 $sin B$。当 $n>=2$ 时，$bb(R)^n$ 中每个非退化 $n$ 顶点球面单形都有唯一外接球与唯一内切球，并有唯一互极单形；取极两次恢复原单形。

#theorem[外接—内切对偶][
设 $U,V$ 是 $bb(R)^n$ 中互极的球面单形。则 $(t,B)$ 是 $V$ 的内切球，当且仅当 $(t,pi\/2-B)$ 是 $U$ 的外接球。特别地，若 $U$ 有外接球 $(O_u,beta)$、$V$ 有内切球 $(I_v,B)$，则 $O_u=I_v$ 且 $beta+B=pi\/2$。
]

球帽的分离与打包由中心内积控制。若角半径 $alpha in (pi\/4,pi\/2)$，两两内积不超过 $cos(2alpha)$ 的有限单位向量族，其基数至多 $1-1\/cos(2alpha)$；在钝角情形，这一界与维数无关。

#theorem[Rankin 钝角界][
设 $V$ 是 $d$ 维实内积空间。若有限族 $v_i in V without \{0\}$ 满足 $i != j$ 时 $chevron.l v_i,v_j chevron.r<=0$，则族中元素至多有 $2d$ 个；$bb(R)^d$ 中的 $2d$ 个带符号标准基向量 $plus.minus e_i$ 达到此上界。
]

在 $S^(n-1) subset bb(R)^n$ 上，任一子集都有基数不超过多项式因子乘 $rho^(-n)$ 的有限内部闭球覆盖；固定角半径时，高维覆盖数与贪婪极大球帽填充数由球帽测度的指数率支配。在圆周 $S^1$ 上，等距的 $m$ 个点覆盖半径为 $pi\/m$，并且这是最优值。

球面均匀概率测度 $sigma$ 下，闭球帽的测度等于相应维数减二的归一化球帽体积：在 $S^2$ 上为 $(1-t)\/2$，在圆周上按角半径 $delta$ 为 $delta\/pi$。球帽测度随维数按指数率 $1\/2 log(1-t^2)$ 衰减。

#theorem[随机超平面分离][
设 $mu$ 是有限维实内积空间上正交不变的概率测度，且 $mu\{0\}=0$。对任意非零 $u,v$，记其夹角为 $theta$。则
$ mu\{g | chevron.l g,u chevron.r chevron.l g,v chevron.r<0}=theta\/pi, $
而 $mu\{g | op("sign") chevron.l g,u chevron.r=op("sign") chevron.l g,v chevron.r\}=1-theta\/pi$。标准高斯测度与球面均匀测度都满足这些恒等式。
]
