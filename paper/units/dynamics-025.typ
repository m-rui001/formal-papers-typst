== 非典范泊松结构、非完整约束与平面 N 体几何

在 $bb(R)^n$ 上以 $nabla$ 记坐标梯度。设 $J(x)$ 为随点变化的矩阵场，置

$ X_H(x)=J(x)nabla H(x), quad \{f,g\}_J(x)=(nabla f(x))^T J(x)nabla g(x). $

#definition[非典范泊松场][若 $J(x)^T=-J(x)$ 且上述括号在任意二阶连续可微函数上满足雅可比恒等式，则称 $J$ 为泊松算子场。若对所有 $H$ 有 $\{C,H\}_J=0$，则称 $C$ 为卡西米尔不变量。若 $op("div")(I v)=0$，则称 $I$ 为向量场 $v$ 的不变测度密度；乘积法则把它化为 $(nabla I)^T v+I op("div")v=0$。]

#theorem[三维叉积型泊松场][设 $w$ 可微，令 $J_w(x)u=w(x) times u$。对二阶连续可微的 $f,g,h$，$J_w$ 的雅可比化子等于螺旋度 $w^T op("curl")w$ 与 $nabla f,nabla g,nabla h$ 的标量三重积之负积。因此 $J_w$ 满足雅可比恒等式当且仅当

$ w(x)^T op("curl") w(x)=0 $

处处成立；此时 $J_w$ 为泊松算子场，哈密顿向量场为 $w times nabla H$。径向场 $w(x)=x$ 给出刚体欧拉拓扑，卡西米尔不变量为 $1/2 norm(x)^2$；场 $w(x)=(-x_1,x_0,1)$ 的螺旋度恒为 $2$，故不满足雅可比恒等式。]
#proof[关键是把括号展开为混合二阶偏导。由克莱罗–施瓦茨对称性，各项消去后只剩螺旋度与梯度三重积的乘积，故其消失正等价于雅可比恒等式。叉积的反对称性同时给出能量守恒。]

坐标泊松映射由可微映射 $phi$ 保持括号来定义，等价于同余条件

$ D phi(x) J_1(x) D phi(x)^T=J_2(phi(x)). $

该条件对复合与可逆映射稳定；满射时泊松性与卡西米尔不变量均可下降，沿哈密顿流积分曲线则得到卡西米尔不变量与能量的守恒。

#definition[非完整约束与换位变分][设约束 $g_nu(q,v,t)=0$ 的个数为 $kappa$，记

$ B_(nu i)=frac(partial g_nu, partial v_i), quad D_i F=frac(d, d t)frac(partial F, partial v_i)-frac(partial F, partial q_i). $

若 $op("rank")B=kappa$ 则称约束正则。切塔耶夫虚位移由 $sum_i B_(nu i) delta q_i=0$ 刻画；基本换位恒等式把总变分、切塔耶夫变分、换位缺陷 $delta dot(q)_i-frac(d, d t)delta q_i$ 与 $D_i$ 联系起来。线性约束满足 $D_j g=sum_k(partial_(q_k)a_j-partial_(q_j)a_k)dot(q)_k$，恰当约束 $dot(f)$ 满足 $D_i dot(f)=0$；若 $phi g=dot(f)$，则 $phi$ 为积分因子。]

#theorem[非完整变分原理][沿运动 $q$，达朗贝尔–拉格朗日原理要求对一切切塔耶夫虚位移有 $sum_i D_i L\,delta q_i=0$，它等价于存在乘子使

$ D_i L=sum_nu mu_nu frac(partial g_nu, partial v_i). $

正则时乘子唯一。以哈密顿–苏斯洛夫被积函数替代通常作用量变分，可得同一乘子方程；修正的瓦科诺米克方程再引入换位矩阵 $W$，当 $W=0$ 时退化为标准哈密顿–苏斯洛夫方程。]

#theorem[N 体几何与守恒律][设总质量 $M != 0$，质心 $c=M^(-1)sum_k m_k q_k$。则拉格朗日成对惯性矩恒等式为

$ M sum_k m_k norm(q_k-c)^2=sum_(i<j)m_i m_j norm(q_i-q_j)^2. $

质心化位置张成的维数若为 $N-2$，无碰撞构型称为 Dziobek 构型；平面四体时，Dziobek 构型恰为无碰撞非共线构型，而 Dziobek 中心构型恰为非共线中心构型。严格凸等价于凸独立，平面四体严格凸当且仅当可重标为顺序凸四边形。Chenciner 共圆猜想在 $N=3$ 时无条件成立；正多边形给出等质量共圆构型。沿牛顿 $N$ 体解，总动量、机械能及任意交错双线性角动量守恒，并有维里恒等式。在平面中，面积形式 $omega(z,w)=op("Re")z op("Im")w-op("Im")z op("Re")w$ 给出共线判据与复角动量守恒。]

若四体中某一顶点位于其余三点所张三角形的内部，则称为凹四体构型；这一情形用于讨论相应的对称性定理。
