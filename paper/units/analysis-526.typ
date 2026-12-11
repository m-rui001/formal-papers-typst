== 周期解的稳定性与延拓

设 $c>0$，$1<=k<=infinity$。记 $K(q)$ 为区间长度不超过 $2pi$ 时的一维最佳 Nagy–Talenti 常数：$q=infinity$ 时 $K(q)=frac(2,pi)$，$q<1$ 时 $K(q)=0$，$1<=q<infinity$ 时由伽马函数显式给出。

#definition[阻尼 Torres 稳定性集合][设 $m$ 为 $2pi$-周期函数。若 $m$ 在 $(0,2pi)$ 上几乎处处非负且在某个正测度集上严格为正，$m in L^k(0,2pi)$，并且 $norm(m)_(L^k(0,2pi)) < sigma(k,c)$，则称 $m in Omega_(k,c)$。阈值 $sigma(k,c)$ 在 $k=infinity$ 时等于 $frac(1+c^2,4)$，在 $k<=1$ 时等于 $max(frac(2,pi), c)$，其余情形为 $K(frac(2k,k-1))$。]

#theorem[Nagy–Talenti 不等式][设 $a<b$，$b-a<=2pi$，$1<=r<infinity$，$v$ 在 $[a,b]$ 上为 $C^1$ 且 $v(a)=v(b)=0$，则
$ K(r) (integral_a^b abs(v(t))^r dif t)^(2/r) <= integral_a^b abs(v'(t))^2 dif t. $]

取 $r=2$ 即得 Wirtinger 不等式 $frac(1,4) integral_a^b v^2 dif t <= integral_a^b (v')^2 dif t$；$r=infinity$ 时为逐点估计 $v(t)^2 <= frac(pi,2) integral_a^b (v')^2 dif t$，带阻尼的变体为 $c v(t)^2 <= integral_a^b ((v')^2 + frac(c^2,4) v^2) dif t$。若 $f in Omega_(k,c)$，而 $b$ 为连续 $2pi$-周期函数且几乎处处 $b<=f$，则存在连续严格正的 $2pi$-周期函数，在 $(0,2pi)$ 上几乎处处介于 $b$ 与 $f$ 之间。

#theorem[阻尼 Hill 方程的不共轭性与反极大值原理][设 $m in Omega_(k,c)$ 连续且处处严格为正，$q<=m$ 为连续 $2pi$-周期函数。则相应的阻尼 Dirichlet 二次型在任何长度不超过 $2pi$ 的区间上严格为正，方程 $u''+c u'+q u=0$ 在这样的区间上不共轭，其周期 $2pi$ 单值矩阵 $M$ 满足
$ abs(op("det") M)<1, quad 1+op("tr")M+op("det")M>0, quad 1-op("tr")M+op("det")M>0. $
此外，对任意连续 $2pi$-周期函数 $h$，方程 $u''+c u'+m u=h$ 有唯一的 $2pi$-周期解；当 $h$ 几乎处处非负且在正测度集上严格为正时，该解处处严格为正。]

#proof[把阻尼项作标准平移后，Dirichlet 二次型落入一维最佳 Sobolev 不等式的适用范围，严格正性随即给出不共轭性；单值矩阵的特征值条件由 $2 times 2$ 矩阵的 Schur–Cohn 判据读出。伴随方程的周期 Green 核处处严格为正，故反极大值原理成立。]

#theorem[平面 Schur–Cohn 二分][设 $M$ 为二阶实矩阵。若 $abs(op("det")M)<1$ 且 $abs(op("tr")M)<1+op("det")M$，则存在对称正定矩阵 $P$ 与 $theta in (0,1)$，使 $M$ 关于范数 $norm(v)_P=sqrt(lr(chevron.l v, P v chevron.r))$ 为严格压缩；若 $1+op("tr")M+op("det")M<0$ 或 $1-op("tr")M+op("det")M<0$，则 $M$ 有模大于 $1$ 的实特征值。]

记 $tau=op("tr")M$，$Delta=op("det")M$。显式矩阵 $tilde(P)=(1+Delta-tau^2(1-Delta))I+(1+Delta)M^T M-tau Delta(M^T+M)$ 满足离散 Lyapunov 恒等式 $tilde(P)-M^T tilde(P) M=(1-Delta)((1+Delta)^2-tau^2)I$，并在上述三角形内部对称正定。对赋范空间上的非自治方程 $x'(t)=f(t,x(t))$，可在 $[t_0,infinity)$ 上定义轨道稳定与局部渐近稳定；二者在线性同胚的共轭与时间平移下不变，并在自治情形下化为常值平衡点的通常定义。

#theorem[平面 Poincaré 轨道稳定性][设 $f(t,x)$ 关于 $t$ 以 $T$ 为周期并关于 $(t,x)$ 为 $C^1$，$x^*$ 为 $T$-周期解，其变分单值矩阵 $M$ 满足 $abs(op("det")M)<1$ 与 $abs(op("tr")M)<1+op("det")M$。则 $x^*$ 轨道渐近稳定；若 $1+op("tr")M+op("det")M<0$ 或 $1-op("tr")M+op("det")M<0$，则 $x^*$ 不稳定。]

#proof[在周期轨道附近作管状截断延拓，使流映射的整体导数等于变分单值矩阵；Schur–Cohn 二分给出 Poincaré 映射在适当范数下的压缩性或沿特征方向的增长，再由标准的轨道稳定性判据得出结论。]

实解析情形下，若 $op("det")(M_0-I)!=0$，隐函数定理给出从 $T$-周期解出发的实解析周期延拓分支，且 Schur–Cohn 稳定性沿该分支保持。旋转生成元 $lambda J$ 的周期 $2pi$ 单值矩阵为转角 $2pi lambda$ 的旋转矩阵，故非共振条件等价于 $lambda$ 不为整数。由此可得阻尼 Duffing 方程在边界条件与单侧斜率条件下的极小、极大周期解及其渐近稳定性，以及非自治扰动平面 Lyapunov 系统在 $2lambda$ 不为整数时的局部唯一解析周期分支和分支上的稳定性。对可公度周期快振荡扰动，近恒等变换 $z=y+u_k(t,y)$ 的校正项及其导数均有 $O(1/k)$ 的一致界，平均化后的周期解保持轨道渐近稳定。

#example[锐性见证][无阻尼方程 $u''+frac(1,4)u=0$ 的解 $u(t)=sin(t/2)$ 在相距 $2pi$ 的两点处为零，说明长度 $2pi$ 的界不可放宽。若快振荡频率与周期不可公度，例如 $omega_0=sqrt(2)$、$T=2pi$，则系统 $x'=(-x_1+cos(k sqrt(2) t), -x_2)$ 对任何 $k>=1$ 都没有 $2pi$-周期解。]
