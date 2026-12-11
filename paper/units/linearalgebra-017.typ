== 秩支撑、Kalman 分解与 Leonard 对

设 $R$ 为交换环，$A=(a_(i j))$ 为有限矩阵。其非零列支撑为
$ cal(S)(A)=lr(\{ j | exists i, a_(i j) != 0 \}) $
在域上，$op("rank")(A) <= abs(cal(S)(A))$，且满列秩矩阵的每一列均非零。每个矩阵都有秩为 $r=op("rank")(A)$ 的精确分解 $A=V W$，其中 $V$ 列满秩、$W$ 行满秩。若同行数的 $G_1,G_2$ 满足 $op("rank")(G_1)<op("rank")(G_2)$，则存在非零行向量 $w$，使 $w G_1=0$ 而 $w G_2 != 0$。

对 $m$ 维状态，设 $A,M$ 为 $m$ 阶方阵，$B$ 为 $m times k$ 矩阵，$G$ 为 $n times m$ 矩阵。定义
$ cal(C)(A,B)=mat(delim: "[", B, A B, dots.h, A^(m-1) B), quad cal(O)(M,G)=mat(delim: "[", G; G M; dots.v; G M^(m-1)) $
可控子空间是 $cal(C)(A,B)$ 的列空间，可观测子空间是 $cal(O)(M,G)$ 的行空间，不可观测子空间则是 $op("ker") cal(O)(M,G)$。在交换环上，前两者分别与无限时域的可达子模和不可观测子模一致。在域上，
$ op("dim")_K op("ker") cal(O)(M,G)+op("rank") cal(O)(M,G)=m $
故满可观测性等价于 $cal(O)(M,G)$ 的单射性；可控秩至多为 $m$，取等当且仅当可达子空间为整个状态空间。

#theorem[Kalman 可观测规范分解][设 $K$ 为域，令 $r=op("rank") cal(O)(M,G)$。则存在可逆矩阵 $P$，使
$ P M P^(-1)=mat(delim: "(", M_(11), 0; M_(21), M_(22)), quad G P^(-1)=mat(delim: "(", 0, G_2) $
其中第一块维数为 $m-r$，第二块维数为 $r$，且 $(M_(22),G_2)$ 是可观测商系统。等价地，该分解给出到可观测商空间的满行秩投影。]

#proof[不可观测子空间在 $M$ 下不变。取其一组基并扩充为状态空间基，不变性给出右上零块，而 $G$ 在该子空间上为零。秩—零化度定理确定两块维数，右下块与 $G_2$ 因而给出可观测商系统。]

以下设 $K$ 为任意域，$V$ 为 $d+1$ 维空间。称方阵不可约三对角，是指它为三对角矩阵且上下次对角元均非零。有序基 $b$ 称为 $(A,A^*)$ 的 Leonard 基，若 $A$ 在 $b$ 下为对角矩阵而 $A^*$ 不可约三对角；若另有基使 $A^*$ 对角而 $A$ 不可约三对角，则称 $(A,A^*)$ 为 Leonard 对。任一 Leonard 对的两个分量均为单谱，即特征多项式在 $K$ 上分裂且无重根。相应本原幂等元为
$ E_i=product_(j != i) frac(A-theta_j I, theta_i-theta_j) $
本原幂等元的一个排序由非零、两两正交、秩一且总和为恒等算子的 $E_i$ 组成，并满足 $A=sum_i theta_i E_i$，其中特征值序列单射。若还有
$ E_i A^* E_j=0 quad (abs(i-j)>1), quad E_i A^* E_j != 0 quad (abs(i-j)=1) $
则称其为标准排序；$A$ 与 $A^*$ 的两族标准排序共同组成 Leonard 系统。每个 Leonard 对均可扩充为这样的系统；标准排序除指标反转外唯一，故固定 Leonard 对至多关联四种系统。系统同构是指代数同构同时匹配两个算子及两族幂等元。

对标量 $beta,gamma,rho$，令
$ P_(beta,gamma,rho)(x,y)=x^2-beta x y+y^2-gamma(x+y)-rho $
并定义
$ U_(beta,gamma,rho)(X,Y)=X^2Y-beta X Y X+Y X^2-gamma(X Y+Y X)-rho Y. $
关系 $lr([A,U_(beta,gamma,rho)(A,A^*)])=0$ 及其交换 $A,A^*$ 后的关系称为配对三对角交换关系。若进一步有 $U_(beta,gamma,rho)(A,A^*)=gamma^* A^2+omega A+eta I$，并对交换后的算子作同样要求，则得到配对 Askey–Wilson 关系。

#theorem[三对角交换关系的存在唯一性][每个 Leonard 对都存在标量组 $(beta,gamma,gamma^*,rho,rho^*)$，使
$ lr([A,U_(beta,gamma,rho)(A,A^*)])=0, quad lr([A^*,U_(beta,gamma^*,rho^*)(A^*,A)])=0. $
若 $op("dim")_K V >= 4$，该标量组唯一。在关联 Leonard 系统中，这等价于对每个 $1<=i<=d$ 都有
$ P_(beta,gamma,rho)(theta_(i-1),theta_i)=0, quad P_(beta,gamma^*,rho^*)(theta_(i-1)^*,theta_i^*)=0. $]

#proof[本原幂等元夹心恒等式给出 $E_i U E_j=P_(beta,gamma,rho)(theta_i,theta_j)E_i A^*E_j$。三对角三元积的消失与相邻非零性将交换关系化为上述相邻特征值方程；标量递推给出存在性，而维数至少为四时，足够的相邻方程唯一确定全部系数。]

二维空间中确有不同标量组满足关系，故维数界是尖锐的。

给定 Leonard 系统及非零向量 $v_0 in E_0^*V$，令
$ tau_k(X)=product_(j<k)(X-theta_j). $
向量 $tau_k(A)v_0$ 构成一组分裂基。在该基下，$A$ 是对角元为 $theta_i$、下次对角元全为 $1$ 的下双对角矩阵，$A^*$ 是对角元为 $theta_i^*$ 的上双对角矩阵，其非零上对角元给出唯一的第一分裂序列 $phi$；将第二族指标反转所得系统的第一分裂序列记为 $phi$。于是得到参数阵列
$ cal(P)(Phi)=lr((theta;theta^*;phi;phi)). $
由迹定义的交数 $a_i=op("tr")(A E_i^*)$ 及非对角乘积的闭式给出 Terwilliger 的五项相容条件；满足这些条件的参数阵列称为可容许的。

#theorem[参数阵列分类][每个 Leonard 系统的参数阵列均可容许。反之，每个直径为 $d$ 的可容许参数阵列都能在 $K^(d+1)$ 上实现为一个显式 Leonard 系统。两个 Leonard 系统同构，当且仅当它们的参数阵列相同。]

#proof[在分裂基下将双对角表示代入标准排序条件，并使用交数与分裂多项式恒等式，即得可容许性。反向构造使用上升、下降分裂多项式之间的过渡矩阵；其上双对角 intertwining 恒等式保证所得算子满足两族标准排序条件。分裂序列的唯一性最终给出同构分类。]

当 $d>=3$ 时，参数阵列还确定基本不变量
$ beta=frac(theta_0-theta_3,theta_1-theta_2)-1, quad gamma=theta_0-beta theta_1+theta_2, $
$ rho=theta_0^2-beta theta_0 theta_1+theta_1^2-gamma(theta_0+theta_1), quad kappa=gamma^2+(2-beta)rho. $
它们满足
$ kappa=(theta_(i-1)-theta_(i+1))^2+(beta+2)(theta_i-theta_(i-1))(theta_i-theta_(i+1)). $
同一 Leonard 对所关联的各系统具有相同的 $beta$ 与 $kappa$。
