== 光滑凸体的混合体积与球面曲率不等式

设 $E$ 为有限维实内积空间。对非空紧凸体 $K subset E$，其内支撑函数为
$ h_K(v) = max_(y in K) chevron.l y, v chevron.r . $
它正一次齐次且次可加，并由
$ K = lr(\{ y in E | forall v, chevron.l y, v chevron.r <= h_K(v) \}) $
恢复。若 $h_K$ 在 $E without \{0\}$ 上为 $C^2$，且其切向 Hessian $H_K(u)$ 在 $u^perp$ 上正定，则称 $K$ 为 $C^2_+$ 凸体。切向 Hessian 是普通 Hessian 在 $u^perp$ 上的限制；欧拉恒等式 $chevron.l nabla h_K(u), u chevron.r = h_K(u)$ 表明 Hessian 消去径向。此类凸体在欧氏空间的 Hausdorff 度量下稠密。

#definition[支撑函数与 $C^2_+$ 凸体][
对紧凸体 $K$，上述 $h_K$ 称为内支撑函数；正一次齐次、次可加且在去原点处 $C^2$、切向 Hessian 正定的凸体称为 $C^2_+$ 凸体。支撑函数及其切向 Hessian 决定了凸体的局部曲率结构。
]

对 $bb(R)^n$ 中的紧凸体 $K_1,dots,K_n$，混合体积 $V(K_1,dots,K_n)$ 是 $n$ 维体积在 Minkowski 和下的极化：
$ V(K_1,dots,K_n) = 1/(n!) sum_(I subset.eq \{1,dots,n\}) (-1)^(n-|I|) op("vol")(sum_(i in I) K_i), $
其中空和取 $\{0\}$。它关于各变量多线性、对称，并在各变量独立平移下不变。

#theorem[球面混合判别式公式][
设 $1 <= n$，$K_1,dots,K_n subset bb(R)^n$ 为 $C^2_+$ 凸体。记 $D(H_(K_2)(u),dots,H_(K_n)(u))$ 为 $(n-1)$ 个切向 Hessian 的混合判别式，$sigma$ 为单位球面测度，则
$ V(K_1,dots,K_n) = 1/n integral_(S^(n-1)) h_(K_1)(u) D(H_(K_2)(u),dots,H_(K_n)(u)) dif sigma(u). $
若除第一个因子外其余为 $C^2_+$ 凸体，则第一个因子可为任意凸体而公式仍成立；由对称性，非光滑槽位可置于任一位置。
]

#proof[
关键想法是把体积的极化展开与支撑函数的二次微分恒等式结合，再在球面上分部积分。对全为 $C^2_+$ 的情形，逐项积分即得所述混合判别式；对含非光滑因子的情形，先用 $C^2_+$ 凸体的 Hausdorff 稠密性和混合体积的联合连续性取极限，再固定非光滑槽位的支撑函数。球面调和函数的正一次齐次延拓给出该公式的一个特征值特例：混合判别式的迹化为相应的特征值乘以函数值。
]

#definition[混合表面积测度][
对 $bb(R)^(n+1)$ 中的 $n$ 元组 $K_0,dots,K_(n-1)$，存在唯一有限 Borel 测度 $S(K_0,dots,K_(n-1); u)$ 于单位球面 $S^n$，使得对每个凸体 $L$，
$ V(L,K_0,dots,K_(n-1)) = 1/(n+1) integral_(S^n) h_L(u) dif S(K_0,dots,K_(n-1); u). $
此测度关于 $n$ 个变量对称、在独立平移下不变、与正交变换等变，并对每个槽位正齐次且可加。其唯一性由支撑函数差在球面连续函数空间中的一致稠密性推出。
]

#theorem[多面体的原子表示][
若 $M_0,dots,M_(n-1)$ 为多面体，则 $S(M_0,dots,M_(n-1))$ 是有限原子测度。事实上存在有限单位向量集 $U$，使
$ S(M_0,dots,M_(n-1)) = sum_(u in U) V_n(F_u(M_0),dots,F_u(M_(n-1))) delta_u, $
其中 $F_u(M_i)$ 是 $M_i$ 在方向 $u$ 的支撑面，$V_n$ 为 $n$ 维混合体积。其拓扑支撑恰为这些支撑面混合体积严格为正的单位方向。
]

#proof[
多面体的支撑函数是有限个线性函数的最大值，球面被相应的法锥区域分割。逐块积分即得原子表示；单点质量正好等于该方向各支撑面的 $n$ 维混合体积，故拓扑支撑由混合体积的正性刻画。
]

最后给出加权曲率 Poincaré 不等式。设 $1 <= d$、$1 <= k <= d$，$K subset bb(R)^(d+1)$ 为含原点于内部的 $C^2_+$ 凸体。记 $sigma_k$ 为第 $k$ 个曲率测度密度，记 $S_k(A[h_K])$ 为曲率矩阵 $A[h_K] = nabla^2_(S^d) h_K + h_K I$ 的 Newton 张量。

#theorem[加权曲率 Poincaré 不等式][
对任意 $C^2$ 函数 $f:S^d-> bb(R)$，测度 $h_K sigma_k dif sigma$ 下的加权方差由 $S_k(A[h_K])$ 加权的梯度能量控制；当 $f$ 的加权均值为零时得到尖锐的零均值形式。等号成立当且仅当存在 $v in bb(R)^(d+1)$，使
$ f(u) = (chevron.l u, v chevron.r)/(h_K(u)) $
对所有 $u in S^d$ 成立。特别取 $K$ 为单位球、$k=d$，得到球面 Poincaré 不等式
$ d integral_(S^d) f^2 dif sigma <= integral_(S^d) norm(nabla_(S^d) f)^2 dif sigma $
（零球面均值情形），其等号当且仅当 $f(u)=chevron.l u, v chevron.r$；对一般函数则在右端加入常数平移。
]

#proof[
关键是在球面上对 $f^2 h_K$ 作两次分部积分，并用平方支撑的 Newton 张量恒等式消去三阶导数。所得二次型由 $C^2_+$ 条件正定，从而给出不等式；其核由切向梯度恰好等于某个线性函数与 $h_K$ 的商刻画，因而得到所述等号条件。将 $K$ 取为单位球并令 $k=d$，即退化为球面情形。
]
