== 遍历熵的尺度刻画与确定性局部极限定理

设 $(X,mu,T)$ 为保测概率系统。有限可测划分 $P$ 的前 $n$ 步动力学加细记作 $P_T^((n))$。
#definition[熵与尺度][置 $P_T^((n))$ 为 $P,T^(-1)P,dots,T^(-(n-1))P$ 的公共加细，并定义
$ H_mu(P)=sum_(A in P)-mu(A) ln mu(A), quad h_mu(T,P)=inf_(n>=1) 1/n H_mu(P_T^((n))), quad h_mu(T)=sup_P h_mu(T,P). $
这里 $h_mu(T) in [0,infinity]$ 即 Kolmogorov–Sinai 熵，条件熵为 $H_mu(P|Q)=H_mu(P,Q)-H_mu(Q)$。对可数可测划分，以有限截断的熵与动力学熵的上确界定义相应量；划分信息函数为 $I_mu(P)(x)=-ln mu(P(x))$。另一方面，令 $B_n(x,epsilon)$ 为满足 $d(T^j x,T^j y)<epsilon$（$0<=j<n$）的 Bowen 球，分别在 $epsilon -> 0$ 时对 $-ln mu(B_n(x,epsilon))\/n$ 取下极限、上极限再取上确界、下确界，得局部下熵与上熵。以半径 $epsilon$ 的 Bowen 球覆盖测度大于 $1-delta$ 的集合所需的最少中心数记作 $N_mu^delta(n,epsilon)$，其指数增长上极限给出 Katok 上尺度熵；开覆盖版本以动力学覆盖的有限子覆盖定义。]

#theorem[Shannon–McMillan–Breiman定理][若 $T$ 遍历，$P$ 为有限可测划分，则
$ lim_(n->infinity) 1/n I_mu(P_T^((n)))(x)=h_mu(T,P) $
对几乎处处 $x$ 成立，并在 $L^1(mu)$ 中成立。结论对有限 Shannon 熵的可数划分、有限权重的加权加细以及非遍历系统的条件信息极限同样成立；非遍历情形的极限等于关于不变 $sigma$ 代数的条件期望。]

特别地，Kolmogorov–Sinai 熵对可测共轭不变，满足 Abramov 幂律 $h_mu(T^k)=k h_mu(T)$；单边可测生成元的动力学熵等于系统熵，而单边伯努利移位的熵等于一个坐标的 Shannon 熵。熵在不变测度凸组合下为仿射，狄拉克测度的熵为零；可数划分的有限熵版本需用信息函数的最大函数估计控制尾部。

#theorem[局部熵与覆盖熵公式][在紧致度量 Borel 空间上，对连续遍历系统，Brin–Katok 局部下熵与上熵在 $mu$ 几乎处处相等并等于 $h_mu(T)$；非遍历时两者的积分分别给出熵的下界与上界，且点态几乎处处相等。Katok 尺度覆盖熵在 $epsilon -> 0^+$ 时趋于 $h_mu(T)$。对遍历可逆系统，Shapira 公式把开覆盖的指数下增长率识别为 Kolmogorov–Sinai 熵；非可逆情形由 Romagnoli 上覆盖熵及自然扩张上的同值公式处理。紧阿贝尔超度量群上的连续满同态则使测度熵、Bowen–Dinaburg 拓扑熵和 Bowen 球 Haar 测度衰减率三者一致。]

同一尺度语言还给出上度量平均维数的变分原理：对同胚成立 Gutman–Śpiewak 型公式，对任意连续映射成立 Shi–Katok 型下界与无条件上界；小直径划分熵的上确界控制尺度熵，而一般连续映射的反向上界仍为公开问题。

为陈述确定性极限定理，取
$ d_k=2^(k^2), quad p_k=cases(2^k & k "为偶数", 2^(k-1)+1 & k "为奇数"), quad alpha_k^2=1/(4k (ln(k+1))\/ln 2 p_k^2). $
#definition[Kosloff–Volný块序列][取值于 $\{-1,0,1\}$ 的可测序列 $(phi_k)_(k>=1)$ 称为块序列，若对每个 $k$，$phi_k$ 与相隔 $d_k$、$d_k+p_k$ 的平移块满足对称的三点边际分布律。其第 $k$ 项余边界及总观测量定义为
$ f_k(x)=sum_(j=0)^(p_k-1)(phi_k(T^j x)-phi_k(T^(j+d_k)x)), quad f(x)=sum_(k>=1) f_k(x). $
这些级数在 $L^2$ 中收敛，均值为零，且每个 $f_k$ 的支撑测度按 $p_k alpha_k^2$ 衰减。]

#theorem[确定性格点局部中心极限定理][设 $X$ 为可数可分概率空间，$T$ 为止周期可逆保测变换。则存在块序列使上述 $f$ 为平方可积、零均值的整值可观测函数，且其 Birkhoff 和 $S_n=sum_(i=0)^(n-1) f compose T^i$ 满足格点局部中心极限定理：
$ sup_(m in bb(Z)) abs(sqrt(n) mu(S_n=m) - 1/(sqrt(2 pi) sigma) e^(-m^2/(2 sigma^2 n))) -> 0, quad sigma^2=(ln 2)^2/2. $
等价地，重标度特征函数收敛到相应高斯特征函数，并在高频区一致可积。]

#proof[关键是把 Birkhoff 和按尺度窗口分解。不同尺度块的平方正交性与独立尺度上的特征函数因式分解给出主窗口的高斯极限及高频紧性；Alpern 多层塔的三段边界—内部复制实现所需块边际律；最后在整数格点上作 Fourier 反演，得到局部概率的统一渐近。]

每个遍历、可逆且无原子的概率变换自动满足止周期性，标准 Borel 空间也自动可数可分，故定理适用于这些常用情形。另一方面，Dieudonné 余可数概率空间上的平移表明可数可分性假设不能去掉。
