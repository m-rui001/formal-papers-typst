== 非凸优化中的严格鞍点、交替下降与近端 KL 收敛

设 $E$ 为实希尔伯特空间，$f:E->bb(R)$ 在 $x$ 处二次可微，记其梯度与黑塞算子为 $nabla f(x)$ 和 $H_f(x)$。若
$ nabla f(x)=0, quad exists v in E, quad chevron.l v, H_f(x)v chevron.r <0, $
则称 $x$ 为 $f$ 的严格鞍点。有限维情形下，这等价于梯度为零且 $H_f(x)$ 有严格负特征值，也等价于 $x$ 的 Morse 指数为正。

对负梯度流 $phi_t$，定义半径 $r$ 的前向受限集
$ F(x,r)=lr(\{ y in E | norm(y-x)<=r,\ forall t>=0,\ norm(phi_t(y)-x)<=r \}). $
它闭且可测。由严格鞍点附近的锥形 Lyapunov 排斥估计，在 Hessian 特征基的某个坐标方向上，$F(x,r)$ 的截面至多含一个点，故由 Fubini 定理其平移不变 Haar 测度为零。任何收敛到 $x$ 的轨道最终进入充分小的球，因此其初值属于 $F(x,r)$ 的整数时刻逆向像的可数并。

#theorem[严格鞍点稳定集的零测性][
设 $E$ 为有限维实希尔伯特空间，$f:E->bb(R)$ 全局二次连续可微，且 $nabla f$ 全局 $K$-Lipschitz。对任意严格鞍点 $x$，沿负梯度流收敛到 $x$ 的初值集合为零体积；对任意可数严格鞍点集合，其稳定集之并对每个平移不变 Haar 测度均为零测集。
]

#proof[
关键是局部化。取充分小球 $B_r(x)$，严格鞍点处的排斥估计使前向受限集沿某个不稳定特征坐标的截面为单点集，因而其测度为零。任一趋近 $x$ 的轨道最终留在 $B_r(x)$ 内，于是稳定集包含于
$ union.big_(n in bb(N)) phi_(-n)(F(x,r)) $
的可数并；流为同胚，保持 Haar 测度，故该并集零测。最后对可数个鞍点再取可数并即可。
]

转向标量复信道。对 $T in bb(R)$、$h,g in bb(C)$，令
$ epsilon_T(h,g)=abs(g)^2 T-2 upright("Re")(g h)+1 . $
称 $g^*=overline(h)/T$（$T>0$）为线性 MMSE 均衡器。当 $abs(h)^2=S$、$I>0$ 时，配方给出
$ epsilon_(S+I)(h,g)=(S+I) abs(g-overline(h)/(S+I))^2 + I/(S+I), $
故 MMSE 均衡器唯一最小化该均方误差，最小值是 $I/(S+I)$。对权重 $omega>0$ 与误差 $epsilon>0$，定义二进单位加权泛函
$ V(omega,epsilon)=frac(omega epsilon-1,ln 2)-log_2 omega+1 . $

#definition[复均方误差与加权变分][
上述 $epsilon_T(h,g)$、$g^*=overline(h)/T$ 及 $V(omega,epsilon)$ 分别称为复标量均方误差、线性最小均方误差均衡器和二进单位加权均方误差泛函。
]

#theorem[速率—加权均方误差对偶][
设 $S>=0$、$I>0$、$abs(h)^2=S$。对任意 $omega>0$ 与 $g in bb(C)$，有
$ 1-log_2(1+S/I)<=V(omega,epsilon_(S+I)(h,g)). $
等号成立当且仅当
$ omega=frac(S+I, I), quad g=frac(overline(h), S+I). $
]

其证明只需先用标量不等式 $1+log_2 epsilon<=V(omega,epsilon)$（等号当且仅当 $omega=epsilon^(-1)$），再代入配方后的最小均方误差并取最优值。

对于 $v in bb(C)^N$，记 Hermitian 秩一外积 $v v^("H")$；非负权重下的样本平均
$ overline(R)=frac(1,M) sum_(m=0)^(M-1) w_m v_m v_m^("H") $
为半正定 Hermitian 矩阵。由此诱导的实二次型及其样本平均在凸集上凸；并且 $p |-> a p-2b sqrt(p)+c$ 在 $[0,infinity)$ 上凸当且仅当 $b>=0$。对目标 $f(a,b,c)$ 依次最小化三个变量所得的三块坐标下降，保持可行性且每轮目标不增。若目标值有下界，则目标值收敛到下确界，相邻目标值之差趋于零。

最后考虑非凸非光滑近端下降。在二次上界
$ h(y)<=h(x)+chevron.l nabla h(x),y-x chevron.r+frac(L,2)norm(y-x)^2 $
下，近端步满足曲线 Armijo 下降当且仅当 $alpha L<=1-delta$；回溯在有限步终止，并给出接受步长的显式正下界。有限维中，若 $g$ 本征、下半连续且有实下界，则其近端预解非空；近端步的余量属于 $g$ 在步点的 Fréchet 次微分，从而亦属于极限次微分。

#theorem[近端 KL 下降的线性收敛与有限终止][
设 $z_k$ 在实希尔伯特空间中收敛到 $z^*$，$phi(z_k)$ 单调下降趋于 $phi(z^*)$，且 $phi$ 在 $z^*$ 处具有次微分 Kurdyka–Łojasiewicz 性质。若相对次梯度误差在下一步 $z_(k+1)$ 得到控制，则 $z_k$ 到 $z^*$ 为 R-线性收敛。若双侧 Łojasiewicz 指数为 $theta=0$，序列在有限步到达 $z^*$；若 $theta in [0,1/2]$，结论仍为 R-线性收敛。
]
