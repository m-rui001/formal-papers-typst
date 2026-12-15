== 单调算子、预解式与分裂算法

#definition[坐标单调性][设 $n$ 为有限指标集，记
$ bb(R)_+^n = lr(\{ x in bb(R)^n | forall i, 0 <= x_i \}) . $
称实值函数 $f$ 在 $bb(R)_+^n$ 上坐标单调，若 $x,y in bb(R)_+^n$ 且逐坐标 $x_i <= y_i$ 时总有 $f(x) <= f(y)$；若在 $x != y$ 时总有严格不等式，则称严格坐标单调。]
这一定义等价于乘积偏序下的单调性；在有限指标集上，也等价于每次只增大一个坐标时的单调性。非负加权坐标和、正权加权和、坐标和及幂和给出例子，而逐坐标最大值只坐标单调而不严格。

#theorem[强制极小][设 $S$ 为拓扑空间的非空闭子集，$f:S->bb(R)$ 下半连续，且当点在 $S$ 中离开每个紧集时 $f$ 趋于 $+infinity$。则 $f$ 在 $S$ 上达到全局极小。特别地，$bb(R)_+^n$ 上的坐标单调函数沿余紧方向强制，当且仅当它沿每条正坐标射线 $t |-> f(t e_i)$ 趋于 $+infinity$。]
连续映射将闭集映入非负象限时，上述极小存在性可传给复合函数。

以下设 $H$ 为实希尔伯特空间。集合值算子 $A:H->cal(P)(H)$ 称为单调，若 $u in A(x)$、$v in A(y)$ 时
$ chevron.l x-y, u-v chevron.r >= 0 ; $
不能真扩充时称为极大单调。预解式 $J_(gamma A)=(I+gamma A)^(-1)$ 与 Yosida 近似是基本工具：极大单调算子的预解式处处唯一存在且非扩张，Yosida 近似为 $gamma^(-1)$-Lipschitz 且 $gamma$-余强制，其图由预解式参数化；当 $gamma -> 0^+$ 时 Yosida 近似强收敛到 $A(x)$ 的最小范数元，当 $gamma -> infinity$ 时预解式强收敛到零集上的度量投影。预解式演算对平移、缩放及逆算子封闭，次微分 $partial phi$ 的预解式就是近端映射。

#theorem[极大单调和定理][设 $A,B:H->cal(P)(H)$ 为极大单调算子。若 $op("dom")(A)=H$，则 $A+B$ 极大单调；若 $op("dom")(B)=H$，结论相同。]
去掉全定义域条件时结论一般会失效。

对真闭凸函数 $f,g$ 与 $sigma>0$，近端 Douglas–Rachford 算子为
$ T(w)= w+op("prox")_(sigma g)(2 op("prox")_(sigma f)(w)-w)-op("prox")_(sigma f)(w) . $

#theorem[Douglas–Rachford 的 KKT 刻画][设 $f,g$ 为真闭凸函数，$sigma>0$。点 $w$ 是上述算子的不动点，当且仅当存在 $d^*, nu^*$ 使 $nu^* in partial f(d^*)$、$-nu^* in partial g(d^*)$ 且 $w=d^*+sigma nu^*$；此时 $d^*$ 是 $f+g$ 的全局极小点。]
当松弛参数 $omega in (0,2)$ 时，松弛迭代满足 Fejér 下降，有限维中在精确或可和误差下收敛到极小点。三算子 Davis–Yin 分裂把上述格式统一：当 $A,B$ 极大单调、$C$ 为 $beta$-余强制且 $0<gamma<=2 beta$ 时，所得算子是 $2 beta/(4 beta-gamma)$-平均的，并满足
$ op("zer")(A+B+C)=J_(gamma B)(op("Fix")(T)) ; $
取 $C=0$ 或 $B=0$ 分别回到 Douglas–Rachford 与前向–后向分裂。

#theorem[Tseng 前向–后向–前向的线性收敛][设 $C$ 非空闭凸，$G$ 在 $C$ 上 $mu$-强单调且全局 $L$-Lipschitz。取 $0<s L<1$，令
$ tilde y = op("proj")_C(y - s G(y)), quad y^+ = tilde y - s (G(tilde y)-G(y)) . $
若 $y_*$ 解变分不等式，则
$ norm(y^+ - y_*)^2 <= (1 - omega(mu,L,s)) norm(y-y_*)^2, quad omega(mu,L,s) = frac(2 mu s (1-s^2 L^2), 2 mu s + (1-s^2 L^2)) . $
因此迭代、投影中点及包含残差均以该率线性收敛。]

称 $T$ 为 $alpha$-强拟非扩张，若对每个不动点 $y$ 有
$ norm(T x-y)^2 + alpha norm(x-T x)^2 <= norm(x-y)^2 . $

#theorem[Krasnoselskii–Mann 迭代][设 $T$ 为 $alpha$-强拟非扩张且有不动点，松弛参数 $gamma_k in [0,1+alpha]$。则 $z_(k+1)=(1-gamma_k)z_k+gamma_k T z_k$ 为 Fejér 单调，且加权残差平方可和。若 $gamma_k(1-gamma_k+alpha)$ 最终有正下界，则 $z_k-T z_k -> 0$；在希尔伯特空间中若 $T$ 弱闭零，则迭代弱收敛到不动点，并有遍历 $O(1/ sqrt(k))$ 残差率。]

变度量版本将上述收敛替换为 $M$-范数，得到加权 Opial 弱收敛和预处理前向–后向分裂。非平稳 Douglas–Rachford 通过步长平移保持预解式，在零集非空时弱收敛。次微分流给出 $0 in u'+partial phi(u)$ 与演化变分不等式解的等价、最小选择原理及 Bruck 弱收敛；$abs(x)$ 的流在有限时间到达零，而 $e^(-x)$ 的流趋于下确界却无最小值并逃向无穷。伪单调、鞍点次微分、多面体误差界、Seeger 交替投影与子空间耦合 ADMM 也由同一套极大单调性与 Opial 工具处理。
