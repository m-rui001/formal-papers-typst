== 上半连续最大值定理与 Tjur 条件概率

设 $X, A$ 为拓扑空间，$Gamma : X -> cal(P)(A)$ 为对应。称 $Gamma$ 在 $x$ 处上半连续，若对 $Gamma(x)$ 的每个开邻域 $V$ 存在 $x$ 的邻域 $U$，使 $Gamma(u) subset V$ 对一切 $u in U$ 成立。给定 $F : X times A -> overline(bb(R))$，定义值函数 $v(x) = sup_(a in Gamma(x)) F(x, a)$ 与 argmax 对应
$ Gamma^*(x) = lr({ a in Gamma(x) | F(x, a) = v(x) }) $。

#theorem[半 Berge 最大值定理][若 $Gamma$ 上半连续且取非空紧值，$F$ 在 $Gamma$ 的图上联合上半连续，则 $v$ 上半连续，且每个 $Gamma^*(x)$ 非空紧；当 $A$ 为 Hausdorff 空间时 $Gamma^*(x)$ 是闭集。]

#proof[对任意 $x$ 与 $epsilon > 0$ 取达到近似上确界的点，用上半连续性把它限制在一个紧纤维中，再由上半连续函数的紧集可达性取极限。]

在第一可数的定义域与伪可度量化的值域上，紧值上半连续性有序列刻画：$Gamma$ 在 $x$ 处上半连续当且仅当对每对序列 $u_n -> x$ 与 $a_n in Gamma(u_n)$，$(a_n)$ 有子列收敛到 $Gamma(x)$ 中的点。取常值对应 $x |-> [-1, 1]$ 与闭半直线的示性函数可以看到，上半连续的目标函数给出的值函数仍上半连续，但连续版本的 Berge 定理不适用；而在紧区间上不上半连续的目标函数其 argmax 对应处处为空。

#theorem[可测 argmax 选择][设 $X$ 的开集可测，$A$ 为 Polish 空间并赋予 Borel 结构。若 $Gamma$ 上半连续且取非空紧值，$F$ 在 $Gamma$ 的图上联合上半连续，则 $Gamma^*$ 是 Effros 可测的，并且存在 Borel 可测映射 $sigma : X -> A$ 使 $sigma(x) in Gamma^*(x)$ 对所有 $x$ 成立。实值目标函数的相应结论由把 $F$ 嵌入扩充实数得到。]

#proof[先由上半连续性证明图与 argmax 图的可测性，再用 Polish 空间上可测紧值对应的可测选择定理取 Borel 截面。]

#definition[Tjur 条件概率与测度分解][设 $X$ 为第二可数局部紧 Hausdorff 空间，$t : X -> Y$ 连续，$mu$ 为 $X$ 上的 Borel 测度。称概率测度 $mu_y$ 为 $mu$ 在 $t x = y$ 处的 Tjur 条件概率，若对每个紧支撑连续函数 $f$ 与每个 $epsilon > 0$，存在 $y$ 的开邻域 $V$，使对每个可测集 $B subset V$ 且 $(t_\# mu)(B) > 0$ 都有
$ abs(integral f dif mu_y - frac(integral_(t^(-1)(B)) f dif mu, (t_\# mu)(B))) < epsilon $。
称族 $y |-> mu_y$ 为 $mu$ 沿 $t$ 在开集 $U$ 上关于基测度 $nu$ 的 Tjur 分解，若每个 $mu_y$ 是概率测度、$y |-> integral f dif mu_y$ 在 $U$ 上连续、$mu_y$ 集中在纤维 $t^(-1)({y})$ 上，并且对 Borel 集 $B subset U$ 有 $integral_B integral f dif mu_y dif nu = integral_(t^(-1)(B)) f dif mu$。]

Tjur 条件概率在 $y in "supp" (t_\# mu)$ 处唯一，且集中在相应纤维上，其拓扑支撑也含于该纤维。分解的基测度必为 $t_\# mu$ 在 $U$ 上的限制，并且分解公式对有界连续函数与 Borel 集同样成立。

#theorem[Tjur 等价定理][设 $U subset "supp" (t_\# mu)$ 为开集。则族 $y |-> mu_y$ 是 $mu$ 沿 $t$ 关于 $t_\# mu$ 的 Tjur 分解，当且仅当每个 $mu_y$ 是 $mu$ 在 $y$ 处的 Tjur 条件概率；这样的分解在逐点意义下唯一。]

#proof[正向由分解公式对收缩邻域取极限得到；反向则利用开集上逐点条件概率的弱星连续性自动成立，再用可数稠密测试函数族把逐点极限与分解公式对接。]

分解还具有函子性：若 $mu$ 沿复合映射 $r compose s$ 有 Tjur 分解，则 $y |-> (s_\# mu_y)$ 是 $t_\# mu$ 沿 $r$ 的 Tjur 分解。
