== 径向投影、集合代数与超平面选择

设 $cal(B)$ 为 $alpha$ 上的集合代数，即含空集与全集并对补集与有限并封闭的集合族。实值集函数 $phi$ 在 $cal(B)$ 上称为有界的，若存在 $b$ 使 $abs(phi(X)) <= b$ 对一切 $X in cal(B)$ 成立，此时记 $norm(phi)_(cal(B)) = sup_(X in cal(B)) abs(phi(X))$。称 $phi$ 在 $cal(B)$ 上次模，若对 $A, B in cal(B)$ 有 $phi(A union B) + phi(A inter B) <= phi(A) + phi(B)$；等号成立时称 $phi$ 在该对集合上模。

对集合 $S$ 的有限分割 $P$，其各部分之并生成的代数记为 $cal(B)_P$，相应的商集函数为 $phi / P (A) = phi(union_(p in A) p)$，并记 $sigma_P (phi) = sum_(p in P) phi(p)$。

#theorem[分割与分解][设 $phi(emptyset) = 0$。则 $phi$ 在 $cal(B)$ 上次模当且仅当对每个可测有限分割 $P$，商函数 $phi / P$ 在全幂集上次模；此时 $phi(S) <= sigma_P (phi)$，且细分不减小 $sigma_P$。若 $phi$ 模，则对每个可测分割有 $sigma_P (phi) = phi(S)$。在有限基类型上，每个次模函数都可写成一个递增次模函数与一个递减次模函数之和。]

#proof[分割提升是序保持的单射，故商函数的次模性等价于 $phi$ 在 $cal(B)_P$ 上的次模性；对部分个数归纳即得关于分割和的结论。]

对非负次模函数可定义上界荷 $overline(phi)(X) = sup_P sigma_P (phi)$，上确界取遍 $X$ 的可测有限分割；它是有限可加的非负荷，并且是所有控制 $phi$ 的非负荷中极小的一个。下界荷 $underline(phi) = phi - phi^(star star)$ 则是使 $phi - mu$ 递增的荷中极大者，其中对偶由 $X |-> phi(X^c) + overline(phi)(X) - phi(alpha)$ 给出。

#theorem[Choquet 有限表示与紧致性转移][在有限基类型上，$phi$ 为无穷交替集函数当且仅当它有唯一的非负主击中示性函数展开。设 $P_1, P_2$ 为乘积封闭的集函数性质，则 $psi$ 在 $cal(B)$ 上可分解为分别满足 $P_1, P_2$ 的两部分，当且仅当存在逐点包络，使每个可测有限商都可分解。]

#proof[展开的存在性由对集合大小的归纳给出，唯一性由示性函数组的线性无关性得到；紧致性转移则是对有限商族应用 Tychonoff 定理并取一致极限。]

设 $E = bb(R)^d$，$y in E$。径向投影 $pi^y(x) = norm(x - y)^(-1)(x - y)$ 把 $E without {y}$ 送到单位球面，其像记为 $pi^y(E)$。

#theorem[径向投影的 Hausdorff 维数界][对任意 $E subset bb(R)^d$ 与 $y$，有 $"dim"_H pi^y(E) <= "dim"_H E$，且 $"dim"_H (E without {y}) <= "dim"_H pi^y(E) + 1$。当 $1 <= k < d$ 时，$k$ 维坐标子空间使后一不等式取等。]

#proof[第一个不等式由 $pi^y$ 在远离 $y$ 的球环上的 Lipschitz 性得到；第二个不等式把 $E without {y}$ 嵌入乘积 $pi^y(E) times [0, 1]$，再用乘积维数界。]

紧集 $K$ 的球面阴影的可见性具有正则性：使球面测度为零的中心集是 $G_delta$ 集。结合正交群的 Haar 平均（沿单位向量轨道推前 Haar 概率测度得到球面测度）、Riesz 能量的投影界与热核的频率及物理次ordination恒等式，可得

#theorem[径向可见性定理][设 $E subset bb(R)^d$ 为 Borel 集且 $"dim"_H E > d - 1$，则使 $pi^y(E)$ 的 $(d-1)$ 维 Hausdorff 测度为零的中心 $y$ 构成的集合是 Borel 集，其 Hausdorff 维数有只依赖于 $d$ 与 $"dim"_H E$ 的上界。对 $k < d$ 且 $k - 1 < "dim"_H E <= k$ 的小集情形，以及 $"dim"_H E <= d - 1$ 的情形，严格降维的中心集也有相应的维数上界。]

最后，Clerico 的超平面选择定理断言：在标准 Borel 空间 $cal(A), cal(B)$ 上，若 $f : cal(A) times cal(B) -> bb(R)$ 上半解析，$phi : cal(B) -> bb(R)^m$ 可测，且对每个 $a$ 存在半径 $r$ 的 $ell^infinity$ 球中的 $gamma(a)$，使 $f(a, b) <= chevron.l gamma(a), phi(b) chevron.r$ 对所有 $b$ 成立，则存在 Borel 可测的 $a |-> gamma(a)$ 满足同样的支配条件；去掉上半解析性后结论不成立。
