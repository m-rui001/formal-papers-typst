== 超空间与击中–遗漏超拓扑

设 $X$ 为拓扑空间。记 $cal(K)(X)$ 为 $X$ 的非空紧子集所成的超空间，$cal(F)(X)$ 为非空闭子集所成的超空间，$2^X$ 为全体闭子集（含空集）所成的超空间。对 $U subset X$，令
$ U^+ = lr(\{ A | A subset U \}), quad U^- = lr(\{ A | A inter U != emptyset \}), $
前者称为上族，后者称为击中族；对紧集 $K$，$(X without K)^+$ 称为遗漏族。

#definition[击中–遗漏超拓扑][在 $cal(F)(X)$ 上，由开集的上族与击中族生成的拓扑称为 Vietoris 拓扑；由开集的击中族与紧集的遗漏族生成的拓扑称为 Fell 拓扑。在 $2^X$ 上，由开集的击中族与紧集的遗漏族生成的拓扑称为 Chabauty–Fell 拓扑。当 $X$ 为紧 Hausdorff 空间时，$cal(K)(X)$ 上的 Vietoris 拓扑与 $cal(F)(X)$ 上的 Chabauty–Fell 拓扑由自然双射给出同胚。]

#theorem[Chabauty–Fell 拓扑的基与紧性][设 $Y$ 为拓扑空间。形如
$ lr(\{ F in 2^Y | F inter K = emptyset \}) inter inter.big_(i < n) lr(\{ F in 2^Y | F inter U_i != emptyset \}) $
的集合（$K$ 紧，$U_i$ 开）构成 $2^Y$ 的拓扑基；沿滤子 $F_i -> F$ 当且仅当每个与 $F$ 不交的紧集最终与 $F_i$ 不交，且每个与 $F$ 相交的开集最终与 $F_i$ 相交。对任意 $Y$（无需分离性或局部紧性），$2^Y$ 紧；若 $Y$ 局部紧，则包含关系在 $2^Y times 2^Y$ 中为闭集，从而 $2^Y$ 为 Hausdorff 空间；若 $Y$ 还第二可数，则 $2^Y$ 可度量化。此时非空闭子集所成的子空间是 $2^Y$ 的开子空间，故局部紧，并且是 Polish 空间。]

#proof[紧性由 Kuratowski 超滤子极限给出：沿超滤子取极限闭集 $F$，使 $y in F$ 当且仅当每个含 $y$ 的开集最终与该超滤子中的闭集相交，再验证它满足击中与遗漏条件。局部紧时闭包与交运算对基本集封闭，由此得到包含关系的闭性；可度量化由 Urysohn 定理给出。]

闭集值映射的连续性可分解为两种半连续性。

#proposition[半连续性][设 $phi : X -> 2^Y$。若对每个紧集 $K$，$lr(\{ x | phi(x) inter K = emptyset \})$ 为开集，则称 $phi$ 上半连续；若对每个开集 $U$，$lr(\{ x | phi(x) inter U != emptyset \})$ 为开集，则称 $phi$ 下半连续。$phi$ 连续当且仅当它同时上半连续与下半连续。若 $Y$ 局部紧、$R_1$ 且第二可数，则 $phi$ 的连续点集是 $X$ 的 $G_delta$ 子集。]

#proof[前半由基本集刻画直接得到。后半先由可度量化把目标空间换成度量空间，再用逐点连续性的经典 $G_delta$ 刻画。]

在度量空间中，$cal(K)(X)$ 上的 Vietoris 收敛等价于 Hausdorff 距离趋于零；而在闭集上，Fell 收敛严格弱于 Hausdorff 距离收敛。

#example[两种收敛的分离][在实直线上，$lr(\{ 0, n \})$ 在 Chabauty–Fell 拓扑中收敛于 $lr(\{ 0 \})$，但它与 $lr(\{ 0 \})$ 的 Hausdorff 距离为 $n$，趋于无穷。又如交替序列 $lr(\{ 0 \}), lr(\{ 1 \}), lr(\{ 0 \}), dots$ 的 Kuratowski 下极限为空而上极限为 $lr(\{ 0, 1 \})$。]

#theorem[闭子群的 Chabauty 空间][设 $G$ 为局部紧拓扑群。闭子群所成的空间 $"Sub"(G)$ 作为 $2^G$ 的子空间是紧 Hausdorff 空间；当 $G$ 第二可数时它可度量化。共轭作用 $G times "Sub"(G) -> "Sub"(G)$ 连续。若 $G$ 连续作用于 Hausdorff 空间 $X$，则稳定子映射 $x |-> "Stab"_G(x)$ 复合遗忘映射后上半连续，故其连续点集在第二可数情形下是 $G_delta$ 集；$X$ 为紧 Hausdorff 时，该连续点集稠密。]

#proof[局部紧群中闭子群在 $2^G$ 中构成闭子集，紧性随之继承。稳定子映射的上半连续性由轨道映射的连续性与紧集的不交性刻画得到；连续点集的结论由前述 $G_delta$ 定理与 Baire 范畴论证给出。]

最后考虑完全可度量空间中的独立紧集。

#theorem[Kuratowski–Mycielski 定理][设 $X$ 为无孤立点的完全可度量空间，$R = (R_i)_(i in I)$ 为可数族贫瘠的有限元关系。则每个非空开集 $V$ 内含有 Cantor 集 $C$，使得对每个 $i$，不存在取值在 $C$ 中互异的元组属于 $R_i$。]

#proof[在 $cal(K)(X)$ 中，对闭的贫瘠关系，独立的非空紧集构成稠密的 $G_delta$ 集；对可数族取交仍为剩余集，再由 Cantor 集在无孤立点的完全可度量空间中的稠密性（并限制到 $V$）得到结论。]

特别地，实直线的每个非空开集含有在有理数域上线性无关的 Cantor 集。与此平行，有限子集超空间 $"Exp"_n(X)$ 上的 Vietoris 拓扑由长度不超过 $n$ 的击中–遗漏基本集生成，其分离性、第二可数性与 Polish 性均与 $X$ 的相应性质等价；坐标集商在 Hausdorff 情形下同胚于 $"Exp"_n(X)$。
