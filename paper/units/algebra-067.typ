== 架、拟群及其表示

#definition[左分配系、架与拟群][设 $S$ 带二元运算 $x t r i a n g l e r i g h t y$。若 $ x t r i a n g l e r i g h t (y t r i a n g l e r i g h t z)=(x t r i a n g l e r i g h t y) t r i a n g l e r i g h t (x t r i a n g l e r i g h t z) $，则称 $S$ 为左分配系；若每个左平移 $L_x$ 均为双射，则称 $S$ 为架；若再有 $x t r i a n g l e r i g h t x=x$，则称 $S$ 为拟群。保持运算的映射称同态，双射同态称同构。]

右作用约定由 $x t r i a n g l e r i g h t_R y=y t r i a n g l e r i g h t_L x$ 与左作用约定互化，两者的范畴同构。平凡性要求 $x t r i a n g l e r i g h t y=y$；对合性要求每个 $L_x$ 为对合；中置性由 $ (x t r i a n g l e r i g h t y) t r i a n g l e r i g h t (z t r i a n g l e r i g h t w)=(x t r i a n g l e r i g h t z) t r i a n g l e r i g h t (y t r i a n g l e r i g h t w) $ 刻画。忠实性要求从 $x$ 到 $L_x$ 的映射单射；连通性与齐次性分别要求 $op("Inn")(R)$ 与 $op("Aut")(R)$ 在非空载体上传递；拉丁性要求各右平移 $R_y(x)=x t r i a n g l e r i g h t y$ 双射。内自同构生成 $op("Aut")(R)$ 的正规子群，拟群与同态构成具体范畴。

群 $G$ 给出共轭拟群 $x t r i a n g l e r i g h t y=x y x^(-1)$、$n$ 重共轭拟群 $x^n y x^(-n)$ 及核心拟群 $x y^(-1)x$。左模上的 Alexander 拟群由 $x t r i a n g l e r i g h t y=t y+(1-t)x$ 给出，群上的广义 Alexander 拟群由 $x t r i a n g l e r i g h t y=phi(y x^(-1))x$ 给出，二面体拟群则为 $x t r i a n g l e r i g h t y=2x-y$。若 $phi$ 逐点固定子群 $H$，则陪集上的 Joyce 运算为 $ (a H) t r i a n g l e r i g h t (b H)=a phi(a^(-1)b)H $。中置目标使同态集逐点成为架或拟群；整数迭代运算为 $x t r i a n g l e r i g h t_n y=L_x^n(y)$。

子分配系、子架和子拟群按包含构成完备格，闭包、像与原像均具有通常的泛性质。

#lemma[有限性相容][架同态自动保持逆作用。有限架的有限子分配系自动是子架，有限架上的分配系同余自动是架同余；无限平移架说明这两项有限性假设均不可删去。]

同态核给出同余，商映射具有泛性质，第一同构定理把核商等同于像。收缩同余识别具有相同左平移的元素；非平凡架为单架当且仅当只有相等与全等同余，故单拟群或者忠实，或者为二元平凡拟群。最小生成同余给出呈示架，自由架再模去幂等关系得到自由拟群。中置化、交换化和平凡化是相应的泛商，其中平凡化同构于内自同构轨道集上的平凡拟群。强补子架的补集仍为子架，逆极限是直积中的子拟群。

#theorem[包络群与齐次表示][对任意架 $R$，存在由生成元 $iota(x)$ 及关系 $ iota(x t r i a n g l e r i g h t y)=iota(x)iota(y)iota(x)^(-1) $ 刻画的群 $E(R)$，并给出到共轭拟群的同态的泛性质。典范作用 $E(R) arrow.r op("Aut")(R)$ 的像为 $op("Inn")(R)$，且 $ op("Ab")(E(R)) tilde.eq bb(Z)^((R/op("Inn")(R))) $；连通时右端为 $bb(Z)$。架在范畴 $cal(V)$ 中的表示范畴与 $E(R)$ 的作用范畴等价。若传递子群 $G$ 被 $L_(x_0)$ 规范化，则相应拟群同构于 $cal(Q)(G,H,phi)$，其中 $H$ 是 $x_0$ 的稳定子，$phi$ 由 $L_(x_0)$ 的共轭给出。每个架还经 $E(R)$ 同构于一个增广架。]

加法及模 Alexander 拟群的典范包络映射均为单射；自由架的包络群是自由群，自由拟群嵌入自由群的共轭拟群。

交叉辫 $c(x,y)=(x t r i a n g l e r i g h t y,x)$ 是 Yang--Baxter 方程的解当且仅当原运算左分配，非退化性则等价于每个左平移双射。设 $A$ 为加法阿贝尔群；映射 $phi:S times S arrow.r A$ 是架二上闭链，当且仅当 $ phi(x,y t r i a n g l e r i g h t z)+phi(y,z)=phi(x t r i a n g l e r i g h t y,x t r i a n g l e r i g h t z)+phi(x,z) $。拟群二上闭链还要求 $phi(x,x)=0$，上边缘由 $(delta gamma)(x,y)=gamma(x t r i a n g l e r i g h t y)-gamma(y)$ 给出。取上闭链模上边缘得到二阶上同调。链复形由 $d_2(x,y)=(x t r i a n g l e r i g h t y)-y$ 及 $ d_3(x,y,z)=(x,y t r i a n g l e r i g h t z)+(y,z)-(x t r i a n g l e r i g h t y,x t r i a n g l e r i g h t z)-(x,z) $ 给出；模去对角退化链后得到拟群二阶同调。

#theorem[上同调、扩张与同调][扭曲运算 $ (x,a) t r i a n g l e r i g h t_(phi) (y,b)=(x t r i a n g l e r i g h t y,b+phi(x,y)) $ 左分配当且仅当 $phi$ 是架二上闭链；其成为拟群运算当且仅当 $phi$ 在对角线上为零。两个上闭链扩张由规范双射同构，当且仅当相应上闭链之差为上边缘。满射架同态的各纤维等势时，它同构于一个动力学上闭链扩张。上同调与同调之间有典范 Kronecker 配对。若为每个内自同构轨道选取代表元 $x_(cal(O))$，并令 $epsilon$ 为把每个生成元映到 $1$ 的增广，则 $ H_2^Q(Q) tilde.eq plus.o.big_(cal(O) in Q/op("Inn")(Q)) op("Ab")(op("Stab")_(E(Q))(x_(cal(O))) inter op("ker")(epsilon)) $；连通时直和只有一项。]

#proof[包络群由自由群按共轭关系取商得到，其泛性质同时给出函子性、增广作用及表示范畴的等价。阿贝尔化中共轭消失，生成关系恰好按内自同构轨道合并。Joyce 表示取稳定子，并以 $L_(x_0)$ 的共轭定义陪集上的自同构。展开扭曲运算可得上闭链条件，规范变换正是纤维坐标的改变。链复形计算给出 Kronecker 配对，轨道稳定子公式则由二闭链在各轨道上的稳定子分量得到。]

有限连通拟群的各左平移具有相同循环型，Hayashi 条件等价于这些左平移具有正则循环。在四元二面体拟群 $R_4$ 上，存在非上边缘的二元系数拟群二上闭链，故相应二阶上同调与同调均非平凡；对应的动力学扩张不可分裂。

#corollary[有限循环型][若有限连通拟群的循环长度型严格递增，则它为拉丁拟群。若两个子集覆盖整个循环长度型，则它们的最小公倍数必有一个整除另一个。特别地，循环长度型为 $lr([1,1,l])$ 且 $l>=3$ 时，必有 $l=4$。]
