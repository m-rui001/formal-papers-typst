== 蕴含代数、正交模结构与量子逻辑

#definition[代数结构][
BE 代数由二元蕴含 $x -> y$ 与元素 $1$ 组成，其预序为 $x <= y <=> x -> y=1$，并满足
$ x -> x=1, quad x -> 1=1, quad 1 -> x=x, quad x -> (y -> z)=y -> (x -> z). $
有界 BE 代数另有最小元 $0$，补定义为 $x^(ast)=x -> 0$；若 $(x^(ast))^(ast)=x$，则称其为对合的。对合情形定义
$ x s q c u p y=(x -> y) -> y, quad x s q c a p y=((x^(ast) -> y^(ast)) -> y^(ast))^(ast), $
$ x dot.o y=(x -> y^(ast))^(ast), quad x plus.o y=x^(ast) -> y, quad x <=_Q y <=> x=x s q c a p y. $
BCK 代数是满足前缀律
$ (x -> y) -> ((y -> z) -> (x -> z))=1 $
且预序反对称的 BE 代数。BCH 代数满足
$ x ast x=0, quad x ast y=0 and y ast x=0 => x=y, quad (x ast y) ast z=(x ast z) ast y, $
其 BCK 正性条件为 $0 ast x=0$，BCI 恒等式为
$ ((x ast y) ast (x ast z)) ast (z ast y)=0. $
量子 B 代数是带两种剩余蕴含的偏序结构；整性要求顶元同时为二者的左单位，交换性要求二者逐点相同。

在对合 BE 代数中，量子 Wajsberg 恒等式为
$ x -> ((x s q c a p y) s q c a p (z s q c a p x))=(x -> y) s q c a p (x -> z). $
左 m-BE 代数 $(X,dot.o,^(ast),1)$ 具有交换结合乘法，并满足
$ 0=1^(ast), quad x dot.o 1=x, quad x dot.o 0=0, quad x dot.o x^(ast)=0, $
其导出析取为 $x plus.o y=(x^(ast) dot.o y^(ast))^(ast)$；左正交模代数还满足
$ (x dot.o y) plus.o ((x dot.o y)^(ast) dot.o x)=x. $
量子 MV 代数以 $(X,plus.o,^(ast),0,1)$ 为签名，由七条等式公理刻画，并定义
$ x dot.o y=(x^(ast) plus.o y^(ast))^(ast), quad x s q c a p y=(x plus.o y^(ast)) dot.o y. $

L 代数以 $x bullet y$ 为乘法，其偏序由 $x <= y <=> x bullet y=1$ 给出，并满足
$ 1 bullet x=x, quad x bullet 1=x bullet x=1, quad (x bullet y) bullet (x bullet z)=(y bullet x) bullet (y bullet z), $
$ x bullet y <= x bullet z <=> y <= z. $
KL、CKL 与 Hilbert 代数依次增加条件
$ x bullet (y bullet x)=1, quad x bullet (y bullet z)=y bullet (x bullet z), quad x bullet (y bullet z)=(x bullet y) bullet (x bullet z). $
L 代数 $Y$ 在 $X$ 上的作用由一族自同态 $rho_u$ 给出，满足
$ rho_1(x)=x, quad rho_(u bullet v)(rho_u(x))=rho_(v bullet u)(rho_v(x)); $
若每个左乘映射限制在相应下集上都是到整个载体的双射，则称该 L 代数为自相似的。

拟蕴含代数具有二元运算 $x star y$，满足
$ (x star y) star x=x, quad (x star y) star (x star z)=(y star x) star (y star z), $
$ ((x star y) star (y star x)) star x=((y star x) star (x star y)) star y, $
其内在序为 $x <= y <=> x star y=x star x$，有界情形要求 $x star x=1$ 与 $0 star x=1$。
]

#lemma[基本演算][
BE 代数满足 $x -> (y -> x)=1$ 与 $x <= x s q c u p y$；有界情形满足
$ x -> y^(ast)=y -> x^(ast), quad x <= (x^(ast))^(ast). $
BCK 代数中的蕴含对第一变量反序、对第二变量保序，并满足交换律。量子 Wajsberg 代数中的关系 $<=_Q$ 是偏序，且
$ x -> (y -> z)=(x dot.o y) -> z, quad (x -> y) dot.o x<=y, quad x <=_Q y => (y -> x) dot.o y=x. $
]

#proof[
前两组恒等式由 BE 公理及补的定义反复代入得到，BCK 的单调性则由前缀律和序的反对称性推出。量子 Wajsberg 恒等式给出量子序的传递性与剩余性质，代入特殊变量即可得到最后一组等式。
]

#theorem[代数谱系的结构对应][
在固定载体上，对合 BE 代数与对合左 m-BE 代数由
$ x dot.o y=(x -> y^(ast))^(ast), quad x -> y=(x dot.o y^(ast))^(ast) $
互逆转换；左右 m-BE 结构及左右正交模结构由 De Morgan 对偶互换。BCK 结构等价于满足前缀律和序反对称性的 BE 结构；并交换的 BE 代数必为 BCK 代数，有界时必为对合代数；BCK 代数又等价于交换整量子 B 代数，并等价于同时满足 BCI 恒等式与 BCK 正性条件的 BCH 代数，后一转换取
$ 1=0, quad x -> y=y ast x, quad x <= y <=> y ast x=0. $
量子 MV 代数与量子 Wajsberg 代数由
$ x -> y=x^(ast) plus.o y, quad x plus.o y=x^(ast) -> y $
互逆转换，左右量子 MV 代数由 De Morgan 对偶联系，并均等价于量子 Wajsberg 代数。

正交模格以格并、正交补、底元和顶元确定量子 MV 代数，其导出交为 Sasaki 投影；反之，若正交格上的量子 MV 加法与补正是格并与正交补，则该格必为正交模格，该 Sasaki 型交可交换当且仅当底层格满足分配律。有界拟蕴含代数与正交模格互为定义性等价：从正交模格到拟蕴含代数的运算是 Sasaki 钩
$ x ->_S y=x^c s q c u p (x s q c a p y), $
反向转换取
$ x^c=x star 0, quad x s q c u p y=((x star y) star (y star x)) star x, quad x s q c a p y=((x star y) star (x star 0)) star 0. $

L 代数的理想按包含关系形成完全格，其交为集合交、并为生成的理想；该理想格是分配格，并带有 Heyting 蕴含，从而成为 Hilbert 代数。理想合同
$ x tilde.eq_I y <=> x bullet y in I and y bullet x in I $
给出商 L 代数，满同态满足第一同构定理，商中的理想与原代数中包含该理想的理想保序对应。给定作用 $rho$，半直积 $X times_rho Y$ 的乘法为
$ (x,u) bullet (y,v)=(rho_(u bullet v)(x) bullet rho_(v bullet u)(y),u bullet v); $
该半直积是 KL 代数，当且仅当 $X$、$Y$ 均为 KL 代数且对所有 $x,u$ 有 $x <= rho_u(x)$。自相似 L 代数具有典范幺半群乘法：$a ast b$ 是满足 $w<=b$ 与 $b bullet w=a$ 的唯一元素；任意 L 代数 $X$ 的自相似闭包 $S(X)$ 是由非单位元生成的自由幺半群 $M(X)$ 对合同
$ a approx b <=> forall c,d in M(X), (c bullet a) bullet d=(c bullet b) bullet d $
所取的商，到任一自相似 L 代数的同态唯一延拓到 $S(X)$，且 KL 代数的闭包仍为 KL 代数。
]

#proof[
这些对应均由同一载体上的互逆项变换给出，代入定义即可验证结构公理；并交换性把相应的序或剩余性质化为已有公理，量子 Wajsberg 的分解则由对变量作特化得到。格型构造中，量子 MV 与拟蕴含之间的往返由格并、正交补和 Sasaki 钩的直接计算完成。理想格的结论来自生成理想的交、并构造，合同的对称性保证商映射良定义，其余结论由商的泛性质推出；半直积公理逐分量验证，自相似闭包中的合同恰好识别所有在左右作用下不可区分的字，故延拓由生成元的像唯一确定。
]
