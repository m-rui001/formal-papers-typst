== 连续流的鲍文压、自治可积性与完备李雅普诺夫函数

设 $phi^t$ 为度量空间 $X$ 上的连续流，$Phi:X->bb(R)$ 为观测量。定义 Birkhoff 积分 $Phi^T(v)=integral_0^T Phi(phi^t v) dif t$、鲍文伪度量
$ d_T(v,w)=op("sup")_(0<=t<=max(T,0)) d(phi^t v,phi^t w) $
与球 $B_T(v,epsilon)=lr(\{w | d_T(v,w)<epsilon\})$。连续流下这些球均为开集；若 $2epsilon<=d_T(v_1,v_2)$，则对应球不交。称 $E$ 为 $(T,delta)$-分离，若不同点的 $d_T$ 距离不小于 $delta$；称 $F$ 张成 $Lambda$，若 $Lambda subset.eq union.big_(w in F) B_T(w,epsilon)$。紧集上对任意 $T$ 与 $epsilon>0$，可同时取到有限的分离集与张成集。

#definition[鲍文压][对有限 $(T,delta)$-分离集 $E$ 令 $Z_T(Phi,E)=sum_(v in E) e^(Phi^T(v))$，并令 $N(Phi,Lambda,T,delta)$ 为含于 $Lambda$ 的有限分离集上 $Z_T$ 的上确界。尺度 $delta$ 的压与总压为
$ P_("top")(phi,Lambda,Phi,delta)=op("inf")_(T_0>0) op("sup")_(T>=T_0) frac(1,T) log N(Phi,Lambda,T,delta), $
$ P_("top")(phi,Lambda,Phi)=op("sup")_(delta>0) P_("top")(phi,Lambda,Phi,delta). $]

若 $Lambda$ 前向不变且具有尺度 $epsilon$、指数 $lambda>0$ 的双侧双曲轨道夹逼，即 $d_T(v,w)<epsilon$ 时轨道偏差按 $e^(-lambda t)$ 与 $e^(-lambda(T-t))$ 两端控制，则任一沿轨道连续且具正指数赫尔德性的观测量都是鲍文势：存在 $epsilon_0,K>0$，使 $d_T(v,w)<epsilon_0$ 蕴含 $abs(Phi^T(v)-Phi^T(w))<=K$。

#theorem[双曲夹逼准则][设 $Lambda$ 前向不变且具有双侧双曲轨道夹逼，则沿轨道连续的赫尔德观测量均为连续时间鲍文势。该性质对有界流上同调 $psi^T(v)-Phi^T(v)=eta(phi^T v)-eta(v)$、数乘、取负与在轨道连续条件下的加法封闭，其中 $eta$ 在 $Lambda$ 上有界。]

转向自治常微分方程。设 $E$ 为有限维实赋范空间，$F:E->E$。称 $H$ 为开集 $Omega$ 上的 $C^k$ 第一积分，若 $H$ 局部非常值且 $D H(x)(F(x))=0$；有限族 $H_j$ 功能独立，若其导数在某个全测度开集上线性无关。若存在 $d-1$（$d=op("dim") E$）个功能独立的 $C^k$ 第一积分，则称 $F$ 为 $C^k$ 完全可积。若 $Phi$ 把每个非空开集的像映入内部非空的集合，则称其保持维数。

#theorem[整流与拉回][在有限维实赋范空间中，若 $1<=n$（包括有限阶、光滑与实解析阶），且 $C^n$ 向量场 $w$ 在 $a$ 附近非零，则存在把 $w$ 局部化为常向量场的开部分同胚；由此得到 $d-1$ 个功能独立的局部 $C^n$ 第一积分。进一步，对
$ F(x)=R(x) op("adj")(D Phi(x)) G(Phi(x)), $
链式法则与伴随矩阵恒等式给出 $I(Phi(x))$ 为 $F$ 的第一积分；当 $Phi$ 保持维数且实解析，或 $D Phi$ 在某全测度开集上非退化时，功能独立性与完全可积性沿拉回保持。]

在开集 $U$ 上，以连续正规范 $epsilon$ 连接的局部链要求各顶点在 $U$ 内、沿局部流等待至少 $T$ 后跳距小于 $epsilon$。若对任意 $T>0$ 与连续 $epsilon>0$ 均存在闭链，则称该点为链回归点，记其集合为 $cal(R)_X$；链等价生成链传递分支。完备 $C^l$ 李雅普诺夫函数 $tau$ 满足轨道导数不大于零、梯度非零处严格小于零、在 $U without cal(R)_X$ 上沿正流严格下降，且 $tau(cal(R)_X)$ 无处稠密；同一链传递分支恰由 $tau$ 在其上的同值水平集刻画。

#theorem[光滑完备李雅普诺夫函数][设 $E$ 为有限维实内积空间，$X$ 是开集 $U subset.eq E$ 上完备的 $C^1$ 向量场。则存在 $U$ 上的光滑完备李雅普诺夫函数；该存在性在线性等距共轭下不变。任意可能不完备的 $C^1$ 场经有界正因子重新参数化后仍保持链回归、链等价与完备李雅普诺夫函数；利用光滑恰当穷竭还可找到光滑完备正缩放。作为刚性对照，平面偶极场 $(y^2-x^2,-2x y)$ 在 $(-1,0)$ 于时刻 $1$ 爆破，因而不存在完备 $C^1$ 李雅普诺夫函数。]

最后考察长时间平均。令 $Phi$ 连续，定义轨道平均 $op("limsup")_(T->infinity) frac(1,T) integral_0^T Phi(x(t)) dif t$，并记 $L_f V=D V(f)$。

#theorem[强极小极大对偶][设 $B$ 是有限维实赋范空间中的非空紧前向不变集。轨迹上的最大长时间平均满足
$ op("sup")_(x in B) op("limsup")_(T->infinity) frac(1,T) integral_0^T Phi(phi^t x) dif t = op("inf")_(V in C^1) op("sup")_(x in B) lr((Phi(x)+L_f V(x))) = op("sup")_(mu in cal(M)_"inv"(B)) integral_B Phi dif mu, $
其中最后一个上确界取遍 $B$ 上的不变概率测度。对 $C^1$ 函数 $V$，加 $L_f V$ 不改变长期平均；概率测度为不变测度当且仅当一切 $C^1$ 函数的 $L_f V$ 对其积分为零。]

对多项式向量场 $p$ 与多项式 $V$，形式李导数 $cal(L)_p V=sum_i p_i partial_i V$ 的赋值恰沿向量场方向的导数。平方和证书以
$ U-Phi-cal(L)_p V+S h $
为平方和来证明 $h=0$ 上的上界；一般半代数约束则加入相应乘子多项式，并限制各多项式次数。

#theorem[平方和证书][平方和 $cal(S)$-程序证书推出逐点上界，并进而推出有限时间积分界与渐近长期平均界。在坐标盒约束下，普蒂纳尔阿基米德性质给出证书的有限次数完备性；固定次数下可行界对构成凸集，最优界随次数单调改善。圆周上取 $Phi=X_0^2$ 时，零次辅助多项式所得界至少为 $1$，而二次证书可取到 $1/2$，显示次数层级的严格间隙。]
