#import "template.typ": *

= 第 5 章 条件期望：Adam 律、Eve 律与最优预测（Conditional Expectation）

#block(width: 100%, fill: bg-blue, stroke: (left: 3pt + accent), inset: (x: 10pt, y: 8pt), radius: 2pt)[
  #set text(size: 9.8pt)
  *本章一句话：*前四章算的都是"平均而言 $X$ 是多少"；这一章算的是"*已经知道了一些信息*之后，$X$ 平均是多少"。
  信息可以是一个事件（$X > 1$），也可以是另一个随机变量的取值（$Y = 3$）。把"已知"写进期望，就得到条件期望；
  把条件期望再平均一次，就回到普通期望（Adam 律）；把方差按同样思路拆开，就得到 Eve 律。
  本章还是整门课唯一一次正面回答"*怎么用数据预测未知*"：$E[Y|X]$ 就是均方误差最小的预测。
]

#v(-0.1em)
#grid(columns: (auto, 1fr), column-gutter: 8pt, row-gutter: 3pt,
  [#tag[必考]], [LOTE、Adam 律 $E[E[Y|X]] = E[Y]$、Eve 律 $op("Var")(Y) = E[op("Var")(Y|X)] + op("Var")(E[Y|X])$],
  [#tag[必考]], [三条性质：取已知、丢独立、线性；指数分布的条件化],
  [#tag[必考]], [二元正态的 $E[Y|X]$ 与 $op("Var")(Y|X)$；随机和的两个公式],
  [#tag[常考]], [首步分析与模式匹配（HH vs HT）],
  [#tag[了解]], [LLSE 的推导细节；Kalman 滤波只考一句话],
)

*本章地图。* *先*把"给定事件"的条件期望讲清（5.2），这是最容易上手、也是 LOTE 的来源；*再*把条件从"事件"升级成"随机变量"，
说清 $E[X|Y]$ 为什么是一个随机变量（5.3），并用 LOTUS 一行证出 Adam 律；*然后*记三条运算性质（5.4），
它们决定了考场上能不能三步化简；*接着*用 Eve 律把方差拆成"组内 + 组间"（5.5），并顺势推出随机和的两个公式（5.7）；
*再*用首步分析处理"第一次出现某个模式"的期望（5.6）；*最后*进入预测：$E[Y|X]$ 是 MSE 最优，线性限制下退化成 LLSE，
二元正态下两者相等（5.8）。5.9 用 2023 期末的五道真题变体把上述方法全部走一遍。

和前后章的关系：第 4 章的联合 PDF、条件 PDF、二元正态是本章的计算底座；第 6 章的不等式要用到 $E[Y|X]$ 的"平均掉"思想；
第 7 章的后验均值就是 $E[theta|X]$，第 8 章的马尔可夫链首步分析就是本章 5.6 的直接推广。

== 5.1 考什么、怎么考

2023 期末卷把本章直接考了 *40 分*，是单章最高：Q3(c) 5 分（离散条件期望与条件方差）、Q4(d) 5 分（二元正态的
$E[Y|X]$、$op("Var")(Y|X)$）、Q5 10 分（正态-正态后验、MAP、MMSE）、Q6 10 分（指数条件期望、最小值概率）、
Q7 10 分（$E[X|X+Y]$、$E[X^2|X+Y]$）。再加上 Q3(a)(b)、Q4(a)–(c) 里必须先算的条件 PDF 与联合分布，
本章直接间接覆盖约 *50 分*。换句话说：这一章丢分，期末基本不可能上 80。

期末若出本章，只会落在下面六个动作上：

+ 给一个事件 $A$，求 $E[X|A]$：重算条件 PDF（除以 $Pr(A)$），或者直接用无记忆性；
+ 给联合分布，求 $E[X|Y=y]$ 与 $op("Var")(X|Y=y)$，再把 $y$ 换成 $Y$ 得到随机变量；
+ 用 Adam / Eve 把未知的期望或方差拆成"先条件、再平均"；
+ 随机和：$E[S] = E[N] E[X]$、$op("Var")(S) = E[N] op("Var")(X) + op("Var")(N)(E[X])^2$；
+ 首步分析 / 状态方程，求首次出现某个模式的期望；
+ 正态或二元正态下写 $E[Y|X]$、$op("Var")(Y|X)$，并说明它就是 MMSE。

*必须背到条件反射的五个公式：*

#fx[$E[Y] = E[E[Y|X]], quad op("Var")(Y) = E[op("Var")(Y|X)] + op("Var")(E[Y|X])$]
#fx[$E[g(X)Y | X] = g(X) E[Y|X], quad X " 与 " Y " 独立 " => E[Y|X] = E[Y]$]
#fx[$E[Y|X] = mu_Y + rho frac(sigma_Y, sigma_X)(X - mu_X), quad op("Var")(Y|X) = sigma_Y^2 (1 - rho^2) quad "(二元正态)"$]

三个名字别混：*LOTE*（law of total expectation）是"按事件分情况"的版本；*Adam 律*是"按随机变量分情况"的版本，
两者其实是同一件事的两种写法；*Eve 律*是方差的对应物。记忆法：Adam 在前（期望），Eve 在后（方差），
右边 $E$ 与 $"Var"$ 的交替顺序拼出 *EVVE*。

== 5.2 给定事件的条件期望：$E[X|A]$ 与 LOTE

=== 5.2.1 定义：在"缩小后的样本空间"里重新算平均

#term("条件期望", "conditional expectation") 的第一种情形是"已知事件 $A$ 发生"。做法只有一句话：
*把概率重新归一化到 $A$ 上，再按原来的公式算平均*。

离散型：条件 PMF 是把 $A$ 内的概率除以 $Pr(A)$，

#fx[$p_{X|A}(x) = Pr(X = x | A) = frac(Pr(\{X = x\} inter A), Pr(A)), quad E[X|A] = sum_x x p_{X|A}(x)$]

连续型：条件 PDF 是把 $A$ 上的密度"抬高"再归一化，

#fx[$f_{X|A}(x) = frac(f_X (x), Pr(A)) upright(" for ") x in A, quad E[X|A] = integral_A x frac(f_X (x), Pr(A)) dif x$]

最常见的 $A$ 是区间：若 $A = \{a <= X <= b\}$，则

#fx[$f_{X|A}(x) = frac(f_X (x), F_X (b) - F_X (a)), quad a <= x <= b$]

*关键区别：$E[X|A]$ 是一个数。* $A$ 是已经确定的事实，没有随机性；所以 $E[X|A]$ 可以直接和 $E[X]$ 比大小、
可以直接代入下一个公式。下一节把条件换成随机变量 $Y$ 之后，它才变成随机变量——这是本章第一个、也是最大的坑。

#tip[算 $E[X|A]$ 的标准流程：① 求 $Pr(A)$；② 写出 $A$ 上的条件 PDF（原 PDF 除以 $Pr(A)$，支撑改成 $A$）；③ 按定义积分。若分布有特殊结构（指数无记忆、均匀对称），第 ②③ 步可以整体跳过。]

=== 5.2.2 LOTE：把期望按情况拆开

#term("全期望公式", "law of total expectation, LOTE")：若 $A_1, dots, A_n$ 是样本空间的一个划分，且每个 $Pr(A_i) > 0$，则

#fx[$E[X] = sum_(i=1)^n E[X|A_i] Pr(A_i)$]

*一行证明（离散情形，考试可以直接写这个）。* 从右边出发，把条件期望按定义展开：

$ sum_i E[X|A_i] Pr(A_i) = sum_i sum_x x Pr(X = x | A_i) Pr(A_i) = sum_x x sum_i Pr(\{X = x\} inter A_i) = sum_x x Pr(X = x) = E[X], $

最后一步用了"$A_i$ 是划分"：事件 $\{X = x\}$ 被切成互不相交的 $n$ 块，概率相加回到自身。连续情形把求和换成积分，
把 PMF 换成 PDF，一字不改。

*LOTP 是 LOTE 的特例。* 取 $X = I_B$（事件 $B$ 的指示变量），则 $E[I_B] = Pr(B)$，且
$E[I_B|A_i] = Pr(B|A_i)$，代入 LOTE 立刻得到

#fx[$Pr(B) = sum_(i=1)^n Pr(B|A_i) Pr(A_i)$]

这就是第 2 章的 LOTP。所以"全概率公式"和"全期望公式"不是两个公式，而是同一个公式在两个对象上的投影：
对指示变量用就是 LOTP，对一般随机变量用就是 LOTE。

*什么时候用 LOTE。* 当"直接算 $E[X]$ 很难，但分情况后每一种都简单"时。三类典型场景：
① 混合分布（先抽一个类别，再在该类别里抽样）；② 随机和（先抽个数 $N$，再抽每个 $X_j$）；
③ 首步分析（按第一步的结果分情况，把问题变成同一个问题的缩小版）。

=== 5.2.3 例：指数分布的条件期望（积分法与无记忆法）

#ex([Expo 条件化：$E[X | X > 1]$ 的两种算法])[
  #tag[必考] 设 $X tilde.op "Expo"(lambda)$。求 $E[X | X > 1]$ 与 $op("Var")(X | X > 1)$。
  #cn[读题：条件是一个区间 $(1, oo)$。方法一老老实实算条件 PDF 再积分，练的是"除以 $Pr(A)$"和换元；方法二用无记忆性，一步到位。两种都要会：方法一适用于任何分布，方法二只在指数分布上成立。]
  #eng[
    Let $A = \{X > 1\}$. Then $Pr(A) = integral_1^oo lambda e^(-lambda x) dif x = e^(-lambda)$, so for $x > 1$,
    $ f_{X|A}(x) = frac(f_X (x), Pr(A)) = frac(lambda e^(-lambda x), e^(-lambda)) = lambda e^(-lambda (x-1)) . $

    Substituting $u = x - 1$,
    $ E[X|A] = integral_1^oo x lambda e^(-lambda (x-1)) dif x = integral_0^oo (u + 1) lambda e^(-lambda u) dif u = frac(1, lambda) + 1 . $

    Similarly,
    $ E[X^2|A] = integral_0^oo (u+1)^2 lambda e^(-lambda u) dif u = 1 + frac(2, lambda) + frac(2, lambda^2), $
    hence
    $ op("Var")(X|A) = E[X^2|A] - (E[X|A])^2 = 1 + frac(2, lambda) + frac(2, lambda^2) - (1 + frac(1, lambda))^2 = frac(1, lambda^2) . $

    Alternatively, by the memoryless property, $X - 1 | A tilde.op "Expo"(lambda)$. Therefore
    $E[X|A] = 1 + E[X] = 1 + 1/lambda$ and $op("Var")(X|A) = op("Var")(X) = 1/lambda^2$.
  ]
  #cn[*中文要点：*条件 PDF 的支撑从 $(0, oo)$ 变成 $(1, oo)$，形状不变、只是平移了 $1$——这正是"无记忆"的解析表现。#parbreak() 方差 $op("Var")(X|A)$ 不随平移改变，所以条件方差仍等于 $1/lambda^2$；错的写法是"期望变成 $1+1/lambda$，方差也跟着变"。]
]

#warn[最常见的错：把 $E[X|X>1]$ 写成 $E[X] = 1/lambda$。条件化会*改变分布*，期望当然会变。另一类错是忘记除以 $Pr(A)$，直接对 $x > 1$ 上的原 PDF 积分，结果得到一个大于 1 的"概率"。]

=== 5.2.4 例：用 LOTE 反解未知的条件期望

LOTE 不只能"正着算总期望"，还能在总期望已知时*反解*某一支的条件期望。这是期末很喜欢的小技巧。

#ex([用 LOTE 反解 $E[X | X <= 1]$])[
  设 $X tilde.op "Expo"(lambda)$，已知 $E[X] = 1/lambda$、$E[X|X>1] = 1 + 1/lambda$，求 $E[X | X <= 1]$。
  #cn[读题：把样本空间按 $\{X > 1\}$ 与 $\{X <= 1\}$ 分成两块，LOTE 是一个关于未知量 $E[X|X<=1]$ 的一次方程。这类题不用积分，只要 $Pr(A)$ 和另一支的条件期望。]
  #eng[
    Let $B = \{X <= 1\}$, so $Pr(B) = 1 - e^(-lambda)$. By LOTE,
    $ frac(1, lambda) = E[X] = E[X|A] Pr(A) + E[X|B] Pr(B) = (1 + frac(1, lambda)) e^(-lambda) + E[X|B](1 - e^(-lambda)) . $
    Solving for the unknown,
    $ E[X|B] = frac(1/lambda - (1 + 1/lambda) e^(-lambda), 1 - e^(-lambda)) . $
  ]
  #cn[验算：当 $lambda -> 0$ 时 $e^(-lambda) -> 1$，分子分母都趋于 0，用一次洛必达可验证结果趋于 $1/2$，符合"条件在 $[0,1]$ 上近似均匀"的直觉。]
]

=== 5.2.5 两个信封：为什么"条件"不能当"独立"

这是一个专门用来纠正直觉的悖论。两个信封，一个里的钱是另一个的两倍。你随机拿一个，设金额为 $X$，另一个为 $Y$。
表面上"$Y = 2X$ 或 $Y = X/2$，各一半"，于是

$ E[Y] = frac(1, 2) E[2X] + frac(1, 2) E[X/2] = frac(5, 4) E[X] > E[X] "。" $

同理把 $X$、$Y$ 互换又会得到 $E[X] > E[Y]$，矛盾。*错在哪？* 错在把 $E[2X | Y = 2X]$ 写成了 $E[2X]$。
事件 $\{Y = 2X\}$ 告诉你"$X$ 是较小的那个"，这本身就改变了 $X$ 的分布；正确的式子是

$ E[Y] = E[2X | Y = 2X] dot frac(1, 2) + E[X/2 | Y = X/2] dot frac(1, 2), $

而 $E[2X | Y = 2X] != 2 E[X]$。一句话：*条件期望里的"条件"不是"独立"，不能把条件事件当成没发生*。
这个坑在 2023 Q3(c) 里换了个马甲：$E[X|Y=2]$ 必须用 $Y=2$ 那一条对角线上的条件 PMF，不能直接用边缘 PMF。

== 5.3 给定随机变量的条件期望：$E[X|Y]$ 是一个随机变量

=== 5.3.1 定义：先算一个函数，再把这个函数作用在 $Y$ 上

对每个固定的 $y$，$E[X|Y=y]$ 是一个数。把它看成 $y$ 的函数，记

#fx[$g(y) = E[X | Y = y], quad E[X|Y] := g(Y)$]

#term("条件期望（给定随机变量）", "conditional expectation given a random variable") 就是 $g(Y)$。
它的含义可以想成一个*两阶段实验*：第一阶段抽 $Y = y$；第二阶段在 $Y = y$ 的条件分布下抽 $X$。
在第二阶段里 $y$ 是常数，所以 $E[X|Y=y]$ 是数；但第一阶段还没做，$Y$ 是随机的，所以 $g(Y)$ 是随机变量。

- 观测前：$E[X|Y]$ 是随机变量，有自己的分布、期望、方差；
- 观测后 $Y = y$：$E[X|Y]$ 结晶成数 $g(y)$。

#warn[考试写答案时必须区分记号：$E[X|Y]$ 是随机变量（可以写 $= (X+Y)/2$ 这种含 $Y$ 的式子），$E[X|Y=2]$ 是数（必须算出具体值）。阅卷时这两者写反，过程分直接没。]

=== 5.3.2 例：折棒问题（stick length）

#ex([折棒：$E[Y|X]$ 的分布、期望与方差])[
  一根长度 1 的棒子在 $X tilde.op "Unif"(0,1)$ 处折断。已知 $X = x$，再在 $[0, x]$ 上均匀地折一次，折点为 $Y$。
  求 $E[Y|X]$，并求 $E[E[Y|X]]$ 与 $op("Var")(E[Y|X])$。
  #cn[读题：$Y|X=x tilde.op "Unif"(0,x)$，所以条件期望是 $x/2$；把 $x$ 换成 $X$ 得 $X/2$。后两问是"对一个随机变量求期望/方差"，直接用 $X$ 的分布。]
  #eng[
    Given $X = x$, $Y$ is uniform on $[0, x]$, so $E[Y|X=x] = x/2$ and hence $E[Y|X] = X/2$.

    By Adam's law, $E[Y] = E[E[Y|X]] = E[X/2] = 1/4$. Also
    $ op("Var")(E[Y|X]) = op("Var")(X/2) = frac(1, 4) op("Var")(X) = frac(1, 4) dot frac(1, 12) = frac(1, 48) . $
  ]
  #cn[*中文要点：*这三问分别对应三种动作——"求函数"、"对函数求期望"（Adam）、"对函数求方差"。$E[Y|X]$ 的方差不为 0，正说明它是随机变量；若它是常数，方差会是 0。顺带可算 $op("Var")(Y) = E[X^2/12] + 1/48 = 7/144$，这就是 Eve 律。]
]

=== 5.3.3 Adam 律：$E[E[Y|X]] = E[Y]$

#term("Adam 律", "Adam's law")（也叫全期望公式的随机变量版本）：对任意随机变量 $X, Y$，

#fx[$E[E[Y|X]] = E[Y]$]

*一行证明（用 LOTUS）。* 令 $g(x) = E[Y|X=x]$。对 $g(X)$ 用 LOTUS，再把条件密度写成联合密度除以边缘密度：

$ E[g(X)] = integral g(x) f_X (x) dif x = integral integral y f_{Y|X}(y|x) dif y f_X (x) dif x = integral y integral f_{X,Y}(x,y) dif x dif y = integral y f_Y (y) dif y = E[Y] "。" $

三个等号分别是：LOTUS、条件密度定义、交换积分次序（把 $f_X$ 乘进内层）。离散情形把积分换成求和即可。
考场若时间紧，写"By Adam's law"并附这一行，足够满分。

*直觉：*先按 $X$ 分组求平均，再把各组的平均按组的大小加权平均，当然等于总平均。这也是"$E[Y|X]$ 是 $Y$ 在
$X$ 信息下的最优猜测，而猜测的平均值等于真值"的另一种说法。

#tip[Adam 律的三种用法：① 正着算 $E[Y]$（先条件、再平均）；② 反解某个条件期望（如 5.2.4）；③ 证明等式（把一边写成 $E[E[Z|X]]$ 再化）。考试里第三种最容易被忽略。]

=== 5.3.4 例：$E[X_1 | S_n] = S_n / n$（对称性套路）

#ex([iid 样本的部分和：$E[X_1 | X_1 + dots + X_n]$])[
  设 $X_1, dots, X_n$ 独立同分布，$S_n = X_1 + dots + X_n$。求 $E[X_1 | S_n]$。
  #cn[读题：直接算 $f_{X_1|S_n}$ 很麻烦；正确做法是"对称性 + 线性 + 取已知"三步。这个套路在 Q7、Q5 里都会以不同形式出现，必须背下来。]
  #eng[
    By symmetry, $E[X_1|S_n] = E[X_2|S_n] = dots = E[X_n|S_n]$, because the $X_i$ are identically distributed and $S_n$ is symmetric in them.

    By linearity of conditional expectation,
    $ sum_(i=1)^n E[X_i|S_n] = E[S_n|S_n] = S_n . $

    Since all $n$ terms on the left are equal, $n E[X_1|S_n] = S_n$, and therefore
    $ E[X_1|S_n] = frac(S_n, n) . $
  ]
  #cn[三个动作各占一步分：*对称性*说明 $n$ 个条件期望相等；*线性*把和放进条件期望；*取已知*把 $E[S_n|S_n]$ 写成 $S_n$。少写任何一句都会被扣过程分。]
]

=== 5.3.5 带额外条件的 Adam 律

有时已知的不止 $X$，还有 $Z$。这时有

#fx[$E[E[Y | X, Z] | Z] = E[Y|Z]$]

读法：*先把 $X$ 平均掉，保留 $Z$；再对 $Z$ 平均就回到 $E[Y]$*。这就是"条件期望的塔性质"。
在马尔可夫链（第 8 章）与鞅里会反复出现；本章只需知道它成立，且用法与 Adam 完全一样：
外层条件里出现过的变量，内层可以随便用。

=== 5.3.6 治"它是随机变量"这个恐惧：看一个具体分布

初学者最难受的一点是"$E[Y|X]$ 到底长什么样"。最有效的办法是把它当普通随机变量，*把它的分布画出来*。

#ex([$E[Y|X]$ 的分布：均匀先验 + 伯努利观测])[
  设 $X tilde.op "Unif"(0,1)$，给定 $X = x$ 时 $Y$ 服从参数为 $x$ 的伯努利分布，即 $Pr(Y = 1 | X = x) = x$。
  求 $E[Y|X]$ 的分布，并用 Adam 律与 Eve 律验算 $E[Y]$ 与 $op("Var")(Y)$。
  #cn[读题：$E[Y|X]$ 是"给定 $X$ 后 $Y$ 的平均"，伯努利的均值就是成功概率，所以 $E[Y|X] = X$。接下来把 $X$ 当成随机变量处理即可。]
  #eng[
    Since $Y | X = x$ is $op("Bernoulli")(x)$, $E[Y|X=x] = x$, hence $E[Y|X] = X tilde.op "Unif"(0,1)$. So
    $ E[Y] = E[E[Y|X]] = E[X] = 1/2 . $
    For the variance, $op("Var")(Y|X=x) = x(1-x)$, so $E[op("Var")(Y|X)] = E[X - X^2] = 1/2 - 1/3 = 1/6$, and
    $op("Var")(E[Y|X]) = op("Var")(X) = 1/12$. By Eve's law,
    $ op("Var")(Y) = 1/6 + 1/12 = 1/4 = p(1-p) quad "with" p = 1/2 , $
    which matches the marginal distribution $Y tilde.op "Bernoulli"(1/2)$.
  ]
  #cn[*中文要点：*这个例子里 $E[Y|X]$ 的分布是连续的（均匀），而 $Y$ 本身是离散的——这再次说明 $E[Y|X]$ 是*另一个*随机变量，
  不必和 $Y$ 同类型。$E[Y|X]$ 的取值范围也不同（$[0,1]$），把它当成"预测器输出"看就顺了。]
]

== 5.4 三条运算性质：取已知、丢独立、线性

条件期望之所以好算，是因为它几乎保留了普通期望的所有运算律，只多了一条"条件里的东西可以当常数"。

=== 5.4.1 取已知（taking out what is known）

#fx[$E[g(X) Y | X] = g(X) E[Y|X]$]

只要 $g(X)$ 在条件 $X$ 下是"已知的"，就可以像常数一样提到条件期望外面。特例：取 $Y = 1$ 得
$E[g(X)|X] = g(X)$——*$X$ 的函数在给定 $X$ 后没有不确定性*。

=== 5.4.2 丢独立（dropping what is independent）

若 $X$ 与 $Y$ 独立，则

#fx[$E[Y|X] = E[Y]$]

更一般地，若 $X$ 与 $Y$ 独立，则 $E[g(X)Y|X] = g(X) E[Y]$：先"丢独立"把 $Y$ 换成 $E[Y]$，再"取已知"把 $g(X)$ 提出来。

#warn["丢独立"的前提是*无条件独立*。若已知 $Z$ 后 $X$ 与 $Y$ 才独立（条件独立），那么 $E[Y|X,Z] = E[Y|Z]$，而不是 $E[Y]$。题目里出现"given $Z$"时，千万别把 $Z$ 也丢掉。]

=== 5.4.3 线性（linearity）

#fx[$E[Y_1 + Y_2 | X] = E[Y_1|X] + E[Y_2|X], quad E[a Y + b | X] = a E[Y|X] + b$]

线性*不需要独立性*，也不需要有相同的条件——这是它比"丢独立"更常用的原因。

=== 5.4.4 三个 30 秒小例

把三条性质放在一起用，复杂的条件期望可以在两行内化到最简。下面三个例子请当成"口算题"练：

#table(columns: (auto, 1.1fr, 1.1fr, auto), inset: (x: 5pt, y: 3pt),
  [序号], [已知], [求], [答案与理由],
  [①], [$X tilde.op "Unif"(0,1)$，$Y tilde.op "Expo"(2)$ 且独立], [$E[X^2 Y | X]$], [$X^2 dot 1/2$：丢独立得 $E[Y]=1/2$，取已知提出 $X^2$],
  [②], [同上], [$E[Y | X]$], [$1/2$：直接丢独立],
  [③], [$Y_1 = X^2$，$Y_2$ 与 $X$ 独立、$E[Y_2]=3$], [$E[Y_1 + Y_2 | X]$], [$X^2 + 3$：线性 + 取已知 + 丢独立],
)

还有一个"不用算"的：$E[X | X] = X$（取已知，$g(x)=x$、$Y=1$）；$E[X^2 | X] = X^2$。
这类式子在化简时经常出现，见到就划掉，不要展开。

#ex([三性质合练：$E[X^2 + 2 X Y | X]$])[
  设 $X, Y$ 为随机变量，$E[Y|X] = 2X$。求 $E[X^2 + 2 X Y | X]$。
  #cn[读题：线性拆成两项；第一项取已知，第二项取已知把 $2X$ 提出、剩下 $E[Y|X]$。]
  #eng[
    By linearity and taking out what is known,
    $ E[X^2 + 2 X Y | X] = X^2 + 2X E[Y|X] = X^2 + 2X dot 2X = 5X^2 . $
  ]
]

== 5.5 条件方差与 Eve 律：组内方差 + 组间方差

=== 5.5.1 条件方差的定义与计算公式

#term("条件方差", "conditional variance") 是"在给定 $X$ 后，$Y$ 还剩下多少波动"：

#fx[$op("Var")(Y|X) = E[(Y - E[Y|X])^2 | X] = E[Y^2|X] - (E[Y|X])^2$]

和普通方差一样，计算时永远用右边那个"平方的期望减期望的平方"。注意 $op("Var")(Y|X)$ 也是*随机变量*：
$X$ 不同，剩下的波动也不同。

=== 5.5.2 Eve 律及其三行证明

#term("Eve 律", "Eve's law")（全方差公式，law of total variance）：

#fx[$op("Var")(Y) = E[op("Var")(Y|X)] + op("Var")(E[Y|X])$]

*证明。* 记 $g(X) = E[Y|X]$，并反复用 Adam 律 $E[E[Z|X]] = E[Z]$：

$ E[op("Var")(Y|X)] = E[E[Y^2|X] - g^2(X)] = E[Y^2] - E[g^2(X)] "，" $

$ op("Var")(E[Y|X]) = op("Var")(g(X)) = E[g^2(X)] - (E[g(X)])^2 = E[g^2(X)] - (E[Y])^2 "。" $

两式相加，$-E[g^2(X)]$ 与 $+E[g^2(X)]$ 抵消，剩下 $E[Y^2] - (E[Y])^2 = op("Var")(Y)$。

=== 5.5.3 怎么读：组内方差 + 组间方差

把 $X$ 想成"组别"，$Y$ 想成"组内的观测值"：

- $E[op("Var")(Y|X)]$：*组内方差*先按组算，再对各组求平均——"同一组内部有多散"；
- $op("Var")(E[Y|X])$：*组间方差*——"各组的平均值彼此差多远"。

Eve 律说：*总波动 = 组内波动的平均 + 组均值的波动*。这解释了为什么"分层"能降方差：
如果组间差异很大而组内很整齐，那么只要知道组别，剩下的不确定性就很小。

#ex([数值例：两个班的成绩])[
  某年级 60% 的学生在 A 班、40% 在 B 班。A 班成绩均值 70、方差 100；B 班均值 80、方差 100。
  令 $Y$ 为任取一名学生的成绩、$X$ 为班级。求 $op("Var")(Y)$。
  #cn[读题：已知的是"给定班级后"的均值与方差，正是 Eve 律的输入。先算总均值，再分别算组内平均与组间方差。]
  #eng[
    The overall mean is $E[Y] = 0.6 dot 70 + 0.4 dot 80 = 74$. The within-group variance is
    $ E[op("Var")(Y|X)] = 0.6 dot 100 + 0.4 dot 100 = 100 , $
    and the between-group variance is
    $ op("Var")(E[Y|X]) = 0.6(70 - 74)^2 + 0.4(80 - 74)^2 = 0.6 dot 16 + 0.4 dot 36 = 24 . $
    Hence, by Eve's law, $op("Var")(Y) = 100 + 24 = 124$.
  ]
  #cn[检查：直接算 $E[Y^2] = 0.6(100 + 4900) + 0.4(100 + 6400) = 5600$，减去 $74^2 = 5476$ 得 124，一致。]
]

=== 5.5.4 例：混合分布（指示变量版）

#ex([混合模型：$X = (1-I)Y$ 的均值与方差])[
  某设备每天以概率 $alpha$ 停机（$I = 1$），否则正常工作。正常工作时当天的告警数 $Y tilde.op "Pois"(lambda)$，
  停机时告警数为 0。令 $X$ 为当天告警数，求 $E[X]$ 与 $op("Var")(X)$。
  #cn[读题：$X = (1-I)Y$，$I$ 与 $Y$ 独立。先写 $E[X|I]$、$op("Var")(X|I)$，再用 Adam 与 Eve。这是"零膨胀"模型，也是作业 7 P3 的原型。]
  #eng[
    Given $I = 1$, $X = 0$, so $E[X|I=1] = 0$ and $op("Var")(X|I=1) = 0$. Given $I = 0$, $X = Y$, so
    $E[X|I=0] = lambda$ and $op("Var")(X|I=0) = lambda$. Hence
    $ E[X|I] = (1-I)lambda, quad op("Var")(X|I) = (1-I)lambda . $

    By Adam's law, $E[X] = E[(1-I)lambda] = (1-alpha)lambda$. By Eve's law,
    $ op("Var")(X) = E[(1-I)lambda] + op("Var")((1-I)lambda) = (1-alpha)lambda + lambda^2 alpha(1-alpha) . $
  ]
  #cn[*中文要点：*方差比均值大出 $lambda^2 alpha(1-alpha)$，这部分正是"停不停机"这个组间差异贡献的。若误以为 $X tilde.op "Pois"((1-alpha)lambda)$，就会漏掉这一项——作业 7 P3(c) 考的就是这个。]
]

=== 5.5.5 一个副产品：信息越多，方差越小

把 Eve 律的两项看成"剩余不确定性"与"已被解释的波动"，立刻得到一个常用结论：

#fx[$op("Var")(Y) >= op("Var")(E[Y|X]), quad upright("等号当且仅当 ") Y upright(" 是 ") X upright(" 的函数")$]

因为 $E[op("Var")(Y|X)] >= 0$。这句话的直观版本是：*知道得越多，剩下的方差越小*——$op("Var")(E[Y|X])$ 就是"用 $X$ 能解释的那部分方差"。
在统计里它被称为"可解释方差"，$R^2$ 的定义就用它：$R^2 = op("Var")(E[Y|X])/op("Var")(Y)$。二元正态时
$R^2 = rho^2$，这与 5.8.2 的 $"MSE" = sigma_Y^2 (1-rho^2)$ 是同一件事的两种写法（解释掉的 $rho^2$ 与剩下的 $1-rho^2$ 相加为 1）。

== 5.6 首步分析与模式匹配：为什么 HH 比 HT 难等

=== 5.6.1 问题的提法

独立抛一枚硬币，每次正面概率 $p$、反面概率 $q = 1-p$。*首次出现某个指定模式*需要抛多少次？
记 $T_"HH"$ 为首次出现连续两个正面所需的次数、$T_"HT"$ 为首次出现"正后接反"所需的次数。直觉上两个模式一样长，
等待时间应该一样；但事实是 $E[T_"HT"] = 1/p + 1/q$，$E[T_"HH"] = (1+p)/p^2$，在 $p = q = 1/2$ 时分别是
*4 次*与*6 次*。这一节用三种方法算它，并解释这个反直觉的差距从哪来。

#fig("pattern_hh", "首次出现 HH 的状态转移：从 start 出发，出现 H 进入状态 H；在 H 上再来一个 H 就成功，来一个 T 则退回（因为末尾的 H 已经作废）。", w: 46%)

=== 5.6.2 方法一：首步分析（状态方程）

#term("首步分析", "first-step analysis") 的思路：把"还要等多久"按*当前已经积累的后缀*分成几个状态，
对第一步（下一次抛掷）用 LOTE，得到一个关于未知期望的线性方程组。

对 HH，只有两个状态：$e_0$ = 手上没有可用的 H 时的剩余期望（初始状态），$e_H$ = 手上正好有一个 H 时的剩余期望。则

$ e_0 = 1 + p e_H + q e_0, quad e_H = 1 + p dot 0 + q e_0 "。" $

第一式：无论如何先抛一次（$+1$）；抛出 H 进入状态 $H$，抛出 T 留在原状态。第二式：抛出 H 立刻成功（剩余 0），
抛出 T 则末尾的 H 作废、退回初始状态。解这个二元一次方程组：

$ e_0 (1 - q) = 1 + p e_H, quad e_H = 1 + q e_0 => e_0 = (1 + p)/p^2 "。" $

代入 $p = q = 1/2$ 得 $e_0 = 6$。*这套"设未知数 + 对第一步条件化"的写法就是首步分析的标准格式*，
第 8 章马尔可夫链的 $E[T]$ 方程与它一模一样，只是状态更多。

对 HT 用同样的两状态法：$e_0 = 1 + p e_H + q e_0$，$e_H = 1 + p e_H + q dot 0$（抛出 H 仍停在 $H$，抛出 T 立刻成功）。
由第二式 $e_H = 1/(1-p) = 1/q$，代回得

$ e_0 = 1/p + 1/q "。" $

$p = q = 1/2$ 时 $e_0 = 4$。注意两个方程组的差别只在"失败后回到哪个状态"：HT 在 $H$ 上抛出 H 是*原地不动*，
而 HH 在 $H$ 上抛出 T 是*退回原点*——这一点差别就是 4 与 6 的全部来源。

=== 5.6.3 方法二：几何分解（只对 HT 干净）

HT 可以拆成两段独立的等待：先等第一个 H，再等第一个 T。

#fx[$T_"HT" = W_1 + W_2, quad W_1 tilde.op "Geom"(p), quad W_2 tilde.op "Geom"(q), quad W_1 " 与 " W_2 " 独立"$]

这里 $W_1$ 数的是"抛到第一个 H 为止的次数"（含这次 H），$W_2$ 数的是"此后抛到第一个 T 为止的次数"。
两段之所以独立，是因为每一次抛掷都与历史无关（independent trials），第一段结束时手里是 H，第二段从零开始等 T，互不影响。
于是由线性

$ E[T_"HT"] = frac(1, p) + frac(1, q) "。" $

*为什么这个分解不能照搬到 HH？* 若照抄写成"先等第一个 H（均值 $1/p$），再等下一个 H（均值 $1/p$）"，会得到 $2/p = 4$，
比真值 6 小。错因：第二段等到的那个 H *未必紧挨着第一个 H*。中间若夹了 T，第一个 H 就作废了，第二段白等。
换句话说，HH 的两段在"是否衔接"上耦合，不独立；HT 没有这个问题，因为 T 出现时前面的 H 依然有效（模式已经完成）。

#warn["$E[T] = 1/p + 1/p$ 是本章最经典的高频错解。凡是模式内部有*自重叠*（HH、HHH、HTH 这类首尾能对上自身前缀的），
几何分解都会低估期望。判断标准：写完分解式后问一句"第二段开始时，第一段的成果还在不在？"]

=== 5.6.4 方法三：对"第一个 H 之前有几个 T"条件化

第三种算法完全不设状态方程，只用 LOTE 和对几何分布的熟悉。设 $K$ 为第一个 H 之前出现的 T 的个数，则
$Pr(K = k) = q^k p$，且 $E[K] = q/p$。给定 $K = k$，前 $k+1$ 次已经确定（$k$ 个 T 加一个 H），
从第 $k+2$ 次起重新面对"手上有一个 H"的局面，其剩余期望就是 $e_H$。所以

$ E[T_"HH"] = E[K] + 1 + e_H = q/p + 1 + (1 + q e_0) "，" $

再用 $e_0 = E[T_"HH"]$ 自指，解出 $e_0(1-q) = q/p + 2$，即 $e_0 = (q/p + 2)/p = (1+p)/p^2$，与方法一一致。
这一路的优点是*只用 LOTE 和几何分布*，不需要联立方程；缺点是"$e_H$ 又含 $e_0$"这一步要想清楚，
属于"条件化 + 递推"的混合手法。

#tip[三种方法的选择：题目给"状态图"或问"期望几步到达"→首步分析；模式形如 $H T$（无自重叠）→几何分解最快；
模式有自重叠且只要一个数 →可以硬算首步分析，或记下面的速算表。]

=== 5.6.5 常用模式的期望（公平硬币，$p = 1/2$）

#table(columns: (auto, auto, 1.5fr), inset: (x: 6pt, y: 3pt),
  [模式], [$E[T]$], [说明],
  [$H T$], [4], [两段独立几何，$2 + 2$],
  [$T H$], [4], [同上，对称],
  [$H H$], [6], [$2^2 + 2^1 = 6$，有一次自重叠],
  [$H H T$], [8], [无自重叠，$2^3$],
  [$T H H$], [8], [无自重叠],
  [$H T H$], [10], [$2^3 + 2^1$，长度 1 的自重叠],
  [$H H H$], [14], [$2^3 + 2^2 + 2^1$，两级自重叠],
)

*速算口诀（只用于验算，答题仍要写方程）：* 对公平硬币，长度 $m$ 的模式

#fx[$E[T] = 2^m + sum_(k in "自重叠长度") 2^k$]

"自重叠"指模式的一个真前缀恰好等于它的一个真后缀，$k$ 是这个前缀的长度。例：$H H H$ 的前缀 $H H$ 等于后缀 $H H$（$k=2$）、
前缀 $H$ 等于后缀 $H$（$k=1$），故 $8 + 4 + 2 = 14$；$H T H$ 只有 $k=1$（前缀 $H$ = 后缀 $H$），故 $8+2=10$；
$H H T$ 没有非空的自重叠，故 $8$。这条口诀与首步分析的方程组等价，可用来检查方程有没有列错。

#ex([变体练习：偏硬币下的 $H H$])[
  设 $p = 0.6$。求 $E[T_"HH"]$ 与 $E[T_"HT"]$，并比较大小。
  #cn[读题：直接代公式，但要会写方程。$q = 0.4$。]
  #eng[
    For $H H$: $e_0 = 1 + 0.6 e_H + 0.4 e_0$ and $e_H = 1 + 0.4 e_0$, giving
    $ e_0 = frac(1 + p, p^2) = frac(1.6, 0.36) = 40/9 approx 4.44 . $
    For $H T$: $e_0 = 1/p + 1/q = 1/0.6 + 1/0.4 = 5/3 + 5/2 = 25/6 approx 4.17$.
    So $E[T_"HT"] < E[T_"HH"]$ still holds.
  ]
  #cn[*中文要点：*注意这个例子里 $E[T_"HT"] < E[T_"HH"]$ 并不是永远成立。比较 $1/(p q)$ 与 $(1+p)/p^2$ 得临界值 $p = (sqrt(5)-1)/2 approx 0.618$：$p$ 小于它时 $H T$ 更快，$p$ 大于它时反过来——因为此时 T 太稀有，等一个 T 反而比等两个 H 更费时。$p -> 1$ 时两者都趋于 1。]
]

=== 5.6.6 三状态方程：$H T H$ 怎么写

模式更长时状态会变多，但列方程的原则不变：*状态 = 当前已经匹配上的模式前缀*。以公平硬币下的 $H T H$ 为例，状态有三个：
$0$（什么都没匹配上）、$H$（末尾是 H）、$H T$（末尾是 HT）。注意 $H T$ 这个状态无法用"末尾一个字符"表示，必须记两个。

#eng[
  Let $e_0, e_H, e_(H T)$ be the expected additional tosses from each state. From state $H T$, an $H$ finishes the pattern
  while a $T$ destroys the progress and returns to state $0$:
  $ e_(H T) = 1 + q e_0 . $
  From state $H$, an $H$ keeps us in state $H$, while a $T$ moves us to $H T$:
  $ e_H = 1 + p e_H + q e_(H T) . $
  From the start, an $H$ enters state $H$ and a $T$ leaves us at state $0$:
  $ e_0 = 1 + p e_H + q e_0 . $
  With $p = q = 1/2$: $e_(H T) = 1 + e_0/2$, then $e_H = 3 + e_0/2$, then $e_0 = 2 + e_H = 5 + e_0/2$, giving $e_0 = 10$.
]

#cn[*中文要点：*三个方程一律"先抛一次（+1），再按抛出的结果跳到哪个状态"。$H T$ 状态下抛出 T 之所以回 $0$，
是因为此时末尾是 "H T T"，而 $T$、$T T$ 都不是 $H T H$ 的前缀——没有可以保留的进展。
整条模式 $H T H$ 有一个长度 $1$ 的自重叠（前缀 $H$ = 后缀 $H$，见 5.6.5 的速算口诀），所以它的期望 $10$ 介于完全无重叠的
$H H T$（$8$）与重叠最多的 $H H H$（$14$）之间。$H H$ 的失败状态能保留一个 $H$，这就是它只要 $6$ 次的原因。]

== 5.7 随机和：$S = X_1 + dots + X_N$

=== 5.7.1 模型与两个公式

#term("随机和", "random sum") 指项数本身也是随机变量的和：

#fx[$S = X_1 + X_2 + dots + X_N, quad N in {0, 1, 2, dots}$]

标准假设：$N$ 与序列 $(X_1, X_2, dots)$ 独立，各 $X_i$ 独立同分布，$E[X_i] = mu$、$op("Var")(X_i) = sigma^2$。
则

#fx[$E[S] = E[N] dot mu, quad op("Var")(S) = E[N] sigma^2 + op("Var")(N) mu^2$]

两个公式都来自"先对 $N$ 条件化"：给定 $N = n$，$S$ 就是 $n$ 个独立同分布变量之和，均值和方差都是现成的。
再把 $N$ 平均掉即可。注意方差公式里*两项都不能省*：第一项是"每个 $X$ 自己的波动"，第二项是"项数 $N$ 的波动"。

=== 5.7.2 推导（考试可直接默写这两行）

#eng[
  Condition on $N = n$. Then $S = X_1 + dots + X_n$ with $n$ fixed, so
  $ E[S|N=n] = n mu, quad op("Var")(S|N=n) = n sigma^2 . $
  Hence $E[S|N] = N mu$, $op("Var")(S|N) = N sigma^2$, and $op("Var")(E[S|N]) = mu^2 op("Var")(N)$.
  By Adam's law and Eve's law,
  $ E[S] = E[N mu] = mu E[N], quad op("Var")(S) = E[N sigma^2] + op("Var")(N mu) = sigma^2 E[N] + mu^2 op("Var")(N) . $
]

#warn[三个常见遗漏：① 忘了 $N$ 与 $X_i$ 独立就用 $E[S|N] = N mu$；② 方差只写第一项 $E[N]sigma^2$（漏掉"项数波动"）；
③ 把 $op("Var")(S|N)$ 写成 $N^2 sigma^2$（在给定 $N = n$ 后 $n$ 是常数，方差是 $n sigma^2$ 而不是 $n^2 sigma^2$）。]

=== 5.7.3 例：复合泊松与"等车"两种典型场景

#ex([复合泊松：一天收到的请求数])[
  某服务器一天的请求数 $N tilde.op "Pois"(4)$，每个请求的处理时间 $X_i$ 独立且 $X_i tilde.op "Expo"(2)$（单位：秒），
  $N$ 与 $X_i$ 独立。求一天总处理时间 $S$ 的均值与方差。
  #cn[读题：$mu = 1/2$、$sigma^2 = 1/4$、$E[N] = op("Var")(N) = 4$。直接代随机和公式。]
  #eng[
    $ E[S] = E[N] mu = 4 dot frac(1, 2) = 2, $ and
    $ op("Var")(S) = E[N] sigma^2 + op("Var")(N) mu^2 = 4 dot frac(1, 4) + 4 dot frac(1, 4) = 1 + 1 = 2 . $
  ]
  #cn[两个 1 恰好相等是泊松 + 指数（均值和方差相配）的巧合，一般情形两项不等。若题目问"总时间超过 5 秒的概率"，
  本课程范围内不要用正态近似硬算（$N$ 小时不成立），考试只考均值方差。]
]

#ex([等车问题：随机和视角])[
  公交车按间隔 $X_i tilde.op "Expo"(lambda)$ 依次到站，你在随机时刻到达。设 $N$ 为你到达前已经过站的车辆数。
  求你在站台等待的时间 $W$ 的期望。
  #cn[读题：这是"检查悖论"的味道——随机到达会让你更可能落在一个长间隔里。用随机和公式能看出"平均等待"与"平均间隔"的关系。]
  #eng[
    Given $N = n$, the residual waiting time $W$ satisfies $W = X_(n+1) - ("elapsed time")$, and by the memoryless
    property of the exponential distribution the residual time is again $op("Expo")(lambda)$ regardless of how much time
    has already passed: $E[W|N=n] = 1/lambda$. Hence $E[W] = E[N] dot (1/lambda)$ does not depend on $N$, and
    $E[W] = 1/lambda$ — the same as the mean interarrival time.
  ]
  #cn[*中文要点：*指数分布的无记忆性把"已经等了多久"抹掉了，所以答案与到达时刻无关。对一般分布，随机到达的平均等待是
  $E[X^2]/(2E[X])$，会比 $E[X]$ 大——这正是"公交总是来得慢"的数学解释，第 6 章会用不等式再提一次。]
]

== 5.8 最优预测：$E[Y|X]$ 为什么是 MMSE

=== 5.8.1 一句话结论与一行证明

#term("最小均方误差预测", "minimum mean squared error, MMSE")：在所有 $X$ 的函数 $g$ 中，使

#fx[$"MSE"(g) = E[(Y - g(X))^2]$]

最小的那个是 $g^*(X) = E[Y|X]$，最小值为 $E[op("Var")(Y|X)]$。

*一行证明（考试写这三步足够）。* 对任意 $g$，在给定 $X$ 的条件下把平方展开：

$ E[(Y - g(X))^2 | X] = op("Var")(Y|X) + (E[Y|X] - g(X))^2 "。" $

（这一步就是把 $Y - g(X)$ 写成 $(Y - E[Y|X]) + (E[Y|X] - g(X))$，交叉项的条件期望为 0，因为给定 $X$ 后
$E[Y|X] - g(X)$ 是常数。）两边再取期望，用 Adam 律：

$ "MSE"(g) = E[op("Var")(Y|X)] + E[(E[Y|X] - g(X))^2] >= E[op("Var")(Y|X)] "，" $

等号当且仅当 $g(X) = E[Y|X]$（几乎必然）。第一项与 $g$ 无关，第二项非负——这就是全部证明。

*怎么记：* 条件期望把 $Y$ 拆成"可解释部分 $E[Y|X]$"与"不可解释部分 $Y - E[Y|X]$"，两部分在给定 $X$ 下不相关，
所以均方误差也正好拆成"不可解释的方差"加"猜偏了的平方"。预测得再好，也消不掉 $E[op("Var")(Y|X)]$。

=== 5.8.2 线性最小均方误差（LLSE）

若把候选限制在*线性函数* $g(x) = a + b x$ 里（实际中常常只知道均值、方差、相关系数，不知道联合分布），
最优解是

#fx[$L[Y|X] = mu_Y + rho frac(sigma_Y, sigma_X)(X - mu_X), quad "MSE" = sigma_Y^2 (1 - rho^2)$]

其中 $rho = op("Corr")(X,Y) = op("Cov")(X,Y)/(sigma_X sigma_Y)$。推导就是对 $a, b$ 求二次函数的最小值
（令两个偏导为 0），结果是一个正定二次型，所以驻点即全局最小。三个可直接背的结论：

+ 斜率 $b^* = frac(op("Cov")(X,Y), op("Var")(X))$，等价于 $rho sigma_Y /\ sigma_X$；
+ 残差 $Y - L[Y|X]$ 与 $X$ 不相关（正交性），且 $E[Y - L[Y|X]] = 0$；
+ $rho = plus.minus 1$ 时 $Y$ 与 $X$ 几乎必然线性相关，$"MSE" = 0$；$rho = 0$ 时最优线性预测退化为常数 $mu_Y$。

*推导（了解即可，但很好记）。* 记 $F(a, b) = E[(Y - a - b X)^2]$，把它展开成关于 $a, b$ 的二次函数，令两个偏导为 $0$：

#fx[$a + b E[X] = E[Y], quad a E[X] + b E[X^2] = E[X Y]$]

第一式给出 $a = mu_Y - b mu_X$；代入第二式，用 $op("Cov")(X,Y) = E[X Y] - mu_X mu_Y$ 与 $op("Var")(X) = E[X^2] - mu_X^2$ 化简，
得 $b = op("Cov")(X,Y)/op("Var")(X)$。二阶偏导组成的矩阵正是协方差矩阵的两倍（正定），所以这个驻点是*全局最小*。
把 $a, b$ 代回 $F$，整理即得 $"MSE" = sigma_Y^2 (1 - rho^2)$。

正交性也顺带得到：$E[Y - L[Y|X]] = 0$ 且 $E[X (Y - L[Y|X])] = 0$——残差与 $1$ 和 $X$ 都不相关。这正是"线性投影"的几何含义：
$L[Y|X]$ 是 $Y$ 在 $\{1, X\}$ 张成的平面上的正交投影，所以残差垂直于这个平面。

=== 5.8.3 二元正态：MMSE 恰好是线性的

若 $(X, Y)$ 二元正态，则条件分布仍为正态，且

#fx[$Y | X = x tilde.op N(mu_Y + rho frac(sigma_Y, sigma_X)(x - mu_X), thin sigma_Y^2 (1 - rho^2))$]

于是

#fx[$E[Y|X] = L[Y|X], quad op("Var")(Y|X) = sigma_Y^2 (1 - rho^2) quad upright("independent of ") x$]

两个要点：① 正态情形下"最优"与"最优线性"是同一个东西，所以只要题目说二元正态，直接套线性公式即可；
② 条件方差是*常数*（不随 $x$ 变），这叫同方差；非正态时 $op("Var")(Y|X)$ 一般是 $x$ 的函数。

#ex([Q4(d) 变体：二元正态的 $E[Y|X]$ 与 $op("Var")(Y|X)$])[
  #tag[必考] 设 $(X,Y)$ 二元正态，$mu_X = 1$、$mu_Y = -1$、$sigma_X = 2$、$sigma_Y = 3$、$rho = 1/2$。
  求 $E[Y|X]$ 与 $op("Var")(Y|X)$。
  #cn[读题：直接套公式。先算斜率 $rho sigma_Y /\ sigma_X = (1/2)(3/2) = 3/4$，再算截距 $mu_Y - b mu_X$。]
  #eng[
    The slope is $rho sigma_Y / sigma_X = (1/2)(3/2) = 3/4$, so
    $ E[Y|X] = mu_Y + frac(3, 4)(X - mu_X) = -1 + frac(3, 4)(X - 1) = frac(3, 4) X - frac(7, 4) . $
    The conditional variance is constant:
    $ op("Var")(Y|X) = sigma_Y^2 (1 - rho^2) = 9 (1 - 1/4) = 27/4 . $
  ]
  #cn[验算：$rho = 0$ 时 $E[Y|X] = mu_Y = -1$、$op("Var")(Y|X) = sigma_Y^2 = 9$；$|rho| -> 1$ 时条件方差趋于 0，说明 $Y$ 几乎被 $X$ 决定。]
]

#warn[非正态时*不要*套线性公式当 MMSE。反例：$X tilde.op "Unif"(-1,1)$、$Y = X^2$，则 $op("Cov")(X,Y) = E[X^3] = 0$，
线性预测退化为 $mu_Y$，但 $E[Y|X] = X^2$ 的预测要好得多。$rho = 0$ 只说明"没有线性关系"，不说明"独立"。]

=== 5.8.4 与卡尔曼滤波的一句话联系

第 8 章之后的卡尔曼滤波，本质是"二元正态条件化"的递归版：状态 $X_t$ 与观测 $Y_t$ 联合正态时，
$E[X_t | "观测"]$ 可以递推地写成"预测值 + 增益 $times$ 新息"，其中增益就是 $rho sigma_Y /\ sigma_X$ 的矩阵版本。
本课程只要求知道*它是 MMSE 的递推实现*，不要求推导。


== 5.9 真题五连击（2023 期末，数值全部改写）

下面五题对应 2023 卷的 Q3(c)、Q4(d)、Q5、Q6、Q7，是本章在期末卷上的全部落点，合计约 40 分。每题的结构都是
"*识别特征 → 选公式 → 写出完整解答*"。数值我都换过（原卷的数字见第 9 章的全解），但方法的每一步与原卷完全一致，
所以请把它们当成"换个数字就能直接抄"的模板。

#table(columns: (auto, auto, 1.3fr, 1.4fr), inset: (x: 5pt, y: 3pt),
  [原题], [分值], [题目特征], [第一反应],
  [Q3(c)], [5], [离散联合 PMF，问 $E[X|Y=2]$ 与条件方差], [先算 $p_Y(2)$，再在这条线上归一化],
  [Q4(d)], [5], [二元正态，给 $mu, sigma, rho$ 问 $E[Y|X]$, $op("Var")(Y|X)$], [直接套 $mu_Y + rho sigma_Y (X-mu_X)/sigma_X$],
  [Q5], [10], [先验正态 + 正态噪声，问后验 / MAP / MMSE], [精度相加，后验仍是正态],
  [Q6], [10], [独立指数，条件在"都超过阈值"与"谁最小"], [无记忆性 + 条件独立；最小值用积分],
  [Q7], [10], [iid 指数，条件在和 $X+Y$ 上], [条件分布是均匀，套 $s/2$、$s^2/3$],
)

=== 5.9.1 Q7：条件在 $X + Y$ 上（iid 指数）

#ex([Q7 变体：$E[X | X+Y]$ 与 $E[X^2 | X+Y]$])[
  #tag[必考] 设 $X, Y$ 独立同分布，均服从 $"Expo"(lambda)$，取 $lambda = 2$。令 $S = X + Y$。
  已知 $S = 5$，求 $E[X|S=5]$、$E[X^2|S=5]$ 与 $op("Var")(X|S=5)$；并写出随机变量 $E[X|S]$ 与 $op("Var")(X|S)$。
  #cn[读题：同 rate 的指数变量，条件在"和"上之后退化成*均匀分布*——这是本课程最漂亮的一个结论，考场上直接用它省掉全部积分。先求条件密度，再算两个矩。]
  #eng[
    *Step 1: conditional density.* For $0 < x < s$, the joint density is $f_{X,Y}(x, s-x) = lambda^2 e^(-lambda s)$, which does
    not depend on $x$; and $S tilde.op "Gamma"(2, lambda)$ has density $f_S (s) = lambda^2 s e^(-lambda s)$. Hence
    $ f_{X|S}(x|s) = frac(f_{X,Y}(x, s - x), f_S (s)) = frac(1, s), quad 0 < x < s , $
    i.e. $X | S = s tilde.op "Unif"(0, s)$.

    *Step 2: the two moments.* For $X tilde.op "Unif"(0, s)$,
    $ E[X|S=s] = frac(s, 2), quad E[X^2|S=s] = frac(s^2, 3), quad op("Var")(X|S=s) = frac(s^2, 3) - frac(s^2, 4) = frac(s^2, 12) . $

    *Step 3: plug in $s = 5$ and replace $s$ by $S$.*
    $ E[X|S=5] = 5/2, quad E[X^2|S=5] = 25/3, quad op("Var")(X|S=5) = 25/12 , $
    and as random variables, $E[X|S] = S/2$, $op("Var")(X|S) = S^2/12$.
  ]
  #cn[三个必须写出的细节：① 联合密度*不含 $x$*，所以条件密度是常数（均匀）；② $S$ 的边缘密度不能漏掉 $Gamma$ 的
  $lambda^2 s$ 因子；③ 最后一步"把 $s$ 换成 $S$"就是随机变量的定义，别忘了。\
  验算：$E[X|S] + E[Y|S] = S/2 + S/2 = S$，用"对称性 + 取已知"也能得到 $E[X|S] = S/2$（5.3.4 的套路），两条路答案一致。]
]

#tip[若 $X, Y$ 的 rate 不同（$lambda_1 != lambda_2$），条件分布不再是均匀，而是一个"截断指数"：
$f_{X|S}(x|s) prop lambda_1 e^(-lambda_1 x) lambda_2 e^(-lambda_2 (s-x))$，$0 < x < s$。积分时把 $e^(-(lambda_1 - lambda_2) x)$ 凑出来即可。
考试只考同 rate 的均匀情形，但知道一般形式能防止"无脑套 $s/2$"。]

=== 5.9.2 Q6：三个独立指数（条件在"都超阈值"与"谁最小"）

#ex([Q6(a) 变体：$E[X_1 + X_2 + X_3 | X_1 > 1, X_2 > 2, X_3 > 3]$])[
  #tag[必考] 设 $X_1, X_2, X_3$ 相互独立，$X_i tilde.op "Expo"(lambda_i)$，其中 $lambda_1 = 1/2$、$lambda_2 = 1/4$、$lambda_3 = 1/4$。
  求 $E[X_1 + X_2 + X_3 | X_1 > 1, X_2 > 2, X_3 > 3]$。
  #cn[读题：条件是一个"联合事件"。关键是先证*条件独立*：给定 $X_i > a_i$ 之后，三个变量的条件密度还是乘积形式，所以可以逐项算。再逐项用无记忆性。]
  #eng[
    Let $A = \{X_1 > 1, X_2 > 2, X_3 > 3\}$. Because the $X_i$ are independent, $Pr(A) = product_i Pr(X_i > a_i)$, and the
    conditional joint density factorizes:
    $ f(x_1, x_2, x_3 | A) = product_(i=1)^3 frac(lambda_i e^(-lambda_i x_i), Pr(X_i > a_i)) , quad x_i > a_i . $
    So, conditionally on $A$, the three variables are still independent, and by linearity
    $ E[sum_i X_i | A] = sum_i E[X_i | X_i > a_i] . $
    By the memoryless property, $X_i - a_i | \{X_i > a_i\} tilde.op "Expo"(lambda_i)$, hence $E[X_i|X_i > a_i] = a_i + 1/lambda_i$.
    Therefore
    $ E[sum_i X_i | A] = (1 + 2) + (2 + 4) + (3 + 4) = 3 + 6 + 7 = 16 . $
  ]
  #cn[错解警示：直接写 $E[sum X_i | A] = sum E[X_i] = 2 + 4 + 4 = 10$ 是*漏掉了条件*。条件化把每个变量的期望各抬高了
  $a_i$，本题少算 6。另一类错是只对"被条件的那一项"用无记忆性、其余项照抄边缘期望——三组条件彼此不干扰，每一项都要抬。]
]

#ex([Q6(b) 变体：第一个变量是最小值的概率])[
  #tag[必考] 同上的三个变量（$lambda_1 = 2$, $lambda_2 = 3$, $lambda_3 = 5$ 的版本），求 $P(X_1 = min(X_1, X_2, X_3))$。
  #cn[读题："第一个最小"= 对 $X_1$ 的取值积分，其余两个都要大于它。连续型不必担心并列，所以直接把"大于"写成概率。]
  #eng[
    Condition on $X_1 = x$: the other two must exceed $x$, so by independence
    $ P(X_1 = min) = integral_0^oo f_(X_1)(x) Pr(X_2 > x) Pr(X_3 > x) dif x = integral_0^oo lambda_1 e^(-lambda_1 x) e^(-(lambda_2 + lambda_3)x) dif x . $
    Combining the exponents and integrating,
    $ P(X_1 = min) = frac(lambda_1, lambda_1 + lambda_2 + lambda_3) = frac(2, 2 + 3 + 5) = 1/5 . $
  ]
  #cn[*中文要点：*结果与其余两个变量的具体 rate 无关，只看三者之和——所以"谁最小"的概率就是"谁的 rate 占的份额"。
  三个概率相加 $2/10 + 3/10 + 5/10 = 1$，可以当验算。若题目改问"最小值是多少"，那是另一个问题：$min$ 服从
  $"Expo"(lambda_1 + lambda_2 + lambda_3)$，期望 $1/10$，与本题不要混。]
]

=== 5.9.3 Q5：正态先验 + 正态噪声 = 正态后验（MAP 与 MMSE）

#ex([Q5 变体：后验、MAP、MMSE 三个数])[
  #tag[必考] 设未知参数 $X tilde.op N(1, 1)$。给定 $X = x$，观测 $Y_1, dots, Y_4$ 独立同分布，$Y_i | X = x tilde.op N(x, 4)$。
  记 $macron(Y) = (Y_1 + dots + Y_4)/4$。求后验分布 $X | macron(Y)$、MAP 估计与 MMSE 估计。
  #cn[读题：正态-正态共轭。两条路都行：写联合密度配方，或者用"精度相加"的结论。先算 $macron(Y)$ 的条件分布（它把 4 个观测压成一个充分统计量），再套公式。]
  #eng[
    *Step 1: reduce the data.* Given $X = x$, $macron(Y) tilde.op N(x, sigma^2/n) = N(x, 1)$.

    *Step 2: posterior.* With prior $N(mu, tau^2) = N(1, 1)$ and likelihood $macron(Y)|X = x tilde.op N(x, sigma^2/n)$, the
    posterior is normal with
    $ "precision" = frac(1, tau^2) + frac(n, sigma^2) = 1 + 1 = 2, quad "mean" = frac(mu/tau^2 + macron(Y) n / sigma^2, 1/tau^2 + n/sigma^2) = frac(1 + macron(Y), 2) . $
    Hence $X | macron(Y) tilde.op N((1 + macron(Y))/2, thin 1/2)$.

    *Step 3: the two estimators.* For a normal posterior the density is symmetric and unimodal, so the mode equals the mean:
    $ "MAP" = "MMSE" = E[X | macron(Y)] = frac(1 + macron(Y), 2) . $
  ]
  #cn[*中文要点：*三个结论要分清：① 后验均值是*随机变量*（含 $macron(Y)$），把观测值代进去才是数；② MAP 与 MMSE 在正态后验下相等，
  是因为后验对称单峰——若后验偏斜（如 $X$ 只能取非负值时的截断正态），两者会不同；③ 后验方差 $1/2$ 比先验方差 $1$ 小，
  说明数据把不确定性减半了，且*不依赖观测值*（正态共轭的又一好处）。]
]

#tip[精度记法：把"方差"换成"精度 = 1/方差"，正态共轭就是"精度相加"。本题先验精度 $1$、每个观测精度 $1/4$、$4$ 个观测共 $1$，
后验精度 $2$、后验方差 $1/2$。这个口诀在 Q5 与卡尔曼滤波里通用。]

=== 5.9.4 Q3(c)：离散联合 PMF 的条件期望与条件方差

#ex([Q3(c) 变体：$p(x,y) = (2/5) 3^(-min{x,y})$，$|x - y| <= 1$，$x, y >= 1$])[
  #tag[必考] 设 $X, Y$ 取正整数，联合 PMF 为 $p(x,y) = (2/5) dot 3^(-min{x,y})$（当 $|x-y| <= 1$），其余为 0。
  求 $E[X|Y=2]$ 与 $op("Var")(X|Y=2)$。
  #cn[读题：三步固定动作——① 固定 $y = 2$，找出满足 $|x-2| <= 1$ 的 $x$（只有 1、2、3）；② 把这三个点的概率加起来得 $p_Y(2)$；③ 除以它得到条件 PMF，再算矩。]
  #eng[
    *Step 1: the slice.* For $y = 2$, the admissible $x$ are $1, 2, 3$, with
    $ p(1,2) = frac(2,5) dot 3^(-1) = frac(2,15), quad p(2,2) = p(3,2) = frac(2,5) dot 3^(-2) = frac(2,45) . $

    *Step 2: normalize.* $p_Y(2) = 2/15 + 2/45 + 2/45 = 10/45 = 2/9$, so the conditional PMF is
    $ Pr(X = 1 | Y = 2) = frac(2/15, 2/9) = frac(3,5), quad Pr(X = 2 | Y = 2) = Pr(X = 3 | Y = 2) = frac(2/45, 2/9) = frac(1,5) . $

    *Step 3: moments.*
    $ E[X|Y=2] = 1 dot frac(3,5) + 2 dot frac(1,5) + 3 dot frac(1,5) = frac(8,5), quad E[X^2|Y=2] = 1 dot frac(3,5) + 4 dot frac(1,5) + 9 dot frac(1,5) = frac(16,5) . $
    Therefore $op("Var")(X|Y=2) = 16/5 - (8/5)^2 = 80/25 - 64/25 = 16/25$.
  ]
  #cn[*中文要点：*① $p_Y(2)$ 必须是在 $Y = 2$ 这条"竖线"上求和，不能在整张表上求和；② 条件 PMF 的支撑只有三个点，
  别把 $x = 4$ 也算进去（违反 $|x-y| <= 1$）；③ 答案是两个*数*，不是随机变量——本题没有问 $E[X|Y]$。]
]

#warn[2023 原卷这道题用的常数是 $(1/6) 2^(-min{x,y})$，全部概率加起来只有 $2/3$，是个印刷/命题疏漏。但它不影响答案：
条件分布只用到*比例*，公共常数被约掉了。考场上遇到"概率不全和为 1"的联合表，先别慌，按比例算条件分布即可；
若题目要求先求边缘再相除，注意约分后同样是比例。]

=== 5.9.5 Q4(d)：二元正态的另一个数值 + 追问

#ex([Q4(d) 变体二：从条件分布到预测区间])[
  #tag[必考] 设 $(X, Y)$ 二元正态，$mu_X = 0$、$mu_Y = 3$、$sigma_X = 1$、$sigma_Y = 2$、$rho = -1/2$。
  求 $E[Y|X]$、$op("Var")(Y|X)$，并求 $Y|X = 1$ 的 $95%$ 预测区间。
  #cn[读题：斜率是负的（负相关），代入公式；预测区间用"条件正态 + 1.96 倍条件标准差"，这是第 6 章区间估计的前身。]
  #eng[
    Slope: $rho sigma_Y / sigma_X = (-1/2)(2/1) = -1$. Hence
    $ E[Y|X] = 3 - X, quad op("Var")(Y|X) = 4(1 - 1/4) = 3 . $
    Given $X = 1$, $Y | X = 1 tilde.op N(2, 3)$, so the $95%$ interval is
    $ 2 plus.minus 1.96 sqrt(3) approx [ -1.39, thin 5.39 ] . $
  ]
  #cn[*中文要点：*负相关只改变斜率符号，不改变公式；条件方差与 $x$ 无关（同方差），所以"预测区间"对每个 $x$ 等宽，
  只是中心随 $x$ 移动。这是正态情形独有的便利——非正态时条件方差随 $x$ 变，区间宽度也会变。]
]

=== 5.9.6 识别表：看到什么，用哪招

#table(columns: (1.3fr, 1.7fr, 1.3fr), inset: (x: 5pt, y: 3pt),
  [题目里出现], [用哪个工具], [典型陷阱],
  [已知 $X > a$，求 $E[X]$（指数）], [无记忆性 $a + 1/lambda$，或重算条件 PDF], [忘记除以 $Pr(A)$],
  [条件在 $X + Y$ 上（同 rate 指数）], [条件均匀 $(0, s)$，$s/2$、$s^2/3$], [把 $S$ 当常数写进答案却不换成随机变量],
  [条件在联合事件上（独立变量）], [条件独立 + 线性 + 无记忆性], [只抬一项、其余用边缘期望],
  [谁最小 / 最小值（指数）], [$frac(lambda_i, sum_j lambda_j)$；$min tilde.op "Expo"(sum_j lambda_j)$], [把两个问题混为一谈],
  [先验 + 噪声，求后验（正态）], [精度相加，后验正态], [忘了 MAP = 后验众数而非均值（一般情形）],
  [给 $mu, sigma, rho$ 求 $E[Y|X]$], [线性公式 $mu_Y + rho sigma_Y (X - mu_X)/sigma_X$], [套到非正态上],
  [首次出现模式（$H H$、$H T$）], [首步分析两状态方程], [直接写 $2/p$],
  [随机个数的和], [$E[N]mu$、$E[N]sigma^2 + op("Var")(N)mu^2$], [方差漏掉第二项],
)

== 5.10 作业精讲

#hwtag(8) P4（两任务竞赛）把"条件化 + 截断期望"用到了极致，而且它是 Q5、Q6 之外的第三类条件化问法：
条件在一个变量上，另一个变量变成"截断"。

#ex([作业 8 · P4：$T = min(X, a + Y)$ 的期望与"谁先完成"])[
  #tag[作业] 任务 A 从时刻 0 开始，耗时 $X tilde.op "Expo"(lambda)$；任务 B 从固定时刻 $a > 0$ 开始，耗时 $Y tilde.op "Expo"(mu)$，
  $X$ 与 $Y$ 独立。令 $T = min(X, a + Y)$ 为第一个任务完成的时刻。取 $lambda = 2$、$mu = 1$、$a = 1$。
  (a) 求 $E[T]$；(b) 求"任务 A 先完成"的概率。
  #cn[读题：$T$ 是两个"随机时刻"的较小者，直接求分布很烦。正确做法是*对其中一个变量条件化*，把另一个变成单变量问题。
  下面给出两条路：对 $Y$ 条件化（更快）与对 $X$ 条件化（更直观）。]
  #eng[
    *(a) Route 1: condition on $Y$.* Given $Y = y$, $T = min\{X, a+y\}$ with $X$ independent, so
    $ E[T | Y = y] = integral_0^(a+y) x lambda e^(-lambda x) dif x + (a+y) e^(-lambda (a+y)) = frac(1 - e^(-lambda (a+y)), lambda) . $
    (This is the standard formula $E[min\{X, c\}] = (1 - e^(-lambda c))/lambda$.) By Adam's law,
    $ E[T] = integral_0^oo frac(1 - e^(-lambda (a+y)), lambda) mu e^(-mu y) dif y = frac(1, lambda) - frac(mu e^(-lambda a), lambda(lambda + mu)) . $
    With $lambda = 2$, $mu = 1$, $a = 1$: $E[T] = 1/2 - e^(-2)/6 approx 0.4774$.

    *(a) Route 2: condition on $X$.* Given $X = x$, if $x <= a$ then $T = x$; if $x > a$ then $T = min(x, a + Y)$ and
    $ E[T|X=x] = a + frac(1 - e^(-mu (x-a)), mu) quad (x > a) . $
    Integrating against the $"Expo"(lambda)$ density of $X$ over $[0, a]$ and $[a, oo)$ gives the same closed form — a good
    self-check, since the two routes must agree.

    *(b)* $P(X < a + Y) = integral_0^oo P(X < a + y) mu e^(-mu y) dif y = integral_0^oo (1 - e^(-lambda (a+y))) mu e^(-mu y) dif y$, so
    $ P(A " finishes first") = 1 - frac(mu e^(-lambda a), lambda + mu) = 1 - frac(e^(-2), 3) approx 0.9549 . $
  ]
  #cn[*中文要点：*① $E[min\{X, c\}] = (1 - e^(-lambda c))/lambda$ 是必背的小公式（用尾和公式一行可得），本题两处都在用它；
  ② 两条路线答案必须一致，考试写一条即可，另一条用来验算；③ (b) 与 (a) 的积分形状一样，只是少乘一个 $1/lambda$——
  这就是"对 $Y$ 条件化"的好处，两个问题一次算完。]
]

#hwtag(7) 作业 7 P3（混合模型，见 5.5.4）的问法是"$X = (1-I)Y$"，本质是"先抽类别、再抽数值"的两阶段实验。
它的陷阱是：$X$ 的边缘分布*不是* Poisson，方差比均值多出 $lambda^2 alpha (1-alpha)$。凡遇到"以概率 $alpha$ 归零"的模型，
都按 5.5.4 的两步走：先写 $E[X|I]$、$op("Var")(X|I)$，再 Adam + Eve。

=== 5.9.7 综合题：MAP 与 MMSE 不相等长什么样

Q5 里两者相等，是因为后验正态、对称、单峰。这道自编题把"离散先验 + 指数观测"放在一起，*专门用来区分 MAP 与 MMSE*。

#ex([综合：离散先验 + 指数观测])[
  #tag[必考] 设 $X in \{0, 1\}$，先验 $Pr(X = 1) = 1/4$。给定 $X = 0$ 时 $Y tilde.op "Expo"(1)$；给定 $X = 1$ 时 $Y tilde.op "Expo"(2)$。
  求后验概率 $Pr(X = 1 | Y = y)$、MAP 估计与 MMSE 估计，并计算 $E[Y]$。
  #cn[读题：$X$ 只有两个取值，后验就是一个数（关于 $y$ 的函数）。用贝叶斯公式：后验 $prop$ 先验 $times$ 似然。最后比较"众数"与"均值"两个不同的最优准则。]
  #eng[
    *Posterior.* With $f(y|X=0) = e^(-y)$ and $f(y|X=1) = 2 e^(-2y)$ for $y > 0$,
    $ Pr(X = 1 | Y = y) = frac((1/4) dot 2 e^(-2y), (1/4) dot 2 e^(-2y) + (3/4) e^(-y)) = frac(2, 2 + 3 e^(y)) . $

    *MAP.* This posterior is strictly decreasing in $y$, and its maximum over $y >= 0$ is $2/5 < 1/2$. Hence the posterior
    mode is always $X = 0$: $"MAP" = 0$ for every $y$.

    *MMSE.* The MMSE estimate is the posterior mean, i.e. the posterior probability that $X = 1$:
    $ hat(X)_"MMSE" = E[X | Y] = Pr(X = 1 | Y) = frac(2, 2 + 3 e^(Y)) . $

    *Check with Adam's law.* $E[Y|X=1] = 1/2$, $E[Y|X=0] = 1$, so
    $ E[Y] = frac(1,4) dot frac(1,2) + frac(3,4) dot 1 = frac(7,8) . $
  ]
  #cn[*中文要点：*① MAP 与 MMSE 在这里给出*不同*的答案：MAP 是"最可能的那一类"（0 或 1），MMSE 是"后验平均"，可以取 $[0,1]$ 内的任何值；
  ② 两者相等需要后验对称单峰（正态、均匀等），偏斜或离散先验时一般不等；③ 考试若只问"给出一个估计"，先看题目要的是众数还是均方误差最小，
  题目说"MAP"就写众数，说"MMSE"或"最小均方误差"就写后验均值。]
]

=== 5.10.1 作业 12 P3：两阶段认证的首步分析

#hwtag(12)

#ex([作业 12 · P3：两阶段反复测试的期望时间])[
  产品要过两阶段认证。阶段 1 每次测试耗时 1 单位：以 1\/3 概率失败、重新做阶段 1，以 2\/3 概率进入阶段 2；
  阶段 2 每次测试耗时 2 单位：以 1\/2 概率失败并回到阶段 1，以 1\/2 概率通过、完成认证。各次测试独立。
  从阶段 1 出发，用首步分析与全期望公式求完成认证的期望总时间。
  #cn[读题：只有两个未知量 $E_1$、$E_2$（分别是从阶段 1、阶段 2 出发的期望剩余时间）。"首步分析"就是"只看第一步，把之后的期望再写回 $E_1,E_2$"：
  阶段 1 的一句是 $E_1 = 1 + (1/3)E_1 + (2/3)E_2$，阶段 2 的一句是 $E_2 = 2 + (1/2)E_1$——两个方程、两个未知数，解出来即可。]
  #eng[
    Let $E_1$ and $E_2$ be the expected remaining time starting from Stage 1 and Stage 2. By first-step analysis and the law of total expectation,
    $E_1 = 1 + frac(1,3) E_1 + frac(2,3) E_2, quad E_2 = 2 + frac(1,2) E_1$.
    From the second equation, $E_2 = 2 + E_1\/2$. Substituting into the first,
    $E_1 = 1 + frac(E_1,3) + frac(2,3)(2 + frac(E_1,2)) = frac(7,3) + frac(2,3) E_1$,
    hence $frac(E_1,3) = frac(7,3)$ and $E_1 = 7$.
  ]
  #cn[*中文要点：*① 两个方程的"边"必须对应：阶段 1 失败留在阶段 1、成功进阶段 2，所以是用 $(1/3)E_1 + (2/3)E_2$；
  ② 验算代回：$E_2 = 2 + 7/2 = 11/2$，$1 + 7/3 + (2/3)(11/2) = 1 + 7/3 + 11/3 = 7$，一致；③ 本题与 5.6 的"首步分析"是同一个套路，只是状态从"字符串匹配"换成了"认证阶段"。]
]

=== 5.10.2 作业 12 P4：$min(X,Y)$ 的条件期望、Adam 与协方差

#hwtag(12)

#ex([作业 12 · P4：$X tilde "Unif"(0,2)$，$Y tilde "Unif"(0,1)$，$Z = min(X,Y)$])[
  设 $X$ 与 $Y$ 独立，$X tilde "Unif"(0,2)$，$Y tilde "Unif"(0,1)$，$Z = min(X,Y)$。
  (a) 求 $g(x) = E[Z | X = x]$（$0 < x < 2$），并写出 $E[Z|X]$ 的分段表达式；
  (b) 用 Adam 律与条件期望的性质求 $E[Z]$ 与 $op("Cov")(X,Z)$。
  #cn[读题：$g(x)$ 是"给定 $X=x$，把 $Y$ 平均掉"。因为 $Y$ 的支撑是 $(0,1)$，$0<x<1$ 与 $1<=x<2$ 两段 $min$ 的行为完全不同，必须分段。
  (b) 里 $E[X Z] = E[X E[Z|X]] = E[X g(X)]$（"取已知"：给定 $X$ 后 $X$ 就是常数），不要直接对联合密度做二重积分。]
  #eng[
    (a) Given $X=x$, by LOTUS with $Y tilde "Unif"(0,1)$,
    $g(x) = E[Z|X=x] = integral_0^1 min(x,y) dif y$.
    If $0 < x < 1$: $y <= x$ gives $min(x,y)=y$, $y>x$ gives $min(x,y)=x$, so
    $g(x) = integral_0^x y dif y + integral_x^1 x dif y = frac(x^2,2) + x(1-x) = x - frac(x^2,2)$.
    If $1 <= x < 2$: every $y in (0,1)$ satisfies $y <= x$, so $min(x,y)=y$ and
    $g(x) = integral_0^1 y dif y = 1\/2$.
    Therefore
    $E[Z|X] = cases(X - X^2\/2 & quad 0 < X < 1, 1\/2 & quad 1 <= X < 2)$.
    (b) By Adam's law and the density $f_X(x) = 1\/2$ on $(0,2)$,
    $E[Z] = E[E[Z|X]] = frac(1,2) integral_0^1 (x - frac(x^2,2)) dif x + frac(1,2) integral_1^2 frac(1,2) dif x = frac(1,2) dot frac(1,3) + frac(1,4) = frac(5,12)$.
    Next, by the taking-out-what-is-known property, $E[X Z] = E[X E[Z|X]] = E[X g(X)]$:
    $E[X g(X)] = frac(1,2) integral_0^1 x(x - frac(x^2,2)) dif x + frac(1,2) integral_1^2 x dot frac(1,2) dif x = frac(1,2)(frac(1,3) - frac(1,8)) + frac(3,8) = frac(23,48)$.
    Since $E[X] = 1$,
    $op("Cov")(X,Z) = E[X Z] - E[X]E[Z] = frac(23,48) - frac(5,12) = frac(1,16)$.
  ]
  #cn[*中文要点：*① 分段点是 $x=1$（$Y$ 的支撑上限）；② $E[X g(X)]$ 里的 $X$ 不能换成 $E[X]$——$X$ 与 $g(X)$ 不独立；
  ③ 量级检查：$Z <= Y$ 所以 $E[Z] <= E[Y] = 1/2$，答案 $5/12 approx 0.417$ 合理；④ $op("Cov")(X,Z) > 0$：$X$ 越大，$Z$ 也越倾向于变大，方向合理。]
]

=== 5.10.3 作业 12 P5：两模式混合的 Adam / Eve（组间方差是主角）

#hwtag(12)

#ex([作业 12 · P5：模式 $S$ 决定成功率，$N|S tilde "Bin"(4, p_S)$])[
  系统每天以等概率选一个模式 $S in {0,1}$ 并保持一天：$P(S=0)=P(S=1)=1/2$。每天发送 4 个包。
  若 $S=0$，每包成功概率 $1\/4$；若 $S=1$，每包成功概率 $3\/4$；给定模式各包独立。$N$ 为成功包总数。
  (a) 求 $E[N|S]$、$op("Var")(N|S)$，再用 Adam 律与 Eve 律求 $E[N]$、$op("Var")(N)$；
  (b) 另一方案：每包独立以 $1\/2$ 成功，总数 $M$。求 $E[M]$、$op("Var")(M)$，与 $E[N]$、$op("Var")(N)$ 比较，并用 Eve 律的两项解释为什么第一方案方差更大。
  #cn[读题：这是"先选模式、再做独立试验"的两阶段混合。给定 $S$ 时 $N tilde "Bin"(4,p_S)$，所以 $E[N|S]=4p_S$、$op("Var")(N|S)=4p_S(1-p_S)$。
  (b) 里 $M tilde "Bin"(4,1/2)$；比较方差时把 Eve 律拆开——组内项 $E[op("Var")(N|S)]$ 一样，差别全在组间项 $op("Var")(E[N|S])$。]
  #eng[
    (a) Given $S=s$, $N tilde "Bin"(4,p_s)$, so $E[N|S=s] = 4p_s$ and $op("Var")(N|S=s) = 4p_s(1-p_s)$.
    Hence $E[N|S=0] = 1$, $E[N|S=1] = 3$, and $op("Var")(N|S=0) = op("Var")(N|S=1) = 4 dot (1\/4)(3\/4) = 3\/4$.
    By Adam's law, $E[N] = E[E[N|S]] = \/2(1+3) = 2$.
    By Eve's law,
    $op("Var")(N) = E[op("Var")(N|S)] + op("Var")(E[N|S]) = frac(3,4) + frac((3-1)^2,4) = frac(3,4) + 1 = frac(7,4)$.
    Here $E[N|S]$ takes the values $1$ and $3$ with probability $1\/2$ each, and a two-point distribution with mean 2 has variance $1$.
    (b) $M tilde "Bin"(4,1\/2)$, so $E[M] = 2$ and $op("Var")(M) = 4 dot (1\/2)(1\/2) = 1$.
    The means are equal, while $op("Var")(N) = 7\/4 > 1 = op("Var")(M)$. In Eve's law the within-mode variance is
    $E[op("Var")(N|S)] = 3\/4$, which is actually smaller than $op("Var")(M) = 1$; but the between-mode variance
    $op("Var")(E[N|S]) = 1$ is nonzero because $E[N|S]$ jumps between 1 and 3 with the randomly chosen mode. That extra term is what makes $op("Var")(N)$ larger.
  ]
  #cn[*中文要点：*① 给定 $S$ 后仍是二项，不要直接写 $N tilde "Bin"(4,1/2)$；② $E[N|S]$ 的方差用"只取 1 和 3、各 $1/2$"算：$(1-2)^2\/2 + (3-2)^2\/2 = 1$；
  ③ 记住这个对照：均值相同（都是 2）但"先抽 $1/4$ 或 $3/4$ 再成功"比"每包固定 $1/2$"方差更大——这就是组间方差。]
]
== 5.11 易错点清单（考场逐条核对）

+ *把 $E[X|Y]$ 当成数。*它是随机变量；只有当 $Y = y$ 给定后才是数。答案里出现 $Y$ 是对的，出现 $y$ 就是没代值。
+ *把 $E[X|A]$ 当成 $E[X]$。*条件化改变分布，$E[X|X>1] != E[X]$；指数用无记忆性，一般分布要重算条件 PDF。
+ *忘记除以 $Pr(A)$。*条件密度是 $f/Pr(A)$，条件 PMF 是 $p/Pr(A)$；漏掉这一步会得到"概率和不为 1"的荒谬结果。
+ *在条件期望里用"独立"却漏了前提。*只有*无条件独立*才能写 $E[Y|X] = E[Y]$；给定 $Z$ 后独立只能写 $E[Y|X,Z] = E[Y|Z]$。
+ *Adam 律方向用反。*$E[E[Y|X]] = E[Y]$ 是把随机变量平均成数，不能反过来把数变成随机变量。
+ *Eve 律只写组内项。*$op("Var")(Y) = E[op("Var")(Y|X)] + op("Var")(E[Y|X])$，两项都要，随机和的方差公式同理。
+ *把 $op("Var")(Y|X)$ 当成常数。*它一般随 $X$ 变；只有二元正态时才是常数 $sigma_Y^2 (1-rho^2)$。
+ *模式匹配直接写 $1/p + 1/p$。*有自重叠的模式要解状态方程，HH 是 6 不是 4。
+ *非正态套 LLSE 当 MMSE。*$rho = 0$ 只说明没有线性关系，不说明独立；MMSE 是 $E[Y|X]$，不一定是线性的。
+ *MAP 与 MMSE 混用。*MAP 是后验*众数*，MMSE 是后验*均值*；正态对称时相等，偏斜时不等。

== 5.12 自测（合上书，限时 25 分钟）

+ 设 $X tilde.op "Expo"(3)$。求 $E[X | X > 2]$、$op("Var")(X | X > 2)$。
+ 设 $X, Y$ 独立，$X tilde.op "Unif"(0,2)$、$Y tilde.op "Expo"(1)$。求 $E[X^2 Y + 3 | X]$。
+ 设 $X_1, X_2, X_3$ iid，$S = X_1 + X_2 + X_3$。用对称性求 $E[X_1|S]$ 与 $E[X_1 - X_2 | S]$。
+ 设 $N tilde.op "Pois"(2)$，$X_i tilde.op "Bernoulli"(1/2)$ iid 且与 $N$ 独立，$S = X_1 + dots + X_N$（$N = 0$ 时 $S = 0$）。
  求 $E[S]$、$op("Var")(S)$。
+ 公平硬币，求首次出现 $H T H$ 的期望次数；再求首次出现 $H H$ 的期望次数。
+ 设 $(X,Y)$ 二元正态，$mu_X = mu_Y = 0$、$sigma_X^2 = 4$、$sigma_Y^2 = 9$、$rho = 2/3$。求 $E[Y|X]$ 与 $op("Var")(Y|X)$。
+ 设 $X tilde.op N(0, 1)$，给定 $X = x$ 时 $Y tilde.op N(2x, 1)$。求 $E[X|Y]$ 与 $E[Y]$。

#ans[
  *答案速查。* ① $2 + 1/3 = 7/3$，方差 $1/9$。② $X^2 dot 1 + 3 = X^2 + 3$。③ 由对称性 $E[X_1|S] = E[X_2|S] = S/3$，
  故 $E[X_1 - X_2|S] = S/3 - S/3 = 0$（同一分布、同一条件 ⇒ 条件期望相同，差值必然为 0）。④ $E[S] = 1$，$op("Var")(S) = 2 dot (1/4) + 2 dot (1/4) = 1$。⑤ $H T H$ 是 $10$，$H H$ 是 $6$。
  ⑥ 斜率 $(2/3)(3/2) = 1$，$E[Y|X] = X$，$op("Var")(Y|X) = 9(1 - 4/9) = 5$。⑦ 联合正态 ⇒ $E[X|Y] = frac(op("Cov")(X,Y), op("Var")(Y)) Y$，而 $op("Cov")(X,Y) = 2 op("Var")(X) = 2$、$op("Var")(Y) = 4 op("Var")(X) + 1 = 5$，故 $E[X|Y] = (2/5) Y$；$E[Y] = 0$。
]

== 5.13 术语表

#table(columns: (1fr, 1.15fr, 2fr), inset: (x: 6pt, y: 3pt),
  [中文], [英文], [一句话解释],
  [条件期望], [conditional expectation], [给定信息后的平均值；给定随机变量时是随机变量],
  [全期望公式], [law of total expectation], [$E[X] = sum_i E[X|A_i] Pr(A_i)$],
  [Adam 律], [Adam's law], [$E[E[Y|X]] = E[Y]$，先条件再平均],
  [Eve 律], [Eve's law], [$op("Var")(Y) = E[op("Var")(Y|X)] + op("Var")(E[Y|X])$],
  [条件方差], [conditional variance], [$E[Y^2|X] - (E[Y|X])^2$，一般随 $X$ 变],
  [首步分析], [first-step analysis], [对第一步条件化，把问题化成自身缩小版],
  [随机和], [random sum], [$S = X_1 + dots + X_N$，$N$ 与 $X_i$ 独立],
  [最小均方误差], [MMSE], [$E[(Y-g(X))^2]$ 的最小值，$g^* = E[Y|X]$],
  [线性最小均方误差], [LLSE], [只在 $a + b x$ 里找最优：$mu_Y + rho sigma_Y (X-mu_X)/sigma_X$],
  [后验], [posterior], [观测后的条件分布；正态共轭下仍是正态],
  [无记忆性], [memoryless property], [$X - a | X > a$ 与 $X$ 同分布（指数专属）],
)

== 5.14 考前 60 秒自检

上考场前把下面九条在心里过一遍，每条都要能立刻说出"用什么、为什么"：

+ *先问"条件是什么型"。*事件型 → 重算条件 PDF；随机变量型 → $E[Y|X] = g(X)$ 是随机变量。
+ *先算归一化。*条件密度/PMF 一定除以 $Pr(A)$ 或边缘概率；算完检查是否和为 1。
+ *能用无记忆性就用。*指数分布下 $E[X|X>a] = a + 1/lambda$，$op("Var")$ 不变。
+ *指数同 rate 条件在和上 → 均匀。*$X|X+Y=s tilde.op "Unif"(0,s)$，三个矩 $s/2$、$s^2/3$、$s^2/12$。
+ *三性质按顺序用。*先线性拆开，再取已知提出，最后丢独立——顺序反了也常能化简，但容易漏项。
+ *Adam 与 Eve 各背一行。*$E[E[Y|X]] = E[Y]$；$op("Var")(Y) = E[op("Var")(Y|X)] + op("Var")(E[Y|X])$。
+ *随机和两项都要。*$E[S] = E[N]mu$；$op("Var")(S) = E[N]sigma^2 + op("Var")(N)mu^2$。
+ *二元正态套线性公式。*$E[Y|X] = mu_Y + rho sigma_Y (X - mu_X)/sigma_X$，$op("Var")(Y|X) = sigma_Y^2(1-rho^2)$ 是常数。
+ *看清问的是 MAP 还是 MMSE。*众数 vs 均值；正态后验下相等，偏斜时不等。

#v(4pt)
#text(fill: gray, size: 8.6pt)[
  来源：Lecture 8（条件期望，共 69 页）第 3–52 页；2023 期末卷 Q3(c)、Q4(d)、Q5、Q6、Q7（数值已改写）；Homework 12 P3–P5；
  作业 7 P3、作业 8 P4。例题中的数值为便于练习做了调整，方法与原题一致。
]
