#import "template.typ": *

= 第 8 章 马尔可夫链（Markov Chains）

#block(width: 100%, fill: bg-blue, stroke: (left: 3pt + accent), inset: (x: 10pt, y: 8pt), radius: 2pt)[
  #set text(size: 9.8pt)
  *本章一句话：*前面每一章都在算"若干次*独立*试验"；这一章把"独立"两个字拿掉——每次的结果只由*上一次*决定，
  于是整个过程的全部信息被压缩进一个矩阵 $P$，而长期行为被压缩进一个向量 $pi$。会算这两样东西，本章的分数就拿到了。
  #parbreak()
  *考情提示（先读）：*2026 秋老师讲到本章时已接近期末，*没有讲完、也没有布置作业*；2023 期末卷的 9 道题里*没有*马尔可夫链题
  （该章当时不在考纲内），所以本章*没有真题可对照*，也没有作业原题。按大纲它属于"新增内容"，
  若期末要考，范围大概率是：*转移矩阵、平稳分布、吸收时间、图上随机游走*，形式是一道 10–12 分的计算题（大概率在 Q8/Q9 的位置）。
]

#v(-0.1em)
#grid(columns: (auto, 1fr), column-gutter: 8pt, row-gutter: 3pt,
  [#tag[必考]], [写出转移矩阵并检查行和为 1；解 $pi = pi P$ 求平稳分布],
  [#tag[必考]], [首步分析（first-step analysis）列方程：吸收概率、期望吸收时间],
  [#tag[常考]], [判断链是否收敛（不可约 + 非周期）；周期反例；$pi$ 存在但不收敛],
  [#tag[常考]], [图上随机游走 $pi_v prop op("deg")(v)$，用细致平衡一行验证],
  [#tag[英文题]], [解答全用英文写——本章每道例题都给可直接照抄的英文答案],
)

*本章地图。* 先把"马尔可夫性"翻译成一句人话，并学会把文字题写成矩阵（8.2）；*再*回答"走 $n$ 步以后在哪"——这是矩阵乘法与 C-K 方程（8.3）；*然后*回答"走很久以后在哪"——这是平稳分布 $pi$（8.4），但要小心：$pi$ 存在不等于会收敛，收敛需要*不可约 + 非周期*（8.5）；*接着*学一个几乎不用解方程的技巧——细致平衡，它顺手解决了图上随机游走（8.6）；*最后*处理"有终点"的链：吸收概率与吸收时间（8.7），标准模型是赌徒破产（8.8），再补一个 Ehrenfest 模型（8.9）。

和前后章的关系：本章只用两件旧工具——*全概率公式*（LOTP，用来做首步分析）和*矩阵乘法*。条件期望那一章的"首步分析"其实就是本章的同一招：$E[T] = 1 + E[T | "第一步"]$。所以第 5 章学得扎实的话，本章的方程列法你已经会了，新的只是"用状态给方程编号"。

== 8.1 考什么、怎么考

本章是新加内容，*不要按"背一整章"来准备*，按下面四种问法准备就够：

#[
  #set par(justify: false)
  #table(columns: (auto, 1.05fr, 1.95fr), inset: (x: 5pt, y: 4pt),
    [问法], [长什么样], [要写什么],
    [① 建模], ["Write the transition matrix"，给一段文字描述], [先列状态，再逐行填概率，最后检查行和 = 1],
    [② 短期], ["Find $P^2$" 或 "Find $Pr(X_2 = j | X_0 = i)$"], [矩阵乘法或按路径求和；答案写成小数或分数],
    [③ 长期], ["Find the stationary distribution" 或 "Find $lim P^n$"], [解 $pi = pi P$ 加归一化；再判断收敛（不可约、非周期）],
    [④ 吸收], ["expected number of steps until absorption" / "probability of ruin"], [首步分析：$h_i = sum_j p_(i j) h_j$，$t_i = 1 + sum_j p_(i j) t_j$],
  )
]

*必须背下来的五条*（其余都可以现场推）：

+ 行和为 1：$sum_j p_(i j) = 1$，对每个 $i$；
+ $n$ 步转移：$P^n$ 的 $(i, j)$ 元就是 $p_(i j)^(n) = Pr(X_n = j | X_0 = i)$；分布演化 $mu_n = mu_0 P^n$；
+ 平稳分布：$pi = pi P$ 且 $sum_i pi_i = 1$；
+ 收敛定理：*有限 + 不可约 + 非周期* $=>$ $p_(i j)^(n) -> pi_j$（与初始分布无关）；
+ 首步分析：$h_i = sum_j p_(i j) h_j$，$t_i = 1 + sum_j p_(i j) t_j$，边界条件先写。

#tip[分值判断：如果期末真出本章，最可能的组合是"给矩阵 → 求 $pi$ → 问是否收敛"（8–10 分），或者"吸收链求期望步数"（8–10 分）。图上随机游走常作为小题出现在求 $pi$ 里。Ehrenfest 与基本矩阵属于"知道更好、不考也不亏"。]

== 8.2 马尔可夫链与转移矩阵

=== 8.2.1 马尔可夫性：未来只由现在决定

一个 #term("马尔可夫链", "Markov chain") 是一串随机变量 $X_0, X_1, X_2, dots$，每个 $X_n$ 取值于一个可数集合 $S$（叫 #term("状态空间", "state space")），并且满足 #term("马尔可夫性", "Markov property")：

#fx[$Pr(X_(n+1) = j | X_n = i, X_(n-1) = i_(n-1), dots, X_0 = i_0) = Pr(X_(n+1) = j | X_n = i)$]

用一句话说：*已知"现在"，"过去"对"未来"没有任何额外信息*。天气、股价、棋局、分子位置都可以这样建模——明天天气只取决于今天天气，不取决于上周的天气（在这个模型里）。

三个必须分清的点：

+ 这*不是*"每一步独立"。若每步独立，那 $Pr(X_(n+1) = j | X_n = i)$ 与 $i$ 无关，链就退化成 iid 序列，没有"记忆"可言。马尔可夫性是"*给定现在则条件独立于过去*"，比独立弱得多。
+ 状态不必是数。可以是"晴/雨"、网页编号、棋盘局面；本章为了算矩阵，统一记成 $1, 2, dots, M$。
+ 本章默认 #term("时间齐次", "time-homogeneous")：$Pr(X_(n+1) = j | X_n = i)$ 与 $n$ 无关。题目若说"每一步规则相同"，就是这个意思。

=== 8.2.2 转移概率与转移矩阵

把上面那个条件概率记成 $p_(i j)$，叫 #term("转移概率", "transition probability")，把它们排成矩阵

#fx[$P = mat(delim: "[", p_(11), p_(12), dots, p_(1 M); p_(21), p_(22), dots, p_(2 M); dots.v, dots.v, dots.down, dots.v; p_(M 1), p_(M 2), dots, p_(M M)), quad p_(i j) = Pr(X_(n+1) = j | X_n = i)$]

叫 #term("转移矩阵", "transition matrix")。它有三条性质，考试第一问经常就是让你验证：

+ $p_(i j) >= 0$（概率非负）；
+ $sum_(j=1)^M p_(i j) = 1$，对每一行 $i$ 都成立（从状态 $i$ 出发，下一步*一定*落在某个状态）；
+ $P$ 是 $M times M$ 方阵（$M$ 是状态个数）。

#warn[*行是"从哪来"，列是"到哪去"。* $p_(i j)$ 读作"从 $i$ 到 $j$"，所以第 $i$ 行是"从状态 $i$ 出发的去向分布"，行和为 1；列和一般*不等于* 1。把行列看反，后面 $P^n$、$pi = pi P$ 全部会错位。]

关于向量约定：本资料统一用*行向量*——$mu_n$ 是行向量，$mu_n = mu_0 P^n$，$pi = pi P$。有的教材用列向量（写 $pi = P pi$），两个写法只差一个转置，算出来的数完全一样。考场上跟着老师课上的写法，自己练习时固定用一套，别混。

=== 8.2.3 建矩阵的三步

+ *列状态*：把题目里所有"可能的情形"列成 $1, dots, M$。宁可多列一个，也不要把两个不同情形合并。
+ *逐行读题*：从状态 $i$ 出发，下一步有哪几种去向？概率各是多少？把它们填进第 $i$ 行，没提到的位置填 0。
+ *验算*：每一行加起来必须是 1。这一步在考场上能救回大量抄错数字的错误。

=== 8.2.4 例题：两状态天气链

#ex("把一段文字写成转移矩阵")[
  某地天气只有"晴"（记 $S$）和"雨"（记 $R$）两种。若今天晴，明天晴的概率是 0.8；若今天雨，明天晴的概率是 0.4。(a) 写出转移矩阵。(b) 已知今天晴，求后天（第 2 天）下雨的概率。
  #cn[读题：状态只有两个，矩阵是 $2 times 2$。第 1 行"从晴出发"：晴 0.8、雨 0.2；第 2 行"从雨出发"：晴 0.4、雨 0.6。(b) 两天后下雨有两条路径：晴→晴→雨 和 晴→雨→雨，概率相乘再相加。]
  #eng[
    (a) Order the states as $(S, R)$. Reading each row as "the distribution of tomorrow's weather given today's", we get
    $P = mat(delim: "[", 0.8, 0.2; 0.4, 0.6)$.
    Each row sums to 1, as it must.
    (b) We need $Pr(X_2 = R | X_0 = S) = p_(S R)^(2)$, the $(S, R)$ entry of $P^2$. Conditioning on the weather on day 1, the two possible paths are $S -> S -> R$ and $S -> R -> R$, so
    $Pr(X_2 = R | X_0 = S) = 0.8 times 0.2 + 0.2 times 0.6 = 0.16 + 0.12 = 0.28$.
    Equivalently, $P^2 = mat(delim: "[", 0.72, 0.28; 0.56, 0.44)$ and we read off the entry 0.28.
  ]
]

=== 8.2.5 用图看链：节点是状态，箭头是概率

一个链可以画成一张有向图：每个状态一个圈，$p_(i j) > 0$ 就从 $i$ 画一个箭头到 $j$，并在旁边标概率；$p_(i i) > 0$ 画一个自己指自己的小环（#term("自环", "self-loop")）。"行和为 1"在图上的意思就是：*从任何一个节点出发的所有箭头，概率加起来等于 1*。

#fig("markov_chain", [三状态链：$1 -> 1$ 概率 0.4，$1 -> 2$ 概率 0.6；$2 -> 2$ 概率 0.7，$2 -> 3$ 概率 0.3；$3 -> 1$ 概率 1], w: 62%)

这张图的矩阵是（本章 8.3、8.4 会一直用它）

#fx[$P = mat(delim: "[", 0.4, 0.6, 0; 0, 0.7, 0.3; 1, 0, 0)$]

读图的两个小技巧：*没有箭头的格子就是 0*（比如 $p_(1 3) = 0$）；*有自环说明这个状态可以原地待着*，这一点在 8.5 判"非周期"时会非常好用。

=== 8.2.6 状态分类：互通、闭类、常返

这一段是概念题的题库，也是 8.5 收敛定理的"前置条件"。

+ #term("互通", "communicate")：若存在 $m, n >= 0$ 使 $p_(i j)^(m) > 0$ 且 $p_(j i)^(n) > 0$，就说 $i$ 与 $j$ 互通，记 $i <-> j$。互通是等价关系，把状态分成若干个 #term("互通类", "communicating class")。
+ #term("闭类", "closed class")：从类内出发，永远走不出去，即对类内每个 $i$ 都有 $sum_(j in C) p_(i j) = 1$。
+ #term("不可约", "irreducible")：整条链只有一个互通类（这个类自然是闭的）。"任意两个状态互通"是它的同义说法。
+ #term("常返", "recurrent")：从 $i$ 出发、以概率 1 会回到 $i$（于是会回来无穷多次）。返回概率小于 1 的叫 #term("瞬态", "transient")。

有限链上有一个只用图就能判的准则：*$i$ 是瞬态 $<=>$ 存在 $j$，使 $i -> j$ 但 $j$ 回不到 $i$*。也就是说，"只进不出"的才是常返。由此得到本章最重要的一条结构性结论：

#fx[$"有限" + "不可约" quad => quad "所有状态常返（且正常返）" quad => quad "平稳分布存在、唯一、每项为正"$]

把链按结构分成三类，长期行为一目了然：

#[
  #set par(justify: false)
  #table(columns: (auto, 1.15fr, 1.5fr), inset: (x: 5pt, y: 4pt),
    [链的结构], [长期行为], [本章例子],
    [不可约], [唯一 $pi$；若非周期则 $P^n -> pi$], [8.2.5 的链、图上随机游走（8.6）],
    [一个闭类 + 若干瞬态], [最终进入闭类；进入哪个吸收态由 $h_i$ 决定], [吸收链（8.7）、赌徒破产（8.8）],
    [多个闭类], [$pi$ 不唯一；极限依赖起点], [有两个吸收态的链],
  )
]

#warn["不可约"不等于"每个状态都能到每个状态"就完事——还要能*回来*。$i -> j$ 只说明 $j$ 可达；若 $j$ 出不来，则 $j$ 所在的类一旦进入就锁死，链可约。判断时把"能去"和"能回"分开问。]

=== 8.2.7 这到底是不是马尔可夫链？

考试偶尔会用一个"看起来像、其实不是"的例子考定义。判据只有一句：*知道了现在，还需要知道更多历史才能预测下一步吗？*

+ *反例 1（依赖前两天的天气）*：规则是"若昨天和今天都下雨，明天晴的概率 0.9；否则 0.2"。单看 $X_n$（今天下不下雨）不是马尔可夫链，因为还需要 $X_(n-1)$。但把状态改成"配对"$Y_n = (X_(n-1), X_n)$，$Y_n$ 就是马尔可夫链——*状态的定义是可以自己设计的*，这是建模时最有用的一招。
+ *反例 2（累计和）*：$S_n = X_1 + dots + X_n$（$X_i$ 为骰子点数）。已知 $S_n$ 还不够，因为不知道上一步从哪来；所以 $S_n$ 不是马氏链。
+ *正例（图上随机游走）*：下一步只取决于当前顶点，与怎么走到这里无关——这正是马氏性。

== 8.3 n 步转移、C-K 方程与分布的演化

=== 8.3.1 $n$ 步转移概率：矩阵的 $n$ 次方

从 $i$ 出发、走 $n$ 步之后落在 $j$ 的概率记作

#fx[$p_(i j)^(n) = Pr(X_n = j | X_0 = i), quad P^(n) = underbrace(P dot P dots P, n "次")$]

注意 $P^(n)$ 是*矩阵*的 $n$ 次方（不是逐元素 $n$ 次方！）。它满足 #term("查普曼–科尔莫戈罗夫方程", "Chapman–Kolmogorov (C-K) equation")：

#fx[$p_(i j)^(m + n) = sum_(k=1)^M p_(i k)^(m) p_(k j)^(n), quad "即" quad P^(m + n) = P^m P^n$]

推导只要一句话：把"$m + n$ 步后到 $j$"按"第 $m$ 步时在哪"分情况（全概率公式），第 $m$ 步在 $k$ 的概率是 $p_(i k)^(m)$，再从 $k$ 走 $n$ 步到 $j$ 的概率是 $p_(k j)^(n)$，而马尔可夫性保证"后面 $n$ 步只依赖现在在 $k$"。

#warn[$p_(i j)^(2) != p_(i j) times p_(i j)$。两步从 $i$ 到 $j$ 可以经过*任何*中间状态 $k$，所以要把所有 $k$ 加起来；只有当中间状态唯一时，两者才碰巧相等。这是本章第一大扣分点。]

=== 8.3.2 初始分布的演化：$mu_n = mu_0 P^n$

设 $mu_n = (Pr(X_n = 1), dots, Pr(X_n = M))$ 是第 $n$ 步的*分布*（行向量）。由全概率公式

#fx[$Pr(X_n = j) = sum_(i=1)^M Pr(X_0 = i) p_(i j)^(n) quad ==> quad mu_n = mu_0 P^n$]

三个常用特例：

+ 若 $mu_0 = e_i$（第 $i$ 个分量为 1，其余为 0，即"确定从 $i$ 出发"），则 $mu_n$ 就是 $P^n$ 的第 $i$ 行；
+ 若 $mu_0 = pi$（平稳分布），则 $mu_n = pi$ 对一切 $n$ 成立——这正是"平稳"两个字的含义；
+ $mu_n$ 的*列和*没有意义，*行和*才有；$P^n$ 的每一行仍然加起来等于 1。

=== 8.3.3 手算 $P^2$ 的两条路

+ *矩阵乘法*：$(P^2)_(i j) = sum_k p_(i k) p_(k j)$，即"第 $i$ 行 与 第 $j$ 列 对应相乘再相加"。三状态手算量很小，推荐这条路。
+ *数路径*：从 $i$ 到 $j$ 的两步路径只有 $M$ 条（中间状态是谁），把每条的概率乘起来再相加。适合状态少、零多的矩阵。

两条路的结果必须一致；算完请检查 $P^2$ 每一行是否仍然和为 1——这是免费的验算。

=== 8.3.4 例题：三状态链的 $P^2$ 与 $mu_3$

#ex("8.2.5 那张图的链：求 P² 与第 3 步的分布")[
  链的转移矩阵为 $P = mat(delim: "[", 0.4, 0.6, 0; 0, 0.7, 0.3; 1, 0, 0)$，初始分布 $mu_0 = (1, 0, 0)$（确定从状态 1 出发）。(a) 求 $P^2$。(b) 求 $mu_3$。
  #cn[读题：(a) 是纯矩阵乘法，注意第二行只有两个非零元，第三行只有一个，手算很快。(b) 用 $mu_3 = mu_0 P^3 = (mu_0 P^2) P$，也就是拿 (a) 的第一行再右乘一次 $P$，比重新算 $P^3$ 省一半时间。]
  #eng[
    (a) By the Chapman–Kolmogorov equation, $(P^2)_(i j) = sum_(k=1)^3 p_(i k) p_(k j)$. Row by row:
    row 1: $(0.4)(0.4, 0.6, 0) + (0.6)(0, 0.7, 0.3) = (0.16, 0.24 + 0.42, 0.18) = (0.16, 0.66, 0.18)$;
    row 2: $(0.7)(0, 0.7, 0.3) + (0.3)(1, 0, 0) = (0.30, 0.49, 0.21)$;
    row 3: $(1)(0.4, 0.6, 0) = (0.40, 0.60, 0)$.
    Hence
    $P^2 = mat(delim: "[", 0.16, 0.66, 0.18; 0.30, 0.49, 0.21; 0.40, 0.60, 0)$,
    and each row sums to 1, as a check.
    (b) Since $mu_0 = (1, 0, 0)$, $mu_2 = mu_0 P^2 = (0.16, 0.66, 0.18)$ is the first row of $P^2$. Then
    $mu_3 = mu_2 P = 0.16 (0.4, 0.6, 0) + 0.66 (0, 0.7, 0.3) + 0.18 (1, 0, 0) = (0.064 + 0.18, 0.096 + 0.462, 0.198)$,
    so $mu_3 = (0.244, 0.558, 0.198)$.
  ]
]

#cn[把三个分布排在一起看趋势：$mu_0 = (1, 0, 0)$，$mu_1 = (0.4, 0.6, 0)$，$mu_2 = (0.16, 0.66, 0.18)$，$mu_3 = (0.244, 0.558, 0.198)$。数值在往 $(0.278, 0.556, 0.167)$ 附近靠——那个向量就是 8.4 要算的 $pi$。这条"从任何起点出发都往同一个 $pi$ 靠"的现象不是巧合，8.5 会给出它成立的条件。]

== 8.4 平稳分布

=== 8.4.1 什么是平稳分布

一个概率向量 $pi = (pi_1, dots, pi_M)$（$pi_i >= 0$，$sum_i pi_i = 1$）若满足

#fx[$pi = pi P, quad "即" quad pi_j = sum_(i=1)^M pi_i p_(i j) quad "对每个" j$]

就叫这条链的 #term("平稳分布", "stationary distribution")。

两种等价的读法，考场上用第二种更快：

+ *分布不再变化*：若 $X_0$ 的分布是 $pi$，则 $X_1$ 的分布是 $pi P = pi$，于是 $X_n$ 的分布永远是 $pi$。"平稳"＝换个时间看，统计规律一样。
+ *流入 = 流出*：$pi_j = sum_i pi_i p_(i j)$ 的意思是"长期看，从别的状态流进 $j$ 的总量，正好等于 $j$ 自己的概率"。这就是一张"收支平衡表"。

还有一句线性代数的话：$pi$ 是 $P$ 的*特征值 1 的左特征向量*。这句话不必写进答案，但能帮你记住方程的形状（$pi$ 在左边乘）。

=== 8.4.2 解方程三步法：为什么可以丢一个方程

$pi = pi P$ 给出 $M$ 个方程，加上归一化 $sum_i pi_i = 1$ 共 $M + 1$ 个，但未知数只有 $M$ 个。原因是 $P$ 的行和为 1，把这 $M$ 个方程加起来，左右两边都等于 $sum_i pi_i$，恒等成立，所以*有一个方程是多余的*。

考场步骤：

+ 写出 $pi_j = sum_i pi_i p_(i j)$（每个 $j$ 一个），再加上 $sum_i pi_i = 1$；
+ *丢掉任意一个方程*（习惯丢掉第一个或最后一个），用剩下的 $M$ 个方程解 $M$ 个未知数；
+ 把解回代被丢掉的方程验算，并检查 $sum pi_i = 1$、$pi_i > 0$。

消元时最省时间的做法是：*用其中一两个分量表示其余分量*（例如先得到 $pi_2 = 2 pi_1$、$pi_3 = 0.6 pi_1$），最后用归一化定出比例常数。这样只需要处理一个未知数。

#phrase[Solving the balance equations $pi = pi P$ together with the normalization $sum_i pi_i = 1$ gives $pi$ (e.g. $pi = (5\/18, 5\/9, 1\/6)$ below); one of the $M$ equations is redundant because the rows of $P$ sum to 1.][考场上这句话一口气把"为什么少一个方程"和"答案是多少"都交代了，比只写一个数字稳妥。]

#tip[如果矩阵里有很多 0，别急着套公式，直接看"哪些状态能一步到 $j$"。$pi_j = sum_i pi_i p_(i j)$ 里，$p_(i j) = 0$ 的项直接不写，方程立刻变短。三状态的题一般两分钟能解完。]

=== 8.4.3 例题：三状态链的平稳分布

#ex("8.2.5 那张图的链：求平稳分布 π")[
  承接 8.3.4，$P = mat(delim: "[", 0.4, 0.6, 0; 0, 0.7, 0.3; 1, 0, 0)$。求平稳分布 $pi$。
  #cn[读题：按列写"流入"方程。第 1 列只有 $1 -> 1$（0.4）和 $3 -> 1$（1）；第 2 列有 $1 -> 2$（0.6）和 $2 -> 2$（0.7）；第 3 列只有 $2 -> 3$（0.3）。三条方程加归一化，丢一条。]
  #eng[
    We need $pi = pi P$ with $sum_i pi_i = 1$. Writing the balance equations column by column,
    $pi_1 = 0.4 pi_1 + pi_3, quad pi_2 = 0.6 pi_1 + 0.7 pi_2, quad pi_3 = 0.3 pi_2$.
    The second equation gives $0.3 pi_2 = 0.6 pi_1$, i.e. $pi_2 = 2 pi_1$; the third gives $pi_3 = 0.3 pi_2 = 0.6 pi_1$. Substituting into $pi_1 = 0.4 pi_1 + pi_3$ gives $pi_1 = 0.4 pi_1 + 0.6 pi_1$, which is an identity, so one equation is redundant as expected. Normalizing,
    $pi_1 + 2 pi_1 + 0.6 pi_1 = 3.6 pi_1 = 1 ==> pi_1 = 5/18$,
    hence
    $pi = (5/18, 5/9, 1/6) approx (0.278, 0.556, 0.167)$.
    Check: $(5/18)(0.4) + (1/6)(1) = 2/18 + 3/18 = 5/18$, so the first balance equation holds.
  ]
]

#cn[和 8.3.4 的 $mu_3 = (0.244, 0.558, 0.198)$ 对比：已经很接近 $pi$ 了。这不是数值巧合，而是 8.5 的收敛定理在起作用。另外注意 $pi_1 : pi_2 : pi_3 = 5 : 10 : 3$，比例只由"流入流出"的结构决定，与初始分布无关。*顺手验算*：若有人算出 $pi = (0.3, 0.5, 0.2)$，代进第一式得 $0.4 times 0.3 + 0.2 = 0.32 != 0.3$，立刻能判错。]

=== 8.4.4 平稳分布存在吗？唯一吗？

这是概念题最爱问的一句，答案分三层：

+ *有限状态的链一定有至少一个平稳分布*。直觉：$P$ 的行和为 1 保证它有特征值 1，对应的左特征向量取绝对值再归一化就是平稳分布。
+ *不可约*（任意两个状态互通）时，平稳分布*唯一*，而且每个分量都严格为正。
+ 若链*可约*（有多个封闭的类），平稳分布*不唯一*：每个闭类内部有自己的平稳分布，把它们按任意权重混合仍是平稳分布。最典型的例子是"有两个吸收态的链"——$(1, 0, dots, 0)$ 和 $(0, dots, 0, 1)$ 都是平稳分布，它们的任意凸组合也是。

#warn[两个高频错误：① 把"平稳分布存在"当成"链会收敛到它"——错，见 8.5 的二态交替反例；② 在有多个吸收态的链上算出一个 $pi$ 就宣布"长期分布是这个"——错，此时极限分布取决于初始分布，$pi$ 只是*某一个*平稳分布。]

=== 8.4.5 两状态链的通式（背下来秒杀）

对 $P = mat(delim: "[", 1 - a, a; b, 1 - b)$（$0 < a, b < 1$），解 $pi = pi P$ 得

#fx[$pi = (frac(b, a + b), frac(a, a + b))$]

推导一行：$pi_1 = (1 - a) pi_1 + b pi_2$ 即 $a pi_1 = b pi_2$，所以 $pi_1 : pi_2 = b : a$，归一化即得。用它验算 8.2.4 的天气链：$a = 0.2$，$b = 0.4$，$pi = (0.4 slash 0.6, 0.2 slash 0.6) = (2/3, 1/3)$。两状态题在考场上不该超过 30 秒。

=== 8.4.6 平稳分布的两个"名字"

同一个 $pi$ 有三种解释，考试时按题目问法挑一个写：

+ *平稳分布*：从 $pi$ 出发，分布不再变；
+ *极限分布*：若收敛，$P^n$ 的每一行都趋于 $pi$（需要 8.5 的条件）；
+ *长期比例 / 时间平均*：不管收不收敛，都有
  $frac(1, n) sum_(k=0)^(n-1) bold(1){X_k = j} -> pi_j$（$n -> oo$，几乎必然）。
  也就是说，"这条链有 $pi_j$ 比例的时间待在状态 $j$"。这条叫 #term("遍历定理", "ergodic theorem")，它在*周期链*上也成立——这正好解释了"$pi$ 存在但不收敛"为什么不矛盾：分布不收敛，时间平均照样收敛。

=== 8.4.7 例题：长期比例与长期平均成本

#ex("用平稳分布回答「长期来看」的问题")[
  某设备每天处于三个状态之一：正常（1）、小修（2）、大修（3）。转移矩阵为

  #fx[$P = mat(delim: "[", 0.6, 0.3, 0.1; 0.2, 0.6, 0.2; 0.1, 0.3, 0.6)$]

  每天的成本是：状态 1 为 10 元，状态 2 为 100 元，状态 3 为 500 元。(a) 求平稳分布。(b) 长期看，平均每天的成本是多少？
  #cn[读题：(a) 三条平衡方程加归一化；(b) 是"长期比例"的直接应用——$pi_i$ 就是"有 $pi_i$ 比例的天数处在状态 $i$"，所以平均成本 = $sum_i pi_i c_i$。这一步不需要任何新公式。]
  #eng[
    (a) The balance equations are
    $pi_1 = 0.6 pi_1 + 0.2 pi_2 + 0.1 pi_3, quad pi_2 = 0.3 pi_1 + 0.6 pi_2 + 0.3 pi_3, quad pi_3 = 0.1 pi_1 + 0.2 pi_2 + 0.6 pi_3$.
    The third equation gives $0.4 pi_3 = 0.1 pi_1 + 0.2 pi_2$, i.e. $pi_3 = 0.25 pi_1 + 0.5 pi_2$. Substituting into the second, $0.4 pi_2 = 0.3 pi_1 + 0.3(0.25 pi_1 + 0.5 pi_2) = 0.375 pi_1 + 0.15 pi_2$, so $0.25 pi_2 = 0.375 pi_1$, i.e. $pi_2 = 1.5 pi_1$; then $pi_3 = pi_1$. Normalizing, $pi_1 (1 + 1.5 + 1) = 3.5 pi_1 = 1$, hence
    $pi = (2/7, 3/7, 2/7)$.
    (As a check, the chain satisfies detailed balance: $pi_1 p_(1 2) = (2/7)(0.3) = (3/7)(0.2) = pi_2 p_(2 1)$.)
    (b) By the ergodic theorem, the long-run fraction of days spent in state $i$ is $pi_i$, so the long-run average daily cost is
    $sum_i pi_i c_i = frac(2, 7)(10) + frac(3, 7)(100) + frac(2, 7)(500) = frac(20 + 300 + 1000, 7) = frac(1320, 7) approx 188.6$ yuan per day.
  ]
]

#warn["长期平均"不是"从某个初始状态出发、走 7 天"的平均。它是 $sum_i pi_i c_i$，权重是*平稳分布*而不是初始分布。题目若给"初始状态为 1"，那只是 $mu_0$，与长期平均无关（收敛之后初始状态的影响就消失了）。]

== 8.5 收敛定理与周期性

=== 8.5.1 收敛定理：三个条件缺一不可

#fx[$"有限状态" + "不可约" + "非周期" quad ==> quad p_(i j)^(n) -> pi_j quad (n -> oo), quad "对一切" i, j$]

换句话说：不管从哪个状态出发，走足够多步之后，"我在 $j$"的概率都趋于 $pi_j$；此时 $P^n$ 的每一行都趋于同一个行向量 $pi$，$mu_n -> pi$ 与 $mu_0$ 无关。

三个条件各自管什么，用反例记最牢：

#[
  #set par(justify: false)
  #table(columns: (auto, 1.05fr, 1.5fr), inset: (x: 5pt, y: 4pt),
    [条件], [去掉它会怎样], [反例],
    [不可约], [$P^n$ 的行趋于*不同*的极限，取决于从哪出发], [吸收链：从吸收态出发永远停在那，从别处出发才可能被吸进去],
    [非周期], [$P^n$ *不收敛*，会来回振荡], [$P = mat(delim: "[", 0, 1; 1, 0)$，$P^(2k) = I$、$P^(2k+1) = P$],
    [有限], [可能没有平稳分布，或平均返回时间无穷], [数轴上的对称随机游走（本章不考，知道即可）],
  )
]

=== 8.5.2 周期：定义与最快的判别法

状态 $i$ 的 #term("周期", "period") 定义为

#fx[$d_i = op("gcd"){n >= 1 : p_(i i)^(n) > 0}$]

即"从 $i$ 出发、能回到 $i$ 的步数"的最大公约数。$d_i = 1$ 叫 #term("非周期", "aperiodic")。若链不可约，所有状态的周期相同，统称链的周期。

考场上不需要真的去算 gcd，用下面三条判据就够：

+ *有自环就非周期*：只要某个 $p_(i i) > 0$，则 $1$ 在集合里，gcd 必为 1；再由不可约性，整条链非周期。这是最常用的一条。
+ *存在 $n$ 使 $P^n$ 全为正* $=>$ 非周期（且此时已经"混合"得差不多了）。
+ *二分图 $=>$ 周期 2*：若状态能分成两组，每一步都从一组跳到另一组（比如二态交替链、偶数环上的随机游走、Ehrenfest 模型），则走奇数步必在另一组、走偶数步必回原组，周期为 2。

#warn[周期不是"要等 $d$ 步才能回来"，而是"回来的步数只能是 $d$ 的倍数"。$d = 2$ 时可能 2 步、4 步、6 步都能回来，但绝不能 3 步回来。另外：*周期性与"能不能到达"无关*，不可约链照样可以周期。]

=== 8.5.3 反例：$pi$ 存在，$P^n$ 却不收敛

取 $P = mat(delim: "[", 0, 1; 1, 0)$（今天晴明天必雨、今天雨明天必晴）。

+ 平稳分布：$pi = (1/2, 1/2)$（用 8.4.5 的通式，$a = b = 1$）。所以 $pi$ *存在且唯一*。
+ 但 $P^2 = I$，$P^3 = P$，$P^4 = I$，$dots$：偶数步回到单位矩阵，奇数步等于 $P$。$P^n$ *根本不收敛*。
+ 若从 $pi$ 出发，$mu_n = pi$ 恒成立（这就是"平稳"）；若从 $(1, 0)$ 出发，$mu_n$ 在 $(1, 0)$ 与 $(0, 1)$ 之间来回跳。
+ 时间平均仍然收敛：一半时间在状态 1、一半在状态 2，正好是 $pi$。

这个例子把三件事一次讲清：*平稳分布存在 ≠ 收敛*；*收敛需要非周期*；*时间平均比分布本身更"稳"*。

=== 8.5.4 例题：四个链，判断收不收敛

#ex("判断收敛性并写出极限")[
  下列四条链，分别判断 $P^n$ 是否收敛；收敛的写出极限分布，不收敛的说明原因。(i) 8.2.5 的三状态链；(ii) $mat(delim: "[", 0, 1; 1, 0)$；(iii) 三状态确定性环 $1 -> 2 -> 3 -> 1$；(iv) 状态 $\{1, 2, 3, 4\}$：3 与 4 是吸收态，1 以 $1/2$ 留在 1、$1/2$ 到 2，2 以 $1/2$ 到 3、$1/2$ 到 4。
  #cn[读题：四问同一套流程——先看不可约（能不能从任何状态到任何状态），再看非周期（有没有自环 / 是不是二分图），最后才谈极限。第 (iv) 问有两个吸收态，属于"可约且多闭类"，$P^n$ 的行会趋于不同的极限。]
  #eng[
    (i) The chain is irreducible (from 1 we reach 2, from 2 we reach 3, from 3 we return to 1) and aperiodic ($p_(1 1) = 0.4 > 0$). Hence $P^n$ converges, and the limit is the stationary distribution $pi = (5/18, 5/9, 1/6)$.
    (ii) The chain is irreducible but periodic with period 2, since $P^(2k) = I$ and $P^(2k+1) = P$. Hence $P^n$ does not converge, although $pi = (1/2, 1/2)$ is stationary.
    (iii) The chain is irreducible but periodic with period 3 (return times are multiples of 3), so $P^n$ does not converge; the stationary distribution is $(1/3, 1/3, 1/3)$ and the time averages converge to it.
    (iv) The chain is reducible, with two absorbing states. From state 2 the chain is absorbed at 3 or 4 with probability $1/2$ each, and from state 1 it reaches 2 with probability 1, so the rows of $P^n$ converge to different limits: $(0, 0, 1, 0)$ from state 3, $(0, 0, 0, 1)$ from state 4, and $(0, 0, 1/2, 1/2)$ from state 1. Hence $P^n$ does not converge to a single matrix, and the stationary distribution is not unique: every convex combination of $(0, 0, 1, 0)$ and $(0, 0, 0, 1)$ is stationary.
  ]
]

#cn[答 (iv) 时只要能指出 "the chain is reducible, so the limit depends on the initial state"，就不必真去算 $P^n$。判卷看的是这三个词：irreducible / periodic / reducible。]

=== 8.5.5 两状态链的 $P^n$ 闭式（了解，能秒算"多少步之后"）

对 $P = mat(delim: "[", 1 - a, a; b, 1 - b)$，记 $lambda = 1 - a - b$，则

#fx[$P^n = frac(1, a + b) mat(delim: "[", b, a; b, a) + frac(lambda^n, a + b) mat(delim: "[", a, -a; -b, b)$]

第一项就是"每行都等于 $pi$"的矩阵，第二项以 $|lambda|^n$ 的速度衰减。$n = 0$ 时两项相加正好是单位矩阵，$n = 1$ 时正好是 $P$，可以自己验算。这条式子说明两件事：*收敛是几何速度*，且*收敛快慢只由 $|lambda| = |1 - a - b|$ 决定*（$lambda$ 越接近 0 收敛越快）。

#ex("十天后的天气：用闭式算，并估计误差")[
  天气链 $P = mat(delim: "[", 0.8, 0.2; 0.4, 0.6)$，今天晴。(a) 求第 10 天下雨的概率。(b) 与 $pi_R$ 差多少？
  #cn[读题：$a = 0.2$、$b = 0.4$，所以 $lambda = 1 - 0.6 = 0.4$，$pi = (2/3, 1/3)$。第 10 天是 $P^10$ 的 $(S, R)$ 元，直接代闭式，不用连乘十次。]
  #eng[
    (a) Here $a = 0.2$, $b = 0.4$, $lambda = 1 - a - b = 0.4$, and $pi_R = a slash (a + b) = 1/3$. From the closed form, the $(S, R)$ entry of $P^n$ is $a slash (a + b) - lambda^n a slash (a + b)$, so
    $Pr(X_10 = R | X_0 = S) = frac(1, 3)(1 - 0.4^10) = frac(1, 3)(1 - 0.0001048576) approx 0.333298$.
    (b) The difference from $pi_R = 1/3$ is about $3.5 times 10^(-5)$: after ten days the chain is already indistinguishable from stationarity.
  ]
]

#cn[这类"多少步之后"的题，本质是 $|lambda|^n < epsilon$ 的解 $n > ln epsilon slash ln |lambda|$。若题目问"至少多少步才能让分布与 $pi$ 的差小于 0.01"，就解 $0.4^n < 0.01$，得 $n >= 6$。]

=== 8.5.6 例题：一道"证明题"的标准写法

期末的概念题有时会要求"证明"。本章能出的证明题只有几种，把下面这道当作模板。

#ex("证明：全正矩阵对应的链不可约、非周期且收敛")[
  设三状态链的转移矩阵 $P$ 的每个元素都严格大于 0。证明：(a) 链不可约；(b) 链非周期；(c) $P^n$ 的每一行都收敛到同一个概率向量。
  #cn[读题：定义题。(a) 用"一步就能到"证互通；(b) 用"$p_(i i) > 0$ 所以 1 在返回步数集合里"证 gcd = 1；(c) 直接引用收敛定理的结论，再点明极限向量就是 $pi$。]
  #eng[
    (a) Since $p_(i j) > 0$ for every pair $(i, j)$, we have $p_(i j)^(1) > 0$ and $p_(j i)^(1) > 0$, so any two states communicate in one step. Hence the chain is irreducible.
    (b) Since $p_(i i) > 0$, the number 1 belongs to the set $\{n >= 1 : p_(i i)^(n) > 0\}$, so its gcd is 1. Thus every state is aperiodic, and the chain is aperiodic.
    (c) The chain is finite, irreducible and aperiodic, so by the convergence theorem $p_(i j)^(n) -> pi_j$ for all $i, j$, where $pi$ is the unique stationary distribution. Equivalently, every row of $P^n$ tends to the same vector $pi$.
  ]
]

#warn[证明题里每一步都必须是"定义 + 定理"，不能写"因为它看起来能互相到达"。三句话分别对应三个定义：互通（存在 $m, n$ 使两步概率都为正）、周期（返回步数的 gcd）、收敛定理（三个条件同时成立）。]

== 8.6 细致平衡、可逆性与图上随机游走

=== 8.6.1 细致平衡：比"收支平衡"更强的一条

若存在概率向量 $pi$ 使得对一切 $i, j$

#fx[$pi_i p_(i j) = pi_j p_(j i)$]

就说链关于 $pi$ 满足 #term("细致平衡", "detailed balance")，或称这条链 #term("可逆", "reversible")（时间倒过来看，统计规律一样）。它的意思是：*每一对状态之间，双向的流量各自相等*——不只是"总流入 = 总流出"，而是逐对平衡。

*定理（一定要会证，三行）*：满足细致平衡 $=>$ $pi$ 是平稳分布。

#fx[$sum_i pi_i p_(i j) = sum_i pi_j p_(j i) = pi_j sum_i p_(j i) = pi_j dot 1 = pi_j$]

第一步用细致平衡，最后一步用"行和为 1"。

#warn[细致平衡是*充分条件，不是必要条件*。三状态确定性环 $1 -> 2 -> 3 -> 1$ 的 $pi = (1/3, 1/3, 1/3)$ 是平稳分布，但 $pi_1 p_(1 2) = 1/3$ 而 $pi_2 p_(2 1) = 0$，细致平衡不成立（那条链是不可逆的）。所以答案里要写 "it suffices to find $pi$ satisfying detailed balance"，而不是 "the chain must satisfy it"。]

=== 8.6.2 用法：先猜后验，比解方程组快

看到"求平稳分布"，如果矩阵长得"对称"（比如出生–死亡链、图上随机游走），就走这条路：

+ *猜*：按结构猜出 $pi$ 的比例（下面两个模型有现成公式）；
+ *验*：挑一条最典型的边，验证 $pi_i p_(i j) = pi_j p_(j i)$；由于结构对称，一般"验一条，全篇成立"；
+ *归一化*：把比例变成和为 1 的概率向量。

#phrase[It suffices to exhibit a probability vector $pi$ satisfying detailed balance. Taking $pi_i prop ...$, we get $pi_i p_(i j) = ... = pi_j p_(j i)$ for every edge, so $pi$ is stationary.][这三句话是"用细致平衡求 $pi$"的标准答案骨架，比"解方程组"短一半，而且不容易算错。]

=== 8.6.3 图上随机游走：$pi prop op("deg")$

设 $G = (V, E)$ 是连通无向图，$op("deg")(v)$ 是顶点 $v$ 的度数。#term("图上随机游走", "random walk on a graph") 的规则：每步从当前顶点 $v$ 出发，在它的 $op("deg")(v)$ 个邻居中等概率选一个走过去，即

#fx[$p_(v w) = cases(1 \/ op("deg")(v) & "if" v w in E, 0 & "otherwise")$]

它的平稳分布是

#fx[$pi_v = frac(op("deg")(v), sum_u op("deg")(u)) = frac(op("deg")(v), 2 |E|), quad "因为" sum_u op("deg")(u) = 2 |E|$]

验证只要一行：对每条边 $v w$，
$pi_v p_(v w) = frac(op("deg")(v), 2|E|) dot frac(1, op("deg")(v)) = frac(1, 2|E|) = frac(op("deg")(w), 2|E|) dot frac(1, op("deg")(w)) = pi_w p_(w v)$。
两边都等于 $1 slash (2|E|)$，与 $v, w$ 无关——这就是"对称"的好处。

两个必须一起说的注意点：

+ 随机游走*一定可逆*，所以 $pi prop op("deg")$ 对任何连通无向图都成立，不必解方程。
+ 但*不一定收敛*：若图是二分图（树、偶环都是），链的周期为 2，$P^n$ 振荡；此时 $pi$ 仍是平稳分布，时间平均仍收敛到 $pi$。要"收敛到 $pi$"，还得图*非二分*（存在奇环，或某个顶点有自环）。

#tip[常用推论（了解即可）：不可约有限链中，从 $i$ 出发*首次回到* $i$ 的期望步数是 $1 slash pi_i$。对图上随机游走就是 $2|E| slash op("deg")(v)$——顶点越"冷门"（度越小），回去越慢。这句话常被用来出"expected return time"的小题。]

=== 8.6.4 例题：三角形加一个悬挂点

#ex("图上随机游走：求平稳分布与返回时间")[
  图有 4 个顶点：$1, 2, 3$ 两两相连（三角形），$4$ 只与 $3$ 相连。质点每步等概率走到相邻顶点。(a) 求平稳分布。(b) 求从顶点 4 出发、首次回到 4 的期望步数。
  #cn[读题：度数是 $op("deg")(1) = op("deg")(2) = 2$、$op("deg")(3) = 3$、$op("deg")(4) = 1$，总度数为 8（边数 4）。(a) 直接 $pi prop op("deg")$，再用细致平衡验证，不必解方程。(b) 用 $1 slash pi_4$。]
  #eng[
    (a) The degrees are $2, 2, 3, 1$, and $sum_v op("deg")(v) = 8 = 2|E|$ with $|E| = 4$. Hence
    $pi = (2/8, 2/8, 3/8, 1/8) = (1/4, 1/4, 3/8, 1/8)$.
    To verify, take any edge, say $3 - 4$: $pi_3 p_(3 4) = (3/8)(1/3) = 1/8$ and $pi_4 p_(4 3) = (1/8)(1) = 1/8$, so detailed balance holds on this edge; the same computation gives $1/8$ on every edge, hence $pi$ is stationary.
    (b) For an irreducible finite chain, the expected return time to $v$ is $1 slash pi_v$. Thus the expected return time to vertex 4 is
    $1 slash pi_4 = 8 "steps"$.
    (Check by first-step analysis: if $h_v$ is the expected time to reach 4 from $v$, then $h_4 = 0$, $h_3 = 1 + (h_1 + h_2 + h_4)/3$ and $h_1 = h_2 = 1 + (h_1 + h_3)/2$, which give $h_3 = 7$ and $h_1 = h_2 = 9$, so the return time is $1 + h_3 = 8$.)
  ]
]

=== 8.6.5 出生–死亡链：一维最近邻链一定可逆

若状态是 $0, 1, dots, N$，每步只能 $i -> i + 1$（概率 $p_i$）或 $i -> i - 1$（概率 $q_i = 1 - p_i$），叫 #term("出生–死亡链", "birth–death chain")。它的细致平衡方程特别简单（只有相邻两项）：

#fx[$pi_i p_i = pi_(i+1) q_(i+1) quad ==> quad pi_(i+1) = pi_i frac(p_i, q_(i+1)) quad ==> quad pi_i prop product_(k=0)^(i-1) frac(p_k, q_(k+1))$]

这就是"一路乘过去"的公式，最后归一化。赌徒破产（8.8）、Ehrenfest（8.9）、排队模型都是它的特例；考场上一维链求 $pi$ 优先用这个，比解 $M$ 元方程组快得多。

=== 8.6.6 例题：不可逆的链长什么样

#ex("验证平稳性与可逆性")[
  三状态链：$1 -> 2$、$2 -> 3$、$3 -> 1$ 各以概率 1 前进。(a) 验证 $pi = (1/3, 1/3, 1/3)$ 是平稳分布。(b) 这条链可逆吗？(c) 周期是多少？
  #cn[读题：(a) 每列恰好有一个 1，所以"流入 = 1/3"对所有状态成立。(b) 可逆要看*每一对*的流量，$1 -> 2$ 有流量而 $2 -> 1$ 没有，立刻不可逆。(c) 只能走 $3$ 的倍数步回来。]
  #eng[
    (a) The transition matrix is $P = mat(delim: "[", 0, 1, 0; 0, 0, 1; 1, 0, 0)$. Each column contains exactly one 1, so for every $j$,
    $(pi P)_j = sum_i (1/3) p_(i j) = 1/3 = pi_j$; hence $pi P = pi$ and $pi$ is stationary.
    (b) No. For the pair $(1, 2)$ we have $pi_1 p_(1 2) = 1/3$ but $pi_2 p_(2 1) = 0$, so detailed balance fails; the chain is not reversible.
    (c) Return times to state 1 are $3, 6, 9, dots$, so the period is 3 and the chain is not aperiodic.
  ]
]

#cn[这个例子说明：*平稳分布存在、唯一、还是均匀分布，但链既不可逆也不收敛*。可逆性是一条额外的结构性质，不是"有 $pi$"的必然结果。反过来说，凡是"每对状态双向流量相等"的链（随机游走、出生–死亡链、Ehrenfest），都可以用细致平衡一行搞定 $pi$。]

=== 8.6.7 两个真实应用（一句话，了解）

+ *PageRank*：把网页当顶点、链接当边，看"随机游走者"长期停在哪一页。纯随机游走在悬挂点和二分图上会出问题（不收敛、被"吸收"），所以真实算法每步以小概率 $1 - alpha$ 跳到随机页（$alpha$ 是阻尼系数）——这一步同时保证了不可约和非周期，于是长期分布存在且唯一，它就是排名。
+ *MCMC（马尔可夫链蒙特卡洛）*：想从复杂的 $pi$ 抽样，就反过来*构造*一条以 $pi$ 为平稳分布、不可约非周期的链，从任意点出发跑足够多步，此时的 $X_n$ 近似服从 $pi$。Metropolis–Hastings 就是"按细致平衡设计转移概率"的通用配方。本章 8.10.3 那道构造题，就是这件事的迷你版。

== 8.7 吸收链：吸收概率与期望吸收时间

=== 8.7.1 三个术语

+ #term("吸收态", "absorbing state")：$p_(i i) = 1$ 的状态，一旦进去就永远不出来（图上是只有自环、没有出边的节点）。
+ #term("瞬态", "transient state")：有可能进去、也有可能再也不回来的状态。
+ #term("吸收链", "absorbing chain")：每个状态都能（以正概率）到达某个吸收态的链。此时"最终被吸收"的概率为 1，问题只剩"被哪个吸收"和"要多久"。

把吸收态排在最后，$P$ 可以分块写成 $P = mat(delim: "[", Q, R; 0, I)$，其中 $Q$ 是瞬态之间的转移、$R$ 是瞬态到吸收态的转移。这个分块在 8.7.4 会用到，列方程时不必写出来。

=== 8.7.2 首步分析：列方程的模板

设 $A$ 是"成功"的那一组吸收态。定义

+ $h_i = Pr("最终落入" A | X_0 = i)$，要的是瞬态上的 $h_i$；
+ $t_i = E["被吸收所需的步数" | X_0 = i]$。

#fx[$h_i = sum_j p_(i j) h_j quad (i "瞬态"), quad h_i = cases(1 & "if" i in A, 0 & "if" i "属于其他吸收态")$]

#fx[$t_i = 1 + sum_j p_(i j) t_j quad (i "瞬态"), quad t_i = 0 quad (i "吸收")$]

三条使用要领：

+ *先写边界条件*，再列方程。边界写错，整题白算。
+ $t_i$ 的方程里那个 "$1 +$" 是"这一步本身花掉 1 步"，永远别漏。
+ 未知数个数 = 瞬态个数；方程个数也正好这么多，解唯一（除非链不吸收）。

#phrase[Let $h_i$ be the probability of absorption in $A$ starting from $i$, and let $t_i$ be the expected number of steps until absorption. By first-step analysis, conditioning on the first transition, ... with boundary conditions $h_i = 1$ on $A$, $h_i = 0$ on the other absorbing states, and $t_i = 0$ on all absorbing states.][首步分析的标准开场白。把"conditioning on the first transition"写出来，阅卷人就知道你在用全概率公式。]

#warn[$h_i$ 的方程里*没有*常数项，$t_i$ 的方程里*有*常数项 1——这是两者唯一的区别，也是抄错的高发区。另外，边界条件是对"吸收态"写的：$h = 1$ 或 $0$、$t = 0$，不是对起点写的。]

=== 8.7.3 例题：四状态吸收链（公平赌徒破产 $N = 3$）

#ex("吸收概率与期望吸收时间")[
  状态 $0, 1, 2, 3$。$0$ 与 $3$ 是吸收态；在 $1, 2$ 处，每步以 $1/2$ 走到 $+1$、以 $1/2$ 走到 $-1$。(a) 从 $1$、$2$ 出发，最终到达 $3$（而不是 $0$）的概率。(b) 从 $1$、$2$ 出发，期望多少步被吸收。
  #cn[读题：这是"赌徒从 $i$ 元开始、每局赢 1 元或输 1 元、赢到 3 元或输到 0 元为止"的公平版。两个未知数 $h_1, h_2$、两个未知数 $t_1, t_2$，各列两个方程。]
  #eng[
    (a) Let $h_i$ be the probability of reaching 3 before 0, starting from $i$. The boundary conditions are $h_0 = 0$ and $h_3 = 1$. First-step analysis at states 1 and 2 gives
    $h_1 = frac(1, 2) h_0 + frac(1, 2) h_2 = frac(1, 2) h_2, quad h_2 = frac(1, 2) h_1 + frac(1, 2) h_3 = frac(1, 2) h_1 + frac(1, 2)$.
    Substituting the first into the second, $h_2 = frac(1, 4) h_2 + frac(1, 2)$, so $h_2 = 2/3$ and $h_1 = 1/3$.
    (b) Let $t_i$ be the expected number of steps until absorption. Now $t_0 = t_3 = 0$ and
    $t_1 = 1 + frac(1, 2) t_0 + frac(1, 2) t_2 = 1 + frac(1, 2) t_2, quad t_2 = 1 + frac(1, 2) t_1 + frac(1, 2) t_3 = 1 + frac(1, 2) t_1$.
    Substituting, $t_1 = 1 + frac(1, 2)(1 + frac(1, 2) t_1) = frac(3, 2) + frac(1, 4) t_1$, hence $t_1 = 2$ and $t_2 = 2$.
  ]
]

#cn[结果可以这样记：公平赌博下，从 $i$ 出发赢到 $N$ 的概率是 $i slash N$（这里 $1/3$、$2/3$），期望时长是 $i(N - i)$（这里 $2$、$2$）。这两个式子 8.8 会正式推一遍，考场上可以直接引用。]

=== 8.7.4 基本矩阵（了解，可用来验算）

把瞬态编号，$Q$ 为瞬态之间的转移子矩阵，则 #term("基本矩阵", "fundamental matrix") $N = (I - Q)^(-1)$ 的第 $(i, j)$ 元是"从瞬态 $i$ 出发、被吸收前访问 $j$ 的期望次数"。由此

#fx[$t = N bold(1), quad "吸收概率矩阵" = N R$]

上例中 $Q = mat(delim: "[", 0, 1/2; 1/2, 0)$，故 $I - Q = mat(delim: "[", 1, -1/2; -1/2, 1)$，求逆得 $N = mat(delim: "[", 4/3, 2/3; 2/3, 4/3)$，于是 $t = N bold(1) = (2, 2)$，与 (b) 一致。*考场上不必用矩阵求逆*，首步分析更快；但这个公式可以当验算工具，也能回答"期望访问次数"这种题（8.7.6）。

=== 8.7.5 例题：被吸收前访问某状态的期望次数

#ex("期望访问次数：首步分析与基本矩阵两种算法")[
  仍用 8.7.3 的链（$0, 3$ 吸收，$1, 2$ 之间等概率左右走）。(a) 从 $1$ 出发，被吸收前访问状态 $2$ 的期望次数（把出发时刻算作第 0 步）。(b) 用基本矩阵验证。
  #cn[读题："访问次数"与"吸收时间"的方程长得很像，区别是：每访问一次目标状态就 $+1$。所以 $u_2$ 的方程有常数项、$u_1$ 的没有。]
  #eng[
    (a) Let $u_i$ be the expected number of visits to state 2 before absorption, starting from $i$ (counting time 0). Since states 0 and 3 are absorbing and never visit 2, $u_0 = u_3 = 0$, and
    $u_2 = 1 + frac(1, 2) u_1 + frac(1, 2) u_3 = 1 + frac(1, 2) u_1, quad u_1 = frac(1, 2) u_0 + frac(1, 2) u_2 = frac(1, 2) u_2$.
    Substituting, $u_2 = 1 + frac(1, 4) u_2$, so $u_2 = 4/3$ and $u_1 = 2/3$.
    (b) With $Q = mat(delim: "[", 0, 1/2; 1/2, 0)$, $N = (I - Q)^(-1) = mat(delim: "[", 4/3, 2/3; 2/3, 4/3)$. The $(1, 2)$ entry of $N$ is the expected number of visits to state 2 starting from state 1, namely $2/3$, which agrees with (a); also the first row of $N$ sums to $4/3 + 2/3 = 2$, the expected absorption time from state 1.
  ]
]

#cn[顺便得到一个好用的检查：*$N$ 的第 $i$ 行之和 = 从 $i$ 出发的期望吸收时间 $t_i$*，因为"每一步都恰好访问某个瞬态一次"。这条恒等式能在一秒内验证 $N$ 算对没有。]

=== 8.7.6 有多个吸收态时：极限分布依赖初始

若吸收态不止一个（上面的 $0$ 和 $3$），链是*可约*的，于是：

+ $P^n$ *不收敛*（不同起点收敛到不同的行）；
+ 平稳分布*不唯一*：$(1, 0, 0, 0)$、$(0, 0, 0, 1)$ 以及它们的任意凸组合都是；
+ "长期待在哪个吸收态"由 $h_i$ 决定，而 $h_i$ 依赖起点。

这正是 8.5 收敛定理里"不可约"那一行的具体样子。概念题若问"这条链有平稳分布吗？唯一吗？"，标准答法是：

#phrase[There are infinitely many stationary distributions: each absorbing state gives one, and any convex combination of them is again stationary; the limit distribution depends on the initial state.]["无穷多个平稳分布 = 每个吸收态一个 + 任意凸组合"，这句话答概念题足够。]

=== 8.7.7 例题：三个瞬态、两个吸收态（考试最常见的规模）

考场上真正会出现的是*三个瞬态*的链——恰好是"手算三元一次方程组"的上限。下面这道题把整个流程走一遍。

#ex("分拣站模型：三个瞬态、两个吸收态")[
  一个包裹在三个分拣站 $1, 2, 3$ 之间流转，最终要么被正确投递（吸收态 $A$），要么被退回发件人（吸收态 $B$）。转移规则：
  在 1 号站，以 $1/2$ 留下、$1/2$ 转到 2 号站；
  在 2 号站，以 $1/4$ 转回 1 号站、$1/4$ 留下、$1/4$ 转到 3 号站、$1/4$ 直接投递成功；
  在 3 号站，以 $1/2$ 转回 2 号站、$1/2$ 被退回。
  (a) 从各站出发，最终被正确投递的概率。(b) 从各站出发，期望经过多少个站（含出发的那一站）？(c) 从 3 号站出发，被退回的概率。
  #cn[读题：$A$、$B$ 是吸收态，$h_A = 1$、$h_B = 0$、$t_A = t_B = 0$。三个瞬态列三个方程。注意 (c) 是 $1 - h_3$，不必重算。]
  #eng[
    (a) Let $h_i$ be the probability of eventual delivery to $A$ starting from station $i$. With $h_A = 1$ and $h_B = 0$,
    $h_1 = frac(1, 2) h_1 + frac(1, 2) h_2, quad h_2 = frac(1, 4) h_1 + frac(1, 4) h_2 + frac(1, 4) h_3 + frac(1, 4), quad h_3 = frac(1, 2) h_2 + frac(1, 2) dot 0$.
    The first equation gives $h_1 = h_2$; write $h_1 = h_2 = h$. Then $h_3 = h/2$ and the second equation becomes
    $h = frac(1, 4) h + frac(1, 4) h + frac(1, 8) h + frac(1, 4)$, i.e. $frac(3, 8) h = frac(1, 4)$, so $h = 2/3$. Hence
    $h_1 = h_2 = 2/3$, $h_3 = 1/3$.
    (b) Let $t_i$ be the expected number of stations visited, starting from $i$. Then
    $t_1 = 1 + frac(1, 2) t_1 + frac(1, 2) t_2, quad t_2 = 1 + frac(1, 4) t_1 + frac(1, 4) t_2 + frac(1, 4) t_3, quad t_3 = 1 + frac(1, 2) t_2$.
    The first equation gives $t_1 = 2 + t_2$ and the third $t_3 = 1 + t_2 slash 2$. Substituting into the second,
    $frac(3, 4) t_2 = 1 + frac(1, 4)(2 + t_2) + frac(1, 4)(1 + t_2 slash 2) = frac(7, 4) + frac(3, 8) t_2$,
    so $frac(3, 8) t_2 = frac(7, 4)$, i.e. $t_2 = 14/3$. Therefore $t_1 = 20/3$, $t_3 = 10/3$, i.e. about $6.7$, $4.7$ and $3.3$ stations.
    (c) The probability of being returned from station 3 is $1 - h_3 = 1 - 1/3 = 2/3$.
  ]
]

#tip[三个未知数、三个方程时，先找"哪个方程最简单"（上题的第一式直接给出 $h_1 = h_2$），把未知数减到一到两个，再代入。别一上来就写矩阵消元——手算时"代换"比"消元"快，也不容易出错。]

== 8.8 赌徒破产（Gambler's Ruin）

=== 8.8.1 模型

赌徒初始有 $i$ 元（$0 <= i <= N$），每局以概率 $p$ 赢 1 元、以概率 $q = 1 - p$ 输 1 元，直到钱变成 $N$（赢够，收手）或 $0$（破产）。状态就是钱数，$0$ 与 $N$ 是吸收态。问：*破产概率*与*期望赌博局数*。

这是吸收链最重要的实例，也是唯一一个值得把闭式背下来的模型。

=== 8.8.2 破产概率：首步方程 + 差分方程

记 $h_i = Pr("先到" N "而非" 0 | X_0 = i)$，边界 $h_0 = 0$、$h_N = 1$，首步分析给出

#fx[$h_i = p h_(i+1) + q h_(i-1), quad 1 <= i <= N - 1$]

这是二阶常系数线性差分方程。把 $h_i = r^i$ 代进去得 $r = p r^2 + q$，即 $p r^2 - r + q = 0$，两根为 $r = 1$ 与 $r = q slash p$。于是

+ *公平情形* $p = q = 1/2$：重根，通解为 $h_i = A + B i$，代入边界得 $h_i = i slash N$。
+ *有偏情形* $p != q$：通解 $h_i = A + B (q slash p)^i$，代入 $h_0 = 0$、$h_N = 1$ 得

#fx[$h_i = frac(1 - (q slash p)^i, 1 - (q slash p)^N), quad p != q$]

验算：$i = 0$ 给 0，$i = N$ 给 1，且 $p = 1/2$ 时取极限正好回到 $i slash N$（用洛必达或展开）。破产概率就是 $1 - h_i$。

注意 $p < q$ 时 $q slash p > 1$，分子分母都很大，极限下 $h_i -> 0$——*赌场有优势时，赌得越久越接近必输*。

=== 8.8.3 期望时长

记 $t_i = E["被吸收的步数" | X_0 = i]$，$t_0 = t_N = 0$，首步分析给出

#fx[$t_i = 1 + p t_(i+1) + q t_(i-1)$]

+ *公平情形*：$t_i = 1 + (t_(i+1) + t_(i-1)) slash 2$，整理成 $t_(i+1) - 2 t_i + t_(i-1) = -2$。二阶差分是常数，所以 $t_i$ 是二次函数 $t_i = -i^2 + C i + D$，由 $t_0 = 0$ 得 $D = 0$，由 $t_N = 0$ 得 $C = N$，即

#fx[$t_i = i (N - i), quad p = q = 1/2$]

2. *有偏情形*：非齐次项是常数，特解取 $i slash (q - p)$，齐次解 $A + B (q slash p)^i$，用边界定出

#fx[$t_i = frac(i, q - p) - frac(N, q - p) dot frac(1 - (q slash p)^i, 1 - (q slash p)^N), quad p != q$]

#warn[这两个闭式（$h_i$ 与 $t_i$）如果题目没给，*不要直接写"由公式得"*——先写首步方程，再写 "Solving this linear system gives ..."，把闭式当解方程的结果写出来。老师要看的是方程列对没有。若题目给了公式，就直接代，别浪费时间解。]

=== 8.8.4 例题：$N = 5$、$i = 2$、$p = 0.4$

#ex("有偏赌徒破产：破产概率与期望局数")[
  赌徒从 2 元开始，每局赢 1 元的概率 $p = 0.4$，输 1 元的概率 $q = 0.6$；钱到 5 元或 0 元就停。(a) 求赢到 5 元的概率。(b) 求期望赌博局数。(c) 与公平赌博（$p = 0.5$）比较。
  #cn[读题：$q slash p = 1.5$，$i = 2$，$N = 5$。先算 $(q slash p)^i = 2.25$、$(q slash p)^N = 7.59375$，再代两个闭式。数字不漂亮是正常的，答案保留三位小数即可。]
  #eng[
    (a) With $p = 0.4$, $q = 0.6$, $r = q slash p = 1.5$, $i = 2$, $N = 5$,
    $h_2 = frac(1 - r^2, 1 - r^5) = frac(1 - 2.25, 1 - 7.59375) = frac(1.25, 6.59375) approx 0.1896$.
    So the probability of reaching 5 before 0 is about $0.19$, and the probability of ruin is about $0.81$.
    (b) With $q - p = 0.2$,
    $t_2 = frac(2, 0.2) - frac(5, 0.2) dot frac(1 - 2.25, 1 - 7.59375) = 10 - 25 (0.1896) approx 5.26$,
    so the game lasts about 5.3 rounds on average.
    (c) If $p = 0.5$, then $h_2 = 2/5 = 0.4$ and $t_2 = 2 dot 3 = 6$. The casino's edge cuts the winning probability from $0.4$ to $0.19$ while barely changing the expected duration.
  ]
]

#cn[三个数字对照着看最有意思：公平时赢面 40%、平均 6 局；$p = 0.4$ 时赢面掉到 19%，但平均局数几乎没变（5.3）。这说明"赌场优势"主要吃掉的是*赢的概率*，不是*玩的时间*——期望时长对 $p$ 的依赖很弱，这正是"久赌必输"的数学版本。]

=== 8.8.5 一句推广

若对手资金无穷（$N -> oo$）：$p <= q$ 时 $h_i -> 0$，即*必破产*；$p > q$ 时 $h_i -> 1 - (q slash p)^i > 0$，还有活路。所以"跟无限富的庄家赌，只有当你每局期望为正时才可能长期存活"。

== 8.9 Ehrenfest 模型（了解）

=== 8.9.1 模型与转移概率

两个盒子共装 $N$ 个分子。每步*随机选一个分子*（$N$ 个等可能），把它从所在盒子搬到另一个盒子。状态取"左盒中的分子数" $i = 0, 1, dots, N$。若左盒有 $i$ 个，则

#fx[$p_(i, i - 1) = frac(i, N), quad p_(i, i + 1) = frac(N - i, N)$]

（选中的分子在左盒就搬到右盒，左盒少一个；反之多一个。）这是一个出生–死亡链。

=== 8.9.2 平稳分布是二项分布

猜 $pi_i = binom(N, i) 2^(-N)$（即 $"Bin"(N, 1/2)$），用细致平衡验一条边：

#fx[$pi_i p_(i, i + 1) = binom(N, i) 2^(-N) dot frac(N - i, N), quad pi_(i+1) p_(i+1, i) = binom(N, i + 1) 2^(-N) dot frac(i + 1, N)$]

而 $binom(N, i)(N - i) = frac(N!, i!(N - i - 1)!) = binom(N, i + 1)(i + 1)$，两边相等，故细致平衡成立，$pi$ 是平稳分布。

直觉：长期看，每个分子独立地"有一半时间在左盒"，所以左盒分子数服从 $"Bin"(N, 1/2)$，均值 $N slash 2$。这就是"从全部在左盒出发，最终会回到'一半一半'"的热力学第二定律版本。

=== 8.9.3 例题：$N = 3$ 的具体数字

#ex("Ehrenfest 模型（N = 3）：写矩阵、求 π、判收敛")[
  3 个分子，状态 $i = 0, 1, 2, 3$ 为左盒分子数。(a) 写出转移矩阵。(b) 求平稳分布。(c) $P^n$ 收敛吗？
  #cn[读题：$i = 0$ 时只能 $0 -> 1$（概率 1）；$i = 1$ 时 $1 -> 0$ 概率 $1/3$、$1 -> 2$ 概率 $2/3$；$i = 2$ 时 $2 -> 1$ 概率 $2/3$、$2 -> 3$ 概率 $1/3$；$i = 3$ 时只能 $3 -> 2$。(b) 代 $"Bin"(3, 1/2)$ 得 $(1/8, 3/8, 3/8, 1/8)$。(c) 每步都改变 $i$ 的奇偶性。]
  #eng[
    (a) The transition matrix, with states ordered $0, 1, 2, 3$, is
    $P = mat(delim: "[", 0, 1, 0, 0; 1/3, 0, 2/3, 0; 0, 2/3, 0, 1/3; 0, 0, 1, 0)$.
    (b) By 8.9.2 with $N = 3$, $pi_i = binom(3, i) 2^(-3)$, so $pi = (1/8, 3/8, 3/8, 1/8)$. As a check, $pi_1 p_(1 2) = (3/8)(2/3) = 1/4$ and $pi_2 p_(2 1) = (3/8)(2/3) = 1/4$, so detailed balance holds.
    (c) No. Every step changes the parity of $i$, so the chain is bipartite with period 2 and $P^n$ oscillates; the time averages still converge to $pi$, which is stationary.
  ]
]

=== 8.9.4 两个值得知道的事实

+ *周期为 2*：每步必然改变 $i$ 的奇偶性，所以是二分图，$P^n$ 不收敛（在"奇数步"和"偶数步"两个分布之间振荡）。但时间平均收敛到 $pi$，$pi$ 本身也是平稳分布——又一次印证"平稳 ≠ 收敛"。
+ *"全在左盒"的期望返回时间*是 $1 slash pi_0 = 2^N$ 步。$N = 100$ 时这个数约等于 $10^30$，所以现实中等不到——这就是"熵减事件概率极小、但并非不可能"的定量说法。

== 8.10 期末风格仿真题（按 2023 卷难度自拟）

本章没有真题、也没有作业，下面三题是按 2023 卷其他计算题的难度与问法自拟的，*不是真题*，只用来练手与自测。做题之前先看一遍下面的句式表——本章的英文答案有很强的套路，把开头和衔接句背下来，写的时候只需要填数字。

#[
  #set text(size: 9pt)
  #table(columns: (auto, 1.9fr), inset: (x: 5pt, y: 1.6pt),
    [场合], [照抄的句子],
    [建模], [Let $X_n$ denote ... Then $X_n$ is a Markov chain with states ...; the transition matrix is $P = ...$, whose rows sum to 1.],
    [两步概率], [By the Chapman–Kolmogorov equation, $p_(i j)^(2) = sum_k p_(i k) p_(k j)$; equivalently, sum over the intermediate states.],
    [求 $pi$], [Solving the balance equations $pi = pi P$ together with $sum_i pi_i = 1$ gives $pi = ...$; one equation is redundant since the rows of $P$ sum to 1.],
    [用细致平衡], [It suffices to exhibit a probability vector satisfying detailed balance: $pi_i p_(i j) = pi_j p_(j i)$ for every edge.],
    [判收敛], [The chain is irreducible and aperiodic ($p_(1 1) > 0$), so by the convergence theorem $P^n$ converges and every row tends to $pi$.],
    [判不收敛], [The chain is reducible / periodic with period $d$, so $P^n$ does not converge; the limit (if any) depends on the initial state.],
    [首步分析], [By first-step analysis, conditioning on the first transition, $h_i = sum_j p_(i j) h_j$ with $h_i = 1$ on $A$ and $h_i = 0$ on the other absorbing states.],
    [期望时间], [Let $t_i$ be the expected number of steps until absorption; then $t_i = 1 + sum_j p_(i j) t_j$ for transient $i$, with $t_i = 0$ on the absorbing states.],
    [解方程], [Solving this linear system gives $h_1 = ...$ and $t_1 = ...$; substituting back verifies the boundary conditions.],
  )
]

=== 8.10.1 概念判断（5 分）

#ex("判断正误并说明理由")[
  判断下列五句话，对的说明理由，错的给出反例。(a) 只要矩阵每行和为 1，它就是某条马尔可夫链的转移矩阵。(b) 有限不可约链的平稳分布唯一。(c) 若平稳分布存在，则 $P^n$ 收敛到它。(d) 若 $pi$ 满足细致平衡，则 $pi$ 是平稳分布。(e) 吸收链的极限分布与初始分布无关。
  #cn[读题：五句话分别考"非负"、"不可约 ⇒ 唯一"、"平稳 ≠ 收敛"、"细致平衡 ⇒ 平稳"、"可约 ⇒ 依赖初始"。全是本章的概念骨架，答的时候一句理由就够。]
  #eng[
    (a) False. Every row must also be nonnegative; for example $mat(delim: "[", 2, -1; 0, 1)$ has row sums 1 but is not a transition matrix.
    (b) True. For a finite irreducible chain the stationary distribution exists, is unique, and has all entries strictly positive.
    (c) False. $P = mat(delim: "[", 0, 1; 1, 0)$ has the stationary distribution $(1/2, 1/2)$, but $P^(2k) = I$ and $P^(2k+1) = P$, so $P^n$ does not converge; the chain is periodic.
    (d) True. Summing $pi_i p_(i j) = pi_j p_(j i)$ over $i$ gives $sum_i pi_i p_(i j) = pi_j sum_i p_(j i) = pi_j$, so $pi P = pi$.
    (e) False. If there are several absorbing states, the limit distribution is the absorption distribution, which depends on the initial state.
  ]
]

=== 8.10.2 综合计算（15 分）

#ex("四状态链：两步概率、平稳分布、命中时间")[
  状态 $1, 2, 3, 4$，转移矩阵为

  #fx[$P = mat(delim: "[", 0.5, 0.5, 0, 0; 0.25, 0.5, 0.25, 0; 0, 0.25, 0.5, 0.25; 0, 0, 0.5, 0.5)$]

  (a)（3 分）求 $Pr(X_2 = 3 | X_0 = 1)$。(b)（4 分）求平稳分布 $pi$。(c)（3 分）$P^n$ 收敛吗？说明理由。(d)（5 分）求从状态 1 出发首次到达状态 4 的期望步数。
  #cn[读题：(a) 只需 $P^2$ 的 $(1, 3)$ 元，可以只算两条路径（$1 -> 1 -> 3$ 与 $1 -> 2 -> 3$）。(b) 这是出生–死亡链，用 8.6.5 的连乘公式或逐条细致平衡，比解四元方程组快得多。(c) 看有没有自环。(d) 令 $h_4 = 0$，对 $1, 2, 3$ 列三个方程——注意这里是"命中"不是"吸收"，所以 $h_1$ 的方程里不含"停下"的项。]
  #eng[
    (a) Only two two-step paths lead from 1 to 3: $1 -> 1 -> 3$ and $1 -> 2 -> 3$. Hence
    $Pr(X_2 = 3 | X_0 = 1) = (0.5)(0) + (0.5)(0.25) = 0.125 = 1/8$.
    (b) This is a birth–death chain with $p_1 = 0.5$, $p_2 = p_3 = 0.25$ and $q_2 = q_3 = 0.25$, $q_4 = 0.5$. Detailed balance gives
    $pi_1 (0.5) = pi_2 (0.25), quad pi_2 (0.25) = pi_3 (0.25), quad pi_3 (0.25) = pi_4 (0.5)$,
    so $pi_2 = 2 pi_1$, $pi_3 = pi_2 = 2 pi_1$, $pi_4 = pi_3 slash 2 = pi_1$. Normalizing, $pi_1 (1 + 2 + 2 + 1) = 6 pi_1 = 1$, hence
    $pi = (1/6, 1/3, 1/3, 1/6)$.
    (c) Yes. The chain is irreducible (each state communicates with all others along the path) and aperiodic ($p_(1 1) = 0.5 > 0$), so by the convergence theorem $P^n$ converges, and every row tends to $pi$.
    (d) Let $h_i$ be the expected number of steps to reach 4 from $i$; then $h_4 = 0$ and, for $i = 1, 2, 3$, $h_i = 1 + sum_j p_(i j) h_j$. Concretely,
    $h_1 = 1 + 0.5 h_1 + 0.5 h_2, quad h_2 = 1 + 0.25 h_1 + 0.5 h_2 + 0.25 h_3, quad h_3 = 1 + 0.25 h_2 + 0.5 h_3$.
    The first equation gives $h_1 = 2 + h_2$; substituting into the second and third and solving yields $h_2 = 16$, $h_3 = 10$, and therefore $h_1 = 18$ steps.
  ]
]

=== 8.10.3 构造题（5 分）

#ex("构造一个链，使平稳分布为给定向量")[
  构造一条三状态、不可约、非周期的马尔可夫链，使其平稳分布为 $pi = (1/2, 1/3, 1/6)$。
  #cn[读题：这类题永远不是"唯一答案"，只要能验证 $pi P = pi$ 且不可约、非周期就行。最快的构造是"每一行都取 $pi$"；想要一个不那么退化的，就用"流入 = 流出"逐列配平。]
  #eng[
    Simplest construction: take every row equal to $pi$,
    $P = mat(delim: "[", 1/2, 1/3, 1/6; 1/2, 1/3, 1/6; 1/2, 1/3, 1/6)$.
    Then $pi P = pi (pi bold(1)^T) = (pi bold(1)) pi = pi$ because $sum_i pi_i = 1$; all entries are positive, so the chain is irreducible and aperiodic; and $P^n = P$, so it converges to $pi$ immediately.
    A less degenerate example is
    $P = mat(delim: "[", 1/2, 1/2, 0; 1/2, 1/4, 1/4; 1/2, 0, 1/2)$,
    for which $pi P = (1/2, 1/3, 1/6)$ can be checked column by column; it is irreducible ($1 <-> 2 <-> 3 <-> 1$) and aperiodic ($p_(1 1) = 1/2 > 0$).
  ]
]

#cn[验证一下第二个答案的第 2 列：$(1/2)(1/2) + (1/3)(1/4) + (1/6)(0) = 1/4 + 1/12 = 1/3$ ✓；第 3 列：$(1/3)(1/4) + (1/6)(1/2) = 1/12 + 1/12 = 1/6$ ✓。自己构造时也这样逐列验算，比整矩阵相乘快。]

=== 8.10.4 反求未知元（6 分）

#ex("已知平稳分布，反求矩阵里的参数")[
  三状态链

  #fx[$P = mat(delim: "[", 0.5, 0.3, 0.2; x, 0.4, 0.6 - x; 0.1, y, 0.9 - y)$]

  其中 $x, y$ 是待定参数。已知 $pi = (2/5, 2/5, 1/5)$ 是该链的平稳分布，求 $x$ 与 $y$。
  #cn[读题：行和已经自动为 1（$0.6 - x$ 与 $0.9 - y$ 就是为此设计的）。所以只需把 $pi$ 代进 $pi = pi P$ 的两条方程，每条只含一个未知数，解一元一次方程即可。这类题不需要解方程组，考的是"敢不敢代"。]
  #eng[
    Since $pi P = pi$, for each state $j$ we need $pi_j = sum_i pi_i p_(i j)$. For $j = 1$,
    $frac(2, 5) = frac(2, 5)(0.5) + frac(2, 5) x + frac(1, 5)(0.1)$, i.e. $0.4 = 0.2 + 0.4 x + 0.02$,
    so $0.4 x = 0.18$ and $x = 0.45$. For $j = 2$,
    $frac(2, 5) = frac(2, 5)(0.3) + frac(2, 5)(0.4) + frac(1, 5) y$, i.e. $0.4 = 0.12 + 0.16 + 0.2 y$,
    so $0.2 y = 0.12$ and $y = 0.6$. Checking the third equation: $frac(2, 5)(0.2) + frac(2, 5)(0.15) + frac(1, 5)(0.3) = 0.08 + 0.06 + 0.06 = 0.2 = pi_3$, as required.
  ]
]

#tip[反求参数的题一定要*验第三条方程*：前两条方程解出的 $x, y$ 若与第三条冲突，说明题目数据本身不自洽（或者你抄错了）。验算只要一行，能救一整题。]

== 8.11 本章易错点

#warn[矩阵行列看反。$p_(i j)$ 是"从 $i$ 到 $j$"，行和才是 1。把行列看反，$P^n$ 与 $pi = pi P$ 全错。]
#warn[把 $P^n$ 算成逐元素 $n$ 次方。$P^2$ 要走矩阵乘法；两步概率要按"中间状态"分类求和。]
#warn[$t_i$ 的方程漏掉常数 1，或把 $h_i$ 的方程也加上 1。$h$ 无常数项、$t$ 有常数项，边界条件 $h = 1$ 或 $0$、$t = 0$ 写在吸收态上。]
#warn[把"平稳分布唯一"当成"总是成立"。可约链（多个吸收态）有无穷多个平稳分布，每个闭类一个，凸组合仍是。]
#warn[把"平稳分布存在"当成"$P^n$ 收敛"。二态交替链的 $pi = (1/2, 1/2)$ 存在，但 $P^n$ 振荡；收敛必须加"非周期"。]
#warn[判断非周期时忘了不可约的前提。自环 $p_(i i) > 0$ 只保证*状态 $i$* 非周期；要说明整条链非周期，得先有不可约（否则不同闭类的周期可以不同）。]
#warn[图上随机游走的 $pi$ 忘了归一化。$pi prop op("deg")(v)$ 只是比例，必须除以 $sum_u op("deg")(u) = 2|E|$；二分图还要额外说明"不收敛但平稳"。]
#warn[赌徒破产直接套闭式而不写首步方程。题目没给公式时，先写 $h_i = p h_(i+1) + q h_(i-1)$ 与边界，再解；否则过程分全丢。]

== 8.12 本章自测清单

#chk[能用自己的话解释马尔可夫性，并说清"每步独立"和"给定现在则与过去独立"的区别。]
#chk[给一段文字描述，能在 3 分钟内写出转移矩阵，并逐行检查行和为 1。]
#chk[能写出 C-K 方程，并解释 $p_(i j)^(2) = sum_k p_(i k) p_(k j)$ 里的 $k$ 是什么。]
#chk[能算 $3 times 3$ 矩阵的 $P^2$，并用"行和仍为 1"验算。]
#chk[能写出 $mu_n = mu_0 P^n$，并说明为什么 $mu_0 = e_i$ 时 $mu_n$ 就是 $P^n$ 的第 $i$ 行。]
#chk[能解 $pi = pi P$ 加归一化，并说清"为什么可以丢掉一个方程"。]
#chk[能默写收敛定理的三个条件，并各举一个反例说明缺一不可。]
#chk[能用细致平衡三行证明"$pi$ 是平稳分布"，并说出它为什么只是充分条件。]
#chk[能默写图上随机游走的 $pi_v = op("deg")(v) slash (2|E|)$ 并现场验证一条边。]
#chk[能用首步分析列吸收概率、期望吸收时间、期望访问次数的方程，边界条件不写错。]
#chk[能默写赌徒破产的 $h_i = i slash N$（公平）与 $t_i = i(N - i)$（公平），并知道有偏时的两个闭式长什么样。]
#chk[能说出 Ehrenfest 的 $pi$ 是 $"Bin"(N, 1/2)$，以及它为什么周期为 2、为什么 $P^n$ 不收敛。]

*本章英文术语表（背这一列就够应付英文题）*

#[
  #set text(size: 9pt)
  #table(columns: (auto, 1.05fr, 1.75fr), inset: (x: 5pt, y: 1.4pt),
    [中文], [English], [一句话解释],
    [马尔可夫链], [Markov chain], [未来只由现在决定的随机过程],
    [马尔可夫性], [Markov property], [$Pr(X_(n+1) | X_n, dots, X_0) = Pr(X_(n+1) | X_n)$],
    [转移概率], [transition probability], [$p_(i j) = Pr(X_(n+1) = j | X_n = i)$],
    [转移矩阵], [transition matrix], [第 $i$ 行是从 $i$ 出发的去向分布，行和为 1],
    [$n$ 步转移], [$n$-step transition], [$p_(i j)^(n)$，即 $P^n$ 的 $(i, j)$ 元；$P^(m + n) = P^m P^n$],
    [平稳分布], [stationary distribution], [$pi = pi P$ 且 $sum pi_i = 1$],
    [不可约], [irreducible], [任意两个状态互通],
    [周期], [period], [回到自身步数的 gcd；$d = 1$ 即非周期],
    [非周期], [aperiodic], [存在自环，或非二分结构],
    [细致平衡], [detailed balance], [$pi_i p_(i j) = pi_j p_(j i)$；满足它的链叫可逆（reversible）],
    [随机游走], [random walk on a graph], [$pi_v prop op("deg")(v)$],
    [吸收态], [absorbing state], [$p_(i i) = 1$，进去就出不来],
    [瞬态], [transient state], [可能一去不回的状态],
    [首步分析], [first-step analysis], [按第一步的去向用全概率公式列方程],
    [吸收概率], [absorption probability], [$h_i$，最终落入指定吸收态的概率],
  )
]

#v(-0.2em)
#text(size: 8.5pt, fill: gray)[来源：Blitzstein & Hwang《Introduction to Probability》第 11 章（Markov Chains，11.1–11.5）；2026 秋课程大纲新增主题，老师未讲完、无配套作业与真题；8.10 三题为按 2023 期末卷难度自拟的仿真题，非真题。]
