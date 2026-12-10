# ShanghaiTech Final Review · 上科大期末复习合集

> 一门课一份"能直接上考场"的复习资料：**中文讲透思路，英文写出考场答案**，附真题全解、模拟卷和一张 A4 双面公式纸。
> Final-review packs for ShanghaiTech courses — Chinese explanations, exam-ready English solutions, past-paper walkthroughs and a printable A4 formula sheet.

本仓库是个人整理的**上科大各学科期末复习资料合集**，不是官方资料。
所有资料都基于该课程当学期的课件、作业与往年真题整理，目标是**应付纸质闭卷考试**，不追求数学上的完备性。

---

## 收录课程

| 课程代码 | 课程 | 学期 / 教师 | 复习资料 | 公式纸 | 规模 |
|---|---|---|---|---|---|
| **SI140A** | Probability and Statistics for EECS（概率论与数理统计） | 2026 Fall · 文鼎柱 / 吴幼龙 | [`SI140A_Probability_and_Statistics_Final_Review.pdf`](SI140A_Probability_and_Statistics/SI140A_Probability_and_Statistics_Final_Review.pdf) | [`SI140A_Formula_Sheet_A4_Double_Sided.pdf`](SI140A_Probability_and_Statistics/SI140A_Formula_Sheet_A4_Double_Sided.pdf) | 140 页 + 2 页 |

> 后续会按同样结构继续添加其他课程。命名规则见下方「文件命名」。

---

## SI140A 概率论与数理统计 · 期末复习资料

**考试形式**：纸质闭卷，180 分钟，9 道大题，满分 100，全英文命题、要求英文作答；卷末只附 Bayes / 全概率公式表。

**内容结构**（140 页，11 章 + 附录）：

| 章 | 内容 |
|---|---|
| 第 1 章 | 期末情报（分值分布、九道题各自的出处）、知识地图、数学工具箱（Γ 函数、指数型积分、二重积分定限、正态查表）、符号约定表 |
| 第 2 章 | 前半学期速通：计数与故事证明、条件概率 / 全概率 / Bayes、PMF 与期望、指示变量、七个离散分布一张表、**PGF 专节**（为什么"相乘"对应"相加"） |
| 第 3 章 | 连续型：PDF/CDF 互推、LOTUS 与尾概率公式、Uniform / Exponential / Normal、CLT、MGF 与随机和、变量替换与逆变换 |
| 第 4 章 | 联合分布：区域积分三步法、边缘与独立、Cov / Corr、Multinomial 与 Poisson 稀疏化、雅可比、卷积、二元正态 |
| 第 5 章 | 条件期望：Adam / Eve 律、LOTE、MMSE / LLSE、随机和、HH vs HT 的三种解法；2023 真题变体五连击 |
| 第 6 章 | 不等式与蒙特卡洛：Markov / Chebyshev / Cantelli / Chernoff / Hoeffding、Jensen、LLN 与 CLT、逆变换、接受-拒绝、重要性采样 |
| 第 7 章 | 统计推断：估计量性质、矩估计、MLE（含 Uniform 边界）、三对共轭、MAP / MMSE、置信区间、假设检验 |
| 第 8 章 | 马尔可夫链：转移矩阵、C-K 方程、平稳分布三步法、细致平衡、吸收链首步分析、赌徒破产 |
| 第 9 章 | **2023 Spring 期末真题 9 题全解**（题面 → 考什么 → 英文解答 → 评分点与易错） |
| 第 10 章 | 模拟期末卷 B（9 题 100 分，含详解与评分点） |
| 第 11 章 | 公式速查卡 + 英文句式手册（考场前十分钟翻） |
| 附录 A | B 站配套视频对照表（宋浩 / 猴博士，逐节标注"看第几讲、多长时间"）+ 不会做时怎么捞分 |

**公式纸**（A4 双面 2 页，纯黑白可直接打印）：14 个分布的 PMF/PDF/均值/方差、PGF/MGF、条件期望与 MMSE/LLSE、变换与卷积、五个不等式、统计推断、马尔可夫链、常用积分，以及 12 个解题模板、关键词选分布表、10 个高频错误、英文句式。

**建议用法**：第 1 章通读（半小时内）→ 按自己薄弱的章节读第 2–8 章 → 第 9 章限时做 2023 真题 → 第 10 章模拟 → 公式纸打印带走。

---

## 文件命名

```
<课程代码>_<英文课程名>_<资料类型>.pdf
```

例如 `SI140A_Probability_and_Statistics_Final_Review.pdf`、`SI140A_Formula_Sheet_A4_Double_Sided.pdf`。
每门课一个文件夹，源文件（Typst）放在该文件夹的 `src/` 下，便于别人重新编译或修改。

## 技术栈

全部用 [Typst](https://typst.app) 排版，源文件在 `SI140A_Probability_and_Statistics/src/`：

```bash
cd SI140A_Probability_and_Statistics/src
typst compile main.typ ../SI140A_Probability_and_Statistics_Final_Review.pdf
typst compile cheatsheet.typ ../SI140A_Formula_Sheet_A4_Double_Sided.pdf
```

字体：正文 `Helvetica Neue` + `Hiragino Sans GB`（macOS 自带）；Linux 上可换成 `Noto Sans CJK SC` 与 `DejaVu Sans`。

## 免责声明

- 本仓库**不是官方资料**，与上海科技大学及任课教师无关；
- 内容依据当学期课件、作业与 2023 Spring 期末真题整理，**题型与分值判断属于个人推断**，实际考试范围以当年老师说明为准；
- 数学推导虽已逐题核对，仍可能有错；发现错误请开 issue，或直接提 PR；
- 课程讲义、课件与真题的版权归授课教师与学校所有，本仓库只包含自己撰写的讲解文本与重绘插图。

## 参与贡献

欢迎补充其他课程，或修正现有资料。新增一门课时请保持结构一致：

```
<课程代码>_<英文课程名>/
├── <课程代码>_<英文课程名>_Final_Review.pdf
├── <课程代码>_<英文课程名>_Formula_Sheet_A4_Double_Sided.pdf   # 可选
└── src/                                                       # optional
```

并在根 `README.md` 的「收录课程」表里加一行。

## License

文字与插图采用 [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/)（Copyright © 2026 hanktwe21）：可自由转载、改编，需署名、非商用、并以相同方式共享。原始课程材料（课件、作业、真题）版权归授课教师与上海科技大学所有，不在本授权范围内。
