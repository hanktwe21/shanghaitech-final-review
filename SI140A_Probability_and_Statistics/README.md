# SI140A · Probability and Statistics for EECS

ShanghaiTech · 2026 Fall · 文鼎柱 / 吴幼龙

## Files

| File | Pages | What it is |
|---|---|---|
| [`SI140A_Probability_and_Statistics_Final_Review.pdf`](SI140A_Probability_and_Statistics_Final_Review.pdf) | 140 | 期末复习讲义（中文讲解 + 英文考场解答 + 2023 真题全解 + 模拟卷 + 公式卡 + B 站视频对照） |
| [`SI140A_Formula_Sheet_A4_Double_Sided.pdf`](SI140A_Formula_Sheet_A4_Double_Sided.pdf) | 2 | A4 双面公式纸，纯黑白，可直接打印 |
| [`src/`](src) | — | Typst 源文件（`main.typ` + `ch0–ch10.typ` + `template.typ` + `fig/`） |

## Exam format (as of 2026 Fall)

- 纸质闭卷，180 分钟，9 道大题，满分 100；
- 全英文命题，解答也用英文写；
- 卷末只附 Bayes 公式表与全概率公式表，常见分布的 PMF/PDF/均值/方差**不提供**。

## Rebuild

```bash
cd src
typst compile main.typ ../SI140A_Probability_and_Statistics_Final_Review.pdf
typst compile cheatsheet.typ ../SI140A_Formula_Sheet_A4_Double_Sided.pdf
```

Requires Typst ≥ 0.13 (tested on 0.15.1). Fonts: `Helvetica Neue` + `Hiragino Sans GB` (macOS); on Linux replace them in `template.typ` with `DejaVu Sans` + `Noto Sans CJK SC`.

## Scope

Probability & counting · conditional probability · discrete & continuous random variables · expectation & variance · joint distributions & transformations · conditional expectation · inequalities & Monte Carlo · statistical inference · Markov chains.

Content is based on the course slides (L1–L8), Homework 1–10 and the 2023 Spring final exam. It is **not** official material; the exam scope of any given year is decided by the instructor.
