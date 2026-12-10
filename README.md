# ShanghaiTech Final Review

**Exam-oriented study packs for ShanghaiTech courses.**
Every pack explains the reasoning in Chinese, writes the answers you actually hand in in English, walks through a past final paper problem by problem, and ends with a printable A4 formula sheet.

This is a personal collection, not official course material. Each pack is built from that semester's slides, homework sets and past exams, and is optimized for **closed-book paper exams** — it is not meant to be a complete textbook.

---

## Courses

| Code | Course | Term / Instructor | Review pack | Formula sheet | Size |
|---|---|---|---|---|---|
| **SI140A** | Probability and Statistics for EECS | 2026 Fall · Wen Dingzhu / Wu Youlong | [`SI140A_Probability_and_Statistics_Final_Review.pdf`](SI140A_Probability_and_Statistics/SI140A_Probability_and_Statistics_Final_Review.pdf) | [`SI140A_Formula_Sheet_A4_Double_Sided.pdf`](SI140A_Probability_and_Statistics/SI140A_Formula_Sheet_A4_Double_Sided.pdf) | 140 pp + 2 pp |

More courses will be added with the same structure.

## What a pack contains

1. **Exam intel** — question count, points, time limit, which chapter each question comes from, and what the grader actually awards points for.
2. **Chapter-by-chapter review** — every section follows *definition → when to use it → worked example*, with the example's solution written the way you would write it on the exam (in English), plus a Chinese note on the trap.
3. **Homework walkthroughs** — the assigned problems that the exam is modelled on.
4. **Past final paper, fully solved** — problem statement, what is being tested, English solution, grading points.
5. **Mock final** — same length and structure as the real thing, with solutions.
6. **Formula card** — every distribution, transform and bound on two pages, plus a "read the keyword, pick the distribution" table.
7. **Video map** — for Chinese-taught courses, which episode of which Bilibili series covers each section (and which sections no video covers).

## Repository layout

```
shanghaitech-final-review/
├── README.md
├── LICENSE
└── SI140A_Probability_and_Statistics/
    ├── README.md
    ├── SI140A_Probability_and_Statistics_Final_Review.pdf
    ├── SI140A_Formula_Sheet_A4_Double_Sided.pdf
    └── src/                      # Typst sources (main.typ, ch0–ch10.typ, fig/)
```

## Naming

```
<COURSE_CODE>_<English_Course_Name>_<Doc_Type>.pdf
```

e.g. `SI140A_Probability_and_Statistics_Final_Review.pdf`,
`SI140A_Formula_Sheet_A4_Double_Sided.pdf`.

## Building from source

Everything is typeset with [Typst](https://typst.app).

```bash
cd SI140A_Probability_and_Statistics/src
typst compile main.typ ../SI140A_Probability_and_Statistics_Final_Review.pdf
typst compile cheatsheet.typ ../SI140A_Formula_Sheet_A4_Double_Sided.pdf
```

Tested with Typst 0.15.1. Fonts: `Helvetica Neue` + `Hiragino Sans GB` (bundled with macOS); on Linux, replace them in `template.typ` with `DejaVu Sans` + `Noto Sans CJK SC`.

## Disclaimer

- Not official material, and not affiliated with ShanghaiTech University or the instructors.
- Exam scope, question style and point distribution are **inferred** from one past paper plus the syllabus — the real scope is whatever the instructor announces that term.
- The math has been checked problem by problem, but mistakes happen; please open an issue if you find one.
- Slides, homework sets and past papers remain the property of the instructors and the university. This repository only contains notes, explanations and redrawn figures written from scratch.

## Contributing

Corrections and new courses are welcome. A new course should look like this:

```
<COURSE_CODE>_<English_Course_Name>/
├── <COURSE_CODE>_<English_Course_Name>_Final_Review.pdf
├── <COURSE_CODE>_<English_Course_Name>_Formula_Sheet_A4_Double_Sided.pdf   # optional
└── src/                                                                    # optional
```

and add one row to the course table above.

## License

Text and figures are released under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/) (Copyright © 2026 hanktwe21): share and adapt freely with attribution, for non-commercial use, under the same license. Original course materials are **not** covered by this license.
