# Report

**Final version: [`fourier_report.pdf`](fourier_report.pdf).** It was written on Overleaf, so the Overleaf project is the source of the final text.
The `.tex` files below are the early annotated skeleton (section owners, word targets, guidance boxes) from before the writing moved to Overleaf; they do not match the final report.

Final report (30% of the grade), due **16 December 2026** on Turnitin. Official BAM template (`bam-project.cls`, unchanged), **one column**, currently in `annotated` mode: the compiled PDF shows blue boxes saying what goes in each section, what to study, and which formulas, figures and intuition to include.

## Files

| File | What |
|---|---|
| `main.tex` | metadata, section order, the `\reportfigure` macro. Only Sophia edits it. |
| `sections/*.tex` | one file per section. Write only in your own sections. |
| `references.bib` | sources (numbered citations, `amsplain`, the template default). |
| `figures/` | figures for Overleaf. Locally `\reportfigure` also finds them in the repo's `figures/`. |
| `bam-project.cls`, `ie-sst-logo.jpeg` | template files, do not edit. |

## Who writes what

| Section | Owner | Words |
|---|---|---|
| Abstract (write last) | Sophia | 150–200 |
| 1 Introduction (motivation, research question, scope) | Sophia | ~570 |
| 2.1–2.3 Functions as vectors, basis, best approximation | Sandu | ~900 |
| 2.4–2.5 Convergence + Gibbs, smoothness vs decay | Claudia | ~700 |
| 3.1 DFT as an approximation | Sophia | ~550 |
| 3.2 FFT as an algorithm, 3.4 experimental setup | Sandu | ~650 |
| 3.3 Spectral methods and applications | Claudia | ~550 |
| 4.1 DFT results | Sophia | ~400 |
| 4.2 FFT results (+ A4) | Sandu | ~350 |
| 4.3 Application results (headline figure), 4.5 limitations | Claudia | ~750 |
| 4.4 Answer to the research question | Sophia | ~250 |
| 5 Conclusions | Sandu | ~250 |
| Declaration: teamwork paragraph / own entries | Sophia / everyone | |
| Appendix A proofs (optional) / B reproducibility | owners / Sophia | |

The brief sets no length, only "brief". We aim for the **shortest report that loses nothing**: the word counts above are upper bounds (about 4,000 words, ~10 pages in one column), not targets to fill.

**AI may not write the submitted prose.** Write your paragraphs yourself; the boxes are guidance, not text to copy.

## Compile

- **Overleaf:** upload the contents of this folder (plus the PNGs from the repo's `figures/` into `figures/`), compiler pdfLaTeX. If the IE Overleaf server is missing packages, reuse the `texmf/` bundle approach from the forest-fire project.
- **Locally:** `latexmk -pdf main.tex`.
- To check length: change `annotated` to `clean` in the first line of `main.tex`.
