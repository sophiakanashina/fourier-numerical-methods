# Fourier Approximation as an Orthogonal Basis Method

Numerical Methods final project, IE University 2026–27: Sophia Kanashina, Alexandru Rodideal, Claudia Gonzalez Moreno. Professor: Miguel Vaquero.
**Deadline: December 16, 2026** (report on Turnitin + presentation with Q&A).

> **Research question:** What do we gain, in accuracy, stability and computational cost, by approximating periodic functions in an orthogonal Fourier basis instead of with the polynomial interpolation and finite-difference methods covered in class?

## Status

**Final.** The submitted report is [`report/fourier_report.pdf`](report/fourier_report.pdf) (written on Overleaf).
Presentation: https://fourier-epicycles.vercel.app (source in [`presentation/`](presentation/README.md)).

## Where each figure and number in the report comes from

Run any script from the repo root (`python experiments/<script>.py`); it prints the numbers quoted in the report and saves its figure to `figures/`.

| Report | Script | Output |
|---|---|---|
| Fig. 2, Gibbs overshoot (§2.4) | `gibbs_sawtooth.py` | `gibbs_sawtooth.png` |
| Fig. 3, Table 1, coefficient decay (§2.5) | `coefficient_decay.py` | `coefficient_decay.png` |
| Vandermonde κ for N = 10, 20, 30; error of f̃₀ for 1/(2 − cos x) (§3.1) | `conditioning_and_aliasing.py` | printed only |
| Fig. 4, aliasing of sin 9x (§3.1) | `aliasing_demo.py` | `aliasing_demo.png` |
| Fig. 5, DFT convergence and fitted slopes (§4.1) | `dft_convergence.py` | `dft_convergence.png` |
| Fig. 6, Runge vs trigonometric interpolation (§4.1) | `runge_trig_vs_poly.py` | `runge_trig_vs_poly.png` |
| Fig. 7, FFT run time (§4.2) | `fft_timing.py` | `fft_timing.png` (timings depend on the machine) |
| Fig. 8, FFT round-off (§4.2) | `fft_roundoff.py` | `fft_roundoff.png` |
| Fig. 9, spectral vs finite differences, 1.9 × 10⁷ points (§4.3) | `a3_spectral_vs_fd.py` | `a3_spectral_vs_fd.png` |
| Fig. 10, compression (§4.3) | `a1_compression.py` | `a1_compression.png` |
| Fig. 11, denoising (§4.3) | `a2_denoising.py` | `a2_denoising.png` |
| Fig. 12, DFT as a centre of mass (App. B) | `winding_demo.py` | `winding_demo.png` |

The PNGs in `figures/` are exactly the ones in the report. Figures 9–11 in the report were rendered with a different font, so re-running those three scripts gives the same plots in the default Matplotlib font.

## Background material

- [`PROJECT_CONTEXT.md`](PROJECT_CONTEXT.md), [`docs/`](docs/): the plan, roles and decisions made while working (historical; the polynomial-multiplication application A4 was dropped from the final report).
- [`study_guides/`](study_guides/): the theory study guides we used.

## Using an AI assistant (Claude Code etc.)

Open the repo and tell it: *"Read PROJECT_CONTEXT.md and follow its conventions."* Keep personal assistant files such as `CLAUDE.md` local: they are gitignored so they don't end up in the shared repo. If you want Claude Code to load the context automatically, create your own local `CLAUDE.md` containing one line: `Read PROJECT_CONTEXT.md first.`

## Setup

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pip install -e .          # makes `import fourier` work everywhere
pytest                    # all tests should pass
python experiments/gibbs_sawtooth.py
```

## Layout

| Folder | What |
|---|---|
| `src/fourier/` | shared tested code: `transforms.py` (grid, naive DFT, radix-2 FFT, coefficients), `interpolation.py`, `spectral.py` (ODE solvers), `applications.py` (compression, denoising) |
| `tests/` | pytest tests for `src/` |
| `experiments/` | one script per experiment; saves figures to `figures/` |
| `figures/` | generated plots |
| `study_guides/` | LaTeX study guides (PDF + source) |
| `docs/` | plan, email to professor, discussion notes |
| `course_materials/` | project brief and course notes. **This repo must stay private.** |
| `report/` | final report PDF, plus the early annotated LaTeX skeleton |
| `presentation/` | slide deck (live on Vercel) |

## Workflow

- Work on a branch (`git checkout -b sandu/fft-timing`), open a pull request, and merge once tests pass.
- New shared function means adding a test in `tests/`.
- Pull before you start: `git pull --rebase origin main`.
