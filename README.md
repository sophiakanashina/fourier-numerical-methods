# Fourier Approximation as an Orthogonal Basis Method

Numerical Methods final project, IE University 2026–27: Sophia Kanashina, Sandu, Claudia. Professor: Miguel.
**Deadline: December 16, 2026** (report on Turnitin + presentation with Q&A).

> **Research question:** What does approximating functions in an orthogonal Fourier basis gain in accuracy, stability and computational cost, compared with the polynomial interpolation and finite-difference methods covered in class?

## Start here

1. **[`PROJECT_CONTEXT.md`](PROJECT_CONTEXT.md)**: everything decided so far (topic, structure, roles, timeline, conventions, to-dos). Read it first.
2. **Study:** [`study_guides/part1_fourier_approximation.pdf`](study_guides/part1_fourier_approximation.pdf) (everyone now), then [`study_guides/parts2_3_dft_fft_applications.pdf`](study_guides/parts2_3_dft_fft_applications.pdf) (green boxes now, the rest when you start your part).
3. **Stuck on a derivation?** [`docs/notes_from_discussions.md`](docs/notes_from_discussions.md) has step-by-step answers to questions already asked.
4. Full plan, presentation outline and Q&A list: [`docs/project_plan.md`](docs/project_plan.md).
5. **Who does what, today's sprint:** [`docs/workflow.md`](docs/workflow.md). Report skeleton: [`report/`](report/README.md).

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
| `src/fourier/` | shared tested code: `transforms.py` (grid, DFT, FFT, coefficients) done; `spectral.py`, `applications.py` are TODO stubs |
| `tests/` | pytest tests for `src/` |
| `experiments/` | one script per experiment; saves figures to `figures/` |
| `figures/` | generated plots |
| `study_guides/` | LaTeX study guides (PDF + source) |
| `docs/` | plan, email to professor, discussion notes |
| `course_materials/` | project brief and course notes. **This repo must stay private.** |
| `report/`, `presentation/` | deliverables |

## Workflow

- Work on a branch (`git checkout -b sandu/fft-timing`), open a pull request, and merge once tests pass.
- New shared function means adding a test in `tests/`.
- Pull before you start: `git pull --rebase origin main`.
