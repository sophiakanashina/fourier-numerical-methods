# Presentation

Live deck: https://fourier-epicycles.vercel.app (open `index.html` locally works too).

- Keys: arrows / space / click to move, `f` fullscreen, `r` replays the title, `#12` in the URL jumps to slide 12.
- The title and the part numbers are drawn by Fourier epicycles computed with our own `fft_radix2`:
  `python presentation/build_glyphs.py` regenerates `glyphs.js` after changing the title (`data-epi` attributes).
- `fig/` holds copies of `figures/*.png`; copy again after re-running an experiment.
- Deploy: `cd presentation && vercel deploy --prod`.
