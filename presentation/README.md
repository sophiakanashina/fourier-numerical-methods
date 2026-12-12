# Presentation

Live deck: https://fourier-epicycles.vercel.app (opening `index.html` locally works too, except the video slide).
Teaching deck for the FFT strand: https://fourier-epicycles.vercel.app/sandu (`sandu/index.html`).

- Keys: arrows / space / click to move, `f` fullscreen, `r` replays the title, `#12` in the URL jumps to slide 12.
- The title and the part numbers are drawn by Fourier epicycles computed with our own `fft_radix2`:
  `python presentation/build_glyphs.py` regenerates `glyphs.js` after changing the title (`data-epi` attributes).
- `portrait.js`: the 400 largest Fourier coefficients of a traced outline of Fourier's portrait (title slide).
- Slide 32 plays the narrated explainer video `video/fourier_explainer.mp4` (48 MB, not in git: it is on the live site).
- `fig/` holds copies of `figures/*.png`; copy again after re-running an experiment.
- Deploy: `cd presentation && vercel deploy --prod`.
