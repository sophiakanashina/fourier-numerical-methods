"""Turn every `data-epi="..."` text in index.html into Fourier epicycles -> glyphs.js.

Each glyph contour is a closed curve z(t) = x(t) + i y(t). Sample it at N = 512 equal
arc-length steps, take the DFT with OUR fft_radix2 (src/fourier/transforms.py), keep the
largest coefficients. The browser then draws z(t) = sum_k c_k e^{ikt} as a chain of circles.

Run after changing any heading:  python presentation/build_glyphs.py
"""
import html, json, re, sys
from pathlib import Path

import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
import matplotlib

HERE = Path(__file__).resolve().parent
for src in (HERE.parent / "src", HERE.parent / "repo" / "src"):  # works inside or next to the repo
    sys.path.insert(0, str(src))
from fourier import fft_radix2

N = 512          # samples per contour (power of 2 for radix-2)
TERMS = 64       # circles kept per contour (largest |c_k|)
EXTRA = set("123456?")  # part numbers drawn on the divider slides
FONT = FontProperties(fname=str(Path(matplotlib.get_data_path()) / "fonts/ttf/cmr10.ttf"))


def resample(poly, n=N):
    """n points equally spaced by arc length along a closed polygon."""
    p = np.vstack([poly, poly[:1]])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    t = np.linspace(0, s[-1], n, endpoint=False)
    return np.interp(t, s, p[:, 0]) - 1j * np.interp(t, s, p[:, 1])  # flip y for screen coords


def epicycles(text):
    contours = []
    for poly in TextPath((0, 0), text, size=1, prop=FONT).to_polygons(closed_only=True):
        if len(poly) < 3:
            continue
        z = resample(poly)
        c = fft_radix2(z) / N                               # c_k = (1/N) sum_j z_j e^{-2 pi i jk/N}
        k = np.fft.fftfreq(N, d=1 / N).astype(int)
        keep = np.argsort(-np.abs(c))[:TERMS]               # biggest circles first, like 3b1b
        keep = np.r_[0, keep[keep != 0]]                    # k=0 (the centre) always first
        contours.append([[int(k[i]), round(c[i].real, 4), round(c[i].imag, 4)] for i in keep])
    pts = np.concatenate([resample(p) for p in TextPath((0, 0), text, size=1, prop=FONT).to_polygons()])
    box = [round(v, 3) for v in (pts.real.min(), pts.imag.min(), pts.real.max(), pts.imag.max())]
    return {"box": box, "c": contours}


def demo():
    z = np.exp(1j * np.linspace(0, 2 * np.pi, 64, endpoint=False)) * 3 + 1
    c = fft_radix2(z) / 64
    assert np.allclose(c, np.fft.fft(z) / 64) and abs(c[1] - 3) < 1e-12 and abs(c[0] - 1) < 1e-12


if __name__ == "__main__":
    demo()
    texts = sorted(EXTRA | {html.unescape(t) for t in re.findall(r'data-epi="([^"]+)"', (HERE / "index.html").read_text())})
    data = {t: epicycles(t) for t in texts}
    (HERE / "glyphs.js").write_text("window.GLYPHS=" + json.dumps(data, separators=(",", ":")) + ";\n")
    print(f"{len(texts)} texts, {sum(len(d['c']) for d in data.values())} contours -> glyphs.js "
          f"({(HERE / 'glyphs.js').stat().st_size // 1024} KB)")
