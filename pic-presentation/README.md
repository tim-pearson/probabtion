# PIC presentation (Beamer)

Layout:
- `main.tex`      : document class, title, list of `\input{slides/...}`
- `preamble.tex`  : packages, `\graphicspath{{../images/}}`
- `theme.tex`     : Madrid theme, colors, `keybox`
- `macros.tex`    : intentionally empty (all math written in full: \boldsymbol, \mathbf, \mathcal, ...)
- `slides/`       : one file per slide (25 slides)
- `Makefile`      : `make` builds main.pdf, `make watch`, `make clean`, `make distclean`

Images are read from `../images/` (next to this folder), as `.png`:
kinetic-to-pic, shape_func, leapfrog, yee-grid, boris-pusher, pic-loop.
If yours are .jpg, change the extension in slides 06, 10, 13, 15, 21, 24.

Build: `make` (needs latexmk and a LaTeX install with beamer, tcolorbox).
