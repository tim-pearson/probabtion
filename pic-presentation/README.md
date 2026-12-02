# PIC presentation (Beamer)

Layout:
- `main.tex`      : document class, title, list of `\input{slides/...}`
- `preamble.tex`  : packages, `\graphicspath{{../images/}}`
- `theme.tex`     : Madrid theme, colors, `keybox`
- `macros.tex`    : intentionally empty (all math written in full: \boldsymbol, \mathbf, \mathcal, ...)
- `slides/`       : one file per slide (20 slides)
- `Makefile`      : `make` builds build/pic-method.pdf, `make watch`, `make clean`, `make distclean`

Images are read from `../images/` (next to this folder), as `.png`:
kinetic-to-pic, shape_func, leapfrog, yee-grid, boris-pusher, pic-loop.
If yours are .jpg, change the extension in slides 06, 08, 11, 12, 18, 19.

Build: `make` (output in `build/pic-method.pdf`) (needs latexmk and a LaTeX install with beamer, tcolorbox).
