# Paper build

`build.py` turns the Markdown in `src/` into LaTeX in the page layout of `genes_layout.tex` and compiles it
with tectonic (`python3 build.py`, needs pandoc and tectonic). The generated `build/*.tex` files are pure
ASCII with `\pdfoutput=1`, so they also compile with pdfLaTeX; they are the sources uploaded to arXiv.
