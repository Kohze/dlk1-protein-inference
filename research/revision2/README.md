# Can peptide measurements distinguish mouse DLK1 splice products that differ at the ACVR2B interface?

Robin Gounder and Samuel Schmidt · [Zenodo](https://doi.org/10.5281/zenodo.25255506)

## Typeset the paper

Compile from this directory with LuaLaTeX and Times New Roman. TeX Gyre Termes is the fallback. The main text, figures, references and both supplementary analyses form one 18-page paper. The figures are supplied as vector PDFs.

    lualatex -no-shell-escape -halt-on-error article.tex
    lualatex -no-shell-escape -halt-on-error article.tex
    lualatex -no-shell-escape -halt-on-error article.tex

## Check the coverage calculation

The standard-library check reads the archived digest, filtered incidence matrix and saved results. It verifies the 99 reference rows against the 123 distinct model sequences, the six observed peptides, the two sample schedules, the length restriction and the minimum additions to the observed panel. Exact row reduction and the multiplicities of the four groups account for every subset size.

    python -B check_coverage.py

To regenerate the tables and Supplementary Figure S2, use Python 3 with pandas, NumPy and Matplotlib.

    python -B verify.py
    python -B check_coverage.py
    python -B figure.py

The two schedules are examples under a calibrated linear model. Uniform subset fractions describe a design calculation. They cannot be used to predict experimental detection rates. The full repository contains the original data and code for the other analyses.
