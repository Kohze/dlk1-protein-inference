# Can peptide measurements distinguish mouse DLK1 splice products that differ at the ACVR2B interface?

Robin Gounder and Samuel Schmidt

The 18-page paper includes the sample-level coverage analysis on pages 17 and 18. Figure 2a gives explicit counts for the three ambiguous products. The supporting calculations use the same archived ten-product digest and reference matrix.

Build article.tex twice with LuaLaTeX from this directory. The supplied figures are ready for compilation. Use Times New Roman for the original typography. References are included in references.tex. The article source was recovered from the preprint manuscript, with the final bibliography and data availability text reconstructed against the deposited paper. The 16-page correction.tex contains the Figure 2a clarification for Zenodo.

To reproduce the added analysis, run python verify.py, python figure.py and python resolution.py here with NumPy, pandas and matplotlib. The code reads the published data under ../source_data/peptides/source_data. The matrix calculation verifies each schedule and all subsets through three added rows. Larger subset counts follow the proof in Supplementary analysis 2. Uniform subset fractions describe the model design, not detection probabilities.
