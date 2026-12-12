# Can peptide measurements distinguish mouse DLK1 splice products that differ at the ACVR2B interface?

Figure 3 connects sequence retention at the human 9D20 interface to what can be inferred from mouse peptide measurements. The three reference classes converge at the shortest contact cutoff. The one-peptide result assumes complete calibrated measurement of a database digest. The six measured peptides alone require at least five additional membership patterns. Neither retention nor absence from the sampled spectra proves a binding phenotype or a product's absence. The kinase analysis is supplementary.

Run the following commands from this directory with Python 3.11 in a separate environment.

    python -m pip install -r requirements.txt
    python -B replay.py

The replay uses a temporary directory to check selected integrative comparisons and regenerate contacts.pdf. It starts from packaged tables and checks the regenerated values against source_data/additional. Some acquisition scripts require the original workspace layout or external databases. The original renders used Arial. Font changes may affect pixel comparisons.

The source_data directory contains the study-specific tables, methods and source records. The figures directory contains vector artwork. Original sequencing archives remain at their public accessions. Consult the accession records and the primary studies when reusing external data.
