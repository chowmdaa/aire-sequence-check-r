# AIRE sequence check in R

Reproducible R workflow for checking an AIRE expression construct against the public human AIRE reference coding sequence from RefSeq NM_000383.4. It loads FASTA files, checks length and reading frame, finds the first sequence difference, builds a corrected construct, designs confirmation primers, validates both cloning junctions and writes a short report.

Run in RStudio from the project folder after placing input FASTA files in `input/`.
