# Shared fact graph
Use separate files graph/{root,fourier,structure,matching}.tsv in this directory. Each line is a fact with tab-separated fields in order
ID, status (published, proved, conjecture, obstruction, experimental, refuted), statement, dependencies (comma-separated IDs), reference (filename/section or URL). Prefix IDs with R,F,S,M respectively. Work directly in notes, proofs, sources, experiments, checkpoints with distinct filenames. All terms must have a clear normalization.
