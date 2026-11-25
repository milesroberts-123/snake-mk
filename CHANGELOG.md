# Changelog

## [0.1.0] - 2026-11-25

Initial release, extracted from the Leptosiphon pool-seq analysis.

- Codon alignment of 1:1 orthologs (MAFFT + pal2nal) and per-gene Dn/Ds
  averaged over minimum-replacement paths.
- Pn/Ps from per-pool SNP BED files, classified by translation of the
  observed alternative allele.
- alpha, neutrality index, DoS and a two-sided Fisher exact test per gene,
  per pool and pooled, with Benjamini-Hochberg q-values within each pool.
- Optional pairwise codeml omega as a per-gene covariate.
- Orthology from a precomputed 1:1 table or from an OrthoFinder results
  directory.
