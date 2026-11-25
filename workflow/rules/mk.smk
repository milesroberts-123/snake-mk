# Analysis rules for the McDonald-Kreitman chain.
#
# The reference implementation had these rules; fill them in yourself and keep
# thread counts in the profile, never in the rule (a cluster profile must be
# able to override them).
#
#   mk_ortholog_pairs   1:1 orthologs -> results/mk/ortholog_pairs.tsv
#   mk_cds_extract      CDS + CDS->genome map per species
#   mk_codon_align      MAFFT + pal2nal codon alignments per orthogroup
#   mk_polymorphism     Pn/Ps per gene per pool from the SNP BEDs
#   mk_divergence       Dn/Ds per gene from the codon alignments
#   mk_codeml           optional pairwise codeml dN/dS
#   mk_stats            alpha, NI, DoS, Fisher exact per gene
#
# Paths and validated config values come from rules/common.smk (MKA, SPECIES,
# POOLS, POOL_IDS, INGROUP, OUTGROUP, ORTHO_MODE, ...).

# TODO: rules
