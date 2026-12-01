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
# Each rule reads its inputs from config/config.yaml directly, so a missing or
# misspelled key fails at DAG construction.

GROUPS = ["ingroup", "outgroup"]

rule prep_aa_fasta:
    input:
        gff3=lambda wc: config["species"][wc.group]["gff3"],
        fasta=lambda wc: config["species"][wc.group]["fasta"],
    output:
        cds="results/degenotate/{group}_cds.fa",
        aa="results/{group}_pep.fa",
    log:
        "logs/degenotate/{group}.log",
    conda:
        "../envs/degenotate.yaml"
    shell:
        """
        degenotate.py -a {input.gff3} --overwrite -g {input.fasta} \
            -l {output.cds} -la {output.aa} \
            -o results/degenotate/{wildcards.group} > {log} 2>&1
        """

rule orthofinder:
    input:
        expand("results/{group}_pep.fa", group = GROUPS)
    output:
        touch("results/of.done")
    conda: "../envs/orthofinder.yaml"
    shell:
        "orthofinder -f results/ -t {threads} -a {threads}"
