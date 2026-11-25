# McDonald-Kreitman (MK) tests per gene.
#
# Dn/Ds come from codon alignments of 1:1 orthologs (ingroup vs outgroup).
# Pn/Ps come from the per-pool SNP BED files, classified by translation: the
# alternative allele either changes the amino acid (Pn) or does not (Ps), so
# 2-fold degenerate sites count and no degeneracy annotation is needed.
#
# Statistics: alpha, neutrality index, direction of selection and a Fisher
# exact test per gene, per pool and for the pooled site set. Pairwise codeml
# dN/dS is reported alongside as a per-gene covariate; the MK counts do not
# use it.
#
# Every path below comes from config/config.yaml via rules/common.smk.

if ORTHO_MODE == "run":
    rule mk_orthofinder_proteomes:
        # OrthoFinder needs one FASTA per species with unique gene IDs, so
        # each proteome is copied with "<species>." prefixed to every header.
        # mk_ortholog_pairs.py strips the prefix again, keeping the pair table
        # in terms of the transcript IDs used everywhere else.
        input:
            lambda wc: SPECIES[wc.species]["proteome"]
        output:
            os.path.join(ORTHO_PROTEOMES, "{species}.faa")
        params:
            prefix=lambda wc: wc.species + ".",
            proteomes=ORTHO_PROTEOMES,
        shell:
            """
            mkdir -p {params.proteomes}
            awk -v p={params.prefix} '/^>/ {{ sub(/^>/, ""); split($0, a, /[ \t]/); \
                    print ">" p a[1]; next }} {{ print }}' \
                {input} > {output}
            """

    rule mk_orthofinder:
        # Run OrthoFinder on the configured species. og_only keeps the fast
        # similarity-based orthogroups (-og); otherwise the full run infers
        # gene trees and the phylogenetically rooted orthogroups (N0.tsv),
        # which the pair-table parser prefers when it exists.
        input:
            expand(os.path.join(ORTHO_PROTEOMES, "{species}.faa"), species=list(SPECIES)),
        output:
            directory(ORTHO_RESULTS),
        conda:
            os.path.join(ENVS_DIR, "orthofinder.yaml")
        params:
            outdir=ORTHO_DIR,
            proteomes=ORTHO_PROTEOMES,
            og_flag="-og" if ORTHO_OG_ONLY else "",
        shell:
            """
            mkdir -p {params.outdir}
            orthofinder -f {params.proteomes} -t {threads} {params.og_flag} \
                -o {params.outdir}
            """


if ORTHO_MODE in ("run", "results"):
    rule mk_ortholog_pairs:
        # 1:1 orthologs between the ingroup and outgroup proteomes, taken from
        # the newest OrthoFinder run. The phylogenetically rooted orthogroups
        # (N0.tsv) are preferred when present, because the full run is more
        # accurate than the -og similarity clusters; both give 1:1 pairs for
        # the MK test. Only .t1 transcripts survive.
        input:
            # plain path: the directory() flag is only valid for outputs, and
            # a rule output of directory(...) satisfies this input as-is
            ORTHO_RESULTS
        output:
            MKA.pairs
        conda:
            os.path.join(ENVS_DIR, "mk.yaml")
        params:
            scripts=SCRIPTS_DIR,
            outdir=RESULTS,
            ingroup=INGROUP,
            outgroup=OUTGROUP,
            ingroup_faa=lambda wc: SPECIES[INGROUP]["proteome"],
            outgroup_faa=lambda wc: SPECIES[OUTGROUP]["proteome"],
        shell:
            """
            mkdir -p {params.outdir}
            python3 {params.scripts}/mk_ortholog_pairs.py \
                --orthofinder {input} \
                --ingroup {params.ingroup} \
                --outgroup {params.outgroup} \
                --ingroup-faa {params.ingroup_faa} \
                --outgroup-faa {params.outgroup_faa} \
                --out {output}
            """


rule mk_cds_extract:
    # CDS per .t1 transcript plus a CDS-position -> genome map. The map lets
    # codon alignments be projected back onto genome coordinates (so that
    # polymorphic codons can be excluded from divergence) and lets Pn/Ps be
    # classified on the CDS.
    input:
        fasta=lambda wc: SPECIES[wc.species]["fasta"],
        gff3=lambda wc: SPECIES[wc.species]["gff3"],
    output:
        fna=MKA.cds("{species}"),
        map=MKA.cds_map("{species}"),
    conda:
        os.path.join(ENVS_DIR, "mk.yaml")
    params:
        prefix=lambda wc: SPECIES[wc.species]["chrom_prefix"],
        suffix=lambda wc: SPECIES[wc.species]["transcript_suffix"],
        scripts=SCRIPTS_DIR,
        outdir=RESULTS,
    shell:
        """
        mkdir -p {params.outdir}/cds
        python3 {params.scripts}/mk_extract_cds.py \
            --gff {input.gff3} \
            --fasta {input.fasta} \
            --species {wildcards.species} \
            --fna {output.fna} \
            --map {output.map} \
            --transcript-suffix "{params.suffix}" \
            --chrom-prefix "{params.prefix}"
        """


rule mk_codon_align:
    # MAFFT protein alignment + pal2nal codon alignment per orthogroup,
    # parallel across orthogroups (xargs -P {threads}). Failures are recorded
    # as <orthogroup>.failed inside the output directory.
    input:
        pairs=MKA.pairs,
        ingroup_fna=MKA.cds(INGROUP),
        outgroup_fna=MKA.cds(OUTGROUP),
    output:
        directory(MKA.alignments),
    conda:
        os.path.join(ENVS_DIR, "paml.yaml")
    params:
        ingroup=INGROUP,
        outgroup=OUTGROUP,
        ingroup_faa=lambda wc: SPECIES[INGROUP]["proteome"],
        outgroup_faa=lambda wc: SPECIES[OUTGROUP]["proteome"],
        outdir=MKA.alignments,
        scripts=SCRIPTS_DIR,
    shell:
        """
        mkdir -p {params.outdir}
        rm -f {params.outdir}/*.fna {params.outdir}/*.failed
        awk 'NR > 1 {{print $1}}' {input.pairs} | sort -u | \
            xargs -P {threads} -I {{}} python3 {params.scripts}/mk_align_pairs.py \
                --pairs {input.pairs} \
                --only {{}} \
                --ingroup {params.ingroup} \
                --outgroup {params.outgroup} \
                --ingroup-fna {input.ingroup_fna} \
                --outgroup-fna {input.outgroup_fna} \
                --ingroup-faa {params.ingroup_faa} \
                --outgroup-faa {params.outgroup_faa} \
                --outdir {params.outdir}
        test -n "$(ls {params.outdir}/*.fna 2>/dev/null)"
        """


rule mk_polymorphism:
    # Pn/Ps per gene per pool: each polymorphic site is classified by
    # translating the reference codon and the codon carrying the ALT allele
    # (synonymous -> Ps, nonsynonymous or stop-gain -> Pn). The pooled table
    # counts a site once if it is polymorphic in any pool.
    input:
        map=MKA.cds_map(INGROUP),
        cds=MKA.cds(INGROUP),
        beds=lambda wc: list(POOLS.values()),
    output:
        pooled=MKA.pooled,
        sites=MKA.sites,
        per_pool=expand(
            os.path.join(MKA.poly_dir, "{pool}_polymorphism.tsv"), pool=POOL_IDS
        ),
    conda:
        os.path.join(ENVS_DIR, "mk.yaml")
    params:
        bed_args=" ".join(
            "--snps {0}={1}".format(pool, POOLS[pool]) for pool in POOL_IDS
        ),
        outdir=MKA.poly_dir,
        scripts=SCRIPTS_DIR,
    shell:
        """
        mkdir -p {params.outdir}
        python3 {params.scripts}/mk_polymorphism.py \
            --map {input.map} \
            --cds {input.cds} \
            {params.bed_args} \
            --outdir {params.outdir}
        """


rule mk_divergence:
    # Fixed synonymous/nonsynonymous differences per gene from the codon
    # alignments; codons polymorphic in any pool are excluded.
    input:
        alignments=MKA.alignments,
        map=MKA.cds_map(INGROUP),
        sites=MKA.sites,
    output:
        divergence=MKA.divergence,
        failures=MKA.divergence_failures,
    conda:
        os.path.join(ENVS_DIR, "mk.yaml")
    params:
        ingroup=INGROUP,
        outgroup=OUTGROUP,
        scripts=SCRIPTS_DIR,
    shell:
        """
        python3 {params.scripts}/mk_divergence.py \
            --alignments {input.alignments} \
            --map {input.map} \
            --polymorphic-sites {input.sites} \
            --ingroup {params.ingroup} \
            --outgroup {params.outgroup} \
            --out {output.divergence} \
            --failures {output.failures}
        """


rule mk_codeml:
    # Pairwise codeml (runmode -2) dN/dS per 1:1 ortholog, parallel across
    # orthogroups. Alignments with stops or frameshifts are reported with a
    # status instead of run; per-gene rows are concatenated into one table.
    input:
        alignments=MKA.alignments,
    output:
        MKA.dnds,
    conda:
        os.path.join(ENVS_DIR, "paml.yaml")
    params:
        ingroup=INGROUP,
        outgroup=OUTGROUP,
        workdir=os.path.join(RESULTS, "codeml"),
        scripts=SCRIPTS_DIR,
    shell:
        """
        mkdir -p {params.workdir}
        rm -f {params.workdir}/*.tsv
        ls {input.alignments}/*.fna | \
            xargs -P {threads} -I {{}} python3 {params.scripts}/mk_codeml.py \
                --alignment {{}} \
                --ingroup {params.ingroup} \
                --outgroup {params.outgroup} \
                --outdir {params.workdir}
        printf 'orthogroup\tgene\tdN\tdS\tomega\tt\tstatus\n' > {output}
        cat $(ls {params.workdir}/*.tsv | sort) >> {output}
        """


rule mk_stats:
    # MK statistics (alpha, NI, DoS, Fisher exact + BH) per gene, per pool and
    # pooled.
    input:
        divergence=MKA.divergence,
        pooled=MKA.pooled,
        per_pool=expand(
            os.path.join(MKA.poly_dir, "{pool}_polymorphism.tsv"), pool=POOL_IDS
        ),
    output:
        pooled=MKA.stats_pooled,
        per_pool=expand(MKA.stats("{pool}"), pool=POOL_IDS),
    conda:
        os.path.join(ENVS_DIR, "mk.yaml")
    params:
        poly_args=" ".join(
            "--polymorphism {0}={1}".format(pool, MKA.pool_poly(pool))
            for pool in POOL_IDS
        ),
        outdir=RESULTS,
        scripts=SCRIPTS_DIR,
    shell:
        """
        python3 {params.scripts}/mk_stats.py \
            --divergence {input.divergence} \
            --pooled {input.pooled} \
            {params.poly_args} \
            --outdir {params.outdir}
        """
