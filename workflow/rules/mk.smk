#################################################
# Analysis rules for the McDonald-Kreitman test #
#################################################
import glob

GROUPS = ["ingroup", "outgroup"]

rule prefix_gff:
    localrule: True
    input:
        gff3=lambda wc: config["species"][wc.group]["gff3"]
    output:
        "results/prefix_gff/{group}.gff3"
    shell:
        """
        sed 's:ID=:ID={wildcards.group}.:g' {input.gff3} | sed 's:Parent=:Parent={wildcards.group}.:g' > {output}
        """

rule degenotate:
    input:
        gff3="results/prefix_gff/{group}.gff3",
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

rule cat:
    input: expand("results/degenotate/{group}_cds.fa", group = GROUPS)
    output: "results/cat/all_cds.fa"
    localrule: True
    shell: "cat {input} > {output}"

checkpoint orthofinder:
    input:
        expand("results/{group}_pep.fa", group = GROUPS)
    output:
        directory("results/OrthoFinder/Results_checkpoint/Single_Copy_Orthologue_Sequences")
    conda: "../envs/orthofinder.yaml"
    shell:
        "orthofinder -f results/ -t {threads} -a {threads} -n checkpoint"

# grab all files in an output directory
def get_sc_og(output_dir):
    files = sorted(glob.glob(os.path.join(str(output_dir), "*")))
    if not files:
        raise WorkflowError(f"no files under {output_dir}")
    return [os.path.splitext(os.path.basename(f))[0] for f in files]

# grab CDS for peptides in orthogroup
rule seqkit:
    group: "og"
    input:
        og="results/OrthoFinder/Results_checkpoint/Single_Copy_Orthologue_Sequences/{og}.fa",
        cds="results/cat/all_cds.fa"
    output:
        f=temp("results/seqkit/{og}.txt"),
        cds=temp("results/seqkit/{og}.fa")
    conda: "../envs/seqkit.yaml"
    shell:
        """
        # create file of sequence names
        seqkit seq -n {input.og} > {output.f}
        # grab CDS matching 
        seqkit grep -n -f {output.f} {input.cds} > {output.cds}
        """

# local alignment of single copy orthologs
rule mafft:
    group: "og"
    input: "results/OrthoFinder/Results_checkpoint/Single_Copy_Orthologue_Sequences/{og}.fa"
    output: temp("results/mafft/{og}.fa")
    conda: "../envs/paml.yaml"
    shell:
        """
        linsi {input} > {output}
        """

# convert aa alignments to codon-based alignments
rule pal2nal:
    group: "og"
    input:
        aa="results/mafft/{og}.fa",
        cds="results/seqkit/{og}.fa"
    output: 
        temp("results/pal2nal/{og}.fa")
    conda: "../envs/paml.yaml"
    shell: 
        "pal2nal.pl {input.aa} {input.cds} -nogap -output fasta > {output}"

# calculate Dn and Ds with custom script
rule DnDs:
    group: "og"
    input:
        "results/pal2nal/{og}.fa"
    output:
        temp("results/DnDs/{og}.txt")
    conda: "../envs/biopython.yaml"
    params:
        script=os.path.join(WORKFLOW_ROOT, "scripts", "DnDs.py"),
    shell:
        "python {params.script} --alignments {input} --output {output} --force"

# get all single-copy orthogroups
def all_ogs(wildcards):
    chk = checkpoints.orthofinder.get()
    return expand("results/DnDs/{og}.txt", og=get_sc_og(chk.output[0]))

rule aggDnDs:
    input: all_ogs
    output: "results/DnDs.txt"
    conda: "../envs/biopython.yaml"
    script: "../scripts/aggDnDs.py"

rule PnPs:
    input:
        snps = lambda wc: config["species"][config["ingroup"]]["snps"],
        gff = lambda wc: config["species"][config["ingroup"]]["gff3"],
        fasta = lambda wc: config["species"][config["ingroup"]]["fasta"]
    output:
        pn = "results/PnPs_Pn.csv",
        ps = "results/PnPs_Ps.csv"
    conda: "../envs/pnps.yaml"
    params:
        separator=config["species"][config["ingroup"]].get("snps_separator", ","),
        script=os.path.join(WORKFLOW_ROOT, "scripts", "PnPs.py"),
    log:
        "logs/PnPs.log",
    shell:
        "python {params.script} --gff {input.gff} --fasta {input.fasta} --snps {input.snps} --separator \"{params.separator}\" --out results/PnPs > {log} 2>&1"
# calculate Pn and Ps with custom script
# for each SNP, grab the codon falls in
# classify SNP as syn or nonsyn based on ALT allele
# summarize classifications by transcript ID
