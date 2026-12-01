# snake-mk

A [Snakemake](https://snakemake.github.io) workflow for standard
McDonald-Kreitman tests from pool-seq SNP sets.

Given two 1:1 orthologous annotated genomes (an ingroup and an outgroup) and
one SNP BED file per pool, the workflow reports per gene: Dn, Ds, Pn, Ps,
alpha, the neutrality index, the direction of selection, and a two-sided
Fisher exact test. Statistics are produced per pool and for the pooled site
set. Pairwise codeml ω is reported alongside as a per-gene covariate; the MK
counts do not depend on it.

## TODO

* Need to extract 1-to-1 orthologs based on orthofinder output: results/orthofinder/proteomes/OrthoFinder/Results_Nov30/Single_Copy_Orthologue_Sequences/

* need to align protein sequences with mafft

* need to convert to codon alignments with pal2nal

* script to loop over every pair of pal2nal alignments, count Dn and Ds with path averaging, or could skip codons with edit distance of 2 or 3

* need to map SNP calls on genome-wide coordinates to gene-level positions (1 is start of transcript)

* need to count Pn/Ps based on SNP calls

## Method

**Divergence (Dn/Ds).** 1:1 orthologs are codon-aligned with MAFFT + pal2nal.
For each codon differing between the species, the synonymous/nonsynonymous
split is the average over all minimum-replacement mutational paths, so a codon
that differs at two positions contributes fractional counts. Codons that are
polymorphic in any pool are excluded from divergence.

**Polymorphism (Pn/Ps).** Every SNP in a pool's BED is projected onto the
ingroup CDS. The reference codon is read from the CDS and the alternative
allele is substituted at the corresponding codon position: same amino acid →
Ps, different amino acid (including stop gain) → Pn. Classification is by the
observed allele, so 2-fold degenerate sites count and no degeneracy annotation
is needed.

**Statistics.** `alpha = 1 - (Ds·Pn)/(Dn·Ps)`, `NI = (Pn·Ds)/(Ps·Dn)`,
`DoS = Pn/(Pn+Ps) - Dn/(Dn+Ds)`. The Fisher test uses rounded integer counts
(reported as `dn_int`/`ds_int`), because the hypergeometric distribution is
defined on integers. Benjamini-Hochberg q-values are computed within each pool.

## Inputs

| input | format |
|---|---|
| genomes | FASTA per species |
| annotations | GFF3 whose `CDS` features have a `Parent` transcript ending in `.t1` |
| proteomes | FASTA per species, headers = transcript IDs |
| pools | one BED per pool: `chrom start end alt`, 0-based, ALT on the forward strand |
| orthology | a precomputed 1:1 pair table; or an existing OrthoFinder run to parse; or OrthoFinder run here (fast `-og` or full phylogenetic orthogroups) |

`config/README.md` documents every configuration key. `docs/derive-snps.md`
shows how to build the SNP BED from a VCF (individual genotyping) or from a
grenedalf frequency table (pool-seq).

## Usage

```bash
git clone <this repository>
cd snake-mk

# edit config/config.yaml, then
snakemake --sdm conda --cores all --profile workflow/profiles/default
```

With a cluster, point `--profile` at your own profile instead; the bundled one
only sets thread counts.

Outputs land in `results/mk/`:

| file | content |
|---|---|
| `mk_stats_pooled.tsv` | MK statistics over the pooled site set |
| `mk_stats_<pool>.tsv` | MK statistics per pool |
| `divergence.tsv` | per-gene Dn/Ds from the codon alignments |
| `divergence_failures.tsv` | genes whose alignment could not be counted |
| `polymorphism/pooled_polymorphism.tsv` | Pn/Ps per gene, pooled |
| `polymorphism/<pool>_polymorphism.tsv` | Pn/Ps per gene per pool |
| `polymorphism/polymorphic_sites.tsv` | genomic positions of polymorphic CDS sites |
| `dnds.tsv` | pairwise codeml ω per gene |

## Test case

`.test/` contains a synthetic three-gene, two-pool dataset that runs in
seconds once the environments exist:

```bash
cd .test && snakemake --sdm conda --cores 2
```

The fixtures are shaped around the failures this class of analysis actually
produces — a minus-strand multi-exon gene (exon-order bugs break pal2nal), a
multi-change codon (fractional Dn/Ds), a multi-allelic site shared between
pools, and an ALT allele that is not A/C/G/T. Regenerate with
`python3 .test/make_fixtures.py`.

## Orthology

Three options, in order of precedence — see `config/README.md`:

```yaml
orthology:
  pairs: data/ortholog_pairs.tsv      # skip orthology entirely
  # results: results/orthofinder/...  # parse an existing OrthoFinder run
  # run:
  #   og_only: true                   # true = -og (fast); false = gene trees + N0.tsv
```

With `run`, OrthoFinder is invoked on the configured species and the pair
table is derived from its output. When the run includes tree inference, the
parser uses the phylogenetically rooted orthogroups (`N0.tsv`) instead of the
`-og` similarity clusters; `og_only: false` is slower but more accurate.

## Requirements

Snakemake ≥ 8 with the conda or apptainer executor
(`--sdm conda` or `--sdm apptainer`). The environments pin MAFFT, PAML
(codeml), pal2nal, pysam and numpy.

## License

MIT — see `LICENSE`.
