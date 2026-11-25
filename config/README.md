# Configuration

The workflow is configured by `config/config.yaml`. Every key is described
below; the JSON schema in `config/schemas/config.schema.yaml` is what the
workflow catalog renders as a parameter table and what `snakemake` validates
against before running.

## `ingroup`, `outgroup`

Species names, as used under `species`. The **ingroup** is the species the
pools were sequenced from; the **outgroup** supplies the fixed differences
that give Dn/Ds. They must be different, and both must have an entry under
`species`.

## `species.<name>`

| key | required | meaning |
|---|---|---|
| `fasta` | yes | Genome FASTA containing the scaffolds named in the GFF3. |
| `gff3` | yes | Annotation with `CDS` features whose `Parent` is a transcript ID ending in `transcript_suffix`. |
| `proteome` | yes | Protein FASTA. Headers must be transcript IDs (`gene.t1`), because pal2nal needs the protein matching each CDS. |
| `chrom_prefix` | no, default `""` | Prefix added to scaffold names in the CDS position map. Set this when the SNP BED names scaffolds differently from the genome (for example `hap1_` after a `vg`/grenedalf rename). **If it is wrong, Pn/Ps silently comes out empty**, because no SNP position matches the map. |
| `transcript_suffix` | no, default `.t1` | Only `CDS` features whose `Parent` ends with this suffix are used, so one representative transcript per gene is analysed. |

Gene IDs are transcript IDs with the suffix stripped (`hap1.g1.t1` →
`hap1.g1`). Those are the IDs reported in the output tables.

## `pools`

Mapping of pool ID to SNP BED path. Each file describes the sites that are
**polymorphic in that pool**, i.e. `0 < ALT frequency < 1`:

```
chrom	start	end	alt
hap1_scaffold_1	189	190	C
```

Four tab-separated columns, 0-based half-open BED coordinates, `alt` on the
forward genome strand. Extra columns are ignored, a `chrom`/`CHROM` header
line is skipped, and rows whose `alt` is not `A`/`C`/`G`/`T` are ignored.

The reference allele is **not** part of the format: it is read from the CDS.
Depth and read-count thresholds belong upstream, in whatever produced the
BED — `docs/derive-snps.md` gives worked examples from a VCF and from a
grenedalf frequency table.

A site present in several pools is counted once in the pooled table. The same
position with **different** ALT alleles in different pools is multi-allelic
and is excluded from the Pn/Ps counts (the classification would depend on
which allele is chosen), but it is still recorded in
`polymorphic_sites.tsv`, so the codon is excluded from divergence.

### Why no allele frequencies?

The MK count only needs to know *that* a site segregates in a pool and *which*
allele is the alternative one. Frequencies would add a second, contradictory
definition of "polymorphic" (in the workflow and in the caller that produced
the file). Keeping the BED membership-only means the thresholding policy lives
in one place: the command that wrote the file.

## `orthology`

Three mutually exclusive options, checked in this order of precedence:

| key | what happens |
|---|---|
| `pairs` | **Nothing is computed.** The file is your 1:1 table and the workflow starts at codon alignment. Use this to skip orthology entirely. |
| `results` | **OrthoFinder is not run.** An existing results directory is parsed (`.../OrthoFinder`, or a single `Results_*` directory). The newest run is used. |
| `run` | **OrthoFinder runs on the species above**, writing to `results/mk/orthofinder/`. |

```yaml
orthology:
  pairs: data/ortholog_pairs.tsv     # nothing to compute
  # results: results/orthofinder/OrthoFinder
  # run:
  #   og_only: true
```

`pairs` wins over `results`, and `results` over `run`, so you can leave an old
`results` entry in place while switching to `pairs`.

### Running OrthoFinder

With `run`, one FASTA per configured species is copied to
`results/mk/orthofinder/proteomes/` with `<species>.` prefixed to every gene
ID (OrthoFinder needs unique IDs across species), and OrthoFinder is invoked
with `-f` on that directory. The pair table strips the prefix again, so all
downstream tables use your original transcript IDs.

`run.og_only` chooses the algorithm:

| value | OrthoFinder flags | orthogroups used | cost |
|---|---|---|---|
| `true` (default) | `-og` | `Orthogroups/Orthogroups.tsv`, similarity clustering | minutes |
| `false` | (none) | `Phylogenetic_Hierarchical_Orthogroups/N0.tsv`, rooted gene trees | hours |

Both produce a 1:1 table; the full run is the more accurate one, because a
similarity cluster can join genes that the gene trees separate. When a results
directory contains `N0.tsv`, the parser always prefers it — so re-running with
`og_only: false` and pointing `results:` at the same directory upgrades the
pairs without any other change.

Only groups with exactly one `.t1` transcript in each species are used. One
gene per group keeps the MK test unambiguous: `mk_stats` reports one row per
gene, keyed by orthogroup.
