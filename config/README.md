# Configuration

`config/config.yaml` is validated against `config/schemas/config.schema.yaml`.
Every key is described below.

## `ingroup`, `outgroup`

Species names, both of which must be keys under `species` and must differ. The
**ingroup** is the species the SNP table was called on; the **outgroup** is the
second genome used for fixed differences between species.

## `species.<name>`

| key | required | meaning |
|---|---|---|
| `fasta` | yes | Genome FASTA. |
| `gff3` | yes | Annotation whose `CDS` features have a `Parent` transcript ID. |
| `snps` | ingroup only | SNP table for the ingroup (see below). |
| `snps_separator` | no, default `,` | Field separator in the SNP table. |

The rules that iterate over both genomes (`degenotate`, OrthoFinder) expect the
two species to be named `ingroup` and `outgroup`.

## SNP table

Four columns, in this order:

```
chrom,pos,ref,alt
hap1_scaffold_1,190,T,C
```

- `pos` is 1-based.
- `ref` and `alt` are on the forward genome strand.
- A header row starting with `chrom` (or `#` comment lines) is skipped.
- Rows whose `ref` is not A/C/G/T are skipped, as are codons containing
  ambiguous bases.
- Depth and allele-frequency filtering belong upstream, in whatever produced
  the table.
