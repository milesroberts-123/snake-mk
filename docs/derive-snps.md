# Deriving the SNP BED files

The workflow consumes one BED file per pool, containing the sites that are
**polymorphic in that pool**:

```
chrom	start	end	alt
hap1_scaffold_1	189	190	C
```

- four tab-separated columns, **0-based half-open** coordinates;
- one row per SNP, `alt` on the **forward genome strand**;
- no reference allele (it is read from the CDS);
- a header line is optional and skipped;
- rows whose `alt` is not `A`/`C`/`G`/`T` are ignored.

Depth, allele-count and frequency thresholds belong here, in the command that
writes the file, not in the workflow. Whatever you filter on is what your
methods section should describe.

## From a VCF of individual genotypes

A site is polymorphic in an individual when the genotype is heterozygous.
Split multi-allelic records first, so each row carries one ALT allele:

```bash
bcftools view -v snps -i 'QUAL>=20' calls.vcf.gz \
  | bcftools norm -m -any -f reference.fa \
  | bcftools view -s sampleA \
  | bcftools query -f '%CHROM\t%POS0\t%END\t%ALT[\t%GT]\n' \
  | awk 'BEGIN { OFS="\t"; print "chrom", "start", "end", "alt" }
         $5 == "0/1" || $5 == "1/0" || $5 == "0|1" || $5 == "1|0" {
             print $1, $2, $3, $4
         }' \
  > sampleA.snps.bed
```

`%POS0` is the 0-based position and `%END` the 1-based inclusive end of the
reference allele, which for a SNV is exactly the BED interval. For several
samples, loop over `bcftools view -s <sample>`.

## From a VCF of pool genotypes

When the VCF carries allele counts, define polymorphism by allele frequency
instead of by genotype:

```bash
bcftools view -v snps calls.vcf.gz \
  | bcftools norm -m -any -f reference.fa \
  | bcftools query -f '%CHROM\t%POS0\t%END\t%ALT[\t%AC\t%AN]\n' \
  | awk 'BEGIN { OFS="\t"; print "chrom", "start", "end", "alt" }
         $5 > 0 && $6 > 0 {
             af = $5 / $6
             if (af >= 0.05 && af <= 0.95) print $1, $2, $3, $4
         }' \
  > pool1.snps.bed
```

## From a grenedalf frequency table

grenedalf writes a header plus the columns
`CHROM,POS,REF,ALT,...,ALT_CNT,DEPTH,FREQ`. Stream it (it is genome-wide and
large) and keep the polymorphic rows:

```bash
awk -F, 'BEGIN { OFS="\t"; print "chrom", "start", "end", "alt" }
         NR > 1 && $1 != "CHROM" \
             && ($6 + 0) >= 3 \        # at least 3 reads carry the ALT allele
             && ($7 + 0) >= 10 \       # at least 10 reads of coverage
             && ($8 + 0) > 0.05 \      # not a singleton among many reads
             && ($8 + 0) < 0.95 {     # not fixed for the ALT allele
             print $1, $2 - 1, $2, $4
         }' \
  grenedalf_results_frequency.csv \
  > pool1.snps.bed
```

`POS` is 1-based, so the BED start is `POS - 1`. The lower frequency bound
matters: without it, sequencing errors at high depth re-enter as
"polymorphisms", and without the upper bound, sites that are fixed for the
ALT allele in that pool are counted as segregating, which inflates Pn/Ps.

The same `ALT_CNT`/`DEPTH`/`FREQ` thresholds apply per pool, so run the command
once per pool file.

## Three pitfalls

1. **Coordinates.** BED is 0-based half-open; VCF and grenedalf `POS` are
   1-based. A one-base shift silently moves every SNP into the neighbouring
   codon.
2. **Scaffold names.** The BED and the CDS map must agree. If the SNP caller
   renamed scaffolds (for example `vg`'s `hap1_` backbone prefix), set
   `species.<name>.chrom_prefix` to that prefix. A mismatch produces zero
   Pn/Ps rather than an error.
3. **Strand.** `alt` is always the forward-genome allele, even for genes on the
   minus strand. If you derive the ALT from a transcript-oriented table,
   complement it for minus-strand genes.
