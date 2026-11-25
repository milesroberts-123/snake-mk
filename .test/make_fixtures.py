#!/usr/bin/env python3
"""Generate the synthetic fixture used by .test/.

Run from the repository root:

    python3 .test/make_fixtures.py

Everything is deterministic, so regenerating overwrites the committed data with
identical bytes. The fixtures are shaped around the failures this chain has had
in development, so each one is a regression test:

  gene 1  plus strand, single exon        synonymous and nonsynonymous SNPs,
                                          one synonymous + one nonsynonymous
                                          fixed difference
  gene 2  minus strand, two exons         a scrambled exon order breaks
                                          translation, so codeml fails loudly
  gene 3  plus strand, single exon        no SNPs and no divergence (alpha NA)
  pool1/pool2                             a shared position with different ALT
                                          alleles (multi-allelic, must be
                                          dropped from Pn/Ps)
  gene 1 codon 60                         ALT "N" (must be ignored)
"""

import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

CODONS = {
    "A": "GCT GCC GCA GCG".split(), "R": "CGT CGC CGA CGG AGA AGG".split(),
    "N": "AAT AAC".split(), "D": "GAT GAC".split(), "C": "TGT TGC".split(),
    "Q": "CAA CAG".split(), "E": "GAA GAG".split(), "G": "GGT GGC GGA GGG".split(),
    "H": "CAT CAC".split(), "I": "ATT ATC ATA".split(), "L": "TTA TTG CTT CTC CTA CTG".split(),
    "K": "AAA AAG".split(), "M": "ATG".split(), "F": "TTT TTC".split(),
    "P": "CCT CCC CCA CCG".split(), "S": "TCT TCC TCA TCG AGT AGC".split(),
    "T": "ACT ACC ACA ACG".split(), "W": "TGG".split(), "Y": "TAT TAC".split(),
    "V": "GTT GTC GTA GTG".split(),
}
SENSE = [c for codons in CODONS.values() for c in codons]
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def random_seq(n, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def random_codons(n, seed):
    rng = random.Random(seed)
    return [rng.choice(SENSE) for _ in range(n)]


class Gene:
    """A gene model: codon list, strand, exon structure, plus strand origin."""

    def __init__(self, name, codons, strand="+", exon_sizes=None):
        self.name = name
        self.codons = list(codons)
        self.strand = strand
        self.exon_sizes = exon_sizes or [len(codons)]
        assert sum(self.exon_sizes) == len(codons)

    @property
    def cds(self):
        return "".join(self.codons)

    @property
    def protein(self):
        table = {c: aa for aa, codons in CODONS.items() for c in codons}
        return "".join(table[c] for c in self.codons)

    def exons(self):
        """Transcript-order exon sequences (5' -> 3')."""
        out, start = [], 0
        for size in self.exon_sizes:
            out.append("".join(self.codons[start:start + size]))
            start += size
        return out


def place_gene(parts, gene, cursor, intron_seq=None):
    """Append the gene to a list of genomic parts; return (start, end, rows).

    Coordinates are 1-based inclusive on the plus strand. For a minus-strand
    gene the exons appear in reverse transcript order on the plus strand.
    """
    exons = gene.exons()
    plus_parts = [revcomp(e) for e in exons] if gene.strand == "-" else exons
    order = list(reversed(plus_parts)) if gene.strand == "-" else plus_parts

    spans = []
    for i, part in enumerate(order):
        if i and intron_seq:
            parts.append(intron_seq)
            cursor += len(intron_seq)
        spans.append((cursor, cursor + len(part) - 1))
        parts.append(part)
        cursor += len(part)

    return cursor, spans


def cds_rows(chrom, gene_id, gene, spans):
    rows = []
    for start, end in sorted(spans):
        rows.append("\t".join([
            chrom, "synthetic", "CDS", str(start), str(end), ".", gene.strand,
            "0", "ID={0}.t1.cds;Parent={0}.t1".format(gene_id)]))
    return rows


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(">{0}\n".format(name))
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")


def transcript_positions(gene, spans):
    """Transcript index (1-based CDS position) -> 1-based genomic position."""
    mapping = {}
    if gene.strand == "+":
        ordered = sorted(spans)
        idx = 1
        for start, end in ordered:
            for pos in range(start, end + 1):
                mapping[idx] = pos
                idx += 1
    else:
        ordered = sorted(spans, reverse=True)
        idx = 1
        for start, end in ordered:
            for pos in range(end, start - 1, -1):
                mapping[idx] = pos
                idx += 1
    return mapping


def codon_site(gene, spans, codon, codon_pos):
    """(genomic position, genomic ALT complement factor) for one CDS base.

    Returns (pos, transcript_alt_to_genomic_alt) where the second value is a
    function converting a transcript-oriented ALT base to the plus strand.
    """
    idx = (codon - 1) * 3 + codon_pos
    pos = transcript_positions(gene, spans)[idx]
    if gene.strand == "+":
        return pos, lambda base: base
    return pos, lambda base: base.translate(COMP)


def main():
    os.makedirs(DATA, exist_ok=True)

    # ---- gene models -----------------------------------------------------
    a_in = Gene("hap1.g1", random_codons(60, seed=1))
    a_in.codons[9] = "GCT"    # fixed synonymous difference: GCT -> GCC
    a_in.codons[19] = "GCT"   # fixed nonsynonymous difference: GCT -> ACT
    a_in.codons[29] = "GCT"   # pool1 SNP, codon position 3 (synonymous)
    a_in.codons[39] = "GCT"   # pool1 SNP, codon position 1 (nonsynonymous)
    a_in.codons[44] = "GCT"   # pool1/pool2 SNP with different ALTs (multi-allelic)
    a_in.codons[49] = "CTA"   # pool1 SNP, codon position 1 (CTA -> TTA, both Leu)
    a_in.codons[54] = "GCA"   # pool2 SNP, codon position 3 (synonymous)
    a_in.codons[59] = "GCT"   # ALT "N" row, must be ignored

    a_out = Gene("linanthus.g1", list(a_in.codons))
    a_out.codons[9] = "GCC"   # synonymous
    a_out.codons[19] = "ACT"  # nonsynonymous

    b_in = Gene("hap1.g2", random_codons(45, seed=2), strand="-",
                exon_sizes=[20, 25])
    b_in.codons[4] = "GCT"
    b_in.codons[24] = "GCT"

    b_out = Gene("linanthus.g2", list(b_in.codons), strand="-",
                 exon_sizes=[20, 25])
    b_out.codons[4] = "GCC"   # synonymous fixed difference

    c_in = Gene("hap1.g3", random_codons(40, seed=3))
    c_out = Gene("linanthus.g3", list(c_in.codons))

    # ---- ingroup genome --------------------------------------------------
    parts, rows, spans_by_gene, cursor = [], [], {}, 1
    parts.append(random_seq(100, seed=11))
    cursor += 100

    cursor, spans = place_gene(parts, a_in, cursor)
    spans_by_gene["hap1.g1"] = spans
    rows += cds_rows("hap1_scaffold_1", "hap1.g1", a_in, spans)
    parts.append(random_seq(100, seed=12))
    cursor += 100
    ingroup_1 = "".join(parts)

    parts, rows2, cursor = [], [], 1
    parts.append(random_seq(100, seed=21))
    cursor += 100

    cursor, spans = place_gene(parts, b_in, cursor, intron_seq=random_seq(90, seed=22))
    spans_by_gene["hap1.g2"] = spans
    rows2 += cds_rows("hap1_scaffold_2", "hap1.g2", b_in, spans)

    parts.append(random_seq(100, seed=23))
    cursor += 100

    cursor, spans = place_gene(parts, c_in, cursor)
    spans_by_gene["hap1.g3"] = spans
    rows2 += cds_rows("hap1_scaffold_2", "hap1.g3", c_in, spans)

    parts.append(random_seq(100, seed=24))
    ingroup_2 = "".join(parts)

    write_fasta(os.path.join(DATA, "ingroup.fasta"),
                [("hap1_scaffold_1", ingroup_1), ("hap1_scaffold_2", ingroup_2)])

    with open(os.path.join(DATA, "ingroup.gff3"), "w") as fh:
        fh.write("##gff-version 3\n")
        for row in rows + rows2:
            fh.write(row + "\n")

    write_fasta(os.path.join(DATA, "ingroup.faa"),
                [("hap1.g1.t1", a_in.protein), ("hap1.g2.t1", b_in.protein),
                 ("hap1.g3.t1", c_in.protein)])

    # ---- outgroup genome (same layout) -----------------------------------
    parts, rows, cursor = [], [], 1
    parts.append(random_seq(100, seed=31))
    cursor += 100
    cursor, spans = place_gene(parts, a_out, cursor)
    rows += cds_rows("linanthus_scaffold_1", "linanthus.g1", a_out, spans)
    parts.append(random_seq(100, seed=32))
    outgroup_1 = "".join(parts)

    parts, rows2, cursor = [], [], 1
    parts.append(random_seq(100, seed=41))
    cursor += 100
    cursor, spans = place_gene(parts, b_out, cursor, intron_seq=random_seq(90, seed=42))
    rows2 += cds_rows("linanthus_scaffold_2", "linanthus.g2", b_out, spans)
    parts.append(random_seq(100, seed=43))
    cursor += 100
    cursor, spans = place_gene(parts, c_out, cursor)
    rows2 += cds_rows("linanthus_scaffold_2", "linanthus.g3", c_out, spans)
    parts.append(random_seq(100, seed=44))
    outgroup_2 = "".join(parts)

    write_fasta(os.path.join(DATA, "outgroup.fasta"),
                [("linanthus_scaffold_1", outgroup_1),
                 ("linanthus_scaffold_2", outgroup_2)])

    with open(os.path.join(DATA, "outgroup.gff3"), "w") as fh:
        fh.write("##gff-version 3\n")
        for row in rows + rows2:
            fh.write(row + "\n")

    write_fasta(os.path.join(DATA, "outgroup.faa"),
                [("linanthus.g1.t1", a_out.protein),
                 ("linanthus.g2.t1", b_out.protein),
                 ("linanthus.g3.t1", c_out.protein)])

    # ---- SNP BEDs --------------------------------------------------------
    genome = {c: s for c, s in [("hap1_scaffold_1", ingroup_1),
                                ("hap1_scaffold_2", ingroup_2)]}

    def bed_line(gene_name, chrom, gene, codon, codon_pos, alt_transcript):
        pos, to_genomic = codon_site(gene, spans_by_gene[gene_name], codon, codon_pos)
        ref = genome[chrom][pos - 1]
        alt = to_genomic(alt_transcript)
        assert ref != alt, (gene_name, codon, codon_pos, ref, alt)
        return "{0}\t{1}\t{2}\t{3}".format(chrom, pos - 1, pos, alt)

    pool1 = [
        bed_line("hap1.g1", "hap1_scaffold_1", a_in, 30, 3, "C"),   # Ps
        bed_line("hap1.g1", "hap1_scaffold_1", a_in, 40, 1, "A"),   # Pn
        bed_line("hap1.g1", "hap1_scaffold_1", a_in, 45, 3, "C"),   # multi-allelic, syn
        bed_line("hap1.g1", "hap1_scaffold_1", a_in, 50, 1, "T"),   # Ps (CTA->TTA)
        bed_line("hap1.g2", "hap1_scaffold_2", b_in, 25, 3, "C"),   # Ps (minus strand)
        bed_line("hap1.g1", "hap1_scaffold_1", a_in, 60, 1, "N"),   # invalid ALT
    ]
    pool2 = [
        bed_line("hap1.g1", "hap1_scaffold_1", a_in, 45, 3, "A"),   # multi-allelic, syn
        bed_line("hap1.g1", "hap1_scaffold_1", a_in, 55, 3, "G"),   # Ps
    ]

    for name, rows_out in (("pool1", pool1), ("pool2", pool2)):
        with open(os.path.join(DATA, name + ".snps.bed"), "w") as fh:
            fh.write("chrom\tstart\tend\talt\n")
            for row in sorted(rows_out):
                fh.write(row + "\n")

    # ---- 1:1 ortholog table ---------------------------------------------
    with open(os.path.join(DATA, "ortholog_pairs.tsv"), "w") as fh:
        fh.write("orthogroup\tingroup_transcript\toutgroup_transcript\t"
                 "ingroup_gene\toutgroup_gene\n")
        for i in (1, 2, 3):
            fh.write("OG000{0}\thap1.g{0}.t1\tlinanthus.g{0}.t1\t"
                     "hap1.g{0}\tlinanthus.g{0}\n".format(i))

    print("fixtures written to", DATA)


if __name__ == "__main__":
    main()
