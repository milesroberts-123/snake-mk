#!/usr/bin/env python3
"""Scaffold for the Pn/Ps (polymorphism) half of the MK test.

Provides four reusable pieces and a click command that wires them together:

  * read_cds()    CDS features of a GFF3 as {transcript: [Cds, ...]}
  * read_snps()   a SNP table as a stream of Snp, one row at a time
  * iter_snp_cds_hits()  one dict per SNP/CDS overlap, one SNP at a time
  * Genome        random-access FASTA (pysam), no full-file load

The per-SNP classification and the output table are left to main(), which
currently stops at a TODO.
"""

import logging
import os
import re
import sys
from bisect import bisect_right
from dataclasses import dataclass
import csv

import click
import pysam
from Bio.Seq import Seq

VERSION = "0.1.0"

LOG_EVERY = 1_000_000


@dataclass(frozen=True)
class Cds:
    """One CDS feature, 1-based inclusive coordinates, GFF strand and phase."""

    chrom: str
    start: int
    end: int
    strand: str
    phase: int
    transcript: str
    gene: str


@dataclass(frozen=True)
class Snp:
    """One SNP, 1-based position, alleles on the forward strand."""

    chrom: str
    pos: int
    ref: str
    alt: str


def setup_logging(level):
    logging.basicConfig(
        level=getattr(logging, level),
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
    )


def gene_of(transcript):
    """Strip the .tN suffix from a transcript ID."""
    return re.sub(r"\.t\d+$", "", transcript)


def translate(codon):
    """Amino acid for one codon; 'X' for ambiguous bases, '*' for stop."""
    return str(Seq(codon).translate())


def revcomp(seq):
    """Reverse complement of a sequence."""
    return str(Seq(seq).reverse_complement())


def _attributes(field):
    """Parse a GFF3 attribute column into a dict (no percent-decoding)."""
    attrs = {}
    for item in field.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key.strip()] = value.strip()
    return attrs


def read_cds(gff):
    """Return {transcript: [Cds, ...]} with segments in transcript order."""
    by_transcript = {}
    with open(gff) as fh:
        for line in fh:
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            attrs = _attributes(fields[8])
            parents = attrs.get("Parent") or attrs.get("ID") or ""
            if not parents:
                continue
            chrom = fields[0]
            start, end = int(fields[3]), int(fields[4])
            strand = fields[6]
            phase = int(fields[7]) if fields[7].isdigit() else 0
            for transcript in parents.split(","):
                transcript = transcript.strip()
                if not transcript:
                    continue
                cds = Cds(chrom, start, end, strand, phase,
                          transcript, gene_of(transcript))
                by_transcript.setdefault(transcript, []).append(cds)

    log = logging.getLogger("PnPs")
    for transcript, segments in by_transcript.items():
        if len({(cds.chrom, cds.strand) for cds in segments}) > 1:
            log.warning("%s: CDS segments disagree on chrom or strand", transcript)
        minus = segments[0].strand == "-"
        segments.sort(key=lambda cds: cds.end if minus else cds.start,
                      reverse=minus)
    return by_transcript


def read_snps(path, separator=","):
    """Yield Snp records from a chrom/pos/ref/alt table, 1-based positions."""
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split(separator)
            if fields[0].strip().lower() in ("chrom", "chromosome"):
                continue
            if len(fields) < 4:
                raise ValueError(
                    "{0}: expected chrom, pos, ref, alt; got {1!r}".format(
                        path, line.rstrip("\n")))
            yield Snp(
                fields[0].strip(),
                int(fields[1]),
                fields[2].strip().upper(),
                fields[3].strip().upper(),
            )


def checked_snps(path, separator, genome):
    """Yield SNPs after checking that REF matches the genome sequence."""
    log = logging.getLogger("PnPs")
    for snp in read_snps(path, separator):
        observed = genome.base(snp.chrom, snp.pos)
        if observed not in "ACGT":
            log.debug("skip %s:%d: FASTA base %s", snp.chrom, snp.pos, observed)
            continue
        if snp.ref not in "ACGT":
            log.debug("skip %s:%d: FASTA base %s", snp.chrom, snp.pos, observed)
            continue
        if snp.ref != observed:
            raise RuntimeError(
                "reference allele does not match at {0}:{1}: table has {2}, "
                "FASTA has {3}. Was the SNP table called on this reference?"
                .format(snp.chrom, snp.pos, snp.ref, observed))
        yield snp


def build_cds_index(cdss):
    """Index CDS segments by chromosome for per-position lookups.

    Returns {chrom: (starts, segments, max_end)}, with segments sorted by
    start and max_end[i] the largest end among segments[:i + 1].
    """
    by_chrom = {}
    for segments in cdss.values():
        for cds in segments:
            by_chrom.setdefault(cds.chrom, []).append(cds)

    index = {}
    for chrom, segments in by_chrom.items():
        segments.sort(key=lambda cds: cds.start)
        starts = [cds.start for cds in segments]
        max_end = []
        running = 0
        for cds in segments:
            running = max(running, cds.end)
            max_end.append(running)
        index[chrom] = (starts, segments, max_end)
    return index


def cds_hits(index, snp):
    """Return the Cds segments containing one SNP."""
    starts, segments, max_end = index.get(snp.chrom, ((), (), ()))
    hits = []
    i = bisect_right(starts, snp.pos) - 1
    while i >= 0 and max_end[i] >= snp.pos:
        if segments[i].end >= snp.pos:
            hits.append(segments[i])
        i -= 1
    return hits


def iter_snp_cds_hits(cdss, snps):
    """Yield one dict per SNP/CDS overlap, one SNP at a time."""
    log = logging.getLogger("PnPs")
    index = build_cds_index(cdss)
    processed = 0
    hits_total = 0
    for snp in snps:
        processed += 1
        for cds in cds_hits(index, snp):
            hits_total += 1
            yield {
                "Chromosome": snp.chrom,
                "Start": snp.pos - 1,
                "End": snp.pos,
                "ref": snp.ref,
                "alt": snp.alt,
                "Start_cds": cds.start - 1,
                "End_cds": cds.end,
                "Strand": cds.strand,
                "phase": cds.phase,
                "transcript": cds.transcript,
                "gene": cds.gene,
            }
        if processed % LOG_EVERY == 0:
            log.info("%d SNP(s) processed, %d hit(s)", processed, hits_total)


class Genome:
    """Random-access FASTA; a .fai index is created when one is missing."""

    def __init__(self, fasta):
        if not os.path.exists(fasta + ".fai"):
            pysam.faidx(fasta)
        self._fasta = pysam.FastaFile(fasta)

    def fetch(self, chrom, start, end=None):
        """Return the 1-based inclusive [start, end] bases, upper-cased."""
        end = start if end is None else end
        length = self._fasta.get_reference_length(chrom)
        end = min(end, length)
        if start < 1 or start > end:
            raise ValueError(
                "{0}:{1}-{2} is outside the sequence".format(chrom, start, end))
        return self._fasta.fetch(chrom, start - 1, end).upper()

    def base(self, chrom, pos):
        """Return the single base at 1-based pos."""
        return self.fetch(chrom, pos, pos)

    def close(self):
        self._fasta.close()


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(VERSION, "--version", "-V")
@click.option(
    "--gff",
    type=click.Path(exists=True, dir_okay=False, readable=True),
    required=True,
    help="GFF3 whose CDS features are read.",
)
@click.option(
    "--snps",
    "snps_path",
    type=click.Path(exists=True, dir_okay=False, readable=True),
    required=True,
    help="SNP table: chrom, pos, ref, alt (1-based).",
)
@click.option(
    "--separator",
    default=",",
    help="Field separator in the SNP table (default: comma).",
)
@click.option(
    "--fasta",
    type=click.Path(exists=True, dir_okay=False, readable=True),
    required=True,
    help="Genome FASTA, fetched by position (a .fai is created if missing).",
)
@click.option(
    "--out",
    "out_path",
    type=click.Path(dir_okay=False, writable=True),
    required=True,
    help="Output table.",
)
@click.option("--force", is_flag=True, help="Overwrite an existing output.")
@click.option(
    "--log-level",
    type=click.Choice(["DEBUG", "INFO", "WARNING", "ERROR"], case_sensitive=False),
    default="INFO",
    show_default=True,
    help="Logging verbosity.",
)
def main(gff, snps_path, separator, fasta, out_path, force, log_level):
    """Classify SNPs inside CDS features as synonymous or nonsynonymous."""
    setup_logging(log_level.upper())
    log = logging.getLogger("PnPs")

    if os.path.exists(out_path) and not force:
        raise click.ClickException(
            "{0} exists; pass --force to overwrite".format(out_path))

    cdss = read_cds(gff)
    genome = Genome(fasta)
    Pn_counts = {}
    Ps_counts = {}
    try:
        log.info("%d transcript(s)", len(cdss))
        count = 0
        for hit in iter_snp_cds_hits(
                cdss, checked_snps(snps_path, separator, genome)):
            count += 1
            log.debug("%s:%d %s>%s in %s, CDS: %s..%s %s %s", hit["Chromosome"],
                      hit["Start"] + 1, hit["ref"], hit["alt"],
                      hit["transcript"], hit["Start_cds"], hit["End_cds"], hit["Strand"], hit["phase"])
            if hit["Strand"] not in ("+", "-"):
                log.debug("Skipping SNP on strand %r", hit["Strand"])
                continue
            # drop snps close to exon junctions because they're a headache
            snp_pos = hit["Start"] + 1
            if snp_pos - hit["Start_cds"] <= 2:
                log.debug("Skipping this SNP because it is within 2 bp of a downstream exon junction.")
                continue
            if hit["End_cds"] - snp_pos <= 2:
                log.debug("Skipping this SNP because it is within 2 bp of an upstream exon junction.")
                continue

            # find codon start
            codon_start = 0
            for x in range(hit["Start_cds"] + hit["phase"] + 1, hit["End_cds"], 3):
                if x <= snp_pos:
                    codon_start = x
                if x > snp_pos:
                    break
            # collect codon sequence
            codon_end = codon_start + 2
            codon = genome.fetch(hit["Chromosome"], codon_start, codon_end)
            if hit["Strand"] == "-":
                codon = revcomp(codon)
                snp_seq = revcomp(hit["alt"])
                snp_index = codon_end - snp_pos
            if hit["Strand"] == "+":
                snp_seq = hit["alt"]
                snp_index = snp_pos - codon_start
            ref_prot = translate(codon)
            alt_codon = codon[:snp_index] + snp_seq + codon[(snp_index + 1):]
            alt_prot = translate(alt_codon)
            # classify snps
            if alt_prot == "X" or ref_prot == "X":
                log.debug("Skipping codon that contains ambiguous bases")
                continue
            transcript = hit["transcript"]
            if ref_prot != alt_prot:
                log.debug("Nonsynonymous mutation")
                Pn_counts[transcript] = Pn_counts.get(transcript, 0) + 1
            else:
                log.debug("Synonymous mutation")
                Ps_counts[transcript] = Ps_counts.get(transcript, 0) + 1

        log.info("Writing nonsynoymous counts...")
        with open(out_path + "_Pn.csv", "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["Transcript", "Pn"])  # Optional: write column headers
            writer.writerows(Pn_counts.items())

        log.info("Writing synonymous counts...")
        with open(out_path + "_Ps.csv", "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["Transcript", "Ps"])  # Optional: write column headers
            writer.writerows(Ps_counts.items())

        log.info("%d SNP/CDS overlap(s)", count)
        log.info("Done! :D")
    finally:
        genome.close()


if __name__ == "__main__":
    sys.exit(main())
