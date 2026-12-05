#!/usr/bin/env python3
"""Generic template for processing pal2nal codon alignments.

pal2nal writes one FASTA alignment per orthogroup (results/pal2nal/{og}.fa).
This script walks those files, reads each alignment with Biopython, and writes
one row per alignment to a TSV. Fill in `summarise()`; the CLI, file discovery
and output writing are ready.

Sequence names keep the "<group>.<gene>.t1" form added by rule prefix_gff,
e.g. "ingroup.hap1.g1.t1", so the ingroup and outgroup sequence of an
alignment can be told apart. Gaps in a codon alignment are "-", stop codons
"*".

Example:
    python3 workflow/scripts/process_pal2nal.py \
        --alignments results/pal2nal \
        --out results/mk/divergence.tsv
"""

import glob
import logging
import os
import sys
import tempfile

import click
from Bio import SeqIO

VERSION = "0.1.0"


def setup_logging(level):
    logging.basicConfig(
        level=getattr(logging, level),
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
    )


def iter_alignments(directory, pattern):
    """Return the alignment paths in *directory* matching *pattern*, sorted."""
    paths = sorted(glob.glob(os.path.join(directory, pattern)))
    if not paths:
        raise click.ClickException(
            "no files matching {0!r} in {1}".format(pattern, directory)
        )
    return paths


def read_alignment(path):
    """Return one alignment as a list of Bio.SeqRecord, gaps preserved."""
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        raise click.ClickException("empty alignment: {0}".format(path))
    return records


def summarise(orthogroup, records):
    """Return the TSV row for one alignment as a dict, column -> value.

    TODO: implement. `records` is a list of Bio.SeqRecord, `orthogroup` is the
    alignment file name without its extension.
    """
    raise click.ClickException("TODO: implement summarise()")


def write_tsv(path, rows):
    """Write rows (dicts sharing the same keys) as a TSV, atomically."""
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    header = list(rows[0])
    fd, tmp = tempfile.mkstemp(dir=directory, prefix=".tmp-", suffix=".tsv")
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for row in rows:
                fh.write("\t".join(str(row[key]) for key in header) + "\n")
        os.replace(tmp, path)
    except BaseException:
        os.unlink(tmp)
        raise


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(VERSION, "--version", "-V")
@click.option(
    "--alignments",
    type=click.Path(exists=True, file_okay=False, readable=True),
    required=True,
    help="Directory of pal2nal FASTA alignments.",
)
@click.option(
    "--pattern",
    default="*.fa",
    show_default=True,
    help="Glob selecting the alignment files.",
)
@click.option(
    "--out",
    "out_path",
    type=click.Path(dir_okay=False, writable=True),
    required=True,
    help="Output TSV, one row per alignment.",
)
@click.option("--force", is_flag=True, help="Overwrite an existing output.")
@click.option(
    "--log-level",
    type=click.Choice(["DEBUG", "INFO", "WARNING", "ERROR"], case_sensitive=False),
    default="INFO",
    show_default=True,
    help="Logging verbosity.",
)
def main(alignments, pattern, out_path, force, log_level):
    """Summarise every pal2nal codon alignment in a directory."""
    setup_logging(log_level.upper())
    log = logging.getLogger("process_pal2nal")

    if os.path.exists(out_path) and not force:
        raise click.ClickException(
            "{0} exists; pass --force to overwrite".format(out_path)
        )

    paths = iter_alignments(alignments, pattern)
    log.info("processing %d alignment(s) from %s", len(paths), alignments)

    rows = []
    for path in paths:
        orthogroup = os.path.splitext(os.path.basename(path))[0]
        rows.append(summarise(orthogroup, read_alignment(path)))

    write_tsv(out_path, rows)
    log.info("wrote %s (%d row(s))", out_path, len(rows))


if __name__ == "__main__":
    sys.exit(main())
