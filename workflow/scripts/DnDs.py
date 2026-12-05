#!/usr/bin/env python3
"""
Dn and Ds component of the MK test
"""

import glob
import logging
import os
import sys
import tempfile
from itertools import permutations
import click
from Bio import SeqIO

VERSION = "0.1.0"

def setup_logging(level):
    logging.basicConfig(
        level=getattr(logging, level),
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
    )


def read_alignment(path):
    """Return one alignment as a list of Bio.SeqRecord, gaps preserved."""
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        raise click.ClickException("empty alignment: {0}".format(path))
    return records


def ham_dist(str1: str, str2: str) -> dict:
    if len(str1) != len(str2):
        raise ValueError("Hamming distance only valid between equal length strings")
    d = 0
    mismatches = []
    for i in range(len(str1)):
        if str1[i] != str2[i]:
            d += 1
            mismatches.append(d)
    return({"dist": d, "mismatches": mismatches})

def path_avg(cod1: str, cod2: str, mis: list):
    Dn = 0
    Ds = 0
    cod1c = cod1
    sub_orders = [list(p) for p in permutations(mis)]

    Dns = []
    Dss = []
    for so in sub_orders:
        Dn = 0
        Ds = 0
        for m in so:
            cod1[m] = cod2[m]
            if cod1.translate() != cod2.translate():
                Dn += 1
            else:
                Ds += 1
        Dns.append(Dn)
        Dss.append(Ds)
    return((sum(Dns)/len(Dns), sum(Dss)/len(Dss)))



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
    type=click.Path(exists=True, file_okay=True, dir_okay=False, readable=True),
    required=True,
    help="Path to pal2na-formatted FASTA alignments (-nogaps)",
)
@click.option(
    "--output",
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

def main(alignments, output, force, log_level):
    """Summarise every pal2nal codon alignment in a directory."""
    setup_logging(log_level.upper())
    log = logging.getLogger("process_pal2nal")

    if os.path.exists(output) and not force:
        raise click.ClickException(
            "{0} exists; pass --force to overwrite".format(out_path)
        )

    log.info("processing alignment from %s", alignments)

    # open sequences
    recs = read_alignment(alignments) 

    if len(recs) != 2:
        raise RuntimeError("Number of sequences is not 2 >:(")

    inrec = recs[0]
    outrec = recs[1]
       
    inseq = inrec.seq
    outseq = outrec.seq

    if len(inseq) != len(outrec):
        raise RuntimeError("Ingroup and outgroup sequences must be equal length >:(")

    if len(inseq) % 3 != 0:
        raise RuntimeError("Ingroup sequence length is not a multiple of 3 >:(")

    if len(outseq) % 3 != 0:
        raise RuntimeError("Outgroup sequence length is not a multiple of 3 >:(")

    Dn = 0
    Ds = 0

    for i in range(len(inseq)//3 + 1):
        incod = inseq[3*i:3*i+3]
        outcod = outseq[3*i:3*i+3]
        
        inprot = incod.translate()
        outprot = incod.translate()

        hd = ham_dist(incod, outcod)

        if hd["dist"] == 0:
            log.debug("Identical codons")

        if hd["dist"] == 1:
            log.debug("Codons differ by 1")
            if inprot != outprot:
                Dn += 1
            else:
                Ds += 1

        if hd["dist"] >= 2:
            path_avg(incod, outcod, hd)
            log.debug("Codons differ by 2")

    log.info("Dn: %d, Ds: %d", Dn, Ds)
    log.info("Done! :D")




if __name__ == "__main__":
    sys.exit(main())
