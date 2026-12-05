#!/usr/bin/env python3
"""
Dn and Ds component of the MK test
"""

import glob
import logging
import os
import csv
import math
import sys
import tempfile
from itertools import permutations
import click
from Bio import SeqIO

VERSION = "0.3.0"

FIELDS = ["inseq", "outseq", "Nin", "Nout", "Sin", "Sout", "N", "S",
          "Dn", "Ds", "pN", "pS", "dN", "dS", "dN/dS"]


def write_na_row(path):
    """Write the table header plus one row of NAs."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(FIELDS)
        writer.writerow(["NA"] * len(FIELDS))


def setup_logging(level):
    logging.basicConfig(
        level=getattr(logging, level),
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
    )


def read_alignment(path, output):
    """Return one alignment as a list of Bio.SeqRecord, gaps preserved."""
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        write_na_row(output)
        print("Alignment file is empty; wrote an NA row.")
        sys.exit(0)
    return records


def ham_dist(str1: str, str2: str) -> dict:
    if len(str1) != len(str2):
        raise ValueError("Hamming distance only valid between equal length strings")
    d = 0
    mismatches = []
    for i in range(len(str1)):
        if str1[i] != str2[i]:
            d += 1
            mismatches.append(i)
    return({"dist": d, "mismatches": mismatches})

def str_sub(instr: str, index: int, newchar: str):
    if index > len(instr) or index < 0:
        raise ValueError("Substitution index not within string bounds")
    if len(newchar) != 1:
        raise ValueError("Substitution should be only one character")
    return(instr[:index] + newchar + instr[(index + 1):])

DNA = ["A", "T", "G", "C"]

def ns(codon):
    """
    Number of synonymous positions in a codon
    Nei and Gojobori 1986
    Number of nonsynonymous position is just 3 - S
    """
    if len(codon) != 3:
        raise RuntimeError("Codons must be 3 bases")
    S = 0
    for i in range(len(codon)):
        for j in range(len(DNA)):
            codon_sub = str_sub(codon, i, DNA[j])
            if codon_sub == codon:
                continue
            if codon_sub.translate() == codon.translate():
                S += 1/3
    return(S)

def path_avg(cod1: str, cod2: str, mis: list, log_level):
    """
    Given two codons and their mismatch positions, calculate the number of 
    synonymous/nonsynomymous substitutions that differ between them 
    average over all possible paths between codon 1 and codon 2
    """
    setup_logging(log_level)
    log = logging.getLogger("process_pal2nal")
    sub_orders = [list(p) for p in permutations(mis)]

    Dns = []
    Dss = []
    for so in sub_orders:
        Dn = 0
        Ds = 0
        cod1c = cod1
        for m in so:
            log.debug("Outgroup codon is: %s", cod2)
            log.debug("Mismatch position is: %s", m)
            prev = cod1c
            cod1c = str_sub(cod1c, m, cod2[m])
            if cod1c.translate() != prev.translate():
                Dn += 1
            else:
                Ds += 1
        Dns.append(Dn)
        Dss.append(Ds)
    return((sum(Dns)/len(Dns), sum(Dss)/len(Dss)))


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
            "{0} exists; pass --force to overwrite".format(output)
        )

    log.info("processing alignment from %s", alignments)

    # open sequences
    recs = read_alignment(alignments, output) 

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
    Sin = 0
    Sout = 0
    for i in range(len(inseq)//3):
        incod = inseq[3*i:3*i+3]
        outcod = outseq[3*i:3*i+3]
        Sin += ns(incod)
        Sout += ns(outcod)

        inprot = incod.translate()
        outprot = outcod.translate()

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
            res = path_avg(incod, outcod, hd["mismatches"], log_level)
            Dn += res[0]
            Ds += res[1]
            log.debug("Codons differ by 2")
    
    with open(output, "w", newline="") as f:
        writer = csv.writer(f)  # Add delimiter="\t" for tab-separated columns
        writer.writerow(FIELDS)
        Nin = len(inseq) - Sin
        Nout = len(outseq) - Sout
        N = (Nin+Nout)/2
        S = (Sin+Sout)/2
        pN = None if N == 0 else Dn/N
        pS = None if S == 0 else Ds/S
        dN = None if pN is None or pN >= 0.75 else -1*(3/4)*math.log(1 - 4/3*pN)
        dS = None if pS is None or pS >= 0.75 else -1*(3/4)*math.log(1 -4/3*pS)
        dNdS = None if dN is None or dS is None or dS == 0 else dN/dS
        writer.writerows(zip([inrec.name], [outrec.name], [len(inseq) - Sin], [len(outseq) - Sout], [Sin], [Sout], [N], [S], [Dn], [Ds], [pN], [pS], [dN], [dS], [dNdS]))

    log.info("Done! :D")


if __name__ == "__main__":
    sys.exit(main())
