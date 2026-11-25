#!/usr/bin/env python3
"""Check mk_ortholog_pairs.py against both OrthoFinder layouts.

Builds a temporary results directory twice, once with a -og layout
(Orthogroups/Orthogroups.tsv) and once with a full-run layout that also has
Phylogenetic_Hierarchical_Orthogroups/N0.tsv, and asserts that

  * the -og layout yields the expected 1:1 pairs, and
  * when N0.tsv exists it is used in preference, even though the two tables
    disagree (the HOG table splits a 1:2 group into a 1:1 one).

No third-party modules: runs with the system python.
"""

import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "workflow", "scripts", "mk_ortholog_pairs.py")

ORTHOGROUPS_TSV = """Orthogroup\thap1\tlinanthus
OG0001\thap1.g1.t1, hap1.g2.t1\tlinanthus.g1.t1
OG0002\thap1.g3.t1\tlinanthus.g2.t1
OG0003\thap1.g4.t1\tlinanthus.g4.t1
"""

N0_TSV = """HOG\tOG\thap1\tlinanthus
N0.HOG0001\tOG0001\thap1.g1.t1\tlinanthus.g1.t1
N0.HOG0002\tOG0001\thap1.g2.t1\t
N0.HOG0003\tOG0002\thap1.g3.t1\tlinanthus.g2.t1
N0.HOG0004\tOG0003\thap1.g4.t1\tlinanthus.g4.t1
"""


FASTAS = {
    "hap1": ">hap1.g1.t1\nMK\n>hap1.g2.t1\nMK\n>hap1.g3.t1\nMK\n>hap1.g4.t1\nMK\n",
    "linanthus": ">linanthus.g1.t1\nMK\n>linanthus.g2.t1\nMK\n>linanthus.g3.t1\nMK\n>linanthus.g4.t1\nMK\n",
}


def make_tree(root, with_hog):
    os.makedirs(root, exist_ok=True)
    for name, body in FASTAS.items():
        with open(os.path.join(root, name + ".faa"), "w") as fh:
            fh.write(body)
    run = os.path.join(root, "OrthoFinder", "Results_Nov25")
    os.makedirs(os.path.join(run, "Orthogroups"))
    with open(os.path.join(run, "Orthogroups", "Orthogroups.tsv"), "w") as fh:
        fh.write(ORTHOGROUPS_TSV)
    if with_hog:
        os.makedirs(os.path.join(run, "Phylogenetic_Hierarchical_Orthogroups"))
        with open(os.path.join(run, "Phylogenetic_Hierarchical_Orthogroups",
                               "N0.tsv"), "w") as fh:
            fh.write(N0_TSV)
    return os.path.join(root, "OrthoFinder")


def run(root, results):
    out = os.path.join(root, "pairs.tsv")
    subprocess.run(
        [sys.executable, SCRIPT, "--orthofinder", results,
         "--ingroup", "hap1", "--outgroup", "linanthus",
         "--ingroup-faa", os.path.join(root, "hap1.faa"),
         "--outgroup-faa", os.path.join(root, "linanthus.faa"),
         "--out", out],
        check=True, capture_output=True, text=True)
    pairs = {}
    with open(out) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            pairs[f[0]] = (f[1], f[2])
    return pairs


def main():
    with tempfile.TemporaryDirectory() as tmp:
        og_root = os.path.join(tmp, "og")
        pairs = run(og_root, make_tree(og_root, with_hog=False))
        assert pairs == {"OG0002": ("hap1.g3.t1", "linanthus.g2.t1"),
                         "OG0003": ("hap1.g4.t1", "linanthus.g4.t1")}, pairs

        hog_root = os.path.join(tmp, "hog")
        pairs = run(hog_root, make_tree(hog_root, with_hog=True))
        # N0.tsv splits OG0001 into a 1:1 HOG (g1) and a hap1-only HOG (g2),
        # and keeps g3/g2 as a second 1:1 pair. The proteomes already carry
        # the species prefix, so canonicalisation must leave the IDs alone.
        assert pairs == {"N0.HOG0001": ("hap1.g1.t1", "linanthus.g1.t1"),
                         "N0.HOG0003": ("hap1.g3.t1", "linanthus.g2.t1"),
                         "N0.HOG0004": ("hap1.g4.t1", "linanthus.g4.t1")}, pairs

    print("ortholog pair parser: both layouts behave as expected")
    return 0


if __name__ == "__main__":
    sys.exit(main())
