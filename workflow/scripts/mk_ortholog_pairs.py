#!/usr/bin/env python3
"""Parse OrthoFinder 1:1 orthologs into an ingroup/outgroup pair table.

Two layouts are understood, and the first is preferred when both exist:

  Phylogenetic_Hierarchical_Orthogroups/N0.tsv
      What a full OrthoFinder run (no -og) writes. Root-node hierarchical
      orthogroups from the rooted gene trees, which are more accurate than the
      similarity clusters below. Header: HOG, OG, then one column per species.
      The HOG ID is used as the orthogroup identifier.

  Orthogroups/Orthogroups.tsv
      What a -og run writes. Header: Orthogroup, then one column per species.

Only groups with exactly one .t1 transcript in both requested species are
kept. OrthoFinder proteome IDs carry a "<species>." prefix, stripped here.

Output columns (tab-separated, header):
  orthogroup  ingroup_transcript  outgroup_transcript  ingroup_gene  outgroup_gene
"""

import argparse
import glob
import os
import re
import sys


def fasta_ids(path):
    """Set of sequence IDs in a FASTA file (first whitespace-delimited token)."""
    ids = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


def canonical(transcript, species, known_ids):
    """Map an OrthoFinder ID back to the proteome's own transcript ID.

    OrthoFinder run inside the workflow prefixes headers with "<species>.",
    so the prefix must be removed again; a run made by the user from already
    prefixed proteomes has no extra prefix. Decide by looking the ID up in the
    proteome that was fed to OrthoFinder, which is the only authoritative
    spelling. Falls back to the de-prefixed form when neither is present.
    """
    prefix = species + "."
    candidates = [transcript]
    if transcript.startswith(prefix):
        candidates.append(transcript[len(prefix):])
    for candidate in candidates:
        if candidate in known_ids:
            return candidate
    return candidates[-1]


def split_cell(cell):
    # OrthoFinder separates multiple IDs in a cell with ", " (and ",")
    return [x.strip() for x in re.split(r",\s*", cell.strip()) if x.strip()]


def gene_of(transcript):
    return re.sub(r"\.t\d+$", "", transcript)


HOG_TSV = os.path.join("Phylogenetic_Hierarchical_Orthogroups", "N0.tsv")
OG_TSV = os.path.join("Orthogroups", "Orthogroups.tsv")


def find_table(orthofinder_dir):
    """Resolve the orthogroup table inside an OrthoFinder results directory.

    Accepts the directory OrthoFinder was pointed at (<dir>/OrthoFinder/
    Results_<date>/...), a single Results_<date> directory, or a flattened
    layout. When several Results_* runs exist the newest is used. Within a
    run the phylogenetically rooted HOG table is preferred over the
    Orthogroups table written by a -og run.
    """
    roots = [orthofinder_dir]
    roots += sorted(
        glob.glob(os.path.join(orthofinder_dir, "Results_*")),
        key=os.path.getmtime, reverse=True)

    for root in roots:
        hog = os.path.join(root, HOG_TSV)
        if os.path.exists(hog):
            return hog
    for root in roots:
        og = os.path.join(root, OG_TSV)
        if os.path.exists(og):
            return og

    sys.exit(
        "no orthogroup table under {0} (looked for {1} and {2})".format(
            orthofinder_dir, HOG_TSV, OG_TSV)
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orthofinder", required=True,
                    help="OrthoFinder results directory")
    ap.add_argument("--ingroup", required=True)
    ap.add_argument("--outgroup", required=True)
    ap.add_argument("--ingroup-faa", required=True,
                    help="proteome fed to OrthoFinder for the ingroup; used "
                         "to restore the original transcript IDs")
    ap.add_argument("--outgroup-faa", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    tsv = find_table(args.orthofinder)
    print(f"using {tsv}")
    ing_ids = fasta_ids(args.ingroup_faa)
    out_ids = fasta_ids(args.outgroup_faa)
    try:
        fh = open(tsv)
    except OSError:
        sys.exit(f"cannot open {tsv}")

    with fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            og_col = 0
            in_col = header.index(args.ingroup)
            out_col = header.index(args.outgroup)
        except ValueError:
            sys.exit(f"{tsv} lacks species columns {args.ingroup}/{args.outgroup}: {header}")

        rows = []
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= max(in_col, out_col):
                continue
            ing = split_cell(fields[in_col])
            out = split_cell(fields[out_col])
            if len(ing) != 1 or len(out) != 1:
                continue
            ing_tx = canonical(ing[0], args.ingroup, ing_ids)
            out_tx = canonical(out[0], args.outgroup, out_ids)
            if not ing_tx.endswith(".t1") or not out_tx.endswith(".t1"):
                continue
            rows.append((fields[og_col], ing_tx, out_tx,
                         gene_of(ing_tx), gene_of(out_tx)))

    with open(args.out, "w") as out:
        out.write("orthogroup\tingroup_transcript\toutgroup_transcript\t"
                  "ingroup_gene\toutgroup_gene\n")
        for row in rows:
            out.write("\t".join(row) + "\n")

    if not rows:
        sys.exit("no 1:1 .t1 ortholog pairs found")
    print(f"{len(rows)} 1:1 ortholog pairs -> {args.out}")


if __name__ == "__main__":
    main()
