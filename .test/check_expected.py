#!/usr/bin/env python3
"""Assert the test run reproduces the fixture's hand-computed statistics.

Gene 1 (plus strand) has one nonsynonymous and three synonymous polymorphisms
in the pooled set, plus one synonymous and one nonsynonymous fixed difference:
Dn = Ds = 1, Pn = 1, Ps = 3, so alpha = 1 - (1 * 1) / (1 * 3) = 2/3.

Gene 2 (minus strand, two exons) has one synonymous polymorphism and one
synonymous fixed difference. If exon order were scrambled the CDS would not
translate and the gene would be missing from every table.

Gene 3 has neither polymorphism nor divergence, so alpha and the Fisher test
are undefined (NA) and must not crash the run.

Pool 2 shares a position with pool 1 but carries a different ALT allele, so
that site is multi-allelic and is excluded from Pn/Ps: pool 2 sees only its own
synonymous site.
"""

import csv
import sys

EXPECTED_POOLED = {
    "hap1.g1": {"pn": 1, "ps": 3, "dn_int": 1, "ds_int": 1, "alpha": 2 / 3},
    "hap1.g2": {"pn": 0, "ps": 1, "dn_int": 0, "ds_int": 1},
    "hap1.g3": {"pn": 0, "ps": 0, "dn_int": 0, "ds_int": 0},
}
EXPECTED_POOL2 = {"hap1.g1": {"pn": 0, "ps": 1}}


def read_table(path):
    with open(path) as fh:
        return {row["gene"]: row for row in csv.DictReader(fh, delimiter="\t")}


def main(root):
    pooled = read_table(root + "/results/mk/mk_stats_pooled.tsv")
    failures = []

    for gene, expected in EXPECTED_POOLED.items():
        row = pooled.get(gene)
        if row is None:
            failures.append("{0} missing from mk_stats_pooled.tsv".format(gene))
            continue
        for key, want in expected.items():
            got = float(row[key])
            if abs(got - want) > 1e-9:
                failures.append(
                    "{0} {1}: got {2}, want {3}".format(gene, key, got, want)
                )

    pool2 = read_table(root + "/results/mk/mk_stats_pool2.tsv")
    row = pool2.get("hap1.g1")
    if row is None:
        failures.append("hap1.g1 missing from mk_stats_pool2.tsv")
    else:
        for key, want in EXPECTED_POOL2["hap1.g1"].items():
            if int(row[key]) != want:
                failures.append(
                    "pool2 hap1.g1 {0}: got {1}, want {2}".format(
                        key, row[key], want
                    )
                )

    for message in failures:
        print("FAIL:", message)
    if failures:
        return 1
    print("test statistics match the fixture expectations")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else ".test"))
