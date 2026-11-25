# Shared configuration parsing and validation.
#
# Everything the rules need is derived here once, so a malformed config fails
# immediately with a message that names the missing key instead of failing
# deep inside a rule.

import os
import sys

# Directories come from WORKFLOW_ROOT, which workflow/Snakefile resolves from
# workflow.basedir (or from the hint .test/Snakefile sets). __file__ is not
# usable here: Snakemake executes the Snakefile with its own module path.
WORKFLOW_DIR = os.path.abspath(WORKFLOW_ROOT)
SCRIPTS_DIR = os.path.join(WORKFLOW_DIR, "scripts")
ENVS_DIR = os.path.join(WORKFLOW_DIR, "envs")

RESULTS = "results/mk"


def _require(mapping, key, where):
    try:
        value = mapping[key]
    except (KeyError, TypeError):
        sys.exit(
            "config error: missing required key '{0}' in {1} "
            "(see config/README.md)".format(key, where)
        )
    if value in (None, "", {}, []):
        sys.exit(
            "config error: '{0}' in {1} is empty "
            "(see config/README.md)".format(key, where)
        )
    return value


INGROUP = _require(config, "ingroup", "config")
OUTGROUP = _require(config, "outgroup", "config")
SPECIES = _require(config, "species", "config")
POOLS = _require(config, "pools", "config")

if INGROUP == OUTGROUP:
    sys.exit("config error: ingroup and outgroup must be different species")

for _name in (INGROUP, OUTGROUP):
    if _name not in SPECIES:
        sys.exit(
            "config error: species '{0}' is used as ingroup/outgroup but has "
            "no entry under 'species'".format(_name)
        )

for _name, _entry in SPECIES.items():
    for _key in ("fasta", "gff3", "proteome"):
        _require(_entry, _key, "species.{0}".format(_name))
    _entry.setdefault("chrom_prefix", "")
    _entry.setdefault("transcript_suffix", ".t1")

POOL_IDS = list(POOLS)
if not POOL_IDS:
    sys.exit("config error: 'pools' is empty; give at least one pool")

for _pool, _bed in POOLS.items():
    if not isinstance(_bed, str) or not _bed:
        sys.exit(
            "config error: pools.{0} must be a path to a SNP BED file".format(_pool)
        )

ORTHOLOGY = config.get("orthology") or {}
ORTHO_PAIRS = ORTHOLOGY.get("pairs")
ORTHO_RESULTS = ORTHOLOGY.get("results")
ORTHO_RUN = ORTHOLOGY.get("run")

if ORTHO_PAIRS:
    ORTHO_MODE = "pairs"          # nothing to compute
elif ORTHO_RESULTS:
    ORTHO_MODE = "results"        # parse an existing OrthoFinder run
elif ORTHO_RUN is not None:
    ORTHO_MODE = "run"            # run OrthoFinder inside the workflow
    if not isinstance(ORTHO_RUN, dict):
        sys.exit("config error: 'orthology.run' must be a mapping, e.g. { og_only: true }")
    ORTHO_OG_ONLY = bool(ORTHO_RUN.get("og_only", True))
else:
    sys.exit(
        "config error: set one of 'orthology.pairs' (precomputed 1:1 table), "
        "'orthology.results' (existing OrthoFinder run) or 'orthology.run' "
        "(run OrthoFinder here); see config/README.md"
    )

if ORTHO_MODE == "run":
    ORTHO_DIR = os.path.join(RESULTS, "orthofinder")
    ORTHO_RESULTS = os.path.join(ORTHO_DIR, "OrthoFinder")
    ORTHO_PROTEOMES = os.path.join(ORTHO_DIR, "proteomes")


RESULT_ORTHO_PAIRS = os.path.join(RESULTS, "ortholog_pairs.tsv")


class _MK:
    """Output paths: one place to change the results layout."""

    def __init__(self):
        self.pairs = ORTHO_PAIRS or RESULT_ORTHO_PAIRS
        self.alignments = os.path.join(RESULTS, "alignments")
        self.divergence = os.path.join(RESULTS, "divergence.tsv")
        self.divergence_failures = os.path.join(RESULTS, "divergence_failures.tsv")
        self.dnds = os.path.join(RESULTS, "dnds.tsv")
        self.poly_dir = os.path.join(RESULTS, "polymorphism")
        self.sites = os.path.join(self.poly_dir, "polymorphic_sites.tsv")
        self.pooled = os.path.join(self.poly_dir, "pooled_polymorphism.tsv")
        self.stats_pooled = os.path.join(RESULTS, "mk_stats_pooled.tsv")

    def cds(self, species):
        return os.path.join(RESULTS, "cds", "{0}.fna".format(species))

    def cds_map(self, species):
        return os.path.join(RESULTS, "cds", "{0}_map.tsv".format(species))

    def pool_poly(self, pool):
        return os.path.join(self.poly_dir, "{0}_polymorphism.tsv".format(pool))

    def stats(self, pool):
        return os.path.join(RESULTS, "mk_stats_{0}.tsv".format(pool))

    @property
    def tables(self):
        return ([self.stats_pooled]
                + [self.stats(pool) for pool in POOL_IDS]
                + [self.dnds])


MKA = _MK()
