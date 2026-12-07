"""Call eGenes for each method using the rule: a gene is an eGene iff it has
at least one non-empty credible set.

Per-gene CS file paths (methods: scFM / mvSuSiE / SuSiE / CASE; CAFEH dropped
2026-07-16, CASE added 2026-09-29 -- see MASTER.md §1 change-of-plan blocks):

  scfm    : 01_run_methods/output/scfm/<ID>.check_null.cs.tsv        (with header)
  mvsusie : 01_run_methods/output/mvsusie/<ID>.mvsusie.res.cs.pip.tsv (no header)
  susie   : 01_run_methods/output/susie/<ID>.susie.res.cs.pip.tsv    (no header)
  case    : 01_run_methods/output/case/<ID>.case.res.cs.pip.tsv              (no header)

Outputs four lists in <out_dir>/egenes_<method>.txt and the 4-method
intersection in <out_dir>/common_egenes_4methods_case.tsv.
"""

import os
import sys

GENOTYPE_DIR = "/project2/nmancuso_8/users/crui/scfm_analysis/real_data/genotype"
# All overridable from the environment for side-by-side runs (prior-shrinkage
# exploration 2026-09-21; CASE draft 2026-09-29). Default SCFM_CS_DIR is the
# all-gene pcf-free s = 0 rerun (the purged /scratch1 trackA dir's replacement).
SCFM_CS_DIR  = os.environ.get("SCFM_CS_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/scfm")
# SuSiE: unified rerun of 2026-11-09 (one susieR fit per gene writes stacked
# and per-cell-type credible sets and PIPs; docs/real_data_stage01_unified_rerun.md).
SUSIE_DIR    = os.environ.get("SUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/susie")
MVSUSIE_DIR  = os.environ.get("MVSUSIE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/mvsusie")
CASE_DIR     = os.environ.get("CASE_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/01_run_methods/output/case")
OUT_DIR      = os.environ.get("OUT_DIR", "/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/04_egenes/output")

METHODS = {
    "scfm":    {"path": f"{SCFM_CS_DIR}/{{gene}}.check_null.cs.tsv",                                "skip_header": True},
    "mvsusie": {"path": f"{MVSUSIE_DIR}/{{gene}}.mvsusie.res.cs.pip.tsv", "skip_header": False},
    "susie":   {"path": f"{SUSIE_DIR}/{{gene}}.susie.res.cs.pip.tsv","skip_header": False},
    "case":    {"path": f"{CASE_DIR}/{{gene}}.case.res.cs.pip.tsv",                                   "skip_header": False},
}


def gene_list():
    """Universe of genes = subdirs of the legacy genotype dir."""
    return sorted(d for d in os.listdir(GENOTYPE_DIR)
                  if d.startswith("ENSG")
                  and os.path.isdir(os.path.join(GENOTYPE_DIR, d)))


def is_egene(path: str, skip_header: bool) -> bool:
    """A gene is an eGene if its CS file has ≥1 data row (non-empty CS)."""
    if not os.path.exists(path):
        return False
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.strip():
                n += 1
                if n > (1 if skip_header else 0):
                    return True
    return False


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    genes = gene_list()
    print(f"Universe: {len(genes)} genes from {GENOTYPE_DIR}")

    egene_sets = {}
    for method, cfg in METHODS.items():
        egenes = [g for g in genes if is_egene(cfg["path"].format(gene=g), cfg["skip_header"])]
        egene_sets[method] = set(egenes)
        out_path = os.path.join(OUT_DIR, f"egenes_{method}.txt")
        with open(out_path, "w") as fh:
            fh.write("\n".join(sorted(egene_sets[method])) + "\n")
        print(f"  {method:8s}  {len(egenes):>5d}  →  {out_path}")

    consensus = sorted(set.intersection(*egene_sets.values()))
    out_path = os.path.join(OUT_DIR, "common_egenes_4methods_case.tsv")
    with open(out_path, "w") as fh:
        fh.write("\n".join(consensus) + "\n")
    print(f"  4-method ∩  {len(consensus):>5d}  →  {out_path}")

    # eGenes of all three methods of Figure 4 (enrichment gene list, panel D)
    three = sorted(egene_sets["susie"] & egene_sets["mvsusie"] & egene_sets["scfm"])
    out_path = os.path.join(OUT_DIR, "common_egenes_3methods.tsv")
    with open(out_path, "w") as fh:
        fh.write("\n".join(three) + "\n")
    print(f"  SuSiE ∩ mvSuSiE ∩ scFM  {len(three):>5d}  →  {out_path}")


if __name__ == "__main__":
    main()
