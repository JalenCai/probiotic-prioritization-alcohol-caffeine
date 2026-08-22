"""Run the full secondary experimental-priority publication pipeline (00-08).

After a clean reproducible run this prints the required console summary. The
model is intentionally NOT optimized further: the goal is credibility and
traceability, not maximizing LP rank.
"""
from __future__ import annotations

import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))  # so scripts' `import _bootstrap` resolves

from lib import io_utils  # noqa: E402

import pandas as pd  # noqa: E402


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    scripts = ROOT / "scripts"
    io_utils.ensure_output_dirs()

    s00 = _load(scripts / "00_validate_inputs.py", "s00")
    s00.main()

    # 02 - R RMA/limma. Run if Rscript available; otherwise the cached, already
    # RMA/limma-processed contrasts in data/geo_cache/ are used (script 03 reads
    # whatever contrasts exist; nothing is fabricated).
    rscript = shutil.which("Rscript")
    if rscript:
        try:
            subprocess.run([rscript, str(scripts / "02_process_geo_affy.R"), str(ROOT)],
                           check=False, timeout=1800)
        except Exception as exc:  # pragma: no cover
            print(f"[02] Rscript invocation failed ({exc}); using cached RMA/limma contrasts.")
    else:
        print("[02] Rscript not found; using cached RMA/limma contrasts in data/geo_cache/.")

    _load(scripts / "01_load_primary_ranker_outputs.py", "s01")
    _load(scripts / "03_geo_gene_set_scoring.py", "s03")
    _load(scripts / "04_build_experimental_priority_features.py", "s04")
    s05 = _load(scripts / "05_experimental_priority_model.py", "s05")
    s06 = _load(scripts / "06_sensitivity_analysis.py", "s06")
    s07 = _load(scripts / "07_make_publication_figures.py", "s07")
    s08 = _load(scripts / "08_write_methods_and_audit_report.py", "s08")

    result = s05.run()
    s06.run()
    s07.run()
    report = s08.run()

    p = io_utils.paths()
    pub = pd.read_csv(p["tables"] / "experimental_priority_ranking_publication.csv")
    top10_overall = pub.sort_values("experimental_priority_rank_overall").head(10)
    top10_prob = (pub[pub["is_probiotic_deployable"]]
                  .sort_values("experimental_priority_rank_among_probiotics").head(10))

    def _fmt(df, rankcol):
        lines = []
        for _, r in df.iterrows():
            lines.append(f"  {int(r[rankcol]):>3}. {r['model_id']}  "
                         f"(score={r['experimental_priority_score']:.4f})")
        return "\n".join(lines)

    print("\n" + "=" * 78)
    print("SECONDARY EXPERIMENTAL-PRIORITY MODEL - FINAL SUMMARY")
    print("=" * 78)
    print(f"Final ranking CSV : {p['tables'] / 'experimental_priority_ranking_publication.csv'}")
    print(f"LP rank summary   : {p['tables'] / 'lp_rank_summary_publication.csv'}")
    print(f"Validation report : {p['audit'] / 'validation_report.json'}")
    print("\nTop 10 overall experimental-priority strains:")
    print(_fmt(top10_overall, "experimental_priority_rank_overall"))
    print("\nTop 10 probiotic-deployable experimental-priority strains:")
    print(_fmt(top10_prob, "experimental_priority_rank_among_probiotics"))
    print("\nLP rank before vs after secondary experimental-priority modeling:")
    print(f"  Overall            : {report['baseline_lp_rank_overall']}  ->  {report['final_lp_rank_overall']}")
    print(f"  Among probiotics   : {report['baseline_lp_rank_among_probiotics']}  ->  {report['final_lp_rank_among_probiotics']}")
    print("\nConfirmation: wet-lab behavioral/qPCR/molecular/glial outcomes were NOT "
          "used as model inputs (wetlab_outcomes_used_as_model_inputs = "
          f"{report['wetlab_outcomes_used_as_model_inputs']}).")
    print("=" * 78)


if __name__ == "__main__":
    main()

