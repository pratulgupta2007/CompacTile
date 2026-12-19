"""Optional editorial checks. Run separately from scientific verification."""
from pathlib import Path

if __name__ == "__main__":
    paper = Path(__file__).resolve().parents[1] / "paper/oup"
    ms_raw, sp_raw = [(paper / name).read_text(encoding="utf8")
                      for name in ("CompacTile.tex", "Supplement.tex")]
    forbidden = (
        "__", "Sequential-Branch-Study", "/mnt/c/", "TODO", "TBD", "Postman", "Claude Opus",
        "LOCATE_VERIFY=PASS", "ELEMENTWISE_VERIFY=PASS", "CDBG_CLADERUNS_VERIFY=PASS",
        "clade_production_postman.json", "post_chr21_ablations.json", "inline_flanks_w4",
        "ASCII FFI", "ASCII-FFI", "\u2014",
    )
    for label, txt in (("CompacTile.tex", ms_raw), ("Supplement.tex", sp_raw)):
        for bad in forbidden:
            assert bad not in txt, f"Forbidden/stale token {bad!r} in {label}"
        prose_em = [ln for ln in txt.splitlines() if "---" in ln and "&" not in ln]
        assert not prose_em, f"Em-dash (---) in {label} prose: {prose_em[0][:60]!r}"

    print("Editorial checks passed.")
