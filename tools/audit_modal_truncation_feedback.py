#!/usr/bin/env python3
"""Compare Stage 21 scale-1 modal truncation runs by near-degenerate frequency family.

Uses only Python's standard library. Run from the project root:
  python tools/audit_modal_truncation_feedback.py
"""
from __future__ import annotations
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "research/scale_audio_audit/stage21"
OUT = ROOT / "research/scale_audio_audit/stage22"
RUNS = {
    24: BASE / "modal_count_screening/modes/s1_mesh51_m24_modes.csv",
    48: BASE / "modal_count_screening/modes/s1_mesh51_m48_modes.csv",
    96: BASE / "modal_count_screening/modes/s1_mesh51_m96_modes.csv",
    200: BASE / "modes/s1_mesh51_smoke_modes.csv",
}
META = {
    24: BASE / "modal_count_screening/metadata/s1_mesh51_m24_metadata.txt",
    48: BASE / "modal_count_screening/metadata/s1_mesh51_m48_metadata.txt",
    96: BASE / "modal_count_screening/metadata/s1_mesh51_m96_metadata.txt",
    200: BASE / "metadata/s1_mesh51_smoke_metadata.txt",
}
REFERENCE_CAP = 200


def read_rows(path: Path) -> list[dict[str, float]]:
    with path.open(newline="", encoding="utf-8") as f:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]


def metadata_number(path: Path, label: str) -> float:
    text = path.read_text(encoding="utf-8")
    match = re.search(rf"^{re.escape(label)}:\s*([-+0-9.eE]+)\s*$", text, re.M)
    if not match:
        raise ValueError(f"Missing '{label}' in {path}")
    return float(match.group(1))


def families(rows: list[dict[str, float]]) -> list[dict[str, float]]:
    """Group only numerically coincident frequencies; this is not general mode tracking."""
    groups: list[list[dict[str, float]]] = []
    for row in rows:
        f = row["frequency_hz"]
        if groups and abs(f - groups[-1][0]["frequency_hz"]) <= 1e-7:
            groups[-1].append(row)
        else:
            groups.append([row])
    return [{
        "frequency_hz": sum(r["frequency_hz"] for r in g) / len(g),
        "mode_count": float(len(g)),
        "energy_j": sum(r["modal_energy_at_separation_j"] for r in g),
    } for g in groups]


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    data = {cap: read_rows(path) for cap, path in RUNS.items()}
    ref = data[REFERENCE_CAP]
    ref_families = families(ref)
    ref_energy = sum(r["modal_energy_at_separation_j"] for r in ref)
    summaries = []
    family_rows = []

    for cap in sorted(data):
        rows = data[cap]
        energy = sum(r["modal_energy_at_separation_j"] for r in rows)
        initial = metadata_number(META[cap], "Initial clapper energy J")
        common_ref = sum(r["modal_energy_at_separation_j"] for r in ref[:len(rows)])
        common_run = energy
        tail = ref[len(rows):]
        tail_energy = sum(r["modal_energy_at_separation_j"] for r in tail)
        summaries.append({
            "requested_cap": cap,
            "modes_used": len(rows),
            "max_frequency_hz": max(r["frequency_hz"] for r in rows),
            "bell_modal_energy_j": energy,
            "transfer_fraction": energy / initial,
            "shared_prefix_reference_energy_j": common_ref,
            "truncated_run_energy_j": common_run,
            "shared_prefix_energy_delta_j": common_run - common_ref,
            "reference_omitted_tail_energy_j": tail_energy,
            "reference_omitted_tail_fraction": tail_energy / ref_energy,
            "initial_energy_j": initial,
            "contact_duration_s": metadata_number(META[cap], "Contact duration s"),
            "peak_contact_force_n": metadata_number(META[cap], "Peak contact force N"),
            "energy_drift": metadata_number(META[cap], "Conservative energy relative drift"),
        })
        cap_families = families(rows)
        cap_map = {round(x["frequency_hz"], 5): x for x in cap_families}
        for rf in ref_families:
            key = round(rf["frequency_hz"], 5)
            cf = cap_map.get(key)
            if cf is None:
                continue
            delta = cf["energy_j"] - rf["energy_j"]
            family_rows.append({
                "requested_cap": cap,
                "family_frequency_hz": rf["frequency_hz"],
                "reference_mode_count": int(rf["mode_count"]),
                "run_mode_count": int(cf["mode_count"]),
                "reference_family_energy_j": rf["energy_j"],
                "run_family_energy_j": cf["energy_j"],
                "family_energy_delta_j": delta,
                "family_energy_relative_delta": delta / rf["energy_j"] if rf["energy_j"] else "",
            })

    write_csv(OUT / "stage22_modal_truncation_summary.csv", summaries, list(summaries[0]))
    write_csv(OUT / "stage22_modal_family_energy_comparison.csv", family_rows, list(family_rows[0]))
    print(f"Wrote {len(summaries)} cap summaries and {len(family_rows)} family comparisons to {OUT}")
    for row in summaries:
        print(row)


if __name__ == "__main__":
    main()
