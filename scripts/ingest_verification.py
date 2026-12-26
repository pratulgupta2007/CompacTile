#!/usr/bin/env python3
"""Parse archived verification logs in results/ into master_results.json["verification"].

Inputs (all optional; missing ones are skipped):
  results/test_suite.log          stdout of test_compactile built with GCC trap-mode UBSan
  results/test_scale_locality.log stdout of `test_scale locality <trials> <seed>`
  results/test_scale_roundtrip.log stdout of `test_scale roundtrip ...`
"""
import json, re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MR = ROOT / "results" / "master_results.json"
D = json.loads(MR.read_text())
V = D.setdefault("verification", {})

def kv(line):
    return {k: (float(v) if "." in v else int(v)) for k, v in re.findall(r"(\w+)=([\d.]+)", line)}

p = ROOT / "results" / "test_suite.log"
if p.exists():
    t = p.read_text()
    s = {"log": "results/test_suite.log", "all_passed": "ALL_COMPACTILE_TESTS_PASSED" in t}
    for tag in ("TEST1_SAT_INS", "TEST1_PASS", "TEST2_CHECKSUM_GZIP_PASS", "TEST2A_BADM_PASS", "TEST2B_BADCSG_PASS", "TEST3_ORACLE_DET_PASS", "TEST4_THM1_PASS"):
        m = re.search(rf"^{tag}\b(.*)$", t, re.M)
        if m:
            s[tag] = kv(m.group(1))
            m_flips = re.search(r"flips_rejected=(\S+)", m.group(1))
            if m_flips:
                s[tag]["flips_rejected"] = m_flips.group(1)
    s["TEST4_CASES"] = [dict(name=m.group(1), **kv(m.group(2))) for m in re.finditer(r"^TEST4_CASE (\S+)(.*)$", t, re.M)]
    hdr = re.search(r"^# compile: (.*)$", t, re.M)
    if hdr:
        s["compile"] = hdr.group(1)
    V["suite"] = s

p = ROOT / "results" / "test_scale_locality.log"
if p.exists():
    rows = [json.loads(l) for l in p.read_text().splitlines() if l.startswith("{")]
    V["locality"] = {"log": "results/test_scale_locality.log",
                     "cases": [r for r in rows if "case" in r],
                     "result": next((r["LOCALITY_RESULT"] for r in rows if "LOCALITY_RESULT" in r), None)}

p = ROOT / "results" / "test_scale_roundtrip.log"
if p.exists():
    rows = [json.loads(l) for l in p.read_text().splitlines() if l.startswith("{") and "ROUNDTRIP" in l]
    if rows:
        V["roundtrip"] = dict(rows[-1], log="results/test_scale_roundtrip.log")

MR.write_text(json.dumps(D, indent=2) + "\n")
print(json.dumps(V, indent=1)[:3000])
