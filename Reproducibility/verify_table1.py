"""Reconstruct Table 1 from archived credible sets, without refitting models.

Run python verify_table1.py from the extracted ldbound-review.zip directory.
Pass a path to the extracted directory to run from anywhere. No dependencies.
"""
import json
from pathlib import Path
import sys

ARMS = ("raw", "shrink", "s_rss", "projection", "s_rss_proj", "robust", "robust_projection")


def table_row(fits):
    assert len(fits) == len({f["locus_id"] for f in fits}) == 116
    assert len({f["block"] for f in fits}) == 58
    assert all(len(set(f["truth"])) == 2 for f in fits)
    assert all(f["converged"] or not f["sets"] for f in fits)
    ordered = sorted((-cs["score"], f["locus_id"], cs["i"], i, cs["members"])
                     for i, f in enumerate(fits) for cs in f["sets"])
    recovered, candidates = set(), set()
    false_sets = 0
    matched = None
    for n, (_, locus, _, i, members) in enumerate(ordered, 1):
        hits = set(fits[i]["truth"]).intersection(members)
        recovered.update((locus, k) for k in hits)
        candidates.update((locus, k) for k in members)
        false_sets += int(not hits)
        if matched is None and len(recovered) == 139:
            matched = [n, false_sets, len(candidates)]
    assert matched is not None
    return matched + [len(recovered), len(ordered), false_sets, len(candidates),
                      sum(not f["converged"] for f in fits),
                      sum(f["SER_fallback"] for f in fits)]


def main(root):
    records = json.loads((root / "Source_Data/Holdout_scored_fit_records.json").read_text(encoding="utf-8-sig"))
    assert len(records) == 812
    print("arm\tsets139\tfalse139\tcandidates139\trecovered\tsets\tfalse\tcandidates\tfailures\tSER")
    data = []
    for arm in ARMS:
        row = table_row([f for f in records if f["arm"] == arm])
        print(arm, *row, sep="\t")
        data.append(row)
    manuscript = root / "Manuscript.md"
    if manuscript.exists():
        block = manuscript.read_text(encoding="utf-8-sig").split("**Table 1.")[1].split("\n\nEach block")[0]
        expected = [[int(v.strip()) for v in line.strip("|").replace("/", "|").split("|")[1:]]
                    for line in block.splitlines() if line.startswith("| SuSiE-")]
        assert data == expected, "Table 1 differs from archived sets"
        print("All seven rows agree with Table 1.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O.")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd())
