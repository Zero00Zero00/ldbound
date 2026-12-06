"""Independently check the common attainable 139/232 operating point."""
import ast
import csv
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parent
A=ROOT/"frozen/audit_20261201"
V=ROOT/"frozen/v20_hardcore_validation_20261202"
targets=[A/"holdout"/x for x in ("loci.json","analysis_loci.txt","fit_by_locus.json")]
manifest=json.loads((A/"archive_manifest.json").read_text())
for f in targets:
    record=manifest[str(f.relative_to(A))]
    expected=record["sha256"] if isinstance(record,dict) else record
    assert hashlib.sha256(f.read_bytes()).hexdigest()==expected,f
source=ast.parse((V/"major3_score.py").read_text())
definition=next(x for x in source.body if isinstance(x,ast.FunctionDef) and x.name=="curve")
ns={}
exec(compile(ast.Module(body=[definition],type_ignores=[]),"<archived curve>","exec"),ns)
curve=ns["curve"]
kept=set(targets[1].read_text().split())
loci={x["locus_id"]:x for x in json.loads(targets[0].read_text()) if x["locus_id"] in kept}
fits=json.loads(targets[2].read_text())+json.loads((V/"major3A_holdout_srss.json").read_text())
rows=[]
for a in ("raw","shrink","s_rss","projection","s_rss_proj","robust","robust_projection"):
    subset=[r for r in fits if r["arm"]==a]
    assert len(subset)==len(loci)==116
    assert {x["locus_id"] for x in subset}==kept
    assert all(x["block"]==loci[x["locus_id"]]["block"] and x["truth"]==loci[x["locus_id"]]["causal0"] for x in subset)
    assert len({r["block"] for r in subset})==58
    truth=sum(len(r["truth"]) for r in subset)
    assert truth==232
    grid,(u,cs,fp)=curve(subset)
    assert 139 in grid
    n,j,s=grid[139]
    rows.append(dict(arm=a,matched_true=139,total_true=truth,matched_false_cs=n,matched_total_cs=j,
                     matched_score=s,all_U=u,all_CS=cs,all_FP=fp,fallbacks=sum(r["SER_fallback"] for r in subset)))
path=ROOT/"results"
path.mkdir(exist_ok=True)
with (path/"U0_holdout_139.tsv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print("All seven arms attain 139 exactly. Frozen audit inputs and causal identities verified.")
