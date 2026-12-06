"""Re-score the five locally available frozen hold-out fit arms."""
from pathlib import Path
from collections import defaultdict
from hashlib import sha256
import csv
import json
import statistics
import sys
import tarfile

def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
        w.writeheader()
        w.writerows(rows)

def score(archive, source):
    with tarfile.open(archive) as bundle:
        def read(name):
            return bundle.extractfile("audit_20261201/"+name).read()
        manifest=json.loads(read("archive_manifest.json"))
        fbytes=read("holdout/fit_by_locus.json")
        record=manifest["holdout/fit_by_locus.json"]
        assert sha256(fbytes).hexdigest()==(record["sha256"] if isinstance(record,dict) else record)
        loci={r["locus_id"]:r for r in json.loads(read("holdout/loci.json"))}
        cohort=set(read("holdout/analysis_loci.txt").decode().split())
    fits=defaultdict(list)
    for row in json.loads(fbytes):
        assert row["locus_id"] in cohort and row["truth"]==loci[row["locus_id"]]["causal0"]
        fits[row["arm"]].append(row)
    with (source/"U0_holdout_139.tsv").open(encoding="utf-8",newline="") as f:
        reference={r["arm"]:r for r in csv.DictReader(f,delimiter="\t")}
    curves=[]; resolution=[]
    for arm,rows in fits.items():
        assert len(rows)==116 and len({r["block"] for r in rows})==58
        ordered=[]
        for r in rows:
            for cs in r["sets"]:
                ordered.append((float(cs["score"]),r["locus_id"],cs["i"],set(cs["members"]),set(r["truth"])))
        ordered.sort(key=lambda row:(-row[0],row[1],row[2]))
        u=set(); members=set(); sizes=[]; fp=0; first={}
        curves.append(dict(arm=arm,prefix=0,recovered=0,false_sets=0))
        for j,(_,locus,_,items,truths) in enumerate(ordered,1):
            hit=items & truths
            fp+=int(not hit)
            u.update((locus,k) for k in hit)
            members.update((locus,k) for k in items)
            sizes.append(len(items))
            curves.append(dict(arm=arm,prefix=j,recovered=len(u),false_sets=fp))
            if len(u) not in first:
                first[len(u)]=(fp,j,len(members),statistics.mean(sizes),statistics.median(sizes))
        fp139,j,unique,size,median=first[139]
        r=reference[arm]
        assert (fp139,j,len(u),len(ordered),fp)==tuple(int(r[k]) for k in
                     ("matched_false_cs","matched_total_cs","all_U","all_CS","all_FP")),arm
        resolution.append(dict(arm=arm,recovered=139,false_sets=fp139,total_sets=j,
                               distinct_locus_candidates=unique,mean_members=round(size,3),median_members=median))
    write(source/"Holdout_ranked_paths_available_arms.tsv",curves)
    write(source/"Holdout_candidate_resolution_available_arms.tsv",resolution)
    for line in resolution:
        print(line)

if __name__=="__main__":
    score(Path(sys.argv[1]),Path(__file__).resolve().parents[1]/"Source_Data")
