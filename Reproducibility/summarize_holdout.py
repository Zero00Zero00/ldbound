"""Re-score archived official credible-set returns without fitting new models."""
from collections import defaultdict
import csv
import json
from pathlib import Path
from statistics import mean, median

import numpy as np

SOURCE = Path(__file__).resolve().parents[1] / "Source_Data"
ARMS = ("raw","shrink","s_rss","projection","s_rss_proj","robust","robust_projection")
TARGET = 139

def write(name, fields, rows):
    with (SOURCE / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)

def score(fits, retain_candidates=False):
    ordered = []
    for i, fit in enumerate(fits):
        truth = set(fit["truth"])
        for cs in fit["sets"]:
            members = set(cs["members"])
            ordered.append((-cs["score"],fit["locus_id"],cs["i"],i,members,members & truth))
    ordered.sort(key=lambda s:s[:4])
    first = {0:(0,0,0,0.,0)}
    paths = [(0,0,0)]
    u, candidates, sizes, fp = set(),set(),[],0
    for j, (_,locus,_,i,members,hits) in enumerate(ordered,1):
        u.update((i,k) for k in hits)
        fp += not hits
        if retain_candidates:
            candidates.update((locus,k) for k in members)
            sizes.append(len(members))
            size_metrics = (len(candidates),round(mean(sizes),3),median(sizes))
        else:
            size_metrics = (0,0.,0)
        first.setdefault(len(u),(fp,j,*size_metrics))
        paths.append((j,len(u),fp))
    return first, paths

def main():
    fits = json.loads((SOURCE/"Holdout_scored_fit_records.json").read_text(encoding="utf-8"))
    assert len(fits)==812
    pools={arm:[r for r in fits if r["arm"]==arm] for arm in ARMS}
    truth = {r["locus_id"]:r["truth"] for r in pools["raw"]}
    assert len(truth)==116 and all(len(t)==2 for t in truth.values())
    assert all({r["locus_id"]:r["truth"] for r in rr}==truth and len(rr)==116 for rr in pools.values())
    history = {arm:score(rows,True) for arm,rows in pools.items()}
    with (SOURCE/"U0_holdout_139.tsv").open(encoding="utf-8",newline="") as f:
        archived={r["arm"]:r for r in csv.DictReader(f,delimiter="\t")}
    for arm,(first,paths) in history.items():
        j,u,fp = paths[-1]
        obs = archived[arm]
        assert (u,j,fp,*first[TARGET][:2])==tuple(int(obs[k]) for k in
            ("all_U","all_CS","all_FP","matched_false_cs","matched_total_cs"))
        assert sum(r["SER_fallback"] for r in pools[arm])==int(obs["fallbacks"])
    write("Holdout_ranked_paths_all_arms.tsv","arm prefix recovered false_sets",
          [(arm,*r) for arm,(_,rows) in history.items() for r in rows])
    shared = set.intersection(*(set(first) for first,_ in history.values()))
    assert TARGET in shared
    near = [max(t for t in shared if t<=130),TARGET,min(t for t in shared if t>=150)]
    write("Holdout_matched_candidates_all_arms.tsv",
          "arm recovered false_sets total_sets distinct_locus_candidates mean_members median_members",
          [(arm,t,*first[t]) for t in near for arm,(first,_) in history.items()])

    clusters=defaultdict(lambda:defaultdict(list))
    for x in fits:
        clusters[x["block"]][x["arm"]].append(x)
    blocks=sorted(clusters)
    assert len(blocks)==58 and all(len(clusters[b][a])==2 for b in blocks for a in ARMS)
    rng=np.random.default_rng(2026120117)
    comparisons = [("projection","s_rss"),("projection","shrink"),
                   ("s_rss_proj","s_rss"),("robust_projection","robust")]
    samples = {k:[] for k in comparisons}
    for _ in range(2000):
        draws=rng.choice(blocks,size=len(blocks),replace=True)
        results={}
        for arm in ARMS:
            first,_=score([r for b in draws for r in clusters[b][arm]])
            keys=sorted(first)
            results[arm]=np.interp(TARGET,keys,[first[i][0] for i in keys]) if keys[-1]>=TARGET else np.nan
        for a,b in comparisons:
            samples[(a,b)].append(results[a]-results[b])
    contrasts=[]
    for (a,b),v in samples.items():
        valid=[t for t in v if np.isfinite(t)]
        lo,hi=np.percentile(valid,[2.5,97.5])
        contrasts.append((a,b,TARGET,history[a][0][TARGET][0]-history[b][0][TARGET][0],lo,hi,len(valid)))
    write("Holdout_paired_intervals_verified.tsv","added comparator recovered delta_FP lo hi usable_bootstrap",contrasts)
    print(f"Seven arms; 58 blocks; 232 signals. Exact comparison points: {near}.")
    for vals in contrasts:
        print(vals)

if __name__ == "__main__":
    main()

