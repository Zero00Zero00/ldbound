import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import argparse, json, re
from collections import Counter
from pathlib import Path
import numpy as np

parser=argparse.ArgumentParser(description="Check the OneK1K research label and matrix audit.")
parser.add_argument("frozen_runner_directory",type=Path)
args=parser.parse_args()

def read(path): return json.loads(Path(path).read_text())
array=read("onek1k_internal_map_hpc_only.json")
annotation=read("geo_geno_family_internal_hpc_only.json")
rna=read("onek1k_geo_internal_hpc_only.json")
observed=set().union(*(set(x) for x in rna["assigned"].values()))
label_counts=Counter(values[0] for values in array["ids"].values())
i_to_label={values[0]:int(i) for i,values in array["ids"].items() if label_counts[values[0]]==1}
annotated_suffix={}
for row in annotation:
    if row["id"]:
        annotated_suffix.setdefault(row["title"].split()[-1],[]).append(row["id"])
out_inv={k:v[0] for k,v in annotated_suffix.items() if len(v)==1}
groups_by_label=[]
for keys in array["classes"]:
    label_types=Counter("regular_annotated" if array["ids"][str(key-1)][0] in out_inv else "title_only_or_not_mapped" for key in keys)
    groups_by_label.append(dict(label_types))
diagnostic=dict(annotated_with_unique_title_numeric_id=len(out_inv),
    title_suffix_exact_array_match=sum(key in i_to_label for key in out_inv),
    reported_array_id_collision=sum(n-1 for n in label_counts.values()),
    observed_RNA_with_unique_array_label=len({v for k,v in out_inv.items() if k in i_to_label}&observed),
    fingerprints_duplicate_groups_annotated_counts=groups_by_label,
    array_records_match_GEO_title_in_GSM_order=sum(array["ids"][str(i)][0]==r["title"].split()[-1] for i,r in enumerate(annotation)),
    high_concordance_pair_counts_by_threshold={str(th):sum(row[3]>=th for row in array["pairs"]) for th in (0.99,0.995,0.999,1.0)})
atlas=Path("atlas_donors_internal_hpc_only.json")
if atlas.exists():
    ids=set(read(atlas))
    diagnostic.update(atlas_labels_in_GEO_observed=len(ids&observed),
        atlas_labels_in_annotated_array=len(ids&{v for k,v in out_inv.items() if k in i_to_label}))
Path("onek1k_crosswalk_checks.json").write_text(json.dumps(diagnostic,indent=2))
print(diagnostic,flush=True)
source=args.frozen_runner_directory
maps=read("onek1k_variant_map.json")
loci=[r for r in read(source/"onek1k_loci.json") if r["ref_pop"]=="EUR"]
arr=np.load("onek1k_target_array_hpc_only.npz")
size=arr["genotype"].shape[0]
look={x:i for i,x in enumerate(arr["keys"])}
G=arr["genotype"]
# The raw-RNA subset is a demonstrative unmatched reference, even if the label alignment is complete.
subset=np.array(sorted(i_to_label[k] for k,v in out_inv.items() if k in i_to_label and v in observed),dtype=int)
remove={j-1 for a in array["classes"] for j in a[1:]}
dedup=np.array([j for j in range(size) if j not in remove],dtype=int)
results=[]
for r in loci:
    m=maps[r["gene"]]
    if any(x["pos37"] is None for x in m):
        results.append(dict(gene=r["gene"],status="ambiguous_archive_marker_id"))
        continue
    inputs=[]; historical_inputs=[]
    for x in m:
        candidates=[G[:,look[k]].copy() for k in (f"1:{x['pos37']}",x["rsid"]) if k in look]
        candidates=[t for t in candidates if np.isfinite(t).mean()>=0.9]
        if not candidates: break
        if len(candidates)>1 and any(not np.array_equal(candidates[0],t,equal_nan=True) for t in candidates[1:]): break
        g=candidates[0]
        p=float(np.nanmean(g)/2)
        historical=np.where(np.isfinite(g),g,np.nanmean(g))
        if abs((1-p)-x["eaf"])<abs(p-x["eaf"]):
            g=2-g; historical=2-historical
        inputs.append(g); historical_inputs.append(historical)
    if len(inputs)!=len(m):
        results.append(dict(gene=r["gene"],status="conflicting_or_missing_array_marker_key"))
        continue
    all_g=np.array(inputs).T
    target=np.asarray(r["target"]).reshape(len(m),len(m))
    def corr(gs):
        mean=np.nanmean(gs,axis=0)
        filled=np.where(np.isfinite(gs),gs,mean)
        return np.corrcoef(filled,rowvar=False)
    historical_g=np.array(historical_inputs).T
    centered=historical_g-historical_g.mean(axis=0,keepdims=True)
    sd=centered.std(axis=0,ddof=1)
    reproduced=(centered.T@centered)/((historical_g.shape[0]-1)*np.outer(sd,sd))
    np.fill_diagonal(reproduced,1)
    reproduced=np.clip(reproduced,-1,1)
    error=float(np.max(np.abs(reproduced-target)))
    if not np.isfinite(error) or error>1e-6:
        results.append(dict(gene=r["gene"],status="array_replay_differs",max_archive_LD_error=error))
        continue
    dedup_R=corr(all_g[dedup])
    rna_R=corr(all_g[subset])
    proj=np.asarray(r["proj"]).reshape(len(m),len(m))
    raw=np.asarray(r["raw"]).reshape(len(m),len(m))
    results.append(dict(gene=r["gene"],status="array_replayed",max_archive_LD_error=error,dedup_array_n=len(dedup),rna_labels_subset_n=len(subset),
            dedup_array_LD_frob_from_full=float(np.linalg.norm(dedup_R-target)),rna_subset_LD_frob_from_full=float(np.linalg.norm(rna_R-target)),
            n_eqtl_inputs=r["n_z"],raw_to_rna_subset=float(np.linalg.norm(raw-rna_R)),p_to_rna_subset=float(np.linalg.norm(proj-rna_R)),
            mean_abs_raw_RNA_subset_A2_EAF_difference_from_release=float(np.mean(np.abs(np.nanmean(all_g[subset],axis=0)/2-r["eaf"])))))
Path("onek1k_candidate_reference_sensitivity.json").write_text(json.dumps(results,indent=2))
print(Counter(r["status"] for r in results),flush=True)

