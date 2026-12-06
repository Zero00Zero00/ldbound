import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import argparse, csv, json, statistics
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr

parser=argparse.ArgumentParser(description="Score the archived U3 comparisons.")
parser.add_argument("frozen_runner_directory",type=Path)
root=parser.parse_args().frozen_runner_directory
out=Path("results")
out.mkdir(exist_ok=True)
def read(path): return json.loads(Path(path).read_text())
def write(name,rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with (out/(name+".tsv")).open("w") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
def norm(x): return x if isinstance(x,list) else [] if x is None else [x]
def make_sets(row):
    return [set(s["members"]) for s in row["sets"]]
def align(a,b):
    if not a or not b: return []
    j=np.asarray([[len(x&y)/len(x|y) for y in b] for x in a])
    c,r=linear_sum_assignment(np.where(j>=.5,10+j,0),maximize=True)
    return [(i,k,float(j[i,k])) for i,k in zip(c,r) if j[i,k]>=.5]
def verify(new,old):
    errors=Counter(); max_score_diff=0.; max_s_diff=0.; n_scores=0
    for key,r in old.items():
        a=new[key]
        if a["converged"]!=r["converged"]: errors["convergence"]+=1
        if a["SER_fallback"]!=r["SER_fallback"]: errors["fallback"]+=1
        if a["n_cs"]!=r["n_cs"] or make_sets(a)!=make_sets(r): errors["members"]+=1
        if a["s_hat"] is not None and r["s_hat"] is not None:
            max_s_diff=max(max_s_diff,abs(a["s_hat"]-r["s_hat"]))
        elif a["s_hat"]!=r["s_hat"]: errors["missing_s"]+=1
        if make_sets(a)==make_sets(r):
            for x,y in zip(a["sets"],r["sets"]):
                max_score_diff=max(max_score_diff,abs(x["score"]-y["score"]));n_scores+=1
    assert not errors,errors
    assert max_score_diff<1e-8 and max_s_diff<1e-8
    return dict(fits=len(old),CS_scores=n_scores,max_score_difference=max_score_diff,max_s_difference=max_s_diff)
def freq_gap(vals, f, lead):
    p=np.outer(f,f)
    den=np.sqrt(np.outer(f*(1-f),f*(1-f)))
    hi=(np.minimum.outer(f,f)-p)/den
    lo=(np.maximum(0,np.add.outer(f,f)-1)-p)/den
    matrix=np.asarray(vals).reshape(lo.shape)
    e=np.maximum(0,np.maximum(lo-matrix,matrix-hi))
    return float(np.sqrt(np.square(np.delete(e[lead],lead)).mean())),float(np.max(e))

decisions=[]; pairing=[]; piprows=[]; armrows=[]; reference=[]; aggregates={}; archive={}
lookup={}
for cohort in ("MDD","OneK1K"):
    this_mdd=cohort=="MDD"
    prefix="major2_mdd" if this_mdd else "onek1k"
    data=read(root/(prefix+"_loci.json"))
    new={(x["locus_id"],x["arm"]):x for x in read("replay_"+cohort+".json")}
    old={(x["locus_id"],x["arm"]):x for x in read(root/(prefix+"_fits.json"))}
    assert set(new)==set(old)
    archive[cohort]=verify(new,old)
    mdd_map=read("mdd_variant_map.json") if this_mdd else None
    one_map=read("onek1k_variant_map.json") if not this_mdd and Path("onek1k_variant_map.json").exists() else None
    groups=defaultdict(list)
    for order,loc in enumerate(data,1):
        lid=loc["locus_id"]; K=loc["K"]
        panel="EUR" if this_mdd else loc["ref_pop"]
        group=loc.get("gene",lid)
        groups[group].append(loc)
        rank=list(groups.keys()).index(group)+1
        lead=int(np.argmax(np.abs(loc["z"])))
        if "lead_idx" in loc: assert lead==loc["lead_idx"]
        if this_mdd:
            labels=[r["rsid"]+"|"+str(loc["chrom"])+":"+str(r["pos38"])+":"+r["REF"]+":"+r["ALT"] for r in mdd_map[lid]]
        elif one_map:
            labels=[(r.get("rsid") or ".")+"|1:"+str(r["pos37"])+":"+r["A1"]+":"+r["A2"] if r["pos37"] is not None else "index_"+str(i)
                for i,r in enumerate(one_map[group])]
        else:
            labels=["index_"+str(i) for i in range(K)]
        def label(i):
            return labels[i] if i is not None else ""
        lookup[lid]=(rank,labels,lead)
        loc_arms={arm:r for (l,arm),r in new.items() if l==lid}
        setup=dict(cohort=cohort,locus=group,panel=panel,rank=rank,preselected=rank<=3,K=K,marginal_index=lead,marginal_lead=label(lead))
        for name, fit in loc_arms.items():
            assert isinstance(fit["pip"],list)
            assert not fit["converged"] or len(fit["pip"])==K,(cohort,name,lid,len(fit["pip"]))
            d=fit["diagnosis"] if isinstance(fit["diagnosis"],dict) else {}
            armrows.append(dict(setup,arm=name,valid=fit["converged"],fallback=fit["SER_fallback"],n_CS=fit["n_cs"],
                                full_iter=fit["full_iter"],s_hat=fit["s_hat"],n_reference=loc["n_reference"],n_used=loc["n_z"],
                                n_warn=len(norm(fit["warnings"])),r_diagnostics=json.dumps(d,separators=(",",":"))))
        comparisons=[("raw","projection"),("robust","robust_projection"),("raw","shrink"),("raw","s_rss")]
        if this_mdd:
            comparisons.extend([("raw","robust"),("shrink","projection"),("s_rss","projection")])
        else:
            comparisons.extend([("oracle",x) for x in ("raw","projection","robust","robust_projection")])
        for a,b in comparisons:
            aa,bb=loc_arms[a],loc_arms[b]
            ca,cb=make_sets(aa),make_sets(bb)
            common=align(ca,cb)
            both=aa["converged"] and bb["converged"]
            def cslead(S,pip): return max(S,key=lambda j:(pip[j],-j))
            def lp(S,pip): return sorted((label(i) for i in S), key=str)
            al,bl=[cslead(x,aa["pip"]) for x in ca],[cslead(x,bb["pip"]) for x in cb]
            fixed=sum(ca[i]==cb[j] and al[i]==bl[j] for i,j,_ in common)
            comparisons_out=dict(setup,left=a,right=b,n_left=len(ca),n_right=len(cb),available=both,
                pairs=len(common) if both else None,exact_members=sum(ca[i]==cb[j] for i,j,_ in common) if both else None,
                same_CS_lead=sum(al[i]==bl[j] for i,j,_ in common) if both else None,
                retained_exact_same_lead=fixed if both else None,missing_left=len(ca)-len(common) if both else None,
                extra_right=len(cb)-len(common) if both else None,
                changed_or_unmatched=(len(ca)!=fixed or len(cb)!=fixed) if both else None,
                both_empty=(not ca and not cb) if both else None,
                marginal_in_left=any(lead in x for x in ca) if aa["converged"] else None,
                marginal_in_right=any(lead in x for x in cb) if bb["converged"] else None,
                mean_J=float(np.mean([x[2] for x in common])) if common else None,
                s_left=aa["s_hat"],s_right=bb["s_hat"],fallback_left=aa["SER_fallback"],fallback_right=bb["SER_fallback"])
            if both:
                diff=np.array(bb["pip"])-aa["pip"]
                idx=int(np.argmax(np.abs(diff)))
                comparisons_out.update(max_abs_PIP=float(np.abs(diff[idx])),
                    mean_abs_PIP=float(np.mean(np.abs(diff))),marginal_PIP_left=aa["pip"][lead],marginal_PIP_right=bb["pip"][lead],
                    max_diff_marker=label(idx),max_diff_marker_index=idx)
                if this_mdd:
                    for j in range(K):
                        piprows.append(dict(setup,left=a,right=b,marker=label(j),index=j,PIP_left=aa["pip"][j],PIP_right=bb["pip"][j],PIP_diff=float(diff[j])))
            decisions.append(comparisons_out)
            if not both or (not ca and not cb):
                pairing.append(dict(setup,left=a,right=b,status="both_empty" if both else "unavailable"))
                continue
            ixs={i for i,_,_ in common};jxs={j for _,j,_ in common}
            for i,j,z in common+[(i,None,None) for i in range(len(ca)) if i not in ixs]+[(None,j,None) for j in range(len(cb)) if j not in jxs]:
                pairing.append(dict(setup,left=a,right=b,status="exact" if z==1 else "overlap" if z is not None else "left_only" if j is None else "right_only",
                    Jaccard=z,cs_left=i,cs_right=j,size_left=len(ca[i]) if i is not None else None,
                    size_right=len(cb[j]) if j is not None else None,lead_left=label(al[i]) if i is not None else None,
                    lead_right=label(bl[j]) if j is not None else None,PIP_left=aa["pip"][al[i]] if i is not None else None,
                    PIP_right=bb["pip"][bl[j]] if j is not None else None,
                    members_left=";".join(lp(ca[i],aa["pip"])) if i is not None else None,
                    members_right=";".join(lp(cb[j],bb["pip"])) if j is not None else None))
        if not this_mdd and rank<=3:
            f=np.asarray(loc["eaf"])
            fa,fa_all=freq_gap(loc["raw"],f,lead); fp,fp_all=freq_gap(loc["proj"],f,lead)
            reference.append(dict(setup,name=panel,eligible=(panel=="EUR"),n=loc["n_reference"],raw_rms=fa,prj_rms=fp,raw_max=fa_all,prj_max=fp_all,
                raw_s=loc_arms["raw"]["s_hat"],prj_s=loc_arms["projection"]["s_hat"],
                aux_distance_raw=loc["frob_raw"],aux_distance_prj=loc["frob_proj"],
                status="sole ancestry-eligible panel in this comparison" if panel=="EUR" else "ancestry stress comparison"))
    if not this_mdd:
        for g,loci in groups.items():
            assert len(loci)==3 and all(loci[0]["z"]==l["z"] and loci[0]["eaf"]==l["eaf"] and loci[0]["target"]==l["target"] for l in loci)
    if this_mdd:
        ex={(a["locus_id"],a["arm"]):a for a in read("replay_MDD_nonFIN.json")}
        exdata={loc["locus_id"]:loc for loc in read("mdd_nonfin_inputs.json")}
        for loc in data[:3]:
            lid=loc["locus_id"];rank,labels,lead=lookup[lid]; f=np.array(loc["eaf"])
            refs=[]
            for name,target,results in [("EUR",loc,new),("EUR_nonFIN",exdata.get(lid),ex)]:
                if not target:
                    reference.append(dict(cohort=cohort,locus=lid,panel=name,eligible=False,status="monomorphic or unavailable"))
                    continue
                raw, max_r=freq_gap(target["raw"],f,lead);prj,max_p=freq_gap(target["proj"],f,lead)
                rr=results[lid,"raw"];rp=results[lid,"projection"];rb=results[lid,"robust"];rs=results[lid,"robust_projection"]
                refs.append(dict(cohort=cohort,locus=lid,panel=name,rank=rank,eligible=True,n=target["n_reference"],raw_rms=raw,prj_rms=prj,
                    raw_max=max_r,prj_max=max_p,raw_s=rr["s_hat"],prj_s=rp["s_hat"],rRSS_n=rb["n_cs"],rRSS_projected_n=rs["n_cs"],
                    rRSS_lead_member=any(lead in x for x in make_sets(rb)),rRSS_projected_lead_member=any(lead in x for x in make_sets(rs)),
                    rRSS_CSets=" || ".join(";".join(labels[x] for x in sorted(m)) for m in make_sets(rb)),
                    projected_rRSS_CSets=" || ".join(";".join(labels[x] for x in sorted(m)) for m in make_sets(rs))))
            def close_min(rows, key):
                best=min(x[key] for x in rows)
                return [x for x in rows if x[key]<=best+1e-6]
            baseline=max(close_min(refs,"raw_s"),key=lambda x:x["n"])["panel"]
            compatible=max(close_min(close_min(refs,"raw_rms"),"raw_s"),key=lambda x:x["n"])["panel"]
            for record in refs:
                record.update(baseline_choice=baseline,frequency_choice=compatible,preferred_changes=(baseline!=compatible),
                    status="no matched target to adjudicate")
                reference.append(record)

# Aggregate over frozen loci, retaining all denominators.
for cohort in ("MDD","OneK1K"):
    ar=[x for x in armrows if x["cohort"]==cohort]
    for panel in sorted({x["panel"] for x in ar}):
        for left,right in sorted({(x["left"],x["right"]) for x in decisions if x["cohort"]==cohort and x["panel"]==panel}):
            all_rows=[x for x in decisions if x["cohort"]==cohort and x["panel"]==panel and (x["left"],x["right"])==(left,right)]
            good=[x for x in all_rows if x["available"]]
            count=lambda key:sum(x[key] for x in good)
            key=f"{cohort}_{panel}_{left}_{right}"
            aggregates[key]=dict(n=len(all_rows),available=len(good),
                left_CS=count("n_left"),right_CS=count("n_right"),pairs=count("pairs"),exact=count("exact_members"),same_lead=count("same_CS_lead"),
                retained=count("retained_exact_same_lead"),left_only=count("missing_left"),right_only=count("extra_right"),
                changed_loci=count("changed_or_unmatched"),empty_both=count("both_empty"),
                marginal_kept_left=count("marginal_in_left"),marginal_kept_right=count("marginal_in_right"),
                marginal_lost=sum(x["marginal_in_left"] and not x["marginal_in_right"] for x in good),
                marginal_gained=sum(x["marginal_in_right"] and not x["marginal_in_left"] for x in good),
                median_max_PIP_diff=statistics.median([x["max_abs_PIP"] for x in good]),max_PIP_diff=max(x["max_abs_PIP"] for x in good))
        for arm in sorted({r["arm"] for r in ar if r["panel"]==panel}):
            rr=[r for r in ar if r["panel"]==panel and r["arm"]==arm]
            aggregates[f"{cohort}_{panel}:{arm}"]=dict(n=len(rr),returned=sum(r["valid"] for r in rr),
                total_cs=sum(r["n_CS"] for r in rr),fallback=sum(r["fallback"] for r in rr),
                median_s=statistics.median(r["s_hat"] for r in rr if r["s_hat"] is not None))
mdd=[x for x in decisions if x["cohort"]=="MDD" and x["left"]=="raw" and x["right"]=="projection"]
mdd_loci=read(root/"major2_mdd_loci.json")
sdelta=[x["s_right"]-x["s_left"] for x in mdd]
aggregates["MDD_diagnostics"]=dict(n_s_decreased=sum(x<0 for x in sdelta),n_s_equal=sum(x==0 for x in sdelta),
    raw_to_prj_median_reduction_ratio=1-statistics.median(x["s_right"] for x in mdd)/statistics.median(x["s_left"] for x in mdd),
    n_LW_exact_zero=sum(x["arm"]=="shrink" and x["cohort"]=="MDD" and x["s_hat"]==0 for x in armrows),
    OOB_vs_s_reduction_spearman=float(spearmanr([x["n_oob"]/x["n_pairs"] for x in mdd_loci],[-x for x in sdelta]).statistic),
    OOB_fraction_range=[min(x["n_oob"]/x["n_pairs"] for x in mdd_loci),max(x["n_oob"]/x["n_pairs"] for x in mdd_loci)])
write("U3_CS_matching",pairing)
write("U3_locus_comparisons",decisions)
write("U3_pip_diagnostics",armrows)
write("U3_MDD_variant_PIP",piprows)
write("U3_reference_decisions",reference)
(out/"verification.json").write_text(json.dumps(archive,indent=2))
(out/"U3_aggregate.json").write_text(json.dumps(aggregates,indent=2))
print("Archived replay",archive,flush=True)
print("Scored",len(decisions),"pairs of fits,",len(pairing),"CS pair records",flush=True)

