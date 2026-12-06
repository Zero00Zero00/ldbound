import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import argparse, gzip, json, math, subprocess, sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from scipy.stats import norm
parser=argparse.ArgumentParser(description="Check archive provenance and allele harmonization for MDD.")
parser.add_argument("frozen_runner_directory",type=Path)
parser.add_argument("--preparation-module-directory",type=Path)
args=parser.parse_args()
root=args.frozen_runner_directory.resolve()
sys.path.insert(0,str(args.preparation_module_directory or root))
import major2_real_gwas_prepare as prepare
loci=json.loads((root/"major2_mdd_loci.json").read_text())
targets=defaultdict(set)
for loc in loci:
    targets[loc["chrom"]].update(loc["rsids"])
    targets[loc["chrom"]].add(loc["lead_rsid"])
chain=prepare.load_chain_for_chroms(prepare.chain_path, targets)
source=defaultdict(list)
with gzip.open(prepare.mdd_path,"rt") as f:
    header=f.readline().split()
    fields={name:header.index(name) for name in ["CHR","SNP","BP","A1","A2","Neff_half","Nca","Nco","FRQ_A_294322","FRQ_U_741438","OR","SE","P"]}
    for line in f:
        ss=line.split()
        chrom=ss[fields["CHR"]]
        if not chrom.isdigit() or int(chrom) not in targets or ss[fields["SNP"]] not in targets[int(chrom)]:
            continue
        row={name:ss[i] for name,i in fields.items()}
        bp=int(row["BP"]);chrom=int(chrom)
        p38=prepare.liftover_pos(chain,chrom,bp)
        if p38 is not None: source[chrom,row["SNP"]].append(dict(row,pos38=p38))

def variant_match(row,ref,alt):
    a1,a2=row["A1"].upper(),row["A2"].upper()
    if (a1,a2) in prepare.ambig or len(a1)!=1 or len(a2)!=1: return None
    if (a1,a2) in ((alt,ref),(prepare.comp[alt],prepare.comp[ref])): sign=1
    elif (a1,a2) in ((ref,alt),(prepare.comp[ref],prepare.comp[alt])): sign=-1
    else: return None
    case,control=float(row["Nca"]),float(row["Nco"])
    eaf=(case*float(row["FRQ_A_294322"])+control*float(row["FRQ_U_741438"]))/(case+control)
    z=math.log(float(row["OR"]))/float(row["SE"])
    return sign*z,eaf if sign==1 else 1-eaf

def inspect(pair):
    i,loc=pair; chrom,K=loc["chrom"],loc["K"]
    vcf=prepare.refs/f"ALL.chr{chrom}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
    samples=subprocess.check_output([prepare.bcf,"query","-l",str(vcf)],text=True).splitlines()
    eur=[s for s in samples if s in prepare.pop and prepare.pop[s][1]=="EUR"]
    nonfin=[j for j,s in enumerate(eur) if prepare.pop[s][0]!="FIN"]
    poss={pos["pos38"] for rs in loc["rsids"] for pos in source[chrom,rs]}
    bed=Path(f"mdd_targets_{i+1}.tsv")
    bed.write_text("".join(f"{chrom}\t{pos}\t{pos}\n" for pos in sorted(poss)))
    p=subprocess.Popen([prepare.bcf,"view","-R",str(bed),"-s",",".join(eur),"-m2","-M2","-v","snps","-Ou",str(vcf)],stdout=subprocess.PIPE)
    q=subprocess.Popen([prepare.bcf,"query","-f","%POS\t%REF\t%ALT[\t%GT]\n"],stdin=p.stdout,stdout=subprocess.PIPE,text=True)
    p.stdout.close()
    variants=defaultdict(list)
    for line in q.stdout:
        bp,ref,alt,*gt=line.strip().split("\t")
        if len(gt)==len(eur) and all(x in prepare.gtmap for x in gt):
            variants[int(bp)].append((ref,alt,[prepare.gtmap[x] for x in gt]))
    assert q.wait()==p.wait()==0
    markers=[]; geno=[]; eff=[]; ns=[]
    for j,rs in enumerate(loc["rsids"]):
        options=[]
        for row in source[chrom,rs]:
            for ref,alt,gt in variants[row["pos38"]]:
                score=variant_match(row,ref,alt)
                if score is None: continue
                if abs(score[0]-loc["z"][j])<1e-11 and abs(score[1]-loc["eaf"][j])<1e-11:
                    options.append((row,ref,alt,gt))
        assert len(options)==1,(loc["locus_id"],j,rs,len(options))
        row,ref,alt,gt=options[0]
        markers.append(dict(locus=loc["locus_id"],index=j,rsid=rs,pos37=int(row["BP"]),pos38=row["pos38"],REF=ref,ALT=alt))
        geno.append(gt)
        eff.append(2*float(row["Neff_half"]))
        ns.append(float(row["Nca"])+float(row["Nco"]))
    assert len(eur)==loc["n_reference"] and round(float(np.median(eff)))==loc["n_z"]
    assert [m["pos38"] for m in markers]==sorted({m["pos38"] for m in markers})
    G=np.asarray(geno,dtype=float).T
    R=prepare.old.corr_mat(G)
    err=float(np.max(np.abs(R-np.asarray(loc["raw"]).reshape(K,K))))
    assert err<4e-8,(loc["locus_id"],err)
    lraw=source[chrom,loc["lead_rsid"]]
    assert len(lraw)==1,(loc["locus_id"],lraw)
    lead=markers[loc["lead_idx"]]
    audit=dict(locus=loc["locus_id"],archive_order=i+1,source_window_lead=loc["lead_rsid"],
            source_window_lead37=int(lraw[0]["BP"]),source_window_lead38=lraw[0]["pos38"],
            source_window_lead_P=float(lraw[0]["P"]),actual_window_best=lead["rsid"],
            actual_window_best38=lead["pos38"],bounds38=[markers[0]["pos38"],markers[-1]["pos38"]],
            source_window_lead_in_candidates=loc["lead_rsid"] in loc["rsids"],K=K,n_eur=len(eur),n_nonFIN=len(nonfin),
            n_eff_min=min(eff),n_eff_median=float(np.median(eff)),n_eff_max=max(eff),n_in_fit=loc["n_z"],
            n_meta_min=min(ns),n_meta_max=max(ns),max_archive_ld_difference=err)
    extra=None
    if i<3:
        Gsub=G[nonfin]
        if (Gsub.std(axis=0)>0).all():
            raw=prepare.old.corr_mat(Gsub)
            shrink,lw=prepare.shrink_lw(Gsub)
            proj,conv,it,err,ev,gamma=prepare.project_practical(raw,np.asarray(loc["eaf"]))
            extra=dict(loc, n_reference=len(nonfin), seed_index=i+1, ref_pop="EUR_nonFIN",lw_shrink=lw,
                raw=raw.ravel().tolist(),shrink=shrink.ravel().tolist(),proj=proj.ravel().tolist(),
                proj_mode="practical_1e4" if conv else "practical_cap500",n_iter=it,box_err=err,min_eig=ev)
    print(loc["locus_id"],K,round(audit["max_archive_ld_difference"],10),"extra",extra is not None,flush=True)
    return audit,markers,extra

with ThreadPoolExecutor(max_workers=6) as pool:
    records=list(pool.map(inspect,enumerate(loci)))
Path("mdd_input_audit.json").write_text(json.dumps([a for a,_,_ in records],indent=2))
Path("mdd_variant_map.json").write_text(json.dumps({a["locus"]:m for a,m,_ in records}))
Path("mdd_nonfin_inputs.json").write_text(json.dumps([e for _,_,e in records if e is not None]))

