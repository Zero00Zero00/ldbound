import argparse, gzip, tarfile, csv, json, re, math, urllib.request
from pathlib import Path
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.special import ndtri
from scipy.stats import t

parser=argparse.ArgumentParser(description="Audit published OneK1K source inputs.")
parser.add_argument("onek1k_data_directory",type=Path)
parser.add_argument("frozen_runner_directory",type=Path)
args=parser.parse_args()
root=args.onek1k_data_directory
arc=args.frozen_runner_directory
loci=[l for l in json.loads((arc/"onek1k_loci.json").read_text()) if l["ref_pop"]=="EUR"]
genes={l["gene"] for l in loci}
mark=defaultdict(dict)
def summarize_summary():
    with gzip.open(root/"eqtl/eqtl_table.tsv.gz","rt") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            if row["CELL_ID"]!="bin" or row["CHR"]!="1":
                break
            if row["GENE"] not in genes or row["GENOTYPED"]!="Genotyped" or row["ROUND"]!="1": continue
            if len(row["A1"])!=1 or len(row["A2"])!=1 or {row["A1"],row["A2"]} in ({"A","T"},{"C","G"}):continue
            pos=int(float(row["POS"]))
            eaf=float(row["A2_FREQ_ONEK1K"])
            if not 0.02<eaf<0.98:continue
            p=float(row["P_VALUE"]);rho=float(row["SPEARMANS_RHO"]);S=float(row["S_STATISTICS"])
            n=int(round((6*S/(1-rho))**(1/3)))
            S_error=abs(S-(n**3-n)*(1-rho)/6)
            P_asympt=2*t.sf(abs(rho)*math.sqrt((n-2)/(1-rho*rho)),df=n-2)
            pdelta=abs(math.log(P_asympt/p)) if p>0 and P_asympt>0 else None
            mark[row["GENE"]][pos]=dict(gene=row["GENE"],ensembl=row["GENE_ID"],pos37=pos, rsid=row["RSID"],A1=row["A1"],A2=row["A2"],
                    eaf=eaf,z=math.copysign(-ndtri(max(p,1e-300)/2),rho),n_count=n,S_error=S_error,P_log_error=pdelta,
                    rho=rho,p=p)
    details={}
    maps={}
    pooled=[]
    for i,loc in enumerate(loci):
        g=loc["gene"]
        aligned=[]
        for z,f in zip(loc["z"],loc["eaf"]):
            row=[x for x in mark[g].values() if x["eaf"]==f and abs(x["z"]-z)<1e-10]
            aligned.append(row)
        assert all(aligned),(g,[i for i,opts in enumerate(aligned) if not opts])
        for j in range(1,len(aligned)):
            aligned[j]=[x for x in aligned[j] if any(y["pos37"]<x["pos37"] for y in aligned[j-1])]
        for j in reversed(range(len(aligned)-1)):
            aligned[j]=[x for x in aligned[j] if any(y["pos37"]>x["pos37"] for y in aligned[j+1])]
        assert all(aligned),g
        lead=int(np.argmax(np.abs(loc["z"])))
        pooled.extend([rows[0] for rows in aligned if len(rows)==1])
        details[g]=dict(order=i+1,K=loc["K"],unique_labels=sum(len(x)==1 for x in aligned),
                   total_release_entries=len(mark[g]),release_n_counts=dict(Counter(x["n_count"] for x in mark[g].values())),
                   best_archive_Z_index=lead,best_archive_marker=aligned[lead][0]["rsid"] if len(aligned[lead])==1 else None)
        maps[g]=[rows[0] if len(rows)==1 else dict(pos37=None,rsid=None,options=len(rows)) for rows in aligned]
    Path("onek1k_variant_map.json").write_text(json.dumps(maps))
    evidence=dict(num_genes=len(loci),rows_unique=sum(x["unique_labels"] for x in details.values()),n_genotyped_frozen_rows=sum(l["K"] for l in loci),
                  per_test_n_counts=dict(Counter(x["n_count"] for x in pooled)),max_stat_reconstruction_difference=max(x["S_error"] for x in pooled),
                  median_p_log_error=float(np.median([x["P_log_error"] for x in pooled if x["P_log_error"] is not None])),
                  max_p_log_error=max(x["P_log_error"] for x in pooled if x["P_log_error"] is not None),
                  per_gene=details)
    Path("onek1k_eqtl_audit.json").write_text(json.dumps(evidence,indent=2))
    return evidence

def summarize_geo():
    bypool={}; assigned={}; fmt=Counter(); aliases=set(); third=[]
    with tarfile.open(root/"GSE196830_RAW.tar") as tf:
        for m in tf:
            if m.name.endswith("_GenotypeSamples.txt.gz"):
                p=int(re.search(r"_Sample(\d+)_",m.name).group(1))
                bypool[p]=gzip.decompress(tf.extractfile(m).read()).decode().split()
            if m.name.endswith("_Individual_Barcodes.csv.gz"):
                p=int(re.search(r"_Sample(\d+)_",m.name).group(1))
                with gzip.open(tf.extractfile(m),"rt") as f:
                    r=csv.DictReader(f)
                    assigned[p]=Counter(row["Individual ID"] for row in r)
    admin=set().union(*(set(x) for x in bypool.values()))
    observed=set().union(*(set(x) for x in assigned.values()))
    before=Counter(k for v in bypool.values() for k in v)
    result=dict(pools=len(bypool),declared_records=sum(map(len,bypool.values())),declared_distinct=len(admin),unique_barcode_assignments=len(observed),
                repeated_pool_labels=sum(v>1 for v in before.values()),assigned_without_pool_listing=len(observed-admin),
                pool_list_without_assignment=len(admin-observed),
                label_second_minus_first=dict(Counter(int(x.split("_")[1])-int(x.split("_")[0]) for x in admin if re.fullmatch(r"\d+_\d+",x))),
                all_labels_numeric_pair=sum(bool(re.fullmatch(r"\d+_\d+",x)) for x in admin),
                cell_n=sum(sum(x.values()) for x in assigned.values()))
    Path("onek1k_geo_audit.json").write_text(json.dumps(result,indent=2))
    Path("onek1k_geo_internal_hpc_only.json").write_text(json.dumps(dict(samples=bypool,assigned=assigned)))
    return result

with ThreadPoolExecutor(2) as pool:
    a=pool.submit(summarize_summary)
    b=pool.submit(summarize_geo)
    z=a.result(); print({k:v for k,v in z.items() if k!="per_gene"},flush=True)
    print(b.result(),flush=True)

