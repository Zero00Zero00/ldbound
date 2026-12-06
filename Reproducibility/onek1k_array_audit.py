import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name]="1"
import argparse, json, math, gzip, re, hashlib, subprocess
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.cluster.hierarchy import DisjointSet
parser=argparse.ArgumentParser(description="Audit the archived OneK1K array records.")
parser.add_argument("array_directory",type=Path)
parser.add_argument("target_ids",type=Path)
args=parser.parse_args()
base=args.array_directory
target_path=str(args.target_ids)
targets=Path(target_path).read_text().split()
lookup={key:i for i,key in enumerate(targets)}
selected=np.full((1104,len(targets)),np.nan,dtype=np.float32)
finger=np.full((1104,2970),-1,dtype=np.int8)
flags={}
awk=r'''BEGIN {FS=OFS="\t"}
NR==FNR {sub(/\r$/,"",$1); want[$1]=1; next}
(FNR<=10) && ($5 !~ /^[0-9]+$/) {next}
{
 if ($5 != prev) { print "id", $5, $4, $3, $2; prev=$5; marker=0 }
 marker++;
 if ((marker%257)==0) print "f",($5+0),int(marker/257),$1,$6,$9;
 if ($1 in want) print "g",($5+0),$1,$6,$9;
}'''
p=subprocess.Popen(["pigz","-dc","-p","8",str(base/"GSE196829_onek1k_genotype_matrix.txt.gz")],stdout=subprocess.PIPE)
a=subprocess.Popen(["mawk",awk,target_path,"-"],stdin=p.stdout,stdout=subprocess.PIPE,text=True)
p.stdout.close()
cross_errors=0
finger_positions={}
for line in a.stdout:
    rec=line.rstrip("\r\n").split("\t")
    i=int(rec[1])-1
    assert 0<=i<1104,rec
    if rec[0]=="id":
        flags[i]=rec[2:5]
        if (i+1)%200==0: print("samples",i+1,flush=True)
    elif rec[0]=="f":
        j=int(rec[2])-1
        if finger_positions.setdefault(j,rec[3])!=rec[3]:
            cross_errors+=1
            continue
        if rec[4] and rec[5] and float(rec[4])>=0.15:
            try: finger[i,j]=round(2*float(rec[5]))
            except ValueError: pass
    elif rec[3] and rec[4] and float(rec[3])>=0.15:
        try: selected[i,lookup[rec[2]]]=round(2*float(rec[4]))
        except ValueError: pass
assert a.wait()==p.wait()==0
assert len(flags)==1104
np.savez_compressed("onek1k_target_array_hpc_only.npz",genotype=selected,keys=np.array(targets))
ds=DisjointSet(range(1104))
pairs=[]
for i in range(1103):
    val=(finger[i]>=0)&(finger[i+1:]>=0)
    n=val.sum(axis=1)
    diff=((finger[i]!=finger[i+1:])&val).sum(axis=1)
    for offset in np.flatnonzero((n>=2300)&(diff<=0.01*n)):
        j=i+1+int(offset)
        pairs.append((i+1,j+1,int(n[offset]),float(1-diff[offset]/n[offset])))
        ds.merge(i,j)
classes=[sorted(x+1 for x in group) for group in ds.subsets() if len(group)>1]
result=dict(records=len(flags),unique_array_sample_ids=len({a[0] for a in flags.values()}),
            array_sample_ids_numeric_equal_index=sum(a[0]==str(i+1) for i,a in flags.items()),
            nonempty_sample_name=sum(bool(a[1]) for a in flags.values()),nonempty_sample_group=sum(bool(a[2]) for a in flags.values()),
            genotyped_target_keys=len(targets),no_calls_target_keys=int(np.isnan(selected).all(axis=0).sum()),
            fingerprint_markers=len(finger_positions),fingerprint_marker_order_mismatch=cross_errors,threshold_compared=2300,
            minimum_concordance=.99,high_concordance_pairs=len(pairs),cluster_count=len(classes),duplicate_surplus=sum(len(g)-1 for g in classes),
            cluster_sizes=dict(Counter(len(g) for g in classes)),
            concordance_range=[min(x[3] for x in pairs),max(x[3] for x in pairs)] if pairs else [])
Path("onek1k_array_audit.json").write_text(json.dumps(result,indent=2))
Path("onek1k_internal_map_hpc_only.json").write_text(json.dumps(dict(ids=flags,classes=classes,pairs=pairs)))
print(result,flush=True)

