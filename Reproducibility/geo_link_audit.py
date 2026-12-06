import json, re, io, collections, urllib.request
from pathlib import Path
def read(n): return json.loads(Path(n).read_text())
fam=read("geo_geno_family_internal_hpc_only.json")
raw=read("onek1k_geo_internal_hpc_only.json")
declared=set().union(*(set(x) for x in raw["samples"].values()))
observed=set().union(*(set(x) for x in raw["assigned"].values()))
char={x["id"] for x in fam if x["id"]}
ids_by_order={}
forms=collections.Counter()
none_missing=[]
for i,r in enumerate(fam,1):
    tail=re.search(r"(\d+(?:_\d+)?)$",r["title"]).group(1)
    ids_by_order[i]=r["id"] or tail
    if r["id"]:
        a,b=map(int,r["id"].split("_")); title=int(tail)
        forms["title_eq_left"]+=title==a
        forms["title_eq_right"]+=title==b
        forms["series_order_eq_title"]+=i==title
    else:
        none_missing.append(tail)
all_multiplicity=collections.Counter(ids_by_order.values())
source=dict(union_donor_labels=len(all_multiplicity),array_records=len(fam),
    informal_title_only_count=len(none_missing),title_only_exact_overlap_with_annotated=sum(x in char for x in none_missing),
    title_only_in_RNA_declared=sum(x in declared for x in none_missing),
    title_only_in_RNA_observed=sum(x in observed for x in none_missing),
    exact_identity_sets_count=sum(v>1 for v in all_multiplicity.values()),
    exact_identity_surplus=sum(v-1 for v in all_multiplicity.values()),multiplicity_of_title_derived_labels=dict(collections.Counter(all_multiplicity.values())),
    annotated_patterns=dict(forms),observed_overlap=len(set(ids_by_order.values())&observed))
Path("onek1k_geo_repeat_audit.json").write_text(json.dumps(source,indent=2))
Path("onek1k_geo_ids_internal_hpc_only.json").write_text(json.dumps(ids_by_order))
print(source,flush=True)

try:
    import requests, h5py, numpy as np
except ImportError as e:
    print(e,flush=True)
    raise SystemExit(0)
uri="https://datasets.cellxgene.cziscience.com/1e44db10-b572-46cc-adae-dcc7acd44ca6.h5ad"
class RemoteH5(io.RawIOBase):
    def __init__(self,url,session,n):
        self.url,self.session,self.n=url,session,n
        self.pos=0
        self.block=256*1024
        self.parts={}
        self.read_bytes=0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos=off if whence==0 else self.pos+off if whence==1 else self.n+off
        return self.pos
    def readinto(self, dst):
        end=min(self.n,self.pos+len(dst)); off=0
        while self.pos<end:
            ix=self.pos//self.block
            if ix not in self.parts:
                low=ix*self.block;high=min(low+self.block-1,self.n-1)
                if self.read_bytes>96*1024*1024: raise ValueError("metadata range read budget exceeded")
                with self.session.get(self.url,headers={"Range":f"bytes={low}-{high}"},timeout=30,stream=True) as r:
                    if r.status_code!=206: raise ValueError(f"HTTP {r.status_code}")
                    content=r.content
                    if len(content)!=high-low+1: raise IOError("incorrect range size")
                self.parts[ix]=content
                self.read_bytes+=len(content)
            offset=self.pos%self.block
            n=min(end-self.pos,len(self.parts[ix])-offset)
            dst[off:off+n]=self.parts[ix][offset:offset+n]
            self.pos+=n;off+=n
        return off
try:
    with requests.Session() as session:
        with session.get(uri,headers={"Range":"bytes=0-7"},timeout=20,stream=True) as r:
            size=int(r.headers.get("Content-Range","/0").split("/")[-1])
            if r.status_code!=206 or size<10: raise ValueError(f"HTTP {r.status_code} metadata range unavailable")
        with RemoteH5(uri,session,size) as stream,h5py.File(stream,"r") as h:
            obs=h["obs"]
            report=dict(bytes_retrieved=stream.read_bytes,obs_columns=list(obs.keys()))
            def obs_field(name):
                col=obs[name]
                if isinstance(col,h5py.Group) and "categories" in col:
                    return list(col["categories"].asstr()[:]),col["codes"][:]
                return None,None
            if "donor_id" in obs and "cell_type" in obs:
                dt,d=obs_field("donor_id");ct,c=obs_field("cell_type")
                print("labels", obs["donor_id"],obs["cell_type"],flush=True)
                if dt is not None and ct is not None:
                    donors=set(dt)
                    agg={name:len(set(d[c==i])-{-1}) for i,name in enumerate(ct)}
                    report.update(cell_count=len(d),donor_count=len(set(d)-{-1}),donor_categories=len(dt),
                        donor_format=dict(collections.Counter(re.sub(r"\d+","#",s) for s in dt).most_common(10)),
                        donor_matches_observed_rna=len(donors&observed),
                        donor_matches_geo_array=len(donors&set(ids_by_order.values())),
                        donors_by_cell_type=agg,bytes_retrieved=stream.read_bytes)
                    Path("atlas_donors_internal_hpc_only.json").write_text(json.dumps(dt))
            Path("onek1k_atlas_obs_audit.json").write_text(json.dumps(report,indent=2))
            print(report,flush=True)
except Exception as exc:
    report={"status":"metadata inaccessible via range reader","error":str(exc)}
    Path("onek1k_atlas_obs_audit.json").write_text(json.dumps(report,indent=2))
    print(report,flush=True)

