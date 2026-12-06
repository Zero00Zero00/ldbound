import collections, gzip, hashlib, io, json, re, urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def geo():
    p="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196829/soft/GSE196829_family.soft.gz"
    with urllib.request.urlopen(p,timeout=35) as f: x=f.read()
    y=gzip.decompress(x).decode()
    records=[]
    for group in re.split(r"(?m)^\^SAMPLE = ",y)[1:]:
        gsm=group.splitlines()[0]
        title=re.search(r"(?m)^!Sample_title = (.+)$",group).group(1)
        identifier=re.search(r"(?mi)^!Sample_characteristics_ch1 = individual id:\s*(.+)$",group)
        idat=re.search(r"(?mi)^(?:!Sample_supplementary_file|!Sample_supplementary_file_1) = (.+)$",group)
        source=re.search(r"(?m)^!Sample_source_name_ch1 = (.+)$",group)
        records.append(dict(gsm=gsm,title=title,id=identifier.group(1).strip() if identifier else None,
                    idat=idat.group(1).split("/")[-1] if idat else None,source=source.group(1) if source else None))
    (Path("geo_geno_family_internal_hpc_only.json")).write_text(json.dumps(records))
    pattern=lambda s:re.sub(r'\d+','#',s or "MISSING")
    counts=collections.Counter(r["id"] for r in records if r["id"])
    supp=re.findall(r"(?m)^!Series_supplementary_file\s*=\s*(.+)$",y)
    rna=json.loads(Path("onek1k_geo_internal_hpc_only.json").read_text())
    declared=set().union(*(set(x) for x in rna["samples"].values()))
    observed=set().union(*(set(x) for x in rna["assigned"].values()))
    data=dict(samples=len(records),with_individual_id=sum(bool(r["id"]) for r in records),unique_individual_id=len(counts),
        id_label_forms=dict(collections.Counter(pattern(r["id"]) for r in records)),
        title_label_forms=dict(collections.Counter(pattern(r["title"]) for r in records)),
        top_source_labels=dict(collections.Counter(pattern(r["source"]) for r in records)),
        ids_repeated=sum(v>1 for v in counts.values()),extra_rows_in_repeated_ids=sum(v-1 for v in counts.values()),
        id_exact_overlap_rna_observed=len(set(counts)&observed),id_exact_overlap_rna_declared=len(set(counts)&declared),
        title_exact_overlap_rna_observed=len({r["title"] for r in records}&observed),supplement_urls=supp,soft_sha256=hashlib.sha256(x).hexdigest())
    Path("onek1k_geo_array_labels.json").write_text(json.dumps(data,indent=2))
    print(data,flush=True)
def atlas():
    import requests, h5py, fsspec
    path="https://datasets.cellxgene.cziscience.com/1e44db10-b572-46cc-adae-dcc7acd44ca6.h5ad"
    r=requests.get(path,headers={"Range":"bytes=0-4095"},timeout=15,stream=True)
    status=r.status_code; r.close()
    report={"url":path,"range_status":status}
    if status==206:
        import numpy as np
        with fsspec.open(path,block_size=256*1024,cache_type="blockcache") as opened,h5py.File(opened,"r") as h:
            obs=h["obs"]
            report.update(obs_columns=list(obs.keys()))
            for key in ("donor_id","cell_type","sex","individual","sample","Sample","sample_id","celltype","cellType","donorID","ind_cov","pool","Pool"):
                if key in obs:
                    field=obs[key]
                    if "categories" in field and "codes" in field:
                        categories=field["categories"].asstr()[:]
                        codes=field["codes"][:]
                        report[key]=dict(n_categories=len(categories),matches_numeric_pair=sum(bool(re.fullmatch(r"\d+_\d+",z)) for z in categories),patterns=dict(collections.Counter(re.sub(r"\d+","#",z) for z in categories).most_common(8)))
                        if key=="cell_type": report[key]["classes"]=dict(collections.Counter(categories[z] if z>=0 else "NA" for z in codes))
                    elif isinstance(field,h5py.Dataset):
                        report[key]=dict(shape=list(field.shape),dtype=str(field.dtype))
            if "donor_id" in obs and "cell_type" in obs and "categories" in obs["donor_id"] and "categories" in obs["cell_type"]:
                dc=obs["donor_id"]["categories"].asstr()[:]; di=obs["donor_id"]["codes"][:]
                cc=obs["cell_type"]["categories"].asstr()[:]; ci=obs["cell_type"]["codes"][:]
                agg={name:len(set(di[ci==i])-{ -1 }) for i,name in enumerate(cc)}
                rna=json.loads(Path("onek1k_geo_internal_hpc_only.json").read_text())
                observed=set().union(*(set(x) for x in rna["assigned"].values()))
                report.update(n_cell_types=len(cc),n_donor_id_unique=len(set(di)-{-1}),n_atlas_matching_raw_RNA_labels=len(set(dc)&observed),
                    donors_per_public_atlas_cell_type=agg)
                Path("atlas_donors_internal_hpc_only.json").write_text(json.dumps(list(dc)))
    Path("onek1k_atlas_obs_audit.json").write_text(json.dumps(report,indent=2))
    print(report,flush=True)
with ThreadPoolExecutor(2) as pool:
    futures={pool.submit(f):f.__name__ for f in (geo,atlas)}
    for f,name in futures.items():
        try: f.result()
        except Exception as exc:
            print(name,str(exc),flush=True)

