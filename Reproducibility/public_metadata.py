import urllib.request, gzip, json, io, re, collections, concurrent.futures, hashlib
from pathlib import Path
paths={
"geno_family":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196829/soft/GSE196829_family.soft.gz",
"rna_family":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196735/soft/GSE196735_family.soft.gz",
"one_site_terms":"https://onek1k.org/terms/",
"round1":"https://raw.githubusercontent.com/powellgenomicslab/onek1k_phase1/main/single_cell_cis_eQTL_mapping/round1.run_spearman_rank_test.R",
"cellxgene":"https://api.cellxgene.cziscience.com/dp/v1/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1",
"cellxgene_alt":"https://api.cellxgene.cziscience.com/curation/v1/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1",
}
def get(pair):
  key,url=pair
  try:
    req=urllib.request.Request(url,headers={"User-Agent":"Research data availability audit"})
    with urllib.request.urlopen(req,timeout=25) as src:
      x=src.read(12_000_000)
    if key.endswith("_family"):
      decoded=gzip.decompress(x).decode(errors="replace")
      groups=re.split(r"\n\^SAMPLE = ",decoded)
      tags=collections.Counter()
      tagged_duplicates=[]; ids=[]
      for group in groups[1:]:
        gsm=group.splitlines()[0]
        title=re.search(r"(?m)^!Sample_title = (.+)$",group)
        char=re.findall(r"(?m)^!Sample_characteristics_ch1 = (.+)$",group)
        tags.update(e.split(":",1)[0] for e in char)
        if title: ids.append((gsm,title.group(1)))
        duplicate_lines=[line[:350] for line in group.splitlines() if "duplicat" in line.lower()]
        if duplicate_lines: tagged_duplicates.append((gsm,duplicate_lines))
      Path("geo_"+key+"_internal_hpc_only.json").write_text(json.dumps(dict(ids=ids, tagged_duplicates=tagged_duplicates)))
      return key,dict(ok=True,byte=len(x),samples=len(groups)-1,characteristic_labels=dict(tags),
                 unique_sample_titles=len(set(title for _,title in ids)),
                 samples_with_duplicate_annotation=len(tagged_duplicates),
                 series_supplement_count=len(re.findall(r"(?m)^!Series_supplementary_file\s*=",groups[0])))
    if key.startswith("cellxgene"):
      xj=json.loads(x)
      return key,dict(ok=True,collection=xj.get("name"),datasets=[{k:y.get(k) for k in ("dataset_id","title","cell_count","assets")} for y in xj.get("datasets",[])])
    return key,dict(ok=True,byte=len(x),sha256=hashlib.sha256(x).hexdigest())
  except Exception as e:
    return key,dict(ok=False,error=str(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
    res=dict(pool.map(get,paths.items()))
Path("onek1k_public_metadata_endpoints.json").write_text(json.dumps(res,indent=2))
print(res,flush=True)

