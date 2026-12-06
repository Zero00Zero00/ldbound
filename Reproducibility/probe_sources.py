import argparse, gzip, tarfile, re, json, itertools, hashlib, subprocess, os
from pathlib import Path
parser=argparse.ArgumentParser(description="Inspect input file hashes and headers.")
parser.add_argument("original_input_directory",type=Path)
raw=parser.parse_args().original_input_directory
onek=raw/"onek1k"
for f in raw.joinpath("mdd_gwas").glob("*.gz"):
    h=hashlib.md5()
    with f.open("rb") as src:
        for x in iter(lambda:src.read(8*1024*1024),b""):
            h.update(x)
    with gzip.open(f,"rt") as g:
        print("MDD", f.name, h.hexdigest(), g.readline().strip(),flush=True)
for f in [onek/"eqtl/eqtl_table.tsv.gz",onek/"GSE196829_onek1k_genotype_matrix.txt.gz"]:
    with gzip.open(f,"rt") as g:
        for i, line in enumerate(itertools.islice(g,12)):
            if i<4 or f.name.startswith("GSE"):
                print("header",i,f.name,line.rstrip(),flush=True)
for p in sorted(onek.glob("*.tar")):
    groups={}
    with tarfile.open(p) as f:
        for m in f:
            n=m.name
            typ=re.sub(r'(GSM\d+_|[0-9]+)',"#",n)
            groups.setdefault(typ,[0,None,n])[0]+=1
            if groups[typ][1] is None and any(x in n for x in ("GenotypeSamples", "Individual_Barcodes","duplic","meta","readme","README","RawCounts")):
                buffer=f.extractfile(m).read()
                if n.endswith(".gz"):
                    import io
                    with gzip.GzipFile(fileobj=io.BytesIO(buffer)) as g:
                        buffer=g.readline()[:250] if "RawCounts" in n else g.read(768)
                groups[typ][1]=buffer.decode(errors="replace").splitlines()[:6]
    print(p.name,json.dumps(groups),flush=True)

