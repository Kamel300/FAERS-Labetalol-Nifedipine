import csv,re,subprocess,sys
from collections import defaultdict
from pathlib import Path
run=Path(sys.argv[1]); raw=Path(sys.argv[2]); supp=Path(sys.argv[3])
def read(path):
 with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
keys=defaultdict(dict); matched=defaultdict(set)
for row in read(run/"review_audit"/"retained_drug_keys.csv"):
 keys[row["quarter"]][row["primaryid"]]=row["caseid"]
 matched[row["caseid"]].add(row["drug_seq"])
records=set()
for row in read(run/"results/Source_Manifest.csv"):
 if row["table"]!="DRUG" or row["selected"]!="TRUE":continue
 q=row["quarter"]; ids=keys[q]; rel=row["source"]; path=supp/rel.split("/",1)[1] if rel.startswith("FDA_supplement/") else raw/rel
 with path.open("rb") as f: cols=f.readline().removeprefix(bytes.fromhex("EFBBBF")).decode("latin1").strip().lower().split("$")
 assert cols[0] in ("primaryid","isr"),(q,cols[:3])
 ix=cols.index
 pattern="^(?:"+"|".join(ids)+")\\$"
 search=subprocess.run(["rg","--no-config","--text","--no-heading","--no-filename","--color","never",pattern,str(path)],capture_output=True,check=True)
 seen=defaultdict(set)
 for b in search.stdout.splitlines():
  v=b.decode("latin1").split("$"); cid=ids[v[0]]
  if "caseid" in cols:assert v[ix("caseid")]==cid
  seq=v[ix("drug_seq")].strip();seen[cid].add(seq)
  if seq in matched[cid] or v[ix("role_cod")].strip().upper() not in ("PS","SS","PRIMARY SUSPECT","SECONDARY SUSPECT"):continue
  ai=v[ix("prod_ai")].strip() if "prod_ai" in cols and len(v)>ix("prod_ai") else ""
  name=" ".join((ai or v[ix("drugname")]).upper().split()) or "UNSPECIFIED"
  records.add((cid,seq,name))
 assert all(matched[c]<=seen[c] for c in ids.values()),q
with (run/"review_audit"/"other_suspects.csv").open("w",newline="",encoding="utf8") as f:
 w=csv.writer(f);w.writerow(["caseid","seq","name"]);w.writerows(sorted(records))
