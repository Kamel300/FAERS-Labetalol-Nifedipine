import os
import csv,re,subprocess
from pathlib import Path
from collections import defaultdict
p=Path(__file__).parent;keys=defaultdict(dict);records={}
for r in csv.DictReader(open(p/'review_audit/retained_drug_keys.csv')):
 k=r['primaryid'];keys[r['quarter']][k]=r['caseid'];records[r['caseid']]=['','',set()]
for r in csv.DictReader(open(p/'results/Source_Manifest.csv')):
 if r['table']!='DEMO' or r['selected']!='TRUE':continue
 s=r['source'];f=Path(os.environ['FAERS_SUPPLEMENTAL_DIR'])/s.split('/',1)[1] if s.startswith('FDA_supplement/') else Path(os.environ['FAERS_RAW_DIR'])/s
 ids=keys[r['quarter']];pat='^(?:'+'|'.join(ids)+')\\$'
 fs=[(f,'demo')]; others=[t for t in f.parent.iterdir() if t.name.lower()==f.name.lower().replace('demo','rpsr').replace('_new','')];fs += [(t,'source') for t in others]
 for t,typ in fs:
  with t.open('rb') as h: names=h.readline().decode('utf-8-sig',errors='replace').strip().lower().split('$')
  result=subprocess.run(['rg','--text','--no-filename','--no-line-number',pat,str(t)],capture_output=True)
  assert result.returncode in (0,1) and (typ!='demo' or result.returncode==0)
  for line in result.stdout.splitlines():
   v=line.decode('latin1').split('$');d=dict(zip(names,v));a=records[ids[v[0]]]
   if typ=='demo':a[:2]=[d.get(k,'').upper().strip() for k in ('mfr_sndr','lit_ref')]
   else:a[2].add(d.get('rpsr_cod','').upper().strip())
with open(p/'review_audit/report_sources_checked.csv','w',newline='',encoding='utf8') as h:
 w=csv.writer(h);w.writerow(['caseid','sender','citation','sources'])
 for k,(a,b,c) in records.items():w.writerow([k,a,b,'|'.join(sorted(c))])

