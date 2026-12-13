# Reconstruct Table S13 from primary prematurity counts and the missing-indication audit.
from pathlib import Path
from csv import DictReader, writer
from math import ceil

out = Path('outputs/Referee_revision')
audit = next(r for r in DictReader((out/'Bias_inputs.csv').open()) if r['group']=='Nifedipine only')
available = int(audit['missing_prem'])
max_non_events = int(audit['missing']) - available
assert (available, max_non_events)==(428,697)
# Labetalol and nifedipine event/non-event counts in Table S13
a,b,c,d = 599,1870,765,1657
with (out/'Tipping_points.csv').open('w',newline='') as f:
    w=writer(f)
    w.writerow(['hidden_nonpremature','hidden_premature_needed','available_premature','feasible','ROR_at_threshold'])
    for y in [0,50,100,200,400,max_non_events]:
        x=ceil((b*c-a*(d-y))/b)
        w.writerow([y,x,available,x<=available,(a/b)/((c-x)/(d-y))])
