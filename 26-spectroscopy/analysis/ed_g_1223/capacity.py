import csv
from pathlib import Path
with Path(__file__).with_name('capacity.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['N','M_factor_per_two','M','GiB_budget_proxy','T_scan_hours_proxy'])
 for n in [14,16,18,20,24]:
  for rate in [1,1.2,1.5]:
   b=rate**((n-14)/2)
   row=[n,rate,round(16000*b),round(224*(n/14)**3*b*b),round(45.72*(2*n-1)*(1.5*n*n+4*n-5)/3515/60*(16000*b/6000)**1.842,1)]
   w.writerow(row)
   if rate==1.2:print(row)
