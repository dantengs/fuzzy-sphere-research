"""Read-only N8 F/G TTT convention replay; contains no bootstrap input."""
import argparse, csv, math
from pathlib import Path
def main(argv=None):
 p=argparse.ArgumentParser(); p.add_argument('prior_csv',type=Path); a=p.parse_args(argv)
 with a.prior_csv.open(newline='',encoding='utf-8') as h: row=next(csv.DictReader(h))
 tF=float(row['lambda_ttt_trace_weight']); tG=float(row['lambda_ttt_trace_zero'])
 iF=float(row['lambda_ttt_isometric_weight']); iG=float(row['lambda_ttt_isometric_zero'])
 assert abs(tF-tG)<=1e-8*max(abs(tF),1.0)
 assert abs(iF-iG)<=1e-8*max(abs(iF),1.0)
 assert abs(iF/tF-math.sqrt(27/20))<=1e-8
 print('PASS N8 prior FGF/GGG TTT convention replay')
if __name__=='__main__': main()
