"""Package REML meta-regression vs metafor REML on BCG (counts -> logRR via escalc in R; results/bcg_metafor.txt). System python."""
import sys, os, json
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np, pandas as pd
from topotransport.transport import fit_meta_regression
b=pd.read_csv(os.path.join(HERE,"..","results","real","_bcg_worked.csv"))
f1=fit_meta_regression(b.yi.values,b.vi.values,modifiers=b[["ablat"]].values)
f2=fit_meta_regression(b.yi.values,b.vi.values,modifiers=b[["ablat","logbr"]].values)
out=dict(pkg_ablat=dict(intercept=float(f1.beta[0]),slope=float(f1.beta[1]),tau2=float(f1.tau2)),
         pkg_ablat_logbr=dict(beta=[float(x) for x in f2.beta],tau2=float(f2.tau2)),
         metafor_text=open(os.path.join(HERE,"..","results","bcg_metafor.txt")).read())
json.dump(out,open(os.path.join(HERE,"..","results","bcg_check.json"),"w"),indent=1); print(json.dumps(out,indent=1))
