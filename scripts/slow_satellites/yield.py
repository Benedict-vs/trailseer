"""How many planned slow streaks will be bright enough? Brightness of large objects seen on disk, scaled to each planned pass (light per pixel ~ 1 / (range^2 speed))."""
import csv, pickle, numpy as np
S=[o for f in ("slow_gnss","slow_mid","slow_leo") for o in pickle.load(open(f"data/work/{f}.pkl","rb")) if float(o["rcs"] or 0)>=3]; b={}
for o in S: s=0. if o["err"] else o["snr"]*(float(o["rho_km"])/5000)**2*float(o["rate"])/200; k=o["norad"],o["night"]; b.setdefault(k,[]).append((s,o))
B=[(np.median([x[0] for x in v]),float(v[0][1]["rcs"]),v[0][1]["type"],v[0][1]["name"]) for v in b.values()]; P=[r for r in csv.DictReader(open("data/slow_inputs/passes.csv")) if r["group"]=="S"]; rng=np.random.default_rng(1)
need=lambda r:np.interp(r,[160,300,580],[27,16,9.5])                       # peak / noise at which the noise cut is met (drawn streaks)
print(len(B),"large objects on disk; scaled peak/noise at 5000 km, 200 arcsec/s, percentiles 10 25 50 75 90:",np.percentile([x[0] for x in B],[10,25,50,75,90]).round(1))
sl=[x[0] for x in B if x[3].startswith(("SL-8","COSMOS"))]; ot=[x[0] for x in B if not x[3].startswith(("SL-8","COSMOS"))]; print("SL-8 and COSMOS",len(sl),"median",np.median(sl).round(1),"others",len(ot),"median",np.median(ot).round(1))
pickle.dump(dict(small=np.array(sl),other=np.array(ot)),open("data/work/test/bright.pkl","wb")); K=[]
for _ in range(2000): K.append(sum(rng.choice(sl if r["name"].startswith(("SL-8","COSMOS")) else ot)*(5000/float(r["rho_km"]))**2*200/float(r["rate"])>=need(float(r["rate"])) for r in P))
print("bright enough of",len(P),"planned slow passes: median",np.median(K),"5-95%",np.percentile(K,[5,95]))
