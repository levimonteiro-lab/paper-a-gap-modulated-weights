"""Recheck historical scores and resolve the three block cross terms. No network."""
import csv
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

def table(name):
    with (DATA / name).open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def primes():
    mask = np.ones(1300001, dtype=bool)
    mask[:2] = False
    for i in range(2, 1141):
        if mask[i]:
            mask[i*i::i] = False
    p = np.flatnonzero(mask)[:100000]
    if len(p) != 100000 or p[-1] != 1299709:
        raise ValueError("incomplete catalogue")
    return p

def x(p):
    return np.diff(p, prepend=1) / np.log(p)

def curve(p):
    heights = np.loadtxt(DATA / "heights.txt")
    base = np.exp((-0.5-1j*heights[:,None])*np.log(p)[None,:])
    uniform = np.ones(len(p))
    signed = 1 - 0.5*x(p)
    source = {(int(r["N_p"]),r["scheme"]):r for r in table("blocks.tsv")}
    def energy(z):
        return float(np.vdot(z,z).real / len(heights))
    def cross(z,w):
        return float(2*np.vdot(z,w).real / len(heights))
    def channels(n,w):
        s,m = np.searchsorted(p[:n],[100,1000])
        y = base[:,:n] * w[:n]
        small,medium,large = (vec.sum(axis=1) for vec in np.split(y,[s,m],axis=1))
        S,M,L = map(energy,(small,medium,large))
        SM,SL,ML = cross(small,medium),cross(small,large),cross(medium,large)
        full = energy(y.sum(axis=1))
        partial = energy(small+medium)
        if max(abs(full-(S+M+L+SM+SL+ML)),abs(partial-S-M-SM))>1e-11:
            raise ValueError("Gram identity")
        return dict(E_all=full,E_small=S,E_medium=M,E_large=L,SM=SM,SL=SL,ML=ML,
                    without_L=partial,drop_SL_ML=partial+L,isolated_share_L=L/(S+M+L))
    rows,errors,raterr = [],[],[]
    for ref in table("ratios.tsv"):
        n = int(ref["N_p"])
        u,g = channels(n,uniform), channels(n,signed)
        for key,rec in (("uniform",u),("gap",g)):
            errors.append(abs(rec["E_all"]-float(ref["E_"+key])))
            row = source[n,key]
            for field in ["E_all","E_small","E_medium","E_large"]:
                errors.append(abs(rec[field]-float(row[field])))
        full = u["E_all"]/g["E_all"]
        no_cross = u["drop_SL_ML"]/g["drop_SL_ML"]
        correction = ((u["SL"]+u["ML"])-no_cross*(g["SL"]+g["ML"]))/g["E_all"]
        if abs(full-no_cross-correction)>1e-11:
            raise ValueError("ratio identity")
        raterr.append(abs(full-float(ref["R_E"])))
        rows.append(dict(N=n,uniform=u,gap=g,R=full,R0=no_cross,correction=correction,
                         no_L=u["without_L"]/g["without_L"]))
    if len(errors)!=110 or max(errors)>1e-10 or max(raterr)>1e-10:
        raise ValueError("historical energies or ratios")
    a,b = [r for r in rows if r["N"] in (5000,100000)]
    delta = {key:b[key]-a[key] for key in ["R","R0","correction","no_L"]}
    return dict(rows=rows,delta=delta,max_energy_error=max(errors),max_ratio_error=max(raterr))

def grid(p):
    # Each unordered pair has one nearest output on the log scale.
    n = len(p)
    i,j = np.triu_indices(n)
    lp = np.log(p)
    t = lp[i]+lp[j]
    h = np.searchsorted((lp[1:]+lp[:-1])/2,t)
    diff = t-lp[h]
    ok = np.abs(diff)<=0.1
    i,j,h = i[ok],j[ok],h[ok]
    ker = np.exp(-(diff[ok]/0.1)**2)
    coord = x(p)
    def score(k):
        raw = 1+k*coord
        a = np.maximum(raw,0.05)/(1+np.sqrt(p))
        return dict(k=k,R=float(np.dot(ker,a[i]*a[j]*a[h]) / np.dot(a,a)**1.5),
                    floor=int((raw<=0.05).sum()))
    rows = [score(jj/200) for jj in range(-200,1)]
    feasible = [r for r in rows if 5*r["floor"]<=n]
    return dict(n=n,pairs=len(i),feasible=len(feasible),anchor=score(-0.5),
                left=score(-0.55),uniform=score(0),best=min(feasible,key=lambda row:row["R"]))

def main():
    p = primes()
    results = [grid(p[:n]) for n in (100,500,1000)]
    previous = json.loads((DATA/"scores.json").read_bytes())
    for ref,test in zip(previous,results,strict=True):
        for field in ["anchor","left","uniform","best"]:
            if abs(test[field]["R"]-ref[field]["R"])>5e-12:
                raise ValueError("R score")
        for key in ("pairs","feasible","n"):
            if ref[key]!=test[key]:
                raise ValueError(key)
        for field in ["anchor","left","uniform","best"]:
            for key in ("floor","k"):
                if test[field][key]!=ref[field][key]:
                    raise ValueError(key)
    print(json.dumps(dict(grid=results,curve=curve(p)),indent=2,allow_nan=False))

if __name__=="__main__":
    main()
