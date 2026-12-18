"""Recount fixed comparisons, including the split by nearest output rank."""
import csv
import json
from math import isclose
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = json.loads((HERE / 'records.json').read_bytes())

def require(test, label):
    if not test:
        raise ValueError(label)

def same(x, y, tol=1e-10):
    require(isclose(float(x), float(y), rel_tol=0, abs_tol=tol), f'{x} vs {y}')

def match(actual, expected, tol=1e-10):
    for v,w in zip(actual,expected,strict=True):
        same(v,w,tol)

def table(rel):
    with (ROOT/rel).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def col(code,key):
    return np.array([float(r[key]) for r in DATA[code]['rows']])

def historical():
    full = np.array([x['R'] for x in json.loads((ROOT/'checks/k/results.json').read_bytes())['curve']['rows']])
    match(col('02c','n_terms'),[100000,88885,11115])
    match(col('02c','R_E'),col('02c','E_uniform')/col('02c','E_gap'))
    same(col('02c','R_E')[1],3.12574,5e-6)
    for label,code in [('R_E','02d'),('R_E_true','02f'),('R_E','02g')]:
        match(col(code,label),full)
        match(col(code,'N_p'),[50,100,200,500,1000,2000,5000,10000,20000,50000,100000])
    for k,expected in [('var_w',[-.8285,.9893]),('frac_neg',[-.8700,.9311])]:
        match([np.corrcoef(full[i:],col('02d',k)[i:])[0,1] for i in [0,6]],expected,5e-5)
    sh = col('02f','E_uniform')/col('02f','E_gap_random')
    match(sh,col('02f','R_E_random'))
    require(np.argmin(sh)==8 and sh[-1]-min(sh)<0.15, 'seed 137')
    same(sh[-1]-min(sh),.140333,5e-7)
    match((col('02f','E_gap_random')/col('02f','E_gap_true'))[-2:],[32.46,15.22],.005)
    for var,den,exp in [('S1',col('02g','S1_gap')/col('02g','S1_uniform'),.231077),
                        ('mw',col('02g','mean_w_gap')/col('02g','mean_w_uniform'),.124377)]:
        result = full*den**2
        match(col('02g','R_E_norm_'+var),result)
        same(result[-1]-result[6],exp,5e-7)
    for filename,expected in [('floored_ten',[2.997201,3.085415]),('dense_scan',[3.487300,3.337125])]:
        selected = [r['R_E'] for r in table('evidence/core/'+filename+'.csv') if int(float(r['N_p'])) in [20000,50000]]
        match(selected, expected, 5.1e-7)
    series = json.loads((ROOT/'evidence/core/exp_sweep.json').read_bytes())['100']['rows']
    require(len(series)==41,'exploratory sweep')
    match([min([z for z in series if z['f_floor']<=bound],key=lambda r:r['R_hard'])['k'] for bound in (1,.2)],[-1.1,-.6])
    valid = [r for r in table('repro/sensitivity/data/validation_B_k_sweep.csv') if r['N_p']=='100' and float(r['floor_pct'])<=20]
    best = min(valid,key=lambda r:float(r['Rd_S1_gap']))
    match([best['k'],best['Rd_S1_gap'],best['H_S1_gap']],[-.63,.1431539769557972,3.1915098782313014])
    print('PASS historical sweeps, seed 137, normalisation and matched probe windows')

def split():
    a = np.ones(7920,dtype=bool)
    a[:2]=False
    for i in range(2,90):
        if a[i]:
            a[i*i::i]=False
    p = np.flatnonzero(a)
    x = np.diff(p,prepend=1)/np.log(p)
    local = np.zeros(len(p),dtype=bool)
    local[2:]=(x[1:-1]<1)&(x[2:]<1)
    require(len(p)==1000 and local.sum()==344,'class')
    w = np.log(p)
    i,j=np.triu_indices(len(p))
    s=w[i]+w[j]
    h=np.searchsorted((w[1:]+w[:-1])/2,s)
    d=s-w[h]
    ok=np.abs(d)<=.1
    i,j,h=i[ok],j[ok],h[ok]
    group=np.searchsorted([333,666],h,side='right')
    weights=np.exp(-(d[ok]/.1)**2)
    ref=DATA['class']
    match(np.bincount(group),ref['pairs'])
    def measure(k,b):
        raw=1+(k+b*local)*x
        if (raw<=.05).sum()>200:
            return None
        amp=np.maximum(.05,raw)/(1+np.sqrt(p))
        return np.bincount(group,weights*amp[i]*amp[j]*amp[h])/(amp@amp)**1.5
    grid=[]
    for code in range(-200,1):
        for offset in [-25,0,25]:
            if -200<=code+offset<=0:
                k,b=code/200,offset/200
                v=measure(k,b)
                if v is not None:
                    grid.append((v[0],abs(b),abs(k),k,b))
    require(len(grid)==359,'grid')
    global_fit=min(row for row in grid if row[-1]==0)[-2:]
    fitted=min(grid)[-2:]
    same_mean=(np.mean((fitted[0]+fitted[1]*local)*x)/x.mean(),0)
    for ix,(k,b) in enumerate([global_fit,fitted,same_mean]):
        match([k,b],ref['coefficients'][ix])
        match(measure(k,b),ref['contributions'][ix])
    # A common S1 budget changes the denominator comparison between laws.
    native, matched = [], []
    for k,b in [global_fit, fitted]:
        raw_weights = np.maximum(.05,1+(k+b*local)*x)
        amp = raw_weights/(1+np.sqrt(p))
        scale = np.sum(1/np.sqrt(p))/np.sum(raw_weights/np.sqrt(p))
        native.append(np.linalg.norm(amp)**3)
        matched.append(np.linalg.norm(amp*scale)**3)
        adj = amp*scale
        parts = np.bincount(group, np.exp(-(d[ok]/.1)**2)*adj[i]*adj[j]*adj[h])
        match(parts/matched[-1], measure(k,b))
    match(matched,[1.9699834447532183,1.8893155248164113])
    ratio = matched[1]/matched[0]
    same(100*(ratio-1), -4.095, .0005)
    same(100*(native[1]/native[0]-1), 11.48, .005)
    obs = np.asarray(ref['contributions'])
    match(100*(ratio*obs[1,1:]/obs[0,1:]-1), [-2.823,-3.814], .0005)
    print('PASS output ranks, 359 admissible settings, three references and two budget conventions')

def dispersion():
    p=np.array([r for r in range(2,542) if all(r%k for k in range(2,int(r**.5)+1))])
    g=np.diff(p,prepend=1)
    w=np.log(p)
    i,j=np.triu_indices(100)
    s=w[i]+w[j]
    h=np.searchsorted((w[1:]+w[:-1])/2,s)
    d=(s-w[h])/.1
    x=g/w
    profiles=[np.maximum(.05,1-.5*x),np.exp(-3.499448636839964*(g-g.min())/np.ptp(g)),np.exp(-1.092706177583008*x)]
    for b,score in zip(profiles,[.224611,.2123303701,.2290790767],strict=True):
        a=b/(1+np.sqrt(p))
        R=np.sum(np.exp(-d*d)*(np.abs(d)<=1)*a[i]*a[j]*a[h])/(a@a)**1.5
        same(b.std()/b.mean(),.5117160338999712,5e-12)
        same(R,score,5e-7)
    anchor=next(r for r in table('repro/sensitivity/data/validation_B_k_sweep.csv')
                if r['N_p']=='100' and float(r['k'])==-.5)
    factor=(np.sum(1/np.sqrt(p))/np.sum(profiles[0]/np.sqrt(p)))**2
    same(factor*float(anchor['RE_S1']),float(anchor['RE_raw']),5e-12)
    same(float(anchor['RE_raw']),4.35824060,5e-9)
    print('PASS matched dispersion and full-precision budget identity')

if __name__=='__main__':
    dispersion()
    historical()
    split()
