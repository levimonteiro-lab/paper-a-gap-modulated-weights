"""Run two different interval calculations and a numerical reconstruction offline."""
from fractions import Fraction
from pathlib import Path
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent

def check(ok,what):
    if not ok:
        raise ValueError(what)

def interval(text):
    c,*e = text.strip("[]").split(" +/- ")
    x,r = Fraction(c),Fraction(e[0] if e else 0)
    return x-r,x+r

def meet(a,b):
    return max(a[0],b[0])<=min(a[1],b[1])

def run(cwd,path,*args):
    result = subprocess.run([sys.executable,"-I","-B","-X","utf8",str(path),*args],
                            cwd=cwd,stdout=subprocess.PIPE,check=True)
    return result.stdout

def compare(data,ref,path="data"):
    if isinstance(ref,dict):
        check(data.keys()==ref.keys(),path)
        for key in ref:
            compare(data[key],ref[key],path+"/"+key)
    elif isinstance(ref,list):
        for i,(entry,base) in enumerate(zip(data,ref,strict=True)):
            compare(entry,base,path+"/"+str(i))
    elif isinstance(ref,float):
        check(math.isclose(data,ref,abs_tol=1e-10,rel_tol=1e-12),path)
    else:
        check(data==ref,path)

def main():
    import flint
    check(flint.__version__=="0.9.0","reference build needs python-flint 0.9.0")
    for line in (HERE/"SHA256SUMS").read_text(encoding="utf8").splitlines():
        key,rel = line.split("  ",1)
        check(hashlib.sha256((HERE/rel).read_bytes()).hexdigest()==key,rel)
    with tempfile.TemporaryDirectory() as data:
        tmp = Path(data)
        dst = tmp/"proof"
        shutil.copytree(HERE/"proof",dst)
        run(tmp,dst/"sol/certificar.py","certificar")
        run(tmp,dst/"astra/certificar.py")
        s = json.loads((dst/"sol/RESULTADO.json").read_bytes())["prefixos"]
        a = json.loads((dst/"astra/CERTIFICADO.json").read_bytes())["prefixos"]
        records = json.loads(run(tmp,HERE/"recount.py"))
    compare(records,json.loads((HERE/"results.json").read_bytes()))
    for sol,ast,grid,counts in zip(s,a,records["grid"],[(100,31,15),(500,26,70),(1000,25,144)],strict=True):
        n,leaves,cells = counts
        check(n==sol["n"]==ast["N"]==grid["n"],"catalogue")
        check(sol["pares_retidos"]==ast["pares"]["retidos"]==grid["pairs"],"retained pairs")
        pieces = [v for group in sol["faixas"] for v in group["folhas"]]
        check(len(pieces)==leaves and len(ast["trechos"])==cells,"subdivision count")
        left = Fraction(-11,20)
        for v in pieces:
            right = Fraction(v["r"])
            check(left==Fraction(v["l"])<right and interval(v["cota_D_arb"])[0]>0,"dyadic certificate")
            left = right
        check(left==0,"right endpoint")
        edge = (Fraction(-11,20),)*2
        for v in ast["trechos"]:
            lo,hi = interval(v["k_esquerda"]), interval(v["k_direita"])
            check(meet(edge,lo) and lo[1]<hi[0],"Bernstein partition")
            coeff = v["D_Bernstein"]
            check(len(coeff)==4 and all(interval(c)[0]>0 for c in coeff),"Bernstein positivity")
            edge = hi
        check(meet(edge,(0,0)),"right endpoint")
        fields = {"-11/20":"left","-1/2":"anchor","0":"uniform"}
        check({v["k"] for v in sol["extremos"]}==set(fields),"endpoint count")
        for v in sol["extremos"]:
            k = v["k"]
            t,r = ast["pontos"][k],grid[fields[k]]
            test = interval(v["R_arb"])
            check(meet(test,interval(t["R"])) and abs(float(test[0])-r["R"])<5e-12,"score")
            check(v["no_piso_inclusivo"]==t["no_piso_inclusive"]==r["floor"]<=n//5,"floor count")
        print(f"PASS N={n}: {leaves} dyadic leaves, {4*cells} positive Bernstein coefficients")
    print("PASS finite grid and signed-energy reconstruction at 11 truncations")
if __name__=="__main__":
    main()
