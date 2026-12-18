"""Contraleitura do painel gravado, com covariâncias centradas diretamente."""
import argparse
from bisect import bisect_left
from collections import defaultdict
from hashlib import sha256
import importlib.util
from itertools import combinations_with_replacement
import json
import math
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent / "2026-12-03_revisao_papers_A_C/reproducao/paper_a"


def input_permutations(n):
    # Gerador portátil por inteiros de P2, independente de numpy.random.permutation.
    path = PACKAGE/"verify.py"
    if sha256(path.read_bytes()).hexdigest()!="e1ed2b4f53f4444cd00a69acd2818f3e81e72480a15ec52b73cf25e2830b64d3":
        raise ValueError("Outra versão do leitor de P2.")
    spec = importlib.util.spec_from_file_location("p2",path)
    p2 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p2)
    archive = json.loads((PACKAGE/"data/pcg64_initial.json").read_bytes())
    rng = p2.PcgIndices(archive["states"]["20261005"])
    if n==1000:
        for _ in range(2000):
            rng.permutation(100)
    return np.asarray([rng.permutation(n) for _ in range(1000)],dtype=np.int64)


def check_grid(x, orders):
    grid = tuple(map(int,x))
    logs = list(map(math.log,grid))
    members = set(grid)
    c = np.array([1/(math.sqrt(q)+1) for q in grid])
    w = np.array([max(.05,1-.5*(q-prev)/math.log(q)) for q,prev in zip(grid,(1,)+grid[:-1])])
    rows = np.vstack((w,w[orders]))
    energy = np.sum(np.square(rows*c),axis=1)**1.5
    groups = defaultdict(list)
    exact = 0
    for i,j in combinations_with_replacement(range(len(grid)),2):
        target = grid[i]*grid[j]
        if target in members:
            exact += 1
            continue
        log_target = math.log(target)
        if log_target>logs[-1]+0.100000000000001:
            continue
        hi = bisect_left(grid,target)
        candidates = range(max(0,hi-1),min(len(grid),hi+1))
        h = min(candidates,key=lambda k:(abs(log_target-logs[k]),k))
        d = abs(log_target-logs[h])
        if d <= .1+np.finfo(float).eps:
            b = math.exp(-(d/(.1+np.finfo(float).eps))**2)*c[i]*c[j]*c[h]
            groups[i,i==j].append((j,h,b))
    covariance = np.zeros(len(rows))
    for (i,_),group in groups.items():
        j,h,b = zip(*group)
        b = np.array(b)
        L = rows[:,i,None]*rows[:,j]
        H = rows[:,h]
        centered_l = L-np.average(L,axis=1,weights=b)[:,None]
        centered_h = H-np.average(H,axis=1,weights=b)[:,None]
        covariance += np.sum(b*centered_l*centered_h,axis=1)
    K = covariance/energy
    return K[1:]-K[0],float(K[0]),exact,sum(len(s) for s in groups.values())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--painel",type=Path,default=HERE)
    parser.add_argument("--saida",type=Path,default=HERE)
    args=parser.parse_args()
    result_file=args.painel/"RESULTADO.json"
    result=json.loads(result_file.read_bytes())
    checks={}
    for tag,report in result["paineis"].items():
        n=int(tag)
        orders=input_permutations(n)
        file=args.painel/f"PAINEL_{n}.npz"
        if sha256(file.read_bytes()).hexdigest()!=report["sha256_painel_npz"]:
            raise ValueError("Hash do painel.")
        with np.load(file,allow_pickle=False) as data:
            recorded=data["A_por_permutacao"]
            x=data["alfabetos"]
            exact=data["K_natural"]
            ids=data["ids"]
        prime = [q for q in range(2,int(x[0,-1])+1) if all(q%d for d in range(2,math.isqrt(q)+1))]
        assert len(prime)==n and prime==x[0].tolist()
        hi = 700 if n==100 else 7919
        pool = [v for v in range(79,hi) if math.gcd(2310,v)==1]
        if n==100:
            pool=pool[:96]
        values=[]
        max_error=0.
        for k,grid in enumerate(x):
            if k:
                sample=np.random.default_rng(int(ids[k])).choice(pool, size=79 if n==100 else 978, replace=False)
                expected=prime[:21]+sorted(map(int,sample))+([] if n==100 else [7919])
                assert grid.tolist()==expected
            scores,native,excluded,hits=check_grid(grid,orders)
            assert excluded==report["por_conjunto"][k]["autoacertos_retirados"]
            assert hits==report["por_conjunto"][k]["trios"]
            max_error=max(max_error,abs(native-exact[k]),np.max(np.abs(scores-recorded[k])))
            values.append(scores.mean())
        assert max_error<3e-13
        ranks=1+np.count_nonzero(np.array(values[1:])<values[0])
        tail=np.count_nonzero(np.array(values[1:])>=values[0])
        assert ranks==report["estatistica"]["posto_crescente"]
        assert (tail<=4 and values[0]>0)==report["passagem"]
        checks[n]={"alfabetos":len(x),"permutacoes_por_alfabeto":len(orders),
                   "posto":int(ranks),"controles_maiores_ou_iguais":int(tail),
                   "erro_absoluto_maximo_K_ou_parcela_por_permutacao":float(max_error)}
    output={"resultado_sha256":sha256(result_file.read_bytes()).hexdigest(),
            "leitor_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "decisao_conferida":result["extensao"],"comparacoes":checks}
    args.saida.mkdir(parents=True,exist_ok=True)
    (args.saida/"CONFERENCIA.json").write_bytes((json.dumps(output,indent=2,ensure_ascii=False)+"\n").encode("utf-8"))
    print(output)


if __name__=="__main__":
    main()
