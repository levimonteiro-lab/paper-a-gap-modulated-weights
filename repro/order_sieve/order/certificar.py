"""Cota determinística para a média uniforme sobre todas as permutações."""
import argparse
from bisect import bisect_left
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import permutations
import json
import math
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
LOCAL_LIB = HERE.parent / "2026-11-01_x14_r4_aceleracao/libs"
if LOCAL_LIB.is_dir():
    sys.path.insert(0, str(LOCAL_LIB))
from flint import arb, ctx
import flint


def mixed_moments(weights):
    """m_alpha para posições distintas de uma permutação uniforme sem reposição."""
    power = {a:sum(w**a for w in weights) for a in range(1,6)}

    @cache
    def distinct_sum(exponents):
        if not exponents:
            return 1
        *previous, last = exponents
        value = power[last]*distinct_sum(tuple(previous))
        for i in range(len(previous)):
            merged = previous.copy()
            merged[i] += last
            value -= distinct_sum(tuple(sorted(merged)))
        return value

    def moment(*powers):
        return distinct_sum(tuple(sorted(powers))) / math.perm(len(weights),len(powers))
    return moment


def exact_expectations(weights, c2, terms):
    moment = mixed_moments(weights)
    m111, m21 = moment(1,1,1), moment(2,1)
    m311, m2111 = moment(3,1,1), moment(2,1,1,1)
    m41, m32, m221 = moment(4,1), moment(3,2), moment(2,2,1)
    sumc = sum(c2)
    mean_u = 0
    mean_ue = 0
    for i,j,h,b in terms:
        if h==i or h==j:
            raise ValueError("A fórmula de momentos requer um vizinho distinto.")
        if i==j:
            mean_u += b*m21
            mean_ue += b*(c2[i]*m41 + c2[h]*m32 + (sumc-c2[i]-c2[h])*m221)
        else:
            inside = c2[i]+c2[j]+c2[h]
            mean_u += b*m111
            mean_ue += b*(inside*m311 + (sumc-inside)*m2111)
    return mean_u,mean_ue


def enumerated_check():
    # Ambas as multiplicidades com seis posições, pesos repetidos e coeficientes racionais.
    w = [Fraction(a,9) for a in (1,3,3,5,7,8)]
    c2 = [Fraction(1,i) for i in range(2,8)]
    terms = [(0,0,2,Fraction(1,4)),(1,3,4,Fraction(1,7)),(0,5,3,Fraction(2,5))]
    u_analytic,ue_analytic = exact_expectations(w,c2,terms)
    u_sum,ue_sum = 0,0
    for v in permutations(w):
        u = sum(b*v[i]*v[j]*v[h] for i,j,h,b in terms)
        energy = sum(c*t*t for c,t in zip(c2,v))
        u_sum += u
        ue_sum += u*energy
    n = math.factorial(len(w))
    if u_sum/n != u_analytic or ue_sum/n != ue_analytic:
        raise ArithmeticError("Enumeração das 720 atribuições divergiu.")
    return {"permutacoes_rotuladas":n,"E_U":str(u_analytic),"E_UE":str(ue_analytic)}


def bounds(x):
    """Intervalo decimal estrito publicado, com os extremos verificados por Arb."""
    places = 12
    scale = 10**places
    low = math.floor(float(x.mid())*scale)
    high = low+1
    while not x>arb(low)/scale:
        low -= 1
    while not x<arb(high)/scale:
        high += 1
    def fixed(a):
        return f"{'-' if a<0 else ''}{abs(a)//scale}.{abs(a)%scale:0{places}d}"
    return [fixed(low),fixed(high)]


def certify(n):
    # Geração determinística do prefixo. 8.000 já excede o 1.000º primo.
    primes=[p for p in range(2,8001) if all(p%d for d in range(2,math.isqrt(p)+1))][:n]
    if len(primes)!=n:
        raise ValueError("Prefixo incompleto.")
    logs = [arb(p).log() for p in primes]
    c = [1/(arb(p).sqrt()+1) for p in primes]
    # Cobre a régua matemática 1/10 e o valor binary64 de 0.1 + eps do executor.
    tol0 = arb(1)/10
    eps = arb(1)/2**52
    tol = tol0.union(tol0+2*eps)
    offset = arb(0).union(eps)  # energia do verificador e a guarda do esqueleto histórico
    floor = arb(1)/20
    weights = []
    previous = 1
    for prime,logp in zip(primes,logs):
        raw = 1-(prime-previous)/(2*logp)
        if raw<floor:
            weights.append(floor)
        elif raw>floor:
            weights.append(raw)
        else:
            raise ArithmeticError("Peso ambíguo no piso.")
        previous=prime
    if not logs[0]>tol:
        raise ArithmeticError("Corte distante sem justificativa.")
    terms = []
    rejected = 0
    far = 0
    for i,pi in enumerate(primes):
        for j in range(i,n):
            target=pi*primes[j]
            if target>=2*primes[-1]:
                far+=n-j
                break
            right=bisect_left(primes,target)
            if right<n and primes[right]==target:
                raise ValueError("Um produto de primos caiu no alfabeto.")
            if right==n:
                h=n-1
            else:
                # O ponto médio logarítmico está em sqrt(p_esq*p_dir).
                left=right-1
                border=primes[left]*primes[right]
                if target**2==border or left<0:
                    raise ValueError("Empate ou borda inferior inesperada.")
                h=left if target**2<border else right
            d=abs(arb(target).log()-logs[h])
            if d>tol:
                rejected+=1
            elif d<tol:
                b=(-(d/tol)**2).exp()*c[i]*c[j]*c[h]
                terms.append((i,j,h,b))
            else:
                raise ArithmeticError("Par ambíguo na fronteira da janela.")
    if len(terms)+rejected+far!=n*(n+1)//2:
        raise ArithmeticError("Contagem de pares incompleta.")
    c2 = [x*x for x in c]
    U = sum(b*weights[i]*weights[j]*weights[h] for i,j,h,b in terms)
    E = sum(q*w*w for q,w in zip(c2,weights))+offset
    natural=U/(E*E.sqrt())
    mean_u,mean_ue=exact_expectations(weights,c2,terms)
    mean_ue+=offset*mean_u
    weighted_energy=mean_ue/mean_u
    lower=mean_u/(weighted_energy*weighted_energy.sqrt())
    if not (mean_u>0 and weighted_energy>0):
        raise ArithmeticError("Positividade não certificada.")
    return {"n":n,"ultimo_primo":primes[-1],"trios":len(terms),"quadrados":sum(i==j for i,j,_,_ in terms),
            "fora_da_janela_verificados":rejected,"fora_por_distancia_minima_ln2":far,
            "decimais_extremos_estritos":{"R_natural":bounds(natural),"E_U":bounds(mean_u),
                "E_UE":bounds(mean_ue),"L_jensen":bounds(lower),"L_menos_R_natural":bounds(lower-natural)},
            "sinal_de_E_R_menos_R_natural_certificado_positivo":bool(lower>natural)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saida",type=Path,default=HERE)
    args=parser.parse_args()
    ctx.prec=192
    receipt={"precisao_bits":ctx.prec,"python_flint":flint.__version__,"teste_racional":enumerated_check(),
             "tolerancia":["0.1","0.1 + 2^-51"],"offset_na_energia":["0","2^-52"],
             "plano_sha256":sha256((HERE/"PLANO.md").read_bytes()).hexdigest(),
             "programa_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
             "prefixos":{n:certify(n) for n in (100,1000)}}
    args.saida.mkdir(parents=True,exist_ok=True)
    (args.saida/"CERTIFICADO.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    for n,r in receipt["prefixos"].items():
        print(n,r["decimais_extremos_estritos"],r["sinal_de_E_R_menos_R_natural_certificado_positivo"])


if __name__=="__main__":
    main()
