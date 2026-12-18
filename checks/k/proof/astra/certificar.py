"""Certificado de Bernstein para o índice matemático do Paper A, com Arb.

Uso: python -B -X utf8 certificar.py [--saida CERTIFICADO.json]
Não lê resultados de outra sessão nem arquivos contendo primos ou escores.
"""
import argparse
from bisect import bisect_left
from hashlib import sha256
import json
from math import comb, isqrt
from pathlib import Path
import sys

PASTA = Path(__file__).resolve().parent
try:
    import flint
except ModuleNotFoundError:
    sys.path.insert(0, str(PASTA.parents[2] / "OPENAI/2026-11-01_x14_r4_aceleracao/libs"))
    import flint
from flint import arb, ctx

ctx.prec = 192
ZERO, UM = arb(0), arb(1)
PISO, DELTA = UM / 20, UM / 10
INICIO, FIM = -11 * UM / 20, ZERO


def exigir(condicao, motivo):
    if not condicao:
        raise ArithmeticError(motivo)


def bola(v):
    return v.str(32)


def hash_bytes(conteudo):
    return sha256(conteudo).hexdigest()


def cota_inferior(valores, casas):
    escala = 10**casas
    inteiro = min(int((v * escala).lower().floor().unique_fmpz()) for v in valores)
    if not all(v > arb(inteiro) / escala for v in valores):
        inteiro -= 1
    exigir(all(v > arb(inteiro) / escala for v in valores), "Cota decimal nao certificada")
    sinal = "-" if inteiro < 0 else ""
    div, mod = divmod(abs(inteiro), escala)
    return f"{sinal}{div}.{mod:0{casas}d}"


def primos(n):
    limite = 2 * n
    while True:
        vivo = bytearray(b"\x01") * (limite + 1)
        vivo[:2] = b"\x00\x00"
        for p in range(2, isqrt(limite) + 1):
            if vivo[p]:
                inicio = p * p
                vivo[inicio::p] = b"\x00" * ((limite - inicio) // p + 1)
        prefixo = [p for p, sim in enumerate(vivo) if sim][:n]
        if len(prefixo) == n:
            return prefixo
        limite *= 2


def geometria(p, c):
    n = len(p)
    termos = []
    longe = fora = quadrados = 0
    assinatura = sha256()
    exigir(arb(2).log() > DELTA, "Corte de produtos distantes")
    for i, primo in enumerate(p):
        for j in range(i, n):
            z = primo * p[j]
            if z >= 2 * p[-1]:
                longe += n - j
                break
            h = bisect_left(p, z)
            if h == n:
                h = n - 1
            else:
                exigir(h > 0 and p[h] != z, "Produto primo inesperado")
                fronteira = p[h - 1] * p[h]
                exigir(z * z != fronteira, "Empate no vizinho")
                if z * z < fronteira:
                    h -= 1
            distancia = abs((arb(z) / p[h]).log())
            if distancia > DELTA:
                fora += 1
                continue
            exigir(distancia < DELTA, "Distancia nao separada do corte")
            fator = (-(distancia / DELTA)**2).exp() * c[i] * c[j] * c[h]
            exigir(fator > 0, "Termo nao positivo")
            termos.append((i, j, h, fator))
            assinatura.update(f"{p[i]},{p[j]},{p[h]}\n".encode("ascii"))
            quadrados += int(i == j)
    total = n * (n + 1) // 2
    exigir(len(termos) + fora + longe == total, "Contagem de pares incompleta")
    return termos, {"todos": total, "retidos": len(termos), "diagonais_retidas": quadrados,
                    "fora_abaixo_de_2pN": fora, "fora_a_partir_de_2pN": longe,
                    "sha256_triplas_decimais_p_i_p_j_p_h": assinatura.hexdigest()}


def ponto(k, x, c2, termos):
    pesos = []
    no_piso = 0
    for xi in x:
        bruto = UM + k * xi
        if bruto < PISO:
            pesos.append(PISO)
            no_piso += 1
        else:
            exigir(bruto > PISO, "Ponto de leitura coincide com uma quebra")
            pesos.append(bruto)
    u = sum((b * pesos[i] * pesos[j] * pesos[h] for i, j, h, b in termos), ZERO)
    e = sum((ci * w**2 for ci, w in zip(c2, pesos)), ZERO)
    exigir(e > 0, "Energia nao positiva")
    return u / (e * e.sqrt()), no_piso


def coeficientes_t(a, comprimento, livre, x, c2, termos):
    """U(a+ht)=sum u_i t^i, E(a+ht)=sum e_j t^j, com h=comprimento."""
    base = [UM + a * xi if ativo else PISO for ativo, xi in zip(livre, x)]
    linear = [comprimento * xi if ativo else ZERO for ativo, xi in zip(livre, x)]
    e0 = e1 = e2 = ZERO
    for ci, w, s in zip(c2, base, linear):
        e0 += ci * w**2
        e1 += 2 * ci * w * s
        e2 += ci * s**2
    u0 = u1 = u2 = u3 = ZERO
    for i, j, h, fator in termos:
        v0 = base[i] * base[j]
        v1 = base[i] * linear[j] + linear[i] * base[j]
        v2 = linear[i] * linear[j]
        u0 += fator * v0 * base[h]
        u1 += fator * (v0 * linear[h] + v1 * base[h])
        u2 += fator * (v1 * linear[h] + v2 * base[h])
        u3 += fator * v2 * linear[h]
    u, e = (u0, u1, u2, u3), (e0, e1, e2)
    # Para D=2 U'_k E - 3 U E'_k, o termo de grau 4 tem fator 2*3-3*2=0.
    exigir(2 * 3 - 3 * 2 == 0, "Cancelamento do grau quatro")
    d = [sum(((2*i - 3*j) * u[i] * e[j] for i in range(4) for j in range(3)
              if i+j == grau+1), ZERO) / comprimento for grau in range(4)]
    beta = [sum((comb(r, m) * d[m] / comb(3, m) for m in range(r+1)), ZERO)
            for r in range(4)]
    return beta, u0 / (e0 * e0.sqrt()), sum(u) / (sum(e) * sum(e).sqrt())


def certificar_sinal(beta, nivel=0, indice=0):
    if all(b > 0 for b in beta):
        return [(nivel, indice, "positivo", beta)]
    if all(b < 0 for b in beta):
        return [(nivel, indice, "negativo", beta)]
    if nivel >= 20 or all(b.is_zero() for b in beta):
        return [(nivel, indice, "indecidido", beta)]
    b0, b1, b2, b3 = beta
    l, m, r = (b0+b1)/2, (b1+b2)/2, (b2+b3)/2
    ll, rr = (l+m)/2, (m+r)/2
    meio = (ll+rr)/2
    return (certificar_sinal([b0, l, ll, meio], nivel+1, 2*indice)
            + certificar_sinal([meio, rr, r, b3], nivel+1, 2*indice+1))


def certificar(p):
    n = len(p)
    logs = [arb(pi).log() for pi in p]
    gaps = [pi-ant for pi, ant in zip(p, [1] + p[:-1])]
    x = [g / logp for g, logp in zip(gaps, logs)]
    c = [UM / (arb(pi).sqrt()+1) for pi in p]
    c2 = [ci**2 for ci in c]
    termos, pares = geometria(p, c)
    quebras = [(PISO - UM) / xi for xi in x]
    indices = []
    for i, q in enumerate(quebras):
        if q > INICIO and q < FIM:
            indices.append(i)
        else:
            exigir(q < INICIO or q > FIM, "Quebra indecidida em uma ponta")
    # A chave apenas sugere a ordem. A comparação posterior a demonstra.
    indices.sort(key=lambda i: float(quebras[i].mid()))
    limites = [INICIO] + [quebras[i] for i in indices] + [FIM]
    exigir(all(a < b for a, b in zip(limites, limites[1:])), "Ordem das quebras indecidida")
    sinais_endpoint = [11*g - 19*lp for g, lp in zip(gaps, logs)]
    exigir(all(s > 0 or s < 0 for s in sinais_endpoint), "Igualdade no piso da ponta esquerda")
    no_inicio = sum(s > 0 for s in sinais_endpoint)
    exigir(no_inicio == len(indices), "Numero de modos no piso difere do numero de quebras")
    pontos, medidas = {}, {}
    for nome, k in (("-11/20", INICIO), ("-1/2", -UM/2), ("0", FIM)):
        r, ocupacao = ponto(k, x, c2, termos)
        pontos[nome] = r
        medidas[nome] = {"R": bola(r), "no_piso_inclusive": ocupacao}
    exigir(medidas["-11/20"]["no_piso_inclusive"] == no_inicio, "Recontagem da ponta esquerda")
    exigir(medidas["0"]["no_piso_inclusive"] == 0, "Recontagem da ponta direita")
    trechos, positivos, nfolhas = [], [], 0
    anterior = pontos["-11/20"]
    for t, (a, b) in enumerate(zip(limites, limites[1:])):
        meio = (a + b) / 2
        exigir(all(meio > q or meio < q for q in quebras), "Ramo indecidido")
        livre = [meio > q for q in quebras]
        ocupacao = n - sum(livre)
        exigir(ocupacao == no_inicio - t, "Evolucao da contagem de piso")
        beta, ra, rb = coeficientes_t(a, b-a, livre, x, c2, termos)
        exigir(ra.overlaps(anterior), "Recomposicao no ponto de quebra")
        anterior = rb
        folhas = certificar_sinal(beta)
        nfolhas += len(folhas)
        reg = {"k_esquerda": bola(a), "k_direita": bola(b), "no_piso_no_aberto": ocupacao,
               "no_piso_na_esquerda": ocupacao + int(t > 0), "no_piso_na_direita": ocupacao,
               "primo_que_deixa_piso_na_direita": p[indices[t]] if t < len(indices) else None,
               "D_Bernstein": [bola(v) for v in beta], "sinal": folhas[0][2] if len(folhas)==1 else "refinado"}
        if len(folhas) > 1:
            reg["refinamento"] = [{"nivel": nv, "indice": ix, "sinal": sig,
                                    "D_Bernstein": [bola(v) for v in vs]} for nv, ix, sig, vs in folhas]
        for _, _, sig, vs in folhas:
            if sig == "positivo":
                positivos.extend(vs)
        trechos.append(reg)
    exigir(anterior.overlaps(pontos["0"]), "Recomposicao no ponto uniforme")
    resultado = {"N": n, "ultimo_primo": p[-1], "pares": pares, "pontos": medidas,
                 "R_0_menos_R_menos_11_20": bola(pontos["0"] - pontos["-11/20"]),
                 "quebras_interiores": len(indices), "trechos_do_piso": len(trechos),
                 "folhas_bernstein": nfolhas, "coeficientes_positivos": len(positivos),
                 "todos_D_positivos": len(positivos) == 4*nfolhas, "maximo_inclusivo_no_piso": no_inicio,
                 "passa_limite_inclusivo_20_por_cento": 5*no_inicio <= n, "trechos": trechos}
    if resultado["todos_D_positivos"]:
        d_inf = cota_inferior(positivos, 9)
        e_max = sum(c2, ZERO)
        resultado.update({"D_maior_que": d_inf, "R_derivada_maior_que":
                          cota_inferior([arb(d_inf)/(2*e_max**2*e_max.sqrt())], 7)})
    return resultado


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--saida", type=Path, default=PASTA/"CERTIFICADO.json")
    args = parser.parse_args()
    prefixo = primos(1000)
    resultado = {"metodo": "Polinomios em t=(k-a)/(b-a) e conversao da base de potencias para Bernstein",
                 "parametros": {"k": ["-11/20", "0"], "delta": "1/10", "piso": "1/20", "eta": "0",
                                "gap": "anterior, g_2=1", "amplitude": "max(1/20,1+k*g/log(p))/(sqrt(p)+1)"},
                 "software": {"python": sys.version.split()[0], "python_flint": flint.__version__,
                              "flint": flint.__FLINT_VERSION__, "bits_arb": ctx.prec},
                 "leitor_sha256": hash_bytes(Path(__file__).read_bytes()),
                 "plano_sha256": hash_bytes((PASTA/"PLANO.md").read_bytes()),
                 "prefixos": [certificar(prefixo[:n]) for n in (100, 500, 1000)]}
    args.saida.write_bytes((json.dumps(resultado, ensure_ascii=False, indent=2)+"\n").encode("utf-8"))
    for obj in resultado["prefixos"]:
        print({k: v for k, v in obj.items() if k != "trechos"})


if __name__ == "__main__":
    main()
