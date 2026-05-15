#!/usr/bin/env python3
"""
Orquestrador de experimentos: gera grafos com generator.py (Erdos-Renyi para
aleatório e Erdos-Renyi com p alta para denso), executa base.exe, coleta os
tempos de Dijkstra, Duan e Bellman-Ford e salva em results.json.
"""
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).parent
OUT = ROOT / "output"
OUT.mkdir(exist_ok=True)

# Topologias: (nome amigável, topology, lista_n, args_extras_por_n)
# Mantemos n até onde Bellman-Ford ainda termina em tempo razoável.
EXPERIMENTS = {
    "aleatorio": {
        "topology": "erdos",
        "sizes": [500, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500, 5000],
        "extra": lambda n: [0.01],  # p = 1% (esparso, mas conexo após retries)
    },
    "denso": {
        "topology": "erdos",
        "sizes": [500, 700, 900, 1100, 1300, 1500, 1700, 1900, 2100, 2500],
        "extra": lambda n: [0.7],   # p = 70%
    },
}

PYTHON = sys.executable

def gerar_grafo(topology, n, extra, destino: Path):
    cmd = [PYTHON, "generator.py", topology, str(n)] + [str(x) for x in extra]
    with destino.open("w") as f:
        proc = subprocess.run(cmd, cwd=ROOT, stdout=f, stderr=subprocess.PIPE, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"generator falhou: {proc.stderr}")

def parse_saida_base(saida: str):
    """Lê linhas 'Dijkstra: <custo> <tempo>'"""
    res = {}
    for linha in saida.strip().splitlines():
        m = re.match(r"^(Dijkstra|Duan|Outro):\s+([\d.e+-]+)\s+([\d.e+-]+)$", linha.strip())
        if m:
            algo = m.group(1).lower()
            res[algo] = {"custo": float(m.group(2)), "tempo": float(m.group(3))}
    return res

def rodar_base(arquivo_dat: Path):
    proc = subprocess.run(
        [str(ROOT / "base.exe"), str(arquivo_dat)],
        capture_output=True, text=True, cwd=ROOT,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"base.exe falhou: {proc.stderr}")
    return parse_saida_base(proc.stdout)

def main():
    resultados = {}
    for nome, cfg in EXPERIMENTS.items():
        print(f"\n=== Topologia: {nome} ({cfg['topology']}) ===", flush=True)
        resultados[nome] = []
        for n in cfg["sizes"]:
            dat = OUT / f"{nome}-{n}.dat"
            extra = cfg["extra"](n)
            print(f"  n={n} ... gerando", end=" ", flush=True)
            t0 = time.time()
            gerar_grafo(cfg["topology"], n, extra, dat)
            tgen = time.time() - t0
            print(f"({tgen:.2f}s) ... rodando", end=" ", flush=True)
            t0 = time.time()
            res = rodar_base(dat)
            trun = time.time() - t0
            # Calcula numero de arestas a partir da primeira linha do .dat
            with dat.open() as f:
                primeira = f.readline().split()
            m = int(primeira[1])
            entrada = {
                "n": n,
                "m": m,
                "arquivo": dat.name,
                "tempo_gerar": tgen,
                "tempo_total_exec": trun,
                "dijkstra": res.get("dijkstra"),
                "duan": res.get("duan"),
                "bellman_ford": res.get("outro"),
            }
            resultados[nome].append(entrada)
            print(f"OK (m={m}, dij={res['dijkstra']['tempo']:.3f}s, "
                  f"duan={res['duan']['tempo']:.3f}s, "
                  f"bf={res['outro']['tempo']:.3f}s)", flush=True)

    with (ROOT / "results.json").open("w", encoding="utf-8") as f:
        json.dump(resultados, f, indent=2, ensure_ascii=False)
    print("\nresults.json gravado.")

if __name__ == "__main__":
    main()
