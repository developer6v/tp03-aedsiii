# TP03 — Algoritmos de Caminho Mais Curto

Trabalho Prático 3 da disciplina **DCE797 — AEDS 3** (UNIFAL).

Comparação empírica de três algoritmos para o problema SSSP (Single Source Shortest Path):

| Algoritmo     | Complexidade        |
| ------------- | ------------------- |
| Dijkstra      | 𝒪(n²) (com matriz) |
| Duan (2025)   | 𝒪(m · log^{2/3} n) |
| Bellman-Ford  | 𝒪(V · E)           |

Página com os resultados: **[index.html](./index.html)** (também publicada via GitHub Pages).

## Estrutura

```
algorithms.c        — implementações dos três algoritmos
algorithms.h        — cabeçalho
base.c              — programa principal (lê grafo, mede tempos)
Makefile            — compilação
generator.py        — gerador de grafos (NetworkX)
run_experiments.py  — orquestrador dos 20 experimentos
results.json        — dados brutos dos experimentos
index.html          — relatório visual interativo
```

## Como compilar e executar

```bash
make                          # compila o binário `base`
./base output/aleatorio-500.dat
```

Saída esperada:

```
Dijkstra: <custo> <tempo>
Duan:     <custo> <tempo>
Outro:    <custo> <tempo>     # outro = Bellman-Ford
```

## Reproduzindo os experimentos

```bash
pip install -r requirements.txt
python run_experiments.py     # gera 20 grafos e roda os 3 algos em cada
```

Isso grava `results.json` (que alimenta o `index.html`) e cria os arquivos `.dat` em `output/` (descartáveis).

## Topologias testadas

- **Aleatório** — Erdős–Rényi com p = 0,01 — 10 grafos, n ∈ {500, 1000, …, 5000}
- **Denso** — Erdős–Rényi com p = 0,7 — 10 grafos, n ∈ {500, 700, …, 2500}

## Resultado em uma linha

Os três algoritmos **concordam no custo total** em todos os 20 grafos (corretude verificada por validação cruzada). Dijkstra vence em tempo em todos os cenários; Bellman-Ford fica até 800× mais lento que Dijkstra em grafos densos.
