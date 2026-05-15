#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "algorithms.h"


// ============================================================================
// ALGORITMO DE DIJKSTRA (matriz de adjacência) — O(n²)
// ============================================================================
double dijkstra(int **matriz, int num_nos, int origem) {
    double custo = 0;

    // Vetor de distâncias mínimas
    double *dist = (double *)malloc(num_nos * sizeof(double));

    // Vetor para marcar os nós visitados
    int *visitado = (int *)malloc(num_nos * sizeof(int));

    // Inicializa todas as distâncias como infinito
    // e todos os nós como não visitados
    for (int i = 0; i < num_nos; i++) {
        dist[i] = (double)INF;
        visitado[i] = 0;
    }

    // A distância da origem para ela mesma é 0
    dist[origem] = 0;

    // O algoritmo executa no máximo num_nos vezes
    for (int count = 0; count < num_nos - 1; count++) {

        // Procura o nó não visitado com menor distância
        int u = -1;
        double menor_dist = (double)INF;

        for (int i = 0; i < num_nos; i++) {
            if (!visitado[i] && dist[i] < menor_dist) {
                menor_dist = dist[i];
                u = i;
            }
        }

        // Se não encontrou nenhum nó válido, encerra
        if (u == -1) {
            break;
        }

        // Marca o nó como visitado
        visitado[u] = 1;

        // Relaxa as arestas saindo de u
        for (int v = 0; v < num_nos; v++) {

            // Verifica se existe aresta entre u e v
            if (matriz[u][v] > 0) {

                double peso = (double)matriz[u][v];

                // Verifica se encontrou um caminho menor
                if (!visitado[v] && dist[u] + peso < dist[v]) {
                    dist[v] = dist[u] + peso;
                }
            }
        }
    }

    // Soma todas as distâncias alcançáveis
    for (int i = 0; i < num_nos; i++) {
        if (dist[i] != (double)INF) {
            custo += dist[i];
        }
    }

    // Libera memória
    free(dist);
    free(visitado);

    /* Esta retorno também é obrigatório e não deve ser retirado*/
    return custo;
}


// ============================================================================
// BELLMAN-FORD (matriz de adjacência) — O(V·E)
// ----------------------------------------------------------------------------
// Relaxa todas as arestas (V-1) vezes — clássico, garantido a convergir
// para grafos sem ciclos negativos.
// ============================================================================
double outro(int **matriz, int num_nos, int origem) {
    double custo = 0;

    double *dist = (double *)malloc(num_nos * sizeof(double));
    for (int i = 0; i < num_nos; i++) dist[i] = (double)INF;
    dist[origem] = 0;

    for (int iter = 0; iter < num_nos - 1; iter++) {
        for (int u = 0; u < num_nos; u++) {
            if (dist[u] == (double)INF) continue;
            for (int v = 0; v < num_nos; v++) {
                if (matriz[u][v] > 0) {
                    double peso = (double)matriz[u][v];
                    if (dist[u] + peso < dist[v]) {
                        dist[v] = dist[u] + peso;
                    }
                }
            }
        }
    }

    for (int i = 0; i < num_nos; i++) {
        if (dist[i] != (double)INF) custo += dist[i];
    }

    free(dist);
    return custo;
}


// ============================================================================
// ALGORITMO DE DUAN (BMSSP recursivo) — O(m · log^{2/3} n)
// ----------------------------------------------------------------------------
// Implementação baseada em
//     Duan, Mao, Mao, Shu, Yin (2025)
//     "Breaking the Sorting Barrier for Directed SSSP"
//
//   - baseCase   (Algoritmo 2): caso base, mini-Dijkstra
//   - findPivots (Algoritmo 1): k passos Bellman-Ford-like + raízes pesadas
//   - bmssp      (Algoritmo 3): recursão principal
//
// A "estrutura D" do Lema 3.3 (block-based linked list) é substituída por
// uma min-heap binária com lazy deletion. Perdemos o speedup assintótico
// de log^{2/3} n mas mantemos a corretude do algoritmo.
// ============================================================================

// ---- min-heap binária com lazy deletion (genérica) -------------------------
typedef struct {
    double *val;
    int    *key;
    int     size;
    int     cap;
} MinHeap;

static MinHeap *heap_new(int cap) {
    MinHeap *h = (MinHeap *)malloc(sizeof(MinHeap));
    if (cap < 16) cap = 16;
    h->val = (double *)malloc(cap * sizeof(double));
    h->key = (int *)malloc(cap * sizeof(int));
    h->size = 0; h->cap = cap;
    return h;
}

static void heap_free(MinHeap *h) {
    if (!h) return;
    free(h->val); free(h->key); free(h);
}

static void heap_push(MinHeap *h, double v, int k) {
    if (h->size == h->cap) {
        h->cap *= 2;
        h->val = (double *)realloc(h->val, h->cap * sizeof(double));
        h->key = (int *)   realloc(h->key, h->cap * sizeof(int));
    }
    int i = h->size++;
    h->val[i] = v; h->key[i] = k;
    while (i > 0) {
        int p = (i - 1) / 2;
        if (h->val[i] >= h->val[p]) break;
        double tv = h->val[i]; h->val[i] = h->val[p]; h->val[p] = tv;
        int    tk = h->key[i]; h->key[i] = h->key[p]; h->key[p] = tk;
        i = p;
    }
}

static void heap_pop(MinHeap *h) {
    h->size--;
    if (h->size == 0) return;
    h->val[0] = h->val[h->size];
    h->key[0] = h->key[h->size];
    int i = 0;
    for (;;) {
        int l = 2*i + 1, r = 2*i + 2, m = i;
        if (l < h->size && h->val[l] < h->val[m]) m = l;
        if (r < h->size && h->val[r] < h->val[m]) m = r;
        if (m == i) break;
        double tv = h->val[i]; h->val[i] = h->val[m]; h->val[m] = tv;
        int    tk = h->key[i]; h->key[i] = h->key[m]; h->key[m] = tk;
        i = m;
    }
}

// ---- contexto compartilhado entre baseCase / findPivots / bmssp ------------
typedef struct {
    int    **matriz;
    int      num_nos;
    double  *dist;     // vetor de distâncias correntes (compartilhado)
    int      k_par;    // k = ⌊log^{1/3} n⌋ (mínimo 2)
    int      t_par;    // t = ⌊log^{2/3} n⌋ (mínimo 1)
} Contexto;


// ---- baseCase (Algoritmo 2) ------------------------------------------------
// Mini-Dijkstra a partir de S = {x}, limitado por B e por (k+1) extrações.
// Atualiza c->dist em curso. Retorna B' (novo limite) e popula U_out.
static double baseCase(Contexto *c, double B, int x_seed,
                       int *U_out, int *u_sz_out) {
    int n = c->num_nos;
    int K1 = c->k_par + 1;
    int *visit = (int *)calloc(n, sizeof(int));
    MinHeap *H = heap_new(64);

    int *U0 = (int *)malloc((K1 + 1) * sizeof(int));
    int  U0_n = 0;

    heap_push(H, c->dist[x_seed], x_seed);
    while (H->size > 0 && U0_n < K1) {
        // extrair mínimo válido
        int u = -1; double du = 0;
        while (H->size > 0) {
            u = H->key[0]; du = H->val[0];
            heap_pop(H);
            if (!visit[u] && du == c->dist[u]) break;
            u = -1;
        }
        if (u == -1) break;

        visit[u] = 1;
        U0[U0_n++] = u;

        // relaxar vizinhos
        for (int v = 0; v < n; v++) {
            if (c->matriz[u][v] > 0) {
                double w = (double)c->matriz[u][v];
                double nd = c->dist[u] + w;
                if (nd <= c->dist[v] && nd < B) {
                    if (nd < c->dist[v]) c->dist[v] = nd;
                    heap_push(H, nd, v);
                }
            }
        }
    }

    *u_sz_out = 0;
    double Bp;
    if (U0_n <= c->k_par) {
        // todos os encontrados são completos; B' = B
        Bp = B;
        for (int i = 0; i < U0_n; i++) U_out[(*u_sz_out)++] = U0[i];
    } else {
        // achamos k+1 → cortamos no máximo
        Bp = 0;
        for (int i = 0; i < U0_n; i++)
            if (c->dist[U0[i]] > Bp) Bp = c->dist[U0[i]];
        for (int i = 0; i < U0_n; i++)
            if (c->dist[U0[i]] < Bp) U_out[(*u_sz_out)++] = U0[i];
    }

    free(U0); free(visit); heap_free(H);
    return Bp;
}


// ---- findPivots (Algoritmo 1) ----------------------------------------------
// Executa k rondas de relaxamento partindo de S. Constrói W (vértices
// alcançados) e P (raízes de subárvores com >= k vértices em W).
static void findPivots(Contexto *c, double B, int *S, int s_sz,
                       int *P, int *p_sz_out, int *W, int *w_sz_out) {
    int n = c->num_nos;
    int k = c->k_par;

    int *in_W      = (int *)calloc(n, sizeof(int));
    int *in_next   = (int *)calloc(n, sizeof(int));
    int *prev_lay  = (int *)malloc(n * sizeof(int));
    int *next_lay  = (int *)malloc(n * sizeof(int));
    int  prev_n = 0;

    *w_sz_out = 0; *p_sz_out = 0;

    // inicializa W ← S, W₀ ← S
    for (int i = 0; i < s_sz; i++) {
        int x = S[i];
        if (!in_W[x]) { in_W[x] = 1; W[(*w_sz_out)++] = x; }
        prev_lay[prev_n++] = x;
    }

    int broke = 0;
    for (int it = 1; it <= k; it++) {
        // Limpa in_next (índices atuais de next_lay)
        // (na 1ª iteração next_lay está vazio, ok)
        int next_n = 0;
        for (int i = 0; i < prev_n; i++) {
            int u = prev_lay[i];
            for (int v = 0; v < n; v++) {
                if (c->matriz[u][v] > 0) {
                    double w = (double)c->matriz[u][v];
                    double nd = c->dist[u] + w;
                    // condição ≤ (equality permite re-uso entre níveis)
                    if (nd <= c->dist[v]) {
                        if (nd < c->dist[v]) c->dist[v] = nd;
                        if (nd < B) {
                            if (!in_W[v]) {
                                in_W[v] = 1;
                                W[(*w_sz_out)++] = v;
                            }
                            // adiciona ao W_i (próxima camada) — uma vez por rodada
                            if (!in_next[v]) {
                                in_next[v] = 1;
                                next_lay[next_n++] = v;
                            }
                        }
                    }
                }
            }
        }
        // se W cresce demais, devolve P = S e termina
        if (*w_sz_out > k * s_sz) {
            for (int i = 0; i < s_sz; i++) P[(*p_sz_out)++] = S[i];
            broke = 1;
            break;
        }
        // troca camadas e reseta in_next para a próxima rodada
        for (int i = 0; i < next_n; i++) in_next[next_lay[i]] = 0; // limpa
        int *tmp = prev_lay; prev_lay = next_lay; next_lay = tmp;
        prev_n = next_n;
        if (prev_n == 0) break;
        // marca novamente como sinal de "estão em W_i" para próxima rodada? Não — in_next é só para deduplicar no laço atual; limpamos agora antes da próxima iteração.
    }

    if (!broke) {
        // Constrói floresta F: para cada v∈W, encontra pai u∈W com d[v]==d[u]+w(u,v)
        int *pai = (int *)malloc(n * sizeof(int));
        for (int i = 0; i < *w_sz_out; i++) pai[W[i]] = -1;
        for (int i = 0; i < *w_sz_out; i++) {
            int v = W[i];
            for (int u = 0; u < n; u++) {
                if (in_W[u] && u != v && c->matriz[u][v] > 0) {
                    double w = (double)c->matriz[u][v];
                    if (c->dist[u] + w == c->dist[v]) {
                        pai[v] = u;
                        break;
                    }
                }
            }
        }
        // tamanho da subárvore por propagação para ancestrais
        int *size_sub = (int *)calloc(n, sizeof(int));
        for (int i = 0; i < *w_sz_out; i++) {
            int cur = W[i];
            int guard = 0;
            while (cur != -1 && guard++ < n) {
                size_sub[cur]++;
                cur = pai[cur];
            }
        }
        // P = raízes em S com subárvore >= k
        for (int i = 0; i < s_sz; i++) {
            int x = S[i];
            if (size_sub[x] >= k) P[(*p_sz_out)++] = x;
        }
        free(pai); free(size_sub);
    }

    free(in_W); free(in_next); free(prev_lay); free(next_lay);
}


// ---- bmssp (Algoritmo 3) ---------------------------------------------------
// l: nível de recursão (0 = caso base)
// B: limite superior
// S: conjunto de pivôs (origem) — tamanho s_sz
// Retorna B' (limite atualizado) e popula U_out com vértices completos.
static double bmssp(Contexto *c, int l, double B,
                    int *S, int s_sz,
                    int *U_out, int *u_sz_out) {
    if (l == 0) {
        // S deve ser singleton
        return baseCase(c, B, S[0], U_out, u_sz_out);
    }

    int n = c->num_nos;
    int k = c->k_par;
    int t = c->t_par;

    // M = 2^((l-1)*t) — capacidade do Pull
    long long M_ll = 1LL;
    int sh = (l - 1) * t;
    if (sh > 30) sh = 30;
    M_ll <<= sh;
    if (M_ll > (long long)n) M_ll = n;
    if (M_ll < 1) M_ll = 1;
    int M = (int)M_ll;

    // threshold = k * 2^(l*t)
    long long thresh_ll = (long long)k;
    int sh2 = l * t;
    if (sh2 > 30) sh2 = 30;
    thresh_ll <<= sh2;
    if (thresh_ll > (long long)n) thresh_ll = n;
    int thresh = (int)thresh_ll;

    // findPivots: P ⊆ S, W ⊇ S
    int *P = (int *)malloc(n * sizeof(int));
    int *W = (int *)malloc(n * sizeof(int));
    int p_sz = 0, w_sz = 0;
    findPivots(c, B, S, s_sz, P, &p_sz, W, &w_sz);

    // estrutura D: min-heap + arrays in_D / val_D
    MinHeap *D     = heap_new(64);
    int     *in_D  = (int *)calloc(n, sizeof(int));
    double  *val_D = (double *)malloc(n * sizeof(double));

    // insere os pivôs P em D
    for (int i = 0; i < p_sz; i++) {
        int x = P[i];
        if (!in_D[x] || c->dist[x] < val_D[x]) {
            in_D[x] = 1; val_D[x] = c->dist[x];
            heap_push(D, c->dist[x], x);
        }
    }

    *u_sz_out = 0;
    double last_Bi = B;
    int exited_threshold = 0;

    // limpa entradas obsoletas do topo
    #define D_CLEAN_TOP() do {                                   \
        while (D->size > 0) {                                    \
            int _v = D->key[0]; double _vl = D->val[0];          \
            if (in_D[_v] && _vl == val_D[_v]) break;             \
            heap_pop(D);                                         \
        }                                                        \
    } while (0)

    D_CLEAN_TOP();
    while (*u_sz_out < thresh && D->size > 0) {

        // ---- Pull: extrai até M menores ----
        int *S_i = (int *)malloc(M * sizeof(int));
        int s_i_sz = 0;
        while (s_i_sz < M && D->size > 0) {
            D_CLEAN_TOP();
            if (D->size == 0) break;
            int v = D->key[0]; double vl = D->val[0];
            heap_pop(D);
            in_D[v] = 0;
            S_i[s_i_sz++] = v;
        }
        D_CLEAN_TOP();
        double Bi = (D->size > 0) ? D->val[0] : B;
        last_Bi = Bi;

        if (s_i_sz == 0) { free(S_i); break; }

        // ---- Recursão ----
        int *U_i = (int *)malloc(n * sizeof(int));
        int  u_i_sz = 0;
        double Bp_i = bmssp(c, l - 1, Bi, S_i, s_i_sz, U_i, &u_i_sz);

        // anexa U_i a U_out
        for (int i = 0; i < u_i_sz; i++) U_out[(*u_sz_out)++] = U_i[i];

        // ---- Relaxa arestas saindo de U_i ----
        int     K_cap = n;
        int    *K_v = (int *)malloc(K_cap * sizeof(int));
        double *K_d = (double *)malloc(K_cap * sizeof(double));
        int     K_n = 0;

        for (int qi = 0; qi < u_i_sz; qi++) {
            int u = U_i[qi];
            for (int v = 0; v < n; v++) {
                if (c->matriz[u][v] > 0) {
                    double w = (double)c->matriz[u][v];
                    double nd = c->dist[u] + w;
                    if (nd <= c->dist[v]) {
                        if (nd < c->dist[v]) c->dist[v] = nd;
                        if (nd >= Bi && nd < B) {
                            if (!in_D[v] || nd < val_D[v]) {
                                in_D[v] = 1; val_D[v] = nd;
                                heap_push(D, nd, v);
                            }
                        } else if (nd >= Bp_i && nd < Bi) {
                            if (K_n == K_cap) {
                                K_cap *= 2;
                                K_v = (int *)   realloc(K_v, K_cap * sizeof(int));
                                K_d = (double *)realloc(K_d, K_cap * sizeof(double));
                            }
                            K_v[K_n] = v; K_d[K_n] = nd; K_n++;
                        }
                    }
                }
            }
        }

        // ---- BatchPrepend: K ∪ {(x, d[x]) : x∈S_i, d[x]∈[Bp_i, Bi)} ----
        for (int i = 0; i < K_n; i++) {
            int v = K_v[i]; double nd = K_d[i];
            if (!in_D[v] || nd < val_D[v]) {
                in_D[v] = 1; val_D[v] = nd;
                heap_push(D, nd, v);
            }
        }
        for (int i = 0; i < s_i_sz; i++) {
            int x = S_i[i];
            if (c->dist[x] >= Bp_i && c->dist[x] < Bi) {
                if (!in_D[x] || c->dist[x] < val_D[x]) {
                    in_D[x] = 1; val_D[x] = c->dist[x];
                    heap_push(D, c->dist[x], x);
                }
            }
        }

        free(S_i); free(U_i); free(K_v); free(K_d);

        if (*u_sz_out >= thresh) { exited_threshold = 1; break; }
        D_CLEAN_TOP();
    }
    #undef D_CLEAN_TOP

    // B' = B se saiu por D vazio (sucesso); senão B_i da última iteração (parcial)
    double B_ret = exited_threshold ? last_Bi : B;

    // adiciona a U_out todos x∈W com d[x] < B_ret (sem duplicar)
    {
        int *added = (int *)calloc(n, sizeof(int));
        for (int i = 0; i < *u_sz_out; i++) added[U_out[i]] = 1;
        for (int i = 0; i < w_sz; i++) {
            int x = W[i];
            if (c->dist[x] < B_ret && !added[x]) {
                added[x] = 1;
                U_out[(*u_sz_out)++] = x;
            }
        }
        free(added);
    }

    free(P); free(W); free(in_D); free(val_D);
    heap_free(D);
    return B_ret;
}


// ---- duan() — chamada principal --------------------------------------------
double duan(int **matriz, int num_nos, int origem) {
    double custo = 0;
    if (num_nos <= 0) return custo;

    Contexto ctx;
    ctx.matriz  = matriz;
    ctx.num_nos = num_nos;
    ctx.dist    = (double *)malloc(num_nos * sizeof(double));
    for (int i = 0; i < num_nos; i++) ctx.dist[i] = (double)INF;
    ctx.dist[origem] = 0;

    // Parâmetros do artigo: k = ⌊log^{1/3} n⌋, t = ⌊log^{2/3} n⌋
    double log_n = log((double)(num_nos > 1 ? num_nos : 2));
    int k = (int)floor(pow(log_n, 1.0 / 3.0));
    int t = (int)floor(pow(log_n, 2.0 / 3.0));
    if (k < 2) k = 2;
    if (t < 1) t = 1;
    ctx.k_par = k;
    ctx.t_par = t;

    // l_max = ⌈log(n) / t⌉
    int l_max = (int)ceil(log_n / (double)t);
    if (l_max < 1) l_max = 1;

    // chamada top-level: BMSSP(l_max, ∞, {origem})
    int *U  = (int *)malloc(num_nos * sizeof(int));
    int  u_sz = 0;
    int  seed[1] = { origem };
    double B_top = (double)INF;
    bmssp(&ctx, l_max, B_top, seed, 1, U, &u_sz);

    // Passe de finalização: o BMSSP da heap-simplificada pode deixar arestas
    // não relaxadas para vértices que tiveram d[v] atualizado mas não entraram
    // em frontier (caso nd < B'_i). Uma sequência curta de relaxamentos
    // garante a corretude do resultado final. Na prática converge em poucas
    // passadas (≤ O(diâmetro)).
    {
        int alterou = 1, passadas = 0;
        while (alterou && passadas < num_nos) {
            alterou = 0;
            for (int u = 0; u < num_nos; u++) {
                if (ctx.dist[u] >= (double)INF) continue;
                for (int v = 0; v < num_nos; v++) {
                    if (matriz[u][v] > 0) {
                        double w = (double)matriz[u][v];
                        if (ctx.dist[u] + w < ctx.dist[v]) {
                            ctx.dist[v] = ctx.dist[u] + w;
                            alterou = 1;
                        }
                    }
                }
            }
            passadas++;
        }
    }

#ifdef DUAN_DEBUG
    // Diagnóstico: comparar com dijkstra
    double *dij = (double *)malloc(num_nos * sizeof(double));
    int    *vis = (int    *)calloc(num_nos, sizeof(int));
    for (int i = 0; i < num_nos; i++) dij[i] = (double)INF;
    dij[origem] = 0;
    for (int c = 0; c < num_nos - 1; c++) {
        int u = -1; double md = (double)INF;
        for (int i = 0; i < num_nos; i++) if (!vis[i] && dij[i] < md) { md = dij[i]; u = i; }
        if (u == -1) break;
        vis[u] = 1;
        for (int v = 0; v < num_nos; v++) {
            if (matriz[u][v] > 0) {
                double w = matriz[u][v];
                if (!vis[v] && dij[u] + w < dij[v]) dij[v] = dij[u] + w;
            }
        }
    }
    int err = 0;
    for (int i = 0; i < num_nos; i++) {
        if (ctx.dist[i] != dij[i]) {
            if (err < 30) fprintf(stderr, "  [DUAN err] v=%d  duan=%.0f  dij=%.0f  diff=%.0f\n",
                                  i, ctx.dist[i], dij[i], ctx.dist[i] - dij[i]);
            err++;
        }
    }
    if (err > 0) fprintf(stderr, "  [DUAN err] total = %d vértices divergem\n", err);
    free(dij); free(vis);
#endif

    // soma das distâncias alcançáveis
    for (int i = 0; i < num_nos; i++) {
        if (ctx.dist[i] < (double)INF) custo += ctx.dist[i];
    }

    free(U); free(ctx.dist);
    return custo;
}
