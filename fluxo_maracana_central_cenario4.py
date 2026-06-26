"""
Fluxo Máximo: Maracanã → Central do Brasil
================================================================
CEFET-RJ · Algoritmos em Grafos · 2026

MODELAGEM:
  Super-Fonte S   → todos os nós OSM num raio de 400m do Maracanã
                    (Super-Fonte difusa — cap. artificial nas arestas S→v)
  Super-Sumidouro T → todos os nós OSM num raio de 400m da Central
                      do Brasil (cap. artificial nas arestas T→t)

POR QUE SUPER-SUMIDOURO?
  Um único nó de destino em mapa OSM dirigido tem poucos predecessores
  diretos → o algoritmo encontra um corte trivial com 1-2 arestas
  coladas ao destino. Usar um conjunto de nós como sumidouro faz o
  fluxo poder chegar pela área inteira de destino, e o corte mínimo
  emerge onde as rotas REALMENTE se estreitam (meio do percurso).

ROTAS PARALELAS MODELADAS (Maracanã → Central do Brasil):
  A: Portão Norte → Radial Oeste → Av. Paulo de Frontin → Central
  B: Portão Leste → Av. Maracanã → Av. Professor Manoel de Abreu → Central
  C: Portão Sul   → Blvd. 28 Setembro → Av. Presidente Vargas → Central
"""

import osmnx as ox
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import numpy as np
from collections import deque
import time, sys, math

sys.setrecursionlimit(100000)


# ══════════════════════════════════════════════════════════════
# AUXILIARES
# ══════════════════════════════════════════════════════════════

def haversine(lat1, lon1, lat2, lon2):
    R = 6371000
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    a = math.sin(math.radians(lat2-lat1)/2)**2 + \
        math.cos(phi1)*math.cos(phi2)*math.sin(math.radians(lon2-lon1)/2)**2
    return R * 2 * math.asin(math.sqrt(a))


def encontrar_no_mais_proximo(G_osm, lon, lat):
    melhor_no, melhor_dist = None, float('inf')
    for no, d in G_osm.nodes(data=True):
        dist = (d['y']-lat)**2 + (d['x']-lon)**2
        if dist < melhor_dist:
            melhor_dist, melhor_no = dist, no
    return melhor_no


def nos_dentro_do_raio(G_osm, lat_centro, lon_centro, raio_m):
    """Retorna todos os nós OSM dentro de raio_m metros do ponto dado."""
    resultado = []
    for no, d in G_osm.nodes(data=True):
        if haversine(lat_centro, lon_centro, d['y'], d['x']) <= raio_m:
            resultado.append(no)
    return resultado


# ══════════════════════════════════════════════════════════════
# ESTRUTURA DE FLUXO
# ══════════════════════════════════════════════════════════════

class Aresta:
    def __init__(self, destino, capacidade, idx_reversa):
        self.destino = destino
        self.capacidade = capacidade
        self.fluxo = 0
        self.idx_reversa = idx_reversa

    @property
    def cap_residual(self):
        return self.capacidade - self.fluxo


class RedeDeFluxo:
    def __init__(self, n):
        self.n = n
        self.graph = [[] for _ in range(n)]

    def adicionar_aresta(self, u, v, cap):
        self.graph[u].append(Aresta(v, cap, len(self.graph[v])))
        self.graph[v].append(Aresta(u, 0,   len(self.graph[u]) - 1))

    def _dfs(self, u, t, vis, bot):
        if u == t:
            return bot
        vis.add(u)
        for a in self.graph[u]:
            if a.destino not in vis and a.cap_residual > 0:
                env = self._dfs(a.destino, t, vis, min(bot, a.cap_residual))
                if env > 0:
                    a.fluxo += env
                    self.graph[a.destino][a.idx_reversa].fluxo -= env
                    return env
        return 0

    def ford_fulkerson(self, s, t):
        total, itr, t0 = 0, 0, time.perf_counter()
        while True:
            env = self._dfs(s, t, set(), float('inf'))
            if env == 0:
                break
            total += env
            itr += 1
        return total, itr, time.perf_counter() - t0

    def lado_S(self, s):
        """BFS no residual: retorna conjunto de vértices alcançáveis a partir de s."""
        vis = {s}
        fila = deque([s])
        while fila:
            u = fila.popleft()
            for a in self.graph[u]:
                if a.destino not in vis and a.cap_residual > 0:
                    vis.add(a.destino)
                    fila.append(a.destino)
        return vis


# ══════════════════════════════════════════════════════════════
# CAPACIDADES VIÁRIAS (HCM)
# ══════════════════════════════════════════════════════════════

CAP_FAIXA = {
    'motorway':2200,'motorway_link':1800,'trunk':1800,'trunk_link':1500,
    'primary':1500,'primary_link':1300,'secondary':1200,'secondary_link':1000,
    'tertiary':900,'tertiary_link':800,'residential':600,'unclassified':600,
    'service':300,'living_street':400,
}
FAIXAS_PAD = {
    'motorway':3,'motorway_link':2,'trunk':2,'trunk_link':2,
    'primary':2,'primary_link':1,'secondary':2,'secondary_link':1,
    'tertiary':1,'tertiary_link':1,'residential':1,'unclassified':1,
    'service':1,'living_street':1,
}

def capacidade(dados):
    tp = dados.get('highway','residential')
    if isinstance(tp, list): tp = tp[0]
    fx = dados.get('lanes', None)
    if fx is not None:
        try: fx = int(fx[0] if isinstance(fx,list) else fx)
        except: fx = None
    if fx is None: fx = FAIXAS_PAD.get(tp, 1)
    return CAP_FAIXA.get(tp, 600) * fx

def nome_rua(dados):
    n = dados.get('name')
    if n: return (" / ".join(n) if isinstance(n,list) else n)
    r = dados.get('ref')
    if r: return "Via " + (" / ".join(r) if isinstance(r,list) else r)
    tp = dados.get('highway','?')
    if isinstance(tp,list): tp=tp[0]
    return f"({'rampa' if tp.endswith('_link') else 'via'} sem nome — {tp})"


# ══════════════════════════════════════════════════════════════
# CONSTRUÇÃO DA REDE
# ══════════════════════════════════════════════════════════════

def construir_rede(G_osm, nos_fontes, nos_sumidouros):
    """
    nos_fontes    : lista de IDs OSM → ligados ao Super-Fonte S
    nos_sumidouros: lista de IDs OSM → ligados ao Super-Sumidouro T
    Retorna (rede, no_para_idx, idx_para_no, dados_arestas, idx_S, idx_T)
    """
    nos = list(G_osm.nodes())
    n2i = {n:i for i,n in enumerate(nos)}
    i2n = {i:n for i,n in enumerate(nos)}

    N = len(nos)
    idx_S = N        # Super-Fonte
    idx_T = N + 1    # Super-Sumidouro

    rede = RedeDeFluxo(N + 2)

    # Arestas reais do OSM
    agg = {}
    for u, v, _, d in G_osm.edges(keys=True, data=True):
        cap = capacidade(d)
        nm  = nome_rua(d)
        if (u,v) not in agg:
            agg[(u,v)] = {'cap':0,'nomes':set(),'n':0}
        agg[(u,v)]['cap'] += cap
        agg[(u,v)]['nomes'].add(nm)
        agg[(u,v)]['n'] += 1

    dados_arestas = {}
    for (u,v), info in agg.items():
        rede.adicionar_aresta(n2i[u], n2i[v], info['cap'])
        nms = sorted(info['nomes'])
        nome = " + ".join(nms)
        if info['n'] > 1 and len(nms) == 1:
            nome = f"{nms[0]} ({info['n']} faixas)"
        dados_arestas[(u,v)] = {'cap': info['cap'], 'nome': nome}

    INF = 10**9
    # Super-Fonte → cada portão
    for no in nos_fontes:
        rede.adicionar_aresta(idx_S, n2i[no], INF)
    # Cada nó da área de destino → Super-Sumidouro
    for no in nos_sumidouros:
        rede.adicionar_aresta(n2i[no], idx_T, INF)

    return rede, n2i, i2n, dados_arestas, idx_S, idx_T


def extrair_corte(rede, s, i2n, dados_arestas, idx_S, idx_T):
    """
    Corte mínimo = arestas REAIS (não artificiais) que saem do lado S
    e entram no lado T no grafo residual final.
    """
    S = rede.lado_S(s)
    corte = []
    artificiais = {idx_S, idx_T}
    for u_i in S:
        if u_i in artificiais: continue
        for ar in rede.graph[u_i]:
            v_i = ar.destino
            if v_i in artificiais: continue
            if v_i not in S and ar.capacidade > 0:
                u_osm = i2n.get(u_i)
                v_osm = i2n.get(v_i)
                if u_osm is None or v_osm is None: continue
                info = dados_arestas.get((u_osm,v_osm),
                           {'cap': ar.capacidade, 'nome':'(desconhecida)'})
                corte.append({'u':u_osm,'v':v_osm,
                              'capacidade':info['cap'],'nome':info['nome']})
    return corte, S


# ══════════════════════════════════════════════════════════════
# VISUALIZAÇÃO
# ══════════════════════════════════════════════════════════════

def visualizar(G_osm, nos_fontes, nos_sumidouros_osm, corte, lado_S_idx,
               fluxo_max, itr, tempo, nome_destino, n2i):

    lado_S_osm = {i2n for i2n, idx in [(no, n2i[no]) for no in G_osm.nodes()
                  if n2i[no] in lado_S_idx]}
    # Reconstroi com os IDs OSM
    lado_S_osm = set()
    for no_osm in G_osm.nodes():
        if n2i[no_osm] in lado_S_idx:
            lado_S_osm.add(no_osm)

    corte_ord = sorted(corte, key=lambda c: -c['capacidade'])
    corte_set = {(c['u'],c['v']) for c in corte_ord}

    fig, (ax_m, ax_l) = plt.subplots(
        1, 2, figsize=(22, 13), gridspec_kw={'width_ratios': [3, 1.2]}
    )
    fig.patch.set_facecolor('#f4f4f4')
    fig.suptitle(
        f'Fluxo Máximo: Maracanã → {nome_destino}\n'
        f'Ford-Fulkerson · Fluxo máximo = {fluxo_max:,.0f} veíc/h · '
        f'{itr} iterações · {tempo*1000:.1f} ms',
        fontsize=14, fontweight='bold', y=0.985
    )

    # Cores das arestas
    cores, larg = [], []
    for u, v in G_osm.edges():
        if (u,v) in corte_set:
            cores.append('#e74c3c'); larg.append(5.5)   # VERMELHO = gargalo
        elif u in lado_S_osm and v in lado_S_osm:
            cores.append('#27ae60'); larg.append(0.8)   # verde = lado S
        elif u not in lado_S_osm and v not in lado_S_osm:
            cores.append('#2980b9'); larg.append(0.8)   # azul = lado T
        else:
            cores.append('#bdc3c7'); larg.append(0.4)   # cinza = fronteira

    ox.plot_graph(G_osm, ax=ax_m, edge_color=cores, edge_linewidth=larg,
                  node_size=0, bgcolor='#fdfefe', show=False, close=False)

    # Nós por partição
    xs_S,ys_S,xs_T,ys_T = [],[],[],[]
    for no in G_osm.nodes():
        x,y = G_osm.nodes[no]['x'], G_osm.nodes[no]['y']
        (xs_S if no in lado_S_osm else xs_T).append(x)
        (ys_S if no in lado_S_osm else ys_T).append(y)
    ax_m.scatter(xs_S,ys_S,c='#a9dfbf',s=5,zorder=2,alpha=0.6)
    ax_m.scatter(xs_T,ys_T,c='#aed6f1',s=5,zorder=2,alpha=0.6)

    # Rótulos das arestas de corte: texto SEM círculo, ao lado da aresta
    letras = "ABCDEFGHIJKLMNOP"
    for i, c in enumerate(corte_ord):
        mx = (G_osm.nodes[c['u']]['x'] + G_osm.nodes[c['v']]['x']) / 2
        my = (G_osm.nodes[c['u']]['y'] + G_osm.nodes[c['v']]['y']) / 2
        rot = letras[i] if i < len(letras) else str(i+1)
        ax_m.annotate(
            rot, xy=(mx, my), xytext=(mx+0.0012, my+0.0005),
            fontsize=11, fontweight='bold', color='#922b21',
            ha='left', va='bottom', zorder=9,
            arrowprops=dict(arrowstyle='-', color='#922b21',
                            lw=0.8, shrinkA=0, shrinkB=0),
        )

    # Marcadores da fonte (Super-Fonte) e do destino (Super-Sumidouro)
    # Adaptativo: poucos nós (Cenário 1/2, ex: 4 portões) → estrela
    # individual por nó. Muitos nós (Cenário 3/4, raio difuso) → nuvem
    # de pontos + centróide em destaque, igual ao padrão já usado para
    # o super-sumidouro — evita poluir o mapa com dezenas de estrelas.
    if len(nos_fontes) <= 6:
        for no in nos_fontes:
            ax_m.scatter(G_osm.nodes[no]['x'], G_osm.nodes[no]['y'],
                         c='#27ae60', s=420, marker='*', zorder=10,
                         edgecolors='black', linewidths=0.8)
    else:
        xs_s = [G_osm.nodes[n]['x'] for n in nos_fontes]
        ys_s = [G_osm.nodes[n]['y'] for n in nos_fontes]
        ax_m.scatter(xs_s, ys_s, c='#27ae60', s=30, marker='o',
                     zorder=9, alpha=0.8, edgecolors='#196f3d', linewidths=0.4)
        cx_s, cy_s = sum(xs_s)/len(xs_s), sum(ys_s)/len(ys_s)
        ax_m.scatter(cx_s, cy_s, c='#27ae60', s=420, marker='*', zorder=11,
                     edgecolors='black', linewidths=1.0)

    # Mostrar área do super-sumidouro (todos os nós)
    xs_t = [G_osm.nodes[n]['x'] for n in nos_sumidouros_osm]
    ys_t = [G_osm.nodes[n]['y'] for n in nos_sumidouros_osm]
    if xs_t:
        ax_m.scatter(xs_t, ys_t, c='#2980b9', s=30, marker='o',
                     zorder=9, alpha=0.8, edgecolors='#1a5276', linewidths=0.4)
        # Marcar centróide
        cx, cy = sum(xs_t)/len(xs_t), sum(ys_t)/len(ys_t)
        ax_m.scatter(cx, cy, c='#2980b9', s=300, marker='D', zorder=11,
                     edgecolors='black', linewidths=1.0)

    legendas = [
        mlines.Line2D([0],[0],marker='*',color='w',markerfacecolor='#27ae60',
                      markeredgecolor='black',markersize=17,
                      label=f'Maracanã — Super-Fonte ({len(nos_fontes)} nós)'),
        mlines.Line2D([0],[0],marker='D',color='w',markerfacecolor='#2980b9',
                      markeredgecolor='black',markersize=10,
                      label=f'Região de destino: {nome_destino} (Super-Sumidouro)'),
        mpatches.Patch(color='#e74c3c', label=f'Corte mínimo — gargalos ({len(corte)} trechos)'),
        mpatches.Patch(color='#a9dfbf', label='Partição S — alcançável pela Super-Fonte'),
        mpatches.Patch(color='#aed6f1', label='Partição T — do outro lado do corte'),
    ]
    ax_m.legend(handles=legendas, loc='upper left', fontsize=9, framealpha=0.92)
    ax_m.set_title('Malha viária — partições S/T · gargalos em vermelho com rótulo',
                   fontsize=11, pad=8)

    # Painel lateral
    ax_l.axis('off')
    ax_l.set_title('Ruas do Corte Mínimo', fontsize=12, fontweight='bold', pad=10)
    cap_total = sum(c['capacidade'] for c in corte_ord)
    ax_l.text(0,1,
        f"Total: {len(corte_ord)} trechos\n"
        f"Capacidade somada: {cap_total:,.0f} veíc/h\n"
        f"(= fluxo máximo — Teorema Max-Flow Min-Cut ✓)\n",
        fontsize=9.5, va='top', ha='left',
        transform=ax_l.transAxes, fontweight='bold', color='#2c3e50')

    y = 0.84
    for i, c in enumerate(corte_ord):
        lm = (G_osm.nodes[c['u']]['y']+G_osm.nodes[c['v']]['y'])/2
        lnm= (G_osm.nodes[c['u']]['x']+G_osm.nodes[c['v']]['x'])/2
        rot = letras[i] if i < len(letras) else str(i+1)
        ax_l.text(0, y,
            f"[{rot}] {c['nome']}\n"
            f"    capacidade: {c['capacidade']:,.0f} veíc/h\n"
            f"    coord: {lm:.5f}, {lnm:.5f}",
            fontsize=8.4, va='top', ha='left',
            transform=ax_l.transAxes,
            color='#922b21' if i==0 else '#34495e')
        y -= 0.13
        if y < 0.02:
            ax_l.text(0, y, "(...)", fontsize=8.5, transform=ax_l.transAxes)
            break

    plt.tight_layout(rect=[0,0,1,0.94])
    fname = 'fluxo_maracana_central_cenario4_resultado.png'
    plt.savefig(fname, dpi=150, bbox_inches='tight', facecolor=fig.get_facecolor())
    print(f"\nFigura salva: '{fname}'")
    plt.show()


# ══════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════

def main():
    print("╔" + "═"*62 + "╗")
    print("║  CENÁRIO 4: Maracanã (raio difuso) → Central do Brasil    ║")
    print("║  Super-Fonte difusa + Super-Sumidouro · Ford-Fulkerson    ║")
    print("║  Algoritmos em Grafos · CEFET-RJ · 2026                   ║")
    print("╚" + "═"*62 + "╝")

    # ── Portões do Maracanã (referência histórica — Cenário 1) ─────
    # Não são mais usados diretamente para definir a Super-Fonte no
    # Cenário 4 (ver RAIO_FONTE abaixo), mas ficam aqui documentados
    # para referência/comparação com o cenário original.
    PORTOES = {
        'Norte (Radial Oeste)': (-22.9098, -43.2302),
        'Sul   (Eurico Rabelo)': (-22.9143, -43.2297),
        'Leste (Av. Maracanã)':  (-22.9121, -43.2268),
        'Oeste (Manoel de Abreu)': (-22.9121, -43.2333),
    }

    # ── Destino: Central do Brasil ──────────────────────────────
    # Super-Sumidouro = todos os nós dentro de 400m deste ponto
    # Isso garante que o fluxo pode chegar por QUALQUER rua da área
    # e o corte mínimo emerge onde as rotas realmente se estreitam
    DESTINO_LAT  = -22.9047
    DESTINO_LON  = -43.1803
    DESTINO_NOME = "Central do Brasil"
    RAIO_SUMIDOURO = 400   # metros — área de destino

    # ── Download do grafo ───────────────────────────────────────
    # Centro no Maracanã, raio 2500m — cobre todas as 3 rotas paralelas
    MARACANA_LAT = -22.9121
    MARACANA_LON = -43.2302
    CENTRAL_LAT  = -22.9047
    CENTRAL_LON  = -43.1803

    # Ponto médio do corredor Maracanã → Central
    CENTRO_LAT = (MARACANA_LAT + CENTRAL_LAT) / 2   # = -22.9084
    CENTRO_LON = (MARACANA_LON + CENTRAL_LON) / 2   # = -43.2053
    RAIO_GRAFO = 6000   # cobre ~6 km de corredor com margem

    print(f"\n[1/6] Baixando malha viária (corredor Maracanã↔Central, raio={RAIO_GRAFO}m)...")
    G = ox.graph_from_point((CENTRO_LAT, CENTRO_LON),
                            dist=RAIO_GRAFO, network_type='drive')
    print(f"      {len(G.nodes):,} nós · {len(G.edges):,} arestas")

    # ── Super-Fonte: raio difuso ao redor do Maracanã (CENÁRIO 4) ──
    # ALTERAÇÃO vs. Cenário 1: em vez de 4 portões específicos, usamos
    # TODOS os nós OSM dentro de RAIO_FONTE metros do centro do
    # estádio. Isso remove os portões da "zona de disputa" do corte
    # mínimo — eles passam a fazer parte da própria Super-Fonte —, e
    # força o algoritmo a encontrar o gargalo mais além, na malha
    # viária do entorno (não mais colado às portas do estádio).
    RAIO_FONTE = 400   # metros — mesmo raio usado no super-sumidouro,
                        # para manter a comparação entre cenários simétrica
    print(f"\n[2/6] Definindo Super-Fonte difusa (raio={RAIO_FONTE}m do Maracanã)...")
    nos_portoes = nos_dentro_do_raio(G, MARACANA_LAT, MARACANA_LON, RAIO_FONTE)
    print(f"      {len(nos_portoes)} nós OSM dentro do raio de {RAIO_FONTE}m do Maracanã")
    if not nos_portoes:
        print("      ERRO: nenhum nó no raio da fonte — aumente o raio ou verifique coordenadas.")
        return

    # ── Super-Sumidouro ─────────────────────────────────────────
    print(f"\n[3/6] Definindo Super-Sumidouro ({DESTINO_NOME}, raio={RAIO_SUMIDOURO}m)...")
    nos_dest = nos_dentro_do_raio(G, DESTINO_LAT, DESTINO_LON, RAIO_SUMIDOURO)
    print(f"      {len(nos_dest)} nós OSM dentro do raio de {RAIO_SUMIDOURO}m do destino")
    if not nos_dest:
        print("      ERRO: nenhum nó no raio de destino — aumente o raio ou verifique coordenadas.")
        return

    # Sanidade: verifica sobreposição entre a área da Super-Fonte
    # (raio do Maracanã) e a área do Super-Sumidouro (raio do destino).
    # Com raios maiores, listar nó por nó poluiria a saída — agregamos.
    sobreposicao = set(nos_portoes) & set(nos_dest)
    if sobreposicao:
        print(f"      AVISO: {len(sobreposicao)} nós aparecem em AMBAS as áreas "
              f"(fonte e destino) — reduza os raios ou verifique a distância "
              f"entre Maracanã e {DESTINO_NOME}.")

    # ── Rede e Ford-Fulkerson ────────────────────────────────────
    print("\n[4/6] Construindo rede e executando Ford-Fulkerson...")
    rede, n2i, i2n, dados_ar, idx_S, idx_T = construir_rede(G, nos_portoes, nos_dest)
    s, t = idx_S, idx_T

    fluxo_max, itr, tempo = rede.ford_fulkerson(s, t)
    print(f"\n      ┌──────────────────────────────────────────┐")
    print(f"      │ Fluxo máximo : {fluxo_max:>10,.0f} veíc/h       │")
    print(f"      │ Iterações    : {itr:>10,}                │")
    print(f"      │ Tempo        : {tempo*1000:>9.2f} ms              │")
    print(f"      └──────────────────────────────────────────┘")

    if fluxo_max == 0:
        print("\n      ERRO: fluxo = 0. Rede desconectada.")
        return

    # ── Corte mínimo ─────────────────────────────────────────────
    print("\n[5/6] Extraindo corte mínimo...")
    corte, S_idx = extrair_corte(rede, s, i2n, dados_ar, idx_S, idx_T)
    cap_corte = sum(c['capacidade'] for c in corte)

    nos_S = sum(1 for i in S_idx if i in i2n)
    nos_T = len(G.nodes) - nos_S
    print(f"\n      Trechos no corte   : {len(corte)}")
    print(f"      Capacidade do corte: {cap_corte:,.0f} veíc/h")
    print(f"      Fluxo máximo       : {fluxo_max:,.0f} veíc/h")
    print(f"      Teorema verificado : {'✓' if abs(cap_corte-fluxo_max)<1 else '✗ DIVERGÊNCIA'}")
    print(f"      Partição S: {nos_S} nós | Partição T: {nos_T} nós")

    print("\n      Ruas do corte mínimo:")
    letras = "ABCDEFGHIJKLMNOP"
    for i, c in enumerate(sorted(corte, key=lambda x:-x['capacidade'])):
        lm = (G.nodes[c['u']]['y']+G.nodes[c['v']]['y'])/2
        lnm= (G.nodes[c['u']]['x']+G.nodes[c['v']]['x'])/2
        rot = letras[i] if i < len(letras) else str(i+1)
        print(f"        [{rot}] {c['nome']:<50} {c['capacidade']:>7,.0f} veíc/h")
        print(f"              maps: https://www.google.com/maps?q={lm:.6f},{lnm:.6f}")

    # ── Visualização ──────────────────────────────────────────────
    print("\n[6/6] Gerando visualização...")
    visualizar(G, nos_portoes, nos_dest, corte, S_idx,
               fluxo_max, itr, tempo, DESTINO_NOME, n2i)
    print("\nAnálise concluída!")


if __name__ == "__main__":
    main()
