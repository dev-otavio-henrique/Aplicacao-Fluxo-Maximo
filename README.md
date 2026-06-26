# Fluxo Máximo: Maracanã → Destinos do Rio de Janeiro

Projeto acadêmico desenvolvido para a disciplina **Algoritmos em Grafos** do CEFET-RJ (2026).

Aplica o algoritmo de **Ford-Fulkerson** sobre a malha viária real do Rio de Janeiro (dados OpenStreetMap) para calcular o fluxo máximo de veículos saindo do Maracanã após eventos, identificando os gargalos da rede por meio do **Teorema Max-Flow Min-Cut**.

---

## Cenários

| Arquivo | Origem | Destino | Modelagem da Super-Fonte |
|---|---|---|---|
| `fluxo_maracana_bandeira_cenario1.py` | Maracanã | Praça da Bandeira | 4 portões fixos |
| `fluxo_maracana_central_cenario2.py` | Maracanã | Central do Brasil | 4 portões fixos |
| `fluxo_maracana_bandeira_cenario3.py` | Maracanã | Praça da Bandeira | Super-Fonte difusa (raio 400m) |
| `fluxo_maracana_central_cenario4.py` | Maracanã | Central do Brasil | Super-Fonte difusa (raio 400m) |

Os cenários 1 e 2 usam os 4 portões reais do estádio como nós de origem. Os cenários 3 e 4 substituem os portões por uma **Super-Fonte difusa**: todos os nós OSM dentro de um raio de 400m do centro do Maracanã, o que desloca o corte mínimo para fora da vizinhança imediata do estádio e revela os gargalos reais do corredor viário.

---

## Pré-requisitos

- **Python 3.9 ou superior**
- Conexão com a internet (o grafo viário é baixado do OpenStreetMap em tempo de execução)

---

## Instalação das dependências

Recomenda-se o uso de um ambiente virtual para isolar as dependências do projeto.

### Criando e ativando o ambiente virtual

```bash
# Criar o ambiente
python -m venv venv

# Ativar — Linux / macOS
source venv/bin/activate

# Ativar — Windows
venv\Scripts\activate
```

### Instalando as bibliotecas

```bash
pip install osmnx matplotlib numpy
```

| Biblioteca | Uso no projeto |
|---|---|
| `osmnx` | Download e manipulação do grafo viário via OpenStreetMap |
| `matplotlib` | Geração dos mapas e do painel lateral com os gargalos |
| `numpy` | Operações numéricas auxiliares |

> **Nota:** `collections`, `time`, `sys` e `math` são módulos da biblioteca padrão do Python — não precisam ser instalados.

### Versões recomendadas (caso ocorra incompatibilidade)

```bash
pip install "osmnx>=1.9" "matplotlib>=3.7" "numpy>=1.24"
```

---

## Como executar

Cada cenário é um script independente. Execute o desejado diretamente pelo terminal:

```bash
# Cenário 1 — Bandeira, portões fixos
python fluxo_maracana_bandeira_cenario1.py

# Cenário 2 — Central do Brasil, portões fixos
python fluxo_maracana_central_cenario2.py

# Cenário 3 — Bandeira, Super-Fonte difusa
python fluxo_maracana_bandeira_cenario3.py

# Cenário 4 — Central do Brasil, Super-Fonte difusa
python fluxo_maracana_central_cenario4.py
```

### O que acontece ao executar

1. **Download da malha viária** — o grafo é baixado do OpenStreetMap. Pode levar de alguns segundos a alguns minutos dependendo da conexão e do tamanho da área (os cenários da Central usam raio de 6 km).
2. **Definição da Super-Fonte e do Super-Sumidouro** — nós de origem e destino são mapeados na rede.
3. **Execução do Ford-Fulkerson** — o algoritmo roda sobre o grafo e imprime o fluxo máximo, número de iterações e tempo de execução.
4. **Extração do corte mínimo** — as arestas gargalo são identificadas e listadas no terminal com nome da via, capacidade e link para o Google Maps.
5. **Geração do mapa** — uma janela com a visualização é exibida e a imagem é salva automaticamente na pasta atual.

### Saída esperada no terminal

```
╔══════════════════════════════════════════════════════════════╗
║  Fluxo Máximo: Maracanã → Praça da Bandeira               ║
║  Super-Fonte + Super-Sumidouro · Ford-Fulkerson · DFS     ║
║  Algoritmos em Grafos · CEFET-RJ · 2026                   ║
╚══════════════════════════════════════════════════════════════╝

[1/6] Baixando malha viária...
[2/6] Mapeando portões / definindo Super-Fonte...
[3/6] Definindo Super-Sumidouro...
[4/6] Construindo rede e executando Ford-Fulkerson...

      ┌──────────────────────────────────────────┐
      │ Fluxo máximo :     XX.XXX veíc/h         │
      │ Iterações    :         XX                 │
      │ Tempo        :      XX.XX ms              │
      └──────────────────────────────────────────┘

[5/6] Extraindo corte mínimo...
[6/6] Gerando visualização...
```

### Arquivos de saída gerados

| Cenário | Imagem salva |
|---|---|
| Cenário 1 | `fluxo_maracana_bandeira_cenario1_resultado.png` |
| Cenário 2 | `fluxo_maracana_central_cenario2_resultado.png` |
| Cenário 3 | `fluxo_maracana_bandeira_cenario3_resultado.png` |
| Cenário 4 | `fluxo_maracana_central_cenario4_resultado.png` |

---

## Estrutura do projeto

```
.
├── fluxo_maracana_bandeira_cenario1.py
├── fluxo_maracana_central_cenario2.py
├── fluxo_maracana_bandeira_cenario3.py
├── fluxo_maracana_central_cenario4.py
└── README.md
```

---

## Observações

- O primeiro download do grafo pode demorar mais; execuções seguintes na mesma sessão reutilizam dados já em memória.
- Os cenários com corredor mais longo (Central do Brasil, raio 6 km) tendem a ser mais lentos tanto no download quanto no Ford-Fulkerson.
- Em máquinas com pouca RAM, pode ser necessário reduzir o `RAIO_GRAFO` dentro do script para diminuir o tamanho do grafo baixado.
- O limite de recursão é ajustado automaticamente para `100.000` via `sys.setrecursionlimit` — não é necessária nenhuma configuração adicional.
