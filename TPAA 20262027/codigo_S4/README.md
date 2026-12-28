# Missão S4 — subsistema propulsivo bipropelente (N2O4/MMH, 10 N)

TPAA 2026/27, Projeto Integrador, Grupo 10: Adriana Veloso, Diogo Matos, João Marques, Nuno Cardoso.

Este é o código do modelo do subsistema propulsivo da missão S4: trajetória com queimas finitas, desempenho do motor, térmica da parede, orçamento de massa, estudos paramétricos e análise de sensibilidade. Tomámos o Ariane 10N como referência de herança, mas o motor modelado é o nosso: a termoquímica é calculada com o Cantera e as eficiências e a geometria são hipóteses nossas.

## Instalação

Precisa de Python 3.10 ou mais recente e destes pacotes:

```
pip install numpy scipy matplotlib pillow cantera
```

Testámos com Python 3.13, numpy 2.5, scipy 1.18, matplotlib 3.11 e Cantera 3.2.

## Como correr

Os ficheiros têm de estar todos na mesma pasta e os scripts devem ser corridos a partir dela. O primeiro tem de ser o `orbita_s4.py`, porque gera o `dv_finito.json` de que os outros dependem. A partir daí a ordem é indiferente.

| # | Script | O que faz | Saída | Tempo |
|---|---|---|---|---|
| 1 | `orbita_s4.py` | Campanha de 10 queimas com queimas finitas (integração de dois corpos) | `dv_finito.json`, `orbita_queimas_finitas_S4.png` | ~15 s |
| 2 | `termica_s4.py` | Temperatura da parede ao longo do motor (Bartz, film cooling, condução e radiação) para Pt-Rh, C-103 e Inconel | `termica_parede_S4.png` | ~4 s |
| 3 | `painel_integrado_s4.py` | Consumo, tanques, hélio e orçamento de massa fechado | `painel_integrado_S4.png` | ~1 s |
| 4 | `gasodinamica_s4.py` | P, T e Mach em 6 estações da câmara e da tubeira | `gasodinamica_S4.png` | ~2 s |
| 5 | `parametrico_eps.py` | Estudo paramétrico da razão de expansão ε | `parametrico_eps_S4.png` | ~2 s |
| 6 | `combustiveis_s4.py` | Estudo paramétrico de cinco pares de propelentes | `combustiveis_S4.png` | ~4 s |
| 7 | `parametrico_of_pc.py` | Mapa O/F × Pc para N2O4/MMH | `parametrico_of_pc_S4.png` | ~18 s |
| 8 | `sensibilidade_s4.py` | Análise de sensibilidade da temperatura da garganta | `sensibilidade_S4.png` + resultados na consola | ~40 s |
| 9 | `pareto_s4.py` | Fronteira de Pareto massa vs. margem térmica | `pareto_combustiveis_S4.png`, `admissibilidade_combustiveis_S4.png`, `pareto_of_mmh_S4.png` | ~3 s |
| 11 | `filme_cenarios.py` | Custo do film cooling por fração de película e cenário | consola | ~60 s |
| 12 | `esquema_motor.py` | Esquema do motor à escala, com a temperatura da parede | `esquema_motor_S4.png` | ~5 s |
| 10 | `animacao_orbitas_s4.py` | Animação esquemática da trajetória | `orbitas_S4.gif` | ~6 s |

Para correr tudo de uma vez (Linux/macOS):

```
for s in orbita_s4 termica_s4 painel_integrado_s4 gasodinamica_s4 parametrico_eps combustiveis_s4 parametrico_of_pc sensibilidade_s4 pareto_s4 animacao_orbitas_s4; do python $s.py; done
```

No Windows (PowerShell):

```
foreach ($s in "orbita_s4","termica_s4","painel_integrado_s4","gasodinamica_s4","parametrico_eps","combustiveis_s4","parametrico_of_pc","sensibilidade_s4","pareto_s4","animacao_orbitas_s4") { python "$s.py" }
```

Todos os scripts escrevem na consola os valores principais, além de gerarem as figuras.

## Organização do código

Todas as equações estão em `motor_s4.py`. Os outros scripts só chamam as funções desse módulo e fazem as figuras, por isso uma alteração em `motor_s4.py` chega a todos os resultados.

| Função em `motor_s4.py` | Conteúdo |
|---|---|
| `termoquimica_par`, `props_par` | Equilíbrio químico HP no Cantera, a partir das entalpias de formação dos propelentes líquidos |
| `desempenho` | c*, C_F, Isp, caudais e área da garganta (η_c* = η_CF = 0,96) |
| `geometria_camara`, `perfil` | Câmara dimensionada por L* = 0,70 m e perfil da tubeira (ε = 150) |
| `termica_parede`, `T_garganta` | Bartz com fator σ, eficiência de film cooling, condução radial e radiação para o espaço |
| `consumo`, `massa_tanque_esferico`, `orcamento_massa` | Tsiolkovsky, 3 % de resíduos, tanques de titânio (P_tanque = 1,8·Pc), hélio regulado. O m0 é iterado até o orçamento fechar |
| `modelo_s4(OF, Pc, eta_fc)` | Modelo completo usado na sensibilidade: recalcula todas as variáveis dependentes a partir das três entradas |

O `queima_finita.py` faz a integração orbital: dois corpos, impulso tangencial centrado no periapsis e duração de queima ajustada por `brentq` até atingir o apoapsis alvo.

## Caso de referência (S0)

N2O4/MMH, O/F = 1,625 (núcleo), Pc = 10 bar, ε = 150, η_fc = 0,44, película com 15 % do MMH (Isp da película 95 s). Órbita inicial 200 × 130 000 km, órbita final lunar circular a 100 km.

| Grandeza | Valor |
|---|---|
| Tc / M / γ (Cantera) | 3047 K / 20,32 kg/kmol / 1,233 |
| Isp efetivo / núcleo | 297,9 s / 309,5 s |
| Δv total | 1050,0 m/s (1035,6 m/s em queimas finitas + 14,4 m/s em correções) |
| Temperatura da garganta (Pt-Rh) | 1777 K (limite 1850 K, margem de +73 K) |
| Massa do subsistema | 48,1 kg (limite 55 kg, folga 6,9 kg) |
| Massa inicial do satélite | 133,1 kg |

## Parâmetros que se podem alterar

- **Ponto de funcionamento:** `NOMINAL` em `motor_s4.py` (O/F, Pc, η_fc).
- **Película de MMH:** `F_FILME` (fração do MMH) e `ISP_FILME` em `motor_s4.py`. Com `F_FILME = 0` obtém-se o motor sem custo de película.
- **Órbita inicial:** `ALT_APOGEU_INI` em `orbita_s4.py`. Depois de a alterar, corra novamente os outros scripts.
- **Intervalos e cenários da sensibilidade:** em `sensibilidade_s4.py`, na lista `ENTRADAS` (início do ficheiro) e na lista dos cenários S0–S4 (secção 5).

Também se pode usar o modelo diretamente:

```python
from motor_s4 import modelo_s4
r = modelo_s4(OF=1.8, Pc=12e5, eta_fc=0.40)
```

## Limitações conhecidas

- O η_c* e o η_CF de 0,96 dão um Isp de 309,5 s. O Ariane 10N real anuncia 292 s, portanto estas eficiências são provavelmente otimistas.
- A eficiência de film cooling (0,44) não tem fonte direta. Verificámos que, com este valor, o modelo dá cerca de 1773 K na garganta, a temperatura de operação indicada pelo fabricante. A sensibilidade existe precisamente para mostrar o que acontece quando esta eficiência é mais baixa.
- O custo da película é uma média pesada pelos caudais, com uma fração de película assumida (15 %); a fração real só se obtém em ensaio. A fração de película e o η_fc não estão acoplados.
- O limite de 1850 K do Pt-Rh é uma hipótese. A ArianeGroup indica uma operação até 1500 °C (1773 K), e com esse limite a margem do caso S0 fica praticamente nula.
- A órbita é modelada no plano, com dois corpos e sem patched conics nem perturbações. A animação é esquemática: as distâncias não estão à escala e a Lua aparece fixa.
