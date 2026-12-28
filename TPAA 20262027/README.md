# Missão Lunar S4 — Tecnologias de Propulsão Aeronáutica e Aeroespacial (TPAA 2026/2027)

Repositório com os modelos numéricos, scripts de dimensionamento e análises complementares desenvolvidos no âmbito do projeto da Missão Lunar S4 (sistema propulsivo bipropelente de 10 N).

## Estrutura do Repositório

* **`codigo_S4/`** — Pacote principal de simulação e dimensionamento do sistema (motor, combustíveis, gasodinâmica, proteção térmica por *film cooling*, análise orbital, sensibilidade e otimização de Pareto). Inclui o seu próprio `README.md` com instruções detalhadas.
* **`estudos_complementares/`** — Scripts autónomos de apoio e comparação desenvolvidos em paralelo (orçamento elétrico/energético do barramento de 28 V e modelo exploratório de transferência orbital em MATLAB).

## Notas de Estado (Versão de Trabalho)

* Os parâmetros geométricos finais do injetor, a fração mássica definitiva do *film cooling*, o impacto exato no $I_{sp}$ e a razão de velocidades permanecem marcados como **TBC (*To Be Confirmed*)**, sendo tratados através de análise de sensibilidade dentro dos intervalos da literatura.
* Os scripts em `estudos_complementares/` servem de suporte e referência cruzada, devendo ser interpretados de acordo com as premissas descritas no respetivo `README.md`.