#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Modelo Eletrico Compacto - Missao Lunar S4 (Bipropelente 10 N)
UC: Tecnologias de Propulsao Aeronautica e Aeroespacial (TPAA 2026/2027)
Unidades internas: SI (V, A, W, s, J, m, K). Conversao explicita J -> Wh (/3600).
Execucao: python3 modelo_eletrico_S4.py
"""

import math

# ==============================================================================
# 1. PARAMETROS DA MISSAO E BARRAMENTO (ANEXO S4 + TPAA_FINAL TAB. 3 E 9)
# ==============================================================================
SIGMA_SB = 5.670374419e-8  # Constante de Stefan-Boltzmann [W/(m^2 K^4)]

P_REQ_R4 = 600.0           # Requisito R4: potencia eletrica maxima [W]
V_BUS = 28.0               # Barramento principal [V]
V_BUS_MIN = 24.0           # Tensao minima em fim de descarga [V]
ETA_DCDC = 0.90            # Eficiencia conversor DC/DC 28 V -> 5 V
ETA_VDE = 0.92             # Eficiencia driver de valvulas (VDE / LCL)
MARGEM_ECSS = 0.20         # Margem de projeto conceptual (+20%)

T_TRANSF_S = 25.9 * 86400.0      # Transferencia total: 25,9 dias [s]
T_QUEIMA_S = 194.0 * 60.0        # Tempo acumulado das 10 queimas [s]
T_CRUZEIRO_S = T_TRANSF_S - T_QUEIMA_S
T_CAPTURA_S = 55.0 * 60.0        # Queima mais longa (captura lunar) [s]

# ==============================================================================
# 2. DIMENSIONAMENTO FISICO DOS AQUECEDORES DE PROPELENTE (PIOR CASO: 200 K)
# ==============================================================================
A_N2O4 = math.pi * 0.324**2      # Esfera Ti N2O4 (D = 324 mm) [m^2]
A_MMH = math.pi * 0.340**2       # Esfera Ti MMH  (D = 340 mm) [m^2]
A_LINHAS = math.pi * 0.00635 * 2.0  # 2,0 m de tubo 1/4" [m^2]
A_FCV = 0.012                    # Area externa estimada do bloco FCV [m^2]

G_APOIOS = 3 * (0.29 * 1.5e-4 / 0.010)  # 3 espacadores G10 (k=0,29 W/mK) [W/K]

def potencia_heater(q_perda, dc_max=0.70):
    """Dimensiona potencia instalada para DC <= 70% em caso frio (arred. 0,5 W)."""
    return math.ceil((q_perda / dc_max) * 2.0) / 2.0

q_n2o4 = 0.04 * SIGMA_SB * A_N2O4 * (283.15**4 - 200.0**4) + G_APOIOS * (283.15 - 200.0)
q_mmh = 0.04 * SIGMA_SB * A_MMH * (278.15**4 - 200.0**4) + G_APOIOS * (278.15 - 200.0)
q_linhas = 2.0 * (0.10 * SIGMA_SB * A_LINHAS * (283.15**4 - 200.0**4))
q_fcv = 0.05 * SIGMA_SB * A_FCV * (283.15**4 - 3.0**4) + 1.80

P_HTR_N2O4 = potencia_heater(q_n2o4)      # 7,0 W
P_HTR_MMH = potencia_heater(q_mmh)        # 7,0 W
P_HTR_LINHAS = potencia_heater(q_linhas)  # 3,5 W
P_HTR_FCV = potencia_heater(q_fcv)        # 3,0 W
P_HTR_PROP_INST = P_HTR_N2O4 + P_HTR_MMH + P_HTR_LINHAS + P_HTR_FCV

# Duty cycles nominais (cruzeiro/queima); heater da FCV desligado durante queima
P_HTR_PROP_QUEIMA = 0.40 * P_HTR_N2O4 + 0.40 * P_HTR_MMH + 0.45 * P_HTR_LINHAS
P_HTR_PROP_STANDBY = P_HTR_PROP_QUEIMA + 0.50 * P_HTR_FCV
P_HTR_PROP_PICO = P_HTR_N2O4 + P_HTR_MMH + P_HTR_LINHAS  # 100% em eclipse frio (FCV OFF)

# ==============================================================================
# 3. DEFINICAO COMPACTA DOS COMPONENTES (DATASHEETS + CALCULOS EM SI -> Wh)
# ==============================================================================
# Cada entrada: (nome, modelo, tensao_txt, p_standby, p_queima, p_pico, e_extra_J, ref)
N_PULSOS_LATCH = 2 * 3 * 10  # Abertura + fecho x 3 valvulas x 10 queimas
P_LATCH_BUS = 20.0 / ETA_VDE
E_LATCH_J = N_PULSOS_LATCH * P_LATCH_BUS * 0.050

componentes = [
    (
        "Valvula FCV + Injetor",
        "Ariane 10N (passivo) + FCV MR-106L",
        "28,0",
        0.0,
        20.1 / ETA_VDE,
        20.1 / ETA_VDE,
        0.0,
        "ArianeGroup / Aerojet MR-106L (20,1 W @ 28 V)",
    ),
    (
        "3x Valvulas Isolamento",
        "Moog Single Line Latch Valve",
        "28,0",
        0.0,
        0.0,
        P_LATCH_BUS,
        E_LATCH_J,
        "Moog Latch Valve (20 W, pulso 50 ms)",
    ),
    (
        "Aquecedores Propelente",
        f"Minco Thermofoil ({P_HTR_PROP_INST:.1f} W inst.)",
        "28,0",
        P_HTR_PROP_STANDBY,
        P_HTR_PROP_QUEIMA,
        P_HTR_PROP_PICO,
        0.0,
        "Minco TDS / JPL MLI (eps=0,04-0,10)",
    ),
    (
        "Sensores (4x PT + 10x RTD)",
        "Bradford Mini-SAPT + PT1000",
        "28,0 / 5,0",
        4 * 0.30 + 0.05 / ETA_DCDC,
        4 * 0.30 + 0.05 / ETA_DCDC,
        4 * 0.30 + 0.05 / ETA_DCDC,
        0.0,
        "Bradford Mini-SAPT (<0,30 W @ 28 V)",
    ),
    (
        "OBC (Controlo)",
        "AAC Sirius OBC (LEON3FT)",
        "5,0*",
        1.30 / ETA_DCDC,
        1.30 / ETA_DCDC,
        1.30 / ETA_DCDC,
        0.0,
        "AAC Sirius OBC (1,30 W @ 5 V, eta=0,90)",
    ),
    (
        "VDE (Drivers Valvulas)",
        "Modulo comutacao LCL / MOSFET",
        "28,0",
        0.50,
        1.50,
        1.50,
        0.0,
        "Starbuck-Mini (0,5/1,5 W, eta=0,92)",
    ),
    (
        "PCDU + BMS (Logica)",
        "Starbuck-Mini / P80 + 2x BP8",
        "28,0",
        1.00,
        1.00,
        1.00,
        0.0,
        "ESA SWAN/P80 + GomSpace BP8 (200 Wh)",
    ),
    (
        "Aquecedores Baterias",
        "Heaters internos 2x BP8 (8,0 W)",
        "28,0",
        8.0 * 0.20,
        8.0 * 0.20,
        8.0,
        0.0,
        "GomSpace BP8 (2x 4 W @ 28 V, DC=20%)",
    ),
]

# ==============================================================================
# 4. IMPRESSAO: TABELA 1 (COMPONENTES) + FORMULAS + TABELA 2 (CALCULOS)
# ==============================================================================
W = 104
print("=" * W)
print("TABELA 1 - COMPONENTES, MODELOS DE REFERENCIA E PARAMETROS BASE (BARRAMENTO 28,0 V)")
print("=" * W)
print(f"{'Componente':<27} {'Modelo de Referencia':<35} {'Referencia / Especificacao'}")
print("-" * W)
for nome, modelo, _, _, _, _, _, ref in componentes:
    print(f"{nome:<27} {modelo:<35} {ref}")

print("\nFORMULAS (SI INTERNO; CONVERSAO E_Wh = E_J / 3600):")
print("  P_bus = P_carga / eta  |  I = P_bus / V_bus  |  Q_perda = eps*sigma*A*(T^4 - T_env^4) + G*dT")
print("  E_Wh  = (P_queima * t_queima + P_standby * t_cruzeiro + E_pulsos) / 3600")

print("\n" + "=" * W)
print("TABELA 2 - ORCAMENTO ELETRICO E ENERGETICO (TRANSFERENCIA: 25,9 DIAS = 621,6 h; 194 min QUEIMA)")
print("=" * W)
cab = (
    f"{'Componente':<27} {'V [V]':>10} {'P_nom [W]':>10} {'I_nom [A]':>10} "
    f"{'P_pico [W]':>11} {'I_pico [A]':>11} {'E_transf [Wh]':>14}"
)
print(cab)
print("-" * W)

tot_standby = tot_queima = tot_pico = tot_e_wh = 0.0

for nome, _, v_txt, p_stby, p_q, p_pk, e_ext_j, _ in componentes:
    i_q = p_q / V_BUS
    i_pk = p_pk / V_BUS
    e_wh = (p_q * T_QUEIMA_S + p_stby * T_CRUZEIRO_S + e_ext_j) / 3600.0

    tot_standby += p_stby
    tot_queima += p_q
    tot_pico += p_pk
    tot_e_wh += e_wh

    fmt_e = f"{e_wh:14.2f}" if e_wh < 1.0 else f"{e_wh:14.1f}"
    print(f"{nome:<27} {v_txt:>10} {p_q:10.2f} {i_q:10.3f} {p_pk:11.2f} {i_pk:11.3f} {fmt_e}")

print("-" * W)
f_m = 1.0 + MARGEM_ECSS
print(
    f"{'Total sem margem':<27} {'28,0':>10} {tot_queima:10.2f} {tot_queima/V_BUS:10.3f} "
    f"{tot_pico:11.2f} {tot_pico/V_BUS:11.3f} {tot_e_wh:14.1f}"
)
print(
    f"{'Total + 20% margem ECSS':<27} {'28,0':>10} {tot_queima*f_m:10.2f} {tot_queima*f_m/V_BUS:10.3f} "
    f"{tot_pico*f_m:11.2f} {tot_pico*f_m/V_BUS:11.3f} {tot_e_wh*f_m:14.1f}"
)
print("=" * W)
print("* OBC e RTD refletidos no barramento de 28 V (no rail de 5 V, o OBC consome 0,260 A).")

# ==============================================================================
# 5. VERIFICACOES RAPIDAS (R4, BMS E CAPTURA EM ECLIPSE)
# ==============================================================================
p_pico_m = tot_pico * f_m
p_pico_moog_m = (tot_pico - (20.1 / ETA_VDE) + (41.0 / ETA_VDE)) * f_m
i_pico_24v = p_pico_m / V_BUS_MIN
e_captura_frio_wh = ((tot_pico - P_LATCH_BUS) * f_m) * T_CAPTURA_S / 3600.0
dod_captura = (e_captura_frio_wh / 0.95) / 200.0 * 100.0
p_med_transf = tot_e_wh / (T_TRANSF_S / 3600.0)

print("\nVERIFICACOES DE FECHO:")
print(f"  - Cruzeiro nominal (sem margem)         : {tot_standby:.2f} W ({tot_standby/V_BUS:.3f} A @ 28 V)")
print(f"  - Potencia media na transferencia       : {p_med_transf:.2f} W ({tot_e_wh/1000:.2f} kWh totais)")
print(f"  - Requisito R4 (<= 600 W)               : {p_pico_m:.2f} W ({p_pico_m/P_REQ_R4*100:.1f}% de R4 | Moog 41W: {p_pico_moog_m:.1f} W)")
print(f"  - Corrente envolvente @ 24 V (<= 8,0 A) : {i_pico_24v:.2f} A -> {'APROVADO' if i_pico_24v <= 8.0 else 'EXCEDIDO'}")
print(f"  - Captura 55 min em eclipse frio (+20%) : {e_captura_frio_wh:.1f} Wh (DoD = {dod_captura:.1f}% em 2x BP8 = 200 Wh)")