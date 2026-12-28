"""Análise paramétrica da razão de expansão ε = Ae/At (motor de 10 N, missão S4).

Para cada ε calcula o Isp, a geometria do motor, a massa do divergente, o
propelente da missão e a temperatura da parede na saída, e procura o ε que
minimiza a massa total do satélite.

Isp: com η_cf constante o Isp sobe sempre com ε, porque nada penaliza uma
tubeira maior. Num motor de 10 N o Reynolds é baixo e o atrito na parede do
divergente cresce com a área molhada, por isso inclui-se essa perda
(camada limite laminar), calibrada para dar o mesmo Isp em ε = 150. Como o
valor do atrito é incerto, mostra-se também com metade e com o dobro.
"""
import numpy as np
import matplotlib.pyplot as plt
from motor_s4 import (desempenho, perfil, mach_axial, termica_parede, comprimento_divergente,
                      dv_finito, M0_SAT, MATERIAIS, TERMICA_BASE, G0)

EPS_BASE = 150.0
DV = sum(dv_finito())
RHO_PTRH = MATERIAIS['Pt-Rh']['rho']
EPS_RAD_PTRH = 0.25        # emissividade do Pt-Rh (igual a termica_s4.py)
T_EXT = 0.0005             # espessura do divergente fora da garganta [m]
EPS_JUNTA = 10.0           # até aqui o divergente é igual em todos os casos
ESCALAS_ATRITO = (0.5, 1.0, 2.0)


def perda_atrito(d, n=600):
    """Força axial de atrito no divergente [N] e Reynolds na garganta.

    c_f local = 0,664/sqrt(Re_s) (Blasius, placa plana laminar; 1,328 é o coeficiente MÉDIO
    até ao comprimento s e não se usa aqui porque se integra a tensão local), com s medido ao longo da parede
    desde a placa injetora. Só conta o divergente: o resto não muda com ε.
    """
    x, R = perfil(d, n)
    M = mach_axial(d, x, R)
    g, Rg = d['gamma'], d['R']
    T = d['Tc'] / (1 + (g - 1) / 2 * M**2)
    P = d['Pc'] * (1 + (g - 1) / 2 * M**2)**(-g / (g - 1))
    rho = P / (Rg * T)
    V = M * np.sqrt(g * Rg * T)
    mu = TERMICA_BASE['mu'] * (T / d['Tc'])**0.7
    dx = np.gradient(x)
    s = np.cumsum(np.sqrt(dx**2 + np.gradient(R)**2))
    tau = 0.664 / np.sqrt(rho * V * s / mu) * 0.5 * rho * V**2     # c_f local de Blasius
    div = x >= d['x_t']
    i_t = np.argmin(R)
    return np.sum((tau * 2 * np.pi * R * dx)[div]), rho[i_t] * V[i_t] * d['Dt'] / mu[i_t]


def massa_divergente(d):
    x, R = perfil(d, 400)
    sel = (x >= d['x_t']) & (R >= d['Dt'] / 2 * np.sqrt(EPS_JUNTA))
    x, R = x[sel], R[sel]
    ds = np.sqrt(np.diff(x)**2 + np.diff(R)**2)
    return np.sum(np.pi * (R[1:] + R[:-1]) * ds) * T_EXT * RHO_PTRH


# ---------------- varrimento ----------------
eps_arr = np.unique(np.concatenate([np.linspace(30, 1000, 98), [EPS_BASE]]))
i150 = int(np.where(eps_arr == EPS_BASE)[0][0])
F_ref, Re_t = perda_atrito(desempenho(eps=EPS_BASE))

base = [desempenho(eps=e) for e in eps_arr]                      # η_cf constante
Ff = np.array([perda_atrito(d)[0] for d in base])
m_div = np.array([massa_divergente(d) for d in base])

# massa seca de referência (ε = 150): sai do m0 da missão
mp_ref = M0_SAT * (1 - np.exp(-DV / (base[i150]['Isp'] * G0)))
m_seca = (M0_SAT - mp_ref) + (m_div - m_div[i150])


def isp_com_atrito(escala):
    eta = 0.96 * (1 - escala * Ff / 10.0) / (1 - escala * F_ref / 10.0)
    return np.array([desempenho(eps=e, eta_cf=et)['Isp'] for e, et in zip(eps_arr, eta)])


isp_a = np.array([d['Isp'] for d in base])
isp = {k: isp_com_atrito(k) for k in ESCALAS_ATRITO}
m0 = {k: m_seca * np.exp(DV / (isp[k] * G0)) for k in ESCALAS_ATRITO}
mp = {k: m0[k] - m_seca for k in ESCALAS_ATRITO}

T_saida = []
for d in base:
    x, R = perfil(d, 300)
    T_saida.append(termica_parede(d, x[-3:], R[-3:], MATERIAIS['Pt-Rh']['k'], eps_rad=EPS_RAD_PTRH)['Ti'][-1])
T_saida = np.array(T_saida)

# ---------------- resultados ----------------
print(f"Δv da missão (com queimas finitas): {DV:.1f} m/s")
print(f"Reynolds na garganta ≈ {Re_t:.0f} | atrito no divergente em ε = 150: {F_ref*1000:.0f} mN "
      f"({F_ref/10*100:.1f}% do impulso)\n")
print(f"{'ε':>5s} {'Isp η_cf cte':>12s} {'Isp atrito':>10s} {'De':>7s} {'L':>6s} {'m_div':>6s} {'Δm0':>7s} {'T_saída':>8s}")
for i, e in enumerate(eps_arr):
    if e in (30, 50, 100, 150, 200, 250, 300, 400, 600, 800, 1000):
        print(f"{e:5.0f} {isp_a[i]:11.1f}s {isp[1.0][i]:9.1f}s {base[i]['De']*1e3:5.1f}mm "
              f"{(base[i]['x_t']+comprimento_divergente(e))*1e3:4.0f}mm {m_div[i]*1e3:4.0f} g "
              f"{(m0[1.0][i]-m0[1.0][i150])*1e3:+5.0f} g {T_saida[i]:7.0f}K")

print("\nε ótimo (mínima massa total):")
otimo = {}
for k in ESCALAS_ATRITO:
    i = np.argmin(m0[k]); plano = eps_arr[m0[k] <= m0[k][i] + 0.05]
    otimo[k] = i
    print(f"  atrito ×{k:.1f}: ε ≈ {eps_arr[i]:.0f} (zona a menos de 50 g: {plano.min():.0f}–{plano.max():.0f}), "
          f"ganho face a ε = 150: {(m0[k][i150]-m0[k][i])*1e3:.0f} g")

# ---------------- figura ----------------
fig, axs = plt.subplots(2, 2, figsize=(14, 10), dpi=130)
E = eps_arr
AZUL, LARANJA = '#08519c', '#d95f02'

ax = axs[0, 0]
ax.fill_between(E, isp[0.5], isp[2.0], color=AZUL, alpha=0.15, label='Atrito ×0,5 a ×2')
ax.plot(E, isp[1.0], color=AZUL, lw=2.4, label='Com atrito na camada limite')
ax.plot(E, isp_a, color='#9ecae1', lw=2.0, ls='--', label='η_cf constante (sem atrito)')
ax.axvline(EPS_BASE, color='k', ls=':', lw=1.2, label='Referência (ε = 150)')
ax.set_xlabel('Razão de expansão ε = Ae/At', fontweight='bold'); ax.set_ylabel('Isp no vácuo [s]', fontweight='bold')
ax.set_title('1. Impulso específico', fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8, loc='lower right'); ax.grid(True, ls='--', alpha=0.4)

ax = axs[0, 1]
estilos = {0.5: ('--', 1.5), 1.0: ('-', 2.6), 2.0: (':', 1.8)}
for k in ESCALAS_ATRITO:
    ls, lw = estilos[k]
    dm = (m0[k] - m0[k][i150]) * 1e3
    ax.plot(E, dm, color=AZUL, ls=ls, lw=lw, label=f'Massa total, atrito ×{k:.1f}'.replace('.', ','))
    i = otimo[k]; ax.plot(E[i], dm[i], 'o', color=AZUL, ms=7)
    ax.annotate(f'ε ≈ {E[i]:.0f}', (E[i], dm[i]), xytext=(0, -16), textcoords='offset points',
                ha='center', fontsize=8.5, color=AZUL, fontweight='bold')
ax.plot(E, (m_div - m_div[i150]) * 1e3, color=LARANJA, lw=1.5, ls='-.', label='Só o divergente (Pt-Rh)')
ax.axhline(0, color='k', lw=0.8); ax.axvline(EPS_BASE, color='k', ls=':', lw=1.2)
ax.set_xlabel('Razão de expansão ε', fontweight='bold'); ax.set_ylabel('Variação face a ε = 150 [g]', fontweight='bold')
ax.set_title(f'2. Massa total do satélite (Δv = {DV:.0f} m/s)', fontweight='bold', fontsize=10.5)
ax.set_ylim(-950, 1300); ax.legend(fontsize=8, loc='upper center'); ax.grid(True, ls='--', alpha=0.4)

ax = axs[1, 0]
ax.plot(E, [d['De'] * 1e3 for d in base], color='#6a51a3', lw=2.3, label='Diâmetro de saída De [mm]')
ax.plot(E, [(dd['x_t'] + comprimento_divergente(dd['eps'])) * 1e3 for dd in base], color='#cb181d', lw=2.3,
        label='Comprimento câmara + tubeira [mm]')
ax.axvline(EPS_BASE, color='k', ls=':', lw=1.2)
ax2 = ax.twinx()
ax2.plot(E, [d['Pe'] for d in base], color='gray', lw=1.5, ls='--', label='Pressão de saída Pe [Pa]')
ax2.set_ylabel('Pe [Pa]', color='gray', fontweight='bold')
ax.set_xlabel('Razão de expansão ε', fontweight='bold'); ax.set_ylabel('[mm]', fontweight='bold')
ax.set_title('3. Envelope do motor', fontweight='bold', fontsize=10.5)
h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, fontsize=8, loc='upper left'); ax.grid(True, ls='--', alpha=0.4)

ax = axs[1, 1]
ax.plot(E, T_saida, color='#2ca02c', lw=2.3, label=f'Pt-Rh, ε_rad = {EPS_RAD_PTRH:.2f}')
ax.axhline(MATERIAIS['Pt-Rh']['T_lim'], color='#2ca02c', ls=':', lw=1.2, label='Limite Pt-Rh')
ax.axvline(EPS_BASE, color='k', ls=':', lw=1.2)
ax.set_xlabel('Razão de expansão ε', fontweight='bold'); ax.set_ylabel('T da parede na saída [K]', fontweight='bold')
ax.set_title('4. Temperatura da parede na saída da tubeira', fontweight='bold', fontsize=10.5)
ax.set_ylim(600, 1900); ax.legend(fontsize=8); ax.grid(True, ls='--', alpha=0.4)

plt.suptitle('Paramétrica da razão de expansão — motor de 10 N, missão S4', fontsize=13, fontweight='bold')
plt.tight_layout()
plt.savefig('parametrico_eps_S4.png', dpi=130, bbox_inches='tight')
plt.show()
