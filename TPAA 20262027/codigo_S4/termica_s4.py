"""Análise térmica da parede do Ariane 10N (missão S4).

Motor arrefecido por radiação: não há arrefecimento regenerativo, o calor que
entra na parede só sai radiado pela face exterior. Por isso a parede trabalha
quente (~1700-1800 K na garganta) e o film cooling de MMH é o que impede que
chegue à temperatura do gás.

Modelo: Bartz (com fator sigma) + film cooling (definição padrão de eficiência)
+ condução radial em cilindro + radiação para o espaço, com emissividade própria
de cada material. A eficiência de film cooling não é conhecida: em vez de a
assumir, calcula-se o valor mínimo que cada material precisa.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from motor_s4 import desempenho, perfil, termica_parede, T_garganta, MATERIAIS, TERMICA_BASE, SIGMA_SB

# Emissividade da face exterior (estimativas de ordem de grandeza):
#  Pt-Rh sem revestimento: metal nobre polido, emite pouco
#  C-103 com revestimento de silicieto (R512E): alta emissividade
#  Inconel 718 oxidado
EMISSIVIDADE = {'Pt-Rh': 0.25, 'Nióbio C-103': 0.85, 'Inconel 718': 0.80}

d = desempenho()
x, R = perfil(d)
x_mm = x * 1000
i_t = np.argmin(R)
eta0 = TERMICA_BASE['eta_fc']

# ---------------- resultados por material ----------------
res = {m: termica_parede(d, x, R, p['k'], eps_rad=EMISSIVIDADE[m]) for m, p in MATERIAIS.items()}

print(f"Motor: Isp = {d['Isp']:.1f} s | Dt = {d['Dt']*1e3:.2f} mm | De = {d['De']*1e3:.1f} mm | ṁ = {d['m_dot']*1e3:.2f} g/s")
r0 = res['Pt-Rh']
print(f"Garganta: T_aw = {r0['Taw'][i_t]:.0f} K (η_fc = {eta0:.2f}, T_MMH = {TERMICA_BASE['T_cool']:.0f} K) | h_g = {r0['hg'][i_t]:.0f} W/m²K\n")
print(f"{'Material':14s} {'ε_rad':>6s} {'T_int máx':>10s} {'T_lim':>7s} {'margem':>7s}  veredicto   η_fc mínimo")


def Tmax_eta(m, eta):
    """Pico na garganta (malha fina, igual ao usado na sensibilidade)."""
    return T_garganta(d, eta, m)


eta_min = {}
for m, p in MATERIAIS.items():
    Tm = Tmax_eta(m, eta0)
    try:
        eta_min[m] = brentq(lambda e: Tmax_eta(m, e) - p['T_lim'], 0.0, 0.95, xtol=1e-3)
    except ValueError:
        eta_min[m] = np.nan
    print(f"{m:14s} {EMISSIVIDADE[m]:6.2f} {Tm:9.0f}K {p['T_lim']:6.0f}K {p['T_lim']-Tm:6.0f}K  "
          f"{'APROVADO' if Tm < p['T_lim'] else 'FALHA':9s}  {eta_min[m]:.2f}")

print(f"\nO Pt-Rh fica abaixo do limite desde que η_fc ≥ {eta_min['Pt-Rh']:.2f} (valor de referência: {eta0:.2f}).")
print(f"Radiação (Pt-Rh): potência perdida {r0['Q_rad']:.0f} W "
      f"({r0['Q_rad']/(d['m_dot']*d['cp']*d['Tc'])*100:.1f}% de ṁ·cp·Tc) | T_ext saída = {r0['Te'][-1]:.0f} K")

# ---------------- transitório da garganta ----------------
L_anel = 0.010
Ri, Re = R[i_t], R[i_t] + TERMICA_BASE['esp']
A_i, A_e, Vol = 2 * np.pi * Ri * L_anel, 2 * np.pi * Re * L_anel, np.pi * (Re**2 - Ri**2) * L_anel
t_max = 20.0
trans = {}
for m, p in MATERIAIS.items():
    C = Vol * p['rho'] * p['cp']
    hg_m, Taw_m, e_m = res[m]['hg'][i_t], res[m]['Taw'][i_t], EMISSIVIDADE[m]
    f = lambda t, T: [(hg_m * A_i * (Taw_m - T[0]) - e_m * SIGMA_SB * A_e * (T[0]**4 - TERMICA_BASE['T_esp']**4)) / C]
    s = solve_ivp(f, [0, t_max], [293.0], t_eval=np.linspace(0, t_max, 400))
    tau = C / (hg_m * A_i)
    t95 = s.t[np.argmax(s.y[0] >= 293 + 0.95 * (s.y[0][-1] - 293))]
    trans[m] = (s, tau, t95)
    print(f"Transitório {m:14s}: τ ≈ {tau:.1f} s, 95% do regime em {t95:.1f} s")

# ---------------- figura ----------------
fig, axs = plt.subplots(2, 2, figsize=(14, 10), dpi=130)

ax = axs[0, 0]
for m, p in MATERIAIS.items():
    ax.plot(x_mm, res[m]['Ti'], color=p['cor'], lw=2.2, label=f"{m}, ε = {EMISSIVIDADE[m]:.2f} (máx {Tmax_eta(m, eta0):.0f} K)")
    ax.axhline(p['T_lim'], color=p['cor'], ls=':', lw=1.2)
ax.axvline(d['x_t'] * 1000, color='k', ls='--', alpha=0.6, label='Garganta')
ax.set_xlabel('Posição axial [mm]', fontweight='bold'); ax.set_ylabel('Temperatura da parede interna [K]', fontweight='bold')
ax.set_title('1. Perfil axial de temperatura (Bartz + film cooling + radiação)', fontweight='bold', fontsize=10.5)
ax.set_ylim(700, 2000); ax.legend(fontsize=7.5, loc='upper right'); ax.grid(True, ls='--', alpha=0.4)

ax = axs[0, 1]
etas = np.linspace(0.0, 0.7, 29)
for m, p in MATERIAIS.items():
    T_e = [Tmax_eta(m, e) for e in etas]
    ax.plot(etas * 100, T_e, color=p['cor'], lw=2.2, label=m)
    ax.axhline(p['T_lim'], color=p['cor'], ls=':', lw=1.2)
    if np.isfinite(eta_min[m]):
        ax.plot(eta_min[m] * 100, p['T_lim'], 'o', color=p['cor'], ms=7)
        ax.annotate(f'η ≥ {eta_min[m]*100:.0f}%', (eta_min[m] * 100, p['T_lim']), xytext=(6, 6),
                    textcoords='offset points', fontsize=8, color=p['cor'], fontweight='bold')
ax.axvline(eta0 * 100, color='k', ls='--', lw=1.2, label=f'Valor de referência (η = {eta0*100:.0f}%)')
ax.set_xlabel('Eficiência de film cooling, η_fc [%]', fontweight='bold'); ax.set_ylabel('T máx. na garganta [K]', fontweight='bold')
ax.set_title('2. Film cooling mínimo para cada material', fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8); ax.grid(True, ls='--', alpha=0.4)

ax = axs[1, 0]
r_w = np.linspace(Ri, Re, 100)
for m, p in MATERIAIS.items():
    Te_t, q = res[m]['Te'][i_t], res[m]['q_rad'][i_t]
    T_r = Te_t + q * Re / p['k'] * np.log(Re / r_w)
    ax.plot((r_w - Ri) * 1000, T_r, color=p['cor'], lw=2.2, label=f"{m} (ΔT = {T_r[0]-T_r[-1]:.0f} K)")
ax.set_xlabel('Profundidade na parede [mm] (0 = gás, 1,5 = vácuo)', fontweight='bold'); ax.set_ylabel('T(r) [K]', fontweight='bold')
ax.set_title('3. Condução radial na garganta', fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8); ax.grid(True, ls='--', alpha=0.4)

ax = axs[1, 1]
for m, p in MATERIAIS.items():
    s, tau, t95 = trans[m]
    ax.plot(s.t, s.y[0], color=p['cor'], lw=2.2, label=f'{m} (95% em {t95:.1f} s)')
    ax.axhline(p['T_lim'], color=p['cor'], ls=':', lw=1.2)
ax.set_xlabel('Tempo desde a ignição [s]', fontweight='bold'); ax.set_ylabel('T da garganta (anel de 10 mm) [K]', fontweight='bold')
ax.set_title('4. Transitório: a garganta estabiliza em segundos', fontweight='bold', fontsize=10.5)
ax.set_ylim(250, 2000); ax.legend(fontsize=8, loc='lower right'); ax.grid(True, ls='--', alpha=0.4)

plt.suptitle(f"Análise térmica da parede — Ariane 10N, missão S4 (Pc = {d['Pc']/1e5:.0f} bar, ε = {d['eps']:.0f})",
             fontsize=13, fontweight='bold')
plt.tight_layout()
plt.savefig('termica_parede_S4.png', dpi=130, bbox_inches='tight')
plt.show()
