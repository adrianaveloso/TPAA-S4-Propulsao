"""Estudo paramétrico 1: pares de propelentes alternativos (missão S4, motor de 10 N).

Para cada par varre-se a razão de mistura O/F e calcula-se, com o mesmo modelo:
termoquímica de equilíbrio (Cantera, propelentes líquidos), Isp, orçamento de massa
fechado do subsistema e temperatura da garganta (Pt-Rh, film cooling η = 0,44).

Todos os pares, incluindo o N2O4/MMH, usam o Cantera, para a comparação ser justa.
As eficiências (η_c* = η_cf = 0,96), a geometria (ε = 150, Pc = 10 bar) e o motor
são os mesmos; mudar de propelente implicaria um injetor e um motor novos.
"""
import numpy as np
import matplotlib.pyplot as plt
from motor_s4 import T_garganta as _Tg
from motor_s4 import (desempenho, perfil, termica_parede, props_par, orcamento_massa,
                      dv_finito, MATERIAIS, PROPELENTES)

PC = 10e5
EPS_RAD_PTRH = 0.25
ETA_FC = 0.44
T_LIM = MATERIAIS['Pt-Rh']['T_lim']

PARES = [  # (oxidante, combustível, intervalo de O/F, cor)
    ('N2O4', 'MMH', (1.0, 3.0), '#1f77b4'),
    ('N2O4', 'N2H4', (0.8, 2.2), '#2ca02c'),
    ('N2O4', 'UDMH', (1.5, 4.0), '#9467bd'),
    ('HTP (98%)', 'Etanol', (2.5, 7.0), '#d62728'),
    ('HTP (98%)', 'RP-1', (4.5, 11.0), '#ff7f0e'),
]
dvs = dv_finito()


def T_garganta(d, eta_fc=ETA_FC):
    """Pico na garganta (Pt-Rh), malha fina: mesma função da sensibilidade."""
    return _Tg(d, eta_fc, 'Pt-Rh', T_cool=d['props']['T_fu'])


def avalia(ox, fu, OF):
    pr = props_par(ox, fu, OF, PC)
    d = desempenho(Pc=PC, props=pr)
    o = orcamento_massa(d, dvs)
    rho_b = (1 + OF) / (OF / pr['rho_ox'] + 1 / pr['rho_fu'])
    return dict(OF=OF, Tc=pr['Tc'], M=pr['M'], gamma=pr['gamma'], Isp=d['Isp'], rho_b=rho_b,
                m_sub=o['m_sub'], folga=o['folga'], mp=o['mp'], M0=o['M0'],
                V_tq=o['V_ox'] + o['V_fu'], Tw=T_garganta(d), d=d)


res = {}
for ox, fu, (a, b), cor in PARES:
    res[(ox, fu)] = [avalia(ox, fu, of) for of in np.linspace(a, b, 26)]

# ---------------- ótimo de cada par: mínima massa do subsistema ----------------
print(f"Missão S4 | Pc = {PC/1e5:.0f} bar | ε = 150 | Pt-Rh (ε_rad = {EPS_RAD_PTRH}) | η_fc = {ETA_FC}\n")
print(f"{'Par':20s} {'O/F*':>5s} {'Tc':>6s} {'M':>6s} {'γ':>6s} {'Isp':>6s} {'ρ_b':>6s} {'V_tq':>6s} "
      f"{'m_sub':>7s} {'folga':>6s} {'T_garg':>7s} {'margem':>7s}")
otimo = {}
for ox, fu, _, _ in PARES:
    L = res[(ox, fu)]
    i = int(np.argmin([r['m_sub'] for r in L]))
    # refina o ótimo numa malha fina à volta
    fino = [avalia(ox, fu, of) for of in np.linspace(L[max(i - 1, 0)]['OF'], L[min(i + 1, len(L) - 1)]['OF'], 11)]
    r = min(fino, key=lambda z: z['m_sub'])
    otimo[(ox, fu)] = r
    print(f"{ox+'/'+fu:20s} {r['OF']:5.2f} {r['Tc']:5.0f}K {r['M']:6.2f} {r['gamma']:6.3f} {r['Isp']:5.1f}s "
          f"{r['rho_b']:5.0f} {r['V_tq']:5.1f}L {r['m_sub']:6.2f}kg {r['folga']:+5.2f} {r['Tw']:6.0f}K "
          f"{T_LIM-r['Tw']:+6.0f}K")

# η_fc mínimo para o Pt-Rh no ótimo de cada par
from scipy.optimize import brentq
print("\nη_fc mínimo para a garganta em Pt-Rh ficar abaixo de 1850 K (no O/F ótimo):")
for k, r in otimo.items():
    try:
        e = brentq(lambda e: T_garganta(r['d'], e) - T_LIM, 0.0, 0.9, xtol=1e-3)
    except ValueError:
        e = np.nan
    r['eta_min'] = e
    print(f"  {k[0]+'/'+k[1]:20s}: η_fc ≥ {e:.2f}")

# ---------------- figura ----------------
fig, axs = plt.subplots(2, 2, figsize=(14, 10), dpi=130)
for ox, fu, _, cor in PARES:
    L = res[(ox, fu)]; of = [r['OF'] for r in L]; lab = f'{ox}/{fu}'
    r = otimo[(ox, fu)]
    axs[0, 0].plot(of, [z['Isp'] for z in L], color=cor, lw=2.2, label=lab)
    axs[0, 1].plot(of, [z['m_sub'] for z in L], color=cor, lw=2.2, label=lab)
    axs[0, 1].plot(r['OF'], r['m_sub'], 'o', color=cor, ms=7)
    axs[1, 0].plot(of, [z['Tw'] for z in L], color=cor, lw=2.2, label=lab)
    axs[1, 0].plot(r['OF'], r['Tw'], 'o', color=cor, ms=7)

ax = axs[0, 0]
ax.set_xlabel('Razão de mistura O/F', fontweight='bold'); ax.set_ylabel('Isp no vácuo [s]', fontweight='bold')
ax.set_title('1. Impulso específico', fontweight='bold', fontsize=10.5); ax.legend(fontsize=8); ax.grid(True, ls='--', alpha=0.4)

ax = axs[0, 1]
ax.axhline(55.0, color='red', ls='--', lw=1.5, label='Limite (55 kg)')
ax.set_xlabel('Razão de mistura O/F', fontweight='bold'); ax.set_ylabel('Massa do subsistema propulsivo [kg]', fontweight='bold')
ax.set_title('2. Massa do subsistema (● = ótimo de cada par)', fontweight='bold', fontsize=10.5)
ax.set_ylim(46, 60); ax.legend(fontsize=8); ax.grid(True, ls='--', alpha=0.4)

ax = axs[1, 0]
ax.axhline(T_LIM, color='k', ls='--', lw=1.5, label='Limite Pt-Rh (1850 K)')
ax.set_xlabel('Razão de mistura O/F', fontweight='bold'); ax.set_ylabel('T da garganta (Pt-Rh) [K]', fontweight='bold')
ax.set_title(f'3. Temperatura da garganta (η_fc = {ETA_FC})', fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8); ax.grid(True, ls='--', alpha=0.4)

ax = axs[1, 1]
nomes = [f'{k[0].split()[0]}/\n{k[1]}' for k in otimo]
cores = [c for *_, c in PARES]
folgas = [otimo[k]['folga'] for k in otimo]
margens = [T_LIM - otimo[k]['Tw'] for k in otimo]
xx = np.arange(len(nomes))
b1 = ax.bar(xx - 0.2, folgas, 0.4, color=cores, edgecolor='k', label='Folga de massa [kg]')
ax.set_ylabel('Folga de massa [kg]', fontweight='bold'); ax.axhline(0, color='k', lw=0.8)
ax2 = ax.twinx()
b2 = ax2.bar(xx + 0.2, margens, 0.4, color=cores, edgecolor='k', hatch='//', alpha=0.6, label='Margem térmica [K]')
ax2.set_ylabel('Margem térmica da garganta [K]', fontweight='bold'); ax2.axhline(0, color='k', lw=0.8)
# os dois eixos com o zero alinhado
fr = min(min(folgas), 0) / max(folgas)
mr = min(min(margens), 0) / max(margens)
r = min(fr, mr, -0.05)
ax.set_ylim(r * max(folgas) * 1.25, max(folgas) * 1.25); ax2.set_ylim(r * max(margens) * 1.25, max(margens) * 1.25)
for i, (f, m) in enumerate(zip(folgas, margens)):
    ax.text(i - 0.2, f + 0.02 * max(folgas) if f >= 0 else f - 0.06 * max(folgas), f'{f:+.1f}', ha='center', fontsize=7.5, fontweight='bold')
    ax2.text(i + 0.2, m + 0.02 * max(margens) if m >= 0 else m - 0.06 * max(margens), f'{m:+.0f}', ha='center', fontsize=7.5, fontweight='bold')
ax.set_xticks(xx); ax.set_xticklabels(nomes, fontsize=8)
ax.set_title('4. No O/F ótimo: folga de massa (cheio) e margem térmica (tracejado)', fontweight='bold', fontsize=10.5)
ax.legend([b1, b2], ['Folga de massa [kg]', 'Margem térmica [K]'], fontsize=8, loc='upper left'); ax.grid(axis='y', ls='--', alpha=0.4)

plt.suptitle('Rastreio de propelentes — missão S4 (motor 10 N, Pc = 10 bar, ε = 150, Cantera)', fontsize=13, fontweight='bold')
plt.tight_layout()
plt.savefig('combustiveis_S4.png', dpi=130, bbox_inches='tight')
plt.show()
