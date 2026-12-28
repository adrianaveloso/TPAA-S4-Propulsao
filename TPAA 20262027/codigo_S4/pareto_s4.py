"""Decisão multiobjetivo (aula da semana 11, slides 23-26) aplicada à missão S4.

Figura 1 (pareto_combustiveis_S4.png): cinco pares de propelentes no ótimo de massa
  de cada um, com dois objetivos — massa do subsistema (minimizar) e margem térmica
  da garganta (maximizar). Fronteira de Pareto e o efeito de acrescentar a maturidade
  como terceiro atributo.
Figura 2 (admissibilidade_combustiveis_S4.png): a mesma análise em todas as alternativas,
  com dois níveis de degradação do film cooling: −10% (caso plausível) e −20% (envolvente).
Figura 3 (pareto_of_mmh_S4.png): compromisso massa–temperatura ao longo da razão de
  mistura do N2O4/MMH (o mesmo modelo da sensibilidade).

Nota: todas as figuras usam a termoquímica do Cantera. Nas figuras 1 e 2 cada par está
no seu O/F de mínima massa (o MMH a O/F = 1,69); a figura 3 percorre o O/F do MMH.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from motor_s4 import (desempenho, props_par, orcamento_massa, T_garganta, modelo_s4,
                      dv_finito, MATERIAIS, NOMINAL)

PC = 10e5
T_LIM = MATERIAIS['Pt-Rh']['T_lim']
ETA_NOM, ETA_LO, ETA_HI = 0.44, 0.352, 0.528
ETA_MID = 0.396          # película −10% (caso plausível); ETA_LO = −20% (caso envolvente)
dvs = dv_finito()

# maturidade: atributo qualitativo, sem atribuir TRL (ficha PC7)
PARES = [
    ('N2O4', 'MMH', (1.0, 3.0), '#1f77b4', 'Motor de 10 N qualificado (Ariane 10N)', True),
    ('N2O4', 'N2H4', (0.8, 2.2), '#2ca02c', 'Motor a adaptar; N2H4 congela a 2 °C', False),
    ('N2O4', 'UDMH', (1.5, 4.0), '#9467bd', 'Motor a adaptar', False),
    ('HTP (98%)', 'Etanol', (2.5, 7.0), '#d62728', 'Motor e leito catalítico por demonstrar', False),
    ('HTP (98%)', 'RP-1', (4.5, 11.0), '#ff7f0e', 'Motor e leito catalítico por demonstrar', False),
]


def avalia(ox, fu, of):
    d = desempenho(Pc=PC, props=props_par(ox, fu, of, PC))
    return d, orcamento_massa(d, dvs)['m_sub']


alt = []
for ox, fu, (a, b), cor, mat, qualif in PARES:
    ofs = np.linspace(a, b, 26)
    ms = [avalia(ox, fu, o)[1] for o in ofs]
    i = int(np.argmin(ms))
    fino = np.linspace(ofs[max(i - 1, 0)], ofs[min(i + 1, 25)], 21)
    of = fino[int(np.argmin([avalia(ox, fu, o)[1] for o in fino]))]
    d, m = avalia(ox, fu, of)
    Tc = d['props']['T_fu']
    T = {e: T_garganta(d, e, 'Pt-Rh', Tc) for e in (ETA_LO, ETA_MID, ETA_NOM, ETA_HI)}
    emin = brentq(lambda e: T_garganta(d, e, 'Pt-Rh', Tc) - T_LIM, 0.2, 0.8, xtol=1e-4)
    alt.append(dict(nome=f"{ox.split()[0]}/{fu}", of=of, m=m, T=T, marg=T_LIM - T[ETA_NOM],
                    marg_min=T_LIM - T[ETA_LO], marg_mid=T_LIM - T[ETA_MID], emin=emin, cor=cor, mat=mat, qualif=qualif))


def domina(a, b, criterios):
    """a domina b: não é pior em nenhum critério e é estritamente melhor em pelo menos um."""
    melhor_ou_igual = all(ca >= cb for ca, cb in zip(criterios(a), criterios(b)))
    estrit = any(ca > cb for ca, cb in zip(criterios(a), criterios(b)))
    return melhor_ou_igual and estrit


crit2 = lambda z: (-z['m'], z['marg'])                    # maximizar: −massa, margem
crit3 = lambda z: (-z['m'], z['marg'], int(z['qualif']))  # + maturidade
for z in alt:
    z['dom2'] = [w['nome'] for w in alt if domina(w, z, crit2)]
    z['dom3'] = [w['nome'] for w in alt if domina(w, z, crit3)]

print(f"{'Par':12s} {'O/F':>5s} {'m_sub':>7s} {'T nom':>7s} {'margem':>7s} {'marg. −10%':>10s} {'marg. −20%':>10s} "
      f"{'η_fc mín':>8s}  dominado (2 crit.)   dominado (3 crit.)")
for z in alt:
    print(f"{z['nome']:12s} {z['of']:5.2f} {z['m']:6.2f}kg {z['T'][ETA_NOM]:6.0f}K {z['marg']:+6.0f}K "
          f"{z['marg_mid']:+9.0f}K {z['marg_min']:+9.0f}K {z['emin']:8.3f}  "
          f"{', '.join(z['dom2']) or 'não':20s} {', '.join(z['dom3']) or 'não'}")

# ============================== Figura 1 ==============================
fig, ax = plt.subplots(figsize=(9.5, 6.6), dpi=140)
nd = sorted([z for z in alt if not z['dom2']], key=lambda z: z['m'])
ax.plot([z['m'] for z in nd], [z['marg'] for z in nd], '-', color='gray', lw=1.6, zorder=1,
        label='Fronteira de Pareto (massa, margem)')
for z in alt:
    cheio = not z['dom2']
    ax.scatter(z['m'], z['marg'], s=170, marker='o', zorder=3, facecolor=z['cor'] if cheio else 'white',
               edgecolor=z['cor'], linewidth=2.4)
    if z['qualif']:
        ax.scatter(z['m'], z['marg'], s=430, marker='o', facecolor='none', edgecolor='k', lw=1.4, ls='--', zorder=2)
    txt = f"{z['nome']} (O/F {z['of']:.2f})"
    if z['dom2']:
        txt += f"\ndominado por {z['dom2'][0]}" if len(z['dom2']) == 1 else f"\ndominado por {len(z['dom2'])} alternativas"
    if z['dom2'] and not z['dom3']:
        txt += "\nnão dominado com a maturidade"
    off = {'N2O4/MMH': (-14, -34), 'N2O4/N2H4': (12, 6), 'N2O4/UDMH': (14, 4),
           'HTP/Etanol': (-12, -26), 'HTP/RP-1': (12, 4)}[z['nome']]
    ax.annotate(txt, (z['m'], z['marg']), xytext=off, textcoords='offset points', fontsize=8.3,
                ha='right' if off[0] < 0 else 'left', color='k')
ax.scatter([], [], s=90, facecolor='gray', edgecolor='gray', label='Não dominado (2 critérios)')
ax.scatter([], [], s=90, facecolor='white', edgecolor='gray', lw=2, label='Dominado (2 critérios)')
ax.scatter([], [], s=200, facecolor='none', edgecolor='k', ls='--', label='Motor de 10 N já qualificado')
ax.annotate('', xy=(46.9, 245), xytext=(47.9, 205), arrowprops=dict(arrowstyle='->', lw=1.5, color='gray'))
ax.text(47.0, 250, 'melhor', color='gray', fontsize=9, style='italic')
ax.set_xlabel('Massa do subsistema propulsivo [kg]  (minimizar)', fontweight='bold')
ax.set_ylabel('Margem térmica da garganta, 1850 K − T [K]  (maximizar)', fontweight='bold')
ax.set_title('Pareto dos propelentes — missão S4 (Pt-Rh, η_fc = 0,44, Pc = 10 bar, ε = 150)',
             fontweight='bold', fontsize=10.5)
ax.set_xlim(46.6, 50.6); ax.set_ylim(0, 270)
ax.legend(fontsize=8, loc='center right'); ax.grid(True, ls='--', alpha=0.4)
fig.text(0.01, 0.005, 'Cada par no seu O/F de mínima massa (Cantera). A dominância vale só para '
         'os atributos e condições avaliados.', fontsize=7.5, style='italic')
plt.tight_layout(rect=(0, 0.02, 1, 1))
plt.savefig('pareto_combustiveis_S4.png', dpi=140, bbox_inches='tight')
plt.show()

# ============================== Figura 2 ==============================
fig, ax = plt.subplots(figsize=(10.5, 6.0), dpi=140)
ordem = sorted(alt, key=lambda z: z['marg_min'])
VERDE, VERM = '#2ca02c', '#d62728'
for i, z in enumerate(ordem):
    lo, mid, nomT, hi = z['T'][ETA_HI], z['T'][ETA_MID], z['T'][ETA_NOM], z['T'][ETA_LO]
    ax.plot([lo, hi], [i, i], color=z['cor'], lw=7, alpha=0.30, solid_capstyle='round')
    ax.plot([lo, mid], [i, i], color=z['cor'], lw=7, alpha=0.55, solid_capstyle='round')
    ax.plot(nomT, i, 'o', color=z['cor'], ms=11, mec='k', zorder=3)
    ax.plot(mid, i, 'D', color=VERDE if mid <= T_LIM else VERM, ms=9, mec='k', zorder=3)
    ax.plot(hi, i, 's' if hi <= T_LIM else 'X', color=VERDE if hi <= T_LIM else VERM, ms=10, mec='k', zorder=3)
    for xx, v in ((2150, T_LIM - nomT), (2250, T_LIM - mid), (2350, T_LIM - hi)):
        ax.text(xx, i, f"{v:+.0f} K", va='center', ha='right', fontsize=9, fontweight='bold' if xx > 2150 else 'normal',
                color='k' if xx == 2150 else (VERDE if v >= 0 else VERM))
    ax.text(2430, i, f"{z['emin']:.2f}", va='center', ha='center', fontsize=9)
for xx, t in ((2150, 'Margem\nnominal'), (2250, 'Margem\n−10%'), (2350, 'Margem\n−20%'), (2430, 'η_fc\nmínimo')):
    ax.text(xx, len(ordem) - 0.35, t, ha='right' if xx < 2400 else 'center', va='bottom', fontsize=8.5, fontweight='bold')
ax.axvline(T_LIM, color='k', ls='--', lw=1.4)
ax.text(T_LIM + 5, -0.75, '1850 K (Pt-Rh)', fontsize=8)
ax.plot([], [], 'o', color='gray', mec='k', ms=9, label='Nominal (η_fc = 0,44)')
ax.plot([], [], 'D', color='gray', mec='k', ms=8, label='Película −10% (η_fc = 0,396): caso plausível')
ax.plot([], [], 's', color='gray', mec='k', ms=8, label='Película −20% (η_fc = 0,352): caso envolvente')
ax.plot([], [], 's', color=VERDE, ms=8, label='cumpre'); ax.plot([], [], 'X', color=VERM, ms=9, label='não cumpre')
ax.legend(fontsize=7.8, loc='lower left', ncol=2)
ax.set_yticks(range(len(ordem))); ax.set_yticklabels([z['nome'] for z in ordem], fontweight='bold')
ax.set_xlim(1450, 2470); ax.set_ylim(-1.9, len(ordem) + 0.1)
ax.set_xlabel('Temperatura da parede na garganta [K]', fontweight='bold')
ax.set_title('Admissibilidade das alternativas para dois níveis de degradação do film cooling', fontweight='bold', fontsize=10.5)
ax.grid(axis='x', ls='--', alpha=0.4)
plt.tight_layout()
plt.savefig('admissibilidade_combustiveis_S4.png', dpi=140, bbox_inches='tight')
plt.show()

# ============================== Figura 3 ==============================
ofs = np.linspace(1.30, 2.20, 46)
R = [modelo_s4(OF=o) for o in ofs]
m = np.array([r['m_sub'] for r in R]); T = np.array([r['Tw'] for r in R])
nd = np.array([not any((m[j] <= m[i] and T[j] <= T[i]) and (m[j] < m[i] or T[j] < T[i])
                       for j in range(len(ofs))) for i in range(len(ofs))])
fig, ax = plt.subplots(figsize=(9.5, 6.2), dpi=140)
ax.plot(m, T, '-', color='lightgray', lw=2, zorder=1)
sc = ax.scatter(m, T, c=ofs, cmap='viridis', s=[60 if k else 22 for k in nd],
                edgecolor=['k' if k else 'none' for k in nd], zorder=2)
plt.colorbar(sc, ax=ax, pad=0.02).set_label('Razão de mistura O/F', fontweight='bold')
nom = modelo_s4()
ax.plot(nom['m_sub'], nom['Tw'], '*', color='red', ms=18, mec='k', zorder=4, label='Nominal (O/F = 1,625)')
for o in (1.40, 1.90):
    r = modelo_s4(OF=o)
    ax.annotate(f'O/F = {o:.2f}', (r['m_sub'], r['Tw']), xytext=(8, -4), textcoords='offset points', fontsize=8.5)
imin = int(np.argmin(m))
ax.annotate(f'massa mínima\n(O/F = {ofs[imin]:.2f})', (m[imin], T[imin]), xytext=(40, 30), textcoords='offset points',
            fontsize=8.5, arrowprops=dict(arrowstyle='->', lw=1))
ax.axhline(T_LIM, color='k', ls='--', lw=1.4, label='Limite Pt-Rh (1850 K)')
ax.scatter([], [], s=60, c='gray', edgecolor='k', label='Não dominado (contorno preto)')
ax.set_xlabel('Massa do subsistema propulsivo [kg]  (minimizar)', fontweight='bold')
ax.set_ylabel('T da parede na garganta [K]  (minimizar)', fontweight='bold')
ax.set_title('Compromisso massa–temperatura ao longo de O/F — N2O4/MMH (Pc = 10 bar, η_fc = 0,44)',
             fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8.5, loc='center right'); ax.grid(True, ls='--', alpha=0.4)
plt.tight_layout()
plt.savefig('pareto_of_mmh_S4.png', dpi=140, bbox_inches='tight')
plt.show()
print(f"\nO/F não dominados: {ofs[nd].min():.2f} – {ofs[nd].max():.2f} | massa mínima em O/F = {ofs[imin]:.2f} "
      f"({m[imin]:.2f} kg, {T[imin]:.0f} K)")
