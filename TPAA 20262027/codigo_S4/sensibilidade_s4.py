"""Análise de sensibilidade — Atividade 3 (missão S4, N2O4/MMH, garganta em Pt-Rh).

Pergunta: a garganta em Pt-Rh mantém-se abaixo de 1850 K (e o subsistema abaixo de
55 kg) quando a razão de mistura, a pressão de câmara e a eficiência do film cooling
variam nos intervalos plausíveis?

Saída principal: T da parede na garganta [K] (requisito ≤ 1850 K).
Verificação:     massa do subsistema propulsivo [kg] (requisito ≤ 55 kg).
Entradas:        O/F (escolha de projeto), Pc (escolha de projeto), η_fc (parâmetro incerto).
Em cada avaliação o modelo recalcula todas as dependentes (motor_s4.modelo_s4).

Métodos (aula da semana 11): sensibilidade local normalizada S* por diferenças
finitas centrais com vários passos; varrimentos OAT nos intervalos; verificação da
não linearidade; tornado; limiares de cumprimento; interações; cenários.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from motor_s4 import modelo_s4, NOMINAL, MATERIAIS

T_LIM = MATERIAIS['Pt-Rh']['T_lim']
M_LIM = 55.0

# entrada: (chave, rótulo, unidade para mostrar, fator de conversão, nominal, mínimo, máximo, papel)
ENTRADAS = [
    ('OF', 'O/F', '–', 1.0, 1.625, 1.40, 1.90, 'Escolha de projeto'),
    ('Pc', 'Pc', 'bar', 1e5, 10.0, 7.0, 13.0, 'Escolha de projeto'),
    ('eta_fc', 'η_fc', '–', 1.0, 0.44, 0.352, 0.528, 'Parâmetro incerto'),
]
SAIDAS = [('Tw', 'T garganta', 'K'), ('m_sub', 'Massa subsistema', 'kg')]


def f(**x):
    """Chama o modelo com as entradas em unidades de apresentação (Pc em bar)."""
    kw = {k: v * fc for (k, _, _, fc, *_ ) in ENTRADAS for kk, v in x.items() if kk == k}
    return modelo_s4(**kw)


nom = f()
print("=" * 78)
print(f"Referência S0: O/F = 1,625 | Pc = 10 bar | η_fc = 0,44  ->  T garganta = {nom['Tw']:.1f} K "
      f"(margem {T_LIM-nom['Tw']:+.0f} K) | m_sub = {nom['m_sub']:.2f} kg (folga {nom['folga']:+.2f} kg)")
print("=" * 78)

# ---------------- 1. sensibilidade local normalizada, vários passos ----------------
print("\n1) Sensibilidade local normalizada S* = (x0/y0)·∂y/∂x  (diferenças centrais)")
print(f"{'Entrada':8s} {'Saída':18s} {'h = 1%':>9s} {'h = 2%':>9s} {'h = 5%':>9s}   {'∂y/∂x (h=1%)':>16s}")
S_est = {}
for k, lab, un, fc, x0, lo, hi, papel in ENTRADAS:
    for ks, labs, uns in SAIDAS:
        vals = []
        for hrel in (0.01, 0.02, 0.05):
            h = hrel * x0
            yp, ym = f(**{k: x0 + h})[ks], f(**{k: x0 - h})[ks]
            d = (yp - ym) / (2 * h)
            vals.append(d * x0 / nom[ks])
            if hrel == 0.01:
                d1 = d
        S_est[(k, ks)] = vals[0]
        print(f"{lab:8s} {labs:18s} {vals[0]:+9.4f} {vals[1]:+9.4f} {vals[2]:+9.4f}   {d1:+12.2f} {uns}/{un}")

# ---------------- 2. OAT nos intervalos + não linearidade ----------------
print("\n2) Varrimentos OAT (restantes entradas no nominal) e verificação da não linearidade")
OAT = {}
for k, lab, un, fc, x0, lo, hi, papel in ENTRADAS:
    xs = np.linspace(lo, hi, 25)
    rs = [f(**{k: x}) for x in xs]
    OAT[k] = (xs, rs)
    for ks, labs, uns in SAIDAS:
        y_lo, y_hi = rs[0][ks], rs[-1][ks]
        S = S_est[(k, ks)]
        lin_lo = nom[ks] * (1 + S * (lo - x0) / x0)
        lin_hi = nom[ks] * (1 + S * (hi - x0) / x0)
        print(f"  {lab:6s} [{lo:g}; {hi:g}] {un:3s} -> {labs:16s}: exato {y_lo:8.1f} / {y_hi:8.1f} {uns}  "
              f"| linear {lin_lo:8.1f} / {lin_hi:8.1f}  | desvio {y_lo-lin_lo:+6.1f} / {y_hi-lin_hi:+6.1f}")

# ---------------- 3. limiares de cumprimento (uma entrada de cada vez) ----------------
print("\n3) Limiares: valor de cada entrada em que T garganta = 1850 K (restantes no nominal)")
LIMIAR = {}
for k, lab, un, fc, x0, lo, hi, papel in ENTRADAS:
    g = lambda x: f(**{k: x})['Tw'] - T_LIM
    a, b = {'OF': (1.0, 3.0), 'Pc': (3.0, 40.0), 'eta_fc': (0.2, 0.7)}[k]
    xs = np.linspace(a, b, 60); gs = [g(x) for x in xs]
    raizes = [brentq(g, xs[i], xs[i + 1], xtol=1e-4) for i in range(len(xs) - 1) if np.sign(gs[i]) != np.sign(gs[i + 1])]
    LIMIAR[k] = raizes
    txt = ', '.join(f'{r:.3g} {un}' for r in raizes) if raizes else f'não atinge 1850 K em [{a}; {b}]'
    dentro = any(lo <= r <= hi for r in raizes)
    print(f"  {lab:6s}: {txt}  {'<- DENTRO do intervalo' if dentro else '(fora do intervalo)'}")

# ---------------- 4. interações ----------------
print("\n4) Interações: amplitude do efeito de O/F e de Pc (nos seus intervalos) para diferentes η_fc")
for eta in (0.352, 0.44, 0.528):
    dOF = f(OF=1.90, eta_fc=eta)['Tw'] - f(OF=1.40, eta_fc=eta)['Tw']
    dPc = f(Pc=13.0, eta_fc=eta)['Tw'] - f(Pc=7.0, eta_fc=eta)['Tw']
    print(f"  η_fc = {eta:.3f}: ΔT(O/F 1,40→1,90) = {dOF:+6.1f} K | ΔT(Pc 7→13 bar) = {dPc:+6.1f} K")

# ---------------- 5. cenários ----------------
CEN = [
    ('S0', 'Referência', dict(OF=1.625, Pc=10.0, eta_fc=0.44)),
    ('S1', 'Projeto agressivo (O/F e Pc altos)', dict(OF=1.90, Pc=13.0, eta_fc=0.44)),
    ('S2a', 'Película −10% (plausível)', dict(OF=1.625, Pc=10.0, eta_fc=0.396)),
    ('S2b', 'Película −20% (envolvente)', dict(OF=1.625, Pc=10.0, eta_fc=0.352)),
    ('S3', 'Combinação crítica (−20%)', dict(OF=1.90, Pc=13.0, eta_fc=0.352)),
    ('S4', 'Conservador + película −10%', dict(OF=1.45, Pc=7.0, eta_fc=0.396)),
]
print("\n5) Cenários")
print(f"  {'':3s} {'O/F':>5s} {'Pc':>5s} {'η_fc':>6s} {'T garg.':>8s} {'margem':>7s} {'m_sub':>7s} {'folga':>6s}  admissível  η_fc mín.")
RES_CEN = []
for nome, desc, x in CEN:
    r = f(**x)
    etamin = brentq(lambda e: f(OF=x['OF'], Pc=x['Pc'], eta_fc=e)['Tw'] - T_LIM, 0.2, 0.7, xtol=1e-4)
    ok = r['Tw'] <= T_LIM and r['m_sub'] <= M_LIM
    RES_CEN.append((nome, desc, x, r, ok, etamin))
    print(f"  {nome:3s} {x['OF']:5.3f} {x['Pc']:5.1f} {x['eta_fc']:6.3f} {r['Tw']:7.0f}K {T_LIM-r['Tw']:+6.0f}K "
          f"{r['m_sub']:6.2f}kg {M_LIM-r['m_sub']:+5.2f}   {'sim' if ok else 'NÃO':9s}  {etamin:.3f}   ({desc})")

# ---------------- figura ----------------
fig, axs = plt.subplots(2, 2, figsize=(14, 10.5), dpi=130)
cores = {'OF': '#1f77b4', 'Pc': '#2ca02c', 'eta_fc': '#d62728'}

ax = axs[0, 0]
for k, lab, un, fc, x0, lo, hi, papel in ENTRADAS:
    xs, rs = OAT[k]
    ax.plot((xs - x0) / x0 * 100, [r['Tw'] for r in rs], color=cores[k], lw=2.4,
            label=f"{lab} ∈ [{lo:g}; {hi:g}] {un if un != '–' else ''}  (S* = {S_est[(k, 'Tw')]:+.2f})")
ax.axhline(T_LIM, color='k', ls='--', lw=1.4, label='Limite Pt-Rh (1850 K)')
ax.axvline(0, color='gray', lw=0.8)
ax.set_xlabel('Variação da entrada face ao nominal [%]', fontweight='bold')
ax.set_ylabel('T da parede na garganta [K]', fontweight='bold')
ax.set_title('1. Varrimentos individuais (OAT)', fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8); ax.grid(True, ls='--', alpha=0.4)

ax = axs[0, 1]
lin = []
for k, lab, un, fc, x0, lo, hi, papel in ENTRADAS:
    xs, rs = OAT[k]
    lin.append((lab, lo, hi, un, rs[0]['Tw'], rs[-1]['Tw'], k))
lin.sort(key=lambda z: abs(z[5] - z[4]))
for i, (lab, lo, hi, un, ylo, yhi, k) in enumerate(lin):
    for xv, yv, a in ((lo, ylo, 0.55), (hi, yhi, 0.95)):
        ax.barh(i, yv - nom['Tw'], left=nom['Tw'], color=cores[k], alpha=a, edgecolor='k', height=0.55)
        ax.text(yv + (6 if yv > nom['Tw'] else -6), i, f'{yv:.0f} K\n({lab} = {xv:g})', va='center',
                ha='left' if yv > nom['Tw'] else 'right', fontsize=7.5)
ax.axvline(nom['Tw'], color='k', lw=1.2); ax.axvline(T_LIM, color='red', ls='--', lw=1.4)
ax.text(T_LIM + 4, -0.42, '1850 K', color='red', fontsize=8)
ax.set_yticks(range(len(lin))); ax.set_yticklabels([z[0] for z in lin], fontsize=10, fontweight='bold')
ax.set_xlim(1480, 2120); ax.set_xlabel('T da parede na garganta [K]', fontweight='bold')
ax.set_title(f"2. Tornado (em torno de S0 = {nom['Tw']:.0f} K)", fontweight='bold', fontsize=10.5)
ax.grid(axis='x', ls='--', alpha=0.4)

ax = axs[1, 0]
ofs = np.linspace(1.3, 2.1, 29); etas = np.linspace(0.33, 0.56, 24)
Z = np.array([[f(OF=o, eta_fc=e)['Tw'] for o in ofs] for e in etas])
cf = ax.contourf(ofs, etas, Z, levels=22, cmap='inferno')
plt.colorbar(cf, ax=ax, pad=0.02).set_label('T garganta [K]', fontweight='bold')
for pc, ls in ((7.0, ':'), (10.0, '-'), (13.0, '--')):
    Zp = Z if pc == 10.0 else np.array([[f(OF=o, Pc=pc, eta_fc=e)['Tw'] for o in ofs] for e in etas])
    cs = ax.contour(ofs, etas, Zp, levels=[T_LIM], colors='cyan', linewidths=2, linestyles=ls)
    ax.plot([], [], color='cyan', ls=ls, lw=2, label=f'1850 K com Pc = {pc:.0f} bar')
ax.add_patch(plt.Rectangle((1.40, 0.352), 0.50, 0.176, fill=False, ec='white', ls='-.', lw=1.4))
for nome, desc, x, r, ok, em in RES_CEN:
    ax.plot(x['OF'], x['eta_fc'], 'o' if ok else 'X', color='lime' if ok else 'red', mec='k', ms=9)
    ax.annotate(nome, (x['OF'], x['eta_fc']), xytext=(6, 4), textcoords='offset points', color='white', fontsize=9, fontweight='bold')
ax.set_xlabel('Razão de mistura O/F', fontweight='bold'); ax.set_ylabel('Eficiência de film cooling η_fc', fontweight='bold')
ax.set_title('3. Interação O/F × η_fc (admissível acima das linhas)', fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8, loc='upper right', facecolor='#333', labelcolor='white')

ax = axs[1, 1]
nm = [c[0] for c in RES_CEN]; mT = [T_LIM - c[3]['Tw'] for c in RES_CEN]; mM = [M_LIM - c[3]['m_sub'] for c in RES_CEN]
xx = np.arange(len(nm))
cor = ['#2ca02c' if c[4] else '#d62728' for c in RES_CEN]
b1 = ax.bar(xx - 0.2, mT, 0.4, color=cor, edgecolor='k')
ax.axhline(0, color='k', lw=1)
ax.set_ylabel('Margem térmica 1850 K − T [K]', fontweight='bold')
ax2 = ax.twinx()
b2 = ax2.bar(xx + 0.2, mM, 0.4, color='#9ecae1', edgecolor='k', hatch='//')
ax2.set_ylabel('Folga de massa 55 kg − m [kg]', fontweight='bold')
lim = max(abs(min(mT)), max(mT)) * 1.25; ax.set_ylim(-lim, lim)
lm = max(mM) * 1.25; ax2.set_ylim(-lm, lm)
for i, (a, b) in enumerate(zip(mT, mM)):
    ax.text(i - 0.2, a + (8 if a >= 0 else -8), f'{a:+.0f}', ha='center', va='bottom' if a >= 0 else 'top', fontsize=8, fontweight='bold')
    ax2.text(i + 0.2, b + 0.1, f'{b:+.1f}', ha='center', va='bottom', fontsize=8)
ax.set_xticks(xx); ax.set_xticklabels([f"{c[0]}\n{c[1]}".replace(' (', '\n(').replace(' + ', '\n+ ') for c in RES_CEN], fontsize=7)
ax.set_title('4. Cenários: margem térmica (cheio) e folga de massa (tracejado)', fontweight='bold', fontsize=10.5)
ax.legend([b1, b2], ['Margem térmica [K]', 'Folga de massa [kg]'], fontsize=8, loc='lower left')
ax.grid(axis='y', ls='--', alpha=0.4)

plt.suptitle('Análise de sensibilidade — temperatura da garganta (Pt-Rh), missão S4, N2O4/MMH', fontsize=13, fontweight='bold')
plt.tight_layout()
plt.savefig('sensibilidade_S4.png', dpi=130, bbox_inches='tight')
plt.show()
