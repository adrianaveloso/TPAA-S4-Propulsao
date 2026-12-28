"""Correção orbital S4: queimas finitas do motor de 10 N.

Gera dv_finito.json (lido por motor_s4.dv_finito) e a figura orbita_queimas_finitas_S4.png.
"""
import json
import numpy as np
import matplotlib.pyplot as plt
from queima_finita import campanha, R_L
from motor_s4 import desempenho, M0_SAT, NOMES_QUEIMAS

d = desempenho()
ALT_APOGEU_INI = 130000.0  # apogeu da órbita inicial [km de altitude]; perigeu 200 km
print(f"Isp usado: {d['Isp']:.1f} s | F = {d['F']:.0f} N\n")

print('--- A) Plano atual: chegada com perilúnio a 100 km ---')
plano, v_inf = campanha(F=d['F'], Isp=d['Isp'], m0=M0_SAT, alt_apogeu_ini=ALT_APOGEU_INI)
print('\n--- B) Corrigido: perilúnio de chegada ajustado para ficar a 100 km após a captura ---')
corr, _ = campanha(F=d['F'], Isp=d['Isp'], m0=M0_SAT, alt_chegada='auto', alt_apogeu_ini=ALT_APOGEU_INI)
alt_cheg = corr[5][2]['rp_ini'] - R_L
print(f"\nPerilúnio de chegada necessário: {alt_cheg:.0f} km de altitude")

dv_imp = [l[1] for l in corr]
dv_fin = [l[2]['dv'] for l in corr]
with open('dv_finito.json', 'w') as f:
    json.dump(dict(nomes=NOMES_QUEIMAS, dv=dv_fin, dv_impulsivo=dv_imp, Isp=d['Isp'], F=d['F'],
                   alt_chegada_lua_km=alt_cheg, alt_apogeu_ini_km=ALT_APOGEU_INI, v_inf_ms=v_inf * 1000), f, indent=1)
print('dv_finito.json escrito.')

# ------------------------------------------------------------------------------
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8), dpi=130)
idx = np.arange(len(NOMES_QUEIMAS)); w = 0.38
lbl = [n.replace(' (TLI)', '\n(TLI)') for n in NOMES_QUEIMAS]

ax = axs[0]
ax.bar(idx - w / 2, dv_imp, w, color='#9ecae1', edgecolor='k', label=f'Impulsivo ({sum(dv_imp):.1f} m/s)')
ax.bar(idx + w / 2, dv_fin, w, color='#3182bd', edgecolor='k', label=f'Queima finita 10 N ({sum(dv_fin):.1f} m/s)')
for i, (a, b) in enumerate(zip(dv_imp, dv_fin)):
    if b - a > 2:
        ax.text(i + w / 2, b + 4, f'+{b-a:.1f}', ha='center', fontsize=7.5, fontweight='bold')
ax.set_xticks(idx); ax.set_xticklabels(lbl, rotation=60, fontsize=7.5)
ax.set_ylabel('Δv [m/s]', fontweight='bold'); ax.set_title('1. Δv por manobra', fontweight='bold', fontsize=10.5)
ax.legend(fontsize=8); ax.grid(axis='y', ls='--', alpha=0.4)

ax = axs[1]
tb = [l[2]['tb'] / 60 for l in corr]
cores = ['#1f77b4'] * 5 + ['#d95f02'] * 5
ax.bar(idx, tb, color=cores, edgecolor='k')
for i, t in enumerate(tb):
    ax.text(i, t + 0.8, f'{t:.0f}', ha='center', fontsize=7.5, fontweight='bold')
ax.set_xticks(idx); ax.set_xticklabels(lbl, rotation=60, fontsize=7.5)
ax.set_ylabel('Duração da queima [min]', fontweight='bold')
ax.set_title(f'2. Tempo de queima (total {sum(tb)/60:.2f} h)', fontweight='bold', fontsize=10.5)
ax.grid(axis='y', ls='--', alpha=0.4)

ax = axs[2]
il = np.arange(5)
alt_a = [plano[5 + j][2]['rp_f'] - R_L for j in range(5)]
alt_b = [corr[5 + j][2]['rp_f'] - R_L for j in range(5)]
ax.plot(il, alt_a, 'o-', color='#d62728', lw=2, label='Chegada a 100 km (plano atual)')
ax.plot(il, alt_b, 's-', color='#2ca02c', lw=2, label=f'Chegada a {alt_cheg:.0f} km (corrigido)')
ax.axhline(100, color='k', ls=':', lw=1.2, label='Perilúnio nominal (100 km)')
ax.set_xticks(il); ax.set_xticklabels(NOMES_QUEIMAS[5:], rotation=30, fontsize=8)
ax.set_ylabel('Altitude do perilúnio após a queima [km]', fontweight='bold')
ax.set_title('3. Perilúnio após cada queima (cada uma parte de 100 km)', fontweight='bold', fontsize=10.5)
ax.text(2.5, 60, 'Reduções: ~20 km de queda cada,\ncorrigível com 2–5 m/s no apolúnio', ha='center', fontsize=8, style='italic')
ax.set_ylim(0, 130); ax.legend(fontsize=8, loc='lower right'); ax.grid(True, ls='--', alpha=0.4)

plt.suptitle('Missão S4: efeito das queimas finitas do Ariane 10N (2 corpos, impulso tangencial centrado no periapsis)',
             fontsize=12, fontweight='bold')
plt.tight_layout()
plt.savefig('orbita_queimas_finitas_S4.png', dpi=130, bbox_inches='tight')
plt.show()
