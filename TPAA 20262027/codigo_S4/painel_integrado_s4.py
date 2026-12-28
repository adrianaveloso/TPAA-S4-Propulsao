"""Painel integrado S4: arquitetura, queimas, consumo e orçamento de massa.

Perfil de 10 queimas com Δv de queimas finitas (dv_finito.json, gerado por
orbita_s4.py). O propelente, os tanques e o sistema de hélio são calculados;
só a massa do motor e das válvulas é estimativa.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from motor_s4 import (desempenho, perfil, termica_parede, MATERIAIS, dv_finito, consumo,
                      massa_tanque_esferico, NOMES_QUEIMAS, DV_IMPULSIVO, orcamento_massa)

EPS_RAD_PTRH = 0.25        # igual a termica_s4.py

d = desempenho()
p = d['props']
dvs = dv_finito()
o = orcamento_massa(d, dvs)          # parâmetros em motor_s4.ORCAMENTO_BASE
globals().update(o)
globals().update(o['parametros'])
M0, dv_total = o['M0'], o['dv_total']
P_TANQUE = o['P_tanque']

x, R = perfil(d)
Tw_pt = termica_parede(d, x, R, MATERIAIS['Pt-Rh']['k'], eps_rad=EPS_RAD_PTRH)['Ti'].max()

print(f"Massa inicial do satélite (orçamento fechado): {M0:.2f} kg = {M_SECA_NAO_PROP:.0f} kg + {m_sub:.2f} kg de subsistema")
print(f"Isp = {d['Isp']:.1f} s | Δv = {dv_total:.1f} m/s (queimas {sum(dvs):.1f} + correções {DV_CORRECOES:.1f}; "
      f"impulsivo {sum(DV_IMPULSIVO):.1f})")
print(f"Propelente: {mp_util:.2f} kg utilizável + {mp_res:.2f} kg resíduos = {mp:.2f} kg | "
      f"queima total {sum(c['tb'])/3600:.2f} h | maior queima {max(c['tb'])/60:.1f} min")
print(f"N2O4 {m_ox:.2f} kg ({V_ox:.1f} L, tanque {mt_ox:.2f} kg) | MMH {m_fu:.2f} kg ({V_fu:.1f} L, tanque {mt_fu:.2f} kg)")
print(f"Hélio: {m_he_gas:.3f} kg de gás + reservatório {V_he_L:.1f} L de {mt_he:.2f} kg = {m_he:.2f} kg")
print(f"Hardware {m_hw:.2f} kg | subsistema {m_sub:.2f} kg (limite {LIMITE} kg, folga {LIMITE-m_sub:.2f} kg)")

fig = plt.figure(figsize=(14, 10), dpi=130)
gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.25)

# 1. esquema
ax1 = fig.add_subplot(gs[0, 0]); ax1.set_xlim(0, 10); ax1.set_ylim(0, 6); ax1.axis('off')
ax1.set_title('1. Arquitetura: tanques Ti-6Al-4V e Ariane 10N', fontweight='bold', fontsize=10.5)
ax1.add_patch(patches.Circle((1.2, 3.0), 0.55, facecolor='#d9d9d9', edgecolor='black', lw=1.5))
ax1.text(1.2, 3.0, f'Hélio\n{P_HE0/1e5:.0f} bar\n{m_he:.2f} kg', ha='center', va='center', fontsize=7.5, fontweight='bold')
ax1.add_patch(patches.FancyBboxPatch((2.6, 3.8), 1.7, 1.3, boxstyle="round,pad=0.2", facecolor='#ff9999', edgecolor='#b30000', lw=1.5))
ax1.text(3.45, 4.45, f'N2O4: {m_ox:.1f} kg ({V_ox:.1f} L)\nCasco Ti: {mt_ox:.2f} kg\nR = {R_ox*100:.1f} cm', ha='center', va='center', fontsize=7.2, fontweight='bold')
ax1.add_patch(patches.FancyBboxPatch((2.6, 0.9), 1.7, 1.3, boxstyle="round,pad=0.2", facecolor='#99ccff', edgecolor='#004d99', lw=1.5))
ax1.text(3.45, 1.55, f'MMH: {m_fu:.1f} kg ({V_fu:.1f} L)\nCasco Ti: {mt_fu:.2f} kg\nR = {R_fu*100:.1f} cm', ha='center', va='center', fontsize=7.2, fontweight='bold')
ax1.plot([1.75, 2.4, 2.4, 2.6], [3.0, 3.0, 4.45, 4.45], 'k-', lw=1.5)
ax1.plot([2.4, 2.4, 2.6], [3.0, 1.55, 1.55], 'k-', lw=1.5)
ax1.plot([4.5, 5.4, 5.4, 5.8], [4.45, 4.45, 3.3, 3.3], color='#b30000', lw=2)
ax1.plot([4.5, 5.4, 5.4, 5.8], [1.55, 1.55, 2.7, 2.7], color='#004d99', lw=2)
nx = [5.8, 7.0, 7.5, 9.4, 9.4, 7.5, 7.0, 5.8]; ny = [3.65, 3.65, 3.22, 4.25, 1.75, 2.78, 2.35, 2.35]
ax1.add_patch(patches.Polygon(np.column_stack([nx, ny]), closed=True, facecolor='#ffcc66', edgecolor='#cc6600', lw=2, alpha=0.85))
ax1.text(6.4, 3.0, f"Câmara\nPc={d['Pc']/1e5:.0f} bar\nTc={d['Tc']:.0f} K", ha='center', va='center', fontsize=7.5, fontweight='bold')
ax1.annotate(f"Garganta (Pt-Rh)\nDt={d['Dt']*1000:.2f} mm\nTw={Tw_pt:.0f} K", xy=(7.5, 3.22), xytext=(7.1, 4.85),
             arrowprops=dict(arrowstyle='->', lw=1.2), fontsize=7.5, fontweight='bold', ha='center')
ax1.annotate(f"Saída vácuo\nDe={d['De']*1000:.1f} mm\nIsp={d['Isp']:.0f} s", xy=(9.4, 4.25), xytext=(8.85, 4.85),
             arrowprops=dict(arrowstyle='->', lw=1.2), fontsize=7.5, fontweight='bold', ha='center')

# 2. queimas
ax2 = fig.add_subplot(gs[0, 1])
idx = np.arange(1, 11); cores = ['#1f77b4'] * 5 + ['#d95f02'] * 5
bars = ax2.bar(idx, dvs, color=cores, edgecolor='black', width=0.65)
for b, v, t in zip(bars, dvs, c['tb']):
    ax2.text(b.get_x() + b.get_width() / 2, v + 4, f'{v:.0f}\n{t/60:.0f} min', ha='center', fontsize=7, fontweight='bold')
ax2.set_xticks(idx); ax2.set_xticklabels([n.replace(' (TLI)', '\n(TLI)') for n in NOMES_QUEIMAS], rotation=55, fontsize=7.5)
ax2.set_ylabel('Δv por queima [m/s]', fontweight='bold'); ax2.set_ylim(0, 340)
ax2.set_title(f'2. Perfil de queimas (10 queimas, Δv = {sum(dvs):.0f} m/s com perdas finitas)', fontweight='bold', fontsize=10.5)
ax2.legend(handles=[patches.Patch(color='#1f77b4', label=f'Fase Terra ({sum(dvs[:5]):.0f} m/s)'),
                    patches.Patch(color='#d95f02', label=f'Fase Lua ({sum(dvs[5:]):.0f} m/s)')], loc='upper left', fontsize=8)
ax2.grid(axis='y', ls='--', alpha=0.4)

# 3. massa
ax3 = fig.add_subplot(gs[1, 0])
mass = [M0] + list(M0 - np.cumsum(c['dm']))
et = ['Início'] + [n.replace(' (TLI)', '') for n in NOMES_QUEIMAS] + ['Correções']
ax3.plot(et, mass, marker='o', color='#2ca02c', lw=2.5, ms=6)
ax3.fill_between(et, mass[-1], mass, color='#2ca02c', alpha=0.15, label='Propelente consumido')
ax3.set_ylabel('Massa do satélite [kg]', fontweight='bold')
ax3.set_title(f'3. Consumo (m0 = {M0:.2f} kg → mf = {c["mf"]:.2f} kg, com correções)', fontweight='bold', fontsize=10.5)
ax3.tick_params(axis='x', rotation=45, labelsize=8); ax3.legend(fontsize=8); ax3.grid(True, ls='--', alpha=0.4)

# 4. orçamento
ax4 = fig.add_subplot(gs[1, 1])
# barra empilhada: cada parcela do subsistema
parcelas = [('Tanques N2O4 + MMH', mt_ox + mt_fu, '#bcbddc'),
            ('Hélio (gás + reservatório)', m_he, '#9e9ac8'),
            ('Motor + válvulas', M_MOTOR + M_VALV, '#6a51a3'),
            ('Propelente utilizável', mp_util, '#1b9e77'),
            ('Resíduos', mp_res, '#a1d99b')]
base = 0.0
for nome, v, cor in parcelas:
    ax4.bar(0, v, bottom=base, color=cor, edgecolor='black', width=0.45, label=f'{nome}: {v:.2f} kg')
    base += v
ax4.text(0, m_sub + 0.8, f'{m_sub:.2f} kg', ha='center', fontweight='bold', fontsize=10)
ax4.axhline(LIMITE, color='red', ls='--', lw=1.5, label=f'Limite carta de missão ({LIMITE:.1f} kg)')
ax4.set_xlim(-0.6, 1.9); ax4.set_xticks([0]); ax4.set_xticklabels(['Subsistema propulsivo'])
ax4.set_ylabel('Massa [kg]', fontweight='bold'); ax4.set_ylim(0, 62)
ax4.set_title(f'4. Orçamento de massa (folga = {LIMITE-m_sub:.2f} kg)', fontweight='bold', fontsize=10.5)
ax4.legend(loc='center right', fontsize=7.5); ax4.grid(axis='y', ls='--', alpha=0.4)

plt.suptitle('Análise integrada bipropelente Ariane 10N — missão lunar S4', fontsize=13, fontweight='bold')
plt.savefig('painel_integrado_S4.png', dpi=130, bbox_inches='tight')
plt.show()
