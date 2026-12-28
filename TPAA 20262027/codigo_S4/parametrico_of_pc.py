"""Estudo paramétrico 2: razão de mistura O/F e pressão de câmara Pc (N2O4/MMH).

Mapa no plano O/F × Pc do Isp, da massa do subsistema e da temperatura da garganta
(Pt-Rh, η_fc = 0,44). Termoquímica de equilíbrio do Cantera em cada ponto
(motor_s4.props_par). Em cada ponto recalcula-se
tudo: garganta, câmara (L*), pressão dos tanques (1,8·Pc), hélio, propelente e m0.
"""
import numpy as np
import matplotlib.pyplot as plt
from motor_s4 import modelo_s4, NOMINAL, MATERIAIS

OF = np.linspace(1.2, 2.4, 37)
PC = np.linspace(5, 20, 31)                     # bar
T_LIM = MATERIAIS['Pt-Rh']['T_lim']

Tw = np.zeros((len(PC), len(OF))); M = np.zeros_like(Tw); ISP = np.zeros_like(Tw)
for i, pc in enumerate(PC):
    for j, of in enumerate(OF):
        r = modelo_s4(OF=of, Pc=pc * 1e5)
        Tw[i, j], M[i, j], ISP[i, j] = r['Tw'], r['m_sub'], r['Isp']

nom = modelo_s4()
adm = (Tw <= T_LIM) & (M <= 55.0)
Mm = np.where(adm, M, np.inf)
i, j = np.unravel_index(np.argmin(Mm), Mm.shape)
print(f"Nominal (O/F = {NOMINAL['OF']}, Pc = {NOMINAL['Pc']/1e5:.0f} bar): Isp {nom['Isp']:.1f} s | "
      f"m_sub {nom['m_sub']:.2f} kg | T_garganta {nom['Tw']:.0f} K")
print(f"Mínima massa admissível na malha: O/F = {OF[j]:.2f}, Pc = {PC[i]:.1f} bar -> "
      f"m_sub {M[i, j]:.2f} kg, Isp {ISP[i, j]:.1f} s, T_garganta {Tw[i, j]:.0f} K")
iI = np.unravel_index(np.argmax(ISP), ISP.shape)
print(f"Isp máximo na malha: O/F = {OF[iI[1]]:.2f}, Pc = {PC[iI[0]]:.1f} bar -> {ISP[iI]:.1f} s "
      f"(T_garganta {Tw[iI]:.0f} K, m_sub {M[iI]:.2f} kg)")
for of in (1.4, 1.625, 1.9, 2.1):
    jj = np.argmin(abs(OF - of))
    ok = PC[Tw[:, jj] <= T_LIM]
    print(f"  O/F = {OF[jj]:.2f}: garganta admissível até Pc = {ok.max() if len(ok) else float('nan'):.1f} bar")

# ---------------- figura ----------------
fig, axs = plt.subplots(1, 3, figsize=(17, 5.4), dpi=130)
ext = dict(levels=24)
for ax, Z, cmap, titulo, unid in [(axs[0], ISP, 'viridis', '1. Isp no vácuo', 's'),
                                  (axs[1], M, 'cividis_r', '2. Massa do subsistema propulsivo', 'kg'),
                                  (axs[2], Tw, 'inferno', '3. Temperatura da garganta (Pt-Rh, η_fc = 0,44)', 'K')]:
    cf = ax.contourf(OF, PC, Z, cmap=cmap, **ext)
    cb = plt.colorbar(cf, ax=ax, pad=0.02); cb.set_label(f'[{unid}]', fontweight='bold')
    c1 = ax.contour(OF, PC, Tw, levels=[T_LIM], colors='red', linewidths=2.2)
    c2 = ax.contour(OF, PC, M, levels=[55.0], colors='white', linewidths=2.2, linestyles='--')
    ax.plot(NOMINAL['OF'], NOMINAL['Pc'] / 1e5, 'o', color='cyan', mec='k', ms=9, label='Nominal (1,625; 10 bar)')
    ax.plot(OF[j], PC[i], '*', color='lime', mec='k', ms=15, label='Mínima massa (no limite da malha, Pc = 5 bar)')
    ax.add_patch(plt.Rectangle((1.40, 7), 0.50, 6, fill=False, ec='cyan', ls=':', lw=1.8))
    ax.set_xlabel('Razão de mistura O/F', fontweight='bold'); ax.set_ylabel('Pc [bar]', fontweight='bold')
    ax.set_title(titulo, fontweight='bold', fontsize=10.5)
axs[0].plot([], [], color='red', lw=2.2, label='T garganta = 1850 K')
axs[0].plot([], [], color='white', lw=2.2, ls='--', label='m_sub = 55 kg')
axs[0].plot([], [], color='cyan', lw=1.8, ls=':', label='Intervalos da sensibilidade')
leg = axs[0].legend(fontsize=7.5, loc='upper left', facecolor='#333', labelcolor='white')
plt.suptitle('Paramétrica O/F × Pc — N2O4/MMH, missão S4 (ε = 150)', fontsize=13, fontweight='bold')
plt.tight_layout()
plt.savefig('parametrico_of_pc_S4.png', dpi=130, bbox_inches='tight')
plt.show()
