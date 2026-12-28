import numpy as np
import matplotlib.pyplot as plt
from motor_s4 import desempenho, perfil, mach_axial

# ==============================================================================
# ESQUEMA GASODINÂMICO DA CÂMARA E TUBEIRA (ARIANE 10N) — 6 ESTAÇÕES DE P, T E MACH
# Escoamento quase-1D isentrópico, γ constante (congelado). Geometria e Mach vêm de
# motor_s4 (iguais aos da análise térmica). As velocidades são ideais; a velocidade
# de exaustão efetiva (com as eficiências η_c* e η_cf) aparece na caixa da saída.
# ==============================================================================
d = desempenho()
gamma, R_gas, Tc, Pc = d['gamma'], d['R'], d['Tc'], d['Pc']
x_m, R_m = perfil(d)
x_mm, R_mm = x_m * 1000.0, R_m * 1000.0
M_arr = mach_axial(d, x_m, R_m)
x_t = d['x_t'] * 1000.0
x_fim = x_mm[-1]

T_arr = Tc / (1.0 + ((gamma - 1.0) / 2.0) * M_arr**2)
P_bar_arr = (Pc / 1e5) * (1.0 + ((gamma - 1.0) / 2.0) * M_arr**2)**(-gamma / (gamma - 1.0))
V_arr = M_arr * np.sqrt(gamma * R_gas * T_arr)

# Câmara: volume até à garganta, L* e tempo de residência
cam = x_m <= d['x_t']
V_cam = np.trapezoid(np.pi * R_m[cam]**2, x_m[cam])
L_estrela = V_cam / d['At']
t_res = V_cam * Pc / (R_gas * Tc) / d['m_dot']
print(f"Câmara: Dc = {d['Dc']*1e3:.1f} mm | L_cil = {d['L_cam']*1e3:.1f} mm | L_conv = {d['L_conv']*1e3:.1f} mm | "
      f"V = {V_cam*1e6:.2f} cm³ | Ac/At = {(d['Dc']/d['Dt'])**2:.2f} | L* = {L_estrela:.2f} m | "
      f"tempo de residência = {t_res*1e3:.2f} ms")
print(f"Saída: Me = {M_arr[-1]:.2f} | Pe = {P_bar_arr[-1]*1e5:.0f} Pa | Te = {T_arr[-1]:.0f} K | "
      f"ve ideal = {V_arr[-1]:.0f} m/s | ve efetiva = {d['ve']:.0f} m/s (Isp {d['Isp']:.1f} s)")

# 6 Estações de controlo ao longo da câmara e tubeira
estacoes_x = [0.45 * d['L_cam'] * 1000, (d['L_cam'] + 0.5 * d['L_conv']) * 1000, x_t, x_t + 0.25 * (x_fim - x_t), x_t + 0.6 * (x_fim - x_t), x_fim]
nomes_est = [
    "1. Câmara\n(Combustão)",
    "2. Convergente\n(Aceleração)",
    "3. GARGANTA\n(Choked M=1)",
    "4. Divergente I\n(Expansão)",
    "5. Divergente II\n(Supersónico)",
    f"6. Saída Vácuo\n(Ae/At = {d['eps']:.0f})"
]

dados_estacoes = []
for ex in estacoes_x:
    idx = np.argmin(np.abs(x_mm - ex))
    dados_estacoes.append({
        "x": x_mm[idx], "R": R_mm[idx], "M": M_arr[idx],
        "P": P_bar_arr[idx], "T": T_arr[idx], "V": V_arr[idx]
    })

# Gráfico duplo: Corte 2D da Tubeira (Superior) + Curvas de P e T (Inferior)
fig, (ax_top, ax_bot) = plt.subplots(2, 1, figsize=(12.5, 8.8), dpi=130, gridspec_kw={'height_ratios': [1.4, 1]})

X_grid = np.tile(x_mm, (50, 1))
Y_grid = np.zeros_like(X_grid)
T_grid = np.tile(T_arr, (50, 1))
for j in range(len(x_mm)):
    Y_grid[:, j] = np.linspace(-R_mm[j], R_mm[j], 50)

contour = ax_top.contourf(X_grid, Y_grid, T_grid, levels=60, cmap='inferno')
cbar = plt.colorbar(contour, ax=ax_top, pad=0.02, aspect=18)
cbar.set_label('Temperatura Estática do Gás, T [K]', fontweight='bold')

ax_top.plot(x_mm, R_mm, color='#222222', lw=3.5)
ax_top.plot(x_mm, -R_mm, color='#222222', lw=3.5)
ax_top.axhline(0, color='white', ls='-.', lw=0.9, alpha=0.6)

# caixas acima/abaixo alternadas, posicionadas a partir da geometria (funcionam para qualquer Pc ou ε)
R_max = R_mm.max()
y_lim = 1.8 * R_max
pos_caixas = [(min(max(e['x'], 0.12 * x_fim), 0.95 * x_fim), (0.62 if i % 2 == 0 else -0.62) * y_lim * (1.15 if i >= 4 else 1.0))
              for i, e in enumerate(dados_estacoes)]
# o convergente é curto: afasta a caixa 2 para a esquerda para não tocar na 4
pos_caixas[1] = (pos_caixas[1][0] - 0.10 * x_fim, pos_caixas[1][1])

for i, (nome, e, (tx, ty)) in enumerate(zip(nomes_est, dados_estacoes, pos_caixas)):
    ax_top.plot([e['x'], e['x']], [-e['R'], e['R']], color='cyan', ls=':', lw=1.2, alpha=0.85)
    ax_top.plot(e['x'], 0, 'o', color='cyan', markersize=6, markeredgecolor='black', zorder=6)

    texto_box = (f"{nome}\n"
                 f"M = {e['M']:.2f} | v = {e['V']:.0f} m/s\n"
                 f"P = {e['P']:.3g} bar | T = {e['T']:.0f} K")
    if i == len(dados_estacoes) - 1:
        texto_box += f"\nv efetiva = {d['ve']:.0f} m/s (Isp {d['Isp']:.0f} s)"

    y_target = e['R'] if ty > 0 else -e['R']
    ax_top.annotate(texto_box, xy=(e['x'], y_target), xytext=(tx, ty),
                    ha='center', va='center', fontsize=7.5, fontweight='bold',
                    bbox=dict(boxstyle='round,pad=0.3', facecolor='#f8f9fa', edgecolor='#333333', lw=1.1),
                    arrowprops=dict(arrowstyle='->', color='#111111', lw=1.2))

ax_top.set_xlim(-0.04 * x_fim, 1.12 * x_fim)
ax_top.set_ylim(-1.05 * y_lim, 1.05 * y_lim)
ax_top.set_ylabel('Raio Radial [mm]', fontweight='bold')
ax_top.set_title(f"Esquema gasodinâmico da câmara e tubeira (Ariane 10N, Pc = {Pc/1e5:.0f} bar, ε = {d['eps']:.0f}) — 6 estações",
                 fontweight='bold', fontsize=11.5)
ax_top.grid(True, ls='--', alpha=0.25)

# Painel Inferior: Evolução Contínua de P e T
ax_p = ax_bot
ax_t = ax_bot.twinx()

l1, = ax_p.plot(x_mm, P_bar_arr, color='#0055cc', lw=2.5, label='Pressão Estática, P [bar]')
l2, = ax_t.plot(x_mm, T_arr, color='#d62728', lw=2.5, ls='--', label='Temperatura Estática, T [K]')
ax_p.axvline(x_t, color='black', ls=':', lw=1.3, label=f'Garganta (x = {x_t:.0f} mm, M = 1.0)')

for e in dados_estacoes:
    ax_p.plot(e['x'], e['P'], 'o', color='#0055cc', markersize=5)
    ax_t.plot(e['x'], e['T'], 's', color='#d62728', markersize=5)

ax_p.set_xlabel('Posição Axial ao Longo do Motor, x [mm]', fontweight='bold')
ax_p.set_ylabel('Pressão estática [bar] (escala log)', color='#0055cc', fontweight='bold')
ax_t.set_ylabel('Temperatura Estática [K]', color='#d62728', fontweight='bold')
ax_p.set_yscale('log')
ax_p.set_xlim(-0.04 * x_fim, 1.12 * x_fim); ax_p.set_ylim(P_bar_arr.min() / 2, Pc / 1e5 * 2); ax_t.set_ylim(0, 3300)
ax_p.grid(True, which='both', ls='--', alpha=0.3)
ax_p.legend([l1, l2], [l1.get_label(), l2.get_label()], loc='center right', fontsize=8.5)

plt.tight_layout()
plt.savefig('gasodinamica_S4.png', dpi=130, bbox_inches='tight')
plt.show()