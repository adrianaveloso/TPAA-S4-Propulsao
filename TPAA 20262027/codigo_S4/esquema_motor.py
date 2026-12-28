"""Esquema do motor S4 (corte axial à escala), com a parede colorida pela temperatura do modelo."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import PolyCollection
from matplotlib.patches import FancyArrowPatch, Rectangle, Polygon
from matplotlib.colors import Normalize, LinearSegmentedColormap
from motor_s4 import desempenho, perfil, termica_parede, MATERIAIS, EPS_RAD, T_garganta

for w in ['Regular', 'Bold', 'SemiBold']:
    font_manager.fontManager.addfont(f'/usr/share/fonts/opentype/inter/Inter-{w}.otf')
plt.rcParams['font.family'] = 'Inter'
NAVY, LAR, CINZA, TEAL, AZUL_OX = '#0b2545', '#c9541a', '#5a6677', '#14a38b', '#7a5195'

d = desempenho()
x, R = perfil(d, 1500)
t = termica_parede(d, x, R, MATERIAIS['Pt-Rh']['k'], eta_fc=0.44, eps_rad=EPS_RAD['Pt-Rh'])
Tw = t['Ti']
X, Rm = x * 1e3, R * 1e3          # mm
e = t['esp'] * 1e3 if np.ndim(t['esp']) == 0 else 1.5
xt = d['x_t'] * 1e3
iT = np.argmin(abs(X - xt))
T_G = T_garganta(d, 0.44)

fig = plt.figure(figsize=(14, 6.6), dpi=200, facecolor='white')
ax = fig.add_axes([0.03, 0.06, 0.80, 0.86]); ax.set_aspect('equal'); ax.axis('off')
ax.set_xlim(-34, 128); ax.set_ylim(-25, 26)

# ---- parede colorida pela temperatura (as duas metades)
cmap = LinearSegmentedColormap.from_list('t', ['#2b5c8a', '#f2c14e', '#e4572e', '#8b1e1e'])
norm = Normalize(1100, 1850)
polys, cores = [], []
for s in (1, -1):
    for i in range(len(X) - 1):
        polys.append([(X[i], s * Rm[i]), (X[i + 1], s * Rm[i + 1]),
                      (X[i + 1], s * (Rm[i + 1] + e)), (X[i], s * (Rm[i] + e))])
        cores.append(0.5 * (Tw[i] + Tw[i + 1]))
pc = PolyCollection(polys, array=np.array(cores), cmap=cmap, norm=norm, edgecolor='face', linewidth=0.3, zorder=4)
ax.add_collection(pc)

# ---- gás quente do núcleo e película de MMH
ax.fill_between(X, -Rm, Rm, color='#fde7d6', zorder=1)
filme = np.clip(np.interp(X, [0, xt, xt + 25], [0.9, 0.55, 0.0]), 0, None)
for s in (1, -1):
    ax.fill_between(X, s * Rm, s * (Rm - filme), color=TEAL, alpha=0.85, zorder=3, lw=0)

# ---- cabeça de injeção
ax.add_patch(Rectangle((-9, -Rm[0] - e), 9, 2 * (Rm[0] + e), fc='#c9d1dc', ec=NAVY, lw=1.2, zorder=5))
for yy in (-2.2, 0, 2.2):          # orifícios do núcleo
    ax.add_patch(FancyArrowPatch((-1, yy), (9, yy * 0.6), arrowstyle='-|>', mutation_scale=9, color=LAR, lw=1.4, zorder=6))
for s in (1, -1):                  # orifícios de película, junto à parede
    ax.add_patch(FancyArrowPatch((-1, s * (Rm[0] - 0.45)), (14, s * (Rm[0] - 0.45)), arrowstyle='-|>', mutation_scale=9, color=TEAL, lw=1.6, zorder=6))
# linhas de alimentação
ax.add_patch(FancyArrowPatch((-29, 3.0), (-9.2, 3.0), arrowstyle='-|>', mutation_scale=12, color=AZUL_OX, lw=2.2, zorder=6))
ax.add_patch(FancyArrowPatch((-29, -1.2), (-9.2, -1.2), arrowstyle='-|>', mutation_scale=12, color='#3d7d6f', lw=2.2, zorder=6))
ax.add_patch(FancyArrowPatch((-29, -4.4), (-9.2, -4.4), arrowstyle='-|>', mutation_scale=12, color=TEAL, lw=2.2, zorder=6))
ax.text(-29, 4.0, 'N2O4', color=AZUL_OX, fontsize=11, fontweight='bold')
ax.text(-29, -0.4, 'MMH núcleo', color='#3d7d6f', fontsize=10, fontweight='bold')
ax.text(-29, -6.6, 'MMH película', color=TEAL, fontsize=10, fontweight='bold', va='top')
ax.text(-4.5, Rm[0] + e + 1.0, 'Injetor', ha='center', fontsize=10, color=NAVY, fontweight='bold')
ax.annotate('orifícios de película\n(anel exterior, junto à parede)', (3, -(Rm[0] - 0.45)), (6, -14.5), fontsize=9, color=TEAL, ha='left',
            arrowprops=dict(arrowstyle='-', color=TEAL, lw=0.8), zorder=8)

# ---- radiação para o espaço
for xr in (12, 30, 50, 70, 92, 112):
    r = np.interp(xr, X, Rm) + e
    ax.add_patch(FancyArrowPatch((xr, r + 0.6), (xr + 2.5, r + 5.5), arrowstyle='-|>', mutation_scale=8,
                                 color='#d98c5f', lw=1.1, connectionstyle='arc3,rad=0.25', zorder=6))

# ---- cotas
def cota_v(xc, r, txt, dx=0, side='right', yt=0):
    ax.annotate('', (xc, r), (xc, -r), arrowprops=dict(arrowstyle='<->', color=CINZA, lw=0.9), zorder=7)
    ax.text(xc + dx, yt, txt, ha='left' if side == 'right' else 'right', va='center', fontsize=9.5, color=NAVY, zorder=8,
            bbox=dict(fc='white', ec='none', pad=1.2, alpha=0.9))
cota_v(40, Rm[0], f"Dc = {d['Dc']*1e3:.1f} mm".replace('.', ','), dx=-0.8, side='left', yt=-2.3)
cota_v(X[-1] - 3, np.interp(X[-1] - 3, X, Rm), f"De = {d['De']*1e3:.1f} mm".replace('.', ','), dx=-0.8, side='left')
ax.annotate(f"Dt = {d['Dt']*1e3:.2f} mm".replace('.', ','), (xt, -Rm[iT]), (xt - 2, -14), fontsize=9.5, color=NAVY,
            ha='center', arrowprops=dict(arrowstyle='-', color=CINZA, lw=0.8), zorder=8)

def cota_h(x0, x1, y, txt):
    ax.annotate('', (x0, y), (x1, y), arrowprops=dict(arrowstyle='<->', color=CINZA, lw=0.9))
    ax.text(0.5 * (x0 + x1), y - 1.9, txt, ha='center', va='top', fontsize=9.5, color=NAVY)
yb = -20.5
cota_h(0, d['L_cam'] * 1e3, yb, f"Câmara {d['L_cam']*1e3:.1f} mm (L* = 0,70 m)".replace('.', ',', 1))
cota_h(d['L_cam'] * 1e3, xt, yb + 5.2, f"Conv. {d['L_conv']*1e3:.1f} mm (30°)".replace('.', ',').replace('Conv,', 'Conv.'))
cota_h(xt, X[-1], yb, f"Divergente {X[-1]-xt:.1f} mm, ε = 150".replace('.', ',', 1))
for xx in (0, d['L_cam'] * 1e3, xt, X[-1]):
    ax.plot([xx, xx], [yb - 0.6, -np.interp(xx, X, Rm) - e - 0.5], color='#c9d1dc', lw=0.7, ls=':', zorder=0)

# ---- etiquetas físicas
ax.text(21, 2.3, f"Núcleo  ·  Tc = {d['Tc']:.0f} K  ·  Pc = 10 bar  ·  O/F = 1,625", ha='center', va='center',
        fontsize=9.5, color=LAR, fontweight='bold', zorder=8, bbox=dict(fc='#fde7d6', ec='none', pad=1))
ax.annotate('Película de MMH (film cooling)\nη_fc = 0,44 na garganta', (30, Rm[0] - 0.5), (16, 17.5), fontsize=10, color=TEAL,
            fontweight='bold', ha='center', arrowprops=dict(arrowstyle='-', color=TEAL, lw=1), zorder=8)
ax.annotate(f'Garganta: {T_G:.0f} K\n(limite Pt-Rh 1850 K, +{1850-T_G:.0f} K)', (xt, Rm[iT] + e), (xt + 9, 18),
            fontsize=10, color='#8b1e1e', fontweight='bold', ha='left', arrowprops=dict(arrowstyle='-', color='#8b1e1e', lw=1), zorder=8)
ax.annotate('Parede Pt-Rh, 1,5 mm\nradiação para o espaço (ε = 0,25)', (92, np.interp(92, X, Rm) + e + 4), (95, 22.5),
            fontsize=9.5, color=CINZA, ha='left', arrowprops=dict(arrowstyle='-', color=CINZA, lw=0.8), zorder=8)
ax.text(X[-1] + 1.5, 1.2, f"Me = {d['Me']:.1f}".replace('.', ','), fontsize=9.5, color=NAVY, va='bottom')
ax.plot([-9, 124], [0, 0], color=CINZA, lw=0.6, ls=(0, (8, 3, 1, 3)), zorder=2)

# ---- barra de cores e quadro resumo
cax = fig.add_axes([0.855, 0.42, 0.015, 0.42])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
cb.set_label('T da parede [K]', color=NAVY, fontsize=10); cb.ax.tick_params(labelsize=9, colors=NAVY)
cb.ax.axhline(1850, color=NAVY, lw=1.2)
fig.text(0.845, 0.33, f"F = 10 N\nIsp = {d['Isp']:.1f} s\n(núcleo {d['Isp_nucleo']:.1f} s)\nṁ = {d['m_dot']*1e3:.2f} g/s\nN2O4/MMH".replace('.', ','), fontsize=10.5, color=NAVY, va='top', linespacing=1.6)
fig.text(0.03, 0.17, 'Corte axial à escala. Temperaturas do modelo térmico (Bartz + film cooling + radiação), caso S0.',
         fontsize=9, color=CINZA)
fig.savefig('esquema_motor_S4.png', dpi=200, facecolor='white', bbox_inches='tight', pad_inches=0.25)
print('ok', round(Tw[iT]), round(X[-1] - xt, 1))
