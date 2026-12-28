"""Animação (GIF) da trajetória da missão S4: 5 queimas na Terra + captura e 4 reduções na Lua.

Lê dv_finito.json (gerado por orbita_s4.py) para o Δv de cada queima.
Figura esquemática: as distâncias radiais são comprimidas junto à Terra e ampliadas
junto à Lua para se verem as órbitas; os tempos mostrados são os reais (Kepler).
Saída: orbitas_S4.gif
"""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Circle
from PIL import Image

from queima_finita import MU_T, MU_L, R_T, R_L, apogeus_dv_igual

# ---------------------------------------------------------------- dados da missão
with open('dv_finito.json') as f:
    J = json.load(f)
DV = J['dv']
ALT_APOGEU_INI = J.get('alt_apogeu_ini_km', 130000.0)
NOMES = J['nomes']
DV_CORR = 14.4
rp_T = R_T + 200.0
apogeus = apogeus_dv_igual(rp_T, R_T + ALT_APOGEU_INI, 384400.0, 5)   # 6 valores
rp_L = R_L + 100.0
apolunios = [20000.0, 7358.0, 4134.0, 2669.0, rp_L]

# ---------------------------------------------------------------- estilo
for fp in ['/usr/share/fonts/truetype/google-fonts/ofl/dmsans/DMSans[opsz,wght].ttf']:
    try:
        font_manager.fontManager.addfont(fp)
    except Exception:
        pass
plt.rcParams['font.family'] = 'DM Sans'
FUNDO = '#0b0f17'
CAIXA = '#121a2a'
TEAL = '#14d6b0'
TEAL_DIM = '#0f8f78'
TERRA = '#1e90ff'
LUA = '#c4c4c4'
LARANJA = '#ff5a14'
DOURADO = '#ffb000'

# ---------------------------------------------------------------- mapeamento esquemático
GY = 1.7                      # exagero vertical das órbitas terrestres
RD_T, RD_L = 17000.0, 9000.0  # raios desenhados da Terra e da Lua
A_M = 13000.0                 # raio desenhado da órbita final de 100 km
B_M = (66000.0 - A_M) / (np.sqrt(20000.0) - np.sqrt(rp_L))


def gM(r):
    return A_M + B_M * (np.sqrt(r) - np.sqrt(rp_L))   # raiz: afasta as órbitas pequenas


X_LUA = -384400.0
L_APO = -X_LUA - gM(rp_L)     # o apogeu de transferência cai no ponto de perilúnio


def gT(r):
    return RD_T + (r - R_T) * (L_APO - RD_T) / (384400.0 - R_T)


def elipse(rp, ra, nu):
    e = (ra - rp) / (ra + rp)
    p = rp * (1 + e)
    return p / (1 + e * np.cos(nu)), e


def ponto_terra(rp, ra, nu):
    r, _ = elipse(rp, ra, nu)
    g = gT(r)
    return g * np.cos(nu), GY * g * np.sin(nu)


def ponto_lua(rp, ra, nu):
    r, _ = elipse(rp, ra, nu)
    g = gM(r)
    return X_LUA + g * np.cos(nu), -g * np.sin(nu)   # retrógrada: sentido horário


def tempo_desde_periapsis(nu, rp, ra, mu):
    """Tempo [s] desde o periapsis até à anomalia verdadeira nu (0..2π)."""
    a = (rp + ra) / 2
    e = (ra - rp) / (ra + rp)
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    E = np.mod(E, 2 * np.pi)
    E = np.where(nu >= 2 * np.pi - 1e-12, 2 * np.pi, E)
    M = E - e * np.sin(E)
    return M * np.sqrt(a**3 / mu)


def nu_de_M(M, e):
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def amostras_nu(e, n, frac=1.0, w=0.55):
    """Anomalias para n imagens: mistura entre tempo real (Kepler) e ângulo uniforme,
    para o satélite não 'saltar' no periapsis nem parar no apoapsis."""
    u = np.linspace(0, frac, n + 1)[1:]
    nk = np.mod(nu_de_M(2 * np.pi * u, e), 2 * np.pi)
    nk[u >= 1.0 - 1e-12] = 2 * np.pi
    return (1 - w) * nk + w * 2 * np.pi * u


# ---------------------------------------------------------------- segmentos
# cada segmento: (corpo, rp, ra, fração de órbita, n_imagens, queima no início ou None, fase)
segs = [('T', rp_T, apogeus[0], 1.0, 22, None, 'Órbita inicial (200 × {:.0f} km)'.format(ALT_APOGEU_INI))]
for i in range(5):
    frac = 0.5 if i == 4 else 1.0
    fase = 'Transferência translunar' if i == 4 else 'Elevação do apogeu'
    segs.append(('T', rp_T, apogeus[i + 1], frac, 32 if i == 4 else 24, i, fase))
for j in range(5):
    if j < 4:
        segs.append(('L', rp_L, apolunios[j], 1.0, 20, 5 + j,
                     'Captura lunar' if j == 0 else 'Redução do apolúnio'))
    else:
        segs.append(('L', rp_L, rp_L, 2.0, 26, 9, 'Órbita final circular (100 km)'))

N_FLASH = 0       # imagens paradas em cada queima
N_FIM = 1        # imagens paradas no fim

# ---------------------------------------------------------------- figura
W, H, DPI = 968, 810, 100
fig = plt.figure(figsize=(W / DPI, H / DPI), dpi=DPI, facecolor=FUNDO)
ax = fig.add_axes([0.0, 0.0, 1.0, 0.94])
ax.set_facecolor(FUNDO)
ax.set_aspect('equal')
xmin, xmax = -470000.0, 40000.0
alt = (xmax - xmin) * (0.94 * H) / W
ax.set_xlim(xmin, xmax); ax.set_ylim(-alt / 2, alt / 2)
ax.axis('off')
fig.text(0.5, 0.965, 'Trajetória Completa da Missão Lunar S4 — Bipropelente Ariane 10N',
         ha='center', va='center', color='white', fontsize=15)

th = np.linspace(np.pi * 0.62, np.pi * 1.38, 400)
ax.plot(384400 * np.cos(th), 384400 * np.sin(th), ls=(0, (1, 3)), color='#5b6575', lw=1.0, zorder=1)
ax.add_patch(Circle((0, 0), RD_T, color=TERRA, zorder=5))
ax.add_patch(Circle((X_LUA, 0), RD_L, color=LUA, zorder=5))
ax.text(0, -RD_T - 9000, 'Terra', color='white', ha='center', va='top', fontsize=12, zorder=6)
ax.text(X_LUA, -RD_L - 8000, 'Lua', color='white', ha='center', va='top', fontsize=12, zorder=6)

# estrelas das queimas
xT, yT = ponto_terra(rp_T, apogeus[0], 0.0)
xL, yL = ponto_lua(rp_L, apolunios[0], 0.0)
estT = ax.plot([xT], [yT], marker='*', ms=16, color=LARANJA, mec=LARANJA, zorder=8, ls='none')[0]
estL = ax.plot([xL], [yL], marker='*', ms=16, color=DOURADO, mec=DOURADO, zorder=8, ls='none')[0]
estL.set_visible(False)

linhas_feitas = []
atual = ax.plot([], [], color=TEAL, lw=1.9, zorder=4)[0]
sat = ax.plot([], [], 'o', color='white', ms=7, zorder=9, mec='white')[0]
brilho = ax.plot([], [], 'o', color='white', ms=16, alpha=0.25, zorder=8)[0]
rotulo = ax.text(0, 0, '', color='white', fontsize=11, zorder=10, ha='center',
                 bbox=dict(boxstyle='round,pad=0.3', fc=CAIXA, ec=DOURADO, lw=1.2))
rotulo.set_visible(False)

caixa = ax.text(0.03, 0.955, '', transform=ax.transAxes, va='top', ha='left', color='white',
                fontsize=12.5, family='DejaVu Sans Mono', zorder=10,
                bbox=dict(boxstyle='round,pad=0.4', fc=CAIXA, ec=TEAL, lw=1.6))

leg = [Patch(color=TERRA, label='Terra'), Patch(color=LUA, label='Lua'),
       Line2D([], [], ls=(0, (1, 3)), color='#5b6575', label='Órbita Lunar (384.400 km)'),
       Line2D([], [], color=TEAL, lw=1.9, label='Trajetória'),
       Line2D([], [], marker='*', ls='none', ms=14, color=LARANJA, label='Queimas Q1–Q5 (Perigeu)'),
       Line2D([], [], marker='*', ls='none', ms=14, color=DOURADO, label='Queimas Q6–Q10 (Perilúnio)'),
       Line2D([], [], marker='o', ls='none', ms=8, color='white', label='Smallsat S4')]
lg = ax.legend(handles=leg, loc='lower right', fontsize=10.5, facecolor=CAIXA, edgecolor='#8892a0',
               labelcolor='white', framealpha=1.0, borderpad=0.7)
lg.set_zorder(11)


def fmt(x, d=1):
    return f'{x:.{d}f}'.replace('.', ',')


def texto_caixa(t_s, nq, dv, fase, fim=False):
    if fim:
        return ('ESTADO FINAL DA MISSÃO LUNAR S4\n'
                f'Duração Total : {fmt(t_s / 86400)} dias (10 queimas)\n'
                f'Δv Total      : {fmt(dv + DV_CORR)} m/s\n'
                f'                ({fmt(dv)} queimas + {fmt(DV_CORR)} correções)\n'
                'Órbita Final  : Circular Lunar (100 km)')
    q = f'{nq}/10' + (f' · {NOMES[nq - 1]}' if nq else '')
    return ('MISSÃO LUNAR S4\n'
            f'Tempo        : {fmt(t_s / 86400)} dias\n'
            f'Queimas      : {q}\n'
            f'Δv acumulado : {fmt(dv)} m/s\n'
            f'Fase         : {fase}')


frames = []


def grava():
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
    frames.append(Image.fromarray(buf.copy()))


t0, dv_ac, nq, t_fim = 0.0, 0.0, 0, None
for corpo, rp, ra, frac, n, q, fase in segs:
    mu = MU_T if corpo == 'T' else MU_L
    pf = ponto_terra if corpo == 'T' else ponto_lua
    e = (ra - rp) / (ra + rp)
    # queima no início do segmento
    if q is not None:
        nq = q + 1
        dv_ac += DV[q]
        if corpo == 'L':
            estL.set_visible(True)
        est = estT if corpo == 'T' else estL
        x0, y0 = pf(rp, ra, 0.0)
        sat.set_data([x0], [y0]); brilho.set_data([x0], [y0])
        rotulo.set_text(f'Q{nq} · {fmt(DV[q])} m/s')
        rotulo.set_position((x0 + (30000 if corpo == 'T' else 0), y0 + (60000 if corpo == 'T' else 45000)))
        if corpo == 'T':
            rotulo.set_position((x0 - 20000, y0 + 55000))
        rotulo.get_bbox_patch().set_edgecolor(LARANJA if corpo == 'T' else DOURADO)
        rotulo.set_visible(False)
        caixa.set_text(texto_caixa(t0, nq, dv_ac, fase))
        for k in range(N_FLASH):
            est.set_markersize(16 + 10 * np.sin(np.pi * (k + 1) / (N_FLASH + 1)))
            grava()
        est.set_markersize(16)
        if nq == 10:
            t_fim = t0
    # percurso no segmento
    voltas = int(np.ceil(frac))
    nus = []
    for v in range(voltas):
        fv = min(frac - v, 1.0)
        nus.append(amostras_nu(e, int(round(n * fv / frac)), fv) + 2 * np.pi * v)
    nus = np.concatenate(nus)
    T = 2 * np.pi * np.sqrt(((rp + ra) / 2)**3 / mu)
    trilho_nu = np.linspace(0, nus[-1], 600)
    for kf, nu in enumerate(nus):
        if kf == 8:
            rotulo.set_visible(False)
        t_seg = np.floor(nu / (2 * np.pi)) * T + tempo_desde_periapsis(np.mod(nu, 2 * np.pi), rp, ra, mu)
        tt = trilho_nu[trilho_nu <= nu]
        xs, ys = pf(rp, ra, np.append(tt, nu))
        atual.set_data(xs, ys)
        x, y = pf(rp, ra, nu)
        sat.set_data([x], [y]); brilho.set_data([], [])
        t_mostra = t_fim if t_fim is not None else t0 + t_seg
        caixa.set_text(texto_caixa(t_mostra, nq, dv_ac, fase))
        grava()
    # segmento concluído: fica desenhado
    xs, ys = pf(rp, ra, trilho_nu)
    linhas_feitas.append(ax.plot(xs, ys, color=TEAL, lw=1.9, zorder=3)[0])
    atual.set_data([], [])
    if t_fim is None:
        t0 += T * frac

rotulo.set_visible(False)
caixa.set_text(texto_caixa(t_fim, 10, dv_ac, '', fim=True))
for _ in range(N_FIM):
    grava()


# ---------------------------------------------------------------- GIF (paleta comum)
amostra = frames[::max(1, len(frames) // 12)]
mosaico = Image.new('RGB', (frames[0].width, frames[0].height * len(amostra)))
for k, fr in enumerate(amostra):
    mosaico.paste(fr, (0, k * fr.height))
pal = mosaico.quantize(colors=160, method=Image.Quantize.MEDIANCUT)
q = [fr.quantize(palette=pal, dither=Image.Dither.NONE) for fr in frames]
dur = [40] * len(q)
q[0].save('orbitas_S4.gif', save_all=True, append_images=q[1:], duration=dur, loop=0, optimize=False)
print(f'orbitas_S4.gif: {len(q)} imagens | duração da missão {t_fim / 86400:.1f} dias | '
      f'Δv {dv_ac:.1f} + {DV_CORR} = {dv_ac + DV_CORR:.1f} m/s')
