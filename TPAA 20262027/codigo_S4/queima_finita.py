"""Perdas por queima finita do Ariane 10N na missão S4.

Compara o Δv impulsivo de cada manobra com o Δv realmente gasto quando o
motor de 10 N queima durante dezenas de minutos. Modelo 2D de dois corpos,
impulso tangencial (prógrado na Terra, retrógrado na Lua), queima centrada
no periapsis. Para cada manobra procura-se a duração de queima que dá o
mesmo apoapsis alvo do caso impulsivo.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MU_T, MU_L = 398600.4418, 4902.800       # km^3/s^2
R_T, R_L = 6378.137, 1737.4              # km
G0 = 9.80665


def elementos(r, v, mu):
    """rp, ra [km] a partir do estado 2D (km, km/s)."""
    rn, vn = np.linalg.norm(r), np.linalg.norm(v)
    eps = vn**2 / 2 - mu / rn
    h = r[0] * v[1] - r[1] * v[0]
    e = np.sqrt(max(1 + 2 * eps * h**2 / mu**2, 0.0))
    p = h**2 / mu
    rp = p / (1 + e)
    ra = p / (1 - e) if e < 1 else np.inf
    return rp, ra


def estado_no_periapsis(rp, ra_ou_vinf, mu, hiperbolica=False):
    if hiperbolica:
        vp = np.sqrt(ra_ou_vinf**2 + 2 * mu / rp)
    else:
        ra = ra_ou_vinf
        vp = np.sqrt(2 * mu * ra / (rp * (rp + ra)))
    return np.array([rp, 0.0]), np.array([0.0, vp])


def propaga(r0, v0, mu, t, F=0.0, m0=1.0, ve=1.0, sentido=+1):
    """Propaga t segundos (t<0 para trás). F em N, massas em kg, ve em m/s."""
    mdot = F / ve

    def rhs(_, y):
        r, v, m = y[:2], y[2:4], y[4]
        a = -mu * r / np.linalg.norm(r)**3
        if F > 0:
            a = a + sentido * (F / m) / 1000.0 * v / np.linalg.norm(v)
        return [*v, *a, -mdot if F > 0 else 0.0]

    sol = solve_ivp(rhs, [0, t], [*r0, *v0, m0], rtol=1e-10, atol=1e-10,
                    dense_output=True, max_step=abs(t) / 400 if t != 0 else np.inf)
    return sol


def queima_finita(rp, orbita_ini, ra_alvo, mu, m0, F, ve, sentido, hiperbolica=False, R_corpo=0.0):
    r_p, v_p = estado_no_periapsis(rp, orbita_ini, mu, hiperbolica)

    def resultado(tb):
        # recua tb/2 sem motor, depois queima tb
        s0 = propaga(r_p, v_p, mu, -tb / 2)
        y0 = s0.y[:, -1]
        s1 = propaga(y0[:2], y0[2:4], mu, tb, F, m0, ve, sentido)
        y1 = s1.y[:, -1]
        rp_f, ra_f = elementos(y1[:2], y1[2:4], mu)
        r_min = np.min(np.linalg.norm(s1.y[:2], axis=0))
        return rp_f, ra_f, y1[4], r_min

    def f(tb):
        _, ra_f, _, _ = resultado(tb)
        if not np.isfinite(ra_f):
            return 1e9 * (-sentido)  # ainda hiperbólica
        return ra_f - ra_alvo

    # procura um intervalo com mudança de sinal
    mdot = F / ve
    tb_imp = m0 * (1 - np.exp(-abs(dv_impulsivo(rp, orbita_ini, ra_alvo, mu, hiperbolica)) * 1000 / ve)) / mdot
    a, b = 0.5 * tb_imp, 0.9 * tb_imp
    while np.sign(f(a)) == np.sign(f(b)):
        b *= 1.15
        if b > 5 * tb_imp:
            raise RuntimeError('sem convergência')
    tb = brentq(f, a, b, xtol=0.5)
    rp_f, ra_f, mf, r_min = resultado(tb)
    dv = ve * np.log(m0 / mf)
    return dict(tb=tb, dv=dv, mf=mf, rp_f=rp_f, ra_f=ra_f, alt_min=r_min - R_corpo)


def dv_impulsivo(rp, orbita_ini, ra_alvo, mu, hiperbolica=False):
    _, v1 = estado_no_periapsis(rp, orbita_ini, mu, hiperbolica)
    _, v2 = estado_no_periapsis(rp, ra_alvo, mu)
    return v2[1] - v1[1]  # km/s


def apogeus_dv_igual(rp, ra0, ra_fim, n, mu=MU_T):
    """Apogeus intermédios que repartem o Δv de ra0 até ra_fim em n queimas iguais."""
    v0 = estado_no_periapsis(rp, ra0, mu)[1][1]
    v1 = estado_no_periapsis(rp, ra_fim, mu)[1][1]
    vs = np.linspace(v0, v1, n + 1)
    return [vp**2 * rp**2 / (2 * mu - vp**2 * rp) for vp in vs]


def campanha(F=10.0, Isp=296.9, m0=133.35, alt_chegada=None, verbose=True, alt_apogeu_ini=None):
    ve = Isp * G0
    rp_T = R_T + 200.0
    if alt_apogeu_ini is None:
        apogeus = [130529.0, 156907.0, 196047.0, 260170.0, 384400.0]
        # apogeu antes da Terra 1: o que dá 43,5 m/s até 130 529 km
        ra0 = brentq(lambda x: dv_impulsivo(rp_T, x, apogeus[0], MU_T) * 1000 - 43.5, 2e4, 1.3e5)
        apogeus = [ra0] + apogeus
    else:
        # órbita inicial dada (perigeu 200 km); cinco queimas de Δv igual até 384 400 km
        apogeus = apogeus_dv_igual(rp_T, R_T + alt_apogeu_ini, 384400.0, 5)
    rp_L = 1837.0
    apolunios = [20000.0, 7358.0, 4134.0, 2669.0, 1837.0]
    # v_inf que dá 244.5 m/s de captura impulsiva para 20000 km
    v_inf = brentq(lambda vi: -dv_impulsivo(rp_L, vi, 20000.0, MU_L, True) * 1000 - 244.5, 0.3, 1.5)

    linhas, m = [], m0
    nomes = ['Terra 1', 'Terra 2', 'Terra 3', 'Terra 4', 'Terra 5 (TLI)',
             'Captura', 'Redução 1', 'Redução 2', 'Redução 3', 'Redução 4']
    for i in range(5):
        dvi = dv_impulsivo(rp_T, apogeus[i], apogeus[i + 1], MU_T) * 1000
        r = queima_finita(rp_T, apogeus[i], apogeus[i + 1], MU_T, m, F, ve, +1, R_corpo=R_T)
        linhas.append((nomes[i], dvi, r)); m = r['mf']
    orb_ini = [v_inf] + apolunios[:-1]
    for j in range(5):
        hip = (j == 0)
        dvi = abs(dv_impulsivo(rp_L, orb_ini[j], apolunios[j], MU_L, hip)) * 1000
        rp_q = rp_L
        if hip and alt_chegada is not None:
            if alt_chegada == 'auto':   # perilúnio de chegada que deixa 100 km após a captura
                rp_q = brentq(lambda rr: queima_finita(rr, v_inf, apolunios[0], MU_L, m, F, ve, -1, True)['rp_f'] - rp_L,
                              rp_L, rp_L + 250.0, xtol=1.0)
            else:
                rp_q = R_L + alt_chegada
        r = queima_finita(rp_q, orb_ini[j], apolunios[j], MU_L, m, F, ve, -1, hip, R_corpo=R_L)
        r['rp_ini'] = rp_q
        linhas.append((nomes[5 + j], dvi, r)); m = r['mf']

    if verbose:
        print(f"Órbita inicial: perigeu 200 km, apogeu {apogeus[0]-R_T:.0f} km de altitude")
        print(f"v_inf de chegada à Lua (para captura de 244,5 m/s): {v_inf*1000:.0f} m/s")
        print(f"{'Manobra':15s} {'Δv imp':>8s} {'Δv real':>8s} {'perda':>7s} {'t_q':>7s} {'rp após':>9s} {'alt min':>8s}")
        for nome, dvi, r in linhas:
            print(f"{nome:15s} {dvi:8.1f} {r['dv']:8.1f} {r['dv']-dvi:6.1f}  {r['tb']/60:5.1f}min "
                  f"{r['rp_f']:8.0f}km {r['alt_min']:7.0f}km")
        dvi_t = sum(l[1] for l in linhas); dvr_t = sum(l[2]['dv'] for l in linhas)
        print(f"{'TOTAL':15s} {dvi_t:8.1f} {dvr_t:8.1f} {dvr_t-dvi_t:6.1f}  "
              f"propelente: {m0-m:.2f} kg (massa final {m:.2f} kg)")
    return linhas, v_inf


if __name__ == '__main__':
    campanha()
