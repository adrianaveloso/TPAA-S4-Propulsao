"""Modelo comum do motor bipropelente (base Ariane 10N) para a missão S4.

Todos os scripts de análise importam daqui, para que uma alteração
(pressão de câmara, razão de expansão, propelente) se propague a tudo.

    from motor_s4 import *
    d = desempenho(Pc=10e5, eps=150)          # Isp, Dt, De, ...
    x, R = perfil(d)                           # geometria axial
    t = termica_parede(d, x, R, k=71.6)        # temperaturas de parede

Unidades SI, salvo indicação em contrário.
"""
import os, json
import numpy as np
from scipy.optimize import brentq, fsolve

G0 = 9.80665
RU = 8314.462
SIGMA_SB = 5.670374419e-8

# ------------------------------------------------------------------------------
# 1. PROPELENTE
# ------------------------------------------------------------------------------
# O propelente de referência é o N2O4/MMH, com propriedades de equilíbrio calculadas pelo
# Cantera (função props_par). O Ariane 10N serve apenas de referência de herança:
# ficha ArianeGroup — Isp 292 s no nominal, O/F nominal 1,60-1,65, gama 1,20-2,10.
OXIDANTE_REF, COMBUSTIVEL_REF, OF_REF = 'N2O4', 'MMH', 1.625


# Base de dados de propelentes líquidos: composição elementar por mole, massa molar [kg/kmol],
# entalpia de formação do LÍQUIDO a 298 K [J/kmol] e massa volúmica [kg/m3].
# Misturas (ex.: H2O2 a 98%) definem-se pelas frações mássicas dos componentes.
_ESPECIES = {
    'MMH':     dict(el={'C': 1, 'H': 6, 'N': 2}, M=46.072, hf=54.84e6),
    'N2H4':    dict(el={'H': 4, 'N': 2}, M=32.045, hf=50.63e6),
    'UDMH':    dict(el={'C': 2, 'H': 8, 'N': 2}, M=60.098, hf=48.9e6),
    'C2H5OH':  dict(el={'C': 2, 'H': 6, 'O': 1}, M=46.069, hf=-277.0e6),
    'RP1':     dict(el={'C': 1, 'H': 1.9423}, M=13.9733, hf=-24.717e6),   # unidade CH1,9423 (como no CEA)
    'N2O4':    dict(el={'N': 2, 'O': 4}, M=92.011, hf=-19.56e6),
    'H2O2':    dict(el={'H': 2, 'O': 2}, M=34.015, hf=-187.78e6),
    'H2O':     dict(el={'H': 2, 'O': 1}, M=18.015, hf=-285.83e6),
}
PROPELENTES = {
    'MMH':        dict(comp={'MMH': 1.0}, rho=875.0, T=291.0),
    'N2H4':       dict(comp={'N2H4': 1.0}, rho=1004.0, T=291.0),
    'UDMH':       dict(comp={'UDMH': 1.0}, rho=791.0, T=291.0),
    'Etanol':     dict(comp={'C2H5OH': 1.0}, rho=789.0, T=291.0),
    'RP-1':       dict(comp={'RP1': 1.0}, rho=810.0, T=291.0),
    'N2O4':       dict(comp={'N2O4': 1.0}, rho=1440.0, T=291.0),
    'HTP (98%)':  dict(comp={'H2O2': 0.98, 'H2O': 0.02}, rho=1431.0, T=291.0),
}
_GAS = None


def _gas():
    global _GAS
    if _GAS is None:
        import cantera as ct
        sp = ct.Species.list_from_file('nasa_gas.yaml')
        keep = [s for s in sp if set(s.composition) <= {'C', 'H', 'O', 'N'} and sum(s.composition.values()) <= 8]
        _GAS = ct.Solution(thermo='ideal-gas', species=keep)
    return _GAS


def _por_kg(nome):
    """Moles de cada elemento [kmol/kg] e entalpia [J/kg] de 1 kg de propelente."""
    el, h = {}, 0.0
    for esp, w in PROPELENTES[nome]['comp'].items():
        e = _ESPECIES[esp]; n = w / e['M']
        h += n * e['hf']
        for k, v in e['el'].items():
            el[k] = el.get(k, 0.0) + n * v
    return el, h


def termoquimica_par(oxidante='N2O4', combustivel='MMH', OF=1.625, Pc=10e5):
    """Equilíbrio HP (Cantera) para um par de propelentes líquidos, por kg de mistura.

    Impõe-se a composição elementar e a entalpia dos líquidos e o Cantera encontra
    a temperatura e a composição de equilíbrio. Devolve Tc, M e gamma congelado.
    """
    gas = _gas()
    elo, ho = _por_kg(oxidante); elf, hf = _por_kg(combustivel)
    wo, wf = OF / (1 + OF), 1 / (1 + OF)
    E = {k: wo * elo.get(k, 0) + wf * elf.get(k, 0) for k in 'CHNO'}
    h = wo * ho + wf * hf
    # composição inicial com os mesmos elementos (produtos oxidados, para a entalpia alvo
    # ficar acima da da mistura congelada); o equilíbrio trata do resto
    C, H, N, O = E['C'], E['H'], E['N'], E['O']
    X = {}
    co = min(C, O); C -= co; O -= co
    h2o = min(H / 2, O); H -= 2 * h2o; O -= h2o
    co2 = min(co, O); co -= co2; O -= co2
    X.update(CO=co, CO2=co2, H2O=h2o)
    if C > 0:
        X['CH4'] = C; H -= 4 * C
    if O > 0: X['O2'] = O / 2
    if H > 0: X['H2'] = H / 2
    if N > 0: X['N2'] = N / 2
    X = {k: v for k, v in X.items() if v > 1e-12}
    assert H > -1e-12, 'mistura demasiado rica em carbono para a composição inicial'

    gas.HPX = h, Pc, X
    gas.equilibrate('HP')
    return dict(Tc=gas.T, M=gas.mean_molecular_weight, gamma=gas.cp / gas.cv)


def props_par(oxidante='N2O4', combustivel='MMH', OF=1.625, Pc=10e5):
    """Dicionário de propriedades pronto para desempenho(props=...)."""
    p = dict(nome=f'{oxidante}/{combustivel} (Cantera, O/F={OF:.2f})', OF=OF,
             rho_ox=PROPELENTES[oxidante]['rho'], rho_fu=PROPELENTES[combustivel]['rho'],
             T_fu=PROPELENTES[combustivel]['T'], oxidante=oxidante, combustivel=combustivel)
    p.update(termoquimica_par(oxidante, combustivel, OF, Pc))
    return p


def termoquimica_cantera(OF=1.625, Pc=10e5):
    """Compatibilidade com a versão anterior: N2O4/MMH."""
    return termoquimica_par('N2O4', 'MMH', OF, Pc)


def props_cantera(OF=1.625, Pc=10e5):
    return props_par('N2O4', 'MMH', OF, Pc)


# ------------------------------------------------------------------------------
# 2. GASODINÂMICA
# ------------------------------------------------------------------------------
def razao_areas(M, g):
    return (1.0 / M) * ((2.0 / (g + 1.0)) * (1.0 + (g - 1.0) / 2.0 * M**2))**((g + 1.0) / (2.0 * (g - 1.0)))


def mach_de_area(AR, g, supersonico):
    """Mach para uma razão A/At. Usa brentq (o fsolve falhava perto de M=1)."""
    if AR <= 1.0 + 1e-12:
        return 1.0
    if supersonico:
        return brentq(lambda M: razao_areas(M, g) - AR, 1.0 + 1e-9, 50.0)
    return brentq(lambda M: razao_areas(M, g) - AR, 1e-6, 1.0 - 1e-9)


# Película de MMH (film cooling): fração do MMH do núcleo desviada para a parede e Isp que essa
# película produz. Caso intermédio entre 0 s (não produz impulso) e 190 s (vapor a ~1800 K).
F_FILME = 0.15
ISP_FILME = 95.0


def desempenho(Pc=10e5, eps=150.0, props=None, F=10.0, eta_cstar=0.96, eta_cf=0.96,
               f_filme=None, isp_filme=None):
    p = props or props_par(OXIDANTE_REF, COMBUSTIVEL_REF, OF_REF, Pc)
    g, Tc = p['gamma'], p['Tc']
    R = RU / p['M']
    Gam = np.sqrt(g) * (2.0 / (g + 1.0))**((g + 1.0) / (2.0 * (g - 1.0)))
    c_star = np.sqrt(R * Tc) / Gam * eta_cstar
    Me = mach_de_area(eps, g, True)
    Pe = Pc * (1.0 + (g - 1.0) / 2.0 * Me**2)**(-g / (g - 1.0))
    Cf_ideal = np.sqrt(2 * g**2 / (g - 1) * (2 / (g + 1))**((g + 1) / (g - 1)) * (1 - (Pe / Pc)**((g - 1) / g))) + Pe / Pc * eps
    Cf = Cf_ideal * eta_cf
    ve = c_star * Cf
    m_dot = F / ve
    At = m_dot * c_star / Pc
    Dt = 2 * np.sqrt(At / np.pi)
    d = dict(props=p, Pc=Pc, eps=eps, F=F, gamma=g, Tc=Tc, R=R, cp=g * R / (g - 1),
             c_star=c_star, Cf=Cf, ve=ve, Isp=ve / G0, m_dot=m_dot, At=At, Dt=Dt,
             De=Dt * np.sqrt(eps), Me=Me, Pe=Pe)
    d.update(geometria_camara(d))
    # custo da película: o núcleo (geometria, térmica) fica igual; o caudal total e o Isp efetivo mudam
    # por omissão, a película é a mesma fração do caudal do núcleo que no motor de referência
    # (15 % do MMH a O/F 1,625 -> 5,7 %), para comparar pares e O/F com o mesmo custo de película
    Isp_f = ISP_FILME if isp_filme is None else isp_filme
    w = F_FILME / (1 + OF_REF) if f_filme is None else f_filme / (1 + p['OF'])
    f = w * (1 + p['OF'])
    Isp_ef = (ve / G0 + w * Isp_f) / (1 + w)
    d.update(Isp_nucleo=ve / G0, ve_nucleo=ve, m_dot_nucleo=m_dot, f_filme=f, isp_filme=Isp_f,
             Isp=Isp_ef, ve=Isp_ef * G0, m_dot=F / (Isp_ef * G0), OF_global=p['OF'] / (1 + f))
    return d


# ------------------------------------------------------------------------------
# 3. GEOMETRIA (mesma em todos os scripts)
# ------------------------------------------------------------------------------
# Câmara dimensionada pelo L* (volume da câmara até à garganta / área da garganta).
L_ESTRELA = 0.70       # m, gama de referência para N2O4/MMH: ~0,6-0,9 m
CONTRACAO = 15.0       # Ac/At (motores pequenos usam razões de contração altas)
ANG_CONV = 30.0        # semiângulo do convergente [graus]
L_DIV_REF, EPS_REF = 0.070, 150.0     # divergente de 70 mm para eps = 150 (scripts de radiação/gasodinâmica)
EXPOENTE_DIV = 0.82


def geometria_camara(d, L_estrela=None, contracao=None, ang_conv=None):
    """Diâmetro e comprimentos da câmara a partir de L*, Ac/At e do ângulo do convergente."""
    L_estrela = L_estrela or L_ESTRELA; contracao = contracao or CONTRACAO; ang_conv = ang_conv or ANG_CONV
    Rt = d['Dt'] / 2
    Rc = Rt * np.sqrt(contracao)
    L_conv = (Rc - Rt) / np.tan(np.radians(ang_conv))
    V_conv = np.pi / 3 * L_conv * (Rc**2 + Rc * Rt + Rt**2)
    L_cam = (L_estrela * d['At'] - V_conv) / (np.pi * Rc**2)
    return dict(Dc=2 * Rc, L_cam=L_cam, L_conv=L_conv, x_t=L_cam + L_conv)


def comprimento_divergente(eps):
    """Escala o divergente com (sqrt(eps)-1), mantendo 70 mm em eps = 150."""
    return L_DIV_REF * (np.sqrt(eps) - 1.0) / (np.sqrt(EPS_REF) - 1.0)


def perfil(d, n=300):
    Dt, Dc, De = d['Dt'], d['Dc'], d['De']
    L_div = comprimento_divergente(d['eps'])
    L_CAM, L_CONV, x_t = d['L_cam'], d['L_conv'], d['x_t']
    x = np.linspace(0.0, x_t + L_div, n)
    x = np.sort(np.append(x, x_t))          # garante um ponto exatamente na garganta
    R = np.where(x < L_CAM, Dc / 2,
        np.where(x < x_t, Dc / 2 - (Dc - Dt) / 2 * (x - L_CAM) / L_CONV,
                 Dt / 2 + (De - Dt) / 2 * (np.clip(x - x_t, 0, None) / L_div)**EXPOENTE_DIV))
    return x, R


def mach_axial(d, x, R):
    x_t = d['x_t']
    AR = (R / (d['Dt'] / 2))**2
    return np.array([mach_de_area(a, d['gamma'], xi > x_t) for a, xi in zip(AR, x)])


# ------------------------------------------------------------------------------
# 4. TÉRMICA DA PAREDE (Bartz + film cooling + condução radial + radiação)
# ------------------------------------------------------------------------------
TERMICA_BASE = dict(eta_fc=0.44, T_cool=291.0, esp=0.0015, eps_rad=0.85, T_esp=250.0,
                    mu=8.2e-5, Pr=0.72)

MATERIAIS = {
    'Pt-Rh':       dict(k=71.6, T_lim=1850.0, rho=20000.0, cp=145.0, cor='#2ca02c'),
    'Nióbio C-103': dict(k=37.4, T_lim=1650.0, rho=8850.0, cp=268.0, cor='#1f77b4'),
    'Inconel 718':  dict(k=11.4, T_lim=1250.0, rho=8190.0, cp=435.0, cor='#d62728'),
}


def T_parede_adiabatica(d, M, eta_fc, T_cool, Pr=0.72, definicao='padrao'):
    """Temperatura de parede adiabática com film cooling.

    definicao='padrao': eta = (T_aw - T_aw,f)/(T_aw - T_cool), a definição usual
    de eficiência de película (Stechman/Huzel & Huang). T_aw,f = T_aw - eta(T_aw - T_cool).
    definicao='grupo' : T_aw,f = T_aw (1 - eta), a usada nos scripts antigos
    (equivale a ter o líquido de arrefecimento a 0 K).
    """
    g = d['gamma']
    r = Pr**(1.0 / 3.0)
    T_est = d['Tc'] / (1 + (g - 1) / 2 * M**2)
    T_aw = T_est * (1 + r * (g - 1) / 2 * M**2)
    if definicao == 'grupo':
        return T_aw * (1 - eta_fc)
    return T_aw - eta_fc * (T_aw - T_cool)


def h_bartz(d, M, D, Tw, mu=8.2e-5, Pr=0.72, com_sigma=True):
    g = d['gamma']
    h_t = 0.026 / d['Dt']**0.2 * (mu**0.2 * d['cp'] / Pr**0.6) * (d['Pc'] / d['c_star'])**0.8
    f = 1 + (g - 1) / 2 * M**2
    sig = (0.5 * Tw / d['Tc'] * f + 0.5)**(-0.68) * f**(-0.12) if com_sigma else 1.0
    return h_t * (d['Dt'] / D)**1.8 * sig


def balanco_estacao(hg, Taw, Ri, k, esp, eps_rad, T_esp, chute=1500.0):
    """Convecção -> condução radial (cilindro) -> radiação, por unidade de comprimento."""
    Re = Ri + esp
    def f(v):
        Ti, Te = v
        qc = Ri * hg * (Taw - Ti)
        qd = k * (Ti - Te) / np.log(Re / Ri)
        qr = Re * eps_rad * SIGMA_SB * (Te**4 - T_esp**4)
        return [qc - qd, qd - qr]
    Ti, Te = fsolve(f, [chute, chute - 5.0])
    return Ti, Te, eps_rad * SIGMA_SB * (Te**4 - T_esp**4)


def termica_parede(d, x, R, k, eta_fc=None, T_cool=None, esp=None, definicao='padrao', com_sigma=True, **kw):
    tb = dict(TERMICA_BASE)
    tb.update({k_: v for k_, v in dict(eta_fc=eta_fc, T_cool=T_cool, esp=esp).items() if v is not None})
    tb.update(kw)
    M = mach_axial(d, x, R)
    Taw = T_parede_adiabatica(d, M, tb['eta_fc'], tb['T_cool'], tb['Pr'], definicao)
    Ti = np.zeros_like(x); Te = np.zeros_like(x); q = np.zeros_like(x); hg = np.zeros_like(x)
    chute = 1500.0
    for i in range(len(x)):
        Tw = chute
        for _ in range(3):  # sigma de Bartz depende de Tw
            hg[i] = h_bartz(d, M[i], 2 * R[i], Tw, tb['mu'], tb['Pr'], com_sigma)
            Ti[i], Te[i], q[i] = balanco_estacao(hg[i], Taw[i], R[i], k, tb['esp'], tb['eps_rad'], tb['T_esp'], chute)
            Tw = Ti[i]
        chute = Ti[i]
    # área lateral externa e potência radiada
    Rext = R + tb['esp']
    ds = np.sqrt(np.gradient(x)**2 + np.gradient(Rext)**2)
    dA = 2 * np.pi * Rext * ds
    return dict(M=M, Taw=Taw, hg=hg, Ti=Ti, Te=Te, q_rad=q, dA=dA, Q_rad=np.sum(q * dA), **tb)


# ------------------------------------------------------------------------------
# 5. ORÇAMENTO ORBITAL (10 queimas)
# ------------------------------------------------------------------------------
# Gerado por orbita_s4.py (queimas finitas, 10 N, perigeu 200 km, perilúnio 100 km).
NOMES_QUEIMAS = ['Terra 1', 'Terra 2', 'Terra 3', 'Terra 4', 'Terra 5 (TLI)',
                 'Captura', 'Redução 1', 'Redução 2', 'Redução 3', 'Redução 4']
DV_IMPULSIVO = [32.7, 32.7, 32.7, 32.7, 32.7, 244.5, 144.3, 144.3, 144.3, 144.4]  # apogeu inicial 130 000 km
try:  # se orbita_s4.py já correu, usa os valores exatos do dv_finito.json
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dv_finito.json')) as _f:
        DV_IMPULSIVO = json.load(_f)['dv_impulsivo']
except (OSError, KeyError, ValueError):
    pass
DV_FINITO = None  # preenchido por orbita_s4.py -> dv_finito.json
M0_SAT = 133.13


def dv_finito():
    """Lê o Δv com perdas de queima finita (gerado por orbita_s4.py)."""
    import json, os
    f = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'dv_finito.json')
    if os.path.exists(f):
        with open(f) as fh:
            return json.load(fh)['dv']
    print('[motor_s4] dv_finito.json não encontrado: a usar Δv impulsivo. Corre orbita_s4.py primeiro.')
    return DV_IMPULSIVO


def consumo(dvs, ve, m0=M0_SAT, m_dot=None):
    m, dms, tbs = m0, [], []
    for dv in dvs:
        dm = m * (1 - np.exp(-dv / ve))
        dms.append(dm); m -= dm
        if m_dot:
            tbs.append(dm / m_dot)
    return dict(mp=m0 - m, mf=m, dm=dms, tb=tbs)


def massa_tanque_esferico(V_L, P_tank=18e5, sigma_adm=880e6 / 2, rho=4430.0, t_min=0.0008, fator=1.15):
    V = V_L / 1000.0
    R = (3 * V / (4 * np.pi))**(1 / 3)
    t = max(P_tank * R / (2 * sigma_adm), t_min)
    return R, 4 * np.pi * R**2 * t * rho * fator


# ------------------------------------------------------------------------------
# 6. ORÇAMENTO DE MASSA DO SUBSISTEMA (fechado em m0)
# ------------------------------------------------------------------------------
ORCAMENTO_BASE = dict(
    LIMITE=55.0,            # limite da carta de missão para o subsistema propulsivo [kg]
    DV_CORRECOES=14.4,      # correções de perilúnio no apolúnio após as reduções [m/s]
    RESIDUOS=0.03,          # propelente não utilizável (fração do utilizável)
    ULLAGE=1.05,            # volume livre nos tanques
    FATOR_PTANQUE=1.8,      # P_tanque = 1,8·Pc (perda no injetor + linhas); 18 bar para Pc = 10 bar
    P_HE0=250e5, T_HE=293.0, R_HE=2077.0,
    M_MOTOR=0.65, M_VALV=1.85,  # estimativas [kg]
    M_SECA_NAO_PROP=85.0,   # satélite sem o subsistema propulsivo [kg]
)


def orcamento_massa(d, dvs=None, **kw):
    """Subsistema propulsivo e massa inicial do satélite, iterando até m0 fechar.

    d: saída de desempenho() (usa ve, m_dot, Pc e as massas volúmicas de d['props']).
    dvs: lista de Δv por queima [m/s]; por omissão, as queimas finitas de orbita_s4.
    """
    o_ = dict(ORCAMENTO_BASE); o_.update(kw)
    p = d['props']
    dvs = list(dv_finito() if dvs is None else dvs) + [o_['DV_CORRECOES']]
    P_t = o_['FATOR_PTANQUE'] * d['Pc']

    def um(m0):
        c = consumo(dvs, d['ve'], m0, d['m_dot'])
        o = dict(c=c, mp_util=c['mp'], P_tanque=P_t, dv_total=sum(dvs))
        o['mp_res'] = o_['RESIDUOS'] * o['mp_util']
        o['mp'] = o['mp_util'] + o['mp_res']
        OFg = d.get('OF_global', p['OF'])
        o['m_ox'] = o['mp'] * OFg / (1 + OFg); o['m_fu'] = o['mp'] / (1 + OFg)
        o['V_ox'] = o['m_ox'] / p['rho_ox'] * 1000 * o_['ULLAGE']; o['V_fu'] = o['m_fu'] / p['rho_fu'] * 1000 * o_['ULLAGE']
        o['R_ox'], o['mt_ox'] = massa_tanque_esferico(o['V_ox'], P_t)
        o['R_fu'], o['mt_fu'] = massa_tanque_esferico(o['V_fu'], P_t)
        # hélio regulado, isotérmico: no fim enche os tanques a P_t e o reservatório fica a P_t
        V_tq = (o['V_ox'] + o['V_fu']) / 1000
        o['m_he_gas'] = P_t * V_tq / (o_['R_HE'] * o_['T_HE']) / (1 - P_t / o_['P_HE0'])
        o['V_he_L'] = o['m_he_gas'] * o_['R_HE'] * o_['T_HE'] / o_['P_HE0'] * 1000
        o['R_he'], o['mt_he'] = massa_tanque_esferico(o['V_he_L'], o_['P_HE0'])
        o['m_he'] = o['m_he_gas'] + o['mt_he']
        o['m_hw'] = o['mt_ox'] + o['mt_fu'] + o['m_he'] + o_['M_MOTOR'] + o_['M_VALV']
        o['m_sub'] = o['m_hw'] + o['mp']
        return o

    m0 = 133.35
    for _ in range(100):
        o = um(m0)
        m0_novo = o_['M_SECA_NAO_PROP'] + o['m_sub']
        if abs(m0_novo - m0) < 1e-7:
            break
        m0 = m0_novo
    o.update(M0=m0, folga=o_['LIMITE'] - o['m_sub'], parametros=o_)
    return o



# ------------------------------------------------------------------------------
# 7. MODELO COMPLETO PARA A SENSIBILIDADE: y = f(O/F, Pc, η_fc)
# ------------------------------------------------------------------------------
NOMINAL = dict(OF=1.625, Pc=10e5, eta_fc=0.44)
EPS_RAD = {'Pt-Rh': 0.25, 'Nióbio C-103': 0.85, 'Inconel 718': 0.80}
def T_garganta(d, eta_fc=0.44, material='Pt-Rh', T_cool=291.0):
    """Temperatura máxima da parede interna junto à garganta [K].

    Malha fina (0,05 mm) de 2 mm antes a 1 mm depois da garganta e vértice da parábola
    pelos 3 pontos mais quentes: evita que o máximo "salte" de ponto em ponto da malha
    quando a geometria muda (ruído que estragava as diferenças finitas).
    """
    x, R = perfil(d, 6000)
    sel = (x >= d['x_t'] - 0.002) & (x <= d['x_t'] + 0.001)
    x, R = x[sel], R[sel]
    t = termica_parede(d, x, R, MATERIAIS[material]['k'], eta_fc=eta_fc,
                       eps_rad=EPS_RAD[material], T_cool=T_cool)
    T = t['Ti']; i = int(np.argmax(T))
    if 0 < i < len(T) - 1:
        y0, y1, y2 = T[i - 1], T[i], T[i + 1]
        den = y0 - 2 * y1 + y2
        if den < 0:
            return y1 - (y2 - y0)**2 / (8 * den)
    return T[i]


def modelo_s4(OF=None, Pc=None, eta_fc=None, material='Pt-Rh', dvs=None):
    """Avalia o sistema completo. Recalcula todas as dependentes em cada chamada:
    termoquímica de equilíbrio (Cantera), c*, C_F, Isp, ṁ, garganta, câmara (L*), pressão dos tanques (1,8·Pc),
    hélio, tanques, propelente e m0 (fechado). Devolve as saídas de decisão."""
    OF = NOMINAL['OF'] if OF is None else OF
    Pc = NOMINAL['Pc'] if Pc is None else Pc
    eta_fc = NOMINAL['eta_fc'] if eta_fc is None else eta_fc
    p = props_par(OXIDANTE_REF, COMBUSTIVEL_REF, OF, Pc)
    d = desempenho(Pc=Pc, props=p)
    o = orcamento_massa(d, dvs)
    Tw = T_garganta(d, eta_fc, material)
    T_lim = MATERIAIS[material]['T_lim']
    return dict(OF=OF, Pc=Pc, eta_fc=eta_fc, Tc=p['Tc'], M=p['M'], gamma=p['gamma'], Isp=d['Isp'],
                Dt=d['Dt'], Tw=Tw, margem_T=T_lim - Tw, m_sub=o['m_sub'], folga=o['folga'], M0=o['M0'],
                mp=o['mp'], d=d, o=o)
