"""Custo do film cooling por cenário, em função da fração f de MMH na película."""
from scipy.optimize import brentq
from motor_s4 import desempenho, orcamento_massa, props_par
cen = {'S0/S2': (1.625, 10e5), 'S1/S3': (1.90, 13e5), 'S4': (1.45, 7e5)}
def m(OF, Pc, f, Ispf):
    d = desempenho(Pc=Pc, props=props_par('N2O4', 'MMH', OF, Pc), f_filme=f, isp_filme=Ispf)
    o = orcamento_massa(d); return d['Isp'], o['mp'] * (f / (1 + OF)) / (1 + f / (1 + OF)), o['m_sub'], o['folga']
for f in (0, 0.10, 0.15, 0.20, 0.30, 0.40):
    linha = [f'{f:4.2f}']
    for Ispf in (0.0, 95.0, 190.0):
        r = [m(OF, Pc, f, Ispf) for OF, Pc in cen.values()]
        linha.append(f'[{Ispf:3.0f}s] Isp {r[0][0]:.1f} film {r[0][1]:.2f} folgas ' + ' '.join(f'{x[3]:.2f}' for x in r))
    print(' | '.join(linha))
for nome, (OF, Pc) in cen.items():
    for Ispf in (0.0, 95.0):
        for alvo in (2.75, 0.0):
            fc = brentq(lambda f: m(OF, Pc, f, Ispf)[3] - alvo, 0.0, 3.0)
            print(nome, Ispf, 'folga', alvo, 'f_crit', round(fc, 3))
