%% ========================================================================
%  PROJETO S4 (TPAA 2026/2027) - TRANSFERÊNCIA TERRA -> LUA COM HALL ST40 (v6)
%  Pesquisa do MODELO MAIS VIÁVEL + VEREDITO claro + órbita lunar final.
%
%  ESTRATÉGIA (captura balística, ver v5):
%   1A) queimas perto do perigeu sobem o apogeu até à distância da Lua;
%   1B) queimas perto do apogeu sobem o perigeu -> v_rel à Lua < escape na SOI;
%   T ) pequena manobra: da órbita fracamente ligada para circular a r0_cap;
%   2 ) espiral descendente com o Dv que sobra (após reserva de 5 %).
%
%  O QUE O CÓDIGO FAZ NO FIM:  testa vários modelos (rfrac, eta_v), escolhe o
%  mais viável, e escreve UM VEREDITO (VIÁVEL / NÃO VIÁVEL) com a órbita final.
%
%  VIÁVEL = cumpre TODOS os critérios de projeto (secção 4 dos prints).
%  CONDICIONADO = não se verificam aqui: fase da Lua favorável e captura
%  balística em modelo de 3 corpos (hipóteses declaradas nos prints).
% =========================================================================
clear; clc; close all;
RUN_OPT    = true;    % true -> testa vários modelos e escolhe o mais viável
RUN_ROBUST = true;    % true -> testa o modelo escolhido com P_bus 90 % e +20 % massa de hardware
PLOTS      = true;    % false -> sem figuras

%% 1. CONSTANTES E CARTA DE MISSÃO (Anexo S4 e Aula 8)
P.g0   = 9.80665;   P.muE = 3.9860e14;  P.RE = 6371e3;      % Anexo S4
P.muM  = 4.91e12;   P.RM  = 1737e3;                          % Aula 8, s.31
P.dEM  = 384400e3;  P.rSOI = 66100e3;                        % fontes externas (citar)
P.wSun = 2*pi/(365.25*86400);                                % rotação aparente do Sol [rad/s]

P.m_non_prop = 85.0;  P.m0_max = 140.0;  P.m_prop_max = 55.0;
P.dV_req     = 1100.0; P.P_bus = 600.0;  P.t_max = 120.0;    % [m/s], [W], [dias]
P.dV_res_frac = 0.05;                    % reserva de Dv (Anexo S4 §10: ±5 %)
P.folga_min   = 10;                      % folga mínima de tempo p/ fase da Lua [dias] (critério)

%% 2. HIPÓTESES DE PROJETO (todas sujeitas a análise de sensibilidade)
% Propulsor ST40 + PPU
P.eta_PPU   = 0.93;       % Aula 8: 88-94 %
P.Isp_anodo = 1850;       % [s] datasheet (Fig. 3, 300 V)
P.f_cat     = 0.07;       % caudal do cátodo / caudal do ânodo (hipótese 5-10 %)
P.P_pts = [420 510 555 605];            % [W]  Fig. 2, curva Ud = 300 V (leitura do gráfico)
P.F_pts = [22 24 26 28]*1e-3;           % [N]
% Massas
P.m_thr = 1.1;            % [kg] datasheet (inclui 2 cátodos)
P.m_PPU_tank = 5.4;       % [kg] PPU + tanque + válvulas + estrutura (hipótese +-20 %)
% Térmica (S7)
P.f_cond  = 0.10;         % fração de P_disc conduzida à estrutura (HIPÓTESE: confirmar Guia R1)
P.T_PPU_max = 333.15;     % [K] limite da base da PPU (60 C)
P.dT_int  = 10;           % [K] queda de temperatura base PPU -> radiador
P.eps_IR  = 0.91;  P.alpha_EOL = 0.25;  % AZ-93: alpha BOL ~0.15; EOL = hipótese (confirmar)
P.G_sol   = 1361;  P.inc_sol_deg = 15;  % fluxo solar e incidência (hipótese)
P.rho_Al  = 2716;  P.t_pan = 0.002;     % painel Al 6061-T6 de 2 mm
% Órbita inicial (escolhida pela equipa; o Anexo só dá "elevada energia")
P.Rp0 = 28000e3;  P.Ra0 = 195000e3;
% Parâmetros do modelo (a pesquisa da secção 3 escolhe rfrac e eta_v)
P.eta_v   = 0.28;         % Fase 1A: queima se v >= eta_v * v_perigeu osculador
P.rfrac   = 0.85;         % Fase 1B: queima se r >= rfrac * r_apogeu osculador
P.f_cap   = 0.80;         % captura possível se v_rel <= f_cap * v_escape_SOI (margem de 20 %)
P.phi_sun = 0;            % direção do Sol no instante inicial [rad] (0 = +x)
% Lua
P.r0_cap  = 66100e3;      % raio da órbita circular onde termina a captura balística (hipótese = SOI)
P.LLO_alt = 300e3;        % altitude da LLO de referência [m]
P.dt = 60;                % passo do integrador [s]

%% 3. ESCOLHA DO MODELO MAIS VIÁVEL
tab = [];  ib = 0;
if RUN_OPT
    [P, tab, ib] = procura_modelo(P);
end
S = roda_caso(P);
P = S.P;  f1 = S.f1;  f2 = S.f2;
[ok, nomes] = criterios(S);
viavel = all(ok);
rob = [];
if RUN_ROBUST, rob = testa_robustez(P); end

%% 4. RESULTADOS
ln  = '------------------------------------------------------------';
dln = '============================================================';
fprintf('\n%s\n VEREDITO: %s\n%s\n', dln, ternario(viavel, 'VIÁVEL (CONDICIONADO)', 'NÃO VIÁVEL'), dln);
if ~viavel
    fprintf(' Critérios falhados:\n');
    for i = find(~ok), fprintf('   - %s\n', nomes{i}); end
end
fprintf(' Modelo: rfrac = %.2f | eta_v = %.2f\n', P.rfrac, P.eta_v);
fprintf('\n ÓRBITA LUNAR FINAL\n');
fprintf('   Semi-eixo maior : %.0f km   (altitude média ~%.0f km)\n', S.a_final/1e3, (S.a_final-P.RM)/1e3);
fprintf('   Altitude perilúnio / apolúnio : %.0f / %.0f km   | período %.1f h | e = %.3f\n', ...
        (S.rp_final-P.RM)/1e3, (S.ra_final-P.RM)/1e3, S.T_final/3600, S.e_final);
fprintf('   Estabilidade: a = %.0f %% do limite 0,5 x raio de Hill (%.0f km)  ->  %s\n', ...
        100*S.a_final/(0.5*S.rHill), 0.5*S.rHill/1e3, ternario(S.a_final <= 0.5*S.rHill, 'dentro do limite', 'ACIMA do limite'));
fprintf('   NÃO é uma órbita lunar baixa: para LLO a %.0f km faltam ~%.0f m/s (precisaria de %.0f m/s)\n', ...
        P.LLO_alt/1e3, max(S.dv_LLO - P.dV_req, 0), S.dv_LLO);

fprintf('\n%s\n TEMPO DA TRANSFERÊNCIA\n%s\n', ln, ln);
fprintf(' 1A) Subir apogeu até à distância da Lua      %7.2f d\n', f1.tA/86400);
fprintf(' 1B) Subir perigeu perto do apogeu            %7.2f d\n', (f1.t - f1.tA)/86400);
fprintf(' T ) Circularização da captura                %7.2f d\n', S.t_trans/86400);
fprintf(' 2 ) Espiral descendente na Lua               %7.2f d\n', f2.t/86400);
fprintf('%s\n', ln);
fprintf(' TOTAL = %.2f + %.2f + %.2f + %.2f = %.2f d   (limite: %.0f d)\n', ...
        f1.tA/86400, (f1.t - f1.tA)/86400, S.t_trans/86400, f2.t/86400, S.t_tot/86400, P.t_max);
fprintf(' Folga para esperar pela fase da Lua: %.1f d\n', P.t_max - S.t_tot/86400);
fprintf(' Voltas à Terra: %.1f | Motor ligado: %.1f d (%.0f %% do tempo) | Ignições: %d\n', f1.revs, S.tb_tot/86400, 100*S.tb_tot/S.t_tot, S.ign_tot);

fprintf('\n%s\n DELTA-V [m/s]\n%s\n', ln, ln);
fprintf(' 1A) Apogeu até à Lua        %7.1f\n', f1.dvA);
fprintf(' 1B) Perigeu perto da Lua    %7.1f\n', f1.dv - f1.dvA);
fprintf(' T ) Circularização          %7.1f\n', S.dv_trans);
fprintf(' 2 ) Espiral lunar           %7.1f\n', f2.dv);
fprintf(' Reserva (5 %%)               %7.1f\n', P.dV_req - S.dv_used);
fprintf(' TOTAL                       %7.1f   (prescrito: %.0f)\n', P.dV_req, P.dV_req);
fprintf(' Chegada: v_rel = %.0f m/s | escape na SOI = %.0f m/s | limite de projeto = %.0f m/s\n', f1.vrel, S.vesc, P.f_cap*S.vesc);

fprintf('\n%s\n CRITÉRIOS DE VIABILIDADE\n%s\n', ln, ln);
for i = 1:numel(ok), chk(nomes{i}, ok(i)); end
if RUN_ROBUST
    fprintf(' Robustez do modelo escolhido:\n');
    fprintf('   P_bus = 90 %% (540 W)       -> %s\n', rob.txt1);
    fprintf('   hardware +20 %% (+%.1f kg)   -> %s\n', 0.2*P.m_PPU_tank, rob.txt2);
end

fprintf('\n%s\n CONDIÇÕES NÃO VERIFICADAS (por isso é CONDICIONADO)\n%s\n', ln, ln);
fprintf(' 1) Fase da Lua favorável no cruzamento (assumida; folga de %.0f d).\n', P.t_max - S.t_tot/86400);
fprintf(' 2) Captura balística e estabilidade: exigem modelo de 3 corpos (Sol-Terra-Lua).\n');
fprintf(' 3) Modelo plano de 2 corpos; Lua circular e coplanar; sem perturbação lunar na Fase 1.\n');

if ~isempty(tab)
    fprintf('\n%s\n MODELOS TESTADOS (o escolhido está marcado com <==)\n%s\n', ln, ln);
    fprintf(' rfrac  eta_v  t_tot[d]  v_rel  a_final[km]  critérios falhados\n');
    for i = 1:size(tab,1)
        fprintf(' %.2f   %.2f   %7.1f  %5.0f   %9.0f   %d %s\n', tab(i,1), tab(i,2), tab(i,3), tab(i,4), tab(i,5), tab(i,6), ...
                ternario(i == ib, '  <==', ''));
    end
end
fprintf('%s\n', dln);

%% 5. FIGURAS
if PLOTS
    th = linspace(0, 2*pi, 400);
    cor = ternario(viavel, [0.0 0.5 0.1], [0.8 0.0 0.0]);
    figure('Name','S4 v6 - Veredito e orbita lunar final','Position',[40 40 1400 760]);
    annotation('textbox', [0.2 0.94 0.6 0.05], 'String', ...
        sprintf('%s | Órbita lunar final: a = %.0f km (altitude ~%.0f km) | Total %.0f d | Dv %.0f/%.0f m/s', ...
        ternario(viavel,'VIÁVEL (CONDICIONADO)','NÃO VIÁVEL'), S.a_final/1e3, (S.a_final-P.RM)/1e3, S.t_tot/86400, S.dv_used, P.dV_req), ...
        'EdgeColor','none','HorizontalAlignment','center','FontWeight','bold','FontSize',12,'Color',cor);

    % --- (1) Terra -> Lua
    subplot(2,2,1); hold on; grid on; axis equal;
    H = f1.H;  xk = H(:,2)/1e3;  yk = H(:,3)/1e3;  bn = H(:,8) > 0.5;  sg = H(:,9);
    xa = xk; ya = yk; xa(bn) = NaN; ya(bn) = NaN;
    xb = xk; yb = yk; xb(~bn | sg ~= 1) = NaN; yb(~bn | sg ~= 1) = NaN;
    xc = xk; yc = yk; xc(~bn | sg ~= 2) = NaN; yc(~bn | sg ~= 2) = NaN;
    plot(xa, ya, '-', 'Color', [0.2 0.5 1.0]);
    plot(xb, yb, '.', 'Color', [1.0 0.6 0.1], 'MarkerSize', 4);
    plot(xc, yc, '.', 'Color', [0.9 0.1 0.1], 'MarkerSize', 4);
    fill(2.5*P.RE/1e3*cos(th), 2.5*P.RE/1e3*sin(th), [0.1 0.5 0.9]);
    plot(P.dEM/1e3*cos(th), P.dEM/1e3*sin(th), ':', 'Color', [0.5 0.5 0.5]);
    rh = f1.x(1:2)/hypot(f1.x(1),f1.x(2));   xM = P.dEM/1e3*rh(1);  yM = P.dEM/1e3*rh(2);
    fill(xM + 6*P.RM/1e3*cos(th), yM + 6*P.RM/1e3*sin(th), [0.6 0.6 0.6]);
    text(xM, yM + 30000, 'Lua', 'HorizontalAlignment', 'center');
    title(sprintf('Terra -> Lua: %.0f d, %.1f voltas (laranja = 1A, vermelho = 1B)', f1.t/86400, f1.revs));
    xlabel('x [km]'); ylabel('y [km]');

    % --- (2) ÓRBITA LUNAR FINAL
    subplot(2,2,2); hold on; grid on; axis equal;
    H2 = f2.H;
    plot(H2(:,2)/1e3, H2(:,3)/1e3, '-', 'Color', [0.1 0.7 0.7]);
    nu = linspace(0, 2*pi, 400);
    rr = S.a_final*(1 - S.e_final^2)./(1 + S.e_final*cos(nu));
    plot(rr.*cos(nu)/1e3, rr.*sin(nu)/1e3, '-', 'Color', cor, 'LineWidth', 2.5);
    plot(0.5*S.rHill/1e3*cos(th), 0.5*S.rHill/1e3*sin(th), 'k:', 'LineWidth', 1.2);
    plot((P.RM+P.LLO_alt)/1e3*cos(th), (P.RM+P.LLO_alt)/1e3*sin(th), 'g-');
    plot(P.r0_cap/1e3*cos(th), P.r0_cap/1e3*sin(th), '--', 'Color', [0.5 0.5 0.5]);
    fill(P.RM/1e3*cos(th), P.RM/1e3*sin(th), [0.6 0.6 0.6]);
    legend('Espiral descendente', 'ÓRBITA FINAL', 'Limite estável 0,5 x Hill', 'LLO 300 km (referência)', 'Início da espiral (SOI)', 'Lua', 'Location', 'southoutside');
    title(sprintf('Órbita lunar final: a = %.0f km, altitude ~%.0f km, e = %.2f', S.a_final/1e3, (S.a_final-P.RM)/1e3, S.e_final));
    xlabel('x [km]'); ylabel('y [km]');

    % --- (3) Orçamento de Dv
    subplot(2,2,3); hold on; grid on;
    Bv = [f1.dvA, f1.dv-f1.dvA, S.dv_trans, f2.dv, P.dV_req-S.dv_used; ...
          f1.dvA, f1.dv-f1.dvA, S.dv_trans, max(S.dv_LLO-f1.dv-S.dv_trans, 0), 0];
    bar([1 2], Bv, 'stacked');
    plot([0.4 2.6], [P.dV_req P.dV_req], 'r--', 'LineWidth', 1.6);
    text(2.0, P.dV_req + 60, '1100 m/s disponíveis', 'Color', [0.8 0 0], 'HorizontalAlignment', 'center');
    set(gca, 'XTick', [1 2], 'XTickLabel', {'Simulado','Necessário p/ LLO 300 km'});
    legend('1A apogeu','1B perigeu','Circularização','Espiral lunar','Reserva', 'Location','northwest');
    ylabel('\Delta v [m/s]'); title('Orçamento de \Delta v');

    % --- (4) Linha do tempo
    subplot(2,2,4); hold on; grid on;
    tl = [f1.tA/86400, (f1.t-f1.tA)/86400, S.t_trans/86400, f2.t/86400, max(P.t_max - S.t_tot/86400, 0)];
    barh(1, tl, 'stacked');
    plot([P.t_max P.t_max], [0.4 1.6], 'r-', 'LineWidth', 2);
    xlim([0 P.t_max*1.08]); ylim([0.4 1.6]); set(gca, 'YTick', []);
    legend('1A','1B','Circularização','Espiral lunar','Folga','Limite 120 d','Location','southoutside');
    xlabel('Tempo [dias]'); title(sprintf('Tempo total = %.1f d (limite %.0f d)', S.t_tot/86400, P.t_max));
end

%% ========================================================================
%  FUNÇÕES LOCAIS  (em MATLAB, as funções locais ficam no fim do script)
% =========================================================================
function [Pbest, tab, ib] = procura_modelo(P)
    % Testa combinações (rfrac, eta_v) e escolhe a mais viável:
    %  1) todos os critérios cumpridos; 2) robusta (P_bus 90 %, +20 % hardware); 3) órbita final mais baixa.
    rf_list = [0.85 0.90 0.95];
    ev_list = [0.20 0.28 0.40];
    n = numel(rf_list)*numel(ev_list);
    tab = zeros(n, 6);  cand = cell(n,1);  nf = zeros(n,1);  k = 0;
    for i = 1:numel(rf_list)
        for j = 1:numel(ev_list)
            k = k + 1;
            Pk = P;  Pk.rfrac = rf_list(i);  Pk.eta_v = ev_list(j);
            R = roda_caso(Pk);  ok = criterios(R);  nf(k) = sum(~ok);
            tab(k,:) = [Pk.rfrac, Pk.eta_v, R.t_tot/86400, R.f1.vrel, R.a_final/1e3, nf(k)];
            cand{k} = Pk;
        end
    end
    viaveis = find(nf == 0);
    if ~isempty(viaveis)
        rob = false(size(viaveis));
        for q = 1:numel(viaveis)
            r = testa_robustez(cand{viaveis(q)});  rob(q) = r.ok1 && r.ok2;
        end
        pool = viaveis(rob);
        if isempty(pool), pool = viaveis; end
        [~, im] = min(tab(pool,5));  ib = pool(im);
    else
        [~, ib] = min(nf*1e3 + tab(:,3));
    end
    Pbest = cand{ib};
end

function r = testa_robustez(P)
    P1 = P;  P1.P_bus = 0.9*P.P_bus;
    P2 = P;  P2.m_PPU_tank = 1.2*P.m_PPU_tank;
    S1 = roda_caso(P1);  S2 = roda_caso(P2);
    r.ok1 = all(criterios(S1));  r.ok2 = all(criterios(S2));
    r.txt1 = resumo_caso(S1, r.ok1);  r.txt2 = resumo_caso(S2, r.ok2);
end

function s = resumo_caso(S, ok)
    if ok
        s = sprintf('OK (%.0f d, órbita final a = %.0f km)', S.t_tot/86400, S.a_final/1e3);
    else
        s = sprintf('FALHA: %s', estado_caso(S));
    end
end

function [ok, nomes] = criterios(S)
    P = S.P;
    nomes = {sprintf('Tempo total <= %.0f d com folga >= %.0f d', P.t_max, P.folga_min), ...
             'Chega ligada à Lua (v_rel <= 80 % do escape na SOI)', ...
             'Dv fecha com reserva de 5 %', ...
             'Sem impacto na Lua', ...
             'Ignições >= 8', ...
             'Massas: m0 <= 140 kg e propulsão+Xe <= 55 kg', ...
             'Órbita final <= 0,5 raio de Hill (estável)'};
    ok = [S.t_tot/86400 <= P.t_max - P.folga_min, ...
          S.f1.captured, ...
          S.ok_budget, ...
          S.f2.ok_alt, ...
          S.ign_tot >= 8, ...
          (P.m0 <= P.m0_max && P.m_prop_sys <= P.m_prop_max), ...
          S.a_final <= 0.5*S.rHill];
end

function s = estado_caso(S)
    curto = {'tempo', 'sem captura', 'Dv insuficiente', 'impacto lunar', 'ignições', 'massa', 'órbita instável'};
    ok = criterios(S);
    if all(ok), s = 'OK'; else, s = curto{find(~ok, 1)}; end
end

function S = roda_caso(P)
    P = configura(P);
    f1 = fase1_terra(P);
    S.P = P;  S.f1 = f1;
    S.vesc  = sqrt(2*P.muM/P.rSOI);                          % velocidade de escape lunar na SOI
    S.rHill = P.dEM*(P.muM/(3*P.muE))^(1/3);                 % raio de Hill da Lua
    % --- T: circularização da captura balística (estado fracamente ligado -> circular a r0_cap)
    vc0 = sqrt(P.muM/P.r0_cap);
    if f1.captured, S.dv_trans = abs(f1.vrel - vc0); else, S.dv_trans = 0; end
    m_pos = f1.m*exp(-S.dv_trans/P.ve);
    S.t_trans = (f1.m - m_pos)/P.mdot;                       % [s] queima contínua equivalente
    % --- orçamento e Fase 2
    dv_usable  = P.dV_req*(1 - P.dV_res_frac);
    dv2_target = dv_usable - f1.dv - S.dv_trans;             % Dv que sobra para a espiral lunar
    S.ok_budget = f1.captured && dv2_target > 0;
    f2 = fase2_lua(P, max(dv2_target, 0), m_pos, f1.t + S.t_trans);
    S.f2 = f2;
    xf = f2.x;  rf = hypot(xf(1), xf(2));  vf = hypot(xf(3), xf(4));
    S.a_final = -P.muM/(2*(0.5*vf^2 - P.muM/rf));            % semi-eixo maior final [m]
    h = abs(xf(1)*xf(4) - xf(2)*xf(3));
    S.e_final  = sqrt(max(0, 1 - h^2/(P.muM*S.a_final)));
    S.rp_final = S.a_final*(1 - S.e_final);
    S.ra_final = S.a_final*(1 + S.e_final);
    S.T_final  = 2*pi*sqrt(S.a_final^3/P.muM);
    S.dv_used = f1.dv + S.dv_trans + f2.dv;
    S.t_tot   = f1.t + S.t_trans + f2.t;
    S.tb_tot  = f1.tb + S.t_trans + f2.tb;
    S.ign_tot = f1.ign + double(S.dv_trans > 0) + f2.ign;
    S.m_end   = f2.m;
    S.dv_LLO  = f1.dv + S.dv_trans + (sqrt(P.muM/(P.RM+P.LLO_alt)) - vc0);
end

function P = configura(P)
    % Propulsor
    P.P_disc = P.eta_PPU*P.P_bus;
    P.F      = interp1(P.P_pts, P.F_pts, P.P_disc, 'linear', 'extrap');
    P.Isp_ef = P.Isp_anodo/(1 + P.f_cat);
    P.ve     = P.Isp_ef*P.g0;
    P.mdot   = P.F/P.ve;
    P.eta_t  = P.F*P.ve/(2*P.P_disc);
    % Térmica (S7): Q = P(1/eta - 1) na PPU; carga do propulsor conduzida à estrutura
    sig = 5.670374e-8;
    P.Q_PPU = P.P_bus*(1 - P.eta_PPU);
    P.Q_thr = P.f_cond*P.P_disc;
    P.Q_rad = P.Q_PPU + P.Q_thr;
    P.T_rad = P.T_PPU_max - P.dT_int;
    q_net   = P.eps_IR*sig*P.T_rad^4 - P.alpha_EOL*P.G_sol*sin(P.inc_sol_deg*pi/180);
    P.A_rad = P.Q_rad/q_net;
    P.m_rad = P.A_rad*P.rho_Al*P.t_pan;
    % Massas (Tsiolkovsky para o Dv prescrito completo, incl. reserva)
    P.m_dry  = P.m_non_prop + P.m_thr + P.m_PPU_tank + P.m_rad;
    P.m0     = P.m_dry*exp(P.dV_req/P.ve);
    P.m_prop = P.m0 - P.m_dry;
    P.m_prop_sys = P.m_thr + P.m_PPU_tank + P.m_rad + P.m_prop;
    P.tb_ideal_d = P.m_prop/P.mdot/86400;
    P.tb140_d    = P.m0_max*(1 - exp(-P.dV_req/P.ve))/P.mdot/86400;
end

function R = fase1_terra(P)
    % Fase 1A: queimas no perigeu (sobe o apogeu). Fase 1B: queimas no apogeu (sobe o perigeu).
    % Termina no 1o cruzamento da distância da Lua com v_rel <= f_cap * v_escape_SOI.
    dt = P.dt;  a0 = (P.Rp0 + P.Ra0)/2;
    x = [P.Rp0; 0; 0; sqrt(P.muE*(2/P.Rp0 - 1/a0))];
    m = P.m0;  t = 0;  dv = 0;  tb = 0;  ign = 0;  prev = false;
    stage = 1;  tA = NaN;  dvA = NaN;  captured = false;  vrel = NaN;
    dv_budget = P.dV_req*(1 - P.dV_res_frac);
    vesc = sqrt(2*P.muM/P.rSOI);
    nmax = ceil(P.t_max*86400/dt);  nlog = 10;
    H = zeros(ceil(nmax/nlog) + 2, 9);  k = 0;  th_prev = 0;  th_acc = 0;  r_prev = P.Rp0;
    for n = 1:nmax
        [a, e, r, bound] = elem(x, P.muE);
        if ~bound, break; end
        if stage == 1 && a*(1+e) >= P.dEM, stage = 2; tA = t; dvA = dv; end
        b = queima_f1(x, t, P, stage, a, e, r);
        if b && ~prev, ign = ign + 1; end
        prev = b;
        if mod(n-1, nlog) == 0, k = k + 1; H(k,:) = [t x' m dv double(b) stage]; end
        x = rk4(x, m, b, +1, P.muE, P.F, dt);
        if b, dv = dv + P.F/m*dt;  m = m - P.mdot*dt;  tb = tb + dt; end
        t = t + dt;
        r2 = hypot(x(1), x(2));
        th = atan2(x(2), x(1));  d = th - th_prev;  d = d - 2*pi*round(d/(2*pi));  th_acc = th_acc + d;  th_prev = th;
        if stage == 2 && (r_prev - P.dEM)*(r2 - P.dEM) < 0          % cruzou a distância da Lua
            vr = vrel_lua(x, P);
            if vr <= P.f_cap*vesc, captured = true; vrel = vr; break; end
        end
        r_prev = r2;
        if dv >= dv_budget, break; end
    end
    if isnan(tA), tA = t; dvA = dv; end
    k = k + 1;  H(k,:) = [t x' m dv double(prev) stage];
    if isnan(vrel), vrel = vrel_lua(x, P); end
    R = struct('x',x,'m',m,'t',t,'tb',tb,'dv',dv,'ign',ign,'captured',captured,'vrel',vrel, ...
               'tA',tA,'dvA',dvA,'revs',abs(th_acc)/(2*pi),'H',H(1:k,:));
end

function b = queima_f1(x, t, P, stage, a, e, r)
    s = [cos(P.phi_sun + P.wSun*t); sin(P.phi_sun + P.wSun*t)];
    d = x(1)*s(1) + x(2)*s(2);
    if d < 0 && hypot(x(1) - d*s(1), x(2) - d*s(2)) < P.RE, b = false; return; end   % sombra cilíndrica
    if stage == 1
        rp = a*(1 - e);  vp = sqrt(P.muE*(2/rp - 1/a));
        b = (hypot(x(3), x(4)) >= P.eta_v*vp);              % perto do perigeu (Oberth)
    else
        b = (r >= P.rfrac*a*(1 + e));                       % perto do apogeu (sobe o perigeu)
    end
end

function vr = vrel_lua(x, P)
    % velocidade da nave relativa à Lua (Lua circular, coplanar, no mesmo raio vetor)
    rh = x(1:2)/hypot(x(1), x(2));
    vM = sqrt(P.muE/P.dEM);
    v  = x(3:4) - vM*[-rh(2); rh(1)];
    vr = hypot(v(1), v(2));
end

function [a, e, r, bound] = elem(x, mu)
    r = hypot(x(1), x(2));  v2 = x(3)^2 + x(4)^2;  en = 0.5*v2 - mu/r;  bound = (en < 0);
    if bound
        a = -mu/(2*en);  h = abs(x(1)*x(4) - x(2)*x(3));  e = sqrt(max(0, 1 - h^2/(mu*a)));
    else
        a = NaN;  e = NaN;
    end
end

function R = fase2_lua(P, dv_target, m, t0)
    % espiral retrógrada a partir de órbita circular r0_cap (Cowell), parada pelo Dv disponível
    dt = P.dt;  r0 = P.r0_cap;
    x = [r0; 0; 0; sqrt(P.muM/r0)];
    t = 0;  dv = 0;  tb = 0;  ign = 0;  prev = false;  ok_alt = true;
    nmax = ceil(P.t_max*86400/dt);  nlog = 10;
    H = zeros(ceil(nmax/nlog) + 2, 8);  k = 0;  th_prev = 0;  th_acc = 0;
    for n = 1:nmax
        if dv >= dv_target, break; end
        s = [cos(P.phi_sun + P.wSun*(t0 + t)); sin(P.phi_sun + P.wSun*(t0 + t))];
        d = x(1)*s(1) + x(2)*s(2);
        b = ~(d < 0 && hypot(x(1) - d*s(1), x(2) - d*s(2)) < P.RM);   % sombra da Lua
        if b && ~prev, ign = ign + 1; end
        prev = b;
        if mod(n-1, nlog) == 0, k = k + 1; H(k,:) = [t x' m dv double(b)]; end
        x = rk4(x, m, b, -1, P.muM, P.F, dt);
        if b, dv = dv + P.F/m*dt;  m = m - P.mdot*dt;  tb = tb + dt; end
        t = t + dt;
        th = atan2(x(2), x(1));  dd = th - th_prev;  dd = dd - 2*pi*round(dd/(2*pi));  th_acc = th_acc + dd;  th_prev = th;
        if hypot(x(1), x(2)) <= P.RM + 50e3, ok_alt = false; break; end
    end
    k = k + 1;  H(k,:) = [t x' m dv double(prev)];
    R = struct('x',x,'m',m,'t',t,'tb',tb,'dv',dv,'ign',ign,'ok_alt',ok_alt,'r_end',hypot(x(1),x(2)),'revs',abs(th_acc)/(2*pi),'H',H(1:k,:));
end

function xn = rk4(x, m, b, sg, mu, F, dt)
    k1 = deriv(x, m, b, sg, mu, F);
    k2 = deriv(x + 0.5*dt*k1, m, b, sg, mu, F);
    k3 = deriv(x + 0.5*dt*k2, m, b, sg, mu, F);
    k4 = deriv(x + dt*k3, m, b, sg, mu, F);
    xn = x + dt/6*(k1 + 2*k2 + 2*k3 + k4);
end

function d = deriv(x, m, b, sg, mu, F)
    r = hypot(x(1), x(2));  v = hypot(x(3), x(4));
    ax = -mu*x(1)/r^3;  ay = -mu*x(2)/r^3;
    if b, ax = ax + sg*F/m*x(3)/v;  ay = ay + sg*F/m*x(4)/v; end
    d = [x(3); x(4); ax; ay];
end

function chk(txt, ok)
    if ok, fprintf('   [ OK ]  %s\n', txt); else, fprintf('   [FALHA] %s\n', txt); end
end

function s = ternario(c, a, b)
    if c, s = a; else, s = b; end
end