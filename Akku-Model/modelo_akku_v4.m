clear; clc; close all;
% CAMBIOS RESPECTO LA v3:
% - Almacenamiento completo: todo se guarda en matrices donde la fila k es
%   el subnivel y la columna i el caudal ensayado
% - Barrido adaptativo para que no falle al subir potencia
% - FIguras completas: la 1 es Ttab vs Q barrido. La 2 es Nu(Q) y h(Q) con
%   el salto en el cambio de régimen. La 3 no ha cambiado

%% 1. PARÁMETROS DE ENTRADA Y GEOMETRÍA
Re0  = 2300;        % Reynolds de referencia inicial
Tamb = 25;          % Temperatura ambiente de entrada [ºC]
N_vc = 11;          % Número de volúmenes de control
Tlim = 60;          % Temperatura máxima admisible en el último tab [ºC]

% Geometría de cada una de las 2 canalizaciones paralelas
A_canal  = (93*14 - 4*25 + pi*25) * 1e-6;         % Área transversal de un canal [m^2]
P_mojado = (2*(93-10) + 2*(14-10) + 10*pi) * 1e-3; % Perímetro mojado de un canal [m]
D_h      = 4 * A_canal / P_mojado;                 % Diámetro hidráulico [m]

% Reparto de potencia entre volúmenes
usar_potencia_electrica = true; % true: cálculo Joule (I_rms^2 * R) | false: potencia manual

if usar_potencia_electrica
    I_rms        = 104;         % Corriente eficaz del ciclo Endurance [A]
    R_cell       = 0.1 / 132;   % Resistencia interna por celda [Ohm]
    celdas_sub   = 12;          % 132 celdas / 11 subniveles
    n_paralelo   = 1;           % Configuración 132s1p
    R_busbar_sub = 0;           % Resistencia de busbars/uniones por subnivel [Ohm]
    
    P_celdas  = celdas_sub * (I_rms / n_paralelo)^2 * R_cell;
    P_busbars = (I_rms^2) * R_busbar_sub;
    P_sub     = P_celdas + P_busbars; % ~98.3 W por subnivel
else
    P_celdas  = 420;
    P_busbars = 0;
    P_sub     = 420; % Valor de pico conservador [W]
end

Pdis = P_sub * ones(1, N_vc); % Potencia disipada en cada subnivel [W]
Ptot = sum(Pdis);             % Potencia total del acumulador [W]

% Área efectiva de convección
A_mega      = 0.01632; % Área plana de los 24 tabs por subnivel [m^2]
factor_area = 15;      % Multiplicador de área mojada (1 = solo tabs; subir tras medir en CATIA)
A_conv      = (A_mega * factor_area) * ones(1, N_vc);

% Propiedades del aire en la entrada (Tamb)
[rho_amb, mu_amb, ~, cp_amb] = consultar_tabla(Tamb);

% Caudales de referencia teóricos
Q0s         = 2 * Re0 * mu_amb * A_canal / (rho_amb * D_h);                % Caudal Re0 = 2300 [m^3/s]
Q0min       = Q0s * 60;                                                    % [m^3/min]
Q_floor_s   = ((N_vc - 0.5) * P_sub) / (rho_amb * cp_amb * (Tlim - Tamb)); % Mínimo energético (h->inf) [m^3/s]
Q_floor_min = Q_floor_s * 60;                                              % [m^3/min]

%% 2. BARRIDO DE CAUDALES VOLUMÉTRICOS (SIN SOBRESCRIBIR DATOS)
% Dominio adaptativo: arranca en régimen laminar (0.25*Q0s) para ver los saltos de Nu
% y escala el límite superior con Q_floor_s para que nunca falle a potencias altas.
Q_min_s = 0.25 * Q0s;
Q_max_s = max(0.25, 4 * Q_floor_s);
Q_corte = min(0.03, 0.5 * Q_max_s); % Refinamiento en la zona laminar-transición

Q_vec     = unique([linspace(Q_min_s, Q_corte, 250), linspace(Q_corte, Q_max_s, 350)]); % malla no uniforme (más densa a bajas velocidades)
Q_vec_min = Q_vec * 60; % [m^3/min]
N_Q       = length(Q_vec);

% Matrices completas [N_vc x N_Q]: fila k = subnivel, columna i = caudal ensayado
Tin_mat  = zeros(N_vc, N_Q);
Tout_mat = zeros(N_vc, N_Q);
Tair_mat = zeros(N_vc, N_Q);
Ttab_mat = zeros(N_vc, N_Q);
h_mat    = zeros(N_vc, N_Q);
Re_mat   = zeros(N_vc, N_Q);
Nu_mat   = zeros(N_vc, N_Q);
Pr_mat   = zeros(N_vc, N_Q);
v_mat    = zeros(N_vc, N_Q);

for i = 1:N_Q
    Q_in  = Q_vec(i);
    m_dot = rho_amb * Q_in; % Caudal másico constante en los 11 subniveles [kg/s]
    
    Tin_mat(1, i) = Tamb;
    
    for k = 1:N_vc
        % 1. Predicción de Tout con cp a la entrada del subnivel k
        [~, ~, ~, cp_in] = consultar_tabla(Tin_mat(k, i));
        Tout_est = Tin_mat(k, i) + Pdis(k) / (m_dot * cp_in);
        Tair_est = 0.5 * (Tin_mat(k, i) + Tout_est);
        
        % 2. Propiedades reales del aire a la temperatura media del subnivel k
        [rho_k, mu_k, k_k, cp_k] = consultar_tabla(Tair_est);
        
        % 3. Corrección del balance energético del subnivel k
        Tout_mat(k, i) = Tin_mat(k, i) + Pdis(k) / (m_dot * cp_k);
        Tair_mat(k, i) = 0.5 * (Tin_mat(k, i) + Tout_mat(k, i));
        
        % 4. Coeficiente de convección y adimensionales locales
        [h_mat(k, i), Re_mat(k, i), Nu_mat(k, i), Pr_mat(k, i)] = ...
            calcular_h(m_dot, D_h, A_canal, mu_k, k_k, cp_k);
        
        % 5. Temperatura del mega-tab k y velocidad local en canal
        Ttab_mat(k, i) = Tair_mat(k, i) + Pdis(k) / (h_mat(k, i) * A_conv(k));
        v_mat(k, i)    = (m_dot / rho_k) / (2 * A_canal);
        
        % 6. Acoplamiento en serie con el siguiente subnivel
        if k < N_vc
            Tin_mat(k+1, i) = Tout_mat(k, i);
        end
    end
end

%% 3. BÚSQUEDA DEL PUNTO DE DISEÑO Y PERFIL AXIAL (k = 1..11)
Ttab_11_vec = Ttab_mat(N_vc, :);
idx_ok = find(Ttab_11_vec <= Tlim, 1, 'first');

if isempty(idx_ok)
    error('Con factor_area = %.1f y P_sub = %.1f W, ningún caudal cumple T_tab,11 <= %.1f ºC.', ...
          factor_area, P_sub, Tlim);
end

% Interpolación lineal exacta del caudal que cumple T_tab,11 = Tlim
if idx_ok > 1
    Q_req_s = interp1(Ttab_11_vec(idx_ok-1:idx_ok), Q_vec(idx_ok-1:idx_ok), Tlim);
else
    Q_req_s = Q_vec(idx_ok);
end
Q_req_min = Q_req_s * 60;
m_dot_req = rho_amb * Q_req_s;

% Extraemos los perfiles axiales completos en Q_req_s directamente desde las matrices
Tin_dis  = interp1(Q_vec, Tin_mat.',  Q_req_s).';
Tout_dis = interp1(Q_vec, Tout_mat.', Q_req_s).';
Tair_dis = interp1(Q_vec, Tair_mat.', Q_req_s).';
Ttab_dis = interp1(Q_vec, Ttab_mat.', Q_req_s).';
h_dis    = interp1(Q_vec, h_mat.',    Q_req_s).';
Re_dis   = interp1(Q_vec, Re_mat.',   Q_req_s).';
Nu_dis   = interp1(Q_vec, Nu_mat.',   Q_req_s).';
v_dis    = interp1(Q_vec, v_mat.',    Q_req_s).';

%% 4. RESULTADOS EN CONSOLA Y TABLA POR SUBNIVEL
fprintf('=================================================================\n');
fprintf('         RESUMEN DE RESULTADOS - REFRIGERACIÓN AKKU (1D)\n');
fprintf('=================================================================\n');
fprintf('Potencia por subnivel (P_sub):    %.2f W (Total AKKU: %.1f W)\n', P_sub, Ptot);
fprintf('Caudal mínimo energético (h->inf):%.4f m^3/s (%.2f m^3/min)\n', Q_floor_s, Q_floor_min);
fprintf('Caudal mínimo necesario (Q_req):  %.4f m^3/s (%.2f m^3/min)\n', Q_req_s, Q_req_min);
fprintf('Ratio Q_req / Q_floor:            %.2f\n', Q_req_s / Q_floor_s);
fprintf('Caudal másico (m_dot):            %.5f kg/s\n', m_dot_req);
fprintf('Velocidad en canal (in -> out):   %.2f -> %.2f m/s\n', v_dis(1), v_dis(end));
fprintf('Reynolds (in -> out):             %.0f -> %.0f\n', Re_dis(1), Re_dis(end));
fprintf('Nusselt (in -> out):              %.2f -> %.2f\n', Nu_dis(1), Nu_dis(end));
fprintf('Coeficiente h (in -> out):        %.2f -> %.2f W/(m^2*K)\n', h_dis(1), h_dis(end));
fprintf('Diferencia térmica entre tabs:    %.2f ºC (Tab 1: %.2f ºC -> Tab 11: %.2f ºC)\n\n', ...
        Ttab_dis(end) - Ttab_dis(1), Ttab_dis(1), Ttab_dis(end));

Tabla_Subniveles = table((1:N_vc)', Tin_dis, Tout_dis, Ttab_dis, h_dis, Re_dis, Nu_dis, v_dis, ...
    'VariableNames', {'Subnivel', 'T_air_in_C', 'T_air_out_C', 'T_tab_C', 'h_W_m2K', 'Reynolds', 'Nusselt', 'Vel_m_s'});
disp(Tabla_Subniveles);

%% 5. GRÁFICAS
% --- FIGURA 1: Barrido térmico completo (los 11 mega-tabs) ---
figure('Name', '1. Barrido Térmico (11 Subniveles)', 'Color', 'w');
colores = turbo(N_vc);
hold on;
for k = 1:N_vc
    grosor = 1.1;
    if k == 1 || k == N_vc
        grosor = 2.2;
    end
    plot(Q_vec_min, Ttab_mat(k, :), 'Color', colores(k, :), 'LineWidth', grosor, ...
         'DisplayName', sprintf('T_{tab,%d}', k));
end
plot(Q_vec_min, Tair_mat(N_vc, :), 'k--', 'LineWidth', 1.4, 'DisplayName', 'T_{aire,11} (Media aire)');
yline(Tlim, 'r-', 'LineWidth', 1.6, 'DisplayName', sprintf('Límite T_{lim} = %g ºC', Tlim));
plot(Q_req_min, Tlim, 'ko', 'MarkerFaceColor', 'g', 'MarkerSize', 8, ...
     'DisplayName', sprintf('Punto diseño (%.2f m^3/min)', Q_req_min));
ylim([Tamb - 2, Tlim + 45]);
xlim([0, Q_vec_min(end)]);
grid on;
xlabel('Caudal volumétrico total de entrada Q [m^3/min]');
ylabel('Temperatura [ºC]');
title(sprintf('Barrido Térmico Completo (P_{sub} = %.1f W, factor\\_area = %g)', P_sub, factor_area));
legend('Location', 'northeastoutside');

% --- FIGURA 2: Saltos de régimen en Nusselt y h(Q) ---
Q_Re2300_min = Q0min;
Q_Re3000_min = Q0min * (3000 / 2300);
Q_zoom_max   = max(1.3 * Q_req_min, 2.5 * Q_Re3000_min);

figure('Name', '2. Regímenes de Flujo: Nu(Q) y h(Q)', 'Color', 'w');

subplot(2, 1, 1);
plot(Q_vec_min, Nu_mat(1, :), 'LineWidth', 2, 'DisplayName', 'Nu_1 (Subnivel 1 - entrada)');
hold on;
plot(Q_vec_min, Nu_mat(N_vc, :), '--', 'LineWidth', 1.8, 'DisplayName', 'Nu_{11} (Subnivel 11 - salida)');
xline(Q_Re2300_min, ':k', 'LineWidth', 1.3, 'DisplayName', 'Re = 2300 (Fin laminar)');
xline(Q_Re3000_min, '-.k', 'LineWidth', 1.3, 'DisplayName', 'Re = 3000 (Inicio Gnielinski)');
xline(Q_req_min, 'g-', 'LineWidth', 1.5, 'DisplayName', sprintf('Q_{req} = %.2f m^3/min', Q_req_min));
xlim([0, Q_zoom_max]);
grid on;
ylabel('Número de Nusselt Nu [-]');
title('Transición de Regímenes Fluidodinámicos: Laminar \rightarrow Transición \rightarrow Turbulento');
legend('Location', 'southeast');

subplot(2, 1, 2);
plot(Q_vec_min, h_mat(1, :), 'LineWidth', 2, 'DisplayName', 'h_1 (Subnivel 1 - entrada)');
hold on;
plot(Q_vec_min, h_mat(N_vc, :), '--', 'LineWidth', 1.8, 'DisplayName', 'h_{11} (Subnivel 11 - salida)');
xline(Q_Re2300_min, ':k', 'LineWidth', 1.3, 'HandleVisibility', 'off');
xline(Q_Re3000_min, '-.k', 'LineWidth', 1.3, 'HandleVisibility', 'off');
xline(Q_req_min, 'g-', 'LineWidth', 1.5, 'DisplayName', sprintf('Q_{req} = %.2f m^3/min', Q_req_min));
xlim([0, Q_zoom_max]);
grid on;
xlabel('Caudal volumétrico total de entrada Q [m^3/min]');
ylabel('Coeficiente h [W/(m^2\cdotK)]');
legend('Location', 'southeast');

% --- FIGURA 3: Evolución axial subnivel a subnivel en el punto de diseño ---
figure('Name', '3. Perfil Axial Punto de Diseño', 'Color', 'w');
plot(1:N_vc, Ttab_dis, '-o', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], ...
     'DisplayName', 'Temperatura mega-tab T_{tab}(k)');
hold on;
plot(1:N_vc, Tout_dis, '-s', 'LineWidth', 1.8, 'Color', [0.00 0.45 0.74], ...
     'DisplayName', 'Temperatura aire salida T_{out}(k)');
plot(1:N_vc, Tin_dis, '--^', 'LineWidth', 1.4, 'Color', [0.30 0.75 0.93], ...
     'DisplayName', 'Temperatura aire entrada T_{in}(k)');
yline(Tlim, 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('Límite T_{lim} = %g ºC', Tlim));
grid on;
xlim([1, N_vc]);
ylim([Tamb - 2, Tlim + 5]);
xlabel('Subnivel k (1 = entrada aire, 11 = salida aire)');
ylabel('Temperatura [ºC]');
title(sprintf('Perfil Axial de Temperaturas para Q_{req} = %.2f m^3/min', Q_req_min));
legend('Location', 'southeast');