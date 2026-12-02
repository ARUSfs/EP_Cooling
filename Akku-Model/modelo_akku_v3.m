clear; clc; close all;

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
usar_potencia_electrica = true; % true: cálculo Joule (I_rms^2 * R) | false: 420 W manual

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
    P_sub     = 420; % Valor de pico conservador de la v.2 [W]
end

Pdis = P_sub * ones(1, N_vc); % Potencia disipada en cada subnivel [W]
Ptot = sum(Pdis);             % Potencia total del acumulador [W]

% Área efectiva de convección
A_mega      = 0.01632; % Área plana de los 24 tabs por subnivel [m^2]
factor_area = 15;      % Multiplicador de área mojada (1 = solo tabs; subir tras medir en CATIA)
A_conv      = (A_mega * factor_area) * ones(1, N_vc);

% Propiedades del aire en la entrada (Tamb)
[rho_amb, mu_amb, k_amb, cp_amb] = consultar_tabla(Tamb);

% Caudales de referencia teóricos
Q0s         = 2 * Re0 * mu_amb * A_canal / (rho_amb * D_h);               % Caudal Re0 = 2300 [m^3/s]
Q0min       = Q0s * 60;                                                   % [m^3/min]
Q_floor_s   = ((N_vc - 0.5) * P_sub) / (rho_amb * cp_amb * (Tlim - Tamb));% Mínimo energético (h->inf) [m^3/s]
Q_floor_min = Q_floor_s * 60;                                             % [m^3/min]

%% 2. BARRIDO DE CAUDALES VOLUMÉTRICOS DE ENTRADA
Q_vec     = linspace(0.8 * Q_floor_s, 0.25, 300); % Vector de caudales totales a ensayar [m^3/s]
Q_vec_min = Q_vec * 60;                           % [m^3/min]
N_Q       = length(Q_vec);

Ttab_11 = zeros(1, N_Q);
Ttab_1  = zeros(1, N_Q);
Tair_11 = zeros(1, N_Q);
Re_in   = zeros(1, N_Q);
h_11    = zeros(1, N_Q);
v_max   = zeros(1, N_Q);

for i = 1:N_Q
    Q_in  = Q_vec(i);
    m_dot = rho_amb * Q_in; % Caudal másico constante en los 11 subniveles [kg/s]
    
    Tin  = zeros(1, N_vc);
    Tout = zeros(1, N_vc);
    Tair = zeros(1, N_vc);
    Ttab = zeros(1, N_vc);
    
    Tin(1) = Tamb;
    
    for k = 1:N_vc
        % Estimación inicial de Tout con cp a la entrada del subnivel
        [~, ~, ~, cp_in] = consultar_tabla(Tin(k));
        Tout_est = Tin(k) + Pdis(k) / (m_dot * cp_in);
        Tair_est = 0.5 * (Tin(k) + Tout_est);
        
        % Propiedades reales del aire a la temperatura media del subnivel k
        [rho_k, mu_k, k_k, cp_k] = consultar_tabla(Tair_est);
        
        % Balance energético exacto del subnivel k
        Tout(k) = Tin(k) + Pdis(k) / (m_dot * cp_k);
        Tair(k) = 0.5 * (Tin(k) + Tout(k));
        
        % Coeficiente de convección local h_k(m_dot, Tair_k)
        [h_k, Re_k, ~, ~] = calcular_h(m_dot, D_h, A_canal, mu_k, k_k, cp_k);
        
        % Temperatura del mega-tab k
        Ttab(k) = Tair(k) + Pdis(k) / (h_k * A_conv(k));
        
        if k == 1
            Re_in(i) = Re_k;
        end
        if k < N_vc
            Tin(k+1) = Tout(k);
        end
    end
    
    Ttab_1(i)  = Ttab(1);
    Ttab_11(i) = Ttab(N_vc);
    Tair_11(i) = Tair(N_vc);
    h_11(i)    = h_k;
    v_max(i)   = (m_dot / rho_k) / (2 * A_canal);
end

%% 3. BÚSQUEDA DEL PUNTO DE DISEÑO Y PERFIL AXIAL (k = 1..11)
idx_ok = find(Ttab_11 <= Tlim, 1, 'first');

if isempty(idx_ok)
    error('Con factor_area = %.1f, ningún caudal del rango cumple T_tab,11 <= %.1f ºC.', factor_area, Tlim);
end

% Interpolación lineal exacta del caudal que cumple T_tab,11 = Tlim
if idx_ok > 1
    Q_req_s = interp1(Ttab_11(idx_ok-1:idx_ok), Q_vec(idx_ok-1:idx_ok), Tlim);
else
    Q_req_s = Q_vec(idx_ok);
end
Q_req_min = Q_req_s * 60;
m_dot_req = rho_amb * Q_req_s;

% Evaluamos los 11 subniveles en ese caudal de diseño Q_req_s para guardar sus perfiles
Tin_dis  = zeros(1, N_vc);
Tout_dis = zeros(1, N_vc);
Tair_dis = zeros(1, N_vc);
Ttab_dis = zeros(1, N_vc);
h_dis    = zeros(1, N_vc);
Re_dis   = zeros(1, N_vc);
v_dis    = zeros(1, N_vc);

Tin_dis(1) = Tamb;

for k = 1:N_vc
    [~, ~, ~, cp_in] = consultar_tabla(Tin_dis(k));
    Tout_est = Tin_dis(k) + Pdis(k) / (m_dot_req * cp_in);
    Tair_est = 0.5 * (Tin_dis(k) + Tout_est);
    
    [rho_k, mu_k, k_k, cp_k] = consultar_tabla(Tair_est);
    Tout_dis(k) = Tin_dis(k) + Pdis(k) / (m_dot_req * cp_k);
    Tair_dis(k) = 0.5 * (Tin_dis(k) + Tout_dis(k));
    
    [h_dis(k), Re_dis(k), ~, ~] = calcular_h(m_dot_req, D_h, A_canal, mu_k, k_k, cp_k);
    Ttab_dis(k) = Tair_dis(k) + Pdis(k) / (h_dis(k) * A_conv(k));
    v_dis(k)    = (m_dot_req / rho_k) / (2 * A_canal);
    
    if k < N_vc
        Tin_dis(k+1) = Tout_dis(k);
    end
end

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
fprintf('Coeficiente h (in -> out):        %.2f -> %.2f W/(m^2*K)\n', h_dis(1), h_dis(end));
fprintf('Diferencia térmica entre tabs:    %.2f ºC (Tab 1: %.2f ºC -> Tab 11: %.2f ºC)\n\n', ...
        Ttab_dis(end) - Ttab_dis(1), Ttab_dis(1), Ttab_dis(end));

Tabla_Subniveles = table((1:N_vc)', Tin_dis', Tout_dis', Ttab_dis', h_dis', Re_dis', v_dis', ...
    'VariableNames', {'Subnivel', 'T_air_in_C', 'T_air_out_C', 'T_tab_C', 'h_W_m2K', 'Reynolds', 'Vel_m_s'});
disp(Tabla_Subniveles);

%% 5. GRÁFICAS
% --- FIGURA 1: Barrido de caudales ---
figure('Name', '1. Barrido de Caudales', 'Color', 'w');
plot(Q_vec_min, Ttab_11, 'LineWidth', 2, 'DisplayName', 'T_{tab,11} (Último subnivel)');
hold on;
plot(Q_vec_min, Ttab_1, '-.', 'LineWidth', 1.5, 'DisplayName', 'T_{tab,1} (Primer subnivel)');
plot(Q_vec_min, Tair_11, '--', 'LineWidth', 1.5, 'DisplayName', 'T_{aire,11} (Media aire)');
yline(Tlim, 'r-', 'LineWidth', 1.5, 'DisplayName', sprintf('Límite T_{lim} = %g ºC', Tlim));
plot(Q_req_min, Ttab_dis(end), 'ko', 'MarkerFaceColor', 'g', 'MarkerSize', 8, ...
     'DisplayName', sprintf('Punto diseño (%.2f m^3/min)', Q_req_min));
ylim([Tamb - 2, Tlim + 35]);
grid on;
xlabel('Caudal volumétrico total de entrada Q [m^3/min]');
ylabel('Temperatura [ºC]');
title(sprintf('Barrido Térmico (P_{sub} = %.1f W, factor_area = %g)', P_sub, factor_area));
legend('Location', 'northeast');

% --- FIGURA 2: Evolución subnivel a subnivel en el punto de diseño ---
figure('Name', '2. Perfil Axial Punto de Diseño', 'Color', 'w');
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