clear; clc; close all;

%% 1. PARÁMETROS DE ENTRADA Y GEOMETRÍA (MODELO v3 - BUSBARS)
Tamb      = 25;   % Temperatura ambiente de entrada [ºC]
N_vc      = 11;   % Número de volúmenes de control (subniveles en serie)
n_bus_sub = 11;   % Número de busbars inter-terminales por subnivel (6 + 5)
Tlim      = 60;   % Temperatura máxima admisible en la última busbar [ºC]

% Sección transversal de paso de aire (2 canalizaciones paralelas, igual que v2)
A_canal = (93*14 - 4*25 + pi*25) * 1e-6; % Área de un canal [m^2]

% Geometría de la busbar
% orientación respecto al flujo de aire: ranuras paralelas al flujo.
L_sub     = 20.2e-3; % Longitud de la busbar paralela al flujo [m]
W_bus     = 27.7e-3; % Anchura perpendicular al flujo [m]
e_bus     = 2.0e-3;  % Espesor del cobre [m]
w_ranura  = 1.2e-3;  % Anchura de cada ranura [m]
l_ranura  = 15.0e-3; % Longitud total de cada ranura (20.2 - 2*2.6) [m]
R_ext_bus = 0.0e-3;  % Radio exterior de esquinas [m] (ajustar si se mide en CATIA)

% Área superficial mojada de UNA busbar
A_ranura     = (l_ranura - w_ranura) * w_ranura + pi * (w_ranura/2)^2;
P_ranura     = 2 * (l_ranura - w_ranura) + pi * w_ranura;
A_esquinas   = (4 - pi) * R_ext_bus^2;
A_cara_plana = L_sub * W_bus - 2 * A_ranura - A_esquinas;
A_canto_ext  = (2 * (L_sub + W_bus) - (8 - 2*pi) * R_ext_bus) * e_bus;
A_canto_ran  = 2 * P_ranura * e_bus;

incluir_cantos   = true;  % true: incluye cantos exteriores + paredes ranuras
incluir_cara_inf = false; % false: cara inferior apoyada/soldada a tabs
A_bus_base = A_cara_plana * (1 + incluir_cara_inf) + ...
             incluir_cantos * (A_canto_ext + A_canto_ran);

factor_area = 1; % 1 = solo superficie real de cobre | >1 = incluir área efectiva de celda
A_conv_bus  = factor_area * A_bus_base;

% Opción de capa límite para placa plana: 'laminar_mixta' | 'turbulenta'
modo_bl = 'laminar_mixta';

% Potencia térmica disipada 
P_bus = 12;                  % Potencia conducida por busbar [W]
P_sub = n_bus_sub * P_bus;   % Potencia total del subnivel (11 * 12 = 132 W)
Pdis  = P_sub * ones(1, N_vc);
Ptot  = sum(Pdis);           % Potencia total del acumulador [W]

% Propiedades del aire a la entrada (Tamb)
[rho_amb, ~, ~, cp_amb] = consultar_tabla(Tamb);

% Cota mínima energética (límite ideal h -> inf)
Q_floor_s   = ((N_vc - 0.5) * P_sub) / (rho_amb * cp_amb * (Tlim - Tamb)); % [m^3/s]
Q_floor_min = Q_floor_s * 60;                                              % [m^3/min]

%% 2. BARRIDO DE CAUDALES (LOGSPACE, MATRICES 11 x N_Q SIN SOBRESCRIBIR)
% Techo amplio para encontrar cruce incluso con factor_area = 1 y P_bus = 12 W
Q_min_s   = 0.002;                    % [m^3/s] (~0.12 m^3/min)
Q_max_s   = max(0.5, 100 * Q_floor_s);% [m^3/s]
Q_vec     = logspace(log10(Q_min_s), log10(Q_max_s), 600);
Q_vec_min = Q_vec * 60;               % [m^3/min]
N_Q       = length(Q_vec);

% Matrices completas [N_vc x N_Q]: fila k = subnivel, columna i = caudal
Tin_mat  = zeros(N_vc, N_Q);
Tout_mat = zeros(N_vc, N_Q);
Tair_mat = zeros(N_vc, N_Q);
Tbus_mat = zeros(N_vc, N_Q);
h_mat    = zeros(N_vc, N_Q);
ReL_mat  = zeros(N_vc, N_Q);
NuL_mat  = zeros(N_vc, N_Q);
Pr_mat   = zeros(N_vc, N_Q);
v_mat    = zeros(N_vc, N_Q);

for i = 1:N_Q
    Q_in  = Q_vec(i);
    m_dot = rho_amb * Q_in; % Caudal másico constante [kg/s]

    Tin_mat(1, i) = Tamb;

    for k = 1:N_vc
        % Acotamos T en [0, 80] ºC solo al consultar tabla para evitar rho < 0
        T_in_tab = min(max(Tin_mat(k, i), 0), 80);
        [~, ~, ~, cp_in] = consultar_tabla(T_in_tab);

        % 1. Predicción de Tout y temperatura media local
        Tout_est = Tin_mat(k, i) + Pdis(k) / (m_dot * cp_in);
        Tair_est = 0.5 * (Tin_mat(k, i) + Tout_est);

        % 2. Propiedades del aire evaluadas a Tair_est
        T_est_tab = min(max(Tair_est, 0), 80);
        [rho_k, mu_k, k_k, cp_k] = consultar_tabla(T_est_tab);

        % 3. Corrección del balance energético del subnivel (11 busbars)
        Tout_mat(k, i) = Tin_mat(k, i) + Pdis(k) / (m_dot * cp_k);
        Tair_mat(k, i) = 0.5 * (Tin_mat(k, i) + Tout_mat(k, i));

        % 4. Coeficiente h por modelo de placa plana sobre 1 busbar (L_sub)
        [h_mat(k, i), ReL_mat(k, i), NuL_mat(k, i), Pr_mat(k, i)] = ...
            calcular_h_placa(m_dot, L_sub, A_canal, rho_k, mu_k, k_k, cp_k, modo_bl);

        % 5. Temperatura de 1 busbar representativa del subnivel k
        Tbus_mat(k, i) = Tair_mat(k, i) + P_bus / (h_mat(k, i) * A_conv_bus);
        v_mat(k, i)    = m_dot / (2 * rho_k * A_canal);

        % 6. Acoplamiento en serie con el siguiente subnivel
        if k < N_vc
            Tin_mat(k+1, i) = Tout_mat(k, i);
        end
    end
end

%% 3. PUNTO DE DISEÑO Y EXTRACCIÓN DEL PERFIL AXIAL (k = 1..11)
Tbus_11_vec = Tbus_mat(N_vc, :);
idx_ok = find(Tbus_11_vec <= Tlim, 1, 'first');

if isempty(idx_ok)
    error('Ningún caudal del rango cumple T_bus,11 <= %.1f ºC. Sube Q_max_s o factor_area.', Tlim);
end

if idx_ok > 1
    Q_req_s = interp1(Tbus_11_vec(idx_ok-1:idx_ok), Q_vec(idx_ok-1:idx_ok), Tlim);
else
    Q_req_s = Q_vec(idx_ok);
end
Q_req_min = Q_req_s * 60;
m_dot_req = rho_amb * Q_req_s;

% Extraemos los 11 valores en Q_req_s directamente desde las matrices guardadas
Tin_dis  = interp1(Q_vec, Tin_mat.',  Q_req_s).';
Tout_dis = interp1(Q_vec, Tout_mat.', Q_req_s).';
Tair_dis = interp1(Q_vec, Tair_mat.', Q_req_s).';
Tbus_dis = interp1(Q_vec, Tbus_mat.', Q_req_s).';
h_dis    = interp1(Q_vec, h_mat.',    Q_req_s).';
ReL_dis  = interp1(Q_vec, ReL_mat.',  Q_req_s).';
NuL_dis  = interp1(Q_vec, NuL_mat.',  Q_req_s).';
v_dis    = interp1(Q_vec, v_mat.',    Q_req_s).';

%% 4. RESULTADOS EN CONSOLA
fprintf('=================================================================\n');
fprintf('   RESUMEN MODELO v3 - BUSBARS (PLACA PLANA, %s)\n', upper(modo_bl));
fprintf('=================================================================\n');
fprintf('L_sub busbar:                     %.1f mm | Ancho: %.1f mm | Espesor: %.1f mm\n', ...
        L_sub*1e3, W_bus*1e3, e_bus*1e3);
fprintf('Área mojada 1 busbar (base):      %.2f mm^2 (factor_area = %g -> %.2f mm^2)\n', ...
        A_bus_base*1e6, factor_area, A_conv_bus*1e6);
fprintf('Potencia por busbar (P_bus):      %.2f W (Subnivel: %.1f W | Total: %.1f W)\n', ...
        P_bus, P_sub, Ptot);
fprintf('Caudal mínimo energético Q_floor: %.4f m^3/s (%.2f m^3/min)\n', Q_floor_s, Q_floor_min);
fprintf('Caudal requerido Q_req:           %.4f m^3/s (%.2f m^3/min)\n', Q_req_s, Q_req_min);
fprintf('Ratio Q_req / Q_floor:            %.2f\n', Q_req_s / Q_floor_s);
fprintf('Caudal másico (m_dot):            %.5f kg/s\n', m_dot_req);
fprintf('Velocidad en canal (in -> out):   %.2f -> %.2f m/s (Mach max ~ %.2f)\n', ...
        v_dis(1), v_dis(end), v_dis(end)/343);
fprintf('Reynolds Re_L (in -> out):        %.0f -> %.0f\n', ReL_dis(1), ReL_dis(end));
fprintf('Nusselt Nu_L (in -> out):         %.2f -> %.2f\n', NuL_dis(1), NuL_dis(end));
fprintf('Coeficiente h (in -> out):        %.2f -> %.2f W/(m^2*K)\n', h_dis(1), h_dis(end));
fprintf('Salto aire vs conv. en sub. 11:   dT_aire = %.2f ºC | dT_conv = %.2f ºC\n\n', ...
        Tair_dis(end) - Tamb, Tbus_dis(end) - Tair_dis(end));

if v_dis(end) > 100
    fprintf('AVISO FÍSICO: v_out = %.1f m/s (> 100 m/s, Mach > 0.3).\n', v_dis(end));
    fprintf('La hipótesis incompresible no es válida a esa velocidad: con factor_area = %g,\n', factor_area);
    fprintf('el área de una busbar es muy pequeña para evacuar %.1f W solo por convección.\n\n', P_bus);
end

Tabla_Subniveles = table((1:N_vc)', Tin_dis, Tout_dis, Tbus_dis, h_dis, ReL_dis, NuL_dis, v_dis, ...
    'VariableNames', {'Subnivel', 'T_air_in_C', 'T_air_out_C', 'T_bus_C', 'h_W_m2K', 'Re_L', 'Nu_L', 'Vel_m_s'});
disp(Tabla_Subniveles);

%% 5. GRÁFICAS
Q_plot_max = min(Q_vec_min(end), max(15, 1.35 * Q_req_min));

% --- FIGURA 1: Barrido térmico completo (11 busbars representativas) ---
figure('Name', '1. Barrido Térmico v3 (11 Subniveles)', 'Color', 'w');
colores = turbo(N_vc);
hold on;
for k = 1:N_vc
    grosor = 1.1;
    if k == 1 || k == N_vc
        grosor = 2.2;
    end
    plot(Q_vec_min, Tbus_mat(k, :), 'Color', colores(k, :), 'LineWidth', grosor, ...
         'DisplayName', sprintf('T_{bus,%d}', k));
end
plot(Q_vec_min, Tair_mat(N_vc, :), 'k--', 'LineWidth', 1.4, 'DisplayName', 'T_{aire,11} (Media aire)');
yline(Tlim, 'r-', 'LineWidth', 1.6, 'DisplayName', sprintf('Límite T_{lim} = %g ºC', Tlim));
plot(Q_req_min, Tlim, 'ko', 'MarkerFaceColor', 'g', 'MarkerSize', 8, ...
     'DisplayName', sprintf('Punto diseño (%.2f m^3/min)', Q_req_min));
xlim([0, Q_plot_max]);
ylim([Tamb - 2, Tlim + 45]);
grid on;
xlabel('Caudal volumétrico total de entrada Q [m^3/min]');
ylabel('Temperatura [ºC]');
title(sprintf('Barrido Placa Plana (P_{bus} = %.1f W, L_{sub} = %.1f mm, factor\\_area = %g)', ...
      P_bus, L_sub*1e3, factor_area));
legend('Location', 'northeastoutside');

% --- FIGURA 2: Evolución de Nu_L(Q) y h(Q) (placa plana) ---
figure('Name', '2. Placa Plana: Nu_L(Q) y h(Q)', 'Color', 'w');

subplot(2, 1, 1);
plot(Q_vec_min, NuL_mat(1, :), 'LineWidth', 2, 'DisplayName', 'Nu_{L,1} (Entrada)');
hold on;
plot(Q_vec_min, NuL_mat(N_vc, :), '--', 'LineWidth', 1.8, 'DisplayName', 'Nu_{L,11} (Salida)');
xline(Q_req_min, 'g-', 'LineWidth', 1.5, 'DisplayName', sprintf('Q_{req} = %.2f m^3/min', Q_req_min));
xlim([0, Q_plot_max]);
grid on;
ylabel('Número de Nusselt medio Nu_L [-]');
title(sprintf('Modelo de Placa Plana (%s) - L_{sub} = %.1f mm', strrep(modo_bl,'_',' '), L_sub*1e3));
legend('Location', 'southeast');

subplot(2, 1, 2);
plot(Q_vec_min, h_mat(1, :), 'LineWidth', 2, 'DisplayName', 'h_1 (Entrada)');
hold on;
plot(Q_vec_min, h_mat(N_vc, :), '--', 'LineWidth', 1.8, 'DisplayName', 'h_{11} (Salida)');
xline(Q_req_min, 'g-', 'LineWidth', 1.5, 'DisplayName', sprintf('Q_{req} = %.2f m^3/min', Q_req_min));
xlim([0, Q_plot_max]);
grid on;
xlabel('Caudal volumétrico total de entrada Q [m^3/min]');
ylabel('Coeficiente h [W/(m^2\cdotK)]');
legend('Location', 'southeast');

% --- FIGURA 3: Perfil axial subnivel a subnivel en el punto de diseño ---
figure('Name', '3. Perfil Axial Punto de Diseño v3', 'Color', 'w');
plot(1:N_vc, Tbus_dis, '-o', 'LineWidth', 2, 'Color', [0.85 0.33 0.10], ...
     'DisplayName', 'Temperatura busbar T_{bus}(k)');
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
title(sprintf('Perfil Axial v3 para Q_{req} = %.2f m^3/min', Q_req_min));
legend('Location', 'southeast');
