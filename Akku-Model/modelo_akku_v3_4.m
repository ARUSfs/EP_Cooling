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

% CAPA LÍMITE DE LA PLACA PLANA
% 'laminar_mixta' para aire uniforme sin turbulencia previa. MÁS CONSERVADOR 
% 'turbulenta'
modo_bl = 'laminar_mixta';

% Potencia térmica disipada 
P_bus = 6.125;                  % Potencia conducida por busbar [W]
P_sub = n_bus_sub * P_bus;   % Potencia total del subnivel 
Pdis  = P_sub * ones(1, N_vc);
Ptot  = sum(Pdis);           % Potencia total del acumulador [W]

% Propiedades del aire a la entrada (Tamb)
[rho_amb, ~, ~, cp_amb] = consultar_tabla(Tamb);

% Cota mínima energética (límite ideal h -> inf)
Q_floor_s   = ((N_vc - 0.5) * P_sub) / (rho_amb * cp_amb * (Tlim - Tamb)); % [m^3/s]
Q_floor_min = Q_floor_s * 60;                                              % [m^3/min]

%% 2. BARRIDO DE CAUDALES (LOGSPACE, MATRICES 11 x N_Q)
% Techo amplio para encontrar solucion incluso con factor_area = 1 y P_bus = 6.125 W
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
        % 1. cp a la entrada del subnivel k
        T_in_lim = min(max(Tin_mat(k, i), 0), 80); % para que al interpolar no salga rho<0. Sin gran importancia
        [~, ~, ~, cp_in] = consultar_tabla(T_in_lim);
        
        % 2. Cálculo de Tout y Tair con cp_in 
        Tout_mat(k, i) = Tin_mat(k, i) + Pdis(k) / (m_dot * cp_in);
        Tair_mat(k, i) = 0.5 * (Tin_mat(k, i) + Tout_mat(k, i));
        
        % 3. Consulta de propiedades del aire a la temperatura media Tair_mat
        T_air_lim = min(max(Tair_mat(k, i), 0), 80);
        [rho_k, mu_k, k_k, cp_k] = consultar_tabla(T_air_lim);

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
% Seleccionamos la ultima busbar (en todos los caudales)
Tbus_11_vec = Tbus_mat(N_vc, :);

% Buscamos el índice de la primera temperatura que cumple el limite
idx_ok = find(Tbus_11_vec <= Tlim, 1, 'first');

if isempty(idx_ok)
    error('Ningún caudal del rango cumple T_bus,11 <= %.1f ºC. Sube Q_max_s o factor_area.', Tlim);
end

if idx_ok > 1 % se interpola para que sea más exacto 
    Q_req_s = interp1(Tbus_11_vec(idx_ok-1:idx_ok), Q_vec(idx_ok-1:idx_ok), Tlim);
else
    Q_req_s = Q_vec(idx_ok); % caso en el que el primer caudal ya cumpla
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
[rho_out, ~, ~, ~] = consultar_tabla(min(max(Tair_dis(end), 0), 80));
q_din_out = 0.5 * rho_out * v_dis(end)^2;                  % Presión dinámica en salida [Pa]
a_out     = sqrt(1.4 * 287.05 * (Tair_dis(end) + 273.15)); % Vel. sonido local [m/s]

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
fprintf('Velocidad en canal (in -> out):   %.2f -> %.2f m/s (Mach ~ %.2f | q_din ~ %.0f Pa)\n', ...
        v_dis(1), v_dis(end), v_dis(end)/a_out, q_din_out);
fprintf('Reynolds Re_L (in -> out):        %.0f -> %.0f\n', ReL_dis(1), ReL_dis(end));
fprintf('Nusselt Nu_L (in -> out):         %.2f -> %.2f\n', NuL_dis(1), NuL_dis(end));
fprintf('Coeficiente h (in -> out):        %.2f -> %.2f W/(m^2*K)\n', h_dis(1), h_dis(end));
fprintf('Salto aire vs conv. en sub. 11:   dT_aire = %.2f ºC | dT_conv = %.2f ºC\n\n', ...
        Tair_dis(end) - Tamb, Tbus_dis(end) - Tair_dis(end));

if v_dis(end) > 100
    fprintf('AVISO FÍSICO: v_out = %.1f m/s (> 100 m/s, Mach > 0.3).\n', v_dis(end));
    fprintf('Hipótesis incompresible inválida: área insuficiente para evacuar %.2f W (factor_area = %g).\n\n', ...
            P_bus, factor_area); % Cambiar P_bus por P_bus_conv cuando añadas f_bus
elseif q_din_out > 500
    fprintf('AVISO DISEÑO: q_din = %.0f Pa (v_out = %.1f m/s, solo carga dinámica sin pérdidas).\n', ...
            q_din_out, v_dis(end));
    fprintf('Difícil de mover con ventiladores axiales compactos: revisa f_bus o factor_area.\n\n');
end

Tabla_Subniveles = table((1:N_vc)', Tin_dis, Tout_dis, Tbus_dis, h_dis, ReL_dis, NuL_dis, v_dis, ...
    'VariableNames', {'Subnivel', 'T_air_in_C', 'T_air_out_C', 'T_bus_C', 'h_W_m2K', 'Re_L', 'Nu_L', 'Vel_m_s'});
disp(Tabla_Subniveles);

%% 5. GRÁFICAS 
% Como el logspace llega muy lejos, graficamos solo la zona interesante
Q_plot_max = min(Q_vec_min(end), max(15, 1.35 * Q_req_min));

% Figura 1: Barrido térmico (los 11 subniveles)
figure(1);
clf;
h_bus   = plot(Q_vec_min, Tbus_mat.');
hold on;
h_air   = plot(Q_vec_min, Tair_mat(N_vc, :), 'k--');
h_lim   = plot([0, Q_plot_max], [Tlim, Tlim], 'r-');
h_floor = plot([Q_floor_min, Q_floor_min], [Tamb - 2, Tlim + 45], 'm--');
h_req   = plot(Q_req_min, Tlim, 'go', 'MarkerSize', 8);
hold off;
xlim([0, Q_plot_max]);
ylim([Tamb - 2, Tlim + 45]);
grid on;
xlabel('Caudal Q [m^3/min]');
ylabel('Temperatura [C]');
title('Barrido termico v3 - Busbars (subniveles 1 a 11)');
legend([h_bus(1), h_bus(end), h_air, h_lim, h_floor, h_req], ...
       {'T busbar 1 (entrada)', 'T busbar 11 (salida)', 'T aire 11', 'T lim', 'Q floor', 'Q req'}, ...
       'Location', 'northeast');

% --- FIGURA 2: Evolución de Nu_L(Q) y h(Q) (placa plana) ---
figure(2);
clf;

Nu_top = 1.05 * max(NuL_mat(1, Q_vec_min <= Q_plot_max));
subplot(2, 1, 1);
plot(Q_vec_min, NuL_mat(1, :), 'b-', Q_vec_min, NuL_mat(N_vc, :), 'r--');
hold on;
plot([Q_req_min, Q_req_min], [0, Nu_top], 'g--');
hold off;
xlim([0, Q_plot_max]);
ylim([0, Nu_top]);
grid on;
ylabel('NuL');
title('Numero de Nusselt medio (subniveles 1 y 11)');
legend('NuL entrada (1)', 'NuL salida (11)', 'Q req', 'Location', 'northwest');

h_top = 1.05 * max(h_mat(N_vc, Q_vec_min <= Q_plot_max));
subplot(2, 1, 2);
plot(Q_vec_min, h_mat(1, :), 'b-', Q_vec_min, h_mat(N_vc, :), 'r--');
hold on;
plot([Q_req_min, Q_req_min], [0, h_top], 'g--');
hold off;
xlim([0, Q_plot_max]);
ylim([0, h_top]);
grid on;
xlabel('Caudal Q [m^3/min]');
ylabel('h [W/(m^2 K)]');
title('Coeficiente de conveccion h (subniveles 1 y 11)');
legend('h entrada (1)', 'h salida (11)', 'Q req', 'Location', 'northwest');

% --- FIGURA 3: Perfil axial subnivel a subnivel en el punto de diseño ---
figure(3);
clf;
plot(1:N_vc, Tbus_dis, 'r-o', 1:N_vc, Tout_dis, 'b-s', 1:N_vc, Tin_dis, 'c--^');
hold on;
plot([1, N_vc], [Tlim, Tlim], 'k--');
hold off;
xlim([1, N_vc]);
ylim([Tamb - 2, Tlim + 5]);
grid on;
xlabel('Subnivel k');
ylabel('Temperatura [C]');
title('Perfil axial en Q req');
legend('T busbar', 'T aire salida', 'T aire entrada', 'T lim', 'Location', 'west');