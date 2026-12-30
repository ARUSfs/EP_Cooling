clear; clc; close all;

%% 1. PARÁMETROS DE ENTRADA, GEOMETRÍA Y MASA TÉRMICA (MODELO v4 - PERFIL REAL)
Tamb      = 25;   % Temperatura ambiente de entrada e inicial [ºC]
N_vc      = 11;   % Número de volúmenes de control (subniveles en serie)
n_bus_sub = 12;   % Número de busbars por subnivel (6 + 5 + 2 medias busbars)
Tlim      = 60;   % Temperatura máxima admisible en la última busbar [ºC]

% Sección transversal de paso de aire (2 canalizaciones paralelas, igual que v3)
A_canal = (93*14 - 4*25 + pi*25) * 1e-6; % Área de un canal [m^2]

% Geometría de la busbar (ranuras paralelas al flujo)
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

factor_area = 1; % 1 = solo superficie real de cobre | >1 = incluir área efectiva
A_conv_bus  = factor_area * A_bus_base;

% Propiedades térmicas del cobre (1 busbar inter-terminales)
rho_Cu = 8960;                   % Densidad del cobre [kg/m^3]
cp_Cu  = 385;                    % Calor específico del cobre [J/(kg*K)]
V_bus  = A_cara_plana * e_bus;   % Volumen de 1 busbar [m^3] (ranuras pasantes)
m_bus  = rho_Cu * V_bus;         % Masa de 1 busbar [kg]
C_bus  = m_bus * cp_Cu;          % Capacidad calorífica de 1 busbar [J/K]

% Celdas: resistencia, conexión y masa térmica
R_celda = 2.5e-3;  % Resistencia interna de 1 celda [Ohm] (Design ART-26D)
n_par   = 2;       % Celdas en paralelo: 2 (busbar con 4 tabs) (ART-26D)

% false: solo se calienta el cobre (como hasta ahora, exagera los picos)
% true : la celda se calienta a la vez que la busbar (contacto térmico perfecto)
incluir_celda = false;
m_celda  = 0.123;   % Masa de 1 celda [kg] (Datasheet EP7560129VVP)
cp_celda = 1000;   % Calor específico [J/(kg*K] (SUPUESTO)
if incluir_celda
    % A cada busbar le tocan 2*n_par medias celdas = n_par celdas enteras
    C_bus = C_bus + n_par * m_celda * cp_celda;
end

% CAPA LÍMITE DE LA PLACA PLANA
% 'laminar_mixta' para aire uniforme sin turbulencia previa | 'turbulenta'
modo_bl = 'laminar_mixta';

% Caudal volumétrico FIJO de entrada para la simulación temporal
Q_in_min = 15.86;          % [m^3/min] (orden de Q_req v3 con P_bus = 6.125 W)
Q_in_s   = Q_in_min / 60; % [m^3/s]

% Potencia de referencia por busbar: P = R_celda * I^2 / n_par
I_ref = 70;                          % Corriente del fusible [A] (con n_par = 2 -> 6.125 W)
P_bus = R_celda * I_ref^2 / n_par;   % [W]
P_sub = n_bus_sub * P_bus;           % Potencia total del subnivel [W]

% Perfil temporal de potencia P_bus(t)
% 'escalon' : P_bus constante para validar convergencia contra v3 estacionaria
% 'pulso'   : pulso corto de prueba (4 s) para ver la amortiguación térmica
% 'real'    : pérdidas calculadas con la corriente medida o simulada del .mat
modo_perfil = 'real';

% Solo para 'real'. Pruebas disponibles:
%   FSG26_ACC1y2, FSG26_AUTOX, FSG26_AUTOX2y3, FSS26_ACC1, FSS26_ACC2,
%   ACC_SimePower, AUTOX_SimePower, Petada_Lavilla
%   (FSS26_AUTOX1 es una copia exacta de FSS26_ACC2: no usar)
archivo_mat = 'Fusible_data.mat';
prueba      = 'FSG26_AUTOX';
t_cola      = 60;   % [s] enfriamiento con I = 0 al terminar la prueba

switch lower(modo_perfil)
    case 'escalon'
        P_bus_fun = @(t) P_bus;
        t_end     = 300 * max(1, C_bus / 4); % [s] más largo si hay más inercia
        dt_max    = t_end / 150;             % [s] Paso máximo para ode45
        tol_rel   = 1e-6;
    case 'pulso'
        P_base      = 0.0;   % [W]
        P_pico      = P_bus; % [W]
        t_pulso_ini = 5.0;   % [s]
        t_pulso_fin = 9.0;   % [s] Más  parecido a acceleration
        P_bus_fun   = @(t) P_base + (P_pico - P_base) * (t >= t_pulso_ini & t <= t_pulso_fin);
        t_end       = 60;    % [s]
        dt_max      = 0.25;  % [s] Evita que ode45 salte por encima de un pulso corto
        tol_rel     = 1e-6;
    case 'real'
        perfil    = cargar_perfil_akku(archivo_mat, prueba, R_celda, n_par, t_cola);
        P_bus_fun = @(t) interp1(perfil.t, perfil.P, t, 'linear', 0);
        t_end     = perfil.t(end);
        dt_max    = 2 * perfil.dt; % [s] Para que ode45 no se salte ningún pico
        tol_rel   = 1e-4;          % El perfil tiene quiebros: 1e-6 sería lentísimo
    otherwise
        error('modo_perfil no reconocido. Usa ''escalon'', ''pulso'' o ''real''.');
end

% Propiedades del aire a la entrada (Tamb)
[rho_amb, ~, ~, ~] = consultar_tabla(Tamb);
m_dot = rho_amb * Q_in_s; % Caudal másico constante [kg/s]

% Agrupación de parámetros para pasar a la función de las EDOs
params.Tamb       = Tamb;
params.N_vc       = N_vc;
params.n_bus_sub  = n_bus_sub;
params.A_canal    = A_canal;
params.L_sub      = L_sub;
params.A_conv_bus = A_conv_bus;
params.modo_bl    = modo_bl;
params.rho_amb    = rho_amb;
params.C_bus      = C_bus;
params.P_bus_fun  = P_bus_fun;

%% 2. INTEGRACIÓN TEMPORAL CON ODE45 (11 ESTADOS)
T0    = Tamb * ones(N_vc, 1); % Condición inicial: todas las busbars a Tamb [ºC]
tspan = [0, t_end];
opts  = odeset('RelTol', tol_rel, 'AbsTol', tol_rel*1e-2, 'MaxStep', dt_max);

[t, Tbus_mat_t] = ode45(@(t, y) evaluar_subniveles(t, y, Q_in_s, params), tspan, T0, opts);

% Transponemos a [N_vc x N_t] para mantener fila = subnivel
Tbus_t = Tbus_mat_t.';
N_t    = length(t);

% Reconstrucción de variables auxiliares del aire en cada instante t
Tin_t   = zeros(N_vc, N_t);
Tout_t  = zeros(N_vc, N_t);
Tair_t  = zeros(N_vc, N_t);
Qconv_t = zeros(N_vc, N_t);
h_t     = zeros(N_vc, N_t);
ReL_t   = zeros(N_vc, N_t);
NuL_t   = zeros(N_vc, N_t);
v_t     = zeros(N_vc, N_t);

for i = 1:N_t
    [~, Tin_t(:, i), Tout_t(:, i), Tair_t(:, i), Qconv_t(:, i), ...
     h_t(:, i), ReL_t(:, i), NuL_t(:, i), v_t(:, i)] = ...
        evaluar_subniveles(t(i), Tbus_t(:, i), Q_in_s, params);
end

P_bus_vec = arrayfun(P_bus_fun, t);

% Comprobación de energía en la busbar 11: entra = sale al aire + se queda en el sólido
E_in    = trapz(t, P_bus_vec);
E_out   = trapz(t, Qconv_t(N_vc, :).');
E_solid = C_bus * (Tbus_t(N_vc, end) - Tamb);
err_E   = 100 * abs(E_in - E_out - E_solid) / E_in;   % [%]

%% 3. REFERENCIA ESTACIONARIA v3 (MISMO CAUDAL Q_in, P_bus CONSTANTE = REFERENCIA)
Tin_v3  = zeros(N_vc, 1);
Tout_v3 = zeros(N_vc, 1);
Tair_v3 = zeros(N_vc, 1);
Tbus_v3 = zeros(N_vc, 1);

Tin_v3(1) = Tamb;
for k = 1:N_vc
    T_in_lim = min(max(Tin_v3(k), 0), 80);
    [~, ~, ~, cp_in] = consultar_tabla(T_in_lim);

    Tout_v3(k) = Tin_v3(k) + P_sub / (m_dot * cp_in);
    Tair_v3(k) = 0.5 * (Tin_v3(k) + Tout_v3(k));

    T_air_lim = min(max(Tair_v3(k), 0), 80);
    [rho_k, mu_k, k_k, cp_k] = consultar_tabla(T_air_lim);

    [h_v3_k, ~, ~, ~] = calcular_h_placa(m_dot, L_sub, A_canal, rho_k, mu_k, k_k, cp_k, modo_bl);
    Tbus_v3(k) = Tair_v3(k) + P_bus / (h_v3_k * A_conv_bus);

    if k < N_vc
        Tin_v3(k+1) = Tout_v3(k);
    end
end

% Instante de temperatura máxima en el último subnivel (coincide con t_end en 'escalon')
[Tmax_11, idx_pico] = max(Tbus_t(N_vc, :));
t_pico = t(idx_pico);

%% 4. RESULTADOS EN CONSOLA
Tair_pico = Tair_t(end, idx_pico);
v_pico    = v_t(end, idx_pico);
[rho_out, ~, ~, ~] = consultar_tabla(min(max(Tair_pico, 0), 80));
q_din_out = 0.5 * rho_out * v_pico^2;                         % Presión dinámica salida [Pa]
a_out     = sqrt(1.4 * 287.05 * (Tair_pico + 273.15));        % Velocidad del sonido local [m/s]
tau_bus   = C_bus / (h_t(end, idx_pico) * A_conv_bus);        % Constante de tiempo térmica [s]

fprintf('=================================================================\n');
fprintf('   RESUMEN MODELO TRANSITORIO VERSION 1  (%s | %s)\n', upper(modo_bl), upper(modo_perfil));
fprintf('=================================================================\n');
fprintf('Masa y cap. térmica 1 busbar:     %.2f g | C_bus = %.3f J/K\n', m_bus*1e3, C_bus);
fprintf('Área mojada 1 busbar:             %.2f mm^2 (factor_area = %g -> %.2f mm^2)\n', ...
        A_bus_base*1e6, factor_area, A_conv_bus*1e6);
fprintf('Caudal fijo (Q_in):               %.4f m^3/s (%.2f m^3/min | m_dot = %.5f kg/s)\n', ...
        Q_in_s, Q_in_min, m_dot);
fprintf('Constante de tiempo tau (sub 11): %.1f s (duración t_end = %.1f s)\n', tau_bus, t_end);
fprintf('T_bus,11 máxima:                  %.2f ºC en t = %.2f s (ref. estac. v3: %.2f ºC)\n', ...
        Tmax_11, t_pico, Tbus_v3(end));
fprintf('Velocidad en canal (pico):        %.2f -> %.2f m/s (Mach ~ %.2f | q_din ~ %.0f Pa)\n', ...
        v_t(1, idx_pico), v_pico, v_pico/a_out, q_din_out);
fprintf('Coeficiente h (pico, in -> out):  %.2f -> %.2f W/(m^2*K)\n', ...
        h_t(1, idx_pico), h_t(end, idx_pico));

fprintf('Balance de energía (sub 11):      entra %.1f J | sale %.1f J | queda %.1f J (error %.2f %%)\n', ...
        E_in, E_out, E_solid, err_E);

if strcmpi(modo_perfil, 'real')
    fprintf('Prueba:                           %s (%.1f s + %.0f s de enfriamiento)\n', ...
            strrep(prueba, '_', ' '), perfil.duracion, t_cola);
    fprintf('Corriente del akku:               max %.1f A | RMS en el tiempo %.1f A\n', perfil.Imax, perfil.Irms);
    fprintf('Pérdidas por busbar:              max %.1f W | media %.2f W | energía %.0f J\n', ...
            max(perfil.P), perfil.Pmed, perfil.E);
    fprintf('Tiempo con T_bus,11 > %g ºC:       %.1f s\n', Tlim, trapz(t, double(Tbus_t(N_vc, :).' > Tlim)));
end

if strcmpi(modo_perfil, 'escalon')
    err_max_v3 = max(abs(Tbus_t(:, end) - Tbus_v3));
    fprintf('Validación vs. v3 en t_end:       error max = %.4f ºC\n\n', err_max_v3);
else
    fprintf('\n');
end

if v_pico > 100
    fprintf('AVISO FÍSICO: v_out = %.1f m/s (> 100 m/s, Mach > 0.3).\n', v_pico);
    fprintf('Hipótesis incompresible inválida para el caudal fijado.\n\n');
elseif q_din_out > 500
    fprintf('AVISO DISEÑO: q_din = %.0f Pa (v_out = %.1f m/s, solo carga dinámica sin pérdidas).\n', ...
            q_din_out, v_pico);
    fprintf('Difícil de mover con ventiladores axiales compactos.\n\n');
end

Tabla_Subniveles = table((1:N_vc)', Tin_t(:, idx_pico), Tout_t(:, idx_pico), ...
    Tbus_t(:, idx_pico), Tbus_v3, h_t(:, idx_pico), ReL_t(:, idx_pico), v_t(:, idx_pico), ...
    'VariableNames', {'Subnivel', 'T_air_in_C', 'T_air_out_C', 'T_bus_v4_C', ...
                      'T_bus_v3_C', 'h_W_m2K', 'Re_L', 'Vel_m_s'});
disp(Tabla_Subniveles);

%% 5. GRÁFICAS
% --- FIGURA 1: Evolución temporal T_bus (subniveles 1 a 11) ---
figure(1);
clf;
h_bus = plot(t, Tbus_t.');
hold on;
h_air = plot(t, Tair_t(N_vc, :), 'k--');
h_lim = plot([0, t_end], [Tlim, Tlim], 'r-');
hold off;
xlim([0, t_end]);
ylim([Tamb - 2, max(Tlim + 5, max(Tbus_t(:)) + 5)]);
grid on;
xlabel('Tiempo t [s]');
ylabel('Temperatura [C]');
nombre_caso = modo_perfil;
if strcmpi(modo_perfil, 'real'), nombre_caso = strrep(prueba, '_', ' '); end
title(sprintf('Transitorio v4 - Busbars 1 a 11 (Q = %.2f m^3/min, %s)', Q_in_min, nombre_caso));
legend([h_bus(1), h_bus(end), h_air, h_lim], ...
       {'T busbar 1 (entrada)', 'T busbar 11 (salida)', 'T aire 11', 'T lim'}, ...
       'Location', 'best');

% --- FIGURA 2: Efecto esponja térmica y comparación axial con v3 ---
figure(2);
clf;

subplot(2, 1, 1);
plot(t, P_bus_vec, 'k-', t, Qconv_t(1, :), 'b--', t, Qconv_t(N_vc, :), 'r--');
xlim([0, t_end]);
ylim([0, max(1, 1.15 * max([P_bus_vec(:); Qconv_t(:)]))]);
grid on;
ylabel('Potencia [W]');
title('Potencia entrante vs. evacuada por conveccion (1 busbar)');
legend('P busbar entrada', 'Q conv subnivel 1', 'Q conv subnivel 11', 'Location', 'best');

subplot(2, 1, 2);
plot(1:N_vc, Tbus_t(:, idx_pico), 'r-o', 1:N_vc, Tbus_v3, 'k--s', ...
     1:N_vc, Tout_t(:, idx_pico), 'b-^', 1:N_vc, Tin_t(:, idx_pico), 'c--v');
xlim([1, N_vc]);
ylim([Tamb - 2, max([Tlim + 5, max(Tbus_v3) + 3, max(Tbus_t(:, idx_pico)) + 3])]);
grid on;
xlabel('Subnivel k');
ylabel('Temperatura [C]');
title(sprintf('Perfil axial en t = %.2f s (pico) vs. estacionario v3', t_pico));
legend('T busbar v4 (pico)', 'T busbar v3 (estac.)', 'T aire salida', 'T aire entrada', ...
       'Location', 'west');

% --- FIGURA 3: corriente medida y pérdidas por busbar ---
if strcmpi(modo_perfil, 'real')
    figure(3);
    clf;
    subplot(2, 1, 1);
    plot(perfil.t, perfil.I, 'b-');
    grid on; xlim([0, t_end]);
    ylabel('I akku [A]');
    title(sprintf('%s: corriente y perdidas', nombre_caso));
    subplot(2, 1, 2);
    plot(perfil.t, perfil.P, 'r-', [0, perfil.duracion], perfil.Pmed*[1, 1], 'k--');
    grid on; xlim([0, t_end]);
    xlabel('Tiempo t [s]'); ylabel('P busbar [W]');
    legend('P(t)', 'P media', 'Location', 'best');
end

%% FUNCIÓN LOCAL: SISTEMA DE EDOs Y MODELO CUASI-ESTACIONARIO DEL AIRE
function [dTdt, Tin_k, Tout_k, Tair_k, Qconv_k, h_k, ReL_k, NuL_k, v_k] = ...
         evaluar_subniveles(t, Tbus, Q_in, params)

    N_vc   = params.N_vc;
    m_dot  = params.rho_amb * Q_in;
    P_in_t = params.P_bus_fun(t);

    dTdt    = zeros(N_vc, 1);
    Tin_k   = zeros(N_vc, 1);
    Tout_k  = zeros(N_vc, 1);
    Tair_k  = zeros(N_vc, 1);
    Qconv_k = zeros(N_vc, 1);
    h_k     = zeros(N_vc, 1);
    ReL_k   = zeros(N_vc, 1);
    NuL_k   = zeros(N_vc, 1);
    v_k     = zeros(N_vc, 1);

    T_in = params.Tamb;

    for k = 1:N_vc
        % Propiedades del aire evaluadas a la entrada del subnivel k (explícito)
        T_in_lim = min(max(T_in, 0), 80);
        [rho_k, mu_k, k_k, cp_k] = consultar_tabla(T_in_lim);

        % Coeficiente h por placa plana reutilizando calcular_h_placa.m
        [h_k(k), ReL_k(k), NuL_k(k), ~] = ...
            calcular_h_placa(m_dot, params.L_sub, params.A_canal, ...
                             rho_k, mu_k, k_k, cp_k, params.modo_bl);

        % Conductancia convectiva total del subnivel y salida exponencial del aire
        G_k   = params.n_bus_sub * h_k(k) * params.A_conv_bus;
        NTU_k = G_k / (m_dot * cp_k);
        T_out = Tbus(k) - (Tbus(k) - T_in) * exp(-NTU_k);

        % Calor cedido al aire por UNA busbar representativa y derivada temporal
        Q_conv_1bus = (m_dot * cp_k * (T_out - T_in)) / params.n_bus_sub;
        dTdt(k)     = (P_in_t - Q_conv_1bus) / params.C_bus;

        % Guardado de diagnósticos y acoplamiento en serie
        Tin_k(k)   = T_in;
        Tout_k(k)  = T_out;
        Tair_k(k)  = 0.5 * (T_in + T_out);
        Qconv_k(k) = Q_conv_1bus;
        v_k(k)     = m_dot / (2 * rho_k * params.A_canal);

        T_in = T_out;
    end
end
