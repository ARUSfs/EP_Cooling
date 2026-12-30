clear; clc; close all;
%  Se quiere comparar el modelo con los logs de FSG26 
% y ajustar factor_h hasta que la última busbar se parezca a la temperatura real.

%% 1. CARGA DE DATOS DEL LOG
load('AutocrossFSG26.mat');                % estructura "data", con los nombres de calibraciones.csv
tiempo     = double(data.tiempo);           % [s]
I_akku     = double(data.current);          % [A]  (-) descarga, (+) regeneración
T_medida   = double(data.tempBat);          % [ºC] temperatura de batería del BMS 
ventilador = double(data.akku_fan_active);  % 0 = apagado | 1 = encendido

%% 2. LO QUE SE TOCA
factor_h = 0.57;     % h_real = factor_h * h_placa
Q_in_min = 1.33;     % [m^3/min] caudal del año pasado     
Tamb     = 30;       % [ºC] ¿temperatura aquel día? (depende de la hora)        

%% 3. CELDAS
n_par    = 1;        % 1 para el coche del 26, 2 para el 27
R_celda  = 2.5e-3;   % [Ohm] (Design del 26, valor más restrictivo)
m_celda  = 0.120;    % [kg]
cp_celda = 1000;     % [J/(kg*K)]

%% 4. GEOMETRÍA (la del 27)
N_vc    = 11;                                  % subniveles en serie
n_bus   = 12;                                  % 11 busbars + 2 a la mitad
A_canal = (93*14 - 4*25 + pi*25) * 1e-6;       % [m^2]
L_sub   = 20.2e-3;                             % [m]
A_bus   = 841.2e-6;                            % [m^2]
C_cobre = 3.6;                                 % [J/K]
C       = C_cobre + n_par * m_celda * cp_celda; % inercia termica busbar + celdas que le tocan [J/K]

%% 5. TRANSITORIO
% pérdidas por busbar [W]
P_bus = R_celda * I_akku.^2 / n_par;        

% Interpolación para que ode45 reciba un valor en cualquier instante
P_fun = @(t) interp1(tiempo, P_bus, t, 'linear', 'extrap');
V_fun = @(t) interp1(tiempo, ventilador, t, 'nearest', 'extrap'); % sin ventilador, h = 0
m_dot = consultar_tabla(Tamb) * Q_in_min / 60; % [kg/s]

% ODE45: condiciones iniciales y opts
T0   = T_medida(1) * ones(N_vc, 1); 
opts = odeset('RelTol', 1e-3, 'AbsTol', 1e-2, 'MaxStep', 1);
[t, T_bus] = ode45(@(t, T) subniveles(t, T, P_fun, m_dot, Tamb, N_vc, n_bus, ...
                   L_sub, A_canal, A_bus, C, factor_h*V_fun(t)), [tiempo(1) tiempo(end)], T0, opts);

%% 6. COMPARACIÓN CON LA REALIDAD
% ¿cuanto se parece la temperatura del modelo a la que se midió en el coche?
% Se comparan dos medidas: tempBat (la más caliente?) y la última busbar segun el modelo

T_modelo = interp1(t, T_bus(:, N_vc), tiempo); % última busbar en los instantes del log.
error_medio = sqrt(mean((T_modelo - T_medida).^2)); % diferencia entre las dos temperaturas

fprintf('factor_h = %.2f | T max modelo = %.1f ºC | T max medida = %.1f ºC | error medio = %.2f ºC\n', ...
        factor_h, max(T_modelo), max(T_medida), error_medio);

figure(1);
plot(tiempo, T_medida, 'k-', tiempo, T_modelo, 'r-', [tiempo(1) tiempo(end)], [60 60], 'r--');
grid on; xlabel('Tiempo [s]'); ylabel('Temperatura [C]');
legend('Medida (tempBat)', 'Modelo (busbar 11)', 'Limite', 'Location', 'southeast');
title(sprintf('Endurance/Autocross FSG26: factor h = %.2f, Q = %.2f m^3/min', factor_h, Q_in_min));

figure(2);
subplot(2,1,1); plot(tiempo, -I_akku); grid on; ylabel('I descarga [A]');
subplot(2,1,2); plot(tiempo, P_bus);  grid on; ylabel('P busbar [W]'); xlabel('Tiempo [s]');

%% FUNCIÓN LOCAL: ecuación diferencial dT/dt de las 11 busbars
% es la física del modelo: ecuaciones y balances

function dTdt = subniveles(t, T, P_fun, m_dot, Tamb, N_vc, n_bus, L_sub, A_canal, A_bus, C, factor_h)
    dTdt = zeros(N_vc, 1);
    P    = P_fun(t);
    T_in = Tamb;
    for k = 1:N_vc
        
        [rho, mu, k_aire, cp] = consultar_tabla(T_in); % propiedades del aire al entrar al subnivel
        
        h     = factor_h * calcular_h_placa(m_dot, L_sub, A_canal, rho, mu, k_aire, cp); 
        NTU   = n_bus * h * A_bus / (m_dot * cp);        % Conductancia convectiva total del subnivel % (argumento de la exponencial)
        T_out = T(k) - (T(k) - T_in) * exp(-NTU);        % aire a la salida del subnivel. T(k) es la temperatura de la busbar k

        Q_aire = m_dot * cp * (T_out - T_in) / n_bus;    % calor que se lleva de 1 busbar
        dTdt(k) = (P - Q_aire) / C;                      % EDO resultante
        T_in = T_out;                                    % entra en el siguiente
    end
end