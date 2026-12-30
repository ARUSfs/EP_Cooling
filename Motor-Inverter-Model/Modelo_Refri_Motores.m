%% MODELO DE REFRIGERACIÓN MOTORES ART26 


clear;clc;close all;

%% Parámetros de entrada
ruta = fullfile(pwd, 'Matrices de datos');
addpath(ruta);
load('AutoX.mat','tiempo','loss_motor_FL','loss_motor_FR','loss_motor_RR','loss_motor_RL');
load('AutoX.mat','Temp_m_FL','Temp_m_FR','Temp_m_RL','Temp_m_RR','Estado_Bomba','Estado_ventilador');
load('Bomb_curve.mat','Q_bomb','H_bomb');
[tiempo, idxu] = unique(tiempo, 'stable');
tiempo = double(tiempo);                          

loss_motor_FL = 1.4*loss_motor_FL(idxu);
loss_motor_FR = 1.4*loss_motor_FR(idxu);
loss_motor_RL = 1.4*loss_motor_RL(idxu);
loss_motor_RR = 1.4*loss_motor_RR(idxu);

Temp_FL = Temp_m_FL(idxu);
Temp_FR = Temp_m_FR(idxu);
Temp_RL = Temp_m_RL(idxu);
Temp_RR = Temp_m_RR(idxu);

Estado_Bomba      = double(Estado_Bomba(idxu));      
Estado_ventilador = double(Estado_ventilador(idxu)); 

Q_nom_LPM=4.47;
Q_LPM = Q_nom_LPM * Estado_Bomba;
Q_m3s=Q_LPM*1e-3/60;

%% Parámetros del agua

rho=1000;
cp_w=4180;
T_amb=37; %Acceleration FSG
mdot=rho*Q_m3s;

%% Parámetros del aire

mdot_air_nom = 0.0768;                      % [kg/s]
mdot_air     = mdot_air_nom * Estado_Bomba; % [kg/s] (0 cuando Estado_Bomba = 0)
cp_air       = 1005;                        % [J/kgK]


%% GEOMETRÍA DEL MOTOR

D_ext_motor = 95.9 * 10^-3; %mm
% D_int_estator = 50 * 10^-3; %mm(Es una estimación)
L_motor = 110 * 10^-3; %mm

%% GEOMETRÍA DEL SERPENTÍN

Di=48.95e-3;    %m
Do=58.95e-3;    %m
Dm=0.5*(Di+Do); %m
L_serp=2.0;     %m
Dh=Di;

As_serp=0.085;
V_serp=1.507e-4;
m_w_serp=0.151;

%% RADIADOR

% A_rad=0.71561527033;    %Son los datos nuevos
% h_rad=1383;             %por ahora se deja parado
% V_rad=0.000176;
% m_w_rad=rho*V_rad;

A_rad=0.03776;
h_rad=1383;   
V_rad=0.000287;
m_w_rad=rho*V_rad;

%% MOTORES

m_motor=3.55;
cp_motor=500;
C_th_motor = 1820;  
R_motor = 0.0651;  %0.0651

%% SERPENTÍN

m_serp_metal=0.633;          % [kg] 
cp_serp_metal=900;          % [J/kg/K] 
C_th_serp=m_serp_metal*cp_serp_metal;

% R_serp = (4.869 * 10^-4) * (mdot)^(-0.5613); %[1/W]  %Voy a meterla
% dentro de la función para que me calcule según el tiempo

%% PASTA TÉRMICA motor-serpentín

k_paste=2;                  % [W/m/K]
e_paste=135e-6;             % [m]
D_paste = D_ext_motor + 2*e_paste;
R_paste = (log(D_paste/D_ext_motor))/(2*pi*k_paste*L_motor);
C_th_paste = 10.1;

fprintf('k/e=%.2f/%.0fum\n', k_paste, e_paste*1e6);

%% SIN PASTA TÉRMICA

k_paste_mala = 0.074;
R_paste_mala = (log(D_paste/D_ext_motor))/(2*pi*k_paste_mala*L_motor);
C_th_paste_mala = 1;

%% CONVECCIÓN serpentín-agua 

h_sw=1575;                % [W/m^2/K] Ya no se usaría

%% PÉRDIDAS DE LOS MOTORES

% P_FL_fun=@(t)interp1(tiempo,loss_motor_FL,t,'linear','extrap');
% P_FR_fun=@(t)interp1(tiempo,loss_motor_FR,t,'linear','extrap');
% P_RR_fun=@(t)interp1(tiempo,loss_motor_RR,t,'linear','extrap');
% P_RL_fun=@(t)interp1(tiempo,loss_motor_RL,t,'linear','extrap');

P_FL_fun = griddedInterpolant(tiempo, loss_motor_FL, 'linear', 'nearest');
P_FR_fun = griddedInterpolant(tiempo, loss_motor_FR, 'linear', 'nearest');
P_RR_fun = griddedInterpolant(tiempo, loss_motor_RR, 'linear', 'nearest');
P_RL_fun = griddedInterpolant(tiempo, loss_motor_RL, 'linear', 'nearest');

mdot_fun = griddedInterpolant(tiempo, mdot, 'linear', 'nearest');
mdot_air_fun = griddedInterpolant(tiempo, mdot_air, 'linear', 'nearest');
% mdot_air_fun = @(t) mdot_air * ones(size(t));

%% Curva de la bomba

H_atQ = interp1(Q_bomb, H_bomb, Q_LPM, 'linear', 'extrap') .* (Estado_Bomba > 0);
DeltaP_bomb = rho * 9.81 * H_atQ;
DeltaP_bomb_bar = DeltaP_bomb / 1e5;

fprintf('Bomba -> Q medio: %.2f L/min | Presión máx: %.3f bar\n', ...
    mean(Q_LPM), max(DeltaP_bomb_bar));

%% CURVAS DEL RADIADOR PRECALCULADAS EN FUNCIÓN DE (t, dT)
data_rad = readmatrix('AKG_Line_F_E2_U_Flow-v3.csv', 'NumHeaderLines', 1);Q_rad_tab = data_rad(:,1) * 1000;   % [W]
Q_w_tab   = data_rad(:,2);          % [L/min]
ma_tab    = data_rad(:,3);          % [kg/s]
dT_tab    = data_rad(:,4);          % [K]

a_vec  = unique(ma_tab,  'sorted'); % 11 valores [0.03131 .. 0.18786]
w_vec  = unique(Q_w_tab, 'sorted'); % 4 valores  [5 .. 20]
dT_csv = unique(dT_tab,  'sorted'); % 5 valores  [20 .. 40]

% Añadir obligatoriamente el ancla dT = 0 K -> Q = 0 W
dT_vec = [0; dT_csv];               % [0; 20; 25; 30; 35; 40] K
Q_3D   = zeros(numel(a_vec), numel(w_vec), numel(dT_vec));

for k = 1:numel(dT_csv)
    for i = 1:numel(a_vec)
        for j = 1:numel(w_vec)
            idx = (ma_tab == a_vec(i)) & (Q_w_tab == w_vec(j)) & (dT_tab == dT_csv(k));
            Q_3D(i, j, k+1) = Q_rad_tab(idx);
        end
    end
end

% Precalcular la curva Q(dT) para cada instante de 'tiempo'
mdot_air_t = mdot_air_fun(tiempo);            % vector [kg/s]
Q_tab_t    = zeros(numel(tiempo), numel(dT_vec));
on_t       = (Estado_Bomba > 0) & (Q_LPM > 0);

for k = 2:numel(dT_vec)   % k=1 se queda en 0 W (dT = 0 K)
    F_k = griddedInterpolant({a_vec, w_vec}, Q_3D(:,:,k), 'linear', 'nearest');
    Q_tab_t(on_t, k) = F_k(mdot_air_t(on_t), Q_LPM(on_t));
end

% Interpolador único que recibe el ODE (t, dT) -> Q [W]
% ('linear' en extrap. prolonga suave para dT > 40 K y dT < 0 K)
Q_rad_t_fun = griddedInterpolant({tiempo, dT_vec}, Q_tab_t, 'linear', 'linear');


%% SIMULACIÓN (ODE45)

T0=T_amb;

% Estados:
% [Tm_FL Tm_FR Tm_RR Tm_RL  Ts_FL Ts_FR Ts_RR Ts_RL  Tw_FL Tw_FR Tw_RR Tw_RL  T_rad]'
x0=T0*ones(17,1);
tspan=[tiempo(1) tiempo(end)];

params.mdot=mdot_fun;
params.cp_w=cp_w;
params.mdot_air=mdot_air_fun;
params.cp_air=cp_air;
params.As_serp=As_serp;
params.m_w_serp=m_w_serp;
params.m_w_rad=m_w_rad;
params.A_rad=A_rad;
params.h_rad=h_rad;
params.C_th_motor=C_th_motor;
params.C_th_serp=C_th_serp;
params.C_th_paste=C_th_paste;
params.C_th_paste_mala=C_th_paste_mala;
params.h_sw=h_sw;
params.R_motor = R_motor; %Nuevo
params.R_paste = R_paste; %Nuevo
params.R_paste_mala = R_paste_mala;
params.T_amb = T_amb;
params.P_FL_fun = P_FL_fun;
params.P_FR_fun = P_FR_fun;
params.P_RR_fun = P_RR_fun;
params.P_RL_fun = P_RL_fun;
params.Q_rad_t_fun = Q_rad_t_fun;


odefun=@(t,x)refri_motores_serie_ode_v3(t,x,params);

opts=odeset('RelTol',1e-6,'AbsTol',1e-6,'OutputFcn',@ode_progress);
[t_sol,x_sol]=ode45(odefun,tspan,x0,opts);

Tm_FL=x_sol(:,1);
Tm_FR=x_sol(:,2);
Tm_RR=x_sol(:,3);
Tm_RL=x_sol(:,4);

Ts_FL=x_sol(:,9);
Ts_FR=x_sol(:,10);
Ts_RR=x_sol(:,11);
Ts_RL=x_sol(:,12);

Tp_FL=x_sol(:,5);
Tp_FR=x_sol(:,6);
Tp_RR=x_sol(:,7);
Tp_RL=x_sol(:,8);

Tw_FL=x_sol(:,13);
Tw_FR=x_sol(:,14);
Tw_RR=x_sol(:,15);
Tw_RL=x_sol(:,16);


T_rad=x_sol(:,17);

%% POST-PROCESADO

%Aire en radiador

% mdot_air = 0.0768;    % [kg/s]  (76.8 g/s)
% Cp_air   = 1005;      % [J/kgK]
% T_air_in = T_amb;     % [C] 
% T_air_out = T_air_in + P_rad./(mdot_air*Cp_air);   % [C]

%Caudal y R_serp

mdot_sol = mdot_fun(t_sol);
mdot_sol(mdot_sol <= 1e-4) = 0;

R_serp_sol = 0.042 * ones(size(t_sol));
on = mdot_sol > 1e-4;
R_serp_sol(on) = 4.869e-4 * (mdot_sol(on)).^(-0.5613);

fprintf('Verificación -> NaN/Inf: %d | mdot: [%.4f, %.4f] kg/s | R_serp: [%.5f, %.4f] K/W\n', ...
    any(~isfinite(x_sol(:))), min(mdot_sol), max(mdot_sol), min(R_serp_sol), max(R_serp_sol));

figure('Name','Verificación bomba y R_serp','Color','w');

subplot(3,1,1);
plot(tiempo, Estado_Bomba, 'k--', 'LineWidth', 1.2); hold on;
plot(t_sol, mdot_sol / (rho * Q_nom_LPM * 1e-3 / 60), 'b', 'LineWidth', 1.2);
ylabel('Caudal norm.'); legend('Estado\_Bomba', 'mdot norm.'); grid on;

subplot(3,1,2);
plot(t_sol, R_serp_sol, 'r', 'LineWidth', 1.5);
ylabel('R_{serp} [K/W]'); grid on;

subplot(3,1,3);
plot(t_sol, Tw_RL, t_sol, Tw_RR, t_sol, Tw_FR, t_sol, Tw_FL, t_sol, T_rad, 'k--');
xlabel('t [s]'); ylabel('T agua [°C]');
legend('T_{w,RL}','T_{w,RR}','T_{w,FR}','T_{w,FL}','T_{rad}'); grid on;

% Potencia disipada en el radiador (usando la tabla precalculada en params)
mdot_air_sol = mdot_air_fun(t_sol);
dT_sol       = Tw_FL - T_amb;

P_rad  = zeros(size(t_sol));
on_rad = (mdot_sol > 1e-4) & (mdot_air_sol > 1e-5);

P_rad(on_rad) = params.Q_rad_t_fun(t_sol(on_rad), dT_sol(on_rad));

% Opcional: tope físico de seguridad (déjalo solo si también lo dejaste en la EDO)
C_min_sol     = min(mdot_sol(on_rad) * cp_w, mdot_air_sol(on_rad) * cp_air);
P_rad(on_rad) = sign(dT_sol(on_rad)) .* min(abs(P_rad(on_rad)), C_min_sol .* abs(dT_sol(on_rad)));

%% RESULTADOS

fprintf('\n=== RESULTADOS ===\n');
fprintf('Tiempo simulado: %.1f s\n',t_sol(end)-t_sol(1));
fprintf('Temperaturas finales motores [°C]: FL=%.2f FR=%.2f RR=%.2f RL=%.2f\n',Tm_FL(end),Tm_FR(end),Tm_RR(end),Tm_RL(end));
fprintf('Temperaturas finales serpentín metal [°C]: FL=%.2f FR=%.2f RR=%.2f RL=%.2f\n',Ts_FL(end),Ts_FR(end),Ts_RR(end),Ts_RL(end));
fprintf('Temperaturas finales agua [°C]: FL=%.2f FR=%.2f RR=%.2f RL=%.2f Rad=%.2f\n',Tw_FL(end),Tw_FR(end),Tw_RR(end),Tw_RL(end),T_rad(end));
fprintf('Potencia media radiador: %.1f W\n',mean(P_rad));
fprintf('Potencia máxima radiador: %.1f W\n',max(P_rad));
% fprintf('Presión bomba a Q=%.2f L/min: %.3f bar\n',Q_LPM,DeltaP_bomb_bar);
% fprintf('============================\n');

%% GRÁFICAS

figure('Name','Temperaturas por motor','Color','w');

% Colores fijos para las 4 gráficas
c_Tm   = [0.85 0.10 0.10]; % Rojo (Tm simulado)
c_Temp = [0.00 0.00 0.00]; % Negro (Temp_m experimental)
c_Tp   = [0.93 0.69 0.13]; % Amarillo/Naranja (Tp pasta)
c_Tw   = [0.00 0.45 0.74]; % Azul (Tw agua)

% 1. FL - Arriba izquierda
subplot(2,2,1); hold on; grid on;
plot(t_sol, Tm_FL,   'Color', c_Tm,   'LineWidth', 1.5);
plot(tiempo, Temp_FL,'Color', c_Temp, 'LineStyle', '--', 'LineWidth', 1.5);
plot(t_sol, Tp_FL,   'Color', c_Tp,   'LineWidth', 1.2);
plot(t_sol, Tw_FL,   'Color', c_Tw,   'LineWidth', 1.2);
title('Motor FL'); xlabel('t [s]'); ylabel('Temperatura [°C]');
legend({'T_m','Temp_m','T_p','T_w'}, 'Location', 'best');

% 2. FR - Arriba derecha
subplot(2,2,2); hold on; grid on;
plot(t_sol, Tm_FR,   'Color', c_Tm,   'LineWidth', 1.5);
plot(tiempo, Temp_FR,'Color', c_Temp, 'LineStyle', '--', 'LineWidth', 1.5);
plot(t_sol, Tp_FR,   'Color', c_Tp,   'LineWidth', 1.2);
plot(t_sol, Tw_FR,   'Color', c_Tw,   'LineWidth', 1.2);
title('Motor FR'); xlabel('t [s]'); ylabel('Temperatura [°C]');
legend({'T_m','Temp_m','T_p','T_w'}, 'Location', 'best');

% 3. RL - Abajo izquierda
subplot(2,2,3); hold on; grid on;
plot(t_sol, Tm_RL,   'Color', c_Tm,   'LineWidth', 1.5);
plot(tiempo, Temp_RL,'Color', c_Temp, 'LineStyle', '--', 'LineWidth', 1.5);
plot(t_sol, Tp_RL,   'Color', c_Tp,   'LineWidth', 1.2);
plot(t_sol, Tw_RL,   'Color', c_Tw,   'LineWidth', 1.2);
title('Motor RL'); xlabel('t [s]'); ylabel('Temperatura [°C]');
legend({'T_m','Temp_m','T_p','T_w'}, 'Location', 'best');

% 4. RR - Abajo derecha
subplot(2,2,4); hold on; grid on;
plot(t_sol, Tm_RR,   'Color', c_Tm,   'LineWidth', 1.5);
plot(tiempo, Temp_RR,'Color', c_Temp, 'LineStyle', '--', 'LineWidth', 1.5);
plot(t_sol, Tp_RR,   'Color', c_Tp,   'LineWidth', 1.2);
plot(t_sol, Tw_RR,   'Color', c_Tw,   'LineWidth', 1.2);
title('Motor RR'); xlabel('t [s]'); ylabel('Temperatura [°C]');
legend({'T_m','Temp_m','T_p','T_w'}, 'Location', 'best');

sgtitle('Evolución de temperaturas por motor');
figure('Name','Potencia radiador','Color','w');
plot(t_sol,P_rad/1000,'LineWidth',1.5);
xlabel('t [s]');ylabel('P_{rad} [kW]');
title('Potencia disipada en el radiador');
grid on;

%% FUNCIONES AUXILIARES
function dx=refri_motores_serie_ode_v3(t,x,p)
% x=[Tm_FL Tm_FR Tm_RR Tm_RL  Ts_FL Ts_FR Ts_RR Ts_RL  Tw_FL Tw_FR Tw_RR Tw_RL  T_rad]'

Tm_FL=x(1);Tm_FR=x(2);Tm_RR=x(3);Tm_RL=x(4);
Tp_FL=x(5);Tp_FR=x(6);Tp_RR=x(7);Tp_RL=x(8);
Ts_FL=x(9);Ts_FR=x(10);Ts_RR=x(11);Ts_RL=x(12);
Tw_FL=x(13);Tw_FR=x(14);Tw_RR=x(15);Tw_RL=x(16);
T_rad=x(17);

% Declaración variables externas

mdot=p.mdot(t);
cp_w=p.cp_w;
mdot_air=p.mdot_air(t);
cp_air=p.cp_air;
m_w=p.m_w_serp;
m_wrad=p.m_w_rad;
% A_rad=p.A_rad;
% h_rad=p.h_rad;
C_motor=p.C_th_motor;
C_serp=p.C_th_serp;
C_paste = p.C_th_paste;
C_paste_mala = p.C_th_paste_mala;
% h_p=p.h_paste;
% h_sw=p.h_sw;
T_amb=p.T_amb;
R_motor=p.R_motor;
R_paste=p.R_paste;
R_paste_mala=p.R_paste_mala;

% Cálculo R_serp en base al estado de la bomba

if mdot > 1e-4
    R_serp = (4.869e-4) * mdot^(-0.5613); % Bomba encendida
else
    mdot   = 0;
    R_serp = 0.042;                       % Bomba apagada
end

% Declaración vector de pérdidas motor

P_FL=p.P_FL_fun(t);
P_FR=p.P_FR_fun(t);
P_RR=p.P_RR_fun(t);
P_RL=p.P_RL_fun(t);

% Orden circuito

T_in_RL  = T_rad;
T_in_RR  = 2*Tw_RL - T_in_RL;
T_in_FR  = 2*Tw_RR - T_in_RR;
T_in_FL  = 2*Tw_FR - T_in_FR;
T_in_rad = 2*Tw_FL - T_in_FL;

% Calor que libera el radiador (desde tabla precalculada)
if mdot > 1e-4 && mdot_air > 1e-5
    DeltaT_rad = T_in_rad - T_amb;
    Qrad       = p.Q_rad_t_fun(t, DeltaT_rad);

    % Tope físico de seguridad por si mdot_air baja de 0.03131 kg/s
    C_min = min(mdot * cp_w, mdot_air * cp_air);
    Qrad  = sign(DeltaT_rad) * min(abs(Qrad), C_min * abs(DeltaT_rad));
else
    Qrad = 0;   % o UA_rad_off * (T_rad - T_amb) si activas enfriamiento pasivo
end

% Calores intermedio del circuito

Qmp_FL=(Tm_FL-Tp_FL)/R_motor;
Qmp_FR=(Tm_FR-Tp_FR)/R_motor;
Qmp_RR=(Tm_RR-Tp_RR)/R_motor;
Qmp_RL=(Tm_RL-Tp_RL)/R_motor;

Qps_FL=(Tp_FL-Ts_FL)/R_paste;
Qps_FR=(Tp_FR-Ts_FR)/R_paste;
Qps_RR=(Tp_RR-Ts_RR)/R_paste;
Qps_RL=(Tp_RL-Ts_RL)/R_paste_mala;

Qsw_FL=(Ts_FL-Tw_FL)/R_serp;
Qsw_FR=(Ts_FR-Tw_FR)/R_serp;
Qsw_RR=(Ts_RR-Tw_RR)/R_serp;
Qsw_RL=(Ts_RL-Tw_RL)/R_serp;

% DT de las partes del circuito

dTm_FL=(P_FL-Qmp_FL)/C_motor;
dTm_FR=(P_FR-Qmp_FR)/C_motor;
dTm_RR=(P_RR-Qmp_RR)/C_motor;
dTm_RL=(P_RL-Qmp_RL)/C_motor;

dTp_FL=(Qmp_FL-Qps_FL)/C_paste;
dTp_FR=(Qmp_FR-Qps_FR)/C_paste;
dTp_RR=(Qmp_RR-Qps_RR)/C_paste;
dTp_RL=(Qmp_RL-Qps_RL)/C_paste_mala;

dTs_FL=(Qps_FL-Qsw_FL)/C_serp;
dTs_FR=(Qps_FR-Qsw_FR)/C_serp;
dTs_RR=(Qps_RR-Qsw_RR)/C_serp;
dTs_RL=(Qps_RL-Qsw_RL)/C_serp;

dTw_FL=(mdot*cp_w*(T_in_FL-T_in_rad)+Qsw_FL)/(m_w*cp_w);
dTw_FR=(mdot*cp_w*(T_in_FR-T_in_FL)+Qsw_FR)/(m_w*cp_w);
dTw_RR=(mdot*cp_w*(T_in_RR-T_in_FR)+Qsw_RR)/(m_w*cp_w);
dTw_RL=(mdot*cp_w*(T_in_RL-T_in_RR)+Qsw_RL)/(m_w*cp_w);

% dT_rad=(mdot*cp_w*(T_in_rad-T_rad)-h_rad*A_rad*(T_rad-T_amb))/(m_wrad*cp_w);
dT_rad = (mdot * cp_w * (T_in_rad - T_in_RL) - Qrad) / (m_wrad * cp_w);

% Función resultados

dx=zeros(17,1);
dx(1)=dTm_FL;dx(2)=dTm_FR;dx(3)=dTm_RR;dx(4)=dTm_RL;
dx(5)=dTp_FL;dx(6)=dTp_FR;dx(7)=dTp_RR;dx(8)=dTp_RL;
dx(9)=dTs_FL;dx(10)=dTs_FR;dx(11)=dTs_RR;dx(12)=dTs_RL;
dx(13)=dTw_FL;dx(14)=dTw_FR;dx(15)=dTw_RR;dx(16)=dTw_RL;
dx(17)=dT_rad;
end

function stop=ode_progress(t,~,flag)
stop=false;
persistent last_t
if strcmp(flag,'init')
last_t=0;
fprintf('Iniciando simulación...\n');
elseif isempty(flag)
if t(end)-last_t>=1
fprintf('Simulación en t=%.1f s\n',t(end));
last_t=t(end);
end
elseif strcmp(flag,'done')
fprintf('Simulación terminada.\n');
end
end

