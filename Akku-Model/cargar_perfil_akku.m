function perfil = cargar_perfil_akku(archivo, prueba, R_celda, n_par, t_cola)
% CARGAR_PERFIL_AKKU  Pasa un log de corriente I(t) a pérdidas por busbar P(t).
%
%   perfil = cargar_perfil_akku('Fusible_data.mat','FSG26_AUTOX',2.5e-3,2,60)
%
%   archivo : .mat con la estructura Fusible_data (col. 1 = t [s], col. 2 = I [A])
%   prueba  : nombre del campo, p. ej. 'FSG26_AUTOX', 'AUTOX_SimePower'
%   R_celda : resistencia interna de UNA celda [Ohm]
%   n_par   : celdas en paralelo (1 ó 2)
%   t_cola  : segundos de enfriamiento (I = 0) que se añaden al final [s]
%
%   Salida: perfil.t, perfil.I (para dibujar), perfil.P (W por busbar),
%           perfil.Irms, perfil.Pmed, perfil.E (J por busbar), perfil.dt

    % --- 1. Leer la prueba (double: el log viene en single) ---
    datos = load(archivo);
    datos = datos.Fusible_data;
    if ~isfield(datos, prueba)
        error('La prueba "%s" no está en %s. Hay: %s', prueba, archivo, ...
              strjoin(fieldnames(datos).', ', '));
    end
    M = double(datos.(prueba));
    t = M(:, 1);
    I = M(:, 2);

    % --- 2. Quitar picos falsos: una muestra de 10 ms muy distinta de sus vecinas ---
    if median(diff(t)) < 0.0015              % log a 1 kHz con datos reales cada 10 ms
        t = t(1:10:end);
        I = I(1:10:end);
        I_med = movmedian(I, 5); % sustituye cada punto por la mediana de 5 seguidos
        falso = abs(I - I_med) > 60;         % [A]
        I(falso) = I_med(falso);
    end

    % --- 3. Recortar tiempos de espera: de la primera a la última vez con I > 10 A ---
    activo = find(I > 10);
    t_ini  = max(t(1),   t(activo(1))   - 2);
    t_fin  = min(t(end), t(activo(end)) + 2);
    dentro = t >= t_ini & t <= t_fin;
    t = t(dentro) - t_ini;
    I = I(dentro);

    % --- 4. Pérdidas instantáneas por busbar: P = R_celda * I^2 / n_par ---
    % Cada celda lleva I/n_par y genera R*(I/n_par)^2. A la busbar llegan 2*n_par
    % celdas y cada una le da la mitad de su calor (tiene dos tabs):
    %   P = 2*n_par * 1/2 * R*(I/n_par)^2 = R*I^2/n_par
    P = R_celda * I.^2 / n_par;

    % --- 5. Remuestrear conservando la ENERGÍA (se integra P, no se promedia I) ---
    E_acum = cumtrapz(t, P);
    I_acum = cumtrapz(t, I);
    dt     = 0.1;                            % [s] << tau de la busbar (~18 s)
    bordes = (0:dt:t(end)).';
    P_dt   = diff(interp1(t, E_acum, bordes)) / dt;   % potencia media de cada tramo
    I_dt   = diff(interp1(t, I_acum, bordes)) / dt;
    t_dt   = bordes(1:end-1) + dt/2;

    % --- 6. Añadir enfriamiento final con I = 0 ---
    t_extra  = (t_dt(end) + dt : dt : t_dt(end) + t_cola).';
    perfil.t = [0; t_dt; t_extra];
    perfil.P = [P_dt(1); P_dt; zeros(size(t_extra))];
    perfil.I = [I_dt(1); I_dt; zeros(size(t_extra))];

    perfil.dt       = dt;
    perfil.duracion = t(end);                        % sin la cola [s]
    perfil.Imax     = max(I);
    perfil.Irms     = sqrt(trapz(t, I.^2) / t(end)); % RMS en el TIEMPO
    perfil.E        = E_acum(end);                   % [J por busbar]
    perfil.Pmed     = perfil.E / t(end);             % [W por busbar]
end
