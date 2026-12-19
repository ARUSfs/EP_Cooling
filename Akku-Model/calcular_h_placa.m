function [h, Re_L, Nu_L, Pr] = calcular_h_placa(m_dot, L_sub, A_canal, rho, mu, k_aire, cp, modo_bl)
% CALCULAR_H_PLACA Coeficiente de convección medio h [W/(m^2*K)]
% Modelo de flujo externo sobre placa plana isoterma de longitud L_sub.
%
% Entradas:
%   m_dot   : caudal másico total del subnivel (2 canales en paralelo) [kg/s]
%   L_sub   : longitud de la busbar en la dirección del flujo [m]
%   A_canal : área transversal de un canal [m^2]
%   rho, mu, k_aire, cp : propiedades locales del aire a T_air,k
%   modo_bl : 'laminar_mixta' (por defecto) | 'turbulenta'

    if nargin < 8 || isempty(modo_bl)
        modo_bl = 'laminar_mixta';
    end

    % Velocidad media local del aire (2 canalizaciones idénticas en paralelo)
    v = m_dot / (2 * rho * A_canal);

    % Adimensionales basados en la longitud de la busbar L_sub
    Re_L = (rho * v * L_sub) / mu;
    Pr   = (mu * cp) / k_aire;

    switch lower(modo_bl)
        case 'laminar_mixta'
            % Transición clásica sobre placa plana lisa: Re_xc = 5e5
            if Re_L <= 5e5
                % Correlación media de Blasius/Pohlhausen (laminar)
                Nu_L = 0.664 * Re_L^(1/2) * Pr^(1/3);
            else
                % Capa límite mixta (laminar + turbulenta)
                Nu_L = (0.037 * Re_L^(4/5) - 871) * Pr^(1/3);
            end

        case 'turbulenta'
            % Capa límite turbulenta desde el borde de ataque (estelas previas)
            Nu_L = 0.037 * Re_L^(4/5) * Pr^(1/3);

        otherwise
            error('modo_bl no reconocido. Usa ''laminar_mixta'' o ''turbulenta''.');
    end

    % Coeficiente de convección medio sobre la busbar [W/(m^2*K)]
    h = (Nu_L * k_aire) / L_sub;
end
