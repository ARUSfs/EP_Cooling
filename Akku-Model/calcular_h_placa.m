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

% Con nargin contamos cuantos argumentos se han dado al llamar a la
% función, si solo son los 7 obligatorios o el octavo viene vacío, fija
% automáticamente 'laminar_mixta' para que no haya un error de variable
% indefinida

    if nargin < 8 || isempty(modo_bl)
        modo_bl = 'laminar_mixta';
    end

% VELOCIDAD MEDIA LOCAL DEL AIRE (2 canalizaciones idénticas en paralelo).
% Sale de aplicar conservación de masa
    v = m_dot / (2 * rho * A_canal);

% CÁLCULO DE NUMEROS ADIMENSIONALES según longitud de la busbar L_sub
Re_L = (rho * v * L_sub) / mu;
Pr   = (mu * cp) / k_aire;

% ELECCIÓN DE LA CORRELACION PARA Nu_L
% con lower va todo a minusculas para que de igual como se escriba laminar_mixta
    switch lower(modo_bl)

    case 'laminar_mixta' % Transición clásica sobre placa plana lisa: Re_xc = 5e5
            if Re_L <= 5e5
                % Correlación media de Blasius/Pohlhausen (laminar)
                Nu_L = 0.664 * Re_L^(1/2) * Pr^(1/3);
            else
                % Capa límite mixta (laminar + turbulenta)
                Nu_L = (0.037 * Re_L^(4/5) - 871) * Pr^(1/3);
            end
    case 'turbulenta'
            % Capa límite turbulenta desde el borde de ataque (estelas previas)
            Nu_L = max(0.664 * Re_L^(1/2), 0.037 * Re_L^(4/5)) * Pr^(1/3);
    otherwise
            error('modo_bl no reconocido. Usa ''laminar_mixta'' o ''turbulenta''.');
    end

% CONVERSIÓN AL COEFICIENTE DE CONVECCIÓN MEDIO [W/(m^2*K)]
h = (Nu_L * k_aire) / L_sub;
end
