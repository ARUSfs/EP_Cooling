function [h, Re, Nu, Pr] = calcular_h(m_dot, Dh, A_canal, mu, k_aire, cp)
% CALCULAR_H Calcula el coeficiente de convección local h [W/(m^2*K)]

    % Geometría del canal (93 mm x 14 mm)
    alpha_star = 14 / 93; % Relación de aspecto b/a (~0.1505)
    
    % Nusselt laminar desarrollado (Shah & London, pared isoterma T)
    Nu_lam = 7.541 * (1 - 2.610*alpha_star + 4.970*alpha_star^2 ...
             - 5.119*alpha_star^3 + 2.702*alpha_star^4 - 0.548*alpha_star^5); % = 5.31
    
    % Factor corrector de Jones para el factor de fricción en Gnielinski
    factor_jones = 2/3 + (11/24) * alpha_star * (2 - alpha_star); % ~0.7943

    % Reynolds y Prandtl locales (2 canales en paralelo -> m_dot / 2)
    Re = (m_dot * Dh) / (2 * mu * A_canal);
    Pr = (mu * cp) / k_aire;

    if Re <= 2300
        % 1. Régimen laminar
        Nu = Nu_lam;

    elseif Re < 3000
        % 2. Transición temprana (2300 < Re < 3000): interpolación lineal
        gamma = (Re - 2300) / (3000 - 2300);
        
        Re_star_3000 = 3000 * factor_jones;
        f_3000  = (0.790 * log(Re_star_3000) - 1.64)^(-2);
        Nu_3000 = ((f_3000 / 8) * (3000 - 1000) * Pr) / ...
                  (1 + 12.7 * sqrt(f_3000 / 8) * (Pr^(2/3) - 1));
        
        Nu = (1 - gamma) * Nu_lam + gamma * Nu_3000;

    else
        % 3. Régimen de transición alta y turbulento (Gnielinski, Re >= 3000)
        Re_star = Re * factor_jones;
        f  = (0.790 * log(Re_star) - 1.64)^(-2);
        Nu = ((f / 8) * (Re - 1000) * Pr) / ...
             (1 + 12.7 * sqrt(f / 8) * (Pr^(2/3) - 1));
    end

    % Coeficiente de convección [W/(m^2*K)]
    h = (Nu * k_aire) / Dh;
end