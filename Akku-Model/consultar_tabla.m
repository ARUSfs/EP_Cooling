% Vamos a crear la función que buscará en nuestra tabla para interpolar 
% parámetros del aire correspondientes a una temperatura

function [rho_int, mu_int, k_int, cp_int] = consultar_tabla(T)

% Entrada: T: temperatura en grados Celsius.
% Salida: valores = [rho, mu, k_aire, cp]

% ----DATOS DEL AIRE----
% Fuente: CoolProp 8.0.0, fluido Air.
% Presion: 101325 Pa.
%
% Unidades:
% T: grados Celsius; rho: kg/m^3; mu: Pa*s;
% k: W/(m*K); cp: J/(kg*K).

tabla_aire = [
%   T       rho          mu              k          cp
     0    1.293066    1.7218406e-5    0.0243605    1005.684;
     5    1.269742    1.7467937e-5    0.0247420    1005.770;
    10    1.247248    1.7715636e-5    0.0251214    1005.875;
    15    1.225539    1.7961537e-5    0.0254987    1006.000;
    20    1.204575    1.8205675e-5    0.0258738    1006.144;
    25    1.184318    1.8448082e-5    0.0262469    1006.308;
    30    1.164734    1.8688790e-5    0.0266180    1006.492;
    35    1.145788    1.8927831e-5    0.0269871    1006.696;
    40    1.127450    1.9165234e-5    0.0273543    1006.921;
    45    1.109691    1.9401030e-5    0.0277195    1007.165;
    50    1.092484    1.9635248e-5    0.0280829    1007.431;
    55    1.075804    1.9867915e-5    0.0284444    1007.716;
    60    1.059627    2.0099059e-5    0.0288041    1008.023;
    65    1.043930    2.0328707e-5    0.0291620    1008.351;
    70    1.028692    2.0556885e-5    0.0295181    1008.699;
    75    1.013893    2.0783619e-5    0.0298726    1009.069;
    80    0.999515    2.1008933e-5    0.0302253    1009.459;
];

% INTERPOLACION
temperaturas = tabla_aire(:, 1);
propiedades  = tabla_aire(:, 2:end);

valores = interp1(temperaturas, propiedades, T, 'linear', 'extrap');
% Separar las propiedades interpoladas
rho_int = valores(:, 1);
mu_int  = valores(:, 2);
k_int   = valores(:, 3);
cp_int  = valores(:, 4);
end