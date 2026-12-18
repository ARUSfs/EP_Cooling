figure("Name",'Diferencia de temperatura')
plot(tiempo,Temp_m_RL,'r',tiempo,Temp_m_RR,'b');
legend({'Temp_{RL}','Temp_{RR}'},'Location','best');

load('AutoX.mat','Estado_Bomba','Estado_ventilador');


figure("Name",'Estado Bombar y Ventilador')
plot(tiempo,Estado_Bomba,tiempo,Estado_ventilador);
