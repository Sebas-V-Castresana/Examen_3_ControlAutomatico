% Ejercicio 2 Examen Control I Semestre 2026
% Controlador PID

close all; clear; clc;

% --- Definición del Sistema ---
s = tf('s');
G = (s+8)/((s+3)*(s+6)*(s+10));
H = 0.5;
F = H; % Precompensador para lidiar con H diferente de 1

% --- Punto de Operación Deseado ---

% Requisitos
Mp = 0.2; % 20%
Ts_req = 0.55;
ess = 0; % Se soluciona con controlador integral

% Calculo del punto a partir de requisitos
zeta = sqrt((log(Mp)/pi)^2/(1+(log(Mp)/pi)^2));
sigma = 4/Ts_req;
wn = sigma/zeta;
omega = wn * sqrt(1 - zeta^2);
punto_op = -sigma + omega*1j; % Se puede tomar conjugado positivo/negativo

% --- Controlador I ---
% Mejores ceros: [1.5, 1.75, 1.95], se puede escoger
C_I = (s+1.95)/s; % Cero se puede ajustar arbitrariamente

L = G*H;

% --- Controlador PD ---

% Ángulo en el punto de operación
ceros = zero(G*C_I);
ang_ceros = 0;
for n = 1:length(ceros)
    % Garantizar que se obtiene la distancia entre el punto de op y el cero
    ang_ceros =  ang_ceros + angle(punto_op-ceros(n))*180/pi;
end

polos = pole(G*C_I);
ang_polos = 0;
for n = 1:length(polos)
    ang_polos = ang_polos + angle(punto_op-polos(n))*180/pi;
end

% Ángulo del Sistema en el Punto de Operación
ang_sistema = ang_ceros - ang_polos;

% Ángulo que debe aportar compensador para cumplir condición de fase
ang_comp = -180 -ang_sistema;

% Encontrando cero del compensador
z_PD = -real(punto_op) + imag(punto_op)/tand(ang_comp);


% Controlador derivativo
C_D = (s+z_PD);

% Se obtiene la ganancia a partir de la condición de magnitud
L = L*C_D*C_I;
k = 1/abs(evalfr(L, punto_op));

% Armando PD
C_PD = k*C_D;

% --- Respuesta del Sistema Compensado ---
T = F*feedback(C_PD*G*C_I, H);
figure('Name', 'Respuesta al Escalón Sistema Compensado')
step(T)

% --- Discretizando ---
Ts_1 = 0.1;   % Primer tiempo de muestreo
Ts_2 = 0.005; % Segundo tiempo de muestreo

G_d11 = c2d(G, Ts_1, 'tustin');
G_d12 = c2d(G, Ts_1, 'impulse');
G_d21 = c2d(G, Ts_2, 'tustin');
G_d22 = c2d(G, Ts_2, 'impulse');

% --- Respuesta de los sistemas discretizados y el original ---
figure('Name', 'Respuesta al Escalón de las Plantas')
step(G, G_d11, G_d12, G_d21, G_d22, 3);
legend('G', 'G_{d11} (Tustin)', 'G_{d12} (Impulse)','G_{d21} (Tustin)', 'G_{d22} (Impulse)');


% --- Polos de los Sistemas Discretizados ---
polos_11 = pole(G_d11);
polos_12 = pole(G_d12);
polos_21 = pole(G_d21);
polos_22 = pole(G_d22);
disp('Polos de G_d11:');
disp(polos_11);
disp('Polos de G_d12:');
disp(polos_12);
disp('Polos de G_d21:');
disp(polos_21);
disp('Polos de G_d22:');
disp(polos_22);

% --- Discretizando Controlador ---

% Se escoge tustin porque el controlador es impropio (grado num > grado
% den), por lo tanto no se puede usar impulse
C_d = c2d(C_PD*C_I, Ts_2, 'tustin');

% --- Respuesta del Sistema Digital ---
T_d = F * feedback(C_d * G_d21, H);
figure('Name', 'Respuesta al Escalón Sistema Digital');
step(T_d);


% Función de transferencia equivalente con ZOH (expresión simbólica)
% G_eq = (1 - e^{-Ts}) * G(s) / s  → se muestra en el LATEX
% Numéricamente para verificación:
G_eq1 = G * (1 - exp(-Ts_1*s))/s; % Aproximación, solo para referencia


% --- Extracción de Kp, Ki, Kd ---

% El controlador completo es: C(s) = k*(s+z_PD)*(s+1.95)/s
% Expandiendo el numerador:
%   k*(s^2 + (z_PD+1.95)*s + 1.95*z_PD) / s
%   = Kd*s + Kp + Ki/s

z_cero_I = 1.95; % Cero del controlador integral

% Si se cambia el cambiar el valor de z_cero_I

Kd = k;
Kp = k * (z_PD + z_cero_I);
Ki = k * z_PD * z_cero_I;

fprintf('\n--- Parámetros del Controlador PID ---\n');
fprintf('Kp = %.4f\n', Kp);
fprintf('Ki = %.4f\n', Ki);
fprintf('Kd = %.4f\n', Kd);

% Verificación: reconstruir C(s) desde Kp, Ki, Kd y comparar
C_PID_verify = Kd*s + Kp + Ki/s;
C_original   = k * C_PD * C_I;

fprintf('\n--- Verificación (deben ser iguales) ---\n');
fprintf('Zeros C original:    '); disp(zero(C_original)');
fprintf('Zeros C reconstruido:'); disp(zero(C_PID_verify)');
fprintf('Poles C original:    '); disp(pole(C_original)');
fprintf('Poles C reconstruido:'); disp(pole(C_PID_verify)');