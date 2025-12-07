clc; clear; close all;

%% 1. Definição do Sistema Contínuo (Massa-Mola)
M = 1;     
K = 0.01;  
wn_original = sqrt(K/M);
zeta_original = 0.9;
b = 2 * zeta_original * wn_original * M; 

% Matrizes de Estado Contínuas (A, B, C, D)
A = [0 1; -K/M -b/M];
B = [0; 1/M];
C = [1 0];
D = 0;

sys_cont = ss(A, B, C, D);

%% 2. Discretização
Ts_amostragem = 0.01; % Tempo de amostragem (segundos)

% Converte o sistema contínuo para discreto (Zero-Order Hold)
sys_disc = c2d(sys_cont, Ts_amostragem, 'zoh');

% Extrai as matrizes discretas
[Phi, Gamma, Cd, Dd] = ssdata(sys_disc);

%% 3. Especificações e Polos Desejados
OS_target = 0.10; 
Ts_target = 20;   

zeta_desejado = -log(OS_target) / sqrt(pi^2 + log(OS_target)^2);
wn_desejado = 4 / (zeta_desejado * Ts_target);

% Polos Contínuos
s_polos = [-zeta_desejado*wn_desejado + 1i*wn_desejado*sqrt(1-zeta_desejado^2), ...
           -zeta_desejado*wn_desejado - 1i*wn_desejado*sqrt(1-zeta_desejado^2)];

% Mapeamento para o Plano Z (z = e^(sT))
z_polos = exp(s_polos * Ts_amostragem);

fprintf('Polos Discretos (Z): %.4f +/- %.4fi\n', real(z_polos(1)), imag(z_polos(1)));
fprintf('Modulo dos polos: %.4f (deve ser < 1)\n', abs(z_polos(1)));

%% 4. Controle Discreto (Alocação de Polos)
% Usamos as matrizes discretas e polos Z
K_ganhos = acker(Phi, Gamma, z_polos); 

% Nbar para erro nulo em regime permanente
Nbar = 1 / (Cd * inv(eye(2) - (Phi - Gamma*K_ganhos)) * Gamma);

%% 5. Simulação Discreta (Degrau)
T_sim = 0:Ts_amostragem:40; % Vetor de tempo discreto
r = ones(size(T_sim));      % Referência

% Sistema em malha fechada discreto
sys_cl_disc = ss(Phi - Gamma*K_ganhos, Gamma*Nbar, Cd, Dd, Ts_amostragem);

[y, t, x] = lsim(sys_cl_disc, r, T_sim);

% Calculando esforço de controle u[k] = Nbar*r[k] - K*x[k]
u = zeros(size(t));
for k = 1:length(t)
    u(k) = Nbar*r(k) - K_ganhos * x(k,:)';
end

%% 6. Gráficos (Formatado para Relatório)

% Configurações Estéticas
FONTE_TAM = 25;       % Tamanho da fonte dos números e legendas
LINHA_TAM = 2.0;      % Espessura das linhas do gráfico
LINHA_REF = 1.5;      % Espessura das linhas pontilhadas

figure(1);

% Plota com Stairs (Degraus) e captura os identificadores
[AX, H1, H2] = plotyy(t, y, t, u, 'stairs', 'stairs');

% --- Ajuste das Linhas Principais ---
set(H1, 'Color', 'b', 'LineWidth', LINHA_TAM); % Linha azul grossa
set(H2, 'Color', 'm', 'LineWidth', LINHA_TAM); % Linha magenta grossa

% --- Ajuste dos Eixos ---
set(AX, 'FontSize', FONTE_TAM, 'FontWeight', 'bold', 'YColor', 'k');

% --- Rótulos (Labels) ---
ylabel(AX(1), 'Deslocamento (m)', 'FontSize', FONTE_TAM, 'Color', 'k');
ylabel(AX(2), 'Força de Controle (N)', 'FontSize', FONTE_TAM, 'Color', 'k');
xlabel(AX(1), 'Tempo (s)', 'FontSize', FONTE_TAM, 'Color', 'k');
title(['Controle Discreto (T = ' num2str(Ts_amostragem) 's)'], 'FontSize', FONTE_TAM + 2);

% --- Linhas de Referência (Overshoot e Degrau) ---
hold(AX(1), 'on');
ref_over = plot(AX(1), [min(t) max(t)], [1.1 1.1], 'r--', 'LineWidth', LINHA_REF);
ref_step = plot(AX(1), [min(t) max(t)], [1.0 1.0], 'k--', 'LineWidth', LINHA_REF);
grid on;

% --- Legenda ---
hLeg = legend([H1, H2, ref_over, ref_step], ...
       'Deslocamento (ESQ)', 'Esforço (DIR)', 'Limite 10%', 'Referência');
set(hLeg, 'FontSize', 20); % Tamanho da fonte da legenda
set(hLeg, 'Location', 'Best');