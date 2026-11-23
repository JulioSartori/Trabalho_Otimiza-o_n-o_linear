% =========================================================================
% PASSO 1: Projeto do Filtro Elíptico Inicial (Initial Guess)
% =========================================================================

clear; 
clc; 
close all;

% 1. Parâmetros do Módulo de Aquisição
Fs = 2500;      % Frequência de amostragem em Hz
Fpass = 20;     % Frequência de corte da banda de passagem em Hz (Microgravidade)
Fstop = 40;     % Frequência de início da banda de rejeição em Hz (Vibração)
Apass = 0.1;    % Ripple máximo tolerado na banda de passagem (dB)
Astop = 60;     % Atenuação mínima exigida na banda de rejeição (dB)

% Normalização das frequências pelo critério de Nyquist (Fs/2)
Wp = Fpass / (Fs/2);
Ws = Fstop / (Fs/2);

% 2. Cálculo da Ordem Mínima
[n, Wn] = ellipord(Wp, Ws, Apass, Astop);
fprintf('Ordem calculada para o filtro Elíptico: %d\n', n);

% 3. Geração dos Coeficientes (Extraindo Zeros, Polos e Ganho)
[z, p, k] = ellip(n, Apass, Astop, Wn, 'low');

% Convertendo ZPK para o formato SOS (Matriz que vai para o otimizador)
[sos, g] = zp2sos(z, p, k);

% =========================================================================
% CONVERSÃO PARA FUNÇÃO DE TRANSFERÊNCIA (Apenas para plotagem gráfica)
% =========================================================================
[b, a] = zp2tf(z, p, k);

% Calcula a resposta em frequência e o atraso de grupo (resolução de 1024 pontos)
[h, w] = freqz(b, a, 4096, Fs);
[gd, w_gd] = grpdelay(b, a, 4096, Fs);

% =========================================================================
% PLOTAGEM DOS GRÁFICOS (Eixo X focado entre 0 e 100 Hz)
% =========================================================================
% figure('Name', 'Análise do Filtro Elíptico', 'Position', [100, 100, 800, 600]);
% 
% % Gráfico 1: Magnitude (Eixo Y em dB [Log], Eixo X em Hz [Linear])
% subplot(2,1,1);
% plot(w, 20*log10(abs(h)), 'LineWidth', 1.5, 'Color', '#006A38'); % Verde UEL
% grid on; 
% title('Resposta em Magnitude (O que vamos MANTER na otimização)');
% xlabel('Frequência (Hz)');
% ylabel('Magnitude (dB)');
% ylim([-80 5]);
% xlim([0 100]); 
% xticks(0:10:100); % Força marcadores a cada 10 Hz
% xline(Fpass, 'r--', 'Fim do Passband', 'LabelHorizontalAlignment', 'left');
% xline(Fstop, 'k--', 'Início do Stopband', 'LabelHorizontalAlignment', 'left');
% 
% % Gráfico 2: Atraso de Grupo (Eixo Y em Amostras [Linear], Eixo X em Hz [Linear])
% subplot(2,1,2);
% plot(w_gd, gd, 'LineWidth', 1.5, 'Color', '#D32F2F'); % Vermelho
% grid on;
% title('Atraso de Grupo / Group Delay (O que vamos CONSERTAR na otimização)');
% xlabel('Frequência (Hz)');
% ylabel('Atraso (Amostras)');
% xlim([0 100]); 
% xticks(0:10:100); % Alinhamento perfeito com o gráfico de cima
% xline(Fpass, 'r--', 'Fim do Passband', 'LabelHorizontalAlignment', 'left');
% xline(Fstop, 'k--', 'Início do Stopband', 'LabelHorizontalAlignment', 'left');

% =========================================================================
% EXTRAÇÃO DA FUNÇÃO DE TRANSFERÊNCIA H(z)
% =========================================================================

% Define o tempo de amostragem (Ts)
Ts = 1/Fs;

% Cria o objeto da função de transferência no domínio discreto.
% O parâmetro 'z^-1' força a exibição no padrão clássico de DSP 
% (potências negativas de z, representando amostras passadas).
H_z = tf(b, a, Ts, 'Variable', 'z^-1');

% Exibe a equação completa no console
disp('Função de Transferência do Filtro H(z):');
H_z


[omega_k, r_k, p_k] = OmegaRaio(0, Fpass, 0.90, 6, Fs);

M = length(omega_k);

% Inicializa a matriz SOS dos Biquads Passa-Tudo (M linhas, 6 colunas)
sos_allpass = zeros(M, 6);

% Constrói o produtório construindo a matriz em cascata numericamente
for i = 1:M
    r = r_k(i);
    ww = omega_k(i);
    
    % Coeficientes do Denominador (Polos)
    a0 = 1;
    a1 = -2 * r * cos(ww);
    a2 = r^2;
    
    % Coeficientes do Numerador (Zeros espelhados = Ganho unitário)
    b0 = r^2;
    b1 = -2 * r * cos(ww);
    b2 = 1;
    
    % Guarda a Seção de Segunda Ordem na matriz: [b0 b1 b2 a0 a1 a2]
    sos_allpass(i, :) = [b0, b1, b2, a0, a1, a2];
end

% O filtro "Initial Guess" final do seu artigo é simplesmente a cascata 
%                       s novos biquads passa-tudo:
% 1. Multiplicação (Cascata) das Funções de Transferência
sos_init = [sos; sos_allpass];

% 2. Embute o ganho global 'g' no numerador (b0, b1, b2) da primeira seção do filtro elíptico
sos_init(1, 1:3) = sos_init(1, 1:3) * g;

% Calcula a resposta em frequência e o atraso diretamente da matriz em cascata!
[h_init_tf, w] = freqz(sos_init, 4096, Fs);
[gd_init_tf, w_gd_init] = grpdelay(sos_init, 4096, Fs);

% =========================================================================
% PLOTAGEM DOS GRÁFICOS (Eixo X focado entre 0 e 100 Hz)
% =========================================================================
% figure('Name', 'Análise do Filtro Elíptico', 'Position', [100, 100, 800, 600]);
% 
% % Gráfico 1: Magnitude (Eixo Y em dB [Log], Eixo X em Hz [Linear])
% subplot(2,1,1);
% plot(w, 20*log10(abs(h_init_tf)), 'LineWidth', 1.5, 'Color', '#006A38'); % Verde UEL
% grid on; 
% title('Resposta em Magnitude (O que vamos MANTER na otimização)');
% xlabel('Frequência (Hz)');
% ylabel('Magnitude (dB)');
% ylim([-80 5]);
% xlim([0 100]); 
% xticks(0:10:100); % Força marcadores a cada 10 Hz
% xline(Fpass, 'r--', 'Fim do Passband', 'LabelHorizontalAlignment', 'left');
% xline(Fstop, 'k--', 'Início do Stopband', 'LabelHorizontalAlignment', 'left');
% 
% % Gráfico 2: Atraso de Grupo (Eixo Y em Amostras [Linear], Eixo X em Hz [Linear])
% subplot(2,1,2);
% plot(w_gd_init, gd_init_tf, 'LineWidth', 1.5, 'Color', '#D32F2F'); % Vermelho
% grid on;
% title('Atraso de Grupo / Group Delay (O que vamos CONSERTAR na otimização)');
% xlabel('Frequência (Hz)');
% ylabel('Atraso (Amostras)');
% xlim([0 100]); 
% xticks(0:10:100); % Alinhamento perfeito com o gráfico de cima
% xline(Fpass, 'r--', 'Fim do Passband', 'LabelHorizontalAlignment', 'left');
% xline(Fstop, 'k--', 'Início do Stopband', 'LabelHorizontalAlignment', 'left');

% =========================================================================
% PLOTAGEM DO MAPA DE POLOS E ZEROS (PLANO Z)
% =========================================================================
% 1. Extração matemática das raízes (Zeros e Polos) a partir das matrizes SOS
% [z_orig, p_orig, ~] = sos2zp(sos);
% [z_init, p_init, ~] = sos2zp(sos_init);
% 
% figure('Name', 'Mapa de Polos e Zeros (Plano Z)', 'Position', [200, 200, 900, 450]);
% 
% % Gráfico 1: Filtro Elíptico Original (ANTES)
% subplot(1,2,1);
% zplane(z_orig, p_orig); 
% title('ANTES: Apenas Filtro Elíptico');
% grid on;
% 
% % Gráfico 2: Filtro Elíptico + 8 Biquads All-Pass (DEPOIS / Chute Inicial)
% subplot(1,2,2);
% zplane(z_init, p_init); 
% title('DEPOIS: Elíptico + 8 Biquads Passa-Tudo');
% grid on;


% =========================================================================
% CÁLCULO DE TAU_INIT PELA EQUAÇÃO (50) DO ARTIGO
% =========================================================================

% 1. Definir os limites da integral (w_pl e w_ph). 
% Para o PAANDA III, a banda passa vai de 0 a 10 Hz (Fpass).
w_pl = 0;
w_ph = Fpass;

% Criamos o vetor de frequências para a integral com alta resolução
num_pontos = 1000;
w_pass = linspace(w_pl, w_ph, num_pontos);

% 2. O termo tau(w) é extraído diretamente da matriz
tau_w = grpdelay(sos_init, w_pass, Fs);

% 3. Aplicamos a Equação (50) utilizando integração numérica (trapz)
integral_tau = trapz(w_pass, tau_w); % Resolve a parte da integral
tau_init_scalar = integral_tau / (w_ph - w_pl); % Divide pelo intervalo
%Ele representa o "atraso alvo" perfeito que o otimizador vai tentar atingir.
fprintf('O tau_init (atraso alvo médio da Eq. 50) é: %.4f amostras\n', tau_init_scalar);

% Extrai os valores máximo e mínimo, e as suas posições (índices) no vetor
[tau_max] = max(tau_w);
[tau_min] = min(tau_w);


% Imprime os resultados no console
fprintf('Atraso Máximo: %.2f amostras\n', tau_max);
fprintf('Atraso Mínimo: %.2f amostras\n', tau_min);

% Vetor de frequências normalizadas na banda de passagem (rad/amostra)
w_f = 2 * pi * w_pass / Fs; 

J = size(sos_init, 1); % Número total de seções biquadráticas
tau_h = zeros(size(w_f));

for i = 1:J
    % Mapeamento da matriz SOS do MATLAB [b0 b1 b2 a0 a1 a2] para a notação do artigo
    % Normalizando pelo termo líder de cada polinômio (caso b0 ou a0 ~= 1)
    a1 = sos_init(i, 2) / sos_init(i, 1);
    a0 = sos_init(i, 3) / sos_init(i, 1);
    
    b1 = sos_init(i, 5) / sos_init(i, 4);
    b0 = sos_init(i, 6) / sos_init(i, 4);
    
    % Equações (4) a (7)
    alfa_n = 1 - a0^2 + a1*(1 - a0)*cos(w_f);
    beta_n = a0^2 + a1^2 + 1 + 2*a0*(2*cos(w_f).^2 - 1) + 2*a1*(a0 + 1)*cos(w_f);
    
    alfa_d = 1 - b0^2 + b1*(1 - b0)*cos(w_f);
    beta_d = b0^2 + b1^2 + 1 + 2*b0*(2*cos(w_f).^2 - 1) + 2*b1*(b0 + 1)*cos(w_f);
    
    % Equação (3): Acumula o somatório das J seções
    tau_h = tau_h - (alfa_n ./ beta_n) + (alfa_d ./ beta_d);
end

tau_h_max=max(tau_h);

tau_h_min=min(tau_h);

Q_tau=100*(tau_h_max-tau_h_min)/(tau_h_max+tau_h_min)

% =========================================================================
% OTIMIZAÇÃO NÃO LINEAR: BARREIRA LOGARÍTMICA + NEWTON MODIFICADO (L2)
% =========================================================================
w_rad = 2 * pi * w_pass(:) / Fs;          % Frequências na banda de passagem (rad/amostra)
tau_elip = grpdelay(sos, w_pass, Fs);     % Atraso fixo do filtro elíptico
tau_elip = tau_elip(:);

% Extrai coeficientes polinomiais iniciais dos M biquads passa-tudo
M = size(sos_allpass, 1);
b0_init = sos_allpass(:, 6) ./ sos_allpass(:, 4);
b1_init = sos_allpass(:, 5) ./ sos_allpass(:, 4);
c_init  = [b0_init; b1_init];



% =========================================================================
% PARÂMETROS AJUSTADOS DO SOLVER
% =========================================================================
eps_s = 0.005; % r_max = 0.995 (espaço suficiente para o pico em 20 Hz)
[A_est, b_est] = monta_matriz_estabilidade(M, eps_s);

opts.mu0        = 1e-3;   % Barreira inicial suave (não expulsa polos de z = +1)
opts.gamma      = 0.2;    % Redução de mu por ciclo
opts.max_ext    = 10;     % Ciclos da barreira
opts.max_int    = 150;    % Mais iterações internas para acomodar os 8 biquads
opts.tol_ext    = 1e-9;   % Critério de parada da barreira
opts.tol_int    = 1e-7;   % Critério de parada do gradiente
opts.usar_IRLS  = true;   % true = L2 ponderada (derruba pico na borda); false = L2 pura
opts.n_irls     = 6;      % Rodadas de ajuste de peso IRLS após a barreira
opts.verbose    = true;

% --- PASSO 3a: Inicialização com tau_init (médio) ---
fprintf('\n=== Rodando Passo 3a (tau_init medio) ===\n');
x0_a = [c_init; tau_init_scalar];
[x_opt_a, hist_a] = otimiza_barreira_newton(x0_a, M, w_rad, tau_elip, A_est, b_est, opts);
Q_a = calcula_Q_tau(x_opt_a, M, w_rad, tau_elip);

% --- PASSO 3b (opcional): Inicializações com tau_init_max e tau_init_min ---
opts.verbose = true; % Desliga log detalhado para não poluir o console
x0_b = [c_init; tau_max];
[x_opt_b, hist_b] = otimiza_barreira_newton(x0_b, M, w_rad, tau_elip, A_est, b_est, opts);
Q_b = calcula_Q_tau(x_opt_b, M, w_rad, tau_elip);

x0_c = [c_init; tau_min];
[x_opt_c, hist_c] = otimiza_barreira_newton(x0_c, M, w_rad, tau_elip, A_est, b_est, opts);
Q_c = calcula_Q_tau(x_opt_c, M, w_rad, tau_elip);

% --- SELEÇÃO DA MELHOR SOLUÇÃO PELO MENOR Q_tau ---
Q_init = calcula_Q_tau(x0_a, M, w_rad, tau_elip);
[Q_melhor, idx] = min([Q_a, Q_b, Q_c]);
solucoes = {x_opt_a, x_opt_b, x_opt_c};
nomes    = {'3a (tau_init)', '3b (tau_max)', '3b (tau_min)'};
x_final  = solucoes{idx};

fprintf('\n================ RESULTADO FINAL ================\n');
fprintf('Q_tau ANTES da otimização:      %.4f %%\n', Q_init);
fprintf('Q_tau Passo 3a (tau_init):      %.4f %% (modificações Newton: %d)\n', Q_a, hist_a.n_mod);
fprintf('Q_tau Passo 3b (tau_max):       %.4f %% (modificações Newton: %d)\n', Q_b, hist_b.n_mod);
fprintf('Q_tau Passo 3b (tau_min):       %.4f %% (modificações Newton: %d)\n', Q_c, hist_c.n_mod);
fprintf('Melhor solução: %s -> Q_tau = %.4f %%, tau* = %.2f amostras\n', ...
        nomes{idx}, Q_melhor, x_final(end));

% --- RECONSTRUÇÃO DA MATRIZ SOS FINAL E GRÁFICOS COMPARATIVOS ---
sos_ap_opt = monta_sos_allpass(x_final, M);
sos_opt    = [sos; sos_ap_opt];

tau_antes  = grpdelay(sos_init, w_pass, Fs);
tau_depois = grpdelay(sos_opt,  w_pass, Fs);

figure('Name', 'Comparação do Atraso de Grupo (Banda de Passagem)', 'Position', [150, 150, 950, 420]);
subplot(1,2,1);
plot(w_pass, tau_antes, 'r--', 'LineWidth', 1.4); hold on;
plot(w_pass, tau_depois, 'b-', 'LineWidth', 1.8);
yline(x_final(end), 'k:', 'LineWidth', 1.2);
xlabel('Frequência (Hz)'); ylabel('Atraso de Grupo (amostras)');
title(sprintf('Equalização L_2 (Q_\\tau: %.2f%% \\rightarrow %.2f%%)', Q_init, Q_melhor));
legend('Antes (H_{init})', 'Depois (Otimizado)', '\tau^* ótimo', 'Location', 'best');
grid on;

subplot(1,2,2);
[z_opt, p_opt, ~] = sos2zp(sos_opt);
zplane(z_opt, p_opt);
title(sprintf('Polos e Zeros Otimizados (r_{max} = %.2f)', 1 - eps_s));
grid on;