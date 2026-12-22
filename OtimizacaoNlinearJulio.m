% =========================================================================
% PASSO 1: Projeto do Filtro Elíptico Inicial (Initial Guess)
% =========================================================================

clear; 
clc; 
close all;

% Parâmetros do Módulo de Aquisição
Fs = 2500;      % Frequência de amostragem em Hz
Fpass = 20;     % Frequência de corte da banda de passagem em Hz (Microgravidade)
Fstop = 40;     % Frequência de início da banda de rejeição em Hz (Vibração)
Apass = 0.001;    % Ripple máximo tolerado na banda de passagem (dB)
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

%  ganho global 'g' no numerador (b0, b1, b2) 
sos(1, 1:3) = sos(1, 1:3) * g;

[h, w] = freqz(sos, 4096, Fs);
[gd, w_gd] = grpdelay(sos, 4096, Fs);

% =========================================================================
% PLOTAGEM DOS GRÁFICOS (Eixo X focado entre 0 e 100 Hz)
% =========================================================================
figure('Name', 'Análise do Filtro Elíptico', 'Position', [100, 100, 800, 600]);

% Gráfico 1: Magnitude (Eixo Y em dB [Log], Eixo X em Hz [Linear])
subplot(2,1,1);
plot(w, 20*log10(abs(h)), 'LineWidth', 1.5, 'Color', '#006A38'); % Verde UEL
grid on; 
title('Resposta em Magnitude sem otimizar');
xlabel('Frequência (Hz)');
ylabel('Magnitude (dB)');
ylim([-80 5]);
xlim([0 100]); 
xticks(0:10:100); % Força marcadores a cada 10 Hz
xline(Fpass, 'r--', 'Fim do Passband', 'LabelHorizontalAlignment', 'left');
xline(Fstop, 'k--', 'Início do Stopband', 'LabelHorizontalAlignment', 'left');

% Gráfico 2: Atraso de Grupo (Eixo Y em Amostras [Linear], Eixo X em Hz [Linear])
subplot(2,1,2);
plot(w_gd, gd, 'LineWidth', 1.5, 'Color', '#D32F2F'); % Vermelho
grid on;
title('Atraso de Grupo / Group Delay sem otimizar');
xlabel('Frequência (Hz)');
ylabel('Atraso (Amostras)');
xlim([0 100]); 
xticks(0:10:100); % Alinhamento perfeito com o gráfico de cima
xline(Fpass, 'r--', 'Fim do Passband', 'LabelHorizontalAlignment', 'left');
xline(Fstop, 'k--', 'Início do Stopband', 'LabelHorizontalAlignment', 'left');

% =========================================================================
% EXTRAÇÃO DA FUNÇÃO DE TRANSFERÊNCIA H(z)
% =========================================================================



% Define o tempo de amostragem (Ts)
Ts = 1/Fs;

% Cria o objeto da função de transferência no domínio discreto.
% O parâmetro 'z^-1' força a exibição 
% (potências negativas de z, representando amostras passadas).

[b, a] = zp2tf(z, p, k);
H_z = tf(b, a, Ts, 'Variable', 'z^-1');

% Exibe a equação completa no console
disp('Função de Transferência do Filtro H(z):');
H_z;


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

sos_init(1, 1:3) = sos_init(1, 1:3);

% Calcula a resposta em frequência e o atraso diretamente da matriz em cascata!
[h_init_tf, w] = freqz(sos_init, 4096, Fs);
[gd_init_tf, w_gd_init] = grpdelay(sos_init, 4096, Fs);

% =========================================================================
% PLOTAGEM DO MAPA DE POLOS E ZEROS (PLANO Z)
% =========================================================================
% 1. Extração matemática das raízes (Zeros e Polos) a partir das matrizes SOS
[z_orig, p_orig, ~] = sos2zp(sos);
[z_init, p_init, ~] = sos2zp(sos_init);

figure('Name', 'Mapa de Polos e Zeros (Plano Z)', 'Position', [200, 200, 900, 450]);

% Gráfico 1: Filtro Elíptico Original (ANTES)
subplot(1,2,1);
zplane(z_orig, p_orig); 
title('ANTES: Apenas Filtro Elíptico');
grid on;

% Gráfico 2: Filtro Elíptico + 8 Biquads All-Pass (DEPOIS / Chute Inicial)
subplot(1,2,2);
zplane(z_init, p_init); 
title('DEPOIS: Elíptico + 8 Biquads Passa-Tudo');
grid on;


% =========================================================================
% CÁLCULO DE TAU_INIT PELA EQUAÇÃO (50) DO ARTIGO
% =========================================================================

% Defini os limites da integral (w_pl e w_ph). 
% Para o PAANDA III, a banda passa vai de 0 a 20 Hz (Fpass).
w_pl = 0;
w_ph = Fpass;

% Criamos o vetor de frequências para a integral com alta resolução
num_pontos = 4096;
w_pass = linspace(w_pl, w_ph, num_pontos);

% 2. O termo tau(w) é extraído diretamente da matriz
tau_w = grpdelay(sos_init, w_pass, Fs);

% 3. Aplicamos a Equação (50) utilizando integração numérica (trapz)

integral_tau = trapz(w_pass, tau_w); % Resolve a parte da integral
tau_init_scalar = integral_tau / (w_ph - w_pl); % Divide pelo intervalo

%Ele representa o "atraso alvo" perfeito que o otimizador vai tentar atingir.
fprintf('O tau_init (atraso alvo médio da Eq. 50) é: %.4f amostras\n', tau_init_scalar);

% Extrai os valores máximo e mínimo, e as suas posições (índices) no vetor
tau_max = max(tau_w);
tau_min = min(tau_w);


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

Q_tau=100*(tau_h_max-tau_h_min)/(tau_h_max+tau_h_min);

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
opts.max_ext    = 20;     % Suficiente para m*mu < tol_ext
opts.max_int    = 200;    % Iterações internas máximas por ciclo de barreira
opts.tol_ext    = 1e-9;   % Critério de parada da barreira (m*mu < tol_ext)
opts.tol_int    = 1e-6;   % Critério de parada no gradiente escalado ||g_hat||_2
opts.verbose    = true;

% --- PASSO 3a: Inicialização com tau_init (médio) ---
fprintf('\n=== Rodando Passo 3a (tau_init medio) ===\n');
x0_a = [c_init; tau_init_scalar];
[x_opt_a, hist_a] = otimiza_barreira_newton(x0_a, M, w_rad, tau_elip, A_est, b_est, opts);
Q_a = calcula_Q_tau(x_opt_a, M, w_rad, tau_elip);

% --- PASSO 3b: Inicializações com tau_max e tau_min ---
fprintf('\n=== Rodando Passo 3b (tau_max) ===\n');
x0_b = [c_init; tau_max];
[x_opt_b, hist_b] = otimiza_barreira_newton(x0_b, M, w_rad, tau_elip, A_est, b_est, opts);
Q_b = calcula_Q_tau(x_opt_b, M, w_rad, tau_elip);

fprintf('\n=== Rodando Passo 3b (tau_min) ===\n');
x0_c = [c_init; tau_min];
[x_opt_c, hist_c] = otimiza_barreira_newton(x0_c, M, w_rad, tau_elip, A_est, b_est, opts);
Q_c = calcula_Q_tau(x_opt_c, M, w_rad, tau_elip);

% --- SELEÇÃO DA MELHOR SOLUÇÃO PELO MENOR Q_tau ---
Q_init          = calcula_Q_tau(x0_a, M, w_rad, tau_elip);
[Q_melhor, idx] = min([Q_a, Q_b, Q_c]);
solucoes        = {x_opt_a, x_opt_b, x_opt_c};
historicos      = {hist_a, hist_b, hist_c};
nomes           = {'3a (tau_init)', '3b (tau_max)', '3b (tau_min)'};
x_final         = solucoes{idx};
hist_melhor     = historicos{idx};

fprintf('\n================ RESULTADO FINAL ================\n');
fprintf('Q_tau ANTES da otimização:      %.4f %%\n', Q_init);
fprintf('Q_tau Passo 3a (tau_init):      %.4f %% (it=%d | mod=%d | conv=%d)\n', ...
        Q_a, length(hist_a.grad_norm), hist_a.n_mod, hist_a.convergiu);
fprintf('Q_tau Passo 3b (tau_max):       %.4f %% (it=%d | mod=%d | conv=%d)\n', ...
        Q_b, length(hist_b.grad_norm), hist_b.n_mod, hist_b.convergiu);
fprintf('Q_tau Passo 3b (tau_min):       %.4f %% (it=%d | mod=%d | conv=%d)\n', ...
        Q_c, length(hist_c.grad_norm), hist_c.n_mod, hist_c.convergiu);
fprintf('Melhor solução: %s -> Q_tau = %.4f %%, tau* = %.2f amostras\n', ...
        nomes{idx}, Q_melhor, x_final(end));
fprintf(['Diagnóstico KKT (melhor): ||g_hat||=%.2e | ||g||=%.2e | m*mu=%.2e | ' ...
         'lmin(H_hat)=%.2e | min(s)=%.2e | max(cond(H))=%.2e | max(cond(H_hat))=%.2e | conv=%d\n'], ...
        hist_melhor.g_hat_final, hist_melhor.g_raw_final, size(A_est,1)*hist_melhor.mu_final, ...
        hist_melhor.lambda_min_final, hist_melhor.min_s, ...
        max(hist_melhor.cond_H), max(hist_melhor.cond_H_hat), hist_melhor.convergiu);





% =========================================================================
% GRÁFICOS DE ATRASO DE GRUPO — ANTES/DEPOIS E ZOOM NO OTIMIZADO (PASSO 3)
% =========================================================================
f_hz = w_rad(:) * Fs / (2 * pi);

% Atraso de grupo ANTES (H_init = Elíptico + seções passa-tudo iniciais)
b0_init     = x0_a(1:M);
b1_init     = x0_a(M+1:2*M);
sos_ap_init = [b0_init(:), b1_init(:), ones(M, 1), ones(M, 1), b1_init(:), b0_init(:)];
gd_init     = grpdelay(sos_ap_init, f_hz, Fs);
tau_antes   = tau_elip(:) + gd_init(:);

% Atraso de grupo DEPOIS (solução do Passo 3: x_final)
b0_opt      = x_final(1:M);
b1_opt      = x_final(M+1:2*M);
sos_ap_opt  = [b0_opt(:), b1_opt(:), ones(M, 1), ones(M, 1), b1_opt(:), b0_opt(:)];
gd_opt      = grpdelay(sos_ap_opt, f_hz, Fs);
tau_depois  = tau_elip(:) + gd_opt(:);
tau_star    = x_final(end);

Q_antes_plot  = calcula_Q_tau(x0_a, M, w_rad, tau_elip);
Q_depois_plot = calcula_Q_tau(x_final, M, w_rad, tau_elip);

% --- JANELA 1: Comparação Antes vs. Depois ---
fig_gd1 = figure('Name', 'Equalização L2 — Antes vs. Depois', ...
                 'Color', 'w', 'Position', [100, 120, 520, 480]);

plot(f_hz, tau_antes, 'r--', 'LineWidth', 1.5);
hold on; grid on; box on;
plot(f_hz, tau_depois, 'b-', 'LineWidth', 1.8);
plot(f_hz, tau_star * ones(size(f_hz)), 'k:', 'LineWidth', 1.3);

xlim([0, Fpass]);
ylim([50 * floor(min(tau_antes) / 50), 50 * ceil((tau_star + 25) / 50)]);
xlabel('Frequência (Hz)');
ylabel('Atraso de Grupo (amostras)');
title(sprintf('Equalização L_2 (Q_\\tau: %.4f%% \\rightarrow %.4f%%)', ...
              Q_antes_plot, Q_depois_plot));
legend('Antes (H_{init})', 'Depois (Otimizado)', '\tau^* ótimo', ...
       'Location', 'west');

% --- JANELA 2: Zoom apenas no Atraso de Grupo Otimizado vs. tau* ---
fig_gd2 = figure('Name', 'Atraso de Grupo Otimizado (Zoom)', ...
                 'Color', 'w', 'Position', [650, 120, 520, 480]);

plot(f_hz, tau_depois, 'b-', 'LineWidth', 1.8);
hold on; grid on; box on;
plot(f_hz, tau_star * ones(size(f_hz)), 'k:', 'LineWidth', 1.4);

err_max = max(abs(tau_depois - tau_star));
margem  = max(1.6 * err_max, 1e-3);
xlim([0, Fpass]);
ylim([tau_star - margem, tau_star + margem]);
ytickformat('%.2f');

xlabel('Frequência (Hz)');
ylabel('Atraso de Grupo (amostras)');
title(sprintf('Atraso de Grupo Otimizado (\\tau^* = %.2f amostras, Q_\\tau = %.4f%%)', ...
              tau_star, Q_depois_plot));
legend('Depois (Otimizado)', sprintf('\\tau^* ótimo (%.2f amostras)', tau_star), ...
       'Location', 'best');










% =========================================================================
% GRÁFICOS DE CONVERGÊNCIA E CONDICIONAMENTO DA HESSIANA
% =========================================================================
iter  = 1:length(hist_melhor.grad_norm);
fases = hist_melhor.fase_inicio(2:end); % Ignora a iteração 1

fig_conv = figure('Name', 'Análise de Convergência e Condicionamento', ...
                  'Color', 'w', 'Position', [120, 100, 880, 640]);

% --- Painel 1: Norma-2 do gradiente escalado ---
ax1 = subplot(2, 1, 1);
h_grad = semilogy(iter, hist_melhor.grad_norm, 'b-o', ...
                  'LineWidth', 1.3, 'MarkerSize', 3.5, 'MarkerFaceColor', 'b');
hold on; grid on; box on;
h_tol = yline(opts.tol_int, 'r--', 'LineWidth', 1.2);

h_fase = gobjects(0);
for j = 1:length(fases)
    if j == 1
        h_fase = xline(fases(j), ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.0);
    else
        xline(fases(j), ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end
end

ylabel('$\|\hat{\mathbf{g}}_k\|_2 = \|\mathbf{D}_k \nabla \phi_\mu(\mathbf{x}_k)\|_2$', ...
       'Interpreter', 'latex', 'FontSize', 12);
title(sprintf('Convergência do Solver — %s (total = %d iterações, mod. Cholesky = %d)', ...
              nomes{idx}, length(iter), hist_melhor.n_mod), 'FontSize', 11);
if ~isempty(h_fase)
    legend([h_grad, h_tol, h_fase], ...
           {'$\|\hat{\mathbf{g}}_k\|_2$ (escalado)', ...
            sprintf('$\\mathrm{tol}_{\\mathrm{int}} = %.0e$', opts.tol_int), ...
            'Redu\c{c}\~ao de $\mu$'}, ...
           'Interpreter', 'latex', 'Location', 'northeast');
else
    legend([h_grad, h_tol], ...
           {'$\|\hat{\mathbf{g}}_k\|_2$ (escalado)', ...
            sprintf('$\\mathrm{tol}_{\\mathrm{int}} = %.0e$', opts.tol_int)}, ...
           'Interpreter', 'latex', 'Location', 'northeast');
end

% --- Painel 2: Número de condição da Hessiana (bruta vs. escalada) ---
ax2 = subplot(2, 1, 2);
h_cond = semilogy(iter, hist_melhor.cond_H, '-s', ...
                  'Color', [0.85 0.33 0.10], 'LineWidth', 1.3, ...
                  'MarkerSize', 3.5, 'MarkerFaceColor', [0.85 0.33 0.10]);
hold on; grid on; box on;
h_cond_hat = semilogy(iter, hist_melhor.cond_H_hat, '-^', ...
                      'Color', [0.00 0.45 0.74], 'LineWidth', 1.3, ...
                      'MarkerSize', 3.5, 'MarkerFaceColor', [0.00 0.45 0.74]);
h_lim = yline(1e12, 'k--', 'LineWidth', 1.1);

for j = 1:length(fases)
    xline(fases(j), ':', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.0, 'HandleVisibility', 'off');
end

xlabel('Itera\c{c}\~ao acumulada $k$', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('N\''umero de condi\c{c}\~ao', 'Interpreter', 'latex', 'FontSize', 12);
title('Evolu\c{c}\~ao do Condicionamento: Hessiana Bruta $\mathbf{H}_k$ vs. Escalada $\hat{\mathbf{H}}_k$', ...
      'Interpreter', 'latex', 'FontSize', 11);
legend([h_cond, h_cond_hat, h_lim], ...
       {'$\kappa(\mathbf{H}_k)$ (bruta)', ...
        '$\kappa(\hat{\mathbf{H}}_k)$ (escalada)', ...
        'Refer\^encia $10^{12}$'}, ...
       'Interpreter', 'latex', 'Location', 'northwest');

linkaxes([ax1, ax2], 'x');
xlim([1, max(2, length(iter))]);


% =========================================================================
% PREPARAÇÃO DA GRADE DE OTIMIZAÇÃO (512 PONTOS) PARA OS EXPERIMENTOS
% =========================================================================
num_pontos_opt = 512;
w_pass_opt     = linspace(0, Fpass, num_pontos_opt);
w_rad_opt      = 2 * pi * w_pass_opt(:) / Fs;
tau_elip_opt   = grpdelay(sos, w_pass_opt, Fs);
tau_elip_opt   = tau_elip_opt(:);

opts_exp         = opts;
opts_exp.verbose = false;

% =========================================================================
% EXPERIMENTO 1: SENSIBILIDADE À MARGEM DE ESTABILIDADE (eps_s)
% =========================================================================
eps_list = [2e-2, 1e-2, 5e-3, 2e-3, 1e-3, 5e-4];
n_eps    = length(eps_list);

Q_eps            = zeros(n_eps, 1);
tau_eps          = zeros(n_eps, 1);
r_polos_max      = zeros(n_eps, 1);
iter_eps         = zeros(n_eps, 1);
nmod_eps         = zeros(n_eps, 1);
cond_max_eps     = zeros(n_eps, 1);
cond_hat_max_eps = zeros(n_eps, 1);
ghat_final_eps   = zeros(n_eps, 1);
lmin_eps         = zeros(n_eps, 1);
conv_eps         = false(n_eps, 1);

fprintf('\n================ VARREDURA DE eps_s (grade = %d pts) ================\n', num_pontos_opt);
t_eps = tic;

for e_idx = 1:n_eps
    eps_cur = eps_list(e_idx);
    [A_e, b_e] = monta_matriz_estabilidade(M, eps_cur);

    x0_list = {x0_a, x0_b, x0_c};
    Q_cand  = inf(1, 3);
    x_cand  = cell(1, 3);
    h_cand  = cell(1, 3);

    for s_idx = 1:3
        if any(b_e - A_e * x0_list{s_idx} <= 0)
            error('Chute inicial viola r_max para eps_s = %.4g. Reduza r_k inicial.', eps_cur);
        end
        [x_tmp, h_tmp] = otimiza_barreira_newton( ...
            x0_list{s_idx}, M, w_rad_opt, tau_elip_opt, A_e, b_e, opts_exp);
        % Avalia Q_tau na grade densa (4096 pontos)
        Q_cand(s_idx) = calcula_Q_tau(x_tmp, M, w_rad, tau_elip);
        x_cand{s_idx} = x_tmp;
        h_cand{s_idx} = h_tmp;
    end

    [Q_best_e, best_s] = min(Q_cand);
    x_best_e           = x_cand{best_s};
    h_best_e           = h_cand{best_s};

    % Maior módulo real entre todos os polos das M seções
    b0_opt = x_best_e(1:M);
    b1_opt = x_best_e(M+1:2*M);
    r_max_cur = 0;
    for i = 1:M
        polos_i   = roots([1, b1_opt(i), b0_opt(i)]);
        r_max_cur = max(r_max_cur, max(abs(polos_i)));
    end

    Q_eps(e_idx)            = Q_best_e;
    tau_eps(e_idx)          = x_best_e(end);
    r_polos_max(e_idx)      = r_max_cur;
    iter_eps(e_idx)         = length(h_best_e.grad_norm);
    nmod_eps(e_idx)         = h_best_e.n_mod;
    cond_max_eps(e_idx)     = max(h_best_e.cond_H);
    cond_hat_max_eps(e_idx) = max(h_best_e.cond_H_hat);
    ghat_final_eps(e_idx)   = h_best_e.g_hat_final;
    lmin_eps(e_idx)         = h_best_e.lambda_min_final;
    conv_eps(e_idx)         = h_best_e.convergiu;
end

fprintf('Varredura de eps_s concluída em %.2f s.\n\n', toc(t_eps));

T_eps = table(eps_list(:), 1 - eps_list(:), r_polos_max, Q_eps, tau_eps, ...
              iter_eps, nmod_eps, cond_max_eps, cond_hat_max_eps, ...
              ghat_final_eps, lmin_eps, conv_eps, ...
              'VariableNames', {'eps_s', 'r_max', 'max_abs_p', 'Q_tau_pct', 'tau_opt', ...
                                'Iter', 'n_mod', 'max_cond_H', 'max_cond_Hhat', ...
                                'g_hat_final', 'lmin_Hhat', 'Convergiu'});
disp(T_eps);

% Gráficos da varredura de eps_s
fig_eps = figure('Name', 'Sensibilidade à Margem de Estabilidade (eps_s)', ...
                 'Color', 'w', 'Position', [140, 110, 880, 620]);

ax_e1 = subplot(2, 1, 1);
semilogx(eps_list, Q_eps, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'b');
grid on; box on;
ylabel('$Q_\tau$ (\%)', 'Interpreter', 'latex', 'FontSize', 12);
title('Impacto da Margem de Estabilidade $\varepsilon_s$ no Erro de Equaliza\c{c}\~ao', ...
      'Interpreter', 'latex', 'FontSize', 11);

ax_e2 = subplot(2, 1, 2);
loglog(eps_list, cond_max_eps, '-s', 'Color', [0.85 0.33 0.10], ...
       'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', [0.85 0.33 0.10]);
hold on; grid on; box on;
loglog(eps_list, cond_hat_max_eps, '-^', 'Color', [0.00 0.45 0.74], ...
       'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', [0.00 0.45 0.74]);
%yline(1e12, 'k--', 'LineWidth', 1.1);
xlabel('Margem de estabilidade $\varepsilon_s = 1 - r_{\max}$', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('Pico do n\''umero de condi\c{c}\~ao', 'Interpreter', 'latex', 'FontSize', 12);
title('Pico do Condicionamento vs. $\varepsilon_s$: $\mathbf{H}$ vs. $\hat{\mathbf{H}}$', ...
      'Interpreter', 'latex', 'FontSize', 11);
legend({'$\max_k \kappa(\mathbf{H}_k)$ (bruta)', ...
        '$\max_k \kappa(\hat{\mathbf{H}}_k)$ (escalada)'}, ...
       'Interpreter', 'latex', 'Location', 'northeast');

linkaxes([ax_e1, ax_e2], 'x');

% =========================================================================
% EXPERIMENTO 2: ROBUSTEZ A MÍNIMOS LOCAIS (MULTI-START)
% =========================================================================
N_runs   = 30;
rng(42); % Semente fixa para reprodutibilidade

eps_nom = eps_s; % Usa o eps_s nominal (0.005)
[A_nom, b_nom] = monta_matriz_estabilidade(M, eps_nom);
wp_rad  = 2 * pi * Fpass / Fs;
r_lim   = 0.98 * (1 - eps_nom);

Q_ms        = nan(N_runs, 1);
tau_ms      = nan(N_runs, 1);
f_ms        = nan(N_runs, 1);
iter_ms     = zeros(N_runs, 1);
nmod_ms     = zeros(N_runs, 1);
cond_ms     = nan(N_runs, 1);
cond_hat_ms = nan(N_runs, 1);
ghat_ms     = nan(N_runs, 1);
lmin_ms     = nan(N_runs, 1);
conv_ms     = false(N_runs, 1);
x_ms_all    = cell(N_runs, 1);

fprintf('\n================ MULTI-START (%d rodadas | eps_s = %.4f) ================\n', ...
        N_runs, eps_nom);
t_ms = tic;

for r_idx = 1:N_runs
    % Sorteio de polos estritamente no interior da região viável (semiplano direito)
    r_rand  = 0.85 + (r_lim - 0.85) * rand(M, 1);
    w_rand  = (0.05 + (1.20 - 0.05) * rand(M, 1)) * wp_rad;
    b0_rand = r_rand.^2;
    b1_rand = -2 .* r_rand .* cos(w_rand);
    c_rand  = [b0_rand; b1_rand];

    % Monta as seções passa-tudo sorteadas para estimar a faixa inicial de tau
    sos_ap_rand = [b0_rand, b1_rand, ones(M, 1), ones(M, 1), b1_rand, b0_rand];
    gd_ap_rand  = grpdelay(sos_ap_rand, w_pass_opt, Fs);
    tau_w_rand  = tau_elip_opt + gd_ap_rand(:);

    % Sorteia tau_0 dentro de [min(tau_w), max(tau_w)]
    tau0_rand = min(tau_w_rand) + (max(tau_w_rand) - min(tau_w_rand)) * rand();
    x0_rand   = [c_rand; tau0_rand];

    if any(b_nom - A_nom * x0_rand <= 0)
        fprintf('Rodada %2d: chute inicial inviável (pulada).\n', r_idx);
        continue;
    end

    try
        [x_run, h_run] = otimiza_barreira_newton( ...
            x0_rand, M, w_rad_opt, tau_elip_opt, A_nom, b_nom, opts_exp);

        % Avalia Q_tau na grade densa (4096 pontos)
        Q_ms(r_idx)        = calcula_Q_tau(x_run, M, w_rad, tau_elip);
        tau_ms(r_idx)      = x_run(end);
        f_ms(r_idx)        = h_run.f_vals(end);
        iter_ms(r_idx)     = length(h_run.grad_norm);
        nmod_ms(r_idx)     = h_run.n_mod;
        cond_ms(r_idx)     = max(h_run.cond_H);
        cond_hat_ms(r_idx) = max(h_run.cond_H_hat);
        ghat_ms(r_idx)     = h_run.g_hat_final;
        lmin_ms(r_idx)     = h_run.lambda_min_final;
        conv_ms(r_idx)     = h_run.convergiu;
        x_ms_all{r_idx}    = x_run;
    catch ME
        fprintf('Rodada %2d falhou: %s\n', r_idx, ME.message);
    end
end

fprintf('Multi-start concluído em %.2f s.\n', toc(t_ms));

idx_ok  = conv_ms;
taxa_ok = 100 * mean(idx_ok);

fprintf('\n--- RESUMO ESTATÍSTICO MULTI-START ---\n');
fprintf('Taxa de convergência KKT: %d/%d (%.1f%%)\n', sum(idx_ok), N_runs, taxa_ok);

if any(idx_ok)
    Q_ok   = Q_ms(idx_ok);
    tau_ok = tau_ms(idx_ok);
    [Q_best_ms, pos_best] = min(Q_ok);

    fprintf('Q_tau (%%)    -> min: %.4f | mediana: %.4f | média: %.4f | dp: %.4f | max: %.4f\n', ...
            min(Q_ok), median(Q_ok), mean(Q_ok), std(Q_ok), max(Q_ok));
    fprintf('tau* (am.)   -> min: %.2f   | mediana: %.2f   | média: %.2f   | dp: %.2f   | max: %.2f\n', ...
            min(tau_ok), median(tau_ok), mean(tau_ok), std(tau_ok), max(tau_ok));
    fprintf('Iterações    -> média: %.1f | n_mod médio: %.1f\n', ...
            mean(iter_ms(idx_ok)), mean(nmod_ms(idx_ok)));
    fprintf('Condic. med. -> max(cond(H)): %.2e | max(cond(H_hat)): %.2e | min(lmin_Hhat): %.2e\n', ...
            median(cond_ms(idx_ok)), median(cond_hat_ms(idx_ok)), min(lmin_ms(idx_ok)));
    fprintf('Melhor solução multi-start: Q_tau = %.4f %% | tau* = %.2f amostras\n', ...
            Q_best_ms, tau_ok(pos_best));

% % Gráficos do multi-start
    fig_ms = figure('Name', 'Análise de Robustez — Multi-Start', ...
                    'Color', 'w', 'Position', [160, 140, 960, 420]);

    % Painel esquerdo: dispersão com cores distintas por partida aleatória
    subplot(1, 2, 1);
    cores = turbo(sum(idx_ok));
    h_sc  = scatter(tau_ok, Q_ok, 50, cores, 'filled', 'MarkerFaceAlpha', 0.8);
    hold on; grid on; box on;
    if exist('x_final', 'var') && exist('Q_melhor', 'var')
        h_est = plot(x_final(end), Q_melhor, 'rp', 'MarkerSize', 12, 'MarkerFaceColor', 'r');
        legend([h_sc, h_est], ...
               {'Partidas aleat\''orias (convergidas)', 'Inicializa\c{c}\~ao estruturada (Passo 3)'}, ...
               'Interpreter', 'latex', 'Location', 'best');
    end
    xlabel('Atraso de grupo \''otimo $\tau^*$ (amostras)', 'Interpreter', 'latex', 'FontSize', 11);
    ylabel('Desvio m\''aximo $Q_\tau$ (\%)', 'Interpreter', 'latex', 'FontSize', 11);
    title(sprintf('Dispers\\~ao das Solu\\c{c}\\~oes (%d/%d convergidas)', sum(idx_ok), N_runs), ...
          'Interpreter', 'latex', 'FontSize', 11);

    % Painel direito: histograma sem linha pontilhada
    subplot(1, 2, 2);
    h_hist = histogram(Q_ok, min(12, max(5, round(sqrt(length(Q_ok))))), ...
                       'FaceColor', [0.20 0.45 0.75], 'EdgeColor', 'w');
    grid on; box on;
    ylim([0, max(h_hist.Values) + 2]);
    xlabel('Desvio m\''aximo $Q_\tau$ (\%)', 'Interpreter', 'latex', 'FontSize', 11);
    ylabel('Frequ\^encia (n\''umero de partidas)', 'Interpreter', 'latex', 'FontSize', 11);
    title('Distribui\c{c}\~ao de $Q_\tau$ no Multi-Start', 'Interpreter', 'latex', 'FontSize', 11);
else
    fprintf('Nenhuma rodada satisfez todos os critérios de convergência KKT.\n');
    fprintf('Diagnóstico das não convergidas -> med(||g_hat||)=%.2e | med(lmin_Hhat)=%.2e | med(Iter)=%.1f\n', ...
            median(ghat_ms, 'omitnan'), median(lmin_ms, 'omitnan'), median(iter_ms));
end


