% =========================================================================
% REGIÃO VIÁVEL CONVEXA NO PLANO (b1, b0) - INDEPENDENTE DO OTIMIZADOR
% =========================================================================
clear;
clc;
close all;

eps_s = 0.005;
r_max = 1 - eps_s;

% Vértices dos triângulos no plano (b1, b0)
% Região viável X_i (b1 < 0)
x_viavel = [-2*r_max, 0, 0];
y_viavel = [r_max^2,  r_max^2, -r_max^2];

% Metade excluída do triângulo de Jury (b1 >= 0)
x_excl = [0, 2*r_max, 0];
y_excl = [r_max^2, r_max^2, -r_max^2];

% Limite teórico de estabilidade (|z| = 1)
x_unit = [-2, 2, 0, -2];
y_unit = [1,  1, -1, 1];

% Dois pontos arbitrários no interior de X_i e sua combinação convexa
c1     = [-1.35,  0.70];
c2     = [-0.35, -0.40];
lambda = 0.5;
c_lam  = lambda * c1 + (1 - lambda) * c2;

% =========================================================================
% PLOTAGEM
% =========================================================================
fig_jury = figure('Name', 'Região Viável Convexa - Plano (b1, b0)', ...
                  'Color', 'w', 'Position', [150, 150, 680, 520]);
hold on; grid on; box on;

% Regiões e limite unitário
h_excl = fill(x_excl, y_excl, [0.88 0.88 0.88], ...
              'FaceAlpha', 0.65, 'EdgeColor', [0.55 0.55 0.55], ...
              'LineStyle', ':', 'LineWidth', 1.1);
h_viav = fill(x_viavel, y_viavel, [0.12 0.47 0.71], ...
              'FaceAlpha', 0.16, 'EdgeColor', [0.05 0.28 0.55], ...
              'LineStyle', '--', 'LineWidth', 1.5);
h_unit = plot(x_unit, y_unit, 'k:', 'LineWidth', 0.9);

% Eixos coordenados
xline(0, 'k-', 'LineWidth', 0.7, 'HandleVisibility', 'off');
yline(0, 'k-', 'LineWidth', 0.7, 'HandleVisibility', 'off');

% Vértices abertos da região viável (reforçam desigualdade estrita)
plot(x_viavel, y_viavel, 'o', 'MarkerSize', 5.5, ...
     'MarkerEdgeColor', [0.05 0.28 0.55], 'MarkerFaceColor', 'w', ...
     'LineWidth', 1.2, 'HandleVisibility', 'off');

% Segmento e pontos da combinação convexa
h_seg = plot([c1(1), c2(1)], [c1(2), c2(2)], '-', ...
             'Color', [0.80 0.15 0.15], 'LineWidth', 1.6);
plot([c1(1), c_lam(1), c2(1)], [c1(2), c_lam(2), c2(2)], 'o', ...
     'MarkerSize', 6, 'MarkerEdgeColor', [0.80 0.15 0.15], ...
     'MarkerFaceColor', [0.80 0.15 0.15], 'HandleVisibility', 'off');

% Rótulos dos pontos e regiões
text(c1(1) + 0.06,    c1(2) + 0.06,    '$\mathbf{c}^{(1)}$', ...
     'Interpreter', 'latex', 'FontSize', 11, 'Color', [0.75 0.10 0.10]);
text(c2(1) + 0.06,    c2(2) - 0.02,    '$\mathbf{c}^{(2)}$', ...
     'Interpreter', 'latex', 'FontSize', 11, 'Color', [0.75 0.10 0.10]);
text(c_lam(1) + 0.07, c_lam(2) + 0.06, '$\mathbf{c}_\lambda$', ...
     'Interpreter', 'latex', 'FontSize', 11, 'Color', [0.75 0.10 0.10]);

text(-0.45, 0.72, '$\mathcal{X}_i$', ...
     'Interpreter', 'latex', 'FontSize', 13, 'Color', [0.05 0.28 0.55]);
text(0.55, 0.50, 'Exclu\''ida ($b_{1i} \ge 0$)', ...
     'Interpreter', 'latex', 'FontSize', 10, 'Color', [0.40 0.40 0.40]);

% Rótulos das fronteiras principais
text(-1.25, 1.07, '$b_{0i} = r_{\max}^2$', ...
     'Interpreter', 'latex', 'FontSize', 9.5, 'Color', [0.05 0.28 0.55]);
text(-1.95, -0.20, '$-b_{0i} - r_{\max}b_{1i} = r_{\max}^2$', ...
     'Interpreter', 'latex', 'FontSize', 9.5, 'Color', [0.05 0.28 0.55], ...
     'Rotation', -44);

% Formatação final
xlabel('$b_{1i}$', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('$b_{0i}$', 'Interpreter', 'latex', 'FontSize', 12);
title(sprintf('Regi\\~ao Vi\\''avel Convexa $\\mathcal{X}_i$ ($r_{\\max} = %.3f$)', r_max), ...
      'Interpreter', 'latex', 'FontSize', 12);
xlim([-2.25, 2.25]);
ylim([-1.20, 1.25]);

legend([h_viav, h_excl, h_unit, h_seg], ...
       {'Regi\~ao vi\''avel $\mathcal{X}_i$ ($b_{1i} < 0$)', ...
        'Regi\~ao exclu\''ida ($b_{1i} \ge 0$)', ...
        'Limite $|z| = 1$', ...
        'Combina\c{c}\~ao convexa $\mathbf{c}_\lambda \in \mathcal{X}_i$'}, ...
       'Interpreter', 'latex', 'Location', 'southoutside', ...
       'NumColumns', 2, 'FontSize', 9.5);

% Exportação vetorial para Overleaf
exportgraphics(fig_jury, 'regiao_viavel_jury.pdf', 'ContentType', 'vector');