function [x, hist] = otimiza_barreira_newton(x0, M, w_rad, tau_elip, A_est, b_est, opts)
    x = x0(:);
    N = length(w_rad);
    m = size(A_est, 1);

    if any(b_est - A_est * x <= 0)
        error('Ponto inicial x0 viola as restrições (verifique eps_s e se b1_init < 0).');
    end

    w_peso = ones(N, 1) / N; % Começa com norma L2 uniforme
    mu = opts.mu0;
    hist.n_mod = 0;
    hist.f_vals = [];

    % ---------- FASE 1: BARREIRA LOGARÍTMICA + NEWTON MODIFICADO ----------
    for k_ext = 1:opts.max_ext
        [x, f_val, g_norm, k_int, n_mod] = newton_modificado_interno( ...
            x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est, opts.max_int, opts.tol_int);
        
        hist.n_mod = hist.n_mod + n_mod;
        hist.f_vals(end+1) = f_val;

        if opts.verbose
            Q_cur = calcula_Q_tau(x, M, w_rad, tau_elip);
            fprintf('Ciclo %2d | mu=%.1e | it=%3d | mod=%2d | f=%.3e | ||g||=%.1e | Q_tau=%.3f%%\n', ...
                    k_ext, mu, k_int, n_mod, f_val, g_norm, Q_cur);
        end

        if m * mu < opts.tol_ext
            break;
        end
        mu = opts.gamma * mu;
    end

    % ---------- FASE 2 (OPCIONAL): L2 PONDERADA (IRLS) PARA REDUZIR PICO NA BORDA ----------
    if opts.usar_IRLS
        mu_fino = max(mu, 1e-10);
        for k_irls = 1:opts.n_irls
            % Calcula erro atual e reforça o peso onde |e_g| é maior (regra de Lawson)
            eg = calcula_erro_eg(x, M, w_rad, tau_elip);
            w_peso = w_peso .* (abs(eg) + 1e-4).^0.7;
            w_peso = w_peso / sum(w_peso);

            [x, f_val, g_norm, k_int, n_mod] = newton_modificado_interno( ...
                x, mu_fino, M, w_rad, tau_elip, w_peso, A_est, b_est, opts.max_int, opts.tol_int);
            
            hist.n_mod = hist.n_mod + n_mod;
            if opts.verbose
                Q_cur = calcula_Q_tau(x, M, w_rad, tau_elip);
                fprintf('IRLS  %2d | it=%3d | mod=%2d | f_w=%.3e | ||g||=%.1e | Q_tau=%.3f%%\n', ...
                        k_irls, k_int, n_mod, f_val, g_norm, Q_cur);
            end
        end
    end
end