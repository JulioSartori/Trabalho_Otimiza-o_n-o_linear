function [x, hist] = otimiza_barreira_newton(x0, M, w_rad, tau_elip, A_est, b_est, opts)
    x = x0(:);
    N = length(w_rad);
    m = size(A_est, 1);

    if any(b_est - A_est * x <= 0)
        error('Ponto inicial x0 viola as restrições (verifique eps_s e se b1_init < 0).');
    end

    w_peso = ones(N, 1) / N; % Norma L2 uniforme
    mu = opts.mu0;

    hist.n_mod            = 0;
    hist.f_vals           = [];
    hist.grad_norm        = []; % Norma-2 do gradiente escalado ||g_hat||_2
    hist.cond_H           = []; % cond(H_sym)
    hist.cond_H_hat       = []; % cond(H_hat)
    hist.fase_inicio      = [];
    hist.lambda_min_final = NaN; % min(eig(H_hat)) final
    hist.g_hat_final      = NaN;
    hist.g_raw_final      = NaN;
    hist.mu_final         = mu;
    hist.min_s            = NaN;
    hist.convergiu        = false;

    atingiu_ext    = false;
    g_hat_norm     = Inf;
    g_raw_norm     = Inf;
    lambda_min_hat = NaN;

    % ---------- BARREIRA LOGARÍTMICA + NEWTON MODIFICADO ----------
    for k_ext = 1:opts.max_ext
        hist.fase_inicio(end+1) = length(hist.grad_norm) + 1;

        [x, f_val, g_hat_norm, g_raw_norm, k_int, n_mod, ...
         grad_hist, cond_H_hist, cond_Hhat_hist, lambda_min_hat] = ...
            newton_modificado_interno(x, mu, M, w_rad, tau_elip, w_peso, ...
                                      A_est, b_est, opts.max_int, opts.tol_int);

        hist.grad_norm     = [hist.grad_norm, grad_hist];
        hist.cond_H        = [hist.cond_H, cond_H_hist];
        hist.cond_H_hat    = [hist.cond_H_hat, cond_Hhat_hist];
        hist.n_mod         = hist.n_mod + n_mod;
        hist.f_vals(end+1) = f_val;

        if opts.verbose
            Q_cur = calcula_Q_tau(x, M, w_rad, tau_elip);
            fprintf(['Ciclo %2d | mu=%.1e | it=%3d | mod=%2d | f=%.3e | ' ...
                     '||g_hat||=%.1e | lmin=%.1e | Q_tau=%.3f%%\n'], ...
                    k_ext, mu, k_int, n_mod, f_val, g_hat_norm, lambda_min_hat, Q_cur);
        end

        if m * mu < opts.tol_ext
            atingiu_ext = true;
            break;
        end
        mu = opts.gamma * mu;
    end

    s = b_est - A_est * x;
    hist.lambda_min_final = lambda_min_hat;
    hist.g_hat_final      = g_hat_norm;
    hist.g_raw_final      = g_raw_norm;
    hist.mu_final         = mu;
    hist.min_s            = min(s);
    hist.convergiu        = atingiu_ext && (g_hat_norm < opts.tol_int) && ...
                            (hist.min_s > 0) && (hist.lambda_min_final >= -1e-9);
end