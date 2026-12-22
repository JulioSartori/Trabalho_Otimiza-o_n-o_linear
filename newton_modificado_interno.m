function [x, f_val, g_hat_norm, g_raw_norm, k_int, n_mod, ...
          grad_hist, cond_H_hist, cond_Hhat_hist, lambda_min_hat] = ...
    newton_modificado_interno(x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est, max_int, tol_int)

    n              = length(x);
    n_mod          = 0;
    grad_hist      = [];
    cond_H_hist    = [];
    cond_Hhat_hist = [];
    lambda_min_hat = NaN;
    convergiu_int  = false;

    for k_int = 1:max_int
        [phi, grad, H, f_val] = avalia_barreira(x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est);
        H_sym = 0.5 * (H + H');

        % Escalonamento diagonal da Hessiana (antes do teste de convergência)
        diag_scale = 1 ./ sqrt(max(abs(diag(H_sym)), 1e-8));
        H_hat      = (diag_scale * diag_scale') .* H_sym;
        H_hat      = 0.5 * (H_hat + H_hat');
        g_hat      = diag_scale .* grad;

        g_raw_norm     = norm(grad);
        g_hat_norm     = norm(g_hat);
        lambda_min_hat = min(real(eig(H_hat)));

        grad_hist(end+1)      = g_hat_norm;
        cond_H_hist(end+1)    = cond(H_sym);
        cond_Hhat_hist(end+1) = cond(H_hat);

        if g_hat_norm < tol_int
            convergiu_int = true;
            break;
        end

        % Newton Modificado na matriz escalada com controle de condicionamento via rcond(R)
        [R, flag] = chol(H_hat);
        if flag ~= 0 || rcond(R) < 1e-6
            n_mod = n_mod + 1;
            lambda = max(1e-9, 2 * max(0, -lambda_min_hat) + 1e-9);
            while true
                [R, flag] = chol(H_hat + lambda * eye(n));
                if flag == 0 && rcond(R) >= 1e-6
                    break;
                end
                lambda = max(10 * lambda, 1e-9);
                if lambda > 1e6
                    break;
                end
            end
        end

        if flag == 0
            d_hat = -R \ (R' \ g_hat);
            d     = diag_scale .* d_hat;
        else
            d = -diag_scale .* g_hat;
        end

        if grad' * d >= 0 || any(~isfinite(d))
            d = -diag_scale .* g_hat;
        end

        % Limite até a parede de viabilidade (fraction-to-the-boundary)
        s       = b_est - A_est * x;
        Ad      = A_est * d;
        idx_pos = Ad > 0;
        if any(idx_pos)
            alpha = min(1.0, 0.95 * min(s(idx_pos) ./ Ad(idx_pos)));
        else
            alpha = 1.0;
        end

        % Busca linear de Armijo
        c1  = 1e-4;
        gtd = grad' * d;
        while true
            x_cand = x + alpha * d;
            if all(b_est - A_est * x_cand > 0)
                phi_cand = avalia_barreira_valor(x_cand, mu, M, w_rad, tau_elip, w_peso, A_est, b_est);
                if phi_cand <= phi + c1 * alpha * gtd
                    break;
                end
            end
            alpha = 0.5 * alpha;
            if alpha < 1e-13
                break;
            end
        end

        x = x + alpha * d;
        if alpha * norm(d) < 1e-14
            break;
        end
    end

    % Garante que as métricas finais correspondam ao último x atualizado
    if ~convergiu_int
        [~, grad, H, f_val] = avalia_barreira(x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est);
        H_sym      = 0.5 * (H + H');
        diag_scale = 1 ./ sqrt(max(abs(diag(H_sym)), 1e-8));
        H_hat      = (diag_scale * diag_scale') .* H_sym;
        H_hat      = 0.5 * (H_hat + H_hat');
        g_hat      = diag_scale .* grad;

        g_raw_norm     = norm(grad);
        g_hat_norm     = norm(g_hat);
        lambda_min_hat = min(real(eig(H_hat)));

        grad_hist(end+1)      = g_hat_norm;
        cond_H_hist(end+1)    = cond(H_sym);
        cond_Hhat_hist(end+1) = cond(H_hat);
    end
end