function [x, f_val, g_norm, k_int, n_mod] = newton_modificado_interno(x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est, max_int, tol_int)
    n = length(x);
    n_mod = 0;

    for k_int = 1:max_int
        [phi, grad, H, f_val] = avalia_barreira(x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est);
        g_norm = norm(grad);
        if g_norm < tol_int
            break;
        end

        % Escalonamento diagonal da Hessiana (corrige conflito de escala entre b0, b1 e tau)
        diag_scale = 1 ./ sqrt(max(abs(diag(H)), 1e-8));
        H_hat = (diag_scale * diag_scale') .* H;
        H_hat = 0.5 * (H_hat + H_hat');
        g_hat = diag_scale .* grad;

        % Newton Modificado na matriz escalada
        [R, flag] = chol(H_hat);
        if flag ~= 0
            n_mod = n_mod + 1;
            min_eig = min(eig(H_hat));
            lambda = max(1e-6, -min_eig + 1e-5);
            while true
                [R, flag] = chol(H_hat + lambda * eye(n));
                if flag == 0
                    break;
                end
                lambda = max(4 * lambda, 1e-5);
            end
        end

        d_hat = -R \ (R' \ g_hat);
        d = diag_scale .* d_hat;

        if grad' * d >= 0
            d = -diag_scale .* g_hat;
        end

        % Limite até a parede de viabilidade (fraction-to-the-boundary)
        s = b_est - A_est * x;
        Ad = A_est * d;
        idx_pos = Ad > 0;
        if any(idx_pos)
            alpha = min(1.0, 0.95 * min(s(idx_pos) ./ Ad(idx_pos)));
        else
            alpha = 1.0;
        end

        % Busca linear de Armijo
        c1 = 1e-4;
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
        if alpha * norm(d) < 1e-13
            break;
        end
    end
end