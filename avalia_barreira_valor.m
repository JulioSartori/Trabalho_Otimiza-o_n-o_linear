function phi = avalia_barreira_valor(x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est)
eg = calcula_erro_eg(x, M, w_rad, tau_elip);
    f_val = 0.5 * sum(w_peso .* (eg.^2));
    s = b_est - A_est * x;
    phi = f_val - mu * sum(log(s));
end
