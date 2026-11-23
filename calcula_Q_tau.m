function Q = calcula_Q_tau(x, M, w_rad, tau_elip)
eg = calcula_erro_eg(x, M, w_rad, tau_elip);
    tau_total = eg + x(end);
    t_max = max(tau_total);
    t_min = min(tau_total);
    Q = 100 * (t_max - t_min) / (t_max + t_min);
end
