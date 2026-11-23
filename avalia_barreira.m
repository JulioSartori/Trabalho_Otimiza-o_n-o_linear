function [phi, grad, H, f_val] = avalia_barreira(x, mu, M, w_rad, tau_elip, w_peso, A_est, b_est)
    N = length(w_rad);
    b0 = x(1:M);
    b1 = x(M+1:2*M);
    tau = x(end);

    cos_w  = cos(w_rad);
    cos2_w = 2 * cos_w.^2 - 1;

    tau_ap  = zeros(N, 1);
    J       = zeros(N, 2*M + 1);
    d2_b0b0 = zeros(N, M);
    d2_b0b1 = zeros(N, M);
    d2_b1b1 = zeros(N, M);

    for i = 1:M
        alfa  = 1 - b0(i)^2 + b1(i)*(1 - b0(i))*cos_w;
        beta  = b0(i)^2 + b1(i)^2 + 1 + 2*b0(i)*cos2_w + 2*b1(i)*(b0(i) + 1)*cos_w;
        beta2 = beta.^2;
        beta3 = beta .* beta2;

        tau_ap = tau_ap + 2 * (alfa ./ beta);

        a_b0 = -2*b0(i) - b1(i)*cos_w;
        a_b1 = (1 - b0(i))*cos_w;
        b_b0 = 2*b0(i) + 2*cos2_w + 2*b1(i)*cos_w;
        b_b1 = 2*b1(i) + 2*(b0(i) + 1)*cos_w;

        J(:, i)     = 2 * (a_b0 .* beta - alfa .* b_b0) ./ beta2;
        J(:, M + i) = 2 * (a_b1 .* beta - alfa .* b_b1) ./ beta2;

        d2_b0b0(:, i) = 2 * (-2*beta2 - (2*a_b0.*b_b0 + 2*alfa).*beta + 2*alfa.*(b_b0.^2)) ./ beta3;
        d2_b0b1(:, i) = 2 * (-cos_w.*beta2 - (a_b0.*b_b1 + a_b1.*b_b0 + 2*alfa.*cos_w).*beta + 2*alfa.*b_b0.*b_b1) ./ beta3;
        d2_b1b1(:, i) = 2 * (-(2*a_b1.*b_b1 + 2*alfa).*beta + 2*alfa.*(b_b1.^2)) ./ beta3;
    end

    J(:, end) = -1;
    eg   = (tau_elip + tau_ap) - tau;
    w_eg = w_peso .* eg;

    f_val  = 0.5 * sum(w_peso .* (eg.^2));
    grad_f = J' * w_eg;
    H_f    = J' * (w_peso .* J);

    for i = 1:M
        h00 = w_eg' * d2_b0b0(:, i);
        h01 = w_eg' * d2_b0b1(:, i);
        h11 = w_eg' * d2_b1b1(:, i);
        H_f(i, i)         = H_f(i, i)         + h00;
        H_f(i, M + i)     = H_f(i, M + i)     + h01;
        H_f(M + i, i)     = H_f(M + i, i)     + h01;
        H_f(M + i, M + i) = H_f(M + i, M + i) + h11;
    end

    s     = b_est - A_est * x;
    inv_s = 1 ./ s;

    phi  = f_val - mu * sum(log(s));
    grad = grad_f + mu * (A_est' * inv_s);
    H    = H_f + mu * (A_est' * ((inv_s.^2) .* A_est));
    H    = 0.5 * (H + H');
end