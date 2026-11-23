function eg = calcula_erro_eg(x, M, w_rad, tau_elip)
    b0 = x(1:M);
    b1 = x(M+1:2*M);
    tau = x(end);
    cos_w  = cos(w_rad);
    cos2_w = 2 * cos_w.^2 - 1;
    tau_ap = zeros(size(w_rad));
    for i = 1:M
        alfa = 1 - b0(i)^2 + b1(i)*(1 - b0(i))*cos_w;
        beta = b0(i)^2 + b1(i)^2 + 1 + 2*b0(i)*cos2_w + 2*b1(i)*(b0(i) + 1)*cos_w;
        tau_ap = tau_ap + 2 * (alfa ./ beta);
    end
    eg = (tau_elip + tau_ap) - tau;
end