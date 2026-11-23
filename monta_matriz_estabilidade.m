function [A_est, b_est] = monta_matriz_estabilidade(M, eps_s)
r_max = 1 - eps_s;
    r2 = r_max^2;
    A_est = zeros(4*M, 2*M + 1);
    b_est = zeros(4*M, 1);

    for i = 1:M
        row = 4*(i - 1) + 1;
        % 1) b0 < r_max^2
        A_est(row, i) = 1;
        b_est(row)    = r2;
        % 2) -b0 - r_max*b1 < r_max^2
        A_est(row+1, i)     = -1;
        A_est(row+1, M + i) = -r_max;
        b_est(row+1)        = r2;
        % 3) -b0 + r_max*b1 < r_max^2
        A_est(row+2, i)     = -1;
        A_est(row+2, M + i) = r_max;
        b_est(row+2)        = r2;
        % 4) b1 < 0 (mantém os polos no semiplano direito, impedindo fuga para z = -1)
        A_est(row+3, M + i) = 1;
        b_est(row+3)        = 0;
    end
end