
function sos_ap = monta_sos_allpass(x, M)
b0 = x(1:M);
    b1 = x(M+1:2*M);
    sos_ap = zeros(M, 6);
    for i = 1:M
        sos_ap(i, :) = [b0(i), b1(i), 1, 1, b1(i), b0(i)];
    end