function [omega, r,p] = OmegaRaio(f0, fc, rin,M,Fs)
    p = linspace(f0, fc, M);
    omega = 2 * pi * (p / Fs);
    r = rin* ones(1, M);
    
end

%f0 é a frenquencia inicial
%fc é a frequencia de corte
%M é a ordem do SOS
%Fs é a frequencia de amostragem
%rin é o raio inicial para o otimizador
%p retorna as frequecias onde os polos vao estar