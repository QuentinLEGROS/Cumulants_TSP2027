function [x,xRaw] = make_generic_signal(N)
% Oscillatory signal with a slowly varying baseline and filtered noise.

n = (0:N-1).';
x = 0.30 + 0.12*cos(2*pi*0.007*n);

% The first two oscillations are chirps.
for k = 1:5
    f = 0.025 + (0.42-0.025)*rand;
    a = 0.15 + 0.35*rand;
    phi = 2*pi*rand;

    chirpRate = 0;
    if k <= 2
        chirpRate = (2*rand-1)*0.00018;
    end

    x = x + a*sin(2*pi*(f*n + chirpRate*n.^2) + phi);
end

u = randn(N,1);
h = [1 2 3 2 1].';
h = h/sum(h);
x = x + 0.10*conv(u,h,'same');

% Keep the signal before amplitude normalization.
xRaw = x;
x = x/sqrt(mean(x.^2));
end
