function scale = cumulant_reference_scale
% RMS of each cumulant order over 100 reference signals.
% Use a separate seed without changing the experimental random sequence.

state = rng;
rng(2026,'twister')
power = zeros(1,4);
for k = 1:100
    x = make_generic_signal(129);
    C = local_cumulants(x,32,4);
    power = power + mean(C.^2,1)/100;
end
scale = sqrt(power);
rng(state)
end
