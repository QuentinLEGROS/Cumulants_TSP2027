function [kappa1,kappa2,J] = kappa12_jacobian(x,L)
% First two local cumulants and their Jacobian with respect to x.

x = x(:);
N = length(x);
T = N-L+1;

kappa1 = zeros(T,1);
kappa2 = zeros(T,1);
J1 = zeros(T,N);
J2 = zeros(T,N);

for t = 1:T
    ind = t:t+L-1;
    xt = x(ind);

    mu = mean(xt);
    kappa1(t) = mu;
    kappa2(t) = mean(xt.^2) - mu^2;

    J1(t,ind) = 1/L;
    J2(t,ind) = (2/L)*(xt-mu).';
end

J = [J1; J2];
end
