function [kappa,moments] = local_cumulants(x,L,Q)
% Local raw moments and cumulants of orders 1 to Q (Q <= 4).

x = x(:);
h = ones(L,1)/L;
T = length(x)-L+1;

moments = zeros(T,Q);
for q = 1:Q
    moments(:,q) = conv(x.^q,h,'valid');
end

kappa = zeros(T,Q);

kappa(:,1) = moments(:,1);

if Q >= 2
    kappa(:,2) = moments(:,2) - moments(:,1).^2;
end

if Q >= 3
    kappa(:,3) = moments(:,3) ...
        - 3*moments(:,2).*moments(:,1) ...
        + 2*moments(:,1).^3;
end

if Q >= 4
    kappa(:,4) = moments(:,4) ...
        - 4*moments(:,3).*moments(:,1) ...
        - 3*moments(:,2).^2 ...
        + 12*moments(:,2).*moments(:,1).^2 ...
        - 6*moments(:,1).^4;
end

end
