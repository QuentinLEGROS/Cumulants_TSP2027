function [xhat,ok] = inverse_kappa12(kappa1,kappa2,L,N)
% Reconstruct a generic signal from its first two local cumulants.

kappa1 = kappa1(:);
kappa2 = kappa2(:);

m1 = kappa1;
m2 = kappa2 + kappa1.^2;

D1 = L*diff(m1);
D2 = L*diff(m2);

xhat = nan(N,1);
unresolved = false(L,1);

scale = max([1; abs(D1); sqrt(abs(D2))]);
% Treat differences at round-off level as zero.
tol = 100*eps(scale);

for r = 1:L
    ind = r:L:N;

    if length(ind) == 1
        unresolved(r) = true;
        continue
    end

    edge = ind(1:end-1);
    d1 = D1(edge);
    d2 = D2(edge);

    if sum(d1.^2) <= tol^2
        unresolved(r) = true;
        continue
    end

    % Recover the chain up to an additive constant.
    u = zeros(length(ind),1);
    u(2:end) = cumsum(d1);

    % Estimate the offset from all second-moment differences.
    num = sum(d1.*(d2-u(2:end).^2+u(1:end-1).^2));
    den = 2*sum(d1.^2);
    c = num/den;

    xhat(ind) = c + u;
end

missing = find(unresolved);

if isempty(missing)
    ok = true;
    return
end

if length(missing) > 1
    ok = false;
    return
end

% Recover the remaining constant chain from the first local mean.
r = missing(1);
ind = r:L:N;

firstWindow = xhat(1:L);
knownSum = sum(firstWindow(isfinite(firstWindow)));
missingValue = L*m1(1) - knownSum;

xhat(ind) = missingValue;
ok = all(isfinite(xhat));
end
