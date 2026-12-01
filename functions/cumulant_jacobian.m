function J = cumulant_jacobian(x,L,Q)
% Jacobian of the first Q local cumulants (2 <= Q <= 4).

x = x(:);
N = length(x);
T = N-L+1;
J = zeros(Q*T,N);

for t = 1:T
    ind = t:t+L-1;
    if Q == 2
        % Direct derivatives of the mean and variance.
        xt = x(ind);
        mu = mean(xt);
        J(t,ind) = 1/L;
        J(T+t,ind) = (2/L)*(xt-mu).';
    else
        w = x(ind).';
        m = zeros(Q,1);
        dm = zeros(Q,L);
        kappa = zeros(Q,1);
        dk = zeros(Q,L);

        % Differentiate the moment-to-cumulant recurrence.
        for q = 1:Q
            m(q) = mean(w.^q);
            dm(q,:) = (q/L)*w.^(q-1);
            kappa(q) = m(q);
            dk(q,:) = dm(q,:);
            for j = 1:q-1
                b = nchoosek(q-1,j-1);
                kappa(q) = kappa(q)-b*kappa(j)*m(q-j);
                dk(q,:) = dk(q,:)-b*(dk(j,:)*m(q-j)+kappa(j)*dm(q-j,:));
            end
            J((q-1)*T+t,ind) = dk(q,:);
        end
    end
end
end
