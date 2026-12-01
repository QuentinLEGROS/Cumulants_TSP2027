function J = normalized_cumulant_jacobian(x,L,Q,scale)
% Divide the rows of each cumulant order by its reference scale.

J = cumulant_jacobian(x,L,Q);
T = length(x)-L+1;
for q = 1:Q
    rows = (q-1)*T+1:q*T;
    J(rows,:) = J(rows,:)./scale(q);
end
end
