function q = empirical_quantile(x,p)
% Quantile obtained by linear interpolation of the sorted samples.
% The probability p is between 0 and 1.

x = sort(x(:));
u = 1 + (length(x)-1)*p;
a = u-floor(u);
q = (1-a)*x(floor(u)) + a*x(ceil(u));
end
