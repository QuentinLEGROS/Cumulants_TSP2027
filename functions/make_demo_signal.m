function [x,bounds,names,Kpop] = make_demo_signal(segmentLength)
% Signal with five statistical regimes (Fig. 1).

nSegments = 5;
N = nSegments*segmentLength;
x = zeros(N,1);
bounds = (0:nSegments)*segmentLength;

% Gaussian baseline: (0,1,0,0)
ind = bounds(1)+1:bounds(2);
x(ind) = randn(segmentLength,1);

% Mean shift: (1,1,0,0)
ind = bounds(2)+1:bounds(3);
x(ind) = 1 + randn(segmentLength,1);

% Variance increase: (0,2.25,0,0)
ind = bounds(3)+1:bounds(4);
x(ind) = 1.5*randn(segmentLength,1);

% Skewness-only law on {-1,0,2}: (0,1,1,0)
ind = bounds(4)+1:bounds(5);
u = rand(segmentLength,1);
y = zeros(segmentLength,1);
y(u < 1/3) = -1;
y(u >= 5/6) = 2;
x(ind) = y;

% Unit-variance Laplace: (0,1,0,3)
ind = bounds(5)+1:bounds(6);
e1 = -log(rand(segmentLength,1));
e2 = -log(rand(segmentLength,1));
x(ind) = (e1-e2)/sqrt(2);

names = {'Gaussian','mean shift','variance','skewness','heavy tails'};

% Each column contains [kappa1 kappa2 kappa3 kappa4].
Kpop = [0 1 0 0 0; ...
        1 1 2.25 1 1; ...
        0 0 0 1 0; ...
        0 0 0 0 3];
end
