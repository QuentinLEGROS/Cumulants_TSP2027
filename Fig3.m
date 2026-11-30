% Author: Quentin Legros, quentin.legros@univ-orleans.fr

clear
close all
clc

addpath('./functions')

if ~exist('./figs','dir')
    mkdir('./figs')
end

% We choose a window length beyond the identifiability threshold.
% In that regime, two different signals can share the same local cumulants.
N = 80;
L = 50;
Q = 4;
n = (0:N-1).';

% Reference signal.
x = 0.65*sin(2*pi*(0.045*n + 0.00055*n.^2)) ...
  + 0.30*cos(2*pi*0.17*n) ...
  + 0.15*sin(2*pi*0.31*n + 0.4);

% The samples with indices N-L+1,...,L belong to every window.
% Swapping two of these samples leaves every local empirical distribution unchanged.
common_indices = (N-L+1:L).';
common_values = x(common_indices);

[~,index_min] = min(common_values);
[~,index_max] = max(common_values);

i_swap = common_indices(index_min);
j_swap = common_indices(index_max);

y = x;
y([i_swap j_swap]) = y([j_swap i_swap]);

% Compute local cumulants of both signals.
[Kx,~] = local_cumulants(x,L,Q);
[Ky,~] = local_cumulants(y,L,Q);

% Relative discrepancy for each cumulant order.
cumulant_error = zeros(Q,1);
for q = 1:Q
    reference = max(1,max(abs(Kx(:,q))));
    cumulant_error(q) = max(abs(Kx(:,q)-Ky(:,q)))/reference;
end

fprintf('Maximum relative discrepancy between local cumulants: %.3g\n', ...
    max(cumulant_error));

fig = figure('Color','w','Position',[80 80 860 420]);

% Left panel: the two different signals.
subplot(1,2,1)
plot(1:N,x,'LineWidth',1.2)
hold on
plot(1:N,y,'--','LineWidth',1.2)
plot(i_swap,x(i_swap),'o','MarkerSize',6,'LineWidth',1.1)
plot(j_swap,x(j_swap),'o','MarkerSize',6,'LineWidth',1.1)
xline(common_indices(1),'k:')
xline(common_indices(end),'k:')
grid on
axis square
xlim([1 N])
xlabel('Sample index n')
ylabel('Amplitude')
legend('x','y','Location','best')

% Right panel: the first Q local cumulants are unchanged.
subplot(1,2,2)
semilogy(1:Q,cumulant_error,'o-','LineWidth',1.2,'MarkerSize',6)
grid on
axis square
xlim([1 Q])
xticks(1:Q)
xlabel('Cumulant order q')
ylabel('Normalized discrepancy')
exportgraphics(fig,'./figs/Fig3.pdf','ContentType','vector')
exportgraphics(fig,'./figs/Fig3.png','Resolution',600)
savefig(fig,'./figs/Fig3.fig')
