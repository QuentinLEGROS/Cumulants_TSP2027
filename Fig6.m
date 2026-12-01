% Author: Quentin Legros, quentin.legros@univ-orleans.fr

clear
close all
clc

addpath('./functions')

if ~exist('./figs','dir')
    mkdir('./figs')
end

rng(53,'twister')
scale = cumulant_reference_scale;

N = 129;
L = 32;
T = N-L+1;
Qset = 2:4;
Qmax = max(Qset);
nMC = 100;
chains = [7 13 19];
levels = [-0.5 0.25 0.75];
epsilon = 1e-2;
names = {'Original signal','Three nearly constant chains'};

% Fixed unit-RMS ramps for the three nearly constant chains.
variation = cell(1,length(chains));
for j = 1:length(chains)
    ind = chains(j):L:N;
    u = linspace(-1,1,length(ind)).';
    variation{j} = u/sqrt(mean(u.^2));
end

% Use the same background signals for both configurations.
xBank = zeros(N,nMC);
for k = 1:nMC
    xBank(:,k) = make_generic_signal(N);
end

gain = zeros(nMC,length(Qset),2);
for k = 1:nMC
    x = xBank(:,k);
    for c = 1:2
        if c == 2
            for j = 1:length(chains)
                x(chains(j):L:N) = levels(j) + epsilon*variation{j};
            end
        end

        % Compute the Jacobian once, then retain the first Q orders.
        J = normalized_cumulant_jacobian(x,L,Qmax,scale);
        for iq = 1:length(Qset)
            Q = Qset(iq);
            s = svd(J(1:Q*T,:),'econ');
            gain(k,iq,c) = 1/s(end);
        end
    end
end

% Median and 10th--90th percentiles over the signals.
medianGain = zeros(2,length(Qset));
q10Gain = zeros(2,length(Qset));
q90Gain = zeros(2,length(Qset));
for c = 1:2
    for iq = 1:length(Qset)
        g = gain(:,iq,c);
        medianGain(c,iq) = median(g);
        q10Gain(c,iq) = empirical_quantile(g,0.10);
        q90Gain(c,iq) = empirical_quantile(g,0.90);
    end
end

fig = figure('Color','w','Position',[80 80 650 480]);
styles = {'-o','-^'};
colors = lines(2);
hold on
for c = 1:2
    errorbar(Qset,medianGain(c,:),medianGain(c,:)-q10Gain(c,:), ...
        q90Gain(c,:)-medianGain(c,:),styles{c}, ...
        'Color',colors(c,:),'LineWidth',1.3,'MarkerSize',6, ...
        'DisplayName',names{c})
end
set(gca,'YScale','log')
xlabel('Maximum cumulant order Q')
ylabel('Maximum normalized amplification')
xticks(Qset)
xlim([1.8 4.2])
grid on
axis square
legend('Location','best')

% Gain reduction for each signal when adding one cumulant order.
for c = 1:2
    for iq = 2:length(Qset)
        ratio = gain(:,iq-1,c)./gain(:,iq,c);
        fprintf('%s, Q=%d to %d: median gain reduction factor %.3g\n', ...
            names{c},Qset(iq-1),Qset(iq),median(ratio));
    end
end

print(fig,'./figs/Fig5.png','-dpng','-r320')
savefig(fig,'./figs/Fig5.fig')
