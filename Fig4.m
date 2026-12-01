% Author: Quentin Legros, quentin.legros@univ-orleans.fr

clear
close all
clc

addpath('./functions')

if ~exist('./figs','dir')
    mkdir('./figs')
end

rng(23,'twister')
scale = cumulant_reference_scale;

Nset = [65 129 257];
nMC = 100;
% Window lengths for N = 129, scaled for the other signal lengths.
Lref = [8:4:56 57:65];
colors = lines(length(Nset));
styles = {'-o','-s','-^'};
rhoPlot = cell(1,length(Nset));
medianPlot = cell(1,length(Nset));
q10Plot = cell(1,length(Nset));
q90Plot = cell(1,length(Nset));

for c = 1:length(Nset)
    N = Nset(c);
    Lcrit = (N+1)/2;
    Lgrid = unique(1+round((Lref-1)*(N-1)/128));
    rho = 2*(N-Lgrid+1)/N;

    % Use the same signals for every L.
    xBank = zeros(N,nMC);
    for k = 1:nMC
        xBank(:,k) = make_generic_signal(N);
    end

    % Maximum amplification for each signal and window length.
    gain = zeros(nMC,length(Lgrid));
    for iL = 1:length(Lgrid)
        for k = 1:nMC
            J = normalized_cumulant_jacobian(xBank(:,k),Lgrid(iL),2,scale);
            s = svd(J,'econ');
            gain(k,iL) = 1/s(end);
        end
    end
    medianGain = median(gain,1);
    q10Gain = zeros(size(Lgrid));
    q90Gain = zeros(size(Lgrid));
    for iL = 1:length(Lgrid)
        q10Gain(iL) = empirical_quantile(gain(:,iL),0.10);
        q90Gain(iL) = empirical_quantile(gain(:,iL),0.90);
    end
    % Sort by increasing coefficient ratio for plotting.
    [rhoPlot{c},order] = sort(rho);
    medianPlot{c} = medianGain(order);
    q10Plot{c} = q10Gain(order);
    q90Plot{c} = q90Gain(order);
    fprintf('N=%d, critical L=%d, median amplification at threshold: %.4g\n', ...
        N,Lcrit,medianGain(end));
end

% Draw the percentile bands first, then the median curves.
fig = figure('Color','w','Position',[50 40 650 500]);
hold on
for c = 1:length(Nset)
    r = rhoPlot{c};
    fill([r fliplr(r)],[q10Plot{c} fliplr(q90Plot{c})],colors(c,:), ...
        'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off')
end
for c = 1:length(Nset)
    plot(rhoPlot{c},medianPlot{c},styles{c},'Color',colors(c,:), ...
        'LineWidth',1.25,'MarkerSize',4,'DisplayName',sprintf('N = %d',Nset(c)))
end
set(gca,'YScale','log')
grid on
xlabel('Coefficient ratio \rho = QT/N')
ylabel('Maximum normalized amplification')
legend('Location','best')
axis square
print(fig,'./figs/Fig3a.png','-dpng','-r320')
savefig(fig,'./figs/Fig3a.fig')
