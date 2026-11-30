% Author: Quentin Legros, quentin.legros@univ-orleans.fr

clear
close all
clc

addpath('./functions')

if ~exist('./figs','dir')
    mkdir('./figs')
end

rng(11,'twister')

N = 129;
Lcrit = (N+1)/2;
Linv = 2:Lcrit;
nMC = 200;

% Generate the three signal families once, before varying L.
period = 16;
perturbation = 1e-4;
familyNames = {'Gaussian','Structured','Nearly periodic'};
nFamilies = length(familyNames);
xBank = zeros(N,nMC,nFamilies);
for k = 1:nMC
    x = randn(N,1);
    xBank(:,k,1) = x/sqrt(mean(x.^2));
    xBank(:,k,2) = make_generic_signal(N);
end
for k = 1:nMC
    template = make_generic_signal(period);
    x = template(mod((0:N-1).',period)+1) + perturbation*randn(N,1);
    xBank(:,k,3) = x/sqrt(mean(x.^2));
end

% Reconstruct each signal from its first two cumulants.
relErr = nan(nMC,length(Linv),nFamilies);
failed = zeros(length(Linv),nFamilies);
medianErr = nan(length(Linv),nFamilies);
q95Err = nan(length(Linv),nFamilies);
for c = 1:nFamilies
    for iL = 1:length(Linv)
        L = Linv(iL);
        for k = 1:nMC
            x = xBank(:,k,c);
            kappa = local_cumulants(x,L,2);
            [xhat,ok] = inverse_kappa12(kappa(:,1),kappa(:,2),L,N);
            if ok && all(isfinite(xhat))
                relErr(k,iL,c) = norm(xhat-x)/norm(x);
            end
        end
        e = relErr(:,iL,c);
        failed(iL,c) = sum(~isfinite(e));
        e = e(isfinite(e));
        % Report errors only for successful reconstructions.
        if ~isempty(e)
            medianErr(iL,c) = median(e);
            q95Err(iL,c) = empirical_quantile(e,0.95);
        end
    end
end
for c = 1:nFamilies
    fprintf('%s: %d failed trials out of %d\n', ...
        familyNames{c},sum(failed(:,c)),nMC*length(Linv));
end

% Plot the 95th percentile.
figA = figure('Color','w','Position',[60 40 680 500]);
colors = lines(nFamilies);
styles = {'-','--','-'};
ax = axes('Parent',figA);
set(ax,'YScale','log')
hold(ax,'on')
for c = 1:nFamilies
    plot(ax,Linv,q95Err(:,c),styles{c}, ...
        'Color',colors(c,:),'LineWidth',1.3, ...
        'DisplayName',familyNames{c})
end
% Mark multiples of the period.
periodicIndices = mod(Linv,period)==0;
plot(ax,Linv(periodicIndices),q95Err(periodicIndices,3), ...
    'o','Color',colors(3,:),'MarkerSize',5,'LineWidth',1.1, ...
    'HandleVisibility','off')
xline(ax,Lcrit,'k:','HandleVisibility','off')
grid(ax,'on')
xlim(ax,[2 Lcrit+1])
xlabel(ax,'Window length L')
ylabel(ax,'Relative reconstruction error')
legend(ax,'Location','best')

print(figA,'./figs/Fig2a.png','-dpng','-r320')
savefig(figA,'./figs/Fig2a.fig')
