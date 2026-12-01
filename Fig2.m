% Author: Quentin Legros, quentin.legros@univ-orleans.fr

clear
close all
clc

addpath('./functions')

if ~exist('./figs','dir')
    mkdir('./figs');
end

rng(11,'twister')

N = 129;
Lcrit = (N+1)/2;
Linv = 2:Lcrit;
nMC = 200;
period = 16;
perturbation = 1e-4;
familyNames = {'Gaussian','Structured','Nearly periodic'};
nFamilies = length(familyNames);

% Generate the three families of signals.
xBank = zeros(N,nMC,nFamilies);
for k = 1:nMC
    xBank(:,k,1) = randn(N,1);
    [~,x] = make_generic_signal(N);
    xBank(:,k,2) = x;
end
for k = 1:nMC
    % Repeat a unit-RMS motif and add weak Gaussian noise.
    template = make_generic_signal(period);
    xBank(:,k,3) = template(mod((0:N-1).',period)+1) + perturbation*randn(N,1);
end

% Reconstruct the same signals for every window length.
meanErr = zeros(length(Linv),nFamilies);
failed = zeros(length(Linv),nFamilies);
for c = 1:nFamilies
    for iL = 1:length(Linv)
        L = Linv(iL);
        errors = nan(nMC,1);
        for k = 1:nMC
            x = xBank(:,k,c);
            kappa = local_cumulants(x,L,2);
            [xhat,ok] = inverse_kappa12(kappa(:,1),kappa(:,2),L,N);
            if ok && all(isfinite(xhat))
                errors(k) = norm(xhat-x)/norm(x);
            end
        end
        failed(iL,c) = sum(~isfinite(errors));
        meanErr(iL,c) = mean(errors);
    end
end

% Plot the mean relative reconstruction error.
colors = lines(nFamilies);
styles = {'-','--','-'};
periodicIndices = mod(Linv,period)==0;
fig = figure('Color','w','Position',[60 40 680 500]);
hold on
for c = 1:nFamilies
    semilogy(Linv,meanErr(:,c),styles{c}, ...
        'Color',colors(c,:),'LineWidth',1.3, ...
        'DisplayName',familyNames{c});
end
plot(Linv(periodicIndices),meanErr(periodicIndices,3), ...
    'o','Color',colors(3,:),'MarkerSize',5,'LineWidth',1.1, ...
    'HandleVisibility','off');
xline(Lcrit,'k:','HandleVisibility','off');
set(gca,'YScale','log');
grid on
axis square
xlim([2 Lcrit+1]);
ylim([1e-16 1e-8]);
xlabel('Window length L');
ylabel('Mean relative reconstruction error');
legend('Location','northwest');

exportgraphics(fig,'./figs/Fig2.pdf','ContentType','vector');
exportgraphics(fig,'./figs/Fig2.png','Resolution',600);
savefig(fig,'./figs/Fig2.fig');
