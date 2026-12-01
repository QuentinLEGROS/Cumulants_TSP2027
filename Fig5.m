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

N = 129;
L = 32;
nMC = 100;
epsilon = logspace(-6,0,25);
ind1 = 7:L:N;
ind2 = 13:L:N;
% Fixed variations with zero mean and unit RMS.
u = linspace(-1,1,length(ind1)).';
v = cos(linspace(0,pi,length(ind2))).';
u = (u-mean(u))/sqrt(mean((u-mean(u)).^2));
v = (v-mean(v))/sqrt(mean((v-mean(v)).^2));
delta = [0 0.01 0.1 1];
levels = [-delta(:)/2 delta(:)/2];
nCases = length(delta);
gain = zeros(nMC,length(epsilon),nCases);
nullity = zeros(nMC,nCases);

% Use the same background and variations for every separation.
for k = 1:nMC
    xBase = make_generic_signal(N);
    for c = 1:nCases
        for ie = 1:length(epsilon)
            x = xBase;
            x(ind1) = levels(c,1) + epsilon(ie)*u;
            x(ind2) = levels(c,2) + epsilon(ie)*v;
            J = normalized_cumulant_jacobian(x,L,2,scale);
            s = svd(J,'econ');
            gain(k,ie,c) = 1/s(end);
        end
        % Rank at the two exactly constant chains (epsilon = 0).
        x = xBase;
        x(ind1) = levels(c,1);
        x(ind2) = levels(c,2);
        J = normalized_cumulant_jacobian(x,L,2,scale);
        nullity(k,c) = N-rank(J);
    end
end

fig = figure('Color','w','Position',[80 80 680 500]);
colors = lines(nCases);
styles = {'-o','-s','-^','-d'};
medianGain = zeros(nCases,length(epsilon));
q10Gain = zeros(nCases,length(epsilon));
q90Gain = zeros(nCases,length(epsilon));
hold on
for c = 1:nCases
    g = gain(:,:,c);
    medianGain(c,:) = median(g,1);
    for ie = 1:length(epsilon)
        q10Gain(c,ie) = empirical_quantile(g(:,ie),0.10);
        q90Gain(c,ie) = empirical_quantile(g(:,ie),0.90);
    end
    fill([epsilon fliplr(epsilon)],[q10Gain(c,:) fliplr(q90Gain(c,:))], ...
        colors(c,:),'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off')
end
for c = 1:nCases
    plot(epsilon,medianGain(c,:),styles{c},'Color',colors(c,:), ...
        'LineWidth',1.3,'MarkerSize',4, ...
        'DisplayName',sprintf('\\Delta = %g',delta(c)))
end
set(gca,'XScale','log','YScale','log')
grid on
xlabel('Within-chain variation amplitude \epsilon')
ylabel('Maximum normalized amplification')
legend('Location','best')
axis square
print(fig,'./figs/Fig4.png','-dpng','-r320')
savefig(fig,'./figs/Fig4.fig')
fprintf('Nullities at epsilon=0 for increasing Delta: ');
fprintf('%g ',median(nullity,1));
fprintf('\n');
