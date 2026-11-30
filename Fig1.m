% Author: Quentin Legros, quentin.legros@univ-orleans.fr

clear
close all
clc

addpath('./functions')

if ~exist('./figs','dir')
    mkdir('./figs')
end

rng(101,'twister')

segmentLength = 3000;
L = 1001;
Q = 4;

[x,bounds,names,Kpop] = make_demo_signal(segmentLength);
[kappa,moments] = local_cumulants(x,L,Q);

N = length(x);
T = size(kappa,1);
centers = (0:T-1).' + (L-1)/2;

% Raw moments of the five regimes.
Mpop = zeros(size(Kpop));
Mpop(1,:) = Kpop(1,:);
Mpop(2,:) = Kpop(2,:) + Kpop(1,:).^2;
Mpop(3,:) = Kpop(3,:) + 3*Kpop(2,:).*Kpop(1,:) + Kpop(1,:).^3;
Mpop(4,:) = Kpop(4,:) + 4*Kpop(3,:).*Kpop(1,:) ...
    + 3*Kpop(2,:).^2 + 6*Kpop(2,:).*Kpop(1,:).^2 + Kpop(1,:).^4;

% Mix the moments according to the number of samples from each regime.
Mtarget = zeros(T,Q);
for t = 1:T
    for r = 1:length(names)
        left = max(t,bounds(r)+1);
        right = min(t+L-1,bounds(r+1));
        count = max(0,right-left+1);
        Mtarget(t,:) = Mtarget(t,:) + (count/L)*Mpop(:,r).';
    end
end

% Cumulants of the mixture.
Ktarget = zeros(T,Q);
Ktarget(:,1) = Mtarget(:,1);
Ktarget(:,2) = Mtarget(:,2) - Mtarget(:,1).^2;
Ktarget(:,3) = Mtarget(:,3) - 3*Mtarget(:,2).*Mtarget(:,1) ...
    + 2*Mtarget(:,1).^3;
Ktarget(:,4) = Mtarget(:,4) - 4*Mtarget(:,3).*Mtarget(:,1) ...
    - 3*Mtarget(:,2).^2 + 12*Mtarget(:,2).*Mtarget(:,1).^2 ...
    - 6*Mtarget(:,1).^4;

% Figure layout.
figWidth = 3.5;
figHeight = 5.1;
fig = figure('Color','w','Units','inches', ...
    'Position',[1 1 figWidth figHeight],'Renderer','painters');

fontSize = 8;
blue = [0 0.35 0.65];
gray = [0.6 0.6 0.6];
left = 0.14;
right = 0.985;
col = [left 0.61];
width = 0.375;
row = [0.655 0.475 0.295 0.115];
height = 0.145;

% Signal and regime numbers.
ax = axes('Parent',fig,'Position',[left 0.865 right-left 0.10]);
plot(0:N-1,x,'Color',blue,'LineWidth',0.35)
hold on
for r = 2:length(bounds)-1
    xline(bounds(r)-0.5,':','Color',gray);
end
xlim([0 N])
ylabel('x[n]')
set(ax,'FontSize',fontSize,'FontName','Times New Roman', ...
    'Box','on','TickDir','in','XTick',bounds(2:end-1), ...
    'XTickLabel',[],'YTick',[-5 0 5])
yl = ylim;
for r = 1:length(names)
    xc = (bounds(r)+bounds(r+1)-1)/2;
    text(xc,yl(2),sprintf('%d',r),'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom','FontSize',9, ...
        'FontName','Times New Roman','Clipping','off')
end

% Raw moments on the left, cumulants on the right.
empirical = {moments,kappa};
reference = {Mtarget,Ktarget};
headings = {'Raw moments','Cumulants'};
labels = {'m_{%d}','\\kappa_{%d}'};
ytickValues = {[-0.5 0 0.5 1],[1 2],[0 2 4],[0 10 20]; ...
               [-0.5 0 0.5 1],[1 2],[-1 0 1],[0 3 6]};
for c = 1:2
    for q = 1:Q
        ax = axes('Parent',fig,'Position',[col(c) row(q) width height]);
        plot(centers,empirical{c}(:,q),'Color',blue,'LineWidth',0.65)
        hold on
        plot(centers,reference{c}(:,q),'k--','LineWidth',0.75)
        for r = 2:length(bounds)-1
            xline(bounds(r)-0.5,':','Color',gray);
        end
        xlim([0 N])
        ylabel(sprintf(labels{c},q))
        set(ax,'FontSize',fontSize,'FontName','Times New Roman', ...
            'Box','on','TickDir','in','YTick',ytickValues{c,q}, ...
            'YGrid','on','GridAlpha',0.12,'XTick',[0 6000 12000])
        if q == 1
            title(headings{c},'FontSize',9,'FontWeight','normal')
        end
        if q < Q
            set(ax,'XTickLabel',[])
        else
            set(ax,'XTickLabel',{'0','6','12'})
            xlabel('n (10^3 samples)')
        end
    end
end

% Save at the original figure size.
set(fig,'PaperUnits','inches','PaperSize',[figWidth figHeight], ...
    'PaperPosition',[0 0 figWidth figHeight])
print(fig,'./figs/Fig1.pdf','-dpdf','-painters')
print(fig,'./figs/Fig1.png','-dpng','-r600')
