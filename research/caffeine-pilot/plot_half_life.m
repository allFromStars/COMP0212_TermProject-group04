function plot_half_life(H, mu, sigma, out)
% Compare this run's paired half-life draws with their lognormal density.
x = linspace(0.01,14,500);
f = figure('Visible','off','Position',[100,100,900,380],'Color','w');
if isprop(f,'Theme'), theme(f,'light'); end
ax = axes(f); hold(ax,'on'); box(ax,'off'); grid(ax,'on');
set(ax,'Color','w','XColor',[0.15 0.15 0.15],'YColor',[0.15 0.15 0.15], ...
    'GridColor',[0.8 0.8 0.8],'FontSize',11);
histogram(ax,H,'Normalization','pdf','FaceColor',[0.30 0.55 0.80], ...
    'FaceAlpha',0.75,'EdgeColor','w');
plot(ax,x,exp(-(log(x)-mu).^2/(2*sigma^2))./(x*sigma*sqrt(2*pi)), ...
    'LineWidth',2,'Color',[0.85 0.33 0.10]);
xlabel(ax,'Elimination half-life H (h)'); ylabel(ax,'Probability density');
xlim(ax,[0 14]);
legend(ax,{sprintf('%d sampled half-lives',numel(H)),'Lognormal density'}, ...
    'Location','northeast','TextColor',[0.15 0.15 0.15],'Box','off');
set(f,'Color','w'); set(ax,'Color','w');
exportgraphics(f,fullfile(out,'lognormal_half_life.png'), ...
    'Resolution',180,'BackgroundColor','white'); close(f);
end
