function plot_figures(results,outputDirectory)
%PLOT_FIGURES Export the three two-query plots from the table returned by solve_points.
if nargin < 2
    outputDirectory = fullfile(fileparts(mfilename('fullpath')),'output');
end
vars = {'t','ParallelBare','SequentialBare','SequentialPurified', ...
        'PurifiedLower','BareUpper','NumericalGap','AnalyticalGap'};
assert(istable(results) && all(ismember(vars,results.Properties.VariableNames)), ...
    'Expected the table returned by solve_points.');
assert(height(results) > 1 && all(diff(results.t) > 0) && ...
       all(isfinite(results{:,vars}),'all'), 'Expected finite series on an increasing grid.');
if ~isfolder(outputDirectory)
    mkdir(outputDirectory);
end
comparison(results,outputDirectory);
bounds(results,outputDirectory);
gap(results,outputDirectory);
end

function comparison(r,destination)
f = figure('Visible','off','Color','w','Position',[100 100 880 530]);
cleanup = onCleanup(@() close(f));
ax = axes(f,'Position',[.105 .14 .84 .82]);
draw_strategies(ax,r);
grid(ax,'on'); box(ax,'on');
ax.XLim = [.00386 .22027]; ax.YLim = [.5101 .943];
xlabel(ax,'t'); ylabel(ax,'Optimal success probability (P)');
legend(ax,{'Par: bare access','Seq: bare access','Seq: averaged purification'}, ...
    'Location','northwest');
% The inset magnifies the small separation using the same three data series.
insetX = [.117 .132]; insetY = [.72 .764];
rectangle(ax,'Position',[insetX(1),insetY(1),diff(insetX),diff(insetY)]);
zoomAx = axes(f,'Position',[.625 .22 .273 .31],'YAxisLocation','right','FontSize',8);
draw_strategies(zoomAx,r);
zoomAx.XLim = insetX; zoomAx.YLim = insetY; box(zoomAx,'on');
% Connect corresponding corners of the highlighted window and inset.
for corner = 1:2
    x = ax.Position(1) + (insetX(corner)-ax.XLim(1))/diff(ax.XLim)*ax.Position(3);
    y = ax.Position(2) + (insetY(corner)-ax.YLim(1))/diff(ax.YLim)*ax.Position(4);
    insetCorner = zoomAx.Position(1:2) + (corner-1)*zoomAx.Position(3:4);
    annotation(f,'line',[x insetCorner(1)],[y insetCorner(2)], ...
        'LineStyle',':','LineWidth',.5,'Color',[.3 .3 .3]);
end
exportgraphics(f,fullfile(destination,'S5-comparison.pdf'),'ContentType','vector');
end

function draw_strategies(ax,r)
hold(ax,'on');
plot(ax,r.t,r.ParallelBare,'-o','Color',[0 .447 .741], ...
    'MarkerSize',3,'MarkerFaceColor',[0 .447 .741]);
plot(ax,r.t,r.SequentialBare,'-x','Color',[.85 .325 .098],'MarkerSize',4);
plot(ax,r.t,r.SequentialPurified,'--+','Color',[.18 .64 .36],'MarkerSize',4);
end

function bounds(r,destination)
f = figure('Visible','off','Color','w','Position',[100 100 810 510]);
cleanup = onCleanup(@() close(f));
ax = axes(f); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,r.t,r.PurifiedLower,'-o','Color',[.18 0 .76],'LineWidth',1.3,'MarkerSize',3);
plot(ax,r.t,r.BareUpper,'--s','Color',[.82 0 0],'LineWidth',1.3,'MarkerSize',3);
xlim(ax,[.001 .22]); ylim(ax,[.5017 .942]);
xlabel(ax,'t'); ylabel(ax,'Bound value');
legend(ax,{'L_{primal} Averaged purification','U_{dual} Bare queries'},'Location','northwest');
exportgraphics(f,fullfile(destination,'S6-bounds.pdf'),'ContentType','vector');
end

function gap(r,destination)
f = figure('Visible','off','Color','w','Position',[100 100 810 510]);
cleanup = onCleanup(@() close(f));
ax = axes(f); hold(ax,'on'); grid(ax,'on'); box(ax,'on');
plot(ax,r.t,r.NumericalGap,'-o','Color',[.94 .65 .12], ...
    'MarkerFaceColor',[.94 .65 .12],'LineWidth',1.5,'MarkerSize',3);
plot(ax,r.t,r.AnalyticalGap,'--','Color',[.05 .09 .36],'LineWidth',2);
yline(ax,0,'--','HandleVisibility','off');
yline(ax,1e-7,':','Certificate tolerance = 1e-7','HandleVisibility','off', ...
    'LabelHorizontalAlignment','right','FontSize',7);
xlim(ax,[-.001 .22]); ylim(ax,[-.0001169 .011]); ax.YAxis.Exponent = -3;
xlabel(ax,'t'); ylabel(ax,'Gap between SDP bounds (L_{primal} - U_{dual})');
key = legend(ax,{'Numerical gap between bounds','Analytical bound gap'},'Location','southeast');
key.Units = 'normalized';
key.Position(2) = key.Position(2) + .12;
exportgraphics(f,fullfile(destination,'S7-gap.pdf'),'ContentType','vector');
end
