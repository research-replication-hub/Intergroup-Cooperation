clear; clc; close all;

%% Figure 1: Cooperation-response regimes
% Response indicators from Table 1 of the main text.
% This script is self-contained and requires no external data or functions.

%% 1. Model parameters
H = 10;
G = 10;
k = [0.1; 2/9; 0.5];
kLabel = {'0.1'; '2/9'; '0.5'};

%% 2. Response indicators (Table 1)
Case1 = [7*ones(size(k)), 3*G*(1-k) + 3*k + 4];
Case2 = [3*H+4, 3*G+4];
Case3 = [3*(3-H)*ones(size(k)), 6-3*k*(G-1)];
Case4 = [6, 6];

% Display all plotted coordinates.
for j = 1:numel(k)
    fprintf('Case 1, k=%s: (%g, %g)\n', kLabel{j}, Case1(j,1), Case1(j,2));
end
fprintf('Case 2: (%g, %g)\n', Case2(1), Case2(2));
for j = 1:numel(k)
    fprintf('Case 3, k=%s: (%g, %g)\n', kLabel{j}, Case3(j,1), Case3(j,2));
end
fprintf('Case 4: (%g, %g)\n', Case4(1), Case4(2));

%% 3. Plot style
fontName   = 'Times New Roman';  % 全图字体
fontTick   = 16;                % 坐标轴刻度字号
fontAxis   = 16;                % 坐标轴标题字号
fontLabel  = 14;                % 数据点标注字号
fontRegion = 16;                % 四象限区域名称字号
lineWidth  = 2;                 % 数据连接线宽度
axisWidth  = 1.5;                 % 坐标轴边框宽度
markerSize = 7;                 % 数据标记大小

% Consistent case colors; k values are identified by their labels.
colorCase1 = [0 114 189]/255;
colorCase2 = [217 83 25]/255;
colorCase3 = [126 47 142]/255;
colorCase4 = [119 172 48]/255;
colorZero = [0.50 0.50 0.50];

% Pale, opaque fills for the four response regimes (RGB / 255).
colorSP = [233 242 251]/255;  % Suppress A, promote B
colorPP = [253 248 234]/255;  % Promote both
colorSS = [244 238 247]/255;  % Suppress both
colorPS = [239 247 234]/255;  % Promote A, suppress B

fig = figure('Color','w', 'Units','centimeters', ...
    'Position',[3 3 18 12.5], 'Renderer','painters');
ax = axes('Parent',fig, 'Position',[0.10 0.13 0.87 0.82], ...
    'FontName',fontName, 'FontSize',fontTick, 'FontUnits','points', ...
    'FontWeight','normal', 'LineWidth',axisWidth, ...
    'TickDir','out', 'TickLength',[0.008 0.008], ...
    'TickLabelInterpreter','tex', 'Layer','top', ...
    'XColor','k', 'YColor','k');
hold(ax,'on');
box(ax,'on');
grid(ax,'off');
ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';
ax.XMinorTick = 'off';
ax.YMinorTick = 'off';
ax.Toolbar.Visible = 'off';

% Fixed limits and tick marks for the parameter setting in the paper.
xRange = [-36 42];
yRange = [-14 38];
xlim(ax,xRange);
ylim(ax,yRange);
xticks(ax,-30:10:40);
yticks(ax,-10:10:30);

%% 4. Response-regime backgrounds
% Draw the quadrant fills first, so reference lines, markers and labels
% remain visible. Opaque pale fills also support vector PDF export.
patch(ax,[xRange(1) 0 0 xRange(1)],[0 0 yRange(2) yRange(2)], ...
    colorSP,'EdgeColor','none','HandleVisibility','off');
patch(ax,[0 xRange(2) xRange(2) 0],[0 0 yRange(2) yRange(2)], ...
    colorPP,'EdgeColor','none','HandleVisibility','off');
patch(ax,[xRange(1) 0 0 xRange(1)],[yRange(1) yRange(1) 0 0], ...
    colorSS,'EdgeColor','none','HandleVisibility','off');
patch(ax,[0 xRange(2) xRange(2) 0],[yRange(1) yRange(1) 0 0], ...
    colorPS,'EdgeColor','none','HandleVisibility','off');

%% 5. Reference lines and response indicators
xline(ax,0,'-', 'Color',colorZero, 'LineWidth',0.7, ...
    'HandleVisibility','off');
yline(ax,0,'-', 'Color',colorZero, 'LineWidth',0.7, ...
    'HandleVisibility','off');

plot(ax,Case1(:,1),Case1(:,2),'-o', 'Color',colorCase1, ...
    'LineWidth',lineWidth,'MarkerSize',markerSize, ...
    'MarkerFaceColor',colorCase1,'MarkerEdgeColor',colorCase1);
plot(ax,Case2(1),Case2(2),'s', 'Color',colorCase2, ...
    'MarkerSize',markerSize,'MarkerFaceColor',colorCase2, ...
    'MarkerEdgeColor',colorCase2,'LineStyle','none');
plot(ax,Case3(:,1),Case3(:,2),'--d', 'Color',colorCase3, ...
    'LineWidth',lineWidth,'MarkerSize',markerSize, ...
    'MarkerFaceColor',colorCase3,'MarkerEdgeColor',colorCase3);
plot(ax,Case4(1),Case4(2),'^', 'Color',colorCase4, ...
    'MarkerSize',markerSize,'MarkerFaceColor',colorCase4, ...
    'MarkerEdgeColor',colorCase4,'LineStyle','none');

%% 6. Point labels (generated from the computed coordinates)
% Offsets are chosen for H=G=10 and the three k values used in Figure 1.
case1Offset = [0.5; 0; 0];
case3Offset = [1.0; 1.1; 1.0];
for j = 1:numel(k)
    str1 = sprintf('Case 1, {\\it k}=%s: (%g, %g)', ...
        kLabel{j}, Case1(j,1), Case1(j,2));
    text(ax,Case1(j,1)+1.2,Case1(j,2)+case1Offset(j),str1, ...
        'FontName',fontName,'FontSize',fontLabel,'Interpreter','tex', ...
        'Color','k','HorizontalAlignment','left','VerticalAlignment','middle');

    str3 = sprintf('Case 3, {\\it k}=%s: (%g, %g)', ...
        kLabel{j}, Case3(j,1), Case3(j,2));
    text(ax,Case3(j,1)+1.2,Case3(j,2)+case3Offset(j),str3, ...
        'FontName',fontName,'FontSize',fontLabel,'Interpreter','tex', ...
        'Color','k','HorizontalAlignment','left','VerticalAlignment','middle');
end

text(ax,Case2(1)-1.2,Case2(2)+1.0, ...
    sprintf('Case 2: (%g, %g)',Case2(1),Case2(2)), ...
    'FontName',fontName,'FontSize',fontLabel,'Interpreter','tex', ...
    'Color','k','HorizontalAlignment','right','VerticalAlignment','middle');
text(ax,Case4(1)+1.2,Case4(2)+1.0, ...
    sprintf('Case 4: (%g, %g)',Case4(1),Case4(2)), ...
    'FontName',fontName,'FontSize',fontLabel,'Interpreter','tex', ...
    'Color','k','HorizontalAlignment','left','VerticalAlignment','middle');

%% 7. Response regimes
text(ax,-18,25,{'Suppress {\it A}','Promote {\it B}'}, ...
    'FontName',fontName,'FontSize',fontRegion,'FontWeight','bold', ...
    'Interpreter','tex','Color','k','HorizontalAlignment','center', ...
    'VerticalAlignment','middle');
text(ax,24,16.5,'Promote both', ...
    'FontName',fontName,'FontSize',fontRegion,'FontWeight','bold', ...
    'Interpreter','tex','Color','k','HorizontalAlignment','center', ...
    'VerticalAlignment','middle');
text(ax,-15,-11.1,'Suppress both', ...
    'FontName',fontName,'FontSize',fontRegion,'FontWeight','bold', ...
    'Interpreter','tex','Color','k','HorizontalAlignment','center', ...
    'VerticalAlignment','middle');
text(ax,24,-6.5,{'Promote {\it A}','Suppress {\it B}'}, ...
    'FontName',fontName,'FontSize',fontRegion,'FontWeight','bold', ...
    'Interpreter','tex','Color','k','HorizontalAlignment','center', ...
    'VerticalAlignment','middle');

% Increasing k decreases Q_beta while Q_alpha remains constant in Case 3.
quiver(ax,-25.0,2.0,0,-9.0,0, 'Color','k', ...
    'LineWidth',1.2,'MaxHeadSize',0.35,'HandleVisibility','off');
text(ax,-28,-2.5,'increasing {\it k}', ...
    'FontName',fontName,'FontSize',fontLabel,'Interpreter','tex', ...
    'Rotation',90,'Color','k','HorizontalAlignment','center', ...
    'VerticalAlignment','middle');

%% 8. Axis labels
xlabel(ax,'{\it Q}_{\alpha}', 'Interpreter','tex', ...
    'FontName',fontName,'FontSize',fontAxis,'FontWeight','normal');
ylabel(ax,'{\it Q}_{\beta}', 'Interpreter','tex', ...
    'FontName',fontName,'FontSize',fontAxis,'FontWeight','normal');

drawnow;

%% 9. Export figure files
% Save alongside this script, regardless of the current working directory.
outputDir = fileparts(mfilename('fullpath'));
if isempty(outputDir)
    outputDir = pwd;
end
exportgraphics(fig,fullfile(outputDir,'Fig1.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(outputDir,'Fig1.png'),'Resolution',600);
savefig(fig,fullfile(outputDir,'Fig1.fig'));
