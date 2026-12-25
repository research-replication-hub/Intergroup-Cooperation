clear; clc; close all;

%% =========================================================
% Figure 3
% Case 3 (SD/PD): direct stationary results versus
% first-order weak-selection approximations
%% =========================================================

%% ===== Data file =====
file = '比较一阶和真实值.xlsx';

%% ===== Read data =====
rho_list   = readmatrix(file,'Sheet',1,'Range','A4:A14');
delta_list = readmatrix(file,'Sheet',1,'Range','B3:E3');

% Direct stationary results
X_exact = readmatrix(file,'Sheet',1,'Range','B4:E14');
Y_exact = readmatrix(file,'Sheet',1,'Range','J4:M14');

% First-order weak-selection approximations
X_theory = readmatrix(file,'Sheet',1,'Range','B21:E31');
Y_theory = readmatrix(file,'Sheet',1,'Range','J21:M31');


%% ===== Plot data =====
n_delta = numel(delta_list);
colors = lines(n_delta);

Yexact  = {X_exact,Y_exact};
Ytheory = {X_theory,Y_theory};

panelTitle = {'Population A','Population B'};

fileNames = {'Fig_3a_Population_A', ...
             'Fig_3b_Population_B'};

% Display only selection intensities in the legend
legend_text = cell(1,n_delta);

for j = 1:n_delta

    legend_text{j} = sprintf('$\\delta=%g$',delta_list(j));

end


%% ===== Figure style =====

fontName = 'Times New Roman';  % 普通文字和坐标轴刻度字体

fontSizeTitle  = 18;           % 子图标题字号
fontSizeLabel  = 18;           % 横纵坐标标题字号
fontSizeTick   = 18;           % 坐标轴刻度数字字号
fontSizeLegend = 16;           % 图例字号

lineWidthCurve = 2.0;          % 数据曲线宽度


%% ===== Figure dimensions =====

figWidth  = 620;               % 画布宽度（像素）
figHeight = 480;               % 画布高度（像素）

figPositions = [
    200 200 figWidth figHeight;
    850 200 figWidth figHeight
];


%% ===== Axis limits and ticks =====

% Different y-axis ranges preserve the visibility
% of each population.

yLimits = [
    0.38 0.50;                 % Population A 纵坐标范围
    0.46 0.50                  % Population B 纵坐标范围
];

yTicks = {
    0.38:0.02:0.50,            % Population A 纵坐标刻度
    0.46:0.01:0.50             % Population B 纵坐标刻度
};


%% =========================================================
% Plot and export two separate figures
%% =========================================================

for jj = 1:2

    fig = figure( ...
        'Color','w', ...
        'Units','pixels', ...
        'Position',figPositions(jj,:));

    ax = axes('Parent',fig);

    hold(ax,'on');
    box(ax,'on');


    %% ===== Plot curves =====

    h_delta = gobjects(1,n_delta);

    for j = 1:n_delta

        % Direct stationary results: solid lines

        h_delta(j) = plot(ax, ...
            rho_list, ...
            Yexact{jj}(:,j), ...
            '-', ...
            'Color',colors(j,:), ...
            'LineWidth',lineWidthCurve);

        % First-order approximations: dashed lines

        plot(ax, ...
            rho_list, ...
            Ytheory{jj}(:,j), ...
            '--', ...
            'Color',colors(j,:), ...
            'LineWidth',lineWidthCurve, ...
            'HandleVisibility','off');

    end


    %% ===== Axis labels and title =====

    xlabel(ax,'$\rho$', ...
        'Interpreter','latex', ...
        'FontSize',fontSizeLabel);

    ylabel(ax,'Stationary cooperation', ...
        'Interpreter','none', ...
        'FontName',fontName, ...
        'FontSize',fontSizeLabel);

    title(ax,panelTitle{jj}, ...
        'Interpreter','none', ...
        'FontName',fontName, ...
        'FontSize',fontSizeTitle, ...
        'FontWeight','normal');


    %% ===== Legend =====

   lgd = legend(ax,h_delta,legend_text, ...
    'Interpreter','latex', ...
    'Location','east', ...
    'FontSize',fontSizeLegend, ...
    'TextColor','k', ...
    'Box','on');

%% ===== Adjust legend position =====
drawnow;
lgd.Units = 'normalized';

pos = lgd.Position;
pos(2) = pos(2) + 0.08;  % 图例向上移动
lgd.Position = pos;

    %% ===== Axis settings =====

    set(ax, ...
        'FontName',fontName, ...
        'FontSize',fontSizeTick, ...
        'TickDir','in', ...
        'Box','on');

    xlim(ax,[0 1]);

    ylim(ax,yLimits(jj,:));

    xticks(ax,0:0.2:1);

    yticks(ax,yTicks{jj});

    xtickformat(ax,'%.1f');

    ytickformat(ax,'%.2f');


    %% ===== Remove background grid =====

    grid(ax,'off');

    if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar)

        ax.Toolbar.Visible = 'off';

    end


    %% ===== Save figure =====

    drawnow;

    % Export vector PDF
    exportgraphics(fig, ...
        [fileNames{jj} '.pdf'], ...
        'ContentType','vector');

    % Export high-resolution PNG
    exportgraphics(fig, ...
        [fileNames{jj} '.png'], ...
        'Resolution',600);

    % Save editable MATLAB figure
    savefig(fig,[fileNames{jj} '.fig']);

end