clear; clc; close all;

%% ===== File name =====
file = '比较一阶和真实值.xlsx';
% 如果不在当前文件夹，改成完整路径：
% file = 'F:\LK\论文5（李）\20260706\比较一阶和真实值.xlsx';

%% ===== Read data =====
rho_list = readmatrix(file, 'Sheet', 1, 'Range', 'A4:A14');
delta_list = readmatrix(file, 'Sheet', 1, 'Range', 'B3:E3');

% Exact stationary results
X_exact = readmatrix(file, 'Sheet', 1, 'Range', 'B4:E14');
Y_exact = readmatrix(file, 'Sheet', 1, 'Range', 'J4:M14');

% First-order approximation
X_theory = readmatrix(file, 'Sheet', 1, 'Range', 'B21:E31');
Y_theory = readmatrix(file, 'Sheet', 1, 'Range', 'J21:M31');

%% ===== Compute absolute errors =====
%Err_X = X_exact - X_theory;
%Err_Y = Y_exact - Y_theory;
%% ===== Compute absolute errors =====
Err_X = abs(X_exact - X_theory);
Err_Y = abs(Y_exact - Y_theory);
%% ===== Only plot weak selection cases =====
% 只保留 delta = 0.001, 0.005, 0.01
idx_small = delta_list <= 0.01;

delta_small = delta_list(idx_small);
Err_X_small = Err_X(:, idx_small);
Err_Y_small = Err_Y(:, idx_small);

%% ===== Figure style =====
fontName = 'Times New Roman';  % 全图字体

fontSizeTitle  = 18;           % 子图标题字号
fontSizeLabel  = 18;           % 横纵坐标标题字号
fontSizeTick   = 18;           % 坐标轴刻度数字字号
fontSizeLegend = 16;           % 图例字号

colors = lines(length(delta_small));

legend_text = cell(1,length(delta_small));

for j = 1:length(delta_small)
    legend_text{j} = sprintf('$\\delta=%.3f$',delta_small(j));
end

%% =========================================================
% Figure 1: Error for strong population
%% =========================================================

figure('Color','w','Position',[200 200 620 480]);

hold on; box on;

for j = 1:length(delta_small)

    plot(rho_list, Err_X_small(:,j), '-', ...
        'LineWidth', 2, ...
        'Color', colors(j,:));

end

%% ===== Axis labels and title =====

xlabel('$\rho$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);

ylabel('$E_{\alpha}$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);

title('Population A', ...
    'Interpreter', 'latex', ...
    'FontName', fontName, ...
    'FontSize', fontSizeTitle, ...
    'FontWeight', 'normal');

%% ===== Legend =====

legend(legend_text, ...
    'Interpreter','latex', ...
    'Location','northwest', ...
    'FontSize',fontSizeLegend, ...
    'TextColor','k');

%% ===== Axis settings =====

set(gca, ...
    'FontName', fontName, ...
    'FontSize', fontSizeTick);

xlim([min(rho_list), max(rho_list)]);

% 让纵坐标不要被压得太死
ylim([0, 1.1*max(Err_X_small(:))]);

%% ===== Save figure =====
exportgraphics(gcf, 'Fig_S1a.pdf', ...
    'ContentType', 'vector');


%% =========================================================
% Figure 2: Error for weak population
%% =========================================================

figure('Color','w','Position',[850 200 620 480]);

hold on; box on;

for j = 1:length(delta_small)

    plot(rho_list, Err_Y_small(:,j), '-', ...
        'LineWidth', 2, ...
        'Color', colors(j,:));

end

%% ===== Axis labels and title =====
xlabel('$\rho$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);

ylabel('$E_{\beta}$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);

title('Population B', ...
    'Interpreter', 'latex', ...
    'FontName', fontName, ...
    'FontSize', fontSizeTitle, ...
    'FontWeight', 'normal');

%% ===== Legend =====

legend(legend_text, ...
    'Interpreter','latex', ...
    'Location','northwest', ...
    'FontSize',fontSizeLegend, ...
    'TextColor','k');
%% ===== Axis settings =====

set(gca, ...
    'FontName', fontName, ...
    'FontSize', fontSizeTick);

xlim([min(rho_list), max(rho_list)]);

ylim([0, 1.1*max(Err_Y_small(:))]);


%% ===== Save figure =====
exportgraphics(gcf, 'Fig_S1b.pdf', ...
    'ContentType', 'vector');