clear; clc; close all;

%% =========================================================
% Fig. 5
% Population-size dependence of cooperation in Case 3
%
% Case 3:
%   Within-group game  = Snowdrift
%   Between-group game = Prisoner's Dilemma
%
% Fixed population size:
%   H = 10
%
% Variable population size:
%   G = 10, 20, 21, 30, 50
%
% Fixed parameters:
%   k     = 0.1
%   v     = 0.001
%   delta = 0.01
%
% First-order response indicator:
%   Q_beta = 6 - 3*k*(G-1)
%
% Theoretical population-size threshold:
%   G* = 1 + 2/k = 21
%% =========================================================


%% ===================== Parameters =========================

H = 10;

G_list = [10 20 21 30 50];

k = 0.1;
v = 0.001;
delta = 0.01;

% 81-point rho grid
rho_list = linspace(0,1,81);

nG = length(G_list);
nr = length(rho_list);


%% ===================== Storage ============================

% Stationary cooperation in population B
Y = zeros(nr,nG);

% First-order response indicators
Q_beta_list = zeros(1,nG);

% Stationary residuals
residuals = zeros(nr,nG);


%% ================= Theoretical threshold ==================

G_star = 1 + 2/k;

Q_alpha = 3*(3-H);

fprintf('\n=========================================\n');
fprintf('Population-size threshold\n');
fprintf('Fixed population size H = %d\n',H);
fprintf('G* = 1 + 2/k = %.4f\n',G_star);
fprintf('Q_alpha = %.4f\n',Q_alpha);
fprintf('=========================================\n\n');

for iG = 1:nG

    G = G_list(iG);

    Q_beta = 6 - 3*k*(G-1);

    Q_beta_list(iG) = Q_beta;

    fprintf('H = %2d, G = %2d, Q_beta = %+8.4f', ...
        H,G,Q_beta);

    if Q_beta > 1e-10

        fprintf('   --> positive first-order response\n');

    elseif Q_beta < -1e-10

        fprintf('   --> negative first-order response\n');

    else

        fprintf('   --> zero first-order response\n');

    end

end

fprintf('\n');


%% ====================== Main loop =========================

for iG = 1:nG

    G = G_list(iG);

    fprintf('=========================================\n');
    fprintf('Computing H = %d, G = %d\n',H,G);
    fprintf('=========================================\n');

    for ir = 1:nr

        rho = rho_list(ir);

        %% Build sparse transition matrix

        P = build_P_sparse(H,G,rho,delta,v,k);

        %% Stationary distribution

        pi = stationary_sparse(P);

        %% Mean cooperation levels

        [~,y] = mean_xy(pi,H,G);

        Y(ir,iG) = y;

        %% Stationary residual

        residuals(ir,iG) = norm(pi*P-pi,1);

        fprintf('H=%2d, G=%2d, rho=%.4f, Y=%.10f\n', ...
            H,G,rho,y);

    end

    fprintf('\n');

end


%% ================= Response diagnostics ===================

fprintf('\n=====================================================\n');
fprintf('Direct changes from rho=0 to rho=1\n');
fprintf('=====================================================\n\n');

fprintf('%6s %12s %14s %14s %16s\n', ...
    'G','Q_beta','Y(rho=0)','Y(rho=1)','Change');

dY_list = zeros(1,nG);

for iG = 1:nG

    G = G_list(iG);

    Y0 = Y(1,iG);
    Y1 = Y(end,iG);

    dY = Y1-Y0;

    dY_list(iG) = dY;

    fprintf('%6d %+12.4f %14.9f %14.9f %+16.9e\n', ...
        G,Q_beta_list(iG),Y0,Y1,dY);

end


%% ================= Monotonicity check =====================

fprintf('\n=========================================\n');
fprintf('Numerical response directions\n');
fprintf('=========================================\n');

for iG = 1:nG

    G = G_list(iG);

    dY_grid = diff(Y(:,iG));

    if all(dY_grid > 0)

        fprintf('G = %2d: increasing on the rho-grid\n',G);

    elseif all(dY_grid < 0)

        fprintf('G = %2d: decreasing on the rho-grid\n',G);

    else

        fprintf('G = %2d: non-monotone or nearly flat\n',G);

    end

end

fprintf('\nMaximum stationary residual: %.3e\n', ...
    max(residuals(:)));


%% ========================= Plot ============================

%% ===== Figure style =====
fontName = 'Times New Roman';  % 普通文字及坐标轴刻度字体

fontSizeLabel  = 16;           % 横纵坐标标题字号
fontSizeTick   = 14;           % 坐标轴刻度数字字号
fontSizeLegend = 12;           % 图例字号
fontSizeText   = 16;           % 区域文字字号

lineWidthCurve  = 2.0;         % 数据曲线线宽
lineWidthAxes   = 1.2;         % 坐标轴边框线宽
lineWidthLegend = 0.8;         % 图例边框线宽

figWidth   = 6.4;              % 画布宽度（英寸）
figHeight  = 4.5;              % 画布高度（英寸）
axPosition = [0.15 0.15 0.82 0.78]; % 绘图区位置

%% ===== Figure dimensions =====
fig = figure( ...
    'Color','w', ...
    'Units','inches', ...
    'Position',[1 1 figWidth figHeight], ...
    'WindowStyle','normal', ...
    'Renderer','painters');

ax = axes('Parent',fig);
hold(ax,'on');
box(ax,'on');

%% ===== Colors =====
colors = [
    0.0000 0.4470 0.7410;   % G = 10   blue
    0.8500 0.3250 0.0980;   % G = 20   orange
    0.0000 0.0000 0.0000;   % G = 21   black dashed
    0.4940 0.1840 0.5560;   % G = 30   purple
    0.4660 0.6740 0.1880    % G = 50   green
];

%% ===== Plot curves =====
for iG = 1:nG

    G = G_list(iG);

    % Highlight the theoretical threshold with a dashed curve.
    if abs(G-G_star) < 1e-10
        lineStyle = '--';
    else
        lineStyle = '-';
    end

    plot(ax, rho_list, Y(:,iG), ...
        'LineStyle',lineStyle, ...
        'Color',colors(iG,:), ...
        'LineWidth',lineWidthCurve, ...
        'DisplayName',sprintf('$G=%d$',G));

end

%% ===== Axes style =====
set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSizeTick, ...
    'FontWeight','normal', ...
    'FontAngle','normal', ...
    'TickLabelInterpreter','tex', ...
    'LineWidth',lineWidthAxes, ...
    'TickDir','in', ...
    'TickLength',[0.015 0.015], ...
    'Box','on', ...
    'Layer','top', ...
    'Units','normalized', ...
    'Position',axPosition, ...
    'Color','w', ...
    'XColor','k', ...
    'YColor','k', ...
    'XMinorTick','off', ...
    'YMinorTick','off', ...
    'XMinorGrid','off', ...
    'YMinorGrid','off');

grid(ax,'off');

xlim(ax,[0 1]);
xticks(ax,0:0.2:1);
xtickformat(ax,'%.1f');

ylim(ax,[0.4909 0.4951]);
yticks(ax,0.491:0.001:0.495);
ytickformat(ax,'%.3f');

%% ===== Axis labels =====
xlabel(ax,'$\rho$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);

ylabel(ax,'Stationary cooperation in population B', ...
    'Interpreter','tex', ...
    'FontName',fontName, ...
    'FontAngle','normal', ...
    'FontWeight','normal', ...
    'FontSize',fontSizeLabel);

%% ===== Legend =====
lgd = legend(ax, ...
    'show', ...
    'Location','southwest', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLegend, ...
    'FontWeight','normal', ...
    'FontAngle','normal', ...
    'Color','w', ...
    'EdgeColor','k', ...
    'TextColor','k', ...
    'Box','on', ...
    'LineWidth',lineWidthLegend);

% The uploaded script contains no visible region annotations.
% Preserve its current appearance without adding new text.

if isprop(lgd,'ItemTokenSize')
    lgd.ItemTokenSize = [26 12];
end

% Keep the same axes position as Figure 4.
ax.Position = axPosition;

% Hide the axes toolbar without changing the figure content.
if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end

hold(ax,'off');
drawnow;


%% ======================== Save =============================

% Save numerical results
save( ...
    'result_case3_fixed_H_population_size.mat', ...
    'Y', ...
    'H', ...
    'G_list', ...
    'rho_list', ...
    'k', ...
    'v', ...
    'delta', ...
    'G_star', ...
    'Q_alpha', ...
    'Q_beta_list', ...
    'dY_list', ...
    'residuals');

% Save high-resolution PNG
exportgraphics( ...
    fig, ...
    'Fig5_case3_fixed_H_population_size.png', ...
    'Resolution',600);

% Save vector PDF
exportgraphics( ...
    fig, ...
    'Fig5_case3_fixed_H_population_size.pdf', ...
    'ContentType','vector');

% Save editable MATLAB figure
savefig( ...
    fig, ...
    'Fig5_case3_fixed_H_population_size.fig');

fprintf('\nAll computations completed.\n');
fprintf('Figures and numerical results have been saved.\n');
%% =========================================================
% Sparse transition matrix
%% =========================================================

function P = build_P_sparse(H,G,rho,delta,v,k)

S = (H+1)*(G+1);

% Each state has at most five nonzero transitions
P = spalloc(S,S,5*S);

idx = @(h,g) h*(G+1) + g + 1;


%% ==================== Payoff constants ====================

% ---------------------------------------------------------
% Case 3:
% Within-group = Snowdrift game
% ---------------------------------------------------------

a11 = 3;
a12 = 1;
a21 = 4;
a22 = 0;

b11 = 3;
b12 = 1;
b21 = 4;
b22 = 0;


% ---------------------------------------------------------
% Between-group = Prisoner's Dilemma
% ---------------------------------------------------------

c11 = 3;
c12 = 0;
c21 = 5;
c22 = 1;


% Population B's between-group payoffs scaled by k

d11 = 3*k;
d21 = 0;

d12 = 5*k;
d22 = k;


%% ====================== State loop ========================

for h = 0:H

for g = 0:G

    i = idx(h,g);

    h1 = h;
    h2 = H-h;

    g1 = g;
    g2 = G-g;


    %% =====================================================
    % Payoffs
    %% =====================================================

    D_A = H + rho*G - 1;

    D_B = rho*H + G - 1;


    %% Population A: cooperation

    pa1 = ...
        ( ...
         h1*a11 ...
         + h2*a12 ...
         + rho*(g1*c11 + g2*c12) ...
         - a11 ...
         ) / D_A;


    %% Population A: defection

    pa2 = ...
        ( ...
         h1*a21 ...
         + h2*a22 ...
         + rho*(g1*c21 + g2*c22) ...
         - a22 ...
         ) / D_A;


    %% Population B: cooperation

    pb1 = ...
        ( ...
         g1*b11 ...
         + g2*b12 ...
         + rho*(h1*d11 + h2*d21) ...
         - b11 ...
         ) / D_B;


    %% Population B: defection

    pb2 = ...
        ( ...
         g1*b21 ...
         + g2*b22 ...
         + rho*(h1*d12 + h2*d22) ...
         - b22 ...
         ) / D_B;


    %% =====================================================
    % Fitness
    %% =====================================================

    f_a1 = exp(delta*pa1);
    f_a2 = exp(delta*pa2);

    f_b1 = exp(delta*pb1);
    f_b2 = exp(delta*pb2);


    F_a = f_a1*h1 + f_a2*h2;

    F_b = f_b1*g1 + f_b2*g2;


    %% =====================================================
    % Population A transitions
    %% =====================================================

    % h -> h+1
    if h < H

        P(i,idx(h+1,g)) = ...
            (h2/(H+G)) ...
            * ((1-v)*(f_a1*h1/F_a) + v/2);

    end


    % h -> h-1
    if h > 0

        P(i,idx(h-1,g)) = ...
            (h1/(H+G)) ...
            * ((1-v)*(f_a2*h2/F_a) + v/2);

    end


    %% =====================================================
    % Population B transitions
    %% =====================================================

    % g -> g+1
    if g < G

        P(i,idx(h,g+1)) = ...
            (g2/(H+G)) ...
            * ((1-v)*(f_b1*g1/F_b) + v/2);

    end


    % g -> g-1
    if g > 0

        P(i,idx(h,g-1)) = ...
            (g1/(H+G)) ...
            * ((1-v)*(f_b2*g2/F_b) + v/2);

    end


    %% =====================================================
    % Self-loop
    %% =====================================================

    row_sum = full(sum(P(i,:)));

    P(i,i) = 1 - row_sum;


    if P(i,i) < -1e-12

        error( ...
            'Row probability exceeds 1 at h=%d, g=%d', ...
            h,g);

    end

end

end


%% ================= Transition matrix check ================

row_error = max(abs(full(sum(P,2))-1));

if row_error > 1e-12

    error('Transition matrix rows do not sum to one.');

end

if any(nonzeros(P) < -1e-12)

    error('Negative transition probability detected.');

end

end


%% =========================================================
% Stationary distribution
%% =========================================================

function pi = stationary_sparse(P)

S = size(P,1);


%% Solve
%
% pi P = pi
%
% equivalently
%
% (P' - I) pi_col = 0

A = P' - speye(S);

b = sparse(S,1);


%% Replace final equation by normalization condition

A(end,:) = sparse(1,1:S,ones(1,S),1,S);

b(end) = 1;


%% Sparse linear solve

pi_col = A\b;

pi = full(pi_col');


%% Clean tiny negative values

pi(pi < 0 & pi > -1e-12) = 0;


if min(pi) < -1e-10

    warning( ...
        'Stationary distribution has negative components.');

end


%% Normalize again

pi = pi/sum(pi);


%% Stationarity check

res = norm(pi*P-pi,1);

if res > 1e-8

    warning( ...
        'Large stationary residual: %.3e',res);

end

end


%% =========================================================
% Mean cooperation levels
%% =========================================================

function [X,Y] = mean_xy(pi,H,G)

idx_state = 1;

X = 0;
Y = 0;

for h = 0:H

for g = 0:G

    X = X ...
        + pi(idx_state)*(h/H);

    Y = Y ...
        + pi(idx_state)*(g/G);

    idx_state = idx_state + 1;

end

end

end