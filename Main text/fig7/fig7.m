clear; clc; close all;

%% =========================================================
% Figure 7
% Stationary cooperation under different mutation probabilities
% in Case 3
%
% Case 3:
%   Within-group game = Snowdrift game
%   Cross-group game  = Prisoner's Dilemma
%
% Fixed parameters:
%   H = G = 10
%   k = 0.1
%   delta = 0.01
%
% Mutation probabilities:
%   v = 0.001, 0.005, 0.01, 0.05
%
% Output:
%   Fig7a.pdf / .png / .fig
%   Fig7b.pdf / .png / .fig
%   result_fig7_mutation_sensitivity.mat
%% =========================================================


%% ===================== Parameters =========================

H = 10;
G = 10;

k = 0.1;
delta = 0.01;

v_list = [0.001 0.005 0.01 0.05];

% 41-point grid for rho
rho_list = linspace(0,1,41);

nv = length(v_list);
nr = length(rho_list);


%% ===================== Storage ============================

X = zeros(nr,nv);
Y = zeros(nr,nv);


%% ====================== Main loop =========================

for iv = 1:nv

    v = v_list(iv);

    fprintf('=========================================\n');
    fprintf('Computing v = %.4f\n',v);
    fprintf('=========================================\n');

    for ir = 1:nr

        rho = rho_list(ir);

        % Build sparse transition matrix
        P = build_P_sparse(H,G,rho,delta,v,k);

        % Compute stationary distribution
        pi = stationary_sparse(P);

        % Compute stationary cooperation levels
        [x,y] = mean_xy(pi,H,G);

        X(ir,iv) = x;
        Y(ir,iv) = y;

        fprintf( ...
            'v=%.4f   rho=%.3f   X=%.8f   Y=%.8f\n', ...
            v,rho,x,y);

    end

    fprintf('\n');

end


%% ================= Response diagnostics ===================

fprintf('\nChanges from rho=0 to rho=1:\n\n');

for iv = 1:nv

    v = v_list(iv);

    dX = X(end,iv) - X(1,iv);
    dY = Y(end,iv) - Y(1,iv);

    fprintf( ...
        'v=%.4f:   X(1)-X(0) = %+.8e   Y(1)-Y(0) = %+.8e\n', ...
        v,dX,dY);

end


%% ===== Figure style =====
fontName = 'Times New Roman';  % 普通文字及刻度字体
fontSizeTitle  = 18;           % 子图标题字号
fontSizeLabel  = 18;           % 坐标轴标题字号
fontSizeTick   = 16;           % 刻度字号
fontSizeLegend = 14;           % 图例字号
lineWidthCurve = 1.8;          % 曲线宽度
lineWidthAxes  = 1.2;          % 坐标轴边框宽度
lineWidthLegend = 0.8;         % 图例边框宽度
markerSize = 5.5;              % 标记大小

colors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.9290 0.6940 0.1250
    0.4940 0.1840 0.5560
];
markers = {'o','s','^','d'};
legend_text = {'$v=0.001$','$v=0.005$','$v=0.010$','$v=0.050$'};
marker_idx = 1:4:nr;

% 两张图采用相同画布，并保留原子图 A 的绘图区实际宽高。
figWidth = 620;   % 画布宽度（像素）
figHeight = 440;  % 画布高度（像素）
axes_position_A = [124/figWidth 0.15 (0.79*560)/figWidth 0.77];
axes_position_B = axes_position_A;

%% =========================================================
% Figure 7(a): Population A
%% =========================================================
figA = figure('Color','w','Units','pixels', ...
    'Position',[200 150 figWidth figHeight], ...
    'WindowStyle','normal','Visible','on','Renderer','painters');
axA = axes('Parent',figA,'Units','normalized', ...
    'Position',axes_position_A);
hold(axA,'on');
box(axA,'on');

for iv = 1:nv
    plot(axA,rho_list,X(:,iv),'-', ...
        'Color',colors(iv,:), ...
        'Marker',markers{iv}, ...
        'MarkerIndices',marker_idx, ...
        'LineWidth',lineWidthCurve, ...
        'MarkerSize',markerSize, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',colors(iv,:), ...
        'DisplayName',legend_text{iv});
end

set(axA,'FontName',fontName, ...
    'TickLabelInterpreter','tex', ...
    'FontSize',fontSizeTick,'FontWeight','normal', ...
    'LineWidth',lineWidthAxes,'TickDir','in', ...
    'TickLength',[0.015 0.015], ...
    'Box','on','Layer','top','XColor','k','YColor','k');
xlim(axA,[0 1]);
xticks(axA,0:0.2:1);
ylim(axA,[0.478 0.496]);
yticks(axA,0.478:0.002:0.496);
grid(axA,'off');

xlabel(axA,'$\rho$', ...
    'Interpreter','latex','FontSize',fontSizeLabel);
ylabel(axA,'Stationary cooperation', ...
    'Interpreter','none','FontName',fontName, ...
    'FontSize',fontSizeLabel,'FontWeight','normal');
title(axA,'Population $A$', ...
    'Interpreter','latex','FontSize',fontSizeTitle, ...
    'FontWeight','normal');

% 纵坐标标题由 MATLAB 自动定位，不手动设置 Position。
lgdA = legend(axA,'show','Interpreter','latex', ...
    'FontSize',fontSizeLegend,'Location','southwest', ...
    'Box','on','Color','w','EdgeColor','k','TextColor','k');
lgdA.LineWidth = lineWidthLegend;
hold(axA,'off');

%% =========================================================
% Figure 7(b): Population B
%% =========================================================
figB = figure('Color','w','Units','pixels', ...
    'Position',[850 150 figWidth figHeight], ...
    'WindowStyle','normal','Visible','on','Renderer','painters');
axB = axes('Parent',figB,'Units','normalized', ...
    'Position',axes_position_B);
hold(axB,'on');
box(axB,'on');

for iv = 1:nv
    plot(axB,rho_list,Y(:,iv),'-', ...
        'Color',colors(iv,:), ...
        'Marker',markers{iv}, ...
        'MarkerIndices',marker_idx, ...
        'LineWidth',lineWidthCurve, ...
        'MarkerSize',markerSize, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',colors(iv,:), ...
        'DisplayName',legend_text{iv});
end

set(axB,'FontName',fontName, ...
    'TickLabelInterpreter','tex', ...
    'FontSize',fontSizeTick,'FontWeight','normal', ...
    'LineWidth',lineWidthAxes,'TickDir','in', ...
    'TickLength',[0.015 0.015], ...
    'Box','on','Layer','top','XColor','k','YColor','k');
xlim(axB,[0 1]);
xticks(axB,0:0.2:1);
ylim(axB,[0.4925 0.497]);
yticks(axB,0.4925:0.0005:0.497);
grid(axB,'off');

xlabel(axB,'$\rho$', ...
    'Interpreter','latex','FontSize',fontSizeLabel);
ylabel(axB,'Stationary cooperation', ...
    'Interpreter','none','FontName',fontName, ...
    'FontSize',fontSizeLabel,'FontWeight','normal');
title(axB,'Population $B$', ...
    'Interpreter','latex','FontSize',fontSizeTitle, ...
    'FontWeight','normal');

% 纵坐标标题由 MATLAB 自动定位，不手动设置 Position。
lgdB = legend(axB,'show','Interpreter','latex', ...
    'FontSize',fontSizeLegend,'Location','southeast', ...
    'Box','on','Color','w','EdgeColor','k','TextColor','k');
lgdB.LineWidth = lineWidthLegend;
hold(axB,'off');

% B 图例在自动右下角定位的基础上稍微向左、向上移动。
drawnow;
lgdB.Units = 'normalized';
pos = lgdB.Position;
ap = axB.Position;
% 保留图例实际宽高，限制其位置在绘图区内。
pos(1) = max(ap(1)+0.01, min(pos(1)-0.02, ap(1)+ap(3)-pos(3)-0.01));
pos(2) = max(ap(2)+0.01, min(pos(2)+0.01, ap(2)+ap(4)-pos(4)-0.01));
lgdB.Position = pos;
drawnow;

%% ===== Export both figures after creating both windows =====
% 固定两个绘图区及导出页面尺寸，不进行内容自动裁边。
axA.Position = axes_position_A;
axB.Position = axes_position_B;
drawnow;
ppi = get(groot,'ScreenPixelsPerInch');
pageW = figWidth/ppi;
pageH = figHeight/ppi;
set([figA figB], 'PaperUnits','inches', ...
    'PaperSize',[pageW pageH], ...
    'PaperPositionMode','manual', ...
    'PaperPosition',[0 0 pageW pageH], ...
    'InvertHardcopy','off');
print(figA,'Fig7a.pdf','-dpdf','-painters');
print(figA,'Fig7a.png','-dpng','-r600');
savefig(figA,'Fig7a.fig');
print(figB,'Fig7b.pdf','-dpdf','-painters');
print(figB,'Fig7b.png','-dpng','-r600');
savefig(figB,'Fig7b.fig');

%% ======================== Save data ========================

save( ...
    'result_fig7_mutation_sensitivity.mat', ...
    'X', ...
    'Y', ...
    'rho_list', ...
    'v_list', ...
    'H', ...
    'G', ...
    'k', ...
    'delta');


%% ======================== Completion =======================

fprintf('\n=========================================\n');
fprintf('Figure 7 completed.\n');
fprintf('=========================================\n');

fprintf('Output files:\n');
fprintf('Fig7a.pdf\n');
fprintf('Fig7a.png\n');
fprintf('Fig7a.fig\n');
fprintf('Fig7b.pdf\n');
fprintf('Fig7b.png\n');
fprintf('Fig7b.fig\n');
fprintf('result_fig7_mutation_sensitivity.mat\n');




%% =========================================================
% Local function 1:
% Construct the sparse transition matrix
%% =========================================================

function P = build_P_sparse(H,G,rho,delta,v,k)

S = (H+1)*(G+1);

% Each state has at most five nonzero transitions
P = spalloc(S,S,5*S);

% State index
idx = @(h,g) h*(G+1) + g + 1;


%% ==================== Payoff constants ====================

% ---------------------------------------------------------
% Case 3:
% Within-group interactions: Snowdrift game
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
% Cross-group interactions: Prisoner's Dilemma
% ---------------------------------------------------------

c11 = 3;
c12 = 0;
c21 = 5;
c22 = 1;


% Population B's cross-group payoffs scaled by k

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


        %% =================================================
        % Normalized payoffs
        %% =================================================

        D_A = H + rho*G - 1;
        D_B = rho*H + G - 1;


        % Population A: cooperation

        pa1 = ...
            ( ...
              h1*a11 ...
            + h2*a12 ...
            + rho*(g1*c11 + g2*c12) ...
            - a11 ...
            ) / D_A;


        % Population A: defection

        pa2 = ...
            ( ...
              h1*a21 ...
            + h2*a22 ...
            + rho*(g1*c21 + g2*c22) ...
            - a22 ...
            ) / D_A;


        % Population B: cooperation

        pb1 = ...
            ( ...
              g1*b11 ...
            + g2*b12 ...
            + rho*(h1*d11 + h2*d21) ...
            - b11 ...
            ) / D_B;


        % Population B: defection

        pb2 = ...
            ( ...
              g1*b21 ...
            + g2*b22 ...
            + rho*(h1*d12 + h2*d22) ...
            - b22 ...
            ) / D_B;


        %% =================================================
        % Exponential fitness
        %% =================================================

        f_a1 = exp(delta*pa1);
        f_a2 = exp(delta*pa2);

        f_b1 = exp(delta*pb1);
        f_b2 = exp(delta*pb2);

        F_a = f_a1*h1 + f_a2*h2;
        F_b = f_b1*g1 + f_b2*g2;


        %% =================================================
        % Population A transitions
        %% =================================================

        % Transition from (h,g) to (h+1,g)

        if h < H

            P(i,idx(h+1,g)) = ...
                (h2/(H+G)) ...
                * ((1-v)*(f_a1*h1/F_a) + v/2);

        end


        % Transition from (h,g) to (h-1,g)

        if h > 0

            P(i,idx(h-1,g)) = ...
                (h1/(H+G)) ...
                * ((1-v)*(f_a2*h2/F_a) + v/2);

        end


        %% =================================================
        % Population B transitions
        %% =================================================

        % Transition from (h,g) to (h,g+1)

        if g < G

            P(i,idx(h,g+1)) = ...
                (g2/(H+G)) ...
                * ((1-v)*(f_b1*g1/F_b) + v/2);

        end


        % Transition from (h,g) to (h,g-1)

        if g > 0

            P(i,idx(h,g-1)) = ...
                (g1/(H+G)) ...
                * ((1-v)*(f_b2*g2/F_b) + v/2);

        end


        %% =================================================
        % Self-loop probability
        %% =================================================

        row_sum = full(sum(P(i,:)));

        P(i,i) = 1 - row_sum;


        %% Check transition probabilities

        if P(i,i) < -1e-12

            error( ...
                'Row probability exceeds 1 at h=%d, g=%d', ...
                h,g);

        end

    end

end

end


%% =========================================================
% Local function 2:
% Compute the stationary distribution
%% =========================================================

function pi = stationary_sparse(P)

S = size(P,1);


%% Solve the stationary equations
%
% pi P = pi
%
% Equivalently:
%
% (P' - I) pi_col = 0

A = P' - speye(S);

b = sparse(S,1);


%% Replace the final equation with normalization condition

A(end,:) = sparse(1,1:S,ones(1,S),1,S);

b(end) = 1;


%% Sparse linear system

pi_col = A\b;

pi = full(pi_col');


%% Clean tiny negative values caused by numerical rounding

pi(pi < 0 & pi > -1e-12) = 0;


%% Check negative components

if min(pi) < -1e-10

    warning( ...
        'Stationary distribution has negative components.');

end


%% Normalize again

pi = pi/sum(pi);


%% Check stationarity

res = norm(pi*P-pi,1);

if res > 1e-8

    warning( ...
        'Large stationary residual: %.3e',res);

end

end


%% =========================================================
% Local function 3:
% Compute stationary mean cooperation levels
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