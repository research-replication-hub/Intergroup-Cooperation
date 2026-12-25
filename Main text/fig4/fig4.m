clear; clc; close all;

%% =========================================================
% Figure 4
% Payoff-asymmetry threshold in Case 3
%
% Compare:
%   1. Direct finite-difference response of population B
%   2. First-order weak-selection response
%
% Fixed parameters:
%   H = G = 10
%   v = 0.001
%   delta = 0.01
%   rho0 = 0.5
%
% Case 3:
%   Within-group game  = Snowdrift
%   Between-group game = Prisoner's Dilemma
%% =========================================================

%% ===================== Parameters =========================
H = 10;
G = 10;

v = 0.001;
delta = 0.01;

rho0 = 0.5;      % response evaluated at rho = 0.5
drho = 0.001;    % centered finite-difference step

rho_minus = rho0 - drho;
rho_plus  = rho0 + drho;

k_list = linspace(0,0.55,111);
nk = length(k_list);

%% ===================== Storage ============================
response_direct = zeros(nk,1);
response_first  = zeros(nk,1);

Y_minus = zeros(nk,1);
Y_plus  = zeros(nk,1);

%% ================= First-order constants ==================
L_G = ((1-v)*(G-1)) / ...
      (8*(1 + (G-1)*v));

D_B = G - 1 + rho0*H;

k_star = 2/(G-1);

fprintf('Predicted threshold k* = %.8f\n', k_star);

%% ====================== Main loop =========================
for ik = 1:nk

    k = k_list(ik);

    %% ----- direct stationary computation at rho0 - drho -----
    P_minus = build_P(H,G,rho_minus,delta,v,k);
    pi_minus = stationary(P_minus);

    [~, y_minus] = mean_xy(pi_minus,H,G);
    Y_minus(ik) = y_minus;

    %% ----- direct stationary computation at rho0 + drho -----
    P_plus = build_P(H,G,rho_plus,delta,v,k);
    pi_plus = stationary(P_plus);

    [~, y_plus] = mean_xy(pi_plus,H,G);
    Y_plus(ik) = y_plus;

    %% ----- centered finite-difference response -----
    response_direct(ik) = ...
        (y_plus - y_minus)/(2*drho);

    %% ----- first-order weak-selection response -----
    Q_beta = 6 - 3*k*(G-1);

    response_first(ik) = ...
        delta * L_G * H * Q_beta / (D_B^2);

    fprintf( ...
        'k = %.3f   direct = %+ .6e   first-order = %+ .6e\n', ...
        k, response_direct(ik), response_first(ik));

end

%% ================= Find numerical zero ====================
idx_cross = find( ...
    response_direct(1:end-1).*response_direct(2:end) <= 0, ...
    1);

if ~isempty(idx_cross)

    k1 = k_list(idx_cross);
    k2 = k_list(idx_cross+1);

    r1 = response_direct(idx_cross);
    r2 = response_direct(idx_cross+1);

    k_zero_direct = ...
        k1 - r1*(k2-k1)/(r2-r1);

    fprintf( ...
        '\nDirect finite-difference zero: k = %.8f\n', ...
        k_zero_direct);

else

    k_zero_direct = NaN;

    fprintf( ...
        '\nNo direct sign change found on k in the plotted interval.\n');

end


%% ===== Figure style =====
fontName = 'Times New Roman';  % 全图字体

fontSizeLabel  = 16;            % 主图横纵坐标标题字号
fontSizeTick   = 16;            % 主图刻度数字字号
fontSizeLegend = 14;            % 图例字号
fontSizeInset  = 13;            % 局部放大窗口刻度字号
fontSizeNote   = 14;            % 理论阈值标注字号

lineWidthCurve  = 2.0;          % 数据曲线宽度
lineWidthAxes   = 1.5;          % 主图坐标轴边框宽度
lineWidthLegend = 0.8;          % 图例边框宽度
lineWidthInset  = 1.0;          % 局部放大窗口边框宽度

%% ===== Colors =====
colorFirst  = [0.1216 0.4667 0.7059];
colorDirect = [1.0000 0.4980 0.0549];
colorZero   = [0.65 0.65 0.65];
colorStar   = [0.35 0.35 0.35];

%% ===== Plot data =====
% Both main and inset ticks represent the response in units of 10^(-3).
% The saved numerical data remain unscaled.
resp_direct_plot = 1e3*response_direct;
resp_first_plot  = 1e3*response_first;

%% ===== Figure dimensions =====
figWidth   = 6.4;  % inches
figHeight  = 4.5;  % inches
%axPosition = [0.15 0.15 0.82 0.78];
axPosition = [0.15 0.15 0.82 0.74];

fig = figure('Color','w','Units','inches', ...
    'Position',[1 1 figWidth figHeight], ...
    'Renderer','painters','WindowStyle','normal');

ax = axes('Parent',fig,'Units','normalized', ...
    'Position',axPosition);
hold(ax,'on');

%% ===== Reference lines =====
yline(ax,0,'-', ...
    'Color',colorZero,'LineWidth',0.9, ...
    'HandleVisibility','off');

xline(ax,k_star,':', ...
    'Color',colorStar,'LineWidth',1.4, ...
    'HandleVisibility','off');

%% ===== Main curves =====
% Follow the line assignments in the reference figure.
p1 = plot(ax,k_list,resp_first_plot,'-', ...
    'Color',colorFirst,'LineWidth',lineWidthCurve);

p2 = plot(ax,k_list,resp_direct_plot,'--', ...
    'Color',colorDirect,'LineWidth',lineWidthCurve);

%% ===== Main axes style =====
set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSizeTick, ...
    'FontWeight','normal', ...
    'TickLabelInterpreter','tex', ...
    'LineWidth',lineWidthAxes, ...
    'TickDir','in', ...
    'TickLength',[0.015 0.015], ...
    'Box','on','Layer','top', ...
    'Color','w','XColor','k','YColor','k', ...
    'XMinorTick','off','YMinorTick','off');

grid(ax,'off');
if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end

xlim(ax,[0 0.55]);
ylim(ax,[-5.5 3.8]);
xticks(ax,0:0.1:0.5);
yticks(ax,-5:1:3);
xticklabels(ax,{'0','0.1','0.2','0.3','0.4','0.5'});
ytickformat(ax,'%.0f');

%% ===== Axis labels =====
xlabel(ax,'k','Interpreter','none', ...
    'FontName',fontName,'FontSize',fontSizeLabel, ...
    'FontWeight','normal','FontAngle','italic');

% Unicode math characters with TeX subscripts, using the selected font.
yLabel = [char(8706) char(10216) '{\it y}_{' char(946) '_1}' ...
          char(10217) '_{' char(961) ',' char(948) '}/' ...
          char(8706) char(961)];
ylabel(ax, ...
    '$\partial\langle y_{\beta_1}\rangle_{\rho,\delta}/\partial\rho$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);
% Explicitly show the scale omitted in the original plot.
text(ax,0,1.005,'\times 10^{-3}', ...
    'Units','normalized','Interpreter','tex', ...
    'FontName',fontName,'FontSize',fontSizeTick, ...
    'HorizontalAlignment','left','VerticalAlignment','bottom', ...
    'Clipping','off');

%% ===== Legend =====
lgd = legend(ax,[p1 p2], ...
    {'First-order approximation','Direct calculation'}, ...
    'Location','northeast','Interpreter','none', ...
    'FontName',fontName,'FontSize',fontSizeLegend, ...
    'FontWeight','normal','Box','on', ...
    'Color','w','EdgeColor','k','TextColor','k');
lgd.LineWidth = lineWidthLegend;
if isprop(lgd,'ItemTokenSize')
    lgd.ItemTokenSize = [26 12];
end

ax.Position = axPosition;

%% ===== Threshold annotation =====
text(ax,0.246,1.36,'{\it k}^{*} = 2/9', ...
    'Interpreter','tex','FontName',fontName, ...
    'FontSize',fontSizeNote,'Color','k', ...
    'HorizontalAlignment','left','VerticalAlignment','bottom');

% Convert arrow endpoints from data coordinates to figure coordinates.
xRange = xlim(ax);
yRange = ylim(ax);
xToFig = @(x) axPosition(1) + axPosition(3)* ...
    (x-xRange(1))/diff(xRange);
yToFig = @(y) axPosition(2) + axPosition(4)* ...
    (y-yRange(1))/diff(yRange);

annotation(fig,'arrow', ...
    xToFig([0.251 k_star+0.004]), ...
    yToFig([1.22 0.55]), ...
    'Color','k','LineWidth',1.0, ...
    'HeadLength',7,'HeadWidth',7);

%% ===== Inset: local magnification =====
% Positions relative to the main axes: [left bottom width height].
insetRelative = [0.105 0.15 0.25 0.255];
insetPosition = [ ...
    axPosition(1)+axPosition(3)*insetRelative(1), ...
    axPosition(2)+axPosition(4)*insetRelative(2), ...
    axPosition(3)*insetRelative(3), ...
    axPosition(4)*insetRelative(4)];

axInset = axes('Parent',fig,'Units','normalized', ...
    'Position',insetPosition,'Color','w');
hold(axInset,'on');

plot(axInset,k_list,resp_first_plot,'-', ...
    'Color',colorFirst,'LineWidth',1.5);
plot(axInset,k_list,resp_direct_plot,'--', ...
    'Color',colorDirect,'LineWidth',1.5);

set(axInset, ...
    'FontName',fontName,'FontSize',fontSizeInset, ...
    'FontWeight','normal','TickLabelInterpreter','tex', ...
    'LineWidth',lineWidthInset,'TickDir','in', ...
    'TickLength',[0.025 0.025], ...
    'Box','on','Layer','top', ...
    'XColor','k','YColor','k', ...
    'XMinorTick','off','YMinorTick','off');
grid(axInset,'off');

% The actual calculated curves determine the vertical range, not the
% illustrative values in the reference image.
xlim(axInset,[0.40 0.50]);
ylim(axInset,[-4.4 -2.5]);
xticks(axInset,[0.40 0.45 0.50]);
yticks(axInset,[-4.4 -4.0 -3.6 -3.2 -2.8]);
xtickformat(axInset,'%.2f');
ytickformat(axInset,'%.1f');

text(axInset,0,1.015,'\times 10^{-3}', ...
    'Units','normalized','Interpreter','tex', ...
    'FontName',fontName,'FontSize',fontSizeInset, ...
    'HorizontalAlignment','left','VerticalAlignment','bottom', ...
    'Clipping','off');

if isprop(axInset,'Toolbar') && ~isempty(axInset.Toolbar)
    axInset.Toolbar.Visible = 'off';
end

%% ===== Export complete figure (including inset and arrow) =====
set(fig,'PaperUnits','inches', ...
    'PaperSize',[figWidth figHeight], ...
    'PaperPositionMode','manual', ...
    'PaperPosition',[0 0 figWidth figHeight], ...
    'InvertHardcopy','off');
drawnow;

fileName = 'Fig_4_case3_k_threshold';
print(fig,[fileName '.pdf'],'-dpdf','-painters');
print(fig,[fileName '.png'],'-dpng','-r600');
savefig(fig,[fileName '.fig']);

%% ===== Save numerical data =====
save([fileName '.mat'], ...
    'k_list','response_direct','response_first', ...
    'Y_minus','Y_plus','H','G','v','delta', ...
    'rho0','drho','k_star','k_zero_direct');

%% =========================================================
% Transition matrix
%% =========================================================
function P = build_P(H,G,rho,delta,v,k)

S = (H+1)*(G+1);
P = zeros(S,S);

idx = @(h,g) h*(G+1) + g + 1;

%% Case 3:
% Within-group: Snowdrift
a11 = 3;
a12 = 1;
a21 = 4;
a22 = 0;

b11 = 3;
b12 = 1;
b21 = 4;
b22 = 0;

% Between-group: Prisoner's Dilemma
c11 = 3;
c12 = 0;
c21 = 5;
c22 = 1;

% Population B scaled by k
d11 = 3*k;
d21 = 0;
d12 = 5*k;
d22 = k;

for h = 0:H
for g = 0:G

    i = idx(h,g);

    h1 = h;
    h2 = H-h;

    g1 = g;
    g2 = G-g;

    %% ====================== Payoff =========================
    pa1 = ...
        (h1*a11 + h2*a12 ...
        + rho*(g1*c11 + g2*c12) ...
        - a11) ...
        /(H + rho*G - 1);

    pa2 = ...
        (h1*a21 + h2*a22 ...
        + rho*(g1*c21 + g2*c22) ...
        - a22) ...
        /(H + rho*G - 1);

    pb1 = ...
        (g1*b11 + g2*b12 ...
        + rho*(h1*d11 + h2*d21) ...
        - b11) ...
        /(rho*H + G - 1);

    pb2 = ...
        (g1*b21 + g2*b22 ...
        + rho*(h1*d12 + h2*d22) ...
        - b22) ...
        /(rho*H + G - 1);

    %% ====================== Fitness ========================
    f_a1 = exp(delta*pa1);
    f_a2 = exp(delta*pa2);

    f_b1 = exp(delta*pb1);
    f_b2 = exp(delta*pb2);

    F_a = f_a1*h1 + f_a2*h2;
    F_b = f_b1*g1 + f_b2*g2;

    %% ================= Alpha transitions ==================
    if h < H

        P(i,idx(h+1,g)) = ...
            (h2/(H+G)) ...
            * ((1-v)*(f_a1*h1/F_a) + v/2);

    end

    if h > 0

        P(i,idx(h-1,g)) = ...
            (h1/(H+G)) ...
            * ((1-v)*(f_a2*h2/F_a) + v/2);

    end

    %% ================= Beta transitions ===================
    if g < G

        P(i,idx(h,g+1)) = ...
            (g2/(H+G)) ...
            * ((1-v)*(f_b1*g1/F_b) + v/2);

    end

    if g > 0

        P(i,idx(h,g-1)) = ...
            (g1/(H+G)) ...
            * ((1-v)*(f_b2*g2/F_b) + v/2);

    end

    %% ====================== Self-loop ======================
    P(i,i) = 1 - sum(P(i,:));

    if P(i,i) < -1e-12

        error( ...
            'Row probability exceeds 1 at h=%d, g=%d', ...
            h,g);

    end

end
end

end


%% =========================================================
% Stationary distribution
%% =========================================================
function pi = stationary(P)

S = size(P,1);

A = P' - eye(S);
b = zeros(S,1);

%% Replace final equation with normalization condition
A(end,:) = ones(1,S);
b(end) = 1;

pi_col = A\b;

pi = pi_col';

%% Remove tiny negative floating-point values
pi(pi < 0 & pi > -1e-12) = 0;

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
% Mean cooperation levels
%% =========================================================
function [X,Y] = mean_xy(pi,H,G)

idx = 1;

X = 0;
Y = 0;

for h = 0:H
for g = 0:G

    X = X + pi(idx)*(h/H);
    Y = Y + pi(idx)*(g/G);

    idx = idx + 1;

end
end
end
