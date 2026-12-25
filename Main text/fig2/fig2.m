clear; clc; close all;

%% =========================================================
% Figure 2: Case 1 (PD/PD), normalized versus additive payoffs
% Direct stationary computation using the full transition matrix
%% =========================================================

%% ===== Parameters =====
H = 10;
G = 10;
v = 0.001;
k = 0.1;
delta = 0.01;
rho = linspace(0, 1, 81);

%% ===== Payoff matrices =====
M_PD = [3 0; 5 1];
A = M_PD;
B = M_PD;
C = M_PD;       % Cross-group payoffs received by A
D = k*M_PD.';   % Cross-group payoffs received by B
% C(i,j) and D(i,j): row = A strategy, column = B strategy

%% ===== Storage =====
X_norm = zeros(size(rho));
Y_norm = zeros(size(rho));
X_add  = zeros(size(rho));
Y_add  = zeros(size(rho));
res_norm = zeros(size(rho));
res_add  = zeros(size(rho));

%% ===== Direct stationary computation =====
for ii = 1:numel(rho)
    r = rho(ii);

    % Normalized payoffs
    [X_norm(ii), Y_norm(ii), res_norm(ii)] = ...
        stationary_cooperation(H,G,v,delta,r,A,B,C,D,false);

    % Additive payoffs
    [X_add(ii), Y_add(ii), res_add(ii)] = ...
        stationary_cooperation(H,G,v,delta,r,A,B,C,D,true);
end

%% ===== Numerical results and checks =====
fprintf('\nCase 1 (PD/PD): stationary cooperation\n');

fprintf('%-22s %12s %12s %12s\n', ...
    'Payoff rule / group','rho=0','rho=1','Change');

fprintf('%-22s %12.6f %12.6f %+12.6f\n', ...
    'Normalized A', X_norm(1), X_norm(end), ...
    X_norm(end)-X_norm(1));

fprintf('%-22s %12.6f %12.6f %+12.6f\n', ...
    'Normalized B', Y_norm(1), Y_norm(end), ...
    Y_norm(end)-Y_norm(1));

fprintf('%-22s %12.6f %12.6f %+12.6f\n', ...
    'Additive A', X_add(1), X_add(end), ...
    X_add(end)-X_add(1));

fprintf('%-22s %12.6f %12.6f %+12.6f\n', ...
    'Additive B', Y_add(1), Y_add(end), ...
    Y_add(end)-Y_add(1));

fprintf('Maximum stationary residual (L1): %.3e\n', ...
    max([res_norm,res_add]));

assert(max(abs([X_norm(1)-X_add(1), ...
    Y_norm(1)-Y_add(1)])) < 1e-10, ...
    'Payoff rules must coincide at rho=0.');

fprintf('Normalized A/B increasing on grid: %d / %d\n', ...
    all(diff(X_norm)>0), all(diff(Y_norm)>0));

fprintf('Additive A/B decreasing on grid: %d / %d\n', ...
    all(diff(X_add)<0), all(diff(Y_add)<0));


%% ===== Figure style =====
fontName = 'Times New Roman';  % 普通文字和坐标轴刻度字体

fontSizeTitle  = 18;           % 子图标题字号
fontSizeLabel  = 18;           % 横纵坐标标题字号
fontSizeTick   = 18;           % 坐标轴刻度数字字号
fontSizeLegend = 16;           % 图例字号

lineWidthCurve = 2.0;          % 数据曲线宽度

% Original curve colors
colorNorm = [0.1216 0.4667 0.7059];
colorAdd  = [1.0000 0.4980 0.0549];

legend_text = {
    'Normalized payoffs'
    'Additive payoffs'
};


%% =========================================================
% Figure 2(a): Population A
%% =========================================================

figA = figure('Color','w','Position',[200 200 620 480]);

ax = axes('Parent',figA);

hold(ax,'on');
box(ax,'on');


%% ===== Plot curves =====

p1 = plot(ax,rho,X_norm,'-', ...
    'LineWidth',lineWidthCurve, ...
    'Color',colorNorm);

p2 = plot(ax,rho,X_add,'--', ...
    'LineWidth',lineWidthCurve, ...
    'Color',colorAdd);


%% ===== Axis labels and title =====

xlabel(ax,'$\rho$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);

ylabel(ax,'Stationary cooperation', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',fontSizeLabel);

title(ax,'Population A', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',fontSizeTitle, ...
    'FontWeight','normal');


%% ===== Legend =====

legend(ax,[p1 p2],legend_text, ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'Location','southwest', ...
    'FontSize',fontSizeLegend, ...
    'TextColor','k', ...
    'Box','on');


%% ===== Axis settings =====

set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSizeTick, ...
    'TickDir','in', ...
    'Box','on');

xlim(ax,[0 1]);
ylim(ax,[0.40 0.50]);

xticks(ax,0:0.2:1);
yticks(ax,0.40:0.02:0.50);

xtickformat(ax,'%.1f');
ytickformat(ax,'%.2f');

grid(ax,'off');

if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end


%% ===== Save figure =====

exportgraphics(figA,'Fig_2a_Population_A.pdf', ...
    'ContentType','vector');

exportgraphics(figA,'Fig_2a_Population_A.png', ...
    'Resolution',600);

savefig(figA,'Fig_2a_Population_A.fig');


%% =========================================================
% Figure 2(b): Population B
%% =========================================================

figB = figure('Color','w','Position',[850 200 620 480]);

ax = axes('Parent',figB);

hold(ax,'on');
box(ax,'on');


%% ===== Plot curves =====

p1 = plot(ax,rho,Y_norm,'-', ...
    'LineWidth',lineWidthCurve, ...
    'Color',colorNorm);

p2 = plot(ax,rho,Y_add,'--', ...
    'LineWidth',lineWidthCurve, ...
    'Color',colorAdd);


%% ===== Axis labels and title =====

xlabel(ax,'$\rho$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLabel);

ylabel(ax,'Stationary cooperation', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',fontSizeLabel);

title(ax,'Population B', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',fontSizeTitle, ...
    'FontWeight','normal');


%% ===== Legend =====

legend(ax,[p1 p2],legend_text, ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'Location','southwest', ...
    'FontSize',fontSizeLegend, ...
    'TextColor','k', ...
    'Box','on');


%% ===== Axis settings =====

set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSizeTick, ...
    'TickDir','in', ...
    'Box','on');

xlim(ax,[0 1]);
ylim(ax,[0.40 0.50]);

xticks(ax,0:0.2:1);
yticks(ax,0.40:0.02:0.50);

xtickformat(ax,'%.1f');
ytickformat(ax,'%.2f');

grid(ax,'off');

if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar)
    ax.Toolbar.Visible = 'off';
end


%% ===== Save figure =====

exportgraphics(figB,'Fig_2b_Population_B.pdf', ...
    'ContentType','vector');

exportgraphics(figB,'Fig_2b_Population_B.png', ...
    'Resolution',600);

savefig(figB,'Fig_2b_Population_B.fig');


%% ===== Save numerical data =====

fileName = 'Fig_2_PD_PD';

save([fileName '.mat'], ...
    'H','G','v','k','delta','rho', ...
    'A','B','C','D', ...
    'X_norm','Y_norm','X_add','Y_add', ...
    'res_norm','res_add');


%% =========================================================
% Local function: stationary cooperation
%% =========================================================

function [X,Y,residual] = stationary_cooperation( ...
    H,G,v,delta,rho,A,B,C,D,isAdditive)

    % Payoff aggregation denominators
    if isAdditive
        DA = H-1;
        DB = G-1;
    else
        DA = H-1+rho*G;
        DB = G-1+rho*H;
    end

    % State index: i(h,g) = h*(G+1)+g+1
    N = (H+1)*(G+1);

    idx = @(h,g) h*(G+1)+g+1;

    P = spalloc(N,N,5*N);

    xVec = zeros(N,1);
    yVec = zeros(N,1);

    for h = 0:H

        for g = 0:G

            i = idx(h,g);

            x = h/H;
            y = g/G;

            xVec(i) = x;
            yVec(i) = y;

            % Payoffs: exclude self-interaction within each group

            pi_a1 = ((h-1)*A(1,1)+(H-h)*A(1,2) ...
                +rho*(g*C(1,1)+(G-g)*C(1,2)))/DA;

            pi_a2 = (h*A(2,1)+(H-h-1)*A(2,2) ...
                +rho*(g*C(2,1)+(G-g)*C(2,2)))/DA;

            pi_b1 = ((g-1)*B(1,1)+(G-g)*B(1,2) ...
                +rho*(h*D(1,1)+(H-h)*D(2,1)))/DB;

            pi_b2 = (g*B(2,1)+(G-g-1)*B(2,2) ...
                +rho*(h*D(1,2)+(H-h)*D(2,2)))/DB;

            % Exponential fitness (common scaling avoids overflow)

            fa = exp(delta*([pi_a1,pi_a2]-max(pi_a1,pi_a2)));

            fb = exp(delta*([pi_b1,pi_b2]-max(pi_b1,pi_b2)));

            % Conditional probabilities of adopting cooperation

            qA = (1-v)*x*fa(1)/(x*fa(1)+(1-x)*fa(2))+v/2;

            qB = (1-v)*y*fb(1)/(y*fb(1)+(1-y)*fb(2))+v/2;

            % One-step transition probabilities

            pAplus  = H/(H+G)*(1-x)*qA;
            pAminus = H/(H+G)*x*(1-qA);

            pBplus  = G/(H+G)*(1-y)*qB;
            pBminus = G/(H+G)*y*(1-qB);

            if h < H
                P(i,idx(h+1,g)) = pAplus;
            end

            if h > 0
                P(i,idx(h-1,g)) = pAminus;
            end

            if g < G
                P(i,idx(h,g+1)) = pBplus;
            end

            if g > 0
                P(i,idx(h,g-1)) = pBminus;
            end

            % Self-transition probability

            P(i,i) = 1-(pAplus+pAminus+pBplus+pBminus);

        end

    end

    % Check that P is a stochastic matrix

    assert(max(abs(full(sum(P,2))-1)) < 1e-12, ...
        'Transition matrix rows do not sum to one.');

    assert(all(nonzeros(P)>=-1e-12), ...
        'Negative transition probability detected.');

    % Solve P.'*z=z, subject to sum(z)=1

    K = P.'-speye(N);

    K(end,:) = ones(1,N);

    rhs = zeros(N,1);

    rhs(end) = 1;

    z = K\rhs;

    % Check the stationary distribution without clipping

    residual = norm(P.'*z-z,1);

    assert(abs(sum(z)-1)<1e-10 && min(z)>=-1e-12 ...
        && residual<1e-10,'Invalid stationary distribution.');

    % Stationary expected fractions of cooperators

    X = xVec.'*z;

    Y = yVec.'*z;

end