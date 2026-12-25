

clear; clc; close all;

%% =========================================================
% Fig. S3(b)
% Population-size dependence of cooperation in Case 3
%
% Case 3:
%   Within-group game  = Snowdrift
%   Between-group game = Prisoner's Dilemma
%
% We vary equal population sizes:
%
%   H = G = 10, 20, 30, 50
%
% and compute the stationary cooperation level of
% population B as a function of rho.
%
% Fixed parameters:
%   k     = 0.1
%   v     = 0.001
%   delta = 0.01
%
% First-order response indicator:
%
%   Q_beta = 6 - 3*k*(G-1)
%
% For fixed k, the size threshold is
%
%   G* = 1 + 2/k.
%% =========================================================


%% ===================== Parameters =========================

N_list = [10 20 30 50];

k = 0.1;
v = 0.001;
delta = 0.01;

% 41-point coupling grid
rho_list = linspace(0,1,41);

nN = length(N_list);
nr = length(rho_list);


%% ===================== Storage ============================

Y = zeros(nr,nN);


%% ================= Theoretical threshold ==================

G_star = 1 + 2/k;

fprintf('\n=========================================\n');
fprintf('Population-size threshold\n');
fprintf('G* = 1 + 2/k = %.4f\n',G_star);
fprintf('=========================================\n\n');

for iN = 1:nN

    G = N_list(iN);

    Q_beta = 6 - 3*k*(G-1);

    fprintf('G = %2d,   Q_beta = %+8.4f', ...
        G,Q_beta);

    if Q_beta > 0
        fprintf('   --> positive response\n');
    elseif Q_beta < 0
        fprintf('   --> negative response\n');
    else
        fprintf('   --> zero first-order response\n');
    end

end

fprintf('\n');


%% ====================== Main loop =========================

for iN = 1:nN

    H = N_list(iN);
    G = N_list(iN);

    fprintf('=========================================\n');
    fprintf('Computing H = G = %d\n',H);
    fprintf('=========================================\n');

    for ir = 1:nr

        rho = rho_list(ir);

        %% Build sparse transition matrix
        P = build_P_sparse(H,G,rho,delta,v,k);

        %% Stationary distribution
        pi = stationary_sparse(P);

        %% Mean cooperation levels
        [~,y] = mean_xy(pi,H,G);

        Y(ir,iN) = y;

        fprintf('H=G=%2d   rho=%.3f   Y=%.8f\n', ...
            H,rho,y);

    end

    fprintf('\n');

end


%% ================= Response diagnostics ===================

fprintf('\nDirect changes from rho=0 to rho=1:\n\n');

for iN = 1:nN

    N = N_list(iN);

    dY = Y(end,iN) - Y(1,iN);

    fprintf('H=G=%2d:  Y(1)-Y(0) = %+ .8e\n', ...
        N,dY);

end


%% ===== Figure style =====
fontName = 'Times New Roman';  % 普通文字和坐标轴刻度字体
fontSizeXLabel = 13;            % 横坐标标题字号（rho）
fontSizeYLabel = 13;            % 纵坐标标题字号
fontSizeTick   = 13;            % 坐标轴刻度数字字号
fontSizeLegend = 11;            % 图例字号（LaTeX）
%% ========================= Plot ============================

figure( ...
    'Color','w', ...
    'Position',[200 150 540 425]);

hold on;

for iN = 1:nN

    plot( ...
        rho_list, ...
        Y(:,iN), ...
        'LineWidth',2.0, ...
        'DisplayName', ...
        sprintf('$H=G=%d$',N_list(iN)));

end


%% Axis labels

xlabel( ...
    '$\rho$', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeXLabel);

ylabel( ...
    'Stationary cooperation in population B', ...
    'Interpreter','latex', ...
    'FontName',fontName, ...
    'FontSize',fontSizeYLabel);


%% Legend

legend( ...
    'show', ...
    'Interpreter','latex', ...
    'FontSize',fontSizeLegend, ...
    'Location','southwest');


%% Axis settings

%set(gca, ...
 %   'FontSize',13, ...
 %   'LineWidth',1.0, ...
 %  'TickDir','in', ...
  %  'TickLength',[0.018 0.018]);

 set(gca, ...
    'FontName',fontName, ...
    'FontSize',fontSizeTick, ...
    'TickLabelInterpreter','latex', ...
    'LineWidth',1.0, ...
    'Box','on', ...
    'TickDir','in', ...
    'TickLength',[0.018 0.018], ...
    'Position',[0.15 0.16 0.80 0.78]);

xlim([0 1]);

xticks(0:0.2:1);

% No grid
grid off;

hold off;


%% ======================== Save =============================

save( ...
    'result_case3_population_size.mat', ...
    'Y', ...
    'rho_list', ...
    'N_list', ...
    'k', ...
    'v', ...
    'delta', ...
    'G_star');

exportgraphics( ...
    gcf, ...
    'Fig_S3b.png', ...
    'Resolution',600);

exportgraphics( ...
    gcf, ...
    'Fig_S3b.pdf', ...
    'ContentType','vector');

savefig( ...
    gcf, ...
    'Fig_S3b.fig');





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


    pa1 = ...
        ( ...
        h1*a11 ...
        + h2*a12 ...
        + rho*(g1*c11 + g2*c12) ...
        - a11 ...
        ) / D_A;


    pa2 = ...
        ( ...
        h1*a21 ...
        + h2*a22 ...
        + rho*(g1*c21 + g2*c22) ...
        - a22 ...
        ) / D_A;


    pb1 = ...
        ( ...
        g1*b11 ...
        + g2*b12 ...
        + rho*(h1*d11 + h2*d21) ...
        - b11 ...
        ) / D_B;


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


    %% =====================================================
    % Population B transitions
    %% =====================================================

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