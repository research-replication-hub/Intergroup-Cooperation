clear; clc; close all;

%% =========================================================
% Dynamic convergence of expected cooperation abundance
% mu_{t+1} = mu_t P
%% =========================================================

%% ===== Parameters =====
H = 10;
G = 10;

rho = 1.0;        % coupling strength
delta = 0.01;     % selection intensity
v = 0.001;        % mutation probability
k = 0.1;          % competition ability parameter

Tmax = 120000;      % number of time steps

%% ===== Build transition matrix =====
P = build_P(H, G, rho, delta, v, k);

S = (H+1)*(G+1);
idx = @(h,g) h*(G+1) + g + 1;

%% ===== Check transition matrix =====
row_err = max(abs(sum(P,2)-1));
fprintf('Maximum row-sum error = %.3e\n', row_err);

if row_err > 1e-10
    error('Some rows of P do not sum to 1.');
end

if min(P(:)) < -1e-12
    error('P has negative entries.');
end

%% ===== Stationary distribution =====
pi_stat = stationary(P);

stat_err = norm(pi_stat*P - pi_stat, 1);
fprintf('Stationary residual = %.3e\n', stat_err);

%% ===== Stationary cooperation abundance =====
[X_star, Y_star] = cooperation_abundance(pi_stat, H, G);

fprintf('Stationary abundance of cooperation in strong population = %.6f\n', X_star);
fprintf('Stationary abundance of cooperation in weak population   = %.6f\n', Y_star);

%% ===== Initial states =====
init_states = [
    0,   0;      % both all defect
    H,   G;      % both all cooperate
    H/2, G/2;    % both half cooperate
    H,   0;      % strong all cooperate, weak all defect
    0,   G       % strong all defect, weak all cooperate
];

init_labels = {
    'Initial state (0,0)'
    'Initial state (H,G)'
    'Initial state (H/2,G/2)'
    'Initial state (H,0)'
    'Initial state (0,G)'
};

nInit = size(init_states,1);

%% ===== Iterate state distributions =====
X_t = zeros(Tmax+1, nInit);
Y_t = zeros(Tmax+1, nInit);

for m = 1:nInit

    h0 = init_states(m,1);
    g0 = init_states(m,2);

    mu = zeros(1,S);
    mu(idx(h0,g0)) = 1;

    for t = 1:Tmax+1

        [X_t(t,m), Y_t(t,m)] = cooperation_abundance(mu, H, G);

        mu = mu * P;
    end
end

time = 0:Tmax;

%% ===== Plot settings =====
% Keep all five initial states in the computation, but only plot three
% representative curves to avoid overlapping lines in the main figures.
plot_idx = [1 3 2];  % (0,0), (H/2,G/2), (H,G)
plot_labels = init_labels(plot_idx);
plot_colors = [
    0.1216 0.4667 0.7059;
    0.1725 0.6275 0.1725;
    0.8392 0.1529 0.1569
];

final_err_X = abs(X_t(end,:) - X_star);
final_err_Y = abs(Y_t(end,:) - Y_star);
fprintf('\nFinal convergence errors after %d steps:\n', Tmax);
for m = 1:nInit
    fprintf('  %-24s  alpha %.3e, beta %.3e\n', ...
        init_labels{m}, final_err_X(m), final_err_Y(m));
end

%% ===== Figure style =====
fontName = 'Times New Roman';  % 普通文字和坐标轴刻度字体
fontSizeLabel  = 18;           % 横纵坐标标题字号
fontSizeTick   = 18;           % 坐标轴刻度数字字号
fontSizeLegend = 16;           % 图例字号

%% =========================================================
% Fig. S2: X(t) and Y(t) in one figure
% Solid lines: strong population
% Dashed lines: weak population
%% =========================================================

fig3 = figure('Color','w','Position',[350 120 900 620]);
set(fig3, 'Renderer', 'painters');

hold on; box on;
ax3 = gca;
ax3.Toolbar.Visible = 'off';

legend_entries = cell(2*length(plot_idx)+2, 1);

for j = 1:length(plot_idx)
    m = plot_idx(j);
    plot(time, X_t(:,m), '-', ...
        'LineWidth', 2.2, ...
        'Color', plot_colors(j,:));

    plot(time, Y_t(:,m), '--', ...
        'LineWidth', 2.2, ...
        'Color', plot_colors(j,:));

    state_label = strrep(plot_labels{j}, 'Initial state ', '');
    legend_entries{2*j-1} = ['$X(t)$, Initial state $' state_label '$'];
    legend_entries{2*j}   = ['$Y(t)$, Initial state $' state_label '$'];
end

plot(time, X_star*ones(size(time)), 'k-', ...
    'LineWidth', 2.2);

plot(time, Y_star*ones(size(time)), 'k--', ...
    'LineWidth', 2.2);

xlabel('Time step $t$', ...
    'Interpreter','latex', ...
    'FontSize', fontSizeLabel);

ylabel('Mean cooperation level', ...
    'Interpreter','none', ...
    'FontName',fontName, ...
    'FontSize',fontSizeLabel);

legend_entries{end-1} = '$\langle x_{\alpha_1}\rangle_{\rho,\delta}$';
legend_entries{end}   = '$\langle y_{\beta_1}\rangle_{\rho,\delta}$';
lgd = legend(legend_entries, ...
    'Interpreter','latex', ...
    'Location','northeast', ...
    'FontSize',fontSizeLegend, ...
    'Box','off');

%% ===== Adjust legend position =====
drawnow;
lgd.Units = 'normalized';

pos = lgd.Position;
pos(1) = pos(1) - 0.04;   % 向左移动
%pos(2) = pos(2) -   % 向下移动
lgd.Position = pos;

set(gca, ...
    'FontName',fontName, ...
    'FontSize',fontSizeTick, ...
    'LineWidth', 1.8, ...
    'TickDir','in');

xlim([0 Tmax]);
xticks(0:20000:Tmax);
ax3.XAxis.Exponent = 4;
ylim([0 1]);
yticks(0:0.1:1);

grid off;

exportgraphics(fig3, 'Fig_dynamic_convergence_XY_representative.png', ...
    'Resolution', 600);

exportgraphics(fig3, 'Fig_dynamic_convergence_XY_representative.pdf', ...
    'ContentType', 'vector');

savefig(fig3, 'Fig_dynamic_convergence_XY_representative.fig');


%% =========================================================
% Local function: build transition matrix
%% =========================================================

function P = build_P(H, G, rho, delta, v, k)

    S = (H+1)*(G+1);
    P = zeros(S,S);

    idx = @(h,g) h*(G+1) + g + 1;

    %% ===== Payoff matrices: Case 3 =====
    % Intra-population: prisoner's dilemma
    % A = B = [3 1; 4 0]
    a11 = 3; a12 = 1; a21 = 4; a22 = 0;
    b11 = 3; b12 = 1; b21 = 4; b22 = 0;

    % Inter-population: snowdrift game
    % Strong population payoff matrix C = [3 0; 5 1]
    c11 = 3; c12 = 0; c21 = 5; c22 = 1;

    % Weak population payoff matrix D, scaled by k
    % D = [3k 0; 5k k] under the notation used here
    d11 = 3*k;
    d21 = 0;
    d12 = 5*k;
    d22 = k;

    for h = 0:H
        for g = 0:G

            i = idx(h,g);

            h1 = h;
            h2 = H - h;
            g1 = g;
            g2 = G - g;

            %% ===== Payoff =====
            pa1 = (h1*a11 + h2*a12 + rho*(g1*c11 + g2*c12) - a11) ...
                  /(H + rho*G - 1);

            pa2 = (h1*a21 + h2*a22 + rho*(g1*c21 + g2*c22) - a22) ...
                  /(H + rho*G - 1);

            pb1 = (g1*b11 + g2*b12 + rho*(h1*d11 + h2*d21) - b11) ...
                  /(rho*H + G - 1);

            pb2 = (g1*b21 + g2*b22 + rho*(h1*d12 + h2*d22) - b22) ...
                  /(rho*H + G - 1);

            %% ===== Fitness =====
            f_a1 = exp(delta*pa1);
            f_a2 = exp(delta*pa2);
            f_b1 = exp(delta*pb1);
            f_b2 = exp(delta*pb2);

            F_a = f_a1*h1 + f_a2*h2;
            F_b = f_b1*g1 + f_b2*g2;

            %% ===== Strong population transitions =====
            if h < H
                P(i,idx(h+1,g)) = ...
                    (h2/(H+G)) * ((1-v)*(f_a1*h1/F_a) + v/2);
            end

            if h > 0
                P(i,idx(h-1,g)) = ...
                    (h1/(H+G)) * ((1-v)*(f_a2*h2/F_a) + v/2);
            end

            %% ===== Weak population transitions =====
            if g < G
                P(i,idx(h,g+1)) = ...
                    (g2/(H+G)) * ((1-v)*(f_b1*g1/F_b) + v/2);
            end

            if g > 0
                P(i,idx(h,g-1)) = ...
                    (g1/(H+G)) * ((1-v)*(f_b2*g2/F_b) + v/2);
            end

            %% ===== Self-loop =====
            P(i,i) = 1 - sum(P(i,:));

            if P(i,i) < -1e-12
                error('Row probability exceeds 1 at h=%d, g=%d', h, g);
            end

            if P(i,i) < 0
                P(i,i) = 0;
            end
        end
    end
end


%% =========================================================
% Local function: stationary distribution
%% =========================================================

function pi = stationary(P)

    S = size(P,1);

    A = P' - eye(S);
    b = zeros(S,1);

    A(end,:) = ones(1,S);
    b(end) = 1;

    pi_col = A \ b;
    pi = pi_col';

    pi(pi < 0 & pi > -1e-12) = 0;

    if min(pi) < -1e-10
        warning('Stationary distribution has negative components.');
    end

    pi = pi / sum(pi);
end


%% =========================================================
% Local function: average cooperation abundance
%% =========================================================

function [X_mean, Y_mean] = cooperation_abundance(mu, H, G)

    idx = @(h,g) h*(G+1) + g + 1;

    X_mean = 0;
    Y_mean = 0;

    for h = 0:H
        for g = 0:G
            s = idx(h,g);
            X_mean = X_mean + mu(s) * h/H;
            Y_mean = Y_mean + mu(s) * g/G;
        end
    end
end
