clear; clc; close all;

%% =========================================================
% Figure S4: Spectral gap in Case 3
%
% Gamma(rho) = 1 - max_{lambda_i ~= 1} |lambda_i(P_{rho,delta})|
%
% Output:
%   Fig_S4.pdf
%   Fig_S4.png
%   Fig_S4.fig
%   result_spectral_gap_case3.mat
%% =========================================================

%% ===== Parameters =====
H = 10;
G = 10;

delta = 0.01;
v = 0.001;

rho_list = linspace(0, 1, 41);

k_list = [0.1, 2/9, 0.5];

k_labels = {
    '$k=0.1$'
    '$k=2/9$'
    '$k=0.5$'
};

nRho = numel(rho_list);
nK = numel(k_list);

spectral_gap = zeros(nRho, nK);
subdominant_modulus = zeros(nRho, nK);
relaxation_time = zeros(nRho, nK);


%% ===== Compute spectral gaps =====

fprintf('===== Spectral gap analysis =====\n');

fprintf('H=%d, G=%d, delta=%.4g, v=%.4g\n\n', ...
    H, G, delta, v);

for ik = 1:nK

    k = k_list(ik);

    for ir = 1:nRho

        rho = rho_list(ir);

        P = build_P(H, G, rho, delta, v, k);

        %% Check transition matrix

        row_err = max(abs(sum(P, 2) - 1));

        if row_err > 1e-10

            error(['Some rows of P do not sum to 1. ' ...
                   'rho=%.4f, k=%.4f'], rho, k);

        end

        %% Compute spectral gap

        [gap, eta] = compute_spectral_gap(P);

        spectral_gap(ir, ik) = gap;

        subdominant_modulus(ir, ik) = eta;

        relaxation_time(ir, ik) = 1 / gap;

    end

    fprintf(['k = %.8f: Gamma(0)=%.6e, ' ...
             'Gamma(1)=%.6e, Delta=%.6e\n'], ...
        k, ...
        spectral_gap(1,ik), ...
        spectral_gap(end,ik), ...
        spectral_gap(end,ik) - spectral_gap(1,ik));

end


%% ===== Figure style =====

fontName = 'Times New Roman';  % 普通文字及刻度字体

fontSizeLabel  = 18;           % 横纵坐标标题字号
fontSizeTick   = 18;           % 坐标轴刻度数字字号
fontSizeLegend = 16;           % 图例字号

lineWidthCurve = 1.8;          % 数据曲线宽度
lineWidthAxes  = 1.2;          % 坐标轴边框宽度
markerSize     = 5.5;          % 数据点标记大小

tickLength = [0.012 0.012];     % 坐标轴刻度长度


%% ===== Plot settings =====

colors = [
    0.1216 0.4667 0.7059;      % k = 0.1, blue
    0.8392 0.1529 0.1569;      % k = 2/9, red
    0.1725 0.6275 0.1725       % k = 0.5, green
];

markers = {'o', 's', '^'};


%% =========================================================
% Plot Figure S4
%% =========================================================

fig = figure( ...
    'Color', 'w', ...
    'Position', [150, 120, 820, 540]);

set(fig, 'Renderer', 'painters');

ax = axes(fig);

hold(ax, 'on');
box(ax, 'on');

ax.Toolbar.Visible = 'off';


%% ===== Plot curves =====

for ik = 1:nK

    plot(ax, ...
        rho_list, ...
        spectral_gap(:,ik), ...
        '-', ...
        'Color', colors(ik,:), ...
        'Marker', markers{ik}, ...
        'MarkerIndices', 1:5:nRho, ...
        'MarkerSize', markerSize, ...
        'MarkerFaceColor', 'w', ...
        'LineWidth', lineWidthCurve, ...
        'DisplayName', k_labels{ik});

end


%% ===== Axis settings =====

set(ax, ...
    'FontName', fontName, ...
    'FontSize', fontSizeTick, ...
    'FontWeight', 'normal', ...
    'TickLabelInterpreter', 'tex', ...
    'LineWidth', lineWidthAxes, ...
    'TickDir', 'in', ...
    'TickLength', tickLength, ...
    'Box', 'on', ...
    'XColor', 'k', ...
    'YColor', 'k');


%% ===== Axis labels =====

xlabel(ax, ...
    '$\rho$', ...
    'Interpreter', 'latex', ...
    'FontSize', fontSizeLabel);

ylabel(ax, ...
    'Spectral gap $\Gamma(\rho)$', ...
    'Interpreter', 'latex', ...
    'FontSize', fontSizeLabel);


%% ===== Legend =====

lgd = legend(ax, ...
    'Interpreter', 'latex', ...
    'Location', 'northeast', ...
    'FontSize', fontSizeLegend, ...
    'Box', 'off', ...
    'TextColor', 'k');


%% ===== Axis limits and ticks =====

xlim(ax, [0, 1]);

xticks(ax, 0:0.2:1);

xtickformat(ax, '%.1f');

% Scientific notation on the y-axis
ax.YAxis.Exponent = -5;


%% ===== Remove background grid =====

grid(ax, 'off');

ax.XGrid = 'off';
ax.YGrid = 'off';

ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';

hold(ax, 'off');

drawnow;


%% ===== Export Figure S4 =====

% Export vector PDF
exportgraphics(fig, ...
    'Fig_S4.pdf', ...
    'ContentType', 'vector');

% Export high-resolution PNG
exportgraphics(fig, ...
    'Fig_S4.png', ...
    'Resolution', 600);

% Save editable MATLAB figure
savefig(fig, 'Fig_S4.fig');


%% ===== Save numerical data =====

save('result_spectral_gap_case3.mat', ...
    'H', ...
    'G', ...
    'delta', ...
    'v', ...
    'rho_list', ...
    'k_list', ...
    'spectral_gap', ...
    'subdominant_modulus', ...
    'relaxation_time');

fprintf('\nSaved files:\n');

fprintf('  Fig_S4.pdf\n');
fprintf('  Fig_S4.png\n');
fprintf('  Fig_S4.fig\n');
fprintf('  result_spectral_gap_case3.mat\n');


%% =========================================================
% Local function: transition matrix
%% =========================================================

function P = build_P(H, G, rho, delta, v, k)

    S = (H+1)*(G+1);

    P = zeros(S, S);

    idx = @(h,g) h*(G+1) + g + 1;


    %% ===== Payoff matrices: Case 3 =====

    % Within-group game: Snowdrift

    a11 = 3;
    a12 = 1;
    a21 = 4;
    a22 = 0;

    b11 = 3;
    b12 = 1;
    b21 = 4;
    b22 = 0;

    % Between-group game: Prisoner's Dilemma

    c11 = 3;
    c12 = 0;
    c21 = 5;
    c22 = 1;

    % Population B's between-group payoffs scaled by k

    d11 = 3*k;
    d21 = 0;
    d12 = 5*k;
    d22 = k;


    %% ===== State loop =====

    for h = 0:H

        for g = 0:G

            i = idx(h,g);

            h1 = h;
            h2 = H - h;

            g1 = g;
            g2 = G - g;


            %% ===== Payoffs =====

            pa1 = ...
                (h1*a11 + h2*a12 ...
                + rho*(g1*c11 + g2*c12) - a11) ...
                / (H + rho*G - 1);

            pa2 = ...
                (h1*a21 + h2*a22 ...
                + rho*(g1*c21 + g2*c22) - a22) ...
                / (H + rho*G - 1);

            pb1 = ...
                (g1*b11 + g2*b12 ...
                + rho*(h1*d11 + h2*d21) - b11) ...
                / (rho*H + G - 1);

            pb2 = ...
                (g1*b21 + g2*b22 ...
                + rho*(h1*d12 + h2*d22) - b22) ...
                / (rho*H + G - 1);


            %% ===== Fitness =====

            f_a1 = exp(delta*pa1);
            f_a2 = exp(delta*pa2);

            f_b1 = exp(delta*pb1);
            f_b2 = exp(delta*pb2);

            F_a = f_a1*h1 + f_a2*h2;

            F_b = f_b1*g1 + f_b2*g2;


            %% ===== Population A transitions =====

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


            %% ===== Population B transitions =====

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


            %% ===== Self-loop =====

            P(i,i) = 1 - sum(P(i,:));

            if P(i,i) < -1e-12

                error( ...
                    'Row probability exceeds 1 at h=%d, g=%d', ...
                    h, g);

            end

            if P(i,i) < 0

                P(i,i) = 0;

            end

        end

    end

end


%% =========================================================
% Local function: spectral gap for a row-stochastic matrix
%% =========================================================

function [gap, eta] = compute_spectral_gap(P)

    lambda = eig(P);

    % Remove the Perron eigenvalue closest to 1.
    % The chain is generally non-reversible, so the
    % subdominant eigenvalue is selected by modulus.

    [~, idx_one] = min(abs(lambda - 1));

    lambda(idx_one) = [];

    eta = max(abs(lambda));

    gap = 1 - eta;

    if gap < 0 && gap > -1e-12

        gap = 0;

    end

    if gap <= 0

        warning('Non-positive spectral gap detected: %.3e', gap);

    end

end