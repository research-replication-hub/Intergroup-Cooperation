clear; clc; close all;

%% =========================================================
% Fig. 5(a): stationary distribution heatmap at rho = 1
% Fig. 5(b): difference heatmap theta_{1,delta}(h,g)-theta_{0,delta}(h,g)
%% =========================================================

%% ===== Parameters =====
H = 10;
G = 10;

rho0 = 0.0;
rho1 = 1.0;
delta = 0.01;
v = 0.001;
k = 0.1;

%% ===== Compute stationary distributions =====
[Pi0, X0, Y0, res0] = stationary_distribution_matrix(H, G, rho0, delta, v, k);
[Pi1, X1, Y1, res1] = stationary_distribution_matrix(H, G, rho1, delta, v, k);

PiDiff = Pi1 - Pi0;
diff_lim = max(abs(PiDiff(:)));
if diff_lim == 0
    diff_lim = 1;
end

fprintf('rho = %.1f: residual %.3e, X*=%.6f, Y*=%.6f, max prob=%.6f\n', ...
    rho0, res0, X0, Y0, max(Pi0(:)));
fprintf('rho = %.1f: residual %.3e, X*=%.6f, Y*=%.6f, max prob=%.6f\n', ...
    rho1, res1, X1, Y1, max(Pi1(:)));
fprintf('Difference theta_1 - theta_0: min %.6e, max %.6e, total %.3e\n', ...
    min(PiDiff(:)), max(PiDiff(:)), sum(PiDiff(:)));

%% =========================================================
% Fig. 6(a) and Fig. 6(b): identical physical layout
%% =========================================================

% All dimensions are in inches.
pageW = 7.2;
pageH = 6.0;
axPos = [0.85 0.85 4.40 4.40];
cbPos = [5.45 0.85 0.22 4.40];

plotData = {Pi1, PiDiff};
mapList = {parula(256), blue_white_red(256)};
climList = {[0 max(Pi1(:))], [-diff_lim diff_lim]};
cbLabels = {'Stationary probability', 'Probability difference'};
cbFormats = {'%.2f', '%.3f'};
fileNames = {'Fig6a_stationary_distribution_rho1', ...
             'Fig6b_stationary_distribution_difference'};

figs = gobjects(1,2);
axs = gobjects(1,2);
cbs = gobjects(1,2);

for j = 1:2
    %% ===== Independent figure with fixed page size =====
    fig = figure('Color','w', ...
        'Units','inches', ...
        'Position',[1+0.4*(j-1), 1, pageW, pageH], ...
        'WindowStyle','normal', ...
        'Renderer','painters', ...
        'Resize','off');

    ax = axes('Parent',fig, ...
        'Units','inches', ...
        'Position',axPos, ...
        'PositionConstraint','innerposition');

    %% ===== Heatmap =====
    imagesc(ax,0:H,0:G,plotData{j});
    set(ax,'YDir','normal');
    axis(ax,'square');
    box(ax,'on');
    colormap(ax,mapList{j});
    caxis(ax,climList{j});
    xlim(ax,[-0.5 H+0.5]);
    ylim(ax,[-0.5 G+0.5]);
    grid(ax,'off');

    % Keep the zero-difference contour in panel (b).
    if j == 2
        hold(ax,'on');
        contour(ax,0:H,0:G,PiDiff,[0 0], ...
            'Color',[0.15 0.15 0.15], ...
            'LineWidth',0.9);
        hold(ax,'off');
    end

    %% ===== Identical axis formatting =====
    set(ax,'FontName','Times New Roman', ...
        'FontSize',18, ...
        'LineWidth',1.1, ...
        'TickDir','out');
    xlabel(ax,'Population $A$ cooperators, $h$', ...
        'Interpreter','latex','FontSize',18);
    ylabel(ax,'Population $B$ cooperators, $g$', ...
        'Interpreter','latex','FontSize',18);
    xticks(ax,0:2:H);
    yticks(ax,0:2:G);
    ax.Toolbar.Visible = 'off';
    disableDefaultInteractivity(ax);

    %% ===== Identical colorbar dimensions =====
    cb = colorbar(ax);
    cb.FontName = 'Times New Roman';
    cb.FontSize = 18;
    cb.Label.String = cbLabels{j};
    cb.Label.FontSize = 18;
    cb.Label.FontName = 'Times New Roman';
    cb.Ruler.TickLabelFormat = cbFormats{j};

    % After colorbar creation, explicitly restore both positions.
    drawnow;
    cb.Units = 'inches';
    cb.Position = cbPos;
    ax.Units = 'inches';
    ax.PositionConstraint = 'innerposition';
    ax.Position = axPos;
    drawnow;

    %% ===== Fixed PDF page (no automatic cropping) =====
    set(fig,'PaperUnits','inches', ...
        'PaperSize',[pageW pageH], ...
        'PaperPositionMode','manual', ...
        'PaperPosition',[0 0 pageW pageH], ...
        'InvertHardcopy','off');

    figs(j) = fig;
    axs(j) = ax;
    cbs(j) = cb;
end

%% ===== Check geometry and export both PDFs =====
for j = 1:2
    drawnow;
    assert(max(abs(axs(j).Position-axPos)) < 1e-6, ...
        'Heatmap axes position changed.');
    assert(max(abs(cbs(j).Position-cbPos)) < 1e-6, ...
        'Colorbar position changed.');
    print(figs(j),[fileNames{j} '.pdf'], ...
        '-dpdf','-painters','-r600');
end

%% =========================================================
% Local function: stationary distribution matrix
%% =========================================================

function [PiMat, X_mean, Y_mean, residual] = stationary_distribution_matrix(H, G, rho, delta, v, k)

    P = build_P(H, G, rho, delta, v, k);
    check_transition_matrix(P);

    pi = stationary(P);
    residual = norm(pi*P - pi, 1);

    [PiMat, X_mean, Y_mean] = distribution_matrix(pi, H, G);
end


%% =========================================================
% Local function: build transition matrix
%% =========================================================

function P = build_P(H, G, rho, delta, v, k)

    S = (H+1)*(G+1);
    P = zeros(S,S);

    idx = @(h,g) h*(G+1) + g + 1;

    %% ===== Payoff matrices: Case 3 =====
    % Intra-population snowdrift game: A = B = [3 1; 4 0]
    a11 = 3; a12 = 1; a21 = 4; a22 = 0;
    b11 = 3; b12 = 1; b21 = 4; b22 = 0;

    % Inter-population prisoner's dilemma: strong payoff C = [3 0; 5 1]
    c11 = 3; c12 = 0; c21 = 5; c22 = 1;

    % Weak payoff D = [3k 0; 5k k] in the notation used here.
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
% Local function: check transition matrix
%% =========================================================

function check_transition_matrix(P)

    row_err = max(abs(sum(P,2) - 1));
    if row_err > 1e-10
        error('Some rows of P do not sum to 1. Maximum error = %.3e', row_err);
    end

    if min(P(:)) < -1e-12
        error('P has negative entries.');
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
% Local function: reshape distribution and mean cooperation
%% =========================================================

function [PiMat, X_mean, Y_mean] = distribution_matrix(pi, H, G)

    idx = @(h,g) h*(G+1) + g + 1;

    PiMat = zeros(G+1, H+1);
    X_mean = 0;
    Y_mean = 0;

    for h = 0:H
        for g = 0:G
            p_hg = pi(idx(h,g));
            PiMat(g+1, h+1) = p_hg;
            X_mean = X_mean + p_hg * h/H;
            Y_mean = Y_mean + p_hg * g/G;
        end
    end
end


%% =========================================================
% Local function: blue-white-red diverging colormap
%% =========================================================

function cmap = blue_white_red(n)

    if nargin < 1
        n = 256;
    end

    n1 = floor(n/2);
    n2 = n - n1;

    blue = [0.2300 0.2990 0.7540];
    white = [1.0000 1.0000 1.0000];
    red = [0.7060 0.0160 0.1500];

    lower = [linspace(blue(1), white(1), n1)', ...
             linspace(blue(2), white(2), n1)', ...
             linspace(blue(3), white(3), n1)'];
    upper = [linspace(white(1), red(1), n2)', ...
             linspace(white(2), red(2), n2)', ...
             linspace(white(3), red(3), n2)'];

    cmap = [lower; upper];
end
