clc; clear; close all;
% reset(groot); 

greyColor  = [0.35 0.35 0.35]; 
darkGrey   = [0.25 0.25 0.25];
nodeRed    = [0.85 0.15 0.15];
lightGrey  = [0.88 0.88 0.88]; 

n            = 50;             
params.n     = n;
params.beta  = 1.05;
params.gamma = 0.35;
params.mu    = 0.01;   
params.sigma = 0.03;   
params.N     = 1.0;   
Tmax         = 500;         
tspan        = [0 Tmax];
t_eval       = linspace(0, Tmax, 2501);

options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12, 'NonNegative', 1:2*n);

rng(125); 
p_edge = 0.06; 
connected = false;

while ~connected
    W_mask = rand(n) < p_edge;
    W_mask = triu(W_mask, 1);
    W = (0.1 + 0.9 * rand(n)) .* W_mask;
    W = W + W'; 
    G = graph(W);
    if numel(unique(conncomp(G))) == 1
        connected = true; 
    end
end

L = diag(sum(W, 2)) - W;

[V, D_eig] = eig((L + L') / 2);
d = diag(D_eig); 
d(d < 1e-12) = 0;
lambda2 = d(2);
lambdaN = d(end);
avg_deg = mean(degree(G));

fprintf('Nodes (N)               : %d\n', n);
fprintf('Average Degree <k>      : %.2f\n', avg_deg);
fprintf('Algebraic Connectivity  : %.4f\n', lambda2);
fprintf('Max Eigenvalue          : %.4f\n', lambdaN);

alphas = [1.00, 0.90, 0.70, 0.50, 0.30, 0.10]; 

alphaColors = [
    0.05, 0.20, 0.60;  
    0.00, 0.45, 0.80;  
    0.10, 0.65, 0.50; 
    0.85, 0.60, 0.05;  
    0.90, 0.40, 0.10;   
    0.85, 0.15, 0.15    
];

rng(42); 
S0 = ones(n, 1) * 0.99;
I0 = zeros(n, 1);
I0(1) = 0.30; 
S0(1) = 0.70;
Y0 = [S0; I0];

beta_homo = 1.05 * ones(n, 1);

rng(99); 
beta_hetero = 1.05 + 0.35 * (rand(n, 1) - 0.5); 
beta_hetero = beta_hetero - mean(beta_hetero) + 1.05; 

eta    = params.gamma + params.mu;
R0_hom = 1.05 / eta;
S_star = eta / (1.05 / params.N);
I_star = (params.mu * params.N * (R0_hom - 1)) / 1.05;

results_homo   = cell(length(alphas), 1);
results_hetero = cell(length(alphas), 1);

fprintf('Running Simulations for N = 50 Network (6 Alphas)\n');

for a = 1:length(alphas)
    alpha = alphas(a);
    
    L_alpha = real(V * diag(d.^alpha) * V'); 
    L_alpha = L_alpha - diag(sum(L_alpha, 2));
    params.A = L_alpha; 
    
    params.beta = beta_homo;
    sol_h = ode15s(@(t, y) model_network_si(t, y, params), tspan, Y0, options);
    Y_h = deval(sol_h, t_eval);
    S_h = real(Y_h(1:n, :)); 
    I_h = real(Y_h(n+1:2*n, :));
    
    results_homo{a}.S_m   = mean(S_h, 1); 
    results_homo{a}.I_m   = mean(I_h, 1);
    results_homo{a}.E_t   = sqrt(mean((I_h - mean(I_h, 1)).^2, 1));
    results_homo{a}.S_raw = S_h; 
    results_homo{a}.I_raw = I_h; 
    
    params.beta = beta_hetero;
    sol_e = ode15s(@(t, y) model_network_si(t, y, params), tspan, Y0, options);
    Y_e = deval(sol_e, t_eval);
    S_e = real(Y_e(1:n, :)); 
    I_e = real(Y_e(n+1:2*n, :));
    
    results_hetero{a}.S_m   = mean(S_e, 1); 
    results_hetero{a}.I_m   = mean(I_e, 1);
    results_hetero{a}.E_t   = sqrt(mean((I_e - mean(I_e, 1)).^2, 1));
    results_hetero{a}.S_raw = S_e; 
    results_hetero{a}.I_raw = I_e; 
end

for a = 1:length(alphas)
    fprintf('alpha = %.2f : heterogeneous E(Tmax) = %.6f\n', alphas(a), results_hetero{a}.E_t(end));
end

idx_alpha1 = find(abs(alphas - 1.0) < 1e-4, 1);
if isempty(idx_alpha1), idx_alpha1 = 1; end

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1, 1, 6.5, 3.8]);
t = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'tight');

ax1 = nexttile(t, 1, [2, 1]); hold(ax1, 'on');
LWidths = 0.4 + 1.2 * G.Edges.Weight / max(G.Edges.Weight); 

p_graph = plot(G, 'NodeColor', nodeRed, 'LineWidth', LWidths, ...
               'EdgeCData', G.Edges.Weight, 'EdgeColor', 'flat', ...
               'MarkerSize', 1.8, 'NodeLabel', {}); 
colormap(ax1, turbo);

cb = colorbar(ax1, 'southoutside');
cb.Label.String     = '\bf Edge Weight';
cb.Label.Color      = greyColor;
cb.Color            = greyColor;
cb.FontSize         = 7.0;
cb.Label.FontSize   = 8.0;
cb.TickDirection    = 'in';
cb.FontName         = 'Times New Roman';

drawnow;
cbPos = cb.Position; 
reducedWidth  = cbPos(3) * 0.70;
reducedHeight = cbPos(4) * 0.45;
newLeft       = cbPos(1) + (cbPos(3) - reducedWidth) / 2;
newBottom     = cbPos(2) + 0.018;
cb.Position   = [newLeft, newBottom, reducedWidth, reducedHeight];

axis(ax1, 'off');
text(ax1, 0.90, 0.97, '\bf A', 'Units', 'normalized', ...
     'FontSize', 12.0, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

ax2 = nexttile(t, 2); hold(ax2, 'on');
set(ax2, 'XColor', greyColor, 'YColor', greyColor, 'TickDir', 'in', ...
         'FontSize', 7.5, 'FontName', 'Times New Roman');

for i = 1:n
    plot(results_homo{idx_alpha1}.S_raw(i, :), results_homo{idx_alpha1}.I_raw(i, :), ...
        'Color', lightGrey, 'LineWidth', 0.35, 'HandleVisibility', 'off');
end

hAlpha = gobjects(length(alphas), 1);
for a = 1:length(alphas)
    hAlpha(a) = plot(results_homo{a}.S_m, results_homo{a}.I_m, 'Color', alphaColors(a,:), ...
        'LineWidth', 1.0, 'DisplayName', sprintf('\\alpha = %.2f', alphas(a)));
end

plot(S_star, I_star, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 3.5, 'HandleVisibility', 'off');

title(ax2, '\bf Homogeneous', 'FontSize', 10.0, 'Color', darkGrey, 'FontName', 'Times New Roman');
xlabel(ax2, '\bf Susceptible', 'FontSize', 8.0, 'Color', greyColor, 'FontName', 'Times New Roman');
ylabel(ax2, '\bf Infected', 'FontSize', 8.0, 'Color', greyColor, 'FontName', 'Times New Roman');

xlim(ax2, [0.10, 1.00]); 
ylim(ax2, [0, 0.40]);
yticks(ax2, [0, 0.1, 0.2, 0.3, 0.4]);

grid(ax2, 'off'); box(ax2, 'off');
line(ax2.XLim, [ax2.YLim(2) ax2.YLim(2)], 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');
line([ax2.XLim(2) ax2.XLim(2)], ax2.YLim, 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');

text(ax2, 0.94, 0.93, '\bf B', 'Units', 'normalized', ...
     'FontSize', 12.0, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

ax3 = nexttile(t, 3); hold(ax3, 'on');
set(ax3, 'XColor', greyColor, 'YColor', greyColor, 'TickDir', 'in', ...
         'FontSize', 7.5, 'FontName', 'Times New Roman');

for i = 1:n
    plot(results_hetero{idx_alpha1}.S_raw(i, :), results_hetero{idx_alpha1}.I_raw(i, :), ...
        'Color', lightGrey, 'LineWidth', 0.35, 'HandleVisibility', 'off');
end
for a = 1:length(alphas)
    plot(results_hetero{a}.S_m, results_hetero{a}.I_m, 'Color', alphaColors(a,:), ...
        'LineWidth', 1.0, 'HandleVisibility', 'off');
end

title(ax3, '\bf Heterogeneous', 'FontSize', 10.0, 'Color', darkGrey, 'FontName', 'Times New Roman');
xlabel(ax3, '\bf Susceptible', 'FontSize', 8.0, 'Color', greyColor, 'FontName', 'Times New Roman');

xlim(ax3, [0.10, 1.00]); 
ylim(ax3, [0, 0.40]);
yticks(ax3, []); 

grid(ax3, 'off'); box(ax3, 'off');
line(ax3.XLim, [ax3.YLim(2) ax3.YLim(2)], 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');
line([ax3.XLim(2) ax3.XLim(2)], ax3.YLim, 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');

text(ax3, 0.94, 0.93, '\bf C', 'Units', 'normalized', ...
     'FontSize', 12.0, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

ax4 = nexttile(t, 5); hold(ax4, 'on');
set(ax4, 'XColor', greyColor, 'YColor', greyColor, 'TickDir', 'in', ...
         'FontSize', 7.5, 'FontName', 'Times New Roman');

for a = 1:length(alphas)
    semilogy(t_eval, max(results_homo{a}.E_t, 1e-12), 'LineWidth', 1.0, ...
             'Color', alphaColors(a,:), 'HandleVisibility', 'off');
end

t_anchor = 95;
idx_anchor = find(t_eval >= t_anchor, 1);

D_disc = (params.mu * R0_hom)^2 - 4 * params.mu * eta * (R0_hom - 1);
slope_theory = (params.mu * R0_hom / 2) + params.sigma * (lambda2^alphas(idx_alpha1)) ...
             - 0.5 * sqrt(max(D_disc, 0));

t_tail = t_eval(idx_anchor:end) - t_anchor;
env_const = max(results_homo{idx_alpha1}.E_t(idx_anchor:end) .* exp(slope_theory * t_tail));
env = env_const * exp(-slope_theory * t_tail);
fprintf('Predicted decay rate (alpha = 1): %.5f\n', slope_theory);
hEnv = semilogy(t_eval(idx_anchor:end), env, '--', 'Color', [0.2 0.2 0.2], ...
         'LineWidth', 0.8, 'DisplayName', 'Predicted Decay Rate');

set(ax4, 'YScale', 'log'); 
ylim(ax4, [1e-8, 1]); xlim(ax4, [0, Tmax]);
xticks(ax4, [0 150 300 450]);
xlabel(ax4, '\bf Time (Days)', 'FontSize', 8.0, 'Color', greyColor, 'FontName', 'Times New Roman');
ylabel(ax4, '\bf E(t)', 'FontSize', 8.0, 'Color', greyColor, 'FontName', 'Times New Roman');
grid(ax4, 'off'); box(ax4, 'off');
line(ax4.XLim, [ax4.YLim(2) ax4.YLim(2)], 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');
line([ax4.XLim(2) ax4.XLim(2)], ax4.YLim, 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');

text(ax4, 0.94, 0.93, '\bf D', 'Units', 'normalized', ...
     'FontSize', 12.0, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

ax5 = nexttile(t, 6); hold(ax5, 'on');
set(ax5, 'XColor', greyColor, 'YColor', greyColor, 'TickDir', 'in', ...
         'FontSize', 7.5, 'FontName', 'Times New Roman');

for a = 1:length(alphas)
    semilogy(t_eval, max(results_hetero{a}.E_t, 1e-12), 'LineWidth', 1.0, ...
             'Color', alphaColors(a,:), 'HandleVisibility', 'off');
end

set(ax5, 'YScale', 'log'); 
ylim(ax5, [1e-4, 1]); xlim(ax5, [0, Tmax]);
xticks(ax5, [0 150 300 450]);
yticks(ax5, []); 
xlabel(ax5, '\bf Time (Days)', 'FontSize', 8.0, 'Color', greyColor, 'FontName', 'Times New Roman');

grid(ax5, 'off'); box(ax5, 'off');
line(ax5.XLim, [ax5.YLim(2) ax5.YLim(2)], 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');
line([ax5.XLim(2) ax5.XLim(2)], ax5.YLim, 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');

text(ax5, 0.94, 0.93, '\bf E', 'Units', 'normalized', ...
     'FontSize', 12.0, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

lg = legend(ax2, [hAlpha; hEnv]);
set(lg, 'Orientation', 'horizontal', ...
        'NumColumns', length(alphas) + 1, ... 
        'Box', 'on', ...
        'FontSize', 9.0, ...
        'TextColor', greyColor, 'FontName', 'Times New Roman');

lg.Layout.Tile = 'north';
lg.ItemTokenSize = [10, 9];

set(fig, 'Renderer', 'painters');
exportgraphics(fig, 'Asymptotic_Study.pdf', 'ContentType', 'vector');
fprintf('Done! Successfully saved to "Asymptotic_Study.pdf".\n');

function dydt = model_network_si(~, y, params)
    n = params.n;
    S = y(1:n);
    I = y(n+1:2*n);
    
    beta = params.beta(:);
    infec = (beta ./ params.N) .* S .* I;
    
    dSdt = params.mu * params.N - params.sigma * (params.A * S) - infec - params.mu * S;
    dIdt = infec - (params.gamma + params.mu) * I - params.sigma * (params.A * I);
    
    dydt = [dSdt; dIdt];
end