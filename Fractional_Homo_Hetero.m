clc; clear; close all;
% reset(groot); 

set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultTextInterpreter', 'tex'); 
set(0, 'DefaultAxesTickLabelInterpreter', 'tex');
set(0, 'DefaultLegendInterpreter', 'tex');

greyColor  = [0.35 0.35 0.35]; 
darkGrey   = [0.25 0.25 0.25];
bracketCol = [0.45 0.45 0.45]; 
errorColor = [0.85 0.15 0.15];
darkGreen  = [0.00 0.35 0.15];

n = 8;
alphas = [0.30, 0.50, 0.70, 0.90, 0.99, 1.00];
day    = 100;
tspan  = [0 day];
t_eval = linspace(0, day, 1001); 

nodeColors = turbo(n);

params_homo.n     = n;
params_homo.beta  = 1.25;
params_homo.gamma = 0.412;
params_homo.sigma = 1e-7;
params_homo.mu    = 1.5e-6;
params_homo.N     = 1000 * ones(n, 1);

I0_homo = zeros(n, 1);
I0_homo(2) = 0.010;
S0_homo = params_homo.N - I0_homo;
y0_homo = [S0_homo; I0_homo];

P = -[-8  3   0   0  0   5  0  0; 
      3 -17   9   5  0   0  0  0; 
      0   9 -10   1  0   0  0  0; 
      0   5   1 -18  2   3  0  7; 
      0   0   0   2 -2   0  0  0; 
      5   0   0   3  0 -13  1  4; 
      0   0   0   0  0   1 -9  8; 
      0   0   0   7  0   4  8 -19];

[V_h, D_mat_h] = eig(P);
D_vals_h = max(real(D_mat_h), 0);
max_eig_target = max(diag(D_vals_h));

solutions_homo = cell(length(alphas), 1);
fprintf('Running Simulations for Homogeneous Transmission...\n');
for i = 1:length(alphas)
    alpha = alphas(i);
    A_raw = real(V_h * (D_vals_h^alpha) * V_h');
    params_homo.A = A_raw;

    sol = ode15s(@(t, y) model_new(t, y, params_homo), tspan, y0_homo, ...
                 odeset('NonNegative', 1:2*n));
    solutions_homo{i} = deval(sol, t_eval);
end

params_hetero.n     = n;
params_hetero.gamma = 0.412;
params_hetero.sigma = 1e-7;
params_hetero.mu    = 1.5e-6;
params_hetero.N     = 1000 * ones(n, 1); 
params_hetero.b     = params_hetero.mu .* params_hetero.N;
params_hetero.beta  = [1.10; 1.65; 0.95; 1.55; 0.75; 1.40; 0.85; 1.75];

I0_hetero = zeros(n, 1);
I0_hetero(2) = 0.010; 
S0_hetero = params_hetero.N - I0_hetero;
y0_hetero = [S0_hetero; I0_hetero];

L = [ 8  -3   0   0   0  -5   0   0; 
     -3  17  -9  -5   0   0   0   0; 
      0  -9  10  -1   0   0   0   0; 
      0  -5  -1  18  -2  -3   0  -7; 
      0   0   0  -2   2   0   0   0; 
     -5   0   0  -3   0  13  -1  -4; 
      0   0   0   0   0  -1   9  -8; 
      0   0   0  -7   0  -4  -8  19];

[V_e, D_mat_e] = eig(L);
D_vals_e = max(real(diag(D_mat_e)), 0);

solutions_hetero = cell(length(alphas), 1);
options = odeset('NonNegative', 1:2*n, 'RelTol', 1e-6, 'AbsTol', 1e-8);

fprintf('Running Simulations for Heterogeneous Transmission...\n');
for i = 1:length(alphas)
    alpha = alphas(i);
    params_hetero.A = real(V_e * diag(D_vals_e.^alpha) * V_e');
    sol = ode15s(@(t, y) model_new_hetero(t, y, params_hetero), tspan, y0_hetero, options);
    solutions_hetero{i} = deval(sol, t_eval);
end

fig1 = figure('Color', 'w', 'Units', 'inches', 'Position', [1, 1, 6.2, 7.8]);

t = tiledlayout(fig1, 4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
t.OuterPosition = [0.0, 0.0, 0.99, 1.0];

hNode = gobjects(n, 1);
ax_homo   = gobjects(6, 1);
ax_hetero = gobjects(6, 1);

for i = 1:length(alphas)
    ax = nexttile(t); hold(ax, 'on');
    ax_homo(i) = ax;
    set(ax, 'XColor', greyColor, 'YColor', greyColor);

    I_data = solutions_homo{i}(n+1:2*n, :);
    e_t = std(I_data, 1, 1);

    peak_times = zeros(n, 1);
    peak_vals  = zeros(n, 1);

    for node = 1:n
        zData = I_data(node, :);
        [pVal, pIdx] = max(zData);
        peak_times(node) = t_eval(pIdx);
        peak_vals(node)  = pVal;

        tintColor = nodeColors(node,:) * 0.08 + [1 1 1] * 0.92;
        fill([t_eval, fliplr(t_eval)], [zData, zeros(size(t_eval))], ...
             tintColor, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        hNode(node) = plot(t_eval, zData, 'Color', nodeColors(node,:), 'LineWidth', 1.0);
    end

    hPulse = plot(t_eval, mean(I_data,1), '--', 'Color', darkGreen, 'LineWidth', 1.4);
    hErr   = plot(t_eval, e_t, ':', 'Color', errorColor, 'LineWidth', 1.4);

    sec_nodes = [1, 3:n];
    [~, min_idx] = min(peak_times(sec_nodes));
    [~, max_idx] = max(peak_times(sec_nodes));
    earliest_node = sec_nodes(min_idx);
    latest_node   = sec_nodes(max_idx);

    t_first = peak_times(earliest_node);
    t_last  = peak_times(latest_node);
    delta_T = t_last - t_first;

    y_bracket = 330;

    line([t_first t_last], [y_bracket y_bracket], 'Color', darkGrey, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    line([t_first t_first], [y_bracket-6 y_bracket+6], 'Color', darkGrey, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    line([t_last t_last],   [y_bracket-6 y_bracket+6], 'Color', darkGrey, 'LineWidth', 1.0, 'HandleVisibility', 'off');

    plot([t_first t_first], [peak_vals(earliest_node) y_bracket-6], ':', ...
         'Color', [0.55 0.55 0.55], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    plot([t_last t_last],   [peak_vals(latest_node) y_bracket-6], ':', ...
         'Color', [0.55 0.55 0.55], 'LineWidth', 0.8, 'HandleVisibility', 'off');

    plot(t_first, peak_vals(earliest_node), 'o', 'MarkerSize', 4.0, ...
         'MarkerFaceColor', nodeColors(earliest_node,:), 'MarkerEdgeColor', 'k', 'LineWidth', 0.7, 'HandleVisibility', 'off');
    plot(t_last, peak_vals(latest_node), 'o', 'MarkerSize', 4.0, ...
         'MarkerFaceColor', nodeColors(latest_node,:), 'MarkerEdgeColor', 'k', 'LineWidth', 0.7, 'HandleVisibility', 'off');

    text((t_first + t_last)/2, y_bracket + 5, sprintf('\\Delta T = %.2f', delta_T), ...
         'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'Color', darkGrey, 'FontName', 'Times New Roman');

    xticks(ax, [0 50 100]); yticks(ax, [0 150 300]);
    ylim(ax, [0 380]); xlim(ax, [0 100]); 
    grid(ax, 'off'); box(ax, 'off'); 
    set(ax, 'TickDir', 'in', 'FontSize', 8.5);
    line(ax.XLim, [ax.YLim(2) ax.YLim(2)], 'Color', greyColor, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    line([ax.XLim(2) ax.XLim(2)], ax.YLim, 'Color', greyColor, 'LineWidth', 1.0, 'HandleVisibility', 'off');

    if i <= 3, xticklabels(ax, {}); end
    if mod(i-1, 3) ~= 0, yticklabels(ax, {}); end

    text(0.96, 0.12, sprintf('\\fontsize{9}\\bf\\alpha\\rm\\fontsize{7.5} = %.2f', alphas(i)), ...
        'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
        'Color', darkGrey);
end 

for i = 1:length(alphas)
    ax = nexttile(t); hold(ax, 'on');
    ax_hetero(i) = ax;
    set(ax, 'XColor', greyColor, 'YColor', greyColor);

    I_data = solutions_hetero{i}(n+1:2*n, :);
    e_t = std(I_data, 1, 1); 

    peak_times = zeros(n, 1);
    peak_vals  = zeros(n, 1);

    for node = 1:n
        zData = I_data(node, :);
        [pVal, pIdx] = max(zData);
        peak_times(node) = t_eval(pIdx);
        peak_vals(node)  = pVal;

        tintColor = nodeColors(node,:) * 0.08 + [1 1 1] * 0.92;
        fill([t_eval, fliplr(t_eval)], [zData, zeros(size(t_eval))], ...
             tintColor, 'EdgeColor', 'none', 'HandleVisibility', 'off');

        plot(t_eval, zData, 'Color', nodeColors(node,:), 'LineWidth', 1.0, 'HandleVisibility', 'off');
    end

    plot(t_eval, mean(I_data, 1), '--', 'Color', darkGreen, 'LineWidth', 1.4, 'HandleVisibility', 'off');
    plot(t_eval, e_t, ':', 'Color', errorColor, 'LineWidth', 1.4, 'HandleVisibility', 'off');

    sec_nodes = [1, 3:n]; 
    [~, min_rel_idx] = min(peak_times(sec_nodes));
    [~, max_rel_idx] = max(peak_times(sec_nodes));
    earliest_node = sec_nodes(min_rel_idx);
    latest_node   = sec_nodes(max_rel_idx);

    t_first = peak_times(earliest_node);
    t_last  = peak_times(latest_node);
    delta_T = t_last - t_first;

    y_bracket = 445; 

    line([t_first t_last], [y_bracket y_bracket], 'Color', darkGrey, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    line([t_first t_first], [y_bracket-8 y_bracket+8], 'Color', darkGrey, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    line([t_last t_last],   [y_bracket-8 y_bracket+8], 'Color', darkGrey, 'LineWidth', 1.0, 'HandleVisibility', 'off');

    plot([t_first t_first], [peak_vals(earliest_node) y_bracket-8], ':', ...
         'Color', [0.55 0.55 0.55], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    plot([t_last t_last],   [peak_vals(latest_node) y_bracket-8], ':', ...
         'Color', [0.55 0.55 0.55], 'LineWidth', 0.8, 'HandleVisibility', 'off');

    plot(t_first, peak_vals(earliest_node), 'o', 'MarkerSize', 4.0, ...
         'MarkerFaceColor', nodeColors(earliest_node,:), 'MarkerEdgeColor', 'k', 'LineWidth', 0.7, 'HandleVisibility', 'off');
    plot(t_last, peak_vals(latest_node), 'o', 'MarkerSize', 4.0, ...
         'MarkerFaceColor', nodeColors(latest_node,:), 'MarkerEdgeColor', 'k', 'LineWidth', 0.7, 'HandleVisibility', 'off');

    text((t_first + t_last)/2, y_bracket + 5, sprintf('\\Delta T = %.2f', delta_T), ...
         'FontSize', 7.5, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'Color', darkGrey, 'FontName', 'Times New Roman');

    xticks(ax, [0 50 100]); 
    yticks(ax, [0 150 300 450]);
    ylim(ax, [0 490]); 
    xlim(ax, [0 100]); 
    grid(ax, 'off'); 
    box(ax, 'off'); 
    set(ax, 'TickDir', 'in', 'FontSize', 8.5);

    line(ax.XLim, [ax.YLim(2) ax.YLim(2)], 'Color', greyColor, 'LineWidth', 1.0, 'HandleVisibility', 'off');
    line([ax.XLim(2) ax.XLim(2)], ax.YLim, 'Color', greyColor, 'LineWidth', 1.0, 'HandleVisibility', 'off');

    if i <= 3, xticklabels(ax, {}); end
    if mod(i-1, 3) ~= 0, yticklabels(ax, {}); end

    text(0.96, 0.12, sprintf('\\fontsize{9}\\bf\\alpha\\rm\\fontsize{7.5} = %.2f', alphas(i)), ...
         'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', ...
         'Color', darkGrey);
end 

ylabel(t, '\bf Infection Magnitude', 'FontSize', 10, 'Color', greyColor, 'FontName', 'Times New Roman');
xlabel(t, '\bf Time (Days)', 'FontSize', 10, 'Color', greyColor, 'FontName', 'Times New Roman');

legendHandles = [ ...
    hNode(1), hNode(2), hNode(3), hNode(4), ...
    hNode(5), hNode(6), hNode(7), hNode(8), hPulse, hErr ];
legendLabels = {'N1', 'N2', 'N3', 'N4', 'N5', 'N6', 'N7', 'N8', 'Pulse', 'E(t)'};

lg = legend(nexttile(t, 1), legendHandles, legendLabels);
set(lg, 'Orientation', 'horizontal', ...
        'NumColumns', 10, ...
        'Box', 'on', ...
        'FontSize', 7.5, ...
        'TextColor', greyColor, 'FontName', 'Times New Roman');
lg.Layout.Tile = 'north';
lg.ItemTokenSize = [14, 6];

drawnow;

ax_overlay = axes(fig1, 'Position', [0 0 1 1], 'Visible', 'off', 'HitTest', 'off');
hold(ax_overlay, 'on');
xlim(ax_overlay, [0 1]); ylim(ax_overlay, [0 1]);


offset_from_axis = 0.008;  
tick_w           = 0.005;  
text_gap         = 0.008;  

getTrueNormPos = @(ax) getAxisFigNorm(ax, fig1);


pos_top_h = getTrueNormPos(ax_homo(3)); 
pos_bot_h = getTrueNormPos(ax_homo(6)); 

y_top_h  = pos_top_h(2) + pos_top_h(4);
y_bot_h  = pos_bot_h(2);
y_mid_h  = (y_top_h + y_bot_h) / 2;
x_edge_h = pos_top_h(1) + pos_top_h(3);

x_bracket_h = x_edge_h + offset_from_axis;
x_text_h    = x_bracket_h + text_gap;


line(ax_overlay, [x_bracket_h - tick_w, x_bracket_h], [y_top_h, y_top_h], 'Color', bracketCol, 'LineWidth', 1.0);
line(ax_overlay, [x_bracket_h, x_bracket_h], [y_bot_h, y_top_h],         'Color', bracketCol, 'LineWidth', 1.0);
line(ax_overlay, [x_bracket_h - tick_w, x_bracket_h], [y_bot_h, y_bot_h], 'Color', bracketCol, 'LineWidth', 1.0);


text(ax_overlay, x_text_h, y_mid_h, '\bf Homogeneous Transmission', ...
     'FontName', 'Times New Roman', 'FontSize', 12.0, 'Color', darkGrey, ...
     'Rotation', -90, ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');


pos_top_e = getTrueNormPos(ax_hetero(3)); 
pos_bot_e = getTrueNormPos(ax_hetero(6)); 

y_top_e  = pos_top_e(2) + pos_top_e(4);
y_bot_e  = pos_bot_e(2);
y_mid_e  = (y_top_e + y_bot_e) / 2;
x_edge_e = pos_top_e(1) + pos_top_e(3);

x_bracket_e = x_edge_e + offset_from_axis;
x_text_e    = x_bracket_e + text_gap;


line(ax_overlay, [x_bracket_e - tick_w, x_bracket_e], [y_top_e, y_top_e], 'Color', bracketCol, 'LineWidth', 1.0);
line(ax_overlay, [x_bracket_e, x_bracket_e], [y_bot_e, y_top_e],         'Color', bracketCol, 'LineWidth', 1.0);
line(ax_overlay, [x_bracket_e - tick_w, x_bracket_e], [y_bot_e, y_bot_e], 'Color', bracketCol, 'LineWidth', 1.0);


text(ax_overlay, x_text_e, y_mid_e, '\bf Heterogeneous Transmission', ...
     'FontName', 'Times New Roman', 'FontSize', 12.0, 'Color', darkGrey, ...
     'Rotation', -90, ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');


set(fig1, 'Renderer', 'painters');
exportgraphics(fig1, 'Fractional_Synchronization_Combined.pdf', 'ContentType', 'vector');



function normPos = getAxisFigNorm(ax, fig)
    orig_fig_units = fig.Units;
    fig.Units = 'pixels';
    fig_px = fig.Position;
    fig.Units = orig_fig_units;

    orig_ax_units = ax.Units;
    ax.Units = 'pixels';
    ax_px = ax.Position;
    ax.Units = orig_ax_units;

    normPos = [ax_px(1) / fig_px(3), ...
               ax_px(2) / fig_px(4), ...
               ax_px(3) / fig_px(3), ...
               ax_px(4) / fig_px(4)];
end