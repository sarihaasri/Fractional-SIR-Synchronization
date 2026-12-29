clc; clear; close all;

set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultTextInterpreter', 'tex');
set(0, 'DefaultAxesTickLabelInterpreter', 'tex');
set(0, 'DefaultLegendInterpreter', 'tex');

greyColor       = [0.35 0.35 0.35]; 
darkGrey        = [0.22 0.22 0.22];
lightGreyBorder = [0.80 0.80 0.80];

N       = 50;          
Npop    = 1e5;          
I0      = 10;           
betaR   = 1.05;        
gammaR  = 0.35;        
muR     = 0.01;        

alphasAlign     = [1.00, 0.50, 0.10, 0.01];
t_eval          = linspace(0, 100, 700);
sigma_consensus = 0.020; 

hop_cmap = [
    0.08, 0.16, 0.45;  
    0.12, 0.42, 0.78;  
    0.00, 0.58, 0.65;  
    0.15, 0.65, 0.32;  
    0.85, 0.50, 0.05;  
    0.78, 0.18, 0.15   
];
num_colors = size(hop_cmap, 1);

rng(125); 
pEdge = 0.06;
[W, G] = makeGraph(125, N, pEdge);
[V, d] = spectrum(G);

Dall = distances(graph(double(W > 0))); 
hop  = Dall(1, :)'; 

pD.n     = N; 
pD.N     = Npop; 
pD.beta  = betaR; 
pD.gamma = gammaR;
pD.mu    = muR;

fprintf('Simulating Multi-Scale Dynamics (alpha = 1.00, 0.50, 0.10, 0.01)...\n');
alignPlots = cell(length(alphasAlign), 1);
max_I_val  = 0;

for a_idx = 1:length(alphasAlign)
    a_val = alphasAlign(a_idx);
    A_align = fracLap(V, d, a_val);
    
    Y0 = [pD.N * ones(N, 1); zeros(N, 1)]; 
    Y0(1) = pD.N - I0; Y0(N+1) = I0;
    
    opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-8, 'NonNegative', 1:2*N);
    [~, Y_traj] = ode15s(@(t, y) rhsPersons(y, pD, A_align, sigma_consensus), t_eval, Y0, opts);
    
    I_mat  = Y_traj(:, N+1:end)' / Npop;
    alignPlots{a_idx}.I      = I_mat;
    alignPlots{a_idx}.I_mean = mean(I_mat, 1);
    max_I_val = max(max_I_val, max(I_mat(:)));
end

[~, sort_idx] = sort(hop, 'ascend'); 
axis_limit = 0.32; 

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5, 0.5, 6.0, 3.5]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

panel_letters = {'A', 'B', 'C', 'D'};
ax_main = gobjects(4, 1);

for p_i = 1:4
    ax = nexttile(tl, p_i); hold(ax, 'on');
    ax_main(p_i) = ax;
    set(ax, 'XColor', greyColor, 'YColor', greyColor, 'TickDir', 'in', ...
            'FontSize', 8.0, 'FontName', 'Times New Roman');
    
    I_mat  = alignPlots{p_i}.I;
    I_mean = alignPlots{p_i}.I_mean;
    
    for k = 1:N
        h_idx = min(round(hop(k)) + 1, num_colors);
        solidColor = hop_cmap(h_idx, :) * 0.50 + [1, 1, 1] * 0.50;
        plot(ax, I_mean, I_mat(k, :), 'Color', solidColor, 'LineWidth', 0.95);
    end
    
    plot(ax, [0, axis_limit], [0, axis_limit], '--', ...
         'Color', [0.15 0.15 0.15], 'LineWidth', 1.1);
    
    xlim(ax, [0, axis_limit]); 
    ylim(ax, [0, axis_limit]);
    xticks(ax, 0:0.1:0.3);
    yticks(ax, 0:0.1:0.3);
    
    setupBoxBorders(ax, greyColor);
    
    text(ax, 0.06, 0.92, sprintf('\\bf%s', panel_letters{p_i}), ...
         'Units', 'normalized', 'FontSize', 11.0, 'Color', darkGrey, ...
         'FontName', 'Times New Roman', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

    text(ax, 0.92, 0.05, sprintf('\\alpha = %g', alphasAlign(p_i)), ...
         'Units', 'normalized', 'FontSize', 9.0, 'Color', greyColor, ...
         'FontName', 'Times New Roman', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    
    if p_i == 2 || p_i == 4
        yticklabels(ax, {});
    end
    if p_i == 1 || p_i == 2
        xticklabels(ax, {});
    end
end

xlabel(tl, '\textbf{Mean Infected } $\bar{I}(t)$', ...
       'Interpreter', 'latex', 'FontSize', 10.0, 'Color', greyColor);
ylabel(tl, '\textbf{Nodal Infected } $I_i(t)$', ...
       'Interpreter', 'latex', 'FontSize', 10.0, 'Color', greyColor);

%% ==================== TOP COLORBAR (HOP DISTANCE) ====================
colormap(ax_main(2), hop_cmap);
clim(ax_main(2), [0.5, num_colors + 0.5]);

cb_hop = colorbar(ax_main(2), 'eastoutside');
cb_hop.Limits = [0.5, num_colors + 0.5];
cb_hop.Ticks = 1:num_colors; 
cb_hop.TickLabels = {'0', '1', '2', '3', '4', '5+'};  % Clean tick numbers without '(Seed)'
cb_hop.Color = greyColor;
cb_hop.FontSize = 7.0;
cb_hop.TickDirection = 'in';
cb_hop.Box = 'on';

ylabel(cb_hop, 'Hop Distance from Seed', ...
       'FontSize', 8.5, 'Color', darkGrey, 'FontName', 'Times New Roman');

%% ==================== BOTTOM COLORBAR (WAVEFRONT INTENSITY) ====================
magmaPalette = magma_cmap(256);
colormap(ax_main(4), magmaPalette);
clim(ax_main(4), [0, max_I_val]);

cb_wave = colorbar(ax_main(4), 'eastoutside');
cb_wave.Color = greyColor;
cb_wave.FontSize = 7.0;
cb_wave.TickDirection = 'in';
cb_wave.Box = 'on';

ylabel(cb_wave, 'Wavefront Intensity', ...
       'FontSize', 8.5, 'Color', darkGrey, 'FontName', 'Times New Roman');

drawnow; 

%% ==================== SPATIOTEMPORAL WAVEFRONT INSETS ====================
for p_i = 1:4
    ax = ax_main(p_i);
    ax_pos = ax.Position; 
    
    ins_w = ax_pos(3) * 0.29; 
    ins_h = ax_pos(4) * 0.28;
    
    ins_x = ax_pos(1) + ax_pos(3) - ins_w - 0.014;
    ins_y = ax_pos(2) + ax_pos(4) * 0.20; 
    
    ax_ins = axes(fig, 'Position', [ins_x, ins_y, ins_w, ins_h]);
    hold(ax_ins, 'on');
    
    I_sorted = alignPlots{p_i}.I(sort_idx, :); 
    imagesc(ax_ins, t_eval, 1:N, I_sorted);
    colormap(ax_ins, magmaPalette);
    clim(ax_ins, [0, max_I_val]);
    
    xlim(ax_ins, [0, 60]); 
    ylim(ax_ins, [1, N]);
    xticks(ax_ins, [0, 30, 60]);
    yticks(ax_ins, [1, 25, 50]);
    
    set(ax_ins, 'YDir', 'normal', 'FontSize', 6.0, 'FontName', 'Times New Roman', ...
                'TickDir', 'in', 'Box', 'on', 'XColor', greyColor, 'YColor', greyColor, ...
                'LineWidth', 0.7, 'Color', 'w');
end

drawnow;
if isgraphics(fig)
    warning('off', 'MATLAB:print:ContentTypeImageSuggested');
    exportgraphics(fig, 'MultiScale_Consensus_with_Wavefront_Insets.pdf', 'ContentType', 'vector');
    exportgraphics(fig, 'MultiScale_Consensus_with_Wavefront_Insets.png', 'Resolution', 300);
    warning('on', 'MATLAB:print:ContentTypeImageSuggested');
    fprintf('\n[Saved] "MultiScale_Consensus_with_Wavefront_Insets.pdf" successfully!\n');
end

%% ==================== HELPER FUNCTIONS ====================
function [W, G] = makeGraph(seed, n, p)
    rng(seed); connected = false;
    while ~connected
        mask = triu(rand(n) < p, 1);
        W = (0.1 + 0.9 * rand(n)) .* mask;
        W = W + W'; G = graph(W);
        connected = (numel(unique(conncomp(G))) == 1);
    end
end

function [V, d] = spectrum(G)
    W = full(adjacency(G, 'weighted'));
    L = diag(sum(W, 2)) - W;
    [V, D] = eig((L + L') / 2);
    d = diag(D); d(d < 1e-12) = 0;
end

function A = fracLap(V, d, alpha)
    A = real(V * diag(d.^alpha) * V'); A = (A + A') / 2;
    A = A - diag(sum(A, 2)); 
end

function dy = rhsPersons(y, p, A, sigma)
    n = p.n; S = y(1:n); I = y(n+1:2*n);
    infec = p.beta * S .* I / p.N;
    
    dy = [p.mu * p.N - infec - p.mu * S - sigma * (A * S);
          infec - (p.gamma + p.mu) * I - sigma * (A * I)];
end

function setupBoxBorders(ax, greyColor)
    grid(ax, 'off'); box(ax, 'off');
    line(ax.XLim, [ax.YLim(2) ax.YLim(2)], 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');
    line([ax.XLim(2) ax.XLim(2)], ax.YLim, 'Color', greyColor, 'LineWidth', 0.8, 'HandleVisibility', 'off');
end

function cmap = magma_cmap(n)
    if nargin < 1, n = 256; end
    pts = [
        0.001, 0.000, 0.015;
        0.100, 0.060, 0.210;
        0.280, 0.070, 0.400;
        0.510, 0.120, 0.420;
        0.730, 0.210, 0.330;
        0.910, 0.380, 0.210;
        0.980, 0.650, 0.210;
        0.990, 0.900, 0.580;
        0.990, 0.990, 0.750
    ];
    cmap = interp1(linspace(0, 1, size(pts, 1)), pts, linspace(0, 1, n));
end