clc; clear; close all;

set(0, 'DefaultAxesFontName', 'Times New Roman');
set(0, 'DefaultTextFontName', 'Times New Roman');
set(0, 'DefaultTextInterpreter', 'tex');
set(0, 'DefaultAxesTickLabelInterpreter', 'tex');
set(0, 'DefaultLegendInterpreter', 'tex');

greyColor       = [0.35 0.35 0.35]; 
darkGrey        = [0.22 0.22 0.22];
lightGreyBorder = [0.82 0.82 0.82];

N       = 50;           
Npop    = 1e5;          
I0      = 10;          
theta   = 10;           
mVol    = 0.002;       
betaR   = 1.05;         
gammaR  = 0.35;        
muR     = 0.01;        
rR      = betaR - gammaR - muR;
Tmax    = 250;          

alphasD = [1.00 0.90 0.70 0.50 0.30 0.10];


alphaColors = [
    0.45, 0.16, 0.04; 
    0.68, 0.26, 0.06;  
    0.88, 0.38, 0.05;  
    0.94, 0.48, 0.28;  
    0.96, 0.62, 0.38; 
    0.95, 0.76, 0.15   
];


sigCols = [
    0.50, 0.15, 0.03; 
    0.92, 0.45, 0.02;  
    0.98, 0.70, 0.25  
];

rng(125); 
pEdge = 0.06;
[W, G] = makeGraph(125, N, pEdge);
[V, d] = spectrum(G);

Dall = distances(graph(double(W > 0))); 
hop  = Dall(1, :)';
hv   = unique(hop(hop > 0))';

fprintf('Network: N=%d, <k>=%.2f, lambda_2=%.4f, lambda_N=%.4f, Diameter=%d\n', ...
        N, mean(degree(G)), d(2), d(end), max(Dall(:)));

pD.n     = N; 
pD.N     = Npop; 
pD.beta  = betaR; 
pD.gamma = gammaR;
pD.mu    = muR;
sigOf    = @(A) mVol / mean(diag(A)); 


fprintf('\n[1/3] Simulating Mobility-Matched Invasion Times (Panel A)...\n');
invDet = nan(numel(alphasD), N);
for a = 1:numel(alphasD)
    A = fracLap(V, d, alphasD(a));
    sg = sigOf(A);
    fprintf('  alpha = %.2f : matched sigma = %.6f\n', alphasD(a), sg);
    invDet(a, :) = invasionODE(pD, A, sg, I0, theta, Tmax)';
    fprintf('     mean invasion time by hop: %s\n', ...
            mat2str(arrayfun(@(h) mean(invDet(a, hop == h), 'omitnan'), hv), 4));
end


fprintf('[2/3] Simulating Ignition Law Scaling (Panel B)...\n');
sigL = [1e-5, 1e-4, 1e-3];
epsL = logspace(-3, -1, 5);
far  = (hop >= 3);
farT = zeros(numel(sigL), numel(epsL));

for s = 1:numel(sigL)
    for e = 1:numel(epsL)
        inv = invasionODE(pD, fracLap(V, d, 1 - epsL(e)), sigL(s), I0, theta, Tmax);
        farT(s, e) = mean(inv(far), 'omitnan');
    end
end
X = log(1 ./ (sigL(:) * epsL));

valid_idx = ~isnan(farT(:));
X_val = X(valid_idx);
Y_val = farT(valid_idx);

pf = polyfit(X_val, Y_val, 1);
R2 = 1 - sum((Y_val - polyval(pf, X_val)).^2) / sum((Y_val - mean(Y_val)).^2);
fprintf('  Fitted Slope = %.4f | Theory (1/r) = %.4f | R^2 = %.5f\n', pf(1), 1/rR, R2);


fprintf('[3/3] Simulating Continuous Alpha Sweep (Panel C, 25 points)...\n');
alphas_dense = unique([linspace(0.05, 0.85, 16), linspace(0.88, 1.0, 9)]);
t_eval = linspace(0, 100, 700);
sigma_consensus = 0.020; 

peak_spread_dense = zeros(numel(alphas_dense), 1); 
peak_agg_dense    = zeros(numel(alphas_dense), 1); 
peak_spread_eq    = zeros(numel(alphas_dense), 1);
peak_agg_eq       = zeros(numel(alphas_dense), 1);
refVol = sigma_consensus * mean(diag(fracLap(V, d, 1)));

opts_fast = odeset('RelTol', 1e-6, 'AbsTol', 1e-6, 'NonNegative', 1:2*N);

for a_idx = 1:numel(alphas_dense)
    a_val = alphas_dense(a_idx);
    A_align = fracLap(V, d, a_val);
    
    Y0 = [pD.N * ones(N, 1); zeros(N, 1)]; 
    Y0(1) = pD.N - I0; Y0(N+1) = I0;
    
    [~, Y_traj] = ode15s(@(t, y) rhsPersons(y, pD, A_align, sigma_consensus), t_eval, Y0, opts_fast);
    
    I_mat  = Y_traj(:, N+1:end)' / Npop;
    I_mean = mean(I_mat, 1);
    
    peak_agg_dense(a_idx) = max(I_mean);
    
    [~, p_idx] = max(I_mat, [], 2);
    t_peaks = t_eval(p_idx);
    peak_spread_dense(a_idx) = max(t_peaks) - min(t_peaks); 
    
    sg_eq = refVol / mean(diag(A_align));
    [~, Y_eq] = ode15s(@(t, y) rhsPersons(y, pD, A_align, sg_eq), t_eval, Y0, opts_fast);
    I_eq = Y_eq(:, N+1:end)' / Npop;
    peak_agg_eq(a_idx) = max(mean(I_eq, 1));
    [~, p_eq] = max(I_eq, [], 2);
    peak_spread_eq(a_idx) = max(t_eval(p_eq)) - min(t_eval(p_eq));
    
    fprintf('  alpha = %.3f : peak %.4f, spread %.2f | equal mobility: peak %.4f, spread %.2f\n', ...
            a_val, peak_agg_dense(a_idx), peak_spread_dense(a_idx), ...
            peak_agg_eq(a_idx), peak_spread_eq(a_idx));
end


fig1 = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5, 0.5, 6.2, 2.4]);
tl = tiledlayout(fig1, 1, 3, 'TileSpacing', 'compact', 'Padding', 'tight');


axA = nexttile(tl, 1); hold(axA, 'on');
set(axA, 'XColor', greyColor, 'YColor', greyColor, 'TickDir', 'in', ...
         'FontSize', 7.5, 'FontName', 'Times New Roman');

hLegA = gobjects(numel(alphasD), 1);
for a = 1:numel(alphasD)
    m  = arrayfun(@(h) mean(invDet(a, hop == h), 'omitnan'), hv);
    sd = arrayfun(@(h) std(invDet(a, hop == h), 'omitnan'), hv);
    c  = alphaColors(a, :);
    
    errorbar(axA, hv, m, sd, '-', 'Color', c, 'LineWidth', 1.2, ...
             'CapSize', 0, 'HandleVisibility', 'off'); 
    plot(axA, hv, m, 'o', 'Color', c, 'LineWidth', 1.2, ...
         'MarkerSize', 3.8, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c, ...
         'HandleVisibility', 'off');
    hLegA(a) = plot(axA, nan, nan, '-o', 'Color', c, 'LineWidth', 1.2, ...
                    'MarkerSize', 3.8, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c, ...
                    'DisplayName', sprintf('\\alpha=%.2f', alphasD(a)));
end
xlim(axA, [0.8, max(hv) + 0.2]); ylim(axA, [0, 1.1 * max(invDet(:))]);
xticks(axA, hv);

title(axA, '\bf Equal-Volume Invasion', 'FontSize', 10.0, 'Color', darkGrey, 'FontName', 'Times New Roman');
xlabel(axA, '\bf Hop Distance from Seed', 'FontSize', 9.0, 'Color', greyColor, 'FontName', 'Times New Roman');
ylabel(axA, '\bf Invasion Time (Days)', 'FontSize', 9.0, 'Color', greyColor, 'FontName', 'Times New Roman');

lgA = legend(axA, hLegA, 'Location', 'northwest', 'FontSize', 6.5, ...
             'TextColor', darkGrey, 'Box', 'on', 'Color', 'w', 'EdgeColor', lightGreyBorder);
lgA.ItemTokenSize = [10, 5];

setupBoxBorders(axA, greyColor);

text(axA, 0.92, 0.02, '\bf A', 'Units', 'normalized', ...
     'FontSize', 10.5, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');


axB = nexttile(tl, 2); hold(axB, 'on');
set(axB, 'XColor', greyColor, 'YColor', greyColor, 'TickDir', 'in', ...
         'FontSize', 7.5, 'FontName', 'Times New Roman');

hLegB = gobjects(numel(sigL) + 1, 1);
for s = 1:numel(sigL)
    c_sig = sigCols(s, :);
    hLegB(s) = plot(axB, X(s, :), farT(s, :), 'o', 'Color', c_sig, 'LineWidth', 1.3, ...
                    'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', c_sig, ...
                    'DisplayName', sprintf('\\sigma=10^{%d}', round(log10(sigL(s)))));
end

xx = [min(X_val) - 0.4, max(X_val) + 0.4];
theory_line = mean(Y_val) + (1 / rR) * (xx - mean(X_val));
hLegB(end) = plot(axB, xx, theory_line, '--', ...
                  'Color', [0.15 0.15 0.15], 'LineWidth', 1.1, ...
                  'DisplayName', 'Slope=1/r');

xlim(axB, [min(X_val) - 0.6, max(X_val) + 0.6]); 
ylim(axB, [floor(min(Y_val)) - 1, ceil(max(Y_val)) + 1]);

title(axB, '\bf Logarithmic Ignition Law', 'FontSize', 10.0, 'Color', darkGrey, 'FontName', 'Times New Roman');
xlabel(axB, '\bf ln [ 1 / (\sigma (1-\alpha)) ]', 'FontSize', 9.0, 'Color', greyColor, 'FontName', 'Times New Roman');
ylabel(axB, '\bf Mean Arrival Time', 'FontSize', 9.0, 'Color', greyColor, 'FontName', 'Times New Roman');

lgB = legend(axB, hLegB, 'Location', 'northwest', 'FontSize', 6.5, ...
             'TextColor', darkGrey, 'Box', 'on', 'Color', 'w', 'EdgeColor', lightGreyBorder);
lgB.ItemTokenSize = [10, 5];

setupBoxBorders(axB, greyColor);

text(axB, 0.92, 0.02, '\bf B', 'Units', 'normalized', ...
     'FontSize', 10.5, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');


%% ==================== (C) Panel C ====================
axC = nexttile(tl, 3); hold(axC, 'on');

% Primary colors
colS       = [0.65, 0.10, 0.38];       % Dark berry (Fixed sigma)
colS_light = [0.84, 0.45, 0.65];       % Lighter berry (Equal mobility)

colP       = [0.05, 0.45, 0.55];       % Dark teal (Fixed sigma)
colP_light = [0.40, 0.72, 0.80];       % Lighter teal (Equal mobility)

% Marker size setting
tinyMarkerSize = 2.0;                  % <-- Reduced from 3.5 to 2.0 for tiny markers

% --- Left Axis: Peak Spread ---
yyaxis(axC, 'left');
plot(axC, alphas_dense, peak_spread_eq, '-', 'Color', colS_light, 'LineWidth', 1.3);
plot(axC, alphas_dense, peak_spread_dense, '-o', 'Color', colS, 'LineWidth', 1.0, ...
     'MarkerSize', tinyMarkerSize, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', colS);

ylabel(axC, '\bf Peak Arrival Spread (Days)', 'FontSize', 9.0, 'Color', colS, 'FontName', 'Times New Roman');
ylim(axC, [0, 1.1 * max([peak_spread_dense; peak_spread_eq])]);
axC.YColor = colS;

% --- Right Axis: Aggregate Peak ---
yyaxis(axC, 'right');
plot(axC, alphas_dense, peak_agg_eq, '-', 'Color', colP_light, 'LineWidth', 1.3);
plot(axC, alphas_dense, peak_agg_dense, '-s', 'Color', colP, 'LineWidth', 1.0, ...
     'MarkerSize', tinyMarkerSize, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', colP);

ylabel(axC, '\bf Aggregate Peak', 'FontSize', 9.0, 'Color', colP, 'FontName', 'Times New Roman');
ylim(axC, [0.9 * min([peak_agg_dense; peak_agg_eq]), 1.05 * max([peak_agg_dense; peak_agg_eq])]);
axC.YColor = colP;

% --- Axes styling ---
set(axC, 'XColor', greyColor, 'TickDir', 'in', 'FontSize', 7.5, 'FontName', 'Times New Roman');
xlim(axC, [0.05, 1.05]);
xticks(axC, [0.1, 0.3, 0.5, 0.7, 0.9, 1.0]); 

xlabel(axC, '\bf Fractional Exponent \alpha', 'FontSize', 9.0, 'Color', greyColor, 'FontName', 'Times New Roman');
title(axC, '\bf Outbreak Compression vs. \alpha', 'FontSize', 10.0, 'Color', darkGrey, 'FontName', 'Times New Roman');

grid(axC, 'off'); box(axC, 'off');
setupBoxBorders(axC, greyColor);

text(axC, 0.92, 0.02, '\bf C', 'Units', 'normalized', ...
     'FontSize', 10.5, 'Color', darkGrey, 'FontName', 'Times New Roman', ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

exportgraphics(fig1, 'Invasion_and_Ignition_Law.pdf', 'ContentType', 'vector');
fprintf('\n[Saved] "Invasion_and_Ignition_Law.pdf"\n');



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

function inv = invasionODE(p, A, sigma, I0, theta, T)
    n = p.n;
    Y0 = [p.N * ones(n, 1); zeros(n, 1)]; 
    Y0(1) = p.N - I0; Y0(n+1) = I0;
    tgrid = linspace(0, T, 4001);
    opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-6, 'NonNegative', 1:2*n);
    [t, Y] = ode15s(@(t, y) rhsPersons(y, p, A, sigma), tgrid, Y0, opt);
    I = Y(:, n+1:end); inv = nan(n, 1);
    for j = 1:n
        k = find(I(:, j) >= theta, 1);
        if ~isempty(k)
            if k == 1, inv(j) = t(1);
            else
                inv(j) = t(k-1) + (theta - I(k-1, j)) / (I(k, j) - I(k-1, j)) * (t(k) - t(k-1));
            end
        end
    end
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