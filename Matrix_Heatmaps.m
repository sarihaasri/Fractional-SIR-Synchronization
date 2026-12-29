clc; clear all; close all;

L = -[-8  3  0  0  0  5  0  0;
       3 -17  9  5  0  0  0  0;
       0  9 -10  1  0  0  0  0;
       0  5  1 -18  2  3  0  7;
       0  0  0  2  -2  0  0  0;
       5  0  0  3  0 -13  1  4;
       0  0  0  0  0  1 -9  8;
       0  0  0  7  0  4  8 -19 ];

alpha = 0.75;
[Q, D] = eig(L);
pL = real(Q * (D.^alpha) / Q);

% Find global limits for the shared legend
clim = [min([L(:); pL(:)]), max([L(:); pL(:)])];


fig = figure('Color', 'w'); 

% 2. Set the EXPORT size (Paper Size) without resizing the on-screen window
% We set the width to 6.27 and height to 3.5 inches
fig.Units = 'inches';
fig.PaperUnits = 'inches';
fig.PaperPosition = [0 0 6.27 3.5];
fig.PaperSize = [6.27 3.5];

% --- Plot 1: Classical Laplacian ---
h1 = heatmap(L, 'Position', [0.22 0.35 0.25 0.35]); 
h1.Title = 'Classical Laplacian Matrix';
h1.ColorLimits = clim;
h1.ColorbarVisible = 'off'; 


h1.FontName = 'Times New Roman'; 
h1.FontSize = 12;         

% --- Plot 2: Fractional Laplacian ---
h2 = heatmap(pL, 'Position', [0.50 0.35 0.25 0.35]);
h2.Title = 'Fractional Laplacian Matrix';
h2.ColorLimits = clim;
h2.ColorbarVisible = 'on';  

h2.FontName = 'Times New Roman';
h2.FontSize = 12;      

exportgraphics(fig, 'Matrix_Heatmaps.eps', 'ContentType', 'vector');