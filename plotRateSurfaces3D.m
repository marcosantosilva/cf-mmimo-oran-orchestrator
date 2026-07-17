%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Cell-free vs Cellular: 3D data-rate surfaces (visual match to classic fig)
% - Same AP grid in both cases
% - Cellular: best-AP serving + interference from others
% - Cell-free: multi-AP coherent combining + fractional power control
% - Common scaling so both plots share z-axis [0,80] (avoids flat saturation)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;

%% ------------------------ AREA + GRID -----------------------------------
A  = 1000;      % [m]
dx = 5;         % grid step [m]  (smaller -> smoother surface)
x = 0:dx:A; y = 0:dx:A;
[X,Y] = meshgrid(x,y);
Ny = size(X,1); Nx = size(X,2);

%% ------------------------ AP DEPLOYMENT ---------------------------------
NapX = 10; NapY = 10;        % 10x10 AP grid -> many peaks like the figure
xAP = linspace(0,A,NapX);
yAP = linspace(0,A,NapY);
[XAP,YAP] = meshgrid(xAP,yAP);
apPos = [XAP(:), YAP(:)];
L = size(apPos,1);

%% ------------------------ LARGE-SCALE FADING ----------------------------
alpha = 3.7;    % pathloss exponent (tuning knob)
d0    = 10;     % [m] reference distance (avoid singularities)

beta = zeros(Ny,Nx,L);       % beta(:,:,l) = large-scale gain to AP l
for l = 1:L
    dxl = X - apPos(l,1);
    dyl = Y - apPos(l,2);
    d   = sqrt(dxl.^2 + dyl.^2);
    dEff = max(d, d0);
    beta(:,:,l) = (d0 ./ dEff).^alpha;
end

betaSum  = sum(beta, 3);
betaBest = max(beta, [], 3);

%% ------------------------ CELLULAR MODEL --------------------------------
% SINR_cell = betaBest / ( sum_{others} beta + noise )
noise_cell  = 0.02;     % tuning knob (bigger -> deeper valleys, lower peaks)
interf_cell = 1.0;      % tuning knob (bigger -> more "cellular" harshness)

SINR_cell = betaBest ./ (interf_cell*(betaSum - betaBest) + noise_cell);
SE_cell   = log2(1 + SINR_cell);   % spectral efficiency (arb. units)

%% ------------------------ CELL-FREE MODEL --------------------------------
% Coherent-like combining with fractional power control:
%   p_l(x) ∝ beta_l(x)^gamma, normalized per point
gamma     = 0.8;     % power-control exponent (higher -> flatter surface)
Pcf_total = 8.0;     % total "cooperative power" (tuning knob)
eps_cf    = 0.02;    % residual interference fraction (tuning knob)
noise_cf  = 0.002;   % tuning knob (lower -> higher floor)

w    = beta.^gamma;
wsum = sum(w, 3);
p    = Pcf_total * (w ./ max(wsum, 1e-12));        % per-point normalization

sig_cf   = ( sum( sqrt(p .* beta), 3 ) ).^2;       % coherent signal power
int_cf   = eps_cf * sum(p .* beta, 3);             % residual interference
SINR_cf  = sig_cf ./ (int_cf + noise_cf);
SE_cf    = log2(1 + SINR_cf);

%% ------------------------ COMMON SCALING TO [0,80] ------------------------
% Use a high percentile to avoid a few outliers forcing most points to saturate.
SEref = max(prctile(SE_cf(:), 99.7), prctile(SE_cell(:), 99.7));

Rmax  = 80;                       % match the figure's z-range
R_cf  = Rmax * (SE_cf   / SEref);
R_cell= Rmax * (SE_cell / SEref);

% Soft cap just for plotting (should affect very few points)
R_cf   = min(R_cf,   Rmax);
R_cell = min(R_cell, Rmax);

%% ------------------------ PLOT ------------------------------------------
fig = figure('Color','w');
set(fig,'Units','centimeters','Position',[2 2 18 18]);

cmap = parula(256);
viewAng = [-37 25];
skip = 2;  % plot subsampling for visible mesh edges (increase if too dense)

% (a) Cell-free
ax1 = subplot(2,1,1);
surf(ax1, X(1:skip:end,1:skip:end), Y(1:skip:end,1:skip:end), R_cf(1:skip:end,1:skip:end), ...
    'FaceColor','interp', 'EdgeColor','k', 'LineWidth',0.15);
colormap(ax1, cmap); caxis(ax1, [0 Rmax]);
grid(ax1,'on'); box(ax1,'on');
xlabel(ax1,'Position [m]');
ylabel(ax1,'Position [m]');
zlabel(ax1,'Data rate [Mbit/s/user]');
xlim(ax1,[0 A]); ylim(ax1,[0 A]); zlim(ax1,[0 Rmax]);
xticks(ax1,[0 500 1000]); yticks(ax1,[0 500 1000]); zticks(ax1,[0 20 40 60 80]);
view(ax1, viewAng);
camlight(ax1,'headlight'); lighting(ax1,'gouraud');

text(ax1, A/2, 0, -6, '(a) Cell-free network.', ...
    'HorizontalAlignment','center','Interpreter','latex','FontSize',10);

% (b) Cellular
ax2 = subplot(2,1,2);
surf(ax2, X(1:skip:end,1:skip:end), Y(1:skip:end,1:skip:end), R_cell(1:skip:end,1:skip:end), ...
    'FaceColor','interp', 'EdgeColor','k', 'LineWidth',0.15);
colormap(ax2, cmap); caxis(ax2, [0 Rmax]);
grid(ax2,'on'); box(ax2,'on');
xlabel(ax2,'Position [m]');
ylabel(ax2,'Position [m]');
zlabel(ax2,'Data rate [Mbit/s/user]');
xlim(ax2,[0 A]); ylim(ax2,[0 A]); zlim(ax2,[0 Rmax]);
xticks(ax2,[0 500 1000]); yticks(ax2,[0 500 1000]); zticks(ax2,[0 20 40 60 80]);
view(ax2, viewAng);
camlight(ax2,'headlight'); lighting(ax2,'gouraud');

text(ax2, A/2, 0, -6, '(b) Cellular network with the same AP locations.', ...
    'HorizontalAlignment','center','Interpreter','latex','FontSize',10);

% Optional export
% exportgraphics(fig,'cellfree_vs_cellular_rates.pdf','ContentType','vector');