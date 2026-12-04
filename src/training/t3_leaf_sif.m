%% t3. Leaf fluorescence spectra (Fluspect matrices x incident light x eta from biochemical.m)
% F = eta * M * E:  M  Fluspect excitation-emission matrix (scaled by fqe)
%                   E  incident spectrum at the excitation wavelengths
%                   eta = fs/fo0, the light-dependent PSII yield from biochemical.m

clear, close all
scope_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..');
addpath(genpath(fullfile(scope_dir, 'src')))

%% 1. editable inputs
% leaf optical parameters
leafbio.Cab  = 40;          % [ug cm-2]     chlorophyll a+b content
leafbio.Cca  = 10;          % [ug cm-2]     carotenoid content
leafbio.Cant = 1;           % [ug cm-2]     anthocyanin content
leafbio.Cdm  = 0.012;       % [g cm-2]      dry matter content
leafbio.Cp   = 0;           % [g cm-2]      proteins (PROSPECT-PRO)
leafbio.Cbc  = 0;           % [g cm-2]      carbon-based constituents (PROSPECT-PRO)
leafbio.Cw   = 0.009;       % [cm]          equivalent water thickness
leafbio.Cs   = 0;           % [0-1]         senescent material fraction
leafbio.N    = 1.5;         % [-]           leaf structure parameter
leafbio.V2Z  = 0;           % [0-1]         violaxanthin -> zeaxanthin conversion
leafbio.fqe  = 0.01;        % [-]           fluorescence quantum efficiency (PSI+PSII, at fo0)

% biochemical parameters
leafbio.Type           = 'C3';     % [-]                 photosynthetic pathway
leafbio.Vcmax25        = 60;       % [umol CO2 m-2 s-1]  maximum carboxylation capacity at 25 oC
leafbio.BallBerrySlope = 8;        % [-]                 Ball-Berry slope m
leafbio.BallBerry0     = 0.01;     % [mol m-2 s-1]       Ball-Berry intercept b
leafbio.RdPerVcmax25   = 0.015;    % [-]                 dark respiration as fraction of Vcmax25
leafbio.stressfactor   = 1;        % [0-1]               reduces Vcmax and Rd
leafbio.Kn0            = 2.48;     % [-]                 NPQ rate constant at full light saturation
leafbio.Knalpha        = 2.83;     % [-]                 NPQ curvature parameter
leafbio.Knbeta         = 0.114;    % [-]                 NPQ curvature parameter
options.apply_T_corr   = 1;        % [0/1]               temperature correction of Vcmax, Rd, Kc, Ko, Gamma*

% light and air
Rin      = 10:10:1000;      % [W m-2]         incoming shortwave radiation (400-2400 nm)
Rin_sel  = [50 200 500 1000];  % [W m-2]      levels shown as spectra and coloured points
meteo.Cs = 410;             % [ppm]           CO2 at the leaf surface
meteo.T  = 25;              % [oC]            leaf temperature
meteo.eb = 15;              % [hPa]           vapour pressure at the leaf surface
meteo.Oa = 209;             % [per mille]     O2 concentration
meteo.p  = 970;             % [hPa]           air pressure

%% 2. constants, spectral ranges, optical coefficients, light shape (do not edit)
constants   = define_constants;
spectral    = define_bands;
load(fullfile(scope_dir, 'input', 'fluspect_parameters', 'Optipar2021_ProspectPRO_CX.mat'))   % -> optipar
leafbio.TDP = define_temp_response_biochem;     % temperature response parameters (CLM4)
wlP   = spectral.wlP;       % [nm]          PROSPECT range, 400:1:2400
IPAR  = find(wlP >= 400 & wlP <= 700);
wlPAR = spectral.wlPAR;     % [nm]          PAR range, 400:1:700
wle   = (400:5:750)';       % [nm]          excitation wavelengths, hard-coded in fluspect_B_CX (not spectral.wlE)
wlf   = (640:4:850)';       % [nm]          emission wavelengths,   hard-coded in fluspect_B_CX (not spectral.wlF)
Tsun  = 5778;               % [K]           black-body temperature giving the spectral shape of the light
Esh   = Planck(wlP, Tsun);                  % [-]  irradiance shape
E1_   = Esh / (0.001*Sint(Esh, wlP));       % [mW m-2 nm-1] irradiance spectrum per W m-2 of Rin

%% 3. run
leafopt = fluspect_B_CX(spectral, leafbio, optipar);
aCab    = (1 - leafopt.refl(:) - leafopt.tran(:)) .* leafopt.kChlrel(:);
meteo.Q = Rin(:) * 1E6*0.001*Sint(e2phot(wlPAR*1E-9, aCab(IPAR).*E1_(IPAR), constants), wlPAR);  % [umol m-2 s-1] aPAR by Cab

bc  = biochemical(leafbio, meteo, options, constants, 1);
E1e = interp1(wlP, E1_, wle);                            % [mW m-2 nm-1] at excitation wavelengths, per W m-2
Fb  = (leafopt.Mb * E1e) * (Rin(:) .* bc.eta(:))';       % [mW m-2 nm-1]  backward (illuminated side)
Ff  = (leafopt.Mf * E1e) * (Rin(:) .* bc.eta(:))';       % [mW m-2 nm-1]  forward  (other side)

% SIF yield: fluorescence photons leaving both sides per photon absorbed by chlorophyll
Fphot    = 1E6*0.001*Sint(e2phot(wlf*1E-9, Fb + Ff, constants), wlf);   % [umol m-2 s-1]
SIFyield = Fphot(:) ./ meteo.Q;

%% 4. plot
[~, iS] = min(abs(Rin(:) - Rin_sel), [], 1);
cols = lines(numel(iS));
lgd  = strcat("R_{in} = ", string(Rin(iS)));
pt   = @(y, k) plot(meteo.Q(iS(k)), y(iS(k)), 'o', 'MarkerSize', 10, 'MarkerFaceColor', cols(k,:), 'MarkerEdgeColor', 'k');

figure(1), clf, set(gcf, 'Position', [100 100 1300 750])
subplot(221), hold on
for k = 1:numel(iS), plot(wlf, Fb(:,iS(k)), 'Color', cols(k,:), 'LineWidth', 1.5), end
xlabel('wavelength (nm)'), ylabel('F_b (mW m^{-2} nm^{-1})'), title('backward'), legend(lgd), box on
subplot(222), hold on
for k = 1:numel(iS), plot(wlf, Ff(:,iS(k)), 'Color', cols(k,:), 'LineWidth', 1.5), end
xlabel('wavelength (nm)'), ylabel('F_f (mW m^{-2} nm^{-1})'), title('forward'), box on

subplot(234), hold on
plot(meteo.Q, bc.ps, 'k', 'LineWidth', 1)
for k = 1:numel(iS), pt(bc.ps, k); end
xlabel('aPAR_{Cab} (\mumol m^{-2} s^{-1})'), ylabel({'\Phi_P = \Phi_{P,0} \cdot J_a / J_e', '\Phi_{P,0} = K_P / (K_F + K_D + K_P)'}), title('PSII photochemical yield'), box on

subplot(235), hold on
plot(meteo.Q, bc.eta, 'k', 'LineWidth', 1)
for k = 1:numel(iS), pt(bc.eta, k); end
xlabel('aPAR_{Cab} (\mumol m^{-2} s^{-1})'), ylabel('\eta = F_s / F_{o,0}'), title('PSII fluorescence yield (relative)'), box on

subplot(236), hold on
h1 = plot(meteo.Q, leafbio.fqe*bc.eta, 'k--', 'LineWidth', 1);
h2 = plot(meteo.Q, SIFyield, 'k', 'LineWidth', 1);
for k = 1:numel(iS), pt(SIFyield, k); end
xlabel('aPAR_{Cab} (\mumol m^{-2} s^{-1})'), ylabel('\Phi_F (photons / aPAR_{Cab} photons)'), title('fluorescence yield'), box on
legend([h1 h2], '\Phi_F emitted = fqe \cdot \eta', '\Phi_F leaving the leaf (SIF yield)', 'Location', 'northeast')

set(findall(gcf, 'type', 'axes'), 'FontSize', 12)
