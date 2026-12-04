%% t2. Leaf photosynthesis (biochemical.m) driven by light absorbed by chlorophyll
% Absorbed PAR = incident PAR x absorptance (1 - rho - tau) x chlorophyll share of absorption.
% Make either PPFD or Ca a vector (or both, same length).

clear, close all
scope_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..');
addpath(genpath(fullfile(scope_dir, 'src')))

%% 1. editable inputs
% leaf optical parameters (they set how much light is absorbed)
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
leafbio.fqe  = 0;           % [-]           fluorescence not needed here

% biochemical parameters
leafbio.Type           = 'C3';     % [-]                 photosynthetic pathway, 'C3' or 'C4'
leafbio.Vcmax25        = 60;       % [umol CO2 m-2 s-1]  maximum carboxylation capacity at 25 oC
leafbio.BallBerrySlope = 8;        % [-]                 Ball-Berry slope m
leafbio.BallBerry0     = 0.01;     % [mol m-2 s-1]       Ball-Berry intercept b; 0 = fixed Ci/Ca, no iteration
leafbio.RdPerVcmax25   = 0.015;    % [-]                 dark respiration as fraction of Vcmax25
leafbio.stressfactor   = 1;        % [0-1]               reduces Vcmax and Rd (1 = no stress)
leafbio.Kn0            = 2.48;     % [-]                 NPQ rate constant at full light saturation
leafbio.Knalpha        = 2.83;     % [-]                 NPQ curvature parameter
leafbio.Knbeta         = 0.114;    % [-]                 NPQ curvature parameter
options.apply_T_corr   = 1;        % [0/1]               temperature correction of Vcmax, Rd, Kc, Ko, Gamma*

% light and air at the leaf surface: choose which one is the vector
PPFD = [0 50 100 200 400 700 1000 1500 2000];  % [umol m-2 s-1]  incident PAR photons (400-700 nm); light response
Ca   = 410;                 % [ppm]           CO2 at the leaf surface
% PPFD = 1500;              %                 CO2 response
% Ca   = [50 100 200 300 400 600 800 1000 1500];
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
Tsun  = 5778;               % [K]           black-body temperature giving the spectral shape of the light
Esh   = Planck(wlP, Tsun);  % [-]           irradiance shape, any scale
nphot = @(E) Sint(e2phot(wlPAR*1E-9, E, constants), wlPAR);   % photons in PAR, same scale as E

%% 3. run
leafopt = fluspect_B_CX(spectral, leafbio, optipar);
aL   = 1 - leafopt.refl(:) - leafopt.tran(:);      % leaf absorptance
aCab = aL .* leafopt.kChlrel(:);                   % part absorbed by chlorophyll
fPAR    = nphot(aL(IPAR)  .*Esh(IPAR)) / nphot(Esh(IPAR));   % absorbed / incident PAR photons
fPARCab = nphot(aCab(IPAR).*Esh(IPAR)) / nphot(Esh(IPAR));   % ... by chlorophyll only

n        = max(numel(PPFD), numel(Ca));
meteo.Q  = fPARCab * PPFD(:) .* ones(n,1);   % [umol m-2 s-1]  PAR absorbed by chlorophyll
meteo.Cs = Ca(:) .* ones(n,1);

bc = biochemical(leafbio, meteo, options, constants, 1);

%% 4. plot
figure(1), clf, set(gcf, 'Position', [100 100 1300 400])
subplot(131)
plot(wlP, aL, 'k', wlP, aCab, 'g', 'LineWidth', 1.5)
set(gca, 'XLim', [400 750], 'YLim', [0 1])
xlabel('wavelength (nm)'), ylabel('absorptance')
legend(sprintf('1 - \\rho - \\tau  (fPAR = %.2f)', fPAR), ...
       sprintf('by chlorophyll  (fPAR_{Cab} = %.2f)', fPARCab), 'Location', 'southwest')

subplot(132)
plot(meteo.Q, bc.A, 'ko-', 'LineWidth', 0.5, 'MarkerSize', 8)
xlabel('aPAR_{Cab} (\mumol m^{-2} s^{-1})'), ylabel('A (\mumol m^{-2} s^{-1})'), title('Light response')

subplot(133)
plot(bc.Ci, bc.A, 'ko-', 'LineWidth', 0.5, 'MarkerSize', 8)
xlabel('C_i (ppm)'), ylabel('A (\mumol m^{-2} s^{-1})'), title('CO_2 response')

set(findall(gcf, 'type', 'axes'), 'FontSize', 12)
