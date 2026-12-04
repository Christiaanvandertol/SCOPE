%% t1. Leaf reflectance and transmittance (Fluspect, PROSPECT-PRO coefficients)
% Leaf optics depend only on leaf composition: no light, no weather.
% Right panel: apparent reflectance = reflectance + fluorescence / irradiance.
% It needs the spectral shape of the light (not its level) and assumes eta = 1,
% i.e. fluorescence at the dark-adapted yield fqe, without biochemical.m (see t3 for eta).

clear, close all
scope_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..');
addpath(genpath(fullfile(scope_dir, 'src')))

%% 1. editable inputs
leafbio.Cab  = 40;          % [ug cm-2]     chlorophyll a+b content
leafbio.Cca  = 10;          % [ug cm-2]     carotenoid content
leafbio.Cant = 1;           % [ug cm-2]     anthocyanin content
leafbio.Cdm  = 0.012;       % [g cm-2]      dry matter content (set 0 when Cp, Cbc are used)
leafbio.Cp   = 0;           % [g cm-2]      proteins (PROSPECT-PRO; Cdm = Cp + Cbc)
leafbio.Cbc  = 0;           % [g cm-2]      carbon-based constituents (PROSPECT-PRO)
leafbio.Cw   = 0.009;       % [cm]          equivalent water thickness
leafbio.Cs   = 0;           % [0-1]         senescent material fraction (brown pigments)
leafbio.N    = 1.5;         % [-]           leaf structure parameter (number of layers), 1-3
leafbio.V2Z  = 0;           % [0-1]         violaxanthin -> zeaxanthin conversion (PRI); -999 = old single Kca
leafbio.fqe  = 0;           % [-]           fluorescence quantum efficiency; 0 skips the fluorescence part
fqe_vals     = [0.005 0.01 0.02];  % [-]    fqe values for the apparent reflectance (right panel)

%% 2. spectral ranges, optical coefficients, light shape (do not edit)
spectral = define_bands;
load(fullfile(scope_dir, 'input', 'fluspect_parameters', 'Optipar2021_ProspectPRO_CX.mat'))   % -> optipar
wlP  = spectral.wlP;        % [nm]          PROSPECT range, 400:1:2400
wle  = (400:5:750)';        % [nm]          excitation wavelengths, hard-coded in fluspect_B_CX (not spectral.wlE)
wlf  = (640:4:850)';        % [nm]          emission wavelengths,   hard-coded in fluspect_B_CX (not spectral.wlF)
Tsun = 5778;                % [K]           black-body temperature giving the spectral shape of the light
Esh  = Planck(wlP, Tsun);   % [-]           irradiance shape, any scale

%% 3. run
leafopt = fluspect_B_CX(spectral, leafbio, optipar);
refl = leafopt.refl(:);
tran = leafopt.tran(:);

% apparent reflectance, eta = 1, for several fqe
Rapp = nan(numel(wlf), numel(fqe_vals));
for k = 1:numel(fqe_vals)
    lb = leafbio;  lb.fqe = fqe_vals(k);
    lo = fluspect_B_CX(spectral, lb, optipar);
    Fb = lo.Mb * interp1(wlP, Esh, wle);                    % backward fluorescence, same scale as Esh
    Rapp(:,k) = interp1(wlP, refl, wlf) + Fb ./ interp1(wlP, Esh, wlf);
end

%% 4. plot
cR = [0 0.45 0.74];  cT = [0.85 0.33 0.10];  cA = [0.47 0.67 0.19];

figure(1), clf, set(gcf, 'Position', [100 100 1200 420])
subplot(121), hold on
fill([wlP; flipud(wlP)], [refl; flipud(1 - tran)], cA, 'FaceAlpha', 0.3, 'EdgeColor', 'none')
plot(wlP, refl, 'Color', cR, 'LineWidth', 1.5)
plot(wlP, 1 - tran, 'Color', cT, 'LineWidth', 1.5)
set(gca, 'YLim', [0 1], 'XLim', [400 2400])
xlabel('wavelength (nm)'), ylabel('\rho,  1 - \tau'), box on
legend('absorptance 1 - \rho - \tau', 'reflectance \rho', '1 - transmittance \tau', 'Location', 'east')

subplot(122), hold on
plot(wlP, refl, 'Color', cR, 'LineWidth', 1.5)
plot(wlf, Rapp, 'LineWidth', 1.5)
set(gca, 'XLim', [640 850])
xlabel('wavelength (nm)'), ylabel('reflectance'), box on
legend(['reflectance \rho', strcat("apparent, fqe = ", string(fqe_vals))], 'Location', 'southeast')
title('apparent reflectance (\eta = 1)')

set(findall(gcf, 'type', 'axes'), 'FontSize', 12)
