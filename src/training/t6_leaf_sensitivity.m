%% t6. Sensitivity of a leaf to Cab and Cw: reflectance, SIF, photosynthesis, temperature, conductance
% For each value the full leaf is solved: Fluspect -> absorbed light -> energy balance
% (leaf temperature, biochemical.m, heatfluxes.m as in t4) -> fluorescence spectra (as in t3).
% One parameter is changed at a time; all others stay at the values below.

clear, close all
scope_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..');
addpath(genpath(fullfile(scope_dir, 'src')))

%% 1. editable inputs
Cab_vals = [10 20 40 60 80];               % [ug cm-2]  chlorophyll values to compare
Cw_vals  = [0.002 0.005 0.01 0.02 0.04];   % [cm]       water thickness values to compare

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
leafbio.rho_thermal = 0.01; % [-]           thermal reflectance
leafbio.tau_thermal = 0.01; % [-]           thermal transmittance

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

% weather and leaf size
met.Rin = 800;              % [W m-2]       incoming shortwave radiation (400-2400 nm)
met.Rli = 300;              % [W m-2]       incoming longwave radiation
met.Ta  = 20;               % [oC]          air temperature
met.ea  = 15;               % [hPa]         air vapour pressure
met.Ca  = 410;              % [ppm]         air CO2
met.Oa  = 209;              % [per mille]   air O2
met.p   = 970;              % [hPa]         air pressure
u       = 2;                % [m s-1]       wind speed at the leaf
w       = 0.1;              % [m]           leaf width

%% 2. constants, spectral ranges, optical coefficients, light shape, model functions (do not edit)
constants   = define_constants;
spectral    = define_bands;
load(fullfile(scope_dir, 'input', 'fluspect_parameters', 'Optipar2021_ProspectPRO_CX.mat'))   % -> optipar
leafbio.TDP = define_temp_response_biochem;     % temperature response parameters (CLM4)
fx.wlP   = spectral.wlP;    % [nm]          PROSPECT range, 400:1:2400
fx.IPAR  = find(fx.wlP >= 400 & fx.wlP <= 700);
fx.wlPAR = spectral.wlPAR;  % [nm]          PAR range, 400:1:700
fx.wle   = (400:5:750)';    % [nm]          excitation wavelengths, hard-coded in fluspect_B_CX (not spectral.wlE)
fx.wlf   = (640:4:850)';    % [nm]          emission wavelengths,   hard-coded in fluspect_B_CX (not spectral.wlF)
Tsun     = 5778;            % [K]           black-body temperature giving the spectral shape of the light
Esh      = Planck(fx.wlP, Tsun);                 % [-]  irradiance shape
fx.E1_   = Esh / (0.001*Sint(Esh, fx.wlP));      % [mW m-2 nm-1] irradiance spectrum per W m-2 of Rin
met.rb     = 70 * sqrt(w/u);                             % [s m-1] leaf boundary-layer resistance
met.e_to_q = constants.MH2O/constants.Mair./met.p;       % [-]   vapour pressure to specific humidity, as in ebal.m
met.es_fun = @(T) 6.107*10.^(7.5.*T./(237.3+T));         % saturated vapour pressure, as in ebal.m
met.s_fun  = @(es, T) es*2.3026*7.5*237.3./(237.3+T).^2; % its slope, as in ebal.m

%% 3. run
for k = 1:numel(Cab_vals)
    lb = leafbio;  lb.Cab = Cab_vals(k);
    oCab(k) = run_leaf(lb, options, constants, spectral, optipar, fx, met); %#ok<SAGROW>
end
for k = 1:numel(Cw_vals)
    lb = leafbio;  lb.Cw = Cw_vals(k);
    oCw(k) = run_leaf(lb, options, constants, spectral, optipar, fx, met); %#ok<SAGROW>
end

%% 4. plot (same y-axis limits for Cab and Cw)
f  = {'Q', 'PhiP', 'SIFyield', 'A', 'dT', 'gs'};
yl = cell(1, numel(f));
for j = 1:numel(f)
    y   = [[oCab.(f{j})], [oCw.(f{j})]];
    pad = 0.05 * max(max(y) - min(y), 0.01*abs(max(y)) + eps);
    yl{j} = [min(y) - pad, max(y) + pad];
end
yl{end+1} = [0, 1.05*max([[oCab.Fb], [oCw.Fb]], [], 'all')];   % SIF spectra

plot_sens(1, oCab, Cab_vals, 'C_{ab}', '\mug cm^{-2}', fx, met, f, yl)
plot_sens(2, oCw,  Cw_vals,  'C_w',    'cm',           fx, met, f, yl)


%% ---------- local functions ----------
function o = run_leaf(leafbio, options, constants, spectral, optipar, fx, met)
% leaf optics and absorbed radiation
leafopt = fluspect_B_CX(spectral, leafbio, optipar);
aL    = 1 - leafopt.refl(:) - leafopt.tran(:);
aCab  = aL .* leafopt.kChlrel(:);
Rn_sw = met.Rin * 0.001*Sint(aL.*fx.E1_, fx.wlP);                                                  % [W m-2]
Q     = met.Rin * 1E6*0.001*Sint(e2phot(fx.wlPAR*1E-9, aCab(fx.IPAR).*fx.E1_(fx.IPAR), constants), fx.wlPAR); % [umol m-2 s-1]
emis  = 1 - leafbio.rho_thermal - leafbio.tau_thermal;

% energy balance (as in t4 and ebal.m)
Tc = met.Ta + 0.3;  ec = met.ea;  Cc = met.Ca;
meteo.Q = Q;  meteo.Oa = met.Oa;  meteo.p = met.p;
Wc = 1;
for it = 1:100
    meteo.T = Tc;  meteo.eb = ec;  meteo.Cs = Cc;
    bc = biochemical(leafbio, meteo, options, constants, 1);
    Rn = Rn_sw + emis*(met.Rli - constants.sigmaSB*(Tc + constants.C2K).^4);
    [lE, H, ec, Cc, lambda, s] = heatfluxes(met.rb, bc.rcw, Tc, met.ea, met.Ta, met.e_to_q, met.Ca, bc.Ci, constants, met.es_fun, met.s_fun);
    EB = Rn - lE - H;
    if abs(EB) < 0.1, break, end
    if it == 10, Wc = 0.8; end
    if it == 20, Wc = 0.6; end
    Tc = Tc + Wc*EB ./ (constants.rhoa*constants.cp/met.rb + constants.rhoa*lambda.*met.e_to_q.*s./(met.rb + bc.rcw) ...
                        + 4*emis*constants.sigmaSB*(Tc + constants.C2K).^3);
end
if abs(EB) >= 0.1, warning('energy balance not closed: error %.2f W m-2', EB), end

% fluorescence (as in t3)
E  = met.Rin * interp1(fx.wlP, fx.E1_, fx.wle);           % [mW m-2 nm-1] at excitation wavelengths
Fb = bc.eta * leafopt.Mb * E;                             % [mW m-2 nm-1] backward
Ff = bc.eta * leafopt.Mf * E;                             % [mW m-2 nm-1] forward
Fphot = 1E6*0.001*Sint(e2phot(fx.wlf*1E-9, Fb + Ff, constants), fx.wlf);   % [umol m-2 s-1]

% outputs
o.refl     = leafopt.refl(:);
o.Fb       = Fb;
o.Q        = Q;             % [umol m-2 s-1]  PAR absorbed by chlorophyll
o.PhiP     = bc.ps;         % [-]             PSII photochemical yield
o.SIFyield = Fphot / Q;     % [-]             SIF photons leaving the leaf per aPAR_Cab photon
o.A        = bc.A;          % [umol m-2 s-1]  net photosynthesis
o.dT       = Tc - met.Ta;   % [K]             leaf - air temperature
o.gs       = bc.gs;         % [mol m-2 s-1]   stomatal conductance
end

function plot_sens(fig, o, vals, name, unit, fx, met, f, yl)
cols = lines(numel(vals));
lgd  = strcat(name, " = ", string(vals));
xl   = sprintf('%s (%s)', name, unit);

figure(fig), clf, set(gcf, 'Position', [50 50 1500 650])
subplot(241), hold on
for k = 1:numel(vals), plot(fx.wlP, o(k).refl, 'Color', cols(k,:), 'LineWidth', 1.5), end
set(gca, 'XLim', [400 2400], 'YLim', [0 0.6]), box on
xlabel('wavelength (nm)'), ylabel('reflectance \rho'), legend(lgd, 'Location', 'northeast')

subplot(242), hold on
for k = 1:numel(vals), plot(fx.wlf, o(k).Fb, 'Color', cols(k,:), 'LineWidth', 1.5), end
set(gca, 'YLim', yl{end}), box on, xlabel('wavelength (nm)'), ylabel('F_b (mW m^{-2} nm^{-1})'), title('backward SIF')

lab = {'aPAR_{Cab} (\mumol m^{-2} s^{-1})', '\Phi_P (-)', 'SIF yield (-)', ...
       'A_n (\mumol m^{-2} s^{-1})', 'T_c - T_a (K)', 'g_s (mol m^{-2} s^{-1})'};
for j = 1:numel(f)
    subplot(2, 4, 2 + j), hold on
    y = [o.(f{j})];
    plot(vals, y, 'k-', 'LineWidth', 0.5)
    for k = 1:numel(vals)
        plot(vals(k), y(k), 'o', 'MarkerSize', 10, 'MarkerFaceColor', cols(k,:), 'MarkerEdgeColor', 'k')
    end
    set(gca, 'YLim', yl{j}), box on, xlabel(xl), ylabel(lab{j})
end
sgtitle(sprintf('Sensitivity to %s  (R_{in} = %g W m^{-2}, T_a = %g ^oC)', name, met.Rin, met.Ta))
set(findall(gcf, 'type', 'axes'), 'FontSize', 11)
end
