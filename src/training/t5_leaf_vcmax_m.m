%% t5. Influence of Vcmax25 and the Ball-Berry slope m on net photosynthesis and transpiration
% Same leaf energy balance as t4 (leaf temperature is solved, not prescribed),
% repeated for three values of Vcmax25 and three values of m.

clear, close all
scope_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..');
addpath(genpath(fullfile(scope_dir, 'src')))

%% 1. editable inputs
Vcmax_vals = [30 60 90];    % [umol CO2 m-2 s-1]  Vcmax25 values to compare
m_vals     = [4 8 12];      % [-]                 Ball-Berry slopes to compare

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
leafbio.fqe  = 0;           % [-]           fluorescence not needed here
leafbio.rho_thermal = 0.01; % [-]           thermal reflectance
leafbio.tau_thermal = 0.01; % [-]           thermal transmittance

% biochemical parameters (Vcmax25 and m are overwritten by the values above)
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
Rin     = 0:100:1000;       % [W m-2]       incoming shortwave radiation (400-2400 nm)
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
wlP   = spectral.wlP;       % [nm]          PROSPECT range, 400:1:2400
IPAR  = find(wlP >= 400 & wlP <= 700);
wlPAR = spectral.wlPAR;     % [nm]          PAR range, 400:1:700
Tsun  = 5778;               % [K]           black-body temperature giving the spectral shape of the light
Esh   = Planck(wlP, Tsun);                  % [-]  irradiance shape
E1_   = Esh / (0.001*Sint(Esh, wlP));       % [mW m-2 nm-1] irradiance spectrum per W m-2 of Rin
met.emis   = 1 - leafbio.rho_thermal - leafbio.tau_thermal;   % [-]   thermal emissivity
met.rb     = 70 * sqrt(w/u);                                  % [s m-1] leaf boundary-layer resistance
met.e_to_q = constants.MH2O/constants.Mair./met.p;            % [-]   vapour pressure to specific humidity, as in ebal.m
met.es_fun = @(T) 6.107*10.^(7.5.*T./(237.3+T));              % saturated vapour pressure, as in ebal.m
met.s_fun  = @(es, T) es*2.3026*7.5*237.3./(237.3+T).^2;      % its slope, as in ebal.m

%% 3. run
% absorbed shortwave and absorbed PAR (leaf optics do not change between runs)
leafopt = fluspect_B_CX(spectral, leafbio, optipar);
aL   = 1 - leafopt.refl(:) - leafopt.tran(:);
aCab = aL .* leafopt.kChlrel(:);
met.Rn_sw = Rin(:) * 0.001*Sint(aL.*E1_, wlP);                                                 % [W m-2]
met.Q     = Rin(:) * 1E6*0.001*Sint(e2phot(wlPAR*1E-9, aCab(IPAR).*E1_(IPAR), constants), wlPAR); % [umol m-2 s-1]

[A_v, lE_v] = deal(nan(numel(Rin), numel(Vcmax_vals)));
for k = 1:numel(Vcmax_vals)
    lb = leafbio;  lb.Vcmax25 = Vcmax_vals(k);
    [A_v(:,k), lE_v(:,k)] = leaf_ebal(lb, options, constants, met);
end
[A_m, lE_m] = deal(nan(numel(Rin), numel(m_vals)));
for k = 1:numel(m_vals)
    lb = leafbio;  lb.BallBerrySlope = m_vals(k);
    [A_m(:,k), lE_m(:,k)] = leaf_ebal(lb, options, constants, met);
end

%% 4. plot
mk = {'o-', 'LineWidth', 0.5, 'MarkerSize', 8};
figure(1), clf, set(gcf, 'Position', [100 100 1000 750])
subplot(221), plot(Rin, A_v, mk{:}), ylabel('A_n (\mumol m^{-2} s^{-1})')
title('V_{cmax25}'), legend(strcat("V_{cmax25} = ", string(Vcmax_vals)), 'Location', 'northwest')
subplot(223), plot(Rin, lE_v, mk{:}), ylabel('\lambdaE (W m^{-2})'), xlabel('R_{in} (W m^{-2})')
subplot(222), plot(Rin, A_m, mk{:})
title('Ball-Berry slope m'), legend(strcat("m = ", string(m_vals)), 'Location', 'northwest')
subplot(224), plot(Rin, lE_m, mk{:}), xlabel('R_{in} (W m^{-2})')
set(findall(gcf, 'type', 'axes'), 'FontSize', 12)

%% leaf energy balance (as in t4 and ebal.m)
function [A, lE] = leaf_ebal(leafbio, options, constants, met)
n  = numel(met.Q);
Tc = (met.Ta + 0.3)*ones(n,1);  ec = met.ea*ones(n,1);  Cc = met.Ca*ones(n,1);
meteo.Q = met.Q;  meteo.Oa = met.Oa;  meteo.p = met.p;
Wc = 1;
for it = 1:100
    meteo.T = Tc;  meteo.eb = ec;  meteo.Cs = Cc;
    bc = biochemical(leafbio, meteo, options, constants, 1);
    Rn = met.Rn_sw + met.emis*(met.Rli - constants.sigmaSB*(Tc + constants.C2K).^4);
    [lE, H, ec, Cc, lambda, s] = heatfluxes(met.rb, bc.rcw, Tc, met.ea, met.Ta, met.e_to_q, met.Ca, bc.Ci, constants, met.es_fun, met.s_fun);
    EB = Rn - lE - H;
    if max(abs(EB)) < 0.1, break, end
    if it == 10, Wc = 0.8; end
    if it == 20, Wc = 0.6; end
    Tc = Tc + Wc*EB ./ (constants.rhoa*constants.cp/met.rb + constants.rhoa*lambda.*met.e_to_q.*s./(met.rb + bc.rcw) ...
                        + 4*met.emis*constants.sigmaSB*(Tc + constants.C2K).^3);
end
if max(abs(EB)) >= 0.1, warning('energy balance not closed: max error %.2f W m-2', max(abs(EB))), end
A = bc.A;
end
