function [rf_before, rf_after, t] = make_rf_and_delay(f0,delay1_um,delay2_um)

% harcoded variables
c = 1540;              % Sound speed (m/s)
fs = 10.*f0;           % Sampling frequency (Hz) - 10 samples per wavelength
dt = 1/fs;

t_max = 25e-6;         % Total time window (100 us)
t = 0:dt:t_max;

delay1 = delay1_um.*1e-6/2;
delay2 = delay2_um.*1e-6/2;

ts  = 1/fs;
bw  = .2; % bandwidth of transducer
bwr = -3;
tpe = -100;
tc  = gauspuls('cutoff',f0,bw,bwr,tpe);
tt  = -tc:ts:tc;
pulse = gauspuls(tt,f0,bw);

% Scatterer positions (initial)
z1 = 0.5e-2;
z2 = 0.8e-2;

amp1 = 1.0;
amp2 = 0.6;

% Function to generate RF signal
rf_signal = @(z1,z2) ...
    amp1 * interp1(tt, pulse, t - 2*z1/c, 'linear', 0) + ...
    amp2 * interp1(tt, pulse, t - 2*z2/c, 'linear', 0);

%  Original RF signal
rf_before = rf_signal(z1, z2);

z1_shifted = z1 + delay1;
z2_shifted = z2 + delay2;

% Shifted RF signal
rf_after = rf_signal(z1_shifted, z2_shifted);