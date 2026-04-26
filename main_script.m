clc;clear;close all;

% UITC 2026 Workshop
% Motion tracking algorithms in SWEI
% Written and presented by: Shruthi Srinivasan 04/21/2026

! input_data_dir = pwd; % CHANGE ME to path where input data files are stored
% make this a char and not a string

%% 1D RF trace
% of a single imaging pulse reflecting off of 2 scatterers, before and
% after they've moved

f_demod     = 5.2e6;
delay1_um   = 300; % these shifts are not realistic it's just to see qualitative differences
delay2_um   = 150;
[rf_before, rf_after, rf_t] = make_rf_and_delay(f_demod,delay1_um,delay2_um);

% Plot the RF trace before and after a shift due to particle displacement
fig = figure(1);fig.Position = [404,415,749,276];
plot(rf_t*1e6, rf_before, 'linewidth', 1.2);hold on;
plot(rf_t*1e6, rf_after,'linewidth', 1.2);hold off;
title('RF signal before/after motion');
xlabel('Time (µs)');xlim([0 12])
ylabel('Normalized RF Amplitude');
legend('Original RF trace', 'Shifted Trace', 'location', 'northwest')
set(gca,'fontsize',11,'fontname','pt sans');set(gcf,'color','w');

%%%%%%%%%% we can demodulate this signal to get real and imag components!
fs = 1/(mean(diff(rf_t)));
downsample_factor = 2;

[real_component, imag_component, iq_t] = rf_demod(rf_before',rf_t,fs, ...
    f_demod,downsample_factor);

fig = figure(2);fig.Position = [0,0,630,600];
subplot(2,1,1);
plot(rf_t*1e6, rf_before, 'r','linewidth', 1.2)
xlabel('Time (s)');xlim([0 12]);ylabel('RF Trace');title('Original RF Signal');
set(gca,'fontsize',11,'fontname','pt sans');

subplot(2,1,2);
plot(iq_t*1e6, real_component, 'k', 'linewidth', 1.2);hold on;
plot(iq_t*1e6, imag_component, 'b', 'linewidth', 1.2)
xlabel('Time (µs)');xlim([0 12]);ylabel('I and Q Components');legend('I','Q', 'location', 'northwest');
set(gca,'fontsize',11,'fontname','pt sans');set(gcf,'color','w');

%% 2D RF data -> IQ

%%%%%%%%%% and this can be applied to ultrasound RF datasets
fname_path = fullfile(input_data_dir, 'homogeneous_rf.mat');

% this dataset is sampled at 4 samples/wavelength
loaded_rf   = load(fname_path);
rf_data     = loaded_rf.rf_data;
f_c         = loaded_rf.f_c;
f_demod     = f_c;
c           = 1540;
fs          = c/(2*mean(diff(loaded_rf.axial)));
downsample_factor = 4;

% this is a "quick and dirty" time vector to input into demodulation
fast_timevec = (0:size(rf_data,1)-1) .* (1/fs);

[I_signal, Q_signal, t_IQ] = rf_demod(rf_data,fast_timevec,fs, ...
    f_demod,downsample_factor);

iq_data_testout = I_signal + 1j.*Q_signal;

% RF data -> IQ data -> magnitude of IQ = envelope
% information used in B-mode images!
demodfig = figure(3);demodfig.Position = [100,350,1300,400];
latplot = loaded_rf.lat.*1000;
axplot = loaded_rf.axial.*1000;
subplot(1,3,1);
imagesc(latplot,axplot,squeeze(rf_data(:,:,40)));
xlabel('Lateral Position (mm)');ylabel('Axial Position (mm)');title('RF Data'); axis image
set(gca,'fontsize',11,'fontname','pt sans');

subplot(1,3,2);
imagesc(latplot,axplot(1:downsample_factor:end),squeeze(abs(iq_data_testout(:,:,40))));
xlabel('Lateral Position (mm)');ylabel('Axial Position (mm)');title('Magnitude of IQ Data (envelope)'); axis image
set(gca,'fontsize',11,'fontname','pt sans');

ax1 = subplot(1,3,3);
normiq = abs(iq_data_testout(:,:,40))./max(abs(iq_data_testout(:,:,40)),[],'all','omitnan');
imagesc(latplot,axplot(1:downsample_factor:end),squeeze(20.*log10(normiq)));
xlabel('Lateral Position (mm)');ylabel('Axial Position (mm)');title('Log-compressed IQ Data');
axis image; c = colorbar();c.Label.String='dB';c.Position = [0.92,0.22,0.015,0.62];colormap(ax1,'gray');clim([-20 0])
set(gca,'fontsize',11,'fontname','pt sans');set(gcf,'color','w');

%% IQ phase-shift estimators
close all

% choose kernel size and reference scheme here
kernel_wl  = 3;
ref_flag   = 'progref'; %'fixedref';

% load IQ or RF data from available sample datasets
fname_path = fullfile(input_data_dir, 'homogeneous_iq.mat');

% load data and unpack parameters
loaded_iq   = load(fname_path);
iq_data     = loaded_iq.iq_real + 1j.*loaded_iq.iq_imag;
T           = loaded_iq.t;
axial       = loaded_iq.axial;
f_c         = loaded_iq.f_c;
c           = 1540;

% feed IQ data into kasai phase shift estimation
[disp_data, vel_data] = kasai_algorithm(iq_data,axial,T,kernel_wl,f_c,c,ref_flag);
fig = figure(4);fig.Position = [0,0,1020,400];
plot_partvelanddisp(disp_data,vel_data,loaded_iq.lat,axial,T);

% feed IQ data into loupas phase shift estimation
[disp_data, vel_data] = loupas_algorithm(iq_data,axial,T,kernel_wl,f_c,c,ref_flag);
fig = figure(5);fig.Position = [0,0,1020,400];
plot_partvelanddisp(disp_data,vel_data,loaded_iq.lat,axial,T);

%% investigate effect of kernel size in motion estimation

fname_path = fullfile(input_data_dir, 'homogeneous_iq.mat');

% load data and unpack parameters
loaded_iq   = load(fname_path);
iq_data     = loaded_iq.iq_real + 1j.*loaded_iq.iq_imag;
T           = loaded_iq.t;
axial       = loaded_iq.axial;
f_c         = loaded_iq.f_c;
c           = 1540;

% we will use Kasai to evaluate qualitatively the effect of kernel size
ref_flag = 'progref'; %'fixedref'

% choose kernel sizes to test (defined in wavelengths)
kernel_wl_test = [3 6 10 12];
% kernel_wl_test = [3 6 12 50];

lambda = c/f_c;
fprintf(['Kernel sizes = \n' num2str(kernel_wl_test.*lambda.*1000,'%2.1f mm\n') '\n']);

% define lateral positions of interest
% latmm_toplot = -1.*[5 10 15]; % mm
latmm_toplot = [0 5 15]; % mm, use this for lesion data

ilatmm_toplot = zeros(1,length(latmm_toplot));
for i = 1:length(latmm_toplot)
    ilatmm_toplot(i) = find(loaded_iq.lat.*1000 > latmm_toplot(i),1,'first');
end

% define axial depth of interest
axmm_toplot = 20; % mm
iax_toplot = find(axial>=axmm_toplot./1000,1,'first');

% display settings
kern_colors = lines(length(kernel_wl_test));

% store particle motion profiles
store_traces = zeros(length(kernel_wl_test),length(latmm_toplot),length(T));

% loop through kernel sizes and store relevant data at ax/lat positions
for i = 1:length(kernel_wl_test)
    [kdisp_data,kvel_data] = kasai_algorithm(iq_data,axial,T,kernel_wl_test(i),f_c,c,ref_flag);
    store_traces(i,:,:) = squeeze(kdisp_data(iax_toplot,ilatmm_toplot,:));
end

% plotting functions
figure(6);
legend_str = {};
for i = 1:length(kernel_wl_test)
    plot([NaN NaN],[NaN NaN],'-', 'linewidth', 1.3,'color',kern_colors(i,:));hold on;
    legend_str{end+1}=['kernelsize = ' num2str(kernel_wl_test(i)) '\lambda'];
end
plot([NaN NaN],[NaN NaN],'k', 'linestyle','-.','linewidth',1.3);
plot([NaN NaN],[NaN NaN],'k', 'linestyle','-','linewidth',1.3);
plot([NaN NaN],[NaN NaN],'k', 'linestyle','--','linewidth',1.3);
for i = 1:length(kernel_wl_test)
    plot(T.*1e3, squeeze(store_traces(i,1,:)), 'color', kern_colors(i,:), 'linestyle', '-.');
    plot(T.*1e3, squeeze(store_traces(i,2,:)), 'color', kern_colors(i,:), 'linestyle', '-');
    plot(T.*1e3, squeeze(store_traces(i,3,:)), 'color', kern_colors(i,:), 'linestyle', '--');
 
    hold on;ylim([-3 5]);
    xlabel('Time (ms)');ylabel('Particle Velocity (\mum/ms)');
    title('Effect of Kernel Size on SW profile');
end
legend_str =  [legend_str,{['Lat X = ' num2str(latmm_toplot(1)) ' mm'],['Lat X = ' num2str(latmm_toplot(2)) ' mm'],['Lat X = ' num2str(latmm_toplot(3)) ' mm']}];
legend(legend_str);
xlim([1,(T(end)*1e3)]);ylim([-3 8])
title('Particle Displacement Traces vs Kernel and Lateral Position');
xlabel('Time (ms)');ylabel('Particle Velocity (\mum/ms)');
set(gca,'fontsize',11,'fontname','pt sans');set(gcf,'color','w');

%% normalized cross correlation in 1D

kernel_wl  = 8;
search_wl  = 12;
ref_flag   = 'progref'; % or 'fixedref'

f_demod     = 5.2e6;
delay1_um   = 10;
delay2_um   = 15;
[rf_before, rf_after, rf_t] = make_rf_and_delay(f_demod,delay1_um,delay2_um);

% or give nxcorr a single trace to estimate cross correlation
nxcorr_1d(:,1,1) = rf_before;
nxcorr_1d(:,1,2) = rf_after;

T               = [0 1];
f_c             = f_demod;
c               = 1540;
lambda          = c/f_c;
interp_scale    = 8;
axial           = (rf_t).*c;

% feed RF data into normalized cross correlation
[partdisp, ~] = nxcorr_algorithm(nxcorr_1d,kernel_wl,search_wl,f_c,c,axial,T,interp_scale,ref_flag);

% threshold for unreasonably large displacements (phase wrapping -pi to pi)
partdisp(abs(partdisp)>=(lambda.*1e6/2)) = NaN;

% plot the output
figure(7);
subplot(2,1,1);
plot(axial.*1000, rf_before,'linewidth',1.2);hold on;
plot(axial.*1000, rf_after,'linewidth',1.2);
xlabel('Axial (mm)');ylabel('Estimated Shift (\mum)')
title('RF signal before/after motion');
legend('Original RF trace', 'Shifted Trace', 'location', 'northeast')

subplot(2,1,2)
axial_interp = interp1(axial, 1:(1/interp_scale):length(axial)); % re-interp axial for plotting
plot(axial_interp.*1000, movmean(squeeze(partdisp(:,1,1)),5),'k');
xlabel('Axial (mm)');ylabel('Estimated Displacement (\mum)')
title('Estimated 1D NxCorr');

%% normalized cross correlation in 2D (with multiple a-lines) (warning - takes a while)

kernel_wl  = 3;
search_wl  = 6;
ref_flag   = 'progref'; % or 'fixedref'

% load RF data from example datasets
fname_path = fullfile(input_data_dir, 'homogeneous_rf.mat');

loaded_rf   = load(fname_path);
rf_data     = loaded_rf.rf_data;
T           = loaded_rf.t;
axial       = loaded_rf.axial;
f_c         = loaded_rf.f_c;
c           = 1540;
interp_scale = 2;

% feed RF data into normalized cross correlation algorithm
[nxc_disp_data, nxc_vel_data] = nxcorr_algorithm(rf_data,kernel_wl,search_wl,f_c,c,axial,T,interp_scale,ref_flag);

fig = figure(8);fig.Position = [0,0,1020,400];
plot_partvelanddisp(nxc_disp_data,nxc_vel_data,loaded_rf.lat, axial, T);

%% calculation of jitter
close all

% for ARF-SWEI, easiest way to assess jitter is pm est in the "pre-push"
% frames (where there is no motion from shearwave)

% load IQ or RF data from example datasets
% fname_path = fullfile(input_data_dir, 'homogeneous_iq.mat');

loaded_iq   = load(fname_path);
iq_data     = loaded_iq.iq_real + 1j.*loaded_iq.iq_imag;
T           = loaded_iq.t;   % (s)
axialmm     = loaded_iq.axial.*1000; % (mm)
latmm       = loaded_iq.lat.*1000;   % (mm)
f_c         = loaded_iq.f_c; % (Hz)
c           = 1540;          % speed of sound (m/s)

% feed IQ data into kasai phase shift estimation
[disp_data,vel_data] = kasai_algorithm(iq_data,axialmm./1000,T,3,f_c,c,'fixedref');
plot_partvelanddisp(disp_data,vel_data,loaded_iq.lat,axial,T);

% we will call timepoints prior to the push "pretracks" for ARF-SWEI
it_pre = 3;
beforepush = disp_data(:,:,1:i_tpre);

% calculate jitter in "pretrack" frames - at each spatial location in ax-lat plane
jitter_axlat = std(beforepush,[],3,'omitnan');

% choose ax and lat range (mm) to analyze jitter in region-of-interest
latbound = [-15 15];
axbound = [10 30];

% determine the indicies for this bounding box
ilatbound = [1 length(latmm)];iaxbound = [1 length(axialmm)];
tmp1 = find(latmm>=latbound(1),1,'first');tmp2 = find(latmm>=latbound(2),1,'first');
if any([isempty(tmp1), isempty(tmp2)]);disp('check lat bounding');else;ilatbound = [tmp1 tmp2];end
tmp1 = find(axialmm>=axbound(1),1,'first');tmp2 = find(axialmm>=axbound(2),1,'first');
if any([isempty(tmp1), isempty(tmp2)]);disp('check ax bounding');else;iaxbound = [tmp1 tmp2];end

% determine the jitter within our region-of-interest
jitter_inphantom = jitter_axlat(iaxbound(1):iaxbound(2),ilatbound(1):ilatbound(2));

% display results
fig = figure(9);fig.Position = [10,10,1000,400];
subplot(1,2,1);imagesc(loaded_iq.lat.*1000,axial.*1000,jitter_axlat);hold on
rectangle('Position',[latbound(1) axbound(1) latbound(2)-latbound(1) axbound(2)-axbound(1)], ...
    'edgecolor','r','linestyle','--','linewidth', 1.2)
c = colorbar();c.Label.String='Jitter (\mum)';clim([0 0.5])
xlabel('Lateral (mm)');ylabel('Axial (mm)');
title('Jitter in the Axial-Lateral Plane');

subplot(1,2,2);histogram(jitter_inphantom(:).*1000,'facecolor','r')
xlabel('Jitter (nm)'); ylabel('Count');
title('Jitter Within Region-of-Interest');