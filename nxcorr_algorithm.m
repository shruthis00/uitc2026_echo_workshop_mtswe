function [partdisp, partvel] = nxcorr_algorithm(RF_data,kernel_wl,search_wl,f0,c,axial,t,interp_scale,ref_flag)

    %%%%%%%%%%%% apply upsampling to axial dimension/RF data
    axial_interp = interp1(axial, 1:(1/interp_scale):length(axial));
    RF_data_upsample = interp1(axial, RF_data(:,:,:),axial_interp,'cubic',NaN);
    dx = mean(diff(axial))/interp_scale; % re-define axial stepsize
    %%%%%%%%%%%%

    % define lambda, dt, and allocate arrays for partvel and partdisp output
    RF_data = RF_data_upsample;
    lambda_x = c/f0;    % acoustic wavelength in m
    dt = mean(diff(t)); % T_PRF or pulse time between frames
    [nax,nlat,nt] = size(RF_data);
    pm_est_out = NaN(nax,nlat,nt);

    % determine kernel size and indices to define kernel+search regions 
    kernel_size = round(kernel_wl*(lambda_x)/(dx));
    search_size = round(search_wl*(lambda_x)/(dx));

    half_kern = ceil(kernel_size/2);

    kernel_idx = floor(-kernel_size/2):ceil(kernel_size/2);
    search_idx = floor(-search_size/2):ceil(search_size/2);

    disp('Beginning RF nxcorr')
    for j = 2:nt
        fprintf(['Est. motion at frame ' num2str(j-1) '\n'])
        tic

        % reference scheme
        if contains(ref_flag, 'progref') % progressive reference
            reference_frame = squeeze(RF_data(:,:,j-1));
            target_frame = RF_data(:,:,j);
        elseif contains(ref_flag, 'fixedref') % fixed reference
            reference_frame = RF_data(:,:,1);
            target_frame = RF_data(:,:,j);
        end

        % allocate container for shift at each time point
        subsamp_shift = NaN(nax,nlat);

        % conducting ax. cross corr at each lat. position
        for i = 1:nlat
            for k = half_kern:(nax-half_kern-1)

                kernel_window = reference_frame(k + kernel_idx + 1,i);
                iter_searchidx = max(1,min(k+search_idx)):min(nax,max(k+search_idx));
                search_window = target_frame(iter_searchidx,i);

                % normalize kernel and search region
                norm_kernel = (kernel_window - mean(kernel_window));
                norm_search = (search_window - mean(search_window));
                
                % conduct xcorr between kernel and search
                lags = iter_searchidx(1:(end-length(kernel_idx))+1)'-k-1+half_kern;
                
                % sweeping kernel through search region 
                % can be done using a convolution operation (numerator)
                unnorm_cc = conv(norm_search, flipud(norm_kernel), 'valid');

                % normalize the cc coefficients (denominator)
                sq_search  = norm_search.^2;
                cum_sq     = cumsum(sq_search);
                seg_energy = sqrt(cum_sq(length(kernel_idx):end) - [0; cum_sq(1:end-length(kernel_idx))]);
                k_energy   = sqrt(sum(norm_kernel.^2));

                cc = unnorm_cc./(k_energy.*seg_energy+eps);
                cc = cc(:);
                
                % get the lag with peak correlation
                [maxcc,imax] = max(cc);

                % apply thresholding to cc - using it as a quality metric
                if maxcc>0.99
                    % subsample the peak using a quadratic fit
                    fitinds = max(1,imax-2):min(length(lags),imax+2);
                    p=polyfit(lags(fitinds),cc(fitinds),2);
                    subsamp_shift(k,i) = -p(2)./(2.*p(1));
                end
            end
        end
        toc
        pm_est_out(:,:,j-1) = subsamp_shift.*dx;
    end
    
    if contains(ref_flag, 'progref')
        partvel = pm_est_out.*1e3/dt; % units in um/ms
        partdisp = cumsum(pm_est_out,3,'omitnan').*1e6; % units in um
    elseif contains(ref_flag, 'fixedref')
        partdisp = pm_est_out.*1e6; % units in um
        partvel = diff(partdisp,1,3)./(dt.*1e3); % units in um/ms
    end

%  downsample axial dimension to 
%     partvel  = partvel(1:interp_scale:size(partvel,1),:,:);
%     partdisp = partdisp(1:interp_scale:size(partdisp,1),:,:);

end