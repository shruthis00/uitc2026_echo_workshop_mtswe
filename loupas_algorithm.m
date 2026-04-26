function [partdisp,partvel] = loupas_algorithm(IQ_data,axial,t,kernel_wl,f_c,c,ref_flag)

    % calculate kernel size
    kernel_size = round((kernel_wl*(c/f_c))/mean(diff(axial)));

    % calculate dt
    dt = mean(diff(t));

    % define container for pmest out
    [nax,nlat,nt] = size(IQ_data);
    pm_est_out = NaN(nax,nlat,nt);

    for j = 2:nt
        % reference scheme
        if contains(ref_flag, 'progref')
            reference_frame = IQ_data(:,:,j-1);
            target_frame = IQ_data(:,:,j);
        elseif contains(ref_flag, 'fixedref')
            reference_frame = IQ_data(:,:,1);
            target_frame = IQ_data(:,:,j);
        end

        kernel = ones(kernel_size,1);
        
        % Numerator of the loupas equation (this is basically
        % kasai) - phase shift between frames (slow time)
        loupas_numnum = imag(reference_frame).*real(target_frame) - real(reference_frame).*imag(target_frame);
        loupas_numdenom = real(reference_frame).*real(target_frame) + imag(reference_frame).*imag(target_frame);
        
        % Denominator of the loupas equation - phase shift between axial kernels
        % (fast time) which is used to modify the center frequency
        ref_shifted = circshift(reference_frame,-1,1); % lag 1 in fast time
        loupas_denomnum = imag(reference_frame).*real(ref_shifted) - real(reference_frame).*imag(ref_shifted);
        loupas_denomdenom = real(reference_frame).*real(ref_shifted) + imag(reference_frame).*imag(ref_shifted);

        % as in the kasai algorithm, I'm convolving a kernel with the
        % respective portions of the phase shift estimation equation
        loupas_denomnum = conv2(loupas_denomnum,kernel,'same');
        loupas_denomdenom = conv2(loupas_denomdenom,kernel,'same');
        loupas_numnum = conv2(loupas_numnum,kernel,'same');
        loupas_numdenom = conv2(loupas_numdenom,kernel,'same');
        
        % convert to particle displacement using the following equation
        % loupas algorithm applied to phase shift here
        loupas_num = atan2(loupas_numnum,loupas_numdenom);
        loupas_denom = 1+(atan2(loupas_denomnum,loupas_denomdenom)/2/pi);

        pm_tmp_kern = (c/(4*pi*f_c))*(loupas_num./loupas_denom);
        pm_est_out(:,:,j-1) = pm_tmp_kern;
    end

    if contains(ref_flag, 'progref')
        partvel = pm_est_out*1e3./dt; % units in um/ms
        partdisp = cumsum(pm_est_out,3,'omitnan').*1e6; % units in um
    elseif contains(ref_flag, 'fixedref')
        partdisp = pm_est_out.*1e6; % units in um
        partvel = diff(partdisp,1,3)./(dt.*1e3); % units in um/ms
    end
end