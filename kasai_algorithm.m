function [partdisp,partvel] = kasai_algorithm(IQ_data,axial,t,kernel_wl,f_c,c,ref_flag)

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
        
        kasai_num = imag(reference_frame).*real(target_frame) - real(reference_frame).*imag(target_frame);
        kasai_denom = real(reference_frame).*real(target_frame) + imag(reference_frame).*imag(target_frame);
        
        % because we want to apply kasai over a "kernel" rather than the
        % whole trace, we can convolve a string of ones through all axial traces
        kasai_num_kern = conv2(kasai_num,kernel,'same');
        kasai_denom_kern = conv2(kasai_denom,kernel,'same');

        % implementation of kasai algorithm equation here
        pm_tmp_kern = (c/(4*pi*f_c))*atan2(kasai_num_kern,kasai_denom_kern);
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