function [I,Q,t_IQ] = rf_demod(data,tvec,fs,f0,downsample_factor)

    if nargin<5;downsample_factor=2;end
    
    % for 2d RF -> IQ conversion, remember that demodulation
    % is performed in the fast time axis

    % Time vector
    N = length(tvec);
    t = (0:N-1)' / fs;
    
    % Multiply by complex exponential to shift baseband
    iq_raw = double(data).*exp(-1j*2*pi*f0*t);

    % Low-pass filter to remove 2*f0 component
    % Cutoff at f0 (half the carrier), filter order 10
    lpf = fir1(10, f0 / (fs/2), 'low');
    iq_filtered = 2.*filtfilt(lpf, 1, iq_raw);
    
    % Get I and Q components of the signal
    I_full = real(iq_filtered);
    Q_full = imag(iq_filtered);
    
    % this code downsamples in fast time (first dimension) of datasets that
    % can be 1-3 dimensions (thank you ChatGPT for this code)
    idx = 1:downsample_factor:size(I_full,1);
    subs = repmat({':'}, 1, ndims(I_full));
    subs{1} = idx;
    I = I_full(subs{:});
    Q = Q_full(subs{:});
    t_IQ = t(idx);

end