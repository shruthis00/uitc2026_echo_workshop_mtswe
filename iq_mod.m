function [rf_data] = iq_mod(I_data,Q_data,T,f0)
    % Multiply by complex exponential to shift baseband
    iq_raw = I_data + 1j.*Q_data;

    % multiply by complex exponential to reinsert the carrier frequency
    rf_data = permute(real(permute(iq_raw,[1 3 2]) .* exp(1j.*2*pi*f0.*T)), [1 3 2]);


end