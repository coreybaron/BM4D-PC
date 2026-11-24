function sigma_map = smooth_noise_map(sigma_map,I_mask_to_PSD,noisemap_filt_width)
    % CB: median filter, implemented with medfilt3, has disadvantage of only cube shaped
    % kernels. Median is advantageous over mean when there are large spikes,
    % which does not seem to be likely for a noise map, so I will switch
    % to gaussian smoothing with where 2*std = width supplied.
    % sigma_map = medfilt3(sigma_map,med_filt_width*[1 1 1]);
    alph = (noisemap_filt_width-1)/noisemap_filt_width;
    gw = gausswin(2*noisemap_filt_width+1,2*alph); 
    kern = gw(:).*reshape(gw,[1 2*noisemap_filt_width+1]).*reshape(gw,[1 1 2*noisemap_filt_width+1]);
    kern = kern/sum(kern(:));
    
    % Use a weighted convolution to suppress contributions of zeros from
    % outside the mask
    w = convn(I_mask_to_PSD,kern,'same')+0.0001; % weights for weighted convolution. Add a small value to prevent div by 0
    sigma_map = convn(sigma_map.*w,kern,'same')./convn(w,kern,'same');
end

