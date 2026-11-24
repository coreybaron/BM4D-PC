function I_mask_to_PSD = estimateMask(sigma_map)
% Estimate object domain mask from noise map, assuming that the noise
% variance will be nearly zero in masked region

    % Find the median with a cube with half the FOV to get typical sigma
    % values. Use central region to reduce how much masked regions affect the
    % median estimate. We also do some mild median filtering to lower the
    % chance of a random single voxel deep in the brain not reaching the
    % threshold for masking.
    sigma_map_a = medfilt3(sigma_map,3*[1 1 1]);
    sig_typ = sigma_map_a(round(end/4):round(end*3/4),round(end/4):round(end*3/4),round(end/4):round(end*3/4));
    sig_typ = median(sig_typ(:));
    
    % Set the threshold to 20% of median, since it would be very strange to
    % have the noise vary by so much.
    thresh_s = 0.2*sig_typ;
    I_mask_to_PSD =  sigma_map_a > thresh_s;
    clear sig_typ thresh_s

    frac_masked = 1 - sum(I_mask_to_PSD(:))/numel(I_mask_to_PSD);
    if frac_masked > 0.05
        fprintf('  Found that %.1f %% of voxels were likely masked. Not including them in PSD estimate.\n', 100*frac_masked )
    end

end

