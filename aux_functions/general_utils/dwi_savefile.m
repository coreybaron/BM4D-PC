
function dwi_savefile(file_magn,I_denoised,is_phase,fname_given)

fprintf('Saving file ... \n');

if ~isempty(fname_given)
    [file_folder, name] = fileparts(fname_given);
    fname_tosave = erase(name,'.nii');
    % Base compression on given filename, but if no extension was given
    % revert to matching input nii file
    if contains(fname_given,'nii.gz')
        doCompress = true;
    elseif contains(fname_given,'nii')
        doCompress = false;
    elseif contains(file_magn,'nii.gz')
        doCompress = true;
    else
        doCompress = false;
    end
else
    infile_dir = dir(file_magn);
    file_folder = infile_dir.folder;

    save_file_prefix = 'BM4D_PC_';
    fname_tosave = [save_file_prefix infile_dir.name];
    fname_tosave = erase(fname_tosave,'.nii.gz');
    fname_tosave = erase(fname_tosave,'.nii');
    if contains(infile_dir.name,'nii.gz')
        doCompress = true;
    else
        doCompress = false;
    end
end

if is_phase
    fname_tosave = [fname_tosave, '_phase'];
end

nii_info = niftiinfo(file_magn);

% Always save as at least single, but save as double if input data was
% double
if nii_info.raw.bitpix > 32
    I_denoised = cast(I_denoised,'double');
    nii_info.raw.datatype = 64;
    nii_info.raw.bitpix = 64;
    nii_info.Datatype = 'double';
    nii_info.BitsPerPixel = 64;
else
    I_denoised = cast(I_denoised,'single');
    nii_info.raw.datatype = 16;
    nii_info.raw.bitpix = 32;
    nii_info.Datatype = 'single';
    nii_info.BitsPerPixel = 32;
end

niftiwrite(I_denoised,[file_folder filesep fname_tosave], nii_info, 'Compressed', doCompress);