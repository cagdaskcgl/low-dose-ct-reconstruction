function [img_norm, img_hu, meta] = read_ct_slice(filepath, target_size)
%READ_CT_SLICE Reads a DICOM CT slice and converts it to HU and normalized attenuation.
    if nargin < 1 || isempty(filepath)
        dcm_files = dir(fullfile('data', '**', '*.dcm'));
        if ~isempty(dcm_files)
            [~, sort_idx] = sort({dcm_files.name});
            dcm_files = dcm_files(sort_idx);
            mid_idx = round(numel(dcm_files) / 2);
            filepath = fullfile(dcm_files(mid_idx).folder, dcm_files(mid_idx).name);
        else
            [file, path] = uigetfile('*.dcm', 'Select a DICOM (.dcm) CT slice');
            if isequal(file, 0)
                error('read_ct_slice:NoFileSelected', 'No file was selected.');
            end
            filepath = fullfile(path, file);
        end
    end

    if ~isfile(filepath)
        error('read_ct_slice:FileNotFound', 'DICOM file not found: %s', filepath);
    end

    info = dicominfo(filepath);
    raw_img = double(dicomread(info));

    slope = 1.0;
    intercept = 0.0;
    if isfield(info, 'RescaleSlope') && ~isempty(info.RescaleSlope)
        slope = double(info.RescaleSlope);
    end
    if isfield(info, 'RescaleIntercept') && ~isempty(info.RescaleIntercept)
        intercept = double(info.RescaleIntercept);
    end
    img_hu = raw_img * slope + intercept;

    img_hu_clipped = max(img_hu, -1000);
    hu_shifted = img_hu_clipped + 1000;
    max_val = max(hu_shifted(:));
    if max_val > 0
        img_norm = hu_shifted / max_val;
    else
        img_norm = zeros(size(hu_shifted));
    end

    if nargin >= 2 && ~isempty(target_size) && size(img_norm, 1) ~= target_size
        img_norm = imresize(img_norm, [target_size, target_size], 'bilinear');
        img_hu = imresize(img_hu, [target_size, target_size], 'bilinear');
        img_norm = max(0, min(1, img_norm));
    end

    meta = struct();
    meta.Filename = filepath;
    meta.Modality = getfield_safe(info, 'Modality', 'Unknown');
    meta.Rows = size(img_norm, 1);
    meta.Cols = size(img_norm, 2);
    meta.PixelSpacing = getfield_safe(info, 'PixelSpacing', [1; 1]);
    meta.SliceThickness = getfield_safe(info, 'SliceThickness', NaN);
    meta.KVP = getfield_safe(info, 'KVP', NaN);

    if nargout == 0
        fig = figure('Color', 'w', 'Name', 'DICOM Slice Preview');
        t = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

        ax1 = nexttile(t);
        imagesc(ax1, img_hu, [-1000 400]); colormap(ax1, gray); axis(ax1, 'image', 'off');
        title(ax1, 'Real CT Slice (HU)', 'Color', 'k');
        cb1 = colorbar(ax1); cb1.Color = 'k';

        ax2 = nexttile(t);
        imagesc(ax2, img_norm, [0 1]); colormap(ax2, gray); axis(ax2, 'image', 'off');
        title(ax2, 'Normalized Attenuation [0, 1]', 'Color', 'k');
        cb2 = colorbar(ax2); cb2.Color = 'k';

        fprintf('[OK] Slice successfully loaded: %s\n', filepath);
    end
end
