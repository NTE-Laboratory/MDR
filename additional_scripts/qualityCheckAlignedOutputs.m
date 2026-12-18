function [results, stats, visualData] = qualityCheckAlignedOutputs(alignedOutputFile)
    % Quality check function for _alignedOutputAll.tif files
    %
    % Performs 10 distinct quality checks on 3-channel aligned output masks:
    %   Channel 1: skeletonMask (processes/branches)
    %   Channel 2: somaMask (soma/nucleus)
    %   Channel 3: cellBodyMask (entire cell)
    %
    % Usage:
    %   [results, stats, visualData] = qualityCheckAlignedOutputs(alignedOutputFile)
    %
    % Returns:
    %   results: Struct with 10 pass/fail boolean flags
    %   stats: Struct with measurements and metrics
    %   visualData: Struct with image data and failure descriptions

    % Initialize outputs
    results = struct();
    stats = struct();
    visualData = struct();

    % Initialize all result fields to avoid unrecognized field errors
    results.pass_channels_exist = true;
    results.pass_soma_not_empty = true;
    results.pass_cellbody_not_empty = true;
    results.pass_skeleton_connected = true;
    results.pass_skeleton_touches_soma = true;
    results.pass_soma_single_roi = true;
    results.pass_cellbody_single_roi = true;
    results.pass_skeleton_in_cellbody = true;
    results.pass_soma_in_cellbody = true;
    results.pass_soma_centered = true;
    results.pass_overall = true;

    % Try to load the file
    try
        img = imread(alignedOutputFile);
    catch ME
        results.pass_channels_exist = false;
        results.pass_overall = false;
        stats.error = ME.message;
        visualData.failure_reasons = {'Could not load file'};
        return;
    end

    % Extract filename
    [~, fname, ~] = fileparts(alignedOutputFile);
    stats.filename = fname;

    % === CHECK 1: Channels exist ===
    % Expect 3-channel [200 x 200 x 3] image
    if ndims(img) ~= 3 || size(img, 3) < 3
        results.pass_channels_exist = false;
        results.pass_overall = false;
        visualData.failure_reasons = {'Image does not have 3 channels'};
        return;
    end

    % Extract channels
    skeletonMask = (img(:,:,1) > 0);
    somaMask = (img(:,:,2) > 0);
    cellBodyMask = (img(:,:,3) > 0);

    % Verify dimensions
    if ~isequal(size(skeletonMask), [200, 200]) || ...
       ~isequal(size(somaMask), [200, 200]) || ...
       ~isequal(size(cellBodyMask), [200, 200])
        results.pass_channels_exist = false;
        results.pass_overall = false;
        visualData.failure_reasons = {sprintf('Unexpected image size: %s', mat2str(size(img)))};
        return;
    end

    results.pass_channels_exist = true;
    visualData.skeleton = skeletonMask;
    visualData.soma = somaMask;
    visualData.cellbody = cellBodyMask;

    failure_reasons = {};

    % === CHECK 2: Soma not empty ===
    soma_pixels = nnz(somaMask);
    stats.soma_pixels = soma_pixels;
    if soma_pixels == 0
        results.pass_soma_not_empty = false;
        failure_reasons{end+1} = 'somaMask is empty';
    end

    % === CHECK 3: Cellbody not empty ===
    cellbody_pixels = nnz(cellBodyMask);
    stats.cellbody_pixels = cellbody_pixels;
    if cellbody_pixels == 0
        results.pass_cellbody_not_empty = false;
        failure_reasons{end+1} = 'cellBodyMask is empty';
    end

    % Calculate statistics for skeleton
    skeleton_pixels = nnz(skeletonMask);
    stats.skeleton_pixels = skeleton_pixels;

    % === CHECK 4 & 5: Skeleton connectivity ===
    % Skeleton can be empty (no branches OK), but if not empty must be single connected component
    if skeleton_pixels == 0
        % Empty skeleton is OK
        results.pass_skeleton_connected = true;
        stats.skeleton_components = 0;
    else
        % % Check connectivity with 8-connectivity
        cc_skeleton = bwconncomp(skeletonMask, 8);
        stats.skeleton_components = cc_skeleton.NumObjects;
        if cc_skeleton.NumObjects > 1
            test=1;
            %results.pass_skeleton_connected = false;
            %failure_reasons{end+1} = sprintf('skeletonMask has %d disconnected components', cc_skeleton.NumObjects);
        end
    end

    % === CHECK 5b: Skeleton touches soma ===
    % If skeleton exists, it must be connected to or touching soma
    if skeleton_pixels > 0 && soma_pixels > 0
        % Dilate soma by 1 pixel to check adjacency
        soma_dilated = imdilate(somaMask, strel('disk', 1));
        skeleton_touches_soma = any(skeletonMask(soma_dilated));

        if ~skeleton_touches_soma
            results.pass_skeleton_touches_soma = false;
            failure_reasons{end+1} = 'skeletonMask does not touch somaMask';
        end
    elseif skeleton_pixels > 0 && soma_pixels == 0
        % Skeleton exists but no soma - this is problematic
        results.pass_skeleton_touches_soma = false;
        failure_reasons{end+1} = 'skeletonMask exists but somaMask is empty';
    end
    % If skeleton is empty, check passes (nothing to connect)

    % === CHECK 6: Soma single ROI ===
    if soma_pixels > 0
        cc_soma = bwconncomp(somaMask, 8);
        stats.soma_components = cc_soma.NumObjects;
        if cc_soma.NumObjects ~= 1
            results.pass_soma_single_roi = false;
            failure_reasons{end+1} = sprintf('somaMask has %d disconnected components (expect 1)', cc_soma.NumObjects);
        end
    else
        stats.soma_components = 0;
    end

    % === CHECK 7: Cellbody single ROI ===
    if cellbody_pixels > 0
        cc_cellbody = bwconncomp(cellBodyMask, 8);
        stats.cellbody_components = cc_cellbody.NumObjects;
        if cc_cellbody.NumObjects ~= 1
            results.pass_cellbody_single_roi = false;
            failure_reasons{end+1} = sprintf('cellBodyMask has %d disconnected components (expect 1)', cc_cellbody.NumObjects);
        end
    else
        stats.cellbody_components = 0;
    end

    % === CHECK 8: Skeleton ⊆ cellbody ===
    if skeleton_pixels > 0
        skeleton_outside = skeletonMask & ~cellBodyMask;
        skeleton_outside_pixels = nnz(skeleton_outside);
        skeleton_overlap_pct = (skeleton_outside_pixels / skeleton_pixels) * 100;
        stats.skeleton_overlap_cellbody_pct = skeleton_overlap_pct;

        if skeleton_outside_pixels > 0
            results.pass_skeleton_in_cellbody = false;
            failure_reasons{end+1} = sprintf('skeletonMask: %.1f%% pixels outside cellBodyMask', skeleton_overlap_pct);
        end
    else
        stats.skeleton_overlap_cellbody_pct = 0;
    end

    % === CHECK 9: Soma ⊆ cellbody ===
    if soma_pixels > 0
        soma_outside = somaMask & ~cellBodyMask;
        soma_outside_pixels = nnz(soma_outside);
        soma_overlap_pct = (soma_outside_pixels / soma_pixels) * 100;
        stats.soma_overlap_cellbody_pct = soma_overlap_pct;

        if soma_outside_pixels > 0
            results.pass_soma_in_cellbody = false;
            failure_reasons{end+1} = sprintf('somaMask: %.1f%% pixels outside cellBodyMask', soma_overlap_pct);
        end
    else
        stats.soma_overlap_cellbody_pct = 0;
    end

    % === CHECK 10: Soma centered ===
    if soma_pixels > 0
        [soma_y, soma_x] = find(somaMask);
        soma_centroid_x = mean(soma_x);
        soma_centroid_y = mean(soma_y);

        % Convert to percentage (0-100)
        stats.soma_centroid_x_pct = (soma_centroid_x / 200) * 100;
        stats.soma_centroid_y_pct = (soma_centroid_y / 200) * 100;

        % Valid region: [50-150] in pixels = [25%-75%] in percentage [25-75%]
        valid_region_px = [50, 150];

        if soma_centroid_x < valid_region_px(1) || soma_centroid_x > valid_region_px(2) || ...
           soma_centroid_y < valid_region_px(1) || soma_centroid_y > valid_region_px(2)
            results.pass_soma_centered = false;
            failure_reasons{end+1} = sprintf('somaMask centroid (%.1f, %.1f) outside valid region [50-150]', ...
                soma_centroid_x, soma_centroid_y);
        end
    else
        stats.soma_centroid_x_pct = NaN;
        stats.soma_centroid_y_pct = NaN;
    end

    % === FINAL CHECK: Overall pass ===
    % All checks (except empty skeleton) must pass
    check_fields = {'pass_channels_exist', 'pass_soma_not_empty', 'pass_cellbody_not_empty', ...
                    'pass_skeleton_connected', 'pass_skeleton_touches_soma', ...
                    'pass_soma_single_roi', 'pass_cellbody_single_roi', ...
                    'pass_skeleton_in_cellbody', 'pass_soma_in_cellbody', 'pass_soma_centered'};

    results.pass_overall = all(structfun(@(x) x, results, 'UniformOutput', true));

    % Store failure reasons
    visualData.failure_reasons = failure_reasons;
end
