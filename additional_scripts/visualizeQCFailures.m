function visualizeQCFailures(alignedOutputFile, results, stats, outputPath)
    % Visualize quality check failures for diagnostic inspection
    %
    % Creates 4-subplot figure showing:
    %   1. Centroid position with valid region
    %   2. Skeleton overlay on cellBody
    %   3. Soma overlay on cellBody
    %   4. All three masks overlaid with centroids
    %
    % Usage:
    %   visualizeQCFailures(alignedOutputFile, results, stats, outputPath)

    % Load the image
    img = imread(alignedOutputFile);
    skeletonMask = (img(:,:,1) > 0);
    somaMask = (img(:,:,2) > 0);
    cellBodyMask = (img(:,:,3) > 0);

    % Get filename
    [~, fname, ~] = fileparts(alignedOutputFile);

    % Create figure
    fig = figure('Visible', 'off', 'units', 'pixels', 'position', [100 100 1200 1000]);

    % === Subplot 1: Centroid position ===
    subplot(2, 2, 1);
    imshow(cellBodyMask);
    hold on;

    % Mark soma centroid
    if nnz(somaMask) > 0
        [soma_y, soma_x] = find(somaMask);
        soma_centroid_x = mean(soma_x);
        soma_centroid_y = mean(soma_y);

        plot(soma_centroid_x, soma_centroid_y, 'r+', 'markersize', 15, 'linewidth', 3);

        % Draw valid region [50-150]
        rectangle('Position', [50, 50, 100, 100], 'EdgeColor', 'g', 'LineWidth', 2);

        % Add centroid information to title
        centroid_info = sprintf('Centroid: (%.0f, %.0f)', soma_centroid_x, soma_centroid_y);
        title(sprintf('Centroid Position\n%s', centroid_info));
    else
        title('Centroid Position\n(No soma)');
    end
    axis equal;
    hold off;

    % === Subplot 2: Skeleton analysis ===
    subplot(2, 2, 2);
    % Green = cellBody, Red = skeleton only
    im_skeleton = zeros(200, 200, 3);
    im_skeleton(:,:,1) = skeletonMask;  % Red
    im_skeleton(:,:,2) = cellBodyMask;  % Green
    imshow(im_skeleton);
    title('Skeleton (red) vs CellBody (green)');

    % === Subplot 3: Soma analysis ===
    subplot(2, 2, 3);
    % Green = cellBody, Blue = soma only, Red = soma outside cellBody
    im_soma = zeros(200, 200, 3);
    soma_in_cell = somaMask & cellBodyMask;
    soma_out_cell = somaMask & ~cellBodyMask;
    im_soma(:,:,1) = soma_out_cell; % Red = soma outside cellBody
    im_soma(:,:,2) = cellBodyMask;  % Green
    im_soma(:,:,3) = soma_in_cell;  % Blue = soma inside
    imshow(im_soma);
    title('Soma (blue/red) vs CellBody (green)');

    % === Subplot 4: All three overlaid ===
    subplot(2, 2, 4);
    im_all = zeros(200, 200, 3);
    im_all(:,:,1) = skeletonMask;  % Red = skeleton
    im_all(:,:,2) = cellBodyMask;  % Green = cellBody
    im_all(:,:,3) = somaMask;      % Blue = soma
    imshow(im_all);
    hold on;

    % Mark centroid with white cross
    if nnz(somaMask) > 0
        [soma_y, soma_x] = find(somaMask);
        soma_centroid_x = mean(soma_x);
        soma_centroid_y = mean(soma_y);
        plot(soma_centroid_x, soma_centroid_y, 'w+', 'markersize', 20, 'linewidth', 3);
    end

    title('All Masks (skeleton=red, cellBody=green, soma=blue)');
    hold off;

    % Compile failure information
    failure_list = '';
    if ~isempty(results.pass_channels_exist) && ~results.pass_channels_exist
        failure_list = [failure_list 'channels '];
    end
    if ~results.pass_soma_not_empty
        failure_list = [failure_list 'soma_empty '];
    end
    if ~results.pass_cellbody_not_empty
        failure_list = [failure_list 'cellbody_empty '];
    end
    if ~results.pass_skeleton_connected
        failure_list = [failure_list 'skeleton_disconn '];
    end
    if ~results.pass_skeleton_touches_soma
        failure_list = [failure_list 'skeleton_not_touching_soma '];
    end
    if ~results.pass_soma_single_roi
        failure_list = [failure_list 'soma_multi_roi '];
    end
    if ~results.pass_cellbody_single_roi
        failure_list = [failure_list 'cellbody_multi_roi '];
    end
    if ~results.pass_skeleton_in_cellbody
        failure_list = [failure_list 'skeleton_outside '];
    end
    if ~results.pass_soma_in_cellbody
        failure_list = [failure_list 'soma_outside '];
    end
    if ~results.pass_soma_centered
        failure_list = [failure_list 'soma_off_center '];
    end

    % Add overall title
    sgtitle(sprintf('%s - FAILED CHECKS: %s', fname, failure_list), 'FontSize', 12, 'FontWeight', 'bold');

    % Save figure
    [outdir, ~, ~] = fileparts(alignedOutputFile);
    outfile = fullfile(outdir, sprintf('%s_QC_FAIL_%s.png', fname, strrep(strtrim(failure_list), ' ', '_')));
    saveas(fig, outfile);

    close(fig);
end
