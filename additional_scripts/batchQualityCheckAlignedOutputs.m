function [reportTable, summaryStats] = batchQualityCheckAlignedOutputs(analysisDirectory, varargin)
    % Batch quality check for all _alignedOutputAll.tif files
    %
    % Scans entire Analysis directory, runs quality checks on all cells across all samples
    % Generates comprehensive reports and summary statistics
    %
    % Usage:
    %   [reportTable, summaryStats] = batchQualityCheckAlignedOutputs(analysisDirectory)
    %   [reportTable, summaryStats] = batchQualityCheckAlignedOutputs(analysisDirectory, ...
    %                                    'outputDir', '/path/to/save', ...
    %                                    'visualizeFailures', true)
    %
    % Inputs:
    %   analysisDirectory: Root /Analysis directory
    %   'outputDir': Where to save reports (default: same as analysisDirectory)
    %   'visualizeFailures': Generate PNG visualizations (default: false)
    %
    % Outputs:
    %   reportTable: Table with results for each cell
    %   summaryStats: Struct with overall statistics

    % Parse inputs
    p = inputParser;
    addParameter(p, 'outputDir', analysisDirectory);
    addParameter(p, 'visualizeFailures', false);
    parse(p, varargin{:});

    outputDir = p.Results.outputDir;
    visualizeFailures = p.Results.visualizeFailures;

    % Find all _alignedOutputAll.tif files
    fprintf('Scanning %s for _alignedOutputAll.tif files...\n', analysisDirectory);

    % Recursive search for files
    fileInfo = {};
    sampleDirs = dir(analysisDirectory);
    sampleDirs = sampleDirs([sampleDirs.isdir]); % Only directories
    sampleDirs = sampleDirs(~ismember({sampleDirs.name}, {'.', '..'})); % Remove . and ..

    total_files = 0;
    for s = 1:length(sampleDirs)
        sampleName = sampleDirs(s).name;
        microgliaDir = fullfile(analysisDirectory, sampleName, 'Microglia');

        if ~isfolder(microgliaDir)
            continue;
        end

        % Find all _alignedOutputAll.tif files in this sample
        tifFiles = dir(fullfile(microgliaDir, '*_alignedOutputAll.tif'));

        for f = 1:length(tifFiles)
            total_files = total_files + 1;
            fileInfo{total_files, 1} = fullfile(microgliaDir, tifFiles(f).name);
            fileInfo{total_files, 2} = sampleName;
            fileInfo{total_files, 3} = tifFiles(f).name;
        end
    end

    fprintf('Found %d cells to check.\n', total_files);

    if total_files == 0
        fprintf('No _alignedOutputAll.tif files found.\n');
        reportTable = table();
        summaryStats = struct();
        return;
    end

    % Pre-allocate results arrays
    filenames = cell(total_files, 1);
    samples = cell(total_files, 1);
    pass_channels_exist = false(total_files, 1);
    pass_soma_not_empty = false(total_files, 1);
    pass_cellbody_not_empty = false(total_files, 1);
    pass_skeleton_connected = false(total_files, 1);
    pass_skeleton_touches_soma = false(total_files, 1);
    pass_soma_single_roi = false(total_files, 1);
    pass_cellbody_single_roi = false(total_files, 1);
    pass_skeleton_in_cellbody = false(total_files, 1);
    pass_soma_in_cellbody = false(total_files, 1);
    pass_soma_centered = false(total_files, 1);
    pass_overall = false(total_files, 1);

    skeleton_pixels_arr = zeros(total_files, 1);
    skeleton_components_arr = zeros(total_files, 1);
    soma_pixels_arr = zeros(total_files, 1);
    soma_components_arr = zeros(total_files, 1);
    cellbody_pixels_arr = zeros(total_files, 1);
    cellbody_components_arr = zeros(total_files, 1);
    soma_centroid_x_pct_arr = zeros(total_files, 1);
    soma_centroid_y_pct_arr = zeros(total_files, 1);
    skeleton_overlap_pct_arr = zeros(total_files, 1);
    soma_overlap_pct_arr = zeros(total_files, 1);
    failure_reasons_cell = cell(total_files, 1);

    % Run quality checks on each file
    fprintf('Running quality checks...\n');
    for f = 1:total_files
        if mod(f, 100) == 0
            fprintf('  Processed %d/%d files...\n', f, total_files);
        end

        filepath = fileInfo{f, 1};
        sampleName = fileInfo{f, 2};

        % Run quality check
        [results, stats, visualData] = qualityCheckAlignedOutputs(filepath);

        % Store results
        filenames{f} = fileInfo{f, 3};
        samples{f} = sampleName;

        pass_channels_exist(f) = results.pass_channels_exist;
        pass_soma_not_empty(f) = results.pass_soma_not_empty;
        pass_cellbody_not_empty(f) = results.pass_cellbody_not_empty;
        pass_skeleton_connected(f) = results.pass_skeleton_connected;
        pass_skeleton_touches_soma(f) = results.pass_skeleton_touches_soma;
        pass_soma_single_roi(f) = results.pass_soma_single_roi;
        pass_cellbody_single_roi(f) = results.pass_cellbody_single_roi;
        pass_skeleton_in_cellbody(f) = results.pass_skeleton_in_cellbody;
        pass_soma_in_cellbody(f) = results.pass_soma_in_cellbody;
        pass_soma_centered(f) = results.pass_soma_centered;
        pass_overall(f) = results.pass_overall;

        skeleton_pixels_arr(f) = stats.skeleton_pixels;
        skeleton_components_arr(f) = stats.skeleton_components;
        soma_pixels_arr(f) = stats.soma_pixels;
        soma_components_arr(f) = stats.soma_components;
        cellbody_pixels_arr(f) = stats.cellbody_pixels;
        cellbody_components_arr(f) = stats.cellbody_components;

        if isfield(stats, 'soma_centroid_x_pct')
            soma_centroid_x_pct_arr(f) = stats.soma_centroid_x_pct;
            soma_centroid_y_pct_arr(f) = stats.soma_centroid_y_pct;
        else
            soma_centroid_x_pct_arr(f) = NaN;
            soma_centroid_y_pct_arr(f) = NaN;
        end

        if isfield(stats, 'skeleton_overlap_cellbody_pct')
            skeleton_overlap_pct_arr(f) = stats.skeleton_overlap_cellbody_pct;
        end
        if isfield(stats, 'soma_overlap_cellbody_pct')
            soma_overlap_pct_arr(f) = stats.soma_overlap_cellbody_pct;
        end

        % Join failure reasons
        if ~isempty(visualData.failure_reasons)
            failure_reasons_cell{f} = strjoin(visualData.failure_reasons, ' | ');
        else
            failure_reasons_cell{f} = '';
        end

        % Optional: visualize failures
        if visualizeFailures && ~results.pass_overall
            visualizeQCFailures(filepath, results, stats, outputDir);
        end
    end

    fprintf('All checks completed.\n');

    % Create report table
    reportTable = table(...
        filenames, ...
        samples, ...
        pass_channels_exist, ...
        pass_soma_not_empty, ...
        pass_cellbody_not_empty, ...
        pass_skeleton_connected, ...
        pass_skeleton_touches_soma, ...
        pass_soma_single_roi, ...
        pass_cellbody_single_roi, ...
        pass_skeleton_in_cellbody, ...
        pass_soma_in_cellbody, ...
        pass_soma_centered, ...
        pass_overall, ...
        skeleton_pixels_arr, ...
        skeleton_components_arr, ...
        soma_pixels_arr, ...
        soma_components_arr, ...
        cellbody_pixels_arr, ...
        cellbody_components_arr, ...
        soma_centroid_x_pct_arr, ...
        soma_centroid_y_pct_arr, ...
        skeleton_overlap_pct_arr, ...
        soma_overlap_pct_arr, ...
        failure_reasons_cell, ...
        'VariableNames', {
            'filename', 'sample', ...
            'pass_channels', 'pass_soma_nonempty', 'pass_cellbody_nonempty', ...
            'pass_skeleton_connected', 'pass_skeleton_touches_soma', ...
            'pass_soma_single_roi', 'pass_cellbody_single_roi', ...
            'pass_skeleton_in_cellbody', 'pass_soma_in_cellbody', 'pass_soma_centered', ...
            'pass_overall', ...
            'skeleton_pixels', 'skeleton_components', ...
            'soma_pixels', 'soma_components', ...
            'cellbody_pixels', 'cellbody_components', ...
            'soma_centroid_x_pct', 'soma_centroid_y_pct', ...
            'skeleton_overlap_pct', 'soma_overlap_pct', ...
            'failure_reasons'
        });

    % Calculate summary statistics
    num_passed = nnz(pass_overall);
    num_total = length(pass_overall);
    pass_rate = (num_passed / num_total) * 100;

    % Per-check pass rates
    check_names = {'channels', 'soma_nonempty', 'cellbody_nonempty', ...
                   'skeleton_connected', 'skeleton_touches_soma', ...
                   'soma_single_roi', 'cellbody_single_roi', ...
                   'skeleton_in_cellbody', 'soma_in_cellbody', 'soma_centered'};
    check_arrays = {pass_channels_exist, pass_soma_not_empty, pass_cellbody_not_empty, ...
                    pass_skeleton_connected, pass_skeleton_touches_soma, ...
                    pass_soma_single_roi, pass_cellbody_single_roi, ...
                    pass_skeleton_in_cellbody, pass_soma_in_cellbody, pass_soma_centered};

    pass_rates = struct();
    for c = 1:length(check_names)
        rate = (nnz(check_arrays{c}) / num_total) * 100;
        pass_rates.(check_names{c}) = rate;
    end

    % Find most common failures
    failure_counts = struct();
    for f = 1:length(failure_reasons_cell)
        if ~isempty(failure_reasons_cell{f})
            reasons = strsplit(failure_reasons_cell{f}, ' | ');
            for r = 1:length(reasons)
                reason = reasons{r};
                % Sanitize field name: replace spaces/special chars with underscores
                fieldname = regexprep(reason, '[^a-zA-Z0-9_]', '_');
                if isfield(failure_counts, fieldname)
                    failure_counts.(fieldname) = failure_counts.(fieldname) + 1;
                else
                    failure_counts.(fieldname) = 1;
                end
            end
        end
    end

    % Get top 3 failures
    if ~isempty(fieldnames(failure_counts))
        [~, idx] = sort(cell2mat(struct2cell(failure_counts)), 'descend');
        failure_names = fieldnames(failure_counts);
        top_failures = failure_names(idx(1:min(3, length(idx))));
    else
        top_failures = {};
    end

    % Compile summary statistics
    summaryStats = struct();
    summaryStats.total_cells = num_total;
    summaryStats.cells_passed = num_passed;
    summaryStats.cells_failed = num_total - num_passed;
    summaryStats.pass_rate_percent = pass_rate;
    summaryStats.check_pass_rates = pass_rates;
    summaryStats.top_failures = top_failures;

    % Save reports
    timestamp = datetime('now', 'Format', 'yyyyMMdd_HHmmss');

    % Save CSV report
    csv_file = fullfile(outputDir, sprintf('QualityCheck_Report_%s.csv', timestamp));
    writetable(reportTable, csv_file);
    fprintf('Saved detailed report: %s\n', csv_file);

    % Save summary text
    summary_file = fullfile(outputDir, sprintf('QualityCheck_Summary_%s.txt', timestamp));
    fid = fopen(summary_file, 'w');
    fprintf(fid, '========================================\n');
    fprintf(fid, 'MICROGLIA QUALITY CHECK SUMMARY\n');
    fprintf(fid, '========================================\n');
    fprintf(fid, 'Timestamp: %s\n\n', timestamp);
    fprintf(fid, 'Total cells scanned: %d\n', summaryStats.total_cells);
    fprintf(fid, 'Cells passed all checks: %d (%.1f%%)\n', summaryStats.cells_passed, summaryStats.pass_rate_percent);
    fprintf(fid, 'Cells failed at least one check: %d (%.1f%%)\n\n', summaryStats.cells_failed, 100-summaryStats.pass_rate_percent);

    fprintf(fid, 'Per-Check Pass Rates:\n');
    fprintf(fid, '--------------------\n');
    for c = 1:length(check_names)
        fprintf(fid, '  %s: %.1f%%\n', check_names{c}, pass_rates.(check_names{c}));
    end

    fprintf(fid, '\nTop Failure Reasons:\n');
    fprintf(fid, '-------------------\n');
    if ~isempty(top_failures)
        for t = 1:length(top_failures)
            fprintf(fid, '  %d. %s\n', t, top_failures{t});
        end
    else
        fprintf(fid, '  No failures detected.\n');
    end

    fclose(fid);
    fprintf('Saved summary: %s\n', summary_file);

    % Save failing cells list
    if summaryStats.cells_failed > 0
        failing_idx = ~pass_overall;
        failing_files = filenames(failing_idx);
        failing_reasons = failure_reasons_cell(failing_idx);

        fail_file = fullfile(outputDir, sprintf('QualityCheck_FailingCells_%s.txt', timestamp));
        fid = fopen(fail_file, 'w');
        fprintf(fid, 'FAILING CELLS (%d total)\n', length(failing_files));
        fprintf(fid, '=======================\n\n');
        for f = 1:length(failing_files)
            fprintf(fid, '%s\n  Failures: %s\n\n', failing_files{f}, failing_reasons{f});
        end
        fclose(fid);
        fprintf('Saved failing cells list: %s\n', fail_file);
    end

    fprintf('\nQuality check complete.\n');
end
