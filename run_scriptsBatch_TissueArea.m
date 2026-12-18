pix2um=0.621;
% Set the image directory

probeAreaNorm=struct();
k=1;

image_directorBase='/base/image/directory';
image_directoryBatch={ [image_directorBase 'subFolder1'] 
    [image_directorBase 'subFolder2']
    [image_directorBase 'subFolder3'] 
    [image_directorBase 'subFolder4'] 
    [image_directorBase 'subFolder5'] 
    [image_directorBase 'subFolder6'] 
    [image_directorBase 'subFolder7']};

for i=1:size(image_directoryBatch,1)

    image_directory=image_directoryBatch{i};
    file_info=getFileInfo(image_directory);

    for j=1:size(file_info,2)
        image_directory = file_info(j).folder;
        microglia_path = file_info(j).iba1;
        dapi_path = file_info(j).dapi;
        fname = file_info(j).id;
        disp(fname);
        probeAreaNorm(k).folder=image_directory;
        probeAreaNorm(k).fname=fname;
        probeAreaNorm(k).Area=calculateProbeArea(file_info(j),pix2um,true);
        k=k+1;

    end


end   

T=struct2table(probeAreaNorm);
cd(image_directorBase);
writetable(T,'probeHoleCalc.csv')



function file_info = getFileInfo(image_directory)

    
    % Batch Processing
    % Organize .tif files by removing ch# and color suffixes
    % Creates subfolders with unique file IDs and stores paths to DAPI/IBA1 images
    % Initialize storage for file paths
    file_info = struct();
    
    
    % Batch Processing
    % Organize .tif files by removing ch# and color suffixes
    % Creates subfolders with unique file IDs and stores paths to DAPI/IBA1 images
    
    
    % Get all .tif files
    tif_files = dir(fullfile(image_directory, '*.tif'));
    
    if isempty(tif_files)
        warning('No .tif files found in directory');
        return;
    end
    
    % Extract unique file IDs by removing _ch#_COLOR.tif suffix
    file_ids_cell = {};
    for i = 1:length(tif_files)
        filename = tif_files(i).name;
        % Extract everything before '_ch' using regexp
        % Pattern: capture everything before _ch followed by digits and underscore
        tokens = regexp(filename, '(.+)_ch\d+_', 'tokens');
        if ~isempty(tokens)
            file_ids_cell{i} = tokens{1}{1};
        else
            tokens = regexp(filename, '(.+)_C00\d+_', 'tokens');
            if ~isempty(tokens)
                file_ids_cell{i} = tokens{1}{1};
    
            else
                file_ids_cell{i} = '';
            end
        end
    end
    
    
    % Get unique file IDs (remove empty strings)
    unique_file_ids = unique(file_ids_cell(~cellfun('isempty', file_ids_cell)));
    
    % Initialize storage for file paths
    file_info = struct();
    
    % Process each unique file ID
    for idx = 1:length(unique_file_ids)
        current_id = unique_file_ids{idx};
    
        % Create subfolder with the file ID name
        subfolder_path = fullfile(image_directory, current_id);
        if ~isfolder(subfolder_path)
            mkdir(subfolder_path);
            fprintf('Created folder: %s\n', subfolder_path);
        end
    
        % Find matching files and copy them
        dapi_path = '';
        iba1_path = '';
    
        for i = 1:length(tif_files)
            filename = tif_files(i).name;
            if strcmp(file_ids_cell{i}, current_id)
                % Copy file to subfolder
                source_file = fullfile(image_directory, filename);
                dest_file = fullfile(subfolder_path, filename);
                copyfile(source_file, dest_file);
    
                % Store paths for DAPI and IBA1
                if endsWith(filename, '_DAPI.tif')
                    dapi_path = dest_file;
                elseif contains(filename, '_IBA1.tif')
                    iba1_path = dest_file;
                end
            end
        end
    
        % Store in structure for later access
        file_info(idx).id = current_id;
        file_info(idx).dapi = dapi_path;
        file_info(idx).iba1 = iba1_path;
        file_info(idx).folder = subfolder_path;
    end
    
    % Display results
    fprintf('\n========== File Organization Complete ==========\n');
    for i = 1:length(file_info)
        fprintf('\nFile ID: %s\n', file_info(i).id);
        fprintf('  Folder: %s\n', file_info(i).folder);
        fprintf('  DAPI:  %s\n', file_info(i).dapi);
        fprintf('  IBA1:  %s\n', file_info(i).iba1);
    end
    
    % Variables for accessing individual file paths (example for first file)
    if length(file_info) > 0
        dapi_tif_path = file_info(1).dapi;
        microglia_tif_path = file_info(1).iba1;
        fprintf('\n========== Variables Created ==========\n');
        fprintf('To access paths individually:\n');
        fprintf('  dapi_tif_path = file_info(idx).dapi\n');
        fprintf('  microglia_tif_path = file_info(idx).iba1\n');
        fprintf('where idx is the file index (1 to %d)\n', length(file_info));
    end


    return;
end
