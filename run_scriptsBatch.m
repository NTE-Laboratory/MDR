%% Convert multi channel image to single channel (If needed)

% image_directory = "/sample_image";
% microglia_path = "/sample_image_ch2_2.tif";
% dapi_path = "/sample_image_ch1_3.tif";
% fname = "sample_image";
% %% Convert multi channel image to single channel
% 
% data=imread(microglia_path);
% if size(data,3) > 1
%     % Separate the file parts
%     [filePath, name, ext] = fileparts(microglia_path);
% 
%     for i=1:size(data,3)
%         fname_tmp=fullfile(filePath,strcat(name,"_",num2str(i),ext));
%         imwrite(mat2gray(data(:,:,i)),fname_tmp);
%     end
% end
% 
% data=imread(dapi_path);
% if size(data,3) > 1
%     % Separate the file parts
%     [filePath, name, ext] = fileparts(dapi_path);
% 
%     for i=1:size(data,3)
%         fname_tmp=fullfile(filePath,strcat(name,"_",num2str(i),ext));
%         imwrite(mat2gray(data(:,:,i)),fname_tmp);
%     end
% end

%% Extract Microglia
%% 1. initialization
pix2um=0.621;
% Set the image directory
image_directory =  "/Users/documents/MATLAB/.../MDR/Histology_ex/Data/Folder Name"; % UPDATE THIS PATH
file_info=getFileInfoMDR(image_directory);
runMDR(file_info,pix2um);

%% Batch Processing
% Organize .tif files by removing ch# and color suffixes
% Creates subfolders with unique file IDs and stores paths to DAPI/IBA1 images

function file_info=getFileInfoMDR(image_directory)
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
        subfolder_path = fullfile(image_directory, [current_id, '.tif.frames']);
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
        file_info(idx).histFolder = image_directory;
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

end

%% Loop through file_info

function runMDR(file_info,pix2um)
    parfor i=1:size(file_info,2)
        image_directory = file_info(i).folder;
        microglia_path = file_info(i).iba1;
        dapi_path = file_info(i).dapi;
        fname = file_info(i).id;
        % Set the histMatch_directory
        histMatch_directory =  file_info(i).histFolder; % UPDATE THIS PATH


        % Optional Parameters:
            %   • 'iba1Thr' - IBA1 adaptive threshold sensitivity (default 0.1) 
            %   • 'minIba1Obj' - IBA1 min object size µm^2 for identifying potential cells (default 2.5) 
            %   • 'iba1SomaThr' - IBA1 intensity threshold for somas (default 0.13) 
            %   • 'dapiThr' - DAPI adaptive threshold sensitivity (default 0.5)
            %   • 'minDapiObj' - DAPI min object size µm^2 for identifying potential cell somas (default 3) 
            %   • 'useHistMatch' - Apply histogram matching (default false)
            %   • 'histMatchDir' - HistMatch folder directory (default '')
            %   • 'flatNum' - input parameter to homoCorrOIS (default 16)
            %   • 'edgeMarginMicrons' - min distance (µm) of centroid from border (default 15)
            %   • 'minSomaObj' - min segmented Soma size (µm^2) to qualify as a cell (default 5) 
            %   • 'maxSomaEccen' - Max eccentricity values for somas (default 1)
            %   • 'outputSize' - ROI height and width in pixels (default 200)
            %   • 'optimMode' - Displays figures to adjust parameters (default false)
            % Example: 
            % extractMicroglia(image_directory,microglia_path, dapi_path,fname, pix2um,'optimMode',true,'iba1Thr',0.15,'dapiThr',0.4,'useHistMatch',true,'histMatchDir','/hist/Match/Dir');


        extractMicroglia(image_directory,microglia_path, dapi_path,fname, pix2um,'optimMode',false,'useHistMatch',true,'histMatchDir',histMatch_directory);

            % Optional Parameters:
            %   • 'minSomaArea' - Minimum for a cell soma to be considered valid (default 15µm^2) 
            %   • 'gaussianSigmasMicrons' - sigma values for smoothing noise and estimating background respectively (default [1.5 50])
            %   • 'edgeMarginMicrons' - min distance (um) of centroid from border (default 15µm)
            %   • 'brightCoreThr' - Normalized intensity threshold for a pixel to count as a soma candidate core (default 0.2)
            %   • 'brightNeighborhoodThr' - Threshold on the locally averaged intensity for soma candidates (default 0.2)
            %   • 'maxValidSomaArea' - Enables size exclusion that would indicate the need for refining the soma mask (default 100µm^2)
            %   • 'phagoSomaArea' - Enables size threshold for specialized refining of the process mask for large, phagocytic cell (95µm^2)
            %   • 'processThr' - cell process adaptive threshold sensitivity (default 0.4) 
            %   • 'phagoSomaCirc' - Max circularity stat for indicating a cell is amoeboid (default 0.6)
            %   • 'phagoMaxProcessLength' - Max branch length if a cell is large and phagocytic (default 20µm)
            %   • 'minTotalProcessArea' - Minimum total process area to include branch stats (default 10µm^2)
            %   • 'optimMode' - Displays figures to adjust parameters (default false)
            %   • 'rerun' - Boolean to give the option of rerunning the analysis with edited masks rather than regenerating the final masks (default false). Not intended to be edited by the user. Used internally to remove overlapping cell processes. 
            % Example: 
        % microgliaFeatureEngineering(image_directory,pix2um,'optimMode',true,'gaussianSigmasMicrons',[1.5 50],'minSomaArea',20,'edgeMarginMicrons',15,'maxValidSomaArea',100,'phagoSomaArea',100,'processThr',0.4,'phagoSomaCirc',0.5,'phagoMaxProcessLength',10,'minTotalProcessArea',10);


        microgliaFeatureEngineering(image_directory,pix2um);
        close all;
    end

    image_directory=file_info(1).histFolder;
    [reportTable, summaryStats] = batchQualityCheckAlignedOutputs(image_directory);
end

