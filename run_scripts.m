image_directory = "/sample_image"; %UPDATE
microglia_path = "/sample_image_ch2.tif";%UPDATE
dapi_path = "/sample_image_ch1.tif";%UPDATE
fname = "sample_image";%UPDATE
%%
% %% Convert multi channel image to single channels if needed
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
%%
%update path name
microglia_path = "/sample_image_ch2.tif";%UPDATE
dapi_path = "/sample_image_ch1.tif";%UPDATE
histMatch_dir="/histMatchFolder";%UPDATE
pix2um=0.621;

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
   
extractMicroglia(image_directory,microglia_path, dapi_path,fname, pix2um,'useHistMatch',true,'histMatchDir',histMatch_dir);
    
    % 0. Optional Parameters:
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
    
microgliaFeatureEngineering(image_directory,pix2um)

