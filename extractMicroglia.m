%% Enter folder holding all the image frames to be processed
% for users, the code should just take in the image directory, the
% filenames for dapi and iba-1, and an overall identifying filename
% (ideally one that matches the image folder or raw images).

%for high throughput automated processing it is recommended that the user
%modify this and other scripts to loop through the overall image directory
%rather than manually inputting the directories for one image at a time. As
%long as naming conventions are the same across all images in the dataset
%this should be simple to do.

function extractMicroglia(image_directory,microglia_path, dapi_path,fname,pix2um, varargin)
    tic
image_directory=char(image_directory);
microglia_path=char(microglia_path);
dapi_path=char(dapi_path);
fname=char(fname);
%% 0. Optional Parameters:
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
    p = inputParser;
    addParameter(p, 'iba1Thr', 0.1);
    addParameter(p,'minIba1Obj',2.5);
    addParameter(p, 'iba1SomaThr', 0.13);
    addParameter(p, 'dapiThr', 0.5);
    addParameter(p,'minDapiObj',3);
    addParameter(p, 'useHistMatch', false);
    addParameter(p, 'histMatchDir', '');
    addParameter(p, 'flatNum', 16);
    addParameter(p, 'edgeMarginMicrons', 15);
    addParameter(p, 'minSomaObj', 5);
    addParameter(p, 'maxSomaEccen', 1);
    addParameter(p, 'outputSize', 200);
    addParameter(p, 'optimMode', false);
    

    parse(p, varargin{:});
    iba1Thr = p.Results.iba1Thr;
    minIba1Obj = p.Results.minIba1Obj;
    iba1SomaThr = p.Results.iba1SomaThr;
    dapiThr = p.Results.dapiThr;
    minDapiObj = p.Results.minDapiObj;
    useHistMatch = p.Results.useHistMatch;
    histMatchDir = p.Results.histMatchDir;
    flatNum = p.Results.flatNum;
    edgeMarginMicrons = p.Results.edgeMarginMicrons;
    minSomaObj = p.Results.minSomaObj;
    maxSomaEccen = p.Results.maxSomaEccen;
    outputSize = p.Results.outputSize;
    optimMode = p.Results.optimMode;
    if ~optimMode
        dbclear all in extractMicroglia;
    end
%% 1. Initialization & Setup
% 	• Input:
% 		○ direct: parent directory path.
% 		○ fname: base filename for the image series.
% 	• Navigate into the appropriate .tif.frames directory.
% 	• Delete any existing Microglia subfolder, then recreate it.
   
    maindir = image_directory;
    cd(maindir)
    microgliaDir = fullfile(maindir, "Microglia");
    if exist(microgliaDir, 'dir')
        rmdir(microgliaDir, 's');  % Delete directory
    end
    cd(maindir)
    mkdir("Microglia")

    %Need to have a variable that we can use to scale for different resolution
    %pix2um=0.621; %0.621um/px  %multiply to convert number of pixels to microns;
    um2pix=1/pix2um; %multiply to convert number of microns to pixels



%% 2. Load & Preprocess Iba-1 Image
% 	• Reads in the Iba-1 channel.
% 	• Converts to double precision, rescales intensities.
% 	• Matches histogram to sample_data.csv (standardized reference intensity distribution).
% 	• Intensity flatting and matching histogram again to standardized
% 	reference (flattened image)
%   • Binarize Iba-1 (iba1binMask), remove specks, and morphologically close (bw_closed).

   
    % Running this code separately and visualizing data (imshow(data)) will help identify the channel number.
    data = imread(microglia_path);   


    data = im2double(data(:,:,1)); %If you have a multi-channel image and you know the channel, you can edit this number. Alt you need to convert your image to a single channel first.
    data = rescale(data);
    
    if isempty(data)
        return;
    end
    
    %Find a sample image in your dataset that you want to histmatch all your other images to. Run
    %the sample data script to make the sample data csvs. Include it in the image directory.
    
    %Check if histmatch_raw.csv and histmatch_flatten.csv exists in the dir

    %Flattening number used with homocorOIS, modify this number as needed, decrease to make flattening more aggressive


    if useHistMatch && ~isempty(histMatchDir)
        filePath_rawHistMatch = fullfile(histMatchDir, 'histmatchIBA1_raw.csv');
        filePath_flatHistMatch = fullfile(histMatchDir, 'histmatchIBA1_flattened.csv');

        if isfile(filePath_rawHistMatch) && isfile(filePath_flatHistMatch)
            sample_data=load("histmatchIBA1_raw.csv");
            matched = imhistmatch(data, sample_data);

            data_flat=homocorOIS(matched,flatNum); 
            sample_flat=load("histmatchIBA1_flattened.csv");
            tmpim_iba1 = imhistmatch(data_flat, sample_flat);


            if optimMode
                figure(gcf),clf;
                subplot(2,2,1), imshow(sample_data), title('1. Reference Image')
                subplot(2,2,2), imshow(matched), title('2. Iba1 Matched');
                subplot(2,2,3), imshow(sample_flat), title('3. Reference Flattened'); 
                subplot(2,2,4), imshow(tmpim_iba1), title('4. Iba1 Flattened Matched');
                ST = dbstack; 
                eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
                disp('Iba1 HistMatching Complete.');
            end


        else
            tmpim_iba1=homocorOIS(data,flatNum); %Flatten without hist matching
            warning('Iba1 histmatch_flattened and histmatch_raw not found.');
        end
    else
        tmpim_iba1=homocorOIS(data,flatNum); %Flatten without hist matching
    end

    iba1Im=rescale(tmpim_iba1); % ensure the images is still [0,1]
    
    iba1binMask = iba1Im>adaptthresh(iba1Im,iba1Thr); %imbinarize(tmpim_iba1, iba1Thr); % 0.1 is 10% of the max, could be something to change
    %iba1Mask_clean = bwareaopen(iba1binMask, round(2.5*um2pix*um2pix,0));  % Removes objects smaller than 2.5um^2 area)

    iba1Mask_clean = bwareaopen(iba1binMask, round(minIba1Obj*um2pix*um2pix,0));  % Removes objects smaller than 2.5um^2 area (default, can be changed)


    %Morphological closing to connect nearby regions
    iba1Mask_closed = imclose(iba1Mask_clean, strel('disk', round(1*um2pix,0)));% Connects gaps <1um, by dilating then eroding (imclose)
    iba1Mask = bwlabel(iba1Mask_closed); % mask to be used in step 5

    if optimMode
        figure(gcf),clf;
        subplot(2,2,1), imshow(iba1Im), title('1. Flattened iba1 Signal')
        subplot(2,2,2), imshow(iba1binMask), title(strcat('2. Mask adaptive sensitivity=',num2str(iba1Thr)));
        subplot(2,2,3), imshow(iba1Mask_clean), title(strcat('3. Removed Objects <',num2str(minIba1Obj),'\mum^2')); 
        subplot(2,2,4), imshow(iba1Mask_closed), title(strcat('4. Connected gaps <1\mum'));
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Iba1Mask Complete.');
    end
        
%% 3. Load & Segment Nuclei (DAPI Channel)
% 	• Reads in DAPI
% 	• Intensity flattening (homocorOIS).
% 	• Enhance contrast, adaptive threshold, and clean small artifacts.
% 	• Watershed segmentation on distance transform → nucleus segmentation.
% 	• Label nuclei, display colored segmentation.

    img_dp = imread(dapi_path);
    
    img_dp = im2double(img_dp(:,:,1)); %If you have a multi-channel image and you know the channel, you can edit this number. Alt you need to convert your image to a single channel first.

    if useHistMatch && ~isempty(histMatchDir)
        filePath_rawHistMatch = fullfile(histMatchDir, 'histmatchDAPI_raw.csv');
        filePath_flatHistMatch = fullfile(histMatchDir, 'histmatchDAPI_flattened.csv');

        if isfile(filePath_rawHistMatch) && isfile(filePath_flatHistMatch)
            sample_data=load("histmatchDAPI_raw.csv");
            matched = imhistmatch(img_dp, sample_data);

            data_flat=homocorOIS(matched,flatNum); 
            sample_flat=load("histmatchDAPI_flattened.csv");
            tmpim_dapi = imhistmatch(data_flat, sample_flat);

            if optimMode
                figure(gcf),clf;
                subplot(2,2,1), imshow(sample_data), title('1. Reference Image')
                subplot(2,2,2), imshow(matched), title('2. DAPI Matched');
                subplot(2,2,3), imshow(sample_flat), title('3. Reference Flattened'); 
                subplot(2,2,4), imshow(tmpim_dapi), title('4. DAPI Flattened Matched');
                ST = dbstack; 
                eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
                disp('DAPI HistMatching Complete.');
            end

        else
            tmpim_dapi=homocorOIS(img_dp,flatNum); %Flatten without hist matching
            warning('DAPI histmatch_flattened and histmatch_raw not found.');
        end
    else
        tmpim_dapi=homocorOIS(img_dp,flatNum); %Flatten without hist matching
    end

    Igray = tmpim_dapi;
    Ienhanced = imadjust(Igray);  % Enhance contrast

    sigma1 = round(1*um2pix,0); % Smaller sigma for fine details, 1um
    sigma2 = round(30*um2pix,0); % Larger sigma for background suppression, 30um 
    gaussian1 = imgaussfilt(Ienhanced, sigma1); % Smoothing for noise reduction
    gaussian2 = imgaussfilt(Ienhanced, sigma2); % Smoothing for background estimation

    if optimMode
        figure(gcf),clf;
        subplot(2,2,1), imshow(tmpim_dapi), title('1. Flattened DAPI Signal');
        subplot(2,2,2), imshow(Ienhanced), title('2. Enhanced Contrast');
        subplot(2,2,3), imshow(gaussian1), title(strcat('3. Gaussian filter, Noise Reduction s1=',num2str(1),'\mum'));
        subplot(2,2,4), imshow(gaussian2), title(strcat('4. Gaussian filter, Background Estimation s2=',num2str(30),'\mum'));
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('DAPI Mask Part 1/3 Complete.');
    end   


    %Difference of Gaussians (DoG)
    dogFiltered = rescale(gaussian1 - gaussian2);

    %Gaussian (G)
    gFiltered = rescale(imgaussfilt(Ienhanced, sigma1) .* sigma1^2); 
    combinedResult = dogFiltered.*gFiltered;
    threshold = adaptthresh(combinedResult,dapiThr); %using default 0.5 sensitivity
    dapiBW = bwlabel(combinedResult > threshold);

    if optimMode
        figure(gcf),clf;
        subplot(2,2,1), imshow(dogFiltered), title('1. Difference of Gaussians (DoG)');
        subplot(2,2,2), imshow(gFiltered), title('2. Gaussian Filtered');
        subplot(2,2,3), imshow(combinedResult), title('3. DoG * G');
        subplot(2,2,4), imshow(dapiBW), title(strcat('4. Adaptive Threshold, Sensitivity=',num2str(dapiThr)));
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('DAPI Mask Part 2/3 Complete.');
    end  

    dapiBW_clean =bwlabel(dapiBW); % bwlabel(imopen(dapiBW, strel('disk', round(1*um2pix,0))));%Removing connections with diameter <1um, by eroding then dilating (imopen)

    % Removing particles that may be close to the edge of the image
    edgeMargin =round(edgeMarginMicrons*um2pix,0); % 15um from the edge, to make sure you can see the full cell if it has processes
    [rows, cols] = size(dapiBW_clean);
    
    % Get centroids of all ROIs
    stats = regionprops(dapiBW_clean, 'Centroid','PixelIdxList');
    centroids = cat(1, stats.Centroid);  % N x 2 array: [x, y]
    
    % Determine which centroids are far enough from the edge
    keep = (centroids(:,1) > edgeMargin) & ...
           (centroids(:,1) < (cols - edgeMargin)) & ...
           (centroids(:,2) > edgeMargin) & ...
           (centroids(:,2) < (rows - edgeMargin));
    
    % Remove ROIs too close to edge
    dapiBW_clean2 = false(size(dapiBW_clean));
    for k = 1:numel(stats)
        if keep(k)
            dapiBW_clean2(stats(k).PixelIdxList) = true;
        end
    end

    D = -bwdist(~dapiBW_clean2); %Distance transform: each pixel value is the inverse of the distance to the nearest background pixel, so values near the center of nuclei will be lower (due to inverting)
    mask = imextendedmin(D, 4);  % Impose minima to prepare for watershed. Controls seed generation (lower = more seeds). finds regional minima in D where distance value drops by at least 4. 
    D2 = imimposemin(D, mask); %modifies D so it only includes those nuclei in mask
    L = watershed(D2);
    dapiBW_WS=dapiBW_clean2;
    dapiBW_WS(L == 0) = 0;  % Clear watershed ridge lines
    dapiBW_open = bwareaopen(dapiBW_WS, round(minDapiObj*um2pix*um2pix,0)); %Removes regions with an area <3um^2 (default, can be changed)
    dapiMask=imdilate(dapiBW_open,1);
    cc = bwconncomp(dapiMask);
    nucleiLabel = labelmatrix(cc);

    if optimMode
        figure(gcf),clf;
        subplot(2,2,1), imshow(dapiBW_clean), title(strcat('1. Remove Connections <1\mum'));
        subplot(2,2,2), imshow(dapiBW_clean2), title(strcat('2. Remove Nuclei with Centroids <',num2str(edgeMarginMicrons),'\mum from border'));
        subplot(2,2,3), imshow(dapiBW_WS), title('3. Cleared Watershed Ridges');
        subplot(2,2,4), imshow(dapiMask), title(strcat('4. Removes Regions with area <',num2str(minDapiObj),'\mum^2'));
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('DAPI Mask Part 3/3 Complete.');
    end 
    
%% 4. Assign microglia somas to nuclei
% 	• Identify microglia somas that are in plane with the image (bright, round) from the Iba1 signal to
% 	compare with DAPI
% 	• Discard all nuclei that do not overlap sufficiently with microglia
% 	somas
% 	• Merge nuclei that are very close together to avoid duplicates
% 	• Assign each nucleus to the soma it overlaps with the most
% 	• If multiple nuclei map to the same soma, keep only the nucleus with
% 	the largest overlap

    cd('Microglia')
    somaMask_thr = iba1Im > iba1SomaThr; %making another mask from the iba1 image at a higher threshold
    somaMask_size = bwareaopen(somaMask_thr, round(minSomaObj*um2pix*um2pix,0));  % Removes objects smaller than 5um^2 area
    somaMaskClose = imclose(somaMask_size, strel('disk', round(2*um2pix,0))); %Connects gaps <2um, by dilating then eroding (imclose), closes holes
    somaMaskOpen = imopen(somaMaskClose, strel('disk', round(1*um2pix,0))); %Removing connections with diameter <1um, by eroding then dilating (imopen), remove processes from brigher cells
    
   if optimMode
        figure(gcf),clf;
        subplot(2,2,1), imshow(somaMask_thr), title(strcat('1. Soma Mask using intensity threshold=',num2str(iba1SomaThr)));
        subplot(2,2,2), imshow(somaMask_size), title(strcat('2. Removed objects <3\mum^2'));
        subplot(2,2,3), imshow(somaMaskClose), title('3. Connected gaps <2\mum');
        subplot(2,2,4), imshow(somaMaskOpen), title('4. Remove connections <1\mum');
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Soma Mask Part 1/3 Complete.');
    end 

    somaStatsTmp = regionprops(somaMaskOpen, 'Centroid', 'PixelIdxList');
    somaCentroids = cat(1, somaStatsTmp.Centroid);

    % Determine which centroids are far enough from the edge
    if size(somaCentroids,2)>1
        keep = (somaCentroids(:,1) > edgeMargin) & ...
               (somaCentroids(:,1) < (cols - edgeMargin)) & ...
               (somaCentroids(:,2) > edgeMargin) & ...
               (somaCentroids(:,2) < (rows - edgeMargin));
        % Remove ROIs too close to edge
        somaMaskClean = false(size(somaMaskOpen));
        for k = 1:numel(somaStatsTmp)
            if keep(k)
                somaMaskClean(somaStatsTmp(k).PixelIdxList) = true;
            end
        end
    
        soma_stats = regionprops(somaMaskClean, 'Area', 'Eccentricity', 'PixelIdxList');
    
        round_soma = [soma_stats.Eccentricity] <= maxSomaEccen; %default 1
        
        % Initialize a blank mask
        somaMaskRound = false(size(somaMaskClean));
        
        % Loop through only the ROIs that are round
        for k = find(round_soma)          % indices where round_soma is true
            somaMaskRound(soma_stats(k).PixelIdxList) = true;
        end
        
        somaMask= bwlabel(somaMaskRound);

    else
        keep=[];

        somaMaskClean=somaMaskOpen;
        somaMaskClean=somaMaskOpen;
        somaMask= bwlabel(somaMaskClean);
        warning([fname,' failed to generate somas.'])
        return;
    end
    


    if optimMode
        figure(gcf),clf;
        subplot(2,2,1), imshow(somaMaskClean), title(strcat('1. Removed objects with Centroids <',num2str(edgeMarginMicrons),'\mum from border'));
        subplot(2,2,2), imshow(somaMaskRound), title(strcat('2. Removed objects eccentricity >',num2str(maxSomaEccen)));
        subplot(2,2,3), imshow(rescale((somaMask>0)+((iba1Mask>0)*2))); title('3. Soma Mask and Iba1Mask');
        subplot(2,2,4), show(labeloverlay(double(somaMask), nucleiLabel> 0)); title('4. All Nuclei Overlay on Soma Mask');
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Soma Mask Part 2/3 Complete.');
    end 

    %Export DAPI mask over the Iba1 Soma Mask
    figure(gcf); clf;
    
    imshow(somaMask>0);  % show soma mask
    hold on;
    boundaries = bwboundaries(nucleiLabel > 0);  % outlines of all nuclei
    for k = 1:length(boundaries)
        b = boundaries{k};
        plot(b(:,2), b(:,1), 'r', 'LineWidth', .75); % red outlines
        hold on;
    end
    
    title('All DAPI Mask Outline over Iba1 Soma Mask');
    exportgraphics(gcf, [fname '_nucleus_overIBA1SomaMask.tif'], 'Resolution', 300);

    %Filter DAPI ROIs to only keep ones with overlap with somas

    nucCC = bwconncomp(nucleiLabel);
    keepIdx = false(1, nucCC.NumObjects);

    for i = 1:nucCC.NumObjects
        pixels = nucCC.PixelIdxList{i};
        overlap = sum(somaMask(pixels));  % Iba-1 signal within nucleus
        fracOverlap = overlap / numel(pixels);
        if fracOverlap > 0.01
            keepIdx(i) = true;
        end
    end

    colocNucleiMask = bwlabel(ismember(labelmatrix(nucCC), find(keepIdx)));
    
    % Collapse nuclei that are very close together
    collapsedMask = bwlabel(imclose(colocNucleiMask, strel('disk', round(2*um2pix,0)))); %Connects gaps <2um, by dilating then eroding (imclose), closes holes

    filteredNucleiMask = collapsedMask;

    nuc2soma = [];

    for i =1:max(collapsedMask,[],"all")
        roiMask = (collapsedMask == i);
        p = somaMask(roiMask);
        s = mode(p(p~=0));
        nuc2soma(i,1:3)=[i,s,length(p(p~=0))];
    end
    keepIdx = true(1, max(collapsedMask,[],"all"));
    col2 = nuc2soma(:,2);
    col3 = nuc2soma(:,3);
    
    % Find all unique values in column 2
    [uniqueVals, ~, idx] = unique(col2);
    
    rowsToRemove = [];
    
    for i = 1:length(uniqueVals)
        % Get indices of rows with this value in column 2
        v = uniqueVals(i);
        dupRows = find(col2==v);
        
        if numel(dupRows) > 1  % only if duplicates exist
            % Find the maximum value in column 3 among duplicates
            maxVal = max(col3(dupRows));
            
            % Keep rows with maxVal, mark the others for removal
            removeRows = dupRows(col3(dupRows) < maxVal);
            keepIdx(removeRows)=false;
        end
    end

    for i =1:length(keepIdx)
        if keepIdx(i)==false
            filteredNucleiMask(collapsedMask == i) = 0; 
        end
    end

    filteredNucleiMask = bwlabel(filteredNucleiMask); 
    
    %combine the three masks iba1 soma mask, iba1 full cell mask, dapi mask
    rgbMask(:,:,1)=double(somaMask>0);
    rgbMask(:,:,2)=double(iba1Mask>0);
    rgbMask(:,:,3)=double(dapiMask>0);

    if optimMode
        figure(gcf),clf;
        subplot(2,2,1), imshow(colocNucleiMask), title('1. Co-localized DAPI with IBA1 Somas');
        subplot(2,2,2), imshow(collapsedMask), title('2. Collapse ROIs with <2\mum gaps');
        subplot(2,2,3), imshow(filteredNucleiMask), title('3. Filter out ROIs without Soma Overlap');
        subplot(2,2,4), show(rgbMask), title('4. R=soma G=cell B=DAPI');
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Soma Mask Part 3/3 Complete.');
    end 
    
    figure(gcf),clf;
    imshow(data, []);
    hold on;
    boundaries = bwboundaries(filteredNucleiMask>0);
    for k = 1:length(boundaries)
        b = boundaries{k};
        plot(b(:,2), b(:,1), 'r', 'LineWidth', 0.75);
        hold on;
    end

    title('Microglia Nuclei Overlapping with Iba-1 Signal');
    exportgraphics(gcf, [fname '_nucleus_overIBA1.tif'], 'Resolution', 300);
    imwrite(rgbMask,[fname '_soma_microglia_nucleiMasks.tif']); %Exporting the masks as a three channel RGB tif that can be loaded and evaluated later

    
%% 5. Extract Per-Nucleus Microglia Snippets
% 	• For each nucleus:
% 	• Get centroid (soma or nucleus)
% 	• Extract N×N pixel snippets of microglia mask (snippetMasks) and Iba-1 intensity (snippetIm).
% 	• Pad snippets to uniform size.

    nucleiLabel = filteredNucleiMask; 
    removeMaskIDX = []; %Mask IDs that are invalid and will be removed
    
    numNuclei = max(nucleiLabel(:));

    %Output size default is 200 pixels
    halfBox = floor(outputSize / 2);
    snippetMasks = cell(numNuclei, 1);      % store per-nucleus snippet
    snippetSomaMasks = cell(numNuclei, 1);      % store per-nucleus snippet
    snippetIm = cell(numNuclei, 1);     % store per-nucleus snippet
    centroid_list = [];
    
    % Pad images to avoid edge issues
    padSize = halfBox;
    paddedIba1 = padarray(iba1Mask, [padSize padSize], 0, 'both');
    paddedSoma = padarray(somaMask, [padSize padSize], 0, 'both');
    paddedData = padarray(iba1Im, [padSize padSize], 0, 'both');
    paddedNucleiLabel = padarray(nucleiLabel, [padSize padSize], 0, 'both');
    
    % Update rows/cols after padding
    [rows, cols] = size(paddedIba1);
    
    % Label somaMask regions
    somaStats = regionprops(somaMask, 'Centroid', 'PixelIdxList');

    for k = 1:numNuclei
        % Original nucleus mask
        nucMask = (nucleiLabel == k);
        nucPixels = find(nucMask);
  
        % Find soma ROI with maximal overlap
        maxOverlap = 0;
        bestCentroid = [];
        for s = 1:numel(somaStats)
            overlap = numel(intersect(nucPixels, somaStats(s).PixelIdxList));
            fracOverlap = overlap / numel(nucPixels);
            if fracOverlap > maxOverlap
                maxOverlap = fracOverlap;
                bestCentroid = round(somaStats(s).Centroid);
            end
        end
    
        % Fallback to geometric centroid if no overlap (mainly for error
        % handling, later on microglia with no soma are removed)
        if isempty(bestCentroid)
            s = regionprops(nucMask, 'Centroid');
            bestCentroid = round(s.Centroid);
        end

        % Shift centroid for padding
        bestCentroidPadded = bestCentroid + padSize;
    
        centroid_list = [centroid_list; bestCentroidPadded];
    
        % Extract snippet centered on centroid
        r1 = bestCentroidPadded(2) - halfBox + 1;
        r2 = bestCentroidPadded(2) + halfBox;
        c1 = bestCentroidPadded(1) - halfBox + 1;
        c2 = bestCentroidPadded(1) + halfBox;
    
        snippetMasks{k} = paddedIba1(r1:r2, c1:c2);
        snippetSomaMasks{k} = paddedSoma(r1:r2, c1:c2);
        snippetIm{k} = paddedData(r1:r2, c1:c2);
    end
    
    targetSize = [outputSize, outputSize];
    % Preallocate 3D array
    ex_Mask = NaN(targetSize(1), targetSize(2), numNuclei);
    ex_somaMask = NaN(targetSize(1), targetSize(2), numNuclei);
    
    for i = 1:numNuclei
        snip = snippetMasks{i};
        snipSoma = snippetSomaMasks{i};
        [rows, cols] = size(snip);
        
        % Calculate padding needed
        rowPad = max(0, targetSize(1) - rows);
        colPad = max(0, targetSize(2) - cols);
        
        % Padding for top/bottom and left/right
        topPad = floor(rowPad/2);
        bottomPad = ceil(rowPad/2);
        leftPad = floor(colPad/2);
        rightPad = ceil(colPad/2);
        
        % Pad with zeros (background)
        paddedMask = padarray(snip, [topPad, leftPad], 0, 'pre');
        paddedMask = padarray(paddedMask, [bottomPad, rightPad], 0, 'post');
        paddedSomaMask = padarray(snipSoma, [topPad, leftPad], 0, 'pre');
        paddedSomaMask = padarray(paddedSomaMask, [bottomPad, rightPad], 0, 'post');
        % Assign into 3D array
        ex_Mask(:,:,i) = paddedMask;
        ex_somaMask(:,:,i) = paddedSomaMask;

        %Mask size validation, exclude masks that cover more than 90% of
        %the ROI

        if sum(ex_Mask(:,:,i)>0,"all")>(size(ex_Mask(:,:,i),1)*size(ex_Mask(:,:,i),2))*0.75
            removeMaskIDX = [removeMaskIDX; i];
            if optimMode
                warning(strcat('Mask ID#',num2str(i),' Cell Mask >75% of Snippet.'));
            end
        end

        if sum(ex_somaMask(:,:,i)>0,"all")>(size(ex_somaMask(:,:,i),1)*size(ex_somaMask(:,:,i),2))*0.75
            removeMaskIDX = [removeMaskIDX; i];
            if optimMode
                warning(strcat('Mask ID#',num2str(i),' Soma Mask >75% of Snippet.'));
            end
        end
    end


    if optimMode
        if anynan(ex_Mask)
            warning('Some indeces in ex_Mask contain NaN values');
        end
        if anynan(ex_somaMask)
            warning('Some indeces in ex_somaMask contain NaN values');
        end
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Debugging Creating Cell Snippets Part 1/3 Complete.');
    end 

%% 6. Align Microglia Masks
% 	• Compute centroids of masks.
% 	• Translate each mask to align with mean/median centroid.
% 	• Handle NaNs (empty masks).
% 	• Save aligned masks (alignedMasks).
    
    % Align masks to common centroid
    [numRows, numCols, numMasks] = size(ex_somaMask);
    somaCentroids = NaN(numMasks, 2);
    x0=halfBox;
    y0=halfBox;


    % Step 1: Compute centroids
    for k = 1:numMasks
        stats = regionprops(bwlabel(ex_somaMask(:,:,k)), 'Centroid');
        if ~isempty(stats)
            stats_arr=reshape(cell2mat({stats.Centroid}),2,size(stats,1))';
            distances = sqrt((stats_arr(:,1) - x0).^2 + (stats_arr(:,2) - y0).^2);
            [~, idx] = min(distances);
            somaCentroids(k,:) = stats(idx).Centroid;
            if optimMode
                scatter(stats_arr(:,1),stats_arr(:,2),'.k');
                hold on;
                scatter(somaCentroids(k,1),somaCentroids(k,2),'.r');
                hold on;
            end
        elseif optimMode
            warning(strcat('No soma in Mask ID#',num2str(k),'.'));
        end
    end

    if optimMode
        axis tight;
        xlabel('Y-Coordinate (pixels)');
        ylabel('X-Coordinate (pixels)');
        title('Red=Selected Centroid');
        if anynan(somaCentroids)
            warning('Indeces in somaCentroids contain NaN values');
        end

        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Debugging Creating Cell Snippets Part 2/3 Complete.');
    end 
       
    
    % Step 2: Compute reference centroid (mean or median if outlier)
    refCentroid = [x0 y0];%median(centroids,1,'omitnan');
    % if any(meanCentroid > 65)   % check for outlier mean, adjust from output size
    %     meanCentroid = median(centroids,1,'omitnan');
    % end
    
    % Step 3: Align masks
    alignedMasks = zeros(size(ex_Mask));
    alignedSnippetIm = cell(numMasks, 1);  
    
    
    for k = 1:numMasks
        if all(~isnan(somaCentroids(k,:)))
            shift = round(somaCentroids(k,:) - refCentroid,0);
            alignedMasks(:,:,k) = imtranslate(ex_Mask(:,:,k), -shift,'FillValues', 0);
            alignedSnippetIm{k} = imtranslate(snippetIm{k}, -shift);
        else
            %Don't shift the mask if the soma centroid is NaN
            alignedMasks(:,:,k) = ex_Mask(:,:,k); % keep as is
            alignedSnippetIm{k}=NaN;
            removeMaskIDX = [removeMaskIDX; k];

            if optimMode
                warning(strcat('MaskID:',num2str(k),'marked to remove due to non-existent soma mask in ROI: '));
            end 
            
        end
    end

    if optimMode
        if ~isempty(removeMaskIDX)
            warning(strcat('Updated IDs to remove: ',mat2str(unique(removeMaskIDX))));
        end
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Debugging Aligning Cell Snippets to soma Part 3/3 Complete.');
    end 
    
    [numRows, numCols, numMasks] = size(alignedMasks);
    elapsedTime = toc; 
    fprintf('Finished mask creation and alignment: %.4f s.\n', elapsedTime);
    
%% 7. Remove Duplicate Microglia
% 	• Pairwise mask comparison using IoU > 0.9 (high similarity threshold).
% 	• Merge overlapping masks; remove duplicates.
% 	• Parallel processing to save time.
    
    iouMatrix = zeros(numMasks, numMasks);
    diceMatrix = zeros(numMasks, numMasks);
    
    % Compute pairwise similarity
    tic;

    parfor i = 1:numMasks %can be changed to a regular for loop if parallel processing is not possible on your device
        if ~ismember(i,removeMaskIDX)
            for j = 1:numMasks
                if ~ismember(j,removeMaskIDX)
                    
                    disp(['Comparing ',num2str(i),' with ',num2str(j)]);

                    mask1 = alignedMasks(:, :, i);
                    mask2 = alignedMasks(:, :, j);
            
                    % Align the masks
                    crossCorr = normxcorr2(mask2, mask1);
                    [~, maxIndex] = max(crossCorr(:));
                    [yPeak, xPeak] = ind2sub(size(crossCorr), maxIndex);
                    offsetX = xPeak - size(mask2,2);
                    offsetY = yPeak - size(mask2,1);
                    registeredMask2 = imtranslate(mask2, [offsetX, offsetY]);
            
                    % Compute IoU
                    intersection = sum(mask1 & registeredMask2, 'all');
                    union = sum(mask1 | registeredMask2, 'all');
                    iouMatrix(i, j) = intersection / union;
                end
            end
        end
    end
     
    elapsedTime = toc; 
    fprintf('Finished Pairwise-Comparison:: %.4f s.\n', elapsedTime);

    tic;
    threshold = 0.90; % IoU threshold - need high threshold to avoid affecting amoeboid cells

    pairs = [];
    % Loop through the IoU matrix to find pairs with IoU > threshold
    for i = 1:numMasks
        for j = i+1:numMasks % Avoid duplicate pairs and self-comparison
            if iouMatrix(i, j) > threshold
                pairs = [pairs; i, j]; % Store the pair
            end
        end
    end

    % Loop through the pairs and display overlays, isolate as many duplicates as possible
    duplicateMasksIDX = [];
    for k = size(pairs, 1):-1:1
        if(k <= size(pairs,1))
            i = pairs(k, 1);
            j = pairs(k, 2);
            duplicateMasksIDX = [duplicateMasksIDX;j]; %Remove just one of the pairs

            if optimMode
               figure(gcf), clf;
               subplot(1,2,1), imshow(alignedMasks(:,:,i));
               title(strcat('MaskID #',num2str(i)));
               subplot(1,2,2), imshow(alignedMasks(:,:,j));
               title(strcat('MaskID #',num2str(j)));
    
                ST = dbstack; 
                eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
                warning(strcat('Mask ID#',num2str(j),' marked for removal.'));
            end

        end
    end
    
    %Remove the indicated masks from above, update the ex_Masks, alignedMasks and snippetIm
    removeIDX = unique([removeMaskIDX; duplicateMasksIDX]);


    for k=length(removeIDX):-1:1
        ex_Mask(:,:,removeIDX(k)) = [];
        alignedMasks(:,:,removeIDX(k)) = [];
        centroid_list(removeIDX(k),:) = [];
        snippetIm(removeIDX(k)) = [];
        alignedSnippetIm(removeIDX(k))=[];
    end

    elapsedTime = toc; 
    fprintf('Finished Removing Duplicates: %.4f s.\n', elapsedTime);


    if optimMode
        warning(strcat('Masks removed count:',num2str(length(removeIDX))));
        warning(strcat('Finalized ID #s to remove: ',mat2str(removeIDX)));
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Debugging Quality Check for Duplicates Part 1/1 Complete.');
    end

%% 8. Export Microglia
% • For each microglia ROI:
% 	○ Save:
% 		§ Binary mask (_mask.tif).
% 		§ Aligned mask (_alignedMask.tif).
% 		§ snippetIm intensity snippet (_im.tif).

    cd(maindir)
    cd('Microglia')
    numRegions = size(ex_Mask,3);
    
    if optimMode
        disp(strcat('Original Number of Nuclei: ',num2str(numNuclei)));
        disp(strcat('Number of Nuclei Post Quality Check: ',num2str(numRegions)));
        if numRegions~=numNuclei-length(removeIDX)
         warning('Mismatch in number of cells post quality check.');
        end
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Extract Microglia Debugging Complete. Continue to complete export.');
    end
    
    
    for k = 1:numRegions 
        fname = char(fname);
        baseName = [fname '_microgliaID' char(num2str(k)) '_Loc' char(num2str(round(centroid_list(k,1)))) '_' char(num2str(round(centroid_list(k,2))))];
        % All of these are stored in a [0,1] manner, so we multiply them
        imwrite(uint16((2^16)*snippetMasks{k}), [baseName '_mask.tif']); %original mask
        imwrite(uint16((2^16)*alignedMasks(:,:,k)), [baseName '_alignedMask.tif']); %aligned mask
        imwrite(uint16((2^16)*snippetIm{k}), [baseName '_im.tif']); %original iba1 image
        imwrite(uint16((2^16)*alignedSnippetIm{k}), [baseName '_alignedIm.tif']); %aligned iba1 image
    end
    elapsedTime = toc; 
    fprintf('Finished exporting microglia for %s: %.4f s.\n', fname, elapsedTime);
end

