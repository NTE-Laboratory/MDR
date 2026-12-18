function [measurements, skeletonMask, somaMask, cellBodyMask, validationPass] = processMicroglia(im,mask,pix2um,varargin)
    

    %% 0. Optional Parameters:
    %   • 'minSomaAreaMicrons' - Minimum for a cell soma to be considered valid (default 15µm^2) 
    %   • 'gaussianSigmasMicrons' - sigma values for smoothing noise and estimating background respectively (default [1.5 50])
    %   • 'edgeMarginMicrons' - min distance (µm) of centroid from border (default 15µm)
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
   
    
        um2pix=1/pix2um;
        p = inputParser;
        addParameter(p, 'rerun', false);
        addParameter(p, 'minSomaAreaMicrons', 15);
        addParameter(p, 'gaussianSigmasMicrons', [1.5 50]);
        addParameter(p, 'edgeMarginMicrons', 15);
        addParameter(p, 'brightCoreThr', 0.2);
        addParameter(p, 'brightNeighborhoodThr', 0.2);
        addParameter(p, 'maxValidSomaArea', 100);
        addParameter(p, 'phagoSomaArea', 95);
        addParameter(p, 'processThr', 0.4);
        addParameter(p, 'phagoSomaCirc', 0.6);
        addParameter(p, 'phagoMaxProcessLength', 20);
        addParameter(p, 'minTotalProcessArea', 10);
        addParameter(p, 'optimMode', false);
    
        parse(p, varargin{:});
        rerun = p.Results.rerun;
        minSomaAreaMicrons = p.Results.minSomaAreaMicrons;
        gaussianSigmasMicrons = p.Results.gaussianSigmasMicrons;
        edgeMarginMicrons = p.Results.edgeMarginMicrons;
        brightCoreThr = p.Results.brightCoreThr;
        brightNeighborhoodThr = p.Results.brightNeighborhoodThr;
        maxValidSomaArea = p.Results.maxValidSomaArea;
        phagoSomaArea = p.Results.phagoSomaArea;
        processThr = p.Results.processThr;
        phagoSomaCirc = p.Results.phagoSomaCirc;
        phagoMaxProcessLength = p.Results.phagoMaxProcessLength;
        minTotalProcessArea = p.Results.minTotalProcessArea;
        optimMode = p.Results.optimMode;
        if ~optimMode
            dbclear all in processMicroglia;
        end

        measurements=NaN;
        skeletonMask=NaN;
        cellBodyMask=NaN;
        procMask=NaN;

        validationPass=false;

    %0.5 if rerun is true
    if rerun

        cellBodyMask=mask>0;
        somaMask=mask>1;

        if bwarea(cellBodyMask)>round(minSomaAreaMicrons*um2pix*um2pix,0) && bwarea(somaMask)>round(minSomaAreaMicrons*um2pix*um2pix,0) %minumum soma area
            %if either are empty return;
            procMask=cellBodyMask & ~somaMask;
            [skeletonMask,somaMask, cellBodyMask, procMask] = skeletonizeProcesses(somaMask, cellBodyMask, procMask,pix2um,varargin{:});

            if ~(anynan(skeletonMask))
            
                [measurements] = extractMeasurements(im, somaMask, skeletonMask, cellBodyMask,pix2um,varargin{:});
                
                if (isstruct(measurements))
    
                    disp('Valid measurements saved.');
                    validationPass=true;
                    return;
    
                else
                    warning('Process measurements were invalid; skipping image.');
                    validationPass=false;
                    return;
                end
            else
                    
                warning('Skeleton mask was invalid; skipping image.');
                validationPass=false;
                return;
    
                
            end

        else
            warning(['Reprocessed cell soma area <',num2str(minSomaAreaMicrons),char(181),'m',char(178), '; skipping image.']);
            validationPass=false;
            return;
        end
        return;
    end
    %1. Isolate the cell soma from process
    % Use image filtering + morphological analysis to identify the soma region
    [somaMask, cellBodyMask, procMask] = isolateCellBody(im,mask,pix2um,varargin{:});

    if bwarea(somaMask)>round(minSomaAreaMicrons*um2pix*um2pix,0) %minumum soma area is 15um^2
        if optimMode
            figure(gcf),clf;
            subplot(2,2,1);
            imshow(im), title('1. Raw Image');
        end

        [skeletonMask,somaMask, cellBodyMask, procMask] = skeletonizeProcesses(somaMask, cellBodyMask, procMask,pix2um,varargin{:});
        
        
        if ~(anynan(skeletonMask))
            
            [measurements] = extractMeasurements(im, somaMask, skeletonMask, cellBodyMask,pix2um,varargin{:});
            
            if (isstruct(measurements))

                disp('Valid measurements saved.');
                validationPass=true;
                return;

            else
                warning('Process measurements were invalid; skipping image.');
                validationPass=false;
                return;
            end
        else
                
            warning('Skeleton mask was invalid; skipping image.');
            validationPass=false;
            return;

            
        end
    else


        warning(['Cell soma area <',num2str(minSomaAreaMicrons),char(181),'m',char(178), '; skipping image.']);
        measurements=NaN;
        skeletonMask=NaN;
        cellBodyMask=NaN;
        return;
    end
end

function [somaMask, cellBodyMask, procMask] = isolateCellBody(im,mask,pix2um,varargin)
    
    %% 0. Optional Parameters:
    %   • 'minSomaAreaMicrons' - Minimum for a cell soma to be considered valid (default 15µm^2) 
    %   • 'gaussianSigmasMicrons' - sigma values for smoothing noise and estimating background respectively (default [1.5 50])
    %   • 'edgeMarginMicrons' - min distance (µm) of centroid from border (default 15µm)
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
   
    
        um2pix=1/pix2um;
        p = inputParser;
        addParameter(p, 'rerun', false);
        addParameter(p, 'minSomaAreaMicrons', 15);
        addParameter(p, 'gaussianSigmasMicrons', [1.5 50]);
        addParameter(p, 'edgeMarginMicrons', 15);
        addParameter(p, 'brightCoreThr', 0.2);
        addParameter(p, 'brightNeighborhoodThr', 0.2);
        addParameter(p, 'maxValidSomaArea', 100);
        addParameter(p, 'phagoSomaArea', 95);
        addParameter(p, 'processThr', 0.4);
        addParameter(p, 'phagoSomaCirc', 0.6);
        addParameter(p, 'phagoMaxProcessLength', 20);
        addParameter(p, 'minTotalProcessArea', 10);
        addParameter(p, 'optimMode', false);
    
        parse(p, varargin{:});
        rerun = p.Results.rerun;
        minSomaAreaMicrons = p.Results.minSomaAreaMicrons;
        gaussianSigmasMicrons = p.Results.gaussianSigmasMicrons;
        edgeMarginMicrons = p.Results.edgeMarginMicrons;
        brightCoreThr = p.Results.brightCoreThr;
        brightNeighborhoodThr = p.Results.brightNeighborhoodThr;
        maxValidSomaArea = p.Results.maxValidSomaArea;
        phagoSomaArea = p.Results.phagoSomaArea;
        processThr = p.Results.processThr;
        phagoSomaCirc = p.Results.phagoSomaCirc;
        phagoMaxProcessLength = p.Results.phagoMaxProcessLength;
        minTotalProcessArea = p.Results.minTotalProcessArea;
        optimMode = p.Results.optimMode;


        
    if ~isequal(size(im), size(mask))
        somaMask=NaN;
        cellBodyMask=NaN;
        procMask=NaN;
        warning('Image and Mask are not the same dimensions.')
        return;
    end


    % 1. Smooth image at two scales
    % 	• Precompute Gaussian filters
    % 	• Take the Difference of Gaussians (DoG) to highlight soma
    % 	• Take the Contrast-Enhanced Gaussian to sharpen features
    % 	• Normalize intensity range
    gaussianFilter1 = fspecial('gaussian', size(im), gaussianSigmasMicrons(1)*um2pix); %default 1.5um
    gaussianFilter2 = fspecial('gaussian', size(im), gaussianSigmasMicrons(2)*um2pix); %default 50um
    

    gaussian1 = imfilter(im, gaussianFilter1, 'same'); % Smoothing for noise reduction
    gaussian2 = imfilter(im, gaussianFilter2, 'same'); % Background estimation

    dogFiltered = rescale(gaussian1 - gaussian2);

    gFiltered = rescale(imfilter(im, gaussianFilter1, 'same') .* 2^2); 
    combinedResult = dogFiltered .* gFiltered;
    combinedResult(combinedResult < 0.001) = NaN;

    combinedResultNorm = rescale(combinedResult);

    if optimMode
        figure(gcf),clf,subplot(2,2,1);
        imshow(im);
        title('1. Raw Image');
        subplot(2,2,2);
        imshow(combinedResultNorm);
        title('2. Filtered Image');
    end
    

    imgFiltered=combinedResultNorm;
    imgFiltered(isnan(combinedResultNorm)) = 0;

    % 2: Restrict detection to central ROI (extraction already centered soma in image)
    imageCenter = size(im)/2;
    [xx, yy] = meshgrid(1:size(im,2), 1:size(im,1));
    distances = sqrt((xx - imageCenter(2)).^2 + (yy - imageCenter(1)).^2);
    maxDistance = min(imageCenter) * 0.3; % 30% of image radius, can be tweaked
    centralMask = distances <= maxDistance;
    combinedResultNorm(~centralMask) = 0; % zero out everything outside center
    combinedResultNorm(isnan(combinedResultNorm)) = 0;

    % 3. Detect soma candidates as bright regions.
    % 	• Smooth with local average filter to emphasize bright areas
    % 	• Label soma candidate rois
    neighborhoodRadius = round(1*um2pix,0)*2+1; %set neighborhood to be about 3um while keeping the pixel count odd
    avgFilter = fspecial('disk', neighborhoodRadius);
    localMean = imfilter(combinedResultNorm, avgFilter, 'replicate');
    brightCore = combinedResultNorm > brightCoreThr;
    brightNeighborhood = localMean > brightNeighborhoodThr;
    somaCandidates = brightCore & brightNeighborhood;
    labeled = bwlabel(somaCandidates);
    stats = regionprops(labeled, combinedResultNorm, ...
        'PixelIdxList', 'Area', 'Centroid', 'MeanIntensity');

    
    % 4. Handle very large regions with morphological opening (breaking up
    % areas connected by thin connections)
    if ~isempty(stats)
        % Find largest candidate area
        maxArea = max([stats.Area]);
        
        if maxArea > maxValidSomaArea*um2pix*um2pix   % threshold for "really big soma"
            se = strel('disk', round(2.5*um2pix,0));
            somaCandidates = imopen(somaCandidates, se);
            
            % Recompute stats after opening
            labeled = bwlabel(somaCandidates);
            stats = regionprops(labeled, combinedResultNorm, ...
                'PixelIdxList', 'Area', 'Centroid', 'MeanIntensity');
        end
    end

    % 5. If region is still too big, raise intensity threshold because
    % bright processess are likely what is causing such a large soma
    % candidate.
    if ~isempty(stats)
        % Find largest candidate area
        maxArea = max([stats.Area]);
        
        if maxArea > maxValidSomaArea*um2pix*um2pix   % threshold for "really big soma" (tune this!)
            brightCore = combinedResultNorm > 0.5; %can be tweaked
            brightNeighborhood = localMean > 0.5; %can be tweaked
            somaCandidates = brightCore & brightNeighborhood;
            
            % Label connected regions
            labeled = bwlabel(somaCandidates);
            stats = regionprops(labeled, combinedResultNorm, ...
                'PixelIdxList', 'Area', 'Centroid', 'MeanIntensity');
        end
    end
    
    if optimMode
        subplot(2,2,3);
        show(somaCandidates);
        title('3. Soma Candidates');
    end

    % 6. Pick the largest candidate as the final soma mask
    somaMask = false(size(im));
    if ~isempty(stats)
        [~, bestIdx] = max([stats.Area]);
        somaMask(stats(bestIdx).PixelIdxList) = true;
    else

        warning(strcat('Failed to generate centroids of the labeled mask.'));
        somaMask=NaN;
        cellBodyMask=NaN;
        procMask=NaN;
        return;
    end


    [row,col]=size(im);
    centroidRef=[round(row/2,0) round(col/2,0)];

    maskLabeled=bwlabel(mask);

    if maskLabeled(centroidRef(1), centroidRef(2))~=0

        idx=maskLabeled(centroidRef(1), centroidRef(2));

        maskIsolated=maskLabeled==idx;

    else
        stats=regionprops(maskLabeled, 'Centroid');
        if ~isempty(stats)
            stats_arr=reshape(cell2mat({stats.Centroid}),2,size(stats,1))';
            distances = sqrt((stats_arr(:,2) - centroidRef(1)).^2 + (stats_arr(:,1) - centroidRef(2)).^2);
            [~, idx] = min(distances);
            maskIsolated=maskLabeled==idx;
        else
            somaMask=NaN;
            cellBodyMask=NaN;
            procMask=NaN;
            warning(strcat('Failed to generate centroids of the labeled mask.'));
            return;
        end
    end

    
    maskDilated=imdilate(maskIsolated,strel('disk',round(1*um2pix,0)));

    logMaskOverlap= (somaMask>0) & (maskIsolated>0); %making sure this overlaps with the cellBodyMask

    if max(logMaskOverlap(:))<1
        
        %This indicates the soma mask came from a nearby bright cell
        %because there was no overlap
        somaMask=NaN;
        cellBodyMask=NaN;
        procMask=NaN;
        warning('Soma not found.');
        return;

    end


    % 7. Threshold mask for process extraction
    % 	• Enhance contrast with adaptive histogram equalization.
    % 	• Calculate adaptive threshold with sensitivity parameter 0.4
    % 	excluding soma from calculation

    enclosedImage=imgFiltered;
    enclosedImage(maskDilated==0)=0;
    enclosedImage = adapthisteq(enclosedImage); 
    
    threshold = adaptthresh(enclosedImage.*(~somaMask),processThr,'ForegroundPolarity','bright'); %can tweak that 0.40 here
    processesMask = enclosedImage > threshold;


    % 8. Remove objects on border of image.
    bufferSize = round(edgeMarginMicrons*um2pix,0);
    if(bufferSize < size(processesMask,1) && bufferSize < size(processesMask,2))
        processesMask(1:bufferSize, :) = 0; % Top buffer
        processesMask(end-bufferSize+1:end, :) = 0; % Bottom buffer
        processesMask(:, 1:bufferSize) = 0; % Left buffer
        processesMask(:, end-bufferSize+1:end) = 0; % Right buffer
    else
        processesMask(:,:) = 0;
    end
    

    % 9. Clean up processes mask
    % 	• Remove small specs and close gaps.
    % 	• Keep only regions overlapping soma from bodyMask
    % 	• Smooth and clean up mask.

    processesMask = bwareaopen(processesMask, round(20*um2pix*um2pix,0)); %remove everything smaller than 20um^2
    processesMask= imclose(processesMask, strel('disk', round(2.5*um2pix,0))); %close gaps less than 2.5um

    processesMask(somaMask>0)=0;

    cellBodyMask=(processesMask+somaMask)>0; %Total mask
    procMask=(processesMask)>0; %Just processes
    somaMask=(somaMask)>0; %Just soma

    if optimMode
        subplot(2,2,4);
        imshow(imfuse(im,cellBodyMask,'falsecolor','Scaling','independent','ColorChannels',"green-magenta"));
        title('4. Isolated Cell Body Mask')
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        disp('Isolating Cell Body Mask Complete.');
    end
   
    return;
    
end

function [skeletonMask,somaMask,cellBodyMask,procMask] = skeletonizeProcesses(somaMask, cellBodyMask, procMask,pix2um,varargin)


    %% 0. Optional Parameters:
    %   • 'minSomaAreaMicrons' - Minimum for a cell soma to be considered valid (default 15µm^2) 
    %   • 'gaussianSigmasMicrons' - sigma values for smoothing noise and estimating background respectively (default [1.5 50])
    %   • 'edgeMarginMicrons' - min distance (µm) of centroid from border (default 15µm)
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
   
    
        um2pix=1/pix2um;
        p = inputParser;
        p = inputParser;
        addParameter(p, 'rerun', false);
        addParameter(p, 'minSomaAreaMicrons', 15);
        addParameter(p, 'gaussianSigmasMicrons', [1.5 50]);
        addParameter(p, 'edgeMarginMicrons', 15);
        addParameter(p, 'brightCoreThr', 0.2);
        addParameter(p, 'brightNeighborhoodThr', 0.2);
        addParameter(p, 'maxValidSomaArea', 100);
        addParameter(p, 'phagoSomaArea', 95);
        addParameter(p, 'processThr', 0.4);
        addParameter(p, 'phagoSomaCirc', 0.6);
        addParameter(p, 'phagoMaxProcessLength', 20);
        addParameter(p, 'minTotalProcessArea', 10);
        addParameter(p, 'optimMode', false);
    
        parse(p, varargin{:});
        rerun = p.Results.rerun;
        minSomaAreaMicrons = p.Results.minSomaAreaMicrons;
        gaussianSigmasMicrons = p.Results.gaussianSigmasMicrons;
        edgeMarginMicrons = p.Results.edgeMarginMicrons;
        brightCoreThr = p.Results.brightCoreThr;
        brightNeighborhoodThr = p.Results.brightNeighborhoodThr;
        maxValidSomaArea = p.Results.maxValidSomaArea;
        phagoSomaArea = p.Results.phagoSomaArea;
        processThr = p.Results.processThr;
        phagoSomaCirc = p.Results.phagoSomaCirc;
        phagoMaxProcessLength = p.Results.phagoMaxProcessLength;
        minTotalProcessArea = p.Results.minTotalProcessArea;
        optimMode = p.Results.optimMode;
 

    skeletonMask=NaN;

    procMask=bwlabel(procMask);

    %Check if the cell body is large (>100um^2), very irregularly shaped and 
    % the processes are small (<10um^2)
    statsSoma=regionprops(somaMask,'Area','Circularity');
    if ((statsSoma.Area>phagoSomaArea*um2pix*um2pix) ||  (statsSoma.Circularity<phagoSomaCirc)) && (bwarea(procMask>0)<round(10*um2pix*um2pix,0))

        disp(['Soma larger than ',num2str(phagoSomaArea),char(181),'m',char(178), ' or irregularly shaped and processes <10',char(181),'m',char(178),'.']);
        numProc=max(bwlabel(procMask),[],'all');

        %eroding the somaMask by the smallest amount possible to see if
        %that reveals more portions that my have gotten in the soma mask
        somaMaskErode=bwlabel(imerode(somaMask,strel('disk',2))); %minimum to erode by

        %If eroding split the soma into multiple parts, keep the centered
        %mask
        if(max(somaMaskErode,[],'all')>1)
            
            statsSoma=regionprops(somaMaskErode,'Centroid');

            centroidRef=[round(size(somaMask,1)/2) round(size(somaMask,2)/2)];
            stats_arr=reshape(cell2mat({statsSoma.Centroid}),2,size(statsSoma,1))';
            distances = sqrt((stats_arr(:,2) - centroidRef(1)).^2 + (stats_arr(:,1) - centroidRef(2)).^2);
            [~, idx] = min(distances);
            somaMaskErode=somaMaskErode==idx;

            %else keep somaMaskErode the same
            disp('Eroding soma resulted in split regions. Centered ROI saved.');
           
        end

        %Create a new process mask from subtracting the somaMaskErode
        procMaskNew=bwlabel((cellBodyMask & ~somaMaskErode));
            
        % Remove objects on border of image.

        bufferSize = round(edgeMarginMicrons*um2pix,0);
        if(bufferSize < size(procMaskNew,1) && bufferSize < size(procMaskNew,2))
            procMaskNew(1:bufferSize, :) = 0; % Top buffer
            procMaskNew(end-bufferSize+1:end, :) = 0; % Bottom buffer
            procMaskNew(:, 1:bufferSize) = 0; % Left buffer
            procMaskNew(:, end-bufferSize+1:end) = 0; % Right buffer
        else
            procMaskNew(:,:) = 0;
        end
        
        %Check to see if eroding the soma made some processes appear if
        %they were extra bright near the soma
        %If the area of the processes increased and the processes didn't
        %just merge into a ring around the soma
        if (bwarea(procMaskNew>0)>5*um2pix*um2pix && (max(procMaskNew,[],'all')>=max(1,numProc)))
            somaMask=somaMaskErode;
            procMask=procMaskNew;
            cellBodyMask=(procMask+somaMask)>0;
            %else keep the soma and process mask the same

            disp('Soma and process mask recreated.');

        end



    end

    if optimMode
        subplot(2,2,2);
        show((cellBodyMask>0)*2+somaMask*3);
        title('2. cellBodyMask vs. somaMask')
    end

    overlapMask = (imdilate(somaMask>0, strel('disk',1)) & (procMask>0))>0; %Make the soma mask dilate by one pixel to confirm there are connection points to the soma 


    if ~any(overlapMask,'all')
        warning('No processes connected to soma region detected.');
        procMask=zeros(size(cellBodyMask));
        skeletonMask = zeros(size(cellBodyMask));
        return;
    end

    procMask2=procMask;
    procMask2(overlapMask) = imdilate(procMask(overlapMask),strel('disk',1)); %strengthening process connection with soma by 1 pixel
    procMask2=bwlabel(procMask2);
    stats_proc2=regionprops(procMask2,'Area');
    minArea=min([stats_proc2.Area]);
    
    % Fill holes smaller than 1um^2
    fillHoles = ~bwareaopen(~cellBodyMask, round(1*um2pix*um2pix)); 
    
    %Remove any that are disconnected from processes
    holes=bwareaopen((fillHoles-cellBodyMask)>0,round(1*um2pix*um2pix)+1);
    
    %Add the filled holes to the processes;
    procMaskFilled=bwlabel((holes+procMask2)>0);

    % Remove objects on border of image.
    bufferSize = round(edgeMarginMicrons*um2pix,0);
    if(bufferSize < size(procMaskFilled,1) && bufferSize < size(procMaskFilled,2))
        procMaskFilled(1:bufferSize, :) = 0; % Top buffer
        procMaskFilled(end-bufferSize+1:end, :) = 0; % Bottom buffer
        procMaskFilled(:, 1:bufferSize) = 0; % Left buffer
        procMaskFilled(:, end-bufferSize+1:end) = 0; % Right buffer
    else
        procMaskFilled(:,:) = 0;
    end


    %Add the filled holes to the processes;
    procMaskClean=bwlabel(bwareaopen(procMaskFilled,floor(minArea)));
    overlapMask2 = (imdilate(somaMask>0, strel('disk',1)) & (procMaskClean>0))>0; %Make the soma mask dilate by one pixel to confirm there are connection points to the soma 
    procConn=unique(procMaskClean(overlapMask2>0));
    procMaskClean(~ismember(procMaskClean, procConn)) = 0;
    procMask=procMaskClean;

    cellBodyMask=(procMask+somaMask)>0;


    if optimMode
        subplot(2,2,3);
        show((cellBodyMask>0)*2+somaMask*3);
        title('3. Cleaned Processes Mask')
    end


    % 7. Skeletonize the processes
    sMask = bwmorph(cellBodyMask, 'skel', Inf);
    sMask2=bwlabel(sMask & ~somaMask).*cellBodyMask; %make sure none of the skeleton is within the somaMask
    skeletonMask=bwareaopen(sMask2,ceil(1*um2pix*um2pix)); %remove parts that might be less than 1um^2

    if optimMode
        subplot(2,2,4);
        show((cellBodyMask>0)*20+somaMask*30+skeletonMask*40);
        title('4. Skeleton Mask')
        ST = dbstack; 
        eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
    end


    somaStats = regionprops(somaMask, 'Area','Centroid');
    if ~isempty(somaStats)
        somaArea = somaStats.Area;
    else
        somaArea = 0;
    end
    if somaArea > phagoSomaArea*um2pix*um2pix %very large cell (very phagocytic amd giant, can tweak)
        s = skeletonMask;
    
    
        % Pixels where skeleton touches the soma (treat as start nodes)
        somaPerim = bwperim(imdilate(somaMask>0, strel('disk',1)));
        touch = s & imdilate(somaPerim, strel('disk', 1));
        touch = bwmorph(touch, 'shrink', Inf);   % one-pixel seeds per contact
    
        % Break the skeleton into simple segments by removing branch nodes
        bp = bwmorph(s, 'branchpoints');
        sNoBP = s & ~bp;
    
        % Label simple segments (each is now an "edge" between nodes)
        CC = bwconncomp(sNoBP, 8);
    
        keep = false(size(s));
        touchIdx = find(touch);
    
        for i = 1:CC.NumObjects
            segPix = CC.PixelIdxList{i};
    
            % Keep only segments that START at the soma (touch pixels)
            touchesSoma = any(ismember(segPix, touchIdx));
            if ~touchesSoma
                continue;   % discard segments not originating at the soma
            end
    
            % Segment length in pixels along the skeleton
            segLen = numel(segPix);
    
            % Keep only very short stubs (<= 5 um), delete longer ones
            if segLen <= round(phagoMaxProcessLength*um2pix,0)
                keep(segPix) = true;
            end
        end
    
        skeletonMask = keep;

    end
    somaCentroid = round(somaStats.Centroid); % [x, y]

    if somaArea > phagoSomaArea*um2pix*um2pix %very large soma (very phagocytic amd giant, can tweak)
        % Label each connected skeleton segment
        CC = bwconncomp(skeletonMask, 8);
        somaC = somaCentroid; % [x, y]
    
        newSkeleton = skeletonMask; % keep original skeleton
    
        for i = 1:CC.NumObjects
            % Pixels of this process
            pixIdx = CC.PixelIdxList{i};
            [yPix, xPix] = ind2sub(size(skeletonMask), pixIdx);
    
            % Find endpoints of this segment
            segmentMask = false(size(skeletonMask));
            segmentMask(pixIdx) = true;
            epMask = bwmorph(segmentMask, 'endpoints');
            [epY, epX] = find(epMask);
    
            if isempty(epX)
                continue;
            end
    
            % Pick the endpoint closest to soma centroid
            dists = sqrt((epX - somaC(1)).^2 + (epY - somaC(2)).^2);
            [~, idxMin] = min(dists);
            closestEP = [epX(idxMin), epY(idxMin)];
    
            % Draw a straight line from endpoint to soma centroid
            nPoints = max(abs(closestEP(2)-somaC(2)), abs(closestEP(1)-somaC(1))) + 1;
            rr = round(linspace(closestEP(2), somaC(2), nPoints));
            cc = round(linspace(closestEP(1), somaC(1), nPoints));
    
            % Ensure indices are inside the image
            valid = rr >= 1 & rr <= size(skeletonMask,1) & cc >= 1 & cc <= size(skeletonMask,2);
            newSkeleton(sub2ind(size(skeletonMask), rr(valid), cc(valid))) = true;
        end
        
        newSkeleton=bwareaopen(newSkeleton,ceil(1*um2pix*um2pix)); %remove parts that might be less than 1um^2
        skeletonMask = bwlabel(newSkeleton & ~somaMask).*cellBodyMask; %make sure none of the skeleton is within the somaMask and all within cellBodyMask
    
        if optimMode
            subplot(2,2,4);
            show((cellBodyMask>0)*20+somaMask*30+(skeletonMask>0)*40);
            title('4. Refined Skeleton Mask')
            ST = dbstack; 
            eval(['dbstop ','in ', ST(1).file, ' at ', num2str(ST(1).line + 2)]);
        end
    
    end

    return
   
end

function [measurements] = extractMeasurements(im, somaMask, skeletonMask, cellBodyMask,pix2um,varargin)

    %% 0. Optional Parameters:
    %   • 'minSomaAreaMicrons' - Minimum for a cell soma to be considered valid (default 15µm^2) 
    %   • 'gaussianSigmasMicrons' - sigma values for smoothing noise and estimating background respectively (default [1.5 50])
    %   • 'edgeMarginMicrons' - min distance (µm) of centroid from border (default 15µm)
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
   
    
        um2pix=1/pix2um;
        p = inputParser;
        addParameter(p, 'rerun', false);
        addParameter(p, 'minSomaAreaMicrons', 15);
        addParameter(p, 'gaussianSigmasMicrons', [1.5 50]);
        addParameter(p, 'edgeMarginMicrons', 15);
        addParameter(p, 'brightCoreThr', 0.2);
        addParameter(p, 'brightNeighborhoodThr', 0.2);
        addParameter(p, 'maxValidSomaArea', 100);
        addParameter(p, 'phagoSomaArea', 95);
        addParameter(p, 'processThr', 0.4);
        addParameter(p, 'phagoSomaCirc', 0.6);
        addParameter(p, 'phagoMaxProcessLength', 20);
        addParameter(p, 'minTotalProcessArea', 10);
        addParameter(p, 'optimMode', false);
    
        parse(p, varargin{:});
        rerun = p.Results.rerun;
        minSomaAreaMicrons = p.Results.minSomaAreaMicrons;
        gaussianSigmasMicrons = p.Results.gaussianSigmasMicrons;
        edgeMarginMicrons = p.Results.edgeMarginMicrons;
        brightCoreThr = p.Results.brightCoreThr;
        brightNeighborhoodThr = p.Results.brightNeighborhoodThr;
        maxValidSomaArea = p.Results.maxValidSomaArea;
        phagoSomaArea = p.Results.phagoSomaArea;
        processThr = p.Results.processThr;
        phagoSomaCirc = p.Results.phagoSomaCirc;
        phagoMaxProcessLength = p.Results.phagoMaxProcessLength;
        minTotalProcessArea = p.Results.minTotalProcessArea;
        optimMode = p.Results.optimMode;

    measurements.im = im;
    skeletonMask = bwlabel(skeletonMask & ~somaMask).*(cellBodyMask>0);
    
    % 1. Extract initial parameters
    measurements.body = cellBodyMask;
    measurements.body_props = regionprops(somaMask,'Area','Centroid','BoundingBox','Circularity');
    measurements.skel = skeletonMask;

    % 2. Extract cell soma features
    measurements.features.SomaArea = measurements.body_props.Area*pix2um*pix2um; %um^2
    measurements.features.SomaCircularity = measurements.body_props.Circularity;

    % 3. Extract full cell features
    tmprps = regionprops(cellBodyMask,'Area','Circularity','ConvexArea','ConvexImage','Eccentricity','MajorAxisLength','MinorAxisLength','BoundingBox');
    [~, maxIdx] = max([tmprps.Area]);
    tmprps = tmprps(maxIdx);
    rps = regionprops(tmprps.ConvexImage,'Circularity');
    measurements.features.CellArea = tmprps.Area*pix2um*pix2um; %um^2
    measurements.features.ConvexArea = tmprps.ConvexArea*pix2um*pix2um; %um^2
    measurements.features.Eccentricity = tmprps.Eccentricity;
    measurements.features.MAL = tmprps.MajorAxisLength*pix2um; %um
    measurements.features.mal = tmprps.MinorAxisLength*pix2um; %um
    measurements.features.circularity = rps.Circularity;

    bbox = tmprps.BoundingBox; % [x, y, width, height]
    x3 = ceil(bbox(1));
    y3 = ceil(bbox(2));
    x4 = x3 + floor(bbox(3)) - 1;
    y4 = y3 + floor(bbox(4)) - 1;
    areaMask=zeros(size(cellBodyMask));
    areaMask(y3:y4, x3:x4)=1;

    % 4. Isolate branches extending from soma
    tmp = round(measurements.body_props.Centroid);
    com = [tmp(2), tmp(1)];
    measurements.bodyw = sqrt(length(find(cellBodyMask))); % Pixel area
    
    % Isolate the branches of the skeleton mask, only has branches
    % connecting to the body
    %make sure none of the branches are within the soma and breaking skeleton branches that could have merged by having some of the soma in the skeleton
    tempSkel = (skeletonMask.*(~imdilate(somaMask,strel('disk',1))))>0; 
    procAreaMask =(cellBodyMask.*(~imdilate(somaMask,strel('disk',1))))>0; 

    if(max(tempSkel(:)) > 0) && (sum(procAreaMask(:))>round(minTotalProcessArea*um2pix*um2pix)) %minimum coverage of the skeleton in pixel area
        lbl = bwlabel(tempSkel); %Labels each independent skeleton branch.

         % 5. Perform Sholl analysis (branch intersections at radii)
            lblProps = regionprops(lbl,'Area','Centroid','BoundingBox','Circularity');
            tmpsholls = shollMasks1(tempSkel, round(com), [1 1 0]); %forms concentric rings around the soma com
            tmpsholls = tmpsholls.*areaMask; 
            
            im1_fverify = zeros(size(skeletonMask));
            tmpi_nn=[];
            cnt = 0;
            for nn=1:max(tmpsholls(:)) %loop through all sholl radii
                tmpi = find(tmpsholls==nn);
                [tmpa, tmpb] = find(tmpsholls==nn);
                tmpim0 = zeros(size(skeletonMask));
                tmpim0(tmpi) = atan2(tmpb-round(com(2)), tmpa-round(com(1)));
                tmpy = tempSkel(tmpi);
                tmpi_n = find(tmpy>0);
                tmpi_nang = tmpim0(tmpi(tmpi_n));
                tmpnang_thr = sort(atan2(tmpb-round(com(2)), tmpa-round(com(1))));
                tmpnang_thr = mean(abs(diff(tmpnang_thr)));
                
                if ~isempty(tmpi_n)
                    cnt = cnt+1;
                    [~, tmpi_sort] = sort(tmpi_nang);
                    if(length(tmpi_sort) ~= 1)
                        tmpi9 = find(abs(diff(tmpi_nang(tmpi_sort))) > tmpnang_thr);
                    else
                        tmpi9 = 1;
                    end
                    
                    if isempty(tmpi9)
                        tmpi9 = 1;
                        tmpi_nangs = [mean(tmpi_n), mean(tmpi_nang)]; 
                        tmpi_nn(cnt) = 1;
                    else
                        tmpi_nangs = [tmpi_n(tmpi_sort(tmpi9)) tmpi_nang(tmpi_sort(tmpi9))];
                        tmpi_nn(cnt) = length(tmpi9); %number of branches crossing that sholl radius
                    end
                    im1_foot{cnt} = {nn, [tmpi_nang(tmpi_sort(tmpi9))], [tmpi_nn(cnt)]};
                    im1_fverify(tmpi(tmpi_n)) = nn; %image showing where each ring intersection occured
                end
                clear tmpi tmpi_n tmpi_nang tmpi_sort
            end

            
            [~,maxInterceptInd] = max(tmpi_nn); %The last ring that has the most intersections from branches
            measurements.features.maxBranchDist = maxInterceptInd*pix2um; %ring distance um with max branch distribution
    
            measurements.features.avgBranchesDist = mean(tmpi_nn); %mean number of branch intersections per ring, high avg means more ramified
            
            measurements.features.sepBranches = max(lbl,[],'all');
        
            % 6. Compute features for processes
            im1_foot_n = max(lbl,[],'all');
            n=0; 
            for x = 1:im1_foot_n % number of processes
                currFoot = im1_fverify.*(lbl==x); 
                if sum(currFoot,'all')~=0
                    n = n+1; 
                    [curra, currb] = find(currFoot); 
        
                    foot2(n).sholl = im1_fverify(sub2ind(size(im1_fverify),curra,currb));
                    foot2(n).cAngd = atan2d(round(com(1))-curra, currb-round(com(2))); 
                    foot2(n).meanAng = mean(foot2(n).cAngd);
                    foot2(n).stdAng = std(foot2(n).cAngd);
                    foot2(n).distallength = max(foot2(n).sholl) - min(foot2(n).sholl); % in pixels
                    foot2(n).numPixels = numel(curra);
        
                    % Number of branches in a process
                    starty = currb(foot2(n).sholl==min(foot2(n).sholl)); startx = curra(foot2(n).sholl==min(foot2(n).sholl));
                    foot2(n).branches = count_branches(logical(currFoot),[startx(1), starty(1)]);
                end
            end
        
            % 7. Aggregate per-process measurements
            if exist('foot2','var')
                measurements.features.processes = foot2;
                measurements.features.allProcessLength = sum(tempSkel,'all')*pix2um; %um
                measurements.features.avgBranchPerProcess = mean([foot2(:).branches]); %um
                measurements.features.totalBranches = sum([foot2(:).branches]); %um
                measurements.features.avgProcessLength = mean([foot2(:).numPixels])*pix2um; %um
                measurements.features.avgDistalLength = mean([foot2(:).distallength])*pix2um; %um
                measurements.features.procAngleVariance = std([foot2(:).meanAng]);
            else
                measurements.features.processes = [];
                measurements.features.allProcessLength = 0; %um
                measurements.features.avgBranchPerProcess = 0; %um
                measurements.features.totalBranches = 0; %um
                measurements.features.avgProcessLength = 0; %um
                measurements.features.avgDistalLength = 0; %um
                measurements.features.procAngleVariance = 0;
                warning('Foot2 Empty.')
            end
            return;

    else
        lbl = zeros(size(tempSkel));
        measurements.foot = [];
        measurements.features.avgBranchesDist = 0;
        measurements.features.maxBranchDist = 0;
        measurements.features.sepBranches = 0;
        measurements.features.allProcessLength = 0;
        measurements.features.avgBranchPerProcess = 0;
        measurements.features.totalBranches = 0;
        measurements.features.avgProcessLength = 0;
        measurements.features.avgDistalLength = 0;
        measurements.features.procAngleVariance = 0;
        warning(['Process area coverage below minimum ',num2str(minTotalProcessArea), char(181),'m',char(178), '. Removed as artifacts.']);
        return;
    end

   
end


function distance = dist(a,b)
    distance = sqrt((a(1,:)-b(1,:)).^2 + (a(2,:)-b(2,:)).^2);
end

function [num_branches] = count_branches(skeleton, start_point)
    % Convert the skeletonized mask to a graph, count branch points, and return their indices
    % Input:
    %   skeleton: Binary skeletonized image (logical matrix)
    %   start_point: Starting point [x, y] for traversal
    % Output:
    %   num_branches: Number of branches in the skeleton
    %   branch_indices: Coordinates of branch points [x, y]

    % Create a graph from the skeleton
    [rows, cols] = size(skeleton);
    G = graph;
    node_indices = zeros(rows, cols); % Map pixel coordinates to node indices
    node_counter = 1;

    % Add nodes to the graph
    for x = 1:rows
        for y = 1:cols
            if skeleton(x, y)
                node_indices(x, y) = node_counter;
                G = addnode(G, 1); % Add a node
                node_counter = node_counter + 1;
            end
        end
    end

    % Add edges to the graph
    for x = 1:rows
        for y = 1:cols
            if skeleton(x, y)
                current_node = node_indices(x, y);
                % Check 8-connected neighbors
                for dx = -1:1
                    for dy = -1:1
                        if dx == 0 && dy == 0
                            continue; % Skip the current pixel
                        end
                        nx = x + dx;
                        ny = y + dy;
                        if nx >= 1 && nx <= rows && ny >= 1 && ny <= cols
                            if skeleton(nx, ny)
                                neighbor_node = node_indices(nx, ny);
                                if ~findedge(G, current_node, neighbor_node)
                                    G = addedge(G, current_node, neighbor_node);
                                end
                            end
                        end
                    end
                end
            end
        end
    end

    % Traverse the graph to count branches and record branch indices
    visited = false(1, numnodes(G));
    stack = node_indices(start_point(1), start_point(2)); % Initialize stack with starting node
    num_branches = 0;
    branch_indices = [];

    while ~isempty(stack)
        current_node = stack(end);
        stack(end) = [];
        if visited(current_node)
            continue;
        end
        visited(current_node) = true;

        % Count neighbors
        neighbors = G.neighbors(current_node); 
        if numel(neighbors) > 2
            %num_branches = num_branches + 1;
            % Find the coordinates of the current node
            [x, y] = find(node_indices == current_node);
            branch_indices = [branch_indices; x, y];
        end

        % Add unvisited neighbors to the stack
        for neighbor = neighbors'
            if ~visited(neighbor)
                stack = [stack; neighbor];
            end
        end
    end
    num_branches = 1 + sum(sum(abs(diff(branch_indices)),2) > 2);
end
