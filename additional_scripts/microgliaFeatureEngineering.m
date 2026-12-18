%% Pipeline for extracting all the features from a folder of microglia
% Folder should have already undergone extractMicroglia in order to have all the relevant images
% processMicroglia.m contains most of the code for extracting features from
% the images. Most of the parameter troubleshooting will be in there. 
function microgliaFeatureEngineering(image_directory,pix2um, varargin)




%% 1. Navigate to Microglia Folder
% 	• Construct the microglia image path:
% 	• Change working directory to this folder.
% 	• Initialize an empty full sized image mask.

    image_directory = char(image_directory);
    mg_folder = fullfile(image_directory,"Microglia");

    cd(image_directory)
    overlapValidation=false;
    fullImgFiles = {dir('*_IBA1.tif').name}'; 

    if ~isempty(fullImgFiles)

        fullImg= rescale(im2double(imread(fullfile(fullImgFiles{1}))));
        fullMask = zeros(size(fullImg, 1), size(fullImg,2));
        overlapValidation=true;

        %If it is empty then we will skip this


    end
    
    if (~strcmp(pwd, mg_folder))
        cd(mg_folder)
    end

    %Need to have a variable that we can use to scale for different resolution
    %pix2um=0.621; %0.621um/px  %multiply to convert number of pixels to microns;
    um2pix=1/pix2um; %multiply to convert number of microns to pixels

%% 2. Identify Aligned Microglia Images
% 	• List all aligned microglia mask files:
% 	• files = ls('*_alignedMask.tif');

    files = {dir('*_alignedMask.tif').name}'; %or aligned_Mask
    previousF = 1; % Change if the code crashes at a given image
    totalFiles = size(files,1);
    disp(strcat('# of Masks: ',num2str(totalFiles)));


%% 3. Feature extraction
% For each aligned microglia image:
% 	1. Read the corresponding raw intensity image (*_extracted.tif).
% 	2. Convert to double precision and rescale intensities.
%   3. Validates data

% If the frame size is valid:
% 	1. Call processMicroglia_histologyimage:
% 		○ Outputs:
% 			§ ss2: Struct containing morphological features.
% 			§ processes: Binary mask of microglial processes.
% 			§ cellBody: Binary mask of soma.
% 	2. Parse filename with regex:
% 		○ Extract:
% 			§ Microglia ID
% 			§ Cell centroid (x, y) coordinates.
% 	3. Store extracted features:
% 		○ Soma features: area, circularity.
% 		○ Whole-cell morphology: area, convex area, eccentricity, aspect ratio, circularity.
% 		○ Process architecture:
% 			§ Average & max branch distance.
% 			§ Number of processes and branches.
% 			§ Average branches per process.
% 			§ Total process length and distal length.
% 			§ Process angle variance.
% If extraction fails fill feature values with NaN placeholders.


% Define the regular expression pattern for the image title so
% we can extract the microglia ID and x and y coordinates from
% it. 
pattern = '^(.*?)_microgliaID(\d+)_Loc(\d+)_(\d+)_alignedMask\.tif$';

% Initialize all features
CellID = NaN(totalFiles,1);
MicrogliaID = NaN(totalFiles,1);
X = NaN(totalFiles,1);
Y = NaN(totalFiles,1);
SomaArea = NaN(totalFiles,1);
SomaCircularity = NaN(totalFiles,1);
CellArea = NaN(totalFiles,1);
ConvexArea = NaN(totalFiles,1);
Eccentricity = NaN(totalFiles,1);
MajorAxisLength = NaN(totalFiles,1);
MinorAxisLength = NaN(totalFiles,1);
AspectRatio = NaN(totalFiles,1);
CellCircularity = NaN(totalFiles,1);
AverageBranchDist = NaN(totalFiles,1);
maxBranchDist = NaN(totalFiles,1);
SeparateProcesses = NaN(totalFiles,1);
AllProcessLength = NaN(totalFiles,1);
AverageBranchPerProcess = NaN(totalFiles,1);
TotalBranches = NaN(totalFiles,1);
AverageProcessLength = NaN(totalFiles,1);
AverageDistalLength = NaN(totalFiles,1);
ProcessAngleVariance = NaN(totalFiles,1);
resolution = NaN(totalFiles,1);

rerunOverlap=zeros(totalFiles,1); %if there are any cells that were overlapping that need to be re-processed.
directories_output = strings(totalFiles,1);


for f = previousF:size(files,1)
        
        disp(strcat('Processing Mask: ',num2str(f),'/',num2str(totalFiles)));
        validationPass=true;
        CellID(f)=f;
        filename = char(strtrim(files(f,:)));
        baseName = erase(filename,'_alignedMask.tif');
        baseDir= fullfile(mg_folder,baseName);%char(strcat(mg_folder,'\',baseName));

        mask = imread(strcat(baseDir,'_alignedMask.tif'));
        mask = im2double(mask);
        mask = rescale(mask);
        
        data = imread(strcat(baseDir,'_alignedIm.tif'));
        data = im2double(data);
        data=rescale(data);

        [rows, cols]=size(data);

        if overlapValidation && (~exist('padImg','var') || ~exist('padMaskStacked','var'))
            padImg=padarray(fullImg,[ceil(cols/2), ceil(rows/2)],0,'both');
            padMaskStacked=zeros(size(padImg,1),size(padImg,2),totalFiles);
        end

        %3D Tiff with different masks in each ch
        %Channel 1: skeletonMask
        %Channel 2: somaMask
        %Channel 3: isolated cellBodyMask (whole cell mask)
        outputAllIm=zeros(size(data,1),size(data,2),3);
        
        
        tokens = regexp(filename, pattern, 'tokens');

        if ~isempty(tokens)
            tokens = tokens{1};
            microglia_id = str2double(tokens{2});
            x_coord = str2double(tokens{3});
            y_coord = str2double(tokens{4});

            MicrogliaID(f)=microglia_id;
            X(f)=x_coord;
            Y(f)=y_coord;
            
        else
            microglia_id = NaN;
            x_coord = NaN;
            y_coord = NaN;

            microglia_id(f)=NaN;
            X(f)=NaN;
            Y(f)=NaN;

            validationPass=false;
            warning(strcat('Filename tokens for: ', filename, ' are invalid.'));
        end
        
        if anynan(mask) || isempty(mask) || length(unique(mask))<2
            warning(strcat('Data File for: ', filename, ' is invalid.'));
            validationPass=false;
        end

        if anynan(data) || isempty(data) || length(unique(data))<2
            warning(strcat('Data File for: ', filename, ' is invalid.'));
            validationPass=false;
        end
        
        if validationPass
            
            resolution(f)=pix2um;
            [ss2, skeletonMask,somaMask, cellBodyMask,validationPass2] = processMicroglia(data,mask,pix2um,varargin{:});
            

            if validationPass2
                
                if overlapValidation  && exist('padImg','var') && exist('padMaskStacked','var')
                    rowStart = y_coord - ceil(rows/2);
                    rowEnd= rowStart+rows-1;
                    colStart = x_coord - ceil(cols/2); %mask size dictates how to move the x, y to find the start
                    colEnd=colStart+cols-1;
                    if rowStart>0 && rowEnd<size(padMaskStacked,1) && colStart>0 && colEnd<size(padMaskStacked,2) %Could be a spot where X,Y gets mixed up
                        tmp_mask=zeros(size(padMaskStacked,1), size(padMaskStacked,2));
                        tmp_mask(rowStart:rowEnd,colStart:colEnd)=(cellBodyMask>0)+(somaMask>0); %areas where the soma are will be 2, processes 1
                        padMaskStacked(:,:,f)=tmp_mask;
                        mData(f).padMask=squeeze(padMaskStacked(:,:,f))*f;
                        
                    else
                        mData(f).padMask=[];
                    end
                else
                    mData(f).padMask=[];

                end

                
                mData(f).measurements = ss2;
                mData(f).skeletonMask = skeletonMask;
                mData(f).somaMask = somaMask;
                mData(f).cellMask = cellBodyMask;

                % Defining all features
                SomaArea(f) = ss2.features.SomaArea;
                SomaCircularity(f) = ss2.features.SomaCircularity;
                CellArea(f) = ss2.features.CellArea;
                ConvexArea(f) = ss2.features.ConvexArea;
                Eccentricity(f) = ss2.features.Eccentricity;
                MajorAxisLength(f) = ss2.features.MAL;
                MinorAxisLength(f) = ss2.features.mal;
                AspectRatio(f) = ss2.features.MAL/ss2.features.mal;
                CellCircularity(f) = ss2.features.circularity;
                AverageBranchDist(f) = ss2.features.avgBranchesDist;
                maxBranchDist(f) = ss2.features.maxBranchDist;
                SeparateProcesses(f) = ss2.features.sepBranches;
                AllProcessLength(f) = ss2.features.allProcessLength;
                AverageBranchPerProcess(f) = ss2.features.avgBranchPerProcess;
                TotalBranches(f) = ss2.features.totalBranches;
                AverageProcessLength(f) = ss2.features.avgProcessLength;
                AverageDistalLength(f) = ss2.features.avgDistalLength;
                ProcessAngleVariance(f) = ss2.features.procAngleVariance;

                %3D Tiff with different masks in each ch
                %Channel 1: skeletonMask
                %Channel 2: somaMask
                %Channel 3: isolated cellBodyMask (whole cell mask)
                outputAllIm(:,:,1)=skeletonMask;
                outputAllIm(:,:,2)=somaMask;
                outputAllIm(:,:,3)=cellBodyMask;
                directories_output(f)=strcat(baseDir, '_alignedOutputAll.tif');
                imwrite(uint16((2^16)*outputAllIm), directories_output(f)); %Export aligned all masks image
                
            end %Pass validation2

        end %Pass validation
        
end %Loop through all cells


%overlapValidation=false;
if overlapValidation
    rerunSum=sum(padMaskStacked>0,3)>1; %There should only be one mask at each x,y index unless there is an overlap to address
    rerunInds=find(rerunSum); %These are the pixel indeces of areas where there is overlap
    
    if ~isempty(rerunInds)
        
        for j=1:size(files,1) %loop through the cells to see which ones are in these overlap pixels
            
            tmp_mask=padMaskStacked(:,:,j)>0; %mask for each cellID
            rerunOverlap(j)= sum(tmp_mask(rerunInds),"all")>0; %If this cellID is in an index with overlap we will reprocess it

        end

        rerunCellIDs=find(rerunOverlap>0); %Which IDs are not false

        for k=1:length(rerunCellIDs) %loop through all the true cellIDs

            cellID=rerunCellIDs(k); %get the ID
            if rerunOverlap(cellID)>0 %could change as it loops and the masks are updated so repeat the check
                
                somaMask_tmp=mData(cellID).somaMask;
                cellBodyMask_tmp=mData(cellID).cellMask;
    
                tmp_mask=padMaskStacked(:,:,cellID); %Get that mask within the whole image
    
                cellOverlapBoolProc=tmp_mask==1 & rerunSum; %overlap between current cell's processes and the areas where there is overlap
                cellOverlapBoolSoma=tmp_mask==2 & rerunSum; %overlap between current cell's processes and the areas where there is overlap
    
                cellOverlapSumProc=sum(padMaskStacked.*cellOverlapBoolProc,[1,2]); %trying to find the cellIDs that are in the cellOverlapBoolProc
                cellOverlapSumSoma=sum(padMaskStacked.*cellOverlapBoolSoma,[1,2]); %trying to find the cellIDs that are in the cellOverlapBoolSoma
    
    
                cellOverlapIDsProc=find(cellOverlapSumProc>0); %find the slices where there was at least one pixel that overlapped with the current cell
    
                cellOverlapIDsSoma=find(cellOverlapSumSoma>0); %find the slices where there was at least one pixel that overlapped with the current cell

                for m=1:length(cellOverlapIDsSoma) % for each cell the soma overlaps with
                    
                    if cellOverlapIDsSoma(m)~=cellID %if it doesn't equal the current cellID we are comparing to
                       
                        cellID2=cellOverlapIDsSoma(m); %get the ID of the second CellID
    
                        tmp_mask2=padMaskStacked(:,:,cellID2);
    

    
                        % If they have overlapping soma's
                        if sum(tmp_mask==2 & tmp_mask2==2,"all")>0
                           
                           if SomaArea(cellID)>=SomaArea(cellID2) %choose to clear out the cellID with the smaller soma
    
                                                            
                              %Clear the this cellID2's data, update the padMaskStacked
                              
                                % Clear all features
                                SomaArea(cellID2) = NaN;
                                SomaCircularity(cellID2) = NaN;
                                CellArea(cellID2) = NaN;
                                ConvexArea(cellID2) = NaN;
                                Eccentricity(cellID2) = NaN;
                                MajorAxisLength(cellID2) = NaN;
                                MinorAxisLength(cellID2) = NaN;
                                AspectRatio(cellID2) = NaN;
                                CellCircularity(cellID2) = NaN;
                                AverageBranchDist(cellID2) = NaN;
                                maxBranchDist(cellID2) = NaN;
                                SeparateProcesses(cellID2) = NaN;
                                AllProcessLength(cellID2) = NaN;
                                AverageBranchPerProcess(cellID2) = NaN;
                                TotalBranches(cellID2) = NaN;
                                AverageProcessLength(cellID2) = NaN;
                                AverageDistalLength(cellID2) = NaN;
                                ProcessAngleVariance(cellID2) = NaN;
                                resolution(cellID2) = NaN;

                                mData(cellID2).measurements = [];
                                mData(cellID2).skeletonMask = [];
                                mData(cellID2).somaMask = [];
                                mData(cellID2).cellMask = [];

                                padMaskStacked(:,:,cellID2)=zeros(size(padMaskStacked,1),size(padMaskStacked,2));

                                mData(cellID2).padMask=squeeze(padMaskStacked(:,:,cellID2))*cellID2;
                             
                              %don't need to reprocess it, set to 0,
                                rerunOverlap(cellID2)=0;

    
                           else
    
                               %Clear the this cellID's data
    
                                %don't need to reprocess it, set to 0
                                %rerunOverlap(cellID)=0

                                %Clear the this cellID's data, update the padMaskStacked
                              
                                % Clear all features
                                SomaArea(cellID) = NaN;
                                SomaCircularity(cellID) = NaN;
                                CellArea(cellID) = NaN;
                                ConvexArea(cellID) = NaN;
                                Eccentricity(cellID) = NaN;
                                MajorAxisLength(cellID) = NaN;
                                MinorAxisLength(cellID) = NaN;
                                AspectRatio(cellID) = NaN;
                                CellCircularity(cellID) = NaN;
                                AverageBranchDist(cellID) = NaN;
                                maxBranchDist(cellID) = NaN;
                                SeparateProcesses(cellID) = NaN;
                                AllProcessLength(cellID) = NaN;
                                AverageBranchPerProcess(cellID) = NaN;
                                TotalBranches(cellID) = NaN;
                                AverageProcessLength(cellID) = NaN;
                                AverageDistalLength(cellID) = NaN;
                                ProcessAngleVariance(cellID) = NaN;
                                resolution(cellID) = NaN;

                                mData(cellID).measurements = [];
                                mData(cellID).skeletonMask = [];
                                mData(cellID).somaMask = [];
                                mData(cellID).cellMask = [];

                                padMaskStacked(:,:,cellID)=zeros(size(padMaskStacked,1),size(padMaskStacked,2));

                                mData(cellID).padMask=squeeze(padMaskStacked(:,:,cellID))*cellID;
                             
                              %don't need to reprocess it, set to 0,
                                rerunOverlap(cellID)=0;
                           end
                        
                        %if the soma overlaps with the other cell's process
                        elseif sum(tmp_mask==2 & tmp_mask2==1,"all")>0
    
                            tmp_maskSoma=((tmp_mask==2)+imdilate(tmp_mask==2,strel('disk',1))); %adding in boundary
                            tmp_mask2(tmp_maskSoma>0 & tmp_mask2==1)=0; % Wherever the second cell has processes that overlap with the original's soma we'll remove it
    
                            %Change the processMask of the second cell
                            %rerunOverlap(cellID2)=1; in case it was 0
                            %Change the padMaskStacked
                            %set all the parameters to 0 or NaN

                            x_coord=X(cellID2);
                            y_coord=Y(cellID2);
                            
                            somaMask_tmp2=mData(cellID2).somaMask;
        
                            cellBodyMask_tmp2=mData(cellID2).cellMask;
                            
                            %recreate the somaMask and cellBodyMask using
                            %the updated tmp_mask2
                            [rows, cols]=size(somaMask_tmp2);
                            rowStart = y_coord - ceil(rows/2);
                            rowEnd= rowStart+rows-1;
                            colStart = x_coord - ceil(cols/2); %mask size dictates how to move the x, y to find the start
                            colEnd=colStart+cols-1;
                            if rowStart>0 && rowEnd<size(padMaskStacked,1) && colStart>0 && colEnd<size(padMaskStacked,2) %Could be a spot where X,Y gets mixed up
                                cellBodyMask_new=tmp_mask2(rowStart:rowEnd,colStart:colEnd)>0;
                                somaMask_new=tmp_mask2(rowStart:rowEnd,colStart:colEnd)>1;
                                mData(cellID2).somaMask=somaMask_new;
                                mData(cellID2).cellMask=cellBodyMask_new;

                                padMaskStacked(:,:,cellID2)=tmp_mask2;

                                mData(cellID2).padMask=squeeze(padMaskStacked(:,:,cellID2))*cellID2;

                                %Needs to be reprocessed because the mask
                                %changed
                                rerunOverlap(cellID2)=1;
                            else

                                warning("Indexing error for updating overlapping cells. Removing cell from table.");

                                % Clear all features
                                SomaArea(cellID2) = NaN;
                                SomaCircularity(cellID2) = NaN;
                                CellArea(cellID2) = NaN;
                                ConvexArea(cellID2) = NaN;
                                Eccentricity(cellID2) = NaN;
                                MajorAxisLength(cellID2) = NaN;
                                MinorAxisLength(cellID2) = NaN;
                                AspectRatio(cellID2) = NaN;
                                CellCircularity(cellID2) = NaN;
                                AverageBranchDist(cellID2) = NaN;
                                maxBranchDist(cellID2) = NaN;
                                SeparateProcesses(cellID2) = NaN;
                                AllProcessLength(cellID2) = NaN;
                                AverageBranchPerProcess(cellID2) = NaN;
                                TotalBranches(cellID2) = NaN;
                                AverageProcessLength(cellID2) = NaN;
                                AverageDistalLength(cellID2) = NaN;
                                ProcessAngleVariance(cellID2) = NaN;
                                resolution(cellID2) = NaN;

                                mData(cellID2).measurements = [];
                                mData(cellID2).skeletonMask = [];
                                mData(cellID2).somaMask = [];
                                mData(cellID2).cellMask = [];

                                padMaskStacked(:,:,cellID2)=zeros(size(padMaskStacked,1),size(padMaskStacked,2));

                                mData(cellID2).padMask=squeeze(padMaskStacked(:,:,cellID2))*cellID2;
                                rerunOverlap(cellID2)=0;

                            end %if indexes are valid
                        
                        end %If the soma overlaps with another cell's soma or processes
                        
                        
                    end

                end
               

                %Now check all the ones that could have overlapped with the
                %processes
                for m=1:length(cellOverlapIDsProc) % for each cell the soma overlaps with
                    
                    if cellOverlapIDsProc(m)~=cellID
                       
                        cellID2=cellOverlapIDsProc(m);
    
                        tmp_mask2=padMaskStacked(:,:,cellID2);
    
                        somaMask_tmp2=mData(cellID2).somaMask;
    
                        cellBodyMask_tmp2=mData(cellID2).cellMask;
    
                        % If they have proccesses overlapping with another
                        % cell's soma
                        if sum(tmp_mask==1 & tmp_mask2==2,"all")>0

                            tmp_mask2Soma=((tmp_mask2==2)+imdilate(tmp_mask2==2,strel('disk',1))); %adding in boundary
                            tmp_mask(tmp_mask==1 & tmp_mask2Soma>0)=0; % Wherever the first cell has processes that overlap with the second's soma we'll remove it
    
                            %Change the processMask of the first cell
                            %rerunOverlap(cellID)=1; in case it was 0
                            %Change the padMaskStacked
                            %set all the parameters to 0 or NaN

                            x_coord=X(cellID);
                            y_coord=Y(cellID);
                            
                            somaMask_tmp=mData(cellID).somaMask;
        
                            cellBodyMask_tmp=mData(cellID).cellMask;
                            
                            %recreate the somaMask and cellBodyMask using
                            %the updated tmp_mask2
                            [rows, cols]=size(somaMask_tmp);
                            rowStart = y_coord - ceil(rows/2);
                            rowEnd= rowStart+rows-1;
                            colStart = x_coord - ceil(cols/2); %mask size dictates how to move the x, y to find the start
                            colEnd=colStart+cols-1;
                            if rowStart>0 && rowEnd<size(tmp_mask,1) && colStart>0 && colEnd<size(tmp_mask,2) %Could be a spot where X,Y gets mixed up
                                cellBodyMask_new=tmp_mask(rowStart:rowEnd,colStart:colEnd)>0;
                                somaMask_new=tmp_mask(rowStart:rowEnd,colStart:colEnd)>1;
                                mData(cellID).somaMask=somaMask_new;
                                mData(cellID).cellMask=cellBodyMask_new;

                                padMaskStacked(:,:,cellID)=tmp_mask;

                                mData(cellID).padMask=squeeze(padMaskStacked(:,:,cellID))*cellID;

                                %Needs to be reprocessed because the mask
                                %changed
                                rerunOverlap(cellID)=1;
                            else

                                warning("Indexing error for updating overlapping cells. Removing cell from table.");

                                % Clear all features
                                SomaArea(cellID) = NaN;
                                SomaCircularity(cellID) = NaN;
                                CellArea(cellID) = NaN;
                                ConvexArea(cellID) = NaN;
                                Eccentricity(cellID) = NaN;
                                MajorAxisLength(cellID) = NaN;
                                MinorAxisLength(cellID) = NaN;
                                AspectRatio(cellID) = NaN;
                                CellCircularity(cellID) = NaN;
                                AverageBranchDist(cellID) = NaN;
                                maxBranchDist(cellID) = NaN;
                                SeparateProcesses(cellID) = NaN;
                                AllProcessLength(cellID) = NaN;
                                AverageBranchPerProcess(cellID) = NaN;
                                TotalBranches(cellID) = NaN;
                                AverageProcessLength(cellID) = NaN;
                                AverageDistalLength(cellID) = NaN;
                                ProcessAngleVariance(cellID) = NaN;
                                resolution(cellID) = NaN;

                                mData(cellID).measurements = [];
                                mData(cellID).skeletonMask = [];
                                mData(cellID).somaMask = [];
                                mData(cellID).cellMask = [];

                                padMaskStacked(:,:,cellID)=zeros(size(padMaskStacked,1),size(padMaskStacked,2));

                                mData(cellID).padMask=squeeze(padMaskStacked(:,:,cellID))*cellID;
                                rerunOverlap(cellID)=0;

                            end %if indexes are valid

                        
                        %if the processes overlap with the other cell's process
                        elseif sum(tmp_mask==1 & tmp_mask2==1,"all")>0
                           
                     
                            %default to clear the overlap from the second
                            %cell

                            tmp_mask2(tmp_mask==1 & tmp_mask2==1)=0;
                           
                            %Change the processMask of the second cell
                            %rerunOverlap(cellID2)=1; in case it was 0
                            %Change the padMaskStacked
                            %set all the parameters to 0 or NaN

                            x_coord=X(cellID2);
                            y_coord=Y(cellID2);
                            
                            somaMask_tmp2=mData(cellID2).somaMask;
        
                            cellBodyMask_tmp2=mData(cellID2).cellMask;
                            
                            %recreate the somaMask and cellBodyMask using
                            %the updated tmp_mask2
                            [rows, cols]=size(somaMask_tmp2);
                            rowStart = y_coord - ceil(rows/2);
                            rowEnd= rowStart+rows-1;
                            colStart = x_coord - ceil(cols/2); %mask size dictates how to move the x, y to find the start
                            colEnd=colStart+cols-1;
                            if rowStart>0 && rowEnd<size(padMaskStacked,1) && colStart>0 && colEnd<size(padMaskStacked,2) %Could be a spot where X,Y gets mixed up
                                cellBodyMask_new=tmp_mask2(rowStart:rowEnd,colStart:colEnd)>0;
                                somaMask_new=tmp_mask2(rowStart:rowEnd,colStart:colEnd)>1;
                                mData(cellID2).somaMask=somaMask_new;
                                mData(cellID2).cellMask=cellBodyMask_new;

                                padMaskStacked(:,:,cellID2)=tmp_mask2;
                                mData(cellID2).padMask=squeeze(padMaskStacked(:,:,cellID2))*cellID2;

                                %Needs to be reprocessed because the mask
                                %changed
                                rerunOverlap(cellID2)=1;
                            else

                                warning("Indexing error for updating overlapping cells. Removing cell from table.");

                                % Clear all features
                                SomaArea(cellID2) = NaN;
                                SomaCircularity(cellID2) = NaN;
                                CellArea(cellID2) = NaN;
                                ConvexArea(cellID2) = NaN;
                                Eccentricity(cellID2) = NaN;
                                MajorAxisLength(cellID2) = NaN;
                                MinorAxisLength(cellID2) = NaN;
                                AspectRatio(cellID2) = NaN;
                                CellCircularity(cellID2) = NaN;
                                AverageBranchDist(cellID2) = NaN;
                                maxBranchDist(cellID2) = NaN;
                                SeparateProcesses(cellID2) = NaN;
                                AllProcessLength(cellID2) = NaN;
                                AverageBranchPerProcess(cellID2) = NaN;
                                TotalBranches(cellID2) = NaN;
                                AverageProcessLength(cellID2) = NaN;
                                AverageDistalLength(cellID2) = NaN;
                                ProcessAngleVariance(cellID2) = NaN;
                                resolution(cellID2) = NaN;

                                mData(cellID2).measurements = [];
                                mData(cellID2).skeletonMask = [];
                                mData(cellID2).somaMask = [];
                                mData(cellID2).cellMask = [];

                                padMaskStacked(:,:,cellID2)=zeros(size(padMaskStacked,1),size(padMaskStacked,2));

                                mData(cellID2).padMask=squeeze(padMaskStacked(:,:,cellID2))*cellID2;
                                rerunOverlap(cellID2)=0;

                            end %if indexes are valid


                        end
                        
                        
                    end

                end
               
            end %check if rerun is true

        end

        %Check that the sum of the paddedMasks is now <2
        
        rerunSum2=sum(padMaskStacked>0,3)>1; %There should only be one mask at each x,y index unless there is an overlap to address
        
        rerunInds2=find(rerunSum2); %These are the pixel indeces of areas where there is overlap
        
        if ~isempty(rerunInds2)
            warning('Error: not all overlaps were corrected.');
        end

        for k=1:length(rerunCellIDs) %Did not change from the original list
            
            %If its NaN now, just resave the output to be empty
            cellID=rerunCellIDs(k);
            

            if anynan(SomaArea(cellID))


                padMaskStacked(:,:,cellID)=zeros(size(padMaskStacked,1),size(padMaskStacked,2));


            elseif rerunOverlap(cellID)>0
                validationPass=0;

                %Do the processMicroglia code but with a newparameter, rerun=true

                %If its in rerun, enter in the new somaMask and cellBody mask

                %If its valid then update the parameters
                %rewrite the outputfile
                
                %if its not valid then clear the parameters
                %rewrite the outputfile to be empty

                if ~isempty(mData(cellID).measurements) && ~isempty(mData(cellID).somaMask) && ~isempty(mData(cellID).cellMask)

                    somaMask_new=mData(cellID).somaMask;
                    cellBodyMask_new=mData(cellID).cellMask;
                    mask_tmp=(cellBodyMask_new>0)+(somaMask_new>0); %areas where the soma are will be 2, processes 1
                    data_tmp=mData(cellID).measurements.im;
    
    
                    [ss2, skeletonMask,somaMask, cellBodyMask,validationPass2] = processMicroglia(data_tmp,mask_tmp,pix2um,'rerun',true, varargin{:});
                
    
                    if validationPass2
                        
                        x_coord=X(cellID);
                        y_coord=Y(cellID);
                        [rows,cols]=size(cellBodyMask);
                        rowStart = y_coord - ceil(rows/2);
                        rowEnd= rowStart+rows-1;
                        colStart = x_coord - ceil(cols/2); %mask size dictates how to move the x, y to find the start
                        colEnd=colStart+cols-1;

                        %update padMaskStacked
                        if rowStart>0 && rowEnd<size(padMaskStacked,1) && colStart>0 && colEnd<size(padMaskStacked,2) %Could be a spot where X,Y gets mixed up
                            tmp_mask=zeros(size(padMaskStacked,1), size(padMaskStacked,2));

                            tmp_mask(rowStart:rowEnd,colStart:colEnd)=(cellBodyMask>0)+(somaMask>0); %areas where the soma are will be 2, processes 1
                            padMaskStacked(:,:,cellID)=tmp_mask;
  
                       end

                        
                        mData(cellID).measurements = ss2;
                        mData(cellID).skeletonMask = skeletonMask;
                        mData(cellID).somaMask = somaMask;
                        mData(cellID).cellMask = cellBodyMask;
                        mData(cellID).padMask=squeeze(padMaskStacked(:,:,cellID))*cellID;
        
                        % Defining all features
                        SomaArea(cellID) = ss2.features.SomaArea;
                        SomaCircularity(cellID) = ss2.features.SomaCircularity;
                        CellArea(cellID) = ss2.features.CellArea;
                        ConvexArea(cellID) = ss2.features.ConvexArea;
                        Eccentricity(cellID) = ss2.features.Eccentricity;
                        MajorAxisLength(cellID) = ss2.features.MAL;
                        MinorAxisLength(cellID) = ss2.features.mal;
                        AspectRatio(cellID) = ss2.features.MAL/ss2.features.mal;
                        CellCircularity(cellID) = ss2.features.circularity;
                        AverageBranchDist(cellID) = ss2.features.avgBranchesDist;
                        maxBranchDist(cellID) = ss2.features.maxBranchDist;
                        SeparateProcesses(cellID) = ss2.features.sepBranches;
                        AllProcessLength(cellID) = ss2.features.allProcessLength;
                        AverageBranchPerProcess(cellID) = ss2.features.avgBranchPerProcess;
                        TotalBranches(cellID) = ss2.features.totalBranches;
                        AverageProcessLength(cellID) = ss2.features.avgProcessLength;
                        AverageDistalLength(cellID) = ss2.features.avgDistalLength;
                        ProcessAngleVariance(cellID) = ss2.features.procAngleVariance;
        
                        %3D Tiff with different masks in each ch
                        %Channel 1: skeletonMask
                        %Channel 2: somaMask
                        %Channel 3: isolated cellBodyMask (whole cell mask)
                        outputAllIm(:,:,1)=skeletonMask;
                        outputAllIm(:,:,2)=somaMask;
                        outputAllIm(:,:,3)=cellBodyMask;
                        imwrite(uint16((2^16)*outputAllIm), directories_output(cellID)); %Export aligned all masks image

                    end %Validation 2 pass
    

                end %Validation pass




            end %check if the cell was either removed or needs to be reprocessed


        
        end %loop through cells that were overlapping



    end %if rerunIDs not empty

end %if overlapValidation is true
        
    cd(image_directory);
    save('microgliaFeatures_final.mat', 'mData', '-v7.3');


     T = table(CellID ,MicrogliaID ,X ,Y ,SomaArea ,SomaCircularity ,CellArea ,ConvexArea ,Eccentricity ,MajorAxisLength , ...
        MinorAxisLength , AspectRatio , CellCircularity , AverageBranchDist , maxBranchDist , SeparateProcesses , ...
        AllProcessLength , AverageBranchPerProcess , TotalBranches , AverageProcessLength , ...
        AverageDistalLength , ProcessAngleVariance );

    writetable(T,'microgliaFeatures.csv')
end

