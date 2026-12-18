function Area = calculateProbeArea(file_info, pix2um, debugMode)
    Area=1;
    flatNum=64;    
    um2pix=1/pix2um; %multiply to convert number of microns to pixels



    debugMode=false;
    image_directory = file_info.folder;
    microglia_path = file_info.iba1;
    dapi_path = file_info.dapi;
    fname = file_info.id;   

    maindir = image_directory;
    cd(maindir);
    cd ..
    histDir=pwd;
    cd(maindir);
    data = imread(microglia_path); 
        %Must be the first or only channel
    data = im2double(data(:,:,1));
    data = rescale(data);


        tmpim_iba1=homocorOIS(data,flatNum);
        iba1Im=rescale(tmpim_iba1); % ensure the images is still [0,1]
        clf;
        iba1Im_lvl=imwlevel(data,[0 mean(iba1Im,'all')],1); % [min max] changes what will become 0 to 1, 1 means it will be normalized
        imshow(iba1Im_lvl);

        iba1binMask = iba1Im_lvl>.5; %imbinarize(tmpim_iba1, iba1Thr); % 0.1 is 10% of the max, could be something to change
        
        imshow(iba1binMask);

        iba1closed=bwareaopen(imclose(iba1binMask, strel('disk', round(5*um2pix,0))),round(200*um2pix,0));

        imshow(iba1closed);
        
        iba1closed_comp=bwlabel(bwareaopen(imcomplement(iba1closed),round(500*um2pix,0)));
        stats=regionprops(iba1closed_comp,'Area');
 
        % Returns the 5 largest elements
        [vals, idx] = maxk([stats.Area], 5);
        maxArea=sum(vals);
        totalArea=size(data,1)*size(data,2);
        Area=(totalArea-maxArea)/totalArea;
        mask=iba1closed_comp<0;
        mask(ismember(iba1closed_comp, idx))=1;
        im_overlay4bd(tmpim_iba1,mask);

        exportgraphics(gcf, [fname '_tissueHoles.tif'], 'Resolution', 300);
        disp(Area);
        return;
    
end
