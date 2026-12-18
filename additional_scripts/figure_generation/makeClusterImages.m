
direct_c = '/Histology_ex';

folder_main='/Histology_ex/';
directs = {[folder_main,'Data/5-24-24 contra WT group 1 iba1 gfap igg'],...
    [folder_main,'Data/5-24-24 WT Ib1_GFAP_IgG Group 2'],...
    [folder_main,'Data/Group1'],...
    [folder_main,'Data/stiff vs flex contralateral'],...
    [folder_main,'Data/9-28-2023 Ch1 DAPI Ch2 GFAP Ch3 Iba-1 Ch4 caspase'],...
    [folder_main,'Data/10-5-2023 Ch1 DAPI Ch2 GFAP Ch3 Iba-1 Ch4 caspase'],...
    [folder_main,'Data/timed']};

for d=1:size(directs,2)
    direct=directs{d};
    % Get all .tif files
    tif_files = dir(fullfile(direct, '*.tif'));
    
    if isempty(tif_files)
        warning('No .tif files found in directory');
        return;
    end
    
    for i=1:size(tif_files,1)
        
        marker="_C00";
        tif_files(i).fname=extractBefore(tif_files(i).name,marker);
    end
    [~,idx]=unique({tif_files.fname},'stable');
    tif_unique=tif_files(idx);

    for i=1:size(tif_unique,1)
        plot_skeletons_clustered_overlay(direct, direct_c, tif_unique(i).fname);
    end
end
%%
function plot_skeletons_clustered_overlay(direct, direct_c, fname)
    folder = fullfile(direct,[fname '.tif.frames'] ); %[fname '.tif.frames']
    load(fullfile(folder, 'microgliaFeatures_final.mat'));
    coordsTable = readtable(fullfile(folder, 'microgliaFeatures.csv'));
    clusters = readtable(fullfile(direct_c, 'clustered_cells_methods_paper.csv'));
    imgStats = readtable(fullfile(direct_c, 'clusters_with_area_normalized.csv'));

    rawImgTif = dir(fullfile(folder,[fname, '_C00','*','_IBA1.tif']));

    % Load raw histology image
    rawImgPath = fullfile(rawImgTif.folder,rawImgTif.name); %strcat(folder,'/',fname,'_C002_T001_IBA1.tif');
    rawImg = imread(rawImgPath);
    rawImg = rawImg(:,:,1); %1 if 3

    rawImg = mat2gray(rawImg);
    % Match coordinate system (VERY IMPORTANT)
    rawImg = flipud(rawImg);
    data = rescale(rawImg);

    sample_data = load([direct_c '/histmatch_raw.csv']);
    matched = imhistmatch(data, sample_data);
    data = matched;

    tmpim_iba1=homocorOIS(data,16); %flattening
    sample_tmpim = load([direct_c '/histmatch_flattened.csv']);
    matched = imhistmatch(tmpim_iba1, sample_tmpim);
    data = imadjust(matched);
    fig = figure();
    imshow(data,[min(data,[],"all") max(data,[],"all")])
    exportgraphics(fig, ...
        fullfile(folder,'norm_iba1.png'), ...
        'Resolution',500,'BackgroundColor','black');

    fig = figure('Color', 'w');
    hold on;
    axis equal off;
    xlim([0 1024])
    ylim([0 1024])

    imagesc([0 1024], [0 1024], data),clim([min(data,[],"all") max(data,[],"all")]);
    colormap(gray);
    set(gca, 'YDir', 'normal');
    alpha(1);   % controls how faint the histology is

    cluster_colors = [
        255   0   255;  % Cluster 1
        50 142 191;     % Cluster 2
        4  179 33;      % Cluster 3
        255 196 3;      % Cluster 4
        255 136 0
    ] / 255;
    cluster_sub = clusters(strcmp(clusters.fname, fname), :);
    % [~,id_cs]=unique(cluster_sub.CellID);
    % cluster_sub=cluster_sub(id_cs,:);
    if size(cluster_sub,1)==0
        cluster_sub = clusters(strcmp(clusters.fname, fname(3:end)), :);
    end
    if size(cluster_sub,1)==0
        close all;
        return;
    end
    group_str="";

    if cluster_sub.probe(1)==0
        group_str=strcat(group_str,"_Contra");
    else
        if cluster_sub.stiff(1)==1
            group_str=strcat(group_str,"_Stiff");
        else
            group_str=strcat(group_str,"_Flex");
        end
    end
    
    if cluster_sub.acute(1)==1
        group_str=strcat(group_str,"_Acute");
    else
        group_str=strcat(group_str,"_Chronic");
    end
    group_str=char(group_str);

    imgcluster_sub = imgStats(strcmp(imgStats.fname, fname), :);
    if size(imgcluster_sub,1)>1
        imgcluster_sub = imgStats(1, :);
    end
    imgStats_str=char(strcat('_C0_',num2str(imgcluster_sub.C0_norm),'_C1_',num2str(imgcluster_sub.C1_norm),'_C2_',num2str(imgcluster_sub.C2_norm),'_C3_',num2str(imgcluster_sub.C3_norm)));
    
    %% ---- Plot skeletons ----
    for c = 1:length(mData)
        % if sum(mData(c).skeletonMask,'all') == 0 || sum(mData(c).somaMask,'all') < 15
        %     continue;
        % end
        row_idx = find(cluster_sub.CellID == c);
        if ~isempty(row_idx)
            cluster_label = cluster_sub.gmm_pca_labels(row_idx);
            color = cluster_colors(cluster_label + 1, :);
        else
            continue;
        end
        % Skeleton mask
        img = double(mData(c).skeletonMask | mData(c).somaMask);
        img = flipud(img);
        % Coordinates
        x = coordsTable{c,3} - 100;
        y = coordsTable{c,4} - 100;
        y = 1024 - y;
        [h,w] = size(img);
        xStart = x - w/2;
        yStart = y - h/2;
        rgbImg = cat(3, img*color(1), img*color(2), img*color(3));
        image('XData',[xStart xStart+w], ...
              'YData',[yStart yStart+h], ...
              'CData',rgbImg, ...
              'AlphaData',img*1);   % skeleton opacity
    end
try
    exportgraphics(fig, ...
        fullfile(direct_c,[fname, group_str,imgStats_str,'_skeletons_overlaid_on_raw.png']), ...
        'Resolution',500,'BackgroundColor','white');
catch
    n=1;
end
    close all;
end
