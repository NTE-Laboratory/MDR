
% ZT14_4_A15_4_injury_rawmicrogliaID12_cluster0
% ZT2_4_A5_2_contra_rawmicrogliaID81_cluster1
% ZT14_3_A15_1_injury_rawmicrogliaID86_cluster2
% ZT2_2_A15_4_injury_rawmicrogliaID89_cluster3

%%
flatNum=16;
fname_base='ZT2_2_A15_4_injury_raw';
microgliaID=89;
y=581;
x=580;
cluster=3;

iba1_path=['/Data/timed/',fname_base,'_C002_T001_IBA1.tif'];
dapi_path=['/Data/timed/',fname_base,'_C001_T001_DAPI.tif'];


img_dp=imread(dapi_path);

histMatchDir="/Data/timed/"; % UPDATE THIS PATH

    img_iba1=imread(iba1_path);
    img_iba1 = im2double(img_iba1(:,:,1));
    filePath_rawHistMatch = fullfile(histMatchDir, 'histmatchIBA1_raw.csv');
    filePath_flatHistMatch = fullfile(histMatchDir, 'histmatchIBA1_flattened.csv');
    sample_data=load("histmatchIBA1_raw.csv");
    matched = imhistmatch(img_iba1, sample_data);
    
    data_flat=homocorOIS(matched,flatNum); 
    sample_flat=load("histmatchIBA1_flattened.csv");
    tmpim_iba1 = imhistmatch(data_flat, sample_flat);
    
    
    figure(gcf),clf;
    subplot(2,2,1), imshow(sample_data), title('1. Reference Image');
    subplot(2,2,2), imshow(matched), title('2. IBA1 Matched');
    subplot(2,2,3), imshow(sample_flat), title('3. Reference Flattened'); 
    subplot(2,2,4), imshow(tmpim_iba1), title('4. IBA1 Flattened Matched');

    
        img_dp = im2double(img_dp(:,:,1));
    filePath_rawHistMatch = fullfile(histMatchDir, 'histmatchDAPI_raw.csv');
    filePath_flatHistMatch = fullfile(histMatchDir, 'histmatchDAPI_flattened.csv');
    sample_data=load("histmatchDAPI_raw.csv");
    matched = imhistmatch(img_dp, sample_data);
    
    data_flat=homocorOIS(matched,flatNum); 
    sample_flat=load("histmatchDAPI_flattened.csv");
    tmpim_dapi = imhistmatch(data_flat, sample_flat);
    
    
    figure(gcf),clf;
    subplot(2,2,1), imshow(sample_data), title('1. Reference Image')
    subplot(2,2,2), imshow(matched), title('2. DAPI Matched');
    subplot(2,2,3), imshow(sample_flat), title('3. Reference Flattened'); 
    subplot(2,2,4), imshow(tmpim_dapi), title('4. DAPI Flattened Matched');


ind=[x-100:x+99; y-100:y+99];
pad_dapi=padarray(tmpim_dapi,[100, 100],0,'both');
crop_dapi=pad_dapi(ind(1,:),ind(2,:));
% crop_iba1=padarray(tmpim_iba1(ind(1,:),ind(2,:)),[99-36, 99-36],0,'post');
imshow(crop_dapi);

pad_iba1=padarray(tmpim_iba1,[100, 100],0,'both');
crop_iba1=pad_iba1(ind(1,:),ind(2,:));
% crop_iba1=padarray(tmpim_iba1(ind(1,:),ind(2,:)),[99-36, 99-36],0,'post');
imshow(crop_iba1);

data_crop=[];
data_crop(:,:,2)=crop_iba1;
data_crop(:,:,3)=crop_dapi;
show(data_crop);

mask_path=[fname_base,'_microgliaID',num2str(microgliaID),'_Loc',num2str(y),'_',num2str(x),'_alignedOutputAll.tif'];
mask_all=imread(mask_path);
imshow(mask_all);
% 
% %%
% imshow(imfuse(data_crop(:,:,2),boundarymask(mask_all(:,:,3)),'falsecolor','Scaling','independent','ColorChannels',"green-magenta"));
% 
% %%
% % pad=95;
% % inds2=[100-pad:100+pad-1;100-pad:100+pad-1];
% % data_crop2=[];
% % data_crop2(:,:,2)=crop_iba1(inds2(1,:),inds2(2,:));
% % data_crop2(:,:,3)=imadjust(crop_dapi(inds2(1,:),inds2(2,:)));
% % mask_crop=mask_all(inds2(1,:)-1,inds2(2,:)-1,:);
% imshow(data_crop);
% %%
imshow(imfuse(data_crop(:,:,2),mask_all(:,:,1),'falsecolor','Scaling','independent','ColorChannels',"green-magenta"));
imwrite(data_crop,[fname_base,'_cluster',num2str(cluster),'_microgliaID',num2str(microgliaID),'_Loc',num2str(y),'_',num2str(x),'_cropData.tif'])
imwrite(mask_all,[fname_base,'_cluster',num2str(cluster),'_microgliaID',num2str(microgliaID),'_Loc',num2str(y),'_',num2str(x),'_cropMasks.tif'])
%%
