% making a sample image Iba1 Hist matching
microglia_path = "/sample_image_ch2_2.tif";
data = imread(microglia_path); 
data = im2double(data(:,:,1)); %you may have to change this number to something from 1-3 if you have an RGB image
imshow(data) %to visualize and see if you are in the right channel

data = rescale(data);
writematrix(data,"/histmatchIBA1_raw.csv")

%flattening, modify this number as needed -- modify in extract_microglia_histologyimage.m too if so.
%purpose is to even brightness across entire image so areas with lower intensity don't become undersampled compared to areas with higher intensity (ie. near injury sites).
flattened=homocorOIS(data,16); 
figure()
imshow(flattened)

writematrix(flattened,"/histmatchIBA1_flattened.csv")

%% DAPI Histmatching
% making a sample image
microglia_path = "/sample_image_ch1_3.tif";
data = imread(microglia_path); 
data = im2double(data(:,:,1)); %you may have to change this number to something from 1-3 if you have an RGB image
imshow(data) %to visualize and see if you are in the right channel

data = rescale(data);
writematrix(data,"/histmatchDAPI_raw.csv")

%flattening, modify this number as needed -- modify in extract_microglia_histologyimage.m too if so.
%purpose is to even brightness across entire image so areas with lower intensity don't become undersampled compared to areas with higher intensity (ie. near injury sites).
flattened=homocorOIS(data,16); 
figure()
imshow(flattened)

writematrix(flattened,"/histmatchDAPI_flattened.csv")
