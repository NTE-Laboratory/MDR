function [y,yy]=shollMasks1(im,loc,parms,mask,inclmask)
% Usage ... y=shollMasks1(im,centerloc,parms,mask,inclmask)
%
% parms = [wid_major wid_minor angle]
% generates a labeled mask centered at center loc with sholl rings of width
% wid in pixels as the major width and wid_minor as minor width if provided
% if an image is provided the average signal and area is also returned
% if mask is provided then the scholl is distance based
% if inclmask is provided then the sholl masks only encompass those in this
% mask
% Ex. shollMasks1(im,[91 121],25)

do_im=0;
do_mask=0;

if ~exist('mask','var'), mask=[]; end;
if ~exist('inclmask','var'), inclmask=[]; end;

if isempty(mask), do_mask=0; else, do_mask=1; end;
if isempty(inclmask), inclmask=ones(size(im)); end;

if length(im)==2, imsz=im; else, imsz=size(im); do_im=1; end;
if length(parms)==1, parms(2:3)=[parms(1) 0]; end;
if length(parms)==2, parms(3)=0; end;

if prod(size(loc))==prod(size(im))&isempty(mask),
  mask=loc;
  loc=[];
  do_mask=1;
end

wid=parms(1);
wid_minor=parms(2);
wid_rot=parms(3);

min_wid=min([wid wid_minor]);
nwid=floor(max(imsz)/min_wid);

if do_mask, 
  tmpdist=bwdist(mask);
  nwid=ceil(max(tmpdist(:))/wid);
end;

y=zeros(imsz);

for mm=1:nwid,
  if do_mask,
    tmpim=(tmpdist<=((nwid-mm+1)*wid));
  else,
    tmpim=ellipse(imsz,loc(1),loc(2),(nwid-mm+1)*wid,(nwid-mm+1)*wid_minor,wid_rot,1);
  end
  y(find(tmpim&inclmask))=nwid-mm+1;
end

tmpdist=zeros(size(im));
tmpdist(loc(1),loc(2))=1;
tmpdist=bwdist(tmpdist);

y_avg(1)=im(round(loc(1)),round(loc(2)));
y_std(1)=0;
y_n(1)=1;
y_x(1)=0;
for mm=1:max(y(:)), 
  tmpii=find(y==mm);
  y_n(mm+1)=length(tmpii);
  y_x(mm+1)=mean(tmpdist(tmpii));
  if do_im,
    y_avg(mm+1)=mean(im(tmpii));
    y_std(mm+1)=std(im(tmpii));
  end
end

if do_im,
  yy=[y_x(:) y_avg(:) y_std(:) y_n(:)];
else,
  yy=[y_x(:) y_n(:)];
end

if nargout==0,
  if do_im,
    figure(gcf), clf,
    subplot(211), show(y),
    subplot(212), plot(yy(:,2)),
  else,
    figure(gcf), clf,
    show(y),
  end
  %clear y yy
end
