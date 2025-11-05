tic
clear;clc

y2=imread('bird.png');
y1= im2double(y2);
y1= rgb2gray(y1);

n=4;
new=zeros(10,10);
for i=1:size(y1,1)/n
    for  j=1:size(y1,2)/n
        new(i,j)=y1(i*n,j*n);

    end
end



dd=y1';
data=dd(:);

h=size(y1,1);
l=size(y1,2);
r1=0.002;
r2=1;
c1=1/r1;
c2=1/r2;
num=h*l;
L=big_Laplacian_matrix(h,l,r1,r2);
I=zeros(num,1); 
for xunhuan=1:1000

V=L\I;

for i=1:num
    if mod(mod(i,l),n)==0&&mod(ceil(i/l),n)==0
    I(i)=I(i)+5*(data(i)-V(i));
    end

end

end
resulttu=reshape(V,[l,h]);
resulttu=resulttu';



psnr_valuea=psnr(resulttu, y1);  
ssim_valuea=ssim(resulttu, y1);  


scaleFactor = n; 

% 使用双三次插值对图像进行缩放
img_resized = imresize(new, scaleFactor, 'bicubic');
% for i=1:size(new,1)
%     for  j=1:size(new,2)
%         img_resized(n*i,n*j)=y1(n*i,n*j);
% 
%     end
% end

% figure;
% imshow(img_resized);
% title('双三次插值后的图像');

cubic_psnr_valueb=psnr(img_resized, y1);  %值越大越好
cubic_ssim_valueb=ssim(img_resized, y1);  %值越大越好


data_psnr(1,2)=psnr_valuea;data_psnr(1,1)=cubic_psnr_valueb;
data_ssim(1,2)=ssim_valuea;data_ssim(1,1)=cubic_ssim_valueb;
toc



