clear;
clc;

X=xlsread('clustering_data.xlsx');
data=ceil(X*0.9)+1;

h=100;
l=100;
 r1=0.001;
r2=1;
c1=1/r1;
c2=1/r2;
rowrank = randperm(size(data, 1)); 
data1 = data(rowrank,:);
data=zeros(size(data1,1),3);
data(:,1:2)=data1;
data(1:size(data1,1)/2,3)=-1;data(size(data1,1)/2:size(data1,1),3)=1;
set(0,'defaultfigurecolor','w')
figure;
for i=1:size(data,1)
    hold on;
if data(i,3) == 1 
         plot(data(i,1),data(i,2),'ro');
      
else
         plot(data(i,1),data(i,2),'go');
end
end
set(gca, 'TickDir', 'in', 'LineWidth', 1.2, 'FontName', 'Arial', 'FontSize', 16);    
xticks(round(linspace(0, 100, 5)));  
yticks(linspace(0, 100, 5));

box on;axis equal;
xlim([0 100]);ylim([0 100]);
num=h*l;
L=big_Laplacian_matrix(h,l,r1,r2);
Vplus_num2=size(data,1)/2;Vminus_num2=size(data,1)/2;
loss=zeros(10,1);
for xunhuan=1:10
I=zeros(num,1); %定义电流矩阵
for i=1:size(data,1)
    if data(i,3)==-1
        I((data(i,1)-1)*l+data(i,2),1)=-c2/Vminus_num2;
    else
        I((data(i,1)-1)*l+data(i,2),1)=c2/Vplus_num2;
    end
    
end
V=L\I;
 loss(xunhuan,1) = sum((I/c2-V).*c2.*I./c2);


Vplus=0;Vplus_num=0;Vminus=0;Vminus_num=0;
for i=1:size(data,1)
    if data(i,3)==-1
       Vminus=Vminus+V((data(i,1)-1)*l+data(i,2),1);
         Vminus_num=Vminus_num+1;
    else
         Vplus=Vplus+V((data(i,1)-1)*l+data(i,2),1);
         Vplus_num=Vplus_num+1;
    end
end
yuzhi=(Vplus/Vplus_num+Vminus/Vminus_num)/2;
Vplus_num2=0;Vminus_num2=0;
for i=1:size(data,1)
     if V((data(i,1)-1)*l+data(i,2),1)-yuzhi<0
        data(i,3)=-1;Vminus_num2=Vminus_num2+1;
    else
          data(i,3)=1;Vplus_num2=Vplus_num2+1;
    end
    
end

end
figure;
for i=1:size(data,1)
    hold on;
if data(i,3) == 1 
         plot(data(i,1),data(i,2),'ro');
      
else
         plot(data(i,1),data(i,2),'go');
end
end
box on;axis equal;
xlim([0 100]);ylim([0 100]);
set(gca, 'TickDir', 'in', 'LineWidth', 1.2, 'FontName', 'Arial', 'FontSize', 16);    

xticks(round(linspace(0, 100, 5)));  

yticks(linspace(0, 100, 5));

