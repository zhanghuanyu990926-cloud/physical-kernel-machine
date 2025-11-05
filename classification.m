clear; clc; 
tic

%xor data
% X = [0 0; 0 1; 1 0; 1 1];
% Y = [1; -1; -1; 1]; 
% 
% X = repmat(X, 20, 1) + 0.2 * randn(80,2);
% y = repmat(Y, 20, 1);
% 
% X = round((X - min(X(:))) / (max(X(:)) - min(X(:))) * 50)+5;

%moon data
N = 100; 
theta = linspace(0, 2*pi, N)';

r1 = ones(N,1);
r2 = 1.8 * ones(N,1);
x1 = [r1 .* cos(theta), r1 .* sin(theta)]+ 0.1 * randn(N,1);
x2 = [r2 .* cos(theta), r2 .* sin(theta)]+ 0.1 * randn(N,1);

X = [x1; x2];
X= round((X - min(X(:))) / (max(X(:)) - min(X(:))) * 50)+5;
y = [ones(N,1); -ones(N,1)];


rowrank = randperm(size(X, 1));

X= X(rowrank,:);
y= y(rowrank,:);


train_data=[X(1:N*3/4,:);X(N+1:N*7/4,:)];test_data=[X(N*3/4+1:N,:);X(N*7/4+1:N*2,:)];
train_data_label=[y(1:N*3/4,:);y(N+1:N*7/4,:)];test_data_label=[y(N*3/4+1:N,:);y(N*7/4+1:N*2,:)];
X=train_data;y=train_data_label;
%blobs data
%     N = 100; 
%     noise = 0.1;  
%     
%     theta1 = linspace(0, pi, N/2)';  
%     r1 = 1 + noise * randn(N/2, 1);  
%     x1 = r1 .* cos(theta1);  
%     y1 = r1 .* sin(theta1);  
%     
%     theta2 = linspace(pi, 2*pi, N/2)';  
%     r2 = 1 + noise * randn(N/2, 1);  
%     x2 = r2 .* cos(theta2) + 1.0;  
%     y2 = r2 .* sin(theta2) + 0.3;  
%     
%     X = [x1, y1; x2, y2];  
%     X= round((X - min(X(:))) / (max(X(:)) - min(X(:))) * 50)+5;
%     y = [ones(N/2,1); -ones(N/2,1)];  

N = size(X, 1)/2;
rowrank = randperm(size(X, 1)); 

X= X(rowrank,:);
y= y(rowrank,:);
train_data=[X(1:N*3/4,:);X(N+1:N*7/4,:)];test_data=[X(N*3/4+1:N,:);X(N*7/4+1:N*2,:)];
train_data_label=[y(1:N*3/4,:);y(N+1:N*7/4,:)];test_data_label=[y(N*3/4+1:N,:);y(N*7/4+1:N*2,:)];
X=train_data;y=train_data_label;

N = size(X, 1);

h=60;
lie=h;
X=X-30+h/2;


r1=0.01;
r2=1;
c1=1/r1;
c2=1/r2;
num=h*lie;
Lap=big_Laplacian_matrix(h,lie,r1,r2);
I=zeros(num,1); 


Ieta=zeros(num,1); Ieta((ceil(h/2)-1)*lie+ceil(lie/2))=1; 
          Veta=Lap\Ieta; eta=Veta((ceil(h/2)-1)*lie+ceil(lie/2));
buchang=1/eta;
C = 1; 
tol = 1e-2;  
max_passes = 5; 
alpha = zeros(N, 1);  
b = 0; 
passes = 0; 


while passes < max_passes  
    num_changed_alphas = 0; 
    for i = 1:N  
  
       V=Lap\I*buchang;
       EE=zeros(N,1);
       for ii=1:N
           EE(ii)=V((X(ii,1)-1)*lie+X(ii,2)) + b-y(ii);
       end

        E_i=EE(i);
 
        if (y(i) * E_i < -tol && alpha(i) < C) || (y(i) * E_i > tol && alpha(i) > 0)  

            EEa=abs(EE-E_i);
          max_indices=find(EEa==max(EEa));
         j = max_indices(randi(length(max_indices)));
             E_j=EE(j);
            alpha_i_old = alpha(i);  
            alpha_j_old = alpha(j);  

            if y(i) ~= y(j)  
                L = max(0, alpha(j) - alpha(i));  
                H = min(C, C + alpha(j) - alpha(i));  
            else  
                L = max(0, alpha(i) + alpha(j) - C);  
                H = min(C, alpha(i) + alpha(j));  
            end  

            if L == H  
                continue;  
            end  


          Ieta=zeros(num,1); Ieta((X(i,1)-1)*lie+X(i,2))=1; Ieta((X(j,1)-1)*lie+X(j,2))=-1;
          Veta=Lap\Ieta*buchang;
            eta = Veta((X(j,1)-1)*lie+X(j,2))-Veta((X(i,1)-1)*lie+X(i,2)); 
            
            if eta >= 0  
                continue;  
            end  

  
            alpha(j) = alpha(j) - (y(j) * (E_i - E_j)) / eta;  


            alpha(j) = min(H, max(L, alpha(j)));  

            if abs(alpha(j) - alpha_j_old) < 1e-5  
                continue;  
            end  


            alpha(i) = alpha(i) + y(i) * y(j) * (alpha_j_old - alpha(j));  


            Ib1=zeros(num,1); Ib1((X(i,1)-1)*lie+X(i,2))=y(i) * (alpha(i) - alpha_i_old); Ib1((X(j,1)-1)*lie+X(j,2))=y(j) * (alpha(j) - alpha_j_old);
          Vbl=Lap\Ib1*buchang;
            b1 = b - E_i - Vbl((X(i,1)-1)*lie+X(i,2));  
            b2 = b - E_j - Vbl((X(j,1)-1)*lie+X(j,2));  


            if 0 < alpha(i) && alpha(i) < C  
                b = b1;  
            elseif 0 < alpha(j) && alpha(j) < C  
                b = b2;  
            else  
                b = (b1 + b2) / 2;  
            end  
            
            I((X(i,1)-1)*lie+X(i,2))=alpha(i)*y(i);
            I((X(j,1)-1)*lie+X(j,2))=alpha(j)*y(j);

            num_changed_alphas = num_changed_alphas + 1;  
        end  
    end  


    if num_changed_alphas == 0  
        passes = passes + 1;  
    else  
        passes = 0;  
    end  
end  

figure;  set(0,'defaultfigurecolor','w');


[x1Grid, x2Grid] = meshgrid(1:1:h, 1:1:h); 
xGrid = [x1Grid(:), x2Grid(:)]; 
decisionValues = zeros(size(xGrid, 1), 1);  
decisionValues2 = zeros(size(xGrid, 1), 1);
V=Lap\I*buchang;
for i = 1:size(xGrid, 1)  
   decisionValues2(i) = (V(i)+b) ; 
    decisionValues(i) = sign(V(i)+b) ; 
end  


        
        contourf(x1Grid, x2Grid, reshape(decisionValues, size(x1Grid)), 'LineColor', 'none');  
        colormap([0.7 0.9 1; 1 0.8 0.8]);  
        hold on;  

       zao1= find(y==1); zao2= find(y==-1);
       h1= scatter(X(zao1, 1), X(zao1, 2), 30, 'r', 'filled', 'MarkerEdgeColor', 'k');  
        hold on;
       h2= scatter(X(zao2, 1), X(zao2, 2), 30, 'b', 'filled', 'MarkerEdgeColor', 'k');  
        hold on;
        zao1= find(test_data_label==1); zao2= find(test_data_label==-1);
       h3= scatter(test_data(zao1, 1), test_data(zao1, 2), 30, 'MarkerEdgeColor', 'r');  
        hold on;
        h4= scatter(test_data(zao2, 1), test_data(zao2, 2), 30, 'MarkerEdgeColor', 'b');  
        hold on;
h5=contour(x1Grid, x2Grid, reshape(decisionValues2, size(x1Grid)), [0 0], 'k', 'LineWidth', 2); 

  set(0,'defaultfigurecolor','w');
xlabel('Feature 1');  
ylabel('Feature 2');  

set(gca,'FontSize',19);
axis equal
grid on;  
hold off;
set(gca, 'XTick', [0, 20, 40, 60]);  
set(gca, 'YTick', [0, 20, 40, 60]);  
toc