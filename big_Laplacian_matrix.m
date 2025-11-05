function L_m=big_Laplacian_matrix(h,l,r1,r2)

c1=1/r1;
c2=1/r2;%定义电导
num=h*l;%节点个数

x=zeros(1,2*(h-1)*l+2*(l-1)*h+num);
y=zeros(1,2*(h-1)*l+2*(l-1)*h+num);
z=zeros(1,2*(h-1)*l+2*(l-1)*h+num);
nodi=2*(h-1)*l+2*(l-1)*h;
k=1;%计数器
for i=1:num
    if mod(i,l)~=0
        x(k)=i;
        y(k)=i+1;
      z(k)=-c1;
      z(nodi+i)=z(nodi+i)+c1;
      z(nodi+i+1)=z(nodi+i+1)+c1;
      k=k+1;
    end
    if i+l<=num
        x(k)=i;
        y(k)=i+l;
      z(k)=-c1;
      z(nodi+i)=z(nodi+i)+c1;
       z(nodi+i+l)=z(nodi+i+l)+c1;
      k=k+1;
    end
    
end

single=k-1;%矩阵为对称元素的个数
for k2=1:single %使为对称矩阵
 x(k)=y(k2);
 y(k)=x(k2);
 z(k)=z(k2);
 k=k+1;
end

dia=1;%计数器
for i=nodi+1:nodi+num
    x(i)=dia;
    y(i)=dia;
    z(i)=z(i)+c2;
    dia=dia+1;
end


L2=sparse(x,y,z,num,num);
% L=full(L2);
L_m=L2;