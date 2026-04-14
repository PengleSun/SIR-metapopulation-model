function dy = meta2(t,y)

global m  lambda  gamma  diff  w  kmaxreal r c

%% 模型

% 计算a d 
S=zeros(1,m);
I=zeros(1,m);
R=zeros(1,m);
z=zeros(1,m);
v=zeros(1,m);
zeta=zeros(1,m);
k0=0;
for i=1:m
    for k=1:kmaxreal(i)
        S(i)=S(i)+y(k0+k);
        I(i)=I(i)+y(k0+kmaxreal(i)+k);
        R(i)=R(i)+y(k0+2*kmaxreal(i)+k);
        z(i)=z(i)+k*y(k0+kmaxreal(i)+k);
        v(i)=v(i)+k*(y(k0+k)+y(k0+kmaxreal(i)+k));
        zeta(i)=z(i)/v(i);
    end
    k0=k0+3*kmaxreal(i);
end
N=S+I+R;
p=zeros(1,m);
for i = 1:m
    h(i)=sum(w(:,i).*N');
    p(i)=diff*h(i)/N(i);
    % p(i)= (sum(w(:,i).*N)) / N(i);
end
dy = zeros(3 * sum(kmaxreal),1); 
%% 模型方程
h0=0;
for i = 1: m
    for k = 1:kmaxreal(i)
        if k == 1
            dy(h0+k)=r{i}(k)*diff*sum(w(:,i).*S')-diff*y(h0+k)-lambda*y(h0+k)*zeta(i)...
                -p(i)*c(i)*y(h0+k)+2*diff*y(h0+k+1); %Si1
            dy(h0+kmaxreal(i)+k)=r{i}(k)*diff*sum(w(:,i).*I')-diff*y(h0+kmaxreal(i)+k)+lambda*y(h0+k)*zeta(i)...
                -gamma*y(h0+kmaxreal(i)+k)-p(i)*c(i)*y(h0+kmaxreal(i)+k)+2*diff*y(h0+kmaxreal(i)+k+1); %Ii1
            dy(h0+2*kmaxreal(i)+k)=r{i}(k)*diff*sum(w(:,i).*R')-diff*y(h0+2*kmaxreal(i)+k)...
                +gamma*y(h0+kmaxreal(i)+k)-p(i)*c(i)*y(h0+2*kmaxreal(i)+k)+2*diff*y(h0+2*kmaxreal(i)+k+1); %Ri1
        elseif k == kmaxreal(i)
            dy(h0+k)=r{i}(k)*diff*sum(w(:,i).*S')-diff*y(h0+k)-lambda*k*y(h0+k)*zeta(i)...
                +p(i)*c(i)*y(h0+k-1)-diff*k*y(h0+k); %Sikmaxreal(i)
            dy(h0+kmaxreal(i)+k)=r{i}(k)*diff*sum(w(:,i).*I')-diff*y(h0+kmaxreal(i)+k)+lambda*k*y(h0+k)*zeta(i)-gamma*y(h0+kmaxreal(i)+k)...
                +p(i)*c(i)*y(h0+kmaxreal(i)+k-1)-diff*k*y(h0+kmaxreal(i)+k); %Iikmaxreal(i)
            dy(h0+2*kmaxreal(i)+k)=r{i}(k)*diff*sum(w(:,i).*R')-diff*y(h0+2*kmaxreal(i)+k)+gamma*y(h0+kmaxreal(i)+k)...
                +p(i)*c(i)*y(h0+2*kmaxreal(i)+k-1)-diff*k*y(h0+2*kmaxreal(i)+k); %Rikmaxreal(i)
        else
            dy(h0+k)=r{i}(k)*diff*sum(w(:,i).*S')-diff*y(h0+k)-lambda*k*y(h0+k)*zeta(i)...
                +p(i)*c(i)*(y(h0+k-1)-y(h0+k))+diff*((k+1)*y(h0+k+1)-k*y(h0+k)); %Sik
            dy(h0+kmaxreal(i)+k)=r{i}(k)*diff*sum(w(:,i).*I')-diff*y(h0+kmaxreal(i)+k)+lambda*k*y(h0+k)*zeta(i)-gamma*y(h0+kmaxreal(i)+k)...
                +p(i)*c(i)*(y(h0+kmaxreal(i)+k-1)-y(h0+kmaxreal(i)+k))+diff*((k+1)*y(h0+kmaxreal(i)+k+1)-k*y(h0+kmaxreal(i)+k)); %Iik
            dy(h0+2*kmaxreal(i)+k)=r{i}(k)*diff*sum(w(:,i).*R')-diff*y(h0+2*kmaxreal(i)+k)+gamma*y(h0+kmaxreal(i)+k)...
                +p(i)*c(i)*(y(h0+2*kmaxreal(i)+k-1)-y(h0+2*kmaxreal(i)+k))+diff*((k+1)*y(h0+2*kmaxreal(i)+k+1)-k*y(h0+2*kmaxreal(i)+k)); %Rik
        end
    end
    h0=h0+3*kmaxreal(i);
end
end