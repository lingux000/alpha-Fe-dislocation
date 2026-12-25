clear;clc;figure;

%system parameters
disxy=[175.7676 176.5638];%dislocation center
E_bulk=[-4.012982306460000,0.98832,-4.012982306460000];
length=2.8553*sqrt(6);%box length along z
%file names
counter=0;
file_pre='relaxed';
file_suf='.lmp';

E_sum=0;
for i=1:size(counter,2)
    filename=[file_pre,num2str(counter(i)),file_suf];
    str=readlines(filename);
    
    %read per-atom data
    natom=str2num(str(4));
    ndata=size(str2num(str(10)),2);
    data(natom,ndata)=0;
    for j=1:natom
        data(j,:)=str2num(str(9+j));
    end
    
    %read box and calculate absolute coords
    for j=1:3
        box(j,1:2)=str2num(str(5+j));
        data(:,j+2)=data(:,j+2)*(box(j,2)-box(j,1));
    end
    
     %calculate ratom to dislocation, and sort data according to r 
     ratom=sqrt(sum((data(:,3:4)-disxy).^2,2));
     [~,idx] = sort(ratom); % sort just the last column
     ratom=ratom(idx);
     data = data(idx,:);   % sort the whole matrix using the sort indices
    
    %calculate line energy as function of r
    r=1:1:160;
    E(1:160,1)=0;
    for j=1:natom
        data(j,6)=data(j,6)-E_bulk(data(j,2));
        E(ceil(ratom(j)):160)=E(ceil(ratom(j)):160)+data(j,6);
    end
    E_sum=E_sum+E;
    disp(['File ' filename ' compleled'])
end

E_ave=E_sum/size(counter,2)/length;
semilogx(r(2:130),E_ave(2:130),'b.')

