clear,clc
sect_001 = readmatrix('sect_001');
sect_002 = readmatrix('sect_002');
sect_003 = readmatrix('sect_003');
data = {sect_001,sect_002,sect_003};
geo = readmatrix("mesh.dat");


span_load = readmatrix('span_load');


for i = 1:length(data)  
figure(i)
    plot(data{i}(:,1),data{i}(:,2),'x--')
    xlabel('x/c')
    ylabel('C_P')
    title(['Plot for Section ', num2str(i)])
end

%plotting sth
figure(4)
scatter(span_load(:,2),span_load(:,1))
% 
% figure(5)
% scatter(geo(2:668,2),geo(2:668,1))