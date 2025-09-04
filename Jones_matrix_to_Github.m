% ------------------------------------------------------------------------
% simulation program for Jones matrix of magneto-optical effect
% condition: nonuniform magnetic field of long straight wire
% 微元级联方法

% ------------------------------------------------------------------------
%% ------------------------ main program ----------------------- %%
function Jones_matrix_to_Github()

% basic physical parameters -------
% the unit of current is A
% the unit of wave length is nm
% n0 is not has unit
% miu0 is a constant

current = 1000;
wLength = 830 * 10^-9;
n0 = 1.73977;
miu0 = 4 * pi * 10^-7;

% the unit of Verdet constant is min / (T * cm)
% the unit of linear birefringence is min / cm

verdet = 80;
linearBire = 3;

% to translat the unit of Verdet const. to rad / (T * m),
% and to translate the unit of linear birefringence to rad / m

transFactor = 100 / 60; %一弧度等于60弧分
verdet = transFactor * verdet;
linearBire = transFactor * linearBire;

% translating Verdet const. and linear birefringence to media section

transFactor = wLength * n0 / (2 * pi);
gama = transFactor * linearBire;
beta = transFactor * verdet;

% basic geometric parameters -------

glassLength = 0.05;
dzLength = 10^-6;
hDist = -0.025; %玻璃中心点位置坐标
vDist1 = 0.02;
vDist2 = 0.03;

% distribution of magnetic field,alpha and phi

zFrom = hDist - glassLength / 2;
zTo = - hDist + glassLength / 2;
dzNumber = round((zTo - zFrom) / dzLength);
Bz = zeros(dzNumber,2);
Alphaz = zeros(dzNumber,2);
dPhi = zeros(dzNumber,2);

for vNum = 1 : 2
    if vNum == 1
       vDist = vDist1;
    else
       vDist = vDist2; 
    end
    [dPhi(:,vNum),Alphaz(:,vNum),Bz(:,vNum)] = GetParametersOfdz(dzNumber,...
        dzLength,vDist,zFrom,gama,beta,n0,wLength,current,miu0);
    RadToDeg = 180 / pi;
    Alphaz(:,vNum) = RadToDeg * Alphaz(:,vNum);    
    dPhi(:,vNum) = RadToDeg * dPhi(:,vNum);
end
close all; %关闭所有的Figure窗口
DistributedDraw(Bz,Alphaz,dzNumber,zFrom,dzLength,vDist1,vDist2);

% Jones matrix and its parameters caculation below --------

posStep = 0.005; %玻璃块水平轴上移动的步长
posNum = 1 + 2 * abs(hDist) / posStep;%玻璃块移动次数
dzNumber = round(glassLength / dzLength);

% JonesM is calculated by cascade connection method,PhiM,AlphaM and
% SigmaM are achieved from JonesM. here, M = Matrix. 
% PhiF,AlphaF and SigmaF is calulated from formulations. and JonesF come
% from PhiF,AlphaF and SigmaF. here, F = Formula

JonesM = zeros(posNum,2,2,2);
JonesF = zeros(posNum,2,2,2);
JonesD = zeros(posNum,2,2,2);
PhiM = zeros(posNum,2);
AlphaM = zeros(posNum,2);
SigmaM = zeros(posNum,2);
PhiF = zeros(posNum,2);
AlphaF = zeros(posNum,2);
SigmaF = zeros(posNum,2);
PhiD = zeros(posNum,2);
AlphaD = zeros(posNum,2);
SigmaD = zeros(posNum,2);
AlphaErr = zeros(posNum,2);
PhiErr = zeros(posNum,2);
SigmaErr = zeros(posNum,2);
AlphaErr1 = zeros(posNum,2);
PhiErr1 = zeros(posNum,2);
SigmaErr1 = zeros(posNum,2);

JAR = zeros(posNum,2);
JAI = zeros(posNum,2);
JBR = zeros(posNum,2);
JBI = zeros(posNum,2);

JAR1 = zeros(posNum,2);
JAI1 = zeros(posNum,2);
JBR1 = zeros(posNum,2);
JBI1 = zeros(posNum,2);

for vNum = 1 : 2
    if vNum == 1
       vDist = vDist1;
    else
       vDist = vDist2; 
    end
    [JonesM(:,:,:,vNum),JonesF(:,:,:,vNum),JonesD(:,:,:,vNum),...
        PhiM(:,vNum),AlphaM(:,vNum),SigmaM(:,vNum),...
        PhiF(:,vNum),AlphaF(:,vNum),SigmaF(:,vNum),...
        PhiD(:,vNum),AlphaD(:,vNum),SigmaD(:,vNum),...
        AlphaErr(:,vNum),PhiErr(:,vNum),SigmaErr(:,vNum),...
        AlphaErr1(:,vNum),PhiErr1(:,vNum),SigmaErr1(:,vNum),JAR(:,vNum),...
        JAR1(:,vNum),JAI(:,vNum),JAI1(:,vNum),JBR(:,vNum),JBR1(:,vNum),...
       JBI(:,vNum),JBI1(:,vNum)] = ...
        GetJonesMSequence(hDist,vDist,posStep,posNum,glassLength,...
        dzNumber,dzLength,current,miu0,beta,gama,n0,wLength);     
end

Position = zeros(posNum,1);
for pos = 1 : posNum
    Position(pos) = hDist + (pos - 1) * posStep;
end

% Display(JonesM,PhiM,AlphaM,SigmaM,PhiF,AlphaF,SigmaF,PhiD,AlphaD,SigmaD,AlphaErr,PhiErr,SigmaErr,...
%     AlphaErr1,PhiErr1,SigmaErr1,Position,vDist1,vDist2,JAR1,JonesF)
DrawJonesM(JonesM,JonesF,JonesD,Position,hDist,vDist1,vDist2);
% DrawParameters(PhiM,PhiF,PhiD,AlphaM,AlphaF,AlphaD,SigmaM,SigmaF,SigmaD,Position,...
%     hDist,vDist1,vDist2);
% DrawErrors(PhiErr,AlphaErr,SigmaErr,Position,...
%     hDist,vDist1,vDist2);
% DrawJonesErrors(JAR,JAI,JBR,JBI,JAR1,JAI1,JBR1,JBI1,...
%     Position,hDist,vDist1,vDist2)

% DrawErrors(PhiErr1,AlphaErr1,SigmaErr1,Position,...
%     hDist,vDist1,vDist2);
% DrawErrors2(PhiErr,PhiErr1,AlphaErr,AlphaErr1,SigmaErr,SigmaErr1,...
%     Position,hDist,vDist1,vDist2)




%% ------------------------- function 1 ------------------------ %%
% ------- to get Jones matrix,its parametres and parameter weights -------
function [JonesM,JonesF,JonesD,PhiM,AlphaM,SigmaM,PhiF,AlphaF,SigmaF,PhiD,AlphaD,SigmaD,...
    AlphaErr,PhiErr,SigmaErr,AlphaErr1,PhiErr1,SigmaErr1,JAR,JAI,JBR,JBI,JAR1,JAI1,...
    JBR1,JBI1] = GetJonesMSequence(hDist,vDist,posStep,...
    posNum,glassLength,dzNumber,dzLength,current,miu0,beta,gama,n0,wLength) 

JonesM = zeros(posNum,2,2);
JonesF = zeros(posNum,2,2);
JonesD = zeros(posNum,2,2);

PhiM = zeros(posNum,1);
AlphaM = zeros(posNum,1);
SigmaM = zeros(posNum,1);

PhiF = zeros(posNum,1);
AlphaF = zeros(posNum,1);
SigmaF = zeros(posNum,1);

PhiD = zeros(posNum,1);
AlphaD = zeros(posNum,1);
SigmaD = zeros(posNum,1);

AlphaErr = zeros(posNum,1);
PhiErr = zeros(posNum,1);
SigmaErr = zeros(posNum,1);

AlphaErr1 = zeros(posNum,1);
PhiErr1 = zeros(posNum,1);
SigmaErr1 = zeros(posNum,1);

JAR = zeros(posNum,1);
JAI = zeros(posNum,1);
JBR = zeros(posNum,1);
JBI = zeros(posNum,1);
JAR1 = zeros(posNum,1);
JAI1 = zeros(posNum,1);
JBR1 = zeros(posNum,1);
JBI1 = zeros(posNum,1);
Position = zeros(posNum,1);



for pos = 1 : posNum
    Position(pos) = hDist + (pos - 1) * posStep; %玻璃块每次移动后，玻璃中心点的位置坐标（水平轴）
    posFrom = Position(pos) - glassLength / 2;    
    [dPhi,Alphaz,~] = GetParametersOfdz(dzNumber,dzLength,... %得到切分玻璃的每个小块的物理参数
        vDist,posFrom,gama,beta,n0,wLength,current,miu0);   
    
    JonesM(pos,:,:) = GetJonesM(dzNumber,Alphaz,dPhi);        %得到级联J四元矩阵
    [PhiM(pos),AlphaM(pos),SigmaM(pos)] = GetParameters(JonesM(pos,:,:)); %得到级联J三元参数\
    
    [JonesF(pos,:,:),AlphaF(pos),PhiF(pos),SigmaF(pos),...
        AlphaErr(pos),PhiErr(pos),SigmaErr(pos)]...
        = ParameterFormulas(miu0,beta,gama,current,n0,wLength,...  %的I到公式法的jones矩阵和三元参数以及误差参数
        vDist,glassLength,posFrom,AlphaM(pos),PhiM(pos),SigmaM(pos)); 
    
    JonesD(pos,:,:) = GetJonesD(dzNumber,dzLength,...     %得到分布参数模型的jones
    vDist,posFrom,gama,beta,n0,wLength,glassLength,current,miu0);

   [PhiD(pos),AlphaD(pos),SigmaD(pos)] = GetParameters(JonesD(pos,:,:)); %得到分布参数模型的三元参数
    [PhiErr1(pos),AlphaErr1(pos),SigmaErr1(pos)] = GetErrorsD(PhiD(pos),AlphaD(pos),...%得到分布参数模型与级联模型的误差
        SigmaD(pos),PhiM(pos),AlphaM(pos),SigmaM(pos));
    
    [JAR(pos),JAI(pos),JBR(pos),JBI(pos),JAR1(pos),JAI1(pos),JBR1(pos),...   %计算琼斯矩阵四元参数误差
        JBI1(pos)] = GetJonesError(JonesM(pos,:,:),JonesF(pos,:,:),JonesD(pos,:,:));
   
end

%% ------------------------- function 2 ------------------------ %%
% ----------------- to get formulas of Alpha,Phi and Sigma ---------------
function [Jones,alphaF,phiF,sigmaF,alphaErr,phiErr,sigmaErr] = ...
    ParameterFormulas(miu0,beta,gama,current,n0,wLength,vDist,...
    glassLength,posFrom,alphaM,phiM,sigmaM)

% this is the key function of this program. in quadratic function,this 
% function conside all phase-shifts of infinitesimal are the same. 

Jones = zeros(2,2);
radToDeg = 180 / pi;
const1 = 2 * pi / wLength / n0;
const2 = beta * miu0 * current / (2 * pi);

posTo = posFrom + glassLength;
zm = (posTo + posFrom)/2; 
dAngle = atan(posTo / vDist) - atan (posFrom / vDist);
rFrom = sqrt(vDist^2 + posFrom^2);
rTo = sqrt(vDist^2 + posTo^2); 
    
linearBire = gama * glassLength;
circularBire = const2 * dAngle; 

phiF = const1 * sqrt(linearBire^2 + circularBire^2);
sigmaF = -atan(const1 * gama * (zm + vDist * log(rFrom / rTo) / dAngle));
%alphaF = atan(circularBire / linearBire / cos(sigmaF));
alphaF = acos(const1 / phiF * linearBire);

Jones(1,1) = cos(phiF / 2) + 1i * cos(alphaF) * sin(phiF / 2);
Jones(1,2) = -sin(alphaF) * sin(phiF / 2) * (cos(sigmaF) + 1i * sin(sigmaF));
Jones(2,1) = sin(alphaF) * sin(phiF / 2) * (cos(sigmaF) - 1i * sin(sigmaF));
Jones(2,2) = conj(Jones(1,1));
    
alphaF = radToDeg * alphaF;
phiF = radToDeg * phiF;
sigmaF = radToDeg * sigmaF;

alphaErr = (alphaF - alphaM) * 100 / alphaM;
phiErr = (phiF - phiM) * 100 / phiM;
sigmaErr = (sigmaF - sigmaM) * 100 / sigmaM;
if abs(sigmaErr) > 99
    sigmaErr = 0;
end


%% ------------------------- function 3 ------------------------ %%
% -------------------- to calculate dJones matrix ------------------
function Jones = GetJonesM(dzNumber,Alphaz,dPhi)

Jones = eye(2);
for number = 1 : dzNumber    
    dJones = GetdJones(dPhi(number),Alphaz(number));        
    Jones = Jones * dJones; 
end

%% ------------------------- function 4 ------------------------ %%
% ---------------------- to get Jones Matrix of dz -----------------------
function dJones = GetdJones(phiOfdz,alphaOfz)

dJones = zeros(2);
dJones(1,1) = cos(phiOfdz/2) + 1i * cos(alphaOfz) * sin(phiOfdz / 2);
dJones(1,2) = -sin(alphaOfz) * sin(phiOfdz / 2);
dJones(2,1) = -dJones(1,2);
dJones(2,2) = conj(dJones(1,1));

%% ------------------------- function 5 ------------------------ %%
% --------- to calculate parameters acording cascad Jones matrix ---------
function [phi,alpha,sigma] = GetParameters(Jones)

radToDeg = 180 / pi;
phi = atan(sqrt(abs(Jones(1,2))^2 + imag(Jones(1,1))^2) / real(Jones(1,1)));
alpha = atan(abs(Jones(1,2)) / imag(Jones(1,1)));
sigma = -atan(imag(Jones(1,2)) / real(Jones(1,2)));
phi = 2 * radToDeg * phi;
alpha = radToDeg * alpha;
sigma = radToDeg * sigma;

%% ------------------------- function 6 ------------------------ %%
% -------------------- to calculate parameters of dz ---------------------
function [dPhi,Alphaz,Bz] = GetParametersOfdz(dzNumber,dzLength,...
    vDist,zFrom,gama,beta,n0,wLength,current,miu0)

Bz = zeros(dzNumber,1);
dPhi = zeros(dzNumber,1);
Alphaz = zeros(dzNumber,1);

for number = 1 : dzNumber
   %hDist = zFrom + (number - 1) * dzLength;   
   hDist =  (zFrom + (number - 1) * dzLength + zFrom + number * dzLength) / 2;  
   R2 = vDist^2 + hDist^2;    
   Bz(number) = miu0 * current * vDist /(2 * pi * R2);
   circularBire = beta * Bz(number);
   deltan = sqrt(circularBire^2 + gama^2) / n0; 
   dPhi(number) = 2 * pi * deltan * dzLength / wLength;    
   Alphaz(number) = atan(circularBire / gama);    
end

%% ------------------------- function 7 ------------------------ %%
% --------------- to draw the distribution of B and alpha ----------------
function DistributedDraw(Bz,Alphaz,dzNumber,zFrom,dzLength,vDist1,vDist2)

number = round(dzNumber / 50);
position = zeros(number,1);

for num = 1 : dzNumber
    position(num) = zFrom + (num - 1) * dzLength;    
end
pos = downsample(position,number);
Bz1 = downsample(Bz(:,1),number);
Bz2 = downsample(Bz(:,2),number);
Alpha1 = downsample(Alphaz(:,1),number);
Alpha2 = downsample(Alphaz(:,2),number);
dAlpha1 = downsample(diff(Alphaz(:,1)),number);
dAlpha2 = downsample(diff(Alphaz(:,2)),number);

figure('NumberTitle','off','Name','fig.1 distribution of B,alpha and phi');
set(gcf,'unit','normalized','position',[0.05,0.1,0.5,0.4]); 
subplot(1,3,1);
xLabel = 'ΔZ(m)';
yLabel ='磁感应强度水平分量B(T)';
text1 = ['D = ',num2str(vDist1),' m'];
text2 = ['D = ',num2str(vDist2),' m'];
Legend1 = text1;
Legend2 = text2;
DrawCurves(pos,Bz1,Bz2,xLabel,yLabel,Legend1,Legend2,...
    position(1),position(dzNumber),0);
subplot(1,3,2);
yLabel = '\alpha(\circ)';
DrawCurves(pos,Alpha1,Alpha2,xLabel,yLabel,Legend1,Legend2,...
    position(1),position(dzNumber),0);
subplot(1,3,3);
yLabel = 'd\alpha';
DrawCurves(pos,dAlpha1,dAlpha2,xLabel,yLabel,Legend1,Legend2,...
    position(1),position(dzNumber),0);

%% ------------------------- function 8 ------------------------ %%
% ----------------- to draw the elements of Jones matrix -----------------
function DrawJonesM(Jones,JonesF,JonesD,Position,hDist,vDist1,vDist2)

figure('NumberTitle','off','Name','fig.2 elements of Jones matrix');
set(gcf,'unit','normalized','position',[0.05,0.10,0.8,0.8]); 

subplot(2,4,1);
xLabel = 'z_m(m)';
text1 = ['微元法,' 'D = ',num2str(vDist1),' m'];
text2 = ['公式法,' 'D = ',num2str(vDist1),' m'];
text3 = ['分布参数法,' 'D = ',num2str(vDist1),' m'];
Legend1 = text1;
Legend2 = text2;
Legend3 = text3;
yLabel = '对角元素实部';
DrawCurves1(Position,real(Jones(:,1,1,1)),real(JonesF(:,1,1,1)),real(JonesD(:,1,1,1)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);
subplot(2,4,2);
yLabel = '对角元素虚部';
DrawCurves1(Position,imag(Jones(:,1,1,1)),imag(JonesF(:,1,1,1)),imag(JonesD(:,1,1,1)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);
subplot(2,4,3);
yLabel = '非对角元素实部';
DrawCurves1(Position,real(Jones(:,1,2,1)),real(JonesF(:,1,2,1)),real(JonesD(:,1,2,1)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);
subplot(2,4,4);
yLabel = '非对角元素虚部';
DrawCurves1(Position,imag(Jones(:,1,2,1)),imag(JonesF(:,1,2,1)),imag(JonesD(:,1,2,1)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);

text1 = ['微元法,' 'D = ',num2str(vDist2),' m'];
text2 = ['公式法,' 'D = ',num2str(vDist2),' m'];
text3 = ['分布参数法,' 'D = ',num2str(vDist2),' m'];
Legend1 = text1;
Legend2 = text2;
Legend3 = text3;
subplot(2,4,5);
yLabel = '对角元素实部';
DrawCurves1(Position,real(Jones(:,1,1,2)),real(JonesF(:,1,1,2)),real(JonesD(:,1,1,2)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);
subplot(2,4,6);
yLabel = '对角元素虚部';
DrawCurves1(Position,imag(Jones(:,1,1,2)),imag(JonesF(:,1,1,2)),imag(JonesD(:,1,1,2)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);
subplot(2,4,7);
yLabel = '非对角元素实部';
DrawCurves1(Position,real(Jones(:,1,2,2)),real(JonesF(:,1,2,2)),real(JonesD(:,1,2,2)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);

subplot(2,4,8);
yLabel = '非对角元素虚部';
DrawCurves1(Position,imag(Jones(:,1,2,2)),imag(JonesF(:,1,2,2)),imag(JonesD(:,1,2,2)),...
    xLabel,yLabel,Legend1,Legend2,Legend3,hDist,-hDist,2);




%% ------------------------- function 18 ------------------------%%
% ---------------- to get errors of Jones matrix --------------------
    function [JAR,JAI,JBR,JBI,JAR1,JAI1,JBR1,JBI1] = ...
        GetJonesError(JonesM,JonesF,JonesD)
    
    JAR = (real(JonesF(1,1)) - real(JonesM(1,1))) * 100 / (real(JonesM(1,1)));
    JAI = (imag(JonesF(1,1)) - imag(JonesM(1,1))) * 100 / (imag(JonesM(1,1)));
    JBR = (real(JonesF(1,2)) - real(JonesM(1,2))) * 100 / (real(JonesM(1,2)));
    JBI = (imag(JonesF(1,2)) - imag(JonesM(1,2))) * 100 / (imag(JonesM(1,2)));

    JAR1 = (real(JonesD(1,1)) - real(JonesM(1,1))) * 100 / (real(JonesM(1,1)));
    JAI1 = (imag(JonesD(1,1)) - imag(JonesM(1,1))) * 100 / (imag(JonesM(1,1)));
    JBR1 = (real(JonesD(1,2)) - real(JonesM(1,2))) * 100 / (real(JonesM(1,2)));
    JBI1 = (imag(JonesD(1,2)) - imag(JonesM(1,2))) * 100 / (imag(JonesM(1,2)));
    
    if abs(JAI)>99
        JAI = 0;
    end
     if abs(JAI1)>99
        JAI1 = 0;
    end
    

%% ------------------------- function 10 ----------------------- %%
% --------------- curve drawing function for this program ----------------
function DrawCurves(pos,Curve1,Curve2,xLabel,yLabel,Legend1,Legend2,...
    xFrom,xTo,Key)

hold on;
%grid on;
box on;

yMax = max(Curve1);
yMin = min(Curve1);
if yMax < max(Curve2)
    yMax = max(Curve2);
end
if yMin > min(Curve2)
    yMin = min(Curve2);
end

if yMin < 0
   yMin = yMin * 1.001;
else
   yMin = yMin * 0.999;
end
if yMax > 0
    yMax = yMax * 1.001;
else
    yMax = yMax * 0.999;
end

axis([xFrom xTo yMin yMax]);

if Key == 1
    style1 = 'bo-';
    style2 = 'rs-';
elseif Key == 2
    style1 = 'b-';
    style2 = 'ro';
else
    style1 = 'bs-';
    style2 = 'r-';
end

Edge = 'MarkerEdgeColor';
Face = 'MarkerFaceColor';
Size = 'MarkerSize';
plot(pos,Curve1,style1,Edge,'b',Face,'w',Size,4);
plot(pos,Curve2,style2,Edge,'r',Face,'w',Size,5);

xlabel(xLabel);
ylabel(yLabel);
handle = legend(Legend1,Legend2,'Location','NorthOutside');
set(handle,'Box','off');
hold off;
%% 

function JonesD = GetJonesD(dzNumber,dzLength,...
    vDist,zFrom,gama,beta,n0,wLength,glassLength,current,miu0)

JonesD = zeros(2);
BR = 0;
BI = 0;
const1 = 2 * pi / n0 / wLength;

for number = 1 : dzNumber  
   hDist =  (zFrom + (number - 1) * dzLength + zFrom + number * dzLength) / 2;  
   R2 = vDist^2 + hDist^2;    
   Bz = miu0 * current * vDist /(2 * pi * R2);
   circularBireD = beta * Bz;
  
   detakB1 = const1 * gama * dzLength * (number - 1) / 2;
   detakB2 = const1 * gama * dzLength * (dzNumber - number) / 2;
   phim = const1 * circularBireD * dzLength / 2;
   Br = cos(detakB1 - detakB2) * phim * (-1);
   Bi = sin(detakB1 - detakB2) * phim * (-1);
   
   %Br = cos(detakB2 - detakB1) * phim;
   %Bi = sin(detakB2 - detakB1) * phim;

   BR =  (BR + Br);
   BI =  (BI + Bi);
    

end

 B = BR + 1i * BI;
detakA  = const1 * gama * glassLength / 2;
AR = cos(detakA);
AI = sin(detakA);
A = AR + 1i * AI;
JonesD(1,1) = A;
JonesD(1,2) = B;
JonesD(2,1) = -conj(B);
JonesD(2,2) = conj(A);

%计算分布参数与级联模型的相对误差
%% ------------------------- function 15 ----------------------- %%
% -------------------- to calculate parameters of dz ---------------------
function [PhiErr1,AlphaErr1,SigmaErr1] = GetErrorsD(phiD,alphaD,...
        sigmaD,phiM,alphaM,sigmaM)

PhiErr1 = (phiD - phiM) * 100 / phiM;   
AlphaErr1 = (alphaD - alphaM) * 100 / alphaM;
SigmaErr1 = (sigmaD - sigmaM) * 100 / sigmaM;
if abs(SigmaErr1) > 50
    SigmaErr1 = 0;
end

%% ------------------------- function 16 ----------------------- %%
% --------------- curve drawing function for this program ----------------
function DrawCurves1(pos,Curve1,Curve2,Curve3,xLabel,yLabel,Legend1,Legend2,Legend3,xFrom,xTo,Key)

hold on;
%grid on;
box on;

yMax = max(Curve1);
yMin = min(Curve1);
if yMax < max(Curve2)
    yMax = max(Curve2);
    if yMax < max(Curve3)
        yMax = max(Curve3);  
    end
end
if yMin > min(Curve2)
    yMin = min(Curve2);
   if yMin > min(Curve3)
    yMin = min(Curve3);
   end
end
if yMin < 0
   yMin = yMin * 1.001;
else
   yMin = yMin * 0.999;
end
if yMax > 0
    yMax = yMax * 1.001;
else
    yMax = yMax * 0.999;
end
axis([xFrom xTo yMin yMax]);
if Key == 1
    style1 = 'bo-';
    style2 = 'rs-';
      style3 = 'k*';
elseif Key == 2
    style1 = 'b-';
    style2 = 'ro';
      style3 = 'k*';
else
    style1 = 'bs-';
    style2 = 'r-';
      style3 = 'k*';
end

Edge = 'MarkerEdgeColor';
Face = 'MarkerFaceColor';
Size = 'MarkerSize';
plot(pos,Curve1,style1,Edge,'b',Face,'w',Size,4);
plot(pos,Curve2,style2,Edge,'r',Face,'w',Size,5);
plot(pos,Curve3,style3,Edge,'k',Face,'w',Size,5);

xlabel(xLabel);
ylabel(yLabel);
handle = legend(Legend1,Legend2,Legend3,'Location','NorthOutside');
set(handle,'Box','off');
hold off;

%% --------------------------- the end ------------------------- %%
