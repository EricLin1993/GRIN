% =========================================================================
% GRIN-Toolbox demo: 2D DOSY processing (joint low-rank and sparse regularization)
% Script (non-GUI) version of the "2D DOSY Processing" GUI module.
%
% How to run: open this file in MATLAB and click Run (or press F5).
% The required GRIN folders are added to the MATLAB path automatically,
% and the example dataset (Data/DOSYDataTest.mat) is loaded.
%
% To use your own data: save it as a struct variable named GRIN_In with the
% field names described below, change the "load" line, and adjust the values
% in the "Parameter setting" section.
% =========================================================================


% last revision: Enping Lin 20220312
%  2D DOSY  Reconstruction
clc,clear all,close all
thisFile = mfilename('fullpath');   % locate the GRIN repository root (parent of Demos/)
if isempty(thisFile), repoRoot = fileparts(pwd); else, repoRoot = fileparts(fileparts(thisFile)); end
addpath(genpath(repoRoot));
%%   ====================== input data ==================================

load('DOSYDataTest.mat'); % load struct variable GRIN_In with fieldname 'b', 'DOSYData', and 'cs'
%  'DOSYData' :  Type: matrix. content :2D DOSY spectra data whose rows are
%   spectra and columns are gradient decay data.  necesssary
%   'b': Type: vector. content: b factor. necesssary
%   'cs': Type: vector. content: chemical shift. not necesssary
b = GRIN_In.b;  
DOSYData = GRIN_In.DOSYData; 
if isfield(GRIN_In,'cs') 
     cs = GRIN_In.cs;
     xlname = 'Chemical Shift (ppm)';  %  
else
     cs = linspace(-0.5,0.5,size(DOSYData,2)) ;  %  
     xlname = '\omega (2\pi)';   %  
end    

%% ================ parameter setting ============================
DataModel = 1; % default, 1 for real, 0 for abs
switch DataModel   %  
    case 0
      dt = abs(DOSYData);
    case 1
      dt = real(DOSYData);
end

SM = 0; % defualt
ns = 1;% defualt
ne = 20;% defualt
nn = 191;% defualt
% DecayRange=(1:0.1:20); % defualt
% Kernel Decay Range manual setting
% from ns to ne Num: nn; Spaced Modle SM : 0 for linear, 1 for logarithm ,otherwise for Auto  
  switch SM
      case 0
        DecayRange=linspace(ns,ne,nn);
      case 1
        DecayRange=logspace(ns,ne,nn);  
      otherwise
      
  end       
 K = exp(-b.'*DecayRange*1e-10); 
 cdt = dt;

%  cdt = cdt/max(cdt(:));
% set the range of chemical shift and diffusion coefficient for view
 cs1 = min(cs); cs2 = max(cs); % default  revised 20220508
% cs1 = 0.5; cs2 = 5.5;  % manual setting 
 dc1 = min(DecayRange); dc2 = max(DecayRange); % default   revised 20220508
% dc1 = 2; dc2 = 13;  % manual setting
 Spec1st = cdt(1,:);   % revised 20220508
 Spec1st = Spec1st./max(abs(Spec1st(:)));
 figure,
 plot(cs, Spec1st);set(gca,'Xdir','reverse');title('Fist Spectrum');hold on,  % revised 20220508
 xlim([cs1,cs2]);
% ----------------------------------------------
TM = 0;
switch TM        % TM : 0 for auto,  otherwise manual setting  
    case 0
       thr = 0.001;   % Auto Threshold Value 
       
end

hf = Spec1st > thr;     
rdt = cdt(:,hf);
maxit = 1500; % default   
contourlevel = 40; % default, 
% tol = 1e-5;  % default,  % revised 20220516
 %% ------------------------------  Reconstruction  --------------------------------

mu = 1;
for k = 1:size(K,2)
    norfa(k) = norm(K(:,k),2);
    K(:,k) =  K(:,k)/ norfa(k);
end    
lambdalr =0.7;
lambdasp =33;   
Y = rdt./max(rdt(:))*2;
norm_y = sqrt(mean(Y(:).^2));
Y = Y./norm_y;
K = K./norm_y;       
Kinv = (K'*K +  3*eye(size(K,2)))^-1;
x0 = Kinv*K'*Y;

 % ---------------------GRIM-----------------------------   
A{1} = 1; A{2} = 1; A{3} = 1;
GR_InPara.x0 = x0;
GR_InPara.K = K;
GR_InPara.y = Y;
GR_InPara.lambda = [lambdalr,lambdasp];
GR_InPara.A = {	1,1,1};
GR_InPara.mu = 1;
% GR_InPara.tol = tol;
GR_InPara.maxit = maxit;
GR_InPara.RegTerm = {'NuclearAW','L1','Nonneg'};    
[ GR_Out ] = GRIN_Sovler2( GR_InPara);
Conv = GR_Out.xdif;
X_SPLRA = GR_Out.x;  
% maxres  =  GR_Out.maxres      
for k = 1:size(K,2)
    X_SPLRA(k,:) =X_SPLRA(k,:)/ norfa(k);
end 
DOSY_X = zeros(size(K,2),size(cdt,2));
DOSY_X(:,hf) = X_SPLRA;
 
DOSY_X =  DOSY_X/max( DOSY_X(:));
CS_Proj = sum(DOSY_X,1);

%% ===================== display ======================================
      figure,
      ax1 = axes('position',[0.05 0.75 0.9 0.3]);
      plot(ax1,cs,CS_Proj);set(gca,'Xdir','reverse');axis off;
      xlim([cs1,cs2]);
      ax2 = axes('position',[0.05 0.23 0.9 0.5]);
      contour(ax2,cs,DecayRange,DOSY_X,contourlevel);xlabel(xlname);ylabel('Diffusion Coefficient/10^-^1^0m^2s^-^1');
      set(ax2,'Ydir','reverse','Xdir','reverse'); 
      xlim([cs1,cs2]);ylim([dc1,dc2]);

%% ======================= Save ===============================
GRIN_Out = struct; % create the struct variable to be saved
GRIN_Out.DOSY_X = DOSY_X;
GRIN_Out.CS_Proj = CS_Proj;
GRIN_Out.thr = thr;
GRIN_Out.cs = cs;
GRIN_Out.DecayRange = DecayRange;
GRIN_Out.datetime =  datetime('now');
GRIN_Out.application = '2D DOSY Reconstruction';