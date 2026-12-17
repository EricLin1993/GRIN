% =========================================================================
% GRIN-Toolbox demo: Compressed sensing NUS NMR reconstruction
% Script (non-GUI) version of the "Compressed Sensing NUS NMR Reconstruction" GUI module.
%
% How to run: open this file in MATLAB and click Run (or press F5).
% The required GRIN folders are added to the MATLAB path automatically,
% and the example dataset (Data/CSNUSTest1.mat) is loaded.
%
% To use your own data: save it as a struct variable named GRIN_In with the
% field names described below, change the "load" line, and adjust the values
% in the "Parameter setting" section.
% =========================================================================

%  last revision: Enping Lin 20220505
% Compressed Sensing NUS NMR  Reconstruction
%% Input data
clc;clear;close all;
thisFile = mfilename('fullpath');   % locate the GRIN repository root (parent of Demos/)
if isempty(thisFile), repoRoot = fileparts(pwd); else, repoRoot = fileparts(fileparts(thisFile)); end
addpath(genpath(repoRoot));
 
load CSNUSTest1.mat % load struct variable GRIN_In with fieldname 'y' and 'mask'

% 'y': Type:vector, content: vectorized NUS data
% 'mask': Type:matrix, content: sampling matrix  entry 0 for unsampling, 1 for sampling
%  chemical shift vectors for both dimensions: cs1, cs2  (not neccesary)
 y = GRIN_In.y; 
 mask = GRIN_In.mask;
 np = size(y,2);
 
if isfield(GRIN_In,'cs1') 
     cs1 = GRIN_In.cs1;
     ylname = 'Chemical Shift (ppm)';
else
     cs1 = linspace(-0.5,0.5,size(mask,1)) ;  %  
     ylname = '\omega (2\pi)';
end    
if isfield(GRIN_In,'cs2') 
     cs2 = GRIN_In.cs2;
     xlname = 'Chemical Shift (ppm)';
else
     cs2 = linspace(-0.5,0.5,size(mask,2)) ;  % 
     xlname = '\omega (2\pi)';
end    

%%  ================ parameter setting ============================

lambda = 0.001; % default
maxit = 500; % default   revised 20220325

DM = 1; % default, 0 for real display, 1 for abs display
contourlevel = 100; % default,   
% tol = 1e-5;  % default,  % revised 20220516
%% ==================== GRIN ===============================

mu=1;
K = Mask_FFT(mask);

GR_InPara.K = K;
GR_InPara.lambda = lambda;
GR_InPara.A = {1};
GR_InPara.mu = mu;
GR_InPara.maxit = maxit;
% GR_InPara.tol = tol;  % revised 20220516
GR_InPara.RegTerm = {'L1'};
GR_InPara.Lxp = FSInv( mask,mu );

tt = size(mask);
sz = [tt,np];
fprintf('This data consist of %d signals in direct dimension \n',np)
Temp = [];
for it = 1:np
    NorFac = max(abs(y(:,it)));
    GR_InPara.y = y(:,it)/NorFac;
    [ GR_Out ] = GRIN_Sovler2( GR_InPara);
    Temp = [Temp ; GR_Out.x*NorFac];
    fprintf('Completing reconstruction  %d out of %d signal(s) \n',it,np)
end
    x = reshape(Temp,sz);


%% ========================= Display =============================

switch DM
    case 0
        x_disp = real(x);
    case 1
        x_disp = abs(x);
end

if isvector(x)
   figure, plot(cs1,x_disp),title('Reconstructed'),
   xlabel(xlname),ylabel('normalized (a.u.)')
    if strcmp(xlname,'Chemical Shift (ppm)')
      set(gca,'xdir','reverse');
  end  
else
  dn = length(size(x_disp));
  if length(size(x_disp))>2
     x_disp = sum(x_disp,[3:dn]);
  end    
  figure, contour(cs2,cs1,x_disp,contourlevel),title('Reconstructed')    %  revised 20220325
  xlabel(xlname),ylabel(ylname)
  if strcmp(xlname,'Chemical Shift (ppm)')
      set(gca,'xdir','reverse');
  end  
  if strcmp(ylname,'Chemical Shift (ppm)')
      set(gca,'ydir','reverse');
  end 
end
set(gca,'linewidth',1,'fontweight','bold','fontsize',15,'fontname','Calibri')
%% ======================= Save ===============================
GRIN_Out = struct; % create the struct variable to be saved
GRIN_Out.x = x;    
GRIN_Out.mask = mask;
GRIN_Out.datetime =  datetime('now');
GRIN_Out.application = ' Compressed Sensing NUS NMR Reconstruction';