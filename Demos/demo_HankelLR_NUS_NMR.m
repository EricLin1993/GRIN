% =========================================================================
% GRIN-Toolbox demo: Hankel low-rank NUS NMR reconstruction
% Script (non-GUI) version of the "Hankel Low-Rank NMR NUS Reconstruction" GUI module.
%
% How to run: open this file in MATLAB and click Run (or press F5).
% The required GRIN folders are added to the MATLAB path automatically,
% and the example dataset (Data/HLRNUSTest.mat) is loaded.
%
% To use your own data: save it as a struct variable named GRIN_In with the
% field names described below, change the "load" line, and adjust the values
% in the "Parameter setting" section.
% =========================================================================

%  last revision: Enping Lin 20220314
% Hankel Low-Rank NUS NMR Reconstruction
clear all,clear classes
close all
thisFile = mfilename('fullpath');   % locate the GRIN repository root (parent of Demos/)
if isempty(thisFile), repoRoot = fileparts(pwd); else, repoRoot = fileparts(fileparts(thisFile)); end
addpath(genpath(repoRoot));
%%  ----------------------- INPUT DATA  --------------------------------
% input y as the 1D NUS data, cs as chemical shift value, mask as a sampling mask vector (0 for unsampled, 1 for sampled) 
% load('demo_for_hlrnus.mat')

load HLRNUSTest.mat % load struct variable GRIN_In with fieldname 'y' and 'mask'
% 'y': Type:vector or matrix, content:  NUS NMR data with rows direct
% dimension and collumns indirect dimension
% 'mask': Type:matrix, content: sampling matrix  entry 0 for unsampling, 1 for sampling
 y = GRIN_In.y; 
 mask = GRIN_In.mask;
 np = size(y,2);
 if isfield(GRIN_In,'cs') 
     cs = GRIN_In.cs;
     xlname = 'Chemical Shift (ppm)';  %  
else
     cs = linspace(-0.5,0.5,size(mask,1)) ;  %  
     xlname = '\omega (2\pi)';   %  
end    


%% ======================= Parameter setting ===========================
lambda = 0.001; % default
maxit = 2000; % default  
% tol = 1e-5;  % default,  % revised 20220516
%% =============== Reconstruction =========================

K = Mask(mask);
N = length(mask);
hr = round(N/2); hc = N+1-hr;

GR_InPara.K = K;
% GR_InPara.y = y/NorFac;
GR_InPara.lambda = [lambda];
GR_InPara.A = {HMOperator(hr,hc )};
GR_InPara.mu = 1;
GR_InPara.maxit = maxit;
% GR_InPara.tol = tol;  % revised 20220516
GR_InPara.RegTerm = {'Nuclear'};
GR_InPara.Lxp = HMInv(mask,GR_InPara.mu,hr,hc);

x = zeros(length(mask),size(y,2));
fprintf('This data consist of %d signals in direct dimension \n',np)

tic
for it = 1:np
    NorFac = max(abs(y(:,it)));
    GR_InPara.y = y(:,it)/NorFac;
    [ GR_Out ] = GRIN_Sovler2( GR_InPara);
    x(:,it) = GR_Out.x*NorFac;
    fprintf('Completing reconstruction  %d out of %d signal(s) \n',it,np)
end
toc

% xdif = GR_Out.xdif;
% objval = GR_Out.objval;
%% ======================== display ======================================
% figure,plot(objval,'linewidth',2),%title('Objective Value')
% set(gca,'fontname','times new roman','fontsize',12,'fontweight','bold')
% figure,plot(xdif),title('xdiff','linewidth',1)
if np == 1
    SpecRec = abs(fftshift(fft(x)));
    SpecZeroFill = abs(fftshift(fft(K'*y)));  %

    figure,
    plot(cs,SpecZeroFill /max(SpecZeroFill ),'linewidth',1);title('NUS ZeroFill Spectrum')
    xlabel(xlname), ylabel('normalized (a.u.)')
    set(gca,'linewidth',1,'fontweight','bold')
    figure,
    plot(cs,SpecRec/max(SpecRec),'linewidth',1);title('Reconstructed Spectrum')
    xlabel(xlname), ylabel('normalized (a.u.)')
    set(gca,'linewidth',1,'fontweight','bold')
    if strcmp(xlname,'Chemical Shift (ppm)')
      set(gca,'xdir','reverse');
    end  

else
    SpecRec = abs(fftshift(fft(x,[],1),1));
    SpecZeroFill = zeros(length(mask),size(y,2));
    for it =1:np
        SpecZeroFill(:,it) = abs(fftshift(fft(K'*y(:,it))));  %
    end
    figure,
    contour(SpecZeroFill /max(SpecZeroFill(:)),'linewidth',1);title('NUS ZeroFill Spectrum')
    xlabel('Direct Dimension'), ylabel('Indirect Dimension')
    set(gca,'linewidth',1,'fontweight','bold')
    figure,
    contour(SpecRec/max(SpecRec(:)),200,'linewidth',1);title('Reconstructed Spectrum')
    xlabel('Direct Dimension'), ylabel('Indirect Dimension')
    set(gca,'linewidth',1,'fontweight','bold')
end
%% ======================= Save ===============================
GRIN_Out = struct; % create the struct variable to be saved
GRIN_Out.fid_rec = x;   %  
GRIN_Out.spec_rec = SpecRec;
GRIN_Out.cs = cs;% chemical shift
GRIN_Out.datetime =  datetime('now');
GRIN_Out.application = 'Hankel Low-Rank NUS NMR  Reconstruction';

