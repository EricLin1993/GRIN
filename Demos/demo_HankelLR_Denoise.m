% =========================================================================
% GRIN-Toolbox demo: Hankel low-rank NMR spectrum denoising
% Script (non-GUI) version of the "Hankel Low-Rank NMR Spectra Denoise" GUI module.
%
% How to run: open this file in MATLAB and click Run (or press F5).
% The required GRIN folders are added to the MATLAB path automatically,
% and the example dataset (Data/HLRDenoiseTest.mat) is loaded.
%
% To use your own data: save it as a struct variable named GRIN_In with the
% field names described below, change the "load" line, and adjust the values
% in the "Parameter setting" section.
% =========================================================================

%  last revision: Enping Lin 20220313
% Hankel Low-Rank NMR Spectra Denoise
clear all,clear classes
close all
thisFile = mfilename('fullpath');   % locate the GRIN repository root (parent of Demos/)
if isempty(thisFile), repoRoot = fileparts(pwd); else, repoRoot = fileparts(fileparts(thisFile)); end
addpath(genpath(repoRoot));
%%  ----------------------- INPUT DATA  --------------------------------
% input y as the 1D noisy data, cs as chemical shift value
% load('FID1Dnoisy.mat')

load HLRDenoiseTest.mat; % load struct variable GRIN_In with fieldname 'y' and 'cs'
y = GRIN_In.y;
N = length(y);
 if isfield(GRIN_In,'cs')
    xlname = 'Chemical Shift (ppm)';
    cs = GRIN_In.cs;
 else
    cs = linspace(-0.5,0.5,N);
    xlname = '\omega (2\pi)';
end
%% ======================= Parameter setting ===========================
lambda = 0.01; % default
maxit = 1000; % default   
% tol = 1e-5;  % default,  % revised 20220516
%% =============== Reconstruction =========================
mask = ones(size(y));% full sampling

K = eye(length(y)); % identity matrix
N = length(y);
hr = round(N/2); hc = N+1-hr;

NorFac = max(abs(y(:)));
GR_InPara.K = K;
GR_InPara.y = y/NorFac;
GR_InPara.lambda = [lambda];
GR_InPara.A = {HMOperator(hr,hc )};
GR_InPara.mu = 1;
% GR_InPara.tol = tol;
GR_InPara.maxit = maxit;
GR_InPara.RegTerm = {'Nuclear'};
GR_InPara.Lxp = HMInv(mask,GR_InPara.mu,hr,hc);

[ GR_Out ] = GRIN_Sovler2( GR_InPara);
% maxres  =  GR_Out.maxres  
x = GR_Out.x*NorFac;
xdif = GR_Out.xdif;
objval = GR_Out.objval;
%% ======================== display ======================================
% figure,plot(objval,'linewidth',2),%title('Objective Value')
% set(gca,'fontname','times new roman','fontsize',12,'fontweight','bold')
SpecRec = abs(fftshift(fft(x)));
SpecNoisy = abs(fftshift(fft(y)));
figure,
plot(cs,SpecRec/max(SpecRec),'linewidth',1);title('Reconstructed Spectrum')
xlabel(xlname), ylabel('normalized (a.u.)')
figure,
plot(cs,SpecNoisy /max(SpecNoisy ),'linewidth',1);title('Noisy Spectrum')
xlabel(xlname), ylabel('normalized (a.u.)')
% figure,plot(xdif),title('xdiff','linewidth',1)
%% ======================= Save ===============================
GRIN_Out = struct; % create the struct variable to be saved
GRIN_Out.fid_denoise = x;   %  
GRIN_Out.spec_denoise = SpecRec;
GRIN_Out.cs = cs;% chemical shift
GRIN_Out.datetime =  datetime('now');
GRIN_Out.application = 'Hankel Low-Rank NMR Spectra Denoise';

