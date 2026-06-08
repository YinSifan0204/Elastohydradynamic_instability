%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Elastohydrodynamics of rotating plates
%   Numerical simulations --traveling modes solution!
%   Eigen value problem solver
%
%     Sifan Yin 
%    10/27/2025
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc;clear all; close all; set(0,'defaultfigurecolor','w');
global nu_p alpha h A1 B1 C1 A2 

% parentDirectory = fileparts(pwd);
% mpath = [parentDirectory,'/FCT_tools'];
addpath(genpath('/Users/syin/Documents/1. PKS work/1.Rotating disk/chebfun'))




format short
% parameters:
alpha = 0.3;
%alpha = 0.7;
R = 1;
L = R-alpha;
nu_p = 0.5;

% Coefficients
A1 = (3+nu_p)/8;
B1 = alpha^2*(1-nu_p)*(3+nu_p-alpha^2*(1+nu_p))/(8*(1+nu_p+alpha^2*(1-nu_p)));
C1 = (1+nu_p)*(3+nu_p+alpha^4*(1-nu_p))/(8*(1+nu_p+alpha^2*(1-nu_p)));
A2 = (1+3*nu_p)/8;
%B2 = -B1;
%C2 = C1;






% So = 60;
% Fl = 219;
%S = S/Re;


So = 500;
Fl = 10;
%% 
%% 
% Chebfun matrix definition
n = 3;
%% 
%% 
%% 
%% 
%% 

A = chebop(alpha,1);
%A.op = @(r,w) 1/S*(r^4*diff(w,4)+2*r^3*diff(w,3)-(2*n^2+1)*r^2*diff(w,2)+...
%    (2*n^2+1)*r*diff(w) + n^2*(n^2-4)*w) - 1i*(4*n*r^4/5*diff(w)+2*n*r^3/5*w);
A.op = @(r,w) -( r^4*diff(w,4) + 2*r^3*diff(w,3)-(2*n^2+1)*r^2*diff(w,2)+...
    (2*n^2+1)*r*diff(w) + n^2*(n^2-4)*w ) +...
   So*((-A1*r^6 + B1*r^2 + C1*r^4)*diff(w,2)+(-3*A1*r^5-B1*r+C1*r^3)*diff(w)-n^2*(-A2*r^4-B1+C1*r^2)*w)-...
   1i*n*So/Fl*( 6/5*r^4*diff(w) + 3/5*r^3*w);
A.lbc = [0;0];
A.rbc = @(w) [diff(w,2)+nu_p*(diff(w)-n^2*w);
              diff(w,3)+diff(w,2)+(n^2*(nu_p-2)-1)*diff(w)+n^2*(3-nu_p)*w];

%% updated 6/21/2025
B = chebop(alpha,1); 
%B.op = @(r,w) -n^2*So*r^4*w;

% Method 1: 
B.op = @(r,w) -n^2*So*r^4*w;%Lag = sqrt(llam_min_real)

% Method 2: 
%B.op = @(r,w) -So*r^4*w;%Lag = sqrt(llam_min_real)/n

% Method 3: 
%B.op = @(r,w) -n^2*r^4*w;%Lag = sqrt(llam_min_real/So)

% Method 4:
%B.op = @(r,w) -r^4*w;%Lag = sqrt(llam_min_real/So)/n



% Eigenvalue problem:
%[V,D] = eigs(A,B,30,20);% the para sigma is chosen to be close to the eigenvalues

[V,D] = eigs(A,B,10,0.1);


llam = diag(D);
[llam_real_sort,ii] = sort(real(llam),'descend');
V_real_sort = V(:,ii);
llam_real_positive = llam_real_sort(llam_real_sort>0);
%Fl_complex = So./llam;
%Fl_complex = 1./llam
% [Fl_real_sort,ii] = sort(real(Fl_complex),'descend')
% V_real_sort = V(:,ii);
% Fl_real_positive = Fl_real_sort(Fl_real_sort>0)



%index_real = 1;
index_real = length(llam_real_positive);
llam_min_real = llam_real_sort(index_real);
Lag = sqrt(llam_min_real)
% Method 2: Lag = sqrt(llam_min_real)/n
% Method 3: Lag = sqrt(llam_min_real/So)
% Mthod 4: Lag = sqrt(llam_min_real/So)/n

%Lag_negative = -Lag

MS = 'markersize';
figure(1)
plot(llam,'.r',MS,14);grid on
%axis([-20000 20000 -20000 20000]);axis square
%title (sprintf('Eigenvalue Re=%.4f (S=%d,m=%d)',llam_min_real, S,n))
xlabel('real(\omega)')
ylabel('imag(\omega)')
set(gca,'Fontsize',18,'Fontname','Times New Roman')
set(0,'defaultlineLinewidth',1.5);
set(0,'defaultaxesLinewidth',1.5);
set(0,'defaultaxesfontsize',22);
print(['Eigenvalue0526_traveling_alpha',num2str(alpha),'So',num2str(So),'_m',num2str(n),'.tif'],'-dtiff');


figure(2)
%index = index_imag
imag_V = imag(V_real_sort(:,index_real));
real_V = real(V_real_sort(:,index_real));
plot(imag_V,'r-');hold on
plot(real_V,'b-')
xlim([0,R])
xticks([0,0.1,0.2,0.4,0.6,0.8,1])
legend('g(r)','f(r)');
xlabel('r')
ylabel('$\phi(r)$','Interpreter', 'latex')
%title(sprintf('Radial function (S=%d, m=%d, Re = %.4f)',S,n,llam_min_real));
set(gca,'Fontsize',18,'Fontname','Times New Roman')
set(0,'defaultlineLinewidth',1.5);
set(0,'defaultaxesLinewidth',1.5);
set(0,'defaultaxesfontsize',22);
print(['Eigenvalue0526_traveling_alpha',num2str(alpha),'_Fl_So',num2str(So),'_m',num2str(n),'.tif'],'-dtiff');




%%


m_cri = n;
V_real = real_V{1};
V_imag = imag_V{1};
% For only one solution of real_V and imag_V
%V_real = real_V;
%V_imag = imag_V;
% chebfun back to real space
N = 128;
f = V_real;
g = -V_imag;
m = m_cri;
f_coef = chebcoeffs(f,N+1);
f_real = ichfft(f_coef);


g_coef = chebcoeffs(g,N+1);
g_real = ichfft(g_coef);

% radial discretization 
xi = chpts(N,2);
r = L/2*xi+(R+alpha)/2;
theta = -pi:2*pi/1000:pi;
N_th = length(theta);

[Theta,rr] = ndgrid(theta,r);
f_row = f_real.';
F = kron(ones(N_th,1),f_row);
g_row = g_real.';
G = kron(ones(N_th,1),g_row);

w_rth0 = cos(m*Theta).*F+sin(m*Theta).*G;
XX = rr.*cos(Theta);
YY = rr.*sin(Theta);




%% Movie -- rotating holder and buckled disk
figure(4)
set(gcf, 'position',[50 500 1400 1000]);
filename_movie = 'Rotating0526_buckled_disk.gif';
%filename_snapshot = 'Rotating0526_buckled_disk';



N_time_step = 4;
%dt = 0.01;
dt = 0.2
Omega = 2*pi;
%omega = (Lag-floor(Lag))*Omega;
omega = (1-Lag)*Omega;
%mov(N_time_step) = struct('cdata',[],'colormap',[]);



    theta_disk = linspace(0, 2*pi, 100);
    x_disk = alpha * cos(theta_disk);
    y_disk = alpha * sin(theta_disk);
    z_disk = zeros(size(x_disk));
    r_line = linspace(0, alpha, 50);
    
     phi0 = 0;
    
    for step = 1:N_time_step
        
        time = step*dt;
        
        
        phi = phi0 - Omega * time;
        %Theta_n = Theta+omega*time;
         Theta_n = Theta+omega*time;
    % Step 1--plot holder
         clf; hold on;
         h_disk = fill3(x_disk, y_disk, z_disk, [0.8, 0.8, 1], 'FaceAlpha', 0.7);
        
         h_line = plot3(r_line * cos(phi), r_line * sin(phi), zeros(size(r_line)), ...
                  'r-', 'LineWidth', 3);
         h_center = plot3(0, 0, 0, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
    
    
   % Step 2: plot buckled disk 
       w_rth_n = cos(m*Theta_n).*F+sin(m*Theta_n).*G;
       s_disk = surf(XX,YY,w_rth_n/10,'edgecolor','none');
       axis equal;
       grid off;axis off;hold off;
    
   
    view(30,30)
    
   % im = frame2im(getframe(gcf));  % Get current figure
   % [A, map] = rgb2ind(im,256);

   % if (step==1)
   %      imwrite(A,map,filename_movie,'DelayTime',0.1,'LoopCount',1)
   % else
   %      imwrite(A,map,filename_movie,'WriteMode','append','DelayTime',0.1)
   % end

print([filename_snapshot,'_Fl_So',num2str(So),'_m',num2str(n),'_step',num2str(step),'.tif'],'-dtiff');


      
        
    end

























%surf(XX,YY,w_rth/10,'edgecolor','none');
%axis equal
%axis off; 
%view(30,30)
%title(['Normal displacement']);
%col = colorbar;col.Label.String = 'W(r,\theta)';
%print(['3Dplot1026_SoFl_alpha',num2str(alpha),'_Fl_So',num2str(So),'_m',num2str(n),'.tif'],'-dtiff');
