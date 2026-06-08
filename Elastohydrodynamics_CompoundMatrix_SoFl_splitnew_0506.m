%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Elastohydrodynamics of rotating disks
%   Eigenvalue problem
%   Shooting methos
%   with Compound matrix method
%  spliting complex and real part

%    Sifan Yin 
%   5/4/2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clc; clear all; close('all');set(0,'defaultfigurecolor','w')

global nu_p alpha A1 B1 C1 A2 
%% Parameters

nu_p = 0.5;
alpha = 0.1;



% Coefficients
A1 = (3+nu_p)/8;
B1 = alpha^2*(1-nu_p)*(3+nu_p-alpha^2*(1+nu_p))/(8*(1+nu_p+alpha^2*(1-nu_p)));
C1 = (1+nu_p)*(3+nu_p+alpha^4*(1-nu_p))/(8*(1+nu_p+alpha^2*(1-nu_p)));
A2 = (1+3*nu_p)/8;

%[A1, A2, B1, C1]

So  = 200;
%Lambda = So/Fl
%m_range = 1:0.5:3;
m_range = 3:3;



Fl_max = 5;
Fl_min = 1;
N_scan = 500;



%% ========== 主循环: 对数坐标扫描, 找最大 Fl_c ==========
% 使用对数坐标扫描 (Fl 跨越多个数量级)
Fl_vec   = logspace(log10(Fl_min), log10(Fl_max), N_scan);
Fl_crit  = nan(size(m_range));
Dr_root  = nan(size(m_range));
Di_root  = nan(size(m_range));

fprintf('固定参数: So=%.2f, alpha=%.3f, nu_p=%.3f\n', So, alpha, nu_p);
fprintf('扫描方向: Fl 从 %.1e 到 %.2f (稳定->失稳)\n\n', Fl_max, Fl_min);

fprintf('%-6s %-16s %-14s %-14s\n','m','Fl_c (最大值)','Re[det]@root','Im[det]@root');
fprintf('%s\n',repmat('-',1,54));


for m_index = 1:length(m_range)
      m_i = m_range(m_index);
      Cm = compute_Cm(m_index);
      
      for k = 1:N_scan
          Fl = Fl_vec(k);
          [D_re(k), D_im(k)] = compute_det(m_i,So,Fl,Cm);
      end
    
      figure(m_index)
      plot(Fl_vec, D_re,'b-');hold on
      plot(Fl_vec,D_im,'r-')
   % find the sign change
    sc = find(diff(sign(D_re)) ~= 0);
    if isempty(sc)
        % 检查: 全正(稳定)还是全负(已失稳)?
        if all(D_re > 0)
            fprintf('%-6d %-16s (全正,稳定,Fl_c<%.2f)\n', m_i, 'Fl_c不在范围', Fl_min);
        else
            fprintf('%-6d %-16s (全负,已失稳,Fl_c>%.1e)\n', m_i, 'Fl_c不在范围', Fl_max);
        end
        continue;
    end


    % 最大的 Fl 处的符号变化 (最后一个, 对应从稳定到失稳的临界)
    % 从 Fl_max 向 Fl_min 扫描, 第一个符号变化就是最大的 Fl_c
    % 注: Fl_vec 是从小到大排列的, 最大 Fl_c 对应最后一个符号变化
    sc_max = sc(end);   % 取最后一个符号变化 = 最大 Fl_c
    Fl_lo = Fl_vec(sc_max);
    Fl_hi = Fl_vec(sc_max+1);

    % 二分法
    for iter = 1:80
        Fl_m = sqrt(Fl_lo*Fl_hi);   % 对数中点
        [Dm,~] = compute_det(m_i,So,Fl_m,Cm);
        [Dl,~] = compute_det(m_i,So,Fl_lo,Cm);
        if sign(Dm)==sign(Dl); Fl_lo=Fl_m; else; Fl_hi=Fl_m; end
        if Fl_hi/Fl_lo-1 < 1e-10; break; end
    end
    Fl_crit(m_index) = sqrt(Fl_lo*Fl_hi);

    [Dr_root(m_index),Di_root(m_index)] = compute_det(m_i,So,Fl_crit(m_index),Cm);
    fprintf('%-6d %-16.6f %-14.3e %-14.3e\n', ...
            m_i, Fl_crit(m_index), Dr_root(m_index), Di_root(m_index));
end

%% ========== 全局临界值 ==========
[Fl_c_global, idx_c] = max(Fl_crit);   % 最大 Fl_c
m_c = m_range(idx_c);
fprintf('\n========================================\n');
fprintf('  临界模态:   m_c  = %d\n',    m_c);
fprintf('  临界流体数: Fl_c = %.4f  (最大值)\n', Fl_c_global);
fprintf('  固定参数:   So   = %.4f\n',  So);
fprintf('  Im[det]@root = %.3e (验证解析性)\n', Di_root(idx_c));
fprintf('  稳定条件: Fl > %.4f\n',      Fl_c_global);
fprintf('  失稳条件: Fl < %.4f\n',      Fl_c_global);
fprintf('========================================\n');



%% ========== 图2: Fl_c vs 模态数 ==========
figure('color',[1 1 1]); % White backgraoud
set(gcf, 'position',[150 150 800 600]);
valid = ~isnan(Fl_crit);
plot(m_range(valid), Fl_crit(valid),'r.','MarkerSize',20);

xlim([0,7.5])
xticks([0,1,2,3,4,5,6,7])
xlabel('m');

ylim([min(Fl_crit)-0.1,max(Fl_crit)+0.1])
%yticks([min(Fl_crit),1.5,1.7])
ylabel('Critical Fl');

set(gca,'Fontsize',18,'Fontname','Times New Roman')

% 绘制坐标轴框图
set(0,'defaultlineLinewidth',1.5);
set(0,'defaultaxesLinewidth',1.5);
set(0,'defaultaxesfontsize',22);
file_name = ['Critical Flc', num2str(Fl_c_global),'_mc',num2str(m_c),'_So',num2str(So), '_alpha', num2str(alpha),'.tif']
%print(file_name,'-dtiff');




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%                    Subfunctions              %%%%%%%%%%%

function Ac = compound_A(r, m, So, Fl)
global A1 B1 C1 A2
Lambda = So/Fl;
    c3 =  -2/r;
    c2 =  (2*m^2+1)/r^2  + So*(-A1*r^2 + B1/r^2 + C1);
    c1 = -(2*m^2+1)/r^3  + So*(-3*A1*r - B1/r^3 + C1/r) ...
         - 1i*(6*m/5)*Lambda;
    c0 =  (4*m^2-m^4)/r^4 - So*(-A2 - B1/r^4 + C1/r^2)*m^2 ...
         - 1i*(3*m/(5*r))*Lambda;
    Ac = [ 0,    1,   0,   0,   0,  0;
           0,    0,   1,   1,   0,  0;
           c1,  c2,  c3,  0,   1,  0;
           0,    0,   0,   0,   1,  0;
          -c0,   0,   0,  c2,  c3,  1;
           0,  -c0,   0, -c1,   0, c3];
end




function dz = real_compound_ode(r, z, m, So, Fl)
global A1 B1 C1 A2
Lambda = So/Fl;
    Ac = compound_A(r, m, So, Fl);
    NR = real(Ac);
    NI = imag(Ac);
    pR = z(1:6);
    pI = z(7:12);
    dz = [NR*pR - NI*pI;
          NI*pR + NR*pI];
end

function [D_re, D_im] = compute_det(m,So, Fl,Cm)
global alpha A1 B1 C1 A2
% Initial condition (Eq.1.31): psi(alpha) = [0,0,0,0,0,1]^T
% Z = [psi_Real; psi_Imag]
Lambda = So/Fl;
z0   = [0;0;0;0;0;1; 0;0;0;0;0;0];
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[T,Z] = ode45(@(r,z) real_compound_ode(r,z,m,So, Fl),[alpha,1],z0,opts);
pR = Z(end,1:6).';
pI = Z(end,7:12).';
% det = Cm*psi_complex
D_re = dot(Cm, pR);
D_im = dot(Cm, pI);  

end

function Cm = compute_Cm(m)
global nu_p

b1 = nu_p;
b0 = -nu_p*m^2;
a2 = 1;
a1 = -1-m^2*(2-nu_p);
a0 = m^2*(3-nu_p);

Cm  = [b0*a1-b1*a0,b0*a2-a0, b0, b1*a2-a1,b1,1];

end