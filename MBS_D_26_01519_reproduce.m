function MBS_D_26_01519_reproduce(task)
% MBS-D-26-01519, base MATLAB R2016a; no additional toolboxes.
% 'spectral': certified thresholds and CSV table.
% 'figures': manuscript figures and Turing--Hopf continuation.
% 'all': both tasks (default).
% Numerical conventions:
%   * A first instability requires positive spectral growth after a candidate.
%     A neutral tangency or neutral endpoint without positive growth is excluded.
%   * The 2/3 masks filter complete reaction transforms, including linear terms.
%   * The two-dimensional mask is coordinate-wise, not radial.
%   * Fig06 uses prescribed modal seeds and finite integration windows; see
%     make_fig14_bistable_branch_spatial_fates for amplitudes and times.
if nargin<1, task='all'; end
switch lower(task)
    case 'spectral'
        certify_first_instabilities;
    case 'figures'
        run_all_simulations_checked_R2016a_v7;
        run_turing_hopf_uT_xi_fast_R2016a_v2;
    case 'all'
        certify_first_instabilities;
        run_all_simulations_checked_R2016a_v7;
        run_turing_hopf_uT_xi_fast_R2016a_v2;
    otherwise
        error('Unknown task: %s',task);
end
end

function certify_first_instabilities
sets={params_PT(),params_PO(),params_PB()};
names={'P_stat','P_osc','P_bist'};
sets{3}.M=7;
fid=fopen('first_instability_certification.csv','w');
assert(fid>=0,'Cannot open output CSV file.');
fprintf(fid,'set,branch,v,w,s0,xi_c,n_c,type,omega,Nstar,noncritical_margin\n');
for i=1:numel(sets)
    P=sets{i};
    E=sliding_roots_fast_th(P,true);
    for j=1:size(E,1)
        v=E(j,1); w=E(j,2); J=jac_slide_th(P,v,w);
        if ~(trace(J)<0 && det(J)>0), continue; end
        if strcmp(names{i},'P_bist')
            if j==1, branch='low'; else, branch='high'; end
        else
            branch='selected';
        end
        R=first_instability_equilibrium(P,v,w);
        if strcmp(R.type,'oscillatory')
            omega=R.omega;
        else
            omega=NaN;
        end
        fprintf(fid,'%s,%s,%.12g,%.12g,%.12g,%.12g,%d,%s,%.12g,%d,%.12g\n', ...
            names{i},branch,v,w,R.s0,R.xi,R.n,R.type,omega,R.Nstar,R.margin);
        fprintf('%s %s: s0=% .10f, xi_c=%.10f, n=%d, %s, N_*=%d, margin=% .4e\n', ...
            names{i},branch,R.s0,R.xi,R.n,R.type,R.Nstar,R.margin);
    end
end
fclose(fid);
end

function R=first_instability_equilibrium(P,v,w)
C=slide_coeff_th(P); J=jac_slide_th(P,v,w);
ximax=1-C.controlLocal/C.bt1;
P1=C.bt1*v; Q1=C.t2*w;
K2=max([0,(J(1,1)+2*ximax*P1)/P.d2,(J(2,2)+2*ximax*Q1)/P.d3]);
Nstar=floor(P.L*sqrt(K2)/(2*pi)+1e-12);
Neval=max(30,Nstar);
[~,~,~,~,G0,~]=mode_spectrum_th(P,v,w,0,P.M,Neval);
R=struct('s0',max(G0),'xi',NaN,'n',NaN,'type','none','omega',NaN, ...
    'Nstar',Nstar,'margin',NaN);
assert(R.s0<0,'The selected equilibrium is not spatially stable at xi=0.');
cand=zeros(0,4);
for n=1:Nstar
    k=2*pi*n/P.L;
    delta=1-tophat_multiplier_th(k,P.M);
    B1=J(1,1)-P.d2*k^2;
    B2=J(2,2)-P.d3*k^2;
    Tloc=J(1,1)+J(2,2)-(P.d2+P.d3)*k^2;
    den=(P1+Q1)*delta;
    if den>0
        xh=-Tloc/den;
        if xh>0 && xh<=ximax
            [~,~,~,D,~,~]=mode_spectrum_th(P,v,w,xh,P.M,max(n,1));
            if D(end)>0
                cand(end+1,:)=[xh,n,1,sqrt(D(end))]; %#ok<AGROW>
            end
        end
    end
    An=P1*Q1*delta^2;
    Bn=delta*(P1*B2+Q1*B1);
    Cn=B1*B2-J(1,2)*J(2,1);
    if abs(An)>1e-14
        rr=roots([An Bn Cn]);
    elseif abs(Bn)>1e-14
        rr=-Cn/Bn;
    else
        rr=[];
    end
    for j=1:numel(rr)
        if abs(imag(rr(j)))>1e-9, continue; end
        xt=real(rr(j));
        if xt<=0 || xt>ximax, continue; end
        [~,~,T,D,~,~]=mode_spectrum_th(P,v,w,xt,P.M,max(n,1));
        if T(end)<0
            cand(end+1,:)=[xt,n,0,0]; %#ok<AGROW>
        end
    end
end
if isempty(cand), return; end
cand=sortrows(cand,[1 2 3]);
for j=1:size(cand,1)
    xc=cand(j,1); n=cand(j,2);
    h=1e-7*max(1,xc);
    xb=max(0,xc-h); xa=min(ximax,xc+h);
    [~,~,~,~,Gb,~]=mode_spectrum_th(P,v,w,xb,P.M,Neval);
    [~,~,~,~,Ga,~]=mode_spectrum_th(P,v,w,xa,P.M,Neval);
    % Do not count a neutral endpoint/tangency without positive growth.
    crossed=(max(Ga)>1e-9);
    if max(Gb)<1e-7 && crossed
        [~,~,~,~,Gc,~]=mode_spectrum_th(P,v,w,xc,P.M,Neval);
        Gc(n+1)=[];
        R.xi=xc; R.n=n; R.margin=max(Gc);
        if cand(j,3)>0.5
            R.type='oscillatory'; R.omega=cand(j,4);
        else
            R.type='stationary';
        end
        return;
    end
end
end

function run_all_simulations_checked_R2016a_v7

clc;
rng(1,'twister');
set(0,'DefaultAxesFontSize',11);

P0 = params_P0();
PB = params_PB();
PT = params_PT();
PO = params_PO();

fprintf('\n============================================================\n');
fprintf('SELF-CONSISTENCY AND THEORY CHECKS\n');
fprintf('============================================================\n');
self_check_model(P0,PB,PT,PO);
check_P0(P0);
check_PB(PB);
check_PT(PT);
check_PO(PO);
check_first_lyapunov(P0);

fprintf('\n============================================================\n');
fprintf('GENERATING BIOLOGY-ORIENTED FIGURES\n');
fprintf('============================================================\n');
GENERATE_ALL_FIGURES = true;
if GENERATE_ALL_FIGURES
    make_fig03_bistability(PB);
    make_fig05_matched_total_ablation(PT);
    make_fig06_M_scan_and_pattern(PT);
    make_fig07_hopf_mechanisms(P0,PO);
    make_fig11_full_vs_reduced(P0);
    make_fig12_convergence_and_hysteresis(P0);
    make_fig14_bistable_branch_spatial_fates(PB);
    make_fig15_2D_patterns(PT);
else
    make_fig15_2D_patterns(PT);
end

fprintf('\nAll figures have been saved in:\n  %s\n',fullfile(pwd,'figures'));
fprintf('Manuscript and appendix figures have been generated.\n');
end

function P = params_P0()
P.r=1; P.K=2; P.alpha=1; P.a=1; P.c1=0.8;
P.beta=0.8; P.b=1; P.c2=0.8; P.mu1=0.2; P.mu2=0.05;
P.th1l=0.1; P.th1nl=0.1; P.th2l=0.02; P.th2nl=0.03;
P.d1=0.1; P.d2=0.3; P.d3=0.3;
P.p=0.5; P.q=0.05; P.uT=1; P.M=5; P.L=100;
end

function P = params_PB()
P.r=1; P.K=4; P.alpha=1; P.a=1; P.c1=2.897786;
P.beta=0.8; P.b=0.333737; P.c2=0.8; P.mu1=0.2; P.mu2=0.05;
P.th1l=0.15; P.th1nl=0.10;
P.th2l=0.30; P.th2nl=0.201187;
P.d1=0.1; P.d2=0.05; P.d3=0.05;
P.p=0.9; P.q=0; P.uT=0.5; P.M=5; P.L=100;
end

function P = params_PT()
P.r=1; P.K=2; P.alpha=1; P.a=1; P.c1=1.235;
P.beta=0.515; P.b=0.71; P.c2=0.443; P.mu1=0.2; P.mu2=0.0332;
P.th1l=0; P.th1nl=0.457; P.th2l=0; P.th2nl=0.485;
P.d1=0.1; P.d2=0.078; P.d3=0.361;
P.p=0.5; P.q=0; P.uT=1; P.M=6.9; P.L=100;
end

function P = params_PO()
P.r=1; P.K=2; P.alpha=1; P.a=1; P.c1=0.9;
P.beta=0.8; P.b=1; P.c2=0.8; P.mu1=0.2; P.mu2=0.05;
P.th1l=0.25; P.th1nl=0; P.th2l=0.05; P.th2nl=0;
P.d1=0.1; P.d2=0.2293; P.d3=0.2293;
P.p=0.5; P.q=0; P.uT=1; P.M=31.25; P.L=100;
end

function self_check_model(P0,PB,PT,PO)
Ps={P0,PB,PT,PO}; names={'P0','PB','PT','PO'};
for ip=1:numel(Ps)
    P=Ps{ip};
    assert(P.r>0 && P.K>0 && P.alpha>0 && P.a>0 && P.beta>0 && P.b>0);
    assert(P.c1>0 && P.c2>0 && P.mu1>0 && P.mu2>0);
    assert(P.d1>0 && P.d2>0 && P.d3>0 && P.p>0 && P.L>0);
    assert(P.uT>0 && P.uT<P.K);
    assert(P.M>0 && P.M<=P.L/2);
    assert(P.th1l>=0 && P.th1nl>=0 && P.th2l>=0 && P.th2nl>=0 && P.q>=0);

    E=sliding_roots(P,true);
    if ~isempty(E)
        v=E(1,1); w=E(1,2);
        J=jac_slide(P,v,w);
        Jfd=fd_jacobian(@(y) slide_rhs_ode(0,y,P),[v;w]);
        rel=norm(J-Jfd,'fro')/max(norm(J,'fro'),1e-12);
        assert(rel<5e-6,'Analytic sliding Jacobian failed finite-difference check.');
        fprintf('%s: sliding Jacobian finite-difference relative error = %.3e\n',names{ip},rel);

        [~,~,T0,D0,~,~]=mode_spectrum(P,v,w,0,0.37*P.L/2,20);
        [~,~,T1,D1,~,~]=mode_spectrum(P,v,w,1,0.91*P.L/2,20);
        assert(abs(T0(1)-T1(1))<1e-11 && abs(D0(1)-D1(1))<1e-11, ...
            'Matched-total invariance failed at k=0.');
        assert(abs(T0(1)-trace(J))<1e-11 && abs(D0(1)-det(J))<1e-11, ...
            'Mode spectrum does not reduce to ODE Jacobian at k=0.');
    end
end

k=[0;0.1;1]; H=tophat_multiplier(k,3.7);
assert(abs(H(1)-1)<1e-14,'Top-hat normalization failed at k=0.');
assert(max(abs(H))<=1+1e-12,'Top-hat multiplier violates |H|<=1.');
fprintf('Kernel normalization and |H|<=1 checks passed.\n');
end

function check_P0(P)
C=slide_coeff(P); E=sliding_roots(P,true);
fprintf('\nP0: m1=%.8f, m2=%.8f, bar_theta1=%.8f, theta2=%.8f\n',C.m1,C.m2,C.bt1,C.t2);
fprintf('    sliding strip: (%.8f, %.8f)\n',C.vSminus,C.vSplus);
assert(~isempty(E),'P0 has no realizable sliding equilibrium.');
J=jac_slide(P,E(1,1),E(1,2));
fprintf('    E*: v=%.10f, w=%.10f, T0=%.10f, D0=%.10f\n',E(1,1),E(1,2),trace(J),det(J));

cH=find_first_crossing(@(c) sliding_T0_vs_c1(P,c),1.3,1.8,500);
PH=P; PH.c1=cH; EH=sliding_roots(PH,true); EH=EH(1,:);
nmax=certified_nmax(PH,EH(1),EH(2),NaN);
[~,~,T,D,G,~]=mode_spectrum(PH,EH(1),EH(2),NaN,PH.M,nmax);
[gm,ii]=max(G(2:end)); ii=ii+1;
assert(D(1)>0 && abs(T(1))<2e-7,'P0 homogeneous Hopf conditions failed.');
assert(gm<0,'A finite mode is unstable at the intended homogeneous Hopf point.');
fprintf('    homogeneous sliding Hopf c1_H = %.10f\n',cH);
fprintf('    finite-mode stability margin at Hopf = %.6e (least stable n=%d; certified through n=%d)\n',gm,ii-1,nmax);
end

function check_PB(P)
C=slide_coeff(P); E=sliding_roots(P,true);
fprintf('\nPB: bistability set\n');
fprintf('    strip=(%.8f, %.8f), realizable positive roots=%d\n',C.vSminus,C.vSplus,size(E,1));
assert(size(E,1)==3,'PB must have exactly three realizable positive roots.');
for j=1:size(E,1)
    fprintf('    E%d=(%.9f, %.9f): trace=%+.9f, det=%+.9f\n',j,E(j,1),E(j,2),E(j,3),E(j,4));
end
assert(E(1,3)<0 && E(1,4)>0 && E(2,4)<0 && E(3,3)<0 && E(3,4)>0, ...
    'PB stable-saddle-stable ordering failed.');
end

function check_PT(P)
E=sliding_roots(P,true); assert(~isempty(E)); E=E(1,:);
xiT=find_first_crossing(@(xi) stationary_D_mode(P,E,xi,10),0,1,1200);
nmax=certified_nmax(P,E(1),E(2),1);
[~,~,T,D,G,~]=mode_spectrum(P,E(1),E(2),xiT,P.M,nmax);
h=1e-5; dD=(stationary_D_mode(P,E,xiT+h,10)-stationary_D_mode(P,E,xiT-h,10))/(2*h);
other=[1:10 12:numel(G)]; % MATLAB indices excluding n=10 -> index 11
assert(abs(D(11))<2e-8 && T(11)<0,'PT mode-10 stationary threshold failed.');
assert(max(G(other))<1e-7,'Another mode is unstable at the PT threshold.');
assert(abs(dD)>1e-5,'PT transversality is too small.');
fprintf('\nPT: stationary threshold xi_T=%.10f, n=10, T10=%+.8f, dD10/dxi=%+.8f\n',xiT,T(11),dD);
fprintf('    certified mode cutoff n=%d; largest other growth=%+.6e\n',nmax,max(G(other)));

xiPost=0.8875;
[~,~,~,~,Gp,~]=mode_spectrum(P,E(1),E(2),xiPost,P.M,nmax);
unst=find(Gp(2:end)>1e-10); % returns mode number because Gp(2)->n=1
assert(numel(unst)==1 && unst(1)==10,'Chosen PT postcritical xi does not isolate mode 10.');
fprintf('    direct-PDE xi=%.4f isolates mode 10, growth=%.6e\n',xiPost,Gp(11));
end

function check_PO(P)
E=sliding_roots(P,true); assert(~isempty(E)); E=E(1,:);
xiO=find_first_crossing(@(xi) oscillatory_T_mode(P,E,xi,2),0,1,1200);
nmax=certified_nmax(P,E(1),E(2),1);
[~,~,T,D,G,disc]=mode_spectrum(P,E(1),E(2),xiO,P.M,nmax);
h=1e-5; dT=(oscillatory_T_mode(P,E,xiO+h,2)-oscillatory_T_mode(P,E,xiO-h,2))/(2*h);
other=[1:2 4:numel(G)];
assert(abs(T(3))<2e-8 && D(3)>0 && disc(3)<0,'PO mode-2 oscillatory threshold failed.');
assert(max(G(other))<1e-7,'Another mode is unstable at the PO threshold.');
assert(abs(dT)>1e-5,'PO transversality is too small.');
fprintf('\nPO: oscillatory threshold xi_O=%.10f, n=2, D2=%.8f, dT2/dxi=%+.8f\n',xiO,D(3),dT);
fprintf('    certified mode cutoff n=%d; largest other growth=%+.6e\n',nmax,max(G(other)));
end

function y=sliding_T0_vs_c1(P,c1)
Q=P; Q.c1=c1; E=sliding_roots(Q,true);
if isempty(E), y=NaN; return; end
J=jac_slide(Q,E(1,1),E(1,2)); y=trace(J);
end

function y=stationary_D_mode(P,E,xi,n)
[~,~,~,D,~,~]=mode_spectrum(P,E(1),E(2),xi,P.M,max(n,20));
y=D(n+1);
end

function y=oscillatory_T_mode(P,E,xi,n)
[~,~,T,~,~,~]=mode_spectrum(P,E(1),E(2),xi,P.M,max(n,20));
y=T(n+1);
end

function make_fig03_bistability(P)
C=slide_coeff(P); E=sliding_roots(P,true);
v=linspace(max(C.vSminus,0)+1e-4,C.vSplus-1e-4,1200);
G=nan(size(v)); for i=1:numel(v), G(i)=Gslide(P,v(i)); end
figure('Color','w','Position',[70 70 1180 520]);

ax1=subplot(1,2,1); hg=plot(v,G,'LineWidth',1.8); hold on; yline_compat(0);
hs1=plot(E(1,1),0,'o','MarkerSize',8,'LineWidth',1.4,'MarkerFaceColor',[0.45 0.75 0.55]);
hsa=plot(E(2,1),0,'s','MarkerSize',8,'LineWidth',1.4,'MarkerFaceColor',[0.90 0.65 0.45]);
hs3=plot(E(3,1),0,'o','MarkerSize',8,'LineWidth',1.4,'MarkerFaceColor',[0.45 0.75 0.55]);
grid off; box(ax1,'on'); xlim(ax1,[-0.03 1.45]); ylim(ax1,[-0.2 1.2]); xlabel('v'); ylabel('G(v)'); title('Three realizable roots in the sliding strip');
paper_legend([hg hs1 hsa],{'G(v)','stable roots','saddle root'},'Location','northeast'); prefix_panel_title('(a)');
ax2=subplot(1,2,2); hold on;
[vgrid,wgrid]=meshgrid(linspace(0.42,1.20,20),linspace(0.62,0.94,20)); DV=zeros(size(vgrid)); DW=zeros(size(wgrid));
for j=1:numel(vgrid), rr=slide_rhs_ode(0,[vgrid(j);wgrid(j)],P); DV(j)=rr(1); DW(j)=rr(2); end
N=sqrt(DV.^2+DW.^2)+1e-12; hq=quiver(vgrid,wgrid,DV./N,DW./N,0.35);
IC=[0.48 0.66;0.62 0.74;0.74 0.77;0.86 0.82;1.15 0.90]; ht=[];
for j=1:size(IC,1), [~,Y]=ode45(@(t,y) slide_rhs_ode(t,y,P),[0 200],IC(j,:)); htmp=plot(Y(:,1),Y(:,2),'Color','k','LineWidth',1.3); if isempty(ht), ht=htmp; end; end
hstable=plot(E([1 3],1),E([1 3],2),'o','MarkerFaceColor',[0.45 0.75 0.55],'MarkerSize',8,'LineWidth',1.3);
hsaddle=plot(E(2,1),E(2,2),'s','MarkerFaceColor',[0.90 0.65 0.45],'MarkerSize',8,'LineWidth',1.3);
grid off; box(ax2,'on'); xlim(ax2,[0.40 1.30]); ylim(ax2,[0.60 1.02]); xlabel('v'); ylabel('w'); title('Stable--saddle--stable phase portrait'); paper_legend([hq ht hstable hsaddle],{'vector field','sample trajectories','stable equilibria','saddle equilibrium'},'Location','northwest'); prefix_panel_title('(b)');
pos=get(ax1,'Position');
axins=axes('Position',[pos(1)+0.49*pos(3) pos(2)+0.20*pos(4) 0.47*pos(3) 0.30*pos(4)]);
idx=(v>=E(1,1)-0.07 & v<=E(3,1)+0.07); yloc=max(5e-3,0.40*max(abs(G(idx))));
plot(v,G,'LineWidth',1.15); hold on; plot([v(1) v(end)],[0 0],'k--','LineWidth',0.7);
plot(E(:,1),zeros(size(E,1),1),'ko','MarkerSize',4,'MarkerFaceColor','w');
xlim([E(1,1)-0.07 E(3,1)+0.07]); ylim([-yloc yloc]); box on; grid off; title('Zero crossings (enlarged)','FontSize',8); set(gca,'FontSize',8);
uistack(axins,'top');
save600('Fig01_bistability.png');
end

function make_fig05_matched_total_ablation(P)
E=sliding_roots(P,true); E=E(1,:); nmax=certified_nmax(P,E(1),E(2),1);
[n,~,~,~,G0,~]=mode_spectrum(P,E(1),E(2),0,P.M,nmax); [~,~,~,~,G1,~]=mode_spectrum(P,E(1),E(2),1,P.M,nmax);
xi=linspace(0,1,601); maxG=zeros(size(xi)); D10=zeros(size(xi));
for j=1:numel(xi), [~,~,~,D,G,~]=mode_spectrum(P,E(1),E(2),xi(j),P.M,nmax); maxG(j)=max(G(2:end)); D10(j)=D(11); end
xiT=find_first_crossing(@(z) stationary_D_mode(P,E,z,10),0,1,1200);
figure('Color','w','Position',[50 50 1180 760]);
subplot(2,2,1); hg=plot(n(2:end),G0(2:end),'LineWidth',1.7); hold on; yline_compat(0); hz=plot(NaN,NaN,'k--'); grid off; xlabel('mode n'); ylabel('\Gamma_n'); paper_legend([hg hz],{'growth rate','neutral stability'},'Location','best'); title('Purely local allocation, \xi=0'); prefix_panel_title('(a)');
subplot(2,2,2); hg=plot(n(2:end),G1(2:end),'LineWidth',1.7); hold on; yline_compat(0); hz=plot(NaN,NaN,'k--'); grid off; xlabel('mode n'); ylabel('\Gamma_n'); paper_legend([hg hz],{'growth rate','neutral stability'},'Location','best'); title('Fully nonlocal allocation, \xi=1'); prefix_panel_title('(b)');
subplot(2,2,3); hg=plot(xi,maxG,'LineWidth',1.7); hold on; yline_compat(0); xline_compat(xiT); hz=plot(NaN,NaN,'k--'); hc=plot(NaN,NaN,'k:'); grid off; xlabel('\xi'); ylabel('max_{n\geq1}\Gamma_n'); paper_legend([hg hz hc],{'leading finite-mode growth','neutral stability','\xi_T'},'Location','best'); title(sprintf('First finite-mode threshold, \\xi_T=%.5f',xiT)); prefix_panel_title('(c)');
subplot(2,2,4); hd=plot(xi,D10,'LineWidth',1.7); hold on; yline_compat(0); xline_compat(xiT); hz=plot(NaN,NaN,'k--'); hc=plot(NaN,NaN,'k:'); grid off; xlabel('\xi'); ylabel('D_{k_{10}}'); paper_legend([hd hz hc],{'D_{k_{10}}','zero determinant','\xi_T'},'Location','best'); title('Mode-10 determinant crossing'); prefix_panel_title('(d)');
save600('Fig02_matched_total_ablation.png');
end

function make_fig06_M_scan_and_pattern(P)
E=sliding_roots(P,true); E=E(1,:); xi=0.8875; nmax=certified_nmax(P,E(1),E(2),1);
Mgrid=linspace(0.25,14,420); maxG=zeros(size(Mgrid)); dom=zeros(size(Mgrid));
for j=1:numel(Mgrid), [~,~,~,~,G,~]=mode_spectrum(P,E(1),E(2),xi,Mgrid(j),nmax); [maxG(j),ii]=max(G(2:end)); dom(j)=ii; end
Nx=256; x=(0:Nx-1)'*P.L/Nx; v0=E(1)*(1+1e-3*cos(20*pi*x/P.L)); w0=E(2)*(1+5e-4*cos(20*pi*x/P.L));
opts.T=850; opts.dt=0.025; opts.Nx=Nx; opts.saveEvery=160; opts.enforceSliding=true;
S=simulate_sliding_pde(P,v0,w0,xi,P.M,opts); F=abs(fft(S.vFinal-mean(S.vFinal))).^2; F=F(1:Nx/2+1); modes=0:Nx/2;
figure('Color','w','Position',[40 40 1180 820]);
subplot(2,2,1); hg=plot(Mgrid,maxG,'LineWidth',1.6); hold on; yline_compat(0); xline_compat(P.M); hz=plot(NaN,NaN,'k--'); hm=plot(NaN,NaN,'k:'); grid off; xlabel('perception radius M'); ylabel('max \Gamma_n'); paper_legend([hg hz hm],{'leading finite-mode growth','neutral stability','simulation M'},'Location','best'); title('Finite-mode growth versus perception range'); prefix_panel_title('(a)');
subplot(2,2,2); hd=stairs(Mgrid,dom,'LineWidth',1.4); hold on; xline_compat(P.M); hm=plot(NaN,NaN,'k:'); grid off; xlabel('M'); ylabel('dominant mode n^*'); paper_legend([hd hm],{'dominant mode','simulation M'},'Location','best'); title('Spatial scale selected by M'); prefix_panel_title('(b)');
subplot(2,2,3); hp=plot(x,S.vFinal,'LineWidth',1.5); hold on; he=plot(x,E(1)+0*x,'--','LineWidth',1.0); grid off; xlabel('x'); ylabel('v(x,T)'); paper_legend([hp he],{'PDE pattern','homogeneous v^*'},'Location','best'); title(sprintf('Post-threshold stationary pattern, \\xi=%.4f',xi)); prefix_panel_title('(c)');
subplot(2,2,4); hs=stem(modes(1:35),F(1:35),'Marker','none'); hold on; xline_compat(10); h10=plot(NaN,NaN,'k:'); grid off; xlabel('mode n'); ylabel('power'); paper_legend([hs h10],{'final Fourier power','predicted n=10'},'Location','best'); title('Final Fourier spectrum'); prefix_panel_title('(d)');
save600('Fig03_M_scan_stationary.png');
end

function make_fig07_hopf_mechanisms(P0,PO)
cgrid=linspace(1.40,1.68,280); T0=zeros(size(cgrid)); for j=1:numel(cgrid), T0(j)=sliding_T0_vs_c1(P0,cgrid(j)); end
cH=find_first_crossing(@(c) sliding_T0_vs_c1(P0,c),1.3,1.8,600);
PP=P0; PP.c1=1.58; EP=sliding_roots(PP,true); EP=EP(1,:);
NxH=128; xH=(0:NxH-1)'*PP.L/NxH;
vH0=EP(1)*(1.01+5e-4*cos(6*pi*xH/PP.L)); wH0=EP(2)*(0.99+5e-4*sin(6*pi*xH/PP.L));
oH.T=2600; oH.dt=0.04; oH.Nx=NxH; oH.saveEvery=100; oH.enforceSliding=true; oH.saveFields=true;
SH=simulate_sliding_pde(PP,vH0,wH0,NaN,PP.M,oH); keepH=SH.tSave>=max(0,SH.tSave(end)-500);

EO=sliding_roots(PO,true); EO=EO(1,:); xi=linspace(0.40,0.80,320); T2=zeros(size(xi));
for j=1:numel(xi), T2(j)=oscillatory_T_mode(PO,EO,xi(j),2); end
xiO=find_first_crossing(@(z) oscillatory_T_mode(PO,EO,z,2),0,1,1200);
Nx=256; x=(0:Nx-1)'*PO.L/Nx; v0=EO(1)*(1+2e-3*cos(4*pi*x/PO.L)); w0=EO(2)*(1+1e-3*cos(4*pi*x/PO.L));
oO.T=900; oO.dt=0.04; oO.Nx=Nx; oO.saveEvery=100; oO.enforceSliding=true; oO.saveFields=true;
SO=simulate_sliding_pde(PO,v0,w0,0.75,PO.M,oO); keepO=SO.tSave>=max(0,SO.tSave(end)-350);

figure('Color','w','Position',[25 25 1280 850]);
subplot(2,3,1); ht=plot(cgrid,T0,'LineWidth',1.6); hold on; yline_compat(0); xline_compat(cH); hz=plot(NaN,NaN,'k--'); hc=plot(NaN,NaN,'k:'); grid off; xlabel('c_1'); ylabel('T_0'); paper_legend([ht hz hc],{'T_0','Hopf condition T_0=0','c_{1,H}'},'Location','best'); title(sprintf('$k=0$ Hopf: $c_{1,H}\\approx %.4f$',cH),'Interpreter','latex'); prefix_panel_title('(a)');
subplot(2,3,2); imagesc(xH,SH.tSave(keepH),SH.vSave(keepH,:)); axis xy; xlabel('x'); ylabel('t'); title('Homogeneous periodic PDE: v(x,t)'); labeled_colorbar('v'); prefix_panel_title('(b)');
subplot(2,3,3); imagesc(xH,SH.tSave(keepH),SH.wSave(keepH,:)); axis xy; xlabel('x'); ylabel('t'); title('Homogeneous periodic PDE: w(x,t)'); labeled_colorbar('w'); prefix_panel_title('(c)');
subplot(2,3,4); ht=plot(xi,T2,'LineWidth',1.6); hold on; yline_compat(0); xline_compat(xiO); hz=plot(NaN,NaN,'k--'); hc=plot(NaN,NaN,'k:'); grid off; xlabel('\xi'); ylabel('T_{k_2}'); paper_legend([ht hz hc],{'T_{k_2}','oscillatory condition','\xi_O'},'Location','best'); title(sprintf('Finite-wave threshold, \\xi_O=%.4f',xiO)); prefix_panel_title('(d)');
subplot(2,3,5); imagesc(x,SO.tSave(keepO),SO.vSave(keepO,:)); axis xy; xlabel('x'); ylabel('t'); title('Finite-wave periodic PDE: v(x,t)'); labeled_colorbar('v'); prefix_panel_title('(e)');
subplot(2,3,6); imagesc(x,SO.tSave(keepO),SO.wSave(keepO,:)); axis xy; xlabel('x'); ylabel('t'); title('Finite-wave periodic PDE: w(x,t)'); labeled_colorbar('w'); prefix_panel_title('(f)');
save600('Fig04_hopf_mechanisms.png');
end

function make_fig11_full_vs_reduced(P)
Nx=64; x=(0:Nx-1)'*P.L/Nx; E=sliding_roots(P,true); E=E(1,:);
v0=E(1)*(1+8e-4*cos(2*pi*x/P.L)); w0=E(2)*(1+8e-4*sin(2*pi*x/P.L));
optsF.T=50; optsF.dt=0.003; optsF.Nx=Nx; optsF.saveEvery=50; optsF.etaH=0.005;
F=simulate_full_pde(P,0.98*P.uT*ones(Nx,1),v0,w0,zeros(Nx,1),optsF);
optsS.T=50; optsS.dt=0.003; optsS.Nx=Nx; optsS.saveEvery=50; optsS.enforceSliding=true;
S=simulate_sliding_pde(P,v0,w0,NaN,P.M,optsS);
ev=relL2(F.vFinal,S.vFinal); ew=relL2(F.wFinal,S.wFinal); rv=corr_manual(F.vFinal,S.vFinal); rw=corr_manual(F.wFinal,S.wFinal);
fprintf('\nFull vs reduced P0 at T=%.1f: relL2(v)=%.4e, relL2(w)=%.4e, corr(v)=%.5f, corr(w)=%.5f\n',optsF.T,ev,ew,rv,rw);
figure('Color','w','Position',[50 50 1180 780]);
subplot(2,3,1); hf=plot(x,F.vFinal,'LineWidth',1.5); hold on; hs=plot(x,S.vFinal,'--','LineWidth',1.5); grid off; xlabel('x'); ylabel('v'); paper_legend([hf hs],{'full PDE','sliding PDE'},'Location','best'); title(sprintf('v profiles, rel.err %.2e',ev)); prefix_panel_title('(a)');
subplot(2,3,2); hf=plot(x,F.wFinal,'LineWidth',1.5); hold on; hs=plot(x,S.wFinal,'--','LineWidth',1.5); grid off; xlabel('x'); ylabel('w'); paper_legend([hf hs],{'full PDE','sliding PDE'},'Location','best'); title(sprintf('w profiles, rel.err %.2e',ew)); prefix_panel_title('(b)');
subplot(2,3,3); hd=plot(F.tSave,F.meanU-P.uT,'LineWidth',1.5); grid off; xlabel('t'); ylabel('$\overline{u}-u_T$','Interpreter','latex'); paper_legend(hd,{'distance from switching manifold'},'Location','best'); title('$u\rightarrow u_T$','Interpreter','latex'); prefix_panel_title('(c)');
subplot(2,3,4); he=plot(F.tSave,F.meanEps,'LineWidth',1.4); hold on; hs=plot(F.tSave,F.meanSigma,'--','LineWidth',1.4); grid off; xlabel('t'); ylabel('$\overline{\epsilon},\;\overline{\sigma}$','Interpreter','latex'); paper_legend([he hs],{'$\overline{\epsilon}$','$\overline{\sigma}$'},'Interpreter','latex','Location','best'); title('Equivalent control'); prefix_panel_title('(d)');
subplot(2,3,5); ho=plot(F.tSave,F.slideFrac,'LineWidth',1.5); grid off; xlabel('t'); ylabel('fraction'); ylim([0 1.05]); paper_legend(ho,{'fraction inside sliding strip'},'Location','best'); title('Sliding-strip occupancy'); prefix_panel_title('(e)');
subplot(2,3,6); hb=bar([rv rw]); set(gca,'XTick',1:2,'XTickLabel',{'v','w'}); ylim([-1 1]); ylabel('correlation'); paper_legend(hb,{'full vs sliding field correlation'},'Location','best'); title('Field correlations'); grid off; prefix_panel_title('(f)');
save600('Fig05_full_vs_reduced.png');
end

function make_fig12_convergence_and_hysteresis(P)
E=sliding_roots(P,true); E=E(1,:); Nx=64; x=(0:Nx-1)'*P.L/Nx; v0=E(1)*(1+1e-3*cos(2*pi*x/P.L)); w0=E(2)*(1+1e-3*sin(2*pi*x/P.L));
dts=[0.04 0.02 0.01 0.005 0.0025]; sol=cell(size(dts));
for j=1:numel(dts), o.T=10; o.dt=dts(j); o.Nx=Nx; o.saveEvery=100000; o.enforceSliding=true; sol{j}=simulate_sliding_pde(P,v0,w0,NaN,P.M,o); end
errT=zeros(1,numel(dts)-1);
for j=1:numel(errT)
    errT(j)=relL2(sol{j}.vFinal,sol{j+1}.vFinal)+relL2(sol{j}.wFinal,sol{j+1}.wFinal);
end
pT=polyfit(log(dts(1:end-1)),log(max(errT,1e-16)),1);
Ns=[32 64 128 256]; sp=cell(size(Ns));
for j=1:numel(Ns), xx=(0:Ns(j)-1)'*P.L/Ns(j); vv=E(1)*(1+2e-3*cos(4*pi*xx/P.L)+1e-3*cos(10*pi*xx/P.L)); ww=E(2)*(1+1e-3*sin(4*pi*xx/P.L)); o.T=5; o.dt=0.0025; o.Nx=Ns(j); o.saveEvery=100000; o.enforceSliding=true; sp{j}=simulate_sliding_pde(P,vv,ww,NaN,P.M,o); end
errX=zeros(1,numel(Ns)-1);
for j=1:numel(errX)
    fineV=sp{j+1}.vFinal(1:2:end); fineW=sp{j+1}.wFinal(1:2:end);
    errX(j)=relL2(sp{j}.vFinal,fineV)+relL2(sp{j}.wFinal,fineW);
end
etas=[0.02 0.01 0.005 0.0025]; dev=zeros(size(etas)); mismatch=zeros(size(etas));
for j=1:numel(etas), o.T=35; o.dt=0.0025; o.Nx=Nx; o.saveEvery=40; o.etaH=etas(j); F=simulate_full_pde(P,0.98*P.uT*ones(Nx,1),v0,w0,zeros(Nx,1),o); keep=F.tSave>0.6*o.T; dev(j)=mean(abs(F.meanU(keep)-P.uT)); mismatch(j)=mean(abs(F.meanEps(keep)-F.meanSigma(keep))); end
fprintf('Temporal pairwise self-convergence order ~ %.3f\n',pT(1));
figure('Color','w','Position',[50 50 1180 780]);
subplot(2,2,1); he=loglog(dts(1:end-1),errT,'o-','LineWidth',1.6); hold on; refline=dts(1:end-1)/dts(1)*errT(1); hr=loglog(dts(1:end-1),refline,'--','LineWidth',1.2); grid off; xlabel('\Delta t'); ylabel('error'); paper_legend([he hr],{'pairwise self-difference','O(\Delta t)'},'Location','best'); title(sprintf('Temporal refinement, slope %.2f',pT(1))); prefix_panel_title('(a)');
subplot(2,2,2); hx=semilogy(Ns(1:end-1),errX,'o-','LineWidth',1.6); grid off; xlabel('N_x'); ylabel('error'); paper_legend(hx,{'pairwise grid self-difference'},'Location','best'); title('Spatial refinement'); prefix_panel_title('(b)');
subplot(2,2,3); hd=loglog(etas,dev,'o-','LineWidth',1.6); grid off; xlabel('\eta_H'); ylabel('time mean $|\bar{u}-u_T|$','Interpreter','latex'); paper_legend(hd,{'sliding-manifold deviation'},'Location','best'); title('Hysteresis-width sensitivity'); prefix_panel_title('(c)');
subplot(2,2,4); hm=loglog(etas,mismatch,'o-','LineWidth',1.6); grid off; xlabel('\eta_H'); ylabel('time mean $|\bar{\epsilon}-\bar{\sigma}|$','Interpreter','latex'); paper_legend(hm,{'equivalent-control mismatch'},'Location','best'); title('Switching-fraction consistency'); prefix_panel_title('(d)');
save600('Fig09_convergence_hysteresis.png');
end

function make_fig14_bistable_branch_spatial_fates(P)
E=sliding_roots(P,true); low=E(1,:); high=E(3,:); xi=0.4; M=7;
nmax=max(certified_nmax(P,low(1),low(2),xi),certified_nmax(P,high(1),high(2),xi));
[n,~,Tl,Dl,Gl,discl]=mode_spectrum(P,low(1),low(2),xi,M,nmax);
[~,~,Th,Dh,Gh,disch]=mode_spectrum(P,high(1),high(2),xi,M,nmax);
[~,il]=max(Gl(2:end)); il=il+1; [~,ih]=max(Gh(2:end)); ih=ih+1;
assert(discl(il)<0 && Tl(il)>0 && Dl(il)>0,'Low bistable branch is not oscillatory at the selected point.');
assert(Dh(ih)<0 && Th(ih)<0,'High bistable branch is not stationary-unstable at the selected point.');
Nx=256; x=(0:Nx-1)'*P.L/Nx;
% Low branch: prescribed mode-9 seed, relative amplitudes 1e-3 and 5e-4.
% This is a finite-time calculation to T=125, not a steady-state assertion.
v0=low(1)*(1+1e-3*cos(2*pi*(il-1)*x/P.L)); w0=low(2)*(1+5e-4*cos(2*pi*(il-1)*x/P.L));
o.T=125; o.dt=0.02; o.Nx=Nx; o.saveEvery=25; o.enforceSliding=true; o.saveFields=true;
SL=simulate_sliding_pde(P,v0,w0,xi,M,o);
% High branch: prescribed mode-6 seed, relative amplitudes 0.02 and 0.01.
% Since Gh(ih)=3.0834e-5, the visible stripes primarily reflect this seed.
% Panels (e,f) are seeded finite-time responses to T=400, not evidence of
% spontaneous pattern growth from a tiny perturbation or nonlinear saturation.
v0=high(1)*(1+0.02*cos(2*pi*(ih-1)*x/P.L)); w0=high(2)*(1+0.01*cos(2*pi*(ih-1)*x/P.L));
o.T=400; o.saveEvery=50; SH=simulate_sliding_pde(P,v0,w0,xi,M,o);
figure('Color','w','Position',[25 25 1280 850]);
subplot(2,3,1); hg=plot(n(2:end),Gl(2:end),'LineWidth',1.5); hold on; hz=plot([n(2) n(end)],[0 0],'k--'); hc=plot(il-1,Gl(il),'o','MarkerFaceColor','w'); xlabel('mode n'); ylabel('\Gamma_n'); paper_legend([hg hz hc],{'low-branch growth','neutral','dominant mode'},'Location','best'); title(sprintf('Low spectrum: n=%d',il-1)); grid off; prefix_panel_title('(a)');
subplot(2,3,2); imagesc(x,SL.tSave,SL.vSave); axis xy; xlabel('x'); ylabel('t'); title('$v(x,t)$: low branch','Interpreter','latex'); labeled_colorbar('v'); prefix_panel_title('(b)');
subplot(2,3,3); imagesc(x,SL.tSave,SL.wSave); axis xy; xlabel('x'); ylabel('t'); title('$w(x,t)$: low branch','Interpreter','latex'); labeled_colorbar('w'); prefix_panel_title('(c)');
subplot(2,3,4); hg=plot(n(2:end),Gh(2:end),'LineWidth',1.5); hold on; hz=plot([n(2) n(end)],[0 0],'k--'); hc=plot(ih-1,Gh(ih),'s','MarkerFaceColor','w'); xlabel('mode n'); ylabel('\Gamma_n'); paper_legend([hg hz hc],{'high-branch growth','neutral','dominant mode'},'Location','best'); title(sprintf('High spectrum: n=%d',ih-1)); grid off; prefix_panel_title('(d)');
subplot(2,3,5); imagesc(x,SH.tSave,SH.vSave); axis xy; xlabel('x'); ylabel('t'); title('$v(x,t)$: high branch','Interpreter','latex'); labeled_colorbar('v'); prefix_panel_title('(e)');
subplot(2,3,6); imagesc(x,SH.tSave,SH.wSave); axis xy; xlabel('x'); ylabel('t'); title('$w(x,t)$: high branch','Interpreter','latex'); labeled_colorbar('w'); prefix_panel_title('(f)');
save600('Fig06_bistable_branch_spatial_fates.png');
end

function make_fig15_2D_patterns(P)
xi=0.95; N=80; Tred=600; dtRed=0.06; Mvals=[7.5 9.1 14.0]; M0=9.1;
E=sliding_roots(P,true); E=E(1,:); x=(0:N-1)*P.L/N;
rng(7,'twister'); noiseV=randn(N,N); noiseW=randn(N,N);
SM=cell(1,3); domMode=zeros(1,3); domGrowth=zeros(1,3);
domNx=zeros(1,3); domNy=zeros(1,3); domK=zeros(1,3); domT=zeros(1,3); domD=zeros(1,3); domDisc=zeros(1,3); domKind=cell(1,3);
for j=1:3
    [domGrowth(j),domMode(j),domNx(j),domNy(j),domK(j),domT(j),domD(j),domDisc(j),domKind{j}]=best_2D_growth_certified(P,E,xi,Mvals(j));
    assert(domGrowth(j)>0,'Selected M is not 2D finite-mode unstable.');
    v0=E(1)*(1+0.012*noiseV); w0=E(2)*(1+0.006*noiseW);
    SM{j}=simulate_sliding_pde_2D(P,v0,w0,xi,Mvals(j),Tred,dtRed);
end
[~,m0]=best_2D_growth_certified(P,E,xi,M0); m0=max(1,m0);
kinds={'spots','stripes','mixed'}; SS=cell(1,3);
for j=1:3
    [v0,w0]=make_2D_seed(P,E,N,kinds{j},m0);
    SS{j}=simulate_sliding_pde_2D(P,v0,w0,xi,M0,Tred,dtRed);
end
Q=assign_matched_total_full(P,xi); Q.M=M0;
[vF0,wF0]=make_2D_seed(Q,E,N,'mixed',m0); [X,Y]=meshgrid(x,x);
uF0=Q.uT*(1+8e-4*cos(2*pi*X/Q.L)+5e-4*cos(2*pi*Y/Q.L)); eps0=double(uF0>Q.uT);
F=simulate_full_pde_2D(Q,uF0,vF0,wF0,eps0,220,0.02,0.005);
climM=[Inf -Inf]; climSeed=[Inf -Inf];
for j=1:3, climM(1)=min(climM(1),min(SM{j}.vFinal(:))); climM(2)=max(climM(2),max(SM{j}.vFinal(:))); end
for j=1:3, climSeed(1)=min(climSeed(1),min(SS{j}.vFinal(:))); climSeed(2)=max(climSeed(2),max(SS{j}.vFinal(:))); end
fprintf('2D M-scan (same perturbation; certified high-mode scan):\n');
for j=1:3
    fprintf('  M=%5.2f: representative (nx,ny)=(%d,%d), radial=%.6f, k=%.6f, growth=%+.6e, T=%+.6e, D=%+.6e, type=%s\n', ...
        Mvals(j),domNx(j),domNy(j),sqrt(domNx(j)^2+domNy(j)^2),domK(j),domGrowth(j),domT(j),domD(j),domKind{j});
end
figure('Color','w','Position',[20 20 1320 1120]);
for j=1:3
    subplot(3,3,j); imagesc(x,x,SM{j}.vFinal); axis xy equal tight; xlabel('x'); ylabel('y'); title(sprintf('$M=%.1f$',Mvals(j)),'Interpreter','latex'); caxis(climM); labeled_colorbar('v'); prefix_panel_title(sprintf('(%c)','a'+j-1));
end
subplot(3,3,4); imagesc(x,x,SS{1}.vFinal); axis xy equal tight; xlabel('x'); ylabel('y'); title('spot-seeded'); caxis(climSeed); labeled_colorbar('v'); prefix_panel_title('(d)');
subplot(3,3,5); imagesc(x,x,SS{2}.vFinal); axis xy equal tight; xlabel('x'); ylabel('y'); title('stripe-seeded'); caxis(climSeed); labeled_colorbar('v'); prefix_panel_title('(e)');
subplot(3,3,6); imagesc(x,x,SS{3}.vFinal); axis xy equal tight; xlabel('x'); ylabel('y'); title('mixed-seeded'); caxis(climSeed); labeled_colorbar('v'); prefix_panel_title('(f)');
subplot(3,3,7); imagesc(x,x,F.uFinal); axis xy equal tight; xlabel('x'); ylabel('y'); title('$u(x,y,T)$','Interpreter','latex'); labeled_colorbar('u'); prefix_panel_title('(g)');
subplot(3,3,8); imagesc(x,x,F.vFinal); axis xy equal tight; xlabel('x'); ylabel('y'); title('$v(x,y,T)$','Interpreter','latex'); labeled_colorbar('v'); prefix_panel_title('(h)');
subplot(3,3,9); imagesc(x,x,F.wFinal); axis xy equal tight; xlabel('x'); ylabel('y'); title('$w(x,y,T)$','Interpreter','latex'); labeled_colorbar('w'); prefix_panel_title('(i)');
save600('Fig10_2D_nonlocal_patterns.png');
end

function [bestG,bestRadialMode,bestNx,bestNy,bestK,bestT,bestD,bestDisc,bestKind]=best_2D_growth_certified(P,E,xi,M)
C=slide_coeff(P); J=jac_slide(P,E(1),E(2));
anl=xi*C.bt1*E(1); cnl=xi*C.t2*E(2);
Amax0=J(1,1)+2*anl; Bmax0=J(2,2)+2*cnl;
kcrit=sqrt(max([max(Amax0,0)/P.d2, max(Bmax0,0)/P.d3, 0]));
rhoCrit=P.L*kcrit/(2*pi);
nscan=max(1,ceil(rhoCrit));

bestG=-Inf; bestRadialMode=0; bestNx=0; bestNy=0; bestK=NaN;
bestT=NaN; bestD=NaN; bestDisc=NaN; bestKind='stable';
for nx=0:nscan
    for ny=0:nscan
        if nx==0 && ny==0, continue; end
        radial=sqrt(nx^2+ny^2);
        if radial>nscan, continue; end
        k=2*pi*radial/P.L; z=k*M;
        if abs(z)<1e-14, H=1; else H=2*besselj(1,z)/z; end
        delta=1-H;
        A=J(1,1)+anl*delta-P.d2*k^2;
        B=J(2,2)+cnl*delta-P.d3*k^2;
        Tv=A+B; Dv=A*B-J(1,2)*J(2,1); disc=Tv^2-4*Dv;
        if disc>=0
            Gv=0.5*(Tv+sqrt(max(disc,0)));
            if Gv>0, kind='stationary/real'; else kind='stable-real'; end
        else
            Gv=0.5*Tv;
            if Gv>0, kind='oscillatory/complex'; else kind='stable-complex'; end
        end
        if Gv>bestG
            bestG=Gv; bestRadialMode=round(radial); bestNx=nx; bestNy=ny;
            bestK=k; bestT=Tv; bestD=Dv; bestDisc=disc; bestKind=kind;
        end
    end
end

kBound=2*pi*nscan/P.L;
assert(J(1,1)+2*anl-P.d2*kBound^2<=1e-12 && ...
       J(2,2)+2*cnl-P.d3*kBound^2<=1e-12, ...
       '2D high-mode certification failed.');
end

function [v0,w0]=make_2D_seed(P,E,N,kind,m)
x=(0:N-1)*P.L/N; [X,Y]=meshgrid(x,x); k0=2*pi/P.L; rng(11,'twister');
switch lower(kind)
    case 'spots', pat=cos(k0*m*X)+cos(k0*m*Y);
    case 'stripes', pat=cos(k0*m*X);
    case 'mixed', pat=cos(k0*m*X)+0.75*cos(k0*m*Y)+0.45*cos(k0*max(1,m-1)*(X+Y));
    otherwise, error('Unknown 2D seed type.');
end
v0=E(1)*(1+0.010*pat+5e-4*randn(N,N)); w0=E(2)*(1+0.005*pat+2.5e-4*randn(N,N));
end

function S=simulate_full_pde_2D(P,u,v,w,epsField,T,dt,etaH)
N=size(u,1); assert(size(u,2)==N && all(size(v)==[N N]) && all(size(w)==[N N]),'2D fields must be square and equal sized.');
nSteps=max(1,round(T/dt)); dt=T/nSteps; dh=etaH*P.uT;
mode=[0:N/2 -N/2+1:-1]; [MX,MY]=meshgrid(mode,mode); KX=2*pi*MX/P.L; KY=2*pi*MY/P.L; KR=sqrt(KX.^2+KY.^2);
z=KR*P.M; H=ones(size(z)); ii=abs(z)>1e-14; H(ii)=2*besselj(1,z(ii))./z(ii); mask=(abs(MX)<=floor(N/3) & abs(MY)<=floor(N/3)); % coordinate-wise 2/3 mask
for it=1:nSteps
    epsField(u>P.uT+dh)=1; epsField(u<P.uT-dh)=0;
    Kv=real(ifft2(H.*fft2(v))); Kw=real(ifft2(H.*fft2(w)));
    Ru=P.r.*u.*(1-u./P.K)-P.alpha.*u.*v./(P.a+u)-epsField.*P.p.*u;
    Rv=P.c1.*P.alpha.*u.*v./(P.a+u)-P.beta.*v.*w./(P.b+v)-P.mu1.*v-P.th1l.*v.^2-P.th1nl.*v.*Kv+epsField.*P.q.*v;
    Rw=P.c2.*P.beta.*v.*w./(P.b+v)-P.mu2.*w-P.th2l.*w.^2-P.th2nl.*w.*Kw;
    Ruh=fft2(Ru); Rvh=fft2(Rv); Rwh=fft2(Rw); Ruh(~mask)=0; Rvh(~mask)=0; Rwh(~mask)=0;
    u=real(ifft2((fft2(u)+dt*Ruh)./(1+dt*P.d1*KR.^2))); v=real(ifft2((fft2(v)+dt*Rvh)./(1+dt*P.d2*KR.^2))); w=real(ifft2((fft2(w)+dt*Rwh)./(1+dt*P.d3*KR.^2)));
    if min(u(:))<-1e-7 || min(v(:))<-1e-7 || min(w(:))<-1e-7, error('Negative density in full 2D simulation.'); end
    u(u<0)=0; v(v<0)=0; w(w<0)=0;
end
S.uFinal=u; S.vFinal=v; S.wFinal=w; S.epsFinal=epsField;
end

function S=simulate_sliding_pde_2D(P,v,w,xi,M,T,dt)
N=size(v,1); assert(size(v,2)==N && all(size(w)==[N N]),'2D fields must be square and equal sized.');
C=slide_coeff(P); split=competition_split(P,xi); nSteps=max(1,round(T/dt)); dt=T/nSteps;
mode=[0:N/2 -N/2+1:-1]; [MX,MY]=meshgrid(mode,mode); KX=2*pi*MX/P.L; KY=2*pi*MY/P.L; KR=sqrt(KX.^2+KY.^2);
z=KR*M; H=ones(size(z)); ii=abs(z)>1e-14; H(ii)=2*besselj(1,z(ii))./z(ii);
mask=(abs(MX)<=floor(N/3) & abs(MY)<=floor(N/3)); % coordinate-wise 2/3 mask
for it=1:nSteps
    Kv=real(ifft2(H.*fft2(v))); Kw=real(ifft2(H.*fft2(w)));
    Rv=(C.m1-C.m2).*v-split.bt1local.*v.^2-split.th1nl.*v.*Kv-P.beta.*v.*w./(P.b+v);
    Rw=P.c2*P.beta.*v.*w./(P.b+v)-P.mu2.*w-split.th2local.*w.^2-split.th2nl.*w.*Kw;
    Rvh=fft2(Rv); Rwh=fft2(Rw); Rvh(~mask)=0; Rwh(~mask)=0;
    v=real(ifft2((fft2(v)+dt*Rvh)./(1+dt*P.d2*KR.^2)));
    w=real(ifft2((fft2(w)+dt*Rwh)./(1+dt*P.d3*KR.^2)));
    if min(v(:))<-1e-7 || min(w(:))<-1e-7, error('Negative density in 2D simulation.'); end
    v(v<0)=0; w(w<0)=0;
    assert_inside_sliding(v(:),C);
end
S.vFinal=v; S.wFinal=w;
end

function S=simulate_sliding_pde(P,v,w,xi,M,opt)
Nx=opt.Nx; dt=opt.dt; nSteps=max(1,round(opt.T/dt)); dt=opt.T/nSteps;
[kk,mask]=spectral_grid(P.L,Nx); H=tophat_multiplier(kk,M);
C=slide_coeff(P); split=competition_split(P,xi);
enforce=false; if isfield(opt,'enforceSliding'), enforce=opt.enforceSliding; end

saveEvery=max(1,opt.saveEvery); nSave=floor(nSteps/saveEvery)+2;
storeFields=false; if isfield(opt,'saveFields'), storeFields=opt.saveFields; end
Vsave=zeros(nSave,Nx); Wsave=zeros(nSave,Nx); ts=zeros(nSave,1); is=1;
if storeFields
    Vsave(is,:)=v'; Wsave(is,:)=w';
end
ts(is)=0;
if enforce, assert_inside_sliding(v,C); end

for it=1:nSteps
    Kv=real(ifft(H.*fft(v))); Kw=real(ifft(H.*fft(w)));
    Rv=(C.m1-C.m2).*v - split.bt1local.*v.^2 - split.th1nl.*v.*Kv - P.beta.*v.*w./(P.b+v);
    Rw=P.c2*P.beta.*v.*w./(P.b+v)-P.mu2.*w-split.th2local.*w.^2-split.th2nl.*w.*Kw;

    Rvh=fft(Rv); Rwh=fft(Rw); Rvh(~mask)=0; Rwh(~mask)=0;
    vh=(fft(v)+dt*Rvh)./(1+dt*P.d2*kk.^2);
    wh=(fft(w)+dt*Rwh)./(1+dt*P.d3*kk.^2);
    vn=real(ifft(vh)); wn=real(ifft(wh));
    [v,w]=enforce_nonnegative(vn,wn,1e-7);
    if enforce, assert_inside_sliding(v,C); end

    if mod(it,saveEvery)==0 || it==nSteps
        is=is+1;
        if storeFields
            Vsave(is,:)=v'; Wsave(is,:)=w';
        end
        ts(is)=it*dt;
    end
end
S.vFinal=v; S.wFinal=w; S.tSave=ts(1:is);
if storeFields
    S.vSave=Vsave(1:is,:); S.wSave=Wsave(1:is,:);
else
    S.vSave=[]; S.wSave=[];
end
end

function S=simulate_full_pde(P,u,v,w,epsField,opt)
Nx=opt.Nx; dt=opt.dt; nSteps=max(1,round(opt.T/dt)); dt=opt.T/nSteps;
[kk,mask]=spectral_grid(P.L,Nx); H=tophat_multiplier(kk,P.M);
dh=opt.etaH*P.uT; C=slide_coeff(P);
saveEvery=max(1,opt.saveEvery); nSave=floor(nSteps/saveEvery)+2;
storeFields=false; if isfield(opt,'saveFields'), storeFields=opt.saveFields; end
ts=zeros(nSave,1); meanU=ts; meanEps=ts; meanSigma=ts; slideFrac=ts; is=1;
if storeFields
    Usave=zeros(nSave,Nx); Vsave=zeros(nSave,Nx); Wsave=zeros(nSave,Nx); Esave=zeros(nSave,Nx);
    Usave(is,:)=u'; Vsave(is,:)=v'; Wsave(is,:)=w'; Esave(is,:)=epsField';
end
[meanU(is),meanEps(is),meanSigma(is),slideFrac(is)]=full_diag(P,u,v,epsField,C);
for it=1:nSteps
    epsField(u>P.uT+dh)=1; epsField(u<P.uT-dh)=0;
    Kv=real(ifft(H.*fft(v))); Kw=real(ifft(H.*fft(w)));
    Ru=P.r*u.*(1-u/P.K)-P.alpha*u.*v./(P.a+u)-epsField*P.p.*u;
    Rv=P.c1*P.alpha*u.*v./(P.a+u)-P.beta*v.*w./(P.b+v)-P.mu1*v-P.th1l*v.^2-P.th1nl*v.*Kv+epsField*P.q.*v;
    Rw=P.c2*P.beta*v.*w./(P.b+v)-P.mu2*w-P.th2l*w.^2-P.th2nl*w.*Kw;
    Ruh=fft(Ru); Rvh=fft(Rv); Rwh=fft(Rw); Ruh(~mask)=0; Rvh(~mask)=0; Rwh(~mask)=0;
    un=real(ifft((fft(u)+dt*Ruh)./(1+dt*P.d1*kk.^2)));
    vn=real(ifft((fft(v)+dt*Rvh)./(1+dt*P.d2*kk.^2)));
    wn=real(ifft((fft(w)+dt*Rwh)./(1+dt*P.d3*kk.^2)));
    [u,v,w]=enforce_nonnegative3(un,vn,wn,1e-7);
    if mod(it,saveEvery)==0 || it==nSteps
        is=is+1; ts(is)=it*dt; [meanU(is),meanEps(is),meanSigma(is),slideFrac(is)]=full_diag(P,u,v,epsField,C);
        if storeFields
            Usave(is,:)=u'; Vsave(is,:)=v'; Wsave(is,:)=w'; Esave(is,:)=epsField';
        end
    end
end
S.uFinal=u; S.vFinal=v; S.wFinal=w; S.epsFinal=epsField;
S.tSave=ts(1:is); S.meanU=meanU(1:is); S.meanEps=meanEps(1:is); S.meanSigma=meanSigma(1:is); S.slideFrac=slideFrac(1:is);
if storeFields
    S.uSave=Usave(1:is,:); S.vSave=Vsave(1:is,:); S.wSave=Wsave(1:is,:); S.epsSave=Esave(1:is,:);
else
    S.uSave=[]; S.vSave=[]; S.wSave=[]; S.epsSave=[];
end
end

function [mu,me,ms,sf]=full_diag(P,u,v,epsField,C)
mu=mean(u); me=mean(epsField);
A=P.r*(1-P.uT/P.K)-P.alpha*v/(P.a+P.uT);
sig=A/P.p;
ms=mean(sig); sf=mean(v>C.vSminus & v<C.vSplus);
end

function Q=assign_matched_total_full(P,xi)
Q=P;
C=slide_coeff(P);
Q.th1nl=xi*C.bt1;
Q.th1l=(1-xi)*C.bt1-C.controlLocal;
Q.th2nl=xi*C.t2;
Q.th2l=(1-xi)*C.t2;
if Q.th1l < -1e-12 || Q.th2l < -1e-12
    error('Matched-total full-system split is not biologically admissible.');
end
Q.th1l=max(Q.th1l,0);
Q.th2l=max(Q.th2l,0);
end

function C=slide_coeff(P)
C.m1=P.c1*P.alpha*P.uT/(P.a+P.uT)+P.q*P.r*(P.K-P.uT)/(P.p*P.K);
C.m2=P.mu1;
C.controlLocal=P.q*P.alpha/(P.p*(P.a+P.uT));
C.bt1local=P.th1l+C.controlLocal;
C.bt1=C.bt1local+P.th1nl;
C.t2=P.th2l+P.th2nl;
C.vSplus=P.r*(P.K-P.uT)*(P.a+P.uT)/(P.alpha*P.K);
vmin=(P.r*(P.K-P.uT)-P.p*P.K)*(P.a+P.uT)/(P.alpha*P.K);
C.vmin=vmin; C.vSminus=max(0,vmin);
end

function S=competition_split(P,xi)
C=slide_coeff(P);
if isnan(xi)
    S.bt1local=C.bt1local; S.th1nl=P.th1nl;
    S.th2local=P.th2l; S.th2nl=P.th2nl;
    S.intrinsicTh1local=P.th1l;
else
    assert(xi>=0 && xi<=1,'xi must lie in [0,1].');
    S.th1nl=xi*C.bt1; S.bt1local=(1-xi)*C.bt1;
    S.th2nl=xi*C.t2; S.th2local=(1-xi)*C.t2;
    S.intrinsicTh1local=S.bt1local-C.controlLocal;
    if S.intrinsicTh1local < -1e-12
        error('Matched-total xi implies a negative intrinsic theta_1^local for this q>0 parameter set.');
    end
end
end

function E=sliding_roots(P,requireRealizable)
C=slide_coeff(P);
if P.c2*P.beta<=P.mu2 || C.m1<=C.m2 || C.bt1<=0 || C.t2<=0, E=[]; return; end
vc=P.mu2*P.b/(P.c2*P.beta-P.mu2); vmax=(C.m1-C.m2)/C.bt1;
lo=vc+1e-8; hi=vmax-1e-8;
if hi<=lo, E=[]; return; end
rts=find_all_roots(@(v) Gslide(P,v),lo,hi,8000);
E=zeros(numel(rts),5); keep=false(numel(rts),1);
for j=1:numel(rts)
    v=rts(j); w=w_of_v(P,v); J=jac_slide(P,v,w);
    realized=(v>C.vSminus && v<C.vSplus);
    E(j,:)=[v,w,trace(J),det(J),realized]; keep(j)=realized;
end
if requireRealizable, E=E(keep,:); end
end

function w=w_of_v(P,v)
C=slide_coeff(P); w=(P.c2*P.beta*v/(P.b+v)-P.mu2)/C.t2;
end

function g=Gslide(P,v)
C=slide_coeff(P); w=w_of_v(P,v); g=(C.m1-C.m2)-C.bt1*v-P.beta*w/(P.b+v);
end

function J=jac_slide(P,v,w)
C=slide_coeff(P);
J11=(C.m1-C.m2)-2*C.bt1*v-P.beta*P.b*w/(P.b+v)^2;
J12=-P.beta*v/(P.b+v);
J21=P.c2*P.beta*P.b*w/(P.b+v)^2;
J22=P.c2*P.beta*v/(P.b+v)-P.mu2-2*C.t2*w;
J=[J11 J12; J21 J22];
end

function [n,k,T,D,G,disc]=mode_spectrum(P,v,w,xi,M,nmax)
C=slide_coeff(P); J=jac_slide(P,v,w);
if isnan(xi)
    th1nl=P.th1nl; th2nl=P.th2nl;
else
    th1nl=xi*C.bt1; th2nl=xi*C.t2;
end
n=(0:nmax)'; k=2*pi*n/P.L; H=tophat_multiplier(k,M); delta=1-H;
A=J(1,1)+th1nl*v.*delta-P.d2*k.^2;
B=J(2,2)+th2nl*w.*delta-P.d3*k.^2;
T=A+B; D=A.*B-J(1,2)*J(2,1); disc=T.^2-4*D;
G=zeros(size(T)); realmask=disc>=0;
G(realmask)=0.5*(T(realmask)+sqrt(max(disc(realmask),0)));
G(~realmask)=0.5*T(~realmask);
end

function nmax=certified_nmax(P,v,w,xi)
C=slide_coeff(P); J=jac_slide(P,v,w);
if isnan(xi), th1nl=P.th1nl; th2nl=P.th2nl; else th1nl=xi*C.bt1; th2nl=xi*C.t2; end
A0=J(1,1)+2*th1nl*v; B0=J(2,2)+2*th2nl*w;
k2=max([max(A0,0)/P.d2, max(B0,0)/P.d3, 0]);
kcrit=sqrt(k2);
ncrit=P.L*kcrit/(2*pi);
nmax=max(30,ceil(ncrit)+8);
end

function c=spectral_class_finite(P,E,xi,M,nmax)
[~,~,T,D,G,disc]=mode_spectrum(P,E(1),E(2),xi,M,nmax);
[gm,ii]=max(G(2:end)); ii=ii+1;
if gm<=1e-8, c=0; return; end
if disc(ii)<0 && T(ii)>0 && D(ii)>0, c=2; else c=1; end
end

function c=classify_ecological_state(P,E,xi,M,nmax)
[~,~,T,D,G,disc]=mode_spectrum(P,E(1),E(2),xi,M,nmax);
if T(1)>=0 || D(1)<=0, c=4; return; end
[gm,ii]=max(G(2:end)); ii=ii+1;
if gm<=1e-8, c=1; return; end
if disc(ii)<0 && T(ii)>0 && D(ii)>0, c=3; else c=2; end
end

function E=subsystem_eq(P,which,c1)
t1=P.th1l+P.th1nl; t2=P.th2l+P.th2nl;
if P.c2*P.beta<=P.mu2 || t1<=0 || t2<=0, E=[]; return; end
vc=P.mu2*P.b/(P.c2*P.beta-P.mu2);
if which==1
    umax=P.K; mu=P.mu1;
else
    if P.p>=P.r || P.q>=P.mu1, E=[]; return; end
    umax=P.K*(1-P.p/P.r); mu=P.mu1-P.q;
end
vmax=(c1*P.alpha*umax/(P.a+umax)-mu)/t1;
if vmax<=vc, E=[]; return; end
if which==1, vcap=P.r*P.a/P.alpha; else vcap=(P.r-P.p)*P.a/P.alpha; end
hi=min(vmax,vcap)-1e-8; lo=vc+1e-8; if hi<=lo, E=[]; return; end
rts=find_all_roots(@(v) subsystem_G(P,which,c1,v),lo,hi,4000);
if isempty(rts), E=[]; return; end
v=rts(1); u=subsystem_u(P,which,v); w=(P.c2*P.beta*v/(P.b+v)-P.mu2)/t2;
E=[u v w];
end

function g=subsystem_G(P,which,c1,v)
t1=P.th1l+P.th1nl; t2=P.th2l+P.th2nl;
if which==1, mu=P.mu1; else mu=P.mu1-P.q; end
u=subsystem_u(P,which,v); w=(P.c2*P.beta*v/(P.b+v)-P.mu2)/t2;
g=c1*P.alpha*u/(P.a+u)-P.beta*w/(P.b+v)-mu-t1*v;
end

function u=subsystem_u(P,which,v)
if which==1
    A=-P.r/P.K; B=P.r-P.r*P.a/P.K; C=P.r*P.a-P.alpha*v;
else
    A=-P.r/P.K; B=P.r-P.p-P.r*P.a/P.K; C=(P.r-P.p)*P.a-P.alpha*v;
end
disc=B^2-4*A*C; if disc<0, u=NaN; return; end
r1=(-B+sqrt(disc))/(2*A); r2=(-B-sqrt(disc))/(2*A); rr=[r1 r2]; rr=rr(rr>0);
if isempty(rr), u=NaN; else u=min(rr); end
end

function [a1,a2,a3]=subsystem_RH(P,which,c1,E)
u=E(1); v=E(2); w=E(3); t1=P.th1l+P.th1nl; t2=P.th2l+P.th2nl;
J11=P.r*(1-2*u/P.K)-P.alpha*P.a*v/(P.a+u)^2;
if which==2, J11=J11-P.p; mu=P.mu1-P.q; else mu=P.mu1; end
J12=-P.alpha*u/(P.a+u); J21=c1*P.alpha*P.a*v/(P.a+u)^2;
J22=c1*P.alpha*u/(P.a+u)-P.beta*P.b*w/(P.b+v)^2-mu-2*t1*v;
J23=-P.beta*v/(P.b+v); J32=P.c2*P.beta*P.b*w/(P.b+v)^2;
J33=P.c2*P.beta*v/(P.b+v)-P.mu2-2*t2*w;
a1=-(J11+J22+J33);
a2=J11*J22+J11*J33+J22*J33-J23*J32-J12*J21;
a3=-J11*(J22*J33-J23*J32)+J12*J21*J33;
end

function dy=slide_rhs_ode(~,y,P)
v=y(1); w=y(2); C=slide_coeff(P);
dy=[(C.m1-C.m2)*v-C.bt1*v^2-P.beta*v*w/(P.b+v); ...
    P.c2*P.beta*v*w/(P.b+v)-P.mu2*w-C.t2*w^2];
end

function check_first_lyapunov(P)
cH1=find_first_crossing(@(c) subsystem_hopf_scalar(P,1,c),1.18,1.68,800);
E1=subsystem_eq(P,1,cH1);
cH2=find_first_crossing(@(c) subsystem_hopf_scalar(P,2,c),2.65,3.45,800);
E2=subsystem_eq(P,2,cH2);
cHS=find_first_crossing(@(c) sliding_T0_vs_c1(P,c),1.3,1.8,800);
PS=P; PS.c1=cHS; ES=sliding_roots(PS,true); ES=ES(1,1:2).';

h=5e-4;
[w1,l11]=first_lyapunov_fd(@(y) subsystem_rhs_hom(y,P,1,cH1),E1(:),h);
[w2,l12]=first_lyapunov_fd(@(y) subsystem_rhs_hom(y,P,2,cH2),E2(:),h);
[ws,l1s]=first_lyapunov_fd(@(y) slide_rhs_ode(0,y,PS),ES,h);

fprintf('\nFirst Lyapunov coefficients (multilinear finite-difference check):\n');
fprintf('    G1: c1_H=%.10f, omega=%.8f, l1=%+.8f, u*=%.8f (virtual if u_T=%.4f)\n',cH1,w1,l11,E1(1),P.uT);
fprintf('    G2: c1_H=%.10f, omega=%.8f, l1=%+.8f, u*=%.8f (virtual if u_T=%.4f)\n',cH2,w2,l12,E2(1),P.uT);
fprintf('    sliding: c1_H=%.10f, omega=%.8f, l1=%+.8f\n',cHS,ws,l1s);
assert(l11<0 && l12<0 && l1s<0,'Unexpected first Lyapunov coefficient sign.');
assert(E1(1)>P.uT && E2(1)<P.uT,'P0 smooth-subsystem virtuality check changed.');
end

function y=subsystem_hopf_scalar(P,which,c1)
E=subsystem_eq(P,which,c1);
if isempty(E), y=NaN; return; end
[a1,a2,a3]=subsystem_RH(P,which,c1,E);
y=a1*a2-a3;
end

function f=subsystem_rhs_hom(y,P,which,c1)
u=y(1); v=y(2); w=y(3); epsv=which-1;
t1=P.th1l+P.th1nl; t2=P.th2l+P.th2nl;
f=zeros(3,1);
f(1)=P.r*u*(1-u/P.K)-P.alpha*u*v/(P.a+u)-epsv*P.p*u;
f(2)=c1*P.alpha*u*v/(P.a+u)-P.beta*v*w/(P.b+v)-P.mu1*v-t1*v^2+epsv*P.q*v;
f(3)=P.c2*P.beta*v*w/(P.b+v)-P.mu2*w-t2*w^2;
end

function [omega,l1]=first_lyapunov_fd(fun,x,h)
A=fd_jacobian(fun,x);
[V,Dm]=eig(A); ev=diag(Dm); [~,iq]=max(imag(ev));
omega=imag(ev(iq)); q=V(:,iq);
assert(omega>0,'No positive-imaginary Hopf eigenvalue found.');
[Vp,Dp]=eig(A.'); evp=diag(Dp); [~,ip]=min(abs(evp+1i*omega)); p=Vp(:,ip);
ipq=p'*q; p=p/conj(ipq); % now p''*q=1
[H3,C4]=finite_derivative_tensors(fun,x,h);
B=@(u,v) contract_B(H3,u,v);
C=@(u,v,z) contract_C(C4,u,v,z);
term=C(q,q,conj(q)) ...
    -2*B(q,A\B(q,conj(q))) ...
    +B(conj(q),(2i*omega*eye(numel(x))-A)\B(q,q));
G21=p'*term;
a1=real(G21)/2; % cubic coefficient in the original-time radial equation
l1=a1/omega;    % conventional first Lyapunov coefficient
end

function [H3,C4]=finite_derivative_tensors(fun,x,h)
n=numel(x); f0=fun(x); m=numel(f0); I=eye(n);
H3=zeros(m,n,n); C4=zeros(m,n,n,n);
for j=1:n
    ej=I(:,j);
    H3(:,j,j)=(fun(x+h*ej)-2*f0+fun(x-h*ej))/h^2;
    for k=j+1:n
        ek=I(:,k);
        z=(fun(x+h*ej+h*ek)-fun(x+h*ej-h*ek) ...
          -fun(x-h*ej+h*ek)+fun(x-h*ej-h*ek))/(4*h^2);
        H3(:,j,k)=z; H3(:,k,j)=z;
    end
end
for j=1:n
    ej=I(:,j);
    C4(:,j,j,j)=(fun(x+2*h*ej)-2*fun(x+h*ej)+2*fun(x-h*ej)-fun(x-2*h*ej))/(2*h^3);
end
for j=1:n
    ej=I(:,j);
    for k=1:n
        if k==j, continue; end
        ek=I(:,k);
        xp=x+h*ek; xm=x-h*ek;
        secp=(fun(xp+h*ej)-2*fun(xp)+fun(xp-h*ej))/h^2;
        secm=(fun(xm+h*ej)-2*fun(xm)+fun(xm-h*ej))/h^2;
        z=(secp-secm)/(2*h);
        C4(:,j,j,k)=z; C4(:,j,k,j)=z; C4(:,k,j,j)=z;
    end
end
if n>=3
    for j=1:n-2
        for k=j+1:n-1
            for ell=k+1:n
                z=zeros(m,1);
                for sj=[-1 1]
                    for sk=[-1 1]
                        for sl=[-1 1]
                            z=z+sj*sk*sl*fun(x+h*(sj*I(:,j)+sk*I(:,k)+sl*I(:,ell)));
                        end
                    end
                end
                z=z/(8*h^3);
                ids=[j k ell; j ell k; k j ell; k ell j; ell j k; ell k j];
                for a=1:6, C4(:,ids(a,1),ids(a,2),ids(a,3))=z; end
            end
        end
    end
end
end

function z=contract_B(H3,u,v)
m=size(H3,1); n=numel(u); z=zeros(m,1);
for j=1:n, for k=1:n, z=z+H3(:,j,k)*u(j)*v(k); end, end
end

function z=contract_C(C4,u,v,w)
m=size(C4,1); n=numel(u); z=zeros(m,1);
for j=1:n, for k=1:n, for ell=1:n
    z=z+C4(:,j,k,ell)*u(j)*v(k)*w(ell);
end, end, end
end

function J=fd_jacobian(fun,y)
h=1e-6; n=numel(y); J=zeros(n);
for j=1:n
    yp=y; ym=y; yp(j)=yp(j)+h; ym(j)=ym(j)-h;
    J(:,j)=(fun(yp)-fun(ym))/(2*h);
end
end

function rootsOut=find_all_roots(fun,a,b,N)
x=linspace(a,b,N); y=nan(size(x));
for i=1:N, y(i)=fun(x(i)); end
rootsOut=[];
for i=1:N-1
    if isfinite(y(i)) && isfinite(y(i+1))
        if y(i)==0
            rr=x(i);
        elseif y(i)*y(i+1)<0
            rr=fzero(fun,[x(i) x(i+1)]);
        else
            continue;
        end
        if isempty(rootsOut) || min(abs(rr-rootsOut))>1e-6, rootsOut=[rootsOut rr]; end %#ok<AGROW>
    end
end
end

function r=find_first_crossing(fun,a,b,N)
x=linspace(a,b,N); y=nan(size(x)); for i=1:N, y(i)=fun(x(i)); end
for i=1:N-1
    if isfinite(y(i)) && isfinite(y(i+1)) && y(i)*y(i+1)<=0
        r=bisect_scalar(fun,x(i),x(i+1),1e-12,120); return;
    end
end
error('No scalar crossing found in the requested interval.');
end

function r=bisect_scalar(fun,a,b,tol,maxit)
fa=fun(a); fb=fun(b);
if ~isfinite(fa)||~isfinite(fb)||fa*fb>0, error('Bisection interval does not bracket a root.'); end
for it=1:maxit
    c=0.5*(a+b); fc=fun(c);
    if abs(fc)<tol || 0.5*(b-a)<tol, r=c; return; end
    if fa*fc<=0, b=c; fb=fc; else a=c; fa=fc; end %#ok<NASGU>
end
r=0.5*(a+b);
end

function r=find_zero_from_samples(x,y)
r=NaN;
for i=1:numel(x)-1
    if isfinite(y(i)) && isfinite(y(i+1)) && y(i)*y(i+1)<=0
        r=x(i)-y(i)*(x(i+1)-x(i))/(y(i+1)-y(i)); return;
    end
end
end

function [k,mask]=spectral_grid(L,Nx)
assert(mod(Nx,2)==0,'Nx must be even for this spectral grid.');
mode=[0:Nx/2 -Nx/2+1:-1]'; k=(2*pi/L)*mode;
mask=abs(mode)<=floor(Nx/3); % applied to complete reaction transforms
end

function H=tophat_multiplier(k,M)
z=k*M; H=ones(size(k)); ii=abs(z)>1e-14; H(ii)=sin(z(ii))./z(ii);
end

function assert_inside_sliding(v,C)
margin=5e-8;
if min(v)<=C.vSminus+margin || max(v)>=C.vSplus-margin
    error('Reduced sliding PDE left the strict attracting sliding strip; full Filippov PDE is required.');
end
end

function [a,b]=enforce_nonnegative(a,b,tol)
if min(a)<-tol || min(b)<-tol
    error('Materially negative density detected. Reduce dt or refine the numerical method.');
end
a(a<0)=0; b(b<0)=0;
end

function [a,b,c]=enforce_nonnegative3(a,b,c,tol)
if min(a)<-tol || min(b)<-tol || min(c)<-tol
    error('Materially negative density detected in full PDE. Reduce dt.');
end
a(a<0)=0; b(b<0)=0; c(c<0)=0;
end

function e=relL2(a,b)
e=norm(a-b)/max(norm(b),1e-14);
end

function r=corr_manual(a,b)
a=a(:)-mean(a); b=b(:)-mean(b); denom=sqrt(max((a'*a)*(b'*b),1e-30)); r=(a'*b)/denom;
end

function prefix_panel_title(txt)
h=get(gca,'Title'); old=get(h,'String');
if iscell(old), old=strjoin(old,' '); end
set(h,'String',[txt ' ' old]);
end

function h=paper_legend(varargin)
h=legend(varargin{:});
set(h,'Box','off','Color','none');
end

function save600(name)
if exist('figures','dir')~=7, mkdir('figures'); end
out=fullfile('figures',name);
set(gcf,'PaperPositionMode','auto'); print(gcf,out,'-dpng','-r600');
fprintf('  saved %s\n',out);
end

function yline_compat(y)
xl=xlim; plot(xl,[y y],'k--','LineWidth',0.8); xlim(xl);
end

function xline_compat(x)
yl=ylim; plot([x x],yl,'k:','LineWidth',0.8); ylim(yl);
end

function cb=labeled_colorbar(labelText)
cb=colorbar;
if nargin>=1 && ~isempty(labelText)
    cb.Label.String=labelText;
    cb.Label.Interpreter='tex';
end
end

function run_turing_hopf_uT_xi_fast_R2016a_v2

clc;
rng(1,'twister');

RUN_PDE_VALIDATION = true;    % false -> only fast spectral continuation
MAKE_W_FIGURE      = false;    % optional top-predator companion figure
SAVE_DPI            = 600;

ticAll = tic;

P  = params_PTH_th();
nT = 10;

fprintf('\n============================================================\n');
fprintf('FAST TURING-HOPF ANALYSIS IN (u_T, xi)\n');
fprintf('============================================================\n');

%% 1. Homogeneous Hopf point in u_T
uH = fzero(@(u) hopf_trace_fast_th(P,u),[0.98 1.02]);
QH = P; QH.uT = uH;
EH = first_realizable_equilibrium_fast_th(QH);
vH = EH(1); wH = EH(2);
JH = jac_slide_th(QH,vH,wH);

T0 = trace(JH);
D0 = det(JH);
omega0 = sqrt(D0);

%% 2. Stationary finite-mode neutral condition at the Hopf value
xiTH = stationary_xi_at_uT_th(P,uH,nT,0.35);
assert(isfinite(xiTH),'No admissible stationary n=10 root was found at u_T,H.');

nmaxTH = certified_nmax_th(QH,vH,wH,xiTH);
[nTH,kTH,TTH,DTH,GTH,discTH] = mode_spectrum_th(QH,vH,wH,xiTH,QH.M,nmaxTH);
idxT = nT+1;

%% 3. Transversality and Hopf nondegeneracy
hu = 1e-5;
hx = 1e-5;

dT0du = (hopf_trace_fast_th(P,uH+hu)-hopf_trace_fast_th(P,uH-hu))/(2*hu);
dDndxi = (D_mode_at_fixed_equilibrium_th(QH,vH,wH,xiTH+hx,nT) ...
         -D_mode_at_fixed_equilibrium_th(QH,vH,wH,xiTH-hx,nT))/(2*hx);

Qp=P; Qp.uT=uH+hu; Ep=first_realizable_equilibrium_fast_th(Qp);
Qm=P; Qm.uT=uH-hu; Em=first_realizable_equilibrium_fast_th(Qm);
Dp=D_mode_at_fixed_equilibrium_th(Qp,Ep(1),Ep(2),xiTH,nT);
Dm=D_mode_at_fixed_equilibrium_th(Qm,Em(1),Em(2),xiTH,nT);
dDndu=(Dp-Dm)/(2*hu);

dT0dxi=0;
unfoldDet=dT0du*dDndxi-dT0dxi*dDndu;

[omegaL1,l1]=first_lyapunov_fd_th(@(y) slide_rhs_hom_th(y,QH),[vH;wH],5e-4);

maskOther=true(size(GTH));
maskOther(1)=false;
maskOther(idxT)=false;
otherIdx=find(maskOther);
[otherMargin,ii]=max(GTH(maskOther));
leadOtherMode=nTH(otherIdx(ii));

CH=slide_coeff_th(QH);
stripMargin=min(vH-CH.vSminus,CH.vSplus-vH);

fprintf('u_T,TH        = %.12f\n',uH);
fprintf('xi_TH         = %.12f\n',xiTH);
fprintf('critical mode = n_T=%d, k_T=%.12f, wavelength=%.12f\n', ...
    nT,kTH(idxT),2*pi/kTH(idxT));
fprintf('E_TH          = (v*,w*)=(%.12f, %.12f)\n',vH,wH);
fprintf('T0            = %+.6e\n',T0);
fprintf('D0            = %.12f, omega0=%.12f\n',D0,omega0);
fprintf('T_nT          = %.12f\n',TTH(idxT));
fprintf('D_nT          = %+.6e\n',DTH(idxT));
fprintf('dT0/du_T      = %+.12f\n',dT0du);
fprintf('dD_nT/dxi     = %+.12f\n',dDndxi);
fprintf('unfold det    = %+.12f\n',unfoldDet);
fprintf('Hopf l1       = %+.12f\n',l1);
fprintf('largest noncritical growth = %+.6e at n=%d\n',otherMargin,leadOtherMode);
fprintf('sliding margin = %.6e\n',stripMargin);

assert(abs(T0)<1e-7 && D0>0,'Homogeneous Hopf condition failed.');
assert(abs(DTH(idxT))<1e-7 && TTH(idxT)<0,'Stationary finite-mode condition failed.');
assert(abs(dT0du)>1e-5 && abs(dDndxi)>1e-5,'Transversality is too weak.');
assert(abs(unfoldDet)>1e-6,'Two-parameter unfolding is degenerate.');
assert(otherMargin<0,'A noncritical mode is unstable at the TH point.');
assert(stripMargin>1e-4,'TH equilibrium is too close to the sliding boundary.');
assert(abs(l1)>1e-3,'Homogeneous Hopf first Lyapunov coefficient is too small.');

%% 4. FAST continuation of D_10=0
ticSpec=tic;

uGrid=linspace(0.985,1.045,181);
xiCurve=nan(size(uGrid));
T0Curve=nan(size(uGrid));
T10Curve=nan(size(uGrid));
validEq=false(size(uGrid));
primaryTuring=false(size(uGrid));

[~,j0]=min(abs(uGrid-uH));
xiCurve(j0)=stationary_xi_at_uT_th(P,uGrid(j0),nT,xiTH);

for j=j0:numel(uGrid)
    Q=P; Q.uT=uGrid(j);
    E=first_realizable_equilibrium_soft_fast_th(Q);
    if isempty(E), continue; end
    validEq(j)=true;
    J=jac_slide_th(Q,E(1),E(2));
    T0Curve(j)=trace(J);
    if j>j0 && isfinite(xiCurve(j-1)), ref=xiCurve(j-1); else ref=xiTH; end
    xiCurve(j)=stationary_xi_at_uT_th(P,uGrid(j),nT,ref);
    if isfinite(xiCurve(j))
        [~,~,Tm,Dm,~,~]=mode_spectrum_th(Q,E(1),E(2),xiCurve(j),Q.M,max(30,nT));
        T10Curve(j)=Tm(idxT);
        primaryTuring(j)=(trace(J)<0 && det(J)>0 && Tm(idxT)<0 && abs(Dm(idxT))<1e-7);
    end
end

for j=j0-1:-1:1
    Q=P; Q.uT=uGrid(j);
    E=first_realizable_equilibrium_soft_fast_th(Q);
    if isempty(E), continue; end
    validEq(j)=true;
    J=jac_slide_th(Q,E(1),E(2));
    T0Curve(j)=trace(J);
    if isfinite(xiCurve(j+1)), ref=xiCurve(j+1); else ref=xiTH; end
    xiCurve(j)=stationary_xi_at_uT_th(P,uGrid(j),nT,ref);
    if isfinite(xiCurve(j))
        [~,~,Tm,Dm,~,~]=mode_spectrum_th(Q,E(1),E(2),xiCurve(j),Q.M,max(30,nT));
        T10Curve(j)=Tm(idxT);
        primaryTuring(j)=(trace(J)<0 && det(J)>0 && Tm(idxT)<0 && abs(Dm(idxT))<1e-7);
    end
end

specTime=toc(ticSpec);
fprintf('\nFast spectral continuation finished in %.3f s.\n',specTime);

%% 5. Transverse cuts
uCut=linspace(0.990,1.010,241);
T0Cut=nan(size(uCut));
for j=1:numel(uCut)
    T0Cut(j)=hopf_trace_fast_th(P,uCut(j));
end

xiCut=linspace(0.28,0.43,241);
D10Cut=nan(size(xiCut));
for j=1:numel(xiCut)
    D10Cut(j)=D_mode_at_fixed_equilibrium_th(QH,vH,wH,xiCut(j),nT);
end

%% 6. Four representative spectral regions
regionName={'I  Stable','II  Hopf','III  Turing','IV  H+T'};
regionUT =[1.010, 0.994, 1.010, 0.996];
regionXi =[0.320, 0.100, 0.390, 0.390];

regionT   =[1800, 6000, 2400, 12000];
regionTail=[ 600, 1200,  800, 2000];

nReg=4;
Reg=struct([]);

fprintf('\nRepresentative regions:\n');
for j=1:nReg
    Q=P; Q.uT=regionUT(j);
    E=first_realizable_equilibrium_fast_th(Q);
    nmax=certified_nmax_th(Q,E(1),E(2),regionXi(j));
    [nn,~,TT,DD,GG,disc]=mode_spectrum_th(Q,E(1),E(2),regionXi(j),Q.M,nmax);
    [maxFinite,iiF]=max(GG(2:end)); domMode=nn(iiF+1);

    Reg(j).name=regionName{j};
    Reg(j).uT=regionUT(j);
    Reg(j).xi=regionXi(j);
    Reg(j).Tfinal=regionT(j);
    Reg(j).tailWindow=regionTail(j);
    Reg(j).E=E;
    Reg(j).G0=GG(1);
    Reg(j).maxFinite=maxFinite;
    Reg(j).domMode=domMode;
    Reg(j).G10=GG(idxT);
    Reg(j).T0=TT(1);
    Reg(j).D0=DD(1);
    Reg(j).T10=TT(idxT);
    Reg(j).D10=DD(idxT);
    Reg(j).disc10=disc(idxT);

    fprintf('  %-12s: (u_T,xi)=(%.3f,%.3f), G0=%+.4e, max G_n=%+.4e at n=%d, G10=%+.4e\n', ...
        regionName{j},regionUT(j),regionXi(j),GG(1),maxFinite,domMode,GG(idxT));
end

assert(Reg(1).G0<0 && Reg(1).maxFinite<0,'Region I is not spectrally stable.');
assert(Reg(2).G0>0 && Reg(2).maxFinite<0,'Region II is not Hopf-only.');
assert(Reg(3).G0<0 && Reg(3).maxFinite>0 && Reg(3).domMode==nT, ...
    'Region III is not a Turing-dominant region.');
assert(Reg(4).G0>0 && Reg(4).G10>0 && Reg(4).domMode==nT, ...
    'Region IV does not have simultaneous Hopf and n=10 instability.');

%% 7. FIGURE 16: spectral continuation + sample points
figure('Color','w','Position',[35 35 1240 860]);

subplot(2,2,1); hold on;

validCurve=isfinite(xiCurve);
hT=plot(uGrid(validCurve),xiCurve(validCurve),'-','LineWidth',2.0);

xiLow=0.05; xiHigh=0.46;
hH=plot([uH uH],[xiLow xiHigh],'--','LineWidth',2.0);

text(uH+0.0007,xiTH+0.010,'TH','FontWeight','bold','FontSize',11);

for j=1:nReg
    text(regionUT(j),regionXi(j),roman_label_th(j), ...
        'FontWeight','bold','FontSize',12, ...
        'HorizontalAlignment','center','VerticalAlignment','middle');
end

xlabel('management threshold u_T');
ylabel('matched-total allocation \xi');
title('Turing--Hopf spectral organization in (u_T,\xi)');
xlim([uGrid(1) uGrid(end)]); ylim([xiLow xiHigh]); box on; grid off;

paper_legend([hT hH], ...
    {'$D_{10}=0$ (stationary finite-wavenumber threshold)', ...
     '$T_0=0$ (homogeneous Hopf threshold)'}, ...
    'Interpreter','latex','Location','best');
prefix_panel_title_th('(a)');

subplot(2,2,2);
plot(uCut,T0Cut,'LineWidth',1.8); hold on;
plot([uCut(1) uCut(end)],[0 0],'k--','LineWidth',0.8);
yl=ylim; plot([uH uH],yl,'k:','LineWidth',1.0);
xlabel('u_T'); ylabel('T_0');
title(sprintf('Homogeneous Hopf cut: dT_0/du_T=%.4f',dT0du));
grid off; prefix_panel_title_th('(b)');

subplot(2,2,3);
plot(xiCut,D10Cut,'LineWidth',1.8); hold on;
plot([xiCut(1) xiCut(end)],[0 0],'k--','LineWidth',0.8);
yl=ylim; plot([xiTH xiTH],yl,'k:','LineWidth',1.0);
xlabel('\xi'); ylabel('D_{10}');
title(sprintf('Mode-10 stationary cut: dD_{10}/d\\xi=%.4f',dDndxi));
grid off; prefix_panel_title_th('(c)');

subplot(2,2,4);
nShow=min(20,nmaxTH);
stem(nTH(1:nShow+1),GTH(1:nShow+1),'Marker','none','LineWidth',1.3); hold on;
plot([0 nShow],[0 0],'k--','LineWidth',0.8);
plot(0,GTH(1),'ko','MarkerFaceColor','w','MarkerSize',7,'LineWidth',1.3);
plot(nT,GTH(idxT),'ks','MarkerFaceColor','w','MarkerSize',7,'LineWidth',1.3);
xlabel('Fourier mode n'); ylabel('max Re(\lambda_n)');
title(sprintf('Spectrum at TH: n=0 and n=%d critical',nT));
grid off; prefix_panel_title_th('(d)');

save_png_dpi_th('Fig07_Turing_Hopf_uT_xi.png',SAVE_DPI);

%% 8. Export fast continuation
fid=fopen('TH_Turing_curve.csv','w');
fprintf(fid,'u_T,xi_T10,T0,T10,primary_Turing_segment\n');
for j=1:numel(uGrid)
    fprintf(fid,'%.12g,%.12g,%.12g,%.12g,%d\n', ...
        uGrid(j),xiCurve(j),T0Curve(j),T10Curve(j),primaryTuring(j));
end
fclose(fid);

%% 9. PDE validation around the four regions
if RUN_PDE_VALIDATION
    fprintf('\n============================================================\n');
    fprintf('FOUR-REGION REDUCED SLIDING-PDE VALIDATION\n');
    fprintf('============================================================\n');

    Nx=128;
    dt=0.04;
    saveEvery=50;
    epsH=2e-3;     % homogeneous perturbation
    epsT=2e-3;     % n=10 perturbation

    x=(0:Nx-1)'*P.L/Nx;

    ticPDE=tic;
    for j=1:nReg
        Q=P; Q.uT=Reg(j).uT;
        E=Reg(j).E;
        vstar=E(1); wstar=E(2);

        spatialSeed=cos(2*pi*nT*x/P.L);
        v0=vstar*(1+epsH+epsT*spatialSeed);
        w0=wstar*(1-epsH+epsT*spatialSeed);

        opt.T=Reg(j).Tfinal;
        opt.dt=dt;
        opt.Nx=Nx;
        opt.saveEvery=saveEvery;
        opt.enforceSliding=true;
        opt.saveFields=true;

        fprintf('Running %s: u_T=%.3f, xi=%.3f, T=%.0f ...\n', ...
            Reg(j).name,Reg(j).uT,Reg(j).xi,opt.T);

        S=simulate_sliding_pde_fast_th(Q,v0,w0,Reg(j).xi,Q.M,opt,nT);
        Reg(j).S=S;

        Reg(j).meanVdev=(S.meanV-vstar)/vstar;
        Reg(j).meanWdev=(S.meanW-wstar)/wstar;
        Reg(j).A10Vrel=S.AmodeV/vstar;
        Reg(j).A10Wrel=S.AmodeW/wstar;

        Mlate=late_window_metrics_th(S.tSave,Reg(j).meanVdev,Reg(j).A10Vrel, ...
            Reg(j).tailWindow);
        Reg(j).lateMeanAmp1=Mlate.meanAmp1;
        Reg(j).lateMeanAmp2=Mlate.meanAmp2;
        Reg(j).lateMeanAmpRelChange=Mlate.meanAmpRelChange;
        Reg(j).lateA10Mean1=Mlate.A10Mean1;
        Reg(j).lateA10Mean2=Mlate.A10Mean2;
        Reg(j).lateA10RelChange=Mlate.A10RelChange;
        Reg(j).latePeriod=Mlate.periodMean;
        Reg(j).latePeriodCV=Mlate.periodCV;

        fprintf('  final mean-v deviation=%+.4e, A10(v)/v*=%.4e; ', ...
            Reg(j).meanVdev(end),Reg(j).A10Vrel(end));
        fprintf('final mean-w deviation=%+.4e, A10(w)/w*=%.4e\n', ...
            Reg(j).meanWdev(end),Reg(j).A10Wrel(end));
        fprintf(['  late-window check: mean-oscillation amp %.4e -> %.4e ' ...
            '(relative change %.3f); A10 mean %.4e -> %.4e ' ...
            '(relative change %.3f)\n'], ...
            Reg(j).lateMeanAmp1,Reg(j).lateMeanAmp2, ...
            Reg(j).lateMeanAmpRelChange,Reg(j).lateA10Mean1, ...
            Reg(j).lateA10Mean2,Reg(j).lateA10RelChange);
        if isfinite(Reg(j).latePeriod)
            fprintf('  estimated late-time period = %.6f, period CV = %.4f\n', ...
                Reg(j).latePeriod,Reg(j).latePeriodCV);
        end
    end
    pdeTime=toc(ticPDE);
    fprintf('Four PDE validations finished in %.3f s.\n',pdeTime);

%% 10. FIGURE 17: main v response

figure('Color','w','Position',[10 20 1560 780]);

reg4MidWindow  = [4000 6000];
reg4LateWindow = [10000 12000];

for j=1:nReg
    S=Reg(j).S;
    vstar=Reg(j).E(1);

    %% TOP ROW: spatio-temporal heatmaps
    subplot(2,4,j);

    if j~=4
        tStart=max(S.tSave(1),S.tSave(end)-Reg(j).tailWindow);
        keepTail=S.tSave>=tStart;

        VtotTail=bsxfun(@minus,S.vSave(keepTail,:),vstar)/vstar;

        imagesc(x,S.tSave(keepTail),VtotTail);
        axis xy;

        vlim=max(5e-3,max(abs(VtotTail(:))));
        caxis([-vlim vlim]);
        labeled_colorbar_th('(v-v^*)/v^*');

        xlabel('x');
        if j==1
            ylabel('t');
        end

        if j==1
            ttl='I: stable';
        elseif j==2
            ttl='II: homogeneous periodic';
        else
            ttl='III: stationary spatial pattern';
        end

        title(ttl);

    else

        keepMid = ...
            S.tSave>=reg4MidWindow(1) & ...
            S.tSave<=reg4MidWindow(2);

        keepLate = ...
            S.tSave>=reg4LateWindow(1) & ...
            S.tSave<=reg4LateWindow(2);

        Vmid=bsxfun(@minus,S.vSave(keepMid,:),vstar)/vstar;
        Vlate=bsxfun(@minus,S.vSave(keepLate,:),vstar)/vstar;

        nMid=size(Vmid,1);
        nLate=size(Vlate,1);

        gapRows=max(250,round(0.25*min(nMid,nLate)));

        Vshow=[ ...
            Vmid; ...
            nan(gapRows,size(Vmid,2)); ...
            Vlate ...
            ];

        yshow=1:size(Vshow,1);

        imagesc(x,yshow,Vshow);
        axis xy;

        vv=[Vmid(:);Vlate(:)];
        vlim=max(5e-3,max(abs(vv)));
        caxis([-vlim vlim]);
        labeled_colorbar_th('(v-v^*)/v^*');

        xlabel('x');
        ylabel('t');

        lateStart=nMid+gapRows+1;

        yTicks=[ ...
            1, ...
            nMid, ...
            lateStart, ...
            lateStart+nLate-1 ...
            ];

        yTickLabels={ ...
            sprintf('%.0f',reg4MidWindow(1)), ...
            sprintf('%.0f',reg4MidWindow(2)), ...
            sprintf('%.0f',reg4LateWindow(1)), ...
            sprintf('%.0f',reg4LateWindow(2)) ...
            };

        set(gca, ...
            'YTick',yTicks, ...
            'YTickLabel',yTickLabels, ...
            'FontSize',9);

        hold on;

        yBreak=nMid+gapRows/2;
        plot([x(1) x(end)], ...
             [yBreak yBreak], ...
             'w--','LineWidth',1.5);

        xBreak=x(1)-0.045*(x(end)-x(1));
        text(xBreak,yBreak,'//', ...
            'FontSize',11, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'Clipping','off');

        title('nonuniform oscillatory \rightarrow stationary spatial pattern');
    end

    prefix_panel_title_th(sprintf('(%c)','a'+j-1));

    %% BOTTOM ROW: full-time modal diagnostics
    subplot(2,4,4+j);

    hm=plot(S.tSave,Reg(j).meanVdev,'LineWidth',1.3);
    hold on;

    ha=plot(S.tSave,Reg(j).A10Vrel,'--','LineWidth',1.5);

    plot([S.tSave(1) S.tSave(end)],[0 0],'k:','LineWidth',0.7);

    xlabel('t');
    if j==1
        ylabel('normalized response');
    end

    if j==1
        title('I: modal diagnostics');
    elseif j==2
        title('II: modal diagnostics');
    elseif j==3
        title('III: modal diagnostics');
    else
        title('IV: modal diagnostics');
    end

    paper_legend([hm ha], ...
        {'$(\bar{v}-v^*)/v^*$','$A_{10}^{v}/v^*$'}, ...
        'Interpreter','latex','Location','best');

    grid off;

    if j==4
        xlim([0 12000]);
        set(gca,'XTick',0:2000:12000);
    end

    prefix_panel_title_th(sprintf('(%c)','e'+j-1));
end

colormap(parula(256));
save_png_dpi_th('Fig08_TH_four_regimes_v.png',SAVE_DPI);

    %% 11. Optional w-response diagnostic -- same terminal-window design
    if MAKE_W_FIGURE
        figure('Color','w','Position',[10 20 1560 780]);
        for j=1:nReg
            S=Reg(j).S;
            wstar=Reg(j).E(2);

            tStart=max(S.tSave(1),S.tSave(end)-Reg(j).tailWindow);
            keepTail=S.tSave>=tStart;
            WtotTail=bsxfun(@minus,S.wSave(keepTail,:),wstar)/wstar;

            subplot(2,4,j);
            imagesc(x,S.tSave(keepTail),WtotTail); axis xy;
            wlim=max(5e-3,max(abs(WtotTail(:))));
            caxis([-wlim wlim]); labeled_colorbar_th('(w-w^*)/w^*');
            xlabel('x');
            if j==1, ylabel('t'); end

            if j==1
                ttl='I: stable';
            elseif j==2
                ttl='II: homogeneous periodic';
            elseif j==3
                ttl='III: stationary spatial pattern';
            else
                ttl='IV: nonuniform oscillatory regime';
            end
            title(ttl);
            prefix_panel_title_th(sprintf('(%c)','a'+j-1));

            subplot(2,4,4+j);
            hm=plot(S.tSave,Reg(j).meanWdev,'LineWidth',1.3); hold on;
            ha=plot(S.tSave,Reg(j).A10Wrel,'--','LineWidth',1.5);
            plot([S.tSave(1) S.tSave(end)],[0 0],'k:','LineWidth',0.7);
            xlabel('t');
            if j==1, ylabel('normalized response'); end
            title([Reg(j).name ': top-predator response']);
            paper_legend([hm ha],{'$(\bar{w}-w^*)/w^*$','$A_{10}^{w}/w^*$'}, ...
                'Interpreter','latex','Location','best');
            grid off;
            prefix_panel_title_th(sprintf('(%c)','e'+j-1));
        end
        colormap(parula(256));
        save_png_dpi_th('diagnostic_TH_four_regimes_w.png',SAVE_DPI);
    end

    %% 12. Region summary CSV
    fid=fopen('TH_region_summary.csv','w');
    fprintf(fid,['region,u_T,xi,Tfinal,vstar,wstar,G0,maxFinite,dominantMode,G10,' ...
        'finalMeanVdev,finalA10Vrel,finalMeanWdev,finalA10Wrel,' ...
        'lateMeanAmp1,lateMeanAmp2,lateMeanAmpRelChange,' ...
        'lateA10Mean1,lateA10Mean2,lateA10RelChange,latePeriod,latePeriodCV\n']);
    for j=1:nReg
        fprintf(fid,['%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%d,%.12g,' ...
            '%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n'], ...
            j,Reg(j).uT,Reg(j).xi,Reg(j).Tfinal,Reg(j).E(1),Reg(j).E(2), ...
            Reg(j).G0,Reg(j).maxFinite,Reg(j).domMode,Reg(j).G10, ...
            Reg(j).meanVdev(end),Reg(j).A10Vrel(end), ...
            Reg(j).meanWdev(end),Reg(j).A10Wrel(end), ...
            Reg(j).lateMeanAmp1,Reg(j).lateMeanAmp2,Reg(j).lateMeanAmpRelChange, ...
            Reg(j).lateA10Mean1,Reg(j).lateA10Mean2,Reg(j).lateA10RelChange, ...
            Reg(j).latePeriod,Reg(j).latePeriodCV);
    end
    fclose(fid);
else
    pdeTime=NaN;
    fprintf('\nRUN_PDE_VALIDATION=false: skipped Fig08/diagnostic and PDE runs.\n');
end

%% 13. Manuscript-ready text summary
fid=fopen('TH_summary.txt','w');
fprintf(fid,'Fast (u_T,xi) Turing-Hopf spectral analysis\n');
fprintf(fid,'u_T_TH = %.12f\n',uH);
fprintf(fid,'xi_TH = %.12f\n',xiTH);
fprintf(fid,'n_T = %d\n',nT);
fprintf(fid,'k_T = %.12f\n',kTH(idxT));
fprintf(fid,'wavelength = %.12f\n',2*pi/kTH(idxT));
fprintf(fid,'v_TH = %.12f\n',vH);
fprintf(fid,'w_TH = %.12f\n',wH);
fprintf(fid,'T0 = %.12e\n',T0);
fprintf(fid,'D0 = %.12f\n',D0);
fprintf(fid,'omega0 = %.12f\n',omega0);
fprintf(fid,'T_nT = %.12f\n',TTH(idxT));
fprintf(fid,'D_nT = %.12e\n',DTH(idxT));
fprintf(fid,'dT0_duT = %.12f\n',dT0du);
fprintf(fid,'dD_nT_dxi = %.12f\n',dDndxi);
fprintf(fid,'dD_nT_duT = %.12f\n',dDndu);
fprintf(fid,'unfolding_determinant = %.12f\n',unfoldDet);
fprintf(fid,'Hopf_l1 = %.12f\n',l1);
fprintf(fid,'largest_noncritical_growth = %.12e at n=%d\n',otherMargin,leadOtherMode);
fprintf(fid,'spectral_continuation_runtime_seconds = %.6f\n',specTime);
if RUN_PDE_VALIDATION
    fprintf(fid,'four_region_PDE_runtime_seconds = %.6f\n',pdeTime);
    fprintf(fid,'Region_IV_Tfinal = %.6f\n',Reg(4).Tfinal);
    fprintf(fid,'Region_IV_tail_window = %.6f\n',Reg(4).tailWindow);
    fprintf(fid,'Region_IV_lateMeanAmp1 = %.12e\n',Reg(4).lateMeanAmp1);
    fprintf(fid,'Region_IV_lateMeanAmp2 = %.12e\n',Reg(4).lateMeanAmp2);
    fprintf(fid,'Region_IV_lateMeanAmpRelChange = %.12e\n',Reg(4).lateMeanAmpRelChange);
    fprintf(fid,'Region_IV_lateA10Mean1 = %.12e\n',Reg(4).lateA10Mean1);
    fprintf(fid,'Region_IV_lateA10Mean2 = %.12e\n',Reg(4).lateA10Mean2);
    fprintf(fid,'Region_IV_lateA10RelChange = %.12e\n',Reg(4).lateA10RelChange);
    fprintf(fid,'Region_IV_latePeriod = %.12e\n',Reg(4).latePeriod);
    fprintf(fid,'Region_IV_latePeriodCV = %.12e\n',Reg(4).latePeriodCV);
end
fclose(fid);

fprintf('\n============================================================\n');
fprintf('DONE\n');
fprintf('============================================================\n');
fprintf('Fig07: spectral continuation and TH diagnostics\n');
if RUN_PDE_VALIDATION
    fprintf('Fig08: v response in the four spectral regions\n');
    if MAKE_W_FIGURE
        fprintf('diagnostic_TH_four_regimes_w: optional top-predator diagnostic\n');
    end
end
fprintf('Total runtime: %.3f s\n',toc(ticAll));
end

function P=params_PTH_th()
P.r=1; P.K=2; P.alpha=1; P.a=1; P.c1=1.235;
P.beta=0.515; P.b=0.135237937575293; P.c2=0.443;
P.mu1=0.2; P.mu2=0.0332;
P.th1l=0.457; P.th1nl=0;
P.th2l=0.485; P.th2nl=0;
P.d1=0.1; P.d2=0.16; P.d3=0.51;
P.p=0.5; P.q=0; P.uT=1; P.M=4; P.L=100;
end

function E=sliding_roots_fast_th(P,requireRealizable)
C=slide_coeff_th(P);
if P.c2*P.beta<=P.mu2 || C.m1<=C.m2 || C.bt1<=0 || C.t2<=0
    E=[]; return;
end

A=C.m1-C.m2;
b=P.b;

coef=[ ...
    -C.bt1, ...
    A-2*C.bt1*b, ...
    2*A*b-C.bt1*b^2-(P.beta/C.t2)*(P.c2*P.beta-P.mu2), ...
    A*b^2+(P.beta/C.t2)*P.mu2*b];

rr=roots(coef);
vc=P.mu2*P.b/(P.c2*P.beta-P.mu2);
vmax=A/C.bt1;

Etmp=zeros(3,5); m=0;
for j=1:numel(rr)
    if abs(imag(rr(j)))>1e-8, continue; end
    v=real(rr(j));
    if ~(v>vc && v<vmax), continue; end
    w=w_of_v_th(P,v);
    if ~(w>0), continue; end
    J=jac_slide_th(P,v,w);
    realized=(v>C.vSminus && v<C.vSplus);
    m=m+1;
    Etmp(m,:)=[v,w,trace(J),det(J),realized];
end
E=Etmp(1:m,:);
if ~isempty(E), E=sortrows(E,1); end
if requireRealizable && ~isempty(E), E=E(E(:,5)>0.5,:); end
end

function E=first_realizable_equilibrium_fast_th(P)
Eall=sliding_roots_fast_th(P,true);
assert(~isempty(Eall),'No realizable positive sliding equilibrium.');
E=Eall(1,:);
end

function E=first_realizable_equilibrium_soft_fast_th(P)
Eall=sliding_roots_fast_th(P,true);
if isempty(Eall), E=[]; else E=Eall(1,:); end
end

function xi=stationary_xi_at_uT_th(P,uT,nT,xiRef)
Q=P; Q.uT=uT;
E=first_realizable_equilibrium_soft_fast_th(Q);
if isempty(E), xi=NaN; return; end

cand=stationary_xi_candidates_th(Q,E(1),E(2),nT);
if isempty(cand), xi=NaN; return; end

keep=false(size(cand));
for j=1:numel(cand)
    [~,~,T,D,~,~]=mode_spectrum_th(Q,E(1),E(2),cand(j),Q.M,max(30,nT));
    keep(j)=(T(nT+1)<0 && abs(D(nT+1))<1e-7);
end
cand=cand(keep);
if isempty(cand), xi=NaN; return; end

[~,ii]=min(abs(cand-xiRef));
xi=cand(ii);
end

function cand=stationary_xi_candidates_th(P,v,w,nT)
C=slide_coeff_th(P);
J=jac_slide_th(P,v,w);

k=2*pi*nT/P.L;
H=tophat_multiplier_th(k,P.M);
delta=1-H;

A0=J(1,1)-P.d2*k^2;
B0=J(2,2)-P.d3*k^2;
aXi=C.bt1*v*delta;
bXi=C.t2*w*delta;

c2=aXi*bXi;
c1=A0*bXi+B0*aXi;
c0=A0*B0-J(1,2)*J(2,1);

if abs(c2)>1e-14
    rr=roots([c2 c1 c0]);
elseif abs(c1)>1e-14
    rr=-c0/c1;
else
    cand=[];
    return;
end

cand=[];
for j=1:numel(rr)
    if abs(imag(rr(j)))<1e-9
        x=real(rr(j));
        if x>=0 && x<=1
            cand(end+1)=x; %#ok<AGROW>
        end
    end
end
cand=sort(cand);
end

function y=D_mode_at_fixed_equilibrium_th(P,v,w,xi,nT)
[~,~,~,D,~,~]=mode_spectrum_th(P,v,w,xi,P.M,max(30,nT));
y=D(nT+1);
end

function y=hopf_trace_fast_th(P,uT)
Q=P; Q.uT=uT;
E=first_realizable_equilibrium_soft_fast_th(Q);
if isempty(E), y=NaN; return; end
J=jac_slide_th(Q,E(1),E(2));
y=trace(J);
end

function C=slide_coeff_th(P)
C.m1=P.c1*P.alpha*P.uT/(P.a+P.uT)+P.q*P.r*(P.K-P.uT)/(P.p*P.K);
C.m2=P.mu1;
C.controlLocal=P.q*P.alpha/(P.p*(P.a+P.uT));
C.bt1local=P.th1l+C.controlLocal;
C.bt1=C.bt1local+P.th1nl;
C.t2=P.th2l+P.th2nl;
C.vSplus=P.r*(P.K-P.uT)*(P.a+P.uT)/(P.alpha*P.K);
vmin=(P.r*(P.K-P.uT)-P.p*P.K)*(P.a+P.uT)/(P.alpha*P.K);
C.vmin=vmin;
C.vSminus=max(0,vmin);
end

function S=competition_split_th(P,xi)
C=slide_coeff_th(P);
assert(xi>=0 && xi<=1,'xi must lie in [0,1].');
S.th1nl=xi*C.bt1;
S.bt1local=(1-xi)*C.bt1;
S.th2nl=xi*C.t2;
S.th2local=(1-xi)*C.t2;
S.intrinsicTh1local=S.bt1local-C.controlLocal;
if S.intrinsicTh1local < -1e-12
    error('Matched-total xi implies negative intrinsic local competition.');
end
end

function w=w_of_v_th(P,v)
C=slide_coeff_th(P);
w=(P.c2*P.beta*v/(P.b+v)-P.mu2)/C.t2;
end

function J=jac_slide_th(P,v,w)
C=slide_coeff_th(P);
J11=(C.m1-C.m2)-2*C.bt1*v-P.beta*P.b*w/(P.b+v)^2;
J12=-P.beta*v/(P.b+v);
J21=P.c2*P.beta*P.b*w/(P.b+v)^2;
J22=P.c2*P.beta*v/(P.b+v)-P.mu2-2*C.t2*w;
J=[J11 J12; J21 J22];
end

function [n,k,T,D,G,disc]=mode_spectrum_th(P,v,w,xi,M,nmax)
C=slide_coeff_th(P);
J=jac_slide_th(P,v,w);
split=competition_split_th(P,xi);

n=(0:nmax)';
k=2*pi*n/P.L;
H=tophat_multiplier_th(k,M);
delta=1-H;

A=J(1,1)+split.th1nl*v.*delta-P.d2*k.^2;
B=J(2,2)+split.th2nl*w.*delta-P.d3*k.^2;
T=A+B;
D=A.*B-J(1,2)*J(2,1);
disc=T.^2-4*D;

G=zeros(size(T));
realMask=disc>=0;
G(realMask)=0.5*(T(realMask)+sqrt(max(disc(realMask),0)));
G(~realMask)=0.5*T(~realMask);
end

function nmax=certified_nmax_th(P,v,w,xi)
C=slide_coeff_th(P);
J=jac_slide_th(P,v,w);
split=competition_split_th(P,xi);

A0=J(1,1)+2*split.th1nl*v;
B0=J(2,2)+2*split.th2nl*w;
k2=max([max(A0,0)/P.d2, max(B0,0)/P.d3, 0]);
ncrit=P.L*sqrt(k2)/(2*pi);
nmax=max(30,ceil(ncrit)+8);
end

function H=tophat_multiplier_th(k,M)
z=k*M;
H=ones(size(k));
ii=abs(z)>1e-14;
H(ii)=sin(z(ii))./z(ii);
end

function S=simulate_sliding_pde_fast_th(P,v,w,xi,M,opt,nT)
Nx=opt.Nx;
dt=opt.dt;
nSteps=max(1,round(opt.T/dt));
dt=opt.T/nSteps;

[kk,mask]=spectral_grid_th(P.L,Nx);
H=tophat_multiplier_th(kk,M);
C=slide_coeff_th(P);
split=competition_split_th(P,xi);

denV=1+dt*P.d2*kk.^2;
denW=1+dt*P.d3*kk.^2;

enforce=false;
if isfield(opt,'enforceSliding'), enforce=opt.enforceSliding; end
storeFields=false;
if isfield(opt,'saveFields'), storeFields=opt.saveFields; end

saveEvery=max(1,opt.saveEvery);
progressStep=max(1,floor(nSteps/4));
nSave=floor(nSteps/saveEvery)+2;

ts=zeros(nSave,1);
meanV=zeros(nSave,1);
meanW=zeros(nSave,1);
AmodeV=zeros(nSave,1);
AmodeW=zeros(nSave,1);

if storeFields
    Vsave=zeros(nSave,Nx);
    Wsave=zeros(nSave,Nx);
end

is=1;
ts(is)=0;
meanV(is)=mean(v);
meanW(is)=mean(w);
AmodeV(is)=mode_amplitude_th(v,nT);
AmodeW(is)=mode_amplitude_th(w,nT);
if storeFields
    Vsave(is,:)=v';
    Wsave(is,:)=w';
end
if enforce, assert_inside_sliding_th(v,C); end

for it=1:nSteps
    vh0=fft(v);
    wh0=fft(w);

    Kv=real(ifft(H.*vh0));
    Kw=real(ifft(H.*wh0));

    Rv=(C.m1-C.m2).*v ...
        -split.bt1local.*v.^2 ...
        -split.th1nl.*v.*Kv ...
        -P.beta.*v.*w./(P.b+v);

    Rw=P.c2*P.beta.*v.*w./(P.b+v) ...
        -P.mu2.*w ...
        -split.th2local.*w.^2 ...
        -split.th2nl.*w.*Kw;

    Rvh=fft(Rv);
    Rwh=fft(Rw);
    Rvh(~mask)=0;
    Rwh(~mask)=0;

    vn=real(ifft((vh0+dt*Rvh)./denV));
    wn=real(ifft((wh0+dt*Rwh)./denW));

    [v,w]=enforce_nonnegative_th(vn,wn,1e-7);
    if enforce, assert_inside_sliding_th(v,C); end
    if mod(it,progressStep)==0 || it==nSteps
        fprintf('    integration %3.0f%% (t=%.0f/%.0f)\n',100*it/nSteps,it*dt,opt.T);
    end

    if mod(it,saveEvery)==0 || it==nSteps
        is=is+1;
        ts(is)=it*dt;
        meanV(is)=mean(v);
        meanW(is)=mean(w);
        AmodeV(is)=mode_amplitude_th(v,nT);
        AmodeW(is)=mode_amplitude_th(w,nT);
        if storeFields
            Vsave(is,:)=v';
            Wsave(is,:)=w';
        end
    end
end

S.vFinal=v;
S.wFinal=w;
S.tSave=ts(1:is);
S.meanV=meanV(1:is);
S.meanW=meanW(1:is);
S.AmodeV=AmodeV(1:is);
S.AmodeW=AmodeW(1:is);

if storeFields
    S.vSave=Vsave(1:is,:);
    S.wSave=Wsave(1:is,:);
else
    S.vSave=[];
    S.wSave=[];
end
end

function A=mode_amplitude_th(y,n)
N=numel(y);
yy=y-mean(y);
F=fft(yy)/N;
A=2*abs(F(n+1));
end

function [k,mask]=spectral_grid_th(L,Nx)
assert(mod(Nx,2)==0,'Nx must be even.');
mode=[0:Nx/2 -Nx/2+1:-1]';
k=(2*pi/L)*mode;
mask=abs(mode)<=floor(Nx/3); % applied to complete reaction transforms
end

function assert_inside_sliding_th(v,C)
margin=5e-8;
if min(v)<=C.vSminus+margin || max(v)>=C.vSplus-margin
    error(['Reduced sliding PDE left the strict attracting sliding strip. ' ...
        'Use the full Filippov PDE for this parameter/state.']);
end
end

function [a,b]=enforce_nonnegative_th(a,b,tol)
if min(a)<-tol || min(b)<-tol
    error('Materially negative density detected. Reduce dt.');
end
a(a<0)=0;
b(b<0)=0;
end

function f=slide_rhs_hom_th(y,P)
v=y(1);
w=y(2);
C=slide_coeff_th(P);
f=[(C.m1-C.m2)*v-C.bt1*v^2-P.beta*v*w/(P.b+v); ...
   P.c2*P.beta*v*w/(P.b+v)-P.mu2*w-C.t2*w^2];
end

function [omega,l1]=first_lyapunov_fd_th(fun,x,h)
A=fd_jacobian_th(fun,x);
[V,Dm]=eig(A);
ev=diag(Dm);
[~,iq]=max(imag(ev));
omega=imag(ev(iq));
q=V(:,iq);
assert(omega>0,'No positive-imaginary Hopf eigenvalue found.');

[Vp,Dp]=eig(A.');
evp=diag(Dp);
[~,ip]=min(abs(evp+1i*omega));
p=Vp(:,ip);
ipq=p'*q;
p=p/conj(ipq);

[H3,C4]=finite_derivative_tensors_th(fun,x,h);
B=@(u,v) contract_B_th(H3,u,v);
C=@(u,v,z) contract_C_th(C4,u,v,z);

term=C(q,q,conj(q)) ...
    -2*B(q,A\B(q,conj(q))) ...
    +B(conj(q),(2i*omega*eye(numel(x))-A)\B(q,q));

G21=p'*term;
a1=real(G21)/2; % cubic coefficient in the original-time radial equation
l1=a1/omega;    % conventional first Lyapunov coefficient
end

function J=fd_jacobian_th(fun,x)
h=1e-6;
n=numel(x);
f0=fun(x);
m=numel(f0);
J=zeros(m,n);
I=eye(n);
for j=1:n
    J(:,j)=(fun(x+h*I(:,j))-fun(x-h*I(:,j)))/(2*h);
end
end

function [H3,C4]=finite_derivative_tensors_th(fun,x,h)
n=numel(x);
f0=fun(x);
m=numel(f0);
I=eye(n);
H3=zeros(m,n,n);
C4=zeros(m,n,n,n);

for j=1:n
    ej=I(:,j);
    H3(:,j,j)=(fun(x+h*ej)-2*f0+fun(x-h*ej))/h^2;
    for k=j+1:n
        ek=I(:,k);
        z=(fun(x+h*ej+h*ek)-fun(x+h*ej-h*ek) ...
          -fun(x-h*ej+h*ek)+fun(x-h*ej-h*ek))/(4*h^2);
        H3(:,j,k)=z;
        H3(:,k,j)=z;
    end
end

for j=1:n
    ej=I(:,j);
    C4(:,j,j,j)=(fun(x+2*h*ej)-2*fun(x+h*ej) ...
        +2*fun(x-h*ej)-fun(x-2*h*ej))/(2*h^3);
end

for j=1:n
    ej=I(:,j);
    for k=1:n
        if k==j, continue; end
        ek=I(:,k);
        xp=x+h*ek;
        xm=x-h*ek;
        secp=(fun(xp+h*ej)-2*fun(xp)+fun(xp-h*ej))/h^2;
        secm=(fun(xm+h*ej)-2*fun(xm)+fun(xm-h*ej))/h^2;
        z=(secp-secm)/(2*h);
        C4(:,j,j,k)=z;
        C4(:,j,k,j)=z;
        C4(:,k,j,j)=z;
    end
end
end

function z=contract_B_th(H3,u,v)
m=size(H3,1);
n=numel(u);
z=zeros(m,1);
for j=1:n
    for k=1:n
        z=z+H3(:,j,k)*u(j)*v(k);
    end
end
end

function z=contract_C_th(C4,u,v,w)
m=size(C4,1);
n=numel(u);
z=zeros(m,1);
for j=1:n
    for k=1:n
        for ell=1:n
            z=z+C4(:,j,k,ell)*u(j)*v(k)*w(ell);
        end
    end
end
end

function M=late_window_metrics_th(t,yMean,A10,tailWindow)

t0=max(t(1),t(end)-tailWindow);
idx=find(t>=t0);

M.meanAmp1=NaN; M.meanAmp2=NaN; M.meanAmpRelChange=NaN;
M.A10Mean1=NaN; M.A10Mean2=NaN; M.A10RelChange=NaN;
M.periodMean=NaN; M.periodCV=NaN;

if numel(idx)<8, return; end

mid=floor(numel(idx)/2);
i1=idx(1:mid);
i2=idx(mid+1:end);

M.meanAmp1=0.5*(max(yMean(i1))-min(yMean(i1)));
M.meanAmp2=0.5*(max(yMean(i2))-min(yMean(i2)));
M.meanAmpRelChange=abs(M.meanAmp2-M.meanAmp1)/max([abs(M.meanAmp2),abs(M.meanAmp1),1e-12]);

M.A10Mean1=mean(A10(i1));
M.A10Mean2=mean(A10(i2));
M.A10RelChange=abs(M.A10Mean2-M.A10Mean1)/max([abs(M.A10Mean2),abs(M.A10Mean1),1e-12]);

tt=t(i2);
yy=yMean(i2);
pk=find(yy(2:end-1)>yy(1:end-2) & yy(2:end-1)>=yy(3:end))+1;

if M.meanAmp2>1e-5 && numel(pk)>=4
    periods=diff(tt(pk));
    M.periodMean=mean(periods);
    if M.periodMean>0
        M.periodCV=std(periods)/M.periodMean;
    end
end
end

function plot_segments_th(x,y,mask,lineSpec,varargin)
mask=mask & isfinite(x) & isfinite(y);
idx=find(mask);
if isempty(idx), return; end
breaks=[1 find(diff(idx)>1)+1 numel(idx)+1];
for b=1:numel(breaks)-1
    jj=idx(breaks(b):breaks(b+1)-1);
    plot(x(jj),y(jj),lineSpec,varargin{:});
end
end

function s=roman_label_th(j)
lab={'I','II','III','IV'};
s=lab{j};
end

function prefix_panel_title_th(prefix)
t=get(gca,'Title');
old=get(t,'String');
set(t,'String',[prefix '  ' old]);
end

function save_png_dpi_th(name,dpi)
if exist('figures','dir')~=7, mkdir('figures'); end
out=fullfile('figures',name);
set(gcf,'PaperPositionMode','auto');
print(gcf,out,'-dpng',sprintf('-r%d',dpi));
end

function cb=labeled_colorbar_th(labelText)
cb=colorbar;
cb.Label.String=labelText;
cb.Label.Interpreter='tex';
end
