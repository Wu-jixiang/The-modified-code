R=computePaper('final');
R.render=@showPaperFigures;
R.acceptance.plotOK=all([R.acceptance.graphics.ok])&&numel(findall(groot,'Tag','BereaFinal','Type','figure'))==9;
R.acceptance.checklist.Graphics=R.acceptance.plotOK;
fprintf('Windows %d axes %d legends %d logX %d logY %d graphics %d\n',numel(R.figureMeta),sum([R.acceptance.graphics.axes]),sum([R.acceptance.graphics.legends]),sum([R.acceptance.graphics.frequencyAxes]),sum([R.acceptance.graphics.logAttenuation]),R.acceptance.plotOK)

function R=computePaper(plotMode)
start=tic;c=config();c.plotMode=plotMode;[rock,obs]=bereaInputs();c=referenceGeometry(c,rock);
R.config=c;raw=rock;R.originalRock=raw;
R.validation.baseline=baseline(c,raw);
[rock,map]=pressureTable(raw,c);R.rock=rock;R.pressureAudit=map;R.experimentalData.Berea=obs;
R.experimentalData.Han30=[5 .1927 3730 2230;10 .1917 3860 2350;20 .1905 3980 2450;30 .1895 4040 2500;40 .1887 4080 2540];
R.experimentalData.HanID=30;
R.parameterSources=["10.1190/1.3509782";"10.1190/1.1442062";"10.1029/2018JB015918";"PRL 117 114504";"PRL 120 054501";"Biot 1956";"ITTC 7.5-02-01-03";"NIST TN2279"];
R.validation.benchmark=benchmarks(c,raw);
[B,cal]=backgroundInputs(rock,c);R.geometry=B;R.calibration=cal;
T=permeabilityAudit(c,B);h=[B.h]';vf=h/c.H;
T.slit_mD=h.^2/12/9.869233e-16;T.normal_mD=1./((1-vf)./T.Matrix_mD+vf./T.slit_mD);
R.permeabilityAudit=T;
conf=[20 20 20 5 40]*1e6;mode=[1 -1 0 1 1];names=["center","edge","uniform","center","center"];
for j=1:10
 i=mod(j-1,5)+1;fl=1+(j>5);idx=map.ix(map.conf==conf(i)&map.fluid==fl);r=B(idx);F=c.fluid(fl);g=geometry(c,r);
 R.cases(j)=struct('fluid',fl,'mode',mode(i),'index',idx,'name',names(i),'P',r.P,'pore',F.p0,'conf',conf(i));
end
R.parameters=struct2table(R.cases);R.audit=numericalAudit();
R.sources=struct('inputs',R.parameterSources,'pressure',map,'Han',"Han 1986 Appendix A, row 30, differential MPa, km/s to m/s, rho 2310 kg/m3, clay 0.09",...
 'Gurevich',"2010 Fig.4 digitized, p.6 gas 11e-5 Pa s, contact aspect h0/(2a)=0.01, reproduction input2010",...
 'viscosity',[c.fluid(2).classic.eta c.fluid(2).etaA c.fluid(2).etaB],'sampleMatch',NaN,'missingFields',["contactEvolution","meanPoreStress","thermalResistance","prestressHistory","pairedVelocities"]);
R.sources.conventions="SI, exp(i omega t), peak amplitudes, absolute confining and pore pressure";
R.sources.geometry=[c.L c.H c.hMicro c.hRef c.matrixPerm c.fracturePermeabilityShare];
R.sources.geometryLabels=["length_m","height_m","microOpening_m","referenceOpening_m","matrix_m2","referenceSlitShare"];
R.sources.channels=struct('relativeFlux',true,'thermalWall',"isothermal",'movingSlitMetric',true,'darcyReference',"fixed",'meanGeometry',false,'meanHeatEquation',false,'poreStress',false,'meanContact',false);
R.slowLabels=["res","power","fastMass","mass","species","localMass","localSpecies","Courant","V","Re","p1/p0","dh/h","stepDs","iteration","iterations","Vac","interface","traction"];
R.energyLabels=["micro","viscous","Darcy","kinetic","Imax","thermal","matrixInterior","matrixHalfCell","kineticX","kineticY","inertiaViscous","input","bulk","deviatoric","mixingWork","pressureWorkFluid","pressureWorkBackground","wallRelativeImbalance"];
R.spectrumBudgetLabels=["input","micro","slit","DarcyHalfCell","matrix","heat","powerULP"];
R.bandUnits="Hz: micro, P, S, RVE, Biot";
R.velocity=experiment(c,raw,obs);
tasks=R.cases;workers=0;
if exist('gcp','file')&&license('test','Distrib_Computing_Toolbox')
 try
  pool=gcp('nocreate');
  if isempty(pool)
   pool=parpool('Threads',6);release=onCleanup(@() delete(pool));
  end
  if isa(pool,'parallel.ThreadPool'),workers=pool.NumWorkers;end
 catch ME
  fprintf('Serial execution %s\n',ME.identifier)
 end
end
R.audit.workers=workers;first=cell(1,10);fprintf('Stage 1 / 3  gamma paths, spectra, peaks  %.2f s\n',toc(start))
parfor (j=1:10,workers)
 z=tasks(j);first{j}=primary(c,B(z.index),rock(z.index),z,j);
end
for j=1:10
 t=first{j};R.states(j)=t.st;R.feedbackBudget(j)=t.b;R.bandDiagnostics(j)=t.band;
 R.relaxation(j)=t.sp;R.spectrumCoverage(j)=t.cv;R.classicWide(j)=t.cl;R.validation.classicCoverage(j)=t.cc;
 R.attribution(j)=t.path;R.peakShift(j)=t.peak;R.validation.basis{j}=t.basis;R.validation.schur(j)=t.schur;
 R.massBalance(j,:)=max(t.st.history(:,4:7),[],1);R.slowDiagnostics(j,:)=max(t.st.history,[],1);
end
bands=R.bandDiagnostics;dyn=cell(1,10);
fprintf('Stage 2 / 3  inertial band  %.2f s\n',toc(start))
parfor (j=1:10,workers)
 z=tasks(j);dyn{j}=inBand(c,B(z.index),rock(z.index),z,j,bands,first{j}.st);
end
for j=1:10
 t=dyn{j};R.dual(j)=t.u;R.peaks(j)=t.pk;R.acousticFeedback(j)=t.ac;R.band(j,:)=t.bounds;
 R.classic(j)=t.cl;R.relaxationCoverage(j)=t.cover;R.validation.overlap{j}=t.overlap;
 R.energyBudget{j}=t.u.budget;R.inertiaDiagnostics{j}=t.u.budget(:,[5 9:11]);R.interfaceDiagnostics{j}=t.u.errors(:,4:5);
 R.validation.sampling(j)=sampleTest(t.u,t.pk);R.validation.static(j)=t.stat;
 R.relaxation(j).dynamicValidity=R.relaxation(j).f>=t.bounds(1)&R.relaxation(j).f<=t.bounds(2);
 end
verification=cell(1,10);sp=R.relaxation;cl=R.classicWide;states=R.states;
parfor (j=1:10,workers)
 z=tasks(j);verification{j}=analyseCase(c,B(z.index),rock(z.index),z,j,states(j),sp(j),cl(j),dyn{j}.u,dyn{j}.bounds);
end
R=collectLimits(R,verification);
[graphics,R.figureMeta]=showPaperFigures(R);
drawnow
R=gridStudy(c,R,rock,workers,start);
R=budgets(R);R=pairs(R);R=finishAudit(R);
R.acceptance.graphics=graphics;
R.elapsed=toc(start);fprintf('elapsed %.4e s\n',R.elapsed)
end

function t=primary(c,r,raw,z,j)
F=c.fluid(z.fluid);g=geometry(c,r);h=relaxGeometry(g,c,r);
[P,b]=histories(c,r,F,z.mode,g,true);s=P(9);t.b=b;t.st=s;
d=physicalBand(c,r,F,s.x);d.advRate=max(s.history(:,9))*2*pi/c.L;
d.lower=max(d.slowRate,d.advRate)/(2*pi*c.freezeLimit);d.pumpOK=d.lower<c.pumpHz&&c.pumpHz<d.upper;
d.pressureRoundoff=max(abs(s.pressureExcess-(s.x(:,2)-F.p0)));d.lowerControl="diffusion";if d.advRate>d.slowRate,d.lowerControl="advection";end
t.band=d;t.schur=schurAudit(c,r,F,s,g,unique([c.pumpHz min(d.fI,d.upper) d.upper]));
[sp,cv]=wideCurve(c,r,F,s,g,h,false,d);[t.cl,t.cc]=wideCurve(c,raw,F,s,g,h,true,d);
t.sp=sp;t.cv=cv;fprintf('spectrum %d pk=%+.10e q=%+.10e dt=%.4e Cmax=%.5e\n',j,sp.peakHz,sp.maximum,b.dt,max(s.history(:,8)))
for i=1:3
 ff=1e4*10^((i-2)*.1);cc=c;cc.switchHz=Inf;x=relaxSolve(cc,r,F,s,ff,g,h,false);cc.switchHz=0;y=relaxSolve(cc,r,F,s,ff,g,h,false);
 t.basis(i,:)=[ff abs(x(1)-y(1)) abs(x(1)/y(1)-1) abs(x(2)-y(2))];
end
t.peak=track(c,r,F,P,b,g,h,sp,true);
a=pathAt(c,r,F,P,b,g,h,c.displayGrid,true,false);
a.platform=platforms(c,r,F,P,b,g,h);a.caseID=j;
a.inDynamicBand=a.f>=d.lower&a.f<=d.upper;
a.frozenK=[sp.K0 sp.Kinf];a.visibleEndError=abs([a.Y1(1,1) a.Y1(end,1)]-a.frozenK)/sp.A;
a.visibleTailRatio=a.Y1([1 end],3)'/sp.maximum;
a.gamma=0:1/8:1;a.energyUnits="W/m";a.relativeToK=a.signal(:,1)./a.Y1(:,1);
a.directionChecks=sp.tangentCheck;
a.threeNodeGamma=b.threeNodeGamma;
[~,q]=max(abs(a.signal),[],1);ff=unique([1 10 d.fI 1e4 a.f(q)' sp.interior(:,1)' 1e10]);
a.direction=directionTest(c,r,F,s,g,h,ff);
if F.kind==2
 [~,K,e,~,~,kt]=props(F,s.x);a.mixture=[min(e) max(e) min(1./kt) max(1./kt) min(K) max(K) min(K./e) max(K./e)];
 a.classicRatio=F.classic.K/F.classic.eta;
else,a.mixture=nan(1,8);a.classicRatio=F.classic.K/F.classic.eta;end
a.peakRatio=sp.peakHz/t.cl.peakHz;t.path=a;
for l=1:numel(P)
 t.path.states{l}=struct('s',P(l).s,'x',P(l).x,'ac',P(l).ac,'pressureExcess',P(l).pressureExcess,'increments',P(l).increments);
end

end

function t=inBand(c,r,raw,z,j,d,st)
F=c.fluid(z.fluid);g=geometry(c,r);h=relaxGeometry(g,c,r);
a=1+5*(j>5);gr=a:a+2;if j>a+2,gr=j;end
lo=max([d(gr).lower]);hi=min([d(gr).upper]);t.bounds=[lo hi];
fi=[d(gr).fI];ff=logspace(log10(lo),log10(hi),c.nFreq);ff([1 end])=[lo hi];
ff=unique([ff .98*hi c.pumpHz fi(fi>=lo&fi<=hi)]);
[t.u,t.ac,t.pk,t.cover]=scan(c,r,F,st,g,ff,true);
m=gurevich_full_model(raw,F.classic,ff);t.cl=struct('f',ff,'K',m.K,'Q',m.QK,'z',m.x);
t.stat=staticCheck(r,F,st,g);t.stat.error=abs(real(t.u.K(1))/t.stat.K0-1);
for k=1:numel(ff)
 v=relaxSolve(c,r,F,st,ff(k),g,h,false);u=t.u;dk=abs(u.K(k)-v(1));dq=abs(u.Q(k)-imag(v(1))/real(v(1)));
 t.overlap(k,:)=[ff(k) dk dk/abs(u.K(k)) dq dq/u.Q(k) real(v(4)) u.errors(k,3:5) real(v(6)) u.budget(k,12)];
end

end

function a=directionTest(c,r,F,s,g,h,ff)
a.f=ff;a.steps=.008./2.^(0:6);
a.labels=["ReDK_Pa","ImDK_Pa","DQ","absComplexError_Pa","absQError","roundPa","roundQ"];
v=[s.ac.ds s.ac.dp];m=max([abs(v(:,1));abs(v(:,2))/F.p0]);a.data=nan(numel(ff),7,7);
a.reference=nan(numel(ff),3);a.adjointError=nan(numel(ff),1);
if m==0,return;end
for i=1:numel(ff)
 f=ff(i);[y,ch]=relaxSolve(c,r,F,s,f,g,h,true);a.reference(i,:)=observation(y(1),y(2));a.adjointError(i)=ch(7);
 for k=1:7
  t=a.steps(k)/m;sp=s;sp.ac.ds(:)=0;sp.ac.dp(:)=0;sm=sp;sp.x=s.x+t*v;sm.x=s.x-t*v;
  x=relaxSolve(c,r,F,sp,f,g,h,false);z=relaxSolve(c,r,F,sm,f,g,h,false);
  d=(x(1)-z(1))/(2*t);q=(imag(x(1))/real(x(1))-imag(z(1))/real(z(1)))/(2*t);
  a.data(i,k,:)=[real(d) imag(d) q abs(d-y(2)) abs(q-a.reference(i,3)) eps(real(y(1)))/t eps(imag(y(1))/real(y(1)))/t];
 end
end
end

function a=stateAudit(c,r,F,st,g,h)
x=st.x;v=[st.ac.ds st.ac.dp];m=max([abs(v(:,1));abs(v(:,2))/F.p0]);
yp=x;if m>0,yp=x+1e-4*v/m;end
A=fastMatrix(c,r,F,x,c.pumpHz,g);Ap=fastMatrix(c,r,F,yp,c.pumpHz,g);
C=relaxMatrix(c,r,F,x,2*pi*c.pumpHz,g,h);Cp=relaxMatrix(c,r,F,yp,2*pi*c.pumpHz,g,h);
a.matrixChange=[norm(Ap-A,1),norm(Cp-C,1)];
a.vol=h.volumeError;a.centerX=g.x;a.poreWeights=g.poreV;
a.symmetric=norm(st.initial(:,1)-reshape(flipud(reshape(st.initial(:,1),g.N,[])),[],1),inf);
a.sealed=norm(g.B*ones(g.nc,1),inf);
end

function v=sampleTest(u,pk)
for k=1:3
 j=1:2^(3-k):numel(u.f);j=unique([j numel(u.f)]);q=u.Q(j);[qmax,l]=max(q);
 v.density(k,:)=[numel(j),qmax,u.f(j(l)),abs(qmax/pk.maximum-1),abs(u.f(j(l))/pk.maxAt-1)];
 if k<3
  jj=j(diff([j j(end)])>1);kk=j([false diff(j)>1]);mid=round((jj+kk)/2);
  a=(log(u.f(mid))-log(u.f(jj)))./(log(u.f(kk))-log(u.f(jj)));
  v.error(k,:)=[max(abs(((1-a).*u.K(jj)+a.*u.K(kk))./u.K(mid)-1)),...
   max(abs(u.Q(jj).^(1-a).*u.Q(kk).^a./u.Q(mid)-1))];
 end
end
end

function c=config()
c.switchHz=1e4;c.displayGrid=logspace(0,10,1001);c.L=.04; c.H=.10; c.N=20; c.Ny=12; c.Nb=20; c.bgGrade=3.4;
c.Pref=20e6;c.Pclose=60e6;
c.fracturePermeabilityShare=.50; c.residualApertureFraction=.70;
c.hRef=NaN;c.hResidual=NaN;c.matrixPerm=NaN;
c.tortuosity=2.4;
c.hMicro=0.1e-6;

c.coarse=20;c.dense=60;c.expand=8;c.nFreq=81;c.longWaveLimit=.1;c.WoMicroLimit=.05;c.biotLimit=.05;c.freezeLimit=.05;
c.alphaStress=1; c.ck=0; c.ktKn=.7;
c.s0=.5;c.ds=.15; c.pumpHz=10;c.pumpStrain=1e-6;c.pumpTime=20;c.slowDt=1;
c.T=293.15;  c.refineTolK=.01; c.refineTolQ=.05; c.bulkRatio=2/3;
F.classic=struct('K',2.2e9,'rho',1031,'eta',1e-3);F.kind=1;F.rhoA=998.2;F.rhoB=1024.8;
F.KA=F.rhoA*1482^2;F.KB=F.rhoB*1521^2;F.etaA=1.002e-3;F.etaB=1.077e-3;F.D=1.5e-9;F.Db=F.D/c.tortuosity;
F.p0=1e6;F.RA=NaN;F.RB=NaN;F.cpA=NaN;F.cpB=NaN;F.DT=1.4e-7;c.fluid(1)=F;
F.classic=struct('K',2.2e6,'rho',10.8,'eta',11e-5);F.kind=2;F.p0=1.6e6;
F.RA=518.3;F.RB=296.8;F.cpA=2220;F.cpB=1040;F.rhoA=F.p0/(F.RA*c.T);F.rhoB=F.p0/(F.RB*c.T);
F.KA=NaN;F.KB=NaN;F.etaA=1.1e-5;F.etaB=1.8e-5;F.D=1e-4*exp(-10.325-55.449/c.T+1.59*log(c.T))*101325/F.p0;F.Db=F.D/c.tortuosity;F.DT=2e-6;c.fluid(2)=F;
for j=1:2,c.fluid(j).T=c.T;end
end

function [B,E]=bereaInputs()
P=[5;10;20;30;40;50]*1e6;phi=[.1927;.1917;.1905;.1895;.1887;.1879];
vp=[3420.1577124327514;3620.0899108261483;3839.902719434004;3939.8717665266417;3989.991893286167;4039.8349178274007];
vs=[2269.8725035006264;2409.809123737932;2519.780381752524;2589.918195887685;2629.759009506964;2649.848920333112];

sp=[3730.134866239222;3860.0604318667556;3979.910089173852;4039.8349178274007;4079.8791362664897;4109.841550593264];
ss=[2230.031689881347;2349.885769032353;2449.9815756503795;2500.036848699241;2539.870292578672;2559.96020340482];
E=table(P/1e6,phi,vp,vs,sp,ss,repmat("Gurevich Fig4 digitized",6,1), 'VariableNames',{'MPa','Phi','DryVp','DryVs','SatVp','SatVs','SatSource'});
rd=(1-phi)*2653;Kd=rd.*(vp.^2-4*vs.^2/3);md=rd.*vs.^2;z=fit_closure(P,Kd,39e9,1);
for k=1:6
 B(k)=struct('P',P(k),'Kg',39e9,'rho',2653,'perm',360*9.869233e-16,'T',2.4,'Kd',Kd(k),'md',md(k),'rd',rd(k),'phi',phi(k),'ps',phi(k),'pc',z.pc(k),'Kh',z.Kh,'Ph',z.Ph,'pc0',z.pc0,'alpha',.01);
end
end

function c=referenceGeometry(c,rock)
[~,i]=min(abs([rock.P]-c.Pref));kref=rock(i).perm;
assert(c.fracturePermeabilityShare>0&&c.fracturePermeabilityShare<1);
c.bulkReferencePerm=kref;
c.hRef=(12*c.H*kref*c.fracturePermeabilityShare)^(1/3);
c.hResidual=c.residualApertureFraction*c.hRef;
c.matrixPerm=(kref-c.hRef^3/(12*c.H))/(1-c.hRef/c.H);
assert(c.matrixPerm>0&&c.hResidual<c.hRef);

end

function D=dg(x)
D=spdiags(x(:),0,numel(x),numel(x));
end

function [B,cal]=backgroundInputs(A,c)
B=A;
for k=1:numel(A)
 r=A(k); h=c.hResidual+(c.hRef-c.hResidual)*exp(-(r.P-c.Pref)/c.Pclose);
 vf=h/c.H;r.h=h;r.kN=c.Pclose/(h-c.hResidual);r.kT=c.ktKn*r.kN;
 r.phi=(r.phi-vf)/(1-vf); r.ps=r.phi;r.rd=(1-r.phi)*r.rho;
 r.bulkReferencePerm=r.perm;r.perm=c.matrixPerm*exp(-c.ck*(r.P-c.Pref));
 g=geometry(c,r);W=dg(g.wq); X=g.Ex-g.Ediv/3;Y=g.Ey-g.Ediv/3;Z=g.Ez-g.Ediv/3;
 K=g.Ediv'*W*g.Ediv; G=2*(X'*W*X+Y'*W*Y+Z'*W*Z)+g.Es'*W*g.Es;
 id=find(any(g.Jx(:,1:end-1),1)); M=g.Ex(:,id)'*W*g.Ex(:,id)+g.Es(:,id)'*W*g.Es(:,id);
 l=g.Es(:,id)'*g.wq; T=[M,l;l',sum(g.wq)];
 U=[g.wallX(:,id),ones(c.N+1,1)*h/2];
 S=0;for z=[-1 1]/sqrt(3)
  L=(1-z)*U(1:end-1,:)+(1+z)*U(2:end,:);S=S+r.kT*g.dx/2*(L'*L);
 end
 [r.md,mt]=inverseDry(T,S,A(k).md,g.Vtot);
 j=g.nq+1:g.ie;
 [r.Kd,kt]=inverseDry(K(j,j),r.md*G(j,j)+g.Contact(j,j),A(k).Kd,g.Vtot);
 kin=sum(g.Dfluid,1)+[sum(g.B(:,g.b),2).',zeros(1,g.nt-g.nq)]+sum(g.Bdiv,1);
 cal(k,:)=[r.P/1e6,kt,mt,(1-vf)*r.md,kt/A(k).Kd-1,mt/A(k).md-1,(1-vf)*r.md/mt-1,norm(kin-sparse(1,g.ie,g.Vtot,1,g.nt),inf)/g.Vtot];
 if k==1,B=repmat(r,size(A));end
 B(k)=r;
end
cal=array2table(cal,'VariableNames',{'Peff_MPa','Kdry','Gyz','Gxz','errorK','errorGyz','anisotropy','volumeError'});
mask=ismember([B.P],[5 10 20 30 40 50]*1e6);
z=fit_closure([B(mask).P]',[B(mask).Kd]',A(1).Kg,1);
for k=1:numel(B)
 B(k).Kh=z.Kh;B(k).pc=z.pc0*exp(-B(k).P/z.Ph);B(k).pc0=z.pc0;B(k).Ph=z.Ph;
 assert(B(k).pc>=0&&B(k).pc<B(k).phi&&B(k).Kh>=B(k).Kd&&B(k).Kh<B(k).Kg);
end
end

function [x,value]=inverseDry(A,B,target,V)
x=target;
for j=1:10
 C=x*A+B; v=[-(C(1:end-1,1:end-1)\C(1:end-1,end));1];
 value=full(v'*C*v/V);
 if abs(value/target-1)<1e-9,break;end
 x=x+(target-value)*V/(v'*A*v);
end
assert(x>0&&abs(value/target-1)<1e-6)
end

function [rho,K,eta,s,beta,kT,dlog]=props(F,x)
s=x(:,1);p=x(:,2);assert(all(p>0))
if F.kind==1
 a=exp(-(p-F.p0)/F.KA)/F.rhoA;b=exp(-(p-F.p0)/F.KB)/F.rhoB;
 rho=1./((1-s).*a+s.*b);beta=rho.*(a-b);
 kT=rho.*((1-s).*a/F.KA+s.*b/F.KB);K=1./kT;
 dlog=log(F.etaB/F.etaA)*ones(size(s));eta=F.etaA*exp(s.*dlog);
else
 R=(1-s)*F.RA+s*F.RB;cp=(1-s)*F.cpA+s*F.cpB;
 rho=p./(R*F.T);beta=(F.RA-F.RB)./R;kT=1./p;K=p.*cp./(cp-R);
 y=s*F.RB./R;dy=F.RA*F.RB./R.^2;
 phi=@(e,m)(1+sqrt(e)*m^(-.25))^2/sqrt(8*(1+m));
 ab=phi(F.etaA/F.etaB,F.RB/F.RA);ba=phi(F.etaB/F.etaA,F.RA/F.RB);
 u=1-y+ab*y;v=y+ba*(1-y);eta=F.etaA*(1-y)./u+F.etaB*y./v;
 dlog=dy.*(F.etaB*ba./v.^2-F.etaA*ab./u.^2)./eta;
end
end
function g=geometry(c,r)
N=c.N; M=c.Ny; Mb=c.Nb; assert(mod(N,2)==0&&N>=4&&M>=3&&Mb>=2);nf=N*M; nb=N*Mb; nc=nf+nb; dx=c.L/N;dy=r.h/(2*M); db=(c.H-r.h)/2*gradedWidths(Mb,c.bgGrade);
I=reshape(1:nf,N,M); BI=reshape(nf+(1:nb),N,Mb);b=BI(:);
ix=reshape(1:(N-1)*M,N-1,M); off=numel(ix);
iy=reshape(off+(1:N*(M-1)),N,M-1); off=off+numel(iy);
il=off+(1:N)';off=off+N;ibx=reshape(off+(1:(N-1)*Mb),N-1,Mb);off=off+numel(ibx);iby=reshape(off+(1:N*(Mb-1)),N,Mb-1);nq=off+numel(iby);ib=[ibx(:);iby(:)];
[Jx,Jy,ie,nt]=solidMap(N,Mb,nq,c,r); iw=[];
left=I(1:end-1,:);right=I(2:end,:);bottom=I(:,1:end-1);top=I(:,2:end);
bx1=BI(1:end-1,:);bx2=BI(2:end,:);by1=BI(:,1:end-1);by2=BI(:,2:end);
from=[left(:);bottom(:);I(:,end);bx1(:);by1(:)];to=[right(:);top(:);BI(:,1);bx2(:);by2(:)];
B=sparse([(1:nq)';(1:nq)'],[from;to],[ones(nq,1);-ones(nq,1)],nq,nc);
ui=reshape(1:(N+1)*M,N+1,M);vi=reshape(1:N*(M+1),N,M+1);
U=sparse(numel(ui),nt);V=sparse(numel(vi),nt);
U(reshape(ui(2:N,:),[],1),ix(:))=speye(numel(ix))/(2*dy);
V(reshape(vi(:,2:M),[],1),iy(:))=speye(numel(iy))/(2*dx);
V(vi(:,end),il)=speye(N)/(2*dx);
wallV=(Jy(1:N,:)+Jy(2:N+1,:))/2; V(vi(:,end),:)=V(vi(:,end),:)+wallV;
U(ui(1,:),ie)=-c.L/6; U(ui(end,:),ie)=c.L/6;
Au=sparse(nf,numel(ui));Av=sparse(nf,numel(vi));Xu=Au;Yv=Av;
for j=1:M
 for i=1:N
  a=I(i,j);Au(a,[ui(i,j),ui(i+1,j)])=.5;Av(a,[vi(i,j),vi(i,j+1)])=.5;
  Xu(a,[ui(i,j),ui(i+1,j)])=[-1,1]/dx;Yv(a,[vi(i,j),vi(i,j+1)])=[-1,1]/dy;
 end
end
nv=(N+1)*M;Su=sparse(nv,numel(ui));Sv=sparse(nv,numel(vi));P=sparse(nv,nf);W=zeros(nv,1);wall=zeros(N+1,1);
for j=1:M
 for i=1:N+1
  a=i+(j-1)*(N+1); wx=dx;wy=dy;if i==1||i==N+1,wx=dx/2;end
  if j==M
   wy=dy/2;Su(a,ui(i,M))=-2/dy;wall(i)=a;
  else
   Su(a,[ui(i,j),ui(i,j+1)])=[-1,1]/dy;
  end
  if i==1,Sv(a,vi(1,j+1))=2/dx;elseif i==N+1,Sv(a,vi(N,j+1))=-2/dx;else,Sv(a,[vi(i-1,j+1),vi(i,j+1)])=[-1,1]/dx;end
  ii=max(1,i-1):min(N,i);jj=j:min(M,j+1); ids=I(ii,jj);P(a,ids(:))=1/numel(ids);W(a)=2*wx*wy;
 end
end
Pu=sparse(numel(ui),nf);Pv=sparse(numel(vi),nf);Wu=zeros(numel(ui),1);Wv=zeros(numel(vi),1);
for j=1:M
 for i=1:N+1
  ids=I(max(1,i-1):min(N,i),j);Pu(ui(i,j),ids)=1/numel(ids);Wu(ui(i,j))=2*dx*dy*numel(ids)/2;
 end
end
for j=1:M+1
 for i=1:N
  ids=I(i,max(1,j-1):min(M,j));Pv(vi(i,j),ids)=1/numel(ids);Wv(vi(i,j))=2*dx*dy*numel(ids)/2;
 end
end
Gx=Xu*U;Gy=Yv*V;Gs=Su*U+Sv*V;
Gs(wall,:)=Gs(wall,:)+2*Jx(1:N+1,:)/dy;
Gz=sparse((1:nf)',repmat(ie,nf,1),ones(nf,1)/3,nf,nt);
vol=2*dx*dy*ones(nf,1); vb=kron(2*dx*db(:),ones(N,1));vf=r.h*dx*ones(N,1);
g=struct('N',N,'M',M,'nf',nf,'nc',nc,'nq',nq,'nt',nt,'dx',dx,'dy',dy,'I',I,'b',b,'ix',ix,'iy',iy,'il',il,'ib',ib,'iw',iw,'ie',ie,'B',B,'from',from,'to',to,'U',U,'V',V,'Au',Au,'Av',Av,'Xu',Xu,'Yv',Yv,'Su',Su,'Sv',Sv,'Gx',Gx,'Gy',Gy,'Gs',Gs,'P',P,'W',W,'Pu',Pu,'Pv',Pv,'Wu',Wu,'Wv',Wv,'ui',ui,'vi',vi,'wall',wall,'vol',vol,'vb',vb,'vf',vf,'Vtot',sum(vol)+sum(vb));
g.x=((-N/2+.5):(N/2-.5))'*dx;g.y=((1:M)-.5)*dy;
g.xc=repmat(g.x,M,1);g.yc=kron(g.y',ones(N,1));
g.poreV=[vol;r.phi*vb];g.BI=BI;g.Mb=Mb;g.db=db(:).';g.ibx=ibx;g.iby=iby;g.Gz=Gz;
g.wallV=wallV;g.wallX=Jx(1:N+1,:);g.Jx=Jx;g.Jy=Jy;
[g.Ex,g.Ey,g.Ez,g.Es,g.Ediv,g.qcell,g.wq,g.Bdiv,g.Contact]=solidOperators(g,c,r);
g.Dfluid=sparse(nc,nt);g.Dfluid(1:nf,:)=spdiags(vol,0,nf,nf)*(Gx+Gy+Gz);

g.Gs(1:N+1:end,ie)=g.Gs(1:N+1:end,ie)-2*(1:M)'*dy/(3*dx);
g.Gs(N+1:N+1:end,ie)=g.Gs(N+1:N+1:end,ie)+2*(1:M)'*dy/(3*dx);
g.avg=.5*abs(B);g.rel=[speye(nq),sparse(nq,nt-nq)];
X0=sparse((1:N+1)',ie*ones(N+1,1),linspace(-c.L/6,c.L/6,N+1)',N+1,nt);
g.gridU=kron(1-g.y'/(r.h/2),X0)+kron(g.y'/(r.h/2),g.wallX);
g.gridV=kron((0:M)'/M,wallV);
g.rel(ix(:),:)=g.rel(ix(:),:)-2*dy*g.gridU(reshape(ui(2:N,:),[],1),:);
g.rel(iy(:),:)=g.rel(iy(:),:)-2*dx*g.gridV(reshape(vi(:,2:M),[],1),:);
g.sq=blkdiag(mirror(N-1,M,-1),mirror(N,M-1,1),mirror(N,1,1),mirror(N-1,Mb,-1),mirror(N,Mb-1,1));
g.sc=mirror(N,M+Mb,1);g.ss=blkdiag(g.sq,g.sc,g.sc);
nodes=blkdiag(mirror(N-1,Mb,-1),mirror(N-1,Mb,1));
count=(N-1)*Mb;
nodes=nodes(reshape([1:count;count+(1:count)],[],1),:);
g.sa=blkdiag(g.sq,nodes,sparse(1),g.sc);
g.sg=blkdiag(g.sa,mirror(N,M,1),g.sc,sparse(1));
g.sw=blkdiag(g.sa,g.sc,sparse(1));
end

function S=mirror(n,m,parity)
k=floor(n/2);L=speye(k);A=[L;parity*flipud(L)];
if mod(n,2)==1
 A=[L;sparse(1,k);parity*flipud(L)];
 if parity==1,A(k+1,end+1)=1;end
end
S=kron(speye(m),A);
end

function [Jx,Jy,ie,nt]=solidMap(N,Mb,nq,c,r)
np=(N+1)*(Mb+1); ix=zeros(np,1);iy=ix; z=nq; yy=[r.h/2,r.h/2+(c.H-r.h)/2*cumsum(gradedWidths(Mb,c.bgGrade))];
for j=1:Mb+1
 for i=1:N+1
  a=i+(j-1)*(N+1);if i>1&&i<N+1&&j<Mb+1,z=z+1;ix(a)=z;end
  if j<Mb+1&&i>1&&i<N+1,z=z+1;iy(a)=z;end
 end
end
ie=z+1;nt=ie;Jx=sparse(np,nt);Jy=Jx;
for j=1:Mb+1
 for i=1:N+1
  a=i+(j-1)*(N+1);if ix(a),Jx(a,ix(a))=1;else,Jx(a,ie)=(-c.L/2+(i-1)*c.L/N)/3;end
  if iy(a),Jy(a,iy(a))=1;else,Jy(a,ie)=yy(j)/3;end
 end
end
end

function [Ex,Ey,Ez,Es,Ed,qcell,wq,Bdiv,Contact]=solidOperators(g,c,r)
nb=numel(g.b);nt=g.nt; N=g.N; M=g.Mb; pts=[-1,1]/sqrt(3);
Ex=sparse(4*nb,nt);Ey=Ex;Ez=Ex;Es=Ex;qcell=zeros(4*nb,1);wq=repelem(g.vb/4,4);
for j=1:M
 for i=1:N
  e=i+(j-1)*N; n=i+(j-1)*(N+1);ids=[n,n+1,n+N+2,n+N+1];q=0;
  for a=pts
   for b=pts
    q=q+1; k=4*(e-1)+q; qcell(k)=e;
    dX=[-(1-b),1-b,1+b,-(1+b)]/(2*g.dx);
    dY=[-(1-a),-(1+a),1+a,1-a]/(2*g.db(j));
    Ex(k,:)=dX*g.Jx(ids,:);Ey(k,:)=dY*g.Jy(ids,:);Ez(k,g.ie)=1/3;
    Es(k,:)=dY*g.Jx(ids,:)+dX*g.Jy(ids,:);
   end
  end
 end
end
Ed=Ex+Ey+Ez;Bdiv=sparse(qcell,(1:numel(qcell))',wq,nb,numel(qcell))*Ed;
Contact=sparse(nt,nt);
for i=1:N
 for a=pts
  v=2*([1-a,1+a]/2)*g.Jy(i:i+1,:);
  Contact=Contact+(r.kN*g.dx/2)*(v'*v);
 end
end
end

function gd=diffusionConductance(c,r,F,g)
gd=zeros(g.nq,1);gd(g.ix(:))=2*g.dy*F.D/g.dx;gd(g.iy(:))=2*g.dx*F.D/g.dy;
gbx=repmat(2*g.db*r.phi*F.Db/g.dx,g.N-1,1);gby=repmat(2*g.dx*r.phi*F.Db./(.5*(g.db(1:end-1)+g.db(2:end))),g.N,1);
gd(g.ibx(:))=gbx(:);gd(g.iby(:))=gby(:);
gd(g.il)=2*g.dx/(g.dy/(2*F.D)+g.db(1)/(2*r.phi*F.Db));
end

function [Z,H,Mass,Rd]=impedance(c,r,F,x,g,w,etaDirection)
[rho,~,allEta]=props(F,x);
if nargin==7,allEta=etaDirection;end
eta=allEta(1:g.nf);rf=rho(1:g.nf);nf=g.nf;nt=g.nt; N=g.N;
lam=(c.bulkRatio-2/3)*eta;Gd=g.Gx+g.Gy+g.Gz;
W=@(v)spdiags(v,0,numel(v),numel(v));
H=g.Gx'*W(2*g.vol.*eta)*g.Gx+g.Gy'*W(2*g.vol.*eta)*g.Gy+g.Gz'*W(2*g.vol.*eta)*g.Gz+Gd'*W(g.vol.*lam)*Gd+g.Gs'*W(g.W.*(g.P*eta))*g.Gs;
Mass=g.U'*W(g.Wu.*(g.Pu*rf))*g.U+g.V'*W(g.Wv.*(g.Pv*rf))*g.V;
eb=allEta(g.b);T=eb/r.perm;
rd=zeros(nt,1);T=reshape(T,N,g.Mb);
rx=g.dx./(2*g.db).*.5.*(T(1:end-1,:)+T(2:end,:));
ry=(g.db(1:end-1).*T(:,1:end-1)/2+g.db(2:end).*T(:,2:end)/2)/(2*g.dx);
rd(g.ibx(:))=rx(:);rd(g.iby(:))=ry(:);rd(g.il)=g.db(1)*T(:,1)/(4*g.dx);
Rd=W(rd);Z=H+Rd+1i*w*Mass;
end

function [y,res,lin]=solveEq(A,b,S)
fullA=A;fullB=b;A=S'*A*S;b=S'*b;
n=size(A,1);U=ones(n,1);V=U;
for it=1:6
 l=1./sqrt(full(max(abs(A),[],2)));r=1./sqrt(full(max(abs(A),[],1))');
 A=dg(l)*A*dg(r);U=U.*l;V=V.*r;
end
bs=U.*b;F=decomposition(A,'lu');z=F\bs;
for k=1:2,z=z+F\(bs-A*z);end
lin=@(rhs)S*(V.*(F\(U.*(S'*rhs))));
y=S*(V.*z);res=norm(A*z-bs,inf)/(norm(A,inf)*norm(z,inf)+norm(bs,inf)+realmin);
res=max(res,norm(fullA*y-fullB,inf)/(norm(abs(fullA)*abs(y)+abs(fullB),inf)+realmin));
assert(all(isfinite(y),'all')&&isfinite(res),'Nonfinite solution')
end

function [L,df,rf]=fick(c,r,F,x,g)
rho=props(F,x);rf=1./(g.avg*(1./rho));df=diffusionConductance(c,r,F,g).*rf;
if F.kind==2,df=df.*F.p0./(g.avg*x(:,2));end
L=g.B'*dg(df)*g.B;
end
function [A,aux]=fastMatrix(c,r,F,x,f,g)
w=2*pi*f;[rho,K,eta,s]=props(F,x);nf=g.nf;nt=g.nt;nc=g.nc;
Kf=K(1:nf);Kb=K(g.b);ebeta=eta(g.b);
if F.kind==2,Kb=x(g.b,2);end
z=sqrt(-3i*w*ebeta./(r.alpha^2*Kb));Km=modified_frame_bulk(r.Kd,r.Kh,r.Kg,r.pc,Kb.*bessel_factor(z));
mu=modified_frame_shear(r.md,r.Kd,Km);alpha=1-Km/r.Kg;Sb=(alpha-r.phi)/r.Kg+r.phi./Kb;
[Z,H,Mass,Rd]=impedance(c,r,F,x,g,w);
W=@(v)spdiags(v,0,numel(v),numel(v));qc=g.qcell;
X=g.Ex-g.Ediv/3;Y=g.Ey-g.Ediv/3;ZZ=g.Ez-g.Ediv/3;
De=g.Ediv;Sh=g.Es;
Solid=De'*W(g.wq.*Km(qc))*De+X'*W(2*g.wq.*mu(qc))*X+Y'*W(2*g.wq.*mu(qc))*Y+ZZ'*W(2*g.wq.*mu(qc))*ZZ+Sh'*W(g.wq.*mu(qc))*Sh+g.Contact;
Z=Z+Solid/(1i*w);
D=g.Dfluid;D(g.b,:)=[g.B(:,g.b)',sparse(numel(g.b),nt-g.nq)]+W(alpha)*g.Bdiv;
if F.kind==2,Kf=x(1:nf,2);end
C=W([g.vol./Kf;g.vb.*Sb]);
Tcouple=sparse(nc,0);At=sparse(0,0);Lt=sparse(0,0);
if F.kind==2
 cp=(1-s(1:nf))*F.cpA+s(1:nf)*F.cpB;cap=g.vol.*rho(1:nf).*cp;
 kt=rho(1:nf).*cp*F.DT; nbface=numel(g.ix)+numel(g.iy); bf=g.B(1:nbface,1:nf);
 faceK=2./(1./kt(g.from(1:nbface))+1./kt(g.to(1:nbface)));
 fac=[repmat(2*g.dy/g.dx,numel(g.ix),1);repmat(2*g.dx/g.dy,numel(g.iy),1)];
 wall=g.I(:,end);wallK=zeros(nf,1);wallK(wall)=2*g.dx/(g.dy/2)*kt(wall);
 Lt=bf'*W(faceK.*fac)*bf+W(wallK);
 Tcouple=sparse((1:nf)',(1:nf)',1i*w*g.vol/c.T,nc,nf);
 At=-(Lt+1i*w*W(cap))/c.T;
end
ell=sparse(g.ie,1,g.Vtot,nt,1); nth=size(At,1);
[L,~,rf]=fick(c,r,F,x,g);[~,~,~,~,beta]=props(F,x);
Adv=-g.avg'*dg(rf.*(g.B*s))*g.rel;
Cs=L+1i*w*dg(rho.*g.poreV);couple=dg(beta./rho)*L;
A=[Z,-D.',sparse(nt,nth+nc),-ell;
 -D,-1i*w*C,Tcouple,couple,sparse(nc,1);
 sparse(nth,nt),Tcouple.',At,sparse(nth,nc+1);
 Adv,sparse(nc,nc+nth),Cs,sparse(nc,1);
 -ell.',sparse(1,nc+nth+nc+1)];
aux=struct('couple',couple,'rho',rho,'Km',Km,'mu',mu,'H',H,'Mass',Mass,'Rd',Rd,'Lt',Lt,'nth',nth,'D',D,'C',C,'Kf',Kf);
end

function a=fastSolve(c,r,F,x,f,E,g)
if nargin<7,g=geometry(c,r);end
w=2*pi*f;[A,b]=fastMatrix(c,r,F,x,f,g);nt=g.nt;nc=g.nc;nf=g.nf;if F.kind==1,S=g.sw;else,S=g.sg;end
[y,res,lin]=solveEq(A,[zeros(size(A,1)-1,1);-1i*w*g.Vtot*E],S);
t=y(1:nt);p=y(nt+(1:nc));theta=y(nt+nc+(1:b.nth));sigma=y(end);
ef=2*g.wallV*t/(1i*w*r.h);ed=g.Ediv*t/(1i*w);q=t(1:g.nq);u=g.U*t;v=g.V*t;uc=g.Au*u;vc=g.Av*v;
W=w/2*imag(sigma*conj(E))*g.Vtot;qc=g.qcell;
e1=g.Ex*t/(1i*w)-ed/3;e2=g.Ey*t/(1i*w)-ed/3;e3=g.Ez*t/(1i*w)-ed/3;sh=g.Es*t/(1i*w);
Dmicro=w/2*sum(g.wq.*imag(b.Km(qc)).*abs(ed+p(g.b(qc))/r.Kg).^2)+w*sum(g.wq.*imag(b.mu(qc)).*(abs(e1).^2+abs(e2).^2+abs(e3).^2+.5*abs(sh).^2));
Dvis=.5*real(t'*b.H*t);Ddar=.5*real(t'*b.Rd*t);Dheat=0;
if b.nth,Dheat=.5*real(theta'*b.Lt*theta)/c.T;end
kin=.25*real(t'*b.Mass*t);
a.s1=y(nt+nc+b.nth+(1:nc));
Cs=b.couple*a.s1; Pmix=-.5*real(p'*Cs);
a.massResidual=norm(b.D*t+1i*w*b.C*p-[1i*w*g.vol(1:b.nth).*theta/c.T;zeros(nc-b.nth,1)]-Cs,inf)/(norm(b.D*t,inf)+norm(w*b.C*p,inf));
Dall=Dmicro+Dvis+Ddar+Dheat+Pmix;a.energyError=abs(W-Dall)/max([abs(W),abs(Dall),1e-24]);a.res=res;
a.sigma=sigma;a.p=p;a.q=q;a.ef=ef;a.eb=ed;a.Km=b.Km;a.t=t;a.u=u;a.v=v;a.uc=uc;a.vc=vc;a.theta=theta;
[rho,K,eta]=props(F,x);a.Wo2=rho(1:nf)*w*r.h^2./(4*eta(1:nf));
rd=diag(b.Rd);Dback=.5*sum(rd(g.ib).*abs(t(g.ib)).^2);Dint=.5*sum(rd(g.il).*abs(t(g.il)).^2);
kinX=.25*sum(g.Wu.*(g.Pu*rho(1:nf)).*abs(u).^2);kinY=.25*sum(g.Wv.*(g.Pv*rho(1:nf)).*abs(v).^2);
ids=[g.ix(:);g.iy(:)];wt=[repmat(2*g.dy,numel(g.ix),1);repmat(2*g.dx,numel(g.iy),1)];fi=1i*w*b.Mass*t;fv=b.H*t;
fratio=norm(wt.*fi(ids))/max(norm(wt.*fv(ids)),realmin);
bulk=.5*sum(c.bulkRatio*g.vol.*eta(1:nf).*abs((g.Gx+g.Gy+g.Gz)*t).^2);
a.interfaceError=norm(v(g.vi(:,end))-g.wallV*t-q(g.il)/(2*g.dx),inf)/norm(v,inf);
a.tractionError=norm(A(g.nq+1:nt-1,:)*y,inf)/norm(abs(A(g.nq+1:nt-1,:))*abs(y),inf);
pfWall=p(g.I(:,end))-fi(g.il)-fv(g.il);
pbWall=p(g.BI(:,1))+rd(g.il).*q(g.il);
wf=.5*real(q(g.il)'*pfWall);wb=.5*real(q(g.il)'*pbWall);
a.wallPower=[wf,-wb,abs(wf-wb)/(.5*sum(abs(q(g.il)).*(abs(pfWall)+abs(pbWall))))];
a.budget=[Dmicro,Dvis,Ddar,kin,max(a.Wo2),Dheat,Dback,Dint,kinX,kinY,fratio,W,bulk,Dvis-bulk,Pmix,a.wallPower];
a.solution=y;a.lin=lin;
if abs(E)<.1
 pf=p(1:nf);rf=rho(1:nf);a.Rxx=.5*rf.*abs(uc).^2;a.Ryy=.5*rf.*abs(vc).^2;a.Rxy=.5*rf.*real(uc.*conj(vc));
 a.p11=abs(pf).^2./(4*K(1:nf))-rf.*(abs(uc).^2+abs(vc).^2)/4;
 a.Eac=abs(pf).^2./(4*K(1:nf))+rf.*(abs(uc).^2+abs(vc).^2)/4;
 a.pcomp=pf./b.Kf;if b.nth,a.pcomp=a.pcomp-theta/c.T;end
end
end

function [gx,gy]=cellGradient(v,g)
M=reshape(v,g.N,g.M);gx=zeros(size(M));gy=gx;
gx(2:end-1,:)=(M(3:end,:)-M(1:end-2,:))/(2*g.dx);gx(1,:)=(M(2,:)-M(1,:))/g.dx;gx(end,:)=(M(end,:)-M(end-1,:))/g.dx;
gy(:,2:end-1)=(M(:,3:end)-M(:,1:end-2))/(2*g.dy);gy(:,1)=(M(:,2)-M(:,1))/g.dy;gy(:,end)=(M(:,end)-M(:,end-1))/g.dy;
gx=gx(:);gy=gy(:);
end

function y=pair(u,v)
y=.5*real(u.*conj(v));
end

function [force,J,d]=sources(c,r,F,x,g,a,df,rf,Rd)
n=g.nf;i=1:n;w=2*pi*c.pumpHz;t=a.t;rel=g.rel*t;
[rho,~,eta,s,beta,kT,de]=props(F,x);ef=eta(i);b=g.b;
X=g.Au*g.gridU*t/(1i*w);Y=g.Av*g.gridV*t/(1i*w);
[sx,sy]=cellGradient(s(i),g);
se=a.s1;se(i)=se(i)-X.*sx-Y.*sy;
temp=zeros(g.nc,1);if ~isempty(a.theta),temp(i)=a.theta;end
rc=kT.*a.p+beta.*a.s1-temp/c.T;
re=rc(i)-beta(i).*(X.*sx+Y.*sy);
eta1=eta.*(de.*se+.7*temp/c.T);
ex=g.Gx*t;ey=g.Gy*t;sh=g.Gs*t;dv=ex+ey+g.Gz*t;
lam1=(c.bulkRatio-2/3)*eta1(i);
Txx=2*pair(eta1(i),ex)+pair(lam1,dv);Tyy=2*pair(eta1(i),ey)+pair(lam1,dv);
Txy=pair(g.P*eta1(i),sh);
[Xx,Xy]=cellGradient(X,g);[Yx,Yy]=cellGradient(Y,g);ez=t(g.ie)/(3i*w);
[ux,uy]=cellGradient(a.uc,g);[vx,vy]=cellGradient(a.vc,g);
ru=a.uc-1i*w*X;rv=a.vc-1i*w*Y;
du=g.Pu*(pair(rc(i)+Yy+ez,ru)-pair(Xy,rv)+pair(X,ux)+pair(Y,uy));
dvf=g.Pv*(pair(rc(i)+Xx+ez,rv)-pair(Yx,ru)+pair(X,vx)+pair(Y,vy));
du(g.ui([1 end],:))=0;dvf(g.vi(:,1))=0;
j=g.I(:,end);k=g.vi(:,end);Xi=g.wallX*t/(1i*w);Yi=g.wallV*t/(1i*w);
Xw=(Xi(1:end-1)+Xi(2:end))/2;Ynode=g.Jy(1:g.N+1,:)*t/(1i*w);
slope=diff(Ynode)/g.dx;area=diff(Xi)/g.dx+ez;
vr=a.v(k);leak=rel(g.il)/(2*g.dx);
dvf(k)=pair(rc(j)+area,leak)+pair(Xw,gradient(vr,g.dx))+pair(Yi,ey(j));
tilt=pair(slope,leak);
slip=-pair(Ynode,2*(g.wallX*t-a.u(g.ui(:,end)))/g.dy)-pair(Xi,gradient(g.wallX*t,g.dx))-[tilt(1);(tilt(1:end-1)+tilt(2:end))/2;tilt(end)];
slip([1 end])=0;sg=zeros(size(g.W));sg(g.wall)=2*slip/g.dy;
syy=-a.p(i)+2*ef.*ey+(c.bulkRatio-2/3)*ef.*dv;
[sxx,syyD]=cellGradient(syy,g);st=(g.P*ef).*sh;sw=st(g.wall);
normal=pair(Xw,sxx(j))+pair(Yi,syyD(j))-pair(slope,sw(1:end-1)+sw(2:end));
force=g.Gx'*(g.vol.*(a.Rxx-Txx))+g.Gy'*(g.vol.*(a.Ryy-Tyy))+g.Gs'*(g.W.*(g.P*a.Rxy-Txy));
body=force-g.V(k,:)'*(2*g.dx*rho(j).*pair(vr,vr));
force=force-g.V(k,:)'*(2*g.dx*(rho(j).*pair(vr,vr)+normal));
dxDr=g.Xu*du;dyDr=g.Yv*dvf;lam=(c.bulkRatio-2/3)*ef;
force=force+g.Gx'*(2*g.vol.*ef.*dxDr)+g.Gy'*(2*g.vol.*ef.*dyDr)+(g.Gx+g.Gy)'*(g.vol.*lam.*(dxDr+dyDr))+g.Gs'*(g.W.*(g.P*ef).*(g.Su*du+g.Sv*dvf-sg));
ib=[g.ib;g.il];h=rc-eta1./eta;
force(ib)=force(ib)+full(diag(Rd(ib,ib))).*pair(g.avg(ib,:)*h,rel(ib));
force=real(force(1:g.nq));
osc=rf.*pair(g.avg*a.s1,rel);
dlog=rc;if F.kind==2,dlog=dlog+(1.59+55.449/c.T)*temp/c.T-a.p./x(:,2);end
corr=df.*pair(g.avg*dlog,g.B*a.s1);
tr=Xx+Yy+ez;d11=tr-2*Xx;d22=tr-2*Yy;d12=-Yx-Xy;
j2=pair(Xx,Yy)+pair(Xx+Yy,ez)-pair(Xy,Yx);
m11=j2+3*pair(Xx,Xx)+2*pair(Xy,Yx)+pair(Xy,Xy)-2*pair(tr,Xx)+pair(dlog(i),d11);
m22=j2+3*pair(Yy,Yy)+2*pair(Xy,Yx)+pair(Yx,Yx)-2*pair(tr,Yy)+pair(dlog(i),d22);
m12=pair(Xx+Yy,Xy+Yx)+pair(Xx,Yx)+pair(Xy,Yy)+pair(tr,d12)+pair(dlog(i),d12);
[fx,fy]=cellGradient(a.s1(i),g);
mx=pair(d11,fx)+pair(d12,fy)+m11.*sx+m12.*sy;
my=pair(d22,fy)+pair(d12,fx)+m22.*sy+m12.*sx;
metric=zeros(g.nq,1);Xid=g.ix(:);Yid=g.iy(:);
metric(Xid)=-df(Xid).*g.dx.*(g.avg(Xid,i)*mx);
metric(Yid)=-df(Yid).*g.dy.*(g.avg(Yid,i)*my);
metric(g.il)=-df(g.il).*g.dy/2.*my(j);
J=osc+corr+metric;

[rx,~]=cellGradient(a.Rxx,g);[tx,ty]=cellGradient(a.Rxy,g);[~,ry]=cellGradient(a.Ryy,g);[px,py]=cellGradient(a.p11,g);
d=struct('metric',metric,'body',body(1:g.nq),'geometryVolume',abs(sum(g.vol.*tr)-sum(g.Dfluid(1:n,:)*t)/(1i*w)+sum(rel(g.il))/(1i*w)),'fac',-[rx+ty+px,tx+ry+py],'R',[a.Rxx a.Rxy a.Ryy],'p11',a.p11,'etaStress',[Txx Tyy],'shearStress',Txy,...
 'slip',slip,'wallArea',area,'wallNormal',normal,'wallDrift',dvf(k),'osc',osc,'corr',corr,'driftU',du,'driftV',dvf,...
 'massDrift',[pair(re,a.uc),pair(re,a.vc)],'density1',rho.*rc,'s1',a.s1,'temperature1',temp,'p1',a.p,'q1',a.q,'wallOpening1',a.ef);
end

function st=prepareState(c,r,F,mode,g,gamma,complete)
if nargin<6,gamma=1;end
if nargin<7,complete=false;end
for reject=0:5
 [st,ok]=advance(c,r,F,mode,g,gamma,complete);
 if ok,st.rejected=reject;st.dt=c.slowDt;return;end
 c.slowDt=c.slowDt/2;
end
error('Slow-step convergence failure')
end

function [force,J]=pumpSource(c,r,F,g,x)
a=fastSolve(c,r,F,x,c.pumpHz,c.pumpStrain,g);
[~,df,rf]=fick(c,r,F,x,g);[~,~,~,Rd]=impedance(c,r,F,x,g,0);
[force,J]=sources(c,r,F,x,g,a,df,rf,Rd);
end

function [st,ok]=advance(c,r,F,mode,g,gamma,complete)
ok=false;
N=g.nc;Q=g.nq;B=g.B;V=g.poreV;p=zeros(N,1);
s=repmat(c.s0+c.ds*cos(2*pi*g.x/c.L),g.M+g.Mb,1);
m=V.*props(F,[s,p+F.p0]);
if mode==0,s(:)=sum(m.*s)/sum(m);elseif mode==-1,s=2*c.s0-s;end
x=[s p+F.p0];m=V.*props(F,x);st.initial=x;st.total=[sum(m) m'*s];
nt=round(c.pumpTime/c.slowDt);dt=c.pumpTime/nt;dsA=p;dpA=p;
hist=zeros(nt,18);parts=zeros(N,4);q=zeros(Q,1);
ledger=zeros(Q,5);ledgerAbs=ledger;advDerivative=zeros(Q,1);power=zeros(nt,6);lte=zeros(nt,1);previous=p;inc=zeros(N,nt);acc=zeros(N,1);comp=acc;loc=zeros(nt,3);work=zeros(nt,5);
for k=1:nt
 a=fastSolve(c,r,F,x,c.pumpHz,c.pumpStrain,g);
 [Z,~,~,Rd]=impedance(c,r,F,x,g,0);Z=real(Z(1:Q,1:Q));
 [L,df,rf]=fick(c,r,F,x,g);[force,J,d]=sources(c,r,F,x,g,a,df,rf,Rd);
 f1=force;force=gamma*f1;J=gamma*J;
 xOld=x;[rhoOld,~,eOld,~,beta,kt,deOld]=props(F,x);mOld=m;sOld=s;old=p;
 ds=zeros(N,1);sf=g.avg*sOld;div=B'*dg(rf);
 adv=B'*dg(rf.*sf)-dg(sOld)*div;
 rhs=-B'*(df.*(B*sOld)+J);
 for it=1:7
  massCoef=m/dt;
  if F.kind==2,massCoef=massCoef.*(F.p0+old)./(F.p0+p);end
  cm=massCoef.*kt;bm=massCoef.*beta;
  H=[Z,-B,sparse(Q,N);div,dg(cm),dg(bm);adv,sparse(N,N),dg(m/dt)+L+B'*dg(rf.*q)*g.avg];
  [z,res]=solveEq(H,[force;cm.*old;rhs],g.ss);
  q=z(1:Q);p=z(Q+(1:N));diffS=z(Q+N+(1:N));chg=norm(diffS-ds,inf);
  ds=diffS;tmp=ds-comp;accNew=acc+tmp;s=st.initial(:,1)+accNew;x=[s,p+F.p0];m=V.*props(F,x);
  if it>=2&&chg<3e-14,break;end
 end
 inc(:,k)=ds;comp=(accNew-acc)-tmp;acc=accNew;
 if k>1,lte(k)=norm(ds-previous,inf)/2;end
 previous=ds;
 if ~all(s>=0&s<=1&isfinite(m))||chg>1e-12||lte(k)>5e-4||max(abs(ds))>.01,return;end
 remForce=force+B*p;
 wallLoad=gamma*(f1-d.body);
 work(k,:)=[q'*(gamma*d.body),q'*wallLoad,q'*(B*p),q'*(Z*q),norm(B'*q,inf)];
 power(k,:)=[q'*force,q'*(B*p),q'*(Z*q),q'*remForce,norm(remForce),norm(q)];
 if k==1,pp=zeros(N,4);end
 Jparts=[zeros(Q,1),d.osc,d.corr,d.metric];
 [~,~,~,~,bn,kn]=props(F,x);
 dm=mOld.*(kt.*pp+beta.*parts);
 drf=rf.^2.*(g.avg*((kt.*pp+beta.*parts)./rhoOld));
 ddf=df.*drf./rf;
 if F.kind==2,ddf=ddf-df.*(g.avg*pp)./(g.avg*xOld(:,2));end
 dforce=[d.body,zeros(Q,2),f1-d.body];
 if complete&&gamma>0&&k>1
  v=[dsA dpA];scale=max([abs(dsA);abs(dpA)/F.p0]);
  if scale>0
   step=1e-4/scale;
   [fp,jp]=pumpSource(c,r,F,g,xOld+step*v);
   [fm,jm]=pumpSource(c,r,F,g,xOld-step*v);
   dforce(:,1)=dforce(:,1)+gamma*(fp-fm)/(2*step);
   Jparts(:,1)=gamma*(jp-jm)/(2*step);
  end
 end
 for j=1:4
  dZ=impedance(c,r,F,xOld,g,0,eOld.*deOld.*parts(:,j));
  dforce(:,j)=dforce(:,j)-dZ(1:Q,1:Q)*q;
 end
 dpFlux=q.*drf;
 mR=dm/dt-B'*dpFlux;
 sR=(mOld.*parts-ds.*dm)/dt-B'*(Jparts+ddf.*(B*s)+dpFlux.*(g.avg*s))+s.*(B'*dpFlux);
 advN=B'*dg(rf.*(g.avg*s))-dg(s)*div;
 Jn=[Z,-B,sparse(Q,N);div,dg(m.*kn/dt),dg(m.*bn/dt);advN,sparse(N,N),dg(m/dt)+L+B'*dg(rf.*q)*g.avg];
 [za,ra]=solveEq(Jn,[dforce;mR;sR],g.ss);
 pp=za(Q+(1:N),:);parts=za(Q+N+(1:N),:);qa=sum(za(1:Q,:),2);
 dpA=sum(pp,2);dsA=sum(parts,2);
 flux=rf.*q;solute=flux.*(g.avg*s)+df.*(B*s)+J;
 fac=rf.*qa+sum(dpFlux,2);
 advDerivative=advDerivative+dt*fac.*(g.avg*s);
 current=[df.*(B*s),flux.*(g.avg*s),gamma*d.osc,gamma*d.corr,gamma*d.metric];
 ledger=ledger+dt*current;ledgerAbs=ledgerAbs+dt*abs(current);
 em=m-mOld+dt*(B'*flux);es=m.*s-mOld.*sOld+dt*(B'*solute);
 eu=[g.Au*(g.U(:,1:Q)*q-gamma*d.driftU),g.Av*(g.V(:,1:Q)*q-gamma*d.driftV)];
 vel=eu+gamma*d.massDrift;u=max(vecnorm(vel,2,2));acvel=max(hypot(g.Au*g.U(:,1:Q)*qa,g.Av*g.V(:,1:Q)*qa));
 [rho,~,eta]=props(F,x);Re=u*r.h*max(rho./eta);
 [cr,cellID]=max(dt*(abs(B)'*abs(flux))./m);loc(k,:)=[cr cellID dt*k];
 hist(k,:)=[max([a.res,res,ra]),a.energyError,a.massResidual,abs(sum(m)/st.total(1)-1),abs(m'*s/st.total(2)-1),...
 max(abs(em)./mOld),max(abs(es)./mOld),max(dt*(abs(B)'*abs(flux))./m),u,Re,max(abs(a.p))/F.p0,max(abs(a.ef)),...
 max(abs(ds)),chg,it,acvel,a.interfaceError,a.tractionError];
end
[ro,K,eta,~,beta,kt,de]=props(F,x);dk=zeros(N,1);
if F.kind==2
 R=(1-s)*F.RA+s*F.RB;cp=(1-s)*F.cpA+s*F.cpB;
 dk=((F.RB-F.RA)./cp-R*(F.cpB-F.cpA)./cp.^2).*dsA./x(:,2)-dpA./(K.*x(:,2));
else
 ra=exp(-p/F.KA)/F.rhoA;rb=exp(-p/F.KB)/F.rhoB;
 dk=kt.*(beta.*dsA+kt.*dpA)+ro.*((rb/F.KB-ra/F.KA).*dsA-((1-s).*ra/F.KA^2+s.*rb/F.KB^2).*dpA);
end
st.increments=inc;st.massFractionChange=acc;st.courant=loc;st.work=work;st.x=x;st.s=s;st.pressure=x(:,2);st.pressureExcess=p;st.rho=ro;st.kappa=1./K;st.eta=eta;st.bulkEta=c.bulkRatio*eta;
st.ac=struct('ds',dsA,'dp',dpA,'drho',ro.*(beta.*dsA+kt.*dpA),'dkappa',dk,'deta',eta.*de.*dsA,'parts',parts,...
 'initialContrast',st.initial(:,1)-st.total(2)/st.total(1),'diffusionRemainder',s-st.initial(:,1)-dsA);
st.V=vel;st.UE=eu;st.massFlux=flux;st.soluteFlux=solute;st.Jadv=(rf.*qa+sum(dpFlux,2)).*(g.avg*s);st.Jdiff=df.*(B*s);
st.lastSource=d;endField=fastSolve(c,r,F,x,c.pumpHz,c.pumpStrain,g);
[~,df,rf]=fick(c,r,F,x,g);[~,~,~,Rd]=impedance(c,r,F,x,g,0);
[~,~,st.pump]=sources(c,r,F,x,g,endField,df,rf,Rd);
st.Ps=p(1:g.nf)-st.pump.p11;st.history=hist;st.bounds=[min(s) max(s)];st.pumpBudget=full(endField.budget);
st.pumpForceScale=c.pumpStrain;
st.slowDiffusionNumber=dt*F.D/g.dy^2;
st.aleCheck=max(abs(st.Ps+st.pump.p11-p(1:g.nf)));
st.pump.velocity=[endField.uc endField.vc];st.pump.solidU=[g.Jx*endField.t g.Jy*endField.t]/(2i*pi*c.pumpHz);
st.exchange=[flux(g.il),solute(g.il)];st.localMass=[em es];ok=true;
st.budget=struct('gamma',gamma,'fullSourceDerivative',complete,'steps',nt,'localError',lte,...
 'signedFlux',ledger,'absoluteFlux',ledgerAbs,'massChange',-B'*ledger,'net',sum(-B'*ledger,1),...
 'advectiveTangent',advDerivative,'columns',["diffusion","advection","oscillation","transportProperty","ALEmetric"],...
 'fluxUnits',"kg/m",'power',power,'powerLabels',["source","pressure","dissipated","residual","residualNorm","flowNorm"],...
 'powerBalance',max(abs(power(:,1)+power(:,2)-power(:,3))),...
 'interfaceCancellation',norm(full(sum(B(g.il,:),2)).*flux(g.il),inf));
st.geometryVolumeError=d.geometryVolume;st.amplitude=[norm(endField.p),norm(endField.q),norm(f1),norm(d.R,'fro')];
end

function b=physicalBand(c,r,F,x)
[rho,K,eta,~,~,kt]=props(F,x);
j=(c.N*c.Ny+1):size(x,1);Kp=1./kt(j);
vs=sqrt(r.md/(r.rd+r.phi*max(rho)));vp=sqrt((r.Kd+4*r.md/3)/(r.rd+r.phi*max(rho)));
vs=.95*vs;vp=.95*vp;ell=max(c.L,c.H);
mic=c.WoMicroLimit*2*min(eta./rho)/(pi*c.hMicro^2);
fb=(r.phi-r.pc)*min(eta(j)./rho(j))/(2*pi*r.T*r.perm);
b.limits=[mic,.05*vp/c.L,.05*vs/c.L,c.longWaveLimit*vs/(2*pi*ell),c.biotLimit*fb];
labels=["micro inertia","P wavelength","S wavelength","RVE","Biot"];
[b.upper,id]=min(b.limits);b.control=labels(id);
b.slowRate=F.D*(2*pi/c.L)^2;
b.lower=b.slowRate/(2*pi*c.freezeLimit);
b.vs=vs;b.vp=vp;b.fb=fb;b.fI=2*min(eta./rho)/(pi*r.h^2);
b.fThermal=4*F.DT/(pi*r.h^2);b.poreDiameter=2*sqrt(8*r.T*r.perm/r.phi);
b.hOverL=r.h/c.L;b.poreOverL=b.poreDiameter/c.L;
Lb=r.Kd+4*r.md/3;al=1-r.Kd/r.Kg;Mb=1./((al-r.phi)/r.Kg+r.phi./Kp);
Db=r.perm*Lb*Mb./(eta(j).*(Lb+al^2*Mb));
b.Db=[min(Db),max(Db)];b.fd=b.Db/(2*pi*(c.L/2)^2);
b.fMicroDiff=median(r.alpha^2*Kp./(6*pi*eta(j)));
D=1/r.Kd-1/r.Kh;tr=3*median(eta(j))*D/(8*r.alpha^2*r.pc);
b.fFrameSLS=sqrt(r.Kh/r.Kd)/(2*pi*tr);
b.microPeakCondition=b.fFrameSLS/b.fMicroDiff;
b.fThermalWallRatio=sqrt(F.DT/(pi*b.upper))/r.h;
b.fastDOverH2=F.D/r.h^2;
b.inertialRatio=b.upper/b.fI;
b.adiabaticK=mean(K);
end

function [k,q,err]=tangent(c,r,F,st,f,g,a,check)
x=st.x;v=[st.ac.ds st.ac.dp];scale=max([norm(v(:,1),inf),norm(v(:,2),inf)/F.p0]);
k=0;q=0;err=nan(1,5);if scale==0,return;end
v=v/scale;
for j=1:1+double(check)
 h=.005/2^(j-1);
 plus=fastMatrix(c,r,F,x+h*v,f,g);minus=fastMatrix(c,r,F,x-h*v,f,g);
 z=a.lin(((minus-plus)*a.solution)/(2*h));
 dk=z(end)*scale;
 if j==1,k=dk;else
  ap=fastSolve(c,r,F,x+2*h*v,f,1,g);am=fastSolve(c,r,F,x-2*h*v,f,1,g);
  ap2=fastSolve(c,r,F,x+h*v,f,1,g);am2=fastSolve(c,r,F,x-h*v,f,1,g);
  half=(ap2.sigma-am2.sigma)*scale/(2*h);
  direct=[half,(ap.sigma-am.sigma)*scale/(4*h)];
  dif=max(abs([k-dk,k-direct]));
  dq=@(u)(imag(u)-real(u)*imag(a.sigma)/real(a.sigma))/real(a.sigma);
  dqerr=max(abs([dq(k-dk),dq(k-direct)]));
  err=[dif,dif/abs(k),dqerr,dqerr/abs(dq(k)),eps(real(a.sigma))*scale/(2*h)];
 end
end
q=(imag(k)-real(k)*imag(a.sigma)/real(a.sigma))/real(a.sigma);
end

function v=benchmarks(c,rock)
h=c.hRef;rho=1000;eta=.001;K=2.2e9;M0=h^3/(12*eta);
ny=c.Ny;dy=h/(2*ny);L=spdiags([ones(ny,1),-2*ones(ny,1),ones(ny,1)],-1:1,ny,ny)/dy^2;
L(1,1)=-1/dy^2;L(end,end)=-3/dy^2;
y=((1:ny)'-.5)*dy;f=[.01 10 100 345];a=c.L/2;
n=600;dx=a/n;D=spdiags(ones(n,1)*[-1 2 -1],-1:1,n,n)/dx^2;
D(1,1)=1/dx^2;D(n,n)=3/dx^2;xx=((1:n)'-.5)*dx;
for j=1:numel(f)
 w=2*pi*f(j);z=sqrt(1i*w*rho/eta);
 u=(1i*w*rho*speye(ny)-eta*L)\ones(ny,1);
 ue=(1-cosh(z*y)/cosh(z*h/2))/(1i*w*rho);
 M=mobility(h,rho,eta,w);Mn=2*dy*sum(u);
 pow=2*dy*u'*(-eta*L+1i*w*rho*speye(ny))*u;
 b=sqrt(1i*w*h/(M*K));pe=1-cosh(b*xx)/cosh(b*a);
 p=(M*D+1i*w*h/K*speye(n))\(1i*w*h/K*ones(n,1));
 U=K*(1-tanh(b*a)/(b*a));un=mean(p)*K;
 v.local(j,:)=[f(j),abs(Mn/M-1),norm(u-ue)/norm(ue),abs(pow/conj(Mn)-1),...
 norm(p-pe)/norm(pe),abs(un/U-1),un/h,un,b^2];
end
v.localNames=["Hz","admittanceError","profileError","powerError","pressureError","meanError","stiffness","fluidK","decaySquared"];
w=1e-4;M=mobility(h,rho,eta,w);v.low=abs(M/M0-1);
v.pressureLimits=[abs(1i*w*h*a^2/(3*M*K)),abs(tanh(1e5+1i*1e5)/(1e5+1i*1e5))];
for j=1:2
 w=[1e-7 1e10]*c.fluid(2).DT/h^2;
 t=(1i*w(j)*speye(ny)-c.fluid(2).DT*L)\(1i*w(j)*ones(ny,1));
 v.thermal(j)=norm(t-(j-1),inf);
end
for k=1:6
 r=rock(k);F=c.fluid(1).classic;
 m=gurevich_full_model(r,F,[0 logspace(-8,23,180)]);
 [Ku,mu]=mavko_jizba_modulus(r,F);
 [~,direct]=modified_frame_bulk(r.Kd,r.Kh,r.Kg,r.pc,m.U);
 v.micro(k,:)=[abs(m.M(1)/r.Kd-1),abs(m.K(end)/Ku-1),abs(m.mu(end)/mu-1),max(abs(m.M./direct-1)),min(m.QK),r.pc];
 v.stiffPhiSensitivity(k)=gassmann_modulus(r.Kd,r.Kg,F.K,r.phi-r.pc)-m.K(1);
 ratio=r.Kd/r.Kh;u=sqrt(1/ratio);M=r.Kd*(1+1i*u)/(1+1i*ratio*u);
 v.sls(k)=abs(imag(M)/real(M)-(r.Kh-r.Kd)/(2*sqrt(r.Kh*r.Kd)));
end
z=sqrt(-1i)*logspace(-1,2,40);
v.bessel=max(abs(bessel_factor(z)-(1-2*besselj(1,z,1)./(z.*besselj(0,z,1)))));
end

function w=gradedWidths(n,beta)
assert(n>=2&&beta>=0);t=(0:n)/n;
if beta==0,e=t;else,e=t.^beta;end
w=diff(e);assert(all(w>0)&&abs(sum(w)-1)<1e-12);
end

function T=permeabilityAudit(c,bg)
a=zeros(numel(bg),8);mD=9.869233e-16;
for k=1:numel(bg)
 r=bg(k);vf=r.h/c.H;kf=r.h^2/12;kpar=(1-vf)*r.perm+vf*kf;
 isref=abs(r.P-c.Pref)<1;err=abs(kpar-r.bulkReferencePerm)/r.bulkReferencePerm;
 a(k,:)=[r.P/1e6,r.bulkReferencePerm/mD,r.perm/mD,r.h*1e6,vf*kf/mD,kpar/mD,double(isref),err];
end
T=array2table(a,'VariableNames',{'EffectiveMPa','BulkReference_mD','Matrix_mD','Aperture_um','SlitContribution_mD','PredictedParallel_mD','IsReferencePressure','RelativeToReference'});
assert(all(T.Matrix_mD>0)&&any(T.IsReferencePressure)&&all(T.RelativeToReference(logical(T.IsReferencePressure))<1e-10),'Reference permeability balance failed');
end

function M=mobility(h,rho,eta,w)
z2=1i*w.*rho*h^2./(4*eta);z=sqrt(z2);M=complex(zeros(size(z)));small=abs(z)<.03;
M(small)=h^3./(12*eta(small)).*(1-2*z2(small)/5+17*z2(small).^2/105);
M(~small)=h./(1i*w*rho(~small)).*(1-tanh(z(~small))./z(~small));
end

function V=velocityStudy(c,rock,obs)
F=c.fluid(1).classic;freq=[1e6 .6e6];W=[];useBiot=false(6,2);wo=F.rho*2*pi*freq*c.hMicro^2/(4*F.eta);
for k=1:numel(rock)
 r=rock(k);rho=r.rd+r.phi*F.rho;g=waves(gassmann_modulus(r.Kd,r.Kg,F.K,r.phi),r.md,rho,0);
 [K,mu]=mavko_jizba_modulus(r,F);mj=waves(K,mu,rho,0);
 b=biot_model(r,F,freq);s=gurevich_full_model(r,F,freq);vv=[s.Vp(1) s.Vs(2)];
 fc=r.phi*F.eta/(2*pi*r.T*F.rho*r.perm);
 for j=1:2
  useBiot(k,j)=freq(j)>c.biotLimit*fc;
  if useBiot(k,j)
   rr=r;rr.Kd=s.M(j);rr.md=s.mu(j);v=biot_model(rr,F,freq(j));
   if j==1,vv(j)=v.Vp;else,vv(j)=v.Vs;end
  end
 end
 W=[W;r.P/1e6 obs.DryVp(k) obs.DryVs(k) obs.SatVp(k) obs.SatVs(k) g.Vp g.Vs mj.Vp mj.Vs b.Vp(1) b.Vs(2) s.Vp(1) s.Vs(2) vv];
end
V.data=array2table(W,'VariableNames',{'EffectiveMPa','DryVp','DryVs','ObsVp','ObsVs','GassVp','GassVs','MJVp','MJVs','BiotVp','BiotVs','ClassicVp','ClassicVs','NewMicroVp','NewMicroVs'});
models=["Gassmann";"Mavko-Jizba";"Biot";"Classic Squirt";"Micro limit + Biot where needed"];
errP=zeros(5,1);errS=errP;for j=1:5,errP(j)=sqrt(mean((W(:,2*j+4)-W(:,4)).^2));errS(j)=sqrt(mean((W(:,2*j+5)-W(:,5)).^2));end
V.rmse=table(models,errP,errS,'VariableNames',{'Model','RMSE_Vp_ms','RMSE_Vs_ms'});V.useBiot=useBiot;V.Wo2=wo;
if any(wo>c.WoMicroLimit),warning('Figure 10: assumed micro aperture fails selected Wo threshold.');end
end

function y=gurevich_full_model(r,F,f)
assert(r.pc<=r.phi&&r.ps>0&&r.ps<=r.phi&&r.phi<1)
[U,x]=squirt_fluid_modulus(f,F,r.alpha);
M=modified_frame_bulk(r.Kd,r.Kh,r.Kg,r.pc,U);
mu=modified_frame_shear(r.md,r.Kd,M);
K=gassmann_modulus(M,r.Kg,F.K,r.ps);
y=waves(K,mu,r.rd+r.phi*F.rho,f);y.M=M;y.U=U;y.x=x;y.Qm=imag(M)./real(M);
assert(all(isfinite([K(:);mu(:);y.Vp(:);y.Vs(:)])),'Nonfinite response')
end

function [x,k,D]=squirt_wavenumber(f,F,alpha,a)
assert(isreal(f)&&all(f(:)>=0)&&F.K>0&&F.eta>0&&alpha>0);
x=sqrt(-3i*(2*pi*f)*F.eta/(alpha^2*F.K));
if nargout>1
 assert(nargin==4&&a>0);h=2*a*alpha;
 D=12*F.eta/h^3;k=sqrt(-1i*(2*pi*f)*h*D/F.K);
end
end

function [K,x]=squirt_fluid_modulus(f,F,alpha)
x=squirt_wavenumber(f,F,alpha);K=F.K*bessel_factor(x);
end

function b=bessel_factor(x)
b=complex(zeros(size(x))); t=abs(x)<.01; w=x(t).^2;
b(t)=-w/8-w.^2/48-11*w.^3/3072;
u=x(~t); b(~t)=-besselj(2,u,1)./besselj(0,u,1);
assert(all(isfinite(b(:))),'Invalid Bessel ratio')
end

function [K,direct]=modified_frame_bulk(Kd,Kh,Kg,pc,U)
assert(Kd>0&&Kh>=Kd&&Kh<Kg&&pc>=0)
D=1/Kd-1/Kh; H=pc*(1-U/Kg);
if D==0
 K=Kd+zeros(size(U));direct=K;return
elseif pc==0
 K=Kh+zeros(size(U));K(U==0)=Kd;direct=K;return
end
K=1./(1/Kh+D*H./(D*U+H));
if nargout>1
 direct=Kd+zeros(size(U));m=U~=0;
 direct(m)=1./(1/Kh+1./(1/D+1./(pc*(1./U(m)-1/Kg))));
end
end

function mu=modified_frame_shear(md,Kd,K)
assert(md>0&&Kd>0);mu=1./(1/md-(4/15)*(1/Kd-1./K));
end

function [K,C]=gassmann_modulus(M,G,F,p)
assert(p>0&&p<1&&F>=0&&G>0)
if F==0,K=M;C=K;return;end
K=M+(1-M/G).^2./(p/F+(1-p)/G-M/G^2);
if nargout>1
 A=1./M-1/G;B=p*(1/F-1/G); C=1./(1/G+A*B./(A+B));
end
end

function y=waves(K,mu,rho,f)
M=K+4*mu/3;sp=sqrt(rho./M);ss=sqrt(rho./mu);
y.K=K;y.mu=mu;y.Vp=1./real(sp);y.Vs=1./real(ss);
y.QK=imag(K)./real(K);y.QP=imag(M)./real(M);y.QS=imag(mu)./real(mu);
y.QPprop=-2*imag(sp)./real(sp);y.QSprop=-2*imag(ss)./real(ss);
y.AP=-2*pi*f.*imag(sp);y.AS=-2*pi*f.*imag(ss);
end

function z=fit_closure(P,K,G,mode)
assert(all(diff(P)>0)&all(K>0));m=max(K);
cap=[m G*(1-1e-8) min(.999*G,m+max(0,K(end)-K(end-2)))];
lo=1/cap(mode); hi=1/m;d=1./K;
lp=fminbnd(@cost,log(min(P)/10),log(10*max(P)),optimset('TolX',1e-10));
[err,c,a]=cost(lp);z.Kh=1/c;if c==hi,z.Kh=m;end
z.Ph=exp(lp);z.pc0=a*z.Ph;z.pc=z.pc0*exp(-P/z.Ph);z.rmse=sqrt(err/numel(P))*1e-9;
z.pred=1./(c+z.pc/z.Ph);
 function [e,b,u]=cost(t)
  x=exp(-P/exp(t));v=[ones(size(x)),x]\d;
  b=min(hi,max(lo,v(1)));u=max(0,x'*(d-b)/(x'*x));e=sum(((d-b-u*x)*1e9).^2);
 end
end

function y=biot_model(r,F,f)
assert(all(f(:)>0)&&r.perm>0&&r.T>=1);
p=r.phi;rhof=F.rho;rho=r.rd+p*rhof;w=2*pi*f;
b=1-r.Kd/r.Kg;M=1/(p/F.K+(b-p)/r.Kg);H=r.Kd+4*r.md/3+b^2*M;
z=sqrt(-1i*w*rhof*8*r.T*r.perm/(p*F.eta));
m=(rhof*r.T/p)./bessel_factor(z);
A=M*(H-b^2*M);B=rho*M+H*m-2*b*M*rhof;C=rho*m-rhof^2;
d=sqrt(B.^2-4*A*C);
s1=sqrt(2*C./(B+d));s2=sqrt((B+d)/(2*A));
flip=real(s1)>real(s2);sp=s1;sp(flip)=s2(flip);slow=s2;slow(flip)=s1(flip);
ss=sqrt((rho-rhof^2./m)/r.md);
y.Vp=1./real(sp);y.Vs=1./real(ss);y.slow=1./real(slow);
y.QPprop=-2*imag(sp)./real(sp);y.QSprop=-2*imag(ss)./real(ss);
y.AP=-w.*imag(sp);y.AS=-w.*imag(ss);y.fc=p*F.eta/(2*pi*r.T*rhof*r.perm);
y.res=abs((rho-H*sp.^2).*(m-M*sp.^2)-(rhof-b*M*sp.^2).^2)./(rho*abs(m));
end

function [K,mu,Km]=mavko_jizba_modulus(r,F,firstOrder)
if nargin<3,firstOrder=false;end
if firstOrder
 Km=1/(1/r.Kh+r.pc*(1/F.K-1/r.Kg));
else
 Km=modified_frame_bulk(r.Kd,r.Kh,r.Kg,r.pc,F.K);
end
mu=modified_frame_shear(r.md,r.Kd,Km);K=gassmann_modulus(Km,r.Kg,F.K,r.ps);
end

function b=staticCheck(r,F,st,g)
W=dg(g.wq);X=g.Ex-g.Ediv/3;Y=g.Ey-g.Ediv/3;Z=g.Ez-g.Ediv/3;
C=r.Kd*(g.Ediv'*W*g.Ediv)+r.md*(2*(X'*W*X+Y'*W*Y+Z'*W*Z)+g.Es'*W*g.Es)+g.Contact;
q=g.nq+1:g.ie-1;j=g.ie;
alpha=1-r.Kd/r.Kg;
d=sum(g.Dfluid,1)+alpha*sum(g.Bdiv,1);
[~,~,~,~,~,kt]=props(F,st.x);
S=sum(g.poreV.*kt)+sum(g.vb)*(alpha-r.phi)/r.Kg;
u=C(q,q)\[-C(q,j),d(q)'];
b.dry=full((C(j,j)+C(j,q)*u(:,1))/g.Vtot);
b.alpha=full((d(j)+d(q)*u(:,1))/g.Vtot);
b.storage=full((S+d(q)*u(:,2))/g.Vtot);
b.K0=b.dry+b.alpha^2/b.storage;
end

function [rock,map]=pressureTable(raw,c)
conf=[5 20 40 5 20 40]'*1e6;fluid=[1;1;1;2;2;2];
pore=[c.fluid(fluid).p0]';P=conf-c.alphaStress*pore;
p=[raw.P];pall=unique([p P']);rock=repmat(raw(1),size(pall));
for k=1:numel(pall)
 pk=pall(k);a=raw(1);a.P=pk;a.pc=a.pc0*exp(-pk/a.Ph);
 if pk>=min(p)
  a.Kd=1/interp1(p,1./[raw.Kd],pk,'pchip');
  a.md=1/interp1(p,1./[raw.md],pk,'pchip');
  a.phi=interp1(p,[raw.phi],pk,'pchip');
 else
  dc=(a.pc-raw(1).pc)/a.Ph;
  a.Kd=1/(1/raw(1).Kd+dc);a.md=1/(1/raw(1).md+4*dc/15);
  a.phi=raw(1).phi+a.pc-raw(1).pc;
 end
 a.rd=(1-a.phi)*a.rho;a.ps=a.phi;rock(k)=a;
end
[~,ix]=ismember(P,pall);extrapolated=P<min(p);confGauge=conf-101325;poreGauge=pore-101325;
map=table(fluid,conf,pore,P,confGauge,poreGauge,ix,extrapolated);
map.Properties.VariableUnits={'','Pa','Pa','Pa','Pa','Pa','',''};
map.Properties.Description='Absolute pressure, compliance extrapolation below 5 MPa';
assert(all(ix>0)&&all([rock.Kd]>0)&&all([rock.md]>0))
end

function t=baseline(c,raw)
[~,i]=min(abs([raw.P]-20e6));bg=backgroundInputs(raw,c);r=bg(i);
g=geometry(c,r);h=relaxGeometry(g,c,r);
for k=1:2
 F=c.fluid(k);s=prepareState(c,r,F,1,g);b=physicalBand(c,r,F,s.x);
 [fc,neg]=fminbnd(@(z)classicObjective(z,raw(i),F.classic),log(1),log(1e10));
 [fx,m]=fminbnd(@(z)specObjective(z,c,r,F,s,g,h),log(1e3),log(1e9));
 t(k,:)=[exp(fc),-neg,exp(fx),-m,b.upper];
end
old=[613055 .0282969 571061.46 .02822727 373.2;593005 .00557866 3550087 .00385822 389.35];
disp(t);assert(all(abs(t./old-1)<.01,'all'),'20 MPa reference regression')
end
function val=classicObjective(z,r,F)
a=gurevich_full_model(r,F,exp(z));val=-a.QK;
end
function val=specObjective(z,c,r,F,s,g,h)
v=relaxSolve(c,r,F,s,exp(z),g,h,false);val=-imag(v(1))/real(v(1));
end

function [u,ac,pk,cover]=scan(c,r,F,st,g,f,fullScan)
m=numel(f);K=zeros(1,m);dk=K;dq=K;budget=zeros(m,18);checks=zeros(m,5);err=nan(m,5);loc=zeros(m,2);
for j=1:m
 a=fastSolve(c,r,F,st.x,f(j),1,g);K(j)=a.sigma;
 budget(j,:)=full(a.budget);checks(j,:)=[a.res a.massResidual a.energyError a.interfaceError a.tractionError];
 loc(j,:)=[max(abs(a.p(1:g.nf))),max(hypot(abs(a.uc),abs(a.vc)))];
 [dk(j),dq(j),err(j,:)]=tangent(c,r,F,st,f(j),g,a,fullScan&&(ismember(j,[1 ceil(m/2) m])||f(j)==c.pumpHz||abs(a.budget(5)-1)<1e-6));
end
Q=imag(K)./real(K);
u=struct('f',f,'K',K,'Q',Q,'budget',budget,'errors',checks,'local',loc);
ac=st.ac;ac.dK=dk;ac.dReK=real(dk);ac.dImK=imag(dk);ac.dQ=dq;ac.tangentError=err;
idx=find(Q(2:end-1)>Q(1:end-2)&Q(2:end-1)>=Q(3:end))+1;
peaks=zeros(0,3);audit=zeros(0,8);
if fullScan
 for j=idx
  il=find(f<f(j)*exp(-1e-5),1,'last');ir=find(f>f(j)*exp(1e-5),1);
  if isempty(il),il=1;end
  if isempty(ir),ir=m;end
  left=log(f(il));right=log(f(ir));
  t=fminbnd(@(v)objective(v,c,r,F,st,g),left,right,optimset('TolX',1e-8));
  a=fastSolve(c,r,F,st.x,exp(t),1,g);q0=imag(a.sigma)/real(a.sigma);
  margin=q0-max(Q([il ir]));
  valid=margin>100*eps(max(Q))&&min(t-left,right-t)>1e-7&&all(abs(log(peaks(:,1))-t)>1e-6);
  audit(end+1,:)=[f(j),f(j+1)-f(j-1),f(il),f(ir),exp(t),q0,margin,valid];

  if valid,peaks(end+1,:)=[exp(t),q0,real(a.sigma)];end
 end
end
[mx,id]=max([Q peaks(:,2)']);freq=[f peaks(:,1)'];slope=diff(log(Q))./diff(log(f));
pk=struct('interior',peaks,'maxAt',freq(id),'maximum',mx,'endpoint',ismember(id,[1 m]),...
 'shoulderCandidates',f(find(abs(slope(1:end-1))<.1&abs(slope(2:end))<.1)+1));
pk.candidateAudit=audit;
pk.auditColumns=["candidateHz","adjacentSpanHz","leftHz","rightHz","optimumHz","Qinv","Qmargin","verified"];
pk.bandMaximum=mx;pk.peakInBand=~isempty(peaks);pk.peakHz=NaN;
if pk.peakInBand,[~,ip]=max(peaks(:,2));pk.peakHz=peaks(ip,1);end
pk.endSlope=slope(end);
high=(~isempty(peaks)&&slope(end)<0&&Q(end)<.01*mx);
cover=struct('lowSlope',slope(1),'highSlope',slope(end),'lowTail',abs(slope(1)-1)<.1,...
 'postPeak',~isempty(peaks)&&slope(end)<0,'highPlateauVerified',high);
cover.reason="";if ~high,cover.reason="highPlateauVerified=0";end
end

function y=objective(t,c,r,F,st,g)
a=fastSolve(c,r,F,st.x,exp(t),1,g);y=-imag(a.sigma)/real(a.sigma);
end

function [ab,rel]=compare(u,v)
ab=max(abs(u-v),[],2);rel=ab./max(abs(v),[],2);
end

function y=metrics(u,a,s)
y=[u.K;u.Q;u.local';a.dK;a.dQ;repmat([max(abs(a.ds));max(s.history(:,9));max(s.history(:,16))],1,numel(u.f))];
end

function h=relaxGeometry(g,c,r)
N=g.N;nb=numel(g.b);ns=g.nt-g.nq;ids=g.nq+1:g.nt;
edge=[g.ix(:,1);g.il(:);g.ib(:)];mp=[repmat((1:N)',g.M,1);N+(1:nb)'];
from=mp(g.from(edge));to=mp(g.to(edge));ne=numel(edge);nc=N+nb;
B=sparse([(1:ne)';(1:ne)'],[from;to],[ones(ne,1);-ones(ne,1)],ne,nc);
macro=sparse(1,ns,1,1,ns);aff=linspace(-c.L/2,c.L/2,N+1)'/3*macro;
wall=g.wallX(:,ids);gridx=(aff+wall)/2;
Df=r.h*diff(gridx,1,1)+2*g.dx*g.wallV(:,ids)+(g.vf/3)*macro;
D0=g.Bdiv(:,ids);
assert(norm(sum(Df,1)+sum(D0,1)-g.Vtot*macro,inf)<1e-11,'Intrinsic geometric volume identity');
T=[sparse(ones(nc,1)),[speye(nc-1);sparse(1,nc-1)]];BT=B*T;
assert(nnz(BT(:,1))==0,'Constant pressure null mode');
E=g.Ediv(:,ids);X=g.Ex(:,ids)-E/3;Y=g.Ey(:,ids)-E/3;Z=g.Ez(:,ids)-E/3;Sh=g.Es(:,ids);

[~,~,blocks,~]=dmperm(B.'*B+speye(nc));assert(numel(blocks)==2&&norm(B*ones(nc,1),inf)==0)
P=g.sa(ids,:);P=P(:,any(P,1));ns=size(P,2);
Pr=mirror(N,g.Mb+1,1);np=size(Pr,2);
T=Pr*[sparse(ones(np,1)),[speye(np-1);sparse(1,np-1)]];
h=struct('B',B,'T',T,'BT',B*T,'Pr',Pr,'BP',B*Pr,'Df',Df*P,'D0',D0*P,'E',E*P,'X',X*P,...
 'Y',Y*P,'Z',Z*P,'Sh',Sh*P,'Contact',P.'*g.Contact(ids,ids)*P,'ns',ns,'np',np,...
 'N',N,'nc',nc,'ell',sparse(ns,1,g.Vtot,ns,1),'volumeError',norm(sum(Df)+sum(D0)-g.Vtot*macro,inf)/g.Vtot);
assert(nnz(h.BT(:,1))==0)
end
function z=thermalShape(w,ap,DT)
if w==0,z=0;return;elseif isinf(w),z=1;return;end
b=1i*w*ap^2/(4*DT);
if abs(b)<1e-3,z=b/3-2*b^2/15+17*b^3/315;else,a=sqrt(b);z=1-tanh(a)/a;end
end

function b=localTerms(c,r,F,x,w,g)
N=g.N;nf=g.nf;[rho,K,eta,s]=props(F,x);Kb=K(g.b);if F.kind==2,Kb=x(g.b,2);end

if w==0,U=zeros(size(Kb));elseif isinf(w),U=Kb;else,U=Kb.*bessel_factor(sqrt(-3i*w*eta(g.b)./(r.alpha^2*Kb)));end
Km=modified_frame_bulk(r.Kd,r.Kh,r.Kg,r.pc,U);mu=modified_frame_shear(r.md,r.Kd,Km);
alpha=1-Km/r.Kg;Sb=(alpha-r.phi)/r.Kg+r.phi./Kb;
if F.kind==1
 kap=1./K(1:nf);
else
 cp=(1-s(1:nf))*F.cpA+s(1:nf)*F.cpB;
 kap=1./x(1:nf,2)-thermalShape(w,r.h,F.DT)./(rho(1:nf).*cp*c.T);
end
kap=mean(reshape(kap,N,g.M),2);C=[g.vf.*kap;g.vb.*Sb];
y=(0:g.M)*g.dy;mob=sum((2/3)*diff(y.^3)./reshape(eta(1:nf),N,g.M),2);
rf=g.dx/2*(1./mob(1:end-1)+1./mob(2:end));
T=reshape(r.perm./eta(g.b),N,g.Mb);
rx=g.dx./(2*g.db).*.5.*(1./T(1:end-1,:)+1./T(2:end,:));
ry=(g.db(1:end-1)./(2*T(:,1:end-1))+g.db(2:end)./(2*T(:,2:end)))/(2*g.dx);
ri=g.db(1)/2./(2*g.dx*T(:,1));res=[rf;ri;rx(:);ry(:)];
assert(all(isfinite(res))&&all(res>0)&&all(real(C)>0)&&all(isfinite(C)),'Intrinsic constitutive terms');
b=struct('kbInv',1./Kb,'C',C,'res',res,'Km',Km,'mu',mu,'kap',kap,'alpha',alpha);
end

function b=relaxTerms(c,r,F,x,w,g,h)
b=localTerms(c,r,F,x,w,g);
Km=b.Km;mu=b.mu;alpha=b.alpha;
W=@(v)spdiags(v,0,numel(v),numel(v));qc=g.qcell;
S=h.E'*W(g.wq.*Km(qc))*h.E+h.X'*W(2*g.wq.*mu(qc))*h.X+h.Y'*W(2*g.wq.*mu(qc))*h.Y+h.Z'*W(2*g.wq.*mu(qc))*h.Z+h.Sh'*W(g.wq.*mu(qc))*h.Sh+h.Contact;
Ds=[h.Df;W(alpha)*h.D0];

b.S=S;b.Ds=Ds;
end

function [A,b,T,BT]=relaxMatrix(c,r,F,x,w,g,h)
b=relaxTerms(c,r,F,x,w,g,h);
if w<2*pi*c.switchHz,T=h.T;BT=h.BT;else,T=h.Pr;BT=h.BP;end
D=T.'*b.Ds;C=T.'*dg(b.C)*T;L=BT.'*dg(1./b.res)*BT;
A=[b.S,-D.',-h.ell;-D,-C-L/(1i*w),sparse(h.np,1);-h.ell.',sparse(1,h.np+1)];
end

function [row,check,S]=relaxSolve(c,r,F,st,f,g,h,verify)
w=2*pi*f;x=st.x;
[A,b,T,BT]=relaxMatrix(c,r,F,x,w,g,h);
n=size(A,1);sc=ones(n,1);M=A;
for it=1:4
 z=1./sqrt(full(max(abs(M),[],2)));M=dg(z)*M*dg(z);sc=sc.*z;
end
rhs=zeros(n,1);rhs(n)=-g.Vtot*sc(n);
luM=decomposition(M,'lu');t=luM\rhs;t=t+luM\(rhs-M*t);
y=sc.*t;res=norm(M*t-rhs,inf)/(norm(abs(M)*abs(t)+abs(rhs),inf));
u=y(1:h.ns);pz=y(h.ns+(1:h.np));p=T*pz;q=(BT*pz)./b.res;K=y(n);qc=g.qcell;
ev=h.E*u+p(h.N+qc)/r.Kg;dev=[h.X*u,h.Y*u,h.Z*u,h.Sh*u/sqrt(2)];
W=w/2*imag(K)*g.Vtot;
Dm=w/2*sum(g.wq.*(imag(b.Km(qc)).*abs(ev).^2+2*imag(b.mu(qc)).*sum(abs(dev).^2,2)));
loss=.5*b.res.*abs(q).^2;
parts=[Dm,sum(loss(1:h.N-1)),sum(loss(h.N:2*h.N-1)),sum(loss(2*h.N:end)),...
 -w/2*sum(g.vf.*imag(b.kap).*abs(p(1:h.N)).^2)];
gap=abs(W-sum(parts));perr=gap/max(abs(W),sum(abs(parts)));
v=[st.ac.ds st.ac.dp];amp=max([abs(v(:,1));abs(v(:,2))/F.p0]);
dk=0;check=nan(1,12);
if nargout>2
 S=struct('y',y,'sc',sc,'M',M,'rhs',rhs,'T',T,'BT',BT,'lu',luM,'b',b,'p',p,'q',q,'u',u,'K',K,'err',0);
end
if amp>0
 v=v/amp;step=.0005;
 a1=localTerms(c,r,F,x+step*v,w,g);a2=localTerms(c,r,F,x-step*v,w,g);
 dKm=a1.Km-a2.Km;dmu=a1.mu-a2.mu;da=-dKm/r.Kg;
 wk=g.wq.*dKm(qc);wm=g.wq.*dmu(qc);
 su=h.E.'*(wk.*(h.E*u))+2*(h.X.'*(wm.*(h.X*u))+h.Y.'*(wm.*(h.Y*u))+h.Z.'*(wm.*(h.Z*u)))+h.Sh.'*(wm.*(h.Sh*u));
 pb=p(h.N+1:end);
 ru=su-h.D0.'*(da.*pb);
 rp=-T.'*([zeros(h.N,1);da.*(h.D0*u)]+(a1.C-a2.C).*p)-BT.'*((1./a1.res-1./a2.res).*(BT*pz))/(1i*w);
 rhsD=-sc.*[ru;rp;0]*amp/(2*step);td=luM\rhsD;dk=sc(end)*td(end);
 if nargout>2
  S.err=abs((t.'*(rhsD-M*td))/g.Vtot);
 end
 if verify
  storage=-sum(g.vb.*r.phi.*(a1.kbInv-a2.kbInv).*pb.^2)*amp/(2*step*g.Vtot);
  manual=amp/(2*step*g.Vtot)*(sum(g.wq.*(dKm(qc).*ev.^2+2*dmu(qc).*sum(dev.^2,2)))+...
   sum((a1.res-a2.res).*q.^2)/(1i*w)-sum(g.vf.*(a1.kap-a2.kap).*p(1:h.N).^2))+storage;
  dv=zeros(1,3);lin=dv;
  for k=1:3
   hh=.008/2^(k-1);
   Ap=relaxMatrix(c,r,F,x+hh*v,w,g,h);Am=relaxMatrix(c,r,F,x-hh*v,w,g,h);
   z=sc.*(luM\(sc.*((Am-Ap)*y)))*amp/(2*hh);lin(k)=z(end);
   yp=(dg(sc)*Ap*dg(sc))\rhs;ym=(dg(sc)*Am*dg(sc))\rhs;
   dv(k)=sc(end)*(yp(end)-ym(end))*amp/(2*hh);
  end
  dq=@(z)(imag(z)-imag(K)/real(K)*real(z))/real(K);
  err=max(abs([manual,lin,dv]-dk));eq=max(abs(dq([manual,lin,dv]-dk)));
  check=[condest(M),err,ratio(err,abs(dk)),eq,ratio(eq,abs(dq(dk))),norm(A-A.',1)/norm(A,1),...
    abs(manual-dk),abs(storage),eps(real(K))*amp/(2*hh),abs(diff(dv)),abs(dk)];
 end
end
row=full([K dk res perr gap W parts eps(real(K))*w*g.Vtot/2]);
assert(all(isfinite(row))&&real(K)>0,'Nonfinite constitutive solve')
end

function [K0,Ki]=relaxLimits(c,r,F,x,g,h)
b=relaxTerms(c,r,F,x,0,g,h);d=sum(b.Ds,1);S=b.S+d.'*d/sum(b.C);K0=limitStiffness(S,g.Vtot);
b=relaxTerms(c,r,F,x,Inf,g,h);S=b.S+b.Ds.'*spdiags(1./b.C,0,h.nc,h.nc)*b.Ds;Ki=limitStiffness(S,g.Vtot);
assert(Ki>=K0-1e-6&&K0>0,'Invalid relaxation limits');
end

function K=limitStiffness(S,V)
ns=size(S,1);u=[-(S(1:ns-1,1:ns-1)\S(1:ns-1,ns));1];K=real(u.'*S*u/V);
end

function y=ratio(a,b)
if b==0,y=NaN;else,y=a/b;end
end

function [s,v]=wideCurve(c,r,F,st,g,h,classic,band)
if classic
 K0=gassmann_modulus(r.Kd,r.Kg,F.classic.K,r.ps);
 Ki=mavko_jizba_modulus(r,F.classic);
 scales=r.alpha^2*F.classic.K/(6*pi*F.classic.eta);
else
 [K0,Ki]=relaxLimits(c,r,F,st.x,g,h);
 scales=[band.fd band.fMicroDiff];
 if F.kind==2,scales(end+1)=band.fThermal;end
 if band.microPeakCondition<1,scales(end+1)=band.fFrameSLS;end
end
amp=abs(Ki-K0);keys=[];rows=zeros(0,12);
left=-2;right=10;
values(log10(c.displayGrid));
for it=1:c.expand+1
 trial=linspace(left,right,(right-left)*c.coarse+1);
 data=values(trial);K=data(:,1).';Q=imag(K)./real(K);
 [a,b]=tests(trial,K,Q);
 if a&&b,break;end
 old=[left right];
 if ~a&&left>max(-10,-2-c.expand),left=left-1;end
 if ~b&&right<min(16,9+c.expand),right=right+1;end
 if isequal([left right],old),break;end
end
tt=linspace(left,right,2*c.dense*(right-left)+1);
rr=values(tt);K=rr(:,1).';Q=imag(K)./real(K);
base=1:2:numel(tt);mid=2:2:numel(tt);
coarse=peakList(tt(base),Q(base));fine=peakList(tt,Q);
v.doubled=peakError(coarse,fine);
erK=abs(real(K(mid)-(K(mid-1)+K(mid+1))/2));
erQ=abs(Q(mid)-(Q(mid-1)+Q(mid+1))/2);
v.midpoint=[max(erK)/amp max(erQ)/max(Q)];
sl=gradient(log(Q))./gradient(tt*log(10));
shoulder=abs(sl)<.15 & Q>1e-4*max(Q);
highCurve=erK>amp*2e-5 | erQ>max(Q)*1e-4 | shoulder(mid);
near=mid(highCurve);
extra=[(tt(near-1)+tt(near))/2 (tt(near+1)+tt(near))/2];
for k=1:size(fine,1)
 extra=[extra log10(fine(k,1))+(-5:5)/(8*c.dense)];
end
tt=unique([tt extra(extra>left&extra<right) log10(c.displayGrid)]);
rr=values(tt);K=rr(:,1).';Q=imag(K)./real(K);
pk=peakList(tt,Q);
tt=unique(round([tt,log10(pk(:,1).')],13));rr=values(tt);
K=rr(:,1).';Q=imag(K)./real(K);f=10.^tt;
s=struct('f',f,'K',K,'Q',Q,'K0',K0,'Kinf',Ki,'A',amp,'interior',pk);
[s.maximum,ii]=max(Q);s.maxAt=f(ii);s.endpoint=ismember(ii,[1 numel(Q)]);
s.peakHz=NaN;if ~s.endpoint&&~isempty(pk),[~,ip]=max(pk(:,2));s.peakHz=pk(ip,1);end
raw=linspace(left,right,numel(shoulder));s.shoulders=10.^raw(shoulder);
s.slopes=gradient(log(Q))./gradient(log(f));
v.peakInBand=pk(:,1)>=band.lower&pk(:,1)<=band.upper;
v.scalesHz=scales;v.testedBounds=[f(1) f(end)];v.searchExpansions=[-2-left right-9];
v.limits=[K0 Ki];v.A=amp;v.absError=abs(real(K([1 end]))-v.limits);
v.relative=v.absError/amp;v.tailRatio=Q([1 end])/max(Q);
v.slopes=s.slopes([1 end]);v.peaks=pk;v.endpoint=s.endpoint;
[v.low,v.high,v.endVariation]=tests(tt,K,Q);
v.resolved=amp>100*eps(K0)&&max(Q)>100*eps;
v.covered=v.resolved&&v.low&&v.high&&~s.endpoint&&~isempty(pk);
v.densityOK=all(v.doubled<=[.01 .005])&&v.midpoint(1)<=.005&&v.midpoint(2)<=.005;
v.numeric=v.densityOK&&all(Q>=0)&&all(isfinite(K));
v.reason="";
if Ki<K0,v.reason="Kinf<K0";v.covered=false;
elseif ~v.resolved,v.reason="amplitude=0 or low SNR";
elseif ~v.covered,v.reason="coverage=0";
end
if ~classic
 s.dK=rr(:,2).';s.dReK=real(s.dK);s.dImK=imag(s.dK);
 s.dQ=(s.dImK-Q.*s.dReK)./real(K);
 s.budget=real(rr(:,6:12));s.errors=real(rr(:,3:5));
 v.maxErrors=max(s.errors,[],1);v.volumeError=h.volumeError;
 v.passive=all(s.budget(:,2:6)>=0,'all')&&all(Q>=0);
 v.numeric=v.numeric&&v.passive&&v.maxErrors(1)<=1e-8&&v.maxErrors(2)<=1e-4&&v.volumeError<=1e-8;
 [~,id]=max(abs(s.dK));[~,iq]=max(abs(s.dQ));
 ids=unique([1 ii id iq numel(f)]);
 sh=s.shoulders;
 if numel(sh)>6,sh=sh(round(linspace(1,numel(sh),6)));end
 [~,ir]=max(abs(s.dReK));[~,im]=max(abs(s.dImK));
 target=unique([c.pumpHz band.fI pk(:,1).' sh f([ids ir im])]);
 s.tangentCheck=zeros(numel(target),13);
 for k=1:numel(target)
  [~,z]=relaxSolve(c,r,F,st,target(k),g,h,true);
  s.tangentCheck(k,:)=[target(k) z];
 end
 v.condition=max(s.tangentCheck(:,2));
 v.direction=all(s.tangentCheck(:,[4 6])<=.05,'all');
 v.numeric=v.numeric&&isfinite(v.condition)&&v.condition*eps<.005;
end
if ~v.numeric,v.reason=v.reason+"  numeric=0";end
v.passed=v.covered&&v.numeric;
ok=abs(real(K)-K0)<=.005*amp & Q<=.01*max(Q);
lo=find(~ok,1)-1;ok=abs(real(K)-Ki)<=.005*amp & Q<=.01*max(Q);
hi=find(~ok,1,'last')+1;
if isempty(lo)||lo<1||~v.covered,lo=1;end
if isempty(hi)||hi>numel(f)||~v.covered,hi=numel(f);end
s.visible=[f(lo) f(hi)];
 function out=values(t)
  t=round(t(:),13);[known,ix]=ismember(t,keys);
  ids=find(~known);
  if ~isempty(ids)
   fq=10.^t(ids);n=numel(keys);ix(ids)=n+(1:numel(ids));
   keys=[keys(:);t(ids)];
   if classic
    zc=gurevich_full_model(r,F.classic,fq.');
    rows(ix(ids),1)=zc.K(:);
   else
    rows(n+numel(ids),12)=0;
    for l=1:numel(ids)
     rows(n+l,:)=relaxSolve(c,r,F,st,fq(l),g,h,false);
    end
   end
  end
  out=rows(ix,:);
 end
 function y=neg(t)
  z=values(t);y=-imag(z(1))/real(z(1));
 end
 function peaks=peakList(t,q)
  im=find(q(2:end-1)>q(1:end-2)&q(2:end-1)>=q(3:end))+1;
  peaks=zeros(0,3);
  for j=im
   a0=max(1,j-2);b0=min(numel(q),j+2);
   [tp,mp]=fminbnd(@neg,t(a0),t(b0),optimset('TolX',1e-7));
   if -mp>max(q([a0 b0]))+100*eps(max(q)) && tp>t(a0)&&tp<t(b0)
    val=values(tp);peaks(end+1,:)=[10^tp,-mp,real(val(1))];
   end
  end
 end
 function [low,high,change]=tests(t,k,q)
  edge=real(k(t>=t(end)-.5));
  change=(max(edge)-min(edge))/amp;
  low=abs(real(k(1))-K0)<=.005*amp&&q(1)<=.01*max(q)&&q(2)>q(1)&&10^t(1)<min(scales);
  high=abs(real(k(end))-Ki)<=.005*amp&&q(end)<=.01*max(q)&&q(end)<q(end-1)&&change<=.005&&10^t(end)>max(scales);
 end
end

function e=peakError(a,b)
if isempty(a)||size(a,1)~=size(b,1),e=[Inf Inf];else,e=max(abs(a(:,1:2)./b(:,1:2)-1),[],1);end
end

function t=fineScan(c,r,F,st,g,h,sp)
f=logspace(log10(sp.f(1)),log10(sp.f(end)),round(c.coarse*log10(sp.f(end)/sp.f(1)))+1);
st.ac.ds(:)=0;st.ac.dp(:)=0;
K=zeros(size(f));
for n=1:numel(f)
 v=relaxSolve(c,r,F,st,f(n),g,h,false);K(n)=v(1);
end
Q=imag(K)./real(K);ii=find(Q(2:end-1)>Q(1:end-2)&Q(2:end-1)>=Q(3:end))+1;
pp=zeros(numel(ii),2);
for k=1:numel(ii)
 n=ii(k);[x,y]=fminbnd(@(u)specObjective(u,c,r,F,st,g,h),log(f(n-1)),log(f(n+1)));
 pp(k,:)=[exp(x) -y];
end
t=struct('f',f,'K',K,'Q',Q,'peaks',pp,'passed',all(peakError(pp,sp.interior)<.02)&&all(Q>=0));
end

function [P,b]=histories(c,r,F,mode,g,amplitudes)
gam=0:1/8:1;fac=ones(1,9);
if amplitudes,gam=[gam 1 1];fac=[fac .5 2];end
for cut=0:5
 ok=true;
 for i=1:numel(gam)
  cc=c;cc.pumpStrain=c.pumpStrain*fac(i);
  [v,done]=advance(cc,r,F,mode,g,gam(i),true);
  if ~done,ok=false;break;end
  v.dt=c.slowDt;v.rejected=cut;P(i)=v;
 end
 if ok,break;end
 c.slowDt=c.slowDt/2;
end
assert(ok,'Common time partition')
b=P(9).budget;b.gamma=gam;b.factor=fac;b.sameSteps=all([P.dt]==c.slowDt);b.dt=c.slowDt;
b.direct=stateDiff(P(1),P(9));b.ordinary=P(9).x-P(1).x;
b.transport=b.signedFlux-P(1).budget.signedFlux;b.localTransport=-g.B'*b.transport;
b.natural=P(1).budget.signedFlux;b.absoluteTransport=sum(abs(b.transport),1);

Z=zeros(g.nc,2,9);b.nodes=zeros(numel(P),13);
for i=1:numel(P)
 t=P(i);[val,id]=max(t.courant(:,1));b.nodes(i,:)=[gam(i) fac(i) val t.courant(id,2:3) t.bounds max(t.history(:,4:5),[],1) t.budget.powerBalance max(t.history(:,14)) t.slowDiffusionNumber min(t.work(:,4))];
 if i<=9,Z(:,:,i)=[t.ac.ds t.ac.dp];end
end
b.nodeLabels=["gamma","factor","Courant","cell","time_s","minS","maxS","mass","species","powerGap_Wm","iteration","diffusionNumber","minDissipation_Wm"];
b.derivative=Z;weights=simpsonWeights();
for i=1:3,b.quadrature(:,:,i)=sum(Z.*reshape(weights(:,i),1,1,9),3);end
b.integral=b.quadrature(:,:,3);b.absolute=max(abs(b.direct-b.integral),[],1);
b.relative=b.absolute./max(abs(b.integral),[],1);
b.roundoff=[eps(max(P(9).s)),eps(max(abs(P(9).pressureExcess)))];
b.courantDefinition="dt sum(abs(mass flow at faces))/local fluid mass, mirrored volumes, mass in kg/m";
b.workLabels=["bulk_Wm","interfaceAndDarcy_Wm","pressure_Wm","dissipation_Wm","divergence_m2s"];
b.endTangent=P(9).ac;b.state0=P(1).x;
b.threeNodeGamma=abs([max(abs(P(9).s-P(1).s-b.quadrature(:,1,1))),max(abs(b.direct(:,2)-b.quadrature(:,2,1)))]./max(abs(b.quadrature(:,:,1)),[],1));
if amplitudes
 t=P(9);scale=zeros(3,4);factors=[.5 1 2];
 for k=1:3
  ci=c;ci.pumpStrain=c.pumpStrain*factors(k);
  a=fastSolve(ci,r,F,t.x,c.pumpHz,ci.pumpStrain,g);
  [~,df,rf]=fick(c,r,F,t.x,g);[~,~,~,Rd]=impedance(c,r,F,t.x,g,0);
  [src,~,d]=sources(ci,r,F,t.x,g,a,df,rf,Rd);
  scale(k,:)=[norm(a.p) norm(a.q) norm(src) norm(d.R,'fro')];
 end
 b.amplitude=scale;b.amplitudeError=abs(scale./scale(2,:)./factors'.^[1 1 2 2]-1);
end
end

function d=stateDiff(z,u)
dS=zeros(size(u.s));e=dS;
for j=1:size(u.increments,2)
 a=(u.increments(:,j)-z.increments(:,j))-e;b=dS+a;e=(b-dS)-a;dS=b;
end
d=[dS,u.pressureExcess-z.pressureExcess];
end

function w=simpsonWeights()
w=zeros(9,3);
for j=1:3
 ix=1:2^(3-j):9;y=ones(numel(ix),1);y(2:2:end)=4;y(3:2:end-1)=2;w(ix,j)=y/(3*(numel(ix)-1));
end
end

function a=localDelta(c,r,F,x,v,w,g)
[rho,K,eta,s,beta,kt,de]=props(F,x);ds=v(:,1);dp=v(:,2);p=x(:,2);i=1:g.nf;j=g.b;
if F.kind==1
 ra=exp(-(p-F.p0)/F.KA)/F.rhoA;rb=exp(-(p-F.p0)/F.KB)/F.rhoB;
 di=kt.*(beta.*ds+kt.*dp)+rho.*((rb/F.KB-ra/F.KA).*ds-((1-s).*ra/F.KA^2+s.*rb/F.KB^2).*dp);
 kap=di(i);
else
 K=p;di=-dp./p.^2;cp=(1-s(i))*F.cpA+s(i)*F.cpB;
 kap=di(i)+thermalShape(w,r.h,F.DT).*(beta(i).*ds(i)+kt(i).*dp(i)+(F.cpB-F.cpA)*ds(i)./cp)./(rho(i).*cp*c.T);
end
dln=de.*ds;kb=K(j);dinv=di(j);dk=-kb.^2.*dinv;
if w==0,U=zeros(size(kb));dU=U;
elseif isinf(w),U=kb;dU=dk;
else
 z=sqrt(-3i*w*eta(j)./(r.alpha^2*kb));b=bessel_factor(z);
 D=-b-(besselj(1,z,1)./besselj(0,z,1)).^2;
 m=abs(z)<.01;t=z(m).^2;D(m)=-t/8-t.^2/24-33*t.^3/3072;
 U=kb.*b;dU=b.*dk+kb.*D.*(dln(j)-dk./kb);
end
M=modified_frame_bulk(r.Kd,r.Kh,r.Kg,r.pc,U);mu=modified_frame_shear(r.md,r.Kd,M);
D=1/r.Kd-1/r.Kh;a.Km=M.^2.*(D^2*r.pc)./(D*U+r.pc*(1-U/r.Kg)).^2.*dU;
a.mu=4/15*(mu./M).^2.*a.Km;a.alpha=-a.Km/r.Kg;
a.kap=mean(reshape(kap,g.N,g.M),2);
a.C=[g.vf.*a.kap;g.vb.*(a.alpha/r.Kg+r.phi.*dinv)];a.inv=dinv;
m=(2/3)*diff(((0:g.M)*g.dy).^3)./reshape(eta(i),g.N,g.M);
dr=sum(m.*reshape(dln(i),g.N,g.M),2)./sum(m,2).^2;
T=reshape(eta(j).*dln(j)/r.perm,g.N,g.Mb);
rx=g.dx./(4*g.db).*(T(1:end-1,:)+T(2:end,:));
ry=(g.db(1:end-1).*T(:,1:end-1)+g.db(2:end).*T(:,2:end))/(4*g.dx);
a.res=[g.dx/2*(dr(1:end-1)+dr(2:end));g.db(1)*T(:,1)/(4*g.dx);rx(:);ry(:)];
end

function [dK,err,adj]=endpoint(c,r,F,z,u,v,w,g,h,L,H)
delta=zeros(size(L.y));qc=g.qcell;p=L.p;pb=p(h.N+1:end);x=L.u;
for t=[.5-sqrt(3)/6 .5+sqrt(3)/6]
 a=localDelta(c,r,F,z.x+t*v,v,w,g);
 wk=g.wq.*a.Km(qc);wm=g.wq.*a.mu(qc);
 su=h.E.'*(wk.*(h.E*x))+2*(h.X.'*(wm.*(h.X*x))+h.Y.'*(wm.*(h.Y*x))+h.Z.'*(wm.*(h.Z*x)))+h.Sh.'*(wm.*(h.Sh*x));
 ru=su-h.D0.'*(a.alpha.*pb);
 dG=-a.res./(L.b.res.*H.b.res);
 rp=-L.T.'*([zeros(h.N,1);a.alpha.*(h.D0*x)]+a.C.*p)-L.BT.'*(dG.*(L.BT*L.y(h.ns+(1:h.np))))/(1i*w);
 delta=delta-[ru;rp;0]/2;
end
rhs=H.sc.*delta;dy=H.lu\rhs;dK=H.sc(end)*dy(end);adj=-H.y.'*delta/g.Vtot;
err=abs((H.y./H.sc).'*(rhs-H.M*dy)/g.Vtot)+abs(adj-dK);
end

function [K,dk,X]=plateau(c,r,F,st,g,h,w,dir)
b=relaxTerms(c,r,F,st.x,w,g,h);
if w==0,d=sum(b.Ds,1);S=b.S+d.'*d/sum(b.C);else,S=b.S+b.Ds.'*dg(1./b.C)*b.Ds;end
u=[-(S(1:end-1,1:end-1)\S(1:end-1,end));1];K=real(u.'*S*u/g.Vtot);
if w==0,p=-ones(h.nc,1)*(d*u)/sum(b.C);else,p=-(b.Ds*u)./b.C;end
a=localDelta(c,r,F,st.x,dir,w,g);q=g.qcell;
ev=h.E*u+p(h.N+q)/r.Kg;dev=[h.X*u,h.Y*u,h.Z*u,h.Sh*u/sqrt(2)];
if nargout>2,X=struct('p',p,'ev',ev,'dev',dev);end
dk=real((sum(g.wq.*(a.Km(q).*ev.^2+2*a.mu(q).*sum(dev.^2,2)))-sum(g.vb.*r.phi.*a.inv.*p(h.N+1:end).^2)-sum(g.vf.*a.kap.*p(1:h.N).^2))/g.Vtot);
end

function d=observation(K,v)
d=[real(v),imag(v),(imag(v)-imag(K)/real(K)*real(v))/real(K)];
end

function a=pathAt(c,r,F,P,b,g,h,ff,independent,amp)
N=numel(ff);W=simpsonWeights();a.f=ff(:);a.columns=["ReK_Pa","ImK_Pa","Qinv"];
a.Y0=zeros(N,3);a.Y1=a.Y0;a.d=zeros(N,3,9);a.direct=nan(N,3);a.solve=zeros(N,3);
a.ordinary=a.Y0;a.ulp=a.Y0;a.adjoint=a.direct;a.amp=nan(N,3,3);a.ampError=a.amp;
for j=1:N
 f=ff(j);w=2*pi*f;res=zeros(9,1);
 for k=1:9
  [v,~,S]=relaxSolve(c,r,F,P(k),f,g,h,false);
  if k==1,L=S;end
  res(k)=S.err;
  a.d(j,:,k)=observation(v(1),v(2));
 end
 a.Y0(j,:)=[real(L.K),imag(L.K),imag(L.K)/real(L.K)];
 a.Y1(j,:)=[real(S.K),imag(S.K),imag(S.K)/real(S.K)];
 a.ordinary(j,:)=a.Y1(j,:)-a.Y0(j,:);a.ulp(j,:)=eps(abs(a.Y1(j,:)));
 e=sum(W(:,3).*res);
 if independent
  [dk,err,adj]=endpoint(c,r,F,P(1),P(9),b.direct,w,g,h,L,S);
  a.direct(j,:)=[real(dk),imag(dk),(imag(dk)-a.Y0(j,3)*real(dk))/real(S.K)];
  a.adjoint(j,:)=[real(adj),imag(adj),(imag(adj)-a.Y0(j,3)*real(adj))/real(S.K)];
  e=e+err;
 end
 a.solve(j,:)=e*[1 1 (1+abs(a.Y0(j,3)))/real(S.K)];
 if amp
  for k=[1 2 3]
   id=[10 9 11];p=P(id(k));
   if k==2,H=S;else,[~,~,H]=relaxSolve(c,r,F,p,f,g,h,false);end
   [dk,err]=endpoint(c,r,F,P(1),p,stateDiff(P(1),p),w,g,h,L,H);
   a.amp(j,:,k)=[real(dk),imag(dk),(imag(dk)-a.Y0(j,3)*real(dk))/real(H.K)];
   a.ampError(j,:,k)=err*[1 1 (1+abs(a.Y0(j,3)))/real(H.K)];
  end
 end
end
for i=1:3,a.integral(:,:,i)=sum(a.d.*reshape(W(:,i),1,1,9),3);end
a.signal=a.integral(:,:,3);a.quadError=abs(a.signal-a.integral(:,:,2));
a.crossError=abs(a.signal-a.direct);a.roundoff=eps(abs(a.signal));
end

function a=platforms(c,r,F,P,b,g,h)
W=simpsonWeights();w=[0 Inf];
for j=1:2
 for k=1:9
  p=P(k);[a.K(k,j),a.derivative(k,j),H]=plateau(c,r,F,p,g,h,w(j),[p.ac.ds p.ac.dp]);
  if k==1,L=H;end
 end
 q=g.qcell;pb=h.N+1:h.nc;a.direct(j)=0;
 for t=[.5-sqrt(3)/6 .5+sqrt(3)/6]
  d=localDelta(c,r,F,P(1).x+t*b.direct,b.direct,w(j),g);
  elastic=sum(g.wq.*(d.Km(q).*L.ev.*H.ev+2*d.mu(q).*sum(L.dev.*H.dev,2)));
  storage=sum(g.vb.*r.phi.*d.inv.*L.p(pb).*H.p(pb))+sum(g.vf.*d.kap.*L.p(1:h.N).*H.p(1:h.N));
  a.direct(j)=a.direct(j)+real(elastic-storage)/(2*g.Vtot);
 end
end
a.columns=["K0_Pa","Kinf_Pa","dispersion_Pa"];a.K(:,3)=diff(a.K,1,2);
a.direct(3)=diff(a.direct);a.derivative(:,3)=diff(a.derivative,1,2);
a.ordinary=a.K(9,:)-a.K(1,:);a.integral=W.'*a.derivative;a.signal=a.integral(3,:);
a.error=abs(a.signal-a.direct)+abs(diff(a.integral(2:3,:),1,1));
a.fraction=a.signal(3)/a.K(9,3);
end

function [t,q,cur,d,err]=rootAt(c,r,F,p,g,h,interval,t,step)
for it=1:5
 y=zeros(5,2);
 for k=1:5
  v=relaxSolve(c,r,F,p,exp(t+(k-3)*step),g,h,false);
  dd=observation(v(1),v(2));y(k,:)=[imag(v(1))/real(v(1)),dd(3)];
 end
 slope=[1 -8 0 8 -1]*y/(12*step);cur=[-1 16 -30 16 -1]*y(:,1)/(12*step^2);
 q=y(3,1);d=[-exp(t)*slope(2)/cur,y(3,2)];err=abs(exp(t)*slope(1)/cur);
 if cur>=-1e-4*abs(q)||~isfinite(cur)||t<=interval(1)||t>=interval(2)
  d(:)=NaN;t=NaN;return
 end
 if abs(slope(1)/cur)<5e-10||it==5,return;end
 t=t-slope(1)/cur;
end
end

function p=track(c,r,F,P,b,g,h,sp,full)
W=simpsonWeights();p.count=size(sp.interior,1);p.columns=["Hz","Qinv"];
p.signal=nan(1,2);p.error=nan(1,2);p.peakOK=false;p.exchange=false;p.searchFloor=nan(1,2);p.branches={};
for i=1:p.count
 fp=sp.interior(i,1);t=log(fp);bounds=log([fp/1.4 fp*1.4]);
 if i>1,bounds(1)=max(bounds(1),(t+log(sp.interior(i-1,1)))/2);end
 if i<p.count,bounds(2)=min(bounds(2),(t+log(sp.interior(i+1,1)))/2);end
 u=struct('bracketHz',exp(bounds),'center',fp);u.samples=nan(9,2);u.d=u.samples;
 if full
  for j=1:9
   [z,q,cur,d,err]=rootAt(c,r,F,P(j),g,h,bounds,t,.002);
   u.samples(j,:)=[exp(z) q];u.d(j,:)=d;u.curvature(j)=cur;u.rootResidualHz(j)=err;
  end
  [z,q,~,~,~]=rootAt(c,r,F,P(1),g,h,bounds,t,.004);
  u.searchFloor=abs([exp(z) q]-u.samples(1,:))+max(u.rootResidualHz)*[1 0]+eps(u.samples(1,:));
 else
  u.samples(:,1)=fp;
  for j=1:9
   d=.004;ff=fp*exp([-d 0 d]);y=zeros(3,2);
   for k=1:3
    v=relaxSolve(c,r,F,P(j),ff(k),g,h,false);dq=observation(v(1),v(2));y(k,:)=[imag(v(1))/real(v(1)) dq(3)];
   end
   u.samples(j,2)=y(2,1);u.curvature(j)=diff(y(:,1),2)/d^2;
   u.d(j,:)=[-fp*(y(3,2)-y(1,2))/(2*d*u.curvature(j)),y(2,2)];
  end
 end
 u.integral=W.'*u.d;u.signal=u.integral(3,:);u.flat=any(~isfinite(u.d),'all')||any(u.curvature>=-1e-4*u.samples(:,2)');
 u.error=abs(u.signal-u.integral(2,:));u.direct=nan(1,2);
 if full&&~u.flat
  u.ordinary=u.samples(9,:)-u.samples(1,:);
  for lev=1:2
   dt=.008/2^lev;f=u.samples(1,1)*exp((-2:2)*dt);a=pathAt(c,r,F,P,b,g,h,f,true,false);
   der=[1 -8 0 8 -1]*a.direct(:,3)/(12*dt);u.independent(lev,:)=[-u.samples(1,1)*der/u.curvature(1) a.direct(3,3)];
  end
  u.direct=u.independent(2,:);u.error=u.error+abs(u.signal-u.direct)+abs(diff(u.independent));
 end
 p.branches{i}=u;
end
if p.count>0
 peaks=zeros(9,p.count);
 for i=1:p.count,peaks(:,i)=p.branches{i}.samples(:,2);end
 [~,k]=max(peaks,[],2);p.exchange=any(k~=k(1));p.primary=k(end);u=p.branches{p.primary};
 p.signal=u.signal;p.error=u.error;p.peakOK=~u.flat&&~p.exchange;
 if full,p.searchFloor=u.searchFloor;end
end
end

function x=schurAudit(c,r,F,s,g,f)
x.columns=["f_Hz","flowRelative","admittanceReal","admittanceImag","wallResponse","viscous_Wm","kinetic_Jm","leak_m2s","geometryError"];
for k=1:numel(f)
 w=2*pi*f(k);a=fastSolve(c,r,F,s.x,f(k),1,g);[Z,H,M]=impedance(c,r,F,s.x,g,w);
 ix=[g.ix(:);g.iy(:)];other=setdiff(1:g.nt,ix);D=g.Dfluid(:,ix);
 bc=Z(ix,other)*a.t(other);J=Z(ix,ix);col=ceil((g.N-1)/3);
 sel=ismember(ix,g.ix(col,:));force=double(sel)*g.dx;
 y=J\[D.'*a.p,-bc,force];q=sum(y(:,1:2),2);mob=sum(y(sel,3));
 x.values(k,:)=[f(k),norm(q-a.t(ix))/norm(a.t(ix)),real(mob),imag(mob),norm(y(:,2)),.5*real(a.t'*H*a.t),.25*real(a.t'*M*a.t),norm(a.t(g.il)),s.geometryVolumeError];
end
x.admittanceUnits="m^3/(Pa s), local axial pressure-gradient response";
end

function R=gridStudy(c,R,rock,workers,start)
levels=[12 20 28 36;8 12 20 28;12 20 32 40;2 1 .5 .25];
keys={'N','Ny','Nb','slowDt'};cases=R.cases;sp=R.relaxation;paths=R.attribution;
ff=[1 10 100 180 300 1e4 1e5 1e6 1e7 1e8 1e9 1e10];
for j=1:10
 [~,m]=max(abs(paths(j).signal),[],1);
 ff=[ff sp(j).interior(:,1)' paths(j).f(m)'];
end
ff=unique(ff);ref=struct('levels',levels,'keys',{keys},'Hz',ff,'names',["ReK_Pa","ImK_Pa","Qinv"]);
fprintf('Stage 3 / 3  shared probes %d  %.1f s\n',numel(ff),toc(start))
for j=1:10
 z=cases(j);r=R.geometry(z.index);F=c.fluid(z.fluid);g=geometry(c,r);h=relaxGeometry(g,c,r);
 P=[paths(j).states{:}];b=R.feedbackBudget(j);
 a=pathAt(c,r,F,P,b,g,h,ff,true,true);R.attribution(j).probes=a;
 x=struct('a',a,'K',[sp(j).K0 sp(j).Kinf sp(j).A sp(j).peakHz sp(j).maximum],...
 'pk',R.peakShift(j).signal,'platform',paths(j).platform.signal,'dt',b.dt,'nodes',b.nodes,'fine',[],'peakCount',size(sp(j).interior,1));
 for d=1:4,ref.data{j,d,2}=x;end
end
jobs=cell(1,80);
parfor (id=1:80,workers)
 j=mod(id-1,10)+1;d=mod(floor((id-1)/10),4)+1;l=1+2*(id>40);
 cfg=c;cfg.(keys{d})=levels(d,l);
 jobs{id}=oneLevel(cfg,rock,cases(j),ff,sp(j),d==3&&l==3);

end
for id=1:80
 j=mod(id-1,10)+1;d=mod(floor((id-1)/10),4)+1;l=1+2*(id>40);ref.data{j,d,l}=jobs{id};
end
for j=1:10
 base=ref.data{j,1,2}.a.signal;
 for d=1:4
  a=ref.data{j,d,3};delta=abs(a.a.signal-base);
  ref.rank(j,d)=max(max(delta,[],1)./max(abs(base),[],1),[],'omitnan');
 end
end
[~,which]=max(ref.rank,[],2);extra=cell(1,10);
parfor (j=1:10,workers)
 d=which(j);cfg=c;cfg.(keys{d})=levels(d,4);
 extra{j}=oneLevel(cfg,rock,cases(j),ff,sp(j),false);

end
for j=1:10
 ref.data{j,which(j),4}=extra{j};
 x=ref.data{j,1,2};err=zeros(numel(ff),3,4);p=zeros(4,2);z=zeros(4,3);main=zeros(4,5);
 for d=1:4
  a=ref.data{j,d,1};b=ref.data{j,d,3};err(:,:,d)=abs(b.a.signal-x.a.signal);
  ref.symmetric{j,d}=err(:,:,d)./max(abs(b.a.signal),abs(x.a.signal));
  p(d,:)=abs(b.pk-x.pk);z(d,:)=abs(b.platform-x.platform);
  main(d,:)=abs(b.K-x.K)./abs(b.K);
  if b.peakCount~=x.peakCount,main(d,4:5)=Inf;end
  ref.previous{j,d}=abs(x.a.signal-a.a.signal);ref.trend{j,d}=err(:,:,d)<=ref.previous{j,d};
  if d==which(j)
   u=extra{j};ref.fourth{j}=abs(u.a.signal-b.a.signal);
   err(:,:,d)=max(err(:,:,d),ref.fourth{j});p(d,:)=max(p(d,:),abs(u.pk-b.pk));z(d,:)=max(z(d,:),abs(u.platform-b.platform));
   main(d,:)=max(main(d,:),abs(b.K-u.K)./abs(u.K));
  end
 end
 ref.error{j}=err;ref.peak{j}=p;ref.platform{j}=z;ref.main{j}=main;
 ref.fine(j)=ref.data{j,3,3}.fine;
end
ref.extraAxis=which;ref.mainNames=["K0_Pa","Kinf_Pa","A_Pa","peakHz","peakQ"];R.validation.refinement=ref;
end

function out=oneLevel(c,rock,z,ff,sp,full)
B=backgroundInputs(rock,c);r=B(z.index);F=c.fluid(z.fluid);g=geometry(c,r);h=relaxGeometry(g,c,r);
[P,b]=histories(c,r,F,z.mode,g,false);
a=pathAt(c,r,F,P,b,g,h,ff,false,false);t=platforms(c,r,F,P,b,g,h);
s=P(9);v=sp;
for k=1:size(v.interior,1)
 f=sp.interior(k,1);[x,y]=fminbnd(@(q)specObjective(q,c,r,F,s,g,h),log(f/1.5),log(1.5*f),optimset('TolX',1e-8));
 v.interior(k,1:2)=[exp(x),-y];
end
if isempty(v.interior),pk=NaN;q=NaN;else,[q,ix]=max(v.interior(:,2));pk=v.interior(ix,1);end
p=track(c,r,F,P,b,g,h,v,false);
out=struct('a',a,'K',[t.K(9,:) pk q],'pk',p.signal,'platform',t.signal,'dt',b.dt,'nodes',b.nodes,'fine',[],'peakCount',size(v.interior,1));
if full,out.fine=fineScan(c,r,F,s,g,h,sp);end
end

function V=experiment(c,raw,obs)
V=velocityStudy(c,raw,obs);W=V.data{:,:};V.residual=W(:,6:end)-repmat(W(:,4:5),1,5);V.residualNames=V.data.Properties.VariableNames(6:end);
V.bias=mean(V.residual,1);V.units="m/s";f=[1e6 .6e6];F=c.fluid(1).classic;
V.LoverLambda=[c.L*f(1)./obs.SatVp c.L*f(2)./obs.SatVs];
T=struct('frequenciesHz',f,'pDiffPa',[raw.P]','nObs',size(obs,1),'nPaired',0,'hasPairedData',false,...
 'missingFields',["sampleGeometry","pairedLoad","porePressure","orientation","measurementError","stateTransfer"],...
 'deltaVelocity',nan(6,2),'measuredError',nan(6,2),'pairedRMSE',nan(2,2),'deltaRMSE',nan(1,2),...
 'labels',["ReK_Pa","ImK_Pa","ReMu_Pa","ImMu_Pa","bulkDensity_kgm3","ReDynamicMass_kgm3","ImDynamicMass_kgm3"],...
 'scope',"micro frame + dynamic Biot, velocity derivatives in (m/s) per SI unit");
for i=1:6
 r=raw(i);u=gurevich_full_model(r,F,f);phi=r.phi;
 for j=1:2
  z=sqrt(-1i*2*pi*f(j)*F.rho*8*r.T*r.perm/(phi*F.eta));
  m=F.rho*r.T/phi/bessel_factor(z);
  x=[real(u.M(j)) imag(u.M(j)) real(u.mu(j)) imag(u.mu(j)) r.rd+phi*F.rho real(m) imag(m)];
  T.base(i,j,:)=x;T.speed(i,j)=branch(x,r,F,j);
  for k=1:7
   step=1e-5*max(abs(x(k)),1);d=zeros(1,7);
   for l=1:2
    d(k)=step/2^(l-1);s(l)=(branch(x+d,r,F,j)-branch(x-d,r,F,j))/(2*d(k));
   end
   T.jacobian(i,j,k)=s(2);T.error(i,j,k)=abs(diff(s));
  end
 end
end
T.branchResidual=T.speed-W(:,14:15);V.feedback=T;
end

function v=branch(x,r,F,j)
K=x(1)+1i*x(2);G=x(3)+1i*x(4);rho=x(5);m=x(6)+1i*x(7);
b=1-K/r.Kg;M=1/(r.phi/F.K+(b-r.phi)/r.Kg);H=K+4*G/3+b^2*M;
A=M*(H-b^2*M);B=rho*M+H*m-2*b*M*F.rho;C=rho*m-F.rho^2;
if j==1
 d=sqrt(B^2-4*A*C);slow=[sqrt(2*C/(B+d)) sqrt((B+d)/(2*A))];v=1/min(real(slow));
else,v=1/real(sqrt((rho-F.rho^2/m)/G));end
end

function a=numericalAudit()
a.formula=table(["G18-21";"A6";"B2-B6";"C1-C2";"Ay=b";"A dy=db-dA y";"A1 dy=-dA y0";"q_t=0";"Biot fast P,S"],...
 ["localTerms";"pressureTable";"sources/advance";"fastMatrix/schurAudit";"relaxSolve";"pathAt";"localDelta/endpoint";"track";"branch"],...
 ["Pa";"Pa";"kg/m,W/m";"SI";"Pa";"Pa,1";"Pa,1";"Hz,1";"m/s"],...
 ["relaxation";"pressureAudit";"states";"validation.schur";"spectrumCoverage";"attribution.integral";"attribution.direct";"peakShift";"velocity.feedback"],...
 'VariableNames',{'Equation','Function','Unit','Output'});
a.thresholds=struct('direction',.05,'increment',.1,'main',.02,'mass',1e-8,'power',1e-4);
a.uncertainty=struct('parameters',NaN,'measurement',NaN,'aggregation',"componentwise sum of numerical differences, SI");
end

function R=budgets(R)
ref=R.validation.refinement;
for j=1:10
 a=R.attribution(j);b=R.feedbackBudget(j);v=a.probes;d=a.direction;
 e=struct('id',j,'Hz',v.f,'signal',v.signal,'columns',v.columns);
 e.space=sum(ref.error{j}(:,:,1:3),3);e.time=ref.error{j}(:,:,4);
 e.quadrature=v.quadError;e.solve=v.solve;e.roundoff=v.roundoff;e.endpoint=v.crossError;
 e.errorEstimate=e.space+e.time+e.quadrature+e.solve+e.roundoff+e.endpoint;
 e.signalToError=abs(v.signal)./e.errorEstimate;e.minimumResolvable=e.errorEstimate;
 e.inDynamicBand=v.f>=R.band(j,1)&v.f<=R.band(j,2);
 e.gridRatio=max(ref.error{j},[],3)./abs(v.signal);
 e.gridOK=max(ref.error{j},[],3)<=e.roundoff+.1*abs(v.signal)&abs(v.signal)>e.roundoff;
 e.gammaOK=v.crossError<=v.solve+v.roundoff+.1*max(abs(v.direct),abs(v.signal))&v.quadError<=v.roundoff+.1*abs(v.signal);
 den=[hypot(d.reference(:,1),d.reference(:,2)),abs(d.reference(:,3))];
 for k=1:2
  ix=1:6;
  if k==1
   x=complex(d.data(:,:,1),d.data(:,:,2));
  else,x=d.data(:,:,3);end
  score=abs(diff(x,1,2))+d.data(:,ix+1,k+5);
  [~,l]=min(score,[],2);ind=sub2ind(size(x),(1:size(x,1))',l+1);
  Z=d.data(:,:,k+3);U=d.data(:,:,k+5);e.directionStep(:,k)=d.steps(l+1)';
  e.directionAbs(:,k)=Z(ind);e.directionFloor(:,k)=U(ind);
  e.directionPass(:,k)=Z(ind)<=U(ind)+.05*max(den(:,k),abs(x(ind)))&den(:,k)>U(ind);
 end
 e.directionDenominator=den;e.directionHz=d.f;e.directionRelative=e.directionAbs./den;
 [e.worstDirection,ix]=max(e.directionRelative,[],1);e.worstHz=d.f(ix);
 e.directionOK=all(e.directionPass,'all');
 e.scale=scaleTest(v,e.errorEstimate);e.scaleOK=e.scale.ok;
 e.resolved=abs(e.signal)>e.errorEstimate&e.gridOK&e.gammaOK&e.scaleOK&e.directionOK;
 e.peakGrid=sum(ref.peak{j},1);p=R.peakShift(j);e.peakError=e.peakGrid+p.error;
 e.peakIncrementOK=p.peakOK&abs(p.signal)>e.peakError&e.peakGrid<=.1*abs(p.signal);
 e.peakOK=e.peakIncrementOK&e.directionOK&abs(p.signal)>p.searchFloor;
 e.peakOrdinaryFloor=p.searchFloor;e.peakInBand=R.peaks(j).peakInBand;
 e.plateauError=a.platform.error+sum(ref.platform{j},1);
 e.dispersionResolved=abs(a.platform.signal(3))>e.plateauError(3)&&e.directionOK&&max(ref.platform{j}(:,3))<=.1*abs(a.platform.signal(3));
 e.peakFrequencyGrid=ref.main{j}(:,4)*R.relaxation(j).peakHz;
 [~,m]=max(abs(a.signal),[],1);e.extremaHz=a.f(m);loc=sub2ind(size(a.signal),m,1:3);
 e.extrema=a.signal(loc);[ok,ind]=ismember(e.extremaHz,v.f);assert(all(ok))
 iz=sub2ind(size(v.signal),ind(:)',1:3);e.extremaError=e.errorEstimate(iz);e.extremaResolved=e.resolved(iz);
 W=R.relaxation(j).tangentCheck;
 for k=1:2
  [~,ix]=max(W(:,2*k+2));den0=W(ix,13);
  if k==2,den0=W(ix,5)/W(ix,6);end
  e.endpointDirection(k,:)=[W(ix,1),W(ix,2*k+1),den0,W(ix,2*k+2),W(ix,10)];
 end
 e.endpointGamma=b.threeNodeGamma;
 e.endpointGammaDenominator=max(abs(b.quadrature(:,:,1)),[],1);
 e.endpointGammaAbsolute=abs(b.threeNodeGamma.*e.endpointGammaDenominator);
 e.frequencyError=R.spectrumCoverage(j).doubled.*[R.relaxation(j).peakHz R.relaxation(j).maximum];
 e.relativeDispersion=a.platform.fraction;
 e.frequencyLabels=["peak_Hz","peak_Q"];
 e.gridWorst=zeros(4,3,3);
 for axisID=1:4
  [worst,im]=max(ref.symmetric{j,axisID},[],1);
  loc=sub2ind(size(v.signal),im,1:3);
  e.gridWorst(axisID,:,1)=worst;e.gridWorst(axisID,:,2)=v.f(im)';e.gridWorst(axisID,:,3)=abs(v.signal(loc));
 end
 e.endpointGlobalScreen=max(W(:,2))*max(R.relaxation(j).errors(:,1))*max(abs(R.relaxation(j).K));

 R.errorBudget(j)=e;

 R.validation.effects(j)=struct('signal',e.extrema,'errorEstimate',e.extremaError,'resolved',e.extremaResolved,'peakOK',e.peakOK,'gammaOK',all(e.gammaOK,'all'),'directionOK',e.directionOK,'scaleOK',all(e.scaleOK,'all'),'gridOK',all(e.gridOK,'all'));
end
end

function s=scaleTest(v,E)
s.factors=[.5 1 2];s.value=v.amp;s.sign=sign(v.amp);s.normalized=v.amp./reshape(s.factors.^2,1,1,3);
s.deviation=s.normalized-v.signal;s.error=E+v.ampError./reshape(s.factors.^2,1,1,3);
s.exponent=nan(size(v.amp));s.ok=true(size(E));
for k=[1 3]
 A=v.amp(:,:,k);B=v.amp(:,:,2);valid=abs(A)>s.error(:,:,k)&abs(B)>s.error(:,:,2)&A.*B>0;
 q=nan(size(B));q(valid)=log(abs(A(valid)./B(valid)))/log(s.factors(k));s.exponent(:,:,k)=q;
 s.ok=s.ok&valid&abs(s.deviation(:,:,k))<=v.solve+v.roundoff+.1*max(abs(s.normalized(:,:,k)),abs(v.signal));
end
end

function R=pairs(R)
ids=[1 2;1 3;6 7;6 8];
for i=1:4
 j=ids(i,1);k=ids(i,2);a=R.attribution(j);b=R.attribution(k);
 assert(isequal(a.f,b.f))
 p=struct('cases',ids(i,:),'Hz',a.f,'columns',a.columns,'total',a.Y1-b.Y1,'base',a.Y0-b.Y0,'acoustic',a.signal-b.signal);
 p.closure=p.total-p.base-p.acoustic;p.ordinaryFloor=a.ulp+b.ulp;
 e=R.errorBudget(j);v=R.errorBudget(k);
 p.probeHz=e.Hz;p.acousticError=e.errorEstimate+v.errorEstimate;
 p.totalError=zeros(size(p.acousticError));
 for d=1:4
  ref=R.validation.refinement.data;
  delta=ref{j,d,3}.a.Y1-ref{k,d,3}.a.Y1;
  p.totalError=p.totalError+abs(delta-(a.probes.Y1-b.probes.Y1));
 end
 delta=a.probes.Y1-b.probes.Y1;ac=a.probes.signal-b.probes.signal;
 p.share=nan(size(delta));ok=abs(delta)>p.totalError+a.probes.ulp+b.probes.ulp&abs(ac)>p.acousticError;
 p.share(ok)=ac(ok)./delta(ok);
 ca=complex(p.total(:,1),p.total(:,2));p.complexDifference=ca;p.complexAcoustic=complex(p.acoustic(:,1),p.acoustic(:,2));
 [~,idx]=max(abs([p.total(:,1),ca,p.total(:,3)]),[],1);p.maxHz=p.Hz(idx);
 p.atMax=[p.total(idx(1),1),ca(idx(2)),p.total(idx(3),3)];p.acousticAtMax=[p.acoustic(idx(1),1),p.complexAcoustic(idx(2)),p.acoustic(idx(3),3)];
 x=R.peakShift(j);y=R.peakShift(k);p.peak=nan(4,2);
 if x.peakOK&&y.peakOK&&x.count==y.count&&x.primary==y.primary
  xx=x.branches{x.primary}.samples;yy=y.branches{y.primary}.samples;
  p.peak=[xx(9,:)-yy(9,:);xx(1,:)-yy(1,:);x.signal-y.signal;e.peakError+v.peakError];
 end
 if i==1,R.pairBudget=p;else,R.pairBudget(i)=p;end

end
end

function R=finishAudit(R)
R.units=struct('cases',"1:5 water, 6:10 gas, pressure Pa, frequency Hz, length m, mass kg/m",...
 'history',"slowLabels, V and Vac m/s; massBalance global total/species and local total/species",...
 'basis',"Hz, abs Pa, rel, derivative difference Pa",'overlap',"Hz, abs K Pa, rel K, abs Q, rel Q, pressure power error, dynamic power error, interface, traction, two input powers W/m",...
 'tangent',"Hz, cond, abs Pa, rel, abs Q, rel, symmetry, adjoint Pa, storage Pa, resolution Pa, two step differences Pa, signal Pa",...
 'peak',"Hz and Qinv, nodes 0:1/8:1, signed acoustic, error in same units",...
 'grid',"data{case,axis,level}, space and time absolute differences, K0 Ki A Pa, Hz, Q",...
 'mix',"eta min max Pa s, KT min max Pa, KS min max Pa, KS/eta min max 1/s",...
 'power',"W/m, kinetic J/m, face flux budget kg/m, state x mass fraction and absolute Pa",...
 'pair',"rows paired peaks total/base/acoustic/error, Hz and Q; K complex Pa; share dimensionless",...
 'error',"Pa,Pa,1; direction K Pa/Q; peak Hz/Q; platform K0 Ki A Pa; estimates are sums of magnitudes",...
 'dynamic',"errors scaled equation, mass, power, interface, traction; local Pa and m/s",...
 'spectrum',"f Hz, K Pa, Qinv, errors scaled residual, relative power, absolute W/m; budget W/m");
A=struct;f=R.validation.refinement;A.gridError=zeros(10,5);
for j=1:10
 e=R.errorBudget(j);v=R.spectrumCoverage(j);p=R.peakShift(j);
 A.gridError(j,:)=max(f.main{j},[],1);
 A.spectrumPass(j)=v.passed&&all(A.gridError(j,3:5)<=.02)&&f.fine(j).passed;
 A.spectrumFeedback(j)=all(e.resolved,'all');A.physicalPeak(j)=R.peaks(j).peakInBand;
 A.directionOK(j)=e.directionOK;A.gammaOK(j)=all(e.gammaOK,'all');A.gridOK(j)=all(e.gridOK,'all');A.scaleOK(j)=all(e.scaleOK,'all');
 t=R.attribution(j).platform;
 vals(j,:)=[j R.cases(j).conf/1e6 R.cases(j).P/1e6 R.relaxation(j).peakHz R.relaxation(j).maximum t.signal(3) e.plateauError(3) p.signal e.peakError e.extrema e.extremaError A.spectrumPass(j) A.spectrumFeedback(j)];

end
R.summary=array2table(vals,'VariableNames',{'CaseID','ConfMPa','DiffMPa','PeakHz','Height','dA_Pa','errA_Pa','df_Hz','dHeight','errHz','errHeight','dRePa','dImPa','dQ','errRePa','errImPa','errQ','Spectrum','Feedback'});
A.commonHz=[max(R.band(:,1)),min(R.band(:,2))];A.maxMass=max(R.massBalance,[],'all');
u=vertcat(R.dual.errors);A.maxResidual=max([R.slowDiagnostics(:,1);u(:,1)]);A.maxPower=max([R.slowDiagnostics(:,2);u(:,3)]);
A.maxCourant=max(R.slowDiagnostics(:,8));[~,j]=max(R.slowDiagnostics(:,8));[~,k]=max(R.states(j).courant(:,1));
A.courantLocation=[j R.states(j).courant(k,:)];A.maxFastMass=max([R.slowDiagnostics(:,3);u(:,2)]);
A.mass=max(A.maxMass,A.maxFastMass)<=1e-8;A.energy=A.maxPower<=1e-4;A.residual=A.maxResidual<=1e-8;
A.passive=min([R.dual.Q])>=0&&min([R.relaxation.Q])>=0&&min([R.classicWide.Q])>=0;
A.noOutput=isempty(regexp(fileread([mfilename('fullpath') '.m']),'(?m)^\s*(save|saveas|mkdir|savefig|exportgraphics|writetable|diary|fopen|writematrix|print)\b','once'));
A.checklist=struct('Conservation',A.mass,'Power',A.energy,'Residual',A.residual,'Passive',A.passive,'NoOutput',A.noOutput,'Spectrum',A.spectrumPass,'Feedback',A.spectrumFeedback,'PhysicalPeak',A.physicalPeak);
A.basis=max(vertcat(R.validation.basis{:}),[],1);A.schur=max(vertcat(R.validation.schur.values),[],1);
A.tail=max(vertcat(R.spectrumCoverage.tailRatio),[],1);
A.platform=max(vertcat(R.spectrumCoverage.relative),[],1);

R.acceptance=A;
R.claims=struct('dispersion',vals(:,6:7),'peak',vals(:,8:11),'pair',{R.pairBudget},'velocity',R.velocity.feedback,'band',R.band);
fprintf('main=%d feedback=%d physical=%d common %.6e %.6e mass %.6e residual %.6e power %.6e Cmax(case,value,cell,t) %.0f %.6e %.0f %.6e\n',sum(A.spectrumPass),sum(A.spectrumFeedback),sum(A.physicalPeak),A.commonHz,A.maxMass,A.maxResidual,A.maxPower,A.courantLocation)
fprintf('RMSE P/S %.7e %.7e\n',R.velocity.rmse{:,2:3}.')

end

function [v,test]=classicLimits(r,F)
D=1/r.Kd-1/r.Kh;u=F.K;g=r.Kg;p=r.ps;eta=F.eta;a=r.alpha;phi=r.pc;
mh=modified_frame_bulk(r.Kd,r.Kh,g,phi,u);
M=[r.Kd r.Kh mh];K=gassmann_modulus(M,g,u,p);
Gprime=(1-(1-M/g)./(g*(p/u+(1-p)/g-M/g^2))).^2;
s=3*eta/(a^2*u);B=Inf;dm=zeros(1,3);
if D>0&&phi>0
 B=8*(phi/D)/u;
 dm(1)=r.Kd^2*D*(D/phi)*3*eta/(8*a^2);
 dm(2)=r.Kh^2*phi*8*a^2/(3*eta);
 dm(3)=mh^2*phi/(u+(phi/D)*(1-u/g))^2*(2i*u/sqrt(-1i*s));
end
m1=[real(dm(1:2)),imag(dm(3))];
v=struct('C',Gprime.*m1./K,'K',K,'B',B,'tau',s,'frame',m1./M,'terms',dm,...
 'omegaPeak',B*sqrt(r.Kh/r.Kd)/s,'hydraulic',[],'thermal',0,'active',D>0&&phi>0);
v.midRange=[B/s 1/s];v.highCheck=dm(3);
t=gurevich_full_model(r,F,reshape([1e7 1e10]'.*exp([-.0001 .0001]),1,[]));
test.slope=diff(reshape(log(t.QK),2,2),1,2)'/.0002;
test.B=B;test.frame=v.frame;test.coefficient=v.C;test.endpoints=K([1 3]);
test.limitError=abs(test.endpoints./[gassmann_modulus(r.Kd,g,u,p),mavko_jizba_modulus(r,F)]-1);
test.finiteFluid=mh;test.liquid34=r.alpha*phi*r.Kh/sqrt(3*eta*u);
test.passive=all(m1>=0)&&all(t.QK>=0);test.mapping=Gprime;
end

function [S,D,C]=solidSeries(r,g,h,M,mu,kap,zeroth)
qc=g.qcell;wk=dg(g.wq.*M(qc));wm=dg(g.wq.*mu(qc));
S=h.E.'*wk*h.E+2*(h.X.'*wm*h.X+h.Y.'*wm*h.Y+h.Z.'*wm*h.Z)+h.Sh.'*wm*h.Sh;
if zeroth,S=S+h.Contact;end
alpha=zeroth-M/r.Kg;D=[zeroth*h.Df;dg(alpha)*h.D0];
C=[g.vf.*kap;g.vb.*(alpha/r.Kg)];
end

function [v,ck]=deriveRelaxationLimits(c,r,F,s,g,h)
x=s.x;[rho,k,eta,y]=props(F,x);j=g.b;i=1:g.nf;
kb=k(j);if F.kind==2,kb=x(j,2);end
tau=3*eta(j)./(r.alpha^2*kb);D=1/r.Kd-1/r.Kh;pc=r.pc;
active=D>0&&pc>0;B=Inf(size(kb));mL=zeros(size(kb));mH=mL;
bL=relaxTerms(c,r,F,x,0,g,h);bH=relaxTerms(c,r,F,x,Inf,g,h);
if active
 B=8*(pc/D)./kb;
 mL=r.Kd^2*D*(D/pc)*3*eta(j)/(8*r.alpha^2);
 mH=bH.Km.^2.*pc./(kb+(pc/D)*(1-kb/r.Kg)).^2.*(2i*kb./sqrt(-1i*tau));
end
kL=zeros(g.N,1);kH=kL;thermal=0;
if F.kind==2
 cp=(1-y(i))*F.cpA+y(i)*F.cpB;
 scale=mean(reshape(1./(rho(i).*cp*c.T),g.N,g.M),2);
 kL=-scale*r.h^2/(12*F.DT);
 kH=scale*2*sqrt(F.DT/1i)/r.h;
 thermal=4*F.DT/r.h^2;
end
C=zeros(1,3);K=nan(1,3);parts=zeros(3,4);cross=nan(1,3);
for id=[1 3]
 if id==1
  b=bL;dm=mL;kap=kL;T=h.T(:,1);
 else
  b=bH;dm=mH;kap=kH;T=h.Pr;
 end
 mu1=4/15*(b.mu./b.Km).^2.*dm;
 [S1,D1,C1]=solidSeries(r,g,h,dm,mu1,kap,0);
 [u,p,A,y0]=reducedEquilibrium(b,T,h,g);
 K(id)=real(y0(end));dp=zeros(h.nc,1);
 if id==1
  Z=h.T(:,2:end);E=h.BT(:,2:end);L=E.'*dg(1./b.res)*E;
  dp=Z*balancedSolve(L,-Z.'*(b.Ds*u+b.C.*p));
 end
 load1=[S1*u-D1.'*p-b.Ds.'*dp;-T.'*(D1*u+C1.*p+b.C.*dp);0];
 y1=balancedSolve(A,-load1);
 parts(id,:)=[u.'*S1*u,-2*p.'*(D1*u),-p.'*(C1.*p),-(b.Ds*u+b.C.*p).'*dp]/g.Vtot;
 cross(id)=abs(y1(end)-sum(parts(id,:)))/max(abs(y1(end)),realmin);
 if id==1,C(id)=real(y1(end))/K(id);else,C(id)=imag(y1(end))/K(id);end
end
v=struct('C',C,'K',K,'B',B,'tau',tau,'frame',[],'terms',parts,'omegaPeak',B./tau*sqrt(r.Kh/r.Kd),...
 'hydraulic',[],'thermal',thermal,'active',active,'midRange',[max(B./tau) 1/max(tau)],'highCheck',sum(parts(3,:)));
if F.kind==1&&active
 [v.K(2),v.C(2),v.hydraulic]=deriveIntermediateBranch(r,g,h,bL,eta(j),v.midRange);
else
 v.C(2)=NaN;
end
[lo,hi]=relaxLimits(c,r,F,x,g,h);
ck=struct('limits',[lo hi],'relative',abs(v.K([1 3])./[lo hi]-1),'contraction',cross([1 3]),'reactionTerms',parts,...
 'pressureComponents',1,'B',[min(B) max(B)],'tau',[min(tau) max(tau)],'peakScaleHz',[min(v.omegaPeak) max(v.omegaPeak)]/(2*pi));
assert(all(ck.relative<1e-7)&&all(ck.contraction<1e-5)&&all(isfinite(v.C([1 3]))),'Expansion equilibrium')
end

function x=balancedSolve(A,b)
d=ones(size(A,1),1);
for k=1:5
 e=1./sqrt(full(max(abs(A),[],2)));A=dg(e)*A*dg(e);d=d.*e;
end
F=decomposition(A,'lu');v=d.*b;t=F\v;t=t+F\(v-A*t);x=d.*t;
end

function [u,p,A,Y]=reducedEquilibrium(b,T,h,g)
n=size(T,2);D=T.'*b.Ds;
A=[b.S -D.' -h.ell;-D -T.'*dg(b.C)*T sparse(n,1);-h.ell.' sparse(1,n+1)];
Y=balancedSolve(A,[zeros(h.ns+n,1);-g.Vtot]);u=Y(1:h.ns);p=T*Y(h.ns+(1:n));
end

function [K,C,a]=deriveIntermediateBranch(r,g,h,b,eta,range)
M=r.Kh*ones(size(eta));mu=modified_frame_shear(r.md,r.Kd,M);
[S,D,~]=solidSeries(r,g,h,M,mu,b.kap,1);
storage=b.C;ib=h.N+1:h.nc;
storage(ib)=storage(ib)-g.vb.*(M-b.Km)/r.Kg^2;
P=h.Pr;L=h.BP.'*dg(1./b.res)*h.BP;
I=1:h.ns-1;D0=P.'*D(:,I);free=S(I,I)\[-S(I,end),D0.'];
u0=[free(:,1);1];G=P.'*(D*u0);
W=full(P.'*dg(storage)*P+D0*free(:,2:end));
J=chol((W+W.')/2,'lower');
Lw=J\full(L)/J.';[V,lambda]=eig((Lw+Lw.')/2,'vector');
[lambda,ord]=sort(lambda);V=V(:,ord);
a.zeroError=abs(lambda(1))/max(lambda);lambda(1)=0;
assert(all(lambda>=0)&&a.zeroError<1e-10,'Hydraulic modes')
T=J.'\V;weight=(T.'*G).^2/g.Vtot;
cut=sqrt(prod(range));slow=lambda<cut;
b.S=S;b.Ds=D;b.C=storage;
[u,p]=reducedEquilibrium(b,P*T(:,slow),h,g);
K=full((u.'*S*u-p.'*(D*u))/g.Vtot);
dm=-r.Kh^2*r.pc*8*r.alpha^2./(3*eta);
[Sm,Dm,Cm]=solidSeries(r,g,h,dm,4/15*(mu./M).^2.*dm,zeros(g.N,1),0);
micro=-(u.'*Sm*u-2*p.'*(Dm*u)-p.'*(Cm.*p))/g.Vtot;
exchange=sum(weight(slow).*lambda(slow));C=(micro+exchange)/K;
a.lambda=lambda;a.weight=weight;a.crossed=slow;a.cut=cut;a.terms=[micro exchange];a.range=range;
a.staticError=abs((u0.'*S*u0/g.Vtot+sum(weight(slow)))/K-1);
assert(a.staticError<1e-7&&C>0,'Intermediate system')
end


function out=analyseCase(c,r,raw,z,id,s,sp,cl,u,bounds)
F=c.fluid(z.fluid);g=geometry(c,r);h=relaxGeometry(g,c,r);
[v,out.classic]=classicLimits(raw,F.classic);
[t,out.relaxation]=deriveRelaxationLimits(c,r,F,s,g,h);
out.relaxation.modes=t.hydraulic;
regimes=[1 2 3];if F.kind==2,regimes=[1 3];end
pathNames=["classic","relaxation","dual"];
out.rules=struct('slope',.10,'relative',.10,'width',1,'R2',.99,'std',.10,'midSmall',sqrt(.1),'grid',.01);
out.fits.paths=pathNames;out.fits.targets=[1 -1 -.5];out.fits.targets=out.fits.targets(regimes);
out.fits.labels=["startHz","endHz","slope","R2","localStd","localRange","decades","displayed","dynamic","target","fitOK","theory","amplitude"];
for j=1:3
 if j==1
  f=logspace(-5,17,881);y=gurevich_full_model(raw,F.classic,f);q=y.QK;m=v;
  out.classic.frameSeries=[f(:),y.Qm(:)];orig=cl;
  err=eps(abs(q));deltaK=abs(real(y.K([1 end]))./m.K([1 3])-1);
 elseif j==2
  m=t;orig=sp;top=21;if F.kind==2,top=17;end
  f=logspace(-5,top,40*(top+5)+1);
  [found,ix]=ismember(round(log10(f),12),round(log10(sp.f),12));q=nan(size(f));q(found)=sp.Q(ix(found));
  err=q;err(found)=abs(q(found)).*sp.errors(ix(found),2).'+eps(q(found));K=q;K(found)=real(sp.K(ix(found)));
  st=s;st.ac.ds(:)=0;st.ac.dp(:)=0;
  for k=find(~found)
   a=relaxSolve(c,r,F,st,f(k),g,h,false);
   q(k)=imag(a(1))/real(a(1));K(k)=real(a(1));err(k)=abs(q(k))*real(a(4))+eps(q(k));
  end
  deltaK=abs(K([1 end])./m.K([1 3])-1);
  out.relaxation.fullCheck=[f(:) K(:) q(:) err(:)];
  [~,i]=max(sp.Q);out.relaxation.peakDissipation=sp.budget(i,2:6)/sp.budget(i,1);
 else
  orig=u;keep=[true diff(log(u.f))>1e-9];f=u.f(keep);q=u.Q(keep);err=abs(q).*u.errors(keep,3).'+eps(abs(q));
  deltaK=[NaN NaN];m=struct('C',nan(1,3),'K',nan(1,3),'B',NaN,'tau',NaN,'active',false,'thermal',NaN,'hydraulic',[]);
 end
 assert(all(q>0&isfinite(q))&&all(diff(f)>0),'Spectrum sign or ordering')
 n=logSlope(f,q);ii=1:2:numel(f);nr=logSlope(f(ii),q(ii));
 grid=abs(n-interp1(log(f(ii)),nr,log(f),'linear',NaN));
 [~,peak]=max(q);
 lo=orig.f;use=[true diff(log(lo))>1e-9];lo=lo(use);qo=orig.Q(use);
 out.fits.local{j}=[lo(:),reshape(logSlope(lo,qo),[],1)];
 out.fits.sample{j}=[f(:) q(:)];
 for k=1:numel(regimes)
  idx=regimes(k);[p,D]=selectIntervals(id,z,pathNames(j),idx,m,f,q,n,grid,err,bounds,peak,deltaK,out.rules);
  out.branches(j,k)=p;
  out.fits.windows{j,k}=D;out.fits.numerical(j,k)=p.observed;out.fits.criterion(j,k)=p.qualified;
  out.fits.theoryAvailable(j,k)=p.theoryAvailable;out.fits.theorySatisfied(j,k)=p.theorySatisfied;
  out.fits.closest(j,k,:)=p.closestWindow;
 end
end
end

function n=logSlope(f,q)
x=log(f);y=log(q);dx=diff(x);s=diff(y)./dx;
n=[s(1),(s(1:end-1).*dx(2:end)+s(2:end).*dx(1:end-1))./(dx(1:end-1)+dx(2:end)),s(end)];
end

function [p,D]=selectIntervals(id,z,path,idx,m,f,q,n,grid,err,band,peak,deltaK,rules)
powers=[1 -1 -.5];names=["low","mid","high"];units=["s","s^-1","s^-1/2"];
methods=["connected pressure expansion","modal pressure expansion","complex boundary layer"];
pow=powers(idx);C=m.C(idx);w=2*pi*f;qa=C*w.^pow;ratio=q./w.^pow;
theory=false(size(f));B=m.B;t=m.tau;
a=min(t)*w;b=max(t)*w;small=max(B./t)./w;inverse=max(t./B)*w;
hyd=zeros(size(f));thermal=zeros(size(f));
if path=="classic",method="Gassmann chain";elseif path=="dual",method="in-band derivative";else,method=methods(idx);end
available=path~="dual"&&isfinite(C)&&C>0;
limitOK=false;seq=[];slopeFloor=NaN;
if available
 if idx==1
  theory=b<=.1&inverse<=.1;
  if m.thermal>0,thermal=w/m.thermal;theory=theory&thermal<=.1;end
  ix=1:40:161;
 elseif idx==3
  theory=a>=100;
  if m.thermal>0,thermal=sqrt(m.thermal./w);theory=theory&thermal<=.1;end
  ix=numel(f):-40:numel(f)-160;
 else
  theory=max(B)<=.1&small<=rules.midSmall&b<=rules.midSmall;
  if ~isempty(m.hydraulic)
   h=m.hydraulic;
   exact=sum(h.weight.*(h.lambda.*w)./(h.lambda.^2+w.^2),1);
   hyd=abs(exact-h.terms(2)./w)./(C*m.K(2)./w);
   theory=theory&hyd<=rules.relative;
  end
 end
 if idx~=2
  seq=[f(ix)' ratio(ix)' abs(ratio(ix)'/C-1) err(ix)'./q(ix)'];
  slopeFloor=max(abs(diff(ratio(ix(1:3)))))/C;
  limitOK=max(seq(1:3,3))<.01&&slopeFloor<.01&&max(seq(1:3,4))<1e-4&&deltaK(1+(idx==3))<1e-5;
 end
end
rel=abs(q-qa)./q;mask=err<.01*q&isfinite(grid);slopeMask=abs(n-pow)<=rules.slope;
region=(1:numel(f))>peak;if idx==1,region=(1:numel(f))<peak;end
if path=="dual",region=true(size(f));end
fitOK=mask&slopeMask&region&grid<=rules.grid;
point=fitOK&theory&rel<=rules.relative;
D=nan(numel(f),13);nwin=0;lf=log10(f);lq=log10(q);
for j=1:numel(f)-1
 last=find(lf>=lf(j)+rules.width-1e-10,1);
 if isempty(last),break;end
 ix=j:last;[sl,r2,sd]=fitSegment(lf,lq,n,ix);
 obs=all(fitOK(ix))&&r2>=rules.R2&&sd<=rules.std&&abs(sl-pow)<=rules.slope;
 nwin=nwin+1;
 D(nwin,:)=[f(j) f(last) sl r2 sd max(n(ix))-min(n(ix)) lf(last)-lf(j) f(j)>=1&&f(last)<=1e10 f(j)>=band(1)&&f(last)<=band(2) pow obs all(theory(ix)) all(rel(ix)<=rules.relative)];
end
D=D(1:nwin,:);closest=nan(1,13);
if nwin>0,[~,k]=min(abs(D(:,3)-pow));closest=D(k,:);end
if idx==3
 if ~limitOK||~point(end),point(:)=false;else,point(1:find(~point,1,'last'))=false;end
elseif idx==1
 if ~limitOK||~point(1),point(:)=false;else,point(find(~point,1):end)=false;end
end
ix=longestSegment(point,lf);
while numel(ix)>1&&idx~=2&&(max(ratio(ix))-min(ratio(ix)))>.1*C
 if idx==3,ix=ix(2:end);else,ix=ix(1:end-1);end
end
trial=longestSegment(fitOK&rel<=rules.relative,lf);
scale=longestSegment(theory&region,lf);
p=struct('caseId',id,'pressureMPa',z.conf/1e6,'fluid',z.fluid,'path',path,'regime',names(idx),'power',pow,...
 'coefficientOmega',C,'coefficientHz',C*(2*pi)^pow,'coefficientUnit',units(idx),'method',method,'Klimit',m.K(idx),...
 'validHz',nan(1,2),'visibleHz',nan(1,2),'slope',NaN,'R2',NaN,'slopeStd',NaN,'coefficientDrift',NaN,'maxRelativeError',NaN,...
 'gridError',NaN,'theoryAvailable',available,'theorySatisfied',false,'observed',any(D(:,11)==1),'inDisplay',false,...
 'inDynamicBand',false,'f',[],'qAsym',[],'qFull',[],'qualified',false,'convergedLimit',limitOK,'tailSequence',seq,'tailDrift',slopeFloor,...
 'closestWindow',closest,'candidateHz',nan(1,2),'candidateDecades',0,'scaleHz',nan(1,2),'scaleDecades',0,'transitionHz',nan(1,2),...
 'transitionDecades',0,'transitionError',NaN,'transitionSlope',NaN,'B',[min(B) max(B)],'visibleSlope',NaN,'visibleError',NaN);
p.diagnosticLabels=["Hz","OmegaMin","OmegaMax","maxBoverOmega","maxOmegaOverB","hydraulicResidual","thermalRatio","absError","relative","slope","gridError","theory","slopeOK","candidate","qFull","qAsym"];
p.diagnostic=[f' a' b' small' inverse' hyd' thermal' err' rel' n' grid' theory' slopeMask' point' q' qa'];
p.scaleSlope=NaN;p.scaleMaxError=NaN;p.scaleRatios=nan(2,2);
p.hydraulicRelative=NaN;p.intervalF=[];p.fullInterval=[];p.asymptoticInterval=[];
p.noiseHz=f(err>=.01*q);p.noiseAbsolute=err(err>=.01*q);p.undefinedGridHz=f(~isfinite(grid));
if ~isempty(scale)
 p.scaleHz=f(scale([1 end]));p.scaleDecades=diff(log10(p.scaleHz));
 [p.scaleSlope,~,~]=fitSegment(lf,lq,n,scale);p.scaleMaxError=max(rel(scale));
 p.scaleRatios=[small(scale([1 end]));b(scale([1 end]))];p.hydraulicRelative=max(hyd(scale));
end
if ~isempty(trial)
 p.transitionHz=f(trial([1 end]));p.transitionDecades=diff(log10(p.transitionHz));p.transitionError=max(rel(trial));
 [p.transitionSlope,~,~]=fitSegment(lf,lq,n,trial);
end
p.theorySatisfied=available&&p.scaleDecades>=rules.width-1e-10;
if isempty(ix),return;end
p.candidateHz=f(ix([1 end]));p.candidateDecades=diff(log10(p.candidateHz));
[p.slope,p.R2,p.slopeStd]=fitSegment(lf,lq,n,ix);
p.coefficientDrift=(max(ratio(ix))-min(ratio(ix)))/C;
p.maxRelativeError=max(rel(ix));p.gridError=max(grid(ix));

p.qualified=p.candidateDecades>=rules.width-1e-10&&p.theorySatisfied&&p.observed&&p.R2>=rules.R2&&p.slopeStd<=rules.std&&abs(p.slope-pow)<=rules.slope&&p.maxRelativeError<=rules.relative&&p.gridError<=rules.grid;
if ~p.qualified,return;end
p.intervalF=f(ix);p.fullInterval=q(ix);p.asymptoticInterval=qa(ix);p.validHz=p.candidateHz;p.inDynamicBand=all(f(ix)>=band(1)&f(ix)<=band(2));
sel=ix(f(ix)>=1&f(ix)<=1e10);
p.inDisplay=numel(sel)>=2;
if p.inDisplay
 p.visibleHz=f(sel([1 end]));p.f=f(sel);p.qAsym=qa(sel);p.qFull=q(sel);
 [p.visibleSlope,~,~]=fitSegment(lf,lq,n,sel);p.visibleError=max(rel(sel));
end
end

function [sl,r2,sd]=fitSegment(x,y,n,idx)
sl=NaN;r2=NaN;sd=NaN;if numel(idx)<2,return;end
x=x(idx)-mean(x(idx));y=y(idx)-mean(y(idx));
sl=sum(x.*y)/sum(x.^2);r2=1-sum((y-sl*x).^2)/sum(y.^2);sd=std(n(idx));
end

function idx=longestSegment(mask,x)
jump=diff([false mask false]);left=find(jump==1);right=find(jump==-1)-1;idx=[];
if isempty(left),return;end
[~,i]=max(x(right)-x(left));idx=left(i):right(i);
end


function R=collectLimits(R,verification)
R.asymptotics=verification{1}.branches([]);
for j=1:numel(verification)
 a=verification{j};
 R.asymptoteFits(j)=a.fits;
 R.validation.classicLimits(j)=a.classic;
 R.validation.relaxationLimits(j)=a.relaxation;
 R.asymptotics=[R.asymptotics,reshape(a.branches,1,[])];
end
R.audit.rules=verification{1}.rules;
assert(all([R.validation.classicLimits.passive])&&max(vertcat(R.validation.classicLimits.limitError),[],'all')<1e-8)
cases=[4 1 5 9 6 10];v=R.asymptotics;
for j=cases
 c=R.validation.classicLimits(j);
 fprintf('Classic %d B %.7g n7 %.6f n10 %.6f\n',j,c.B,c.slope)
end
rows=[];
for j=cases
 ids=find([v.caseId]==j&[v.path]=="relaxation");
 for id=ids
  p=v(id);
  rows(end+1,:)=[id j p.pressureMPa p.power p.coefficientOmega p.validHz p.visibleHz p.slope p.maxRelativeError (p.inDisplay&&displayBranch(p))];
 end
end
R.asymptoteTable=array2table(rows,'VariableNames',{'Index','CaseID','MPa','Power','Coefficient','StartHz','StopHz','LeftHz','RightHz','Slope','RelativeError','Draw'});
v=v(rows(:,1));
R.asymptoteTable.ScaleDecades=[v.scaleDecades].';
R.asymptoteTable.ScaleSlope=[v.scaleSlope].';
R.asymptoteTable.ScaleError=[v.scaleMaxError].';
disp(R.asymptoteTable)
end

function yes=displayBranch(s)
yes=s.pressureMPa==40&&s.path=="relaxation"&&s.qualified;
end

function [audit,meta]=showPaperFigures(R,extended)
if nargin<2,extended=false;end
delete(findall(groot,'Type','figure','Tag','BereaFinal'))
fonts=listfonts;fn='Times New Roman';
if ~any(strcmpi(fonts,fn))
 for name=["Times New Roman","Times","Liberation Serif","DejaVu Serif"]
  if any(strcmpi(fonts,name)),fn=char(name);break;end
 end
end
black=[0 0 0];white=[1 1 1];count=[3 3 2 2 3 3 3 3 7];
for no=2:10
 i=no-1;fig=figure('Tag','BereaFinal','Name',sprintf('Figure %d',no),'NumberTitle','off','Color',white,...
 'Units','normalized','Position',[.018+.005*i .13+.013*i .92 .65],'ToolBar','none');
 tiles=tiledlayout(fig,1,2,'Padding','loose','TileSpacing','compact');
 base=1+5*mod(no,2);m=base+(0:4);styles={'-','--','-.'};mark={'none','none','none'};order=1:count(i);perm=order;
 if no<4
  ids=[0 m(1:2)];names=["Gurevich","Center-enriched","Edge-enriched"];
 elseif no<6
  ids=m([3 1]);names=["Homogeneous model","Heterogeneous model"];
 elseif no<10
  ids=m([4 1 5]);names=["5 MPa","20 MPa","40 MPa"];
 else
  ids=1:7;names=["Dry (lab)","Sat (lab)","Gassmann","Mavko-Jizba","Biot","Squirt","New Model"];
  styles={'none','none',':','--','-.','-','--'};mark={'o','o','none','none','none','none','square'};order=[3:7 1 2];perm=[1 2 3 5 4 6 7];
 end
 M=struct('figure',no,'series',ids(perm),'legend',names(perm),'font',fn,'frequencyHz',[],'validHz',[],'scope',"",'pressureMPa',[],'fluid',"",'units',strings(1,3),'branchIDs',[],'asymptoteDisplay',[],'pressureType',"confining",'velocityColumns',[]);
 if no<10
  a=ids;a(a==0)=base;M.frequencyHz=[1 1e10];M.validHz=R.band(a,:);M.scope="Pressure relaxation, outside validHz constitutive only";
  M.pressureMPa=[R.cases(a).conf]/1e6;fluid=["Water","Gas"];M.fluid=fluid(R.cases(base).fluid);M.units=["Hz","GPa","1"];
 else
  M.pressureMPa=R.experimentalData.Berea.MPa;M.fluid="Dry, water";M.pressureType="differential pressure";M.velocityColumns=R.velocity.data.Properties.VariableNames([14 15]);M.scope="micro limit, differential MPa";M.validHz=[1e6 .6e6];M.units=["MPa","m/s","m/s"];
 end
 good=true;numLog=0;numY=0;checks=zeros(0,5);legCount=zeros(1,2);actual=zeros(1,2);overlap=zeros(1,2);crop=false(1,2);
 for side=1:2
  tail=extended&&no==8&&side==2;
  xMax=1e10;ticks=0:2:10;
  if tail
   xMax=R.validation.relaxationLimits(ids(1)).fullCheck(end,1);
   ticks=0:3:round(log10(xMax));M.frequencyHz=[1 1e10;1 xMax];
  end
  ax=nexttile(tiles);hold(ax,'on');box(ax,'on');grid(ax,'on');ax.GridColor=black;ax.GridAlpha=.11;ax.XMinorGrid='off';ax.YMinorGrid='off';ax.Toolbar.Visible='off';
  set(ax,'FontName',fn,'FontSize',12,'XColor',black,'YColor',black,'Color',white,'LineWidth',.95,'TickDir','out','TickLabelInterpreter','tex');
  if no<10
   xx="Frequency (Hz)";yy=["Bulk modulus K_{sat} (GPa)","Q^{-1}"];
   ax.XScale='log';xlim(ax,[1 xMax]);ax.XTick=10.^ticks;ax.XTickLabel=compose('10^{%d}',ticks);
   if side==2,ax.YScale='log';end
  else
   xx="Pressure (MPa)";yy=["V_{p} (m/s)","V_{s} (m/s)"];
   xlim(ax,[3 52]);ax.XTick=[5 10 20 30 40 50];
  end
  xlabel(ax,xx,'Interpreter','tex','FontName',fn,'Color',black,'FontSize',12);
  ylabel(ax,yy(side),'Interpreter','tex','FontName',fn,'Color',black,'FontSize',12);
  label=["(a)","(b)"];
  text(ax,0,1.025,label(side),'Units','normalized','VerticalAlignment','bottom','HorizontalAlignment','left','FontName',fn,'FontSize',13,'Color',black,'Clipping','off');
  handles=gobjects(1,count(i));points=[];legNames=names(perm);
  for k=order
   face='none';width=1.05+.38*(k-1);ms=5.5;
   if no==10
    widths=[1.35 1.35 1.75 1.4 1.65 1.1 1.85];width=widths(k);
    if k==2,face=black;end
    if k==7,ms=7;end
    w=R.velocity.data{:,:};x=w(:,1);y=w(:,2*k+side-1);mi=1:6;
   else
    if ids(k)==0,t=R.classicWide(base);else,t=R.relaxation(ids(k));end
    keep=t.f>=1&t.f<=1e10;x=t.f(keep);y=real(t.K(keep))/1e9;if side==2,y=t.Q(keep);end
    assert(isequal(x([1 end]),[1 1e10])&&all(isfinite(y))&&all(y>0))
    if tail
     data=R.validation.relaxationLimits(ids(k)).fullCheck;
     high=data(:,1)>1e10;
     x=[x(:).' data(high,1).'];y=[y(:).' data(high,3).'];
     assert(all(diff(x)>0)&&x(end)==xMax&&all(y>0))
    end
    mi=1:numel(x);
    if no<=5
     mark{k}='none';
     if k>1&&curvesOverlap(handles(1:k-1),x,y,side)
      symbols={'none','o','^'};mark{k}=symbols{k};ms=5;
      locations=(.38+.68*(k-2)):1.55:9.9;
      [~,mi]=min(abs(log10(x(:))-locations),[],1);mi=unique(mi);
     end
    end
   end
   handles(k)=plot(ax,x,y,'Color',black,'LineStyle',styles{k},'LineWidth',width,'Marker',mark{k},'MarkerIndices',mi,...
      'MarkerSize',ms,'MarkerEdgeColor',black,'MarkerFaceColor',face,'DisplayName',names(k));
   l=handles(k);points=[points;x(:) y(:)];
   good=good&&isequal(l.XData(:),x(:))&&isequal(l.YData(:),y(:))&&isequal(l.Color,black)&&strcmp(l.Marker,mark{k})&&...
      strcmp(l.LineStyle,styles{k})&&isequal(l.MarkerIndices(:),mi(:))&&isequal(l.MarkerEdgeColor,black)&&isequal(l.MarkerFaceColor,face)&&l.LineWidth==width&&all(isfinite(y));
  end
  if no==10
   for k=3:7
    l=handles(k);xq=linspace(5,50,151)';points=[points;xq interp1(l.XData,l.YData,xq)];
   end
  end
  handles=handles(perm);numY=numY+strcmp(ax.YScale,'log');expected=numel(handles);
  if ismember(no,[8 9])&&side==2
   [ha,na,extra,checks,entries,M.asymptoteDisplay]=drawAsymptotes(ax,R.asymptotics,ids,tail);
   handles=[handles ha];legNames=[legNames na];M.branchIDs=entries;
   points=[points;extra];expected=expected+numel(entries);
  end
  legCount(side)=numel(handles);
  L=legend(ax,handles,legNames,'Location','northwest','FontName',fn,'FontSize',10.5,'TextColor',black,'Color',white,...
    'EdgeColor',black,'Box','on','Interpreter','tex','AutoUpdate','off');L.LineWidth=.65;L.ItemTokenSize=[34 16];
  if no==10,L.NumColumns=2;end
  [overlap(side),crop(side)]=placeLegend(fig,ax,L,points,no,side);
  actual(side)=numel(findall(ax,'Type','line'));numLog=numLog+strcmp(ax.XScale,'log');
  good=good&&isequal(string(L.String(:)),legNames(:))&&isequal(L.TextColor,black)&&isequal(L.Color,white)&&isequal(L.EdgeColor,black)&&...
   strcmp(L.Box,'on')&&actual(side)==expected&&isempty(ax.Title.String)&&strcmp(ax.XLabel.String,xx)&&strcmp(ax.YLabel.String,yy(side))&&...
   strcmp(ax.Toolbar.Visible,'off')&&isequal(ax.XColor,black)&&isequal(ax.YColor,black)&&all(points(:,2)>=ax.YLim(1)&points(:,2)<=ax.YLim(2));
  if no<10
   good=good&&isequal(ax.XLim,[1 xMax])&&isequal(ax.XTick,10.^ticks)&&(strcmp(ax.YScale,'log')==(side==2));
  else
   good=good&&isequal(ax.XTick,[5 10 20 30 40 50])&&strcmp(ax.YScale,'linear');
  end
 end
 drawnow;na=numel(findall(fig,'Type','axes'));nl=numel(findall(fig,'Type','legend'));
 audit(i)=struct('figure',no,'axes',na,'legends',nl,'lines',actual,'frequencyAxes',numLog,'logAttenuation',numY,'asymptoteChecks',checks,'legendEntries',legCount,'occludedSamples',overlap,'clip',crop,...
  'ok',good&&na==2&&nl==2&&numLog==2*(no<10)&&numY==(no<10)&&~any(crop)&&~any(overlap));
 meta(i)=M;
end
end

function [hits,crop]=placeLegend(fig,ax,L,p,no,side)

x=p(:,1);y=p(:,2);xl=ax.XLim;
if strcmp(ax.XScale,'log'),x=log10(x);xl=log10(xl);end
logy=strcmp(ax.YScale,'log');if logy,y=log10(y);end
x=(x-xl(1))/diff(xl);low=min(y);high=max(y);

span=high-low;names=["northwest","northeast","southwest","southeast"];
for extra=[.08 .24 .48 .9 1.5]
 lim=[low-.06*span high+extra*span];
 if logy,ylim(ax,10.^lim);else,ylim(ax,lim);end
 drawnow;ap=getpixelposition(ax,true);lp=getpixelposition(L,true);
 width=(lp(3)+24)/ap(3);height=(lp(4)+24)/ap(4);q=(y-lim(1))/diff(lim);
 hits4=[nnz(x<=width&q>=1-height),nnz(x>=1-width&q>=1-height),nnz(x<=width&q<=height),nnz(x>=1-width&q<=height)];
 [hits,idx]=min(hits4);if side==2&&hits4(4)==hits,idx=4;end
 if hits==0,break;end
end
L.Location=names(idx);drawnow;
fp=getpixelposition(fig);ap=getpixelposition(ax,true);lp=getpixelposition(L,true);
crop=any(lp(1:2)<-2)||any(lp(1:2)+lp(3:4)>fp(3:4)+2)||any(ap(1:2)<-2)||any(ap(1:2)+ap(3:4)>fp(3:4)+2);
end

function yes=curvesOverlap(lines,x,y,side)
grid=linspace(0,10,401);
v=interp1(log10(x),y,grid);
if side==2,v=log10(v);end
yes=false;
for i=1:numel(lines)
 u=interp1(log10(lines(i).XData),lines(i).YData,grid);
 if side==2,u=log10(u);end
 span=max([u v])-min([u v]);
 if mean(abs(v-u)<=.006*span)>.40,yes=true;return;end
end
end

function [f,q,valid,marker,info]=asymptoteDisplay(s,limits,index)
f=s.f(:).';q=s.qAsym(:).';valid=true(size(f));marker=[];
info=struct('caseId',s.caseId,'pressureMPa',s.pressureMPa,'regime',s.regime,'coefficientOmega',s.coefficientOmega,...
 'sourceIndex',index,'validHz',s.validHz,'visibleValidHz',s.visibleHz,'drawnHz',s.visibleHz,...
 'extensionHz',[],'boundaryHz',[],'extensionMaxRelativeError',NaN,'endSeparationDecades',NaN);
if s.regime=="mid",return;end
low=s.regime=="low";direction=2*low-1;
edge=s.visibleHz(1+low);
if edge~=s.validHz(1+low),return;end
d=s.diagnostic;
x=d(:,s.diagnosticLabels=="Hz");y=d(:,s.diagnosticLabels=="qFull");
distance=direction*log10(x/edge);span=diff(log10(limits));
use=find(distance>0 & distance<=min(.31*span,5-2*low) & x>=limits(1) & x<=limits(2));
if isempty(use),return;end
[~,order]=sort(distance(use));use=use(order);
xe=x(use);ye=y(use);lineQ=s.coefficientOmega*(2*pi*xe).^s.power;
separation=abs(log10(lineQ./ye));
minReach=min(.245*span,4);
if low,minReach=min(.265*span,3);end
last=find(distance(use)>=minReach & separation>=.65,1);
if isempty(last),last=numel(use);end
xe=xe(1:last);lineQ=lineQ(1:last);ye=ye(1:last);
info.boundaryHz=edge;info.extensionHz=sort([edge xe(end)]);
info.extensionMaxRelativeError=max(abs(lineQ-ye)./ye);
info.endSeparationDecades=separation(last);
if low
 marker=numel(f);f=[f xe.'];q=[q lineQ.'];valid=[valid false(1,last)];
else
 marker=last+1;f=[flipud(xe).' f];q=[flipud(lineQ).' q];valid=[false(1,last) valid];
end
info.drawnHz=f([1 end]);
assert(all(diff(f)>0)&&all(f>=limits(1)&f<=limits(2))&&f(marker)==edge)
assert(isequal(valid,f>=s.validHz(1)&f<=s.validHz(2)))
end

function [handles,names,points,checks,entries,displayInfo]=drawAsymptotes(ax,v,ids,tail)
displayInfo=struct([]);
handles=gobjects(1,0);names=strings(1,0);points=zeros(0,2);checks=zeros(0,5);entries=[];
reg=["low","mid","high"];styles={'--','-.',':'};
labels=["40 MPa low-freq asymptote (\propto \omega^{1})","40 MPa mid-freq asymptote (\propto \omega^{-1})","40 MPa high-freq asymptote (\propto \omega^{-1/2})"];
for k=1:3
 seen=false;
 for j=ids
  index=find([v.caseId]==j&[v.path]=="relaxation"&[v.regime]==reg(k));
  if isempty(index),continue;end
  assert(isscalar(index));s=v(index);
  if ~displayBranch(s),continue;end
  if tail
   use=s.intervalF>=ax.XLim(1)&s.intervalF<=ax.XLim(2);
   if nnz(use)<2,continue;end
   s.f=s.intervalF(use);s.qFull=s.fullInterval(use);s.qAsym=s.asymptoticInterval(use);
   s.visibleHz=s.f([1 end]);s.visibleError=max(abs(s.qAsym-s.qFull)./s.qFull);
  elseif ~s.inDisplay
   continue
  end
  [drawF,drawQ,valid,marker,data]=asymptoteDisplay(s,ax.XLim,index);
  displayInfo=[displayInfo data];
  L=line(ax,drawF,drawQ,'Color',[0 0 0],'LineWidth',1.35+.25*(k==3),'LineStyle',styles{k},'UserData',data,'DisplayName',labels(k));
  if ~isempty(marker)
   set(L,'Marker','o','MarkerIndices',marker,'MarkerSize',5,'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0]);
  end
  if ~seen
   handles(end+1)=L;names(end+1)=labels(k);seen=true;
  else
   L.Annotation.LegendInformation.IconDisplayStyle='off';
  end
  f=L.XData;q=L.YData;C=L.UserData.coefficientOmega;
  normalization=max(abs(q./(C*(2*pi*f).^s.power)-1));
  difference=max(abs(q(valid)-s.qFull(:).')./s.qFull(:).');
  slope=diff(log(q([1 end])))/diff(log(f([1 end])));
  assert(isequal(f(valid),s.f(:).')&&isequal(q(valid),s.qAsym(:).')&&normalization<1e-12&&difference<=.1&&abs(slope-s.power)<1e-9)
  assert(isequal(f([1 end]),data.drawnHz)&&isequal(f(find(valid,1)),s.visibleHz(1))&&isequal(f(find(valid,1,'last')),s.visibleHz(2))&&isequal(L.Color,[0 0 0])&&strcmp(L.LineStyle,styles{k}))
  entries(end+1)=index;points=[points;f(:),q(:)];checks(end+1,:)=[index slope normalization difference s.visibleError];
 end
end
end
