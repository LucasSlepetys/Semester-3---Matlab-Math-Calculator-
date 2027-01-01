function [a,steps,r]=FourierTransform(mode,varargin)
%FOURIERTRANSFORM  Continuous Fourier transforms for the Math3 window.
% Run without arguments for the app. Requires Symbolic Math Toolbox.
% [F,steps,r]=FourierTransform('intervals','3*t+2, -2 <= t < 4','5*pi','')
% [xy,steps,r]=FourierTransform('cartesian','3/(4-j*w)',8,'','')
% [polar,steps,r]=FourierTransform('polar','5/(2+j*w)',9,'','')
% [F,steps,r]=FourierTransform('linearity','3*exp(-4*t)*H(t)-2*(H(t+1)-H(t-1))',10)
% Linearity accepts a whole sum or one term per line. Legacy rows still work.
% polar = [magnitude phase] where F is nonzero. Use r.dc at w=0 and
% r.phase0 for its angle. r.holes lists any additional verified removable
% [w F(w)] limits. Optional magnitude, phase (rad) after plot limit.
% Linearity rows: scale | right, left, both or box | rate or half-width.
% Overlaps add. Optional F(w) follows the plot limit.
% [G,steps,r]=FourierTransform('properties','2/(3+j*w)','f(t)*cos(6*t)',12)
% [G,steps,r]=FourierTransform('properties','2*exp(-3*t)*H(t)','f(t-4)',10)
% [G,steps,r]=FourierTransform('properties','2*sgn(t)','F(t)*(j/3)',12)
% Older '3 | both | 4','dual; cos 5' inputs remain available.
% [g,steps,r]=FourierTransform('inverse','6*exp(-3*j*w)/(2+j*w)',10,'','auto')
% [H,steps,r]=FourierTransform('ode',"2y'(t)+7y(t)=3u(t)",12)
% [H,steps,r]=FourierTransform('ode','1 4 8','2 3',12)
% [F,steps,r]=FourierTransform('generalized','2*cos(3*t)+sin(5*t)',10)
% r.lines contains [angular frequency, complex area], r.reg excludes those lines.
% Interpret simple poles by principal value and double poles by finite part.
% [a,steps,r]=FourierTransform('classification','t^3*exp(-abs(t))',8)
% Piecewise: one expression, condition per line, or piecewise(t<0,-1,1).
% a.kind, a.parity, a.spectrum, a.integrability concern the full time axis.
% Enter a positive period with finite pieces to repeat one cycle (gaps are zero).
% [a,steps,r]=FourierTransform('energy','j*t, -2 <= t < 3','','','')
% a.E, a.P, a.kind. Optional period, proposed E and P (Inf accepted).
% [D,steps,r]=FourierTransform('parseval','2*exp(-3*t)*H(t)',12)
% D=|F|^2. Use F(w)=... for a known spectrum. r.Et, r.Ew compare both sides.
% [F,steps,r]=FourierTransform('convolution','exp(-2*t)*H(t)','exp(4*t)*H(-t)')
% [a,steps,r]=FourierTransform('roc','1/(s+3)','Right-sided G(s)')
% Bare G(s) defaults to causal. Select Left-sided G(s) or Two-sided G(s)
% in the support field for other models. A constant transfer needs G(s)=...
% a.lower, a.upper are open boundaries. a.exists tests absolute convergence
% of the regular part; a.D is the area of any instantaneous impulse.
% [a,steps,r]=FourierTransform('impulseft',"y''+4*y'+8*y=u",'')
% [a,steps,r]=FourierTransform('response','3/(s+3)','2*cos(5*t)','As given',15)
% For a causal model at rest a.G is the reduced LT. a.F is its frequency
% response when a.exists. impulseft adds h and direct. response adds
% magnitude, phase and optional a.input (output y or spectrum Y).
% Add tones and DC directly, e.g. '1+3*sin(4*t)+cos(7*t)'.
% Uses SystemAnalysis.m and LaplaceTransform.m in this same folder.
% Modes 1 to 15 also accepted. Use w in rad/s, j or i, sinc(x)=sin(x)/x.
% One time piece per line: t+2, -2 <= t < 1  or  1-abs(t), abs(t) <= 1.
% Legacy formula | lower | upper means lower <= t < upper. Semicolons also work.
% All intervals are zero outside. Endpoint conventions do not affect F.
% Each piece is a real polynomial of degree <=2 times exp(b*t), b real.
% Nonzero infinite tails must decay. Symbols a, B, L, T, alpha, beta, tau positive, A real.
% After the rows: optional low-pass cutoff (default Inf), optional F(w).
% After a spectrum: optional plot limit (default 10), optional Re, Im.
% F is generic in w. Use r.dc at zero frequency, r.re, r.im for parts.
% xy=[r.re r.im]. r.preview, r.working, r.checks are the app's typeset rows.
a=[];steps={};r=[];
if nargin==0,Math3('FT',@FourierTransform);return;end
names={'Transform by intervals','Cartesian spectrum','Polar spectrum','Linearity','Apply properties','Inverse by shifts','ODE by differentiation','Generalized transforms','Signal classification',...
    'Energy and power','Parseval and energy density','Convolution and product','ROC and FT existence',...
    'FT of impulse response','Frequency response'};
if ischar(mode) || (isstring(mode) && isscalar(mode))
    switch lower(strtrim(char(mode)))
        case '@modes',a=names;return
        case '@timeintervals'
            % General algebra reuses the same interval and overlap checks.
            % FT7 also needs the validated formulas before simplification.
            [defs,~,~,r]=classInputFT(varargin{1},sym('t'),sym('w'));
            steps=defs; % Optional second output exposes validated endpoints for 2-D plotting.
            a=cell(1,numel(defs));
            for h=1:numel(defs)
                if defs(h).other,a{h}='\mathrm{otherwise}';else,a{h}=classIntervalFT(defs(h));end
            end
            return
        case '@form',a=ftForm(varargin{1});return
        case '@solve',a=ftReport(varargin{1},varargin{2});return
        case {'intervals','transform by intervals'},mode=1;
        case {'cartesian','cartesian spectrum'},mode=2;
        case {'polar','polar spectrum'},mode=3;
        case 'linearity',mode=4;
        case {'properties','apply properties'},mode=5;
        case {'inverse','inverse by shifts'},mode=6;
        case {'ode','ode by differentiation'},mode=7;
        case {'generalized','generalised','generalized transforms'},mode=8;
        case {'classify','classification','signal classification'},mode=9;
        case {'energy','power','energy and power'},mode=10;
        case {'parseval','density','parseval and energy density'},mode=11;
        case {'convolution','convolution and product'},mode=12;
        case {'roc','roc and ft existence'},mode=13;
        case {'impulseft','ft of impulse response'},mode=14;
        case {'response','frequency response'},mode=15;
        otherwise,error('FT:Task','Choose a task from FourierTransform(''@modes'').');
    end
end
% Full equation callers may omit the legacy second coefficient field.
if isequal(mode,7) && ismember(numel(varargin),[2 3]) && ...
        (ischar(varargin{1}) || isstring(varargin{1})) && contains(varargin{1},'=') && ~isempty(varargin{2})
    varargin=[varargin(1) {''} varargin(2:end)];
end
r=ftReport(mode,varargin);
switch mode
    case 2,a=[r.re r.im];
    case 3,a=[r.magnitude r.phase];
    case 6,a=r.g;
    case 9,a=r.classification;
    case {10,13,14,15},a=r.result;
    case 11,a=r.density;
    otherwise,a=r.F;
end
steps=r.working;
end

function s=ftForm(k)
s.lecture='FT1';
s.note='Type w and j or i. Here sinc(x) = sin(x)/x. A real, a, B, L, T, alpha, beta, tau positive. Graphs use 1 for symbols.';
switch k
    case 1
        s.labels={'Signal f(t) by interval (s)','Inverse cutoff (rad/s) or Inf','Your F(w)  (optional)'};
        s.heights=[83 36 53];
        s.hint='Zero outside the listed intervals. Use t < 0 or t >= 0 for tails.';
        s.demo={'2-t, -1 <= t < 2','Inf',''};
        s.presets={'Left tail','Two different slopes','Displaced pulse','Decaying product','Triangle · absolute value'};
        s.examples={{'4*exp(3*t), t < 0','Inf',''},...
            {sprintf('t+2, -2 <= t < 0\n2-t/2, 0 <= t < 4'),'3*pi',''},...
            {'A, 1 <= t < 1+2*T','Inf',''},{'(t+2)*exp(-a*t), t >= 0','Inf',''},...
            {'1-abs(t), abs(t) <= 1','Inf',''}};
        s.note=['Real polynomial through degree 2, optionally times exp(b*t). ' s.note];
    case 2
        s.labels={'Given F(w)','Plot to +/- (rad/s)','Your Re F  (optional)','Your Im F  (optional)'};
        s.heights=[64 36 44 44];
        s.hint='Enter a spectrum using w, exp, sin, cos or sinc. Enter the imaginary coefficient without j.';
        s.demo={'4/(3-j*w)','10','',''};
        s.presets={'Complex delay','Real lobes','Imaginary spectrum'};
        s.examples={{'2*exp(-j*w/2)','4*pi','',''},{'3*sinc(2*w)','8','',''},...
            {'j*w/(4+w^2)','10','',''}};
    case 3
        s.lecture='FT2';
        s.labels={'Given F(w)','Plot to +/- (rad/s)','Your magnitude  (optional)','Your phase in rad  (optional)'};
        s.heights=[54 36 42 42];
        s.hint='Enter a complex spectrum. For a check, use abs, sqrt, atan, atan2(y,x) or sign. Phase is compared modulo 2*pi.';
        s.demo={'5/(2+j*w)','12','',''};
        s.presets={'Changing sign','Squared sinc','Negative real part','Imaginary spectrum'};
        s.examples={{'3*sinc(w/2)','8*pi','',''},{'4*sinc(3*w/2)^2','4*pi','',''},...
            {'(-3+j*w)/(4+w^2)','8','',''},{'-j*w/(9+w^2)','12','',''}};
    case 4
        s.lecture='FT2';
        s.labels={'Signal f(t) =','Plot to +/- (rad/s)','Your F(w)  (optional)'};
        s.heights=[92 36 52];
        s.hint='Use a sum, separate terms or interval rows. A preset resets the fields.';
        s.demo={'4*exp(-5*t)*H(t) + 3*exp(2*t)*H(-t)','12',''};
        s.presets={'Sum of two decaying signals?','One signal on each side of zero?',...
            'Exponential on both sides?','Centred rectangular pulse?','Exponential plus a pulse?'};
        s.examples={{'5*exp(-3*t)*H(t)-2*exp(-4*t)*H(t)','12',''},s.demo,...
            {'4*exp(-3*abs(t))','10',''},{'-3*(H(t+5)-H(t-5))','2*pi',''},...
            {'5*exp(-2*abs(t))+3*(H(t+1)-H(t-1))','12',''}};
        s.note='Use H(t) for a step. Whole terms add. Piecewise intervals must be disjoint.';
    case 5
        s.lecture='FT3';
        s.labels={'1. Given F(w) or f(t)','2. Find the FT of g(t) =','Graph range +/- (rad/s)','Your G(w)  (optional)'};
        s.heights=[64 52 35 42];
        s.hint='Box 1 accepts time pieces. In box 2 use f(t) for the signal or F(t) for duality.';
        % Keep each menu label with its editable inputs. No solver depends on the order.
        choices={...
            '1st shift · cosine, given F(w)', {'2/(3+j*w)','f(t)*cos(6*t)','12',''};...
            '1st shift · cosine, given f(t)', {'2*exp(-3*t)*H(t)','f(t)*cos(6*t)','12',''};...
            '1st shift · sine, f(t) sin(bt)', {'3/(5-j*w)','f(t)*sin(3*t)','10',''};...
            '1st shift · multiply by exp(jbt)', {'4/(2+j*w)','exp(-4*j*t)*f(t)','12',''};...
            '2nd shift · delay, f(t-d)', {'3/(4+j*w)','f(t-2)','10',''};...
            '2nd shift · advance, f(t+d)', {'3/(4+j*w)','f(t+2)','10',''};...
            '2nd shift · delay a pulse', {'5*(H(t+1/2)-H(t-1/2))','f(t-3)','15',''};...
            '2nd shift · symbolic delay', {'F','f(t-d)','10',''};...
            '2nd shift + linearity · two copies', {'2*(H(t+T)-H(t-T))','f(t-3)+f(t+3)','12',''};...
            '2nd + 1st shift · delay and cosine', {'F','f(t-2)*cos(3*t)','10',''};...
            'Duality · F(t) from an exponential', {'2*exp(3*t)*H(-t)','F(t)','6',''};...
            'Duality · F(t) from a pulse', {'A*(H(t+a)-H(t-a))','F(t)','4',''};...
            'Duality + linearity · F(t)/C', {'exp(-3*abs(t))','F(t)/6','12',''};...
            'Duality + 1st shift · F(t) cos(bt)/C', {'exp(-3*abs(t))','F(t)*cos(5*t)/6','12',''};...
            'Differentiation · first, f''(t)', {'4*exp(-3*t)*H(t)','f''(t)','12',''};...
            'Differentiation · second, f''''(t)', {'2/(5+j*w)','f''''(t)','10',''};...
            'Linearity · change height, C f(t)', {'5/(7-j*w)','(-2/3)*f(t)','10',''};...
            'Time scaling · change time, f(Ct)', {'3/(2+j*w)','f(-2*t)','10',''}};
        s.presets=choices(:,1).';
        s.examples=choices(:,2).';
        s.demo=s.examples{1};
        s.note='Try 2*f(t-1)-f(t+3) or f(t)*cos(3*t)^2. Use sgn(t), H(t) or F for a general pair. Load a preset before editing.';
    case 6
        s.lecture='FT3';
        s.labels={'Given G(w)','Plot to +/- (rad/s)','Your g(t)  (optional)','Required shift property'};
        s.heights=[60 36 62 34];
        s.hint='Box 3 accepts time pieces. Auto finds the shift. Choose first (frequency) or second (time) only if required.';
        s.choices={[],[],[],{'auto','first','second','both'}};
        s.demo={'6*exp(-j*3*w)/(2+j*w)','10','','auto'};
        s.presets={'First shift / frequency','Second shift / time','Both shifts','Advance'};
        s.examples={{'4*sinc(2*(w+5))','12','','first'},{'6*exp(-j*w/2)*sinc(3*w)','10','','second'},...
            {'2*exp(-2*j*w)/(3+j*(w-4))','12','','both'},{'4*exp(2*j*w)/(5-j*w)','10','','auto'}};
        s.note='Sums of shifted sinc or exponential pairs, or rational spectra with suitable partial fractions. Use H(t) for a step. Here sinc(x) = sin(x)/x.';
    case 7
        s.lecture='FT3';
        s.labels={'Full equation in y and u','u list (blank for equations)','Plot to +/- (rad/s)','Your H(w)  (optional)'};
        s.heights=[62 35 36 48];
        s.hint=['Use the Fourier differentiation rule here. Transforms are assumed to exist. ' ...
            'To check existence or stability, choose FT of impulse response.' newline ...
            'Enter the ODE in box 1. Leave box 2 blank. Use y'' and y''''. Skip missing terms.'];
        s.demo={'2y''(t) + 7y(t) = 3u(t)','','12',''};
        s.presets={'First order, find H(w)?','Missing term, find H(w)?','Both y and u differentiated?','Third order, find H(w)?'};
        s.examples={s.demo,{'2y'''' + 7y = 3u','','8',''},...
            {'y'''' + 4y'' + 8y = 2u'' + 3u','','12',''},{'y'''''' + 7y'''' + 15y'' + 9y = 2u'''' + u','','12',''}};
        s.note=['Put y on the left and u on the right. Real constant coefficients, up to order 6. ' ...
            'No initial values. For old lists only, enter y then u coefficients, highest order first.'];
    case 8
        s.lecture='FT4';
        s.labels={'Signal f(t)  (formula or pieces)','Plot to +/- (rad/s)','Your F(w)  (optional)'};
        s.heights=[72 36 58];
        s.hint='Use one formula for impulses. Time pieces can have finite support or constant tails. Presets reset all fields.';
        s.demo={'2*cos(3*t)+sin(5*t)','9',''};
        s.presets={'Phasors + linearity · sin and cos','2nd shift · delayed impulse',...
            'Duality + 1st shift · DC and tone','Signum · damping limit',...
            'Linearity · step from signum','Duality · reciprocal',...
            'Duality + derivative · double pole'};
        s.examples={s.demo,{'3*delta(t-2)-delta(t+1)','8',''},...
            {'2+3*exp(-4*j*t)','8',''},{'2*sgn(t)','8',''},...
            {'3*H(t-2)','8',''},{'3/(t+2)','8',''},{'2/(t-3)^2','8',''}};
        s.note=['Use delta, sgn, H, sin, cos, exp(j*b*t), constants or reciprocal powers 1 and 2. ' ...
            'Add up to 16 terms. For your answer use w, j and delta(w-b).'];
    case 9
        s.lecture='FT4';
        s.labels={'Signal f(t)  (formula or pieces)','Plot to +/- (s)  (optional)'};
        s.heights=[102 36];
        s.hint='Use a formula or pieces. A preset resets both fields. Range only affects plots.';
        s.note=['Use i or j, exp, sin, cos, abs, H, sgn or delta. ' ...
            'Try piecewise(t<0,-1,1). ' ...
            'Unlisted times are zero. Use Inf for infinity.'];
        s.presets={'Symmetry · one formula','Piecewise · one line per piece',...
                   'Piecewise · conditions in one line','Complex signal · real and imaginary',...
                   'Symmetry · shifted steps','Impulses · positions and areas'};
        s.examples={{'t^3*exp(-abs(t))','8'},...
            {sprintf('t+3, -3 <= t < 0\n3-t, 0 <= t <= 3'),'5'},...
            {'piecewise(t<0, exp(2*t), 2*exp(-t))','4'},...
            {'(1+j*t)*exp(-t^2)','3'},...
            {'H(t+2)-H(t-4)','6'},...
            {'2*delta(t-3)-2*delta(t+3)','5'}};
        s.demo=s.examples{1};
    case 10,s=energyFormFT();
    case 11,s=parsevalFormFT();
    case 12,s=convFormFT();
    case 13,s=rocFormFT();
    case {14,15},s=systemFormFT(k);
    otherwise,error('FT:Task','Choose task 1 to 15.');
end
if ismember(k,[1 4 5 6 8:13 15])
    % One common, visible convention for every time-piece field.
    s.hint=sprintf('%s\nOne piece per line: t+2, -2 <= t < 1\nAlso: 1-abs(t), abs(t) <= 1\nOr: t+2 | -2 | 1  (same as first row)',s.hint);
end
end

function r=ftReport(k,v)
r=solveReportFT(k,v);
if ismember(k,[1 4 5 11 12]) && (~isfield(r,'generic') || ~r.generic)
    r=shortSpectrumFT(r,k);
end
if ismember(k,[1 4]) && ~isempty(r.dc)
    if zeroFT(r.dc)
        r.answer{end+1}='!Zero signed area. The lobes can cancel even when the signal has energy.';
    else
        r.answer{end+1}='!F(0) is signed area. A time shift leaves this value unchanged.';
    end
elseif k==2 && isfield(r,'im') && isequal(r.im,sym(0))
    r.answer{end+1}='!Real spectrum. Negative lobes flip upward in magnitude and have phase pi.';
elseif k==3 && ~isempty(r.zeroStep)
    r.answer{end+1}=['\omega_n=n\left(' tx(r.zeroStep) '\right),\quad n=\pm1,\pm2,\ldots'];
    r.answer{end+1}='!For nonzero scale, these are the zeros. Phase is undefined there.';
end
% Add display rows only. Never feed an alternate form back to the solver.
if exist('Math3ExamForm','file')~=2,return;end
w=sym('w','real');
switch k
    case {1,4,12}
        label='F(\omega)';
    case 11
        [r.answer,r.working]=Math3ExamForm(r.answer,r.working,'|F(\omega)|^2',r.density,w,@tx);
        label='F(\omega)';
    case 5
        if r.generic,return;end
        label='G(\omega)';
    case 7
        label='H(\omega)';
    case 8
        if ~isequal(r.rules,{'Linearity by intervals'}),return;end
        label='F(\omega)';
    case {13,14,15}
        [r.answer,r.working]=Math3ExamForm(r.answer,r.working,'G(s)',r.result.G,sym('s'),@tx);
        responseLabel='F(\omega)';if k>=14,responseLabel='G(j\omega)';end
        if r.result.exists
            [r.answer,r.working]=Math3ExamForm(r.answer,r.working,responseLabel,r.result.F,w,@tx);
        end
        return
    otherwise
        return
end
[r.answer,r.working]=Math3ExamForm(r.answer,r.working,label,r.F,w,@tx);
end

function r=shortSpectrumFT(r,k)
% Only ordinary spectra. Leave the original integral, checks and domain
% alone. Test candidate identities exactly, never by a few graph points.
w=sym('w','real');F=r.F;raw=char(F);
if numel(raw)>500 || contains(raw,{'dirac','piecewise','heaviside','sign('}) || ...
        ~contains(raw,{'sin(','cos(','exp('}),return;end
label='F(\omega)';if k==5,label='G(\omega)';end
display='';entry='';reason='';derivation={};
try
    % Verify a shifted rectangle or triangle directly against the integral.
    if k==1 && isfield(r,'rows') && ~isempty(r.rows) && numel(r.rows)<=2
        seg=r.rows;lo=seg(1).lo;hi=seg(end).hi;
        if ~isequal(lo,sym(-Inf)) && ~isequal(hi,sym(Inf)) && isAlways(hi>lo,'Unknown','false')
            power=numel(seg);u=simplify((hi-lo)/(2*power));c=simplify((lo+hi)/2);
            phase=exp(-1i*c*w);
            uW=simplify(u*w);
            test=r.dc*phase*(sin(uW)/uW)^power;
            if ~zeroFT(r.dc) && sameSpectrumFT(test,F)
                base=tx(r.dc*phase);entry=char(r.dc*phase);
                if strcmp(base,'1'),base='';elseif strcmp(base,'-1'),base='-';
                elseif isSymType(r.dc*phase,'plus'),base=['\left(' base '\right)'];end
                pow='';if power==2,pow='^2';end
                display=[base '\,\mathrm{sinc}' pow '\left(' tx(uW) '\right)'];
                entry=['(' entry ')*sinc(' char(uW) ')' pow];
                derivation={'e^{jx}-e^{-jx}=2j\sin x'};
                if power==2
                    derivation{end+1}='1-\cos(2x)=2\sin^2 x';
                end
                reason='!Collect the centre delay and pair opposite exponentials. Use sinc(0) = 1.';
            end
        end
    end
    if isempty(display) && length(raw)>24 && (contains(raw,'+') || count(raw,'exp(')>1)
        best=length(tx(F));
        options={simplify(F,'Steps',18)};
        if count(raw,'exp(')>=2 && numel(raw)<240
            options{end+1}=simplify(rewrite(F,'sincos'),'Steps',20);
        end
        for n=1:numel(options)
            q=options{n};candidate=tx(q);
            if length(candidate)+8>=best || ~sameSpectrumFT(q,F),continue;end
            display=candidate;best=length(display);entry=char(q);
            reason='!Combine like terms and conjugate pairs. Keep all original exclusions and continuous limits.';
        end
    end
catch
    % Optional shorthand cannot replace or stop a completed calculation.
    return
end
if isempty(display),return;end
if ~isfield(r,'reuse'),r.reuse=cell(0,2);end
r.reuse(end+1,:)={'Exam form (w)',entry};
line=[label '=' display];
r.answer=[{'#Exam form',line,'#Original result'} reshape(r.answer,1,[])];
r.working=[reshape(r.working,1,[]) {'#Simplify the spectrum',reason} derivation ...
    {line,'!Verified algebraically against the original expression.'}];
end

function yes=sameSpectrumFT(p,q)
[n,d]=numden(p);[a,b]=numden(q);
delta=n*b-a*d;
yes=zeroFT(delta) || zeroFT(expand(rewrite(delta,'exp')));
end

function r=solveReportFT(k,v)
counts=[3 4 4 3 4 4 4 3 2 4 4 4 3 2 4];
if ~isnumeric(k) || ~isscalar(k) || ~ismember(k,1:numel(counts)) || ~iscell(v) || isempty(v) || numel(v)>counts(k)
    error('FT:Fields','Choose a task and supply its fields in order.');
end
v(end+1:counts(k))={''};
for n=1:numel(v)
    if isempty(v{n}),v{n}='';end
    if isnumeric(v{n}) && isscalar(v{n}),v{n}=num2str(v{n},16);end
    if isa(v{n},'sym') || (isstring(v{n}) && isscalar(v{n})),v{n}=char(v{n});end
    if ~ischar(v{n}),error('FT:Fields','Field %d needs a formula or number.',n);end
    v{n}=strtrim(v{n});
end
t=sym('t','real');w=sym('w','real');
if k>=14,r=systemReportFT(k,v,t,w);return;end
if k==13,r=rocReportFT(v,t,w);return;end
if k==12,r=convReportFT(v,t,w);return;end
if k==11,r=parsevalReportFT(v,t,w);return;end
if k==10,r=energyReportFT(v,t,w);return;end
if k==9,r=classReportFT(v,t,w);return;end
if k==8,r=generalReportFT(v,t,w);return;end
if k>=5,r=propertyReportFT(k,v,t,w);return;end
if isempty(v{2})
    if k==1,v{2}='Inf';else,v{2}='10';end
end
if k==1 && strcmpi(v{2},'inf')
    W=sym(Inf);
else
    W=readFT(v{2},'number','Frequency limit');
    if ~isempty(symvar(W)) || ~isAlways(W>0,'Unknown','false') || ~isfinite(double(W))
        error('FT:Width','Frequency limit must be a positive number in rad/s. Use Inf only for the full inverse.');
    end
end
r.status='Calculated';
r.graphs={'Real part','Imaginary part','Magnitude','Phase'};
rows=[];Fname='F(\omega)';
if k==1
    [inputRows,preview]=ordinaryPiecesFT(v{1},t,w);
    if any(arrayfun(@(u)~zeroFT(imag(u.f)),inputRows))
        error('FT:Real','Transform by intervals expects real signals. For a complex signal use Linearity with time pieces.');
    end
    [F,work,dc,rows]=ordinarySpectrumFT(inputRows,t,w);
    % A sum can generate several integration terms on a single interval.
    % The time graph must plot the original sum only once.
    if ~isempty(rows)
        plotRows=rows([]);
        for u=inputRows
            if zeroFT(u.f),continue;end
            which=find(arrayfun(@(x)isequal(x.lo,u.lo) && isequal(x.hi,u.hi),rows));
            if isempty(which),continue;end
            item=rows(which(1));item.f=u.f;
            if numel(which)>1,item.b=min(abs([rows(which).b]));end
            plotRows(end+1)=item; %#ok<AGROW>
        end
        rows=plotRows;
    end
    if isempty(rows)
        rows=struct('lo',sym(-Inf),'hi',sym(Inf),'f',sym(0),'b',sym(0));
    end
    if isinf(double(W))
        preview{end+1}='!Full inverse over all angular frequencies.';
    else
        preview{end+1}=['-\Omega\leq\omega\leq\Omega,\quad\Omega=' tx(W) '\ \mathrm{rad/s}'];
    end
    r.graphs=[{'Signal'} r.graphs];
    targets={F};labels={'F'};
    r.answer={['F(\omega)=' tx(F)],['F(0)=' tx(dc)]};
    if isinf(double(W))
        bounds='_{-\infty}^{\infty}';output='f(t)';
        invNote='!Full inverse. At jumps use the midpoint of the two one-sided limits.';
    else
        bounds=['_{' tx(-W) '}^{' tx(W) '}'];output='g(t)';
        invNote='!Keep both signs of frequency up to the cutoff. The plot shows F within that band.';
    end
    % Keep the differential and both limits attached when the spectrum is long.
    invWork={'#Inverse integral',[output '=\frac{1}{2\pi}\int' bounds ' F(\omega)e^{j\omega t}\;d\omega']};
    if length(tx(F))<=55
        invWork{end+1}=[output '=\frac{1}{2\pi}\int' bounds '\left(' tx(F) '\right)e^{j\omega t}\;d\omega'];
    else
        invWork{end+1}=['F(\omega)=' tx(F)];
    end
    invWork{end+1}=invNote;
elseif k==4
    if timeRowsFT(v{1})
        [inputRows,preview]=ordinaryPiecesFT(v{1},t,w);
        [F,work,dc]=ordinarySpectrumFT(inputRows,t,w);
        work=[{'#Linearity','\mathcal{F}\{\sum_k f_k(t)\}=\sum_k F_k(\omega)',...
            '!Extend each piece by zero outside its interval, transform each piece and add.'} work];
    else
        [F,dc,work,preview]=linearFT(v{1},t,w);
    end
    preview{end+1}=['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'];
    targets={F};labels={'F'};
    r.answer={['F(\omega)=' tx(F)],['F(0)=' tx(dc)]};
    invWork={};
else
    F=readFT(v{1},'w','Given F(w)');
    preview={'#What MATLAB read',[Fname '=' tx(F)],['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}']};
    work={};invWork={};
    try
        dc=limit(F,w,0);
        if ~isempty(regexp(char(dc),'Inf|NaN|limit|undefined','once')),dc=[];end
    catch
        dc=[];
    end
end
[re,im]=cartFT(F);
if k==2
    targets={re,im};labels={'Re','Im'};
    r.answer={['\mathrm{Re}\,F=' tx(re)],['\mathrm{Im}\,F=' tx(im)]};
end
preview=[preview {'!t in s, w in rad/s. A real, a, B, L, T, alpha, beta, tau positive. F has signal units times seconds.'}];
cart={'#Cartesian spectrum','F=R+jI,\quad R=\mathrm{Re}\,F,\quad I=\mathrm{Im}\,F'};
[num,den]=numden(F);
if k==2
    % numden can rotate both parts by j, hiding the written conjugate.
    [num,den]=enteredFractionFT(v{1},F,num,den);
end
if k==2 && ~isequal(imag(den),sym(0)) && length(char(F))<160
    [cart,preview{2}]=cartesianWorkFT(num,den,w);
elseif ~isequal(den,sym(1)) && ~isequal(imag(den),sym(0)) && length(char(F))<85
    cart=[cart {'!Multiply top and bottom by the conjugate of the denominator.',...
        ['F=\frac{\left(' tx(num) '\right)\left(' tx(conj(den)) '\right)}{' tx(simplify(den*conj(den))) '}']}];
else
    cart=[cart {'R=\frac{F+\overline{F}}{2},\qquad I=\frac{F-\overline{F}}{2j}',...
        ['F=' tx(F)],['\overline{F}=' tx(conj(F))]}];
end
cart=[cart {['R=' tx(re)],['I=' tx(im)]}];
r.working=[work cart invWork];
r.checks=parityChecks(k,re,im,w,dc);
if k==3
    if isempty(dc),error('FT:Origin','Given F(w) needs a finite two-sided limit at zero. Poles and impulses are unsupported.');end
    [r,status,extra,proposed]=polarFT(r,F,re,im,w,dc,v(3:4));
    r.holes=polarHolesFT(F,w);
    if ~isempty(r.holes)
        r.answer{end+1}='!Use the continuous limits at these removable 0/0 points.';
        for n=1:size(r.holes,1)
            point=tx(r.holes(n,1));val=r.holes(n,2);
            row=['M(' point ')=' tx(simplify(abs(val)))];
            if ~zeroFT(val)
                row=[row ',\quad\theta(' point ')=' tx(atan2(imag(val),real(val)))]; %#ok<AGROW>
            end
            r.answer{end+1}=row;
        end
    end
else
    [status,extra,proposed]=compareFT(targets,labels,v(3:end),w);
end
r.zeroStep=[];
if any(k==[1 3 4]) && ~isempty(dc)
    [r.zeroStep,marks]=axisFT(F,w,dc);
    r.checks=[marks r.checks];
end
if ~isempty(status),r.status=status;end
r.preview=[preview proposed];
r.checks=[extra r.checks {'#Conventions and graph checks',...
    'F(\omega)=\int_{-\infty}^{\infty} f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '\mathrm{sinc}(x)=\frac{\sin x}{x},\quad\mathrm{sinc}(0)=1',...
    '!Use sinc(x/pi) in ordinary MATLAB. The app already uses the course definition.',...
    '|F|=\sqrt{R^2+I^2},\quad\arg F=\mathrm{atan2}(I,R)',...
    '!Phase is undefined at zeros. Graphs use 1 for any symbolic parameter. Continuous angular frequency, no sampling or DFT scaling.'}];
r.F=F;r.re=re;r.im=im;r.dc=dc;r.rows=rows;r.W=W;
data=struct('k',k,'F',F,'W',W,'dc',dc,'rows',{rows},'zeroStep',r.zeroStep);
if k==3,data.holes=double(r.holes);end
r.plot=@(ax,n,scale)drawFT(ax,n,scale,data);
end

function [rows,F,dc,work]=integrateFT(body,t,w)
% Receive disjoint time pieces or the individual terms of their sums.
N=numel(body);
rows=repmat(struct('lo',[],'hi',[],'f',[],'b',[]),1,N);
work={'#Definition and support','F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    '!Split the integral wherever the formula changes. Zero outside the entered intervals adds nothing.'};
terms=sym(zeros(1,N));areas=terms;
for n=1:N
    ix=num2str(n);tag=['Row ' ix];
    f=body(n).f;lo=body(n).lo;hi=body(n).hi;
    [P,b]=decomposeFT(f,t,tag);
    rows(n)=struct('lo',lo,'hi',hi,'f',f,'b',b);
    left=isequal(lo,sym(-Inf));right=isequal(hi,sym(Inf));
    if ~isequal(P,sym(0)) && ((left && ~isAlways(real(b)>0,'Unknown','false')) || ...
            (right && ~isAlways(real(b)<0,'Unknown','false')))
        error('FT:Decay','%s must decay at its infinite end. Check the exponential sign or use finite limits.',tag);
    end
    q=b-1i*w;
    B=P/q-diff(P,t)/q^2+diff(P,t,2)/q^3;
    U=exp(q*t)*B;
    high=edgeFT(U,t,hi,right);low=edgeFT(U,t,lo,left);
    terms(n)=simplify(high-low,'Steps',12);
    if isequal(b,sym(0))
        c0=subs(P,t,0);c1=subs(diff(P,t),t,0);c2=diff(P,t,2)/2;
        primitive=c0*t+c1*t^2/2+c2*t^3/3;
        areas(n)=edgeFT(primitive,t,hi,right)-edgeFT(primitive,t,lo,left);
    else
        areas(n)=subs(terms(n),w,0);
    end
    symbol=['F_{' ix '}'];bounds=['_{' tx(lo) '}^{' tx(hi) '}'];
    block={['#Interval ' ix],...
        [symbol '=\int' bounds '\left(' tx(f) '\right)e^{-j\omega t}\,dt'],...
        ['q=' tx(q) ',\quad P(t)=' tx(P)],...
        [symbol '=\int' bounds 'P(t)e^{qt}\,dt']};
    if has(P,t)
        block=[block {'!Integrate by parts until the remaining derivative vanishes.',...
            '\int P e^{qt}\;dt=e^{qt}\left(\frac{P}{q}-\frac{P''}{q^2}+\frac{P''''}{q^3}\right)'}]; %#ok<AGROW>
    end
    block{end+1}=[symbol '=\left[e^{qt}\left(' tx(subs(B,w,1i*(sym('q')-b))) '\right)\right]' bounds]; %#ok<AGROW>
    if left || right
        block{end+1}='!The exponential decays faster than any polynomial at the infinite endpoint.'; %#ok<AGROW>
    end
    work=[work block {[symbol '=\left(' tx(high) '\right)-\left(' tx(low) '\right)'],...
        [symbol '=' tx(terms(n))]}]; %#ok<AGROW>
end
dc=simplify(sum(areas));
F=sum(terms);
if N<=3,F=simplify(F,'Steps',25);end
ids=arrayfun(@(n)sprintf('F_{%d}',n),1:N,'UniformOutput',false);
work=[work {'#Combine the intervals',['F(\omega)=' strjoin(ids,'+')]}];
if N==1 && ~has(rows(1).f,t) && ~left && ~right
    d=(hi-lo)/2;c=(hi+lo)/2;
    F=simplify(2*f*sin(w*d)*exp(-1i*c*w)/w);
    work=[work {['d=\frac{u-l}{2}=' tx(d) ',\qquad c=\frac{u+l}{2}=' tx(c)],...
        '!Here l and u are the lower and upper limits. Combine the two endpoint exponentials.',...
        'e^{jx}-e^{-jx}=2j\sin x',...
        ['F(\omega)=\left(' tx(2*f*d) '\right)e^{' tx(-1i*c*w) '}\,\mathrm{sinc}\left(' tx(w*d) '\right)']}];
elseif N<=3
    [R,I]=cartFT(F);
    if isequal(I,sym(0)),F=R;elseif isequal(R,sym(0)),F=1i*I;end
end
work=[work {['F(\omega)=' tx(F)],'!At zero frequency the exponential is 1. Use the signed area even if the formula gives 0/0.',...
    ['F(0)=\int_{-\infty}^{\infty} f(t)\,dt=' tx(dc)]}];
end

function [P,b]=decomposeFT(f,t,tag)
b=sym(0);
ex=findSymType(f,'exp');
for i=1:numel(ex)
    if has(ex(i),t)
        b=simplify(diff(ex(i),t)/ex(i));
        break
    end
end
P=simplify(f*exp(-b*t));
if has(b,t) || ~isequal(simplify(diff(P,t,3)),sym(0))
    error('FT:Shape','%s supports one real polynomial through degree 2 times one exponential exp(b*t). Split at any corner.',tag);
end
end

function y=edgeFT(g,t,x,infinite)
if infinite,y=sym(0);else,y=subs(g,t,x);end
end

function [re,im]=cartFT(F)
re=real(F);im=imag(F);
if length(char(F))<=110
    re=simplify(re,'Steps',20);im=simplify(im,'Steps',20);
end
end

function [N,D]=enteredFractionFT(raw,F,N,D)
% Keep the numerator and denominator of a single outer quotient as typed.
% For a sum of quotients or another root operation keep MATLAB's numden.
raw=strtrim(raw);
depth=cumsum((raw=='(')-(raw==')'));
while raw(1)=='(' && all(depth(1:end-1)>0)
    raw=strtrim(raw(2:end-1));
    depth=cumsum((raw=='(')-(raw==')'));
end
op=find(depth==0 & ismember(raw,'/*+-'));
if isempty(op) || raw(op(end))~='/',return;end
for k=op
    if ~ismember(raw(k),'+-'),continue;end
    prev=find(~isspace(raw(1:k-1)),1,'last');
    if ~isempty(prev) && ~ismember(raw(prev),'/*+-^'),return;end
end
top=readFT(raw(1:op(end)-1),'w','Numerator');
bottom=readFT(raw(op(end)+1:end),'w','Denominator');
if isequal(top/bottom,F),N=top;D=bottom;end
end

function [lines,preview]=cartesianWorkFT(N,D,w)
% A term has a real symbolic coefficient and a separate power of j.
% This preserves the cross products and j^2 before symbolic arithmetic
% cancels them. The solver's original real(F) and imag(F) stay untouched.
[a,b]=cartFT(N);[c,d]=cartFT(D);
u=cartTermsFT(a,w);v=cartTermsFT(b,w);
x=cartTermsFT(c,w);y=cartTermsFT(d,w);
p=[u v];jp=[zeros(size(u)) ones(size(v))];
q=[x y];jq=[zeros(size(x)) ones(size(y))];
n=cartSumFT(p,jp);den=cartSumFT(q,jq);
bar=cartSumFT([x -y],jq);
preview=['F(\omega)=\frac{' n '}{' den '}'];
lines={'#Conjugate the denominator',preview,...
    '!Keep the real part. Reverse the sign of the imaginary part.',...
    ['D=' den ',\quad \overline{D}=' bar],...
    '!Multiply the numerator and denominator by the same conjugate wherever D is nonzero.',...
    'F=\frac{N}{D}\cdot\frac{\overline{D}}{\overline{D}}',...
    ['F=\frac{\left(' n '\right)\left(' bar '\right)}{\left(' den '\right)\left(' bar '\right)}']};
sq=['\left(' cartSumFT(x) '\right)^2+\left(' cartSumFT(y) '\right)^2'];
denReal=c^2+d^2;
realDen=cartSumFT(cartTermsFT(denReal,w));
lines=[lines {'#Real denominator','(c+jd)(c-jd)=c^2+d^2',...
    ['D\overline{D}=' sq],...
    ['D\overline{D}=' cartSumFT([cartTermsFT(c^2,w) cartTermsFT(d^2,w)])],...
    ['D\overline{D}=' realDen],...
    '#Expand the numerator',['N\overline{D}=\left(' n '\right)\left(' bar '\right)']}];
% Distribute modest polynomials term by term. For larger inputs use
% four grouped products to keep the derivation legible.
if numel(p)*numel(q)>16
    p=[a b];jp=[0 1];x=c;y=d;jq=[0 1];
end
products=reshape([x -y].'*p,1,[]);
powers=reshape(jq.'+jp,1,[]);
lines{end+1}=['N\overline{D}=' cartSumFT(products,powers)];
if any(powers==2) && ~isequal(b,sym(0))
    products(powers==2)=-products(powers==2);
    powers(powers==2)=0;
    lines=[lines {'!The product of two purely imaginary terms is real.',...
        'j^2=-1',['N\overline{D}=' cartSumFT(products,powers)]}];
else
    powers(powers==2)=0;
end
r=products(powers==0);i=products(powers==1);
R=cartSumFT(cartTermsFT(sum(r),w));
iv=cartTermsFT(sum(i),w);I=cartSumFT(iv);
lines=[lines {'#Collect the terms','N\overline{D}=P+jQ',...
    ['P=' strjoin(unique({cartSumFT(r),R},'stable'),'=')],...
    ['Q=' strjoin(unique({cartSumFT(i),I},'stable'),'=')]}];
% Expose a common power even when simplify only reports the factored form.
if numel(iv)>1 && has(iv(1),w)
    [~,mon]=coeffs(iv(1),w);
    common=mon(1);
    if startsWith(I,'-'),common=-common;end
    lines{end+1}=['Q=' I '=' tx(common) '\left(' cartSumFT(iv./common) '\right)'];
end
lines=[lines {'!Divide each coefficient by the real denominator. The imaginary coefficient excludes j.',...
    'F=R+jI,\quad R=\frac{P}{D\overline{D}},\quad I=\frac{Q}{D\overline{D}}',...
    ['R=\frac{' R '}{' realDen '},\qquad I=\frac{' I '}{' realDen '}']}];
end

function v=cartTermsFT(p,w)
% Increasing powers make it easy to follow each term across the rows.
v=p;
if ~has(p,w) || length(char(p))>160,return;end
try
    [co,mon]=coeffs(p,w);
    if numel(co)<=12 && ~any(has(co,w))
        v=fliplr(co.*mon);
    end
catch
    % Non-polynomial coefficients (e.g. cos(w)) stay grouped.
end
end

function str=cartSumFT(v,jp)
if nargin==1,jp=zeros(size(v));end
str='';
for k=1:numel(v)
    if isequal(v(k),sym(0)),continue;end
    z=tx(v(k));sgn='+';
    if isSymType(v(k),'plus')
        z=strcat('\left(',z,'\right)');
    elseif startsWith(z,'-')
        sgn='-';z=strtrim(z(2:end));
    end
    if isempty(str) && sgn=='+',sgn='';end
    if jp(k)>0
        mark='j';if jp(k)==2,mark='j^2';end
        if strcmp(z,'1'),z='';end
        factor=regexp(z,'^\d+','match','once');
        z=[factor mark z(numel(factor)+1:end)];
    end
    str=[str sgn z]; %#ok<AGROW>
end
if isempty(str),str='0';end
end

function lines=parityChecks(k,re,im,w,dc)
zr=isequal(re,sym(0));zi=isequal(im,sym(0));
lines={'#Symmetry'};
if k==1
    lines{end+1}='!The signal is real. Cosine is even and sine is odd, so opposite times can cancel.';
    lines{end+1}='F(-\omega)=\overline{F(\omega)}';
    if zr && zi
        lines{end+1}='!Zero signal. Both even and odd.';
    elseif zi
        lines{end+1}='!Even signal. Real, even spectrum. The sine integral vanishes.';
        lines{end+1}='F=2\int_0^\infty f(t)\cos(\omega t)\,dt';
    elseif zr
        lines{end+1}='!Odd signal. Imaginary, odd spectrum. The cosine integral vanishes.';
        lines{end+1}='F=-2j\int_0^\infty f(t)\sin(\omega t)\,dt';
    else
        lines{end+1}='!Both parts remain. If neither vanishes identically, the signal is neither even nor odd.';
    end
else
    evenR=zeroFT(subs(re,w,-w)-re);oddI=zeroFT(subs(im,w,-w)+im);
    if evenR && oddI
        lines{end+1}='F(-\omega)=\overline{F(\omega)}';
        if zr && zi
            lines{end+1}='!Zero spectrum. Both even and odd.';
        elseif zi
            lines{end+1}='!Real, even spectrum. Its inverse is real and even when it exists.';
        elseif zr
            lines{end+1}='!Imaginary, odd spectrum. Its inverse is real and odd when it exists.';
        else
            lines{end+1}='!Even real part and odd imaginary part. If both are nonzero functions, a real inverse has neither parity.';
        end
    else
        lines{end+1}='!Conjugate symmetry was not established. Do not assume the inverse is real.';
    end
end
if ~isempty(dc),lines{end+1}=['F(0)=' tx(dc)];end
end

function tf=zeroFT(x)
tf=isequal(x,sym(0)) || isequal(simplify(x,'Steps',20),sym(0));
end

function [status,checks,echo]=compareFT(targets,labels,raw,w,polarParts)
status='';checks={};echo={};scores=[];
for k=1:numel(targets)
    if isempty(raw{k}),continue;end
    label=labels{k};
    if strcmp(label,'g(t)')
        if ~isempty(regexp(raw{k},'\<w\>','once')),error('FT:Guess','Use t in your inverse g(t).');end
        body=regexprep(raw{k},'\<t\>','w');
        guess=subs(readFT(body,'w','Your g(t)'),sym('w','real'),w);
    else
        guess=readFT(raw{k},'w',['Your ' label]);
    end
    if ~ismember(label,{'F','G','g(t)','H'}) && ~zeroFT(imag(guess)) && ~isAlways(imag(guess)==0,'Unknown','false')
        error('FT:Part','Your %s must be a real coefficient. Omit the factor j.',label);
    end
    echo=[echo {['#Your ' label ' (optional)'],tx(guess)}]; %#ok<AGROW>
    note='!Difference = your expression minus the calculated one, with removable limits understood.';
    undefined=false;
    if strcmp(label,'phase')
        % Compare reconstructed complex values. This respects whole turns
        % and excludes points where the zero vector has no direction.
        undefined=isequal(polarParts(1),sym(0));
        d=simplify(polarParts(1)*(cos(guess)+1i*sin(guess))-polarParts(2),'Steps',35);
        note='!Compare the reconstructed complex value with F wherever magnitude is nonzero. Whole turns give the same phase.';
    else
        d=simplify(guess-targets{k},'Steps',30);
    end
    score=3;detail={};
    if undefined
        detail={'!The spectrum vanishes everywhere. There is no phase to compare.'};
    elseif zeroFT(d) || isAlways(d==0,'Unknown','false')
        score=1;detail={'!The symbolic difference simplifies to zero.'};
    else
        % A single exact counterexample disproves an identity. Agreement
        % at sample points alone can never establish correctness.
        vars=symvar(d);
        for n=1:8
            vals=sym((1:numel(vars))+n);
            samplePoints=[-1 2 -3 4 -7 11 -13 17];
                if n<=4,probePoint=sym(samplePoints(n))/2;else,probePoint=sym(samplePoints(n))/3;end
                vals(ismember(vars,w))=probePoint;
            z=d;
            if ~isempty(vars),z=subs(d,vars,vals);end
            try
                if isfinite(double(z)) && isAlways(z~=0,'Unknown','false')
                    score=4;detail={'!A nonzero difference disproves agreement as an identity.'};
                    if ~isempty(vars)
                        args=arrayfun(@(i)[tx(vars(i)) '=' tx(vals(i))],1:numel(vars),'UniformOutput',false);
                        detail{end+1}=strjoin(args,',\\quad '); %#ok<AGROW>
                    end
                    detail{end+1}=['\Delta=' tx(z)];break %#ok<AGROW>
                end
            catch
                % A singular or undecidable probe supplies no verdict.
            end
        end
        if score==3
            detail={'!No identity or exact counterexample was established. Check signs, domains and limits by hand.'};
            % Only sample ordinary functions in a single real variable.
            if isscalar(vars) && isequal(vars,w) && ~contains(char(d),{'dirac','heaviside','piecewise'})
                try
                    pts=[-3.13 -1.17 -.31 .53 1.41 2.67 4.12];
                    probe=double(subs(d,w,pts));
                    if numel(probe)==numel(pts) && all(isfinite(probe)) && all(abs(probe)<1e-10)
                        score=2;
                        detail={'!The residual was below 1e-10 at seven samples. No symbolic proof. Check the original domain, signs and zeros.'};
                    end
                catch
                    % Leave an unevaluable residual inconclusive.
                end
            end
        end
    end
    scores(end+1)=score; %#ok<AGROW>
    choices={'Correct','Numerical agreement','Inconclusive','Incorrect'};
    checks=[checks {['#Your ' label '   /   ' choices{score}],note} detail]; %#ok<AGROW>
end
if ~isempty(scores),status=choices{max(scores)};end
end

function s=tx(x)
s=strrep(latex(x),'\mathrm{heaviside}','H');
s=strrep(s,'\mathrm{i}','j');
s=strrep(s,'\mathrm{1i}','j');
s=regexprep(s,'(?<![a-zA-Z\\])i(?![a-zA-Z])','j');
s=regexprep(s,'(?<![\d.])1\{\}j','j');
s=strrep(s,'{}j','j');
s=strrep(s,'w\,j','j\omega ');
s=regexprep(s,'w\\,(\d+)j','$1j\\omega ');
s=regexprep(s,'(?<![a-zA-Z\\])w(?![a-zA-Z])','\\omega ');
s=strrep(s,'w_{0}','\omega_0');
s=strrep(s,'w_0','\omega_0');
s=strrep(s,'t\,j','jt');
s=regexprep(s,'t\\,(\d+)j','$1jt');
s=strtrim(s);
end

function [out,atoms]=readFT(raw,kind,label)
% In generalized expressions keep each distribution separate until its
% argument and coefficient have been checked. Other modes never see tokens.
signal=strcmp(kind,'generalTime');dist=signal || strcmp(kind,'generalW');
atoms=struct('z',{},'name',{},'arg',{});
if dist,kind='w';end
% Recursive, scalar arithmetic only. No workspace lookup or evaluation.
raw=strtrim(raw);
if isempty(raw),error('FT:Missing','%s is empty.',label);end
if strcmp(kind,'bound') && any(strcmpi(raw,{'Inf','+Inf','-Inf'}))
    out=sym(Inf);if raw(1)=='-',out=-out;end
    return
end
if length(raw)>420 || ~isempty(regexp(raw,'[^a-zA-Z\d\s.,+*/^()-]','once'))
    error('FT:Syntax','%s needs a short scalar formula using * for products and ^ for powers.',label);
end
raw=strrep(strrep(strrep(raw,char(8722),'-'),char(215),'*'),char(960),'pi');
raw=strrep(strrep(strrep(raw,char(945),'alpha'),char(946),'beta'),char(969),'w');
if strcmp(kind,'w'),raw=strrep(raw,'atan2','atanTwo');end
if contains(raw,',') && ~contains(raw,'atanTwo'),error('FT:Syntax','%s. Use a decimal point for decimals.',label);end
raw=regexprep(raw,'(?<=[0-9])([ij])\>','*$1');
tokens=regexp(raw,'w[012]|[a-zA-Z]+|(?:\d+\.?\d*|\.\d+)|\S','match');
tokens{end+1}='';pos=1;
try
    out=addTerms();
    if pos<numel(tokens),error('FT:Parse','Check parentheses and use * for multiplication.');end
    if ~isempty(regexp(char(out),'NaN|Inf|undefined','once'))
        error('FT:Parse','Division by zero or a nonfinite value.');
    end
    if ~strcmp(kind,'w') && ~zeroFT(imag(out))
        error('FT:Parse','Use a real value.');
    end
catch err
    msg='Check the formula, signs, powers and parentheses.';
    if strcmp(err.identifier,'FT:Parse'),msg=err.message;end
    error('FT:Field','%s. %s',label,msg);
end
    function x=addTerms()
        x=factors();
        while any(strcmp(tokens{pos},{'+','-'}))
            op=tokens{pos};pos=pos+1;y=factors();
            if op=='+',x=x+y;else,x=x-y;end
        end
    end
    function x=factors()
        x=signedPower();
        while any(strcmp(tokens{pos},{'*','/'}))
            op=tokens{pos};pos=pos+1;y=signedPower();
            if op=='*',x=x*y;else,x=x/y;end
        end
    end
    function x=signedPower()
        if any(strcmp(tokens{pos},{'+','-'}))
            minus=strcmp(tokens{pos},'-');pos=pos+1;x=signedPower();
            if minus,x=-x;end
            return
        end
        x=atom();
        if strcmp(tokens{pos},'^')
            pos=pos+1;y=signedPower();
            if isequal(y,sym(1)/2) && ~dist
                x=sqrt(x);return
            end
            if ~isempty(symvar(y)) || ~isAlways(abs(y)<=24,'Unknown','false') || ~isequal(y,round(y))
                error('FT:Parse','Use integer powers from -24 to 24 and exp(...) for exponentials.');
            end
            x=x^y;
        end
    end
    function x=atom()
        token=tokens{pos};pos=pos+1;
        if dist && (ismember(token,{'delta','dirac','sgn'}) || ...
                (signal && ismember(token,{'sin','cos','exp','sign','H','heaviside'})))
            if ~strcmp(tokens{pos},'('),error('FT:Parse','Use parentheses after the function name.');end
            pos=pos+1;before=numel(atoms);arg=addTerms();closing();
            if numel(atoms)~=before
                error('FT:Parse','Use one function at a time with an affine argument, e.g. 3*t-2.');
            end
            if strcmp(token,'sgn'),token='sign';end
            if strcmp(token,'H'),token='heaviside';end
            if strcmp(token,'delta'),token='dirac';end
            if ~strcmp(token,'exp') && ~zeroFT(imag(arg))
                error('FT:Parse','Use a real argument for this function.');
            end
            if ~signal && strcmp(token,'sign'),x=sign(arg);return;end
            % A constant phase or trigonometric coefficient is a scalar,
            % not another time-dependent factor in the signal.
            if signal && ~has(arg,sym('t','real')) && ~strcmp(token,'dirac')
                x=generalValueFT(token,arg);
                return
            end
            x=sym(sprintf('ftAtom%d',before+1));
            atoms(end+1)=struct('z',x,'name',token,'arg',arg);
            return
        end
        switch token
            case '('
                x=addTerms();closing();
            case {'exp','cos','sin','sinc'}
                if ~strcmp(tokens{pos},'('),error('FT:Parse','Parenthesize function arguments.');end
                pos=pos+1;arg=addTerms();closing();
                switch token
                    case 'exp',x=exp(arg);
                    case 'sin',x=sin(arg);
                    case 'cos',x=cos(arg);
                    case 'sinc'
                        if isequal(arg,sym(0)),x=sym(1);else,x=sin(arg)/arg;end
                end
            case {'H','heaviside'}
                if ~strcmp(kind,'w') || ~strcmp(tokens{pos},'('),error('FT:Parse','Use H(argument) for a unit step.');end
                pos=pos+1;arg=addTerms();closing();
                if ~zeroFT(imag(arg)),error('FT:Parse','Step argument must be real.');end
                x=heaviside(arg);
            case {'abs','sqrt','atan','atanTwo','sign','sgn'}
                if ~strcmp(kind,'w') && ~ismember(token,{'sqrt','abs'}),error('FT:Parse','Use this function in spectra only.');end
                if ~strcmp(tokens{pos},'('),error('FT:Parse','Parenthesize function arguments.');end
                pos=pos+1;arg=addTerms();
                switch token
                    case 'sqrt'
                        if dist && ~isempty(atoms) && any(has(arg,[atoms.z])),error('FT:Parse','Square roots of distributions are unsupported.');end
                        x=sqrt(arg);
                    case 'abs',x=abs(arg);
                    case 'atan',x=atan(arg);
                    case {'sign','sgn'},x=sign(arg);
                    case 'atanTwo'
                        if ~strcmp(tokens{pos},','),error('FT:Parse','Use atan2(y,x) with real arguments.');end
                        pos=pos+1;other=addTerms();
                        if ~zeroFT(imag(arg)) || ~zeroFT(imag(other)),error('FT:Parse','Both atan2 inputs must be real.');end
                        x=atan2(arg,other);
                end
                closing();
            case 'pi'
                x=sym(pi);
            case {'t','w'}
                if (signal && ~strcmp(token,'t')) || (~signal && ~strcmp(token,kind)),error('FT:Parse','Unexpected variable. Use t in the signal and w in the spectrum.');end
                x=sym(token,'real');
            case {'i','j'}
                if ~strcmp(kind,'w'),error('FT:Parse','Use j only in frequency expressions.');end
                x=sym(1i);
            case {'a','B','L','T','alpha','beta','tau'},x=sym(token,'positive');
            case {'A','C','D','K','b','d','phi','w0','w1','w2'},x=sym(token,'real');
            otherwise
                if isempty(regexp(token,'^(\d+\.?\d*|\.\d+)$','once'))
                    error('FT:Parse','Use real A, C, D, K, b, d, phi, w0, w1, w2 or positive a, B, L, T, alpha, beta, tau. Check products and function names.');
                end
                x=str2sym(token);
        end
    end
    function closing()
        if ~strcmp(tokens{pos},')'),error('FT:Parse','Missing closing parenthesis or multiplication sign.');end
        pos=pos+1;
    end
end

function drawFT(ax,section,scale,data)
% Evaluate exact, continuous formulas only. No sampled-signal normalization.
ink=[.08 .15 .24]; lineColor=[.005 .39 .36];
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',13*scale,'Box','on');
items=data.F;
if data.k==1
    r=data.rows;
    items=[items r.f r.lo r.hi];
end
vars=symvar(items);
names=arrayfun(@char,vars,'UniformOutput',false);
param=~ismember(names,{'t','w'});
v=vars(param);
if ~isempty(v)
    items=subs(items,v,ones(size(v)));
end
W=double(data.W);
if data.k==1
    n=numel(r);
    f=items(2:n+1);
    lo=double(items(n+2:2*n+1));hi=double(items(2*n+2:end));
    b=[r.b];if ~isempty(v),b=subs(b,v,ones(size(v)));end
    rates=abs(double(b));
    if isinf(W)
        widths=hi-lo;
        W=max([8*pi./widths(isfinite(widths)) 6*rates]);
        if isempty(W) || W<=0,W=8;end
    end
elseif isinf(W)
    W=8;
end
if data.k==1 && section==1
    desc='Time signal';xlabel(ax,'t (s)');ylabel(ax,'f(t)  (signal units)');
    left=~isfinite(lo);right=~isfinite(hi);
    rates(rates==0)=1; % Fallback scale for a zero tail.
    lo(left & right)=-4.5./rates(left & right);
    hi(left & right)=4.5./rates(left & right);
    lo(left)=hi(left)-9./rates(left);
    hi(right)=lo(right)+9./rates(right);
    d=.09*(hi(end)-lo(1));
    limits=[lo(1)-d hi(end)+d];xlim(ax,limits);
    vals=0;xold=limits(1);yold=0;
    for k=1:n
        x=linspace(lo(k),hi(k),801);
        y=real(ftPlotValues(f(k),x));
        if ~left(k)
            if lo(k)>xold
                plot(ax,[xold lo(k)],[0 0],'Color',lineColor,'LineWidth',2);
                ftPlotJump(ax,xold,yold,0,lineColor);yold=0;
            end
            ftPlotJump(ax,lo(k),yold,y(1),lineColor);
        end
        plot(ax,x,y,'Color',lineColor,'LineWidth',2);
        vals=[vals min(y) max(y)]; %#ok<AGROW>
        xold=hi(k);yold=y(end);
    end
    if ~right(end)
        plot(ax,[xold limits(2)],[0 0],'Color',lineColor,'LineWidth',2);
        ftPlotJump(ax,xold,yold,0,lineColor);
    end
    ftPlotRange(ax,vals);
else
    j=section-(data.k==1);
    titles={'Real part','Imaginary part','Magnitude','Principal phase'};
    labels={'Re F(\omega)','Im F(\omega)','|F(\omega)|','arg F(\omega) (rad)'};
    desc=titles{j};xlabel(ax,'\omega (rad/s)');
    x=linspace(-W,W,4001);mid=(numel(x)+1)/2;x(mid)=0;
    if ~isempty(data.zeroStep)
        step=data.zeroStep;
        if ~isempty(v),step=subs(step,v,ones(size(v)));end
        step=double(step);nZeros=floor(W/step);
        if nZeros>0 && nZeros<=250
            roots=step*[-nZeros:-1 1:nZeros];
            x=unique([x roots]);mid=find(x==0,1);
        end
    end
    hp=[];
    if isfield(data,'holes') && ~isempty(data.holes)
        hp=data.holes(abs(data.holes(:,1))<=W,:);
        x=unique([x real(hp(:,1)).']);mid=find(x==0,1);
    end
    z=ftPlotValues(items(1),x);
    if ~isempty(hp)
        [~,ix]=ismember(real(hp(:,1)),x);z(ix)=hp(:,2);
    end
    if ~isempty(data.dc)
        dc=data.dc;if ~isempty(v),dc=subs(dc,v,ones(size(v)));end
        z(mid)=double(dc);
    end
    z(~isfinite(z))=NaN;
    tol=1e-11*max(abs(z),[],'omitnan');
    z(abs(imag(z))<=tol)=real(z(abs(imag(z))<=tol));
    z(abs(real(z))<=tol)=1i*imag(z(abs(real(z))<=tol));
    if j==4
        y=angle(z);y(abs(z)<=tol)=NaN;
        y([false abs(diff(y))>3])=NaN; % No lines across phase jumps.
        ylim(ax,[-1.16 1.16]*pi);yticks(ax,(-2:2)*pi/2);
        yticklabels(ax,{'-\pi','-\pi/2','0','\pi/2','\pi'});
        ylabel(ax,labels{j});
        if ~any(isfinite(y))
            text(ax,0,0,'Phase undefined','HorizontalAlignment','center','Color',ink);
        end
    else
        curves={real(z),imag(z),abs(z)};y=curves{j};
        ylabel(ax,[labels{j} '  (unit \cdot s)']);ftPlotRange(ax,y);
    end
    if data.k==5 && contains(char(items(1)),'sign(')
        % A signum jump is not a spike. Keep the two traces separate and
        % show the magnitude at the jump as an isolated midpoint value.
        sw=sym('w','real');
        nodes=findSymType(items(1),'sign');
        for h=1:numel(nodes)
            a=children(nodes(h));if iscell(a),a=a{1};end
            slope=diff(a,sw);
            if has(slope,sw) || zeroFT(slope),continue;end
            cut=-subs(a,sw,0)/slope;loc=double(cut);
            if ~isreal(loc) || ~isfinite(loc) || abs(loc)>W,continue;end
            [~,ix]=min(abs(x-loc));y(ix)=NaN;
            if j==3
                val=double(subs(items(1),sw,cut));
                if isfinite(val)
                    plot(ax,loc,abs(val),'o','Color',lineColor,'MarkerFaceColor',lineColor,'MarkerSize',5);
                end
            end
        end
    end
    xlim(ax,1.05*[-W W]);plot(ax,x,y,'Color',lineColor,'LineWidth',2);
    if j==3 && exist('roots','var') && nZeros<=22
        plot(ax,roots,zeros(size(roots)),'o','Color',lineColor,'MarkerFaceColor','white','MarkerSize',5);
    end
end
if ~isempty(v)
    desc={desc,['Illustration with ' strjoin(names(param),' = ') ' = 1']};
end
title(ax,desc,'Color',ink);hold(ax,'off');
end

function y=ftPlotValues(expr,x)
if isempty(symvar(expr))
    y=repmat(double(expr),size(x));
else
    fn=matlabFunction(expr);y=fn(x);
end
end

function ftPlotJump(ax,x,a,b,c)
if abs(a-b)>1e-12*max(abs([a b]))
    plot(ax,[x x],[a b],':o','Color',c,'MarkerSize',5,'MarkerFaceColor','white');
end
end

function ftPlotRange(ax,y)
y=[0 y(isfinite(y))];lo=min(y);hi=max(y);
pad=.09*(hi-lo);if pad==0,pad=1;end
ylim(ax,[lo-pad hi+pad]);
end



function pts=polarHolesFT(F,w)
% DC is handled separately. For short spectra with a polynomial divisor,
% numerical roots only nominate points. Verify zeros and limits exactly.
pts=sym(zeros(0,2));
if ~isequal(symvar(F),w) || length(char(F))>180,return;end
[N,D]=numden(F);
if ~has(D,w) || ~has(N,w),return;end
try
    if polynomialDegree(D,w)>8,return;end
    candidates=roots(sym2poly(D));
catch
    return % Non-polynomial divisor.
end
for c=reshape(candidates,1,[])
    if ~isfinite(c) || abs(imag(c))>1e-8*(1+abs(c)) || real(c)==0,continue;end
    try
        x=sym(real(c),'r');
        if isequal(x,sym(0)) || any(ismember(x,pts(:,1))) || ...
                ~zeroFT(subs(D,w,x)) || ~zeroFT(subs(N,w,x)),continue;end
        y=limit(F,w,x);
        if isfinite(double(y)),pts(end+1,:)=[x y];end %#ok<AGROW>
    catch
        % Leave the original formula intact if the limit cannot be proved.
    end
end
end

function M=productMagnitudeFT(F)
% Work through products only. Keep sums together, including interference.
% Real factors need absolute values even if their signs change with w.
if length(char(F))>180,M=abs(F);return;end
[N,D]=numden(F);
M=factorNorm(N)/factorNorm(D);
    function v=factorNorm(expr)
        parts=expr;
        if isSymType(expr,'times')
            parts=children(expr);if iscell(parts),parts=[parts{:}];end
        end
        v=sym(1);
        for i=1:numel(parts)
            q=parts(i);
            if isequal(imag(q),sym(0)) || length(char(q))>85
                v=v*abs(q);
            else
                v=v*sqrt(simplify(real(q)^2+imag(q)^2,'Steps',15));
            end
        end
    end
end

function [lines,detail]=phaseAtanFT(R,I,w,xy)
% Keep atan2 for evaluation. This equivalent form uses the imaginary axis
% as reference, so crossings of the imaginary axis need no special case.
detail={xy,'\theta(\omega)=\frac{\pi}{2}\,\mathrm{sgn}(I)-\arctan\left(\frac{R}{I}\right),\qquad I\ne0'};
pos=0;neg=0;
% Test entire half axes symbolically. A few sampled signs are insufficient
% for notches, delays and modulated spectra. A failed proof uses sign cases.
if length(char(I))<=110 && has(I,w)
    try
        [n,d]=numden(I);
        if isfinite(double(polynomialDegree(n,w))) && isfinite(double(polynomialDegree(d,w)))
            p=sym('phaseTestFrequency');
            prior=assumptions(p);restore=onCleanup(@()restorePhaseFT(p,prior));
            assume(p,'positive');
            pos=strictSignFT(subs(I,w,p));
            neg=strictSignFT(subs(I,w,-p));
        end
    catch
        pos=0;neg=0;
    end
end
if pos~=0 && neg~=0
    q=simplifyFraction(R/I);
    [n,d]=numden(q);
    % Scale both halves to an easy-to-read monic numerator where useful.
    try
        c=coeffs(n,w);
        if ~isempty(c) && isempty(symvar(c(end))) && ~zeroFT(c(end))
            m=abs(c(end));
            a=expand(n/m);b=expand(d/m);
            if length(tx(a))+length(tx(b))<=length(tx(n))+length(tx(d))
                n=a;d=b;
            end
        end
    catch
        % Non-polynomial coefficients keep the exact symbolic quotient.
    end
    ratio=tx(q);
    if ~isequal(d,sym(1)) && ~startsWith(tx(d),'-')
        ratio=['\frac{' tx(n) '}{' tx(d) '}'];
    end
    detail{end+1}=['\frac{R}{I}=' ratio];
    op='-';
    if startsWith(ratio,'-') && ~isSymType(q,'plus')
        op='+';ratio=ratio(2:end);
    end
    correction=[op '\arctan\left(' ratio '\right)'];
    half={'-\frac{\pi}{2}','\frac{\pi}{2}'};
    lines={['\theta(\omega)=' half{(pos+3)/2} correction ',\qquad \omega>0'],...
           ['\theta(\omega)=' half{(neg+3)/2} correction ',\qquad \omega<0']};
    signs={'<','>'};
    detail=[detail {['I(\omega)' signs{(pos+3)/2} '0\ (\omega>0),\qquad I(\omega)' signs{(neg+3)/2} '0\ (\omega<0)'],...
        '!Use +pi/2 above the real axis and -pi/2 below. This form also works at R = 0.'}];
else
    % Use both Cartesian signs if the imaginary part can change sign.
    % Never remove a common factor from a quadrant test.
    lines={xy,['R=' tx(R)],['I=' tx(I)],...
        '\theta(\omega)=\frac{\pi}{2}\,\mathrm{sgn}(I)-\arctan\left(\frac{R}{I}\right),\quad I\ne0',...
        'I=0,\ R>0\Rightarrow\theta(\omega)=0,\qquad I=0,\ R<0\Rightarrow\theta(\omega)=\pi'};
    detail={'!Use the signs of both coordinates. An ordinary arctangent alone can miss a half-turn.'};
end
end

function v=strictSignFT(x)
v=0;
if isAlways(x>0,'Unknown','false'),v=1;
elseif isAlways(x<0,'Unknown','false'),v=-1;end
end

function restorePhaseFT(p,prior)
assume(p,'clear');
if ~isempty(prior),assumeAlso(prior);end
end

function [r,status,extra,proposed]=polarFT(r,F,R,I,w,dc,raw)
% Each frequency is a point in the complex plane. Preserve principal angles.
zr=isequal(R,sym(0));zi=isequal(I,sym(0));
z=sym(0);p=sym(pi);nanval=sym(NaN);
longParts=length(tx(R))+length(tx(I))>118;
if longParts
    M=productMagnitudeFT(F);
elseif zi
    M=abs(R);
elseif zr
    M=abs(I);
else
    M=sqrt(R^2+I^2);
end
if ~longParts && length(char(F))<=110,M=simplify(M,'Steps',25);end
r.magnitude=M;
len={'#Magnitude','M=\sqrt{R^2+I^2}'};
if longParts
    len=[len {...
        '!Take the magnitude of the complete expression. For products and quotients use the magnitudes of each factor.',...
        '\left|\frac{AB}{C}\right|=\frac{|A||B|}{|C|}'}];
else
    len{end+1}=['M=\sqrt{\left(' tx(R) '\right)^2+\left(' tx(I) '\right)^2}'];
end
len{end+1}=['M=' tx(M)];
angleWork={'#Phase in radians','\theta(\omega)=\mathrm{atan2}(I,R),\qquad M>0'};
if zr && zi
    phase=nanval;ansPhase={'!Phase is undefined at every frequency.'};
    angleWork={'#Phase in radians','!The origin has no direction.'};
elseif zi
    if isAlways(R>=0,'Unknown','false')
        ansPhase={'\theta(\omega)=0\quad (R>0)'};
    elseif isAlways(R<=0,'Unknown','false')
        ansPhase={'\theta(\omega)=\pi\quad (R<0)'};
    else
        ansPhase={'\theta(\omega)=0\quad (R>0),\qquad\theta(\omega)=\pi\quad (R<0)'};
    end
    phase=piecewise(R>0,z,R<0,p,nanval);
    ansPhase=[{['R=' tx(R)]} ansPhase];
    angleWork=[angleWork {'!A positive real value points right. A negative real value points left.'}];
elseif zr
    phase=piecewise(I>0,p/2,I<0,-p/2,nanval);
    ansPhase={'\theta(\omega)=\pi/2\quad (I>0),\qquad\theta(\omega)=-\pi/2\quad (I<0)'};
    ansPhase=[{['I=' tx(I)]} ansPhase];
    angleWork=[angleWork {'!The sign of the imaginary part selects the upward or downward direction.'}];
elseif isAlways(R>0,'Unknown','false')
    ratio=simplify(I/R,'Steps',18);
    phase=atan(ratio);
    ansPhase={['\theta(\omega)=' tx(phase)]};
    angleWork{end+1}=['\theta(\omega)=\mathrm{atan2}\left(' tx(I) ',' tx(R) '\right)'];
    angleWork=[angleWork {'!The real part is positive, so the ordinary arctangent gives the correct quadrant.',...
        ['\frac{I}{R}=' tx(ratio)]}];
else
    phase=piecewise(M==0,nanval,atan2(I,R));
    y=tx(I);x=tx(R);
    if longParts && length(char(F))<=150
        % Multiplying by the positive |D|^2 keeps the quadrant. In
        % particular, never cancel a sign-changing sinc from atan2.
        [N,D]=numden(F);
        [X,Y]=cartFT(N*conj(D));
        if length(tx(X))+length(tx(Y))<length(x)+length(y)
            x=tx(X);y=tx(Y);
            angleWork{end+1}='!For F = N/D, use the direction of N times the conjugate of D. The remaining divisor is positive.';
        end
    end
    xy=['\theta(\omega)=\mathrm{atan2}\left(' y ',' x '\right)'];
    [ansPhase,detail]=phaseAtanFT(R,I,w,xy);
    angleWork=[angleWork detail];
end
r.phase=phase;
r.answer=[{['|F(\omega)|=' tx(M)]} ansPhase];
if ~(zr && zi)
    angleWork=[angleWork ansPhase {'F(\omega)=M e^{j\theta}','!At a zero of F the angle is undefined.'}];
    r.answer{end+1}='!Phase in radians, undefined wherever magnitude is zero.';
end
r.phase0=nanval;
if isequal(dc,z)
    origin='!At zero frequency the magnitude is zero and phase is undefined.';
elseif isAlways(abs(dc)>0,'Unknown','false')
    r.phase0=atan2(imag(dc),real(dc));
    origin=['M(0)=' tx(abs(dc)) ',\qquad\theta(0)=' tx(r.phase0)];
else
    r.phase0=piecewise(abs(dc)==0,nanval,atan2(imag(dc),real(dc)));
    origin=['M(0)=' tx(abs(dc)) ',\qquad\theta(0)=\arg F(0)\quad (M(0)>0)'];
end
r.answer{end+1}=origin;
r.working=[r.working len angleWork];
[status,extra,proposed]=compareFT({M,phase},{'magnitude','phase'},raw,w,[M F]);
if longParts && ~zr && ~zi && ~any(startsWith(ansPhase,'R='))
    proposed=[proposed {'#Cartesian coordinates',['R=' tx(R)],['I=' tx(I)]}];
end
end

function [step,marks]=axisFT(F,w,dc)
% Certify a sinc or squared-sinc identity before enumerating its zeros.
step=[];marks={};
if isequal(F,sym(0))
    marks={'#Axis intersections','!The magnitude is zero everywhere.'};return
end
if isequal(dc,sym(0)) || length(char(F))>130,return;end
s=findSymType(F,'sin');c=findSymType(F,'cos');
if numel(s)+numel(c)~=1,return;end
if isempty(s),term=c;else,term=s;end
child=children(term);if iscell(child),arg=child{1};else,arg=child(1);end
b=simplify(arg/w);
if has(b,w) || ~isAlways(abs(b)>0,'Unknown','false'),return;end
b=abs(b);
if isempty(s)
    if ~zeroFT(F-2*dc*(1-cos(b*w))/(b*w)^2),return;end
    b=b/2;power=2;
else
    u=sin(b*w)/(b*w);
    if zeroFT(F-dc*u),power=1;
    elseif zeroFT(F-dc*u^2),power=2;
    else,return
    end
end
step=simplify(sym(pi)/b);
marks={'#Axis intersections',['M(0)=|F(0)|=' tx(abs(dc))],...
    ['F(\omega)=\left(' tx(dc) '\right)\mathrm{sinc}^{' num2str(power) '}\left(' tx(b*w) '\right)'],...
    '!With nonzero scale the sine vanishes at nonzero integer multiples of pi. At the origin use continuity.',...
    ['\omega_n=n\left(' tx(step) '\right),\qquad n=\pm 1,\pm 2,\ldots'],...
    '!These are the magnitude zeros in rad/s. Phase is undefined at each zero.'};
end

function [parts,inputs]=linearInputsFT(body,t,w)
% Preserve the written order of the terms, even when two cancel.
rows=regexp(strtrim(body),'[;\r\n]+','split');
parts={};inputs={};
for j=1:numel(rows)
    raw=strtrim(rows{j});
    if isempty(raw),continue;end
    if contains(raw,'|')
        parts{end+1}=raw;inputs{end+1}=[]; %#ok<AGROW>
        continue
    end
    raw=regexprep(raw,'^\s*f\s*\(\s*t\s*\)\s*=\s*','');
    raw=strrep(strrep(raw,char(8722),'-'),char(215),'*');
    % Common handwritten products, e.g. 3exp(-2t)H(t).
    raw=regexprep(raw,'([\d)])\s*(?=(?:exp|abs|H|heaviside)\s*\(|t\>)','$1*');
    depth=cumsum((raw=='(')-(raw==')'));
    if isempty(depth) || depth(end)~=0 || any(depth<0) || any(depth>24) || numel(raw)>1600
        error('FT:Signal','Line %d. Check the parentheses or put each term on its own line.',j);
    end
    starts=1;
    for k=reshape(find(depth==0 & ismember(raw,'+-')),1,[])
        prev=find(~isspace(raw(1:k-1)),1,'last');
        if ~isempty(prev) && ~ismember(raw(prev),'+-*/^'),starts(end+1)=k;end %#ok<AGROW>
    end
    starts(end+1)=numel(raw)+1; %#ok<AGROW>
    k=1;
    while k<numel(starts)
        if numel(parts)>=16,error('FT:Rows','Use at most 16 terms in f(t).');end
        label=sprintf('Signal line %d, term %d',j,k);
        x=mathTimeFT(raw(starts(k):starts(k+1)-1),t,w,label);
        gates=findSymType(x,'heaviside');
        % Also recognise an unbracketed pair H(t+d)-H(t-d).
        if isscalar(gates) && ~isequal(gates,heaviside(t)) && ~isequal(gates,heaviside(-t)) && k+2<=numel(starts)
            x=x+mathTimeFT(raw(starts(k+1):starts(k+2)-1),t,w,label);
            k=k+1;
        end
        try
            group=signalGroupFT(x,t);
        catch
            error('FT:Signal',['%s. Use a decaying exponential such as exp(-2*t)*H(t), exp(2*t)*H(-t), ' ...
                'exp(-2*abs(t)), or a centred pulse such as 3*(H(t+2)-H(t-2)). Check signs and parentheses.'],label);
        end
        for n=1:numel(group)
            q=group{n};parts{end+1}=q(1:3);inputs{end+1}=q{4}; %#ok<AGROW>
        end
        k=k+1;
    end
end
end

function group=signalGroupFT(x,t)
% Try one transform pair first so a pulse stays together. Distribute a
% common scalar or step across a parenthesized sum only if needed.
if isequal(x,sym(0)),group={{sym(0),'both',sym(1),x}};return;end
try
    [c,shape,b]=matchSignalFT(x,t);
    group={{c,shape,b,x}};
catch err
    % Use only products and sums for distribution. Do not expand powers.
    if isSymType(x,'plus')
        xs=children(x);
    elseif isSymType(x,'times')
        fs=children(x);xs={};
        if ~iscell(fs),fs=num2cell(fs);end
        for j=1:numel(fs)
            if isSymType(fs{j},'plus') && has(fs{j},t)
                xs=children(fs{j});if ~iscell(xs),xs=num2cell(xs);end
                fs(j)=[];rest=prod([fs{:}]);
                for i=1:numel(xs),xs{i}=rest*xs{i};end
                break
            end
        end
    else
        rethrow(err);
    end
    if ~iscell(xs),xs=num2cell(xs);end
    if isempty(xs) || numel(xs)>16,rethrow(err);end
    group=cell(size(xs));
    for n=1:numel(xs)
        [c,shape,b]=matchSignalFT(xs{n},t);
        group{n}={c,shape,b,xs{n}};
    end
end
end

function [F,dc,work,preview,base]=linearFT(body,t,w)
% A row is a whole scaled signal. Rows may overlap and are added pointwise.
[parts,inputs]=linearInputsFT(body,t,w);
N=numel(parts);
if N<1 || N>16
    error('FT:Rows','Enter 1 to 16 terms, for example 3*exp(-2*t)*H(t)+exp(-4*abs(t)).');
end
total=['\sum_{n=1}^{' num2str(N) '}'];
preview={'#What MATLAB read',['f(t)=' total 'f_n(t)'],...
    '!Add all rows, including overlaps. Each row is zero outside its stated support. Time in seconds.'};
work={'#Linearity','F(\omega)=\int_{-\infty}^{\infty} f(t)e^{-j\omega t}\,dt',...
    ['\mathcal{F}\left\{' total ' c_n g_n(t)\right\}=' total ' c_n G_n(\omega)'],...
    '!Apply the transform pair to each shape. Keep its signed scale when adding the complex spectra.'};
terms=sym(zeros(1,N));areas=terms;
for n=1:N
    id=num2str(n);tag=['Term ' id];
    if iscell(parts{n})
        [c,shape,b]=parts{n}{:};
    else
        p=strsplit(parts{n},'|','CollapseDelimiters',false);
        if numel(p)~=3
            error('FT:Row','%s needs a formula or scale | shape | rate or half-width.',tag);
        end
        c=readFT(p{1},'number',[tag ' scale']);
        shape=lower(strtrim(p{2}));
        if ~ismember(shape,{'right','left','both','box'})
            error('FT:Shape','%s needs right, left, both or box as its middle entry.',tag);
        end
        b=readFT(p{3},'number',[tag ' rate or half-width']);
    end
    name='rate';param='b';unit='\mathrm{s}^{-1}';
    if strcmp(shape,'box'),name='half-width';param='d';unit='\mathrm{s}';end
    if ~isAlways(b>0,'Unknown','false')
        error('FT:Positive','%s %s must be strictly positive for all allowed parameter values.',tag,name);
    end
    switch shape
        case 'right'
            signal=c*exp(-b*t);support='t\geq 0';
            pair='e^{-bt}H(t)\longleftrightarrow\frac{1}{b+j\omega}';
            G=1/(b+1i*w);area=1/b;
        case 'left'
            signal=c*exp(b*t);support='t\leq 0';
            pair='e^{bt}H(-t)\longleftrightarrow\frac{1}{b-j\omega}';
            G=1/(b-1i*w);area=1/b;
        case 'both'
            signal=c*exp(-b*abs(t));support='-\infty<t<\infty';
            pair='e^{-b|t|}\longleftrightarrow\frac{1}{b+j\omega}+\frac{1}{b-j\omega}=\frac{2b}{b^2+\omega^2}';
            G=2*b/(b^2+w^2);area=2/b;
        case 'box'
            signal=c;support=['|t|\leq ' tx(b)];
            pair='\mathbf{1}_{|t|\leq d}\longleftrightarrow 2d\,\mathrm{sinc}(\omega d)';
            G=2*sin(w*b)/w;area=2*b;
    end
    if nargout>4
        base=struct('shape',shape,'c',c,'b',b,'signal',signal,'pair',pair,'support',support);
    end
    terms(n)=c*G;areas(n)=c*area;
    shown=inputs{n};
    if ~isempty(shown) && isequal(shown,sym(0))
        preview{end+1}=['f_{' id '}(t)=0']; %#ok<AGROW>
        work=[work {['#' tag '  /  Zero signal'],['F_{' id '}(\omega)=0']}]; %#ok<AGROW>
        continue
    end
    if isempty(shown),shown=signal;end
    preview{end+1}=['f_{' id '}(t)=' tx(shown) ',\quad ' support]; %#ok<AGROW>
    symF=['F_{' id '}'];
    kinds={'right','left','both','box'};titles={'Right-sided exponential','Left-sided exponential','Two-sided exponential','Centred pulse'};
    work=[work {['#' tag '  /  ' titles{strcmp(kinds,shape)}],pair,...
        ['c_{' id '}=' tx(c) ',\qquad ' param '=' tx(b) '\,' unit],...
        [symF '(\omega)=\left(' tx(c) '\right)\left(' tx(G) '\right)'],...
        [symF '(\omega)=' tx(terms(n)) ',\qquad ' symF '(0)=' tx(areas(n))]}]; %#ok<AGROW>
end
F=sum(terms);dc=sum(areas);
work=[work {'#Add the transformed signals',['F(\omega)=' total 'F_n(\omega)'],...
    ['F(\omega)=' tx(F)],['F(0)=' total 'F_n(0)=' tx(dc)],...
    '!At zero frequency add the signed areas. For a box use sinc(0) = 1.'}];
end


function r=propertyReportFT(k,v,t,w)
idx=3-(k==6);
if isempty(v{idx}),v{idx}='10';end
W=readFT(v{idx},'number','Plot limit');
if ~isempty(symvar(W)) || ~isAlways(W>0,'Unknown','false') || ~isfinite(double(W))
    error('FT:Width','Plot limit must be a positive number in rad/s.');
end
arg=w;label='G';guess=v{4};generic=false;
switch k
    case 5
        % Accept course notation in both boxes and in the proposed answer.
        for q=[1 2 4]
            v{q}=regexprep(v{q},'\<sgn(?=\s*\()','sign');
            v{q}=regexprep(v{q},'(\d)([ij])\>','$1*$2');
        end
        guess=v{4};
        r=applyRulesFT(v,t,w);generic=r.generic;target=r.F;
    case 6
        r=inverseFT(v,t,w,W);target=r.g;arg=t;label='g(t)';guess=v{3};
    case 7
        r=odeRulesFT(v,w);label='H';target=r.F;
end
r.W=W;r.status='Calculated';
if k~=6
    r.preview{end+1}=['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'];
end
r.preview{end+1}='!t in s, w in rad/s. A, C, D, K, b, d, phi, w0, w1, w2 real. a, B, L, T, alpha, beta, tau positive.';
r.graphs={};r.plot=[];r.dc=[];
if generic
    if ~isempty(guess),error('FT:Generic','For comparison, supply an explicit base spectrum in w.');end
    r.checks{end+1}='!General pair. Use an explicit base spectrum for plots or comparison.';
else
    if k==6 && timeRowsFT(guess)
        [rows,pv]=ordinaryPiecesFT(regexprep(guess,'^\s*g\s*\(\s*t\s*\)\s*=\s*',''),t,w);
        proposed=[{'#Your g(t) (optional)'} pv(2:end)];
        % Compare on every open interval of the two signals. A valid
        % inverse can choose different values at isolated endpoints.
        delta=struct('lo',sym(-Inf),'hi',sym(Inf),'f',gatedPiecesFT(rows,t)-target,...
            'lc',false,'rc',false,'other',false);
        [~,pieces]=classPartitionFT(delta,t);
        status='Correct';
        for u=pieces
            z=simplify(u.f,'Steps',20);
            if zeroFT(z),continue;end
            status='Inconclusive';
            if isAlways(z~=0,'Unknown','false'),status='Incorrect';break;end
            for h=1:3
                val=subs(z,t,classInsideFT(u.lo,u.hi,h));
                if isAlways(val~=0,'Unknown','false'),status='Incorrect';break;end
            end
            if strcmp(status,'Incorrect'),break;end
        end
        extra={['#Your g(t) / ' status],'!Compared interval by interval. Isolated endpoint choices do not affect the transform.'};
    else
        [status,extra,proposed]=compareFT({target},{label},{guess},arg);
    end
    if ~isempty(status),r.status=status;end
    r.preview=[r.preview proposed];r.checks=[extra r.checks];
    try
        z=subs(r.F,w,0);
        if ~isempty(regexp(char(z),'Inf|NaN|undefined','once')),z=limit(r.F,w,0);end
        if isempty(regexp(char(z),'Inf|NaN|limit|undefined','once')),r.dc=z;end
    catch
        % A removable singularity can also raise a substitution error.
        try
            z=limit(r.F,w,0);
            if isempty(regexp(char(z),'Inf|NaN|limit|undefined','once')),r.dc=z;end
        catch
        end
    end
    r.graphs={'Magnitude','Phase'};
    if k==6,r.graphs=[{'Signal (real)','Signal (imaginary)'} r.graphs];end
    if k==7 && r.poles
        r.graphs={};
        r.checks{end+1}='!Plots omitted for a singular frequency relation. Keep the undivided equation at real zeros.';
    end
    data=r;r.plot=@(ax,n,scale)plotRulesFT(ax,n,scale,k,data);
end
if k==5
    % Keep signum in the notation used on the lecture sheet.
    for key={'answer','preview','working','checks'}
        r.(key{1})=strrep(r.(key{1}),'\mathrm{sign}','\mathrm{sgn}');
    end
end
r.checks=[r.checks {'#Fourier convention',...
    'F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '\mathrm{sinc}(x)=\frac{\sin x}{x},\quad\mathrm{sinc}(0)=1',...
    '!Graphs use 1 for symbols. Phase is modulo 2 pi in radians, undefined at zeros. Use midpoint values at jumps.'}];
end

function r=applyRulesFT(v,t,w)
% Apply each operation to the result of its predecessor, in input order.
spec=regexprep(v{1},'^\s*(f\s*\(\s*t\s*\)|F\s*\(\s*w\s*\))\s*=\s*','');
spec=strrep(spec,char(8722),'-');
byPiece=timeRowsFT(spec);
fromTime=~byPiece && ~contains(spec,'|') && ~isempty(regexp(spec,'\<t\>','once'));
fromSign=fromTime && ~isempty(regexp(spec,'\<sign\s*\([^)]*\<t\>','once'));
if fromTime && ~fromSign,spec=identifyBaseFT(spec,t,w);end
named=contains(spec,'|');r.generic=strcmpi(spec,'F') || strcmpi(spec,'F(w)');
r.preview={'#What MATLAB read'};work={'#Starting pair'};f=[];
if byPiece
    [rows,r.preview]=ordinaryPiecesFT(spec,t,w);
    [F,derived]=ordinarySpectrumFT(rows,t,w);
    f=gatedPiecesFT(rows,t);
    work=[derived work {'!The pieces give the starting pair. Endpoint values use the Fourier midpoint convention.'}];
elseif fromSign
    % Use the same distribution pair and shift convention as Generalized transforms.
    try
        terms=generalTermsFT(spec,t);
    catch problem
        error('FT:Base','Box 1, original f(t). %s',problem.message);
    end
    if numel(terms)~=1 || ~strcmp(terms{1}.name,'sign')
        error('FT:Base','Box 1 expects one signum signal, for example 3*sgn(t-2).');
    end
    item=terms{1};f=item.x;
    pair=generalPairFT(item,t,w);F=pair.reg;
    r.preview=[r.preview {['f(t)=' genTexFT(f)],...
        '!Two-sided signum pair. Interpret the simple pole as a principal value (PV).'}];
    work=[work {['f(t)=' genTexFT(f)],...
        '\mathrm{sgn}(t)\longleftrightarrow 2\,\mathrm{PV}\left(\frac{1}{j\omega}\right)'}];
    if ~zeroFT(pair.d)
        work=[work {'!Shift the jump in time. The spectrum acquires a phase factor.',...
            ['d=' tx(pair.d) ',\quad e^{-j\omega d}=' tx(exp(-1i*w*pair.d))]}];
    end
elseif named
    if ~isempty(regexp(spec,'[;\r\n]','once')),error('FT:Base','Enter a single base pair. For a sum start with the whole spectrum in w.');end
    if nnz(spec=='|')==1
        parts=strsplit(spec,'|','CollapseDelimiters',false);
        if ~isempty(regexp(parts{1},'\<w\>','once')),error('FT:Pair','The left side of a pair must use t.');end
        f=subs(readFT(regexprep(parts{1},'\<t\>','w'),'w','Given f(t)'),w,t);
        F=readFT(parts{2},'w','Given F(w)');
        r.preview=[r.preview {'!Your supplied pair, assumed valid.',['f(t)=' tx(f)]}];
        work=[work {'!Using your given pair. Verify it separately if required.',['f(t)=' tx(f)]}];
    else
        [F,~,~,~,p]=linearFT(spec,t,w);
        f=p.signal;
        switch p.shape
            case 'right',f=f*heaviside(t);
            case 'left',f=f*heaviside(-t);
            case 'box',f=f*(heaviside(t+p.b)-heaviside(t-p.b));
        end
        line=['f(t)=' tx(p.signal) ',\quad ' p.support];
        if fromTime && ~strcmp(p.shape,'both')
            r.preview{end+1}=['f(t)=' tx(f)];
            r.preview{end+1}=p.support;
        else
            r.preview{end+1}=line;
        end
        if ~strcmp(p.shape,'both'),r.preview{end+1}='!Zero elsewhere.';end
        work=[work {p.pair,line}];
    end
elseif r.generic
    F=str2sym('F(w)');f=str2sym('f(t)');
    work{end+1}='f(t)\longleftrightarrow F(\omega)';
else
    F=readFT(spec,'w','Given F(w)');
    work{end+1}='!Use the supplied spectrum as a known transform.';
end
r.base=F;r.preview{end+1}=['F(\omega)=' tx(F)];
work{end+1}=r.preview{end};
try
    [ops,question,f]=readTargetFT(v{2},f,F,t,w);
catch err
    % Preserve the short two-copy proof and all legacy operations. If a
    % single chain is insufficient, prove linearity in the marked signals.
    if ~strcmp(err.identifier,'FT:Target'),rethrow(err);end
    [groups,terms,f]=targetTermsFT(v{2},f,F,t,w);
    if isempty(groups),rethrow(err);end
    r.preview{end+1}='!Linearity. Your target is the sum of these terms.';
    work=[work {'#Linearity','!Separate sums before applying a shift or derivative. Each term starts from the original pair.',...
        'g(t)=\sum_k g_k(t),\qquad G(\omega)=\sum_k G_k(\omega)'}];
    r.F=sym(0);r.rules={};r.sequence={};r.checks={'#Linearity',...
        '!Sum the complex spectra before taking magnitudes. Overlapping contributions can cancel.'};
    for k=1:numel(groups)
        idx=num2str(k);term=['g_{' idx '}(t)=' terms{k}];
        r.preview{end+1}=term;
        a=struct('preview',{{}});
        a=ruleStepsFT(a,groups{k},f,F,{},t,w,[]);
        work=[work {['#Term ' idx],term} a.working {['G_{' idx '}(\omega)=' tx(a.F)]}]; %#ok<AGROW>
        r.F=r.F+a.F;r.rules=[r.rules a.rules];r.sequence=[r.sequence a.sequence];
        r.checks=[r.checks a.checks(2:end)];
    end
    r.sequence{end+1}=r.F;r.rules{end+1}='Linearity';
    r.answer={['G(\omega)=' tx(r.F)]};
    r.working=[work {'#Add the spectra','G(\omega)=\sum_k G_k(\omega)'} r.answer];
    return
end
if ~isempty(question)
    r.preview{end+1}=question;
    work{end+1}=question;
    if fromSign && numel(ops)==2 && isequal(ops{1},'dual') && isa(ops{2},'sym')
        resolved=['g(t)=' genTexFT(ops{2}*subs(F,w,t))];
        r.preview{end+1}=resolved;
        work{end+1}=resolved;
    end
end
if isempty(ops) || numel(ops)>12
    error('FT:Rules','Enter 1 to 12 properties, one per line or separated by semicolons.');
end
if ~exist('p','var'),p=[];end
r=ruleStepsFT(r,ops,f,F,work,t,w,p);
end

function r=ruleStepsFT(r,ops,f,F,work,t,w,p)
checks={'#Property checks','!Order matters. Each rule acts on the entire preceding result.'};
titles=cell(1,numel(ops));r.sequence=cell(size(ops));
for n=1:numel(ops)
    tag=sprintf('Property %d',n);
    if isa(ops{n},'sym')
        % A parsed gain is already an exact scalar. Do not reparse MATLAB display text.
        op='gain';b=ops{n};arg=tx(b);
    else
        pieces=regexp(lower(strtrim(ops{n})),'^([a-z]+)\s*(.*)$','tokens','once');
        if isempty(pieces),error('FT:Rule','%s needs a name, for example delay 2.',tag);end
        op=pieces{1};val=pieces{2};
        if ismember(op,{'first','frequency'}),op='freq';end
        if ismember(op,{'second','time'}),op='delay';end
        if strcmp(op,'duality'),op='dual';end
        if ~ismember(op,{'dual','delay','copies','freq','cos','sin','scale','gain','diff','moment'})
            error('FT:Rule','%s. Use delay, copies, freq, cos, sin, diff, gain, scale or dual.',tag);
        end
        if ~strcmp(op,'dual')
            % Keep the case of A and T in scalar expressions.
            raw=strtrim(ops{n});raw=regexprep(raw,'^[a-zA-Z]+\s*','');
            if strcmp(op,'gain')
                b=mathTimeFT(raw,t,w,[tag ' gain']);
                if has(b,t),error('FT:Gain','%s needs a constant multiplier.',tag);end
            else
                b=readFT(raw,'number',[tag ' parameter']);
            end
            arg=tx(b);
        end
    end
    X=F;lines={};sub='';rule='';u='';note='';
    switch op
        case 'dual'
            if n~=1 || isempty(f) || ~isempty(val)
                error('FT:Dual','Use dual alone as the first step on a named pair, f(t) | F(w), or general F.');
            end
            name='Duality (symmetry)';rule='F(t)\longleftrightarrow 2\pi f(-\omega)';
            sub=['F(t)=' tx(subs(F,w,t))];
            flip=subs(f,t,-w);F=2*sym(pi)*flip;
            lines={['f(-\omega)=' tx(flip)]};
            note='!Reflect the original signal, including its support. Only an even signal keeps its shape.';
            checks{end+1}='!Duality uses the inverse factor and reflection. Two forward transforms give a reflected signal times 2 pi.'; %#ok<AGROW>
        case {'delay','copies'}
            u=['d=' arg '\ \mathrm{s}'];
            if strcmp(op,'delay')
                name='Second shift (time)';rule='x(t-d)\longleftrightarrow e^{-j\omega d}X(\omega)';
                F=exp(-1i*w*b)*X;
                sub=['t-d=' tx(t-b) ',\quad e^{-j\omega d}=' tx(exp(-1i*w*b))];
                checks{end+1}='|Y|=|X|,\quad\arg Y=\arg X-\omega d\quad(\mathrm{mod}\ 2\pi)'; %#ok<AGROW>
                note='!A positive d delays, a negative d advances. Translate every endpoint by d.';
                if n==1 && ~isempty(p)
                    switch p.shape
                        case 'box',region=[tx(b-p.b) '\leq t\leq ' tx(b+p.b)];
                        case 'left',region=['t\leq ' arg];
                        case 'right',region=['t\geq ' arg];
                        otherwise,region='-\infty<t<\infty';
                    end
                    lines={['x(t-d)=' tx(subs(p.signal,t,t-b)) ',\quad ' region]};
                    r.preview{end+1}=['\mathrm{After\ shift}\quad ' region];
                end
            else
                name='Second shift and linearity';rule='x(t-d)+x(t+d)\longleftrightarrow (e^{-j\omega d}+e^{j\omega d})X(\omega)';
                F=2*cos(w*b)*X;sub=['2\cos(\omega d)=' tx(2*cos(w*b))];
                note='!Add the two complex phase factors before taking the magnitude.';
            end
        case {'freq','cos','sin'}
            u=['b=' arg '\ \mathrm{rad/s}'];
            M=subs(X,w,w-b);
            sub=['\omega-b=' tx(w-b)];
            if strcmp(op,'freq')
                name='First shift (frequency)';rule='e^{jbt}x(t)\longleftrightarrow X(\omega-b)';
                F=M;note='!Replace every frequency argument. A positive b moves the spectrum to the right.';
            else
                P=subs(X,w,w+b);
                sub=[sub ',\quad \omega+b=' tx(w+b)]; %#ok<AGROW>
                if strcmp(op,'cos')
                    name='Cosine / first shift and linearity';
                    rule='\cos(bt)=\frac{e^{jbt}+e^{-jbt}}{2}';
                    form='Y(\omega)=\frac{X(\omega-b)+X(\omega+b)}{2}';F=(M+P)/2;
                else
                    name='Sine / first shift and linearity';
                    rule='\sin(bt)=\frac{e^{jbt}-e^{-jbt}}{2j}';
                    form='Y(\omega)=\frac{X(\omega-b)-X(\omega+b)}{2j}';F=(M-P)/(2i);
                end
                lines={form,['X(\omega-b)=' tx(M)],['X(\omega+b)=' tx(P)]};
            end
        case 'diff'
            if ~isempty(symvar(b)) || ~isequal(round(b),b) || double(b)<0 || double(b)>12
                error('FT:Order','%s needs a whole derivative order from 0 to 12.',tag);
            end
            name='Time differentiation';u=['n=' arg];rule='D^n x(t)\longleftrightarrow (j\omega)^n X(\omega)';
            sub=['(j\omega)^{' arg '}=' tx((1i*w)^b)];F=(1i*w)^b*X;
            note='!Each derivative contributes one factor of j times frequency. Include jumps in the distributional derivative.';
            checks{end+1}='|Y|=|\omega|^n|X|'; %#ok<AGROW>
            if n==1 && ~isempty(p) && double(b)==1
                switch p.shape
                    case {'right','left'}
                        jump=p.c;if strcmp(p.shape,'left'),jump=-jump;end
                        lines={['Dx=' tx(-p.b*(1-2*strcmp(p.shape,'left'))*f) '+\left(' tx(jump) '\right)\delta(t)'],...
                            ['t_0=0,\quad\Delta x=' tx(jump)]};
                        r.preview{end+1}=['t_0=0,\quad\Delta x=' tx(jump)];
                    case 'box'
                        lines={['Dx=\left(' tx(p.c) '\right)\left[\delta(' tx(t+p.b) ')-\delta(' tx(t-p.b) ')\right]']};
                        r.preview{end+1}=['(t_0,\Delta x)=(' tx(-p.b) ',' tx(p.c) '),\quad(' tx(p.b) ',' tx(-p.c) ')'];
                end
            end
        case 'moment'
            if ~isempty(symvar(b)) || ~isequal(round(b),b) || double(b)<1 || double(b)>6
                error('FT:Order','Use powers of t from 1 to 6 for frequency differentiation.');
            end
            name='Frequency differentiation';u=['n=' arg];
            rule='t^nx(t)\longleftrightarrow j^n\frac{d^nX}{d\omega^n}';
            note='!A power of time differentiates the spectrum. For ordinary transforms, absolute integrability of the weighted signal suffices.';
            y=diff(X,w,double(b));F=(1i^double(b))*y;
            sub=['X^{(' arg ')}(\omega)=' tx(y)];
        case 'gain'
            name='Linearity (gain)';u=['c=' arg];rule='c\,x(t)\longleftrightarrow c\,X(\omega)';F=b*X;
            if ~zeroFT(imag(b))
                note='!The multiplier is independent of time. Linearity keeps the same complex factor.';
                sub=['Y(\omega)=\left(' arg '\right)\left(' genTexFT(X) '\right)'];
            end
        case 'scale'
            if ~isAlways(b~=0,'Unknown','false'),error('FT:Scale','Time scale must be nonzero. Use gain for amplitude.');end
            name='Time scaling';u=['c=' arg];rule='x(ct)\longleftrightarrow\frac{1}{|c|}X\left(\frac{\omega}{c}\right)';
            sub=['\omega/c=' tx(w/b) ',\quad 1/|c|=' tx(1/abs(b))];F=subs(X,w,w/b)/abs(b);
    end
    if length(char(F))>1700,error('FT:Length','%s produced a very long expression. Apply fewer properties at once.',tag);end
    title=[num2str(n) '. ' name];titles{n}=name;
    r.preview{end+1}=['!' title];
    if ~isempty(u),r.preview{end+1}=u;end
    page={['#' title],rule,u,['X(\omega)=' tx(X)],note,sub};
    work=[work page(~cellfun('isempty',page)) lines {['Y(\omega)=' tx(F)]}]; %#ok<AGROW>
    r.sequence{n}=F;
end
r.F=F;r.rules=titles;r.working=work;r.checks=checks;
r.answer={['G(\omega)=' tx(F)]};
if isscalar(ops) && ~isempty(p) && strcmp(op,'dual')
    switch p.shape
        case 'box',region=['|\omega|<' tx(p.b)];
        case 'left',region='\omega>0';
        case 'right',region='\omega<0';
        otherwise,region='';
    end
    if ~isempty(region)
        r.answer={['G(\omega)=' tx(2*sym(pi)*subs(p.signal,t,-w)) ',\qquad ' region],...
            '!Zero outside. Use the midpoint at a jump.'};
    end
end
end

function r=odeRulesFT(v,w)
% The bilateral transform is assumed to exist. No unilateral IC terms.
eq=v{1};direct=contains(eq,'=');
if direct
    if ~isempty(v{2})
        error('FT:ODE','Leave the second box blank when entering a full equation.');
    end
    if nnz(eq=='=')~=1 || numel(eq)>420
        error('FT:ODE','Enter one equation of up to 420 characters, such as 2y'' + 7y = 3u.');
    end
    eq=strrep(strrep(eq,char(8722),'-'),char(215),'*');
    eq=strrep(strrep(strrep(eq,char(8217),''''),char(8242),''''),char(8243),'''''');
    eq=regexprep(eq,'\s*''\s*','''');
    eq=regexprep(eq,'([yu])\s*\(\s*t\s*\)(''+)','$1$2(t)');
    p=find(eq=='=');
    v{1}=odeSideFT(eq(1:p-1),'y','Left side (y)');
    v{2}=odeSideFT(eq(p+1:end),'u','Right side (u)');
elseif isempty(v{2}) || contains(eq,{'y','u'})
    error('FT:ODE','Enter both sides in the first box, for example 2y'' + 7y = 3u. For lists, give y and u coefficients separately.');
end
[ay,L,A,ly]=operatorFT(v{1},'y',w);
[bu,R,B,ru]=operatorFT(v{2},'u',w);
if zeroFT(A),error('FT:ODE','Output coefficients cannot all be zero.');end
H=B/A;
r.F=H;r.A=A;r.B=B;r.poles=false;
eqn=[ly '=' ru];
r.preview={'#What MATLAB read',eqn};
if ~direct,r.preview{end+1}=['a_y=' tx(ay) ',\quad b_u=' tx(bu)];end
r.preview{end+1}='!Both signals have Fourier transforms on the whole time axis. No initial values. The input u(t) is a general signal.';
r.answer={'!Time differentiation and linearity','Y(\omega)=H(\omega)U(\omega)',...
    ['H(\omega)=\frac{' tx(B) '}{' tx(A) '}'],['\mathrm{For}\quad ' tx(A) '\ne 0']};
r.working={'#Time differentiation',eqn,...
    'D^n y(t)\longleftrightarrow (j\omega)^nY(\omega)',...
    'D^n u(t)\longleftrightarrow (j\omega)^nU(\omega)',...
    '!Keep all terms on their own side. Each derivative contributes a factor of j times frequency.',...
    '#Linearity and substitution',['A(\omega)=' L],['A(\omega)=' tx(A)],...
    ['B(\omega)=' R],['B(\omega)=' tx(B)],...
    ['\left(' tx(A) '\right)Y=\left(' tx(B) '\right)U'],...
    '#Isolate the output','AY=BU,\quad Y=HU,\quad A\ne 0',...
    ['H(\omega)=\frac{B}{A}=\frac{' tx(B) '}{' tx(A) '}']};
r.checks={'#Residual',['A(\omega)H(\omega)-B(\omega)=' tx(simplify(A*H-B))],...
    '!A ratio alone does not establish stability or causality. No unilateral Laplace initial terms enter this relation.'};
if ~isempty(symvar(ay))
    r.checks{end+1}='!For symbolic coefficients check A separately for real zeros before dividing.';
else
    z=roots(double(ay));z=z(abs(real(z))<1e-7*(1+abs(z)));
    if ~isempty(z)
        r.poles=true;
        r.checks=[r.checks {'!Possible excluded frequencies in rad/s, from the original output operator.',...
            ['\omega\approx ' tx(vpa(sym(imag(z).'),6))]}];
    end
end
end

function [c,L,P,eq]=operatorFT(raw,id,w)
if isa(raw,'sym')
    c=raw;N=numel(c);
else
    if isempty(raw) || ~isempty(regexp(raw,'(^,|,\s*,|,$)','once'))
        error('FT:ODE','Enter all %s coefficients in descending order. Use 0 for missing terms.',id);
    end
    items=regexp(regexprep(raw,'^\[(.*)\]$','$1'),'[,\s]+','split');N=numel(items);
    if N>7,error('FT:ODE','Use at most 7 coefficients for %s (through order 6).',id);end
    c=sym(zeros(1,N));
    for m=1:N,c(m)=readFT(items{m},'number',sprintf('%s coefficient %d',id,m));end
end
terms={};weights={};P=sym(0);
for m=1:N
    k=N-m;b=c(m);
    if zeroFT(b),continue;end
    P=P+b*(1i*w)^k;
    sign='+';if isempty(terms),sign='';end
    if isAlways(b<0,'Unknown','false'),sign='-';b=-b;end
    coeff=tx(b);
    if contains(coeff,'+') || contains(coeff,'-'),coeff=['\left(' coeff '\right)'];end %#ok<AGROW>
    a=coeff;if isequal(b,sym(1)),a='';end
    y=[id '(t)'];p=coeff;
    if k>0
        power=['^{' num2str(k) '}'];
        y=[id '^{(' num2str(k) ')}(t)'];
        if k==1,y=[id '^{\prime}(t)'];power='';end
        p=[a '(j\omega)' power];
    end
    terms{end+1}=[sign a y];weights{end+1}=[sign p]; %#ok<AGROW>
end
eq=strjoin(terms,'');L=strjoin(weights,'');
if isempty(eq),eq='0';L='0';end
end

function c=odeSideFT(x,id,label)
% Read sums of constant multiples of one signal and its derivatives.
% The output is the same descending coefficient vector used by operatorFT.
if isempty(strtrim(x)),error('FT:ODE','%s is empty.',label);end
if ~isempty(regexp(regexprep(x,'[yu]''*\s*\(\s*t\s*\)',''),'\<t\>','once'))
    error('FT:ODE','%s needs constant coefficients. Use t only in y(t), u(t) or their derivatives.',label);
end
if contains(x,setdiff('yu',id))
    error('FT:ODE','%s needs only %s and its derivatives. Put y on the left and u on the right.',label,id);
end
c=odeSumFT(strtrim(x),id,label);
while numel(c)>1 && zeroFT(c(end)),c=c(1:end-1);end
c=fliplr(c);
end

function c=odeSumFT(x,id,label)
% Separate only outer binary signs, retaining unary signs and powers.
depth=cumsum((x=='(')-(x==')'));
if isempty(depth) || depth(end)~=0 || any(depth<0) || any(depth>16)
    error('FT:ODE','%s. Check the parentheses (maximum depth 16).',label);
end
starts=1;
for i=reshape(find(depth==0 & ismember(x,'+-')),1,[])
    j=find(~isspace(x(1:i-1)),1,'last');
    if ~isempty(j) && ~ismember(x(j),'+-*/^'),starts(end+1)=i;end %#ok<AGROW>
end
starts(end+1)=numel(x)+1;
c=sym(zeros(1,7));
for k=1:numel(starts)-1
    term=strtrim(x(starts(k):starts(k+1)-1));
    where=find(term==id,1);
    if isempty(where)
        if zeroFT(readFT(term,'number',label)),continue;end
        error('FT:ODE','%s. Every nonzero term must include %s or its derivative.',label,id);
    end
    dep=cumsum((term=='(')-(term==')'));
    if dep(where)>0
        % A scalar times a grouped sum, for example 2*(y''+y).
        first=find(dep(1:where)==1 & term(1:where)=='(',1,'last');
        last=where-1+find(dep(where:end)==0,1);
        part=odeSumFT(strtrim(term(first+1:last-1)),id,label);
    else
        first=where;
        atom=regexp(term(where:end),['^' id '''*(?:\s*\(\s*t\s*\))?'],'match','once');
        last=where+numel(atom)-1;
        order=nnz(atom=='''');
        if order>6,error('FT:ODE','%s exceeds the maximum derivative order of 6.',label);end
        part=sym(zeros(1,7));part(order+1)=sym(1);
    end
    before=strtrim(term(1:first-1));after=strtrim(term(last+1:end));
    if ~isempty(regexp(before,'[/^][-+\s]*$','once')) || ...
            (~isempty(after) && ~ismember(after(1),'*/')) || contains([before after],id)
        error('FT:ODE','%s. Use linear terms such as 2%s''(t) with real constant coefficients.',label,id);
    end
    if ~isempty(before) && ~ismember(before(end),'+-*'),before=[before '*'];end %#ok<AGROW>
    factor=readFT([before '1' after],'number',[label ' coefficient']);
    c=c+factor*part;
end
end

function plotRulesFT(ax,n,scale,k,data)
if k==6 && n<=2
    if isfield(data,'terms'),drawInverseSumFT(ax,n,scale,data.terms);return;end
    vars=symvar([data.active data.d data.rate]);vars=vars(~ismember(vars,sym('t','real')));
    vals=[data.active data.d data.rate];
    if ~isempty(vars),vals=subs(vals,vars,ones(size(vars)));end
    d=double(vals(2));b=double(vals(3));
    switch data.shape
        case 'box',lo=d-b;hi=d+b;
        case 'left',lo=d-7/b;hi=d;
        case 'right',lo=d;hi=d+7/b;
        otherwise,lo=d-7/b;hi=d+7/b;
    end
    x=linspace(lo,hi,4001);z=ftPlotValues(vals(1),x);c=[.005 .39 .36];
    if n==1,y=real(z);label='Re g(t)';else,y=imag(z);label='Im g(t)';end
    pad=.1*(hi-lo);cla(ax);hold(ax,'on');grid(ax,'on');
    ink=[.08 .15 .24];
    set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,'FontUnits','pixels','FontSize',13*scale,'Box','on');
    plot(ax,x,y,'Color',c,'LineWidth',2);
    if ismember(data.shape,{'box','right'})
        plot(ax,[lo-pad lo],[0 0],'Color',c,'LineWidth',2);ftPlotJump(ax,lo,0,y(1),c);
    end
    if ismember(data.shape,{'box','left'})
        plot(ax,[hi hi+pad],[0 0],'Color',c,'LineWidth',2);ftPlotJump(ax,hi,y(end),0,c);
    end
    xlim(ax,[lo-pad hi+pad]);ftPlotRange(ax,y);xlabel(ax,'t (s)');ylabel(ax,[label ' (signal units)']);
    titleText='Recovered signal';
    if ~isempty(vars),titleText='Recovered signal (parameters = 1)';end
    title(ax,titleText,'Color',ink);hold(ax,'off');return
end
data.k=k;data.zeroStep=[];
section=n+2-2*(k==6);
drawFT(ax,section,scale,data)
name='G';unit=' (unit \cdot s)';
if k==7,name='H';unit=' (output / input)';end
if section==3,ylabel(ax,['|' name '(\omega)|' unit]);else,ylabel(ax,['arg ' name '(\omega) (rad)']);end
end

function drawInverseSumFT(ax,n,scale,parts)
% Sample each open interval separately, avoiding artificial lines at jumps.
m=numel(parts);expr=sym(zeros(5,m));
for k=1:m
    x=parts{k};expr(:,k)=[x.active;x.d;x.rate;x.lo;x.hi];
end
params=symvar(expr);params=params(~ismember(params,sym('t','real')));
if ~isempty(params),expr=subs(expr,params,ones(size(params)));end
e=double(expr(2:end,:));d=e(1,:);a=e(2,:);lo=e(3,:);hi=e(4,:);
left=lo;right=hi;
left(~isfinite(lo))=d(~isfinite(lo))-8./a(~isfinite(lo));
right(~isfinite(hi))=d(~isfinite(hi))+8./a(~isfinite(hi));
pad=.08*(max(right)-min(left));
edges=unique([min(left)-pad lo(isfinite(lo)) hi(isfinite(hi)) max(right)+pad]);
cla(ax);hold(ax,'on');grid(ax,'on');c=[.005 .39 .36];ink=[.08 .15 .24];
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,'FontUnits','pixels','FontSize',13*scale,'Box','on');
values=0;last=0;
for k=1:numel(edges)-1
    x=linspace(edges(k),edges(k+1),801);mid=mean(x([1 end]));
    z=ftPlotValues(sum(expr(1,lo<mid & hi>mid)),x);
    if n==1,y=real(z);label='Re g(t)';else,y=imag(z);label='Im g(t)';end
    if k>1,ftPlotJump(ax,x(1),last,y(1),c);end
    plot(ax,x,y,'Color',c,'LineWidth',2);values=[values min(y) max(y)];last=y(end); %#ok<AGROW>
end
xlim(ax,edges([1 end]));ftPlotRange(ax,values);xlabel(ax,'t (s)');ylabel(ax,[label ' (signal units)']);
caption='Recovered sum';if ~isempty(params),caption='Recovered sum (parameters = 1)';end
title(ax,caption,'Color',ink);hold(ax,'off');
end

function r=inverseFT(v,t,w,W)
% Undo a product of one linear phase with one translated table pair.
% A requested theorem is a constraint. Never infer the sign from a plot.
G=readFT(v{1},'w','Given G(w)');
pick=lower(strtrim(v{4}));
if isempty(pick),pick='auto';end
if ~ismember(pick,{'auto','first','second','both'})
    error('FT:Rule','Choose auto, first (frequency), second (time) or both.');
end
r=inversePartsFT(G,pick,t,w,W);
end

function r=inversePartsFT(G,pick,t,w,W)
% Preserve the shortest exact table pair, including both-sided exponentials.
% Only split into sums or partial fractions if that match fails.
try
    r=inversePairFT(G,pick,t,w,W);return
catch err
    if strcmp(err.identifier,'FT:Rule'),rethrow(err);end
    original=err;
end
terms=addendsFT(G);parts={};partial={};
if numel(terms)>8,error('FT:Inverse','Use up to eight inverse terms.');end
for n=1:numel(terms)
    u=terms(n);
    if numel(terms)>1
        try
            parts{end+1}=inversePairFT(u,pick,t,w,W);continue %#ok<AGROW>
        catch err
            if strcmp(err.identifier,'FT:Rule'),rethrow(err);end
        end
    end
    % Use q = j*w as a free variable for exact rational partial fractions.
    % Keep a shared delay outside the decomposition.
    q=sym('ftPartialVariable');phase=sym(1);
    ex=findSymType(u,'exp');
    for j=1:numel(ex)
        if has(ex(j),w),phase=phase*ex(j);end
    end
    core=simplifyFraction(subs(u/phase,w,-1i*q));
    try
        [N,D]=numden(core);dn=double(polynomialDegree(N,q));dd=double(polynomialDegree(D,q));
        if ~isfinite(dn) || ~isfinite(dd) || dn>=dd || dd>8,rethrow(original);end
        frac=partfrac(core,q);
        if ~zeroFT(frac-core),rethrow(original);end
    catch
        rethrow(original);
    end
    a=addendsFT(frac);
    if numel(a)<2,rethrow(original);end
    if numel(a)+numel(parts)>8,error('FT:Inverse','Use up to eight inverse terms after partial fractions.');end
    partial=[partial {'#Partial fractions','!Use q = j times frequency. Split the rational part while preserving a common time shift.',...
        ['Q(q)=' tx(subs(core,q,sym('q')))],['Q(q)=' tx(subs(frac,q,sym('q')))]}]; %#ok<AGROW>
    if ~isequal(phase,sym(1)),partial{end+1}=['G_{' num2str(n) '}(\omega)=' tx(phase) 'Q(j\omega)'];end %#ok<AGROW>
    for m=1:numel(a)
        parts{end+1}=inversePairFT(phase*subs(a(m),q,1i*w),pick,t,w,W); %#ok<AGROW>
    end
end
g=sym(0);rebuilt=sym(0);
work=[{'#Inverse by linearity',['G(\omega)=' tx(G)],...
    '!Match each summand separately and add its time signal only on its own support.'} partial];
for k=1:numel(parts)
    z=parts{k};g=g+z.g;rebuilt=rebuilt+z.F;
    work=[work {['#Term ' num2str(k)]} z.working(2:end) {['g_{' num2str(k) '}(t)=' tx(z.g)]}]; %#ok<AGROW>
end
if ~zeroFT(rebuilt-G),rethrow(original);end
r.F=G;r.g=g;r.terms=parts;r.shape='sum';r.rule='Linearity';r.status='Calculated';
r.preview={'#What MATLAB read',['G(\omega)=' tx(G)],['!Rule selection = ' pick ' for each term.'],...
    ['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}']};
r.answer={'!Inverse by linearity',['g(t)=' tx(g)],'!H shows the support of each term. Use midpoint values at jumps.'};
r.working=[work {'#Combine the signals','g(t)=\sum_k g_k(t)',r.answer{2}}];
r.checks={'#Rebuild the spectrum','\sum_k G_k(\omega)-G(\omega)=0',...
    '!Each pair was matched exactly. Recombining all terms reproduces your spectrum.'};
end

function a=addendsFT(x)
a=x;
if isSymType(x,'plus')
    a=children(x);if iscell(a),a=[a{:}];end
end
end

function r=inversePairFT(G,pick,t,w,W)
bad='Use sums of shifted sinc or exponential pairs, or rational spectra with supported partial fractions. Use positive decay rates.';
if ~has(G,w)
    error('FT:Inverse','A constant G(w) has no identifiable shifted pair. %s',bad);
end
% Removing exp before numden keeps advances and delays on equal footing.
d=sym(0);Q=G;
e=findSymType(G,'exp');
for n=1:numel(e)
    if has(e(n),w),Q=subs(Q,e(n),sym(1));end
end
if ~isequal(Q,G)
    phase=simplify(G/Q);
    d=simplify(1i*diff(phase,w)/phase);
    if has(d,w) || ~zeroFT(imag(d))
        error('FT:Inverse','The phase factor in G(w) must be exp(-j*w*d) with real, constant d.');
    end
    Q=Q*subs(phase,w,0);
end

% The denominator locates the translated centre, even when a multiple
% of pi has cancelled from the sine. Check the entire pair after matching.
[N,D]=numden(Q);
L=subs(diff(D,w),w,0);K=diff(D,w,2)/2;
% A repeated pole gives a time polynomial multiplying the exponential.
mult=1;
if ~zeroFT(K) && ~has(N,w)
    degree=double(polynomialDegree(D,w));
    if isfinite(degree) && degree>=2 && degree<=8
        leading=diff(D,w,degree)/factorial(degree);
        root=-subs(diff(D,w,degree-1),w,0)/(factorial(degree)*leading);
        if zeroFT(D-leading*(w-root)^degree) && ~zeroFT(imag(root))
            mult=degree;L=sym(1);N=N/leading;D=w-root;K=sym(0);
        end
    end
end
if has(K,w),error('FT:Inverse','%s',bad);end
if zeroFT(K)
    if zeroFT(L),error('FT:Inverse','%s',bad);end
    pole=simplify(-subs(D,w,0)/L);
    b=simplify(real(pole));p=simplify(imag(pole));
    if zeroFT(p)
        trig=[reshape(findSymType(N,'sin'),1,[]) reshape(findSymType(N,'cos'),1,[])];
        arg=[];
        for n=1:numel(trig)
            if has(trig(n),w)
                node=children(trig(n));
                if iscell(node),arg=node{1};else,arg=node(1);end
                break
            end
        end
        if isempty(arg),error('FT:Inverse','A real pole needs a matching sinc numerator. %s',bad);end
        a=simplify(abs(diff(arg,w)));
        if has(a,w) || ~isAlways(a>0,'Unknown','false')
            error('FT:Inverse','Use sinc(a*(w-b)) with constant real b and positive half-width a.');
        end
        % At a removable zero the slope of N is 2*a*C*L.
        C=simplify(subs(diff(N,w),w,b)/(2*a*L));shape='box';
        F=2*C*sin(a*w)/w;
        lo=d-a;hi=d+a;gate=heaviside(t-lo)-heaviside(t-hi);
        h=C;
        pair='C\,\mathbf{1}_{|t|\leq a}\longleftrightarrow 2Ca\,\mathrm{sinc}(a\omega)';
        match='!Centre the denominator. Match the sine argument to read the half-width. The limit at the centre is 2Ca.';
        unit='\mathrm{s}';
    else
        if has(N,w),error('FT:Inverse','%s',bad);end
        unit='\mathrm{s}^{-1}';
        match='!Divide by the coefficient of the frequency term to get a denominator of the form a plus or minus j times frequency.';
        if isAlways(p>0,'Unknown','false')
            a=p;C=simplify((1i)^mult*N/L);shape='right';
            F=C/(a+1i*w);lo=d;hi=sym(Inf);gate=heaviside(t-d);
            h=C*exp(-a*t);
            pair='Ce^{-at}H(t)\longleftrightarrow\frac{C}{a+j\omega}';
        elseif isAlways(p<0,'Unknown','false')
            a=-p;C=simplify((-1i)^mult*N/L);shape='left';
            F=C/(a-1i*w);lo=sym(-Inf);hi=d;gate=heaviside(d-t);
            h=C*exp(a*t);
            pair='Ce^{at}H(-t)\longleftrightarrow\frac{C}{a-j\omega}';
        else
            error('FT:Inverse','The sign of the decay rate in G(w) must be known. Use a positive constant or a, T or alpha.');
        end
        if mult>1
            sigma=sym(1);if strcmp(shape,'left'),sigma=-sigma;end
            h=h*(sigma*t)^(mult-1)/factorial(mult-1);
            F=C/(a+sigma*1i*w)^mult;
            pair=['\frac{C(\epsilon t)^{m-1}}{(m-1)!}e^{-a\epsilon t}H(\epsilon t)' ...
                '\longleftrightarrow\frac{C}{(a+\epsilon j\omega)^m},\quad m=' num2str(mult) ',\quad \epsilon=' tx(sigma)];
            match='!A repeated pole gives a power of elapsed time. Differentiate the exponential pair with respect to its decay rate and divide by the factorial.';
        end
    end
else
    if has(N,w),error('FT:Inverse','%s',bad);end
    b=simplify(-L/(2*K));a2=simplify(subs(D,w,b)/K);
    if ~zeroFT(imag(b)) || ~zeroFT(imag(a2)) || ~isAlways(a2>0,'Unknown','false')
        error('FT:Inverse','Complete the square in G(w). A two-sided exponential needs a real centre and a strictly positive squared rate.');
    end
    a=simplify(sqrt(a2));C=simplify(N/(2*a*K));shape='both';
    F=2*C*a/(a^2+w^2);lo=sym(-Inf);hi=sym(Inf);gate=sym(1);
    h=C*exp(-a*abs(t));unit='\mathrm{s}^{-1}';
    pair='Ce^{-a|t|}\longleftrightarrow\frac{2Ca}{a^2+\omega^2}';
    match='!Complete the square in the denominator to read the centre and the positive rate. Match the numerator to 2Ca.';
end
if ~zeroFT(G-exp(-1i*w*d)*subs(F,w,w-b))
    error('FT:Inverse','G(w) did not match a supported pair exactly. %s',bad);
end
first=~zeroFT(b);second=~zeroFT(d);
if first && second
    rule='both';title='First shift (frequency), then second shift (time)';
elseif first
    rule='first';title='First shift (frequency)';
elseif second
    rule='second';title='Second shift (time)';
else
    rule='none';title='Table pair with no shift';
end
if ~strcmp(pick,'auto') && ~strcmp(pick,rule)
    error('FT:Rule','Requested %s. The nonzero shifts in G(w) give this match instead. %s. Check the formula or select auto.',pick,title);
end

base=[tx(lo-d) '<t<' tx(hi-d)];
q=exp(1i*b*t)*h;
active=subs(q,t,t-d);
r.F=G;r.g=active*gate;r.active=active;r.lo=lo;r.hi=hi;
r.d=d;r.b=b;r.rate=a;r.shape=shape;r.rule=rule;r.status='Calculated';
supp=[tx(lo) '<t<' tx(hi)];
r.preview={'#What MATLAB read',['G(\omega)=' tx(G)],...
    ['!Rule selection = ' pick '.'],...
    ['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'],...
    ['b=' tx(b) '\ \mathrm{rad/s},\qquad d=' tx(d) '\ \mathrm{s}']};
r.answer={['!' title],['g(t)=' tx(active)],supp};
if ~strcmp(shape,'both')
    r.answer{end+1}='!Zero outside. At jumps use the midpoint of the two limits.';
end
work={'#Recognise the property',['!' title],...
    'G(\omega)=e^{-j\omega d}F(\omega-b)',...
    ['G(\omega)=' tx(G)]};
if second
    work=[work {'!A linear phase identifies a time shift. Remove it first and restore the delay or advance last.',...
        ['d=' tx(d) '\ \mathrm{s}'],...
        'Q(\omega)=e^{j\omega d}G(\omega)',...
        ['Q(\omega)=' tx(Q)]}];
else
    work{end+1}='Q(\omega)=G(\omega)';
end
work=[work {'#Identify the table pair',match,...
    ['b=' tx(b) ',\qquad \omega-b=' tx(w-b)],...
    'Q(\omega)=F(\omega-b)',...
    ['F(\omega)=Q(\omega+b)=' tx(F)],pair,...
    ['C=' tx(C) ',\qquad a=' tx(a) '\,' unit],...
    ['f(t)=' tx(h)],base}];
if first
    work=[work {'#First shift  /  frequency',...
        '!Subtracting b in frequency multiplies the signal by a complex exponential.',...
        'q(t)=\mathcal{F}^{-1}\{F(\omega-b)\}=e^{jbt}f(t)',...
        ['q(t)=' tx(q)],base}];
end
if second
    work=[work {'#Second shift  /  time',...
        '!Replace every t, including any modulation and both support boundaries. A negative d advances the signal.',...
        '\mathcal{F}^{-1}\{e^{-j\omega d}Q(\omega)\}=q(t-d)',...
        ['t-d=' tx(t-d)]}];
end
r.working=[work {'#Restore the support',['g(t)=' tx(active)],supp}];
r.checks={'#Rebuild the spectrum',...
    '!Substitute the detected table pair and shifts back into the forward transform.',...
    'G(\omega)-e^{-j\omega d}F(\omega-b)=0',...
    '!The symbolic residual vanishes. Endpoint values at isolated jumps do not affect the integral.'};
if strcmp(shape,'box')
    r.checks{end+1}=['G(b)=' tx(2*a*C*exp(-1i*b*d))];
end
end


function x=mathTimeFT(raw,t,w,label)
% Use only the existing scalar grammar, including H, abs and complex exponentials.
if ~isempty(regexp(raw,'\<w\>','once'))
    error('FT:Time','%s must use time t. To recover a signal from a spectrum, choose Inverse by shifts.',label);
end
x=subs(readFT(regexprep(raw,'\<t\>','w'),'w',label),w,t);
end

function row=identifyBaseFT(raw,t,w)
% Establish a supported transform pair by proving equality to its time side.
% Return the existing linearity row so there is just one table of transforms.
x=mathTimeFT(raw,t,w,'Box 1, original f(t)');
[c,shape,b]=matchSignalFT(x,t);
row=[char(c) ' | ' shape ' | ' char(b)];
end

function [c,shape,b]=matchSignalFT(x,t)
gates=findSymType(x,'heaviside');
bad=['Box 1 accepts a spectrum in w, F alone, or a decaying exponential or centred pulse in t. ' ...
    'Try 2*exp(-3*t)*H(t). For another known pair enter f(t) | F(w) using both formulas.'];
if numel(gates)==2
    arg=children(gates(1));if iscell(arg),arg=arg{1};end
    b=abs(subs(arg,t,0));c=subs(x,t,0);
    if ~isAlways(b>0,'Unknown','false') || ~zeroFT(x-c*(heaviside(t+b)-heaviside(t-b)))
        error('FT:Base','%s For a pulse, centre it first and use f(t-d) in box 2.',bad);
    end
    shape='box';
else
    if isempty(gates)
        h=subs(x,abs(t),t);shape='both';gate=sym(1);
    elseif isscalar(gates) && isequal(gates,heaviside(t))
        gate=heaviside(t);h=subs(x,gate,1);shape='right';
    elseif isscalar(gates) && isequal(gates,heaviside(-t))
        gate=heaviside(-t);h=subs(x,gate,1);shape='left';
    else
        error('FT:Base','%s',bad);
    end
    c=simplify(subs(h,t,0));
    if zeroFT(c),error('FT:Base','%s',bad);end
    b=simplify(-subs(diff(h,t),t,0)/c);
    if strcmp(shape,'left'),b=-b;end
    if ~isAlways(b>0,'Unknown','false'),error('FT:Base','%s Check the decay sign and support.',bad);end
    arg=-b*t;
    if strcmp(shape,'both'),arg=-b*abs(t);elseif strcmp(shape,'left'),arg=b*t;end
    if ~zeroFT(x-c*exp(arg)*gate),error('FT:Base','%s',bad);end
end
if ~zeroFT(imag(c)),error('FT:Base','Box 1 needs a real amplitude or the original spectrum in w.');end
end

function [X,known]=recoverBaseFT(F,t,w)
% Recover the original signal only when needed, using the checked inverse matcher.
X=[];known=false;
try
    source=regexprep(char(F),'(?<=[0-9])i(?![a-zA-Z])','*i');
    pair=inverseFT({source,'','','auto'},t,w,sym(10));
    X=pair.g;known=true;
catch
    % Unmatched spectra remain available for forward operations on f(t).
end
end

function [ops,line,f]=readTargetFT(raw,f,F,t,w)
% Mathematical templates describe the target; legacy rule lists remain valid.
line='';raw=strtrim(raw);
raw=strrep(strrep(strrep(raw,char(8217),''''),char(8242),''''),char(8243),'''''');
raw=strrep(raw,char(8722),'-');
raw=regexprep(raw,'^\s*g\s*\(\s*t\s*\)\s*=\s*','');
if isempty(raw),error('FT:Target','Box 2 needs the signal to transform. Try f(t-2) or f(t)*cos(3*t).');end
% Recognise the former command syntax before parsing formulas.
if isempty(regexp(raw,'\<t\>','once')) && ...
        ~isempty(regexpi(raw,'^(dual(ity)?|delay|copies|freq(uency)?|cos|sin|scale|gain|diff|time|first|second)(?![a-z])','once'))
    ops=regexp(raw,'[;\r\n]+','split');
    ops=ops(~cellfun(@(x)isempty(strtrim(x)),ops));
    return
end
if length(raw)>420 || contains(raw,';'),error('FT:Target','Box 2 needs one expression in t. Use * for products.');end
raw=regexprep(raw,'\s*''\s*','''');
raw=regexprep(raw,'([fF]''*)\s+\(','$1(');
% Match an occurrence of f, its derivatives, or the capital F of duality.
pat='(?<![a-zA-Z0-9_])([fF])(''*)\(((?:[^()]|\([^()]*\))*)\)';
[st,en,tok]=regexp(raw,pat,'start','end','tokens');
ops={};
bad=['Box 2 needs the changed signal. Try f(t-2), f''(t), exp(4*j*t)*f(t) or f(t)*cos(6*t). ' ...
    'Choose a question from the preset menu for more examples.'];
if numel(st)==2
    mid=strtrim(raw(en(1)+1:st(2)-1));
    if ~isempty(strtrim(raw(1:st(1)-1))) || ~isempty(strtrim(raw(en(2)+1:end))) || ...
            ~strcmp(mid,'+') || ~strcmp(tok{1}{1},'f') || ~strcmp(tok{2}{1},'f') || ~isempty(tok{1}{2}) || ~isempty(tok{2}{2})
        error('FT:Target','For two copies use f(t-d)+f(t+d). For other sums use Linearity.'); 
    end
    x=mathTimeFT(tok{1}{3},t,w,'First copy');y=mathTimeFT(tok{2}{3},t,w,'Second copy');
    d=simplify(t-x);
    if has(d,t) || ~zeroFT(imag(d)) || ~zeroFT(y-t-d)
        error('FT:Target','The two copies must have opposite time shifts, as in f(t-3)+f(t+3).');
    end
    ops={['copies ' char(d)]};
    line=['g(t)=f(' tx(x) ')+f(' tx(y) ')'];return
elseif isscalar(st)
    name=tok{1}{1};n=numel(tok{1}{2});
    z=mathTimeFT(tok{1}{3},t,w,'Box 2, argument of f or F');
    a=simplify(diff(z,t));h=simplify(z-a*t);
    if has(a,t) || has(h,t) || ~zeroFT(imag(z)) || ~isAlways(a~=0,'Unknown','false')
        error('FT:Target','Use a real linear argument with nonzero time coefficient, such as f(t-2) or f(3*t).');
    end
    if strcmp(name,'F')
        if isempty(f)
            [f,matched]=recoverBaseFT(F,t,w);
            if ~matched,error('FT:Dual','For duality give a recognised time signal or a known pair in box 1, for example exp(-3*t)*H(t) | 1/(3+j*w).');end
        end
        ops={'dual'};
    end
    if n>0,ops{end+1}=['diff ' num2str(n)];end
    if ~zeroFT(a-1),ops{end+1}=['scale ' char(a)];end
    if ~zeroFT(h),ops{end+1}=['delay ' char(simplify(-h/a))];end
    if n>0,name=[name '^{(' num2str(n) ')}'];end
    prefix=[name '\left(' tx(z) '\right)'];
    % A fresh marker lets us check linear dependence on f without eval.
    names={'A','C','b','d','w0','D','K','phi','w1','w2'};
    id=find(cellfun(@(s)isempty(regexp(raw,['\<' s '\>'],'once')),names),1);
    if isempty(id),error('FT:Target','Use fewer simultaneous parameters in box 2.');end
    key=names{id};marker=sym(key,'real');
    body=[raw(1:st-1) '(' key ')' raw(en+1:end)];
    parsed=mathTimeFT(body,t,w,'Box 2, g(t)');
    mult=subs(parsed,marker,1);
    if ~zeroFT(parsed-marker*mult),error('FT:Target','Use f(t) as a factor, for example f(t)*cos(6*t).');end
    if zeroFT(mult-1),line=['g(t)=' prefix];
    else,line=['g(t)=' prefix '\,\left(' tx(mult) '\right)'];end
elseif isempty(st)
    % Accept a complete literal signal when its factorisation is exact.
    if isempty(f),[f,~]=recoverBaseFT(F,t,w);end
    if isempty(f) || isequal(f,str2sym('f(t)')) || zeroFT(f)
        error('FT:Target','%s',bad);
    end
    actual=mathTimeFT(raw,t,w,'Box 2, g(t)');
    mult=simplify(actual/f,'Steps',8);
    if ~zeroFT(actual-mult*f) || ~isempty(findSymType(mult,'heaviside'))
        error('FT:Target','%s',bad);
    end
    line=['g(t)=' tx(actual)];
else
    error('FT:Target','%s',bad);
end
ops=[ops factorRulesFT(mult,t)];
if isempty(ops),ops={'gain 1'};end
end

function ops=factorRulesFT(x,t)
% Verify x = c exp(j b t) times sinusoidal factors before choosing any rule.
ops={};expected=sym(1);rest=x;
bad='Box 2 supports a constant real or complex gain, exp(j*b*t), cos(b*t) and sin(b*t) multiplying f(t). Use f(t-d) for a delay.';
for kind={'cos','sin'}
    trig=findSymType(rest,kind{1});
    for k=1:numel(trig)
        node=trig(k);
        if ~has(node,t),continue;end
        arg=children(node);if iscell(arg),arg=arg{1};end
        b=simplify(diff(arg,t));
        if has(b,t) || ~zeroFT(imag(b)) || ~zeroFT(arg-b*t),error('FT:Target','%s',bad);end
        % The symbolic engine combines identical factors into a power.
        % Read its multiplicity before removing the trigonometric factor.
        key=sym('ftTrigMarker');
        degree=double(polynomialDegree(subs(rest,node,key),key));
        if ~isfinite(degree) || degree<1 || degree>8,error('FT:Target','%s',bad);end
        for z=1:degree
            ops{end+1}=[kind{1} ' ' char(b)]; %#ok<AGROW>
        end
        rest=subs(rest,node,1);expected=expected*node^degree;
    end
end
% Detect multiplication by t^n, independently of any modulation.
if isSymType(rest,'times')
    factors=children(rest);if iscell(factors),factors=[factors{:}];end
else
    factors=rest;
end
for n=1:6
    if any(arrayfun(@(item)isequal(item,t^n),factors))
        ops{end+1}=['moment ' num2str(n)];expected=expected*t^n;rest=rest/t^n;break %#ok<AGROW>
    end
end
c=subs(rest,t,0);
if ~zeroFT(c-1),ops{end+1}=c;end
if ~zeroFT(c)
    b=simplify(subs(diff(rest,t),t,0)/(1i*c));
    if ~zeroFT(imag(b)),error('FT:Target','%s',bad);end
    if ~zeroFT(b),ops{end+1}=['freq ' char(b)];end
    expected=expected*exp(1i*b*t);
end
if ~zeroFT(x-c*expected),error('FT:Target','%s',bad);end
end

function [groups,terms,f]=targetTermsFT(raw,f,F,t,w)
% Replace each signal occurrence with a distinct real placeholder. Restore
% it only after checking that the entire expression is linear in them.
groups={};terms={};
raw=regexprep(raw,'^\s*g\s*\(\s*t\s*\)\s*=\s*','');
raw=strrep(strrep(strrep(raw,char(8217),''''),char(8242),''''),char(8243),'''''');
raw=regexprep(strrep(raw,char(8722),'-'),'\s*''\s*','''');
raw=regexprep(raw,'([fF]''*)\s+\(','$1(');
if length(raw)>420 || contains(raw,';'),return;end
[st,en]=regexp(raw,'(?<![a-zA-Z0-9_])[fF]''*\((?:[^()]|\([^()]*\))*\)');
names={'A','C','b','d','w0','D','K','phi','w1','w2'};
names=names(cellfun(@(x)isempty(regexp(raw,['\<' x '\>'],'once')),names));
if isempty(st) || numel(st)>numel(names),return;end
body=raw;z=sym(zeros(1,numel(st)));
for k=numel(st):-1:1
    z(k)=sym(names{k},'real');
    body=[body(1:st(k)-1) '(' names{k} ')' body(en(k)+1:end)];
end
allTerms=mathTimeFT(body,t,w,'Box 2, sum');
coeff=sym(zeros(size(z)));unit=eye(numel(st));
for k=1:numel(st)
    coeff(k)=subs(allTerms,z,unit(k,:));
end
if ~zeroFT(allTerms-sum(z.*coeff))
    error('FT:Target','Use a linear combination of shifted or modified signals. For products of two signals use Convolution and product.');
end
for k=1:numel(st)
    [prefix,line,f]=readTargetFT(raw(st(k):en(k)),f,F,t,w);
    if isequal(prefix,{'gain 1'}),prefix={};end
    % Keep cos(bt), exp(jbt) and other factors intact during expansion.
    termsHere=expand(coeff(k),'ArithmeticOnly',true);
    if isSymType(termsHere,'plus')
        termsHere=children(termsHere);if iscell(termsHere),termsHere=[termsHere{:}];end
    end
    for m=1:numel(termsHere)
        a=termsHere(m);
        if zeroFT(a),continue;end
        chain=[prefix factorRulesFT(a,t)];
        if isempty(chain),chain={'gain 1'};end
        groups{end+1}=chain; %#ok<AGROW>
        if numel(groups)>8 || sum(cellfun(@numel,groups))>12
            error('FT:Rules','Use up to eight expanded terms and twelve rules. Split larger sums into parts.');
        end
        terms{end+1}=['\left(' tx(a) '\right)\,' line(6:end)]; %#ok<AGROW>
    end
end
end

function r=generalReportFT(v,t,w)
% Keep impulses as (location, complex area) pairs throughout. A sampled
% spectrum cannot establish equality or even detect a missing delta.
if isempty(v{2}),v{2}='10';end
W=readFT(v{2},'number','Plot limit');
if ~isempty(symvar(W)) || ~isAlways(W>0,'Unknown','false') || ~isfinite(double(W))
    error('FT:Width','Plot limit must be a positive finite number in rad/s.');
end
if timeRowsFT(v{1})
    [rows,preview]=ordinaryPiecesFT(v{1},t,w);
    enduring=rows(arrayfun(@(u)(isequal(u.lo,sym(-Inf)) || isequal(u.hi,sym(Inf))) && ~zeroFT(u.f),rows));
    if ~isempty(enduring) && all(arrayfun(@(u)~has(u.f,t),rows))
        % Only constant pieces: combine step pairs, retaining their PVs
        % and any spectral line. No implicit multiplication of impulses.
        signal=gatedPiecesFT(rows,t);
        v{1}=char(expand(signal));
        r=generalReportFT(v,t,w);
        r.preview=[preview {'#Equivalent step signal'} r.preview(2:end)];return
    end
    [F,work,dc]=ordinarySpectrumFT(rows,t,w);
    [R,I]=cartFT(F);
    empty=sym(zeros(0,2));signal=gatedPiecesFT(rows,t);
    g=struct('f',signal,'time',empty,'reg',F,'lines',empty,...
        'jumps',[rows(1:end-1).hi],'poles',sym([]),'W',double(W),'t',t,'w',w);
    r.signal=signal;r.rules={'Linearity by intervals'};r.F=F;r.reg=F;r.lines=empty;r.time=empty;
    r.W=W;r.re=R;r.im=I;r.dc=dc;
    r.answer={['F(\omega)=' genTexFT(F)],['F(0)=' tx(dc)]};
    r.working=[{'#Ordinary pieces','!Each interval has a convergent integral. Add its spectrum without impulse terms.'} work];
    [status,verdict,guess]=compareFT({F},{'F'},v(3),w);
    if isempty(status),status='Calculated';end
    r.status=status;r.preview=[preview {['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}']} guess];
    r.checks=[verdict parityChecks(8,R,I,w,dc) {'!Finite absolute area. No generalized impulse terms are needed.'}];
    r.graphs={'Signal','Real spectrum','Imaginary spectrum'};
    r.plot=@(ax,page,scale)drawGeneralFT(ax,page,scale,g);return
end
items=generalTermsFT(v{1},t);
n=numel(items);empty=sym(zeros(0,2));
g=struct('f',sym(0),'time',empty,'reg',sym(0),'lines',empty,...
    'jumps',sym([]),'poles',sym([]),'W',double(W),'t',t,'w',w);
work={};rules=cell(1,n);tail=sym([0 0]);pureSteps=true;
if n>1
    work={'#Linearity','\mathcal{F}\{\sum_k f_k(t)\}=\sum_k F_k(\omega)',...
        '!Transform each term. At a shared frequency add the complex weights.'};
end
for k=1:n
    u=items{k};
    [part,rule,L]=generalPairFT(u,t,w);
    rules{k}=rule;
    if strcmp(u.name,'dirac')
        g.time=[g.time;part.time];
    else
        g.f=g.f+u.x;
    end
    if ismember(u.name,{'heaviside','sign'})
        g.jumps(end+1)=part.d;
        tail=tail+part.tails;
    elseif strcmp(u.name,'constant')
        tail=tail+u.c;
    else
        pureSteps=false;
    end
    if strcmp(u.name,'pole'),g.poles(end+1)=part.d;end
    g.reg=g.reg+part.reg;
    g.lines=[g.lines;part.lines];
    sub=['_{' num2str(k) '}'];
    out=part.reg+impulseSumFT(part.lines,w);
    work=[work {['#' rule],['f' sub '(t)=' genTexFT(u.x)]} L ...
        {['F' sub '(\omega)=' genTexFT(out)]}]; %#ok<AGROW>
end
g.time=mergeLinesFT(g.time);g.lines=mergeLinesFT(g.lines);
if isequal(g.f,sym(0)),g.jumps=sym([]);g.poles=sym([]);end
signal=g.f+impulseSumFT(g.time,t);
F=g.reg+impulseSumFT(g.lines,w);
[R,I]=cartFT(g.reg);
R=R+impulseSumFT([g.lines(:,1) real(g.lines(:,2))],w);
I=I+impulseSumFT([g.lines(:,1) imag(g.lines(:,2))],w);
r.answer={['F(\omega)=' genTexFT(F)]};
r.preview={'#What MATLAB read',['f(t)=' genTexFT(signal)],...
    ['-\infty<t<\infty,\qquad |\omega|\leq ' tx(W) '\ \mathrm{rad/s}\ \mathrm{(plot)}'],...
    '!Time in s. Two-sided transform. Impulse coefficients are areas.'};
for k=1:size(g.time,1)
    r.preview{end+1}=['t_{' num2str(k) '}=' tx(g.time(k,1)) '\ \mathrm{s},\quad \mathrm{area}=' tx(g.time(k,2))];
end
if ~isempty(g.jumps)
    r.preview{end+1}='!Step and sign jumps use the midpoint. Point values do not change the transform.';
end
if ~isempty(g.poles)
    r.preview{end+1}='!Simple time poles use principal values. Double poles use the finite part defined by differentiation.';
end
if ~isempty(g.jumps) && any(ismember(rules,{'Signum limit','Step from signum'}))
    r.preview{end+1}='!A frequency term 1/(j w) denotes its principal value at zero.';
end
if ~isempty(setdiff(symvar([signal F]),[t w]))
    r.preview{end+1}='!a, B, L, T, alpha, beta, tau positive. A, C, D, K, b, d, phi, w0, w1, w2 real. Graphs set w0 to 2 and other parameters to 1.';
end
r.status='Calculated';verdict={};
if ~isempty(v{3})
    [r.status,verdict,guess]=generalCompareFT(v{3},g,w);
    r.preview=[r.preview {'#Your F(w) (optional)',['F_{\mathrm{user}}=' genTexFT(guess)]}];
end
if n>1
    work=[work {'#Combine like terms',['F(\omega)=\sum_{k=1}^{' num2str(n) '}F_k(\omega)'],...
          ['F(\omega)=' genTexFT(F)]}];
end
r.working=[work {'#Cartesian parts','F=R+jI,\quad R=\mathrm{Re}\,F,\quad I=\mathrm{Im}\,F',...
    '!Split the continuous expression and each impulse weight. The imaginary coefficient excludes j.',...
    ['R=' genTexFT(R)],['I=' genTexFT(I)]}];
checks={'#Spectrum and symmetry',['\mathrm{Re}\,F=' genTexFT(R)],['\mathrm{Im}\,F=' genTexFT(I)]};
isReal=zeroFT(imag(g.f)) && all(arrayfun(@(k)zeroFT(imag(g.time(k,2))),1:size(g.time,1)));
if isReal
    checks{end+1}='!Real input. The real part is even and the imaginary part is odd.';
    if isequal(F,sym(0))
        checks{end+1}='!Zero spectrum. Both parities hold.';
    elseif isequal(I,sym(0))
        checks{end+1}='!Even input. Real spectrum only.';
    elseif isequal(R,sym(0))
        checks{end+1}='!Odd input. Imaginary spectrum only.';
    else
        checks{end+1}='!Both parts are present in general. Check for cancellations at special parameter values.';
    end
else
    checks{end+1}='!The input may be complex. The parity shortcut for a real input does not apply.';
end
if ~isempty(g.lines)
    checks{end+1}='#Spectral impulses';
    for k=1:size(g.lines,1)
        checks{end+1}=['\omega_{' num2str(k) '}=' tx(g.lines(k,1)) '\ \mathrm{rad/s},\quad \mathrm{area}=' tx(g.lines(k,2))]; %#ok<AGROW>
    end
    checks{end+1}='!Arrows give weights. The inverse contribution of a line is its weight times the phasor divided by 2 pi.';
end
if isequal(signal,sym(0))
    why='!The terms cancel. The zero signal is absolutely integrable.';
elseif pureSteps && all(arrayfun(@(k)zeroFT(tail(k)),1:2))
    why='!The constant tails cancel on both sides. This finite step signal is absolutely integrable. Use limits at removable holes.';
elseif ~isempty(g.time)
    why='!A time impulse is a distribution. Its integral against the Fourier kernel samples the kernel at the impulse time.';
elseif ~isempty(g.poles)
    why='!A noncancelled pole needs a generalized interpretation. The ordinary absolute integral diverges there.';
elseif ~isempty(g.lines) || pureSteps
    why='!A nonzero lasting tone or constant tail has infinite absolute area. Use a generalized transform.';
else
    why='!Non-decaying terms need generalized pairs unless they cancel. Check absolute area after combining them.';
end
r.checks=[verdict checks {'#Dirichlet and convention',why,...
    '!Sufficient test for ordinary inversion. Finite absolute area, finitely many extrema and finite jumps on each bounded interval.',...
    'F(\omega)=\int_{-\infty}^{\infty} f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '!For generalized pairs interpret these formulas by limits or distribution rules. Do not square or sample a delta.'}];
r.W=W;r.F=F;r.re=R;r.im=I;r.reg=g.reg;r.lines=g.lines;r.time=g.time;
r.signal=signal;r.rules=rules;r.graphs={'Signal','Real spectrum','Imaginary spectrum'};
r.plot=@(ax,page,scale)drawGeneralFT(ax,page,scale,g);
end

function s=genTexFT(x)
s=tx(x);
s=strrep(s,'\mathrm{dirac}','\delta');
s=strrep(s,'\mathrm{sign}','\mathrm{sgn}');
end

function y=impulseSumFT(lines,x)
y=sym(0);
for k=1:size(lines,1)
    if ~isequal(lines(k,2),sym(0)),y=y+lines(k,2)*dirac(x-lines(k,1));end
end
end

function out=mergeLinesFT(lines)
% Equal positions are merged algebraically, never by rounding.
out=sym(zeros(0,2));
for k=1:size(lines,1)
    pos=simplify(lines(k,1));
    j=find(arrayfun(@(h)isequal(out(h,1),pos),1:size(out,1)),1);
    if isempty(j)
        out(end+1,:)=[pos lines(k,2)]; %#ok<AGROW>
    else
        out(j,2)=out(j,2)+lines(k,2);
    end
end
for k=size(out,1):-1:1
    out(k,2)=simplify(out(k,2),'Steps',12);
    if isequal(out(k,2),sym(0)),out(k,:)=[];end
end
if isempty(out),out=sym(zeros(0,2));end
end

function items=generalTermsFT(raw,t)
% Split written sums outside parentheses. Retain the sign of each term.
raw=strrep(strrep(strtrim(raw),char(8722),'-'),char(215),'*');
raw=regexprep(raw,'^\s*f\s*\(\s*t\s*\)\s*=\s*','');
raw=regexprep(raw,'([\d)])[ \t]*(?=(?:exp|sin|cos|sgn|sign|delta|dirac|H|heaviside)\s*\(|t\>)','$1*');
rows=regexp(raw,'[;\r\n]+','split');
items={};
for i=1:numel(rows)
    row=strtrim(rows{i});if isempty(row),continue;end
    depth=cumsum((row=='(')-(row==')'));
    if depth(end)~=0 || any(depth<0) || any(depth>24) || numel(row)>1600
        error('FT:Signal','Signal line %d. Check parentheses or put each term on its own line.',i);
    end
    cut=1;
    for j=reshape(find(depth==0 & ismember(row,'+-')),1,[])
        k=find(~isspace(row(1:j-1)),1,'last');
        if ~isempty(k) && ~ismember(row(k),'+-*/^'),cut(end+1)=j;end %#ok<AGROW>
    end
    cut(end+1)=length(row)+1; %#ok<AGROW>
    for j=1:numel(cut)-1
        label=sprintf('Signal line %d, term %d',i,j);
        [x,atoms]=readFT(row(cut(j):cut(j+1)-1),'generalTime',label);
        for k=1:numel(atoms)
            a=atoms(k);
            [c,x]=extractAtomFT(x,a.z,label);
            if has(c,t)
                error('FT:Product','%s. Use constant coefficients. For a decaying signal use Linearity or Transform by intervals.',label);
            end
            [s,b]=affineGeneralFT(a.arg,t,label);
            if strcmp(a.name,'exp')
                if ~zeroFT(real(s))
                    error('FT:Growth','%s. Use exp(j*b*t) for a tone. For decaying tails use Transform by intervals.',label);
                end
            elseif ismember(a.name,{'dirac','sign','heaviside'}) && ...
                    ~(isAlways(s>0,'Unknown','false') || isAlways(s<0,'Unknown','false'))
                error('FT:Slope','%s. Use a known nonzero real slope in the impulse, sign or step.',label);
            end
            value=generalValueFT(a.name,a.arg);
            items{end+1}=struct('name',a.name,'c',c,'s',s,'b',b,'x',c*value); %#ok<AGROW>
        end
        if has(x,t)
            % A constant divided by a linear factor or its square.
            [num,den]=numden(x);pow=1;
            if has(diff(den,t),t),pow=2;end
            leading=diff(den,t,pow)/factorial(pow);
            bad='%s. Use a constant, tone, delta, H, sgn or a reciprocal pole of order 1 or 2. For ordinary pieces use Transform by intervals.';
            if has(num,t) || has(leading,t) || ~isAlways(leading~=0,'Unknown','false')
                error('FT:Shape',bad,label);
            end
            d=-subs(diff(den,t,pow-1),t,0)/(factorial(pow)*leading);
            if ~zeroFT(imag(d)) || ~zeroFT(den-leading*(t-d)^pow)
                error('FT:Shape',bad,label);
            end
            items{end+1}=struct('name','pole','c',simplify(num/leading),'s',pow,'b',d,'x',x); %#ok<AGROW>
        elseif isempty(atoms) || ~isequal(x,sym(0))
            items{end+1}=struct('name','constant','c',x,'s',0,'b',0,'x',x); %#ok<AGROW>
        end
        if numel(items)>16,error('FT:Size','Signal f(t) accepts up to 16 terms.');end
    end
end
if isempty(items),error('FT:Signal','Enter a signal f(t) or choose a preset.');end
end

function x=generalValueFT(name,arg)
switch name
    case 'dirac',x=dirac(arg);
    case 'sign',x=sign(arg);
    case 'heaviside',x=heaviside(arg);
    case 'exp',x=exp(arg);
    case 'sin',x=sin(arg);
    case 'cos',x=cos(arg);
    otherwise,error('FT:Function','Unsupported signal function.');
end
end

function [c,rest]=extractAtomFT(x,z,label)
rest=subs(x,z,0);c=diff(x,z);
vars=symvar(c);
for j=1:numel(vars)
    if startsWith(char(vars(j)),'ftAtom')
        error('FT:Product','%s. Add terms with constant coefficients. Products or powers of distributions are unsupported.',label);
    end
end
if ~zeroFT(x-rest-c*z)
    error('FT:Product','%s. Use sums of scaled functions only.',label);
end
end

function [s,b]=affineGeneralFT(expr,x,label)
s=diff(expr,x);b=subs(expr,x,0);
if has(s,x) || ~zeroFT(expr-s*x-b)
    error('FT:Affine','%s. Use a linear argument such as 3*%s-2.',label,char(x));
end
end

function [status,checks,guess]=generalCompareFT(raw,g,w)
raw=regexprep(raw,'^\s*F\s*\(\s*w\s*\)\s*=\s*','');
[reg,atoms]=readFT(raw,'generalW','Your F(w)');
lines=sym(zeros(0,2));
for k=1:numel(atoms)
    a=atoms(k);[s,b]=affineGeneralFT(a.arg,w,'Your F(w)');
    if ~isAlways(s~=0,'Unknown','false')
        error('FT:Guess','Your F(w). A delta must have a nonzero frequency slope.');
    end
    [h,reg]=extractAtomFT(reg,a.z,'Your F(w)');
    d=-b/s;
    if has(h,w)
        if ~isempty(findSymType(h,'sign')) || ~isempty(findSymType(h,'heaviside'))
            error('FT:Guess','Your F(w). Give the actual constant area multiplying each impulse.');
        end
        [~,den]=numden(h);
        if ~isAlways(subs(den,w,d)~=0,'Unknown','false')
            error('FT:Guess','Your F(w). The multiplier must be finite at the impulse. Enter its area separately.');
        end
        h=subs(h,w,d);
    end
    lines(end+1,:)=[d h/abs(s)]; %#ok<AGROW>
end
lines=mergeLinesFT(lines);guess=reg+impulseSumFT(lines,w);
residual=mergeLinesFT([g.lines;lines(:,1) -lines(:,2)]);
% Verify both open half-axes separately. This treats |w| and w*sign(w)
% identically, without mistaking a single point for a missing impulse.
diffReg=reg-g.reg;
ok=zeroFT(diffReg);
if ~ok
    y=sym('ftPositive','positive');
    ok=zeroFT(subs(diffReg,w,y)) && zeroFT(subs(diffReg,w,-y));
end
status='Inconclusive';
msg='!Unable to prove agreement. Compare each impulse area and each ordinary term separately.';
if isempty(residual) && ok
    status='Correct';msg='!All impulse locations and weights agree. The remaining expressions agree away from removable holes and poles.';
else
    % Only a certified discrepancy is a negative verdict. Do not compare
    % values of a delta, at a discontinuity or on a singularity.
    for k=1:size(residual,1)
        if isempty(symvar(residual(:,1))) && isAlways(residual(k,2)~=0,'Unknown','false')
            status='Incorrect';msg='!An impulse is missing, misplaced or has the wrong complex weight.';break
        end
    end
    if ~ok && ~strcmp(status,'Incorrect')
        for q=[sym(1)/2 -sym(2)/3 sym(5)/3 -sym(7)/4]
            try
                z=subs(diffReg,w,q);
                if isempty(symvar(z)) && isfinite(double(z)) && isAlways(z~=0,'Unknown','false') && ...
                        zeroFT(limit(diffReg,w,q,'left')-z) && zeroFT(limit(diffReg,w,q,'right')-z)
                    status='Incorrect';msg='!The non-impulse parts differ at an ordinary frequency.';break
                end
            catch
                % No conclusion from a singular or undecidable probe.
            end
        end
    end
end
checks={['#Your spectrum  /  ' status],msg};
end

function [p,rule,L]=generalPairFT(u,t,w)
% A row is [frequency in rad/s, complex area], not a sampled height.
P=sym(pi);J=sym(1i);c=u.c;s=u.s;b=u.b;
p.reg=sym(0);p.lines=sym(zeros(0,2));
switch u.name
    case 'constant'
        rule='Duality';
        p.lines=[0 2*P*c];
        L={'!Exchange the impulse and its flat spectrum. Reflection leaves the centred impulse unchanged.',...
           '\delta(t)\longleftrightarrow 1,\qquad F(t)\longleftrightarrow 2\pi f(-\omega)',...
           ['c=' tx(c) ',\qquad c\longleftrightarrow 2\pi c\,\delta(\omega)']};
    case 'dirac'
        rule='2nd shift and sifting';d=simplify(-b/s);h=simplify(c/abs(s));
        p.time=[d h];p.reg=h*exp(-J*w*d);
        L={'!Divide by the absolute slope. The impulse selects the kernel at its own time.',...
           '\delta(st+b)=\frac{\delta(t-d)}{|s|},\quad d=-b/s',...
           ['d=' tx(d) ',\qquad c/|s|=' tx(h)],...
           '\int_{-\infty}^{\infty}\delta(t-d)e^{-j\omega t}\,dt=e^{-j\omega d}'};
    case 'exp'
        rule='Duality and 1st shift';freq=simplify(s/J);h=c*exp(b);
        p.lines=[freq 2*P*h];
        L={'!The constant gives a line at zero. Multiplying by a phasor shifts its position.',...
           '1\longleftrightarrow 2\pi\delta(\omega)',...
           'K e^{j\beta t}\longleftrightarrow 2\pi K\,\delta(\omega-\beta)',...
           ['K=' tx(h) ',\qquad \beta=' tx(freq)]};
    case {'cos','sin'}
        rule='Phasors and linearity';
        if strcmp(u.name,'cos')
            eq='\cos x=\frac{e^{jx}+e^{-jx}}{2}';k=c/2;h=c/2;
        else
            eq='\sin x=\frac{e^{jx}-e^{-jx}}{2j}';k=c/(2*J);h=-k;
        end
        a=k*exp(J*b);z=h*exp(-J*b);
        p.lines=mergeLinesFT([s 2*P*a;-s 2*P*z]);
        L={'!Split into counter-rotating phasors. Each shifts the zero-frequency impulse to its own frequency.',...
           eq,['x=' tx(s*t+b)],...
           'e^{j\beta t}\longleftrightarrow 2\pi\delta(\omega-\beta)',...
           ['\beta=' tx(s) ',\quad K_{+}=' tx(a) ',\quad K_{-}=' tx(z)],...
           '2\pi K_{+}\delta(\omega-\beta)+2\pi K_{-}\delta(\omega+\beta)'};
    case {'sign','heaviside'}
        dir=sign(s);p.d=simplify(-b/s);K=c*dir;
        if strcmp(u.name,'sign')
            rule='Signum limit';p.tails=[-K K];p.reg=2*K*exp(-J*w*p.d)/(J*w);
            L={'!Damp both tails so each integral converges, then let the positive damping tend to zero.',...
                'f_\alpha(t)=\mathrm{sgn}(t)e^{-\alpha|t|},\quad\alpha>0',...
                'F_\alpha=-\int_{-\infty}^0 e^{(\alpha-j\omega)t}\,dt+\int_0^\infty e^{-(\alpha+j\omega)t}\,dt',...
                'F_\alpha=-\frac{1}{\alpha-j\omega}+\frac{1}{\alpha+j\omega}',...
                'F_\alpha=\frac{-2j\omega}{\alpha^2+\omega^2}',...
                '\lim_{\alpha\to0^+} F_\alpha=2\,\mathrm{PV}\left(\frac{1}{j\omega}\right)'};
        else
            rule='Step from signum';p.tails=[(c-K)/2 (c+K)/2];
            p.reg=K*exp(-J*w*p.d)/(J*w);p.lines=[0 P*c];
            L={'!Separate the constant from the odd part. Only the constant gives a line at zero.',...
                'H(t)=\frac{1+\mathrm{sgn}(t)}{2}',...
                '1\longleftrightarrow 2\pi\delta(\omega),\quad\mathrm{sgn}(t)\longleftrightarrow 2\,\mathrm{PV}\left(\frac{1}{j\omega}\right)',...
                'H(t)\longleftrightarrow\pi\delta(\omega)+\mathrm{PV}\left(\frac{1}{j\omega}\right)',...
                '!Reflection reverses the odd term. A time shift leaves the line at zero unchanged.'};
        end
        L=[L {['d=' tx(p.d) ',\quad c=' tx(c) ',\quad c\,\mathrm{sgn}(s)=' tx(K)]}];
    case 'pole'
        p.d=b;rule='Duality';
        L={'!Use the spectrum of signum as a time function. Duality reverses the argument and contributes the inverse normalization.',...
            '\mathrm{sgn}(t)\longleftrightarrow 2\,\mathrm{PV}\left(\frac{1}{j\omega}\right)',...
            '\mathrm{PV}\left(\frac{2}{jt}\right)\longleftrightarrow 2\pi\,\mathrm{sgn}(-\omega)',...
            '\mathrm{PV}\left(\frac{1}{t}\right)\longleftrightarrow -j\pi\,\mathrm{sgn}(\omega)'};
        base=-J*P*sign(w);
        if s==2
            rule='Duality and derivative';
            L=[L {'!Differentiate in the distribution sense. The double pole denotes a finite part.',...
               '\frac{d}{dt}\mathrm{PV}\left(\frac{1}{t}\right)=-\mathrm{Fp}\left(\frac{1}{t^2}\right)',...
               '\mathcal{F}\{f''(t)\}=j\omega F(\omega)',...
               '\mathcal{F}\{\mathrm{Fp}(1/t^2)\}=-j\omega(-j\pi\,\mathrm{sgn}(\omega))'}];
            base=-P*abs(w);
        end
        p.reg=c*base*exp(-J*w*b);
        L=[L {['c=' tx(c) ',\quad d=' tx(b)]}];
end
if isfield(p,'d') && ~zeroFT(p.d)
    L=[L {'#2nd shift','q(t-d)\longleftrightarrow e^{-j\omega d}Q(\omega)',...
        ['e^{-j\omega d}=' tx(exp(-J*w*p.d))]}];
end
end

function drawGeneralFT(ax,n,scale,g)
% Plot the ordinary traces and the impulse weights separately. Never sample delta.
ink=[.08 .15 .24];col=[.005 .39 .36;.79 .29 .055];
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',13*scale,'Box','on');
notes={};
if n==1
    expr=g.f;spikes=g.time;cuts=[g.poles(:);g.jumps(:)];singular=~isempty(g.poles);
    desc='Time signal';xlabel(ax,'t (s)');ylabel(ax,'f(t)');
else
    expr=g.reg;spikes=g.lines;cuts=0;singular=false;
    desc='Real spectrum';label='Re';
    if n==3,desc='Imaginary spectrum';label='Im';end
    xlabel(ax,'\omega (rad/s)');ylabel(ax,[label ' F(\omega)']);
end
% Substitute parameters consistently, before merging coincident lines.
items=[expr spikes(:).' cuts(:).'];
v=symvar(items);v=v(~ismember(arrayfun(@char,v,'UniformOutput',false),{'t','w'}));
if ~isempty(v)
    names=arrayfun(@char,v,'UniformOutput',false);vals=ones(size(v));
    vals(strcmp(names,'w0'))=2;items=subs(items,v,vals);
    keys=arrayfun(@(k)sprintf('%s=%d',names{k},vals(k)),1:numel(v),'UniformOutput',false);
    note=['Plot with ' strjoin(keys,', ')];
    if numel(keys)>3
        note='Plot parameters = 1';
        if any(vals==2),note=[note ', except w0 = 2'];end
    end
    notes{end+1}=note;
end
S=reshape(double(items(2:1+numel(spikes))),[],2);
cuts=double(items(2+numel(spikes):end));
if n==1
    R=max([4 1.15*abs(cuts) 1.05*abs(S(:,1).')]);
else
    R=double(g.W);
end
% Explicit gaps at jumps and poles prevent false vertical connecting lines.
cuts=unique(cuts(abs(cuts)<=R));
x=unique([linspace(-R,R,4001) cuts]);z=ftPlotValues(items(1),x);
if n>1,singular=any(~isfinite(z));end
z(ismember(x,cuts) | ~isfinite(z))=complex(NaN,NaN);
[loc,~,idx]=unique(S(:,1));weight=zeros(size(loc));
for k=1:size(S,1),weight(idx(k))=weight(idx(k))+S(k,2);end
Y=[real(z);imag(z)];B=[real(weight).';imag(weight).'];
components=n-1;
if n==1
    components=1;
    if any(imag(z(isfinite(z)))~=0) || any(imag(weight)~=0)
        components=[1 2];desc='Time signal (solid Re, dashed Im)';
    end
end
keep=any(B(components,:)~=0,1);
if any(keep & abs(loc.')>R),notes{end+1}='Some lines outside range';end
keep=keep & abs(loc.')<=R;loc=loc(keep);B=B(:,keep);
% Bound the view near poles rather than flattening the traces at a threshold.
ys=Y(components,:);ys=ys(isfinite(ys));
if singular && ~isempty(ys)
    mag=sort(abs(ys));limit=1.5*mag(max(1,round(.975*numel(mag))));
    if limit>0 && mag(end)>limit
        ys=ys(abs(ys)<=limit);notes{end+1}='View limited near poles';
    end
end
bs=B(components,:);span=[0 ys(:).' bs(:).'];lo=min(span);hi=max(span);
pad=.15*(hi-lo);if pad==0,pad=1;end
ylim(ax,[lo-pad hi+pad]);xlim(ax,1.12*[-R R]);
styles={'-','--'};
for j=components
    plot(ax,x,Y(j,:),styles{j},'Color',col(j,:),'LineWidth',1.8);
end
if ~isempty(loc)
    notes{end+1}='Arrows show impulse weights';
    labelWeights=isscalar(components) && all(ys==0) && all(diff(loc)>.32*R);
    for j=components
        for k=find(B(j,:)~=0)
            u=loc(k);v=B(j,k);marker='^';if v<0,marker='v';end
            plot(ax,[u u],[0 v],styles{j},'Color',col(j,:),'LineWidth',2);
            plot(ax,u,v,marker,'MarkerFaceColor',col(j,:),'Color',col(j,:),'MarkerSize',7);
            if labelWeights
                text(ax,u,v+sign(v)*.52*pad,sprintf('%.3g',v),'Color',ink,...
                    'HorizontalAlignment','center','FontUnits','pixels','FontSize',12*scale);
            end
        end
    end
end
title(ax,[{desc} notes],'Color',ink,'Interpreter','none','FontSize',14*scale);
hold(ax,'off');
end

function r=classReportFT(v,t,w)
if isempty(v{2}),v{2}='6';end
W=readFT(v{2},'number','Plot limit in s');
if ~isempty(symvar(W)) || ~isAlways(W>0,'Unknown','false') || ~isfinite(double(W)) || double(W)<=0
    error('FT:Width','Plot limit must be a positive finite number in seconds.');
end
[defs,imp,ordered]=classInputFT(v{1},t,w);
[~,rows,points]=classPartitionFT(defs,t);
states=zeros(0,4);work={'#Reflect the signal about zero',...
    '!Compare opposite times. Equal values mean even. Opposite values mean odd.',...
    'f_e(t)=\frac{f(t)+f(-t)}{2}', 'f_o(t)=\frac{f(t)-f(-t)}{2}',...
    '!Zero odd part means even. Zero even part means odd. Test the real and imaginary parts separately.'};
for k=numel(rows)/2+1:numel(rows)
    row=rows(k);p=row.f;m=subs(rows(end+1-k).f,t,-t);
    [state,parts]=classComponentsFT(p,m,row.lo,row.hi,t);
    states(end+1,:)=state; %#ok<AGROW>
    if ~any(state),continue;end
    work=[work {'#Compare opposite intervals',classIntervalFT(row),...
        ['f(t)=' genTexFT(p)],['f(-t)=' genTexFT(m)],...
        ['f_e(t)=' genTexFT(parts(1)+1i*parts(3))],...
        ['f_o(t)=' genTexFT(parts(2)+1i*parts(4))]}]; %#ok<AGROW>
end
for k=1:size(imp,1)
    d=imp(k,1);a1=imp(k,2);a2=sym(0);
    for n=1:size(imp,1)
        if zeroFT(d+imp(n,1)),a2=imp(n,2);break;end
    end
    states(end+1,:)=classComponentsFT(a1,a2,sym(0),sym(1),t); %#ok<AGROW>
    work=[work {'#Compare impulse areas',['t_0=' tx(d) '\ \mathrm{s}'],...
        ['A(t_0)=' tx(a1) ',\quad A(-t_0)=' tx(a2)]}]; %#ok<AGROW>
end
a=classFromFlagsFT(classMergeFT(states));
[a.integrability,notes]=classExistFT(rows,imp,t);
% Endpoint values (unlike impulse areas) are irrelevant to the integral.
exact=states;hole=false;
for k=(numel(points)+1)/2:numel(points)
    p=points(k).f;m=points(end+1-k).f;
    if contains(char(p),'NaN') || contains(char(m),'NaN'),hole=true;continue;end
    exact(end+1,:)=classComponentsFT(p,m,sym(0),sym(1),t); %#ok<AGROW>
end
pt=classFromFlagsFT(classMergeFT(exact));
a.pointKind=pt.kind;a.pointParity=pt.parity;
if hole,a.pointParity='Undefined at a boundary';end
preview={'#What MATLAB read'};
if ordered,preview{end+1}='!Use the first matching condition, in this order.';end
for k=1:numel(defs)
    u=defs(k);
    if u.other
        preview{end+1}='!Otherwise'; %#ok<AGROW>
    elseif ~isequal(u.lo,sym(-Inf)) || ~isequal(u.hi,sym(Inf))
        preview{end+1}=classIntervalFT(u); %#ok<AGROW>
    end
    preview{end+1}=['f(t)=' genTexFT(u.f+impulseSumFT(imp,t))]; %#ok<AGROW>
end
if ~defs(end).other && (numel(defs)>1 || ~isequal(defs(1).lo,sym(-Inf)) || ~isequal(defs(1).hi,sym(Inf)))
    preview{end+1}='!Zero wherever no condition applies.';
end
for k=1:size(imp,1)
    preview{end+1}=['t_{' num2str(k) '}=' tx(imp(k,1)) '\ \mathrm{s},\quad A_{' num2str(k) '}=' tx(imp(k,2))]; %#ok<AGROW>
end
preview=[preview {'!Full time axis, t in seconds. Graph range only', ['|t|\leq ' tx(W) '\ \mathrm{s}']}];
vars=symvar([[defs.f] [defs.lo] [defs.hi] imp(:).']);
if any(~ismember(vars,t))
    preview{end+1}='!Generic parameters. A, C, D, K, b, d, phi, w0, w1, w2 real. a, B, L, T, alpha, beta, tau positive. Substitute special values to recheck.';
end
if contains(v{1},'sinc'),preview{end+1}='\mathrm{sinc}(x)=\frac{\sin x}{x},\quad\mathrm{sinc}(0)=1';end
parity=lower(a.parity);
if strcmp(a.parity,'Neither'),parity='neither even nor odd';end
if strcmp(a.parity,'Both'),parity='both even and odd';end
answer={['#Signal f(t)  /  ' a.kind ', ' parity]};
if hole
    answer{end+1}='!A boundary value is undefined. Check for poles before using an ordinary integral.';
elseif ~strcmp(pt.parity,a.parity) || ~strcmp(pt.kind,a.kind)
    exactParity=lower(pt.parity);
    if strcmp(pt.parity,'Neither'),exactParity='neither even nor odd';end
    answer{end+1}=['!Including endpoints, f is ' lower(pt.kind) ', ' exactParity ...
        '. The heading ignores isolated values because they do not change the Fourier integral.'];
end
if strcmp(a.integrability,'Yes')
    answer{end+1}='!Finite absolute area. The ordinary Fourier transform exists.';
elseif strcmp(a.integrability,'Distribution')
    answer{end+1}='!Impulses require a generalized transform. Other terms must also have a transform.';
elseif strcmp(a.integrability,'No')
    answer{end+1}='!Infinite absolute area. The symmetry below applies only if a suitable transform exists.';
else
    answer{end+1}='!Convergence undetermined. The predictions below assume a transform exists.';
end
type=a.spectrum;
if strcmp(type,'Both'),type='Real and imaginary parts';end
answer{end+1}=['#Fourier transform  /  ' type ', ' parity];
names={'even','odd','odd','even'};
for k=1:2
    labels={'Real','Imaginary'};ix=[k 5-k];live=a.components(ix);
    if any(live<0),word='symmetry undetermined';
    elseif all(live==0),word='zero';
    elseif all(live==1),word='neither even nor odd';
    else,word=names{ix(find(live,1))};
    end
    answer{end+1}=['!' labels{k} ' part of F is ' word '.']; %#ok<AGROW>
end
if strcmp(a.kind,'Zero')
    answer{end+1}='F(\omega)=0';
elseif a.sine==0
    answer{end+1}='!Cosine only. The sine term cancels.';
elseif a.cosine==0
    answer{end+1}='!Sine only. The cosine term cancels.';
elseif a.sine==1 && a.cosine==1
    answer{end+1}='!Keep both the cosine and sine terms.';
end
work=[work {'#Fourier consequences',...
    '!Cosine is even and sine is odd. Over opposite times every odd integrand cancels.',...
    'e^{-j\omega t}=\cos(\omega t)-j\sin(\omega t)'}];
if a.cosine==0 && a.sine==0
    work{end+1}='F(\omega)=0';
elseif a.sine==0
    work{end+1}='F(\omega)=2\int_0^\infty f(t)\cos(\omega t)\,dt';
elseif a.cosine==0
    work{end+1}='F(\omega)=-2j\int_0^\infty f(t)\sin(\omega t)\,dt';
else
    work=[work {'F(\omega)=C(\omega)-jS(\omega)',...
        'C(\omega)=2\int_0^\infty f_e(t)\cos(\omega t)\,dt',...
        'S(\omega)=2\int_0^\infty f_o(t)\sin(\omega t)\,dt'}];
end
if ~strcmp(a.integrability,'Yes')
    work{end+1}='!Integral formulas assume convergence. For distributions use symmetry and generalized pairs. Count a delta at zero once.';
end
work=[work {'#Where the parts of F come from',...
    '!Real even and imaginary odd parts of f contribute to the real part of F.',...
    '!Imaginary even and real odd parts of f contribute to the imaginary part of F.',...
    '!The sine term has a factor of -j, so multiplying an imaginary odd part by it gives a real contribution.'}];
if strcmp(a.kind,'Real'),work{end+1}='F(-\omega)=\overline{F(\omega)}';end
if strcmp(a.kind,'Purely imaginary'),work{end+1}='F(-\omega)=-\overline{F(\omega)}';end
checks=[{['#Finite absolute area  /  ' a.integrability],...
    '\int_{-\infty}^{\infty}|f(t)|\,dt<\infty'} notes ...
    {'!For the usual Dirichlet test also check finitely many jumps and extrema on each bounded interval. At a jump, inversion gives the midpoint under these conditions.',...
    '#Convention and graph check','!Time in s, angular frequency in rad/s.',...
    'F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '!Compare f(-t) with f(t) for even symmetry and with -f(t) for odd symmetry on both graph pages. A finite plot alone cannot prove either.'}];
g=struct('rows',[rows points],'W',double(W),'impulses',imp,'t',t);
r.answer=answer;r.preview=preview;r.working=work;r.checks=checks;
r.classification=a;r.status='Calculated';
r.graphs={'Real part in time','Imaginary part in time'};
r.plot=@(ax,n,scale)drawClassFT(ax,n,scale,g);
end

function s=classIntervalFT(u)
if isequal(u.lo,u.hi),s=['t=' tx(u.lo)];return;end
left='<';right='<';
if u.lc,left='\leq ';end
if u.rc,right='\leq ';end
s=[tx(u.lo) left 't' right tx(u.hi)];
end

function [defs,imp,ordered,bodies]=classInputFT(raw,t,w)
% Keep the same safe arithmetic reader as the other Fourier tasks.
raw=strrep(strrep(strrep(strtrim(raw),char(8722),'-'),char(8804),'<='),char(8805),'>=');
raw=strrep(strrep(strrep(raw,char(8734),'Inf'),char(215),'*'),char(960),'pi');
raw=strrep(strrep(strrep(raw,char(945),'alpha'),char(948),'delta'),[char(969) '0'],'w0');
raw=strrep(raw,[char(969) char(8320)],'w0');
raw=regexprep(raw,'^\s*f\s*\(\s*t\s*\)\s*=\s*','');
raw=regexprep(raw,'\|\s*t\s*\|','abs(t)');
if isempty(raw) || length(raw)>3600,error('FT:Class','Signal f(t). Enter a formula or up to 16 pieces.');end
ordered=~isempty(regexpi(raw,'^piecewise\s*\(','once'));
if ordered
    if raw(end)~=')',error('FT:Class','Close the piecewise(...) definition.');end
    parts=strsplit(raw(find(raw=='(',1)+1:end-1),',','CollapseDelimiters',false);
    if numel(parts)<2 || any(cellfun(@(s)isempty(strtrim(s)),parts))
        error('FT:Class','Use piecewise(t<0, -1, 1) with a formula after each condition.');
    end
    lines=cell(1,ceil(numel(parts)/2));
    for n=1:floor(numel(parts)/2)
        lines{n}=[parts{2*n} ',' parts{2*n-1}];
    end
    if mod(numel(parts),2),lines{end}=[parts{end} ',otherwise'];end
else
    lines=regexp(raw,'[;\r\n]+','split');
    lines=lines(~cellfun(@(s)isempty(strtrim(s)),lines));
end
if isempty(lines) || numel(lines)>16,error('FT:Class','Use 1 to 16 pieces.');end
bodies=cell(1,numel(lines));
defs=struct('f',{},'lo',{},'hi',{},'lc',{},'rc',{},'other',{});
imp=sym(zeros(0,2));
for n=1:numel(lines)
    line=strtrim(lines{n});label=sprintf('Signal row %d',n);
    lo=sym(-Inf);hi=sym(Inf);lc=false;rc=false;other=false;
    if contains(line,'|')
        fields=strsplit(line,'|','CollapseDelimiters',false);
        if numel(fields)~=3,error('FT:Class','%s. Use t+2, -2 <= t < 1 or t+2 | -2 | 1.',label);end
        body=fields{1};lo=readFT(fields{2},'bound',[label ' lower']);
        hi=readFT(fields{3},'bound',[label ' upper']);lc=~isequal(lo,sym(-Inf));
        if classOrderFT(lo,hi)>=0,error('FT:Class','%s. Lower bound must be smaller than upper bound.',label);end
    else
        line=regexprep(line,',?\s+(?:if|for|when)\s+',',');
        line=regexprep(line,',?\s+otherwise\s*$',',otherwise');
        fields=regexp(line,'\s*[,:\x09]\s*','split');
        body=fields{1};
        if numel(fields)==2
            cond=strtrim(fields{2});
            if ~isempty(regexp(body,'[=<>]','once')),cond=body;body=fields{2};end
            if ismember(lower(cond),{'else','otherwise'})
                if n~=numel(lines),error('FT:Class','%s. Put otherwise last.',label);end
                other=true;
            else
                [lo,hi,lc,rc]=classBoundsFT(cond,label);
            end
        elseif numel(fields)~=1 || numel(lines)>1
            error('FT:Class','%s. Write one formula and condition per line, e.g. 2*t, -1 <= t < 3.',label);
        end
    end
    body=strtrim(body);
    if ~isempty(regexp(body,'\<w\>','once')),error('FT:Class','%s. Use t for time. The frequency variable w belongs in a spectrum.',label);end
    body=regexprep(body,'\<sgn(?=\s*\()','sign');
    body=regexprep(body,'\<e\s*\^\s*\(','exp(');
    body=regexprep(body,'\<e\s*\^\s*(-?t)\>(?!\s*\^)','exp($1)');
    body=regexprep(body,'(\d)([ij])\>','$1*$2');
    body=regexprep(body,'([\d)])\s*(?=(?:abs|exp|sin|cos|sinc|sign|delta|dirac|H|heaviside)\s*\(|t\>)','$1*');
    bodies{n}=body;
    [x,atoms]=readFT(regexprep(body,'\<t\>','w'),'generalW',label);
    if ~isempty(atoms) && (numel(lines)>1 || ~isequal(lo,sym(-Inf)) || ~isequal(hi,sym(Inf)))
        error('FT:Class','%s. Put impulses in one whole expression with constant areas, without interval gates.',label);
    end
    for m=1:numel(atoms)
        [a,b]=affineGeneralFT(atoms(m).arg,w,label);
        [area,x]=extractAtomFT(x,atoms(m).z,label);
        if ~isAlways(a~=0,'Unknown','false') || has(area,w)
            error('FT:Class','%s. Give each delta a nonzero linear slope and a constant area.',label);
        end
        imp(end+1,:)=[-b/a area/abs(a)]; %#ok<AGROW>
    end
    x=subs(x,w,t);
    if ~ordered && ~other
        for m=1:numel(defs)
            u=defs(m);
            if classOrderFT(lo,u.hi)<0 && classOrderFT(hi,u.lo)>0 || ...
                    (lc && u.rc && zeroFT(lo-u.hi)) || (rc && u.lc && zeroFT(hi-u.lo))
                error('FT:Class','%s overlaps row %d. Specify each time once. Use < on one side of a shared boundary.',label,m);
            end
        end
    end
    defs(end+1)=struct('f',x,'lo',lo,'hi',hi,'lc',lc,'rc',rc,'other',other); %#ok<AGROW>
end
imp=mergeLinesFT(imp);
end

function [lo,hi,lc,rc]=classBoundsFT(cond,label)
lo=sym(-Inf);hi=sym(Inf);lc=false;rc=false;
bad='%s. Use t < 0, t >= 2, t = 0, -1 <= t < 3 or abs(t) <= 1.';
c=regexp(strtrim(cond),'^abs\s*\((.+)\)\s*(<=|<)\s*([^<>]+)$','tokens','once');
if ~isempty(c)
    t=sym('t','real');arg=readFT(c{1},'t',label);a=diff(arg,t);
    if has(a,t)||~isAlways(abs(a)>0,'Unknown','false')||~isAlways(imag(arg)==0,'Unknown','false')
        error('FT:Class','%s. Use a real linear expression in abs, e.g. abs(t-3) <= 2.',label);
    end
    width=readFT(c{3},'bound',[label ' radius'])/abs(a);
    center=-subs(arg,t,0)/a;lo=simplify(center-width);hi=simplify(center+width);
    lc=strcmp(c{2},'<=');rc=lc;d=classOrderFT(lo,hi);
    if d>0||(d==0&&~lc),error('FT:Class','%s has an empty interval.',label);end
    return
end
cond=regexprep(strtrim(cond),'\s+(?:and|AND)\s+','&');
pieces=regexp(cond,'&&?','split');
for k=1:numel(pieces)
    part=strtrim(pieces{k});
    if startsWith(part,'(') && endsWith(part,')') && contains(part,'t')
        depth=cumsum((part=='(')-(part==')'));
        if all(depth(1:end-1)>0),part=part(2:end-1);end
    end
    [ops,sides]=regexp(part,'<=|>=|==|=|<|>','match','split');
    sides=strtrim(sides);
    if isempty(ops) || numel(ops)>2,error('FT:Class',bad,label);end
    for m=1:numel(ops)
        op=ops{m};
        if strcmp(sides{m},'t')
            b=sides{m+1};
        elseif strcmp(sides{m+1},'t')
            b=sides{m};
            if op(1)=='<',op(1)='>';elseif op(1)=='>',op(1)='<';end
        else
            error('FT:Class',bad,label);
        end
        v=readFT(b,'bound',[label ' endpoint']);inclusive=contains(op,'=');
        if op(1)~='<'
            d=classOrderFT(v,lo);
            if d>0,lo=v;lc=inclusive;elseif d==0,lc=lc && inclusive;end
        end
        if op(1)~='>'
            d=classOrderFT(v,hi);
            if d<0,hi=v;rc=inclusive;elseif d==0,rc=rc && inclusive;end
        end
    end
end
d=classOrderFT(lo,hi);
if d>0 || (d==0 && ~(lc && rc)),error('FT:Class','%s has an empty interval.',label);end
end

function d=classOrderFT(a,b)
if isequal(a,b),d=0;return;end
if isAlways(a<b,'Unknown','false'),d=-1;
elseif isAlways(a>b,'Unknown','false'),d=1;
elseif isAlways(a==b,'Unknown','false'),d=0;
else,error('FT:Bounds','Endpoint order is uncertain. Use numbers or positive B, L, T, a, alpha, beta or tau for the bounds.');
end
end

function [edges,rows,points]=classPartitionFT(defs,t)
% Every boundary and its reflection must cut both sides of the comparison.
mirror=nargout>2;
cuts=sym([]);knots=cell(1,numel(defs));
for n=1:numel(defs)
    f=defs(n).f;cuts=[cuts defs(n).lo defs(n).hi]; %#ok<AGROW>
    nodes=struct('x',{},'arg',{},'kind',{});
    for kind={'abs','sign','heaviside'}
        terms=findSymType(f,kind{1});
        for k=1:numel(terms)
            node=terms(k);arg=children(node);if iscell(arg),arg=arg{1};end
            if ~has(arg,t),continue;end
            slope=diff(arg,t);
            if has(slope,t) || ~zeroFT(imag(arg)) || ~isAlways(slope~=0,'Unknown','false')
                if strcmp(kind{1},'abs'),continue;end
                error('FT:Class','Signal row %d. Use a real linear argument with known nonzero slope for H or sgn.',n);
            end
            cuts(end+1)=-subs(arg,t,0)/slope; %#ok<AGROW>
            nodes(end+1)=struct('x',node,'arg',arg,'kind',kind{1}); %#ok<AGROW>
        end
    end
    knots{n}=nodes;
end
% Only symmetry needs reflected cuts. A translated interval [d,d+1)
% can be integrated without knowing the sign of its endpoints.
if mirror,pos=sym([0 Inf]);else,pos=sym([-Inf Inf]);end
for n=1:numel(cuts)
    q=cuts(n);
    if mirror,q=abs(q);end
    if any(arrayfun(@(k)isequal(q,pos(k)),1:numel(pos))),continue;end
    for m=2:numel(pos)
        d=classOrderFT(q,pos(m));
        if d<0,pos=[pos(1:m-1) q pos(m:end)];break;end
        if d==0,break;end
    end
end
if mirror,edges=[-fliplr(pos(2:end)) pos];else,edges=pos;end
if numel(edges)>69,error('FT:Class','Use fewer breakpoints in one signal.');end
rows=struct('lo',{},'hi',{},'lc',{},'rc',{},'f',{});
for n=1:numel(edges)-1
    a=edges(n);b=edges(n+1);mid=classInsideFT(a,b,1);
    [orig,id]=selectAt(mid);x=orig;
    if id>0
        nodes=knots{id};
        for k=1:numel(nodes)
            h=nodes(k);sg=classOrderFT(subs(h.arg,t,mid),sym(0));
            switch h.kind
                case 'abs',replacement=sg*h.arg;
                case 'heaviside',replacement=sym(double(sg>0));
                otherwise,replacement=sym(sg);
            end
            x=subs(x,h.x,replacement);
        end
    end
    rows(n)=struct('lo',a,'hi',b,'lc',false,'rc',false,'f',x);
end
if ~mirror,return;end
points=rows([]);
for n=2:numel(edges)-1
    a=edges(n);x=selectAt(a);
    try
        z=subs(x,t,a);
        if any(contains(char(z),{'NaN','Inf','undefined'})),z=sym(NaN);end
    catch
        z=sym(NaN);
    end
    if isequaln(z,sym(NaN)) && has(x,t)
        % Fill a removable hole (not a pole) by its common limit.
        try
            q=limit(x,t,a);
            if ~any(contains(char(q),{'NaN','Inf','undefined','limit'})),z=q;end
        catch
        end
    end
    points(end+1)=struct('lo',a,'hi',a,'lc',true,'rc',true,'f',z); %#ok<AGROW>
end
    function [value,which]=selectAt(at)
        value=sym(0);which=0;
        for zidx=1:numel(defs)
            row=defs(zidx);
            left=classOrderFT(at,row.lo);right=classOrderFT(at,row.hi);
            if (left>0 || (left==0 && row.lc)) && (right<0 || (right==0 && row.rc))
                value=row.f;which=zidx;return
            end
        end
    end
end

function v=classInsideFT(lo,hi,n)
if isequal(lo,sym(-Inf)) && isequal(hi,sym(Inf)),v=sym(0);
elseif isequal(lo,sym(-Inf)),v=hi-1/sym(n);
elseif isequal(hi,sym(Inf)),v=lo+1/sym(n);
else,v=(lo*n+hi)/(n+1);
end
if n==4
    % A non-rational test point avoids repeatedly hitting zeros of periodic functions.
    if isequal(hi,sym(Inf)),v=lo+sqrt(sym(2));else,v=lo+(hi-lo)/sqrt(sym(2));end
end
end

function [flags,detail]=classComponentsFT(p,m,lo,hi,t)
% Four independent components: real even, real odd, imaginary even, imaginary odd.
% A nonzero interior witness can disprove an identity. A few matching
% samples cannot prove it. 1 present, 0 absent, -1 undecided.
even=(p+m)/2;odd=(p-m)/2;
detail=[real(even) real(odd) imag(even) imag(odd)];
flags=zeros(1,4);
for k=1:4
    x=detail(k);
    if isequal(x,sym(0)),continue;end
    x=simplify(x,'Steps',12);detail(k)=x;
    if isequal(x,sym(0)) || isAlways(x==0,'Unknown','false'),continue;end
    flags(k)=-1;
    if isAlways(x~=0,'Unknown','false'),flags(k)=1;continue;end
    for n=1:4
        try
            z=x;
            if has(x,t),z=subs(x,t,classInsideFT(lo,hi,n));end
            if any(contains(char(z),{'Inf','NaN','undefined'})),continue;end
            if isAlways(z~=0,'Unknown','false'),flags(k)=1;break;end
            % Generic parameter examples only disprove a universal identity.
            vars=symvar(z);
            if ~isempty(vars)
                z=subs(z,vars,sym((1:numel(vars))+n));
                if isfinite(double(z)) && isAlways(z~=0,'Unknown','false'),flags(k)=1;break;end
            end
        catch
            % Never infer equality from a failed substitution.
        end
    end
end
end

function flags=classMergeFT(states)
flags=double(any(states==1,1));
flags(flags==0 & any(states<0,1))=-1;
end

function a=classFromFlagsFT(flags)
% A real spectrum has Hermitian time symmetry, an imaginary spectrum
% anti-Hermitian symmetry. Even and odd terms cannot cancel each other.
present=@(idx)classMergeFT(reshape(flags(idx),[],1));
re=present([1 2]);im=present([3 4]);e=present([1 3]);o=present([2 4]);
a.kind=classNameFT(re,im,'Real','Purely imaginary','Complex','Zero');
a.parity=classNameFT(e,o,'Even','Odd','Neither','Both');
a.spectrum=classNameFT(present([1 4]),present([2 3]),'Real','Purely imaginary','Both','Zero');
a.cosine=e;a.sine=o;a.components=flags;
end

function out=classNameFT(x,y,first,second,both,zero)
if x<0 || y<0,out='Undetermined';
elseif x && y,out=both;
elseif x,out=first;
elseif y,out=second;
else,out=zero;
end
end

function [status,notes]=classExistFT(rows,impulses,t)
% Absolute area, independent of the plot range. Prove only familiar cases.
if ~isempty(impulses)
    status='Distribution';
    notes={'!An impulse is specified by its area. Use a generalized transform.'};
    return
end
status='Yes';
why='!Each piece is smooth between the listed boundaries, apart from possible removable holes.';
for p=1:numel(rows)
    r=rows(p);
    if isequal(r.lo,r.hi) || isequal(r.f,sym(0)),continue;end
    try
        flag=classAreaPieceFT(r.f,r.lo,r.hi,t);
    catch
        flag=0; % An unrecognized symbolic form supplies no convergence proof.
    end
    if flag<0
        status='No';
        if flag==-2
            why='!A nonremovable pole on a piece or its boundary makes the absolute area infinite.';
        else
            why='!At least one infinite tail has infinite absolute area. Oscillation cannot cancel inside an absolute value.';
        end
        break
    elseif flag==0
        status='Undetermined';
        why='!Check possible poles, tails, extrema and jumps by hand. A finite plot cannot decide convergence.';
    end
end
notes={why};
if strcmp(status,'Yes')
    notes{end+1}='!Finite absolute area guarantees an ordinary Fourier transform. Check the midpoint at jumps for inversion.';
elseif strcmp(status,'No')
    notes{end+1}='!The sufficient Dirichlet test fails. Conditional convergence or a generalized transform may still be possible.';
end
end

function flag=classAreaPieceFT(x,lo,hi,t)
% 1 = finite, 0 = unknown, -1 = divergent tail, -2 = local pole.
flag=0;left=isequal(lo,sym(-Inf));right=isequal(hi,sym(Inf));
if isSymType(x,'plus')
    terms=children(x);if iscell(terms),terms=[terms{:}];end
    if numel(terms)>12,return;end
    test=arrayfun(@(k)classAreaPieceFT(terms(k),lo,hi,t),1:numel(terms));
    if all(test==1),flag=1;elseif nnz(test~=1)==1,flag=min(test);end
    return
end
% Collect growth rates of exponential factors, then remove one real tone.
rate=sym(0);slope=sym(0);tone=[];freq=sym(0);
for type={'sin','cos','exp'}
    nodes=findSymType(x,type{1});
    for k=1:numel(nodes)
        node=nodes(k);if ~has(node,t),continue;end
        if strcmp(type{1},'exp')
            d=simplify(diff(node,t)/node);
            if ~zeroFT(diff(d,t,2)),return;end
            slope=slope+real(diff(d,t));rate=rate+real(subs(d,t,0));
        else
            if ~isempty(tone),return;end
            arg=children(node);if iscell(arg),arg=arg{1};end
            freq=diff(arg,t);tone=node;
            if has(freq,t) || ~zeroFT(imag(arg)),return;end
        end
        x=x/node; % Preserve the other factors until their rates have been read.
        if ~strcmp(type{1},'exp'),break;end
    end
end
[P,Q]=numden(x);
pn=double(polynomialDegree(P,t));qn=double(polynomialDegree(Q,t));
if ~isfinite(pn) || ~isfinite(qn) || pn>64 || qn>64,return;end
yes=@(cond)isAlways(cond,'Unknown','false');
if ~yes(Q~=0)
    % A real linear denominator or its square can have only one pole.
    if qn~=1 && qn~=2,return;end
    lead=diff(Q,t,qn);
    if ~yes(lead~=0),return;end
    tmp=Q;if qn==2,tmp=diff(Q,t);end
    b=-subs(tmp,t,0)/lead;
    if ~zeroFT(imag(b)) || ~zeroFT(Q-lead*(t-b)^qn/factorial(qn)),return;end
    if ~yes(b<lo | b>hi)
        if ~yes(b>=lo & b<=hi),return;end
        val=subs(P,t,b);
        if ~isempty(tone),val=val*subs(tone,t,b);end
        if yes(val~=0),flag=-2;return;end
        if qn~=1 || ~zeroFT(val),return;end % simple removable hole, e.g. sinc
    end
end
if ~left && ~right,flag=1;return;end
if yes(slope<0),flag=1;return;end
if zeroFT(slope)
    if (~left && yes(rate<0)) || (~right && yes(rate>0)),flag=1;return;end
    if zeroFT(rate)
        if qn-pn>=2,flag=1;return;end
    elseif ~((left && yes(rate<0)) || (right && yes(rate>0)))
        return
    end
elseif ~yes(slope>0)
    return
end
if ~isempty(tone) && ~yes(freq~=0) && ~yes(subs(tone,t,0)~=0),return;end
if pn>0,P=diff(P,t,pn);end
if yes(P~=0),flag=-1;end
end

function drawClassFT(ax,n,scale,g)
% Reflect one sampled trace, including endpoints, so close cuts stay aligned.
t=g.t;W=double(g.W);r=g.rows;imp=sym(zeros(0,2));
% Keep undefined endpoint values out of the symbolic plotting expressions.
missing=arrayfun(@(u)contains(char(u.f),'NaN'),r);
holes=[r(missing).lo];r=r(~missing);N=numel(r);
if isfield(g,'impulses') && ~isempty(g.impulses),imp=g.impulses;end
data=[imp(:).' holes];
if N>0,data=[[r.f] [r.lo] [r.hi] data];end
v=symvar(data);v=v(~ismember(v,t));notes={};
if ~isempty(v)
    names=arrayfun(@char,v,'UniformOutput',false);vals=ones(size(v));
    vals(strcmp(names,'w0'))=2;data=subs(data,v,vals);
    note='Plot parameters = 1';
    if any(vals==2),note='Plot uses w0 = 2, others = 1';end
    notes{end+1}=note;
end
lo=double(data(N+(1:N)));hi=double(data(2*N+(1:N)));
S=reshape(double(data(3*N+(1:numel(imp)))),[],2);
edges=[lo hi];poles=double(data(3*N+numel(imp)+1:end));
for k=1:N
    expr=data(k);
    for kind={'heaviside','sign'}
        nodes=findSymType(expr,kind{1});
        for h=1:numel(nodes)
            a=children(nodes(h));if iscell(a),a=a{1};end
            d=diff(a,t);if has(d,t) || zeroFT(d),continue;end
            q=double(-subs(a,t,0)/d);
            if isreal(q) && q>=lo(k) && q<=hi(k),edges(end+1)=q;end %#ok<AGROW>
        end
    end
    % Split rational poles before plotting. A removable hole also gets a gap.
    [~,den]=numden(expr);
    if has(den,t)
        try
            if polynomialDegree(den,t)<=8
                z=roots(sym2poly(den));z=real(z(abs(imag(z))<1e-8*(1+abs(z))));
                poles=[poles z(z>=lo(k) & z<=hi(k)).']; %#ok<AGROW>
            end
        catch
            % Non-polynomial denominators are checked at the samples below.
        end
    end
end
poles=poles(abs(poles)<=W);
points=setdiff(edges(abs(edges)<=W),poles);
cuts=unique([-W points poles W]);pieces=cell(1,numel(cuts)-1);
for k=1:numel(pieces)
    count=max(48,ceil(1500*(cuts(k+1)-cuts(k))/W));
    samples=linspace(cuts(k),cuts(k+1),count+2);
    pieces{k}=[samples(2:end-1) NaN];
end
x=[pieces{:} points];z=zeros(size(x));
for k=1:N
    inside=(x>lo(k) & x<hi(k)) | (x==lo(k) & r(k).lc) | (x==hi(k) & r(k).rc);
    if any(inside),z(inside)=ftPlotValues(data(k),x(inside));end
end
[loc,~,id]=unique(S(:,1));weight=zeros(size(loc));
for k=1:numel(id),weight(id(k))=weight(id(k))+S(k,2);end
labels={'Real part','Imaginary part'};
if n==1,y=real(z);area=real(weight);else,y=imag(z);area=imag(weight);end
y(~isfinite(x) | ~isfinite(z))=NaN;
keep=area~=0 & abs(loc)<=W;
if any(area~=0 & ~keep),notes{end+1}='Some impulses outside range';end
loc=loc(keep);area=area(keep);
if ~isempty(loc),notes{end+1}='Arrow weights give areas';end
lineIdx=1:numel(x)-numel(points);dotIdx=numel(lineIdx)+(1:numel(points));
amp=sort(abs(y(isfinite(y))));
if ~isempty(poles) && ~isempty(amp)
    cap=1.6*amp(max(1,round(.97*numel(amp))));
    if cap>0 && amp(end)>cap
        amp=amp(amp<=cap);notes{end+1}='View limited near poles';
    end
end
R=max([0 amp(:).' abs(area(:).')]);if R==0,R=1;end
ink=[.08 .15 .24];col=[.005 .39 .36;.82 .29 .055;.36 .20 .69];
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',13*scale,'Box','on');
xlim(ax,1.05*[-W W]);ylim(ax,1.16*[-R R]);
styles={'-','--',':'};width=[3.6 2.4 1.7];sx=[1 -1 1];sy=[1 1 -1];
traces=gobjects(1,3);
for k=1:3
    c=col(k,:);args={styles{k},'Color',c,'LineWidth',width(k)};
    traces(k)=plot(ax,sx(k)*x(lineIdx),sy(k)*y(lineIdx),args{:});
    if ~isempty(points)
        plot(ax,sx(k)*points,sy(k)*y(dotIdx),'o','Color',c,'MarkerSize',10-2*k,'MarkerFaceColor',c);
    end
    for h=1:numel(loc)
        u=sx(k)*loc(h);b=sy(k)*area(h);marker='^';if b<0,marker='v';end
        plot(ax,[u u],[0 b],args{:});
        plot(ax,u,b,marker,'Color',c,'MarkerSize',13-2*k,'MarkerFaceColor',c);
    end
end
xlabel(ax,'t (s)');ylabel(ax,labels{n});
title(ax,[{'Signal symmetry'} notes],'Color',ink,'Interpreter','none','FontSize',14*scale);
legend(ax,traces,{'f(t)','f(-t)','-f(t)'},'Orientation','horizontal',...
    'Location','southoutside','Box','off','TextColor',ink,'FontSize',13*scale);
hold(ax,'off');
end


function yes=timeRowsFT(raw)
% A single bar may supply a known f(t) | F(w) pair. Named shape rows
% (scale | right | rate, etc.) keep their original, additive meaning.
raw=regexprep(raw,'\|\s*t\s*\|','abs(t)');
yes=~isempty(regexp(raw,'[<>≤≥]|(?:^|\W)piecewise\s*\(|[,:\x09]\s*(?:otherwise|else|t\s*=)|\<t\s*==','once'));
if ~yes && nnz(raw=='|')>=2
    yes=isempty(regexpi(raw,'\|\s*(right|left|both|box)\s*\|','once'));
end
end

function f=gatedPiecesFT(rows,t)
% Interval endpoints do not affect a continuous FT. Use midpoint gates
% for the inverse and for a reflected duality result.
f=sym(0);
for u=rows
    if zeroFT(u.f),continue;end
    on=sym(1);off=sym(0);
    if ~isequal(u.lo,sym(-Inf)),on=heaviside(t-u.lo);end
    if ~isequal(u.hi,sym(Inf)),off=heaviside(t-u.hi);end
    f=f+u.f*(on-off);
end
end

function [rows,preview]=ordinaryPiecesFT(raw,t,w)
% FT4 owns the time grammar and breakpoint conventions. Isolated values
% have zero measure. Retain the entered endpoint convention in the preview.
[defs,imp,ordered]=classInputFT(raw,t,w);
if ~isempty(imp),error('FT:Impulse','Use ordinary signals here. For impulse areas choose Generalized transforms.');end
[~,rows]=classPartitionFT(defs,t);
for n=numel(rows):-1:2
    if isequal(rows(n-1).f,rows(n).f)
        rows(n-1).hi=rows(n).hi;rows(n)=[];
    end
end
preview={'#What MATLAB read'};
if ordered,preview{end+1}='!First matching condition wins.';end
for u=defs
    if u.other
        preview{end+1}='!Otherwise'; %#ok<AGROW>
    elseif ~isequal(u.lo,sym(-Inf)) || ~isequal(u.hi,sym(Inf))
        preview{end+1}=classIntervalFT(u); %#ok<AGROW>
    end
    preview{end+1}=['f(t)=' genTexFT(u.f)]; %#ok<AGROW>
end
if ~defs(end).other && (numel(defs)>1 || ~isequal(defs(1).lo,sym(-Inf)) || ~isequal(defs(1).hi,sym(Inf)))
    preview{end+1}='!Zero elsewhere. Isolated values have zero area.';
end
if contains(raw,'sinc'),preview{end+1}='\mathrm{sinc}(x)=\sin(x)/x,\quad \mathrm{sinc}(0)=1';end
vars=symvar([[defs.f] [defs.lo] [defs.hi]]);
if any(~ismember(vars,t))
    preview{end+1}='!a, B, L, T, alpha, beta, tau positive. A, C, D, K, b, d, phi, w0, w1, w2 real. Recheck special values.';
end
end

function [F,steps,dc,integrated]=ordinarySpectrumFT(rows,t,w)
% Split sums and tones only after reducing steps, absolute values and signs.
pieces=rows([]);split=false;
for u=rows
    if zeroFT(u.f),continue;end
    terms=expand(rewrite(u.f,'exp'));
    if isSymType(terms,'plus')
        terms=children(terms);if iscell(terms),terms=[terms{:}];end
        split=true;
    end
    if numel(terms)+numel(pieces)>48,error('FT:Size','Use at most 48 exponential-polynomial terms after expansion.');end
    for m=1:numel(terms)
        u.f=combine(terms(m),'exp');
        pieces(end+1)=u; %#ok<AGROW>
    end
end
if isempty(pieces),integrated=[];F=sym(0);dc=F;steps={'#Zero almost everywhere','F(\omega)=0'};return;end
[integrated,F,dc,steps]=integrateFT(pieces,t,w);
if split
    steps=[{'#Linearity and Euler expansion','!Transform each summand on its own interval and add the spectra. A repeated interval contributes once per term.',...
        '\cos x=(e^{jx}+e^{-jx})/2,\quad \sin x=(e^{jx}-e^{-jx})/(2j)'} steps];
end
end

function [status,checks,echo]=scalarTestFT(value,label,raw)
if isempty(raw),status='';checks={};echo={};return;end
raw=regexprep(raw,['^' label '\s*=\s*'],'');
g=readFT(raw,'bound',['Your ' label]);
if isempty(value)
    status='Inconclusive';
    checks={['#Your ' label ' / ' status],'!No independent exact integral is available.'};
elseif isequal(g,sym(Inf)) || isequal(g,sym(-Inf)) || isequal(value,sym(Inf))
    if isequal(g,value),status='Correct';else,status='Incorrect';end
    checks={['#Your ' label ' / ' status],'!Compare the sign and whether the result is finite.'};
else
    [status,checks,echo]=compareFT({value},{label},{raw},sym('w','real'));return
end
echo={['#Your ' label ' (optional)'],tx(g)};
end

function status=ftVerdict(varargin)
status='Calculated';
for z={'Correct','Numerical agreement','Inconclusive','Incorrect'}
    if any(strcmp(z{1},varargin)),status=z{1};end
end
end

function drawDensityFT(ax,scale,rows,F,W,dc)
% Use separate traces across jumps. Graph limits never enter an integral.
ink=[.08 .15 .24];col=[.005 .39 .36];
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',13*scale,'Box','on');
if isempty(F)
    t=sym('t','real');all=[rows.f rows.lo rows.hi];vars=symvar(all);vars=vars(~ismember(vars,t));
    if ~isempty(vars),all=subs(all,vars,ones(size(vars)));end
    n=numel(rows);limits=double(all(n+1:end));lim=max([4 1.24*abs(limits(isfinite(limits)))]);
    heights=0;
    for k=1:n
        a=max(-lim,limits(k));b=min(lim,limits(n+k));
        if b<=a,continue;end
        x=linspace(a,b,1001);y=abs(ftPlotValues(all(k),x)).^2;
        if any(x==0 & ~isfinite(y))
            z=limit(all(k),t,0);
            if ~contains(char(z),{'limit','Inf','NaN','undefined'}),y(x==0)=abs(double(z))^2;end
        end
        y(~isfinite(y))=NaN;
        plot(ax,x,y,'Color',col,'LineWidth',2);heights=[heights y(:).']; %#ok<AGROW>
    end
    xlim(ax,1.03*[-lim lim]);ftPlotRange(ax,heights);
    xlabel(ax,'t (s)');ylabel(ax,'|f(t)|^2');name='Squared amplitude';
else
    w=sym('w','real');vars=symvar(F);vars=vars(~ismember(vars,w));
    if ~isempty(vars),F=subs(F,vars,ones(size(vars)));end
    x=linspace(-double(W),double(W),4001);x(2001)=0;
    y=abs(ftPlotValues(F,x)).^2;
    if ~isempty(dc)
        p=symvar(dc);if ~isempty(p),dc=subs(dc,p,ones(size(p)));end
        y(2001)=abs(double(dc))^2;
    end
    y(~isfinite(y))=NaN;
    plot(ax,x,y,'Color',col,'LineWidth',2);xlim(ax,1.04*double(W)*[-1 1]);ftPlotRange(ax,y);
    xlabel(ax,'\omega (rad/s)');ylabel(ax,'|F(\omega)|^2');name='Energy spectral density';
end
if ~isempty(vars),name=[name '   /   parameters = 1'];end
title(ax,name,'Color',ink);hold(ax,'off');
end


function s=energyFormFT()
s.lecture='FT5';
s.labels={'Signal f(t) or pieces','Period in s (optional)','Your E (optional)','Your P (optional)'};
s.heights=[82 36 38 38];s.pairs=3;
s.hint=['Type a formula or pieces. Zero elsewhere. ' ...
    'Leave the period blank for the symmetric limit. A preset resets all boxes.'];
s.note=['Period filled in? Enter a periodic formula or one cycle as finite pieces. Gaps repeat as zero. ' ...
    'Use Inf for infinity in a check. No impulses.'];
s.presets={'Energy · piecewise signal','Power · symmetric limit','Periodic power · one cycle','Energy · complex signal'};
s.examples={{'t+2, -2 <= t < 1','','',''},{'2+3*cos(4*t)','','',''},...
    {'2*sin(3*t)+1','2*pi/3','',''},{'j*sgn(t)*exp(-3*abs(t))','','',''}};
s.demo=s.examples{1};
end

function r=energyReportFT(v,t,w)
[rows,preview]=ordinaryPiecesFT(v{1},t,w);
period=[];cycle=[];
if ~isempty(v{2})
    period=readFT(v{2},'number','Period');
    if ~isAlways(period>0,'Unknown','false')
        error('FT:Period','Enter a positive period in seconds.');
    end
    if timeRowsFT(v{1})
        % Explicit, bounded pieces describe a cycle. Keep the existing
        % convention that an omitted interval contributes zero.
        live=rows(~arrayfun(@(u)zeroFT(u.f),rows));
        start=sym(0);
        if ~isempty(live)
            if isequal(live(1).lo,sym(-Inf)) || isequal(live(end).hi,sym(Inf))
                error('FT:Period','Use finite intervals for one cycle. For a sustained periodic formula omit the interval.');
            end
            if classOrderFT(live(1).lo,start)<0 || classOrderFT(live(end).hi,period)>0
                start=live(1).lo;
            end
            if classOrderFT(live(end).hi,start+period)>0
                error('FT:Period','The pieces span more than one period. Enter a single cycle or leave the period blank.');
            end
        end
        cycle=[start start+period];
        preview=[preview {['t\in[' tx(start) ',' tx(start+period) '),\quad f(t+T_0)=f(t)'],...
            '!One cycle repeats on the full time axis. Gaps inside the cycle are zero.'}];
        rows=live;
    elseif numel(rows)~=1 || ~zeroFT(subs(rows.f,t,t+period)-rows.f)
        error('FT:Period','The whole-line formula must satisfy f(t+T0)=f(t). To repeat a nonperiodic piece, add its interval.');
    end
    preview{end+1}=['T_0=' tx(period) '\ \mathrm{s}'];
end
[E,P,work]=powerIntegralFT(rows,t,period,cycle);
if isequal(E,sym(Inf)) && isequal(P,sym(Inf))
    kind='Neither';why='!Average power diverges. A power signal needs a finite, nonzero average.';
elseif zeroFT(E)
    kind='Neither';why='!Zero almost everywhere. The course requires a strictly positive energy or average power.';
elseif isequal(E,sym(Inf)) && zeroFT(P)
    kind='Neither';why='!Energy grows without bound, but slower than the window length.';
elseif isequal(E,sym(Inf))
    kind='Power';why='!Positive mean square persists, so total energy grows without bound.';
else
    kind='Energy';why='!A finite total spread over an ever longer window gives zero average power.';
end
val=E;if strcmp(kind,'Power'),val=P;end
if ismember(kind,{'Energy','Power'}) && ~isAlways(val>0,'Unknown','false')
    why=[why ' This classification assumes the displayed value is positive. Recheck zero amplitudes.'];
end
[a,C1,B1]=scalarTestFT(E,'E',v{3});[b,C2,B2]=scalarTestFT(P,'P',v{4});
r.status=ftVerdict(a,b);r.result=struct('kind',kind,'E',E,'P',P);
r.answer={['#Signal class / ' kind],['E=' tx(E) ',\qquad P=' tx(P)],why};
r.preview=[preview {'!Full time axis, t in seconds. Energy in squared signal units times seconds. Power in squared units.'} B1 B2];
r.working=[work {'#Classify by the limits'} r.answer];
r.checks=[C1 C2 {'#Energy or power?',...
    '0<E<\infty\ \Rightarrow\ P=0', '0<P<\infty\ \Rightarrow\ E=\infty',...
    '!Infinite energy alone does not classify the signal. Inspect average power.',...
    '!The graph shows a finite window of squared amplitude. Plot parameters equal 1. A graph cannot prove convergence.'}];
r.graphs={'Squared amplitude'};
if isempty(cycle)
    r.plot=@(ax,~,scale)drawDensityFT(ax,scale,rows,[],[],[]);
else
    r.plot=@(ax,~,scale)cyclePlotFT(ax,scale,rows,t,cycle);
end
end

function cyclePlotFT(ax,scale,rows,t,cycle)
% Plot three repeated periods, with disconnected traces at every jump.
p=[cycle [rows.f] [rows.lo] [rows.hi]];vars=symvar(p);vars=vars(~ismember(vars,t));
if ~isempty(vars),p=subs(p,vars,ones(size(vars)));end
n=numel(rows);start=double(p(1));stop=double(p(2));T=stop-start;
if ~isfinite(T) || T<=0,error('FT:Plot','Use numeric bounds to draw a cycle of positive length.');end
ink=[.08 .15 .24];col=[.005 .39 .36];
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,...
    'FontUnits','pixels','FontSize',13*scale,'Box','on');
heights=0;
for k=-1:1
    last=start;
    for m=1:n
        left=double(p(2+n+m));right=double(p(2+2*n+m));
        if left>last,plot(ax,k*T+[last,left],[0 0],'Color',col,'LineWidth',2);end
        x=linspace(left,right,401);y=abs(ftPlotValues(p(2+m),x)).^2;y(~isfinite(y))=NaN;
        plot(ax,k*T+x,y,'Color',col,'LineWidth',2);heights=[heights y(:).']; %#ok<AGROW>
        last=right;
    end
    if stop>last,plot(ax,k*T+[last,stop],[0 0],'Color',col,'LineWidth',2);end
end
xlim(ax,[start-1.04*T stop+1.04*T]);ftPlotRange(ax,heights);
xlabel(ax,'t (s)');ylabel(ax,'|f(t)|^2');name='Squared amplitude / three cycles';
if ~isempty(vars),name=[name ' / parameters = 1'];end
title(ax,name,'Color',ink);hold(ax,'off');
end

function [E,P,work]=powerIntegralFT(rows,t,period,cycle)
work={'#Square the magnitude','|f(t)|^2=f(t)\overline{f(t)}', ...
    '!Conjugation keeps the density real and nonnegative. Integrate on each interval of support.'};
if nargin>=4 && ~isempty(cycle)
    q=sym(0);
    work=[work {'#Periodic power','!Compute squared area on one cycle. Include any zero gaps in the period length.',...
        ['T_0=' tx(period) ',\quad P=\frac{1}{T_0}\int_{' tx(cycle(1)) '}^{' tx(cycle(2)) '}|f(t)|^2\,dt']}];
    for k=1:numel(rows)
        u=rows(k);d=simplify(u.f*conj(u.f));part=simplify(int(d,t,u.lo,u.hi));
        validateMeasureFT(part,t);
        q=q+part;
        work{end+1}=['I_{' num2str(k) '}=\int_{' tx(u.lo) '}^{' tx(u.hi) '}\left(' tx(d) '\right)\,dt=' tx(part)]; %#ok<AGROW>
    end
    P=simplify(q/period);validateMeasureFT(P,t);
    if zeroFT(P),E=sym(0);else,E=sym(Inf);end
    work=[work {['P=\frac{\sum_k I_k}{T_0}=\frac{' tx(q) '}{' tx(period) '}=' tx(P)],...
        '!Repeating a nonzero squared area indefinitely gives infinite total energy.'}];
    return
elseif ~isempty(period)
    x=rows.f;d=simplify(x*conj(x));
    q=int(d,t,0,period);P=simplify(q/period);
    validateMeasureFT(P,t);
    if zeroFT(P),E=sym(0);else,E=sym(Inf);end
    work=[work {'#Periodic power','!The same area repeats in every full cycle. The remaining partial cycles have vanishing weight.',...
        ['f(t+T_0)=f(t),\quad T_0=' tx(period)],['|f(t)|^2=' tx(d)],...
        'P=\frac{1}{T_0}\int_0^{T_0}|f(t)|^2\,dt',...
        ['P=\frac{1}{' tx(period) '}\int_{0}^{' tx(period) '}\left(' tx(d) '\right)\,dt'],...
        ['P=\frac{' tx(q) '}{' tx(period) '}=' tx(P)]}];return
end
[b,c]=sincPairFT(rows,t);
if ~isempty(b)
    E=simplify(c*conj(c)*sym(pi)/b);P=sym(0);
    work=[work {'#Scaled sinc integral',...
        ['f(t)=\left(' tx(c) '\right)\mathrm{sinc}(' tx(b*t) ')'],...
        ['E=\int_{-\infty}^{\infty}\left(' tx(c*conj(c)) '\right)\mathrm{sinc}^2\left(' tx(b*t) '\right)\,dt'],...
        ['x=' tx(b*t) ',\quad dt=\frac{dx}{' tx(b) '}'],...
        '\int_{-\infty}^{\infty}\mathrm{sinc}^2(x)\,dx=\pi',...
        ['E=\frac{' tx(c*conj(c)) '}{' tx(b) '}\pi=' tx(E)],...
        '!The squared magnitude is integrable even though the absolute area of the nonzero signal diverges.',...
        '0\leq P\leq\lim_{R\to\infty}\frac{E}{2R}=0'}];return
end
R=sym('R','positive');S=sym(0);
work=[work {'#Symmetric observation window','E_R=\int_{-R}^{R}|f(t)|^2\,dt,\quad T_{\mathrm{obs}}=2R',...
    '!Take R beyond all finite breakpoints. Only infinite tails move as R grows.'}];
for k=1:numel(rows)
    u=rows(k);if zeroFT(u.f),continue;end
    d=simplify(u.f*conj(u.f),'Steps',18);
    a=u.lo;b=u.hi;
    if isequal(a,sym(-Inf)),a=-R;end
    if isequal(b,sym(Inf)),b=R;end
    q=simplify(int(d,t,a,b),'Steps',16);
    if contains(char(q),{'piecewise','int(','NaN','undefined'}) || has(q,t)
        error('FT:Integral','No unconditional integral on piece %d. Check singularities or use numerical parameter values.',k);
    end
    S=S+q;idx=num2str(k);name=['I_{' idx '}'];
    work=[work {['#Squared area on piece ' idx],['f(t)=' tx(u.f)],['|f(t)|^2=' tx(d)],...
        [name '=\int_{' tx(a) '}^{' tx(b) '}\left(' tx(d) '\right)\,dt']}]; %#ok<AGROW>
    [~,den]=numden(d);
    if ~has(den,t) && numel(char(d))<100
        primitive=int(d,t);
        if ~contains(char(primitive),{'int(','piecewise','undefined'}) && numel(char(primitive))<130
            work{end+1}=[name '=\left[' tx(primitive) '\right]_{' tx(a) '}^{' tx(b) '}']; %#ok<AGROW>
        end
    end
    work{end+1}=[name '=' tx(q)]; %#ok<AGROW>
end

S=simplify(S,'Steps',20);
if has(S,R)
    E=simplify(limit(S,R,Inf));
else
    E=S;
end
validateMeasureFT(E,R);
if isequal(E,sym(Inf))
    if isequal(S,sym(Inf)),P=S;else,P=simplify(limit(S/(2*R),R,Inf));end
else
    P=sym(0);
end
validateMeasureFT(P,R);
work=[work {'#Limits for energy and power',['E_R=' tx(S)],...
    ['E=\lim_{R\to\infty} E_R=' tx(E)],...
    'P=\lim_{R\to\infty}\frac{E_R}{2R}',...
    ['P=\lim_{R\to\infty}\frac{' tx(S) '}{2R}=' tx(P)]}];
end

function validateMeasureFT(x,var)
if isequal(x,sym(Inf)),return;end
if has(x,var) || contains(char(x),{'piecewise','limit(','int(','NaN','Inf','undefined','infinity'}) || ...
        ~zeroFT(imag(x)) || isAlways(x<0,'Unknown','false')
    error('FT:Limit','The integral or limit is inconclusive. Check convergence, use numbers for unknown parameters or supply a verified period.');
end
end

function [b,c]=sincPairFT(rows,t)
% Require an identity on the whole line, never a guess from samples.
b=[];c=[];
if ~isscalar(rows) || ~contains(char(rows.f),'sin('),return;end
x=rows.f;nodes=findSymType(x,'sin');
if ~isscalar(nodes),return;end
arg=children(nodes);if iscell(arg),arg=arg{1};end
rate=simplify(arg/t);
if has(rate,t) || ~zeroFT(imag(rate)) || ~isAlways(abs(rate)>0,'Unknown','false'),return;end
scale=simplify(x*arg/sin(arg));
if has(scale,t) || ~zeroFT(x-scale*sin(arg)/arg),return;end
b=abs(rate);c=scale;
end


function s=parsevalFormFT()
s.lecture='FT5';
s.labels={'Signal f(t) or spectrum F(w)','Plot to +/- (rad/s)','Your |F(w)|^2 (optional)','Your E (optional)'};
s.heights=[72 35 42 35];
s.hint=['Type a signal or its pieces. Use w for a known spectrum, e.g. 3/(2+j*w). ' ...
    'A preset replaces all four boxes.'];
s.note=['For constant spectra write F(w)=... . Time pieces may use quadratic polynomials times exponentials. ' ...
    'Use only finite-energy signals. Plot range does not limit the integral.'];
s.presets={'Parseval · decaying signal','Parseval · complex pulse','Energy density · given F(w)','Parseval · two tails'};
s.examples={{'2*exp(-3*t)*H(t)','12','',''},{'2+j, -2 <= t < 3','8','',''},...
    {'F(w)=3/(4-j*w)','15','',''},{sprintf('exp(2*t), t < 0\n2*exp(-3*t), t >= 0'),'12','',''}};
s.demo=s.examples{1};
end

function r=parsevalReportFT(v,t,w)
if isempty(v{2}),v{2}='10';end
W=readFT(v{2},'number','Plot limit');
if ~isempty(symvar(W)) || ~isAlways(W>0,'Unknown','false') || ~isfinite(double(W))
    error('FT:Width','Use a fixed, positive finite angular frequency in rad/s.');
end
given=~isempty(regexp(v{1},'\<w\>','once'));Et=[];rows=[];dc=[];steps={};timeWork={};band=[];
if given
    raw=regexprep(v{1},'^\s*F\s*\(\s*w\s*\)\s*=\s*','');
    F=readFT(regexprep(raw,'(\d)([ij])\>','$1*$2'),'w','Given spectrum');
    preview={'#What MATLAB read',['F(\omega)=' genTexFT(F)],...
        '!Given spectrum. No time signal to check independently. a, B, L, T, alpha, beta, tau positive. A, C, D, K, b, d, phi, w0, w1, w2 real.'};
    try
        z=limit(F,w,0);
        if ~contains(char(z),{'limit','NaN','undefined','Inf'}),dc=z;end
    catch
    end
else
    [rows,preview]=ordinaryPiecesFT(v{1},t,w);
    [band,c]=sincPairFT(rows,t);
    if isempty(band)
        [F,steps,dc]=ordinarySpectrumFT(rows,t,w);
    else
        dc=simplify(c*sym(pi)/band);
        F=dc*(heaviside(w+band)-heaviside(w-band));
        steps={'#Duality and linearity',...
            '!The signal has the shape of the spectrum of a centred rectangle. Swap domains and reflect. The rectangle is even, so reflection preserves it.',...
            'p(t)=H(t+b)-H(t-b),\quad b>0',...
            'P(\omega)=2b\,\mathrm{sinc}(b\omega)',...
            ['b=' tx(band) ',\quad c=' tx(c)],...
            'f(t)=\frac{c}{2b}P(t)',...
            'F(\omega)=\frac{c}{2b}\,2\pi p(-\omega)',...
            ['F(\omega)=' tx(F)],...
            '!Use the square-integrable transform. Isolated band-edge values do not change energy.'};
    end
    [Et,~,timeWork]=powerIntegralFT(rows,t,[]);
end
D=simplify(F*conj(F),'Steps',35);
if isequal(Et,sym(Inf)),error('FT:Energy','Use a finite-energy signal. Do not square impulses.');end
answer={['|F(\omega)|^2=' tx(D)],['F(\omega)=' tx(F)]};
if ~isempty(dc) && contains(char(F),'sin(')
    answer{end+1}=['|F(0)|^2=' tx(simplify(dc*conj(dc)))];
end
density={'#Energy spectral density','!Multiply the full spectrum by its complex conjugate. For a sum the cross terms belong in the product.',...
    ['F(\omega)=' tx(F)],['\overline{F(\omega)}=' tx(conj(F))],...
    '|F|^2=F\overline{F}',...
    ['|F|^2=\left(' tx(F) '\right)\left(' tx(conj(F)) '\right)'],['|F|^2=' tx(D)]};
energy={'#Parseval theorem','!For a square-integrable signal, both representations have the same energy. Angular frequency introduces the inverse factor.',...
    'E_t=\int_{-\infty}^{\infty}|f(t)|^2\,dt',...
    'E_\omega=\frac{1}{2\pi}\int_{-\infty}^{\infty}|F(\omega)|^2\,d\omega',...
    ['E_\omega=\frac{1}{2\pi}\int_{-\infty}^{\infty}\left(' tx(D) '\right)\,d\omega']};
Ew=[];check='';active=[];
if ~given,active=rows(~arrayfun(@(u)zeroFT(u.f),rows));end
if ~isempty(band)
    height=simplify(dc*conj(dc));area=simplify(2*band*height);
    energy=[energy {['\int_{-' tx(band) '}^{' tx(band) '}\left(' tx(height) '\right)\,d\omega=' tx(area)]}];
elseif isscalar(active) && ~has(active.f,t)
    % Integrate sinc squared using its area identity, independently of Et.
    h=(active.hi-active.lo)/2;
    K=simplify(4*h^2*active.f*conj(active.f));
    area=simplify(K*sym(pi)/h);
    energy=[energy {['|F|^2=' tx(K) '\,\mathrm{sinc}^2\left(' tx(h*w) '\right)'],...
        '\int_{-\infty}^{\infty}\mathrm{sinc}^2(x)\,dx=\pi',...
        ['x=' tx(h*w) ',\quad d\omega=\frac{dx}{' tx(h) '}']}];
else
    area=[];
    % Avoid calling an intractable improper integral for large phase sums.
    if numel(char(D))<180 && numel(findSymType(D,'exp'))<=1
        try
            q=simplify(int(D,w,-Inf,Inf),'Steps',16);
            validateMeasureFT(q,w);area=q;
        catch
            area=[];
        end
    end
end
if ~isempty(area)
    if isequal(area,sym(Inf))
        error('FT:Energy','Infinite spectral area. This is not a finite-energy spectrum. Do not square impulses.');
    end
    Ew=simplify(area/(2*sym(pi)));
    energy=[energy {['\int_{-\infty}^{\infty}|F|^2\,d\omega=' tx(area)],...
        ['E_\omega=\frac{' tx(area) '}{2\pi}=' tx(Ew)]}];
end
if ~isempty(Et)
    E=Et;answer{end+1}=['E_t=' tx(E)];
    if ~isempty(Ew) && zeroFT(Et-Ew)
        answer{end+1}=['E_\omega=' tx(Ew) ' = E_t'];
        energy=[energy {['E_t=' tx(Et)],'E_t-E_\omega=0','!Both integrals agree.'}];
    else
        check='Inconclusive';
        answer{end+1}='!Parseval predicts equal energies. Independent frequency check inconclusive.';
        energy{end+1}='!Use the time integral for total energy. The spectral integral was not independently verified.';
    end
else
    E=Ew;
    if isempty(Ew)
        check='Inconclusive';
        answer{end+1}='!Density only. Verify integrability before using Parseval.';
    else
        answer{end+1}=['E=E_\omega=' tx(Ew)];
    end
end
[a,c1,e1]=compareFT({D},{'energy density'},v(3),w);
[b,c2,e2]=scalarTestFT(E,'E',v{4});
r.status=ftVerdict(a,b,check);
r.F=F;r.density=D;r.Et=Et;r.Ew=Ew;r.dc=dc;
r.answer=answer;r.preview=[preview {['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'],...
    '!t in seconds. Energy in squared signal units times seconds.'} e1 e2];
r.working=[density energy timeWork steps];
r.checks=[c1 c2 {'#Interpret the spectrum',...
    '!Density is nonnegative. A time delay changes phase only, so the energy spectrum is unchanged. For real signals the density is even.',...
    '!For a band, integrate just that part of the density and divide by 2 pi. A one-sided band omits negative frequencies.',...
    '#Fourier convention','F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '\mathrm{sinc}(x)=\sin(x)/x,\quad \mathrm{sinc}(0)=1',...
    '!Parameters in plots equal 1. Phase is undefined at zeros. For a power signal use Energy and power.'}];
r.graphs={'Energy spectrum'};
if ~given,r.graphs{2}='Squared amplitude';end
r.plot=@(ax,n,scale)plotParsevalFT(ax,n,scale,rows,F,W,dc);
end

function plotParsevalFT(ax,n,scale,rows,F,W,dc)
if n==2,F=[];end
drawDensityFT(ax,scale,rows,F,W,dc);
end


function s=convFormFT()
s.lecture='FT5';
s.labels={'1. Signal u(t) or given U(w)','2. Signal v(t) or given V(w)',...
    'Operation and input type','Your output F(w)  (optional)'};
s.heights=[59 59 34 40];
s.hint=['Enter two signals, one per box. For two spectra choose the last operation. ' ...
    'A preset replaces all four boxes.'];
ops={'Convolution in time','Product in time','Convolution in time · given U, V'};
s.choices={[],[],ops,[]};
s.presets={'Convolution · two signals','Product · time window','Convolution · known spectra'};
s.examples={{'exp(-2*t)*H(t)','3*exp(4*t)*H(-t)',ops{1},''},...
    {'2, -2 <= t < 3','j, 1 <= t < 4',ops{2},''},...
    {'4/(3+j*w)','5/(2-j*w)',ops{3},''}};
s.demo=s.examples{1};
s.note=['Unlisted times are zero. ' ...
    'Use * inside a formula for ordinary multiplication. No impulses.'];
end

function r=convReportFT(v,t,w)
spec=convFormFT();ops=spec.choices{3};
if isempty(v{3}),v{3}=ops{1};end
op=find(strcmpi(v{3},ops),1);
if isempty(op),error('FT:Operation','Choose convolution in time, product in time or convolution in time with given U, V.');end
preview={'#What MATLAB read',['!' ops{op}]};work={};
signals={'u','v'};spectra={'U','V'};values=cell(1,2);rows=cell(1,2);areas=cell(1,2);
for k=1:2
    u=signals{k};U=spectra{k};
    try
        if op==3
            z=regexprep(v{k},['^\s*' U '\s*\(\s*w\s*\)\s*=\s*'],'');
            z=regexprep(regexprep(z,'\<sgn(?=\s*\()','sign'),'(\d)([ij])\>','$1*$2');
            values{k}=readFT(z,'w',['Given ' U '(w)']);
            preview{end+1}=[U '(\omega)=' tx(values{k})]; %#ok<AGROW>
        else
            z=regexprep(v{k},['^\s*' u '\s*\(\s*t\s*\)\s*=\s*'],'');
            [rows{k},p]=ordinaryPiecesFT(z,t,w);
            preview=[preview {['#Signal ' u '(t)']} strrep(p(2:end),'f(t)',[u '(t)'])]; %#ok<AGROW>
            [values{k},L,areas{k}]=ordinarySpectrumFT(rows{k},t,w);
            work=[work {['#Transform ' u '(t)'],['f(t)=' u '(t),\quad F(\omega)=' U '(\omega)']} ...
                reshape(L,1,[]) {[U '(\omega)=' tx(values{k})]}]; %#ok<AGROW>
        end
    catch err
        error('FT:Convolution','Box %d. %s',k,err.message);
    end
end
U=values{1};V=values{2};
checks={'#Convolution theorem',...
    '!Both inputs need ordinary transforms. Absolute integrability suffices for time convolution. For the product rule, square integrability of both signals suffices.'};
if op==2
    signal='f(t)=u(t)v(t)';
    rule='F(\omega)=\frac{1}{2\pi}(U*V)(\omega)';
    % Intersect the actual pieces before integration, with no causal assumption.
    a=rows{1};b=rows{2};q=a([]);i=1;k=1;
    while i<=numel(a) && k<=numel(b)
        p=a(i);d=classOrderFT(p.hi,b(k).hi);
        if classOrderFT(p.lo,b(k).lo)<0,p.lo=b(k).lo;end
        if d>0,p.hi=b(k).hi;end
        if classOrderFT(p.lo,p.hi)<0 && ~isequal(p.f,sym(0)) && ~isequal(b(k).f,sym(0))
            p.f=simplify(p.f*b(k).f);q(end+1)=p; %#ok<AGROW>
        end
        i=i+(d<=0);k=k+(d>=0);
    end
    [F,L,dc]=ordinarySpectrumFT(q,t,w);
    nu=sym('nu','real');
    theory={'#Product in time',signal,rule,...
        '!The inverse transform of one factor introduces the normalization. Every frequency can contribute to the output at a given frequency.',...
        'F(\omega)=\frac{1}{2\pi}\int_{-\infty}^{\infty}U(\nu)V(\omega-\nu)\,d\nu',...
        ['U(\nu)=' tx(subs(U,w,nu))],['V(\omega-\nu)=' tx(subs(V,w,w-nu))],...
        '#Evaluate through the time product',...
        '!Integrate the product on the common intervals. This evaluates the same spectrum without integrating the frequency convolution directly.'};
    if isempty(q),theory{end+1}='!No overlap of positive length. The product vanishes in the integral.';end
    theory=[theory reshape(L,1,[])];
    checks=[checks {'(U*V)(\omega)=2\pi F(\omega)',...
        'F(0)=\int_{-\infty}^{\infty}u(t)v(t)\,dt'}];
else
    signal='f(t)=(u*v)(t)';
    rule='F(\omega)=U(\omega)V(\omega)';
    F=simplify(U*V,'Steps',12);dc=[];
    theory={'#Convolution in time',signal,...
        'f(t)=\int_{-\infty}^{\infty}u(\tau)v(t-\tau)\,d\tau',...
        '!The shift by the integration variable gives a phase factor. Integrating that factor against u gives U.',...
        '\mathcal{F}_t\{v(t-\tau)\}=e^{-j\omega\tau}V(\omega)',...
        'F(\omega)=V(\omega)\int_{-\infty}^{\infty}u(\tau)e^{-j\omega\tau}\,d\tau',rule,...
        ['F(\omega)=\left(' tx(U) '\right)\left(' tx(V) '\right)']};
    checks=[checks {'!For an LTI system at rest, use the impulse response as v. Each frequency is scaled by the magnitude of V and shifted in phase by its argument where nonzero.',...
        'F(0)=U(0)V(0)'}];
    if op==3
        preview{end+1}='!Assumes valid ordinary spectra for the convolution theorem. Existence is not checked.';
    else
        dc=simplify(areas{1}*areas{2});
    end
end
guess=regexprep(regexprep(v{4},'\<sgn(?=\s*\()','sign'),'(\d)([ij])\>','$1*$2');
[status,extra,proposed]=compareFT({F},{'F'},{guess},w);
if isempty(status),status='Calculated';end
result=['F(\omega)=' tx(F)];
r.answer={signal,rule,result};r.working=[theory {result} work];
% Keep the spectrum as the primary output, even when its inverse has no
% supported closed form. Never apply a unilateral inverse to a bilateral FT.
g=[];recovery={};
if op==2
    g=gatedPiecesFT(q,t);
    recovery={'#Time signal','!Multiply on the intersection of each pair of intervals. H shows the support. Isolated boundary values do not change the spectrum.'};
elseif zeroFT(F)
    g=sym(0);recovery={'#Time signal','!The spectrum vanishes, so the convolution vanishes almost everywhere.'};
else
    if op==1
        [g,recovery]=rectConvolutionFT(rows{1},rows{2},t);
    end
    if isempty(g) && length(char(F))<=220 && ~contains(char(F),{'sin(','cos(','sign(','heaviside('})
        try
            invPair=inversePartsFT(F,'auto',t,w,sym(12));
            g=invPair.g;
            recovery=[{'#Recover the time signal','!Invert the product as G, then take f(t) = g(t).'} invPair.working];
        catch
            % A valid frequency product need not fit the inverse table.
        end
    end
end
if ~isempty(g)
    r.g=g;r.reuse={'f(t)',g};
    r.answer{end+1}=['f(t)=' tx(g)];
    r.working=[r.working recovery r.answer(end)];
else
    checks{end+1}='!The spectrum is available. The time signal is outside the inverse table. Use the time convolution integral with the actual supports.';
end
if ~isempty(dc),checks{end+1}=['F(0)=' tx(dc)];end
r.preview=[preview {'!Time in s, angular frequency in rad/s. A, C, D, K, b, d, phi, w0, w1, w2 real. a, B, L, T, alpha, beta, tau positive.'} proposed];
r.checks=[extra checks {'#Convention',...
    'F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '\mathrm{sinc}(x)=\sin(x)/x,\quad\mathrm{sinc}(0)=1',...
    '!Plots use parameters equal to 1. Phase is undefined at zeros.'}];
r.F=F;r.U=U;r.V=V;r.dc=dc;r.status=status;
r.graphs={'Output magnitude','Output phase'};
data=struct('k',5,'F',F,'W',12,'dc',dc,'zeroStep',[]);
r.plot=@(ax,n,scale)drawFT(ax,n+2,scale,data);
end


function [g,work]=rectConvolutionFT(a,b,t)
% Each pair of finite constant pieces contributes its overlap length.
g=[];work={};
a=a(~arrayfun(@(x)zeroFT(x.f),a));b=b(~arrayfun(@(x)zeroFT(x.f),b));
if isempty(a) || isempty(b) || numel(a)*numel(b)>8,return;end
for u=[a(:).' b(:).']
    if has(u.f,t) || isequal(u.lo,sym(-Inf)) || isequal(u.hi,sym(Inf)),return;end
end
ramp=@(x)x*heaviside(x);g=sym(0);
work={'#Time convolution by overlap','!Slide one rectangle across the other. Each overlap starts and ends at sums of endpoints.',...
    'r(t)=tH(t)',...
    'L(t)=r(t-a-c)-r(t-a-d)-r(t-b-c)+r(t-b-d)',...
    '!For intervals (a,b) and (c,d), multiply this overlap length by both heights.'};
for x=a(:).'
    for y=b(:).'
        z=x.f*y.f*(ramp(t-x.lo-y.lo)-ramp(t-x.lo-y.hi)-ramp(t-x.hi-y.lo)+ramp(t-x.hi-y.hi));
        work=[work {['(a,b)=(' tx(x.lo) ',' tx(x.hi) '),\quad (c,d)=(' tx(y.lo) ',' tx(y.hi) ')'],...
            ['u_0v_0L(t)=' tx(z)]}]; %#ok<AGROW>
        g=g+z;
    end
end
end

function s=rocFormFT()
s.lecture='FT5';
s.labels={'Signal f(t) or rational G(s)','Support (change here for noncausal G)','Known interior sigma (optional)'};
s.heights=[78 35 36];
s.choices={[],{'From f(t)','Right-sided G(s)','Left-sided G(s)','Two-sided G(s)','Auto (causal for G(s))'},[]};
s.hint=['Auto uses all of f(t), or assumes causal G(s). For noncausal G(s), select Left-sided or Two-sided. ' ...
    'For a pure gain write G(s)=3. A preset resets all fields.'];
s.note=['For two-sided G(s) with several possible strips, enter a real part inside the known ROC. Otherwise leave sigma blank. ' ...
    'Use numbers if pole order depends on parameters.'];
s.presets={'Bilateral LT · two tails','Bilateral LT · shifted step','ROC · causal system','ROC · left support','ROC · bounded strip'};
s.examples={{'exp(-2*abs(t))','From f(t)',''},...
    {'exp(3*t)*H(t-2)','From f(t)',''},{'4/(s^2+6*s+13)','Right-sided G(s)',''},...
    {'(s+2)/((s-3)*(s-5))','Left-sided G(s)',''},{'1/((s+4)*(s+1)*(s-3))','Two-sided G(s)','0'}};
s.demo=s.examples{1};s.demo{2}=s.choices{2}{5};
end

function r=rocReportFT(v,t,w)
form=rocFormFT();
if isempty(v{2}),v{2}=form.choices{2}{5};end
side=find(strcmpi(v{2},form.choices{2}),1);
auto=isequal(side,5);
if auto
    if isempty(regexp(v{1},'\<s\>','once')),side=1;else,side=2;end
end
direct=sym(0);
if isempty(side),error('FT:ROC','Select the support of the signal.');end
if side~=4 && ~isempty(v{3}),error('FT:ROC','Interior sigma applies only to a two-sided G(s). Leave it blank here.');end
s=sym('s');z=sym(0);lo=sym(-Inf);hi=sym(Inf);poles=sym([]);F=[];
work={'#Bilateral Laplace transform','s=\sigma+j\omega',...
    'G(s)=\int_{-\infty}^{\infty} f(t)e^{-\sigma t}e^{-j\omega t}\,dt',...
    '!The oscillating factor has magnitude one. Absolute convergence depends on the real part of s.'};
if side==1
    [rows,preview]=ordinaryPiecesFT(v{1},t,w);
    G=z;
    work=[work {'#Tail test','P(t)e^{bt}e^{-st}=P(t)e^{(b-s)t}',...
        '!At positive infinity the real exponent must be negative. At negative infinity it must be positive. Finite, bounded pieces impose no restriction.',...
        'q=b-s,\quad \int P e^{qt}dt=e^{qt}\left(\frac{P}{q}-\frac{P''}{q^2}+\frac{P''''}{q^3}\right)'}];
    for k=1:numel(rows)
        u=rows(k);
        if zeroFT(u.f) || isequal(u.lo,u.hi),continue;end
        left=isequal(u.lo,sym(-Inf));right=isequal(u.hi,sym(Inf));
        terms=expand(rewrite(u.f,'exp'));
        if isSymType(terms,'plus')
            terms=children(terms);if iscell(terms),terms=[terms{:}];end
        end
        if numel(terms)>24,error('FT:ROC','Simplify the signal to at most 24 exponential-polynomial terms per interval.');end
        work=[work {'#Integrate this interval',classIntervalFT(u),['f(t)=' tx(u.f)]}]; %#ok<AGROW>
        for n=1:numel(terms)
            term=combine(terms(n),'exp');
            [P,b]=decomposeFT(term,t,'Bilateral LT');
            if zeroFT(P),continue;end
            q=b-s;rate=simplify(real(b));
            % A nonzero exponential-polynomial tail contributes a pole at
            % b. Finite intervals have only removable singularities there.
            if (left || right) && ~any(arrayfun(@(i)isequal(poles(i),b),1:numel(poles)))
                poles(end+1)=b; %#ok<AGROW>
            end
            work{end+1}=['P(t)=' tx(P) ',\quad b=' tx(b)]; %#ok<AGROW>
            if left
                if classOrderFT(rate,hi)<0,hi=rate;end
                work{end+1}=['t\to-\infty:\quad \sigma<' tx(rate)]; %#ok<AGROW>
            end
            if right
                if classOrderFT(rate,lo)>0,lo=rate;end
                work{end+1}=['t\to+\infty:\quad \sigma>' tx(rate)]; %#ok<AGROW>
            end
            if left && right,continue;end
            work{end+1}=['\int_{' tx(u.lo) '}^{' tx(u.hi) '}\left(' tx(term) '\right)e^{-st}\,dt']; %#ok<AGROW>
            B=P/q-diff(P,t)/q^2+diff(P,t,2)/q^3;
            U=exp(q*t)*B;
            part=simplify(edgeFT(U,t,u.hi,right)-edgeFT(U,t,u.lo,left));
            G=G+part;
            work{end+1}=['\left[' tx(U) '\right]_{' tx(u.lo) '}^{' tx(u.hi) '}=' tx(part)]; %#ok<AGROW>
        end
    end
    G=simplify(G,'Steps',15);
    work{end+1}='!Intersect all the restrictions. Add the integrals only inside their common region.';
else
    raw=regexprep(v{1},'^\s*[FG]\s*\(\s*s\s*\)\s*=\s*','');
    if ~isempty(regexp(raw,'\<[tw]\>|\<(?!sqrt\>)\w+\s*\(','once'))
        error('FT:ROC','Enter a rational expression in s, e.g. (s+2)/(s^2+5*s+6). For a time signal select From f(t).');
    end
    G=subs(readFT(regexprep(raw,'\<s\>','w'),'w','G(s)'),w,s);
    entered=G;G=simplifyFraction(G);
    [N,D]=numden(G);
    bad='Use a proper rational G(s) with up to four poles after cancellation. Square roots may be used for coefficients.';
    try
        deg=double(polynomialDegree(D,s));top=double(polynomialDegree(N,s));
    catch
        error('FT:ROC','%s',bad);
    end
    if ~isfinite(deg) || deg>4 || (~zeroFT(N) && (~isfinite(top) || top>deg))
        error('FT:ROC','%s',bad);
    end
    preview={'#What MATLAB read',['G(s)=' tx(entered)],['!' form.choices{2}{side} '. Use the stated support and reduced poles.']};
    if auto,preview{end+1}='!Auto assumes a causal system. Change Support if the problem specifies a left-sided or two-sided signal.';end
    work=[work {'#Reduce the transfer',['G(s)=' tx(G)],...
        '!Cancel common factors first. No pole may belong to the ROC. Each boundary is a vertical line.'}];
    if deg==top && ~zeroFT(N)
        direct=simplify(limit(G,s,Inf));regular=simplifyFraction(G-direct);
        work=[work {'#Instantaneous path',['D=\lim_{s\to\infty}G(s)=' tx(direct)],...
            ['G_r(s)=G(s)-D=' tx(regular)],...
            'h(t)=D\delta(t)+h_r(t),\qquad \mathcal{F}\{D\delta(t)\}=D',...
            '!The impulse acts only at zero, where the exponential weight equals one. Only the regular tail restricts the ROC.'}];
    end
    if deg>0
        poles=solve(D==0,s,'MaxDegree',4);
        if isempty(poles) || any(contains(char(poles),{'root(','RootOf'}))
            error('FT:ROC','Could not resolve every pole. Use a simpler factored denominator.');
        end
        work=[work {'#Find the poles',[tx(D) '=0']}];
    else
        work{end+1}='!No finite poles. The remaining constant is valid on the entire s-plane.';
    end
    edges=sym([-Inf Inf]);
    for k=1:numel(poles)
        p=poles(k);b=simplify(real(p));
        work{end+1}=['p_{' num2str(k) '}=' tx(p) ',\quad\mathrm{Re}\,p_{' num2str(k) '}=' tx(b)]; %#ok<AGROW>
        for j=2:numel(edges)
            cmp=classOrderFT(b,edges(j));
            if cmp==0,break;end
            if cmp<0,edges=[edges(1:j-1) b edges(j:end)];break;end
        end
    end
    if isempty(poles)
        if side==4,error('FT:ROC','A constant transfer has no tails. Select Auto or Right-sided.');end
    elseif side==2
        lo=edges(end-1);
        work{end+1}='!Right-sided signal. Exponential damping must beat the rightmost pole.';
    elseif side==3
        hi=edges(2);
        work{end+1}='!Left-sided signal. Choose the half-plane to the left of every pole.';
    else
        if numel(edges)<4,error('FT:ROC','Two-sided support needs a bounded strip between two distinct pole real parts.');end
        if isempty(v{3})
            if numel(edges)>4,error('FT:ROC','Several bounded strips are possible. Enter a known real part inside the ROC.');end
            lo=edges(2);hi=edges(3);
        else
            a=readFT(v{3},'number','Interior sigma');
            preview{end+1}=['\sigma_0=' tx(a)];
            for k=2:numel(edges)-2
                if classOrderFT(a,edges(k))>0 && classOrderFT(a,edges(k+1))<0
                    lo=edges(k);hi=edges(k+1);break
                end
            end
            if isequal(lo,sym(-Inf)),error('FT:ROC','Known sigma must lie strictly inside a bounded strip, away from pole real parts.');end
        end
        work{end+1}='!Two-sided signal. Take the specified open strip between adjacent pole real parts.';
    end
end
empty=classOrderFT(lo,hi)>=0;
ok=~empty && classOrderFT(lo,z)<0 && classOrderFT(hi,z)>0;
if empty
    G=[];poles=sym([]);region='\mathrm{ROC}=\emptyset';
elseif isequal(lo,sym(-Inf)) && isequal(hi,sym(Inf))
    region='\mathrm{ROC}:\quad s\in\mathbb{C}';
elseif isequal(lo,sym(-Inf))
    region=['\mathrm{ROC}:\quad \sigma<' tx(hi)];
elseif isequal(hi,sym(Inf))
    region=['\mathrm{ROC}:\quad \sigma>' tx(lo)];
else
    region=['\mathrm{ROC}:\quad ' tx(lo) '<\sigma<' tx(hi)];
end
answer={region};
if ~empty,answer{end+1}=['G(s)=' tx(G)];end
if side~=1
    if auto || side==2,answer{end+1}='!Causal (right-sided) transfer assumed.';end
    if ~zeroFT(direct)
        answer{end+1}=['D=\lim_{s\to\infty}G(s)=' tx(direct)];
        answer{end+1}='!An instantaneous impulse of area D contributes D at every frequency. It leaves the ROC unchanged.';
    end
    if ok,answer{end+1}='!As an LTI transfer with this support, BIBO stable.';
    else,answer{end+1}='!As an LTI transfer with this support, BIBO unstable.';end
end
if ok
    F=simplify(subs(G,s,1i*w));
    msg='!The imaginary axis lies inside the ROC. The ordinary FT exists.';
    if ~zeroFT(direct),msg='!The regular part has an absolutely convergent FT. The full transform includes the impulse by sifting.';end
    answer=[answer {msg,['F(\omega)=G(j\omega)=' tx(F)]}];
else
    answer{end+1}='!The imaginary axis is outside the ROC or on its boundary. No absolutely convergent FT. Do not substitute s = j w.';
end
preview=[preview {'!Time in s, sigma in 1/s and angular frequency in rad/s. Use generic nonzero coefficients. Recheck after parameter changes.'}];
if side~=1,preview{end+1}='!a, B, L, T, alpha, beta, tau positive. A, C, D, K, b, d, phi, w0, w1, w2 real.';end
r.answer=answer;r.preview=preview;
r.working=[work {'#Check the imaginary axis','s=j\omega\quad\Longleftrightarrow\quad\sigma=0'} answer];
r.checks={'#Why the axis matters','F(\omega)=\int_{-\infty}^{\infty}f(t)e^{-j\omega t}\,dt',...
    'f(t)=\frac{1}{2\pi}\int_{-\infty}^{\infty}F(\omega)e^{j\omega t}\,d\omega',...
    '!A rational expression alone does not specify the ROC. For a causal rational system all reduced poles must be strictly left of the imaginary axis for stability.',...
    '!Fill removable values by continuity. The test concerns absolute convergence. Generalized transforms have different rules.'};
r.status='Calculated';
r.result=struct('lower',lo,'upper',hi,'exists',ok,'G',G,'F',F,'poles',poles,'D',direct);
r.graphs={'Region of convergence'};
r.plot=@(ax,~,scale)drawRocFT(ax,scale,[lo hi poles(:).']);
end

function drawRocFT(ax,scale,v)
vars=symvar(v);
if ~isempty(vars),v=subs(v,vars,ones(size(vars)));end
v=double(v);p=v(3:end);v=real(v);finite=v(isfinite(v));ink=[.08 .15 .24];
L=max([1 abs(real(finite))])*1.4;H=max([1 abs(imag(p))])*1.35;
left=max(v(1),-L);right=min(v(2),L);
cla(ax);hold(ax,'on');grid(ax,'on');
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,'FontUnits','pixels','FontSize',13*scale,'Box','on');
if left<right
    patch(ax,[left right right left],[-H -H H H],[.78 .94 .88],'EdgeColor','none');
    label='Green = ROC';
else
    label='Empty ROC';
end
plot(ax,[0 0],[-H H],'-','Color',ink,'LineWidth',1.5);
for x=v(1:2)
    if isfinite(x),plot(ax,[x x],[-H H],'--','Color',[.74 .23 .07],'LineWidth',1.7);end
end
if ~isempty(p)
    plot(ax,real(p),imag(p),'x','Color',[.7 .12 .05],'LineWidth',2,'MarkerSize',10);
    label=[label '   /   x = pole'];
end
if ~isempty(vars),label=[label '   /   parameters = 1'];end
xlim(ax,[-L L]);ylim(ax,[-H H]);xlabel(ax,'\sigma (1/s)');ylabel(ax,'\omega (rad/s)');
title(ax,label,'Color',ink);hold(ax,'off');
end

function spec=systemFormFT(k)
spec.lecture='FT6';
if k==14
    spec.labels={'G(s) or ODE at rest','Your G(jw) in w (optional)'};
    spec.heights=[72 60];
    spec.hint=['For a causal system, check the ROC, stability and FT existence, or find h(t) and its FT by definition. ' ...
        'For the Fourier differentiation rule, choose ODE by differentiation.' newline ...
        'A preset replaces both boxes.'];
    spec.note=['Enter a proper rational transfer in s or an equation such as 2*y''+3*y=u. ' ...
        'Use real numbers, explicit products and order up to 4. In your answer type j*w.'];
    spec.presets={'Impulse FT · ODE at rest','Definition · damped oscillation','ROC · axis poles','Impulse · direct path'};
    spec.examples={{'2*y''+7*y=3*u',''},{'(s+5)/(s^2+4*s+13)',''},...
        {'1/(s^2+16)',''},{'2*s/(s+3)',''}};
else
    spec.labels={'G(s) or ODE at rest','Input u(t) or U(w) (optional)','System transformation','Plot to +/- (rad/s)'};
    spec.heights=[51 67 34 36];
    spec.hint='Leave input blank for gain and phase. A preset resets all fields.';
    spec.choices={[],[],{'As given','Replace s by 1/s'},[]};
    spec.note=['Causal proper rational model. Use numbers or T = RC > 0 for a first-order filter alone. ' ...
        'Enter tones with optional DC, e.g. 2+cos(t)+sin(3*t), time pieces, or an ordinary spectrum in w.'];
    spec.presets={'Gain and phase · filter','Steady state · sinusoid','Modulation · finite pulse',...
        'Filtering · given spectrum','Substitution · reciprocal s'};
    spec.examples={{'1/(1+T*s)','','As given','8'},...
        {'4/(s+4)','3*cos(6*t+pi/5)','As given','16'},...
        {'2/(s+2)','1+cos(4*t), abs(t) <= 2','As given','12'},...
        {'5/(s+5)','U(w)=2*sinc(2*w)','As given','14'},...
        {'3/(s+3)','','Replace s by 1/s','4'}};
end
spec.demo=spec.examples{1};
end

function r=systemReportFT(k,v,t,w)
% FT6 models are explicitly causal and at rest. The bilateral ROC task
% remains independent and still accepts left- and two-sided signals.
raw=regexprep(v{1},'^\s*G\s*\(\s*s\s*\)\s*=\s*','');
if isempty(raw),error('FT:System','Enter G(s) or an ODE at rest.');end
s=sym('s');ir=[];W=sym(10);flipS=false;symbolic=false;
prefix={};given={};
if k==15
    if isempty(v{3}),v{3}='As given';end
    spec=systemFormFT(k);
    if ~ismember(v{3},spec.choices{3}),error('FT:System','Choose As given or Replace s by 1/s.');end
    flipS=strcmp(v{3},spec.choices{3}{2});
    if ~isempty(v{4})
        W=readFT(v{4},'w','Plot limit');
        if ~isempty(symvar(W)) || ~isreal(double(W)) || ~isfinite(double(W)) || double(W)<=0
            error('FT:Range','Use a finite positive plot limit in rad/s.');
        end
    end
    symbolic=~isempty(regexp(raw,'\<T\>|\<R\s*\*\s*C\>|\<C\s*\*\s*R\>','once'));
end
ode=contains(raw,'=');
if symbolic || flipS
    if ode
        if symbolic,error('FT:System','Use numerical coefficients for an ODE.');end
        [original,prefix,equation]=SystemAnalysis('ode',raw);
        given=equation.preview(2:end);
    else
        if ~isempty(regexp(raw,'\<[wt]\>','once')),error('FT:System','Use s in the transfer function.');end
        text=regexprep(raw,'\<R\s*\*\s*C\>|\<C\s*\*\s*R\>','T');
        original=subs(readFT(regexprep(text,'\<s\>','w'),'w','Transfer function'),w,s);
    end
    if flipS
        given=[given {['G_{\mathrm{old}}(s)=' tx(original)],'!Replace s by its reciprocal in the original transfer.'}];
        swapped=subs(original,s,1/s);
        original=simplifyFraction(swapped);
        prefix=[reshape(prefix,1,[]) {'#Reciprocal substitution',...
            '!Substitute in the entire expression. Clear negative powers, then check the new poles.',...
            given{end-1},['G_{\mathrm{new}}(s)=G_{\mathrm{old}}(1/s)=' tx(swapped)],...
            ['G_{\mathrm{new}}(s)=' tx(original)]}];
    end
    raw=char(original);ode=false;
end
if symbolic
    if ~isempty(v{2}),error('FT:System','Set T to a number to analyse an input.');end
    G=simplifyFraction(original);[N,Q]=numden(G);
    if any(~ismember(string(symvar(G)),["s","T"])) || double(polynomialDegree(Q,s))~=1 || ...
            double(polynomialDegree(N,s))>1
        error('FT:System','For symbolic T use a real proper first-order G(s) with T as the only parameter.');
    end
    p=simplify(-subs(Q,s,0)/diff(Q,s));
    if ~isAlways(p<0,'Unknown','false') || ~zeroFT(imag(subs(G,s,w)))
        error('FT:System','Use numeric coefficients unless the real pole is strictly negative for all T > 0.');
    end
    D=limit(G,s,inf);stable=true;
    sample='!T is a positive time constant in seconds. Graphs use T = 1 s.';
    pre=[{'#What MATLAB read'} given {['G(s)=' tx(G)],sample}];
    if ~flipS,pre{end+1}='!System as given.';end
    work=[prefix {'#Pole of the causal model',[tx(Q) '=0'],['p=' tx(p)]}];
    checks={'#Parameters',sample};
elseif k==14
    [~,inverse,ir]=SystemAnalysis('impulse',raw);
    model=ir.sys;G=ir.G;D=ir.D;p=model.poles;stable=strcmp(model.bibo,'Stable');
    pre=ir.preview;checks=ir.checks;
    stop=find(strcmp(inverse,'#Impulse response'),1);
    work=reshape(inverse(1:stop+1),1,[]);
    % The unilateral inverse reports t>0. Restore its support explicitly
    % before using the two-sided Fourier definition. Never gate a delta.
    tail=subs(ir.regular,heaviside(t),sym(1));
    h=ir.D*dirac(t)+tail*heaviside(t);
    work{end}=['h(t)=' strrep(tx(h),'\mathrm{dirac}','\delta')];
else
    kind='transfer';if ode,kind='stabilityode';end
    [~,base,model]=SystemAnalysis(kind,raw);
    if model.order>4,error('FT:System','Use a reduced order up to four in Frequency response.');end
    G=simplifyFraction(model.G);D=limit(G,s,inf);p=model.poles;stable=strcmp(model.bibo,'Stable');
    pre=[{'#What MATLAB read'} given model.preview(2:end)];
    if ode,pre{end+1}='!Zero initial conditions at 0 minus.';end
    pre{end+1}=['!System transformation   /   ' v{3}];
    ix=find(strcmp(base,'#Characteristic equation'),1);
    work=[prefix reshape(base(1:ix-1),1,[])];checks=model.checks;
end
if ~symbolic
    if ~model.verified
        error('FT:System','Pole or stability checks inconclusive. Use a simpler factored model.');
    end
    ix=find(strcmp(model.steps,'#Poles   /   crosses'),1);
    tail=find(strcmp(model.steps,'#Placement and transients')|strcmp(model.steps,'#Decision'),1);
    work=[work model.steps(ix:tail-1)];
end
pre=[pre {'!Causal LTI at rest. Time in seconds and angular frequency in rad/s. Reduced input-output poles only.'}];
if k==15,pre{end+1}=['|\omega|\leq ' tx(W) '\ \mathrm{rad/s}\quad\mathrm{(plot)}'];end
if isempty(p)
    lower=sym(-Inf);region='\mathrm{ROC}:\ s\in\mathbb C';
else
    if symbolic,id=1;else,[~,id]=max(real(double(p)));end
    lower=simplify(real(p(id)));op='>';
    if ~symbolic && model.approximate
        pre{end+1}='!Higher-order roots may be approximate. The ROC boundary is always excluded.';
    end
    region=['\mathrm{ROC}:\ \sigma' op tx(lower)];
end
a=struct('G',G,'poles',p,'lower',lower,'exists',stable,'F',[],'D',D,'input',[]);
answ={['G(s)=' tx(G)],region};
if k==14
    a.h=h;a.direct=[];answ{end+1}=work{find(strcmp(work,'#Impulse response'),1)+1};
end
work=[work {'#Causality and convergence',...
    '!A causal exponential tail must decay after weighting. The pole with largest real part sets the open boundary.',...
    's=\sigma+j\omega,\quad e^{pt}e^{-\sigma t}=e^{(p-\sigma)t}',...
    '\sigma>\max_k\mathrm{Re}(p_k)\quad\mathrm{if\ poles\ exist}',region}];
checks=[{'#Reading the system','!Stability here concerns the reduced transfer. Cancelled internal modes may require a separate check.'} checks];
names={'Region of convergence'};
if k==14
    names=[names ir.graphs(1:2)];
    if ~zeroFT(D),names{end+1}='Impulse area';end
end
status='Calculated';
if ~stable
    msg='!Not BIBO stable. The imaginary axis is outside the ROC or on its boundary. No convergent Fourier integral for h.';
    answ=[answ {msg}];work=[work {msg,'!Do not substitute s = j w. A formal ratio cannot justify steady state.'}];
    checks=[{'#Why the test stops','!Even a bounded undamped mode can accumulate a resonant input. An axis pole fails the BIBO test.'} checks];
    if ~isempty(v{2})
        pre{end+1}='!Second field unused because the stability check failed.';
        status='Inconclusive';
    end
else
    F=subs(G,s,1i*w);a.F=F;
    [R,I]=cartFT(F);a.re=R;a.im=I;
    if zeroFT(D)
        msg='!BIBO stable. The imaginary axis lies in the ROC. The ordinary FT exists.';
    else
        msg='!BIBO stable. A direct path contributes an impulse. Transform it separately from the decaying tail.';
    end
    answ=[answ {msg,['G(j\omega)=' tx(F)]}];
    work=[work {msg,'#Evaluate on the imaginary axis',...
        '\sigma=0\quad\Rightarrow\quad e^{-\sigma t}=1',...
        '\mathcal F\{h\}(\omega)=G(s)|_{s=j\omega}',...
        ['G(j\omega)=' tx(F)],'#Cartesian form',...
        'G(j\omega)=R+jI=\frac{N(j\omega)\overline{Q(j\omega)}}{|Q(j\omega)|^2}',...
        '!Multiply by the conjugate to make the denominator real. Collect the real and imaginary coefficients.'}];
    [N,Q]=numden(G);N=subs(N,s,1i*w);Q=subs(Q,s,1i*w);
    work=[work {['N=' tx(N) ',\quad\overline{Q}=' tx(conj(Q))],...
        ['N\overline Q=' tx(expand(N*conj(Q)))],['|Q|^2=' tx(expand(Q*conj(Q)))],...
        ['R=' tx(R)],['I=' tx(I)]}];
    if k==14
        answ=[answ {['\mathrm{Re}\,G=' tx(R)],['\mathrm{Im}\,G=' tx(I)]}];
        [a.direct,detail]=directImpulseFT(ir,t,w);
        work=[work detail];
        [status,extra,echo]=compareFT({F},{'G'},v(2),w);
        status=ftVerdict(status);pre=[pre echo];
        if isempty(a.direct)
            verdict={'!Direct integral not reduced by the interval solver. Only the Laplace method is available here.'};
        else
            residual=simplifyFraction(a.direct-F);
            if ~zeroFT(residual),error('FT:Integral','Direct integral did not verify the transfer. Recheck the inverse.');end
            verdict={'\mathcal F\{h\}(\omega)-G(j\omega)=0','!Both methods agree. Include the integral setup when requested.'};
        end
        checks=[extra {'#Direct integral versus Laplace'} verdict checks];
        work=[work verdict];
    else
        a.dc=simplify(subs(G,s,0));a.low=abs(a.dc);a.high=abs(D);
        polar=struct('answer',{{}},'working',{{}});
        polar=polarFT(polar,F,R,I,w,a.dc,{'',''});
        a.magnitude=polar.magnitude;a.phase=polar.phase;
        polarAnswer=strrep(polar.answer,'F(\omega)','G(j\omega)');
        work=[work {'#Gain and phase','F(\omega)=G(j\omega)'} polar.working];
        [cue,ends]=filterLimitsFT(a);
        answ=[answ polarAnswer {ends,cue,...
            '!Check the gain curve for peaks and notches before classifying the filter. The endpoints alone can miss them.'}];
        work=[work {'#Low and high frequency limits',['G(0)=' tx(a.dc)],...
            ['\lim_{\omega\to\infty}G(j\omega)=' tx(D)],...
            '!For a proper rational model the highest powers give the high-frequency limit. Take magnitudes for gains.',ends,cue}];
        names={'Amplitude gain','Phase shift','Region of convergence'};
        checks=[{'#Meaning of gain and phase',...
            '!Gain is the ratio of output to input amplitude. The magnitude squared scales energy density.',...
            '!A positive principal phase is a lead and a negative one a lag, modulo one cycle. Phase is undefined at zeros.',...
            '!Compare the whole curve. Endpoint values alone cannot exclude peaks or notches.'} checks];
        if ~isempty(v{2})
            [a.input,out,detail,echo,test]=responseInputFT(v{2},F,t,w);
            pre=[pre echo];answ=[answ out];work=[work detail];checks=[test checks];
            if strcmp(a.input.kind,'tone')
                names=[{'Steady input and output'} names];
            else
                names=[{'Input and output spectra'} names];
            end
        end
    end
end
r.result=a;r.F=a.F;r.answer=answ;r.preview=pre;r.working=work;r.checks=checks;
r.graphs=names;r.status=status;
r.plot=@(ax,n,scale)systemPlotFT(ax,scale,names{n},a,ir,double(W));
end

function [F,L]=directImpulseFT(ir,t,w)
% Evaluate the integral independently from h, including a direct path.
tail=subs(ir.regular,heaviside(t),sym(1));D=ir.D;
L={'#Direct Fourier integral','h(t)=D\delta(t)+h_r(t)H(t)',...
   ['D=' tx(D)],['h_r(t)=' tx(tail) ',\quad t>0'],...
   '\widehat h(\omega)=D+\int_0^\infty h_r(t)e^{-j\omega t}\,dt',...
   '!The impulse has unit transform. Only integrate the regular part on positive time.'};
if zeroFT(tail),F=D;L{end+1}=['\widehat h(\omega)=' tx(D)];return;end
try
    [regular,detail]=ordinarySpectrumFT(struct('lo',sym(0),'hi',sym(Inf),'f',tail),t,w);
    F=D+regular;
    L=[L {'!Below, f and F denote the regular part and its transform.'} detail];
    if ~zeroFT(D)
        L=[L {'#Add the direct path',['\widehat h(\omega)=' tx(D) '+\left(' tx(regular) '\right)']}];
    end
    L{end+1}=['\widehat h(\omega)=' tx(F)];
catch err
    if ~ismember(err.identifier,{'FT:Shape','FT:Size','FT:Decay'}),rethrow(err);end
    F=[];L{end+1}='!This tail exceeds the interval solver limits. Use the integral above.';
end
end

function [cue,ends]=filterLimitsFT(a)
ends=['|G(0)|=' tx(a.low) ',\qquad \lim_{\omega\to\infty}|G(j\omega)|=' tx(a.high)];
if zeroFT(a.G)
    cue='!Zero transfer. Every input is suppressed.';
elseif zeroFT(a.high) && zeroFT(a.low)
    cue='!DC and very fast changes are suppressed. Inspect intermediate pass bands.';
elseif zeroFT(a.high)
    cue='!Low-pass behavior at the endpoints. DC passes and very fast changes are suppressed.';
elseif zeroFT(a.low)
    cue='!High-pass behavior at the endpoints. DC is blocked and fast changes pass.';
else
    cue='!Both limits are nonzero. Inspect the curve for peaks, notches or a constant gain.';
end
end

function systemPlotFT(ax,scale,which,a,ir,W)
if strcmp(which,'Region of convergence')
    drawRocFT(ax,scale,[a.lower sym(Inf) a.poles(:).']);return
elseif ~isempty(ir)
    ir.plot(ax,find(strcmp(ir.graphs,which),1),scale);return
end
teal=[0 .39 .36];orange=[.79 .31 .06];ink=[.08 .15 .24];
cla(ax);hold(ax,'on');grid(ax,'on')
set(ax,'Color','white','XColor',ink,'YColor',ink,'GridColor',ink,'FontUnits','pixels','FontSize',13*scale,'Box','on');
if strcmp(which,'Steady input and output')
    a0=a.input;freq=abs(double(a0.omega));freq=freq(freq>0);
    if isempty(freq)
        stop=1;label='Steady state / DC';
    else
        stop=4*pi/min(freq);label='Steady state / two cycles';
        if numel(a0.omega)>1,label='Steady state / two slow cycles';end
        if max(freq)/min(freq)>200
            stop=800*pi/max(freq);label='Steady state / short time window';
        end
    end
    x=linspace(0,stop,10001);
    u=real(ftPlotValues(a0.u,x));y=real(ftPlotValues(a0.y,x));
    plot(ax,x,u,'--','LineWidth',1.8,'Color',orange);
    plot(ax,x,y,'LineWidth',2,'Color',teal);
    ftPlotRange(ax,[u y]);xlim(ax,[0 x(end)]);
    legend(ax,{'Input','Output'},'Location','best','TextColor',ink,'Color','white','EdgeColor',ink);
    xlabel(ax,'Time (s)');ylabel(ax,'Real part');
    title(ax,label,'Color',ink);hold(ax,'off');return
end
w=sym('w','real');T=sym('T','positive');
x=linspace(-W,W,2001);x(1001)=0;
sys=subs(a.F,T,1);z=ftPlotValues(sys,x);
if has(a.F,T),label='   (T = 1 s)';else,label='';end
switch which
    case 'Amplitude gain'
        plot(ax,x,abs(z),'Color',teal,'LineWidth',2);
        ftPlotRange(ax,abs(z));ylabel(ax,'|G(j\omega)|');title(ax,['Amplitude gain' label]);
    case 'Phase shift'
        y=angle(z);y(abs(z)==0)=NaN;y([false abs(diff(y))>pi])=NaN;
        plot(ax,x,y,'Color',teal,'LineWidth',2);ylim(ax,[-3.45 3.45]);
        ylabel(ax,'Phase (rad)');title(ax,['Principal phase' label]);
    otherwise
        u=ftPlotValues(a.input.U,x);u(x==0)=double(a.input.dc);
        ix=find(~isfinite(u));
        if numel(ix)<16
            for j=ix
                u(j)=double(limit(a.input.U,w,sym(x(j))));
            end
        end
        plot(ax,x,abs(u),'--','Color',orange,'LineWidth',1.6);
        plot(ax,x,abs(z.*u),'Color',teal,'LineWidth',2);
        ftPlotRange(ax,[abs(u) abs(z.*u)]);
        ylabel(ax,'Magnitude');legend(ax,{'|U|','|Y|'},'Location','best','TextColor',ink,'Color','white','EdgeColor',ink);
        title(ax,'Input and output spectra');
end
ax.Title.Color=ink;
xlabel(ax,'Angular frequency (rad/s)');xlim(ax,[-W W]);hold(ax,'off');
end

function [a,answer,work,pre,checks]=responseInputFT(raw,G,t,w)
% The system has already passed the causal stability test. The input need
% not be causal. A sustained tone is a steady-state question, not an L1 FT.
raw=strrep(strrep(strtrim(raw),char(960),'pi'),char(969),'w');
raw=regexprep(raw,'(\d)([ij])\>','$1*$2');
given=~isempty(regexp(raw,'\<w\>','once'));
if given
    z=regexprep(raw,'^\s*[UF]\s*\(\s*w\s*\)\s*=\s*','');
    U=readFT(z,'w','Input spectrum U(w)');
    if any(~ismember(symvar(U),w)),error('FT:Filter','Use numeric coefficients and w in the input spectrum.');end
    dc=limit(U,w,0);
    if ~isempty(symvar(dc)) || any(contains(char(dc),{'NaN','undefined','Inf','limit'}))
        error('FT:Filter','Supply an ordinary input spectrum with a finite limit at zero.');
    end
    pre={['U(\omega)=' tx(U)],'!Assumes a valid ordinary spectrum. No spectral impulses.'};
    if contains(z,'sinc'),pre{end+1}='\mathrm{sinc}(x)=\sin(x)/x,\quad \mathrm{sinc}(0)=1';end
    L={};
else
    z=regexprep(raw,'^\s*[uf]\s*\(\s*t\s*\)\s*=\s*','');
    [rows,p]=ordinaryPiecesFT(z,t,w);
    if any(~ismember(symvar([[rows.f] [rows.lo] [rows.hi]]),t))
        error('FT:Filter','Use numeric amplitudes, frequencies and interval bounds for the input signal.');
    end
    pre=strrep(p(2:end),'f(t)','u(t)');
    live=rows(~arrayfun(@(r)zeroFT(r.f),rows));
    U=[];
    if isscalar(live)
        x=live(1);
        if isequal(x.lo,sym(-Inf)) && isequal(x.hi,sym(Inf))
            % Keep the original sine/cosine convention if possible.
            if timeRowsFT(z),z=char(x.f);end
            items=generalTermsFT(z,t);
            if ~all(cellfun(@(q)ismember(q.name,{'sin','cos','exp','constant'}),items))
                error('FT:Filter','Use a constant, sinusoids or phasors for steady state. Give time limits for a finite window.');
            end
            if isscalar(items) && ~strcmp(items{1}.name,'constant')
                [a,answer,work,checks]=steadyToneFT(items{1},G,t,w);
            else
                [a,answer,work,checks]=steadySumFT(items,G,t,w);
            end
            pre{end+1}='!Sustained input. Steady state only, after any transients decay.';
            return
        elseif ~isequal(x.hi,sym(Inf)) && zeroFT(x.lo+x.hi)
            [U,dc,L]=windowSpectrumFT(x.f,x.hi,t,w);
        end
    end
    if isempty(U)
        [U,L,dc]=ordinarySpectrumFT(rows,t,w);
        L=[{'#Input transform','f(t)=u(t),\quad F(\omega)=U(\omega)'} L];
    end
end
Y=G*U;
a=struct('kind','spectrum','U',U,'Y',Y,'dc',dc);
a.outputMagnitude=productMagnitudeFT(G)*abs(U);
answer={'#Output spectrum',['U(\omega)=' tx(U)],'Y(\omega)=G(j\omega)U(\omega)',...
    ['Y(\omega)=' tx(Y)],'|Y(\omega)|=|G(j\omega)|\,|U(\omega)|',...
    ['|Y(\omega)|=' tx(a.outputMagnitude)],...
    '\arg Y=\arg G+\arg U\quad(\mathrm{mod}\ 2\pi),\quad Y\ne 0',...
    '!Use |G| to classify the filter. A missing output frequency can reflect a zero in either the input or the gain.'};
work=[L {'#Convolution and filtering','y(t)=(h*u)(t)',...
    '!Each frequency is multiplied by the complex system response at that frequency.',...
    ['U(\omega)=' tx(U)],['G(j\omega)=' tx(G)],['Y(\omega)=' tx(Y)],...
    '\arg Y=\arg G+\arg U\quad(\mathrm{mod}\ 2\pi),\quad Y\ne 0'}];
checks={'#Input and output at zero frequency',['U(0)=' tx(dc)],...
    ['Y(0)=G(0)U(0)=' tx(simplify(subs(G,w,0)*dc))],...
    '!Combine complex components before taking the magnitude. Fill removable holes by continuity.'};
end

function [a,answer,work,checks]=steadySumFT(items,G,t,w)
% Apply linearity to the complete time signals. In particular, two terms
% at the same frequency must be added WITH their phases.
u=sym(0);y=sym(0);bias=sym(0);tones={};
for k=1:numel(items)
    q=items{k};u=u+q.x;
    if strcmp(q.name,'constant'),bias=bias+q.x;else,tones{end+1}=q;end %#ok<AGROW>
end
answer={'#Steady state'};
work={'#Linearity and steady state',...
    'u(t)=c+\sum_k u_k(t),\qquad y_{\mathrm{ss}}(t)=cG(0)+\sum_k y_k(t)',...
    '!The DC term uses the signed gain. Each sinusoid keeps its own frequency and takes the gain and phase at that frequency.'};
checks={'#Superposition','!Sum the output waveforms with their phases. Even equal-frequency components can cancel. Ignore start-up transients here.'};
freq=sym([]);gain=sym([]);phase=sym([]);
if ~zeroFT(bias) || isempty(tones)
    dc=simplify(subs(G,w,0));y=simplify(bias*dc);
    freq=sym(0);gain=abs(dc);phase=sym(NaN);
    line=['y_{\mathrm{DC}}=cG(0)=' tx(y)];
    answer=[answer {line}];
    work=[work {'#Constant input',['c=' tx(bias) ',\quad G(0)=' tx(dc)],line}];
    if zeroFT(dc),answer{end+1}='!The constant component is blocked.';
    elseif isAlways(dc<0,'Unknown','false'),answer{end+1}='!The DC gain reverses the constant component.';end
end
for k=1:numel(tones)
    [part,~,detail]=steadyToneFT(tones{k},G,t,w);
    y=y+part.y;
    freq(end+1)=part.omega;gain(end+1)=part.gain; %#ok<AGROW>
    if isempty(part.phase),phase(end+1)=sym(NaN);else,phase(end+1)=part.phase;end %#ok<AGROW>
    work=[work {['#Tone ' num2str(k)],['u_{' num2str(k) '}(t)=' tx(part.u)]} detail(4:end)]; %#ok<AGROW>
end
out=['y_{\mathrm{ss}}(t)=' tx(y)];
answer=[answer {out,'!The graph shows steady input and output. See Working for the response to each term.'}];
work=[work {'#Add the responses',out}];
a=struct('kind','tone','omega',freq,'gain',gain,'phase',phase,'u',u,'y',y);
end

function [a,answer,work,checks]=steadyToneFT(q,G,t,w)
phasor=strcmp(q.name,'exp');
if phasor,b=imag(q.s);else,b=q.s;end
if ~phasor && isAlways(b<0,'Unknown','false')
    b=-b;q.b=-q.b;
    if strcmp(q.name,'sin'),q.c=-q.c;end
end
if ~isAlways(b~=0,'Unknown','false')
    error('FT:Filter','Use a nonzero frequency or enter the constant term directly.');
end
g=simplify(subs(G,w,b));m=simplify(abs(g));phi=[];
if phasor,A=abs(q.c*exp(q.b));else,A=abs(q.c);end
work={'#Steady-state response','e^{j\omega_0t}\ \longrightarrow\ G(j\omega_0)e^{j\omega_0t}',...
    '!A stable LTI system preserves the driving frequency. Real sinusoids combine the positive and negative frequencies.',...
    ['\omega_0=' tx(b) '\ \mathrm{rad/s}'],['G(j\omega_0)=' tx(g)],...
    ['|G(j\omega_0)|=' tx(m)]};
answer={'#Steady state',['\omega_0=' tx(b) '\ \mathrm{rad/s},\quad |G(j\omega_0)|=' tx(m)]};
if zeroFT(g)
    y=sym(0);
    line='!The gain is zero. This tone disappears, so its output phase is undefined.';
else
    phi=simplify(atan2(imag(g),real(g)));
    if phasor,y=g*q.x;else,y=q.c*m*generalValueFT(q.name,b*t+q.b+phi);end
    line=['\Delta\phi=\arg G(j\omega_0)=' tx(phi) '\ \mathrm{rad}'];
    work{end+1}='\Delta\phi=\mathrm{atan2}(\mathrm{Im}\,G,\mathrm{Re}\,G)';
end
amp=['A_{\mathrm{out}}=A_{\mathrm{in}}|G(j\omega_0)|=' tx(simplify(A*m))];
out=['y_{\mathrm{ss}}(t)=' tx(y)];
answer=[answer {line,amp,out}];work=[work {line,amp,out}];
if isAlways(m>1,'Unknown','false')
    effect='!The gain exceeds one, so this component is amplified.';
elseif isAlways(m>0 & m<1,'Unknown','false')
    effect='!The gain lies between zero and one, so this component is attenuated.';
elseif zeroFT(m-1)
    effect='!Unit gain preserves amplitude. Its phase may still change.';
else
    effect='';
end
if ~isempty(effect),answer{end+1}=effect;work{end+1}=effect;end
checks={'#Check the tone','!Compare steady amplitudes, not squared amplitudes. A shift in phase does not change frequency.'};
if ~isempty(phi)
    checks{end+1}=sprintf('!Gain %.5g. Principal phase shift %.5g degrees. Positive means lead, negative means lag, modulo a cycle.',double(m),double(phi)*180/pi);
end
a=struct('kind','tone','omega',b,'gain',m,'phase',phi,'u',q.x,'y',y);
end

function [U,dc,L]=windowSpectrumFT(f,T,t,w)
% For a centred gate, reuse the FT4 line weights of the carrier. Each
% spectral impulse of area 2*pi*c becomes a shifted c times the pulse FT.
U=[];dc=[];L={};
try
    terms=generalTermsFT(regexprep(char(f),'(\d)([ij])\>','$1*$2'),t);
catch
    return % Other integrable pieces use the existing interval engine.
end
lines=sym(zeros(0,2));
for k=1:numel(terms)
    if ~ismember(terms{k}.name,{'constant','sin','cos','exp'}),return;end
    pair=generalPairFT(terms{k},t,w);
    lines=[lines;pair.lines]; %#ok<AGROW>
end
lines=mergeLinesFT(lines);U=sym(0);dc=sym(0);
L={'#Rectangular window and modulation',['T=' tx(T) ',\quad |t|<T'],...
    'P(\omega)=2T\,\mathrm{sinc}(T\omega),\quad \mathrm{sinc}(x)=\sin(x)/x',...
    '!Multiply the pulse by each carrier phasor. Shift its spectrum by that angular frequency and add the complex results.',...
    'c\,p(t)e^{jbt}\ \longleftrightarrow\ cP(\omega-b)'};
for k=1:size(lines,1)
    b=lines(k,1);c=simplify(lines(k,2)/(2*sym(pi)));
    U=U+2*c*sin(T*(w-b))/(w-b);
    if zeroFT(b),dc=dc+2*c*T;else,dc=dc+2*c*sin(T*b)/b;end
    L{end+1}=['b=' tx(b) ',\quad c=' tx(c)]; %#ok<AGROW>
end
dc=simplify(dc);
L{end+1}='!At each shifted centre, use sinc(0) = 1 for that term.';
end
